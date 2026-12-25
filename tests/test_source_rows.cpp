// The rows of the source molecule file that an input store holds (recorded
// when the store is built, or derived from the store's recorded filters),
// the states of a correction by row of the source file, and the removal
// file that carries those states without the runs and the store.

#include "celladmix/input_store.hpp"
#include "celladmix/pipeline.hpp"
#include "celladmix/pipeline_store.hpp"
#include "celladmix/run_store.hpp"
#include "celladmix/tabular.hpp"
#include "test_framework.hpp"

#include <arrow/api.h>
#include <arrow/io/api.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/file_reader.h>

#include <nlohmann/json.hpp>

#include <zlib.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <new>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

using namespace celladmix;

namespace {

namespace fs = std::filesystem;

fs::path scratch_dir(const std::string& stem) {
  static int counter = 0;
  static const unsigned int tag = std::random_device{}();
  auto path = fs::temp_directory_path() / (stem + "_" + std::to_string(tag) + "_" + std::to_string(counter++));
  fs::remove_all(path);
  fs::create_directories(path);
  return path;
}

void ok(const arrow::Status& status) {
  if (!status.ok()) throw std::runtime_error(status.ToString());
}

template <class T>
T value_of(arrow::Result<T> result) {
  if (!result.ok()) throw std::runtime_error(result.status().ToString());
  return std::move(result).ValueOrDie();
}

bool throws_with(const std::function<void()>& f, const std::string& text) {
  try {
    f();
  } catch (const std::exception& error) {
    if (std::string(error.what()).find(text) != std::string::npos) return true;
    throw std::runtime_error("expected an error with \"" + text + "\", got: " + error.what());
  }
  return false;
}

using Position = std::tuple<double, double, double>;

// One row of the transcript file of the test bundle.
struct Row {
  std::string cell;      // "UNASSIGNED" for a molecule outside cells
  std::string feature;
  std::string category;  // codeword category
  float x = 0, y = 0, z = 0;
  float qv = 0;
  Position position() const { return {static_cast<double>(x), static_cast<double>(y), static_cast<double>(z)}; }
};

// Cells of three types on a 12 x 10 grid with 15 genes, five expressed per
// type, and admixed molecules of the other types; among them molecules
// outside cells, molecules of three control features (one that only its
// codeword category reveals) and quality values on both sides of 20. The
// rows are ordered by column of the grid, so that the row groups of the file
// cover different ranges of x.
struct Bundle {
  fs::path dir;
  std::vector<Row> rows;
  std::vector<std::string> cell_ids;
  std::vector<std::string> cell_types;
};

std::vector<Row> make_rows(std::vector<std::string>& cell_ids, std::vector<std::string>& cell_types) {
  const char* types[] = {"A", "B", "C"};
  std::mt19937 rng(17U);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<Row> rows;
  int idx = 0;
  for (int gx = 0; gx < 12; ++gx) {
    std::vector<Row> column;
    for (int gy = 0; gy < 10; ++gy, ++idx) {
      const int t = (gx + 2 * gy) % 3;
      const std::string cell = "cell" + std::to_string((idx * 37) % 120);
      cell_ids.push_back(cell);
      cell_types.push_back(types[t]);
      const int n_own = 25 + static_cast<int>(unit(rng) * 30);
      const int n_admix = static_cast<int>(unit(rng) * 8);
      for (int m = 0; m < n_own + n_admix; ++m) {
        const int type_of_gene = m < n_own ? t : (t + 1 + static_cast<int>(unit(rng) * 2)) % 3;
        Row row;
        row.cell = cell;
        row.feature = "G" + std::to_string(type_of_gene * 5 + static_cast<int>(unit(rng) * 5));
        row.category = "predesigned_gene";
        row.x = static_cast<float>(gx * 12.5 + unit(rng) * 11.0);
        row.y = static_cast<float>(gy * 12.5 + unit(rng) * 11.0);
        row.z = static_cast<float>(unit(rng) * 3.0);
        row.qv = static_cast<float>(8.0 + unit(rng) * 32.0);
        const double kind = unit(rng);
        if (kind < 0.10) {
          row.cell = "UNASSIGNED";
        } else if (kind < 0.13) {
          row.feature = "NegControlProbe_00042";
          row.category = "negative_control_probe";
        } else if (kind < 0.16) {
          row.feature = "UnassignedCodeword_0007";
          row.category = "unassigned_codeword";
        } else if (kind < 0.19) {
          row.feature = "Region7";  // a control by its codeword category alone
          row.category = "genomic_control";
        }
        column.push_back(row);
      }
    }
    std::shuffle(column.begin(), column.end(), rng);
    rows.insert(rows.end(), column.begin(), column.end());
  }
  return rows;
}

void write_transcripts_parquet(const fs::path& path, const std::vector<Row>& rows, std::int64_t row_group_size) {
  arrow::UInt64Builder transcript_id;
  arrow::StringBuilder cell_id, feature_name, category;
  arrow::FloatBuilder x, y, z, qv;
  for (std::size_t i = 0; i < rows.size(); ++i) {
    ok(transcript_id.Append(1000 + i));
    ok(cell_id.Append(rows[i].cell));
    ok(feature_name.Append(rows[i].feature));
    ok(category.Append(rows[i].category));
    ok(x.Append(rows[i].x));
    ok(y.Append(rows[i].y));
    ok(z.Append(rows[i].z));
    ok(qv.Append(rows[i].qv));
  }
  const auto table = arrow::Table::Make(
      arrow::schema({arrow::field("transcript_id", arrow::uint64()), arrow::field("cell_id", arrow::utf8()),
                     arrow::field("feature_name", arrow::utf8()), arrow::field("x_location", arrow::float32()),
                     arrow::field("y_location", arrow::float32()), arrow::field("z_location", arrow::float32()),
                     arrow::field("qv", arrow::float32()), arrow::field("codeword_category", arrow::utf8())}),
      {value_of(transcript_id.Finish()), value_of(cell_id.Finish()), value_of(feature_name.Finish()),
       value_of(x.Finish()), value_of(y.Finish()), value_of(z.Finish()), value_of(qv.Finish()),
       value_of(category.Finish())});
  auto sink = value_of(arrow::io::FileOutputStream::Open(path.string()));
  ok(parquet::arrow::WriteTable(*table, arrow::default_memory_pool(), sink, row_group_size));
  ok(sink->Close());
}

void write_cells_parquet(const fs::path& path, const std::vector<std::string>& ids,
                         const std::vector<std::string>& types) {
  arrow::StringBuilder cell_id, cell_type;
  arrow::DoubleBuilder cx, cy;
  for (std::size_t i = 0; i < ids.size(); ++i) {
    ok(cell_id.Append(ids[i]));
    ok(cell_type.Append(types[i]));
    ok(cx.Append(static_cast<double>(i / 10) * 12.5 + 5.5));
    ok(cy.Append(static_cast<double>(i % 10) * 12.5 + 5.5));
  }
  const auto table = arrow::Table::Make(
      arrow::schema({arrow::field("cell_id", arrow::utf8()), arrow::field("x_centroid", arrow::float64()),
                     arrow::field("y_centroid", arrow::float64()), arrow::field("cell_type", arrow::utf8())}),
      {value_of(cell_id.Finish()), value_of(cx.Finish()), value_of(cy.Finish()), value_of(cell_type.Finish())});
  auto sink = value_of(arrow::io::FileOutputStream::Open(path.string()));
  ok(parquet::arrow::WriteTable(*table, arrow::default_memory_pool(), sink, 1024));
  ok(sink->Close());
}

Bundle make_bundle(const std::string& stem) {
  Bundle b;
  b.dir = scratch_dir(stem);
  b.rows = make_rows(b.cell_ids, b.cell_types);
  std::ofstream(b.dir / "experiment.xenium") << "{\"run_name\": \"source rows\", \"pixel_size\": 0.2125}\n";
  write_transcripts_parquet(b.dir / "transcripts.parquet", b.rows, 300);
  write_cells_parquet(b.dir / "cells.parquet", b.cell_ids, b.cell_types);
  return b;
}

// Whether the store should hold a row: a gene, in a cell, with at least the
// minimum quality value and inside [xmin, xmax].
std::vector<bool> expected_in_store(const std::vector<Row>& rows, double min_qv, double xmin, double xmax) {
  std::vector<bool> out;
  for (const auto& row : rows) {
    out.push_back(row.cell != "UNASSIGNED" && row.category == "predesigned_gene" &&
                  (min_qv < 0.0 || row.qv >= min_qv) && row.x >= xmin && row.x <= xmax);
  }
  return out;
}

InputStoreManifest build_store(const Bundle& bundle, const fs::path& store_dir, double min_qv,
                               const std::vector<CropBox>& crops = {}) {
  XeniumLoadOptions load;
  load.min_qv = min_qv;
  load.crops = crops;
  InputStoreBuildOptions options;
  options.store_dir = store_dir.string();
  options.parquet_row_group_size = 512;
  return build_xenium_input_store(bundle.dir.string(), load, options);
}

// A copy of a store as an earlier build wrote it: without the record of the
// source rows and of the molecule file (and, when asked, of the content
// signatures of the source files).
fs::path store_without_source_rows(const fs::path& store_dir, const fs::path& copy, bool drop_signature = false) {
  fs::copy(store_dir, copy, fs::copy_options::recursive);
  fs::remove(copy / "source_rows.parquet");
  nlohmann::json manifest;
  std::ifstream(copy / "store.json") >> manifest;
  for (const char* key : {"has_source_rows", "n_source_rows", "molecule_source_file", "molecule_source_size",
                          "molecule_source_signature"}) {
    manifest.erase(key);
  }
  if (drop_signature) manifest.erase("source_signature");
  std::ofstream(copy / "store.json") << manifest.dump(2) << "\n";
  return copy;
}

void edit_manifest(const fs::path& store_dir, const std::function<void(nlohmann::json&)>& change) {
  nlohmann::json manifest;
  std::ifstream(store_dir / "store.json") >> manifest;
  change(manifest);
  std::ofstream(store_dir / "store.json") << manifest.dump(2) << "\n";
}

void edit_run_json(const fs::path& run_dir, const std::function<void(nlohmann::json&)>& change) {
  nlohmann::json manifest;
  std::ifstream(run_dir / "run.json") >> manifest;
  change(manifest);
  std::ofstream(run_dir / "run.json") << manifest.dump(2) << "\n";
}

std::shared_ptr<arrow::Table> read_table(const fs::path& path) {
  auto input = value_of(arrow::io::ReadableFile::Open(path.string()));
  parquet::arrow::FileReaderBuilder builder;
  ok(builder.Open(input));
  auto reader = value_of(builder.Build());
  std::shared_ptr<arrow::Table> table;
  ok(reader->ReadTable(&table));
  return value_of(table->CombineChunks());
}

std::vector<Position> molecule_positions(const fs::path& path) {
  const auto table = read_table(path);
  auto column = [&](const char* name) {
    return std::static_pointer_cast<arrow::DoubleArray>(table->GetColumnByName(name)->chunk(0));
  };
  const auto x = column("x");
  const auto y = column("y");
  const auto z = column("z");
  std::vector<Position> out;
  for (std::int64_t i = 0; i < table->num_rows(); ++i) out.emplace_back(x->Value(i), y->Value(i), z->Value(i));
  return out;
}

// The states a reader should return for the rows of the source file: 1 for
// positions the corrected run holds, 0 for the other positions the fit run
// holds, -1 for the rest.
std::vector<std::int8_t> expected_states(const std::vector<Position>& input, const fs::path& corrected_run,
                                         const fs::path& fit_run) {
  const auto kept_rows = molecule_positions(corrected_run / "molecules.parquet");
  const auto fit_rows = molecule_positions(fit_run / "molecules.parquet");
  const std::set<Position> kept(kept_rows.begin(), kept_rows.end());
  const std::set<Position> fitted(fit_rows.begin(), fit_rows.end());
  std::vector<std::int8_t> out;
  for (const auto& p : input) out.push_back(kept.count(p) ? 1 : (fitted.count(p) ? 0 : -1));
  return out;
}

BasicPipelineOptions fit_options() {
  BasicPipelineOptions options;
  options.ncv_k = 6;
  options.rank = 4;
  options.graph_k = 4;
  options.nmf_iterations = 40;
  options.nmf_train_max_rows = 400;
  options.seed = 5U;
  return options;
}

RunCorrectionOptions rules_for(const std::vector<int>& factors, const std::vector<std::string>& targets) {
  RunCorrectionOptions o;
  o.factors = factors;
  o.target_cell_types = targets;
  return o;
}

// An output directory with the input store of a bundle (no quality filter,
// no crops), a fit run and a correction of it.
struct Corrected {
  Bundle bundle;
  fs::path out;
  fs::path store;
  fs::path fit;
  fs::path correction;
  std::vector<Position> input;
};

const Corrected& corrected_fixture() {
  static Corrected fixture = [] {
    Corrected c;
    c.bundle = make_bundle("celladmix_source_rows_corrected");
    c.out = c.bundle.dir / "out";
    c.store = c.out / "input_store";
    c.fit = c.out / "runs" / "fit";
    c.correction = c.fit / "corrected" / "c1";
    build_store(c.bundle, c.store, -1.0);
    RunSourceInfo info;
    info.type = "xenium";
    info.path = (c.bundle.dir / "experiment.xenium").string();
    RunStorageOptions storage;
    storage.parquet_row_group_size = 300;
    run_basic_pipeline_store(c.store.string(), info, fit_options(), storage, c.fit.string());
    const auto result = correct_run(c.fit.string(), c.correction.string(), rules_for({0, 1, 2}, {"A", "B", "C"}));
    if (result.n_removed <= 0) throw std::runtime_error("the test correction removed nothing");
    for (const auto& row : c.bundle.rows) c.input.push_back(row.position());
    return c;
  }();
  return fixture;
}

}  // namespace

TEST_CASE("A Xenium store records the rows of the transcript file that it holds") {
  const auto bundle = make_bundle("celladmix_source_rows_store");
  // A quality filter and one crop that leaves out whole row groups of the
  // file (the rows are ordered by x).
  CropBox crop{"middle", 30.0, 110.0, -1.0, 1000.0};
  const auto manifest = build_store(bundle, bundle.dir / "store", 20.0, {crop});
  const auto expected = expected_in_store(bundle.rows, 20.0, 30.0, 110.0);
  REQUIRE(manifest.has_source_rows);
  REQUIRE_EQ(manifest.n_source_rows, static_cast<std::int64_t>(bundle.rows.size()));
  REQUIRE(fs::equivalent(manifest.molecule_source_file, bundle.dir / "transcripts.parquet"));
  REQUIRE_EQ(manifest.molecule_source_size, static_cast<std::uint64_t>(fs::file_size(bundle.dir / "transcripts.parquet")));
  REQUIRE_EQ(manifest.molecule_source_signature,
             input_file_content_signature((bundle.dir / "transcripts.parquet").string()));
  REQUIRE(fs::exists(bundle.dir / "store" / "source_rows.parquet"));
  const auto reread = read_input_store_manifest((bundle.dir / "store").string());
  REQUIRE(reread.has_source_rows);
  REQUIRE_EQ(reread.n_source_rows, manifest.n_source_rows);

  const auto rows = read_input_store_source_rows((bundle.dir / "store").string());
  REQUIRE_EQ(rows.origin, std::string("stored"));
  REQUIRE(rows.in_store == expected);
  REQUIRE_EQ(rows.n_source_rows, static_cast<std::int64_t>(bundle.rows.size()));
  REQUIRE_EQ(rows.n_molecules, static_cast<std::int64_t>(std::count(expected.begin(), expected.end(), true)));
  REQUIRE_GT(rows.n_molecules, std::int64_t(0));
  REQUIRE_LT(rows.n_molecules, rows.n_source_rows);
  REQUIRE_EQ(rows.source_name, std::string("transcripts.parquet"));
  REQUIRE_EQ(rows.source_size, manifest.molecule_source_size);
  REQUIRE_EQ(rows.source_signature, manifest.molecule_source_signature);

  // The p-th marked row is the molecule at position p of the input.
  const auto molecules = read_table(bundle.dir / "store" / "molecules.parquet");
  const auto obs = std::static_pointer_cast<arrow::Int64Array>(molecules->GetColumnByName("obs_id")->chunk(0));
  const auto stored = molecule_positions(bundle.dir / "store" / "molecules.parquet");
  std::vector<Position> by_position(stored.size());
  for (std::int64_t i = 0; i < obs->length(); ++i) by_position[static_cast<std::size_t>(obs->Value(i))] = stored[static_cast<std::size_t>(i)];
  std::size_t position = 0;
  for (std::size_t row = 0; row < bundle.rows.size(); ++row) {
    if (rows.in_store[row]) REQUIRE(by_position[position++] == bundle.rows[row].position());
  }

  // The description alone reads no rows.
  InputStoreSourceRowsOptions describe;
  describe.rows = false;
  const auto described = read_input_store_source_rows((bundle.dir / "store").string(), describe);
  REQUIRE(described.in_store.empty());
  REQUIRE_EQ(described.n_source_rows, rows.n_source_rows);
  REQUIRE_EQ(described.source_signature, rows.source_signature);
  fs::remove_all(bundle.dir);
}

TEST_CASE("The rows a store holds are derived from its recorded filters when it does not record them") {
  const auto bundle = make_bundle("celladmix_source_rows_replay");
  CropBox west{"west", -1.0, 60.0, -1.0, 1000.0};
  CropBox east{"east", 95.0, 1000.0, -1.0, 1000.0, 0.5, 2.5, true};
  build_store(bundle, bundle.dir / "store", 20.0, {west, east});
  const auto stored = read_input_store_source_rows((bundle.dir / "store").string());
  REQUIRE_EQ(stored.origin, std::string("stored"));
  REQUIRE_GT(stored.n_molecules, std::int64_t(0));

  for (const bool drop_signature : {false, true}) {
    const auto old_store = store_without_source_rows(
        bundle.dir / "store", bundle.dir / (drop_signature ? "old_store_b" : "old_store_a"), drop_signature);
    REQUIRE(!read_input_store_manifest(old_store.string()).has_source_rows);
    for (const int threads : {1, 3}) {
      InputStoreSourceRowsOptions options;
      options.num_threads = threads;
      const auto replayed = read_input_store_source_rows(old_store.string(), options);
      REQUIRE_EQ(replayed.origin, std::string("replayed"));
      REQUIRE(replayed.in_store == stored.in_store);
      REQUIRE_EQ(replayed.n_source_rows, stored.n_source_rows);
      REQUIRE_EQ(replayed.source_size, stored.source_size);
      REQUIRE_EQ(replayed.source_signature, stored.source_signature);
      REQUIRE(fs::equivalent(replayed.source_file, bundle.dir / "transcripts.parquet"));
    }
  }
  const auto old_store = bundle.dir / "old_store_b";

  // A store of half of the cells and some of the genes, and a store that
  // keeps the molecules outside cells: their recorded filters and gene lists
  // give the rows they hold as well.
  {
    XeniumLoadOptions load;
    std::set<std::string> cells;
    for (std::size_t i = 0; i < bundle.cell_ids.size(); i += 2) cells.insert(bundle.cell_ids[i]);
    load.cell_filter.assign(cells.begin(), cells.end());
    load.gene_filter = {"G0", "G1", "G5", "G6", "G7", "G11"};
    const std::set<std::string> genes(load.gene_filter.begin(), load.gene_filter.end());
    InputStoreBuildOptions options;
    options.store_dir = (bundle.dir / "part_store").string();
    build_xenium_input_store(bundle.dir.string(), load, options);
    std::vector<bool> expected;
    for (const auto& row : bundle.rows) {
      expected.push_back(cells.count(row.cell) > 0 && genes.count(row.feature) > 0 && row.category == "predesigned_gene");
    }
    REQUIRE(read_input_store_source_rows(options.store_dir).in_store == expected);
    const auto part_old = store_without_source_rows(options.store_dir, bundle.dir / "part_store_old", true);
    const auto replayed = read_input_store_source_rows(part_old.string());
    REQUIRE_EQ(replayed.origin, std::string("replayed"));
    REQUIRE(replayed.in_store == expected);

    XeniumLoadOptions with_unassigned;
    with_unassigned.keep_unassigned = true;
    options.store_dir = (bundle.dir / "unassigned_store").string();
    build_xenium_input_store(bundle.dir.string(), with_unassigned, options);
    std::vector<bool> expected_all;
    for (const auto& row : bundle.rows) expected_all.push_back(row.category == "predesigned_gene");
    REQUIRE(read_input_store_source_rows(options.store_dir).in_store == expected_all);
    const auto unassigned_old = store_without_source_rows(options.store_dir, bundle.dir / "unassigned_store_old", true);
    REQUIRE(read_input_store_source_rows(unassigned_old.string()).in_store == expected_all);
  }

  // A recorded filter that was not the one of the build: another number of rows.
  const auto other_filter = bundle.dir / "other_filter";
  fs::copy(old_store, other_filter, fs::copy_options::recursive);
  edit_manifest(other_filter, [](nlohmann::json& m) {
    auto filters = nlohmann::json::parse(m["filter_signature"].get<std::string>());
    filters["min_qv"] = 30.0;
    m["filter_signature"] = filters.dump();
  });
  REQUIRE(throws_with([&] { read_input_store_source_rows(other_filter.string()); }, "but the store holds"));

  // The same number of rows with other genes at the positions: two genes of
  // the store's list exchanged.
  const auto other_genes = bundle.dir / "other_genes";
  fs::copy(old_store, other_genes, fs::copy_options::recursive);
  {
    const auto genes = read_table(other_genes / "genes.parquet");
    const auto names = std::static_pointer_cast<arrow::StringArray>(genes->GetColumnByName("gene")->chunk(0));
    arrow::Int32Builder index;
    arrow::StringBuilder name;
    for (std::int64_t g = 0; g < names->length(); ++g) {
      ok(index.Append(static_cast<std::int32_t>(g)));
      ok(name.Append(names->GetString(g == 0 ? 1 : (g == 1 ? 0 : g))));
    }
    const auto table = arrow::Table::Make(
        arrow::schema({arrow::field("gene_idx", arrow::int32()), arrow::field("gene", arrow::utf8())}),
        {value_of(index.Finish()), value_of(name.Finish())});
    auto sink = value_of(arrow::io::FileOutputStream::Open((other_genes / "genes.parquet").string()));
    ok(parquet::arrow::WriteTable(*table, arrow::default_memory_pool(), sink, 1024));
    ok(sink->Close());
  }
  REQUIRE(throws_with([&] { read_input_store_source_rows(other_genes.string()); }, "not the same gene and cell"));

  // The bundle moved: the recorded path is gone and the file is given; a
  // file of another size is refused.
  const auto moved = bundle.dir / "moved_transcripts.parquet";
  fs::rename(bundle.dir / "transcripts.parquet", moved);
  REQUIRE(throws_with([&] { read_input_store_source_rows(old_store.string()); }, "pass source_file"));
  InputStoreSourceRowsOptions given;
  given.source_file = moved.string();
  const auto from_given = read_input_store_source_rows(old_store.string(), given);
  REQUIRE(from_given.in_store == stored.in_store);
  REQUIRE(fs::equivalent(from_given.source_file, moved));
  auto fewer = bundle.rows;
  fewer.pop_back();
  write_transcripts_parquet(bundle.dir / "fewer.parquet", fewer, 300);
  given.source_file = (bundle.dir / "fewer.parquet").string();
  REQUIRE(throws_with([&] { read_input_store_source_rows(old_store.string(), given); }, "not the same file"));
  // A store that records its rows needs no source file.
  REQUIRE(read_input_store_source_rows((bundle.dir / "store").string()).in_store == stored.in_store);
  fs::remove_all(bundle.dir);
}

TEST_CASE("Stores of delimited transcript files and of tabular molecule files record their source rows") {
  const auto dir = scratch_dir("celladmix_source_rows_text");
  std::vector<std::string> ids, types;
  const auto rows = make_rows(ids, types);

  // A Xenium bundle with a gzip-compressed delimited transcript file, with
  // an empty line that is not a row.
  const auto bundle = dir / "bundle";
  fs::create_directories(bundle);
  std::ofstream(bundle / "experiment.xenium") << "{\"run_name\": \"text\", \"pixel_size\": 0.2125}\n";
  {
    std::ostringstream text;
    text.precision(9);
    text << "transcript_id,cell_id,feature_name,x_location,y_location,z_location,qv,codeword_category\n";
    for (std::size_t i = 0; i < rows.size(); ++i) {
      if (i == 5) text << "\n";
      text << i << "," << rows[i].cell << "," << rows[i].feature << "," << rows[i].x << "," << rows[i].y << ","
           << rows[i].z << "," << rows[i].qv << "," << rows[i].category << "\n";
    }
    gzFile file = gzopen((bundle / "transcripts.csv.gz").string().c_str(), "wb");
    const std::string content = text.str();
    gzwrite(file, content.data(), static_cast<unsigned int>(content.size()));
    gzclose(file);
  }
  XeniumLoadOptions load;
  load.min_qv = 20.0;
  load.read_cells = false;
  InputStoreBuildOptions store_options;
  store_options.store_dir = (dir / "xenium_store").string();
  const auto xenium = build_xenium_input_store(bundle.string(), load, store_options);
  REQUIRE(xenium.has_source_rows);
  const auto expected = expected_in_store(rows, 20.0, -1.0, 1000.0);
  const auto xenium_rows = read_input_store_source_rows(store_options.store_dir);
  REQUIRE_EQ(xenium_rows.origin, std::string("stored"));
  REQUIRE_EQ(xenium_rows.source_name, std::string("transcripts.csv.gz"));
  REQUIRE(xenium_rows.in_store == expected);
  // Without the record the rows of a delimited file cannot be derived.
  const auto old_text = store_without_source_rows(dir / "xenium_store", dir / "xenium_store_old");
  REQUIRE(throws_with([&] { read_input_store_source_rows(old_text.string()); }, "only for a Parquet"));

  // A tabular molecule file in Parquet, read as a stream with a crop that
  // leaves out row groups, and the same file as delimited text.
  TabularSourceSpec source;
  source.x_col = "x_location";
  source.y_col = "y_location";
  source.z_col = "z_location";
  source.gene_col = "feature_name";
  source.cell_id_col = "cell_id";
  source.qv_col = "qv";
  TabularLoadOptions tabular;
  tabular.min_qv = 20.0;
  tabular.crops = {CropBox{"middle", 30.0, 110.0, -1.0, 1000.0}};
  std::vector<bool> expected_tabular;
  for (const auto& row : rows) {
    expected_tabular.push_back(row.cell != "UNASSIGNED" && row.qv >= 20.0 && row.x >= 30.0 && row.x <= 110.0);
  }
  write_transcripts_parquet(dir / "molecules.parquet", rows, 300);
  {
    std::ofstream text(dir / "molecules.csv");
    text.precision(9);
    text << "cell_id,feature_name,x_location,y_location,z_location,qv\n";
    for (const auto& row : rows) {
      text << row.cell << "," << row.feature << "," << row.x << "," << row.y << "," << row.z << "," << row.qv << "\n";
    }
  }
  for (const char* file : {"molecules.parquet", "molecules.csv"}) {
    source.molecules_path = (dir / file).string();
    store_options.store_dir = (dir / (std::string("store_") + file)).string();
    const auto manifest = build_tabular_input_store(source, tabular, store_options);
    REQUIRE(manifest.has_source_rows);
    REQUIRE_EQ(manifest.n_source_rows, static_cast<std::int64_t>(rows.size()));
    const auto got = read_input_store_source_rows(store_options.store_dir);
    REQUIRE(got.in_store == expected_tabular);
    REQUIRE_EQ(got.source_name, std::string(file));
  }
  // A tabular store without the record: its rows cannot be derived.
  const auto old_tabular = store_without_source_rows(dir / "store_molecules.parquet", dir / "store_tabular_old");
  REQUIRE(throws_with([&] { read_input_store_source_rows(old_tabular.string()); },
                      "only for a Xenium Parquet"));
  fs::remove_all(dir);
}

TEST_CASE("The states of a correction are read by row of the source file") {
  const auto& c = corrected_fixture();
  const auto expected = expected_states(c.input, c.correction, c.fit);
  // The store given: the states are read from the runs, not from the run's
  // removal file.
  CorrectionSourceRowsOptions from_runs;
  from_runs.input_store = c.store.string();
  const auto rows = read_correction_source_rows(c.correction.string(), from_runs);
  REQUIRE_EQ(rows.origin, std::string("runs"));
  REQUIRE(rows.has_states);
  REQUIRE(rows.state == expected);
  REQUIRE_EQ(rows.source_rows_origin, std::string("stored"));
  REQUIRE_EQ(rows.n_source_rows, static_cast<std::int64_t>(c.bundle.rows.size()));
  REQUIRE_EQ(rows.n_kept, static_cast<std::int64_t>(std::count(expected.begin(), expected.end(), std::int8_t(1))));
  REQUIRE_EQ(rows.n_removed, static_cast<std::int64_t>(std::count(expected.begin(), expected.end(), std::int8_t(0))));
  REQUIRE_EQ(rows.n_kept + rows.n_removed + rows.n_not_seen, rows.n_source_rows);
  REQUIRE_GT(rows.n_removed, std::int64_t(0));
  REQUIRE_GT(rows.n_not_seen, std::int64_t(0));
  REQUIRE_EQ(rows.chain_length, 2);
  REQUIRE_EQ(rows.correction_name, std::string("c1"));
  REQUIRE_EQ(rows.correction_id.size(), std::size_t(16));
  REQUIRE_EQ(rows.state_digest.size(), std::size_t(16));
  REQUIRE_EQ(rows.source_name, std::string("transcripts.parquet"));
  REQUIRE_EQ(rows.source_size, static_cast<std::uint64_t>(fs::file_size(c.bundle.dir / "transcripts.parquet")));
  REQUIRE_EQ(rows.source_signature, input_file_content_signature((c.bundle.dir / "transcripts.parquet").string()));
  REQUIRE(fs::equivalent(rows.input_store, c.store));

  // The rows the store holds carry, in order, the states by position in the input.
  const auto removal = read_correction_removal(c.correction.string());
  std::vector<std::int8_t> seen;
  const auto in_store = expected_in_store(c.bundle.rows, -1.0, -1.0, 1000.0);
  for (std::size_t row = 0; row < rows.state.size(); ++row) {
    if (in_store[row]) seen.push_back(rows.state[row]);
    if (!in_store[row]) REQUIRE_EQ(static_cast<int>(rows.state[row]), -1);
  }
  REQUIRE(seen == removal.state);
  // The identifier columns read on several threads give the same states.
  CorrectionRemovalOptions several;
  several.num_threads = 3;
  REQUIRE(read_correction_removal(c.correction.string(), several).state == removal.state);
  several.order = "store";
  CorrectionRemovalOptions by_store;
  by_store.order = "store";
  REQUIRE(read_correction_removal(c.correction.string(), several).state ==
          read_correction_removal(c.correction.string(), by_store).state);

  // The description: the same identity without the states.
  CorrectionSourceRowsOptions describe;
  describe.states = false;
  describe.input_store = c.store.string();
  const auto described = read_correction_source_rows(c.correction.string(), describe);
  REQUIRE(!described.has_states);
  REQUIRE(described.state.empty());
  REQUIRE_EQ(described.correction_id, rows.correction_id);
  REQUIRE_EQ(described.n_kept, std::int64_t(-1));
  REQUIRE_EQ(described.n_source_rows, rows.n_source_rows);
  REQUIRE_EQ(described.source_signature, rows.source_signature);

  // A store without the record of its rows gives the same states and the
  // same identity, by replaying its filters.
  const auto old_out = c.bundle.dir / "old_out";
  fs::create_directories(old_out / "runs");
  store_without_source_rows(c.store, old_out / "input_store", true);
  fs::copy(c.fit, old_out / "runs" / "fit", fs::copy_options::recursive);
  // (The copied fit run still records the store it was fitted on, which
  // exists, so the store of the copy is given.)
  CorrectionSourceRowsOptions threads;
  threads.num_threads = 2;
  threads.input_store = (old_out / "input_store").string();
  const auto replayed = read_correction_source_rows((old_out / "runs" / "fit" / "corrected" / "c1").string(), threads);
  REQUIRE_EQ(replayed.source_rows_origin, std::string("replayed"));
  REQUIRE(replayed.state == rows.state);
  REQUIRE_EQ(replayed.correction_id, rows.correction_id);
  REQUIRE_EQ(replayed.state_digest, rows.state_digest);
  REQUIRE_EQ(replayed.source_signature, rows.source_signature);
  describe.input_store = (old_out / "input_store").string();
  const auto described_old = read_correction_source_rows(
      (old_out / "runs" / "fit" / "corrected" / "c1").string(), describe);
  REQUIRE_EQ(described_old.n_source_rows, std::int64_t(-1));
  REQUIRE_EQ(described_old.source_size, rows.source_size);
  REQUIRE_EQ(described_old.correction_id, rows.correction_id);

  // A correction of a correction, and a fit on one crop of a store with two.
  const auto c2 = c.correction / "corrected" / "c2";
  correct_run(c.correction.string(), c2.string(), rules_for({3}, {"A"}));
  const auto chained = read_correction_source_rows(c2.string());
  REQUIRE_EQ(chained.chain_length, 3);
  REQUIRE(chained.state == expected_states(c.input, c2, c.fit));
  CorrectionSourceRowsOptions three;
  three.num_threads = 3;
  REQUIRE(read_correction_source_rows(c2.string(), three).state == chained.state);
  REQUIRE(chained.correction_id != rows.correction_id);

  const auto crop_store = c.bundle.dir / "crop_out" / "input_store";
  build_store(c.bundle, crop_store, -1.0,
              {CropBox{"right", 75.0, 1000.0, -1.0, 1000.0}, CropBox{"left", -1.0, 75.0, -1.0, 1000.0}});
  const auto left_fit = c.bundle.dir / "crop_out" / "runs" / "left_fit";
  RunSourceInfo info;
  info.type = "xenium";
  run_basic_pipeline_store(crop_store.string(), info, fit_options(), RunStorageOptions{}, left_fit.string(),
                           std::string("left"));
  const auto left_c1 = left_fit / "corrected" / "c1";
  correct_run(left_fit.string(), left_c1.string(), rules_for({0, 1}, {"A", "B"}));
  const auto left = read_correction_source_rows(left_c1.string());
  REQUIRE(left.state == expected_states(c.input, left_c1, left_fit));
  for (std::size_t row = 0; row < left.state.size(); ++row) {
    if (c.bundle.rows[row].x > 75.0) REQUIRE_EQ(static_cast<int>(left.state[row]), -1);
  }

  // Not a correction, and nothing at the path.
  REQUIRE(throws_with([&] { read_correction_source_rows(c.fit.string()); }, "not a corrected run"));
  REQUIRE(throws_with([&] { read_correction_source_rows((c.out / "absent").string()); }, "does not exist"));
}

TEST_CASE("Every correction writes its removal file into the corrected run's directory") {
  const auto& c = corrected_fixture();
  const auto dir = scratch_dir("celladmix_run_removal_file");
  CorrectionSourceRowsOptions from_runs;
  from_runs.input_store = c.store.string();
  auto states_from_runs = [&](const fs::path& run) {
    const auto rows = read_correction_source_rows(run.string(), from_runs);
    REQUIRE_EQ(rows.origin, std::string("runs"));
    return rows;
  };
  auto recorded = [](const fs::path& run) { return read_run_manifest(run.string()); };

  // correct_run: the file, its record in run.json, and the same states as
  // the runs give.
  const auto file = c.correction / "correction_removal.parquet";
  REQUIRE(fs::exists(file));
  REQUIRE(!fs::exists(file.string() + ".tmp"));
  REQUIRE(recorded(c.correction).removal_file_written);
  REQUIRE(recorded(c.correction).removal_file_reason.empty());
  const auto runs = states_from_runs(c.correction);
  const auto own = read_correction_source_rows(c.correction.string());
  REQUIRE_EQ(own.origin, std::string("file"));
  REQUIRE(fs::equivalent(own.path, file));
  REQUIRE(own.state == runs.state);
  REQUIRE_EQ(own.correction_id, runs.correction_id);
  REQUIRE_EQ(own.state_digest, runs.state_digest);
  REQUIRE_EQ(own.n_kept, runs.n_kept);
  CorrectionSourceRowsOptions describe;
  describe.states = false;
  const auto described = read_correction_source_rows(c.correction.string(), describe);
  REQUIRE_EQ(described.origin, std::string("file"));
  REQUIRE_EQ(described.n_removed, runs.n_removed);

  // write_corrected_run: the same, from a keep mask held in memory.
  const auto run_data = load_run_data(c.fit.string());
  std::vector<bool> keep(run_data.transcripts.size());
  for (std::size_t i = 0; i < keep.size(); ++i) keep[i] = i % 3 != 0;
  const auto masked = c.fit / "corrected" / "masked";
  const auto masked_manifest = write_corrected_run(masked.string(), c.fit.string(), run_data, keep);
  REQUIRE(masked_manifest.removal_file_written);
  REQUIRE(recorded(masked).removal_file_written);
  REQUIRE(read_correction_source_rows(masked.string()).state == states_from_runs(masked).state);
  REQUIRE_EQ(read_correction_source_rows(masked.string()).origin, std::string("file"));

  // Switched off: no file, and the file of an earlier correction of the
  // same name is removed.
  auto off = rules_for({1}, {"B"});
  off.removal_file = false;
  const auto result = correct_run(c.fit.string(), masked.string(), off);
  REQUIRE(!fs::exists(masked / "correction_removal.parquet"));
  REQUIRE(!result.manifest.removal_file_written);
  REQUIRE_EQ(result.manifest.removal_file_reason, std::string("not requested"));
  REQUIRE(!recorded(masked).removal_file_written);
  REQUIRE_EQ(recorded(masked).removal_file_reason, std::string("not requested"));
  REQUIRE_EQ(read_correction_source_rows(masked.string()).origin, std::string("runs"));
  correct_run(c.fit.string(), masked.string(), rules_for({1}, {"B"}));
  REQUIRE(fs::exists(masked / "correction_removal.parquet"));
  const auto masked_off = write_corrected_run(masked.string(), c.fit.string(), run_data, keep, false);
  REQUIRE(!fs::exists(masked / "correction_removal.parquet"));
  REQUIRE_EQ(masked_off.removal_file_reason, std::string("not requested"));

  // A store that does not record the rows of its source file: the
  // correction succeeds without a file (the copied run's file of the
  // original store is removed) and records why.
  const auto old_out = dir / "old_out";
  fs::create_directories(old_out / "runs");
  store_without_source_rows(c.store, old_out / "input_store");
  const auto old_fit = old_out / "runs" / "fit";
  fs::copy(c.fit, old_fit, fs::copy_options::recursive);
  edit_run_json(old_fit, [&](nlohmann::json& json) {
    for (auto& entry : json["source"]["files"]) {
      if (entry["role"] == "input_store_manifest") entry["path"] = (old_out / "input_store" / "store.json").string();
    }
  });
  REQUIRE(fs::exists(old_fit / "corrected" / "c1" / "correction_removal.parquet"));
  const auto old_result = correct_run(old_fit.string(), (old_fit / "corrected" / "c1").string(),
                                      rules_for({0, 1, 2}, {"A", "B", "C"}));
  REQUIRE_EQ(old_result.n_removed, runs.n_removed);
  REQUIRE(!fs::exists(old_fit / "corrected" / "c1" / "correction_removal.parquet"));
  REQUIRE(!old_result.manifest.removal_file_written);
  REQUIRE(old_result.manifest.removal_file_reason.find("does not record the rows") != std::string::npos);
  REQUIRE(recorded(old_fit / "corrected" / "c1").removal_file_reason.find("does not record the rows") !=
          std::string::npos);

  // A fit run whose store cannot be found: the correction succeeds and
  // records why there is no file.
  const auto lost_fit = dir / "lost_fit";
  fs::copy(c.fit, lost_fit, fs::copy_options::recursive);
  edit_run_json(lost_fit, [&](nlohmann::json& json) {
    for (auto& entry : json["source"]["files"]) {
      if (entry["role"] == "input_store_manifest") entry["path"] = (dir / "absent" / "store.json").string();
    }
  });
  const auto lost = correct_run(lost_fit.string(), (lost_fit / "corrected" / "c1").string(),
                                rules_for({0, 1, 2}, {"A", "B", "C"}));
  REQUIRE_EQ(lost.n_removed, runs.n_removed);
  REQUIRE(!lost.manifest.removal_file_written);
  REQUIRE(lost.manifest.removal_file_reason.rfind(kRemovalFileErrorPrefix, 0) == 0);
  REQUIRE(lost.manifest.removal_file_reason.find("was not found") != std::string::npos);
  REQUIRE(!fs::exists(lost_fit / "corrected" / "c1" / "correction_removal.parquet"));
  REQUIRE(!fs::exists(lost_fit / "corrected" / "c1" / "correction_removal.parquet.tmp"));

  // A damaged record of the source rows: the correction succeeds, its
  // reason starts with the prefix of errors, and a warning line says so.
  const auto damaged_out = dir / "damaged_out";
  fs::create_directories(damaged_out / "runs");
  fs::copy(c.store, damaged_out / "input_store", fs::copy_options::recursive);
  std::ofstream(damaged_out / "input_store" / "source_rows.parquet", std::ios::trunc) << "not a parquet file";
  const auto damaged_fit = damaged_out / "runs" / "fit";
  fs::copy(c.fit, damaged_fit, fs::copy_options::recursive);
  edit_run_json(damaged_fit, [&](nlohmann::json& json) {
    for (auto& entry : json["source"]["files"]) {
      if (entry["role"] == "input_store_manifest") {
        entry["path"] = (damaged_out / "input_store" / "store.json").string();
      }
    }
  });
  std::ostringstream warning_lines;
  auto* standard_error = std::cerr.rdbuf(warning_lines.rdbuf());
  auto damaged_rules = rules_for({0, 1, 2}, {"A", "B", "C"});
  damaged_rules.num_threads = 3;
  const auto damaged = correct_run(damaged_fit.string(), (damaged_fit / "corrected" / "c1").string(), damaged_rules);
  std::cerr.rdbuf(standard_error);
  REQUIRE_EQ(damaged.n_removed, runs.n_removed);
  REQUIRE(!damaged.manifest.removal_file_written);
  REQUIRE(damaged.manifest.removal_file_reason.rfind(kRemovalFileErrorPrefix, 0) == 0);
  REQUIRE(recorded(damaged_fit / "corrected" / "c1").removal_file_reason == damaged.manifest.removal_file_reason);
  REQUIRE(warning_lines.str().find("[WARNING] No removal file was written for corrected run") != std::string::npos);
  REQUIRE(warning_lines.str().find(damaged.manifest.removal_file_reason) != std::string::npos);
  REQUIRE(!fs::exists(damaged_fit / "corrected" / "c1" / "correction_removal.parquet"));
  REQUIRE(!fs::exists(damaged_fit / "corrected" / "c1" / "correction_removal.parquet.tmp"));

  // Memory exhaustion is stated with the number of threads.
  const auto out_of_memory = removal_file_error_reason(std::make_exception_ptr(std::bad_alloc()), 7);
  REQUIRE(out_of_memory.rfind(kRemovalFileErrorPrefix, 0) == 0);
  REQUIRE(out_of_memory.find("memory ran out") != std::string::npos);
  REQUIRE(out_of_memory.find("on 7 threads") != std::string::npos);
  REQUIRE_EQ(removal_file_error_reason(std::make_exception_ptr(std::runtime_error("disk full")), 2),
             std::string(kRemovalFileErrorPrefix) + "disk full");

  // A corrected run copied alone: its file answers with the same states.
  const auto alone = dir / "alone" / "c1";
  fs::create_directories(alone.parent_path());
  fs::copy(c.correction, alone, fs::copy_options::recursive);
  edit_run_json(alone, [&](nlohmann::json& json) { json["parent_run"] = (dir / "absent_fit").string(); });
  const auto alone_rows = read_correction_source_rows(alone.string());
  REQUIRE_EQ(alone_rows.origin, std::string("file"));
  REQUIRE(alone_rows.state == runs.state);
  REQUIRE_EQ(alone_rows.correction_id, runs.correction_id);

  // A file that does not describe the run is ignored: a different number of
  // kept molecules, or another correction_id while the runs can be found.
  correct_run(c.fit.string(), masked.string(), rules_for({1}, {"B"}));
  const auto other_file = c.fit / "corrected" / "masked" / "correction_removal.parquet";
  REQUIRE(read_correction_source_rows(other_file.string()).n_kept != runs.n_kept);
  fs::copy_file(other_file, alone / "correction_removal.parquet", fs::copy_options::overwrite_existing);
  REQUIRE(throws_with([&] { read_correction_source_rows(alone.string()); }, "was not found"));
  const auto copy = c.fit / "corrected" / "c1_copy";
  fs::copy(c.correction, copy, fs::copy_options::recursive);
  REQUIRE_EQ(read_correction_source_rows(copy.string()).origin, std::string("file"));
  fs::copy_file(other_file, copy / "correction_removal.parquet", fs::copy_options::overwrite_existing);
  const auto mismatched = read_correction_source_rows(copy.string());
  REQUIRE_EQ(mismatched.origin, std::string("runs"));
  REQUIRE(mismatched.state == runs.state);
  auto foreign = runs;
  foreign.correction_id = "0123456789abcdef";
  write_correction_removal_file(foreign, (copy / "correction_removal.parquet").string());
  REQUIRE_EQ(read_correction_source_rows(copy.string()).origin, std::string("runs"));
  fs::remove_all(copy);
  fs::remove_all(masked);
  fs::remove_all(dir);
}

TEST_CASE("A removal file carries the states of a correction without the runs and the store") {
  const auto& c = corrected_fixture();
  const auto rows = read_correction_source_rows(c.correction.string());
  const auto dir = scratch_dir("celladmix_removal_file");
  const auto file = dir / "carried" / "c1.removal.parquet";
  write_correction_removal_file(rows, file.string());
  REQUIRE(fs::exists(file));
  REQUIRE(!fs::exists(file.string() + ".tmp"));

  for (const int threads : {1, 4}) {
    CorrectionSourceRowsOptions options;
    options.num_threads = threads;
    const auto read = read_correction_source_rows(file.string(), options);
    REQUIRE_EQ(read.origin, std::string("file"));
    REQUIRE(fs::equivalent(read.path, file));
    REQUIRE(read.has_states);
    REQUIRE(read.state == rows.state);
    REQUIRE_EQ(read.correction_id, rows.correction_id);
    REQUIRE_EQ(read.correction_name, rows.correction_name);
    REQUIRE_EQ(read.corrected_run, rows.corrected_run);
    REQUIRE_EQ(read.fit_run, rows.fit_run);
    REQUIRE_EQ(read.input_store, rows.input_store);
    REQUIRE_EQ(read.chain_length, rows.chain_length);
    REQUIRE_EQ(read.source_rows_origin, rows.source_rows_origin);
    REQUIRE_EQ(read.source_file, rows.source_file);
    REQUIRE_EQ(read.source_name, rows.source_name);
    REQUIRE_EQ(read.source_size, rows.source_size);
    REQUIRE_EQ(read.source_signature, rows.source_signature);
    REQUIRE_EQ(read.n_source_rows, rows.n_source_rows);
    REQUIRE_EQ(read.n_kept, rows.n_kept);
    REQUIRE_EQ(read.n_removed, rows.n_removed);
    REQUIRE_EQ(read.n_not_seen, rows.n_not_seen);
    REQUIRE_EQ(read.state_digest, rows.state_digest);
  }

  // The description comes from the file's record alone, with the counts.
  CorrectionSourceRowsOptions describe;
  describe.states = false;
  const auto described = read_correction_source_rows(file.string(), describe);
  REQUIRE(!described.has_states);
  REQUIRE(described.state.empty());
  REQUIRE_EQ(described.n_kept, rows.n_kept);
  REQUIRE_EQ(described.n_not_seen, rows.n_not_seen);
  REQUIRE_EQ(described.state_digest, rows.state_digest);
  REQUIRE_EQ(described.correction_id, rows.correction_id);

  // The file is a Parquet table with one int8 column and one row per row of
  // the source file.
  const auto table = read_table(file);
  REQUIRE_EQ(table->num_columns(), 1);
  REQUIRE_EQ(table->num_rows(), rows.n_source_rows);
  REQUIRE(table->schema()->field(0)->name() == "state");
  REQUIRE(table->schema()->field(0)->type()->Equals(arrow::int8()));

  // A removal file written from one that was read is the same record.
  const auto read = read_correction_source_rows(file.string());
  write_correction_removal_file(read, (dir / "again.parquet").string());
  const auto again = read_correction_source_rows((dir / "again.parquet").string());
  REQUIRE(again.state == rows.state);
  REQUIRE_EQ(again.correction_id, rows.correction_id);

  // States that do not have the recorded digest, a Parquet file that is not
  // a removal file, a file that is not Parquet, and a result without states.
  // The writer records the counts and digest of the states it is given.
  auto changed = rows;
  changed.state[0] = changed.state[0] == 1 ? std::int8_t(0) : std::int8_t(1);
  changed.state_digest = "0000000000000000";
  write_correction_removal_file(changed, (dir / "changed.parquet").string());
  const auto changed_read = read_correction_source_rows((dir / "changed.parquet").string());
  REQUIRE(changed_read.state == changed.state);
  REQUIRE(changed_read.state_digest != rows.state_digest);
  REQUIRE(changed_read.n_kept != rows.n_kept);
  changed.state[1] = 7;
  REQUIRE(throws_with([&] { write_correction_removal_file(changed, (dir / "invalid.parquet").string()); },
                      "the states are 1, 0 and -1"));
  // A file whose states are not those of its record: the states of the
  // changed file under the record of the first.
  {
    const auto good = read_table(file);
    const auto other = read_table(dir / "changed.parquet");
    const auto damaged = arrow::Table::Make(good->schema(), {other->column(0)});
    auto sink = value_of(arrow::io::FileOutputStream::Open((dir / "damaged.parquet").string()));
    ok(parquet::arrow::WriteTable(*damaged, arrow::default_memory_pool(), sink, 1 << 20,
                                  parquet::default_writer_properties(),
                                  parquet::ArrowWriterProperties::Builder().store_schema()->build()));
    ok(sink->Close());
  }
  REQUIRE(throws_with([&] { read_correction_source_rows((dir / "damaged.parquet").string()); }, "damaged"));
  REQUIRE(throws_with([&] { read_correction_source_rows((c.store / "genes.parquet").string()); },
                      "not a removal file"));
  std::ofstream(dir / "text.txt") << "not a table\n";
  REQUIRE(throws_with([&] { read_correction_source_rows((dir / "text.txt").string()); },
                      "neither a corrected run directory nor a removal file"));
  REQUIRE(throws_with([&] { write_correction_removal_file(described, (dir / "none.parquet").string()); },
                      "needs the states"));
  fs::remove_all(dir);
  fs::remove_all(c.bundle.dir);
}

TEST_CASE("A Xenium store is the same on any number of threads") {
  const auto file_bytes = [](const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  };
  const std::vector<std::string> files = {
      "genes.parquet", "cells.parquet", "cell_gene_counts.parquet", "molecules.parquet",
      "cell_offsets.parquet", "source_rows.parquet"};
  // The bundle of the tests above (transcripts in row groups of 300 rows:
  // cells and genes first occur in different row groups), and bundles whose
  // transcript file holds cell ids that are numbers, nucleus_distance, and
  // overlaps_nucleus as a number, as text, and as a dictionary of text; and
  // one that marks the control features with is_gene instead of
  // codeword_category.
  const auto plain = make_bundle("celladmix_store_threads");
  enum class Form { number, text, dictionary, is_gene };
  const auto nucleus_bundle = [](const std::string& stem, Form form) {
    auto bundle = make_bundle(stem);
    arrow::UInt64Builder transcript_id;
    arrow::Int32Builder cell_id;
    arrow::StringBuilder feature_name, category, overlaps_text;
    arrow::FloatBuilder x, y, z, qv, distance;
    arrow::UInt8Builder overlaps;
    arrow::BooleanBuilder is_gene;
    arrow::Int32Builder overlaps_index;   // into the dictionary {"0", "1", "false", "true"}
    const auto& rows = bundle.rows;
    for (std::size_t i = 0; i < rows.size(); ++i) {
      ok(transcript_id.Append(1000 + i));
      ok(cell_id.Append(rows[i].cell == "UNASSIGNED" ? -1 : std::stoi(rows[i].cell.substr(4)) + 1));
      ok(feature_name.Append(rows[i].feature));
      ok(category.Append(rows[i].category));
      ok(is_gene.Append(rows[i].category == "predesigned_gene"));
      ok(x.Append(rows[i].x));
      ok(y.Append(rows[i].y));
      ok(z.Append(rows[i].z));
      ok(qv.Append(rows[i].qv));
      // the same states in every form: missing, inside (1) or outside (0)
      if (i % 17 == 0) {
        ok(overlaps.AppendNull());
        ok(overlaps_text.AppendNull());
        ok(overlaps_index.AppendNull());
      } else {
        const bool inside = i % 3 == 0;
        ok(overlaps.Append(static_cast<std::uint8_t>(inside ? 1 : 0)));
        ok(overlaps_text.Append(inside ? (i % 2 == 0 ? "1" : "true") : (i % 2 == 0 ? "0" : "false")));
        ok(overlaps_index.Append(inside ? (i % 2 == 0 ? 1 : 3) : (i % 2 == 0 ? 0 : 2)));
      }
      ok(distance.Append(static_cast<float>((i % 50) * 0.25)));
    }
    std::shared_ptr<arrow::Array> overlaps_array;
    if (form == Form::text) {
      overlaps_array = value_of(overlaps_text.Finish());
    } else if (form == Form::dictionary) {
      arrow::StringBuilder words;
      for (const char* word : {"0", "1", "false", "true"}) ok(words.Append(word));
      overlaps_array = value_of(arrow::DictionaryArray::FromArrays(
          arrow::dictionary(arrow::int32(), arrow::utf8()), value_of(overlaps_index.Finish()),
          value_of(words.Finish())));
    } else {
      overlaps_array = value_of(overlaps.Finish());
    }
    std::vector<std::shared_ptr<arrow::Field>> fields = {
        arrow::field("transcript_id", arrow::uint64()), arrow::field("cell_id", arrow::int32()),
        arrow::field("feature_name", arrow::utf8()), arrow::field("x_location", arrow::float32()),
        arrow::field("y_location", arrow::float32()), arrow::field("z_location", arrow::float32()),
        arrow::field("qv", arrow::float32()),
        form == Form::is_gene ? arrow::field("is_gene", arrow::boolean()) : arrow::field("codeword_category", arrow::utf8()),
        arrow::field("overlaps_nucleus", overlaps_array->type()), arrow::field("nucleus_distance", arrow::float32())};
    const auto table = arrow::Table::Make(
        arrow::schema(fields),
        {value_of(transcript_id.Finish()), value_of(cell_id.Finish()), value_of(feature_name.Finish()),
         value_of(x.Finish()), value_of(y.Finish()), value_of(z.Finish()), value_of(qv.Finish()),
         form == Form::is_gene ? value_of(is_gene.Finish()) : value_of(category.Finish()), overlaps_array,
         value_of(distance.Finish())});
    auto sink = value_of(arrow::io::FileOutputStream::Open((bundle.dir / "transcripts.parquet").string()));
    ok(parquet::arrow::WriteTable(*table, arrow::default_memory_pool(), sink, 257, parquet::default_writer_properties(),
                                  parquet::ArrowWriterProperties::Builder().store_schema()->build()));
    ok(sink->Close());
    fs::remove(bundle.dir / "cells.parquet");
    return bundle;
  };
  const auto with_nucleus = nucleus_bundle("celladmix_store_threads_nucleus", Form::number);
  const auto nucleus_text = nucleus_bundle("celladmix_store_threads_nucleus_text", Form::text);
  const auto nucleus_dictionary = nucleus_bundle("celladmix_store_threads_nucleus_dictionary", Form::dictionary);
  const auto by_is_gene = nucleus_bundle("celladmix_store_threads_is_gene", Form::is_gene);
  struct Variant {
    const Bundle* bundle;
    double min_qv;
    std::vector<CropBox> crops;
    std::vector<std::string> cell_filter;
    bool keep_unassigned;
  };
  CropBox left;
  left.crop_id = "left";
  left.xmin = 0.0; left.xmax = 60.0; left.ymin = 0.0; left.ymax = 200.0;
  CropBox right;
  right.crop_id = "right";
  right.xmin = 80.0; right.xmax = 130.0; right.ymin = 0.0; right.ymax = 200.0;
  std::vector<std::string> some_cells;
  for (int c = 0; c < 120; c += 3) some_cells.push_back("cell" + std::to_string(c));
  const std::vector<Variant> variants = {
      {&plain, -1.0, {}, {}, false},
      {&plain, 20.0, {left, right}, {}, false},
      {&plain, -1.0, {}, some_cells, false},
      {&plain, 12.0, {}, {}, true},
      {&with_nucleus, -1.0, {}, {}, false},
      {&with_nucleus, 15.0, {right}, {}, false},
      {&nucleus_text, -1.0, {}, {}, false},
      {&nucleus_dictionary, -1.0, {}, {}, false},
      {&nucleus_dictionary, 15.0, {right}, {}, false},
      {&by_is_gene, -1.0, {}, {}, false},
  };
  // The store files of the first thread count of each variant.
  std::vector<std::vector<std::string>> first_of_variant;
  int v = 0;
  for (const auto& variant : variants) {
    std::vector<std::string> first;
    std::size_t n_molecules = 0;
    for (const int threads : {1, 2, 3, 8}) {
      const auto dir = scratch_dir("celladmix_store_threads_" + std::to_string(v) + "_" + std::to_string(threads));
      XeniumLoadOptions load;
      load.min_qv = variant.min_qv;
      load.crops = variant.crops;
      load.cell_filter = variant.cell_filter;
      load.keep_unassigned = variant.keep_unassigned;
      int progress_lines = 0;
      load.progress = [&](const std::string&, double) { ++progress_lines; };
      InputStoreBuildOptions options;
      options.store_dir = (dir / "input_store").string();
      options.parquet_row_group_size = 512;
      options.num_threads = threads;
      const auto manifest = build_xenium_input_store(variant.bundle->dir.string(), load, options);
      REQUIRE(progress_lines > 2);
      std::vector<std::string> bytes;
      for (const auto& name : files) bytes.push_back(file_bytes(dir / "input_store" / name));
      if (threads == 1) {
        first = bytes;
        n_molecules = manifest.n_molecules;
        REQUIRE(n_molecules > 500);
        REQUIRE(manifest.has_overlaps_nucleus == (variant.bundle != &plain));
        // Without filters the store holds enough molecules for the counting
        // sort by cell to run in parts on several threads (1,024 molecules
        // per part at least).
        if (variant.min_qv < 0.0 && variant.crops.empty() && variant.cell_filter.empty()) {
          REQUIRE(n_molecules >= 2 * 1024);
        }
      } else {
        REQUIRE(manifest.n_molecules == n_molecules);
        for (std::size_t i = 0; i < files.size(); ++i) {
          if (bytes[i] != first[i]) std::cerr << "  [differs between thread counts] variant " << v << " " << files[i] << "\n";
          REQUIRE(bytes[i] == first[i]);
        }
      }
      fs::remove_all(dir);
    }
    first_of_variant.push_back(first);
    ++v;
  }
  // overlaps_nucleus as a number, as text and as a dictionary of text gives
  // the same store; so do the control features marked by is_gene and by
  // codeword_category (molecules and counts).
  for (std::size_t i = 0; i < files.size(); ++i) {
    REQUIRE(first_of_variant[6][i] == first_of_variant[4][i]);
    REQUIRE(first_of_variant[7][i] == first_of_variant[4][i]);
    REQUIRE(first_of_variant[8][i] == first_of_variant[5][i]);
  }
  for (const std::size_t i : {std::size_t(2), std::size_t(4)}) {   // counts and cell offsets
    REQUIRE(first_of_variant[9][i] == first_of_variant[4][i]);
  }
  // The stores hold what the rows say: the first variant against the rows.
  {
    const auto dir = scratch_dir("celladmix_store_threads_check");
    XeniumLoadOptions load;
    InputStoreBuildOptions options;
    options.store_dir = (dir / "input_store").string();
    options.num_threads = 4;
    build_xenium_input_store(plain.dir.string(), load, options);
    const auto data = load_input_store_data(options.store_dir);
    const auto want = expected_in_store(plain.rows, -1.0, -1e9, 1e9);
    // molecules in the order of the file get their obs_id in that order,
    // cells and genes their index at their first molecule
    std::vector<std::string> cells, genes;
    std::size_t kept = 0;
    for (std::size_t i = 0; i < plain.rows.size(); ++i) {
      if (!want[i]) continue;
      ++kept;
      if (std::find(cells.begin(), cells.end(), plain.rows[i].cell) == cells.end()) cells.push_back(plain.rows[i].cell);
      if (std::find(genes.begin(), genes.end(), plain.rows[i].feature) == genes.end()) genes.push_back(plain.rows[i].feature);
    }
    REQUIRE(data.transcripts.size() == kept);
    REQUIRE(data.cells.cell_ids == cells);
    REQUIRE(data.transcripts.genes == genes);
    fs::remove_all(dir);
  }
  for (const auto* bundle : {&plain, &with_nucleus, &nucleus_text, &nucleus_dictionary, &by_is_gene}) {
    fs::remove_all(bundle->dir);
  }
}

