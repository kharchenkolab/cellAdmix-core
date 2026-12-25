// correct_run against the in-memory correction it replaces: the reference
// below is the earlier binding code (load_run_data, one pass per rule,
// limit_removal on string tables, write_corrected_run), kept here verbatim
// so that every output file of both paths can be compared.

#include "celladmix/cell_gene_counts.hpp"
#include "celladmix/count_removal.hpp"
#include "celladmix/input_store.hpp"
#include "celladmix/pipeline.hpp"
#include "celladmix/pipeline_store.hpp"
#include "celladmix/run_store.hpp"
#include "celladmix/simulation.hpp"
#include "celladmix/tabular.hpp"
#include "test_framework.hpp"

#include <arrow/api.h>
#include <arrow/io/api.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/file_reader.h>

#if defined(__linux__)
#include <sys/resource.h>
#endif

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>

using namespace celladmix;

namespace {

// ---- Reference: the previous implementation ----

std::string ref_molecule_cell(const TranscriptTable& t, std::size_t i) {
  if (!t.cell_index.empty() && t.cell_index[i] >= 0 &&
      static_cast<std::size_t>(t.cell_index[i]) < t.cells.size()) {
    return t.cells[static_cast<std::size_t>(t.cell_index[i])];
  }
  return t.orig_cell_id[i];
}

std::string ref_molecule_gene(const TranscriptTable& t, std::size_t i) {
  if (!t.gene_key.empty()) return t.gene_key[i];
  return t.genes[static_cast<std::size_t>(t.gene_index[i])];
}

std::vector<double> ref_molecule_amounts(const TranscriptTable& t, const CountRemoval& a,
                                         std::vector<std::int64_t>& key_of) {
  std::unordered_map<std::string, int> cell_code;
  std::unordered_map<std::string, int> gene_code;
  for (const auto& c : a.cell_ids) cell_code.emplace(c, static_cast<int>(cell_code.size()));
  for (const auto& g : a.genes) gene_code.emplace(g, static_cast<int>(gene_code.size()));
  const std::int64_t n_genes = static_cast<std::int64_t>(gene_code.size());
  std::unordered_map<std::int64_t, double> amount_of;
  amount_of.reserve(a.amounts.size() * 2);
  for (std::size_t r = 0; r < a.amounts.size(); ++r) {
    const std::int64_t key = static_cast<std::int64_t>(cell_code[a.cell_ids[r]]) * n_genes +
        gene_code[a.genes[r]];
    amount_of[key] += std::max(a.amounts[r], 0.0);
  }
  const std::size_t n = t.size();
  std::vector<double> out(n, -1.0);
  key_of.assign(n, -1);
  for (std::size_t i = 0; i < n; ++i) {
    const auto c = cell_code.find(ref_molecule_cell(t, i));
    if (c == cell_code.end()) continue;
    const auto g = gene_code.find(ref_molecule_gene(t, i));
    if (g == gene_code.end()) continue;
    const std::int64_t key = static_cast<std::int64_t>(c->second) * n_genes + g->second;
    const auto found = amount_of.find(key);
    if (found == amount_of.end()) continue;
    out[i] = found->second;
    key_of[i] = key;
  }
  return out;
}

std::int64_t ref_rounded(double amount, std::mt19937_64& rng) {
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  const double base = std::floor(amount);
  return static_cast<std::int64_t>(base) + (unit(rng) < amount - base ? 1 : 0);
}

CountRemovalResult ref_limit_removal(const TranscriptTable& transcripts,
                                     const std::vector<int>& votes,
                                     const std::vector<bool>& keep_mask,
                                     const CountRemoval& amounts,
                                     double scale,
                                     unsigned int seed) {
  const std::size_t n = transcripts.size();
  std::vector<std::int64_t> key_of;
  const auto amount = ref_molecule_amounts(transcripts, amounts, key_of);
  CountRemovalResult result;
  result.keep_mask = keep_mask;
  std::vector<char> removed(n, 0);
  for (std::size_t i = 0; i < n; ++i) removed[i] = keep_mask[i] ? 0 : 1;
  std::unordered_map<std::string, std::int64_t> extra_key;
  for (std::size_t i = 0; i < n; ++i) {
    if (removed[i] && key_of[i] < 0) {
      const std::string k = ref_molecule_cell(transcripts, i) + '\t' + ref_molecule_gene(transcripts, i);
      const auto it = extra_key.emplace(k, -2 - static_cast<std::int64_t>(extra_key.size())).first;
      key_of[i] = it->second;
    }
  }
  std::mt19937_64 rng(seed);
  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::shuffle(order.begin(), order.end(), rng);
  std::unordered_map<std::int64_t, std::vector<std::size_t>> groups;
  for (const std::size_t i : order) {
    if (removed[i]) groups[key_of[i]].push_back(i);
  }
  for (auto& [key, idx] : groups) {
    double a = 0.0;
    if (key >= 0) a = amount[idx.front()] * scale;
    const std::int64_t limit = key >= 0 ? ref_rounded(a, rng) : 0;
    result.amount_molecules += a;
    result.limit_molecules += limit;
    if (static_cast<std::int64_t>(idx.size()) <= limit) continue;
    if (!votes.empty()) {
      std::stable_sort(idx.begin(), idx.end(), [&](std::size_t x, std::size_t y) {
        return votes[x] > votes[y];
      });
    }
    for (std::size_t r = static_cast<std::size_t>(std::max<std::int64_t>(limit, 0)); r < idx.size(); ++r) {
      result.keep_mask[idx[r]] = true;
      ++result.restored;
    }
  }
  for (std::size_t i = 0; i < n; ++i) result.removed += result.keep_mask[i] ? 0 : 1;
  return result;
}

struct RefOutcome {
  std::int64_t n_removed = 0;
  int n_members = 0;
  std::vector<std::int64_t> vote_histogram;
  double amount = 0.0;
  std::int64_t cap = 0;
  std::int64_t restored = 0;
};

// The earlier binding logic. python_semantics selects the Python binding's
// annotation handling (annotation applied to the molecule-level cell types)
// over the R binding's (annotation applied to cells and rule matching).
RefOutcome reference_correct(
    const std::string& run_path,
    const std::string& out_dir,
    const RunCorrectionOptions& o,
    bool python_semantics) {
  auto run_data = load_run_data(run_path);
  std::unordered_map<std::string, std::string> mapping;
  for (std::size_t i = 0; i < o.annotation_cell_ids.size(); ++i) {
    if (!o.annotation_cell_ids[i].empty() && !o.annotation_labels[i].empty()) {
      mapping.emplace(o.annotation_cell_ids[i], o.annotation_labels[i]);
    }
  }
  std::vector<std::string> transcript_cell_types;  // R: override per molecule
  if (!mapping.empty()) {
    run_data.cells.cell_types.assign(run_data.cells.cell_ids.size(), "");
    for (std::size_t i = 0; i < run_data.cells.cell_ids.size(); ++i) {
      const auto found = mapping.find(run_data.cells.cell_ids[i]);
      if (found != mapping.end()) run_data.cells.cell_types[i] = found->second;
    }
    std::vector<std::string> per_molecule(run_data.transcripts.size(), "");
    for (std::size_t i = 0; i < run_data.transcripts.size(); ++i) {
      std::string cell_id = run_data.transcripts.orig_cell_id[i];
      if (!run_data.transcripts.cell_index.empty() && run_data.transcripts.cell_index[i] >= 0 &&
          static_cast<std::size_t>(run_data.transcripts.cell_index[i]) < run_data.transcripts.cells.size()) {
        cell_id = run_data.transcripts.cells[static_cast<std::size_t>(run_data.transcripts.cell_index[i])];
      }
      const auto found = mapping.find(cell_id);
      if (found != mapping.end()) per_molecule[i] = found->second;
    }
    if (python_semantics) {
      run_data.transcripts.cell_types = std::move(per_molecule);
    } else {
      transcript_cell_types = std::move(per_molecule);
    }
  }

  const int min_votes = std::max(1, o.min_votes);
  std::map<int, std::vector<std::size_t>> rules_by_member;
  for (std::size_t rule = 0; rule < o.factors.size(); ++rule) {
    rules_by_member[o.rule_members.empty() ? -1 : o.rule_members[rule]].push_back(rule);
  }
  auto mark_rule_removed = [&](const std::vector<int>& labels, std::size_t rule, std::vector<bool>& removed) {
    const int factor = o.factors[rule];
    const std::vector<std::string>* types = nullptr;
    if (!transcript_cell_types.empty()) {
      types = &transcript_cell_types;
    } else if (python_semantics && run_data.transcripts.cell_types.size() == run_data.transcripts.size()) {
      types = &run_data.transcripts.cell_types;
    }
    if (types != nullptr) {
      for (std::size_t i = 0; i < run_data.transcripts.size(); ++i) {
        if (labels[i] == factor && (*types)[i] == o.target_cell_types[rule]) removed[i] = true;
      }
    } else {
      const auto rule_keep = apply_removal_rule(run_data.transcripts, labels, factor, o.target_cell_types[rule]);
      for (std::size_t i = 0; i < rule_keep.size(); ++i) {
        if (!rule_keep[i]) removed[i] = true;
      }
    }
  };
  std::vector<int> votes(run_data.transcripts.size(), 0);
  for (const auto& [member, rule_ids] : rules_by_member) {
    std::vector<int> member_label_vec;
    const std::vector<int>* labels_ptr = &run_data.labels;
    if (member >= 0) {
      const auto member_labels = load_ensemble_member_labels(run_path, member);
      member_label_vec.resize(run_data.transcripts.size());
      for (std::size_t i = 0; i < run_data.transcripts.size(); ++i) {
        member_label_vec[i] = member_labels.label_for(run_data.obs_ids[i]);
      }
      labels_ptr = &member_label_vec;
    }
    std::vector<bool> removed(run_data.transcripts.size(), false);
    for (const auto rule : rule_ids) mark_rule_removed(*labels_ptr, rule, removed);
    for (std::size_t i = 0; i < removed.size(); ++i) {
      if (removed[i]) votes[i] += 1;
    }
  }
  RefOutcome out;
  out.n_members = static_cast<int>(rules_by_member.size());
  std::vector<bool> keep_mask(run_data.transcripts.size(), true);
  for (std::size_t i = 0; i < keep_mask.size(); ++i) keep_mask[i] = votes[i] < min_votes;
  if (o.limit) {
    const CountRemoval amounts{o.limit_cell_ids, o.limit_genes, o.limit_amounts};
    auto limit = ref_limit_removal(run_data.transcripts, votes, keep_mask, amounts, o.limit_scale, o.limit_seed);
    keep_mask = std::move(limit.keep_mask);
    out.amount = limit.amount_molecules;
    out.cap = limit.limit_molecules;
    out.restored = limit.restored;
  }
  write_corrected_run(out_dir, run_path, run_data, keep_mask);
  for (const bool k : keep_mask) out.n_removed += k ? 0 : 1;
  out.vote_histogram.assign(static_cast<std::size_t>(out.n_members), 0);
  for (const int v : votes) {
    if (v > 0 && v <= out.n_members) out.vote_histogram[static_cast<std::size_t>(v - 1)] += 1;
  }
  return out;
}

// ---- Comparison helpers ----

std::filesystem::path fresh_dir(const std::string& stem) {
  static int counter = 0;
  static const unsigned int tag = std::random_device{}();
  auto path = std::filesystem::temp_directory_path() /
      (stem + "_" + std::to_string(tag) + "_" + std::to_string(counter++));
  std::filesystem::remove_all(path);
  std::filesystem::create_directories(path);
  return path;
}

std::string read_file(const std::filesystem::path& path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream s;
  s << in.rdbuf();
  return s.str();
}

std::shared_ptr<arrow::Table> read_table(const std::filesystem::path& path, int* row_groups) {
  auto input = arrow::io::ReadableFile::Open(path.string()).ValueOrDie();
  parquet::arrow::FileReaderBuilder builder;
  if (!builder.Open(input).ok()) throw std::runtime_error("open " + path.string());
  auto reader = builder.Build().ValueOrDie();
  *row_groups = reader->num_row_groups();
  std::shared_ptr<arrow::Table> table;
  if (!reader->ReadTable(&table).ok()) throw std::runtime_error("read " + path.string());
  return table->CombineChunks().ValueOrDie();
}

// Every file of the two corrected runs agrees: parquet tables equal in schema,
// values and row groups (and byte for byte), the manifest equal up to the
// run's own directory.
bool same_outputs(const std::filesystem::path& a, const std::filesystem::path& b) {
  bool ok = true;
  for (const char* name : {"cells.parquet", "molecules.parquet", "correction_summary.parquet",
                           "factors.parquet", "training_rows.parquet"}) {
    const bool ea = std::filesystem::exists(a / name);
    const bool eb = std::filesystem::exists(b / name);
    if (ea != eb) {
      std::cerr << "    presence differs: " << name << "\n";
      ok = false;
      continue;
    }
    if (!ea) continue;
    int rga = 0;
    int rgb = 0;
    const auto ta = read_table(a / name, &rga);
    const auto tb = read_table(b / name, &rgb);
    if (!ta->Equals(*tb, /*check_metadata=*/true) || rga != rgb) {
      std::cerr << "    table differs: " << name << " rows " << ta->num_rows() << " vs " << tb->num_rows()
                << ", row groups " << rga << " vs " << rgb << "\n";
      ok = false;
    }
    if (read_file(a / name) != read_file(b / name)) {
      std::cerr << "    bytes differ: " << name << "\n";
      ok = false;
    }
  }
  std::string ja = read_file(a / "run.json");
  const std::string jb = read_file(b / "run.json");
  const std::string root_a = std::filesystem::absolute(a).string();
  const std::string root_b = std::filesystem::absolute(b).string();
  for (std::size_t pos = ja.find(root_a); pos != std::string::npos; pos = ja.find(root_a, pos + root_b.size())) {
    ja.replace(pos, root_a.size(), root_b);
  }
  if (ja != jb) {
    std::cerr << "    run.json differs\n";
    ok = false;
  }
  for (const auto& entry : std::filesystem::directory_iterator(a)) {
    if (!std::filesystem::exists(b / entry.path().filename())) {
      std::cerr << "    missing in new output: " << entry.path().filename() << "\n";
      ok = false;
    }
  }
  for (const auto& entry : std::filesystem::directory_iterator(b)) {
    if (!std::filesystem::exists(a / entry.path().filename())) {
      std::cerr << "    extra in new output: " << entry.path().filename() << "\n";
      ok = false;
    }
  }
  return ok;
}

// Run both paths on one parent run and compare outputs and counts.
bool check_case(const std::string& label, const std::filesystem::path& run, const RunCorrectionOptions& o,
                bool python_semantics, std::int64_t* removed_out = nullptr) {
  const auto root = fresh_dir("celladmix_correction_case");
  const auto old_dir = root / "old";
  const auto new_dir = root / "new";
  const auto ref = reference_correct(run.string(), old_dir.string(), o, python_semantics);
  RunCorrectionOptions options = o;
  options.annotation_sets_molecule_types = python_semantics;
  // The correction on one thread and on several: each gives the files of
  // the in-memory correction.
  bool ok = true;
  RunCorrectionResult got;
  for (const int threads : {1, 3, 8}) {
    std::filesystem::remove_all(new_dir);
    options.num_threads = threads;
    got = correct_run(run.string(), new_dir.string(), options);
    ok = ok && same_outputs(old_dir, new_dir);
    ok = ok && got.n_removed == ref.n_removed && got.n_members == ref.n_members &&
        got.vote_histogram == ref.vote_histogram;
    if (o.limit) {
      ok = ok && got.limit_amount_molecules == ref.amount && got.limit_cap_molecules == ref.cap &&
          got.limit_restored == ref.restored;
    }
  }
  std::cerr << "  [correction] " << label << ": removed " << got.n_removed << " of " << got.n_molecules
            << (ok ? " (identical)" : " (DIFFERENT)") << "\n";
  if (removed_out != nullptr) *removed_out = got.n_removed;
  std::filesystem::remove_all(root);
  return ok;
}

// A small fitted run from the input store: a 12 x 10 grid of cells of three
// types, molecules of each type's genes plus some of the neighbors', two
// crops, quality values, written by the store pipeline in cell blocks.
struct StoreFixture {
  std::filesystem::path root;
  std::filesystem::path run;
  std::vector<std::string> cell_ids;
  std::vector<std::string> cell_types;
  std::vector<std::string> genes;
};

const StoreFixture& store_fixture() {
  static StoreFixture fixture = [] {
    StoreFixture f;
    f.root = fresh_dir("celladmix_correction_store");
    const char* types[] = {"A", "B", "C"};
    std::mt19937 rng(11U);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::vector<std::string> lines;
    for (int g = 0; g < 15; ++g) f.genes.push_back("G" + std::to_string(g));
    int idx = 0;
    for (int gx = 0; gx < 12; ++gx) {
      for (int gy = 0; gy < 10; ++gy, ++idx) {
        const int t = (gx + 2 * gy) % 3;
        const std::string cell = "cell" + std::to_string((idx * 37) % 120);
        f.cell_ids.push_back(cell);
        f.cell_types.push_back(types[t]);
        const int n_own = 25 + static_cast<int>(unit(rng) * 30);
        const int n_admix = static_cast<int>(unit(rng) * 8);
        for (int m = 0; m < n_own + n_admix; ++m) {
          const int type_of_gene = m < n_own ? t : (t + 1 + static_cast<int>(unit(rng) * 2)) % 3;
          const int gene = type_of_gene * 5 + static_cast<int>(unit(rng) * 5);
          std::ostringstream line;
          line.precision(17);
          line << gx * 12.5 + unit(rng) * 11.0 << "," << gy * 12.5 + unit(rng) * 11.0 << ","
               << unit(rng) * 3.0 << "," << f.genes[static_cast<std::size_t>(gene)] << "," << cell << ","
               << types[t] << "," << 20.0 + unit(rng) * 20.0;
          lines.push_back(line.str());
        }
      }
    }
    std::shuffle(lines.begin(), lines.end(), rng);
    {
      std::ofstream out(f.root / "molecules.csv");
      out << "x,y,z,gene,cell,cell_type,qv\n";
      for (const auto& line : lines) out << line << "\n";
    }
    TabularSourceSpec source;
    source.molecules_path = (f.root / "molecules.csv").string();
    source.x_col = "x";
    source.y_col = "y";
    source.z_col = "z";
    source.gene_col = "gene";
    source.cell_id_col = "cell";
    source.cell_type_col = "cell_type";
    source.qv_col = "qv";
    TabularLoadOptions load_options;
    CropBox right{"right", 75.0, 1000.0, -1.0, 1000.0};
    CropBox left{"left", -1.0, 75.0, -1.0, 1000.0};
    load_options.crops = {right, left};
    InputStoreBuildOptions store_options;
    store_options.store_dir = (f.root / "input_store").string();
    store_options.parquet_row_group_size = 512;
    build_tabular_input_store(source, load_options, store_options);

    BasicPipelineOptions options;
    options.ncv_k = 6;
    options.rank = 4;
    options.graph_k = 4;
    options.nmf_iterations = 40;
    options.nmf_n_runs = 4;
    options.nmf_train_max_rows = 400;
    options.seed = 5U;
    RunStorageOptions storage;
    storage.tile_size = 20.0;
    storage.parquet_row_group_size = 300;
    RunSourceInfo info;
    info.type = "tabular";
    info.path = source.molecules_path;
    f.run = f.root / "run";
    run_basic_pipeline_store(store_options.store_dir, info, options, storage, f.run.string());
    ensure_ensemble_labels(f.run.string(), 1);
    return f;
  }();
  return fixture;
}

// Rewrite a run's molecules.parquet with its rows in a random order (the
// ensemble label files, if any, are not permuted).
void shuffle_molecule_rows(const std::filesystem::path& run_dir, unsigned int seed, int row_group_size) {
  const auto path = run_dir / "molecules.parquet";
  int row_groups = 0;
  const auto table = read_table(path, &row_groups);
  std::vector<std::int64_t> order(static_cast<std::size_t>(table->num_rows()));
  std::iota(order.begin(), order.end(), 0);
  std::mt19937 rng(seed);
  std::shuffle(order.begin(), order.end(), rng);
  std::vector<std::shared_ptr<arrow::Array>> arrays;
  for (int c = 0; c < table->num_columns(); ++c) {
    const auto column = table->column(c)->chunk(0);
    std::shared_ptr<arrow::Array> out;
    switch (column->type_id()) {
      case arrow::Type::INT64: {
        const auto& in = static_cast<const arrow::Int64Array&>(*column);
        arrow::Int64Builder b;
        for (const auto i : order) (void)b.Append(in.Value(i));
        out = b.Finish().ValueOrDie();
        break;
      }
      case arrow::Type::INT32: {
        const auto& in = static_cast<const arrow::Int32Array&>(*column);
        arrow::Int32Builder b;
        for (const auto i : order) (void)b.Append(in.Value(i));
        out = b.Finish().ValueOrDie();
        break;
      }
      case arrow::Type::DOUBLE: {
        const auto& in = static_cast<const arrow::DoubleArray&>(*column);
        arrow::DoubleBuilder b;
        for (const auto i : order) (void)b.Append(in.Value(i));
        out = b.Finish().ValueOrDie();
        break;
      }
      case arrow::Type::STRING: {
        const auto& in = static_cast<const arrow::StringArray&>(*column);
        arrow::StringBuilder b;
        for (const auto i : order) (void)b.Append(in.GetString(i));
        out = b.Finish().ValueOrDie();
        break;
      }
      default:
        throw std::runtime_error("unexpected column type in molecules.parquet");
    }
    arrays.push_back(out);
  }
  const auto shuffled = arrow::Table::Make(table->schema(), arrays);
  auto sink = arrow::io::FileOutputStream::Open(path.string()).ValueOrDie();
  if (!parquet::arrow::WriteTable(*shuffled, arrow::default_memory_pool(), sink, row_group_size).ok()) {
    throw std::runtime_error("write shuffled molecules");
  }
  (void)sink->Close();
}

RunCorrectionOptions rules_for(const std::vector<int>& factors, const std::vector<std::string>& targets) {
  RunCorrectionOptions o;
  o.factors = factors;
  o.target_cell_types = targets;
  return o;
}

}  // namespace

TEST_CASE("Rule correction matches the in-memory correction on a store run") {
  const auto& f = store_fixture();
  const auto manifest = read_run_manifest(f.run.string());
  REQUIRE_EQ(manifest.crop_ids.size(), std::size_t(2));
  REQUIRE_EQ(ensemble_member_count(f.run.string()), 4);

  // A single rule table on the run's own labels; the store run's rows are in
  // cell blocks, so the output is sorted, here also with small sort buffers.
  auto single = rules_for({0, 1, 2, 3, 1}, {"A", "B", "C", "A", "Z"});
  std::int64_t removed = 0;
  REQUIRE(check_case("single rule table", f.run, single, true, &removed));
  REQUIRE_GT(removed, 0);
  REQUIRE(check_case("single rule table, R annotation handling", f.run, single, false));
  single.max_buffered_molecules = 97;
  REQUIRE(check_case("single rule table, 97-molecule buffer", f.run, single, true));
  single.max_buffered_molecules = 1;
  REQUIRE(check_case("single rule table, 1-molecule buffer", f.run, single, true));

  // No rules: the run is copied with the corrected-run layout.
  REQUIRE(check_case("no rules", f.run, rules_for({}, {}), true));

  // Every factor in every type: nothing is kept.
  auto all = rules_for({0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3},
                       {"A", "A", "A", "A", "B", "B", "B", "B", "C", "C", "C", "C"});
  REQUIRE(check_case("all molecules removed", f.run, all, true, &removed));
  REQUIRE_EQ(removed, static_cast<std::int64_t>(manifest.n_transcripts));
}

TEST_CASE("A corrected run smaller than one row group is written as one row group") {
  // the store run with a row group size above its number of molecules
  const auto& f = store_fixture();
  const auto root = fresh_dir("celladmix_correction_small");
  const auto run = root / "run";
  std::filesystem::copy(f.run, run, std::filesystem::copy_options::recursive);
  std::string manifest = read_file(run / "run.json");
  const std::string key = "\"parquet_row_group_size\":";
  const auto at = manifest.find(key);
  REQUIRE(at != std::string::npos);
  const auto value_end = manifest.find_first_of(",}\n", at + key.size());
  manifest.replace(at + key.size(), value_end - (at + key.size()), " 1048576");
  {
    std::ofstream out(run / "run.json", std::ios::binary);
    out << manifest;
  }
  REQUIRE_EQ(read_run_manifest(run.string()).storage_options.parquet_row_group_size, 1048576);
  std::int64_t removed = 0;
  REQUIRE(check_case("small run, single rule table", run, rules_for({0, 1, 2, 3}, {"A", "B", "C", "A"}), true, &removed));
  REQUIRE_GT(removed, 0);
  REQUIRE(check_case("small run, no rules", run, rules_for({}, {}), true));
  const auto out = root / "corrected";
  const auto result = correct_run(run.string(), out.string(), rules_for({0}, {"A"}));
  int row_groups = 0;
  const auto table = read_table(out / "molecules.parquet", &row_groups);
  REQUIRE_EQ(row_groups, 1);
  REQUIRE_EQ(table->num_rows(), result.n_molecules - result.n_removed);
  REQUIRE_GT(table->num_rows(), 1000);
  std::filesystem::remove_all(root);
}

TEST_CASE("Rule correction matches the in-memory correction for ensemble votes and limits") {
  const auto& f = store_fixture();
  // The ensemble: rules per member (the run's own labels as -1), two votes needed.
  RunCorrectionOptions ensemble;
  for (const int member : {-1, 0, 1, 2, 3}) {
    for (const auto& [factor, target] : std::vector<std::pair<int, std::string>>{
             {0, "B"}, {1, "A"}, {2, "C"}, {3, "B"}}) {
      ensemble.factors.push_back((factor + member + 4) % 4);
      ensemble.target_cell_types.push_back(target);
      ensemble.rule_members.push_back(member);
    }
  }
  for (const int votes : {1, 2, 3}) {
    ensemble.min_votes = votes;
    REQUIRE(check_case("ensemble, min_votes " + std::to_string(votes), f.run, ensemble, true));
  }
  ensemble.min_votes = 2;
  ensemble.max_buffered_molecules = 200;
  REQUIRE(check_case("ensemble, min_votes 2, 200-molecule buffer", f.run, ensemble, false));
  ensemble.max_buffered_molecules = std::size_t(1) << 27;

  // The limit per cell and gene: amounts for part of the cells and genes,
  // fractional, some repeated; the rest of the removed molecules get limit 0.
  RunCorrectionOptions limited = ensemble;
  limited.min_votes = 1;
  limited.limit = true;
  std::mt19937 rng(3U);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  for (std::size_t c = 0; c < f.cell_ids.size(); c += 2) {
    for (std::size_t g = 0; g < f.genes.size(); g += 1 + c % 3) {
      limited.limit_cell_ids.push_back(f.cell_ids[c]);
      limited.limit_genes.push_back(f.genes[g]);
      limited.limit_amounts.push_back(unit(rng) * 3.0 - 0.2);
    }
  }
  limited.limit_cell_ids.push_back(f.cell_ids[0]);
  limited.limit_genes.push_back(f.genes[0]);
  limited.limit_amounts.push_back(1.5);
  for (const unsigned int seed : {0U, 7U}) {
    for (const double scale : {0.5, 1.0, 2.0}) {
      limited.limit_seed = seed;
      limited.limit_scale = scale;
      REQUIRE(check_case("limit, seed " + std::to_string(seed) + ", scale " + std::to_string(scale),
                         f.run, limited, true));
    }
  }
  limited.min_votes = 2;
  limited.max_buffered_molecules = 150;
  REQUIRE(check_case("limit with min_votes 2, 150-molecule buffer", f.run, limited, false));
  auto single_limited = rules_for({0, 2}, {"A", "C"});
  single_limited.limit = true;
  single_limited.limit_cell_ids = limited.limit_cell_ids;
  single_limited.limit_genes = limited.limit_genes;
  single_limited.limit_amounts = limited.limit_amounts;
  REQUIRE(check_case("limit on a single rule table", f.run, single_limited, true));
}

TEST_CASE("Rule correction matches the in-memory correction under an annotation override") {
  const auto& f = store_fixture();
  // The annotation renames one type, reassigns some cells, omits others, and
  // carries an empty label and a repeated identifier.
  RunCorrectionOptions o = rules_for({0, 1, 2, 3, 2}, {"A", "B2", "C", "A", "B"});
  for (std::size_t i = 0; i < f.cell_ids.size(); ++i) {
    if (i % 7 == 3) continue;  // absent: empty cell type
    std::string type = f.cell_types[i] == "B" ? "B2" : f.cell_types[i];
    if (i % 5 == 1) type = "A";
    o.annotation_cell_ids.push_back(f.cell_ids[i]);
    o.annotation_labels.push_back(i % 11 == 4 ? "" : type);
  }
  o.annotation_cell_ids.push_back(f.cell_ids[0]);
  o.annotation_labels.push_back("C");
  REQUIRE(check_case("annotation override (Python handling)", f.run, o, true));
  REQUIRE(check_case("annotation override (R handling)", f.run, o, false));
  o.rule_members = {-1, 0, 1, 2, 3};
  o.min_votes = 1;
  o.max_buffered_molecules = 64;
  REQUIRE(check_case("annotation override, ensemble, 64-molecule buffer", f.run, o, true));
  o.rule_members.clear();
  o.limit = true;
  o.limit_cell_ids = {f.cell_ids[1], f.cell_ids[2], f.cell_ids[3]};
  o.limit_genes = {f.genes[0], f.genes[6], f.genes[11]};
  o.limit_amounts = {0.4, 2.0, 1.0};
  REQUIRE(check_case("annotation override with limit (R handling)", f.run, o, false));
}

TEST_CASE("Rule correction matches the in-memory correction on an in-memory fit run") {
  // write_basic_run output: rows already in tile order, transcript
  // identifiers, molecule-level crop names.
  SimulationParams params;
  params.transcripts_per_cell = 40;
  params.admixture_per_target_cell = 8;
  params.seed = 21U;
  const auto sim = simulate_nsclc_admixture(params);
  BasicPipelineOptions options;
  options.ncv_k = 6;
  options.rank = 3;
  options.graph_k = 4;
  options.nmf_iterations = 40;
  options.nmf_train_max_rows = 80;
  options.return_ncv = false;
  options.seed = 21U;
  const auto fit = run_basic_pipeline(sim.transcripts, options);
  std::vector<std::string> crops(sim.transcripts.size());
  for (std::size_t i = 0; i < crops.size(); ++i) {
    crops[i] = sim.transcripts.x[i] > sim.transcripts.x[0] ? "east" : (i % 4 == 0 ? "" : "west");
  }
  const auto dir = fresh_dir("celladmix_correction_basic");
  RunSourceInfo source;
  source.type = "synthetic";
  RunStorageOptions storage;
  storage.tile_size = 5.0;
  storage.parquet_row_group_size = 16;
  write_basic_run(dir.string(), source, sim.transcripts, fit, fit.resolved_options, storage,
                  std::nullopt, &crops, &sim.cells);
  const auto run_data = load_run_data(dir.string());
  REQUIRE(!run_data.transcripts.transcript_ids.empty());
  std::vector<std::string> types = run_data.cells.cell_types;
  std::sort(types.begin(), types.end());
  types.erase(std::unique(types.begin(), types.end()), types.end());
  RunCorrectionOptions o;
  for (int factor = 0; factor < 3; ++factor) {
    o.factors.push_back(factor);
    o.target_cell_types.push_back(types[static_cast<std::size_t>(factor) % types.size()]);
  }
  REQUIRE(check_case("in-memory fit run", dir, o, true));
  o.max_buffered_molecules = 10;
  REQUIRE(check_case("in-memory fit run, 10-molecule buffer", dir, o, false));

  // The same run with its rows out of tile order: the output is sorted.
  shuffle_molecule_rows(dir, 4U, 16);
  REQUIRE(check_case("shuffled in-memory fit run", dir, o, true));
  o.max_buffered_molecules = 1 << 20;
  REQUIRE(check_case("shuffled in-memory fit run, large buffer", dir, o, false));
  std::filesystem::remove_all(dir);
}

TEST_CASE("Ensemble labels can be limited to the members a vote uses") {
  const auto& f = store_fixture();
  const int pool = ensemble_member_count(f.run.string());
  REQUIRE(pool == 4);
  const int selected = read_run_manifest(f.run.string()).nmf_diagnostics.selected_run;
  const auto dir = fresh_dir("celladmix_member_limit");
  std::filesystem::remove_all(dir);
  std::filesystem::copy(f.run, dir, std::filesystem::copy_options::recursive);
  for (int m = 0; m < pool; ++m) {
    std::filesystem::remove(ensemble_labels_parquet_path(dir.string(), m));
  }
  // Two members: the selected restart and the first other one by index.
  REQUIRE(ensure_ensemble_labels(dir.string(), 1, 2) == pool);
  const int first_other = selected == 0 ? 1 : 0;
  for (int m = 0; m < pool; ++m) {
    const bool expected = m == selected || m == first_other;
    REQUIRE(std::filesystem::exists(ensemble_labels_parquet_path(dir.string(), m)) == expected);
    if (expected) {
      REQUIRE(read_file(ensemble_labels_parquet_path(dir.string(), m)) ==
              read_file(ensemble_labels_parquet_path(f.run.string(), m)));
    }
  }
  // A second call with the same limit computes nothing; without a limit the
  // remaining members are added and equal the labels computed in one call.
  REQUIRE(ensure_ensemble_labels(dir.string(), 1, 2) == pool);
  REQUIRE(ensure_ensemble_labels(dir.string(), 1) == pool);
  for (int m = 0; m < pool; ++m) {
    REQUIRE(read_file(ensemble_labels_parquet_path(dir.string(), m)) ==
            read_file(ensemble_labels_parquet_path(f.run.string(), m)));
  }
  std::filesystem::remove_all(dir);
}

namespace {

using Position = std::tuple<double, double, double>;

// The (x, y, z) positions of a parquet molecule table, row by row.
std::vector<Position> molecule_positions(const std::filesystem::path& path) {
  int row_groups = 0;
  const auto table = read_table(path, &row_groups);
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

// The positions of the source CSV of the store fixture, in file order.
std::vector<Position> csv_positions(const std::filesystem::path& path) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  std::vector<Position> out;
  while (std::getline(in, line)) {
    std::istringstream fields(line);
    std::string x, y, z;
    std::getline(fields, x, ',');
    std::getline(fields, y, ',');
    std::getline(fields, z, ',');
    out.emplace_back(std::stod(x), std::stod(y), std::stod(z));
  }
  return out;
}

// The states a reader should return: 1 for positions the corrected run
// holds, 0 for the other positions the fit run holds, -1 for the rest.
std::vector<std::int8_t> expected_states(
    const std::vector<Position>& input,
    const std::filesystem::path& corrected_run,
    const std::filesystem::path& fit_run) {
  const auto kept_rows = molecule_positions(corrected_run / "molecules.parquet");
  const auto fit_rows = molecule_positions(fit_run / "molecules.parquet");
  const std::set<Position> kept(kept_rows.begin(), kept_rows.end());
  const std::set<Position> fitted(fit_rows.begin(), fit_rows.end());
  std::vector<std::int8_t> out;
  for (const auto& p : input) out.push_back(kept.count(p) ? 1 : (fitted.count(p) ? 0 : -1));
  return out;
}

bool throws(const std::function<void()>& f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}

}  // namespace

TEST_CASE("Correction removal reader returns the removed molecules in input order") {
  const auto& f = store_fixture();
  const auto dir = fresh_dir("celladmix_removal_reader");
  // The layout of a dataset's output directory: <out>/input_store, <out>/runs/<run>.
  const auto out = dir / "out";
  const auto fit = out / "runs" / "fit";
  std::filesystem::create_directories(out / "runs");
  std::filesystem::copy(f.root / "input_store", out / "input_store", std::filesystem::copy_options::recursive);
  std::filesystem::copy(f.run, fit, std::filesystem::copy_options::recursive);
  const auto input = csv_positions(f.root / "molecules.csv");
  const auto store_rows = molecule_positions(out / "input_store" / "molecules.parquet");
  REQUIRE_EQ(input.size(), store_rows.size());

  // A correction of the fit run: the recorded parent and the store next to the runs.
  const auto c1 = fit / "corrected" / "c1";
  const auto r1 = correct_run(fit.string(), c1.string(), rules_for({0, 1, 2}, {"A", "B", "C"}));
  REQUIRE_GT(r1.n_removed, 0);
  const auto removal = read_correction_removal(c1.string());
  REQUIRE_EQ(removal.chain_length, 2);
  REQUIRE(removal.state == expected_states(input, c1, fit));
  REQUIRE_EQ(removal.n_removed, r1.n_removed);
  REQUIRE_EQ(removal.n_kept, r1.n_molecules - r1.n_removed);
  REQUIRE_EQ(removal.n_outside, std::int64_t(0));
  REQUIRE(std::filesystem::equivalent(removal.input_store, out / "input_store"));
  CorrectionRemovalOptions by_store;
  by_store.order = "store";
  REQUIRE(read_correction_removal(c1.string(), by_store).state == expected_states(store_rows, c1, fit));

  // A correction of the corrected run, and a molecule removal written from
  // memory (write_corrected_run): the chain is followed to the fit run.
  const auto c2 = c1 / "corrected" / "c2";
  const auto r2 = correct_run(c1.string(), c2.string(), rules_for({3}, {"A"}));
  const auto chained = read_correction_removal(c2.string());
  REQUIRE_EQ(chained.chain_length, 3);
  REQUIRE(chained.state == expected_states(input, c2, fit));
  REQUIRE_EQ(chained.n_removed, r1.n_removed + r2.n_removed);
  const auto run_data = load_run_data(fit.string());
  std::vector<bool> keep(run_data.transcripts.size());
  for (std::size_t i = 0; i < keep.size(); ++i) keep[i] = i % 3 != 0;
  const auto m1 = fit / "corrected" / "m1";
  write_corrected_run(m1.string(), fit.string(), run_data, keep);
  REQUIRE(read_correction_removal(m1.string()).state == expected_states(input, m1, fit));

  // After the output directory moved the recorded parents no longer exist;
  // the runs are found through the corrected/<name> layout.
  const auto moved = dir / "moved";
  std::filesystem::rename(out, moved);
  const auto moved_c2 = moved / "runs" / "fit" / "corrected" / "c1" / "corrected" / "c2";
  REQUIRE(read_correction_removal(moved_c2.string()).state == chained.state);

  // A fit on one analysis crop: molecules of the other crop are outside it.
  const auto left_fit = dir / "left_fit";
  BasicPipelineOptions options;
  options.ncv_k = 6;
  options.rank = 4;
  options.graph_k = 4;
  options.nmf_iterations = 40;
  options.nmf_train_max_rows = 200;
  options.seed = 5U;
  RunSourceInfo info;
  info.type = "tabular";
  run_basic_pipeline_store((moved / "input_store").string(), info, options, RunStorageOptions{},
                           left_fit.string(), std::string("left"));
  const auto left_c1 = left_fit / "corrected" / "c1";
  correct_run(left_fit.string(), left_c1.string(), rules_for({0, 1}, {"A", "B"}));
  CorrectionRemovalOptions with_store;
  with_store.input_store = (moved / "input_store").string();
  const auto left = read_correction_removal(left_c1.string(), with_store);
  REQUIRE(left.state == expected_states(input, left_c1, left_fit));
  REQUIRE_GT(left.n_outside, std::int64_t(0));
  for (std::size_t i = 0; i < input.size(); ++i) {
    REQUIRE((std::get<0>(input[i]) >= 75.0) == (left.state[i] < 0));
  }

  // A fit run is not a correction, and a run without a known store needs one.
  REQUIRE(throws([&] { read_correction_removal(left_fit.string(), with_store); }));
  REQUIRE(throws([&] { read_correction_removal(left_c1.string()); }));
  CorrectionRemovalOptions bad_order;
  bad_order.order = "cells";
  REQUIRE(throws([&] { read_correction_removal(left_c1.string(), bad_order); }));
  std::filesystem::remove_all(dir);
}

#if defined(__linux__)
namespace {

// Amounts for the count entries of a run: none for most entries, fractions,
// whole numbers, and amounts above the molecules of the entry.
std::vector<double> draw_test_amounts(const CellGeneCounts& counts) {
  const auto pointer = cell_row_pointer(counts);
  std::vector<double> amounts(static_cast<std::size_t>(pointer.back()), 0.0);
  for (std::size_t c = 0; c < counts.n_cells(); ++c) {
    for (std::int64_t p = counts.begin[c], at = pointer[c]; p < counts.end[c]; ++p, ++at) {
      const double n = counts.count[static_cast<std::size_t>(p)];
      const auto pick = (static_cast<std::size_t>(at) * 7 + c) % 6;
      amounts[static_cast<std::size_t>(at)] =
          pick == 0 ? 0.37 * n : pick == 1 ? 1.0 : pick == 2 ? 0.5 + 0.25 * n : pick == 3 ? n + 2.5 : 0.0;
    }
  }
  return amounts;
}

// Molecules of each cell and gene of a run, by cell id and gene name.
std::map<std::pair<std::string, std::string>, std::int64_t> entry_counts(const std::filesystem::path& run) {
  const auto counts = collect_run_cell_gene_counts(run.string(), 2);
  std::map<std::pair<std::string, std::string>, std::int64_t> out;
  for (std::size_t c = 0; c < counts.n_cells(); ++c) {
    for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
      out[{counts.cell_ids[c], counts.genes[static_cast<std::size_t>(counts.gene[static_cast<std::size_t>(p)])]}] +=
          counts.count[static_cast<std::size_t>(p)];
    }
  }
  return out;
}

// What a realization removed per cell and gene, checked against the
// amounts: the integer part of the amount or one more, at most the
// molecules of the entry.
std::map<std::pair<std::string, std::string>, std::int64_t> require_drawn(
    const std::filesystem::path& run, const std::filesystem::path& corrected, const CellGeneCounts& counts,
    const std::vector<double>& amounts, std::int64_t n_removed) {
  const auto before = entry_counts(run);
  const auto after = entry_counts(corrected);
  const auto pointer = cell_row_pointer(counts);
  std::map<std::pair<std::string, std::string>, std::int64_t> removed;
  std::int64_t total = 0, fractional_up = 0, fractional = 0;
  for (std::size_t c = 0; c < counts.n_cells(); ++c) {
    for (std::int64_t p = counts.begin[c], at = pointer[c]; p < counts.end[c]; ++p, ++at) {
      const std::pair<std::string, std::string> key{
          counts.cell_ids[c], counts.genes[static_cast<std::size_t>(counts.gene[static_cast<std::size_t>(p)])]};
      const std::int64_t n = before.at(key);
      const auto kept = after.find(key);
      const std::int64_t gone = n - (kept == after.end() ? 0 : kept->second);
      const double a = amounts[static_cast<std::size_t>(at)];
      const std::int64_t low = std::min<std::int64_t>(static_cast<std::int64_t>(std::floor(a)), n);
      const std::int64_t high = std::min<std::int64_t>(static_cast<std::int64_t>(std::ceil(a)), n);
      if (gone < low || gone > high) {
        throw std::runtime_error("a cell and gene lost " + std::to_string(gone) + " molecules for an amount of " + std::to_string(a));
      }
      if (high > low) {
        ++fractional;
        fractional_up += gone == high ? 1 : 0;
      }
      removed[key] = gone;
      total += gone;
    }
  }
  REQUIRE(total == n_removed);
  // of the amounts with a fraction some are rounded up and some down
  REQUIRE_GT(fractional, 50);
  REQUIRE_GT(fractional_up, fractional / 10);
  REQUIRE_GT(fractional - fractional_up, fractional / 10);
  return removed;
}

}  // namespace

TEST_CASE("A realized removal takes the rounded amount of every cell and gene, the same on any number of threads") {
  const auto& f = store_fixture();
  const auto root = fresh_dir("celladmix_realize");
  const CellGeneCounts counts = collect_run_cell_gene_counts(f.run.string(), 2);
  const std::vector<double> amounts = draw_test_amounts(counts);
  const auto one = root / "t1";
  const auto first = realize_run(f.run.string(), one.string(), counts, amounts, 7, false, 1);
  REQUIRE(first.drawn);
  REQUIRE_GT(first.n_removed, 100);
  REQUIRE(first.n_removed < first.n_molecules);
  double asked = 0.0;
  for (const double a : amounts) asked += a;
  REQUIRE_NEAR(first.draw_amount_molecules, asked, 1e-9);
  const auto removed = require_drawn(f.run, one, counts, amounts, first.n_removed);
  // the manifest names the draw and its seed, and a rule correction names none
  REQUIRE(first.manifest.realization_draw == kCountDraw);
  REQUIRE(read_run_manifest(one.string()).realization_draw == kCountDraw);
  REQUIRE(read_run_manifest(one.string()).realization_seed == 7u);
  REQUIRE(read_file(one / "run.json").find("cell_gene_sequential/1") != std::string::npos);
  const auto ruled = root / "rules";
  correct_run(f.run.string(), ruled.string(), rules_for({0}, {"A"}));
  REQUIRE(read_run_manifest(ruled.string()).realization_draw.empty());
  REQUIRE(read_file(ruled / "run.json").find("realization_draw") == std::string::npos);

  // three and eight threads: the files of one thread
  for (const int threads : {3, 8}) {
    const auto dir = root / ("t" + std::to_string(threads));
    const auto again = realize_run(f.run.string(), dir.string(), counts, amounts, 7, false, threads);
    REQUIRE(again.n_removed == first.n_removed);
    REQUIRE(same_outputs(one, dir));
  }
  // another seed: other molecules, each cell and gene still within its amount
  const auto other = root / "seed8";
  const auto second = realize_run(f.run.string(), other.string(), counts, amounts, 8, false, 2);
  const auto removed_other = require_drawn(f.run, other, counts, amounts, second.n_removed);
  REQUIRE(removed_other != removed);
  REQUIRE(read_file(other / "molecules.parquet") != read_file(one / "molecules.parquet"));

  // the model's counts in another order of cells, each cell's genes descending: the same corrected run
  CellGeneCounts reordered;
  reordered.genes = counts.genes;
  std::vector<double> reordered_amounts;
  const auto pointer = cell_row_pointer(counts);
  for (std::size_t k = counts.n_cells(); k-- > 0;) {
    reordered.cell_ids.push_back(counts.cell_ids[k]);
    reordered.begin.push_back(static_cast<std::int64_t>(reordered.gene.size()));
    for (std::int64_t p = counts.end[k]; p-- > counts.begin[k];) {
      reordered.gene.push_back(counts.gene[static_cast<std::size_t>(p)]);
      reordered.count.push_back(counts.count[static_cast<std::size_t>(p)]);
      reordered_amounts.push_back(amounts[static_cast<std::size_t>(pointer[k] + (p - counts.begin[k]))]);
    }
    reordered.end.push_back(static_cast<std::int64_t>(reordered.gene.size()));
  }
  // (a cell the run does not hold is left out)
  reordered.cell_ids.push_back("cell_outside_the_run");
  reordered.begin.push_back(static_cast<std::int64_t>(reordered.gene.size()));
  reordered.gene.push_back(0);
  reordered.count.push_back(3u);
  reordered_amounts.push_back(2.0);
  reordered.end.push_back(static_cast<std::int64_t>(reordered.gene.size()));
  const auto matched = root / "matched";
  const auto third = realize_run(f.run.string(), matched.string(), reordered, reordered_amounts, 7, false, 3);
  REQUIRE(third.n_removed == first.n_removed);
  REQUIRE(same_outputs(one, matched));

  // amounts that do not match the entries are refused
  bool threw = false;
  try {
    auto fewer = amounts;
    fewer.pop_back();
    realize_run(f.run.string(), (root / "bad").string(), counts, fewer, 7, false, 1);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
  std::filesystem::remove_all(root);
}

TEST_CASE("A realized removal stops when the counts of the model are not the molecule numbers of the run") {
  const auto& f = store_fixture();
  const auto root = fresh_dir("celladmix_realize_other_counts");
  const CellGeneCounts counts = collect_run_cell_gene_counts(f.run.string(), 2);
  const std::vector<double> amounts = draw_test_amounts(counts);
  // the same entries in another order of cells (matched with the run by cell id and gene name)
  const auto reversed = [](const CellGeneCounts& from, const std::vector<double>& from_amounts,
                           std::vector<double>& to_amounts) {
    CellGeneCounts to;
    to.genes = from.genes;
    const auto pointer = cell_row_pointer(from);
    for (std::size_t k = from.n_cells(); k-- > 0;) {
      to.cell_ids.push_back(from.cell_ids[k]);
      to.begin.push_back(static_cast<std::int64_t>(to.gene.size()));
      for (std::int64_t p = from.begin[k]; p < from.end[k]; ++p) {
        to.gene.push_back(from.gene[static_cast<std::size_t>(p)]);
        to.count.push_back(from.count[static_cast<std::size_t>(p)]);
        to_amounts.push_back(from_amounts[static_cast<std::size_t>(pointer[k] + (p - from.begin[k]))]);
      }
      to.end.push_back(static_cast<std::int64_t>(to.gene.size()));
    }
    return to;
  };
  const auto refused = [&](const CellGeneCounts& model, const std::vector<double>& model_amounts,
                           const std::string& name, int threads) {
    std::string message;
    try {
      realize_run(f.run.string(), (root / name).string(), model, model_amounts, 7, false, threads);
    } catch (const std::runtime_error& error) {
      message = error.what();
    }
    // the call names the first cell and gene that differ, and writes no molecules
    return message.find("not the molecule numbers of the run") != std::string::npos &&
           message.find("of gene '") != std::string::npos &&
           !std::filesystem::exists(root / name / "molecules.parquet");
  };
  std::size_t above_one = 0;
  for (const auto n : counts.count) above_one += n > 1 ? 1 : 0;
  REQUIRE_GT(above_one, 100u);
  // every count doubled: the run holds fewer molecules than the counts state
  CellGeneCounts doubled = counts;
  for (auto& n : doubled.count) n *= 2;
  REQUIRE(refused(doubled, amounts, "doubled", 1));
  REQUIRE(refused(doubled, amounts, "doubled_t4", 4));
  // every count halved and rounded up: the run holds more
  CellGeneCounts halved = counts;
  for (auto& n : halved.count) n = (n + 1) / 2;
  REQUIRE(refused(halved, amounts, "halved", 1));
  REQUIRE(refused(halved, amounts, "halved_t4", 4));
  // one molecule more or fewer in a single entry, and an entry the counts do not list
  CellGeneCounts one_more = counts;
  one_more.count[one_more.count.size() / 2] += 1;
  REQUIRE(refused(one_more, amounts, "one_more", 2));
  CellGeneCounts one_fewer = counts;
  for (auto& n : one_fewer.count) {
    if (n > 1) {
      n -= 1;
      break;
    }
  }
  REQUIRE(refused(one_fewer, amounts, "one_fewer", 2));
  CellGeneCounts unlisted = counts;
  std::vector<double> unlisted_amounts = amounts;
  {
    // the last entry of the last cell taken out of the counts
    const std::size_t last_cell = unlisted.n_cells() - 1;
    REQUIRE(unlisted.end[last_cell] == static_cast<std::int64_t>(unlisted.gene.size()));
    REQUIRE_GT(unlisted.end[last_cell] - unlisted.begin[last_cell], 1);
    unlisted.gene.pop_back();
    unlisted.count.pop_back();
    unlisted.end[last_cell] -= 1;
    unlisted_amounts.pop_back();
  }
  REQUIRE(refused(unlisted, unlisted_amounts, "unlisted", 2));
  // the same through the counts matched by cell id and gene name
  for (const auto* model : {&doubled, &halved, &one_more, &one_fewer}) {
    std::vector<double> matched_amounts;
    const CellGeneCounts matched = reversed(*model, amounts, matched_amounts);
    REQUIRE(refused(matched, matched_amounts, "matched", 2));
  }
  {
    std::vector<double> matched_amounts;
    const CellGeneCounts matched = reversed(unlisted, unlisted_amounts, matched_amounts);
    REQUIRE(refused(matched, matched_amounts, "matched_unlisted", 2));
  }
  // the run's own counts, in either order, are accepted
  std::vector<double> matched_amounts;
  const CellGeneCounts matched = reversed(counts, amounts, matched_amounts);
  const auto own = realize_run(f.run.string(), (root / "own").string(), counts, amounts, 7, false, 2);
  const auto by_name = realize_run(f.run.string(), (root / "by_name").string(), matched, matched_amounts, 7, false, 2);
  REQUIRE(by_name.n_removed == own.n_removed);
  REQUIRE(same_outputs(root / "own", root / "by_name"));
  std::filesystem::remove_all(root);
}

TEST_CASE("A realized removal of a run whose cells lie in several row groups takes the same number per cell and gene") {
  const auto& f = store_fixture();
  const auto root = fresh_dir("celladmix_realize_shuffled");
  const auto run = root / "run";
  std::filesystem::copy(f.run, run, std::filesystem::copy_options::recursive);
  for (int m = 0; m < ensemble_member_count(run.string()); ++m) {
    std::filesystem::remove(ensemble_labels_parquet_path(run.string(), m));
  }
  shuffle_molecule_rows(run, 3U, 97);
  const CellGeneCounts counts = collect_run_cell_gene_counts(f.run.string(), 2);
  const std::vector<double> amounts = draw_test_amounts(counts);
  const auto ordered = realize_run(f.run.string(), (root / "ordered").string(), counts, amounts, 7, false, 2);
  const auto removed_ordered = require_drawn(f.run, root / "ordered", counts, amounts, ordered.n_removed);
  // the molecules of a cell are spread over the row groups: the number each cell and gene loses is that of the
  // run in cell order (it follows from the seed, the cell, the gene and the amount), on one thread as on five
  const auto shuffled = realize_run(run.string(), (root / "s1").string(), counts, amounts, 7, false, 1);
  const auto removed_shuffled = require_drawn(run, root / "s1", counts, amounts, shuffled.n_removed);
  REQUIRE(removed_shuffled == removed_ordered);
  const auto again = realize_run(run.string(), (root / "s5").string(), counts, amounts, 7, false, 5);
  REQUIRE(again.n_removed == shuffled.n_removed);
  REQUIRE(same_outputs(root / "s1", root / "s5"));
  std::filesystem::remove_all(root);
}

TEST_CASE("A realized run shorter than one row group is written as one row group") {
  // the store run with a row group size above its number of molecules
  const auto& f = store_fixture();
  const auto root = fresh_dir("celladmix_realize_short");
  const auto run = root / "run";
  std::filesystem::copy(f.run, run, std::filesystem::copy_options::recursive);
  std::string manifest = read_file(run / "run.json");
  const std::string key = "\"parquet_row_group_size\":";
  const auto at = manifest.find(key);
  REQUIRE(at != std::string::npos);
  const auto value_end = manifest.find_first_of(",}\n", at + key.size());
  manifest.replace(at + key.size(), value_end - (at + key.size()), " 1048576");
  {
    std::ofstream out(run / "run.json", std::ios::binary);
    out << manifest;
  }
  REQUIRE_EQ(read_run_manifest(run.string()).storage_options.parquet_row_group_size, 1048576);
  const CellGeneCounts counts = collect_run_cell_gene_counts(f.run.string(), 2);
  const std::vector<double> amounts = draw_test_amounts(counts);
  const auto reference = realize_run(f.run.string(), (root / "reference").string(), counts, amounts, 7, false, 2);
  const auto removed_reference = require_drawn(f.run, root / "reference", counts, amounts, reference.n_removed);
  const auto result = realize_run(run.string(), (root / "short").string(), counts, amounts, 7, false, 2);
  REQUIRE(require_drawn(run, root / "short", counts, amounts, result.n_removed) == removed_reference);
  int row_groups = 0;
  const auto table = read_table(root / "short" / "molecules.parquet", &row_groups);
  REQUIRE_EQ(row_groups, 1);
  REQUIRE_EQ(table->num_rows(), result.n_molecules - result.n_removed);
  REQUIRE_GT(table->num_rows(), 1000);
  std::filesystem::remove_all(root);
}

TEST_CASE("The votes of a correction use fewer threads when their files would pass half the limit of open files") {
  const auto& f = store_fixture();
  // Four members and the run's own labels: each thread of the votes holds
  // molecules.parquet and four label files.
  RunCorrectionOptions ensemble;
  for (const int member : {-1, 0, 1, 2, 3}) {
    for (const auto& [factor, target] : std::vector<std::pair<int, std::string>>{{0, "B"}, {1, "A"}, {2, "C"}}) {
      ensemble.factors.push_back((factor + member + 4) % 4);
      ensemble.target_cell_types.push_back(target);
      ensemble.rule_members.push_back(member);
    }
  }
  ensemble.min_votes = 2;
  ensemble.num_threads = 8;
  const auto root = fresh_dir("celladmix_correction_open_files");
  const auto want = correct_run(f.run.string(), (root / "want").string(), ensemble);
  int row_groups = 0;
  read_table(f.run / "molecules.parquet", &row_groups);
  REQUIRE_GT(row_groups, 8);

  // A soft limit that leaves room for the files open now, the writers of
  // the corrected run and the readers of fewer than eight threads: eight
  // threads with five files each would need 40 more.
  int highest = 2;
  for (const auto& entry : std::filesystem::directory_iterator("/proc/self/fd")) {
    try {
      highest = std::max(highest, std::stoi(entry.path().filename().string()));
    } catch (const std::exception&) {
    }
  }
  struct rlimit before {};
  REQUIRE(getrlimit(RLIMIT_NOFILE, &before) == 0);
  struct rlimit low = before;
  low.rlim_cur = static_cast<rlim_t>(2 * (highest + 1 + 10) + 2);
  REQUIRE(low.rlim_cur <= before.rlim_max);
  const bool lowers = 8 * 5 > static_cast<int>(low.rlim_cur / 2);
  std::ostringstream captured;
  auto* old = std::cerr.rdbuf(captured.rdbuf());
  REQUIRE(setrlimit(RLIMIT_NOFILE, &low) == 0);
  std::string message;
  RunCorrectionResult got;
  try {
    got = correct_run(f.run.string(), (root / "got").string(), ensemble);
  } catch (const std::exception& error) {
    message = error.what();
  }
  REQUIRE(setrlimit(RLIMIT_NOFILE, &before) == 0);
  std::cerr.rdbuf(old);
  if (!message.empty()) std::cerr << "  [open files] " << message << "\n";
  REQUIRE(message.empty());
  if (lowers) {
    REQUIRE(captured.str().find("Votes of the correction") != std::string::npos);
    REQUIRE(captured.str().find("reader threads instead of 8") != std::string::npos);
  } else {
    std::cerr << "  [open files] " << highest + 1
              << " files open before the test: the limit set does not lower the threads\n";
  }
  REQUIRE(got.n_removed == want.n_removed);
  REQUIRE(got.vote_histogram == want.vote_histogram);
  REQUIRE(same_outputs(root / "want", root / "got"));
  std::filesystem::remove_all(root);
}
#endif
