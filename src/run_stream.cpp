// Streaming passes over the molecules of a persisted run (see run_stream.hpp).
//
// Every pass has the same shape: the row groups of molecules.parquet are
// decoded on several threads, each with a reader of its own, and the decoded
// blocks are handed to one reducing function in row order. Work that does
// not depend on the order of rows (decoding, distances, filtering) is done
// by the decoding threads; sums whose value depends on the order of the
// terms are accumulated by the reducer.

#include "celladmix/run_stream.hpp"

#include "celladmix/cell_gene_counts.hpp"

#include <arrow/api.h>
#include <arrow/io/api.h>
#include <arrow/result.h>
#include <arrow/util/key_value_metadata.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/file_reader.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <memory>
#include <mutex>
#include <optional>
#include <random>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <unordered_map>

#include "celladmix/graph.hpp"
#include "celladmix/ncv.hpp"
#include "celladmix/parallel.hpp"
#include "celladmix/pipeline_common.hpp"
#include "celladmix/run_store.hpp"

namespace celladmix {

// --- Limits and row arithmetic ---

void require_molecule_table_capacity(std::int64_t n_molecules, const std::string& what) {
  if (n_molecules > kMaxTableMolecules) {
    throw std::runtime_error(
        what + " needs " + std::to_string(n_molecules) +
        " molecules in one in-memory table, which holds at most " +
        std::to_string(kMaxTableMolecules) + " (2^31 - 1)");
  }
}

int RowGroupLayout::group_of(std::int64_t row) const {
  if (row < 0 || row >= n_rows) {
    throw std::runtime_error("row outside the molecule file");
  }
  const auto it = std::upper_bound(start.begin(), start.end(), row);
  return static_cast<int>(it - start.begin()) - 1;
}

RowGroupLayout make_row_group_layout(const std::vector<std::int64_t>& rows_per_group) {
  RowGroupLayout layout;
  layout.start.reserve(rows_per_group.size());
  std::int64_t offset = 0;
  for (const std::int64_t rows : rows_per_group) {
    if (rows < 0) throw std::runtime_error("negative row count in a row group");
    layout.start.push_back(offset);
    offset += rows;
  }
  layout.n_rows = offset;
  return layout;
}

std::vector<int> row_groups_for_ranges(
    const RowGroupLayout& layout,
    std::vector<std::pair<std::int64_t, std::int64_t>> ranges) {
  ranges.erase(
      std::remove_if(ranges.begin(), ranges.end(), [&](const auto& r) {
        return r.first < 0 || r.second < r.first || r.first >= layout.n_rows;
      }),
      ranges.end());
  std::sort(ranges.begin(), ranges.end());
  std::vector<int> out;
  int next_group = 0;  // groups below this one are already decided
  for (const auto& range : ranges) {
    const std::int64_t last_row = std::min(range.second, layout.n_rows - 1);
    int group = std::max(next_group, layout.group_of(range.first));
    const int last_group = layout.group_of(last_row);
    for (; group <= last_group; ++group) {
      // A group of zero rows holds no row of the range.
      if (layout.rows_in(group) > 0) out.push_back(group);
    }
    next_group = std::max(next_group, last_group + 1);
  }
  return out;
}

std::int64_t label_block_end(
    const std::vector<int>& cell_index,
    std::int64_t target_rows,
    bool at_end,
    std::int64_t* scanned) {
  const std::int64_t n = static_cast<std::int64_t>(cell_index.size());
  if (target_rows < 1) target_rows = 1;
  if (n <= target_rows) {
    // The row after the target is needed to know whether its cell continues.
    if (at_end && scanned != nullptr) *scanned = 0;
    return at_end ? n : -1;
  }
  // Rows from the target up to *scanned were compared by an earlier call and
  // all continue the cell of the row before them.
  std::int64_t end = target_rows;
  if (scanned != nullptr && *scanned > end && *scanned <= n) end = *scanned;
  while (end < n &&
         cell_index[static_cast<std::size_t>(end)] == cell_index[static_cast<std::size_t>(end - 1)]) {
    ++end;
  }
  if (end < n || at_end) {
    if (scanned != nullptr) *scanned = 0;
    return end;
  }
  if (scanned != nullptr) *scanned = n;
  return -1;
}

namespace {

constexpr std::int64_t kDefaultLabelBlockRows = std::int64_t(4) * 1024 * 1024;
std::atomic<std::int64_t> g_label_block_rows{0};

}  // namespace

std::int64_t label_block_rows() {
  const std::int64_t set = g_label_block_rows.load();
  if (set > 0) return set;
  if (const char* env = std::getenv("CELLADMIX_LABEL_BLOCK_ROWS")) {
    char* end = nullptr;
    const long long value = std::strtoll(env, &end, 10);
    if (end != env && value > 0) return static_cast<std::int64_t>(value);
  }
  return kDefaultLabelBlockRows;
}

void set_label_block_rows(std::int64_t rows) {
  g_label_block_rows.store(rows > 0 ? rows : 0);
}

namespace {

// --- Arrow helpers ---

template <class T>
T arrow_unwrap(arrow::Result<T>&& result, const char* context) {
  if (!result.ok()) {
    throw std::runtime_error(std::string(context) + ": " + result.status().ToString());
  }
  return std::move(result).ValueOrDie();
}

void arrow_check(const arrow::Status& status, const char* context) {
  if (!status.ok()) {
    throw std::runtime_error(std::string(context) + ": " + status.ToString());
  }
}

std::unique_ptr<parquet::arrow::FileReader> open_reader(
    const std::string& path,
    std::shared_ptr<parquet::FileMetaData> metadata = nullptr) {
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open parquet file");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(
      builder.Open(input, parquet::default_reader_properties(), std::move(metadata)),
      "Open parquet reader");
  auto reader = arrow_unwrap(builder.Build(), "Build parquet reader");
  reader->set_use_threads(false);
  return reader;
}

int column_index(const std::shared_ptr<arrow::Schema>& schema, const std::string& name) {
  const int idx = schema->GetFieldIndex(name);
  if (idx < 0) throw std::runtime_error("Missing required column: " + name);
  return idx;
}

// A parquet file opened once for its footer: schema, metadata, row layout.
struct ParquetFileInfo {
  std::string path;
  std::shared_ptr<parquet::FileMetaData> metadata;
  std::shared_ptr<arrow::Schema> schema;
  RowGroupLayout layout;

  explicit ParquetFileInfo(const std::string& file_path) : path(file_path) {
    auto reader = open_reader(path);
    metadata = reader->parquet_reader()->metadata();
    arrow_check(reader->GetSchema(&schema), "Get parquet schema");
    std::vector<std::int64_t> rows;
    rows.reserve(static_cast<std::size_t>(metadata->num_row_groups()));
    for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
      rows.push_back(metadata->RowGroup(rg)->num_rows());
    }
    layout = make_row_group_layout(rows);
  }

  bool has(const std::string& name) const { return schema->GetFieldIndex(name) >= 0; }
  int column(const std::string& name) const { return column_index(schema, name); }
  std::unique_ptr<parquet::arrow::FileReader> open() const { return open_reader(path, metadata); }
};

// Conversion of a stored value to the requested type; floating values read
// as integers are rounded.
template <class T, class V>
inline T numeric_cast(V value) {
  if constexpr (std::is_integral_v<T> && std::is_floating_point_v<V>) {
    return static_cast<T>(std::llround(static_cast<double>(value)));
  } else {
    return static_cast<T>(value);
  }
}

// Copy one numeric column of a table (any chunking) into a vector.
template <class T>
void copy_numeric(const std::shared_ptr<arrow::ChunkedArray>& column, std::vector<T>& out) {
  out.clear();
  out.reserve(static_cast<std::size_t>(column->length()));
  for (const auto& chunk : column->chunks()) {
    const std::int64_t n = chunk->length();
    switch (chunk->type_id()) {
      case arrow::Type::DOUBLE: {
        const double* v = static_cast<const arrow::DoubleArray&>(*chunk).raw_values();
        for (std::int64_t i = 0; i < n; ++i) out.push_back(numeric_cast<T>(v[i]));
        break;
      }
      case arrow::Type::FLOAT: {
        const float* v = static_cast<const arrow::FloatArray&>(*chunk).raw_values();
        for (std::int64_t i = 0; i < n; ++i) out.push_back(numeric_cast<T>(static_cast<double>(v[i])));
        break;
      }
      case arrow::Type::INT64: {
        const std::int64_t* v = static_cast<const arrow::Int64Array&>(*chunk).raw_values();
        for (std::int64_t i = 0; i < n; ++i) out.push_back(numeric_cast<T>(v[i]));
        break;
      }
      case arrow::Type::INT32: {
        const std::int32_t* v = static_cast<const arrow::Int32Array&>(*chunk).raw_values();
        for (std::int64_t i = 0; i < n; ++i) out.push_back(numeric_cast<T>(v[i]));
        break;
      }
      default:
        throw std::runtime_error("Unsupported numeric column type in run store");
    }
  }
}

std::shared_ptr<arrow::Table> read_row_group(
    parquet::arrow::FileReader& reader,
    int row_group,
    const std::vector<int>& columns) {
  std::shared_ptr<arrow::Table> table;
  arrow_check(reader.ReadRowGroup(row_group, columns, &table), "Read molecule row group");
  return table;
}

// Rows [start, start + n) of the one int column of a label file. A reader
// belongs to one thread; the row group read last is kept, since consecutive
// requests usually fall into the same one.
class LabelRowReader {
 public:
  explicit LabelRowReader(const ParquetFileInfo& info)
      : info_(&info), reader_(info.open()), column_(info.column("label")) {}

  void read(std::int64_t start, std::int64_t n, std::vector<int>& out) {
    out.clear();
    out.reserve(static_cast<std::size_t>(n));
    if (start < 0 || start + n > info_->layout.n_rows) {
      throw std::runtime_error("ensemble member labels do not match molecules.parquet row count");
    }
    std::int64_t row = start;
    const std::int64_t end = start + n;
    while (row < end) {
      const int group = info_->layout.group_of(row);
      if (group != cached_group_) {
        const auto table = read_row_group(*reader_, group, {column_});
        copy_numeric(table->column(0), cached_);
        cached_group_ = group;
      }
      const std::int64_t group_start = info_->layout.start[static_cast<std::size_t>(group)];
      const std::int64_t take =
          std::min(end, group_start + static_cast<std::int64_t>(cached_.size())) - row;
      if (take <= 0) throw std::runtime_error("ensemble member label file is inconsistent");
      const auto first = cached_.begin() + static_cast<std::ptrdiff_t>(row - group_start);
      out.insert(out.end(), first, first + static_cast<std::ptrdiff_t>(take));
      row += take;
    }
  }

 private:
  const ParquetFileInfo* info_;
  std::unique_ptr<parquet::arrow::FileReader> reader_;
  int column_ = 0;
  int cached_group_ = -1;
  std::vector<int> cached_;
};

// Run map(worker, task) for tasks 0 .. n_tasks - 1 on up to `threads`
// threads and pass each result to reduce(task, block) on the calling thread
// in task order. At most `threads` x 2 results wait for the reducer. The
// first exception stops the pass and is thrown again here.
template <class Block, class Map, class Reduce>
void ordered_parallel(int n_tasks, int threads, Map&& map, Reduce&& reduce) {
  threads = std::max(1, std::min(threads, n_tasks));
  if (n_tasks <= 0) return;
  if (threads == 1) {
    for (int task = 0; task < n_tasks; ++task) {
      Block block = map(0, task);
      reduce(task, block);
    }
    return;
  }
  const int window = threads * 2;
  std::mutex mutex;
  std::condition_variable work_cv;
  std::condition_variable done_cv;
  std::vector<std::optional<Block>> slots(static_cast<std::size_t>(n_tasks));
  int next = 0;
  int reduced = 0;
  bool stop = false;
  std::exception_ptr error;

  auto worker = [&](int id) {
    while (true) {
      int task = 0;
      {
        std::unique_lock<std::mutex> lock(mutex);
        work_cv.wait(lock, [&] { return stop || next >= n_tasks || next < reduced + window; });
        if (stop || next >= n_tasks) return;
        task = next++;
      }
      try {
        Block block = map(id, task);
        std::lock_guard<std::mutex> lock(mutex);
        slots[static_cast<std::size_t>(task)] = std::move(block);
      } catch (...) {
        std::lock_guard<std::mutex> lock(mutex);
        if (!error) error = std::current_exception();
        stop = true;
      }
      done_cv.notify_all();
      work_cv.notify_all();
    }
  };
  std::vector<std::thread> pool;
  pool.reserve(static_cast<std::size_t>(threads));
  for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);

  for (int task = 0; task < n_tasks; ++task) {
    std::optional<Block> block;
    {
      std::unique_lock<std::mutex> lock(mutex);
      done_cv.wait(lock, [&] { return stop || slots[static_cast<std::size_t>(task)].has_value(); });
      if (stop) break;
      block = std::move(slots[static_cast<std::size_t>(task)]);
      slots[static_cast<std::size_t>(task)].reset();
    }
    try {
      reduce(task, *block);
    } catch (...) {
      std::lock_guard<std::mutex> lock(mutex);
      if (!error) error = std::current_exception();
      stop = true;
    }
    {
      std::lock_guard<std::mutex> lock(mutex);
      reduced = task + 1;
    }
    work_cv.notify_all();
    if (stop) break;
  }
  {
    std::lock_guard<std::mutex> lock(mutex);
    stop = true;
  }
  work_cv.notify_all();
  for (auto& thread : pool) thread.join();
  if (error) std::rethrow_exception(error);
}

// Size and modification time of a file, as text, for cache keys.
std::string file_identity(const std::string& path) {
  std::error_code ec;
  const auto size = std::filesystem::file_size(path, ec);
  if (ec) return "missing";
  const auto time = std::filesystem::last_write_time(path, ec);
  if (ec) return std::to_string(size);
  return std::to_string(size) + ":" +
      std::to_string(static_cast<long long>(time.time_since_epoch().count()));
}

template <class T, class Builder>
std::shared_ptr<arrow::Array> build_array(const std::vector<T>& values) {
  Builder builder;
  arrow_check(builder.AppendValues(values), "Build arrow array");
  std::shared_ptr<arrow::Array> out;
  arrow_check(builder.Finish(&out), "Finish arrow array");
  return out;
}

// --- Cell summary cache ---

constexpr const char* kCellSummaryFormat = "cell_molecule_summary/1";

std::string cell_summary_key(const RunManifest& manifest) {
  return std::string(kCellSummaryFormat) + "|molecules=" +
      file_identity(manifest.paths.molecules_parquet) + "|cells=" +
      file_identity(manifest.paths.cells_parquet);
}

std::optional<RunCellSummary> read_cell_summary_cache(
    const std::string& path,
    const std::string& key,
    std::size_t n_cells) {
  if (!std::filesystem::exists(path)) return std::nullopt;
  try {
    auto reader = open_reader(path);
    const auto metadata = reader->parquet_reader()->metadata()->key_value_metadata();
    if (!metadata) return std::nullopt;
    const auto stored_key = metadata->Get("celladmix_cache_key");
    if (!stored_key.ok() || *stored_key != key) return std::nullopt;
    const auto n_molecules = metadata->Get("n_molecules");
    const auto has_nucleus = metadata->Get("has_overlaps_nucleus");
    if (!n_molecules.ok()) return std::nullopt;
    std::shared_ptr<arrow::Table> table;
    arrow_check(reader->ReadTable(&table), "Read cell molecule summary");
    if (static_cast<std::size_t>(table->num_rows()) != n_cells) return std::nullopt;
    RunCellSummary out;
    out.n_molecules = std::stoll(*n_molecules);
    out.has_overlaps_nucleus = has_nucleus.ok() && *has_nucleus == "1";
    auto column = [&](const char* name) {
      const auto found = table->GetColumnByName(name);
      if (!found) throw std::runtime_error("missing summary column");
      return found;
    };
    copy_numeric(column("n_molecules"), out.cell_molecules);
    copy_numeric(column("n_nuclear"), out.cell_nuclear);
    copy_numeric(column("first_row"), out.first_row);
    copy_numeric(column("last_row"), out.last_row);
    copy_numeric(column("mean_x"), out.mean_x);
    copy_numeric(column("mean_y"), out.mean_y);
    copy_numeric(column("mean_z"), out.mean_z);
    copy_numeric(column("stored_radius"), out.stored_radius);
    copy_numeric(column("stored_distance_sum"), out.stored_distance_sum);
    if (table->GetColumnByName("mean_radius")) {
      copy_numeric(column("mean_radius"), out.mean_radius);
    }
    out.from_cache = true;
    return out;
  } catch (const std::exception&) {
    return std::nullopt;
  }
}

void write_cell_summary_cache(
    const std::string& path,
    const std::string& key,
    const RunCellSummary& summary) {
  try {
    auto metadata = std::make_shared<arrow::KeyValueMetadata>();
    metadata->Append("celladmix_cache_key", key);
    metadata->Append("n_molecules", std::to_string(summary.n_molecules));
    metadata->Append("has_overlaps_nucleus", summary.has_overlaps_nucleus ? "1" : "0");
    std::vector<std::shared_ptr<arrow::Field>> fields = {
        arrow::field("n_molecules", arrow::int64()),
        arrow::field("n_nuclear", arrow::int64()),
        arrow::field("first_row", arrow::int64()),
        arrow::field("last_row", arrow::int64()),
        arrow::field("mean_x", arrow::float64()),
        arrow::field("mean_y", arrow::float64()),
        arrow::field("mean_z", arrow::float64()),
        arrow::field("stored_radius", arrow::float64()),
        arrow::field("stored_distance_sum", arrow::float64()),
    };
    std::vector<std::shared_ptr<arrow::Array>> arrays = {
        build_array<std::int64_t, arrow::Int64Builder>(summary.cell_molecules),
        build_array<std::int64_t, arrow::Int64Builder>(summary.cell_nuclear),
        build_array<std::int64_t, arrow::Int64Builder>(summary.first_row),
        build_array<std::int64_t, arrow::Int64Builder>(summary.last_row),
        build_array<double, arrow::DoubleBuilder>(summary.mean_x),
        build_array<double, arrow::DoubleBuilder>(summary.mean_y),
        build_array<double, arrow::DoubleBuilder>(summary.mean_z),
        build_array<double, arrow::DoubleBuilder>(summary.stored_radius),
        build_array<double, arrow::DoubleBuilder>(summary.stored_distance_sum),
    };
    if (!summary.mean_radius.empty()) {
      fields.push_back(arrow::field("mean_radius", arrow::float64()));
      arrays.push_back(build_array<double, arrow::DoubleBuilder>(summary.mean_radius));
    }
    const auto schema = arrow::schema(fields, metadata);
    const auto table = arrow::Table::Make(schema, arrays);
    // Written under a temporary name and renamed, so that a concurrent
    // reader never sees a partial file; a run directory that cannot be
    // written to only loses the cache.
    std::error_code ec;
    std::filesystem::create_directories(std::filesystem::path(path).parent_path(), ec);
    const std::string tmp = path + ".tmp" + std::to_string(std::random_device{}());
    auto sink = arrow_unwrap(arrow::io::FileOutputStream::Open(tmp), "Open summary output");
    auto writer = arrow_unwrap(
        parquet::arrow::FileWriter::Open(*schema, arrow::default_memory_pool(), sink),
        "Open summary writer");
    arrow_check(writer->AddKeyValueMetadata(metadata), "Attach summary metadata");
    arrow_check(
        writer->WriteTable(*table, std::max<std::int64_t>(1, table->num_rows())),
        "Write summary table");
    arrow_check(writer->Close(), "Close summary writer");
    arrow_check(sink->Close(), "Close summary sink");
    std::filesystem::rename(tmp, path);
  } catch (const std::exception&) {
  }
}

// One decoded row group of molecule coordinates.
struct CoordinateBlock {
  std::vector<int> cell;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> nucleus;
  std::vector<double> distance;  // from a centroid of the row's cell (x and y)
};

void check_cells(const std::vector<int>& cell, std::size_t n_cells) {
  for (const int c : cell) {
    if (c < 0 || static_cast<std::size_t>(c) >= n_cells) {
      throw std::runtime_error("cell_idx out of range in molecules.parquet");
    }
  }
}

}  // namespace

// --- Per-cell summary ---

std::string run_cell_summary_cache_path(const std::string& run_path_or_dir) {
  const auto manifest = read_run_manifest(run_path_or_dir);
  return (std::filesystem::path(manifest.paths.scores_dir) / "cell_molecule_summary.parquet").string();
}

RunCellSummary run_cell_summary(
    const std::string& run_path_or_dir,
    const RunCellSummaryOptions& options) {
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  const CellTable cells = load_run_cells(run_path_or_dir);
  const std::size_t n_cells = cells.cell_ids.size();
  const std::string key = cell_summary_key(manifest);
  const std::string cache_path = run_cell_summary_cache_path(run_path_or_dir);
  const int threads = std::max(1, options.num_threads);

  std::optional<RunCellSummary> summary;
  if (options.use_cache) summary = read_cell_summary_cache(cache_path, key, n_cells);
  const ParquetFileInfo molecules(manifest.paths.molecules_parquet);
  const int n_groups = molecules.layout.num_groups();
  bool changed = false;

  if (!summary) {
    RunCellSummary out;
    out.n_molecules = molecules.layout.n_rows;
    out.has_overlaps_nucleus = molecules.has("overlaps_nucleus");
    out.cell_molecules.assign(n_cells, 0);
    out.cell_nuclear.assign(n_cells, 0);
    out.first_row.assign(n_cells, -1);
    out.last_row.assign(n_cells, -1);
    out.mean_x.assign(n_cells, 0.0);
    out.mean_y.assign(n_cells, 0.0);
    out.mean_z.assign(n_cells, 0.0);
    out.stored_radius.assign(n_cells, 0.0);
    out.stored_distance_sum.assign(n_cells, 0.0);
    std::vector<int> columns = {
        molecules.column("cell_idx"), molecules.column("x"), molecules.column("y"), molecules.column("z")};
    if (out.has_overlaps_nucleus) columns.push_back(molecules.column("overlaps_nucleus"));
    std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
    const bool has_nucleus = out.has_overlaps_nucleus;
    ordered_parallel<CoordinateBlock>(
        n_groups, threads,
        [&](int worker, int group) {
          auto& reader = readers[static_cast<std::size_t>(worker)];
          if (!reader) reader = molecules.open();
          const auto table = read_row_group(*reader, group, columns);
          CoordinateBlock block;
          copy_numeric(table->column(0), block.cell);
          copy_numeric(table->column(1), block.x);
          copy_numeric(table->column(2), block.y);
          copy_numeric(table->column(3), block.z);
          if (has_nucleus) copy_numeric(table->column(4), block.nucleus);
          check_cells(block.cell, n_cells);
          block.distance.resize(block.cell.size());
          for (std::size_t i = 0; i < block.cell.size(); ++i) {
            const std::size_t c = static_cast<std::size_t>(block.cell[i]);
            const double dx = block.x[i] - cells.centroid_x[c];
            const double dy = block.y[i] - cells.centroid_y[c];
            block.distance[i] = std::sqrt(dx * dx + dy * dy);
          }
          return block;
        },
        [&](int group, CoordinateBlock& block) {
          std::int64_t row = molecules.layout.start[static_cast<std::size_t>(group)];
          for (std::size_t i = 0; i < block.cell.size(); ++i, ++row) {
            const std::size_t c = static_cast<std::size_t>(block.cell[i]);
            if (out.cell_molecules[c] == 0) out.first_row[c] = row;
            out.last_row[c] = row;
            out.cell_molecules[c] += 1;
            // Sums in row order: they are the sums a pass over the whole
            // table accumulates.
            out.mean_x[c] += block.x[i];
            out.mean_y[c] += block.y[i];
            out.mean_z[c] += block.z[i];
            out.stored_distance_sum[c] += block.distance[i];
            out.stored_radius[c] = std::max(out.stored_radius[c], block.distance[i]);
            if (has_nucleus && block.nucleus[i] > 0) out.cell_nuclear[c] += 1;
          }
        });
    for (std::size_t c = 0; c < n_cells; ++c) {
      const double n = static_cast<double>(out.cell_molecules[c] == 0 ? 1 : out.cell_molecules[c]);
      out.mean_x[c] /= n;
      out.mean_y[c] /= n;
      out.mean_z[c] /= n;
    }
    summary = std::move(out);
    changed = true;
  }

  if (options.mean_radius && summary->mean_radius.size() != n_cells) {
    summary->mean_radius.assign(n_cells, 0.0);
    const std::vector<int> columns = {
        molecules.column("cell_idx"), molecules.column("x"), molecules.column("y")};
    std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
    ordered_parallel<CoordinateBlock>(
        n_groups, threads,
        [&](int worker, int group) {
          auto& reader = readers[static_cast<std::size_t>(worker)];
          if (!reader) reader = molecules.open();
          const auto table = read_row_group(*reader, group, columns);
          CoordinateBlock block;
          copy_numeric(table->column(0), block.cell);
          copy_numeric(table->column(1), block.x);
          copy_numeric(table->column(2), block.y);
          check_cells(block.cell, n_cells);
          block.distance.resize(block.cell.size());
          for (std::size_t i = 0; i < block.cell.size(); ++i) {
            const std::size_t c = static_cast<std::size_t>(block.cell[i]);
            const double dx = block.x[i] - summary->mean_x[c];
            const double dy = block.y[i] - summary->mean_y[c];
            block.distance[i] = std::sqrt(dx * dx + dy * dy);
          }
          return block;
        },
        [&](int, CoordinateBlock& block) {
          for (std::size_t i = 0; i < block.cell.size(); ++i) {
            double& radius = summary->mean_radius[static_cast<std::size_t>(block.cell[i])];
            radius = std::max(radius, block.distance[i]);
          }
        });
    changed = true;
  }

  if (changed && options.use_cache) {
    write_cell_summary_cache(cache_path, key, *summary);
    summary->from_cache = false;
  }
  return *summary;
}

// --- Per-cell factor counts ---

namespace {

struct LabelBlock {
  std::vector<int> cell;
  std::vector<int> label;
};

// The label file of a labeling: molecules.parquet itself for the run's own
// labels, the member's file otherwise (checked to exist and to match).
std::string labeling_path(const std::string& run_path_or_dir, const RunManifest& manifest, int member) {
  if (member < 0) return manifest.paths.molecules_parquet;
  const std::string path = ensemble_labels_parquet_path(run_path_or_dir, member);
  if (!std::filesystem::exists(path)) {
    throw std::runtime_error(
        "ensemble member " + std::to_string(member) +
        " has no persisted labels; run ensure_ensemble_labels first");
  }
  return path;
}

void require_same_rows(const ParquetFileInfo& labels, const ParquetFileInfo& molecules) {
  if (labels.layout.n_rows != molecules.layout.n_rows) {
    throw std::runtime_error("ensemble member labels do not match molecules.parquet row count");
  }
}

}  // namespace

int run_labeling_max_label(
    const std::string& run_path_or_dir,
    int ensemble_member,
    int num_threads) {
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  const ParquetFileInfo molecules(manifest.paths.molecules_parquet);
  std::unique_ptr<ParquetFileInfo> label_file;
  if (ensemble_member >= 0) {
    label_file = std::make_unique<ParquetFileInfo>(labeling_path(run_path_or_dir, manifest, ensemble_member));
    require_same_rows(*label_file, molecules);
  }
  const ParquetFileInfo& file = label_file ? *label_file : molecules;
  const int column = file.column(label_file ? "label" : "factor_label");
  const int threads = std::max(1, num_threads);
  // One reader per thread on the one file.
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
  int largest = -1;
  ordered_parallel<int>(
      file.layout.num_groups(), threads,
      [&](int worker, int group) {
        auto& reader = readers[static_cast<std::size_t>(worker)];
        if (!reader) reader = file.open();
        const auto table = read_row_group(*reader, group, {column});
        std::vector<int> labels;
        copy_numeric(table->column(0), labels);
        int group_largest = -1;
        for (const int label : labels) group_largest = std::max(group_largest, label);
        return group_largest;
      },
      [&](int, int& group_largest) { largest = std::max(largest, group_largest); });
  return largest;
}

RunCellFactorCounts run_cell_factor_counts(
    const std::string& run_path_or_dir,
    int ensemble_member,
    int num_threads,
    int min_factors) {
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  const std::size_t n_cells = load_run_cells(run_path_or_dir).cell_ids.size();
  const ParquetFileInfo molecules(manifest.paths.molecules_parquet);
  const bool member = ensemble_member >= 0;
  std::unique_ptr<ParquetFileInfo> label_file;
  if (member) {
    label_file = std::make_unique<ParquetFileInfo>(labeling_path(run_path_or_dir, manifest, ensemble_member));
    require_same_rows(*label_file, molecules);
  }
  const int threads = std::max(1, num_threads);
  std::vector<int> columns = {molecules.column("cell_idx")};
  if (!member) columns.push_back(molecules.column("factor_label"));
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
  std::vector<std::unique_ptr<LabelRowReader>> label_readers(static_cast<std::size_t>(threads));

  RunCellFactorCounts out;
  out.n_cells = static_cast<int>(n_cells);
  out.cell_molecules.assign(n_cells, 0);
  std::size_t width = static_cast<std::size_t>(
      std::max({1, min_factors, static_cast<int>(manifest.n_factors)}));
  std::vector<int> counts(n_cells * width, 0);
  auto widen = [&](std::size_t new_width) {
    std::vector<int> wider(n_cells * new_width, 0);
    for (std::size_t c = 0; c < n_cells; ++c) {
      std::copy(counts.begin() + static_cast<std::ptrdiff_t>(c * width),
                counts.begin() + static_cast<std::ptrdiff_t>((c + 1) * width),
                wider.begin() + static_cast<std::ptrdiff_t>(c * new_width));
    }
    counts.swap(wider);
    width = new_width;
  };

  ordered_parallel<LabelBlock>(
      molecules.layout.num_groups(), threads,
      [&](int worker, int group) {
        auto& reader = readers[static_cast<std::size_t>(worker)];
        if (!reader) reader = molecules.open();
        const auto table = read_row_group(*reader, group, columns);
        LabelBlock block;
        copy_numeric(table->column(0), block.cell);
        if (member) {
          auto& labels = label_readers[static_cast<std::size_t>(worker)];
          if (!labels) labels = std::make_unique<LabelRowReader>(*label_file);
          labels->read(molecules.layout.start[static_cast<std::size_t>(group)],
                       static_cast<std::int64_t>(block.cell.size()), block.label);
        } else {
          copy_numeric(table->column(1), block.label);
        }
        return block;
      },
      [&](int, LabelBlock& block) {
        for (std::size_t i = 0; i < block.cell.size(); ++i) {
          const int cell = block.cell[i];
          if (cell < 0 || static_cast<std::size_t>(cell) >= n_cells) continue;
          out.cell_molecules[static_cast<std::size_t>(cell)] += 1;
          const int label = block.label[i];
          if (label < 0) continue;
          if (label > out.max_label) out.max_label = label;
          if (static_cast<std::size_t>(label) >= width) widen(static_cast<std::size_t>(label) + 1);
          counts[static_cast<std::size_t>(cell) * width + static_cast<std::size_t>(label)] += 1;
        }
      });

  const std::size_t final_width = static_cast<std::size_t>(std::max(out.max_label + 1, std::max(min_factors, 0)));
  if (final_width != width) {
    std::vector<int> resized(n_cells * final_width, 0);
    const std::size_t keep = std::min(width, final_width);
    for (std::size_t c = 0; c < n_cells; ++c) {
      std::copy(counts.begin() + static_cast<std::ptrdiff_t>(c * width),
                counts.begin() + static_cast<std::ptrdiff_t>(c * width + keep),
                resized.begin() + static_cast<std::ptrdiff_t>(c * final_width));
    }
    counts.swap(resized);
  }
  out.n_factors = static_cast<int>(final_width);
  out.counts = std::move(counts);
  return out;
}

// --- Molecules of chosen cells ---

namespace {

struct SubsetBlock {
  std::vector<int> cell;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> label;
  std::vector<std::int64_t> row;
};

}  // namespace

CellMoleculeLoader make_run_cell_molecule_loader(
    const std::string& run_path_or_dir,
    const RunCellSummary& summary,
    int ensemble_member,
    int num_threads) {
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  auto molecules = std::make_shared<ParquetFileInfo>(manifest.paths.molecules_parquet);
  if (molecules->layout.n_rows != summary.n_molecules) {
    throw std::runtime_error("cell molecule summary does not match molecules.parquet");
  }
  const bool member = ensemble_member >= 0;
  std::shared_ptr<ParquetFileInfo> label_file;
  if (member) {
    label_file = std::make_shared<ParquetFileInfo>(labeling_path(run_path_or_dir, manifest, ensemble_member));
    require_same_rows(*label_file, *molecules);
  }
  const int threads = std::max(1, num_threads);
  const RunCellSummary* cell_summary = &summary;

  return [molecules, label_file, member, threads, cell_summary](
             const std::vector<int>& cells, CellMoleculeSubset& subset) {
    const std::size_t n_cells = cell_summary->cell_molecules.size();
    if (subset.members_by_cell.size() != n_cells) subset.members_by_cell.resize(n_cells);
    if (subset.loaded.size() != n_cells) subset.loaded.resize(n_cells, 0);
    std::vector<char> wanted(n_cells, 0);
    std::vector<std::pair<std::int64_t, std::int64_t>> ranges;
    std::int64_t to_load = 0;
    for (const int cell : cells) {
      if (cell < 0 || static_cast<std::size_t>(cell) >= n_cells) continue;
      const std::size_t c = static_cast<std::size_t>(cell);
      if (subset.loaded[c] || wanted[c]) continue;
      wanted[c] = 1;
      if (cell_summary->cell_molecules[c] > 0) {
        ranges.emplace_back(cell_summary->first_row[c], cell_summary->last_row[c]);
        to_load += cell_summary->cell_molecules[c];
      }
    }
    const std::int64_t held = static_cast<std::int64_t>(subset.table.x.size());
    require_molecule_table_capacity(
        held + to_load,
        "Scoring the cells sampled for this score (lower candidate_pairs_per_type_pair "
        "or max_cells_per_type_pair to sample fewer)");
    const std::vector<int> groups = row_groups_for_ranges(molecules->layout, std::move(ranges));
    const std::size_t total = static_cast<std::size_t>(held + to_load);
    subset.table.x.reserve(total);
    subset.table.y.reserve(total);
    subset.table.z.reserve(total);
    subset.table.cell_index.reserve(total);
    subset.labels.reserve(total);
    subset.source_row.reserve(total);

    std::vector<int> columns = {
        molecules->column("cell_idx"), molecules->column("x"), molecules->column("y"), molecules->column("z")};
    if (!member) columns.push_back(molecules->column("factor_label"));
    std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
    std::vector<std::unique_ptr<LabelRowReader>> label_readers(static_cast<std::size_t>(threads));
    ordered_parallel<SubsetBlock>(
        static_cast<int>(groups.size()), threads,
        [&](int worker, int task) {
          const int group = groups[static_cast<std::size_t>(task)];
          auto& reader = readers[static_cast<std::size_t>(worker)];
          if (!reader) reader = molecules->open();
          const auto table = read_row_group(*reader, group, columns);
          std::vector<int> cell;
          std::vector<double> x;
          std::vector<double> y;
          std::vector<double> z;
          std::vector<int> label;
          copy_numeric(table->column(0), cell);
          check_cells(cell, n_cells);
          bool any = false;
          for (const int c : cell) {
            if (wanted[static_cast<std::size_t>(c)]) {
              any = true;
              break;
            }
          }
          SubsetBlock block;
          if (!any) return block;
          copy_numeric(table->column(1), x);
          copy_numeric(table->column(2), y);
          copy_numeric(table->column(3), z);
          const std::int64_t start = molecules->layout.start[static_cast<std::size_t>(group)];
          if (member) {
            auto& labels = label_readers[static_cast<std::size_t>(worker)];
            if (!labels) labels = std::make_unique<LabelRowReader>(*label_file);
            labels->read(start, static_cast<std::int64_t>(cell.size()), label);
          } else {
            copy_numeric(table->column(4), label);
          }
          for (std::size_t i = 0; i < cell.size(); ++i) {
            if (!wanted[static_cast<std::size_t>(cell[i])]) continue;
            block.cell.push_back(cell[i]);
            block.x.push_back(x[i]);
            block.y.push_back(y[i]);
            block.z.push_back(z[i]);
            block.label.push_back(label[i]);
            block.row.push_back(start + static_cast<std::int64_t>(i));
          }
          return block;
        },
        [&](int, SubsetBlock& block) {
          for (std::size_t i = 0; i < block.cell.size(); ++i) {
            const int local = static_cast<int>(subset.table.x.size());
            subset.table.x.push_back(block.x[i]);
            subset.table.y.push_back(block.y[i]);
            subset.table.z.push_back(block.z[i]);
            subset.table.cell_index.push_back(block.cell[i]);
            subset.labels.push_back(block.label[i]);
            subset.source_row.push_back(block.row[i]);
            subset.members_by_cell[static_cast<std::size_t>(block.cell[i])].push_back(local);
          }
        });
    if (static_cast<std::int64_t>(subset.table.x.size()) != held + to_load) {
      throw std::runtime_error("molecules.parquet changed since its cell summary was computed");
    }
    for (std::size_t c = 0; c < n_cells; ++c) {
      if (wanted[c]) subset.loaded[c] = 1;
    }
  };
}

// --- Ensemble member labels by blocks ---

namespace {

// Writes one int column `label` in row groups of a fixed size as values
// arrive: the layout of a table written whole with that row-group size.
class LabelFileWriter {
 public:
  LabelFileWriter(const std::string& path, int row_group_size)
      : path_(path),
        tmp_(path + ".tmp" + std::to_string(std::random_device{}())),
        row_group_size_(std::max(row_group_size, 1)),
        schema_(arrow::schema({arrow::field("label", arrow::int32())})) {
    sink_ = arrow_unwrap(arrow::io::FileOutputStream::Open(tmp_), "Open member label output");
    writer_ = arrow_unwrap(
        parquet::arrow::FileWriter::Open(*schema_, arrow::default_memory_pool(), sink_),
        "Open member label writer");
  }

  ~LabelFileWriter() {
    if (!finished_) {
      try {
        if (writer_) (void)writer_->Close();
        if (sink_) (void)sink_->Close();
      } catch (...) {
      }
      std::error_code ec;
      std::filesystem::remove(tmp_, ec);
    }
  }

  void append(const int* values, std::size_t n) {
    buffer_.insert(buffer_.end(), values, values + n);
    const std::size_t group = static_cast<std::size_t>(row_group_size_);
    const std::size_t complete = buffer_.size() / group * group;
    if (complete == 0) return;
    write(complete);
    buffer_.erase(buffer_.begin(), buffer_.begin() + static_cast<std::ptrdiff_t>(complete));
  }

  void finish() {
    if (!buffer_.empty() || rows_written_ == 0) write(buffer_.size());
    buffer_.clear();
    arrow_check(writer_->Close(), "Close member label writer");
    arrow_check(sink_->Close(), "Close member label sink");
    writer_.reset();
    sink_.reset();
    std::filesystem::rename(tmp_, path_);
    finished_ = true;
  }

 private:
  void write(std::size_t n) {
    arrow::Int32Builder builder;
    arrow_check(builder.AppendValues(buffer_.data(), static_cast<std::int64_t>(n)), "Build member labels");
    std::shared_ptr<arrow::Array> array;
    arrow_check(builder.Finish(&array), "Finish member labels");
    const auto table = arrow::Table::Make(schema_, {array});
    arrow_check(
        writer_->WriteTable(
            *table,
            std::max<std::int64_t>(1, std::min<std::int64_t>(static_cast<std::int64_t>(n), row_group_size_))),
        "Write member labels");
    rows_written_ += static_cast<std::int64_t>(n);
  }

  std::string path_;
  std::string tmp_;
  int row_group_size_ = 65536;
  std::shared_ptr<arrow::Schema> schema_;
  std::shared_ptr<arrow::io::FileOutputStream> sink_;
  std::unique_ptr<parquet::arrow::FileWriter> writer_;
  std::vector<int> buffer_;
  std::int64_t rows_written_ = 0;
  bool finished_ = false;
};

struct LabelingBlock {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> gene;
  std::vector<int> cell;
  std::vector<int> label;
};

}  // namespace

void write_ensemble_member_labels(
    const std::string& run_path_or_dir,
    const std::vector<DenseMatrix>& pool,
    const std::vector<int>& pending,
    int selected,
    bool write_selected,
    int num_threads) {
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  const CellTable cells = load_run_cells(run_path_or_dir);
  const auto& opts = manifest.pipeline_options;
  NcvOptions ncv_options;
  ncv_options.k = opts.ncv_k + 1;
  ncv_options.include_self = true;
  ncv_options.within_cell = true;
  const std::string molecule_scoring = resolve_molecule_scoring(opts);
  NcvFeatureTransform transform;
  transform.mode = opts.nmf_variant;
  transform.gene_weights = manifest.nmf_gene_weights;
  transform.target_row_sum = manifest.nmf_transform_target_row_sum;
  const int threads = std::max(1, num_threads);
  const int row_group_size = manifest.storage_options.parquet_row_group_size;

  std::unique_ptr<LabelFileWriter> selected_writer;
  if (write_selected) {
    selected_writer = std::make_unique<LabelFileWriter>(
        ensemble_labels_parquet_path(run_path_or_dir, selected), row_group_size);
  }
  std::vector<std::unique_ptr<LabelFileWriter>> writers;
  for (const int member : pending) {
    writers.push_back(std::make_unique<LabelFileWriter>(
        ensemble_labels_parquet_path(run_path_or_dir, member), row_group_size));
  }

  // The block of molecules being assembled. Blocks end where the cell index
  // changes, so on a run stored cell by cell every cell is projected and
  // smoothed whole; the smoothing graphs depend only on coordinates and are
  // shared by the members of a block.
  TranscriptTable block;
  block.genes = manifest.genes;
  block.cells = cells.cell_ids;
  std::vector<int> block_labels;
  const std::int64_t target_rows = label_block_rows();
  // How far the search for the end of the block has come in the buffer.
  std::int64_t scanned = 0;

  auto label_rows = [&](std::int64_t end) {
    TranscriptTable local;
    local.genes = block.genes;
    const auto take = static_cast<std::ptrdiff_t>(end);
    local.x.assign(block.x.begin(), block.x.begin() + take);
    local.y.assign(block.y.begin(), block.y.begin() + take);
    local.z.assign(block.z.begin(), block.z.begin() + take);
    local.gene_index.assign(block.gene_index.begin(), block.gene_index.begin() + take);
    // The cells of the block are numbered within the block, as the fit
    // numbers the cells of its blocks. Projection and smoothing work cell by
    // cell and split the cells of the table over the threads; with the cell
    // numbers of the whole run, the few thousand cells of a block would all
    // fall to one thread.
    local.cell_index.reserve(static_cast<std::size_t>(end));
    std::unordered_map<int, int> block_cell_of;
    for (std::int64_t i = 0; i < end; ++i) {
      const int cell = block.cell_index[static_cast<std::size_t>(i)];
      if (cell < 0 || static_cast<std::size_t>(cell) >= block.cells.size()) {
        throw std::runtime_error("cell_idx out of range in molecules.parquet");
      }
      auto found = block_cell_of.find(cell);
      if (found == block_cell_of.end()) {
        found = block_cell_of.emplace(cell, static_cast<int>(local.cells.size())).first;
        local.cells.push_back(block.cells[static_cast<std::size_t>(cell)]);
      }
      local.cell_index.push_back(found->second);
    }
    if (selected_writer) selected_writer->append(block_labels.data(), static_cast<std::size_t>(end));
    if (!pending.empty()) {
      const CellGraphs cell_graphs = build_cell_graphs(local, opts.graph_k, threads);
      // Given the graphs the members are independent: they are labeled side
      // by side, each with its share of the threads, and each writes its
      // own file (one member's score matrix and file are the work of one
      // thread, so members one after another would leave threads idle).
      // With two or more threads every member gets at least two, because
      // the projections take a separate code path on one thread and a run
      // must be labeled by the path its thread count selects for the fit;
      // more members than half the threads are labeled in rounds of equal
      // size.
      const int n_pending = static_cast<int>(pending.size());
      const int most = threads >= 2 ? threads / 2 : 1;
      const int rounds = (n_pending + most - 1) / most;
      int first = 0;
      for (int round = 0; round < rounds; ++round) {
        const int size = (n_pending - first + (rounds - round) - 1) / (rounds - round);
        parallelize_on_demand(size, size, 1, [&](int worker, int start, int length) {
          const int member_threads = threads / size + (worker < threads % size ? 1 : 0);
          for (int p = first + start; p < first + start + length; ++p) {
            const auto& member_h = pool[static_cast<std::size_t>(pending[static_cast<std::size_t>(p)])];
            const DenseMatrix scores = molecule_scoring == "gene_loadings"
                ? project_gene_loadings_to_factors(local, member_h, ncv_options, member_threads)
                : is_weighted_ls_variant(opts.nmf_variant)
                    ? project_ncv_to_factors(local, member_h, ncv_options, member_threads)
                    : project_ncv_to_factors_kl(
                          local, member_h, ncv_options, member_threads, 10, 1e-4, 1e-10, transform);
            const auto labels = assign_factors_per_cell(
                local, scores, cell_graphs, opts.same_label_ratio, 20, member_threads);
            writers[static_cast<std::size_t>(p)]->append(labels.data(), labels.size());
          }
        });
        first += size;
      }
    }
    block.x.erase(block.x.begin(), block.x.begin() + take);
    block.y.erase(block.y.begin(), block.y.begin() + take);
    block.z.erase(block.z.begin(), block.z.begin() + take);
    block.gene_index.erase(block.gene_index.begin(), block.gene_index.begin() + take);
    block.cell_index.erase(block.cell_index.begin(), block.cell_index.begin() + take);
    block_labels.erase(block_labels.begin(), block_labels.begin() + take);
  };

  const ParquetFileInfo molecules(manifest.paths.molecules_parquet);
  const std::vector<int> columns = {
      molecules.column("x"), molecules.column("y"), molecules.column("z"),
      molecules.column("gene_idx"), molecules.column("cell_idx"), molecules.column("factor_label")};
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
  ordered_parallel<LabelingBlock>(
      molecules.layout.num_groups(), threads,
      [&](int worker, int group) {
        auto& reader = readers[static_cast<std::size_t>(worker)];
        if (!reader) reader = molecules.open();
        const auto table = read_row_group(*reader, group, columns);
        LabelingBlock rows;
        copy_numeric(table->column(0), rows.x);
        copy_numeric(table->column(1), rows.y);
        copy_numeric(table->column(2), rows.z);
        copy_numeric(table->column(3), rows.gene);
        copy_numeric(table->column(4), rows.cell);
        copy_numeric(table->column(5), rows.label);
        return rows;
      },
      [&](int, LabelingBlock& rows) {
        block.x.insert(block.x.end(), rows.x.begin(), rows.x.end());
        block.y.insert(block.y.end(), rows.y.begin(), rows.y.end());
        block.z.insert(block.z.end(), rows.z.begin(), rows.z.end());
        block.gene_index.insert(block.gene_index.end(), rows.gene.begin(), rows.gene.end());
        block.cell_index.insert(block.cell_index.end(), rows.cell.begin(), rows.cell.end());
        block_labels.insert(block_labels.end(), rows.label.begin(), rows.label.end());
        while (true) {
          const std::int64_t end = label_block_end(block.cell_index, target_rows, false, &scanned);
          if (end < 0) break;
          label_rows(end);
        }
      });
  while (!block.cell_index.empty()) {
    label_rows(label_block_end(block.cell_index, target_rows, true, &scanned));
  }

  if (selected_writer) selected_writer->finish();
  for (auto& writer : writers) writer->finish();
}

// --- Position statistics ---

namespace {

struct PositionBlock {
  std::vector<int> code;          // cell-type code of the row's cell (-1: left out)
  std::vector<char> nuclear;
  std::vector<char> has_relative;  // the cell has a positive mean distance
  std::vector<double> relative;    // distance / mean distance of the cell
  std::vector<std::vector<int>> labels;  // one per labeling
};

}  // namespace

std::vector<std::vector<std::vector<PositionAccumulator>>> accumulate_factor_positions(
    const std::string& run_path_or_dir,
    const RunCellSummary& summary,
    const std::vector<int>& cell_code,
    int n_codes,
    const std::vector<int>& labelings,
    int num_threads) {
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  const CellTable cells = load_run_cells(run_path_or_dir);
  const std::size_t n_cells = cells.cell_ids.size();
  if (cell_code.size() != n_cells || summary.cell_molecules.size() != n_cells) {
    throw std::runtime_error("cell codes and the cell summary must cover the cells of the run");
  }
  const ParquetFileInfo molecules(manifest.paths.molecules_parquet);
  const bool has_nucleus = molecules.has("overlaps_nucleus");
  const int threads = std::max(1, num_threads);
  const std::size_t n_labelings = labelings.size();

  std::vector<double> cell_mean_distance(n_cells, 0.0);
  for (std::size_t c = 0; c < n_cells; ++c) {
    if (summary.cell_molecules[c] > 0) {
      cell_mean_distance[c] =
          summary.stored_distance_sum[c] / static_cast<double>(summary.cell_molecules[c]);
    }
  }

  std::vector<std::unique_ptr<ParquetFileInfo>> label_files(n_labelings);
  bool own = false;
  for (std::size_t l = 0; l < n_labelings; ++l) {
    if (labelings[l] < 0) {
      own = true;
    } else {
      label_files[l] = std::make_unique<ParquetFileInfo>(
          labeling_path(run_path_or_dir, manifest, labelings[l]));
      require_same_rows(*label_files[l], molecules);
    }
  }
  std::vector<int> columns = {molecules.column("cell_idx"), molecules.column("x"), molecules.column("y")};
  int nucleus_col = -1;
  int label_col = -1;
  if (has_nucleus) {
    nucleus_col = static_cast<int>(columns.size());
    columns.push_back(molecules.column("overlaps_nucleus"));
  }
  if (own) {
    label_col = static_cast<int>(columns.size());
    columns.push_back(molecules.column("factor_label"));
  }
  // Open files: one reader of molecules.parquet per thread for the whole
  // pass, and one label file per thread at a time, opened for the row group
  // being decoded and closed after it (with a reader per thread and
  // labeling, threads x labelings files would be open at once, more than
  // the usual limit of 1,024 on a machine with many threads). Opening costs
  // little: the footer of each label file was read once, above.
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));

  std::vector<std::vector<std::vector<PositionAccumulator>>> acc(
      n_labelings,
      std::vector<std::vector<PositionAccumulator>>(static_cast<std::size_t>(std::max(n_codes, 0))));

  ordered_parallel<PositionBlock>(
      molecules.layout.num_groups(), threads,
      [&](int worker, int group) {
        auto& reader = readers[static_cast<std::size_t>(worker)];
        if (!reader) reader = molecules.open();
        const auto table = read_row_group(*reader, group, columns);
        std::vector<int> cell;
        std::vector<double> x;
        std::vector<double> y;
        std::vector<int> nucleus;
        copy_numeric(table->column(0), cell);
        copy_numeric(table->column(1), x);
        copy_numeric(table->column(2), y);
        if (has_nucleus) copy_numeric(table->column(nucleus_col), nucleus);
        check_cells(cell, n_cells);
        const std::size_t n = cell.size();
        PositionBlock block;
        block.code.resize(n);
        block.nuclear.assign(n, 0);
        block.has_relative.assign(n, 0);
        block.relative.assign(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
          const std::size_t c = static_cast<std::size_t>(cell[i]);
          block.code[i] = cell_code[c];
          if (has_nucleus && nucleus[i] > 0) block.nuclear[i] = 1;
          const double mean = cell_mean_distance[c];
          if (mean > 0.0) {
            const double dx = x[i] - cells.centroid_x[c];
            const double dy = y[i] - cells.centroid_y[c];
            block.relative[i] = std::sqrt(dx * dx + dy * dy) / mean;
            block.has_relative[i] = 1;
          }
        }
        block.labels.resize(n_labelings);
        for (std::size_t l = 0; l < n_labelings; ++l) {
          if (labelings[l] < 0) {
            copy_numeric(table->column(label_col), block.labels[l]);
          } else {
            LabelRowReader labels(*label_files[l]);
            labels.read(
                molecules.layout.start[static_cast<std::size_t>(group)],
                static_cast<std::int64_t>(n), block.labels[l]);
          }
        }
        return block;
      },
      [&](int, PositionBlock& block) {
        const std::size_t n = block.code.size();
        for (std::size_t l = 0; l < n_labelings; ++l) {
          auto& by_code = acc[l];
          const auto& labels = block.labels[l];
          for (std::size_t i = 0; i < n; ++i) {
            const int code = block.code[i];
            if (code < 0) continue;
            const int label = labels[i];
            if (label < 0) continue;
            auto& row = by_code[static_cast<std::size_t>(code)];
            if (static_cast<std::size_t>(label) >= row.size()) row.resize(static_cast<std::size_t>(label) + 1);
            auto& a = row[static_cast<std::size_t>(label)];
            a.n += 1;
            if (block.nuclear[i]) a.nuclear += 1;
            if (block.has_relative[i]) {
              a.relative_sum += block.relative[i];
              a.n_relative += 1;
            }
          }
        }
      });
  return acc;
}

// --- Cell-by-gene counts of a run ---

namespace {

// The counts of one row group: stretches of rows of one cell, each as
// sorted (gene, count) entries.
struct CountStretches {
  std::vector<int> cell;                 // cell of each stretch
  std::vector<std::int64_t> start;       // first entry of each stretch, and the end of the last
  std::vector<std::int32_t> gene;
  std::vector<std::uint32_t> count;
};

// Append the sorted (gene, count) entries of genes[first, last) to out.
void append_counted(std::vector<int>& genes, std::size_t first, std::size_t last,
                    std::vector<std::int32_t>& out_gene, std::vector<std::uint32_t>& out_count) {
  std::sort(genes.begin() + static_cast<std::ptrdiff_t>(first), genes.begin() + static_cast<std::ptrdiff_t>(last));
  std::size_t i = first;
  while (i < last) {
    std::size_t j = i + 1;
    while (j < last && genes[j] == genes[i]) ++j;
    out_gene.push_back(static_cast<std::int32_t>(genes[i]));
    out_count.push_back(static_cast<std::uint32_t>(j - i));
    i = j;
  }
}

// Merge sorted entries [b_first, b_last) of b into the sorted tail
// [a_first, end) of a.
void merge_into_tail(std::vector<std::int32_t>& a_gene, std::vector<std::uint32_t>& a_count, std::size_t a_first,
                     const std::vector<std::int32_t>& b_gene, const std::vector<std::uint32_t>& b_count,
                     std::size_t b_first, std::size_t b_last) {
  std::vector<std::int32_t> gene;
  std::vector<std::uint32_t> count;
  gene.reserve(a_gene.size() - a_first + (b_last - b_first));
  count.reserve(gene.capacity());
  std::size_t i = a_first;
  std::size_t j = b_first;
  while (i < a_gene.size() || j < b_last) {
    if (j >= b_last || (i < a_gene.size() && a_gene[i] < b_gene[j])) {
      gene.push_back(a_gene[i]);
      count.push_back(a_count[i]);
      ++i;
    } else if (i >= a_gene.size() || b_gene[j] < a_gene[i]) {
      gene.push_back(b_gene[j]);
      count.push_back(b_count[j]);
      ++j;
    } else {
      gene.push_back(a_gene[i]);
      count.push_back(a_count[i] + b_count[j]);
      ++i;
      ++j;
    }
  }
  a_gene.resize(a_first);
  a_count.resize(a_first);
  a_gene.insert(a_gene.end(), gene.begin(), gene.end());
  a_count.insert(a_count.end(), count.begin(), count.end());
}

}  // namespace

CellGeneCounts collect_run_cell_gene_counts(const std::string& run_path_or_dir, int num_threads) {
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  const CellTable cells = load_run_cells(run_path_or_dir);
  CellGeneCounts out;
  out.cell_ids = cells.cell_ids;
  out.genes = manifest.genes;
  out.cell_x = cells.centroid_x;
  out.cell_y = cells.centroid_y;
  const std::size_t n_cells = out.cell_ids.size();
  const std::size_t n_genes = out.genes.size();
  const ParquetFileInfo molecules(manifest.paths.molecules_parquet);
  const std::vector<int> columns = {molecules.column("cell_idx"), molecules.column("gene_idx")};
  const int threads = std::max(1, num_threads);
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));

  // Room for one and a half entries per molecule is reserved and not given
  // back: memory that is reserved and never written takes no place, and
  // growing the arrays step by step would hold two copies of them at each
  // step. The entries number at most the molecules, and the entries
  // appended below for cells in several stretches at most half of those.
  const std::size_t n_molecules = static_cast<std::size_t>(molecules.layout.n_rows);
  out.gene.reserve(n_molecules + n_molecules / 2);
  out.count.reserve(n_molecules + n_molecules / 2);

  // Stretches in row order: the cell of each and where its entries start.
  std::vector<int> stretch_cell;
  std::vector<std::int64_t> stretch_start;
  std::vector<char> seen(n_cells, 0);
  bool repeated = false;   // a cell has molecules in more than one stretch
  ordered_parallel<CountStretches>(
      molecules.layout.num_groups(), threads,
      [&](int worker, int group) {
        auto& reader = readers[static_cast<std::size_t>(worker)];
        if (!reader) reader = molecules.open();
        const auto table = read_row_group(*reader, group, columns);
        std::vector<int> cell;
        std::vector<int> gene;
        copy_numeric(table->column(0), cell);
        copy_numeric(table->column(1), gene);
        check_cells(cell, n_cells);
        for (const int g : gene) {
          if (g < 0 || static_cast<std::size_t>(g) >= n_genes) {
            throw std::runtime_error("gene_idx out of range in molecules.parquet");
          }
        }
        CountStretches stretches;
        stretches.gene.reserve(gene.size() / 2);
        stretches.count.reserve(gene.size() / 2);
        std::size_t first = 0;
        while (first < cell.size()) {
          std::size_t last = first + 1;
          while (last < cell.size() && cell[last] == cell[first]) ++last;
          stretches.cell.push_back(cell[first]);
          stretches.start.push_back(static_cast<std::int64_t>(stretches.gene.size()));
          append_counted(gene, first, last, stretches.gene, stretches.count);
          first = last;
        }
        stretches.start.push_back(static_cast<std::int64_t>(stretches.gene.size()));
        return stretches;
      },
      [&](int, CountStretches& stretches) {
        for (std::size_t s = 0; s < stretches.cell.size(); ++s) {
          const int cell = stretches.cell[s];
          const std::size_t first = static_cast<std::size_t>(stretches.start[s]);
          const std::size_t last = static_cast<std::size_t>(stretches.start[s + 1]);
          if (!stretch_cell.empty() && stretch_cell.back() == cell) {
            // The cell continues from the row group before.
            merge_into_tail(out.gene, out.count, static_cast<std::size_t>(stretch_start.back()),
                            stretches.gene, stretches.count, first, last);
            continue;
          }
          if (seen[static_cast<std::size_t>(cell)]) repeated = true;
          seen[static_cast<std::size_t>(cell)] = 1;
          stretch_cell.push_back(cell);
          stretch_start.push_back(static_cast<std::int64_t>(out.gene.size()));
          out.gene.insert(out.gene.end(), stretches.gene.begin() + static_cast<std::ptrdiff_t>(first),
                          stretches.gene.begin() + static_cast<std::ptrdiff_t>(last));
          out.count.insert(out.count.end(), stretches.count.begin() + static_cast<std::ptrdiff_t>(first),
                           stretches.count.begin() + static_cast<std::ptrdiff_t>(last));
        }
      });
  stretch_start.push_back(static_cast<std::int64_t>(out.gene.size()));

  out.begin.assign(n_cells, 0);
  out.end.assign(n_cells, 0);
  if (!repeated) {
    // Every cell lies in one stretch (a run stored cell by cell, in any
    // order of the cells): the entries stay where they were appended.
    for (std::size_t s = 0; s < stretch_cell.size(); ++s) {
      out.begin[static_cast<std::size_t>(stretch_cell[s])] = stretch_start[s];
      out.end[static_cast<std::size_t>(stretch_cell[s])] = stretch_start[s + 1];
    }
    return out;
  }

  // Some cells lie in several stretches (a run written tile by tile splits
  // the cells that reach over a tile border). When they hold less than half
  // of the entries, the stretches of each such cell are merged into new
  // entries appended at the end and the other cells stay in place; the
  // entries of the merged stretches remain unused.
  std::vector<std::size_t> order(stretch_cell.size());
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    return stretch_cell[a] < stretch_cell[b];
  });
  std::vector<int> n_stretches(n_cells, 0);
  for (const int cell : stretch_cell) n_stretches[static_cast<std::size_t>(cell)] += 1;
  std::int64_t split_entries = 0;
  for (std::size_t s = 0; s < stretch_cell.size(); ++s) {
    if (n_stretches[static_cast<std::size_t>(stretch_cell[s])] > 1) split_entries += stretch_start[s + 1] - stretch_start[s];
  }
  if (2 * split_entries <= static_cast<std::int64_t>(out.gene.size())) {
    std::vector<std::int32_t> merged_gene;
    std::vector<std::uint32_t> merged_count;
    std::size_t at = 0;
    while (at < order.size()) {
      const std::size_t cell = static_cast<std::size_t>(stretch_cell[order[at]]);
      if (n_stretches[cell] == 1) {
        out.begin[cell] = stretch_start[order[at]];
        out.end[cell] = stretch_start[order[at] + 1];
        ++at;
        continue;
      }
      merged_gene.clear();
      merged_count.clear();
      for (; at < order.size() && static_cast<std::size_t>(stretch_cell[order[at]]) == cell; ++at) {
        merge_into_tail(merged_gene, merged_count, 0, out.gene, out.count,
                        static_cast<std::size_t>(stretch_start[order[at]]),
                        static_cast<std::size_t>(stretch_start[order[at] + 1]));
      }
      out.begin[cell] = static_cast<std::int64_t>(out.gene.size());
      out.gene.insert(out.gene.end(), merged_gene.begin(), merged_gene.end());
      out.count.insert(out.count.end(), merged_count.begin(), merged_count.end());
      out.end[cell] = static_cast<std::int64_t>(out.gene.size());
    }
    return out;
  }

  // Most entries belong to cells in several stretches (a run in no order
  // of cells): the stretches are put in the order of the cells and those of
  // one cell are merged, with one copy of the entries.
  std::vector<std::int32_t> gene;
  std::vector<std::uint32_t> count;
  gene.reserve(out.gene.size());
  count.reserve(out.count.size());
  std::size_t at = 0;
  for (std::size_t c = 0; c < n_cells; ++c) {
    out.begin[c] = static_cast<std::int64_t>(gene.size());
    const std::size_t cell_first = gene.size();
    bool first_stretch = true;
    while (at < order.size() && static_cast<std::size_t>(stretch_cell[order[at]]) == c) {
      const std::size_t s = order[at];
      const std::size_t first = static_cast<std::size_t>(stretch_start[s]);
      const std::size_t last = static_cast<std::size_t>(stretch_start[s + 1]);
      if (first_stretch) {
        gene.insert(gene.end(), out.gene.begin() + static_cast<std::ptrdiff_t>(first),
                    out.gene.begin() + static_cast<std::ptrdiff_t>(last));
        count.insert(count.end(), out.count.begin() + static_cast<std::ptrdiff_t>(first),
                     out.count.begin() + static_cast<std::ptrdiff_t>(last));
        first_stretch = false;
      } else {
        merge_into_tail(gene, count, cell_first, out.gene, out.count, first, last);
      }
      ++at;
    }
    out.end[c] = static_cast<std::int64_t>(gene.size());
  }
  out.gene = std::move(gene);
  out.count = std::move(count);
  return out;
}

}  // namespace celladmix
