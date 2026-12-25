// Normalized disk-backed input store for source-independent downstream access.

#include "celladmix/input_store.hpp"
#include "celladmix/parallel.hpp"

#include "celladmix/cell_gene_counts.hpp"

#include "celladmix/run_stream.hpp"
#include "celladmix/tabular_mask.hpp"

#include <arrow/api.h>
#include <arrow/csv/api.h>
#include <arrow/io/compressed.h>
#include <arrow/io/api.h>
#include <arrow/util/compression.h>
#include <arrow/util/bit_util.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/file_reader.h>
#include <parquet/statistics.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cctype>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "celladmix/workflow.hpp"

namespace celladmix {
namespace {

template <class T>
T arrow_unwrap(arrow::Result<T>&& result, const char* context) {
  if (!result.ok()) {
    throw std::runtime_error(std::string(context) + ": " + result.status().ToString());
  }
  return std::move(*result);
}

void arrow_check(const arrow::Status& status, const char* context) {
  if (!status.ok()) {
    throw std::runtime_error(std::string(context) + ": " + status.ToString());
  }
}

void ensure_directory(const std::filesystem::path& path) {
  std::error_code ec;
  std::filesystem::create_directories(path, ec);
  if (ec) {
    throw std::runtime_error("Could not create directory '" + path.string() + "': " + ec.message());
  }
}

std::string normalize_path_for_store(const std::string& path) {
  if (path.empty()) {
    return {};
  }
  std::error_code ec;
  const auto absolute = std::filesystem::absolute(std::filesystem::path(path), ec);
  if (ec) {
    return path;
  }
  const auto canonical = std::filesystem::weakly_canonical(absolute, ec);
  return ec ? absolute.string() : canonical.string();
}

bool file_exists(const std::string& path) {
  return !path.empty() && std::filesystem::exists(std::filesystem::path(path));
}

std::string dirname_of(const std::string& path) {
  return std::filesystem::path(path).parent_path().string();
}

std::string join_path(const std::string& base, const std::string& child) {
  if (child.empty()) {
    return base;
  }
  const auto child_path = std::filesystem::path(child);
  if (child_path.is_absolute()) {
    return child_path.string();
  }
  return (std::filesystem::path(base) / child_path).string();
}

std::string resolve_xenium_manifest_path(const std::string& path_or_dir) {
  const auto path = std::filesystem::path(path_or_dir);
  if (std::filesystem::is_directory(path)) {
    return (path / "experiment.xenium").string();
  }
  return path.string();
}

std::string file_fingerprint(const std::string& path) {
  const auto fs_path = std::filesystem::path(path);
  if (!std::filesystem::exists(fs_path)) {
    return normalize_path_for_store(path) + "|missing";
  }
  std::error_code ec;
  const auto size = std::filesystem::file_size(fs_path, ec);
  const auto size_text = ec ? std::string("size?") : std::to_string(size);
  ec.clear();
  const auto mtime = std::filesystem::last_write_time(fs_path, ec);
  const auto mtime_ticks = std::chrono::duration_cast<std::chrono::nanoseconds>(
      mtime.time_since_epoch()).count();
  const auto mtime_text = ec ? std::string("mtime?") : std::to_string(mtime_ticks);
  return normalize_path_for_store(path) + "|" + size_text + "|" + mtime_text;
}

std::string combined_fingerprint(const std::vector<std::string>& paths) {
  std::ostringstream out;
  for (const auto& path : paths) {
    if (path.empty()) {
      continue;
    }
    out << file_fingerprint(path) << "\n";
  }
  return out.str();
}

// 64-bit FNV-1a hash.
class Fnv1a64 {
 public:
  void update(const char* data, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i) {
      state_ ^= static_cast<unsigned char>(data[i]);
      state_ *= 1099511628211ULL;
    }
  }
  void update(const std::string& text) { update(text.data(), text.size()); }
  std::string hex() const {
    std::ostringstream out;
    out << std::hex << std::setw(16) << std::setfill('0') << state_;
    return out.str();
  }

 private:
  std::uint64_t state_ = 1469598103934665603ULL;
};

constexpr std::uintmax_t kWholeFileHashLimit = std::uintmax_t{1} << 20;
constexpr std::uintmax_t kEdgeHashBytes = std::uintmax_t{4} << 20;

// Hash bytes [offset, offset + length) of an open file.
void hash_file_range(std::ifstream& in, std::uintmax_t offset, std::uintmax_t length, Fnv1a64& hash) {
  in.clear();
  in.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
  std::vector<char> buffer(1 << 16);
  while (length > 0 && in) {
    const auto chunk = static_cast<std::size_t>(std::min<std::uintmax_t>(length, buffer.size()));
    in.read(buffer.data(), static_cast<std::streamsize>(chunk));
    const auto got = static_cast<std::size_t>(in.gcount());
    if (got == 0) break;
    hash.update(buffer.data(), got);
    length -= got;
  }
}

// One source file of a store: its name as recorded in the signature (relative
// to the bundle directory) and its present path.
struct SourceFile {
  std::string name;
  std::string path;
};

std::string source_file_name(const std::string& path, const std::string& base_dir) {
  const auto fs_path = std::filesystem::path(path);
  if (!base_dir.empty()) {
    const auto relative = fs_path.lexically_normal().lexically_relative(
        std::filesystem::path(base_dir).lexically_normal());
    const auto text = relative.generic_string();
    if (!text.empty() && text.rfind("..", 0) != 0) {
      return text;
    }
  }
  return fs_path.filename().generic_string();
}

std::vector<SourceFile> make_source_files(const std::vector<std::string>& paths, const std::string& base_dir) {
  std::vector<SourceFile> out;
  for (const auto& path : paths) {
    if (!path.empty()) {
      out.push_back({source_file_name(path, base_dir), path});
    }
  }
  return out;
}

std::uintmax_t file_size_or_zero(const std::string& path) {
  std::error_code ec;
  const auto size = std::filesystem::file_size(std::filesystem::path(path), ec);
  return ec ? 0 : size;
}

// One line per file: name|size|signature.
std::string combined_source_signature(const std::vector<SourceFile>& files) {
  std::ostringstream out;
  for (const auto& file : files) {
    if (!file_exists(file.path)) {
      out << file.name << "|missing\n";
      continue;
    }
    out << file.name << "|" << file_size_or_zero(file.path) << "|"
        << input_file_content_signature(file.path) << "\n";
  }
  return out.str();
}

std::vector<std::string> split_lines(const std::string& text) {
  std::vector<std::string> out;
  std::istringstream in(text);
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty()) out.push_back(line);
  }
  return out;
}

std::string line_name(const std::string& line) {
  return line.substr(0, line.find('|'));
}

// The first file whose recorded signature line differs from the present one,
// described in a few words.
std::string describe_signature_difference(const std::string& recorded, const std::string& present) {
  const auto old_lines = split_lines(recorded);
  const auto new_lines = split_lines(present);
  for (const auto& line : new_lines) {
    const auto name = line_name(line);
    const auto match = std::find_if(old_lines.begin(), old_lines.end(), [&](const std::string& old) {
      return line_name(old) == name;
    });
    if (match == old_lines.end()) {
      return "source file " + name + " is not among the recorded source files";
    }
    if (*match != line) {
      return "content signature of source file " + name + " differs from the recorded one";
    }
  }
  for (const auto& line : old_lines) {
    const auto name = line_name(line);
    if (std::none_of(new_lines.begin(), new_lines.end(), [&](const std::string& current) {
          return line_name(current) == name;
        })) {
      return "recorded source file " + name + " is not among the present source files";
    }
  }
  return "source files differ from the recorded ones";
}

// File names and sizes of a fingerprint (lines "path|size|mtime" or
// "path|missing"), for stores recorded without a content signature.
std::vector<std::pair<std::string, std::string>> fingerprint_names_and_sizes(const std::string& fingerprint) {
  std::vector<std::pair<std::string, std::string>> out;
  for (const auto& line : split_lines(fingerprint)) {
    const auto last = line.rfind('|');
    if (last == std::string::npos) continue;
    if (line.compare(last + 1, std::string::npos, "missing") == 0) {
      out.emplace_back(std::filesystem::path(line.substr(0, last)).filename().generic_string(), "missing");
      continue;
    }
    const auto middle = line.rfind('|', last == 0 ? 0 : last - 1);
    if (middle == std::string::npos || middle >= last) continue;
    out.emplace_back(
        std::filesystem::path(line.substr(0, middle)).filename().generic_string(),
        line.substr(middle + 1, last - middle - 1));
  }
  return out;
}

std::vector<std::pair<std::string, std::string>> present_names_and_sizes(const std::vector<SourceFile>& files) {
  std::vector<std::pair<std::string, std::string>> out;
  for (const auto& file : files) {
    out.emplace_back(
        std::filesystem::path(file.path).filename().generic_string(),
        file_exists(file.path) ? std::to_string(file_size_or_zero(file.path)) : std::string("missing"));
  }
  return out;
}

std::string file_extension_lower(const std::string& path) {
  std::string ext = std::filesystem::path(path).extension().string();
  if (!ext.empty() && ext.front() == '.') {
    ext.erase(ext.begin());
  }
  std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char ch) {
    return static_cast<char>(std::tolower(ch));
  });
  return ext;
}

bool has_suffix(const std::string& value, const std::string& suffix) {
  return value.size() >= suffix.size() &&
      value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0;
}

bool is_gzip_path(const std::string& path) {
  std::string lower = path;
  std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char ch) {
    return static_cast<char>(std::tolower(ch));
  });
  return has_suffix(lower, ".gz");
}

std::string logical_file_extension_lower(const std::string& path) {
  std::string lower = path;
  std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char ch) {
    return static_cast<char>(std::tolower(ch));
  });
  if (has_suffix(lower, ".gz")) {
    lower.resize(lower.size() - 3);
  }
  return file_extension_lower(lower);
}

bool is_parquet_extension(const std::string& ext) {
  return ext == "parquet" || ext == "pq";
}

bool is_delimited_text_extension(const std::string& ext) {
  return ext == "csv" || ext == "tsv";
}

std::shared_ptr<arrow::io::InputStream> open_delimited_input_stream(
    const std::string& path,
    const char* context) {
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), context);
  if (!is_gzip_path(path)) {
    return input;
  }
  auto codec = arrow_unwrap(
      arrow::util::Codec::Create(arrow::Compression::GZIP),
      "Create gzip codec");
  return arrow_unwrap(
      arrow::io::CompressedInputStream::Make(codec.get(), input),
      "Open gzip-compressed tabular input");
}

std::string crop_signature(const std::vector<CropBox>& crops) {
  nlohmann::json out = nlohmann::json::array();
  for (const auto& crop : crops) {
    out.push_back({
        {"crop_id", crop.crop_id},
        {"xmin", crop.xmin},
        {"xmax", crop.xmax},
        {"ymin", crop.ymin},
        {"ymax", crop.ymax},
        {"zmin", crop.zmin},
        {"zmax", crop.zmax},
        {"has_z", crop.has_z}});
  }
  return out.dump();
}

std::string xenium_filter_signature(const XeniumLoadOptions& options) {
  nlohmann::json out{
      {"crops", nlohmann::json::parse(crop_signature(options.crops))},
      {"cell_filter", options.cell_filter},
      {"gene_filter", options.gene_filter},
      {"min_qv", options.min_qv},
      {"keep_unassigned", options.keep_unassigned},
      {"keep_non_gene", options.keep_non_gene},
      {"read_cells", options.read_cells},
      {"prefer_parquet", options.prefer_parquet}};
  // recorded only when given, so stores built without them stay compatible
  if (!options.feature_classes.empty()) out["feature_classes"] = options.feature_classes;
  if (!options.panel_feature_classes.empty()) out["panel_feature_classes"] = options.panel_feature_classes;
  return out.dump();
}

std::string tabular_filter_signature(
    const TabularSourceSpec& source,
    const TabularLoadOptions& options) {
  return nlohmann::json{
      {"crops", nlohmann::json::parse(crop_signature(options.crops))},
      {"min_qv", options.min_qv},
      {"keep_unassigned", options.keep_unassigned},
      {"x_col", source.x_col},
      {"y_col", source.y_col},
      {"z_col", source.z_col},
      {"gene_col", source.gene_col},
      {"qv_col", source.qv_col},
      {"cell_id_col", source.cell_id_col},
      {"segmentation_mask_path", normalize_path_for_store(source.segmentation_mask_path)},
      {"cell_type_col", source.cell_type_col},
      {"cell_metadata_path", normalize_path_for_store(source.cell_metadata_path)},
      {"cell_metadata_cell_id_col", source.cell_metadata_cell_id_col},
      {"cell_metadata_cell_type_col", source.cell_metadata_cell_type_col},
      {"sample_id_col", source.sample_id_col},
      {"fov_id_col", source.fov_id_col},
      {"sample_id", source.sample_id},
      {"fov_id", source.fov_id}}.dump();
}

std::unordered_set<std::string> make_string_filter_set(const std::vector<std::string>& values) {
  std::unordered_set<std::string> out;
  out.reserve(values.size());
  for (const auto& value : values) {
    if (!value.empty()) {
      out.insert(value);
    }
  }
  return out;
}

bool passes_string_filter(
    const std::string& value,
    const std::unordered_set<std::string>& filter) {
  return filter.empty() || filter.find(value) != filter.end();
}

// Filter signature with the parts that do not depend on the store's
// location: the directories of the tabular side files are dropped (their
// content enters the source signature), and the gene panel's control list is
// dropped when the source is not available to read it from.
std::string comparable_filter_signature(const std::string& signature, bool source_available) {
  try {
    auto json = nlohmann::json::parse(signature);
    if (!json.is_object()) return signature;
    for (const char* key : {"segmentation_mask_path", "cell_metadata_path"}) {
      if (json.contains(key) && json[key].is_string()) {
        json[key] = std::filesystem::path(json[key].get<std::string>()).filename().generic_string();
      }
    }
    if (!source_available) {
      json.erase("panel_feature_classes");
    }
    return json.dump();
  } catch (...) {
    return signature;
  }
}

// What a check of an existing store against the requested source found.
struct ExistingStoreCheck {
  bool exists = false;        // a readable store manifest is present
  bool compatible = false;    // the store matches the source and the filters
  bool usable = false;        // compatible and holds what is required
  std::string reason;         // why the store is not usable, when it exists
  bool manifest_changed = false;  // source record was updated (to be written)
  std::string notice;         // one-line notice about how the store matched
  InputStoreManifest manifest;
};

// Two-tier comparison of an existing store with the present source files.
// Tier 1: the recorded absolute paths, sizes and modification times all
// match. Tier 2: the content signatures (names relative to the bundle,
// sizes, content hashes) match. A store recorded without a content
// signature is accepted on equal file names and sizes, and the signature is
// added.
ExistingStoreCheck check_existing_store(
    const std::string& store_dir,
    const std::string& source_type,
    const std::string& source_path,
    const std::vector<SourceFile>& source_files,
    const std::string& source_fingerprint,
    const std::string& filter_signature,
    bool require_molecules) {
  ExistingStoreCheck out;
  const auto paths = make_input_store_paths(store_dir);
  if (!file_exists(paths.manifest_json)) {
    return out;
  }
  try {
    out.manifest = read_input_store_manifest(store_dir);
  } catch (const std::exception& ex) {
    out.exists = true;
    out.reason = std::string("the store manifest could not be read (") + ex.what() + ")";
    return out;
  }
  out.exists = true;
  auto& manifest = out.manifest;
  const std::string current_version = InputStoreManifest{}.format_version;
  if (manifest.format_version != current_version) {
    out.reason = "store format version " + manifest.format_version + " differs from " + current_version;
    return out;
  }
  if (manifest.source_type != source_type) {
    out.reason = "source type " + manifest.source_type + " differs from " + source_type;
    return out;
  }
  if (comparable_filter_signature(manifest.filter_signature, true) !=
      comparable_filter_signature(filter_signature, true)) {
    out.reason = "filter settings differ from those the store was built with";
    return out;
  }
  const bool tier1 = manifest.source_path == source_path && manifest.source_fingerprint == source_fingerprint;
  if (!tier1) {
    const std::string present_signature = combined_source_signature(source_files);
    if (!manifest.source_signature.empty()) {
      if (manifest.source_signature != present_signature) {
        out.reason = describe_signature_difference(manifest.source_signature, present_signature);
        return out;
      }
      out.notice = "Source files at " + source_path +
          " match the input store's recorded content; reusing the store";
    } else {
      const auto recorded = fingerprint_names_and_sizes(manifest.source_fingerprint);
      const auto present = present_names_and_sizes(source_files);
      if (recorded != present) {
        out.reason = manifest.source_path == source_path
            ? "source file sizes differ from the recorded ones"
            : "source path differs from the recorded " + manifest.source_path +
                " and the file names or sizes differ";
        return out;
      }
      out.notice = "Input store recorded without a content signature: source files at " + source_path +
          " have the recorded names and sizes; reusing the store and recording the signature";
    }
    manifest.source_path = source_path;
    manifest.source_fingerprint = source_fingerprint;
    manifest.source_signature = present_signature;
    out.manifest_changed = true;
  }
  out.compatible = true;
  if (!manifest.has_cell_gene_counts) {
    out.reason = "the store holds no cell-gene counts";
    return out;
  }
  if (require_molecules && !manifest.has_molecules) {
    out.reason = "the store holds counts but no molecules";
    return out;
  }
  out.usable = true;
  return out;
}

std::shared_ptr<arrow::Array> build_string_array(const std::vector<std::string>& values) {
  arrow::StringBuilder builder;
  arrow_check(builder.Reserve(static_cast<int64_t>(values.size())), "Reserve string builder");
  for (const auto& value : values) {
    arrow_check(builder.Append(value), "Append string");
  }
  return arrow_unwrap(builder.Finish(), "Finish string array");
}

std::shared_ptr<arrow::Array> build_double_array(const std::vector<double>& values) {
  arrow::DoubleBuilder builder;
  arrow_check(builder.Reserve(static_cast<int64_t>(values.size())), "Reserve double builder");
  for (double value : values) {
    arrow_check(builder.Append(value), "Append double");
  }
  return arrow_unwrap(builder.Finish(), "Finish double array");
}

std::shared_ptr<arrow::Array> build_int32_array(const std::vector<int>& values) {
  arrow::Int32Builder builder;
  arrow_check(builder.Reserve(static_cast<int64_t>(values.size())), "Reserve int32 builder");
  for (int value : values) {
    arrow_check(builder.Append(value), "Append int32");
  }
  return arrow_unwrap(builder.Finish(), "Finish int32 array");
}

std::shared_ptr<arrow::Array> build_int64_array(const std::vector<std::int64_t>& values) {
  arrow::Int64Builder builder;
  arrow_check(builder.Reserve(static_cast<int64_t>(values.size())), "Reserve int64 builder");
  for (std::int64_t value : values) {
    arrow_check(builder.Append(value), "Append int64");
  }
  return arrow_unwrap(builder.Finish(), "Finish int64 array");
}

void write_parquet_table(
    const std::shared_ptr<arrow::Table>& table,
    const std::filesystem::path& path,
    int row_group_size) {
  ensure_directory(path.parent_path());
  auto sink = arrow_unwrap(arrow::io::FileOutputStream::Open(path.string()), "Open parquet output");
  auto writer = arrow_unwrap(
      parquet::arrow::FileWriter::Open(*table->schema(), arrow::default_memory_pool(), sink),
      "Open parquet writer");
  arrow_check(
      writer->WriteTable(
          *table,
          std::max<int64_t>(
              1,
              std::min<int64_t>(
                  table->num_rows(),
                  static_cast<int64_t>(std::max(row_group_size, 1))))),
      "Write parquet table");
  arrow_check(writer->Close(), "Close parquet writer");
  arrow_check(sink->Close(), "Close parquet sink");
}

std::shared_ptr<arrow::Table> read_parquet_table(const std::filesystem::path& path) {
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path.string()), "Open parquet input");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open parquet reader");
  auto reader = arrow_unwrap(builder.Build(), "Build parquet reader");
  reader->set_use_threads(true);
  std::shared_ptr<arrow::Table> table;
  arrow_check(reader->ReadTable(&table), "Read parquet table");
  return table;
}

std::shared_ptr<arrow::Table> read_delimited_table_as_strings(
    const std::filesystem::path& path,
    const std::string& id_col,
    const std::string& label_col) {
  auto input = open_delimited_input_stream(path.string(), "Open tabular metadata input");
  auto read_options = arrow::csv::ReadOptions::Defaults();
  auto parse_options = arrow::csv::ParseOptions::Defaults();
  auto convert_options = arrow::csv::ConvertOptions::Defaults();
  read_options.block_size = 1 << 20;
  const auto ext = logical_file_extension_lower(path.string());
  if (ext == "tsv") {
    parse_options.delimiter = '\t';
  }
  convert_options.column_types[id_col] = arrow::utf8();
  convert_options.column_types[label_col] = arrow::utf8();
  auto reader = arrow_unwrap(
      arrow::csv::TableReader::Make(
          arrow::io::default_io_context(),
          input,
          read_options,
          parse_options,
          convert_options),
      "Create tabular metadata reader");
  return arrow_unwrap(reader->Read(), "Read tabular metadata table");
}

int column_index(const std::shared_ptr<arrow::Table>& table, const std::string& name) {
  const int idx = table->schema()->GetFieldIndex(name);
  if (idx < 0) {
    throw std::runtime_error("Column '" + name + "' not found in store parquet");
  }
  return idx;
}

bool has_column(const std::shared_ptr<arrow::Table>& table, const std::string& name) {
  return table->schema()->GetFieldIndex(name) >= 0;
}

std::vector<int> read_int32_column(const std::shared_ptr<arrow::Table>& table, const std::string& name) {
  const auto column = table->column(column_index(table, name));
  std::vector<int> out(static_cast<std::size_t>(column->length()));
  int64_t offset = 0;
  for (const auto& chunk : column->chunks()) {
    if (chunk->type_id() == arrow::Type::INT32) {
      const auto arr = std::static_pointer_cast<arrow::Int32Array>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) out[static_cast<std::size_t>(offset + i)] = arr->Value(i);
    } else if (chunk->type_id() == arrow::Type::INT64) {
      const auto arr = std::static_pointer_cast<arrow::Int64Array>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) out[static_cast<std::size_t>(offset + i)] = static_cast<int>(arr->Value(i));
    } else {
      throw std::runtime_error("Column '" + name + "' must be int32/int64");
    }
    offset += chunk->length();
  }
  return out;
}

std::vector<std::int64_t> read_int64_column(const std::shared_ptr<arrow::Table>& table, const std::string& name) {
  const auto column = table->column(column_index(table, name));
  std::vector<std::int64_t> out(static_cast<std::size_t>(column->length()));
  int64_t offset = 0;
  for (const auto& chunk : column->chunks()) {
    if (chunk->type_id() == arrow::Type::INT64) {
      const auto arr = std::static_pointer_cast<arrow::Int64Array>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) out[static_cast<std::size_t>(offset + i)] = arr->Value(i);
    } else if (chunk->type_id() == arrow::Type::INT32) {
      const auto arr = std::static_pointer_cast<arrow::Int32Array>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) out[static_cast<std::size_t>(offset + i)] = arr->Value(i);
    } else {
      throw std::runtime_error("Column '" + name + "' must be int32/int64");
    }
    offset += chunk->length();
  }
  return out;
}

std::vector<double> read_double_column(const std::shared_ptr<arrow::Table>& table, const std::string& name) {
  const auto column = table->column(column_index(table, name));
  std::vector<double> out(static_cast<std::size_t>(column->length()));
  int64_t offset = 0;
  for (const auto& chunk : column->chunks()) {
    if (chunk->type_id() == arrow::Type::DOUBLE) {
      const auto arr = std::static_pointer_cast<arrow::DoubleArray>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) out[static_cast<std::size_t>(offset + i)] = arr->Value(i);
    } else if (chunk->type_id() == arrow::Type::FLOAT) {
      const auto arr = std::static_pointer_cast<arrow::FloatArray>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) out[static_cast<std::size_t>(offset + i)] = arr->Value(i);
    } else {
      throw std::runtime_error("Column '" + name + "' must be float/double");
    }
    offset += chunk->length();
  }
  return out;
}

std::vector<std::string> read_string_column(const std::shared_ptr<arrow::Table>& table, const std::string& name) {
  const auto column = table->column(column_index(table, name));
  std::vector<std::string> out;
  out.reserve(static_cast<std::size_t>(column->length()));
  for (const auto& chunk : column->chunks()) {
    if (chunk->type_id() == arrow::Type::STRING) {
      const auto arr = std::static_pointer_cast<arrow::StringArray>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) out.push_back(arr->IsNull(i) ? "" : arr->GetString(i));
    } else if (chunk->type_id() == arrow::Type::LARGE_STRING) {
      const auto arr = std::static_pointer_cast<arrow::LargeStringArray>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) out.push_back(arr->IsNull(i) ? "" : arr->GetString(i));
    } else if (chunk->type_id() == arrow::Type::INT32) {
      // Integer identifiers (e.g. the cell ids of 2022 Xenium bundles) are
      // read as their decimal strings, as the transcript loader does.
      const auto arr = std::static_pointer_cast<arrow::Int32Array>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) {
        out.push_back(arr->IsNull(i) ? "" : std::to_string(arr->Value(i)));
      }
    } else if (chunk->type_id() == arrow::Type::INT64) {
      const auto arr = std::static_pointer_cast<arrow::Int64Array>(chunk);
      for (int64_t i = 0; i < arr->length(); ++i) {
        out.push_back(arr->IsNull(i) ? "" : std::to_string(arr->Value(i)));
      }
    } else {
      throw std::runtime_error("Column '" + name + "' must be string or integer");
    }
  }
  return out;
}

std::unordered_map<std::string, std::string> read_cell_type_metadata(
    const TabularSourceSpec& source) {
  std::unordered_map<std::string, std::string> out;
  if (source.cell_metadata_path.empty() || source.cell_metadata_cell_type_col.empty()) {
    return out;
  }
  if (source.cell_metadata_cell_id_col.empty()) {
    throw std::runtime_error("cell_metadata_cell_id_col must be provided when cell metadata is supplied");
  }

  const auto path = std::filesystem::path(source.cell_metadata_path);
  const std::string ext = logical_file_extension_lower(path.string());
  std::shared_ptr<arrow::Table> table;
  if (is_parquet_extension(ext)) {
    table = read_parquet_table(path);
  } else if (is_delimited_text_extension(ext)) {
    table = read_delimited_table_as_strings(
        path,
        source.cell_metadata_cell_id_col,
        source.cell_metadata_cell_type_col);
  } else {
    throw std::runtime_error(
        "Unsupported cell metadata file format for '" + source.cell_metadata_path + "'");
  }

  if (!has_column(table, source.cell_metadata_cell_id_col)) {
    throw std::runtime_error(
        "Column '" + source.cell_metadata_cell_id_col + "' not found in cell metadata sidecar");
  }
  if (!has_column(table, source.cell_metadata_cell_type_col)) {
    throw std::runtime_error(
        "Column '" + source.cell_metadata_cell_type_col + "' not found in cell metadata sidecar");
  }

  const auto cell_ids = read_string_column(table, source.cell_metadata_cell_id_col);
  const auto cell_types = read_string_column(table, source.cell_metadata_cell_type_col);
  if (cell_ids.size() != cell_types.size()) {
    throw std::runtime_error("Cell metadata sidecar has inconsistent column lengths");
  }

  out.reserve(cell_ids.size());
  for (std::size_t i = 0; i < cell_ids.size(); ++i) {
    if (cell_ids[i].empty()) {
      continue;
    }
    const auto inserted = out.emplace(cell_ids[i], cell_types[i]);
    if (!inserted.second && inserted.first->second != cell_types[i]) {
      throw std::runtime_error(
          "Cell metadata sidecar contains conflicting labels for cell '" + cell_ids[i] + "'");
    }
  }
  return out;
}

std::string cell_type_for_cell(
    const std::unordered_map<std::string, std::string>& cell_type_by_cell,
    const std::string& cell_id) {
  const auto it = cell_type_by_cell.find(cell_id);
  return it == cell_type_by_cell.end() ? std::string() : it->second;
}

struct UnionBounds {
  bool active = false;
  double xmin = 0.0;
  double xmax = 0.0;
  double ymin = 0.0;
  double ymax = 0.0;
  double zmin = 0.0;
  double zmax = 0.0;
  bool has_z = false;
};

UnionBounds union_bounds(const std::vector<CropBox>& crops) {
  UnionBounds out;
  if (crops.empty()) {
    return out;
  }
  out.active = true;
  out.xmin = crops.front().xmin;
  out.xmax = crops.front().xmax;
  out.ymin = crops.front().ymin;
  out.ymax = crops.front().ymax;
  out.zmin = crops.front().zmin;
  out.zmax = crops.front().zmax;
  out.has_z = crops.front().has_z;
  for (std::size_t i = 1; i < crops.size(); ++i) {
    out.xmin = std::min(out.xmin, crops[i].xmin);
    out.xmax = std::max(out.xmax, crops[i].xmax);
    out.ymin = std::min(out.ymin, crops[i].ymin);
    out.ymax = std::max(out.ymax, crops[i].ymax);
    out.zmin = std::min(out.zmin, crops[i].zmin);
    out.zmax = std::max(out.zmax, crops[i].zmax);
    out.has_z = out.has_z || crops[i].has_z;
  }
  return out;
}

std::string assign_crop_id(double x, double y, double z, const std::vector<CropBox>& crops) {
  if (crops.empty()) {
    return {};
  }
  for (const auto& crop : crops) {
    if (x < crop.xmin || x > crop.xmax || y < crop.ymin || y > crop.ymax) {
      continue;
    }
    if (crop.has_z && (z < crop.zmin || z > crop.zmax)) {
      continue;
    }
    return crop.crop_id;
  }
  return {};
}

bool passes_union_bounds(double x, double y, double z, const UnionBounds& bounds) {
  if (!std::isfinite(x) || !std::isfinite(y)) {
    return false;
  }
  if (!bounds.active) {
    return true;
  }
  if (x < bounds.xmin || x > bounds.xmax || y < bounds.ymin || y > bounds.ymax) {
    return false;
  }
  if (bounds.has_z && (!std::isfinite(z) || z < bounds.zmin || z > bounds.zmax)) {
    return false;
  }
  return true;
}

bool is_unassigned_cell_id(const std::string& cell_id) {
  return cell_id.empty() ||
      cell_id == "0" ||
      cell_id == "-1" ||
      cell_id == "NA" ||
      cell_id == "NaN" ||
      cell_id == "null" ||
      cell_id == "UNASSIGNED" ||
      cell_id == "unassigned" ||
      cell_id == "cell_0";
}

int parse_bool_or_missing(const std::string& value) {
  if (value.empty()) {
    return -1;
  }
  std::string lower;
  lower.reserve(value.size());
  for (const char ch : value) {
    lower.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(ch))));
  }
  if (lower == "true" || lower == "t" || lower == "yes" || lower == "y") {
    return 1;
  }
  if (lower == "false" || lower == "f" || lower == "no" || lower == "n") {
    return 0;
  }
  try {
    return std::stod(value) != 0.0 ? 1 : 0;
  } catch (...) {
    return -1;
  }
}

struct NumericArrayView {
  enum class Kind { Invalid, Double, Float, Int64, Int32, Int16, Int8, UInt64, UInt32, UInt16, UInt8, Fallback };

  const uint8_t* null_bitmap = nullptr;
  int64_t offset = 0;
  Kind kind = Kind::Invalid;
  const arrow::DoubleArray* double_arr = nullptr;
  const arrow::FloatArray* float_arr = nullptr;
  const arrow::Int64Array* int64_arr = nullptr;
  const arrow::Int32Array* int32_arr = nullptr;
  const arrow::Int16Array* int16_arr = nullptr;
  const arrow::Int8Array* int8_arr = nullptr;
  const arrow::UInt64Array* uint64_arr = nullptr;
  const arrow::UInt32Array* uint32_arr = nullptr;
  const arrow::UInt16Array* uint16_arr = nullptr;
  const arrow::UInt8Array* uint8_arr = nullptr;
  std::shared_ptr<arrow::Array> fallback;

  NumericArrayView() = default;
  explicit NumericArrayView(const std::shared_ptr<arrow::Array>& arr) { reset(arr); }

  void reset(const std::shared_ptr<arrow::Array>& arr) {
    null_bitmap = nullptr;
    offset = 0;
    kind = Kind::Invalid;
    double_arr = nullptr;
    float_arr = nullptr;
    int64_arr = nullptr;
    int32_arr = nullptr;
    int16_arr = nullptr;
    int8_arr = nullptr;
    uint64_arr = nullptr;
    uint32_arr = nullptr;
    uint16_arr = nullptr;
    uint8_arr = nullptr;
    fallback.reset();
    if (!arr) return;
    null_bitmap = arr->null_bitmap_data();
    offset = arr->offset();
    switch (arr->type_id()) {
      case arrow::Type::DOUBLE: double_arr = static_cast<const arrow::DoubleArray*>(arr.get()); kind = Kind::Double; break;
      case arrow::Type::FLOAT: float_arr = static_cast<const arrow::FloatArray*>(arr.get()); kind = Kind::Float; break;
      case arrow::Type::INT64: int64_arr = static_cast<const arrow::Int64Array*>(arr.get()); kind = Kind::Int64; break;
      case arrow::Type::INT32: int32_arr = static_cast<const arrow::Int32Array*>(arr.get()); kind = Kind::Int32; break;
      case arrow::Type::INT16: int16_arr = static_cast<const arrow::Int16Array*>(arr.get()); kind = Kind::Int16; break;
      case arrow::Type::INT8: int8_arr = static_cast<const arrow::Int8Array*>(arr.get()); kind = Kind::Int8; break;
      case arrow::Type::UINT64: uint64_arr = static_cast<const arrow::UInt64Array*>(arr.get()); kind = Kind::UInt64; break;
      case arrow::Type::UINT32: uint32_arr = static_cast<const arrow::UInt32Array*>(arr.get()); kind = Kind::UInt32; break;
      case arrow::Type::UINT16: uint16_arr = static_cast<const arrow::UInt16Array*>(arr.get()); kind = Kind::UInt16; break;
      case arrow::Type::UINT8: uint8_arr = static_cast<const arrow::UInt8Array*>(arr.get()); kind = Kind::UInt8; break;
      default: fallback = arr; kind = Kind::Fallback; break;
    }
  }

  bool is_valid(int64_t i) const {
    if (kind == Kind::Invalid) return false;
    return null_bitmap == nullptr || arrow::bit_util::GetBit(null_bitmap, offset + i);
  }

  double value(int64_t i) const {
    if (!is_valid(i)) return std::numeric_limits<double>::quiet_NaN();
    switch (kind) {
      case Kind::Double: return double_arr->Value(i);
      case Kind::Float: return static_cast<double>(float_arr->Value(i));
      case Kind::Int64: return static_cast<double>(int64_arr->Value(i));
      case Kind::Int32: return static_cast<double>(int32_arr->Value(i));
      case Kind::Int16: return static_cast<double>(int16_arr->Value(i));
      case Kind::Int8: return static_cast<double>(int8_arr->Value(i));
      case Kind::UInt64: return static_cast<double>(uint64_arr->Value(i));
      case Kind::UInt32: return static_cast<double>(uint32_arr->Value(i));
      case Kind::UInt16: return static_cast<double>(uint16_arr->Value(i));
      case Kind::UInt8: return static_cast<double>(uint8_arr->Value(i));
      case Kind::Fallback: {
        auto scalar = arrow_unwrap(fallback->GetScalar(i), "Read numeric scalar");
        return std::stod(scalar->ToString());
      }
      default: break;
    }
    return std::numeric_limits<double>::quiet_NaN();
  }

  int64_t int64_value(int64_t i) const {
    if (!is_valid(i)) return -1;
    switch (kind) {
      case Kind::Int64: return int64_arr->Value(i);
      case Kind::Int32: return int32_arr->Value(i);
      case Kind::Int16: return int16_arr->Value(i);
      case Kind::Int8: return int8_arr->Value(i);
      case Kind::UInt64: return static_cast<int64_t>(uint64_arr->Value(i));
      case Kind::UInt32: return static_cast<int64_t>(uint32_arr->Value(i));
      case Kind::UInt16: return static_cast<int64_t>(uint16_arr->Value(i));
      case Kind::UInt8: return static_cast<int64_t>(uint8_arr->Value(i));
      case Kind::Double: return static_cast<int64_t>(std::llround(double_arr->Value(i)));
      case Kind::Float: return static_cast<int64_t>(std::llround(float_arr->Value(i)));
      case Kind::Fallback: {
        auto scalar = arrow_unwrap(fallback->GetScalar(i), "Read integer scalar");
        return static_cast<int64_t>(std::stoll(scalar->ToString()));
      }
      default: break;
    }
    return -1;
  }

  std::string string_value(int64_t i) const {
    if (!is_valid(i)) return {};
    switch (kind) {
      case Kind::Int64: return std::to_string(int64_arr->Value(i));
      case Kind::Int32: return std::to_string(int32_arr->Value(i));
      case Kind::Int16: return std::to_string(int16_arr->Value(i));
      case Kind::Int8: return std::to_string(static_cast<int>(int8_arr->Value(i)));
      case Kind::UInt64: return std::to_string(uint64_arr->Value(i));
      case Kind::UInt32: return std::to_string(uint32_arr->Value(i));
      case Kind::UInt16: return std::to_string(uint16_arr->Value(i));
      case Kind::UInt8: return std::to_string(static_cast<unsigned int>(uint8_arr->Value(i)));
      case Kind::Double: {
        std::ostringstream out;
        out << std::setprecision(std::numeric_limits<double>::max_digits10) << double_arr->Value(i);
        return out.str();
      }
      case Kind::Float: {
        std::ostringstream out;
        out << std::setprecision(std::numeric_limits<float>::max_digits10) << float_arr->Value(i);
        return out.str();
      }
      case Kind::Fallback: {
        auto scalar = arrow_unwrap(fallback->GetScalar(i), "Read string scalar");
        return scalar->ToString();
      }
      default: break;
    }
    return {};
  }
};

struct StringArrayView {
  const arrow::StringArray* string_arr = nullptr;
  const arrow::LargeStringArray* large_string_arr = nullptr;
  const arrow::DictionaryArray* dict_arr = nullptr;
  const arrow::StringArray* dict_values = nullptr;
  const arrow::LargeStringArray* dict_large_values = nullptr;
  NumericArrayView dict_indices;
  NumericArrayView numeric_arr;
  NumericArrayView dict_numeric_values;
  bool numeric_mode = false;
  bool dict_numeric_mode = false;
  std::shared_ptr<arrow::Array> fallback;
  std::shared_ptr<arrow::Array> dict_fallback_values;

  StringArrayView() = default;
  explicit StringArrayView(const std::shared_ptr<arrow::Array>& arr) { reset(arr); }

  void reset(const std::shared_ptr<arrow::Array>& arr) {
    string_arr = nullptr;
    large_string_arr = nullptr;
    dict_arr = nullptr;
    dict_values = nullptr;
    dict_large_values = nullptr;
    dict_indices = NumericArrayView();
    numeric_arr = NumericArrayView();
    dict_numeric_values = NumericArrayView();
    numeric_mode = false;
    dict_numeric_mode = false;
    fallback.reset();
    dict_fallback_values.reset();
    if (!arr) return;
    if (arr->type_id() == arrow::Type::STRING) {
      string_arr = static_cast<const arrow::StringArray*>(arr.get());
      return;
    }
    if (arr->type_id() == arrow::Type::LARGE_STRING) {
      large_string_arr = static_cast<const arrow::LargeStringArray*>(arr.get());
      return;
    }
    if (arr->type_id() == arrow::Type::DICTIONARY) {
      dict_arr = static_cast<const arrow::DictionaryArray*>(arr.get());
      const auto dict = dict_arr->dictionary();
      if (dict->type_id() == arrow::Type::STRING) {
        dict_values = static_cast<const arrow::StringArray*>(dict.get());
      } else if (dict->type_id() == arrow::Type::LARGE_STRING) {
        dict_large_values = static_cast<const arrow::LargeStringArray*>(dict.get());
      } else if (
          dict->type_id() == arrow::Type::DOUBLE ||
          dict->type_id() == arrow::Type::FLOAT ||
          dict->type_id() == arrow::Type::INT64 ||
          dict->type_id() == arrow::Type::INT32 ||
          dict->type_id() == arrow::Type::INT16 ||
          dict->type_id() == arrow::Type::INT8 ||
          dict->type_id() == arrow::Type::UINT64 ||
          dict->type_id() == arrow::Type::UINT32 ||
          dict->type_id() == arrow::Type::UINT16 ||
          dict->type_id() == arrow::Type::UINT8) {
        dict_numeric_values.reset(dict);
        dict_numeric_mode = true;
      } else {
        dict_fallback_values = dict;
      }
      dict_indices.reset(dict_arr->indices());
      return;
    }
    if (
        arr->type_id() == arrow::Type::DOUBLE ||
        arr->type_id() == arrow::Type::FLOAT ||
        arr->type_id() == arrow::Type::INT64 ||
        arr->type_id() == arrow::Type::INT32 ||
        arr->type_id() == arrow::Type::INT16 ||
        arr->type_id() == arrow::Type::INT8 ||
        arr->type_id() == arrow::Type::UINT64 ||
        arr->type_id() == arrow::Type::UINT32 ||
        arr->type_id() == arrow::Type::UINT16 ||
        arr->type_id() == arrow::Type::UINT8) {
      numeric_arr.reset(arr);
      numeric_mode = true;
      return;
    }
    fallback = arr;
  }

  std::string value(int64_t i) const {
    if (string_arr != nullptr) return string_arr->IsNull(i) ? std::string() : string_arr->GetString(i);
    if (large_string_arr != nullptr) return large_string_arr->IsNull(i) ? std::string() : large_string_arr->GetString(i);
    if (dict_arr != nullptr && !dict_arr->IsNull(i)) {
      const int64_t idx = dict_indices.int64_value(i);
      if (dict_values != nullptr) return dict_values->GetString(idx);
      if (dict_large_values != nullptr) return dict_large_values->GetString(idx);
      if (dict_numeric_mode) return dict_numeric_values.string_value(idx);
      if (dict_fallback_values != nullptr) {
        auto scalar = arrow_unwrap(dict_fallback_values->GetScalar(idx), "Read dictionary scalar");
        return scalar->ToString();
      }
      return {};
    }
    if (numeric_mode) return numeric_arr.string_value(i);
    if (fallback != nullptr) {
      auto scalar = arrow_unwrap(fallback->GetScalar(i), "Read string scalar");
      return scalar->ToString();
    }
    return {};
  }
};

// The values of a string column of a batch as codes: rows with equal values
// have equal codes, numbered in the order in which the values first occur
// (a missing value is the empty string). A column read as a dictionary is
// coded per dictionary entry, any other per distinct string.
struct BatchStringCodes {
  std::vector<std::int32_t> code;      // per row
  std::vector<std::string> values;     // per code

  explicit BatchStringCodes(const std::shared_ptr<arrow::Array>& array) {
    const StringArrayView view(array);
    const std::int64_t n = array->length();
    code.resize(static_cast<std::size_t>(n));
    if (view.dict_arr != nullptr) {
      std::vector<std::int32_t> by_entry(static_cast<std::size_t>(view.dict_arr->dictionary()->length()), -1);
      std::int32_t null_code = -1;
      for (std::int64_t i = 0; i < n; ++i) {
        if (view.dict_arr->IsNull(i)) {
          if (null_code < 0) {
            null_code = static_cast<std::int32_t>(values.size());
            values.emplace_back();
          }
          code[static_cast<std::size_t>(i)] = null_code;
          continue;
        }
        auto& entry = by_entry[static_cast<std::size_t>(view.dict_indices.int64_value(i))];
        if (entry < 0) {
          entry = static_cast<std::int32_t>(values.size());
          values.push_back(view.value(i));
        }
        code[static_cast<std::size_t>(i)] = entry;
      }
      return;
    }
    std::unordered_map<std::string, std::int32_t> by_value;
    for (std::int64_t i = 0; i < n; ++i) {
      std::string value = view.value(i);
      auto it = by_value.find(value);
      if (it == by_value.end()) {
        it = by_value.emplace(value, static_cast<std::int32_t>(values.size())).first;
        values.push_back(std::move(value));
      }
      code[static_cast<std::size_t>(i)] = it->second;
    }
  }
};

std::size_t find_first_field(
    const std::shared_ptr<arrow::Schema>& schema,
    const std::vector<std::string>& candidates,
    const std::string& label) {
  for (const auto& candidate : candidates) {
    const int idx = schema->GetFieldIndex(candidate);
    if (idx >= 0) return static_cast<std::size_t>(idx);
  }
  throw std::runtime_error("Missing required Xenium parquet column: " + label);
}

std::optional<std::size_t> find_optional_field(
    const std::shared_ptr<arrow::Schema>& schema,
    const std::vector<std::string>& candidates) {
  for (const auto& candidate : candidates) {
    const int idx = schema->GetFieldIndex(candidate);
    if (idx >= 0) return static_cast<std::size_t>(idx);
  }
  return std::nullopt;
}

std::optional<std::pair<double, double>> parquet_numeric_minmax(
    const parquet::ColumnChunkMetaData& column) {
  if (!column.is_stats_set()) return std::nullopt;
  const auto stats = column.statistics();
  if (!stats || !stats->HasMinMax()) return std::nullopt;
  switch (stats->physical_type()) {
    case parquet::Type::DOUBLE: {
      const auto typed = std::static_pointer_cast<parquet::DoubleStatistics>(stats);
      return std::make_pair(static_cast<double>(typed->min()), static_cast<double>(typed->max()));
    }
    case parquet::Type::FLOAT: {
      const auto typed = std::static_pointer_cast<parquet::FloatStatistics>(stats);
      return std::make_pair(static_cast<double>(typed->min()), static_cast<double>(typed->max()));
    }
    case parquet::Type::INT64: {
      const auto typed = std::static_pointer_cast<parquet::Int64Statistics>(stats);
      return std::make_pair(static_cast<double>(typed->min()), static_cast<double>(typed->max()));
    }
    case parquet::Type::INT32: {
      const auto typed = std::static_pointer_cast<parquet::Int32Statistics>(stats);
      return std::make_pair(static_cast<double>(typed->min()), static_cast<double>(typed->max()));
    }
    default: break;
  }
  return std::nullopt;
}

bool row_group_numeric_range_overlaps(
    const parquet::RowGroupMetaData& row_group,
    int column_index,
    double min_value,
    double max_value) {
  if (column_index < 0 || column_index >= row_group.num_columns()) return true;
  const auto column = row_group.ColumnChunk(column_index);
  if (!column) return true;
  const auto minmax = parquet_numeric_minmax(*column);
  if (!minmax.has_value() || !std::isfinite(minmax->first) || !std::isfinite(minmax->second)) return true;
  return !(minmax->second < min_value || minmax->first > max_value);
}

bool row_group_numeric_max_at_least(
    const parquet::RowGroupMetaData& row_group,
    int column_index,
    double min_value) {
  if (column_index < 0 || column_index >= row_group.num_columns()) return true;
  const auto column = row_group.ColumnChunk(column_index);
  if (!column) return true;
  const auto minmax = parquet_numeric_minmax(*column);
  if (!minmax.has_value() || !std::isfinite(minmax->second)) return true;
  return minmax->second >= min_value;
}

std::vector<int> select_row_groups_for_numeric_filters(
    const std::string& path,
    std::size_t x_col,
    std::size_t y_col,
    const std::optional<std::size_t>& z_col,
    const std::optional<std::size_t>& qv_col,
    const UnionBounds& bounds,
    double min_qv) {
  if (bounds.has_z && !z_col.has_value() && (0.0 < bounds.zmin || 0.0 > bounds.zmax)) {
    return {};
  }
  auto parquet_reader = parquet::ParquetFileReader::OpenFile(path, false);
  const auto metadata = parquet_reader->metadata();
  std::vector<int> row_groups;
  row_groups.reserve(static_cast<std::size_t>(metadata->num_row_groups()));
  for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
    const auto row_group = metadata->RowGroup(rg);
    bool keep = true;
    if (bounds.active) {
      keep = keep &&
          row_group_numeric_range_overlaps(*row_group, static_cast<int>(x_col), bounds.xmin, bounds.xmax) &&
          row_group_numeric_range_overlaps(*row_group, static_cast<int>(y_col), bounds.ymin, bounds.ymax);
      if (keep && bounds.has_z && z_col.has_value()) {
        keep = row_group_numeric_range_overlaps(*row_group, static_cast<int>(*z_col), bounds.zmin, bounds.zmax);
      }
    }
    if (keep && min_qv >= 0.0 && qv_col.has_value()) {
      keep = row_group_numeric_max_at_least(*row_group, static_cast<int>(*qv_col), min_qv);
    }
    if (keep) row_groups.push_back(rg);
  }
  return row_groups;
}

void annotate_transcripts_from_cell_table(TranscriptTable& table, const CellTable& cells) {
  if (cells.cell_ids.empty()) return;
  std::unordered_map<std::string, std::size_t> cell_lookup;
  cell_lookup.reserve(cells.cell_ids.size());
  for (std::size_t i = 0; i < cells.cell_ids.size(); ++i) {
    cell_lookup.emplace(cells.cell_ids[i], i);
  }
  const bool add_cell_types = table.cell_types.empty() && !cells.cell_types.empty();
  const bool add_sample_ids = table.sample_ids.empty() && !cells.sample_ids.empty();
  const bool add_fov_ids = table.fov_ids.empty() && !cells.fov_ids.empty();
  if (add_cell_types) table.cell_types.assign(table.size(), "");
  if (add_sample_ids) table.sample_ids.assign(table.size(), "");
  if (add_fov_ids) table.fov_ids.assign(table.size(), "");
  for (std::size_t i = 0; i < table.size(); ++i) {
    const auto it = cell_lookup.find(table.orig_cell_id[i]);
    if (it == cell_lookup.end()) continue;
    const std::size_t cell = it->second;
    if (add_cell_types) table.cell_types[i] = cells.cell_types[cell];
    if (add_sample_ids) table.sample_ids[i] = cells.sample_ids[cell];
    if (add_fov_ids) table.fov_ids[i] = cells.fov_ids[cell];
  }
}

std::vector<std::string> crop_ids_by_cell(
    const TranscriptTable& table,
    const std::vector<std::string>* transcript_crop_ids) {
  std::vector<std::string> out(table.num_cells(), "");
  if (transcript_crop_ids == nullptr || transcript_crop_ids->size() != table.size()) {
    return out;
  }
  for (std::size_t i = 0; i < table.size(); ++i) {
    auto& current = out[static_cast<std::size_t>(table.cell_index[i])];
    if (current.empty()) {
      current = (*transcript_crop_ids)[i];
    }
  }
  return out;
}

CellCountMatrix build_counts_from_table(
    const TranscriptTable& table,
    const CellTable& cells,
    const std::vector<std::string>* transcript_crop_ids) {
  CellCountMatrix out;
  out.genes = table.genes;
  out.cells = cells;
  if (out.cells.cell_ids.empty()) {
    out.cells = infer_cell_table(table);
  }
  const auto by_cell = table.transcripts_by_cell();
  const auto cell_crop_ids = crop_ids_by_cell(table, transcript_crop_ids);
  out.crop_ids = cell_crop_ids;
  out.transcript_counts.reserve(by_cell.size());
  out.indptr.reserve(by_cell.size() + 1);
  out.indptr.push_back(0);
  for (const auto& members : by_cell) {
    std::unordered_map<int, int> gene_counts;
    gene_counts.reserve(members.size());
    for (const int row : members) {
      gene_counts[table.gene_index[static_cast<std::size_t>(row)]] += 1;
    }
    std::vector<std::pair<int, int>> entries;
    entries.reserve(gene_counts.size());
    for (const auto& kv : gene_counts) entries.emplace_back(kv.first, kv.second);
    std::sort(entries.begin(), entries.end());
    for (const auto& entry : entries) {
      out.indices.push_back(entry.first);
      out.values.push_back(static_cast<double>(entry.second));
    }
    out.transcript_counts.push_back(static_cast<int>(members.size()));
    out.indptr.push_back(static_cast<std::int64_t>(out.indices.size()));
  }
  return out;
}

void validate_counts_upgrade_compatibility(
    const CellCountMatrix& existing,
    const CellCountMatrix& candidate,
    const std::string& context) {
  if (existing.genes != candidate.genes) {
    throw std::runtime_error(context + ": full-store gene dictionary differs from existing counts store");
  }
  if (existing.cells.cell_ids != candidate.cells.cell_ids) {
    throw std::runtime_error(context + ": full-store cell dictionary differs from existing counts store");
  }
  if (existing.transcript_counts != candidate.transcript_counts) {
    throw std::runtime_error(context + ": full-store transcript counts differ from existing counts store");
  }
  if (existing.indptr != candidate.indptr ||
      existing.indices != candidate.indices ||
      existing.values != candidate.values) {
    throw std::runtime_error(context + ": full-store sparse cell-gene counts differ from existing counts store");
  }
  if (!existing.crop_ids.empty() && !candidate.crop_ids.empty() && existing.crop_ids != candidate.crop_ids) {
    throw std::runtime_error(context + ": full-store crop ids differ from existing counts store");
  }
}

std::size_t find_first_field(
    const std::shared_ptr<arrow::Schema>& schema,
    const std::vector<std::string>& candidates,
    const std::string& label);

std::optional<std::size_t> find_optional_field(
    const std::shared_ptr<arrow::Schema>& schema,
    const std::vector<std::string>& candidates);

void enrich_counts_from_cells_parquet(CellCountMatrix& counts, const std::string& path) {
  if (!file_exists(path) || counts.cells.cell_ids.empty()) {
    return;
  }
  const auto table = read_parquet_table(path);
  const auto schema = table->schema();
  const auto cell_id_idx = find_first_field(schema, {"cell_id", "cell"}, "cell id");
  const auto x_idx = find_first_field(schema, {"x_centroid", "x"}, "cell x");
  const auto y_idx = find_first_field(schema, {"y_centroid", "y"}, "cell y");
  const auto z_idx = find_optional_field(schema, {"z_centroid", "z"});
  const auto cell_type_idx = find_optional_field(schema, {"cell_type", "celltype"});
  const auto sample_id_idx = find_optional_field(schema, {"sample_id", "sample"});
  const auto fov_id_idx = find_optional_field(schema, {"fov_name", "fov_id", "fovn"});

  const auto field_name = [&](std::size_t idx) {
    return schema->field(static_cast<int>(idx))->name();
  };
  const auto cell_ids = read_string_column(table, field_name(cell_id_idx));
  const auto centroid_x = read_double_column(table, field_name(x_idx));
  const auto centroid_y = read_double_column(table, field_name(y_idx));
  const auto centroid_z = z_idx.has_value()
      ? read_double_column(table, field_name(*z_idx))
      : std::vector<double>(cell_ids.size(), 0.0);
  const auto cell_types = cell_type_idx.has_value()
      ? read_string_column(table, field_name(*cell_type_idx))
      : std::vector<std::string>();
  const auto sample_ids = sample_id_idx.has_value()
      ? read_string_column(table, field_name(*sample_id_idx))
      : std::vector<std::string>();
  const auto fov_ids = fov_id_idx.has_value()
      ? read_string_column(table, field_name(*fov_id_idx))
      : std::vector<std::string>();

  std::unordered_map<std::string, std::size_t> row_by_cell;
  row_by_cell.reserve(cell_ids.size());
  for (std::size_t i = 0; i < cell_ids.size(); ++i) {
    row_by_cell.emplace(cell_ids[i], i);
  }

  if (cell_type_idx.has_value()) counts.cells.cell_types.assign(counts.cells.cell_ids.size(), "");
  if (sample_id_idx.has_value()) counts.cells.sample_ids.assign(counts.cells.cell_ids.size(), "");
  if (fov_id_idx.has_value()) counts.cells.fov_ids.assign(counts.cells.cell_ids.size(), "");
  for (std::size_t cell = 0; cell < counts.cells.cell_ids.size(); ++cell) {
    const auto it = row_by_cell.find(counts.cells.cell_ids[cell]);
    if (it == row_by_cell.end()) {
      continue;
    }
    const std::size_t row = it->second;
    if (row < centroid_x.size()) counts.cells.centroid_x[cell] = centroid_x[row];
    if (row < centroid_y.size()) counts.cells.centroid_y[cell] = centroid_y[row];
    if (row < centroid_z.size()) counts.cells.centroid_z[cell] = centroid_z[row];
    if (cell_type_idx.has_value() && row < cell_types.size()) counts.cells.cell_types[cell] = cell_types[row];
    if (sample_id_idx.has_value() && row < sample_ids.size()) counts.cells.sample_ids[cell] = sample_ids[row];
    if (fov_id_idx.has_value() && row < fov_ids.size()) counts.cells.fov_ids[cell] = fov_ids[row];
  }
}

struct XeniumParquetCountsResult {
  CellCountMatrix counts;
  bool has_z = true;
  bool has_qv = false;
  bool has_transcript_id = false;
  std::int64_t scanned_rows = 0;
  std::int64_t kept_rows = 0;
};

// A vector that grows in blocks: appending never copies what it holds and
// never keeps spare capacity beyond one block, which matters for the columns
// of a store of billions of molecules.
template <class T>
class SegmentedVector {
 public:
  void push_back(const T& value) {
    if ((size_ & kMask) == 0) {
      blocks_.emplace_back(new T[kBlock]);
    }
    blocks_.back()[size_ & kMask] = value;
    ++size_;
  }
  // Appends n copies of a value.
  void append(std::size_t n, const T& value) {
    for (std::size_t i = 0; i < n; ++i) push_back(value);
  }
  const T& operator[](std::size_t i) const { return blocks_[i >> kShift][i & kMask]; }
  std::size_t size() const { return size_; }
  bool empty() const { return size_ == 0; }
  void clear() {
    blocks_.clear();
    size_ = 0;
  }

 private:
  static constexpr std::size_t kShift = 20;
  static constexpr std::size_t kBlock = std::size_t(1) << kShift;
  static constexpr std::size_t kMask = kBlock - 1;
  std::vector<std::unique_ptr<T[]>> blocks_;
  std::size_t size_ = 0;
};

// The molecules of a store while it is built, in the order they were read:
// the molecule at position p has obs_id p. Positions and counts are 64-bit.
// The cell-gene counts and the order of the molecules by cell are derived
// when the reading ends (finalize of the accumulator).
struct EncodedMoleculeStore {
  CellCountMatrix counts;
  SegmentedVector<int> cell_idx;
  SegmentedVector<int> gene_idx;
  SegmentedVector<double> x;
  SegmentedVector<double> y;
  SegmentedVector<double> z;
  SegmentedVector<double> qv;
  SegmentedVector<std::int8_t> overlaps_nucleus;
  SegmentedVector<double> nucleus_distance;
  // Crop of each molecule as an index into crop_names (0: none); empty as
  // long as no molecule lies in a crop.
  SegmentedVector<int> crop_code;
  std::vector<std::string> crop_names = {std::string()};
  // Positions of the molecules ordered by cell and, within a cell, by
  // obs_id: the row order of molecules.parquet.
  std::vector<std::uint64_t> cell_order;
  bool has_z = true;
  bool has_qv = false;
  bool has_transcript_id = false;
  bool has_overlaps_nucleus = false;
  bool has_nucleus_distance = false;
  std::int64_t scanned_rows = 0;
  std::int64_t kept_rows = 0;
  // For every row of the source molecule file, whether it became a molecule
  // of the store (the molecule with obs_id p is the p-th row marked).
  bool has_source_rows = false;
  std::vector<bool> source_rows;

  std::size_t size() const { return cell_idx.size(); }
};

// The rows of a Parquet file that a batch reader over some of its row groups
// delivers, in the order of delivery: next() gives the row in the file
// (zero-based) of the next delivered row.
class SourceRowCursor {
 public:
  SourceRowCursor(const std::string& parquet_path, const std::vector<int>& row_groups) {
    auto reader = parquet::ParquetFileReader::OpenFile(parquet_path, false);
    const auto metadata = reader->metadata();
    n_source_rows_ = metadata->num_rows();
    std::vector<std::int64_t> first(static_cast<std::size_t>(metadata->num_row_groups()), 0);
    std::vector<std::int64_t> rows(first.size(), 0);
    std::int64_t offset = 0;
    for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
      first[static_cast<std::size_t>(rg)] = offset;
      rows[static_cast<std::size_t>(rg)] = metadata->RowGroup(rg)->num_rows();
      offset += rows[static_cast<std::size_t>(rg)];
    }
    for (const int rg : row_groups) {
      if (rows[static_cast<std::size_t>(rg)] > 0) {
        ranges_.emplace_back(first[static_cast<std::size_t>(rg)], rows[static_cast<std::size_t>(rg)]);
      }
    }
  }

  std::int64_t n_source_rows() const { return n_source_rows_; }

  std::int64_t next() {
    if (range_ >= ranges_.size()) {
      throw std::runtime_error("The molecule file reader delivered more rows than its row groups hold");
    }
    const std::int64_t row = ranges_[range_].first + within_;
    if (++within_ >= ranges_[range_].second) {
      ++range_;
      within_ = 0;
    }
    return row;
  }

 private:
  std::int64_t n_source_rows_ = 0;
  std::vector<std::pair<std::int64_t, std::int64_t>> ranges_;  // first row, rows
  std::size_t range_ = 0;
  std::int64_t within_ = 0;
};

class CellGeneCountAccumulator {
 public:
  int add_gene(const std::string& gene) {
    const auto it = gene_lookup_.find(gene);
    if (it != gene_lookup_.end()) {
      return it->second;
    }
    const int id = static_cast<int>(counts_.genes.size());
    gene_lookup_.emplace(gene, id);
    counts_.genes.push_back(gene);
    return id;
  }

  void ensure_cell_metadata_vectors(
      const std::string& cell_type,
      const std::string& sample_id,
      const std::string& fov_id) {
    if (!cell_type.empty() && counts_.cells.cell_types.empty()) {
      counts_.cells.cell_types.assign(counts_.cells.cell_ids.size(), "");
    }
    if (!sample_id.empty() && counts_.cells.sample_ids.empty()) {
      counts_.cells.sample_ids.assign(counts_.cells.cell_ids.size(), "");
    }
    if (!fov_id.empty() && counts_.cells.fov_ids.empty()) {
      counts_.cells.fov_ids.assign(counts_.cells.cell_ids.size(), "");
    }
  }

  int add_cell(
      const std::string& cell_id,
      const std::string& crop_id,
      const std::string& cell_type = "",
      const std::string& sample_id = "",
      const std::string& fov_id = "") {
    const auto it = cell_lookup_.find(cell_id);
    if (it != cell_lookup_.end()) {
      const auto cell = static_cast<std::size_t>(it->second);
      ensure_cell_metadata_vectors(cell_type, sample_id, fov_id);
      if (!cell_type.empty() && counts_.cells.cell_types[cell].empty()) {
        counts_.cells.cell_types[cell] = cell_type;
      }
      if (!sample_id.empty() && counts_.cells.sample_ids[cell].empty()) {
        counts_.cells.sample_ids[cell] = sample_id;
      }
      if (!fov_id.empty() && counts_.cells.fov_ids[cell].empty()) {
        counts_.cells.fov_ids[cell] = fov_id;
      }
      return it->second;
    }
    ensure_cell_metadata_vectors(cell_type, sample_id, fov_id);
    const int id = static_cast<int>(counts_.cells.cell_ids.size());
    cell_lookup_.emplace(cell_id, id);
    counts_.cells.cell_ids.push_back(cell_id);
    counts_.cells.centroid_x.push_back(0.0);
    counts_.cells.centroid_y.push_back(0.0);
    counts_.cells.centroid_z.push_back(0.0);
    counts_.transcript_counts.push_back(0);
    counts_.crop_ids.push_back(crop_id);
    sum_x_.push_back(0.0);
    sum_y_.push_back(0.0);
    sum_z_.push_back(0.0);
    cell_gene_counts_.emplace_back();
    if (!counts_.cells.cell_types.empty()) counts_.cells.cell_types.push_back(cell_type);
    if (!counts_.cells.sample_ids.empty()) counts_.cells.sample_ids.push_back(sample_id);
    if (!counts_.cells.fov_ids.empty()) counts_.cells.fov_ids.push_back(fov_id);
    return id;
  }

  void add_transcript(
      const std::string& cell_id,
      const std::string& gene,
      double x,
      double y,
      double z,
      const std::string& crop_id,
      const std::string& cell_type = "",
      const std::string& sample_id = "",
      const std::string& fov_id = "") {
    const int gene_id = add_gene(gene);
    const int cell_id_int = add_cell(cell_id, crop_id, cell_type, sample_id, fov_id);
    const auto cell = static_cast<std::size_t>(cell_id_int);
    cell_gene_counts_[cell][gene_id] += 1;
    counts_.transcript_counts[cell] += 1;
    sum_x_[cell] += x;
    sum_y_[cell] += y;
    sum_z_[cell] += z;
    if (counts_.crop_ids[cell].empty()) {
      counts_.crop_ids[cell] = crop_id;
    }
  }

  CellCountMatrix finalize() {
    counts_.indptr.reserve(counts_.cells.cell_ids.size() + 1);
    counts_.indptr.push_back(0);
    for (std::size_t cell = 0; cell < counts_.cells.cell_ids.size(); ++cell) {
      const int n = std::max(counts_.transcript_counts[cell], 1);
      counts_.cells.centroid_x[cell] = sum_x_[cell] / static_cast<double>(n);
      counts_.cells.centroid_y[cell] = sum_y_[cell] / static_cast<double>(n);
      counts_.cells.centroid_z[cell] = sum_z_[cell] / static_cast<double>(n);
      std::vector<std::pair<int, int>> entries;
      entries.reserve(cell_gene_counts_[cell].size());
      for (const auto& kv : cell_gene_counts_[cell]) {
        entries.emplace_back(kv.first, kv.second);
      }
      std::sort(entries.begin(), entries.end());
      for (const auto& entry : entries) {
        counts_.indices.push_back(entry.first);
        counts_.values.push_back(static_cast<double>(entry.second));
      }
      counts_.indptr.push_back(static_cast<std::int64_t>(counts_.indices.size()));
    }
    return std::move(counts_);
  }

 private:
  CellCountMatrix counts_;
  std::unordered_map<std::string, int> gene_lookup_;
  std::unordered_map<std::string, int> cell_lookup_;
  std::vector<double> sum_x_;
  std::vector<double> sum_y_;
  std::vector<double> sum_z_;
  std::vector<std::unordered_map<int, int>> cell_gene_counts_;
};

class EncodedMoleculeAccumulator {
 public:
  explicit EncodedMoleculeAccumulator(
      bool store_qv,
      bool store_overlaps_nucleus,
      bool store_nucleus_distance)
      : store_qv_(store_qv),
        store_overlaps_nucleus_(store_overlaps_nucleus),
        store_nucleus_distance_(store_nucleus_distance) {}

  int add_gene(const std::string& gene) {
    const auto it = gene_lookup_.find(gene);
    if (it != gene_lookup_.end()) {
      return it->second;
    }
    const int id = static_cast<int>(out_.counts.genes.size());
    gene_lookup_.emplace(gene, id);
    out_.counts.genes.push_back(gene);
    return id;
  }

  void ensure_cell_metadata_vectors(
      const std::string& cell_type,
      const std::string& sample_id,
      const std::string& fov_id) {
    if (!cell_type.empty() && out_.counts.cells.cell_types.empty()) {
      out_.counts.cells.cell_types.assign(out_.counts.cells.cell_ids.size(), "");
    }
    if (!sample_id.empty() && out_.counts.cells.sample_ids.empty()) {
      out_.counts.cells.sample_ids.assign(out_.counts.cells.cell_ids.size(), "");
    }
    if (!fov_id.empty() && out_.counts.cells.fov_ids.empty()) {
      out_.counts.cells.fov_ids.assign(out_.counts.cells.cell_ids.size(), "");
    }
  }

  int add_cell(
      const std::string& cell_id,
      const std::string& crop_id,
      const std::string& cell_type = "",
      const std::string& sample_id = "",
      const std::string& fov_id = "") {
    const auto it = cell_lookup_.find(cell_id);
    if (it != cell_lookup_.end()) {
      const auto cell = static_cast<std::size_t>(it->second);
      ensure_cell_metadata_vectors(cell_type, sample_id, fov_id);
      if (!cell_type.empty() && out_.counts.cells.cell_types[cell].empty()) {
        out_.counts.cells.cell_types[cell] = cell_type;
      }
      if (!sample_id.empty() && out_.counts.cells.sample_ids[cell].empty()) {
        out_.counts.cells.sample_ids[cell] = sample_id;
      }
      if (!fov_id.empty() && out_.counts.cells.fov_ids[cell].empty()) {
        out_.counts.cells.fov_ids[cell] = fov_id;
      }
      return it->second;
    }
    ensure_cell_metadata_vectors(cell_type, sample_id, fov_id);
    const int id = static_cast<int>(out_.counts.cells.cell_ids.size());
    cell_lookup_.emplace(cell_id, id);
    out_.counts.cells.cell_ids.push_back(cell_id);
    out_.counts.cells.centroid_x.push_back(0.0);
    out_.counts.cells.centroid_y.push_back(0.0);
    out_.counts.cells.centroid_z.push_back(0.0);
    out_.counts.transcript_counts.push_back(0);
    out_.counts.crop_ids.push_back(crop_id);
    sum_x_.push_back(0.0);
    sum_y_.push_back(0.0);
    sum_z_.push_back(0.0);
    if (!out_.counts.cells.cell_types.empty()) out_.counts.cells.cell_types.push_back(cell_type);
    if (!out_.counts.cells.sample_ids.empty()) out_.counts.cells.sample_ids.push_back(sample_id);
    if (!out_.counts.cells.fov_ids.empty()) out_.counts.cells.fov_ids.push_back(fov_id);
    return id;
  }

  void add_transcript(
      const std::string& cell_id,
      const std::string& gene,
      double x,
      double y,
      double z,
      double qv,
      int overlaps_nucleus,
      double nucleus_distance,
      const std::string& crop_id,
      const std::string& cell_type = "",
      const std::string& sample_id = "",
      const std::string& fov_id = "") {
    const int gene_id = add_gene(gene);
    const int cell_id_int = add_cell(cell_id, crop_id, cell_type, sample_id, fov_id);
    add_molecule(cell_id_int, gene_id, x, y, z, qv, overlaps_nucleus, nucleus_distance, crop_id);
  }

  // A molecule of a cell and a gene that add_cell and add_gene have given
  // their indices.
  void add_molecule(
      int cell_id_int,
      int gene_id,
      double x,
      double y,
      double z,
      double qv,
      int overlaps_nucleus,
      double nucleus_distance,
      const std::string& crop_id) {
    const auto cell = static_cast<std::size_t>(cell_id_int);
    if (out_.counts.transcript_counts[cell] == std::numeric_limits<int>::max()) {
      throw std::runtime_error(
          "a cell of the input holds more than 2^31 - 1 molecules: " + out_.counts.cells.cell_ids[cell]);
    }
    out_.counts.transcript_counts[cell] += 1;
    sum_x_[cell] += x;
    sum_y_[cell] += y;
    sum_z_[cell] += z;
    if (out_.counts.crop_ids[cell].empty()) {
      out_.counts.crop_ids[cell] = crop_id;
    }

    // The crop codes are kept only from the first molecule that lies in a
    // crop on; the molecules before it have none.
    if (!crop_id.empty() && !crops_seen_) {
      crops_seen_ = true;
      out_.crop_code.append(out_.cell_idx.size(), 0);
    }
    if (crops_seen_) {
      int code = 0;
      if (!crop_id.empty()) {
        const auto found = crop_lookup_.find(crop_id);
        if (found != crop_lookup_.end()) {
          code = found->second;
        } else {
          code = static_cast<int>(out_.crop_names.size());
          crop_lookup_.emplace(crop_id, code);
          out_.crop_names.push_back(crop_id);
        }
      }
      out_.crop_code.push_back(code);
    }
    out_.cell_idx.push_back(cell_id_int);
    out_.gene_idx.push_back(gene_id);
    out_.x.push_back(x);
    out_.y.push_back(y);
    out_.z.push_back(z);
    if (store_qv_) {
      out_.qv.push_back(qv);
    }
    if (store_overlaps_nucleus_) {
      out_.overlaps_nucleus.push_back(static_cast<std::int8_t>(overlaps_nucleus));
    }
    if (store_nucleus_distance_) {
      out_.nucleus_distance.push_back(nucleus_distance);
    }
  }

  // The order of the molecules by cell and the cell-gene counts, on up to
  // num_threads threads; neither depends on the number of threads.
  EncodedMoleculeStore finalize(int num_threads = 1) {
    const std::size_t n_cells = out_.counts.cells.cell_ids.size();
    const std::size_t n = out_.size();
    for (std::size_t cell = 0; cell < n_cells; ++cell) {
      const int molecules = std::max(out_.counts.transcript_counts[cell], 1);
      out_.counts.cells.centroid_x[cell] = sum_x_[cell] / static_cast<double>(molecules);
      out_.counts.cells.centroid_y[cell] = sum_y_[cell] / static_cast<double>(molecules);
      out_.counts.cells.centroid_z[cell] = sum_z_[cell] / static_cast<double>(molecules);
    }
    // The molecules ordered by cell and, within a cell, by obs_id: a
    // counting sort over the cell index, which keeps the order of arrival
    // within each cell. The molecules are taken in consecutive parts, one
    // per thread: the molecules of a cell in an earlier part come before
    // those in a later one, so each part knows where its molecules of each
    // cell go once the parts before it have been counted.
    std::vector<std::uint64_t> first_position(n_cells + 1, 0);   // of each cell in the order by cell
    for (std::size_t cell = 0; cell < n_cells; ++cell) {
      first_position[cell + 1] =
          first_position[cell] + static_cast<std::uint64_t>(out_.counts.transcript_counts[cell]);
    }
    out_.cell_order.assign(n, 0);
    constexpr std::size_t min_part = 1024;
    const int parts = static_cast<int>(std::max<std::size_t>(
        1, std::min<std::size_t>(static_cast<std::size_t>(std::max(num_threads, 1)), n / min_part)));
    if (parts <= 1) {
      std::vector<std::uint64_t> next = first_position;
      for (std::size_t i = 0; i < n; ++i) {
        out_.cell_order[next[static_cast<std::size_t>(out_.cell_idx[i])]++] = i;
      }
    } else {
      const auto part_begin = [&](int part) { return n / static_cast<std::size_t>(parts) * static_cast<std::size_t>(part); };
      const auto part_end = [&](int part) { return part + 1 == parts ? n : part_begin(part + 1); };
      std::vector<std::vector<std::uint64_t>> place(static_cast<std::size_t>(parts));
      parallelize_on_demand(parts, parts, 1, [&](int, int start, int length) {
        for (int part = start; part < start + length; ++part) {
          auto& counted = place[static_cast<std::size_t>(part)];
          counted.assign(n_cells, 0);
          for (std::size_t i = part_begin(part); i < part_end(part); ++i) {
            counted[static_cast<std::size_t>(out_.cell_idx[i])] += 1;
          }
        }
      });
      for (std::size_t cell = 0; cell < n_cells; ++cell) {
        std::uint64_t position = first_position[cell];
        for (int part = 0; part < parts; ++part) {
          const std::uint64_t in_part = place[static_cast<std::size_t>(part)][cell];
          place[static_cast<std::size_t>(part)][cell] = position;
          position += in_part;
        }
      }
      parallelize_on_demand(parts, parts, 1, [&](int, int start, int length) {
        for (int part = start; part < start + length; ++part) {
          auto& position = place[static_cast<std::size_t>(part)];
          for (std::size_t i = part_begin(part); i < part_end(part); ++i) {
            out_.cell_order[position[static_cast<std::size_t>(out_.cell_idx[i])]++] = i;
          }
        }
      });
    }
    // Cell-gene counts from the molecules of each cell: its genes sorted,
    // one entry per distinct gene. The cells are counted in consecutive
    // groups on several threads and the groups appended in their order.
    out_.counts.indptr.reserve(n_cells + 1);
    out_.counts.indptr.push_back(0);
    struct CountedCells {
      std::vector<int> entries;   // entries of each cell of the group
      std::vector<int> indices;
      std::vector<double> values;
    };
    constexpr std::size_t group_cells = 2048;
    const int n_groups = static_cast<int>((n_cells + group_cells - 1) / group_cells);
    ordered_parallel<CountedCells>(
        n_groups, std::max(num_threads, 1),
        [&](int, int group) {
          CountedCells counted;
          const std::size_t first = static_cast<std::size_t>(group) * group_cells;
          const std::size_t last = std::min(n_cells, first + group_cells);
          std::vector<int> genes;
          for (std::size_t cell = first; cell < last; ++cell) {
            genes.clear();
            for (std::uint64_t position = first_position[cell]; position < first_position[cell + 1]; ++position) {
              genes.push_back(out_.gene_idx[out_.cell_order[position]]);
            }
            std::sort(genes.begin(), genes.end());
            const std::size_t before = counted.indices.size();
            for (std::size_t i = 0; i < genes.size();) {
              std::size_t j = i;
              while (j < genes.size() && genes[j] == genes[i]) ++j;
              counted.indices.push_back(genes[i]);
              counted.values.push_back(static_cast<double>(j - i));
              i = j;
            }
            counted.entries.push_back(static_cast<int>(counted.indices.size() - before));
          }
          return counted;
        },
        [&](int, CountedCells& counted) {
          out_.counts.indices.insert(out_.counts.indices.end(), counted.indices.begin(), counted.indices.end());
          out_.counts.values.insert(out_.counts.values.end(), counted.values.begin(), counted.values.end());
          for (const int entries : counted.entries) {
            out_.counts.indptr.push_back(out_.counts.indptr.back() + entries);
          }
        });
    out_.has_qv = store_qv_;
    out_.has_overlaps_nucleus = store_overlaps_nucleus_;
    out_.has_nucleus_distance = store_nucleus_distance_;
    return std::move(out_);
  }

 private:
  bool store_qv_ = false;
  bool store_overlaps_nucleus_ = false;
  bool store_nucleus_distance_ = false;
  EncodedMoleculeStore out_;
  std::unordered_map<std::string, int> gene_lookup_;
  std::unordered_map<std::string, int> cell_lookup_;
  std::vector<double> sum_x_;
  std::vector<double> sum_y_;
  std::vector<double> sum_z_;
  std::unordered_map<std::string, int> crop_lookup_;
  bool crops_seen_ = false;
};

XeniumParquetCountsResult build_xenium_counts_from_parquet(
    const std::string& path,
    const XeniumLoadOptions& options) {
  auto stage_start = std::chrono::steady_clock::now();
  auto emit_progress = [&](const std::string& message) {
    if (!options.progress) return;
    const auto now = std::chrono::steady_clock::now();
    options.progress(message, std::chrono::duration<double>(now - stage_start).count());
    stage_start = now;
  };

  emit_progress("Opening Xenium transcripts parquet for counts-only store: " + path);
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open Xenium transcript parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open Xenium transcript parquet reader");
  auto reader = arrow_unwrap(builder.Build(), "Build Xenium transcript parquet reader");
  reader->set_use_threads(true);
  reader->set_batch_size(65536);

  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Read Xenium transcript parquet schema");
  const auto gene_col = find_first_field(schema, {"feature_name", "gene", "gene_name", "gene_id"}, "gene");
  const auto cell_col = find_first_field(schema, {"cell_id", "cell"}, "cell id");
  const auto x_col = find_first_field(schema, {"x_location", "x"}, "x");
  const auto y_col = find_first_field(schema, {"y_location", "y"}, "y");
  const auto z_col = find_optional_field(schema, {"z_location", "z"});
  const auto qv_col = find_optional_field(schema, {"qv"});
  const auto txid_col = find_optional_field(schema, {"transcript_id"});
  const auto codeword_category_col = find_optional_field(schema, {"codeword_category"});
  const auto is_gene_col = find_optional_field(schema, {"is_gene"});
  const bool use_codeword_category_filter = !options.keep_non_gene && codeword_category_col.has_value();
  const bool use_is_gene_filter = !options.keep_non_gene && !use_codeword_category_filter && is_gene_col.has_value();
  const UnionBounds bounds = union_bounds(options.crops);

  std::vector<int> projected = {static_cast<int>(x_col), static_cast<int>(y_col)};
  if (z_col.has_value()) projected.push_back(static_cast<int>(*z_col));
  if (qv_col.has_value()) projected.push_back(static_cast<int>(*qv_col));
  projected.push_back(static_cast<int>(gene_col));
  projected.push_back(static_cast<int>(cell_col));
  if (use_codeword_category_filter) projected.push_back(static_cast<int>(*codeword_category_col));
  if (use_is_gene_filter) projected.push_back(static_cast<int>(*is_gene_col));

  const auto row_groups = select_row_groups_for_numeric_filters(
      path, x_col, y_col, z_col, qv_col, bounds, options.min_qv);
  emit_progress(
      "Selected " + std::to_string(row_groups.size()) +
      " transcript row groups for counts-only store");

  XeniumParquetCountsResult out;
  out.has_z = z_col.has_value();
  out.has_qv = qv_col.has_value();
  out.has_transcript_id = txid_col.has_value();
  if (row_groups.empty()) {
    return out;
  }

  auto batch_reader = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, projected),
      "Create Xenium transcript batch reader");
  std::shared_ptr<arrow::RecordBatch> batch;
  CellGeneCountAccumulator accumulator;
  const auto cell_filter = make_string_filter_set(options.cell_filter);
  const auto gene_filter = make_string_filter_set(options.gene_filter);
  int batch_count = 0;
  constexpr std::int64_t progress_row_interval = 1000000;
  std::int64_t next_progress_rows = progress_row_interval;
  while (true) {
    arrow_check(batch_reader->ReadNext(&batch), "Read Xenium transcript batch");
    if (!batch) break;
    ++batch_count;
    out.scanned_rows += batch->num_rows();

    int col = 0;
    NumericArrayView x_view(batch->column(col++));
    NumericArrayView y_view(batch->column(col++));
    std::optional<NumericArrayView> z_view;
    if (z_col.has_value()) z_view.emplace(batch->column(col++));
    std::optional<NumericArrayView> qv_view;
    if (qv_col.has_value()) qv_view.emplace(batch->column(col++));
    StringArrayView gene_view(batch->column(col++));
    StringArrayView cell_view(batch->column(col++));
    std::optional<StringArrayView> codeword_category_view;
    if (use_codeword_category_filter) codeword_category_view.emplace(batch->column(col++));
    std::optional<StringArrayView> is_gene_view;
    if (use_is_gene_filter) is_gene_view.emplace(batch->column(col++));

    for (int64_t row = 0; row < batch->num_rows(); ++row) {
      const double x = x_view.value(row);
      const double y = y_view.value(row);
      const double z = z_view.has_value() ? z_view->value(row) : 0.0;
      if (!passes_union_bounds(x, y, z, bounds)) {
        continue;
      }
      const double qv = qv_view.has_value() ? qv_view->value(row) : 0.0;
      if (options.min_qv >= 0.0 && qv_view.has_value() &&
          (!std::isfinite(qv) || qv < options.min_qv)) {
        continue;
      }
      const std::string crop_id = assign_crop_id(x, y, z, options.crops);
      if (!options.crops.empty() && crop_id.empty()) {
        continue;
      }
      const std::string cell_id = cell_view.value(row);
      if (!options.keep_unassigned && is_unassigned_cell_id(cell_id)) {
        continue;
      }
      if (!passes_string_filter(cell_id, cell_filter)) {
        continue;
      }
      const std::string gene = gene_view.value(row);
      if (gene.empty()) {
        continue;
      }
      if (!options.keep_non_gene &&
          !xenium_keeps_feature(
              options,
              gene,
              codeword_category_view.has_value() ? codeword_category_view->value(row) : std::string(),
              is_gene_view.has_value() ? is_gene_view->value(row) : std::string())) {
        continue;
      }
      if (!passes_string_filter(gene, gene_filter)) {
        continue;
      }
      accumulator.add_transcript(cell_id, gene, x, y, z, crop_id);
      ++out.kept_rows;
    }

    if (options.progress && (out.scanned_rows >= next_progress_rows || batch_count == 1)) {
      emit_progress(
          "Scanned counts-only transcript batches: " + std::to_string(batch_count) +
          ", rows=" + std::to_string(out.scanned_rows) +
          ", kept=" + std::to_string(out.kept_rows));
      while (next_progress_rows <= out.scanned_rows) {
        next_progress_rows += progress_row_interval;
      }
    }
  }
  out.counts = accumulator.finalize();
  emit_progress(
      "Finished counts-only transcript scan: rows=" + std::to_string(out.scanned_rows) +
      ", kept=" + std::to_string(out.kept_rows) +
      ", cells=" + std::to_string(out.counts.cells.cell_ids.size()) +
      ", genes=" + std::to_string(out.counts.genes.size()));
  return out;
}

// The molecules of a Xenium transcript file for a full store. The row groups
// of the file are read and parsed on num_threads threads, each with a
// reader of its own: every row group gives the rows it keeps with its own
// numbering of the cells and genes among them, in the order in which they
// first occur. The row groups are then taken in the order of the file, where
// the cells and genes receive their indices in the order of their first
// molecule and the molecules their obs_id, as a pass over the file in one
// thread gives them.
EncodedMoleculeStore build_xenium_encoded_store_from_parquet(
    const std::string& path,
    const XeniumLoadOptions& options,
    int num_threads) {
  auto stage_start = std::chrono::steady_clock::now();
  auto emit_progress = [&](const std::string& message) {
    if (!options.progress) return;
    const auto now = std::chrono::steady_clock::now();
    options.progress(message, std::chrono::duration<double>(now - stage_start).count());
    stage_start = now;
  };

  emit_progress("Opening Xenium transcripts parquet for full input store: " + path);
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open Xenium transcript parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open Xenium transcript parquet reader");
  auto reader = arrow_unwrap(builder.Build(), "Build Xenium transcript parquet reader");
  reader->set_use_threads(true);
  reader->set_batch_size(65536);

  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Read Xenium transcript parquet schema");
  const auto gene_col = find_first_field(schema, {"feature_name", "gene", "gene_name", "gene_id"}, "gene");
  const auto cell_col = find_first_field(schema, {"cell_id", "cell"}, "cell id");
  const auto x_col = find_first_field(schema, {"x_location", "x"}, "x");
  const auto y_col = find_first_field(schema, {"y_location", "y"}, "y");
  const auto z_col = find_optional_field(schema, {"z_location", "z"});
  const auto qv_col = find_optional_field(schema, {"qv"});
  const auto overlaps_col = find_optional_field(schema, {"overlaps_nucleus"});
  const auto nucleus_distance_col = find_optional_field(schema, {"nucleus_distance"});
  const auto codeword_category_col = find_optional_field(schema, {"codeword_category"});
  const auto is_gene_col = find_optional_field(schema, {"is_gene"});
  const bool use_codeword_category_filter = !options.keep_non_gene && codeword_category_col.has_value();
  const bool use_is_gene_filter = !options.keep_non_gene && !use_codeword_category_filter && is_gene_col.has_value();
  if (overlaps_col.has_value() || nucleus_distance_col.has_value()) {
    std::string message = "Full input store will preserve Xenium nucleus columns:";
    if (overlaps_col.has_value()) message += " overlaps_nucleus";
    if (nucleus_distance_col.has_value()) message += " nucleus_distance";
    emit_progress(message);
  }
  const UnionBounds bounds = union_bounds(options.crops);

  std::vector<int> projected = {static_cast<int>(x_col), static_cast<int>(y_col)};
  if (z_col.has_value()) projected.push_back(static_cast<int>(*z_col));
  if (qv_col.has_value()) projected.push_back(static_cast<int>(*qv_col));
  if (overlaps_col.has_value()) projected.push_back(static_cast<int>(*overlaps_col));
  if (nucleus_distance_col.has_value()) projected.push_back(static_cast<int>(*nucleus_distance_col));
  projected.push_back(static_cast<int>(gene_col));
  projected.push_back(static_cast<int>(cell_col));
  if (use_codeword_category_filter) projected.push_back(static_cast<int>(*codeword_category_col));
  if (use_is_gene_filter) projected.push_back(static_cast<int>(*is_gene_col));

  const auto row_groups = select_row_groups_for_numeric_filters(
      path, x_col, y_col, z_col, qv_col, bounds, options.min_qv);
  emit_progress(
      "Selected " + std::to_string(row_groups.size()) +
      " transcript row groups for full input store");

  EncodedMoleculeStore out;
  out.has_z = z_col.has_value();
  out.has_qv = qv_col.has_value();
  out.has_overlaps_nucleus = overlaps_col.has_value();
  out.has_nucleus_distance = nucleus_distance_col.has_value();
  // The high-performance store keeps a stable integer obs_id and avoids
  // materializing per-molecule transcript_id strings.
  out.has_transcript_id = false;
  const auto metadata = reader->parquet_reader()->metadata();
  std::vector<std::int64_t> group_first_row(static_cast<std::size_t>(metadata->num_row_groups()) + 1, 0);
  for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
    group_first_row[static_cast<std::size_t>(rg) + 1] =
        group_first_row[static_cast<std::size_t>(rg)] + metadata->RowGroup(rg)->num_rows();
  }
  out.has_source_rows = true;
  out.source_rows.assign(static_cast<std::size_t>(group_first_row.back()), false);
  if (row_groups.empty()) {
    return out;
  }
  reader.reset();

  // String columns are read as dictionaries where the file holds strings:
  // their values are then examined once per dictionary entry of a batch.
  std::vector<int> dictionary_columns;
  {
    std::vector<std::size_t> string_columns = {gene_col, cell_col};
    if (use_codeword_category_filter) string_columns.push_back(*codeword_category_col);
    if (use_is_gene_filter) string_columns.push_back(*is_gene_col);
    if (overlaps_col.has_value()) string_columns.push_back(*overlaps_col);
    for (const auto column : string_columns) {
      const auto type = schema->field(static_cast<int>(column))->type()->id();
      if (type == arrow::Type::STRING || type == arrow::Type::LARGE_STRING) {
        dictionary_columns.push_back(static_cast<int>(column));
      }
    }
  }
  const auto cell_filter = make_string_filter_set(options.cell_filter);
  const auto gene_filter = make_string_filter_set(options.gene_filter);

  // The rows a row group keeps. Cells, genes and crops are numbered within
  // the row group in the order of their first kept row.
  struct ParsedGroup {
    std::int64_t rows = 0;
    std::vector<bool> kept;               // per row of the row group
    std::vector<std::int32_t> cell;       // per kept row: position in `cells`
    std::vector<std::int32_t> gene;       // position in `genes`
    std::vector<std::int32_t> crop;       // position in `crops` (0: none); empty when no row lies in a crop
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> z;
    std::vector<double> qv;
    std::vector<std::int8_t> overlaps_nucleus;
    std::vector<double> nucleus_distance;
    std::vector<std::string> cells;
    std::vector<std::string> genes;
    std::vector<std::string> crops = {std::string()};
  };
  const int n_tasks = static_cast<int>(row_groups.size());
  const int threads = threads_within_open_file_limit(
      std::max(1, std::min(num_threads, n_tasks)), 1, "Parsing the Xenium transcript file (one reader per thread)");
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
  auto open_reader = [&]() {
    auto file = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open Xenium transcript parquet");
    parquet::ArrowReaderProperties properties;
    properties.set_use_threads(threads == 1);
    properties.set_batch_size(65536);
    for (const int column : dictionary_columns) properties.set_read_dictionary(column, true);
    parquet::arrow::FileReaderBuilder group_builder;
    arrow_check(
        group_builder.Open(file, parquet::default_reader_properties(), metadata),
        "Open Xenium transcript parquet reader");
    group_builder.properties(properties);
    return arrow_unwrap(group_builder.Build(), "Build Xenium transcript parquet reader");
  };

  auto parse_group = [&](int worker, int task) {
    auto& group_reader = readers[static_cast<std::size_t>(worker)];
    if (!group_reader) group_reader = open_reader();
    const int rg = row_groups[static_cast<std::size_t>(task)];
    ParsedGroup group;
    group.rows = group_first_row[static_cast<std::size_t>(rg) + 1] - group_first_row[static_cast<std::size_t>(rg)];
    group.kept.assign(static_cast<std::size_t>(group.rows), false);
    {
      // room for every row: most rows are kept, and growing the columns
      // step by step costs more than the room
      const auto rows = static_cast<std::size_t>(group.rows);
      group.cell.reserve(rows);
      group.gene.reserve(rows);
      group.x.reserve(rows);
      group.y.reserve(rows);
      group.z.reserve(rows);
      if (qv_col.has_value()) group.qv.reserve(rows);
      if (overlaps_col.has_value()) group.overlaps_nucleus.reserve(rows);
      if (nucleus_distance_col.has_value()) group.nucleus_distance.reserve(rows);
    }
    std::unordered_map<std::string, std::int32_t> cell_lookup;
    std::unordered_map<std::string, std::int32_t> gene_lookup;
    std::unordered_map<std::string, std::int32_t> crop_lookup;
    auto batch_reader = arrow_unwrap(
        group_reader->GetRecordBatchReader(std::vector<int>{rg}, projected),
        "Create Xenium transcript batch reader");
    std::shared_ptr<arrow::RecordBatch> batch;
    std::size_t row_in_group = 0;
    while (true) {
      arrow_check(batch_reader->ReadNext(&batch), "Read Xenium transcript batch");
      if (!batch) break;
      int col = 0;
      NumericArrayView x_view(batch->column(col++));
      NumericArrayView y_view(batch->column(col++));
      std::optional<NumericArrayView> z_view;
      if (z_col.has_value()) z_view.emplace(batch->column(col++));
      std::optional<NumericArrayView> qv_view;
      if (qv_col.has_value()) qv_view.emplace(batch->column(col++));
      // overlaps_nucleus: a number is read as it is (not zero: 1, zero: 0,
      // missing: -1, which is what its text gives); text is parsed once per
      // distinct value.
      std::optional<StringArrayView> overlaps_view;
      std::optional<BatchStringCodes> overlaps_codes;
      std::vector<std::int8_t> overlaps_of_code;
      if (overlaps_col.has_value()) {
        const auto& array = batch->column(col++);
        overlaps_view.emplace(array);
        if (!overlaps_view->numeric_mode) {
          overlaps_codes.emplace(array);
          for (const auto& value : overlaps_codes->values) {
            overlaps_of_code.push_back(static_cast<std::int8_t>(parse_bool_or_missing(value)));
          }
        }
      }
      std::optional<NumericArrayView> nucleus_distance_view;
      if (nucleus_distance_col.has_value()) nucleus_distance_view.emplace(batch->column(col++));
      const BatchStringCodes gene_codes(batch->column(col++));
      const BatchStringCodes cell_codes(batch->column(col++));
      std::optional<BatchStringCodes> category_codes;
      if (use_codeword_category_filter) category_codes.emplace(batch->column(col++));
      std::optional<BatchStringCodes> is_gene_codes;
      if (use_is_gene_filter) is_gene_codes.emplace(batch->column(col++));

      // Per distinct value of the batch: whether it passes the filters on
      // its own, and its number within the row group once a kept row uses it.
      std::vector<char> cell_passes(cell_codes.values.size(), 0);
      for (std::size_t c = 0; c < cell_codes.values.size(); ++c) {
        const std::string& cell_id = cell_codes.values[c];
        cell_passes[c] = (options.keep_unassigned || !is_unassigned_cell_id(cell_id)) &&
            passes_string_filter(cell_id, cell_filter);
      }
      std::vector<char> gene_passes(gene_codes.values.size(), 0);
      for (std::size_t g = 0; g < gene_codes.values.size(); ++g) {
        const std::string& gene = gene_codes.values[g];
        gene_passes[g] = !gene.empty() && passes_string_filter(gene, gene_filter);
      }
      std::vector<std::int32_t> cell_in_group(cell_codes.values.size(), -1);
      std::vector<std::int32_t> gene_in_group(gene_codes.values.size(), -1);
      // Whether a feature is kept depends on its name with its codeword
      // category or its is_gene value: decided once per combination.
      std::unordered_map<std::uint64_t, char> feature_kept;
      const std::string no_value;

      for (std::int64_t row = 0; row < batch->num_rows(); ++row, ++row_in_group) {
        const double x = x_view.value(row);
        const double y = y_view.value(row);
        const double z = z_view.has_value() ? z_view->value(row) : 0.0;
        if (!passes_union_bounds(x, y, z, bounds)) {
          continue;
        }
        const double qv = qv_view.has_value() ? qv_view->value(row) : 0.0;
        if (options.min_qv >= 0.0 && qv_view.has_value() &&
            (!std::isfinite(qv) || qv < options.min_qv)) {
          continue;
        }
        std::int32_t crop = 0;
        if (!options.crops.empty()) {
          const std::string crop_id = assign_crop_id(x, y, z, options.crops);
          if (crop_id.empty()) {
            continue;
          }
          const auto found = crop_lookup.find(crop_id);
          if (found != crop_lookup.end()) {
            crop = found->second;
          } else {
            crop = static_cast<std::int32_t>(group.crops.size());
            crop_lookup.emplace(crop_id, crop);
            group.crops.push_back(crop_id);
          }
        }
        const std::size_t cell_code = static_cast<std::size_t>(cell_codes.code[static_cast<std::size_t>(row)]);
        if (!cell_passes[cell_code]) {
          continue;
        }
        const std::size_t gene_code = static_cast<std::size_t>(gene_codes.code[static_cast<std::size_t>(row)]);
        if (!gene_passes[gene_code]) {
          continue;
        }
        if (!options.keep_non_gene) {
          const std::int32_t category =
              category_codes.has_value() ? category_codes->code[static_cast<std::size_t>(row)] : -1;
          const std::int32_t is_gene =
              is_gene_codes.has_value() ? is_gene_codes->code[static_cast<std::size_t>(row)] : -1;
          const std::uint64_t key = (static_cast<std::uint64_t>(gene_code) << 32) ^
              (static_cast<std::uint64_t>(static_cast<std::uint32_t>(category + 1)) << 16) ^
              static_cast<std::uint64_t>(static_cast<std::uint32_t>(is_gene + 1));
          auto decided = feature_kept.find(key);
          if (decided == feature_kept.end()) {
            const bool keep = xenium_keeps_feature(
                options,
                gene_codes.values[gene_code],
                category >= 0 ? category_codes->values[static_cast<std::size_t>(category)] : no_value,
                is_gene >= 0 ? is_gene_codes->values[static_cast<std::size_t>(is_gene)] : no_value);
            decided = feature_kept.emplace(key, keep ? 1 : 0).first;
          }
          if (!decided->second) {
            continue;
          }
        }
        // A kept row: its cell and gene get their numbers within the row
        // group at their first kept row.
        std::int32_t& cell = cell_in_group[cell_code];
        if (cell < 0) {
          const auto found = cell_lookup.find(cell_codes.values[cell_code]);
          if (found != cell_lookup.end()) {
            cell = found->second;
          } else {
            cell = static_cast<std::int32_t>(group.cells.size());
            cell_lookup.emplace(cell_codes.values[cell_code], cell);
            group.cells.push_back(cell_codes.values[cell_code]);
          }
        }
        std::int32_t& gene = gene_in_group[gene_code];
        if (gene < 0) {
          const auto found = gene_lookup.find(gene_codes.values[gene_code]);
          if (found != gene_lookup.end()) {
            gene = found->second;
          } else {
            gene = static_cast<std::int32_t>(group.genes.size());
            gene_lookup.emplace(gene_codes.values[gene_code], gene);
            group.genes.push_back(gene_codes.values[gene_code]);
          }
        }
        group.kept[row_in_group] = true;
        group.cell.push_back(cell);
        group.gene.push_back(gene);
        if (crop != 0 && group.crop.empty()) group.crop.assign(group.cell.size() - 1, 0);
        if (!group.crop.empty() || crop != 0) group.crop.push_back(crop);
        group.x.push_back(x);
        group.y.push_back(y);
        group.z.push_back(z);
        if (qv_view.has_value()) group.qv.push_back(qv);
        if (overlaps_view.has_value()) {
          std::int8_t overlaps = -1;
          if (overlaps_view->numeric_mode) {
            if (overlaps_view->numeric_arr.is_valid(row)) {
              overlaps = overlaps_view->numeric_arr.value(row) != 0.0 ? 1 : 0;
            }
          } else {
            overlaps = overlaps_of_code[static_cast<std::size_t>(overlaps_codes->code[static_cast<std::size_t>(row)])];
          }
          group.overlaps_nucleus.push_back(overlaps);
        }
        if (nucleus_distance_view.has_value()) {
          group.nucleus_distance.push_back(nucleus_distance_view->value(row));
        }
      }
    }
    if (static_cast<std::int64_t>(row_in_group) != group.rows) {
      throw std::runtime_error("A row group of the Xenium transcript file delivered another number of rows than it holds");
    }
    return group;
  };

  EncodedMoleculeAccumulator accumulator(
      qv_col.has_value(),
      overlaps_col.has_value(),
      nucleus_distance_col.has_value());
  int groups_done = 0;
  constexpr std::int64_t progress_row_interval = 1000000;
  std::int64_t next_progress_rows = progress_row_interval;
  auto last_progress = std::chrono::steady_clock::now();
  std::vector<int> cell_of_group;
  std::vector<int> gene_of_group;
  const double no_distance = std::numeric_limits<double>::quiet_NaN();
  // The parsed row groups wait for the collecting thread, which takes them
  // in file order. Their memory (about 50 bytes per row, more while a group
  // is parsed) is bounded by the rows handed out and not yet collected: at
  // most 2^21 rows per thread, the amount of the usual two row groups of
  // 2^20 rows of a Xenium file per thread. Larger row groups are parsed
  // fewer at a time, and a row group larger than the bound on its own.
  constexpr std::int64_t rows_in_flight_per_thread = std::int64_t(1) << 21;
  const auto rows_of_task = [&](int task) {
    const int rg = row_groups[static_cast<std::size_t>(task)];
    return group_first_row[static_cast<std::size_t>(rg) + 1] - group_first_row[static_cast<std::size_t>(rg)];
  };
  ordered_parallel_within<ParsedGroup>(
      n_tasks, threads, rows_in_flight_per_thread * threads, rows_of_task, parse_group,
      [&](int task, ParsedGroup& group) {
        ++groups_done;
        out.scanned_rows += group.rows;
        // The genes and cells of the row group in the order of their first
        // kept row, which is the order in which a pass over the rows meets
        // the new ones among them.
        gene_of_group.clear();
        for (const auto& gene : group.genes) gene_of_group.push_back(accumulator.add_gene(gene));
        cell_of_group.clear();
        for (const auto& cell : group.cells) cell_of_group.push_back(accumulator.add_cell(cell, std::string()));
        const std::size_t first_row = static_cast<std::size_t>(
            group_first_row[static_cast<std::size_t>(row_groups[static_cast<std::size_t>(task)])]);
        for (std::size_t row = 0; row < group.kept.size(); ++row) {
          if (group.kept[row]) out.source_rows[first_row + row] = true;
        }
        const std::size_t n_kept = group.cell.size();
        for (std::size_t i = 0; i < n_kept; ++i) {
          accumulator.add_molecule(
              cell_of_group[static_cast<std::size_t>(group.cell[i])],
              gene_of_group[static_cast<std::size_t>(group.gene[i])],
              group.x[i],
              group.y[i],
              group.z[i],
              group.qv.empty() ? 0.0 : group.qv[i],
              group.overlaps_nucleus.empty() ? -1 : static_cast<int>(group.overlaps_nucleus[i]),
              group.nucleus_distance.empty() ? no_distance : group.nucleus_distance[i],
              group.crops[group.crop.empty() ? 0 : static_cast<std::size_t>(group.crop[i])]);
        }
        out.kept_rows += static_cast<std::int64_t>(n_kept);
        // A line for the first row group, then when another million rows
        // has been scanned and ten seconds have passed since the last line.
        if (options.progress) {
          const auto now = std::chrono::steady_clock::now();
          const bool due = out.scanned_rows >= next_progress_rows &&
              std::chrono::duration<double>(now - last_progress).count() >= 10.0;
          if (groups_done == 1 || due || groups_done == n_tasks) {
            emit_progress(
                "Scanned full-store transcript row groups: " + std::to_string(groups_done) + " of " +
                std::to_string(n_tasks) + ", rows=" + std::to_string(out.scanned_rows) +
                ", kept=" + std::to_string(out.kept_rows));
            last_progress = now;
          }
          while (next_progress_rows <= out.scanned_rows) {
            next_progress_rows += progress_row_interval;
          }
        }
      });

  auto encoded = accumulator.finalize(num_threads);
  encoded.has_z = out.has_z;
  encoded.has_qv = out.has_qv;
  encoded.has_transcript_id = out.has_transcript_id;
  encoded.has_overlaps_nucleus = out.has_overlaps_nucleus;
  encoded.has_nucleus_distance = out.has_nucleus_distance;
  encoded.scanned_rows = out.scanned_rows;
  encoded.kept_rows = out.kept_rows;
  encoded.has_source_rows = out.has_source_rows;
  encoded.source_rows = std::move(out.source_rows);
  emit_progress(
      "Finished full-store transcript scan: rows=" + std::to_string(encoded.scanned_rows) +
      ", kept=" + std::to_string(encoded.kept_rows) +
      ", cells=" + std::to_string(encoded.counts.cells.cell_ids.size()) +
      ", genes=" + std::to_string(encoded.counts.genes.size()));
  return encoded;
}

struct TabularStreamSource {
  // Arrow requires FileReaders to outlive the record-batch readers they
  // produce, and the stream is consumed only after this source is returned,
  // so the source owns the parquet FileReader alongside its reader. Declared
  // before `reader` so it is destroyed after it.
  std::shared_ptr<parquet::arrow::FileReader> parquet_reader;
  std::shared_ptr<arrow::RecordBatchReader> reader;
  bool used_parquet = false;
  // For a Parquet source, the row groups the reader delivers.
  std::vector<int> row_groups;
  bool has_z = false;
  bool has_qv = false;
  bool has_cell_type = false;
  bool has_sample_id = false;
  bool has_fov_id = false;
};

int required_named_field(
    const std::shared_ptr<arrow::Schema>& schema,
    const std::string& name,
    const std::string& label) {
  const int idx = schema->GetFieldIndex(name);
  if (idx < 0) {
    throw std::runtime_error("Column '" + name + "' not found in tabular input for " + label);
  }
  return idx;
}

std::optional<int> optional_named_field(
    const std::shared_ptr<arrow::Schema>& schema,
    const std::string& name) {
  if (name.empty()) {
    return std::nullopt;
  }
  const int idx = schema->GetFieldIndex(name);
  if (idx < 0) {
    return std::nullopt;
  }
  return idx;
}

void add_projected_field(std::vector<int>& projected, int idx) {
  if (idx < 0) {
    return;
  }
  if (std::find(projected.begin(), projected.end(), idx) == projected.end()) {
    projected.push_back(idx);
  }
}

bool can_stream_tabular_input(const TabularSourceSpec& source) {
  const bool has_cell_id_col = !source.cell_id_col.empty();
  const bool has_mask = !source.segmentation_mask_path.empty();
  if (has_cell_id_col == has_mask) {
    return false;
  }
  const std::string ext = logical_file_extension_lower(source.molecules_path);
  return is_parquet_extension(ext) || is_delimited_text_extension(ext);
}

TabularStreamSource make_tabular_stream_source(
    const TabularSourceSpec& source,
    const TabularLoadOptions& options) {
  const bool has_cell_id_col = !source.cell_id_col.empty();
  const bool has_mask = !source.segmentation_mask_path.empty();
  if (has_cell_id_col == has_mask) {
    throw std::runtime_error(has_cell_id_col
        ? "Specify either cell_id_col or segmentation_mask_path, not both"
        : "Tabular input requires either cell_id_col or segmentation_mask_path");
  }
  if (source.gene_col.empty() || source.x_col.empty() || source.y_col.empty()) {
    throw std::runtime_error("x_col, y_col, and gene_col must be provided for streaming tabular stores");
  }

  const std::string ext = logical_file_extension_lower(source.molecules_path);
  const UnionBounds bounds = union_bounds(options.crops);
  TabularStreamSource out;

  if (is_parquet_extension(ext)) {
    out.used_parquet = true;
    auto input = arrow_unwrap(arrow::io::ReadableFile::Open(source.molecules_path), "Open tabular parquet input");
    parquet::arrow::FileReaderBuilder builder;
    arrow_check(builder.Open(input), "Open tabular parquet reader");
    auto reader = arrow_unwrap(builder.Build(), "Build tabular parquet reader");
    out.parquet_reader = std::move(reader);
    out.parquet_reader->set_use_threads(true);
    out.parquet_reader->set_batch_size(65536);

    std::shared_ptr<arrow::Schema> schema;
    arrow_check(out.parquet_reader->GetSchema(&schema), "Read tabular parquet schema");
    const int x_col = required_named_field(schema, source.x_col, "x");
    const int y_col = required_named_field(schema, source.y_col, "y");
    const int gene_col = required_named_field(schema, source.gene_col, "gene");
    const auto cell_col = has_cell_id_col
        ? std::optional<int>(required_named_field(schema, source.cell_id_col, "cell id"))
        : std::nullopt;
    const auto z_col = optional_named_field(schema, source.z_col);
    const auto qv_col = optional_named_field(schema, source.qv_col);
    const auto cell_type_col = optional_named_field(schema, source.cell_type_col);
    const auto sample_id_col = optional_named_field(schema, source.sample_id_col);
    const auto fov_id_col = optional_named_field(schema, source.fov_id_col);

    std::vector<int> projected;
    add_projected_field(projected, x_col);
    add_projected_field(projected, y_col);
    if (z_col.has_value()) add_projected_field(projected, *z_col);
    if (qv_col.has_value()) add_projected_field(projected, *qv_col);
    add_projected_field(projected, gene_col);
    if (cell_col.has_value()) add_projected_field(projected, *cell_col);
    if (cell_type_col.has_value()) add_projected_field(projected, *cell_type_col);
    if (sample_id_col.has_value()) add_projected_field(projected, *sample_id_col);
    if (fov_id_col.has_value()) add_projected_field(projected, *fov_id_col);

    const auto row_groups = select_row_groups_for_numeric_filters(
        source.molecules_path,
        static_cast<std::size_t>(x_col),
        static_cast<std::size_t>(y_col),
        z_col.has_value() ? std::optional<std::size_t>(static_cast<std::size_t>(*z_col)) : std::nullopt,
        qv_col.has_value() ? std::optional<std::size_t>(static_cast<std::size_t>(*qv_col)) : std::nullopt,
        bounds,
        options.min_qv);
    out.has_z = z_col.has_value();
    out.has_qv = qv_col.has_value();
    out.has_cell_type = cell_type_col.has_value();
    out.has_sample_id = sample_id_col.has_value() || !source.sample_id.empty();
    out.has_fov_id = fov_id_col.has_value() || !source.fov_id.empty();
    out.row_groups = row_groups;
    if (row_groups.empty()) {
      return out;
    }
    out.reader = arrow_unwrap(
        out.parquet_reader->GetRecordBatchReader(row_groups, projected),
        "Create tabular parquet batch reader");
    return out;
  }

  if (is_delimited_text_extension(ext)) {
    auto input = open_delimited_input_stream(source.molecules_path, "Open tabular delimited input");
    auto read_options = arrow::csv::ReadOptions::Defaults();
    auto parse_options = arrow::csv::ParseOptions::Defaults();
    auto convert_options = arrow::csv::ConvertOptions::Defaults();
    read_options.block_size = 1 << 20;
    if (ext == "tsv") {
      parse_options.delimiter = '\t';
    }
    convert_options.column_types[source.x_col] = arrow::float64();
    convert_options.column_types[source.y_col] = arrow::float64();
    if (!source.z_col.empty()) convert_options.column_types[source.z_col] = arrow::float64();
    if (!source.qv_col.empty()) convert_options.column_types[source.qv_col] = arrow::float64();
    convert_options.column_types[source.gene_col] = arrow::utf8();
    if (has_cell_id_col) convert_options.column_types[source.cell_id_col] = arrow::utf8();
    if (!source.cell_type_col.empty()) convert_options.column_types[source.cell_type_col] = arrow::utf8();
    if (!source.sample_id_col.empty()) convert_options.column_types[source.sample_id_col] = arrow::utf8();
    if (!source.fov_id_col.empty()) convert_options.column_types[source.fov_id_col] = arrow::utf8();
    auto csv_reader = arrow_unwrap(
        arrow::csv::StreamingReader::Make(
            arrow::io::default_io_context(),
            input,
            read_options,
            parse_options,
            convert_options),
        "Create tabular delimited batch reader");
    const auto schema = csv_reader->schema();
    required_named_field(schema, source.x_col, "x");
    required_named_field(schema, source.y_col, "y");
    required_named_field(schema, source.gene_col, "gene");
    if (has_cell_id_col) {
      required_named_field(schema, source.cell_id_col, "cell id");
    }
    out.has_z = optional_named_field(schema, source.z_col).has_value();
    out.has_qv = optional_named_field(schema, source.qv_col).has_value();
    out.has_cell_type = optional_named_field(schema, source.cell_type_col).has_value();
    out.has_sample_id = optional_named_field(schema, source.sample_id_col).has_value() || !source.sample_id.empty();
    out.has_fov_id = optional_named_field(schema, source.fov_id_col).has_value() || !source.fov_id.empty();
    out.reader = csv_reader;
    return out;
  }

  throw std::runtime_error("Unsupported tabular file format for '" + source.molecules_path + "'");
}

struct TabularStreamCountsResult {
  CellCountMatrix counts;
  bool has_z = false;
  bool has_qv = false;
  bool has_transcript_id = false;
  std::int64_t scanned_rows = 0;
  std::int64_t kept_rows = 0;
};

TabularStreamCountsResult build_tabular_counts_from_stream(
    const TabularSourceSpec& source,
    const TabularLoadOptions& options) {
  const auto stream = make_tabular_stream_source(source, options);
  TabularStreamCountsResult out;
  out.has_z = stream.has_z;
  out.has_qv = stream.has_qv;
  out.has_transcript_id = false;
  if (!stream.reader) {
    return out;
  }

  const auto schema = stream.reader->schema();
  const int x_col = required_named_field(schema, source.x_col, "x");
  const int y_col = required_named_field(schema, source.y_col, "y");
  const int gene_col = required_named_field(schema, source.gene_col, "gene");
  const auto cell_col = !source.cell_id_col.empty()
      ? std::optional<int>(required_named_field(schema, source.cell_id_col, "cell id"))
      : std::nullopt;
  const auto z_col = optional_named_field(schema, source.z_col);
  const auto qv_col = optional_named_field(schema, source.qv_col);
  const auto cell_type_col = optional_named_field(schema, source.cell_type_col);
  const auto sample_id_col = optional_named_field(schema, source.sample_id_col);
  const auto fov_id_col = optional_named_field(schema, source.fov_id_col);
  if (cell_type_col.has_value() && !source.cell_metadata_path.empty() &&
      !source.cell_metadata_cell_type_col.empty()) {
    throw std::runtime_error("Specify either molecule-level cell_type_col or cell metadata sidecar, not both");
  }
  const auto cell_type_by_cell = read_cell_type_metadata(source);
  const UnionBounds bounds = union_bounds(options.crops);
  std::optional<TabularTiffMask> mask;
  if (!source.segmentation_mask_path.empty()) {
    mask = read_labeled_tiff_mask(source.segmentation_mask_path);
  }

  CellGeneCountAccumulator accumulator;
  std::shared_ptr<arrow::RecordBatch> batch;
  while (true) {
    arrow_check(stream.reader->ReadNext(&batch), "Read tabular count batch");
    if (!batch) break;
    out.scanned_rows += batch->num_rows();

    NumericArrayView x_view(batch->column(x_col));
    NumericArrayView y_view(batch->column(y_col));
    StringArrayView gene_view(batch->column(gene_col));
    std::optional<StringArrayView> cell_view;
    if (cell_col.has_value()) cell_view.emplace(batch->column(*cell_col));
    std::optional<NumericArrayView> z_view;
    if (z_col.has_value()) z_view.emplace(batch->column(*z_col));
    std::optional<NumericArrayView> qv_view;
    if (qv_col.has_value()) qv_view.emplace(batch->column(*qv_col));
    std::optional<StringArrayView> cell_type_view;
    if (cell_type_col.has_value()) cell_type_view.emplace(batch->column(*cell_type_col));
    std::optional<StringArrayView> sample_id_view;
    if (sample_id_col.has_value()) sample_id_view.emplace(batch->column(*sample_id_col));
    std::optional<StringArrayView> fov_id_view;
    if (fov_id_col.has_value()) fov_id_view.emplace(batch->column(*fov_id_col));

    for (int64_t row = 0; row < batch->num_rows(); ++row) {
      const double x = x_view.value(row);
      const double y = y_view.value(row);
      const double z = z_view.has_value() ? z_view->value(row) : 0.0;
      if (!passes_union_bounds(x, y, z, bounds)) {
        continue;
      }
      const double qv = qv_view.has_value() ? qv_view->value(row) : 0.0;
      if (options.min_qv >= 0.0 && qv_view.has_value() &&
          (!std::isfinite(qv) || qv < options.min_qv)) {
        continue;
      }
      const std::string crop_id = assign_crop_id(x, y, z, options.crops);
      if (!options.crops.empty() && crop_id.empty()) {
        continue;
      }
      std::string cell_id = cell_view.has_value()
          ? cell_view->value(row)
          : assign_cell_id_from_mask(x, y, *mask);
      if (is_unassigned_cell_id(cell_id)) {
        if (!options.keep_unassigned) {
          continue;
        }
        cell_id = "__unassigned__";
      }
      const std::string sample_id =
          sample_id_view.has_value() ? sample_id_view->value(row) : source.sample_id;
      const std::string fov_id =
          fov_id_view.has_value() ? fov_id_view->value(row) : source.fov_id;
      const std::string cell_type = cell_type_view.has_value()
          ? cell_type_view->value(row)
          : cell_type_for_cell(cell_type_by_cell, cell_id);
      accumulator.add_transcript(
          cell_id,
          gene_view.value(row),
          x,
          y,
          z,
          crop_id,
          cell_type,
          sample_id,
          fov_id);
      ++out.kept_rows;
    }
  }
  out.counts = accumulator.finalize();
  return out;
}

EncodedMoleculeStore build_tabular_encoded_store_from_stream(
    const TabularSourceSpec& source,
    const TabularLoadOptions& options) {
  const auto stream = make_tabular_stream_source(source, options);
  EncodedMoleculeStore out;
  out.has_z = stream.has_z;
  out.has_qv = stream.has_qv;
  out.has_transcript_id = false;
  // Rows of the molecule file: those of the row groups read for a Parquet
  // file, the records in order for a delimited text file.
  std::optional<SourceRowCursor> parquet_rows;
  if (stream.used_parquet) {
    parquet_rows.emplace(source.molecules_path, stream.row_groups);
    out.source_rows.assign(static_cast<std::size_t>(parquet_rows->n_source_rows()), false);
  }
  out.has_source_rows = true;
  if (!stream.reader) {
    return out;
  }

  const auto schema = stream.reader->schema();
  const int x_col = required_named_field(schema, source.x_col, "x");
  const int y_col = required_named_field(schema, source.y_col, "y");
  const int gene_col = required_named_field(schema, source.gene_col, "gene");
  const auto cell_col = !source.cell_id_col.empty()
      ? std::optional<int>(required_named_field(schema, source.cell_id_col, "cell id"))
      : std::nullopt;
  const auto z_col = optional_named_field(schema, source.z_col);
  const auto qv_col = optional_named_field(schema, source.qv_col);
  const auto cell_type_col = optional_named_field(schema, source.cell_type_col);
  const auto sample_id_col = optional_named_field(schema, source.sample_id_col);
  const auto fov_id_col = optional_named_field(schema, source.fov_id_col);
  if (cell_type_col.has_value() && !source.cell_metadata_path.empty() &&
      !source.cell_metadata_cell_type_col.empty()) {
    throw std::runtime_error("Specify either molecule-level cell_type_col or cell metadata sidecar, not both");
  }
  const auto cell_type_by_cell = read_cell_type_metadata(source);
  const UnionBounds bounds = union_bounds(options.crops);
  std::optional<TabularTiffMask> mask;
  if (!source.segmentation_mask_path.empty()) {
    mask = read_labeled_tiff_mask(source.segmentation_mask_path);
  }

  EncodedMoleculeAccumulator accumulator(
      qv_col.has_value(),
      /*store_overlaps_nucleus=*/false,
      /*store_nucleus_distance=*/false);
  std::shared_ptr<arrow::RecordBatch> batch;
  while (true) {
    arrow_check(stream.reader->ReadNext(&batch), "Read tabular molecule batch");
    if (!batch) break;
    out.scanned_rows += batch->num_rows();

    NumericArrayView x_view(batch->column(x_col));
    NumericArrayView y_view(batch->column(y_col));
    StringArrayView gene_view(batch->column(gene_col));
    std::optional<StringArrayView> cell_view;
    if (cell_col.has_value()) cell_view.emplace(batch->column(*cell_col));
    std::optional<NumericArrayView> z_view;
    if (z_col.has_value()) z_view.emplace(batch->column(*z_col));
    std::optional<NumericArrayView> qv_view;
    if (qv_col.has_value()) qv_view.emplace(batch->column(*qv_col));
    std::optional<StringArrayView> cell_type_view;
    if (cell_type_col.has_value()) cell_type_view.emplace(batch->column(*cell_type_col));
    std::optional<StringArrayView> sample_id_view;
    if (sample_id_col.has_value()) sample_id_view.emplace(batch->column(*sample_id_col));
    std::optional<StringArrayView> fov_id_view;
    if (fov_id_col.has_value()) fov_id_view.emplace(batch->column(*fov_id_col));

    for (int64_t row = 0; row < batch->num_rows(); ++row) {
      std::size_t source_row = 0;
      if (parquet_rows.has_value()) {
        source_row = static_cast<std::size_t>(parquet_rows->next());
      } else {
        source_row = out.source_rows.size();
        out.source_rows.push_back(false);
      }
      const double x = x_view.value(row);
      const double y = y_view.value(row);
      const double z = z_view.has_value() ? z_view->value(row) : 0.0;
      if (!passes_union_bounds(x, y, z, bounds)) {
        continue;
      }
      const double qv = qv_view.has_value() ? qv_view->value(row) : 0.0;
      if (options.min_qv >= 0.0 && qv_view.has_value() &&
          (!std::isfinite(qv) || qv < options.min_qv)) {
        continue;
      }
      const std::string crop_id = assign_crop_id(x, y, z, options.crops);
      if (!options.crops.empty() && crop_id.empty()) {
        continue;
      }
      std::string cell_id = cell_view.has_value()
          ? cell_view->value(row)
          : assign_cell_id_from_mask(x, y, *mask);
      if (is_unassigned_cell_id(cell_id)) {
        if (!options.keep_unassigned) {
          continue;
        }
        cell_id = "__unassigned__";
      }
      const std::string sample_id =
          sample_id_view.has_value() ? sample_id_view->value(row) : source.sample_id;
      const std::string fov_id =
          fov_id_view.has_value() ? fov_id_view->value(row) : source.fov_id;
      const std::string cell_type = cell_type_view.has_value()
          ? cell_type_view->value(row)
          : cell_type_for_cell(cell_type_by_cell, cell_id);
      out.source_rows[source_row] = true;
      accumulator.add_transcript(
          cell_id,
          gene_view.value(row),
          x,
          y,
          z,
          qv,
          -1,
          std::numeric_limits<double>::quiet_NaN(),
          crop_id,
          cell_type,
          sample_id,
          fov_id);
      ++out.kept_rows;
    }
  }

  auto encoded = accumulator.finalize();
  encoded.has_z = out.has_z;
  encoded.has_qv = out.has_qv;
  encoded.has_transcript_id = out.has_transcript_id;
  encoded.scanned_rows = out.scanned_rows;
  encoded.kept_rows = out.kept_rows;
  encoded.has_source_rows = out.has_source_rows;
  encoded.source_rows = std::move(out.source_rows);
  return encoded;
}

void write_genes(const std::filesystem::path& path, const std::vector<std::string>& genes, int row_group_size) {
  std::vector<int> gene_idx(genes.size());
  std::iota(gene_idx.begin(), gene_idx.end(), 0);
  const auto table = arrow::Table::Make(
      arrow::schema({arrow::field("gene_idx", arrow::int32()), arrow::field("gene", arrow::utf8())}),
      {build_int32_array(gene_idx), build_string_array(genes)});
  write_parquet_table(table, path, row_group_size);
}

void write_cells(
    const std::filesystem::path& path,
    const CellCountMatrix& counts,
    int row_group_size) {
  const int n = static_cast<int>(counts.cells.cell_ids.size());
  std::vector<int> cell_idx(static_cast<std::size_t>(n));
  std::iota(cell_idx.begin(), cell_idx.end(), 0);
  std::vector<std::shared_ptr<arrow::Field>> fields = {
      arrow::field("cell_idx", arrow::int32()),
      arrow::field("cell_id", arrow::utf8()),
      arrow::field("transcript_count", arrow::int32()),
      arrow::field("centroid_x", arrow::float64()),
      arrow::field("centroid_y", arrow::float64()),
      arrow::field("centroid_z", arrow::float64()),
      arrow::field("crop_id", arrow::utf8())};
  std::vector<std::shared_ptr<arrow::Array>> arrays = {
      build_int32_array(cell_idx),
      build_string_array(counts.cells.cell_ids),
      build_int32_array(counts.transcript_counts),
      build_double_array(counts.cells.centroid_x),
      build_double_array(counts.cells.centroid_y),
      build_double_array(counts.cells.centroid_z),
      build_string_array(counts.crop_ids)};
  if (!counts.cells.cell_types.empty()) {
    fields.push_back(arrow::field("cell_type", arrow::utf8()));
    arrays.push_back(build_string_array(counts.cells.cell_types));
  }
  if (!counts.cells.sample_ids.empty()) {
    fields.push_back(arrow::field("sample_id", arrow::utf8()));
    arrays.push_back(build_string_array(counts.cells.sample_ids));
  }
  if (!counts.cells.fov_ids.empty()) {
    fields.push_back(arrow::field("fov_id", arrow::utf8()));
    arrays.push_back(build_string_array(counts.cells.fov_ids));
  }
  write_parquet_table(arrow::Table::Make(std::make_shared<arrow::Schema>(fields), arrays), path, row_group_size);
}

// Writes a table handed over in pieces with the row groups one WriteTable
// call on the whole table gives: groups of row_group_size rows and a shorter
// last one. Every piece but the last must hold a multiple of row_group_size
// rows; pieces of that kind are cut with piece_rows().
class PiecewiseTableWriter {
 public:
  PiecewiseTableWriter(
      const std::filesystem::path& path,
      std::shared_ptr<arrow::Schema> schema,
      int row_group_size)
      : schema_(std::move(schema)), row_group_size_(std::max(row_group_size, 1)) {
    ensure_directory(path.parent_path());
    sink_ = arrow_unwrap(arrow::io::FileOutputStream::Open(path.string()), "Open parquet output");
    writer_ = arrow_unwrap(
        parquet::arrow::FileWriter::Open(*schema_, arrow::default_memory_pool(), sink_),
        "Open parquet writer");
  }

  // Rows per piece: the multiple of the row-group size nearest above about
  // four million rows.
  std::int64_t piece_rows() const {
    const std::int64_t groups = std::max<std::int64_t>(1, (std::int64_t(4) << 20) / row_group_size_);
    return groups * row_group_size_;
  }

  void write(const std::vector<std::shared_ptr<arrow::Array>>& arrays) {
    const auto table = arrow::Table::Make(schema_, arrays);
    arrow_check(
        writer_->WriteTable(
            *table,
            std::max<std::int64_t>(1, std::min<std::int64_t>(table->num_rows(), row_group_size_))),
        "Write parquet table");
    wrote_ = true;
  }

  // An empty table still gets its (empty) write, as a whole-table write does.
  void close(const std::vector<std::shared_ptr<arrow::Array>>& empty_arrays) {
    if (!wrote_) write(empty_arrays);
    arrow_check(writer_->Close(), "Close parquet writer");
    arrow_check(sink_->Close(), "Close parquet sink");
  }

 private:
  std::shared_ptr<arrow::Schema> schema_;
  std::int64_t row_group_size_ = 65536;
  std::shared_ptr<arrow::io::FileOutputStream> sink_;
  std::unique_ptr<parquet::arrow::FileWriter> writer_;
  bool wrote_ = false;
};

// One row per nonzero cell-gene count, cells in order; written in pieces so
// that no second copy of the matrix is held.
void write_counts(const std::filesystem::path& path, const CellCountMatrix& counts, int row_group_size) {
  const auto schema = arrow::schema({
      arrow::field("cell_idx", arrow::int32()),
      arrow::field("gene_idx", arrow::int32()),
      arrow::field("count", arrow::int32())});
  PiecewiseTableWriter writer(path, schema, row_group_size);
  const std::int64_t n = static_cast<std::int64_t>(counts.values.size());
  const std::int64_t piece = writer.piece_rows();
  std::size_t cell = 0;
  for (std::int64_t start = 0; start < n; start += piece) {
    const std::int64_t end = std::min(n, start + piece);
    arrow::Int32Builder cell_idx;
    arrow::Int32Builder gene_idx;
    arrow::Int32Builder count;
    arrow_check(cell_idx.Reserve(end - start), "Reserve count rows");
    arrow_check(gene_idx.Reserve(end - start), "Reserve count rows");
    arrow_check(count.Reserve(end - start), "Reserve count rows");
    for (std::int64_t p = start; p < end; ++p) {
      while (counts.indptr[cell + 1] <= p) ++cell;
      cell_idx.UnsafeAppend(static_cast<int>(cell));
      gene_idx.UnsafeAppend(counts.indices[static_cast<std::size_t>(p)]);
      count.UnsafeAppend(static_cast<int>(counts.values[static_cast<std::size_t>(p)]));
    }
    writer.write({
        arrow_unwrap(cell_idx.Finish(), "Finish count rows"),
        arrow_unwrap(gene_idx.Finish(), "Finish count rows"),
        arrow_unwrap(count.Finish(), "Finish count rows")});
  }
  writer.close({build_int32_array({}), build_int32_array({}), build_int32_array({})});
}

void write_molecules(
    const std::filesystem::path& path,
    const std::filesystem::path& offsets_path,
    const TranscriptTable& table,
    const std::vector<std::string>* transcript_crop_ids,
    int row_group_size) {
  std::vector<std::size_t> order(table.size());
  std::iota(order.begin(), order.end(), 0U);
  std::stable_sort(order.begin(), order.end(), [&](std::size_t lhs, std::size_t rhs) {
    if (table.cell_index[lhs] != table.cell_index[rhs]) return table.cell_index[lhs] < table.cell_index[rhs];
    return lhs < rhs;
  });

  std::vector<std::int64_t> obs_id;
  std::vector<int> cell_idx;
  std::vector<int> gene_idx;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<double> qv;
  std::vector<int> overlaps_nucleus;
  std::vector<double> nucleus_distance;
  std::vector<std::string> transcript_id;
  std::vector<std::string> crop_id;
  obs_id.reserve(order.size());
  cell_idx.reserve(order.size());
  gene_idx.reserve(order.size());
  x.reserve(order.size());
  y.reserve(order.size());
  z.reserve(order.size());
  if (!table.qv.empty()) qv.reserve(order.size());
  if (!table.overlaps_nucleus.empty()) overlaps_nucleus.reserve(order.size());
  if (!table.nucleus_distance.empty()) nucleus_distance.reserve(order.size());
  if (!table.transcript_ids.empty()) transcript_id.reserve(order.size());
  if (transcript_crop_ids != nullptr && transcript_crop_ids->size() == table.size()) crop_id.reserve(order.size());

  std::vector<int> offset_cell_idx(table.num_cells());
  std::vector<std::int64_t> offset_start(table.num_cells(), -1);
  std::vector<std::int64_t> offset_end(table.num_cells(), -1);
  std::iota(offset_cell_idx.begin(), offset_cell_idx.end(), 0);

  for (std::size_t sorted = 0; sorted < order.size(); ++sorted) {
    const std::size_t row = order[sorted];
    const int cell = table.cell_index[row];
    if (offset_start[static_cast<std::size_t>(cell)] < 0) {
      offset_start[static_cast<std::size_t>(cell)] = static_cast<std::int64_t>(sorted);
    }
    offset_end[static_cast<std::size_t>(cell)] = static_cast<std::int64_t>(sorted + 1);
    obs_id.push_back(static_cast<std::int64_t>(row));
    cell_idx.push_back(cell);
    gene_idx.push_back(table.gene_index[row]);
    x.push_back(table.x[row]);
    y.push_back(table.y[row]);
    z.push_back(table.z[row]);
    if (!table.qv.empty()) qv.push_back(table.qv[row]);
    if (!table.overlaps_nucleus.empty()) overlaps_nucleus.push_back(table.overlaps_nucleus[row]);
    if (!table.nucleus_distance.empty()) nucleus_distance.push_back(table.nucleus_distance[row]);
    if (!table.transcript_ids.empty()) transcript_id.push_back(table.transcript_ids[row]);
    if (transcript_crop_ids != nullptr && transcript_crop_ids->size() == table.size()) {
      crop_id.push_back((*transcript_crop_ids)[row]);
    }
  }

  std::vector<std::shared_ptr<arrow::Field>> fields = {
      arrow::field("obs_id", arrow::int64()),
      arrow::field("cell_idx", arrow::int32()),
      arrow::field("gene_idx", arrow::int32()),
      arrow::field("x", arrow::float64()),
      arrow::field("y", arrow::float64()),
      arrow::field("z", arrow::float64())};
  std::vector<std::shared_ptr<arrow::Array>> arrays = {
      build_int64_array(obs_id),
      build_int32_array(cell_idx),
      build_int32_array(gene_idx),
      build_double_array(x),
      build_double_array(y),
      build_double_array(z)};
  if (!qv.empty()) {
    fields.push_back(arrow::field("qv", arrow::float64()));
    arrays.push_back(build_double_array(qv));
  }
  if (!overlaps_nucleus.empty()) {
    fields.push_back(arrow::field("overlaps_nucleus", arrow::int32()));
    arrays.push_back(build_int32_array(overlaps_nucleus));
  }
  if (!nucleus_distance.empty()) {
    fields.push_back(arrow::field("nucleus_distance", arrow::float64()));
    arrays.push_back(build_double_array(nucleus_distance));
  }
  if (!transcript_id.empty()) {
    fields.push_back(arrow::field("transcript_id", arrow::utf8()));
    arrays.push_back(build_string_array(transcript_id));
  }
  if (!crop_id.empty()) {
    fields.push_back(arrow::field("crop_id", arrow::utf8()));
    arrays.push_back(build_string_array(crop_id));
  }
  write_parquet_table(arrow::Table::Make(std::make_shared<arrow::Schema>(fields), arrays), path, row_group_size);

  const auto offsets = arrow::Table::Make(
      arrow::schema({
          arrow::field("cell_idx", arrow::int32()),
          arrow::field("start", arrow::int64()),
          arrow::field("end", arrow::int64())}),
      {build_int32_array(offset_cell_idx), build_int64_array(offset_start), build_int64_array(offset_end)});
  write_parquet_table(offsets, offsets_path, row_group_size);
}

// molecules.parquet and cell_offsets.parquet of a store: the molecules by
// cell and, within a cell, by obs_id, written in pieces gathered from the
// columns held in reading order. Up to four pieces are gathered at a time on
// threads of their own; they are written in their order by this thread.
void write_encoded_molecules(
    const std::filesystem::path& path,
    const std::filesystem::path& offsets_path,
    const EncodedMoleculeStore& store,
    int row_group_size,
    int num_threads = 1) {
  const std::size_t n = store.size();
  if (store.cell_order.size() != n) {
    throw std::runtime_error("the molecules of the store being written have not been ordered by cell");
  }
  const bool has_qv = !store.qv.empty();
  const bool has_overlaps = !store.overlaps_nucleus.empty();
  const bool has_distance = !store.nucleus_distance.empty();
  const bool has_crop_id = store.crop_code.size() == n && n > 0;

  std::vector<std::shared_ptr<arrow::Field>> fields = {
      arrow::field("obs_id", arrow::int64()),
      arrow::field("cell_idx", arrow::int32()),
      arrow::field("gene_idx", arrow::int32()),
      arrow::field("x", arrow::float64()),
      arrow::field("y", arrow::float64()),
      arrow::field("z", arrow::float64())};
  if (has_qv) fields.push_back(arrow::field("qv", arrow::float64()));
  if (has_overlaps) fields.push_back(arrow::field("overlaps_nucleus", arrow::int32()));
  if (has_distance) fields.push_back(arrow::field("nucleus_distance", arrow::float64()));
  if (has_crop_id) fields.push_back(arrow::field("crop_id", arrow::utf8()));
  PiecewiseTableWriter writer(path, std::make_shared<arrow::Schema>(fields), row_group_size);

  auto write_piece = [&](std::size_t start, std::size_t end) {
    const std::int64_t rows = static_cast<std::int64_t>(end - start);
    arrow::Int64Builder obs_id;
    arrow::Int32Builder cell_idx;
    arrow::Int32Builder gene_idx;
    arrow::DoubleBuilder x;
    arrow::DoubleBuilder y;
    arrow::DoubleBuilder z;
    arrow::DoubleBuilder qv;
    arrow::Int32Builder overlaps_nucleus;
    arrow::DoubleBuilder nucleus_distance;
    arrow::StringBuilder crop_id;
    arrow_check(obs_id.Reserve(rows), "Reserve molecule rows");
    arrow_check(cell_idx.Reserve(rows), "Reserve molecule rows");
    arrow_check(gene_idx.Reserve(rows), "Reserve molecule rows");
    arrow_check(x.Reserve(rows), "Reserve molecule rows");
    arrow_check(y.Reserve(rows), "Reserve molecule rows");
    arrow_check(z.Reserve(rows), "Reserve molecule rows");
    if (has_qv) arrow_check(qv.Reserve(rows), "Reserve molecule rows");
    if (has_overlaps) arrow_check(overlaps_nucleus.Reserve(rows), "Reserve molecule rows");
    if (has_distance) arrow_check(nucleus_distance.Reserve(rows), "Reserve molecule rows");
    if (has_crop_id) arrow_check(crop_id.Reserve(rows), "Reserve molecule rows");
    for (std::size_t sorted = start; sorted < end; ++sorted) {
      const std::size_t row = static_cast<std::size_t>(store.cell_order[sorted]);
      obs_id.UnsafeAppend(static_cast<std::int64_t>(row));
      cell_idx.UnsafeAppend(store.cell_idx[row]);
      gene_idx.UnsafeAppend(store.gene_idx[row]);
      x.UnsafeAppend(store.x[row]);
      y.UnsafeAppend(store.y[row]);
      z.UnsafeAppend(store.z[row]);
      if (has_qv) qv.UnsafeAppend(store.qv[row]);
      if (has_overlaps) overlaps_nucleus.UnsafeAppend(static_cast<int>(store.overlaps_nucleus[row]));
      if (has_distance) nucleus_distance.UnsafeAppend(store.nucleus_distance[row]);
      if (has_crop_id) {
        arrow_check(
            crop_id.Append(store.crop_names[static_cast<std::size_t>(store.crop_code[row])]),
            "Append crop id");
      }
    }
    std::vector<std::shared_ptr<arrow::Array>> arrays = {
        arrow_unwrap(obs_id.Finish(), "Finish molecule rows"),
        arrow_unwrap(cell_idx.Finish(), "Finish molecule rows"),
        arrow_unwrap(gene_idx.Finish(), "Finish molecule rows"),
        arrow_unwrap(x.Finish(), "Finish molecule rows"),
        arrow_unwrap(y.Finish(), "Finish molecule rows"),
        arrow_unwrap(z.Finish(), "Finish molecule rows")};
    if (has_qv) arrays.push_back(arrow_unwrap(qv.Finish(), "Finish molecule rows"));
    if (has_overlaps) arrays.push_back(arrow_unwrap(overlaps_nucleus.Finish(), "Finish molecule rows"));
    if (has_distance) arrays.push_back(arrow_unwrap(nucleus_distance.Finish(), "Finish molecule rows"));
    if (has_crop_id) arrays.push_back(arrow_unwrap(crop_id.Finish(), "Finish molecule rows"));
    return arrays;
  };
  const std::size_t piece = static_cast<std::size_t>(writer.piece_rows());
  using PieceArrays = std::vector<std::shared_ptr<arrow::Array>>;
  ordered_parallel<PieceArrays>(
      static_cast<int>((n + piece - 1) / piece), std::min(std::max(num_threads, 1), 4),
      [&](int, int task) {
        const std::size_t start = static_cast<std::size_t>(task) * piece;
        return write_piece(start, std::min(n, start + piece));
      },
      [&](int, PieceArrays& arrays) { writer.write(arrays); });
  writer.close(write_piece(0, 0));

  // Row range of each cell: consecutive, in cell order; a cell without
  // molecules has none.
  const std::size_t n_cells = store.counts.cells.cell_ids.size();
  std::vector<int> offset_cell_idx(n_cells);
  std::vector<std::int64_t> offset_start(n_cells, -1);
  std::vector<std::int64_t> offset_end(n_cells, -1);
  std::iota(offset_cell_idx.begin(), offset_cell_idx.end(), 0);
  std::int64_t position = 0;
  for (std::size_t cell = 0; cell < n_cells; ++cell) {
    const std::int64_t molecules = store.counts.transcript_counts[cell];
    if (molecules > 0) {
      offset_start[cell] = position;
      offset_end[cell] = position + molecules;
    }
    position += molecules;
  }
  const auto offsets = arrow::Table::Make(
      arrow::schema({
          arrow::field("cell_idx", arrow::int32()),
          arrow::field("start", arrow::int64()),
          arrow::field("end", arrow::int64())}),
      {build_int32_array(offset_cell_idx), build_int64_array(offset_start), build_int64_array(offset_end)});
  write_parquet_table(offsets, offsets_path, row_group_size);
}

// Compression of the files that hold one flag or state per source row.
arrow::Compression::type row_flag_compression() {
  return arrow::util::Codec::IsAvailable(arrow::Compression::ZSTD)
      ? arrow::Compression::ZSTD
      : arrow::Compression::UNCOMPRESSED;
}

constexpr std::int64_t kSourceRowGroupRows = std::int64_t{1} << 24;

// source_rows.parquet: one boolean column in_store, one row per row of the
// source molecule file.
void write_source_rows(const std::filesystem::path& path, const std::vector<bool>& rows) {
  ensure_directory(path.parent_path());
  const auto schema = arrow::schema({arrow::field("in_store", arrow::boolean(), /*nullable=*/false)});
  auto sink = arrow_unwrap(arrow::io::FileOutputStream::Open(path.string()), "Open source rows output");
  const auto properties = parquet::WriterProperties::Builder()
      .compression(row_flag_compression())
      ->max_row_group_length(kSourceRowGroupRows)
      ->build();
  auto writer = arrow_unwrap(
      parquet::arrow::FileWriter::Open(*schema, arrow::default_memory_pool(), sink, properties),
      "Open source rows writer");
  const auto n = static_cast<std::int64_t>(rows.size());
  for (std::int64_t start = 0; start < n || start == 0; start += kSourceRowGroupRows) {
    const std::int64_t end = std::min(n, start + kSourceRowGroupRows);
    arrow::BooleanBuilder builder;
    arrow_check(builder.Reserve(end - start), "Reserve source rows");
    for (std::int64_t row = start; row < end; ++row) {
      builder.UnsafeAppend(rows[static_cast<std::size_t>(row)]);
    }
    std::shared_ptr<arrow::Array> array;
    arrow_check(builder.Finish(&array), "Build source rows");
    arrow_check(
        writer->WriteTable(*arrow::Table::Make(schema, {array}), std::max<std::int64_t>(end - start, 1)),
        "Write source rows");
    if (n == 0) break;
  }
  arrow_check(writer->Close(), "Close source rows writer");
  arrow_check(sink->Close(), "Close source rows output");
}

// Records the molecule file of a store in its manifest and writes the rows
// the store kept, when the builder recorded them.
void record_molecule_source(
    InputStoreManifest& manifest,
    const InputStorePaths& paths,
    const std::string& molecule_file,
    const std::vector<bool>* source_rows) {
  std::error_code ec;
  std::filesystem::remove(paths.source_rows_parquet, ec);
  manifest.molecule_source_file = normalize_path_for_store(molecule_file);
  if (!molecule_file.empty() && file_exists(molecule_file)) {
    manifest.molecule_source_size = static_cast<std::uint64_t>(file_size_or_zero(molecule_file));
    manifest.molecule_source_signature = input_file_content_signature(molecule_file);
  }
  if (source_rows != nullptr) {
    write_source_rows(paths.source_rows_parquet, *source_rows);
    manifest.n_source_rows = static_cast<std::int64_t>(source_rows->size());
    manifest.has_source_rows = true;
  }
}

nlohmann::json manifest_to_json(const InputStoreManifest& manifest) {
  auto normalized = manifest;
  normalized.has_molecule_rows = normalized.has_molecule_rows || normalized.has_molecules;
  normalized.has_molecules = normalized.has_molecules || normalized.has_molecule_rows;
  if (normalized.store_mode.empty()) {
    normalized.store_mode = normalized.has_molecule_rows ? "full" : "counts";
  }
  return nlohmann::json{
      {"format_version", normalized.format_version},
      {"source_type", normalized.source_type},
      {"store_mode", normalized.store_mode},
      {"source_path", normalized.source_path},
      {"source_fingerprint", normalized.source_fingerprint},
      {"source_signature", normalized.source_signature},
      {"filter_signature", normalized.filter_signature},
      {"has_molecules", normalized.has_molecules},
      {"has_molecule_rows", normalized.has_molecule_rows},
      {"has_cell_gene_counts", normalized.has_cell_gene_counts},
      {"has_cell_offsets", normalized.has_cell_offsets},
      {"has_spatial_tiles", normalized.has_spatial_tiles},
      {"has_labels", normalized.has_labels},
      {"has_factor_scores", normalized.has_factor_scores},
      {"n_molecules", normalized.n_molecules},
      {"n_cells", normalized.n_cells},
      {"n_genes", normalized.n_genes},
      {"has_z", normalized.has_z},
      {"has_qv", normalized.has_qv},
      {"has_transcript_id", normalized.has_transcript_id},
      {"has_cell_type", normalized.has_cell_type},
      {"has_sample_id", normalized.has_sample_id},
      {"has_fov_id", normalized.has_fov_id},
      {"has_overlaps_nucleus", normalized.has_overlaps_nucleus},
      {"has_nucleus_distance", normalized.has_nucleus_distance},
      {"molecule_source_file", normalized.molecule_source_file},
      {"molecule_source_size", normalized.molecule_source_size},
      {"molecule_source_signature", normalized.molecule_source_signature},
      {"n_source_rows", normalized.n_source_rows},
      {"has_source_rows", normalized.has_source_rows}};
}

InputStoreManifest manifest_from_json(const nlohmann::json& json, const std::filesystem::path& root) {
  InputStoreManifest manifest;
  manifest.root_dir = root.string();
  manifest.format_version = json.value("format_version", "0.1");
  manifest.source_type = json.value("source_type", "");
  manifest.store_mode = json.value("store_mode", "");
  manifest.source_path = json.value("source_path", "");
  manifest.source_fingerprint = json.value("source_fingerprint", "");
  manifest.source_signature = json.value("source_signature", "");
  manifest.filter_signature = json.value("filter_signature", "");
  manifest.has_molecules = json.value("has_molecules", false);
  manifest.has_molecule_rows = json.value("has_molecule_rows", manifest.has_molecules);
  manifest.has_cell_gene_counts = json.value("has_cell_gene_counts", false);
  manifest.has_cell_offsets = json.value("has_cell_offsets", false);
  manifest.has_spatial_tiles = json.value("has_spatial_tiles", false);
  manifest.has_labels = json.value("has_labels", false);
  manifest.has_factor_scores = json.value("has_factor_scores", false);
  manifest.n_molecules = json.value("n_molecules", static_cast<std::size_t>(0));
  manifest.n_cells = json.value("n_cells", static_cast<std::size_t>(0));
  manifest.n_genes = json.value("n_genes", static_cast<std::size_t>(0));
  manifest.has_z = json.value("has_z", true);
  manifest.has_qv = json.value("has_qv", false);
  manifest.has_transcript_id = json.value("has_transcript_id", false);
  manifest.has_cell_type = json.value("has_cell_type", false);
  manifest.has_sample_id = json.value("has_sample_id", false);
  manifest.has_fov_id = json.value("has_fov_id", false);
  manifest.has_overlaps_nucleus = json.value("has_overlaps_nucleus", false);
  manifest.has_nucleus_distance = json.value("has_nucleus_distance", false);
  manifest.molecule_source_file = json.value("molecule_source_file", "");
  manifest.molecule_source_size = json.value("molecule_source_size", static_cast<std::uint64_t>(0));
  manifest.molecule_source_signature = json.value("molecule_source_signature", "");
  manifest.n_source_rows = json.value("n_source_rows", static_cast<std::int64_t>(0));
  manifest.has_source_rows = json.value("has_source_rows", false);
  manifest.has_molecule_rows = manifest.has_molecule_rows || manifest.has_molecules;
  manifest.has_molecules = manifest.has_molecules || manifest.has_molecule_rows;
  if (manifest.store_mode.empty()) {
    manifest.store_mode = manifest.has_molecule_rows ? "full" : "counts";
  }
  return manifest;
}

void write_manifest(const InputStoreManifest& manifest) {
  const auto paths = make_input_store_paths(manifest.root_dir);
  // Written to a temporary file and renamed, so a reader never sees a
  // partly written manifest.
  const std::string temporary = paths.manifest_json + ".tmp";
  {
    std::ofstream out(temporary);
    if (!out) {
      throw std::runtime_error("Could not open input store manifest for writing: " + temporary);
    }
    out << manifest_to_json(manifest).dump(2) << "\n";
    if (!out) {
      throw std::runtime_error("Could not write input store manifest: " + temporary);
    }
  }
  std::error_code ec;
  std::filesystem::rename(temporary, paths.manifest_json, ec);
  if (ec) {
    std::filesystem::remove(temporary, ec);
    throw std::runtime_error("Could not replace input store manifest: " + paths.manifest_json);
  }
}

using ProgressCallback = std::function<void(const std::string&, double)>;

void emit_store_notice(
    const InputStoreBuildOptions& store_options,
    const ProgressCallback& progress,
    const std::string& message) {
  if (store_options.notice) {
    store_options.notice(message);
  } else if (progress) {
    progress(message, -1.0);
  }
}

// Reuse an existing store after its source was matched; an updated source
// record is written when the store was matched by content, and a store that
// cannot be written to (read-only media) stays usable without it.
InputStoreManifest reuse_checked_store(
    const ExistingStoreCheck& check,
    const InputStoreBuildOptions& store_options,
    const ProgressCallback& progress) {
  if (check.manifest_changed) {
    try {
      write_manifest(check.manifest);
    } catch (const std::exception&) {
    }
  }
  if (!check.notice.empty()) {
    emit_store_notice(store_options, progress, check.notice);
  }
  return check.manifest;
}

// Before a store that exists is rebuilt, report why.
void report_store_rebuild(
    const ExistingStoreCheck& check,
    const InputStoreBuildOptions& store_options,
    const ProgressCallback& progress) {
  if (store_options.force) {
    if (check.exists) {
      emit_store_notice(
          store_options, progress, "Rebuilding the input store in " + store_options.store_dir + ": force requested");
    }
    return;
  }
  if (check.exists && !check.reason.empty()) {
    emit_store_notice(
        store_options, progress, "Rebuilding the input store in " + store_options.store_dir + ": " + check.reason);
  }
}

// A complete store is used as it is when its source is not available.
InputStoreManifest reuse_store_without_source(
    const std::string& source_type,
    const std::string& source_path,
    const std::string& filter_signature,
    const InputStoreBuildOptions& store_options,
    const ProgressCallback& progress) {
  const std::string unavailable = "The source " + source_path + " is not available";
  if (store_options.force) {
    throw std::runtime_error(unavailable + "; the input store cannot be rebuilt");
  }
  const auto paths = make_input_store_paths(store_options.store_dir);
  if (!file_exists(paths.manifest_json)) {
    throw std::runtime_error(unavailable + " and there is no input store in " + store_options.store_dir);
  }
  const auto manifest = read_input_store_manifest(store_options.store_dir);
  std::string problem;
  const std::string current_version = InputStoreManifest{}.format_version;
  if (manifest.format_version != current_version) {
    problem = "its format version " + manifest.format_version + " differs from " + current_version;
  } else if (manifest.source_type != source_type) {
    problem = "it was built from a " + manifest.source_type + " source";
  } else if (comparable_filter_signature(manifest.filter_signature, false) !=
             comparable_filter_signature(filter_signature, false)) {
    problem = "it was built with other filter settings";
  } else if (!manifest.has_cell_gene_counts) {
    problem = "it holds no cell-gene counts";
  } else if (store_options.materialize_molecules && !manifest.has_molecules) {
    problem = "it holds counts but no molecules";
  }
  if (!problem.empty()) {
    throw std::runtime_error(
        unavailable + " and the input store in " + store_options.store_dir + " cannot be used: " + problem);
  }
  emit_store_notice(
      store_options,
      progress,
      unavailable + "; using the input store in " + store_options.store_dir +
          " without checking it against the source");
  return manifest;
}

InputStoreManifest write_store_from_table(
    const std::string& source_type,
    const std::string& source_path,
    const std::string& source_fingerprint,
    const std::string& source_signature,
    const std::string& filter_signature,
    const TranscriptTable& table,
    const CellTable& cells,
    const std::vector<std::string>* transcript_crop_ids,
    const InputStoreBuildOptions& options,
    const std::string& molecule_file = {},
    const std::vector<bool>* source_rows = nullptr) {
  const auto paths = make_input_store_paths(options.store_dir);
  ensure_directory(paths.root_dir);
  const auto counts = build_counts_from_table(table, cells, transcript_crop_ids);
  write_genes(paths.genes_parquet, counts.genes, options.parquet_row_group_size);
  write_cells(paths.cells_parquet, counts, options.parquet_row_group_size);
  write_counts(paths.counts_parquet, counts, options.parquet_row_group_size);
  if (options.materialize_molecules) {
    write_molecules(
        paths.molecules_parquet,
        paths.cell_offsets_parquet,
        table,
        transcript_crop_ids,
        options.parquet_row_group_size);
  }

  InputStoreManifest manifest;
  manifest.root_dir = paths.root_dir;
  manifest.source_type = source_type;
  manifest.store_mode = options.materialize_molecules ? "full" : "counts";
  manifest.source_path = source_path;
  manifest.source_fingerprint = source_fingerprint;
  manifest.source_signature = source_signature;
  manifest.filter_signature = filter_signature;
  manifest.has_molecules = options.materialize_molecules;
  manifest.has_molecule_rows = options.materialize_molecules;
  manifest.has_cell_gene_counts = true;
  manifest.has_cell_offsets = options.materialize_molecules;
  manifest.n_molecules = table.size();
  manifest.n_cells = table.num_cells();
  manifest.n_genes = table.num_genes();
  manifest.has_z = true;
  manifest.has_qv = !table.qv.empty();
  manifest.has_transcript_id = !table.transcript_ids.empty();
  manifest.has_cell_type = !counts.cells.cell_types.empty();
  manifest.has_sample_id = !counts.cells.sample_ids.empty();
  manifest.has_fov_id = !counts.cells.fov_ids.empty();
  manifest.has_overlaps_nucleus = options.materialize_molecules && !table.overlaps_nucleus.empty();
  manifest.has_nucleus_distance = options.materialize_molecules && !table.nucleus_distance.empty();
  record_molecule_source(
      manifest, paths, molecule_file, options.materialize_molecules ? source_rows : nullptr);
  write_manifest(manifest);
  return manifest;
}

InputStoreManifest write_counts_only_store(
    const std::string& source_type,
    const std::string& source_path,
    const std::string& source_fingerprint,
    const std::string& source_signature,
    const std::string& filter_signature,
    const CellCountMatrix& counts,
    std::size_t n_molecules,
    bool has_z,
    bool has_qv,
    bool has_transcript_id,
    const InputStoreBuildOptions& options) {
  const auto paths = make_input_store_paths(options.store_dir);
  ensure_directory(paths.root_dir);
  write_genes(paths.genes_parquet, counts.genes, options.parquet_row_group_size);
  write_cells(paths.cells_parquet, counts, options.parquet_row_group_size);
  write_counts(paths.counts_parquet, counts, options.parquet_row_group_size);

  InputStoreManifest manifest;
  manifest.root_dir = paths.root_dir;
  manifest.source_type = source_type;
  manifest.store_mode = "counts";
  manifest.source_path = source_path;
  manifest.source_fingerprint = source_fingerprint;
  manifest.source_signature = source_signature;
  manifest.filter_signature = filter_signature;
  manifest.has_molecules = false;
  manifest.has_molecule_rows = false;
  manifest.has_cell_gene_counts = true;
  manifest.has_cell_offsets = false;
  manifest.n_molecules = n_molecules;
  manifest.n_cells = counts.cells.cell_ids.size();
  manifest.n_genes = counts.genes.size();
  manifest.has_z = has_z;
  manifest.has_qv = has_qv;
  manifest.has_transcript_id = has_transcript_id;
  manifest.has_cell_type = !counts.cells.cell_types.empty();
  manifest.has_sample_id = !counts.cells.sample_ids.empty();
  manifest.has_fov_id = !counts.cells.fov_ids.empty();
  manifest.has_overlaps_nucleus = false;
  manifest.has_nucleus_distance = false;
  write_manifest(manifest);
  return manifest;
}

InputStoreManifest write_encoded_full_store(
    const std::string& source_type,
    const std::string& source_path,
    const std::string& source_fingerprint,
    const std::string& source_signature,
    const std::string& filter_signature,
    const EncodedMoleculeStore& encoded,
    const InputStoreBuildOptions& options,
    const std::string& molecule_file) {
  const auto paths = make_input_store_paths(options.store_dir);
  ensure_directory(paths.root_dir);
  write_genes(paths.genes_parquet, encoded.counts.genes, options.parquet_row_group_size);
  write_cells(paths.cells_parquet, encoded.counts, options.parquet_row_group_size);
  write_counts(paths.counts_parquet, encoded.counts, options.parquet_row_group_size);
  write_encoded_molecules(
      paths.molecules_parquet,
      paths.cell_offsets_parquet,
      encoded,
      options.parquet_row_group_size,
      options.num_threads);

  InputStoreManifest manifest;
  manifest.root_dir = paths.root_dir;
  manifest.source_type = source_type;
  manifest.store_mode = "full";
  manifest.source_path = source_path;
  manifest.source_fingerprint = source_fingerprint;
  manifest.source_signature = source_signature;
  manifest.filter_signature = filter_signature;
  manifest.has_molecules = true;
  manifest.has_molecule_rows = true;
  manifest.has_cell_gene_counts = true;
  manifest.has_cell_offsets = true;
  manifest.n_molecules = encoded.size();
  manifest.n_cells = encoded.counts.cells.cell_ids.size();
  manifest.n_genes = encoded.counts.genes.size();
  manifest.has_z = encoded.has_z;
  manifest.has_qv = encoded.has_qv;
  manifest.has_transcript_id = encoded.has_transcript_id;
  manifest.has_cell_type = !encoded.counts.cells.cell_types.empty();
  manifest.has_sample_id = !encoded.counts.cells.sample_ids.empty();
  manifest.has_fov_id = !encoded.counts.cells.fov_ids.empty();
  manifest.has_overlaps_nucleus = encoded.has_overlaps_nucleus;
  manifest.has_nucleus_distance = encoded.has_nucleus_distance;
  record_molecule_source(
      manifest, paths, molecule_file, encoded.has_source_rows ? &encoded.source_rows : nullptr);
  write_manifest(manifest);
  return manifest;
}

}  // namespace

InputStorePaths make_input_store_paths(const std::string& root_dir) {
  const auto root = std::filesystem::path(root_dir);
  return {
      root.string(),
      (root / "store.json").string(),
      (root / "genes.parquet").string(),
      (root / "cells.parquet").string(),
      (root / "cell_gene_counts.parquet").string(),
      (root / "molecules.parquet").string(),
      (root / "cell_offsets.parquet").string(),
      (root / "source_rows.parquet").string()};
}

InputStoreManifest read_input_store_manifest(const std::string& store_dir) {
  const auto paths = make_input_store_paths(store_dir);
  std::ifstream in(paths.manifest_json);
  if (!in) {
    throw std::runtime_error("Could not open input store manifest: " + paths.manifest_json);
  }
  nlohmann::json json;
  in >> json;
  return manifest_from_json(json, std::filesystem::path(store_dir));
}

std::string input_file_content_signature(const std::string& path) {
  std::error_code ec;
  const auto size = std::filesystem::file_size(std::filesystem::path(path), ec);
  if (ec) {
    throw std::runtime_error("Could not read the size of source file " + path + ": " + ec.message());
  }
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw std::runtime_error("Could not open source file " + path);
  }
  Fnv1a64 hash;
  if (size < kWholeFileHashLimit) {
    hash_file_range(in, 0, size, hash);
    return "full:" + hash.hex();
  }
  if (is_parquet_extension(file_extension_lower(path))) {
    // A Parquet file ends with the footer length (4 bytes, little endian)
    // and the magic bytes PAR1; the footer precedes them.
    char tail[8];
    in.seekg(static_cast<std::streamoff>(size - 8), std::ios::beg);
    in.read(tail, 8);
    if (in.gcount() == 8 && std::string(tail + 4, 4) == "PAR1") {
      std::uint32_t footer_length = 0;
      for (int i = 3; i >= 0; --i) {
        footer_length = (footer_length << 8) | static_cast<unsigned char>(tail[i]);
      }
      if (static_cast<std::uintmax_t>(footer_length) + 8 <= size) {
        hash.update(std::to_string(size) + "|");
        hash_file_range(in, size - 8 - footer_length, footer_length + 8, hash);
        return "parquet-footer:" + hash.hex();
      }
    }
  }
  hash.update(std::to_string(size) + "|");
  const auto edge = std::min<std::uintmax_t>(kEdgeHashBytes, size);
  hash_file_range(in, 0, edge, hash);
  hash_file_range(in, size - edge, edge, hash);
  return "head-tail:" + hash.hex();
}

InputStoreManifest build_xenium_input_store(
    const std::string& manifest_path_or_dir,
    const XeniumLoadOptions& input_options,
    const InputStoreBuildOptions& store_options) {
  const std::string manifest_path = normalize_path_for_store(resolve_xenium_manifest_path(manifest_path_or_dir));
  if (!file_exists(manifest_path)) {
    return reuse_store_without_source(
        "xenium", manifest_path, xenium_filter_signature(input_options), store_options, input_options.progress);
  }
  const auto manifest = read_xenium_manifest(manifest_path);
  const std::string dataset_dir = dirname_of(manifest_path);
  const XeniumLoadOptions load_options = with_xenium_panel_controls(input_options, dataset_dir);
  const std::string transcripts_parquet = join_path(dataset_dir, manifest.transcripts_parquet_path);
  const std::string transcripts_csv = join_path(dataset_dir, manifest.transcripts_csv_path);
  const bool use_parquet = load_options.prefer_parquet && file_exists(transcripts_parquet);
  const std::string filter_signature = xenium_filter_signature(load_options);
  if (!use_parquet && !file_exists(transcripts_csv)) {
    return reuse_store_without_source(
        "xenium", manifest_path, filter_signature, store_options, load_options.progress);
  }
  std::vector<std::string> source_files = {manifest_path, use_parquet ? transcripts_parquet : transcripts_csv};
  const std::string cells_parquet = (std::filesystem::path(dataset_dir) / "cells.parquet").string();
  const std::string cells_csv = (std::filesystem::path(dataset_dir) / "cells.csv.gz").string();
  if (load_options.read_cells) {
    if (file_exists(cells_parquet)) {
      source_files.push_back(cells_parquet);
    } else if (file_exists(cells_csv)) {
      source_files.push_back(cells_csv);
    }
  }
  const std::string source_fingerprint = combined_fingerprint(source_files);
  const auto signature_files = make_source_files(source_files, dataset_dir);

  const auto check = check_existing_store(
      store_options.store_dir,
      "xenium",
      manifest_path,
      signature_files,
      source_fingerprint,
      filter_signature,
      store_options.materialize_molecules);
  if (!store_options.force && check.usable) {
    const auto existing = reuse_checked_store(check, store_options, load_options.progress);
    if (load_options.progress) {
      load_options.progress("Reused compatible Xenium input store", 0.0);
    }
    return existing;
  }
  report_store_rebuild(check, store_options, load_options.progress);
  const std::string source_signature = combined_source_signature(signature_files);

  std::optional<CellCountMatrix> upgrade_counts_reference;
  if (store_options.materialize_molecules && !store_options.force && check.compatible &&
      check.manifest.has_cell_gene_counts && !check.manifest.has_molecule_rows) {
    upgrade_counts_reference = load_input_store_counts(store_options.store_dir);
  }

  if (!store_options.materialize_molecules && use_parquet) {
    auto counts = build_xenium_counts_from_parquet(transcripts_parquet, load_options);
    if (load_options.read_cells) {
      enrich_counts_from_cells_parquet(counts.counts, cells_parquet);
    }
    return write_counts_only_store(
        "xenium",
        manifest_path,
        source_fingerprint,
        source_signature,
        filter_signature,
        counts.counts,
        static_cast<std::size_t>(std::max<std::int64_t>(counts.kept_rows, 0)),
        counts.has_z,
        counts.has_qv,
        counts.has_transcript_id,
        store_options);
  }

  if (store_options.materialize_molecules && use_parquet) {
    auto encoded = build_xenium_encoded_store_from_parquet(
        transcripts_parquet, load_options, std::max(store_options.num_threads, 1));
    if (load_options.read_cells) {
      enrich_counts_from_cells_parquet(encoded.counts, cells_parquet);
    }
    if (upgrade_counts_reference.has_value()) {
      validate_counts_upgrade_compatibility(
          *upgrade_counts_reference,
          encoded.counts,
          "Xenium counts-to-full store upgrade");
    }
    return write_encoded_full_store(
        "xenium",
        manifest_path,
        source_fingerprint,
        source_signature,
        filter_signature,
        encoded,
        store_options,
        transcripts_parquet);
  }

  auto bundle = load_xenium_bundle(manifest_path, load_options);
  if (!bundle.cells.cell_ids.empty()) {
    annotate_transcripts_from_cell_table(bundle.transcripts, bundle.cells);
  }
  const CellTable cells = bundle.cells.cell_ids.empty() ? infer_cell_table(bundle.transcripts) : bundle.cells;
  if (upgrade_counts_reference.has_value()) {
    const auto candidate_counts = build_counts_from_table(
        bundle.transcripts,
        cells,
        bundle.transcript_crop_ids.empty() ? nullptr : &bundle.transcript_crop_ids);
    validate_counts_upgrade_compatibility(
        *upgrade_counts_reference,
        candidate_counts,
        "Xenium counts-to-full store upgrade");
  }
  // The rows of a delimited transcript file that became molecules, in the
  // order of the transcript table.
  std::vector<bool> source_rows;
  if (bundle.has_transcript_source_rows) {
    source_rows.assign(static_cast<std::size_t>(bundle.n_transcript_source_rows), false);
    for (const auto row : bundle.transcript_source_rows) {
      source_rows[static_cast<std::size_t>(row)] = true;
    }
  }
  return write_store_from_table(
      "xenium",
      manifest_path,
      source_fingerprint,
      source_signature,
      filter_signature,
      bundle.transcripts,
      cells,
      bundle.transcript_crop_ids.empty() ? nullptr : &bundle.transcript_crop_ids,
      store_options,
      bundle.used_parquet ? transcripts_parquet : transcripts_csv,
      bundle.has_transcript_source_rows ? &source_rows : nullptr);
}

InputStoreManifest build_tabular_input_store(
    const TabularSourceSpec& source,
    const TabularLoadOptions& load_options,
    const InputStoreBuildOptions& store_options) {
  const std::string source_path = normalize_path_for_store(source.molecules_path);
  const std::string source_fingerprint = combined_fingerprint({
      source.molecules_path,
      source.segmentation_mask_path,
      source.cell_metadata_path});
  const std::string filter_signature = tabular_filter_signature(source, load_options);
  const ProgressCallback no_progress;
  if (!file_exists(source.molecules_path)) {
    return reuse_store_without_source("tabular", source_path, filter_signature, store_options, no_progress);
  }
  const auto signature_files = make_source_files(
      {source.molecules_path, source.segmentation_mask_path, source.cell_metadata_path},
      dirname_of(source_path));
  const auto check = check_existing_store(
      store_options.store_dir,
      "tabular",
      source_path,
      signature_files,
      source_fingerprint,
      filter_signature,
      store_options.materialize_molecules);
  if (!store_options.force && check.usable) {
    return reuse_checked_store(check, store_options, no_progress);
  }
  report_store_rebuild(check, store_options, no_progress);
  const std::string source_signature = combined_source_signature(signature_files);

  std::optional<CellCountMatrix> upgrade_counts_reference;
  if (store_options.materialize_molecules && !store_options.force && check.compatible &&
      check.manifest.has_cell_gene_counts && !check.manifest.has_molecule_rows) {
    upgrade_counts_reference = load_input_store_counts(store_options.store_dir);
  }

  if (can_stream_tabular_input(source)) {
    if (!store_options.materialize_molecules) {
      auto counts = build_tabular_counts_from_stream(source, load_options);
      return write_counts_only_store(
          "tabular",
          source_path,
          source_fingerprint,
          source_signature,
          filter_signature,
          counts.counts,
          static_cast<std::size_t>(std::max<std::int64_t>(counts.kept_rows, 0)),
          counts.has_z,
          counts.has_qv,
          counts.has_transcript_id,
          store_options);
    }

    auto encoded = build_tabular_encoded_store_from_stream(source, load_options);
    if (upgrade_counts_reference.has_value()) {
      validate_counts_upgrade_compatibility(
          *upgrade_counts_reference,
          encoded.counts,
          "Tabular counts-to-full store upgrade");
    }
    return write_encoded_full_store(
        "tabular",
        source_path,
        source_fingerprint,
        source_signature,
        filter_signature,
        encoded,
        store_options,
        source.molecules_path);
  }

  auto bundle = load_tabular_bundle(source, load_options);
  const CellTable cells = infer_cell_table(bundle.transcripts);
  if (upgrade_counts_reference.has_value()) {
    const auto candidate_counts = build_counts_from_table(
        bundle.transcripts,
        cells,
        bundle.transcript_crop_ids.empty() ? nullptr : &bundle.transcript_crop_ids);
    validate_counts_upgrade_compatibility(
        *upgrade_counts_reference,
        candidate_counts,
        "Tabular counts-to-full store upgrade");
  }
  return write_store_from_table(
      "tabular",
      source_path,
      source_fingerprint,
      source_signature,
      filter_signature,
      bundle.transcripts,
      cells,
      bundle.transcript_crop_ids.empty() ? nullptr : &bundle.transcript_crop_ids,
      store_options,
      source.molecules_path);
}

std::vector<std::string> load_input_store_gene_names(const InputStorePaths& paths) {
  const auto genes = read_parquet_table(paths.genes_parquet);
  return read_string_column(genes, "gene");
}

CellTable load_input_store_cell_table(
    const InputStorePaths& paths,
    std::vector<int>* transcript_counts,
    std::vector<std::string>* crop_ids) {
  const auto cells = read_parquet_table(paths.cells_parquet);
  CellTable out;
  out.cell_ids = read_string_column(cells, "cell_id");
  if (transcript_counts != nullptr) {
    *transcript_counts = read_int32_column(cells, "transcript_count");
  }
  out.centroid_x = read_double_column(cells, "centroid_x");
  out.centroid_y = read_double_column(cells, "centroid_y");
  out.centroid_z = read_double_column(cells, "centroid_z");
  if (crop_ids != nullptr) {
    *crop_ids = read_string_column(cells, "crop_id");
  }
  if (has_column(cells, "cell_type")) out.cell_types = read_string_column(cells, "cell_type");
  if (has_column(cells, "sample_id")) out.sample_ids = read_string_column(cells, "sample_id");
  if (has_column(cells, "fov_id")) out.fov_ids = read_string_column(cells, "fov_id");
  return out;
}

CellTable load_input_store_cells(const std::string& store_dir) {
  return load_input_store_cell_table(make_input_store_paths(store_dir), nullptr, nullptr);
}

std::vector<InputStoreCellOffset> load_input_store_cell_offsets(const std::string& store_dir) {
  const auto paths = make_input_store_paths(store_dir);
  const auto offsets = read_parquet_table(paths.cell_offsets_parquet);
  const auto cell_idx = read_int32_column(offsets, "cell_idx");
  const auto start = read_int64_column(offsets, "start");
  const auto end = read_int64_column(offsets, "end");
  if (cell_idx.size() != start.size() || cell_idx.size() != end.size()) {
    throw std::runtime_error("cell_offsets.parquet columns must have equal length");
  }
  std::vector<InputStoreCellOffset> out(cell_idx.size());
  for (std::size_t i = 0; i < cell_idx.size(); ++i) {
    out[i] = InputStoreCellOffset{cell_idx[i], start[i], end[i]};
  }
  return out;
}

struct InputStoreMoleculeReader::Impl {
  std::string path;
  std::shared_ptr<parquet::FileMetaData> metadata;
  // First row of every row group, and the number of rows as the last entry.
  std::shared_ptr<const std::vector<std::int64_t>> starts;
  std::unique_ptr<parquet::arrow::FileReader> reader;
  int obs_col = -1;
  int cell_col = -1;
  int gene_col = -1;
  int x_col = -1;
  int y_col = -1;
  int z_col = -1;
  int qv_col = -1;
  int overlaps_col = -1;
  int nucleus_distance_col = -1;
  int crop_col = -1;

  void open(bool use_threads) {
    auto input = arrow_unwrap(
        arrow::io::ReadableFile::Open(path),
        "Open input-store molecules parquet");
    parquet::arrow::FileReaderBuilder builder;
    arrow_check(
        builder.Open(input, parquet::default_reader_properties(), metadata),
        "Open input-store molecules parquet reader");
    reader = arrow_unwrap(builder.Build(), "Build input-store molecules parquet reader");
    reader->set_use_threads(use_threads);
    reader->set_batch_size(65536);
    if (!metadata) {
      metadata = reader->parquet_reader()->metadata();
      auto first = std::make_shared<std::vector<std::int64_t>>();
      first->reserve(static_cast<std::size_t>(metadata->num_row_groups()) + 1);
      std::int64_t cursor = 0;
      for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
        first->push_back(cursor);
        cursor += metadata->RowGroup(rg)->num_rows();
      }
      first->push_back(cursor);
      starts = std::move(first);
    }
    std::shared_ptr<arrow::Schema> schema;
    arrow_check(reader->GetSchema(&schema), "Read input-store molecules schema");
    obs_col = schema->GetFieldIndex("obs_id");
    cell_col = schema->GetFieldIndex("cell_idx");
    gene_col = schema->GetFieldIndex("gene_idx");
    x_col = schema->GetFieldIndex("x");
    y_col = schema->GetFieldIndex("y");
    z_col = schema->GetFieldIndex("z");
    if (obs_col < 0 || cell_col < 0 || gene_col < 0 || x_col < 0 || y_col < 0 || z_col < 0) {
      throw std::runtime_error("input-store molecules parquet is missing required columns");
    }
    qv_col = schema->GetFieldIndex("qv");
    overlaps_col = schema->GetFieldIndex("overlaps_nucleus");
    nucleus_distance_col = schema->GetFieldIndex("nucleus_distance");
    crop_col = schema->GetFieldIndex("crop_id");
  }

  InputStoreMoleculeBlock read(std::int64_t start, std::int64_t end, bool positions_only) {
    if (start < 0 || end < start) {
      throw std::runtime_error("invalid input-store molecule row range");
    }
    InputStoreMoleculeBlock out;
    if (end == start) {
      return out;
    }
    const bool with_qv = !positions_only && qv_col >= 0;
    const bool with_overlaps = !positions_only && overlaps_col >= 0;
    const bool with_distance = !positions_only && nucleus_distance_col >= 0;
    const bool with_crop = !positions_only && crop_col >= 0;
    std::vector<int> projected;
    if (!positions_only) projected.push_back(obs_col);
    projected.insert(projected.end(), {cell_col, gene_col, x_col, y_col, z_col});
    if (with_qv) projected.push_back(qv_col);
    if (with_overlaps) projected.push_back(overlaps_col);
    if (with_distance) projected.push_back(nucleus_distance_col);
    if (with_crop) projected.push_back(crop_col);

    const std::size_t rows = static_cast<std::size_t>(end - start);
    if (!positions_only) {
      out.row_index.reserve(rows);
      out.obs_id.reserve(rows);
    }
    out.cell_idx.reserve(rows);
    out.gene_idx.reserve(rows);
    out.x.reserve(rows);
    out.y.reserve(rows);
    out.z.reserve(rows);
    if (with_qv) out.qv.reserve(rows);
    if (with_overlaps) out.overlaps_nucleus.reserve(rows);
    if (with_distance) out.nucleus_distance.reserve(rows);
    if (with_crop) out.crop_id.reserve(rows);

    // The row groups that hold rows of the range: from the last one that
    // starts at or before `start` to the last one that starts before `end`.
    const std::vector<std::int64_t>& first = *starts;
    const int n_groups = static_cast<int>(first.size()) - 1;
    int rg = static_cast<int>(std::upper_bound(first.begin(), first.end() - 1, start) - first.begin()) - 1;
    for (rg = std::max(rg, 0); rg < n_groups && first[static_cast<std::size_t>(rg)] < end; ++rg) {
      if (first[static_cast<std::size_t>(rg) + 1] <= start) continue;   // a row group without rows
      auto batch_reader = arrow_unwrap(
          reader->GetRecordBatchReader(std::vector<int>{rg}, projected),
          "Create input-store molecule batch reader");
      std::shared_ptr<arrow::RecordBatch> batch;
      std::int64_t batch_start = first[static_cast<std::size_t>(rg)];
      while (true) {
        arrow_check(batch_reader->ReadNext(&batch), "Read input-store molecule batch");
        if (!batch) break;

        int col = 0;
        std::optional<NumericArrayView> obs_view;
        if (!positions_only) obs_view.emplace(batch->column(col++));
        NumericArrayView cell_view(batch->column(col++));
        NumericArrayView gene_view(batch->column(col++));
        NumericArrayView x_view(batch->column(col++));
        NumericArrayView y_view(batch->column(col++));
        NumericArrayView z_view(batch->column(col++));
        std::optional<NumericArrayView> qv_view;
        if (with_qv) qv_view.emplace(batch->column(col++));
        std::optional<NumericArrayView> overlaps_view;
        if (with_overlaps) overlaps_view.emplace(batch->column(col++));
        std::optional<NumericArrayView> nucleus_distance_view;
        if (with_distance) nucleus_distance_view.emplace(batch->column(col++));
        std::optional<StringArrayView> crop_view;
        if (with_crop) crop_view.emplace(batch->column(col++));

        const std::int64_t from = std::max<std::int64_t>(0, start - batch_start);
        const std::int64_t to = std::min<std::int64_t>(batch->num_rows(), end - batch_start);
        for (std::int64_t row = from; row < to; ++row) {
          if (!positions_only) {
            out.row_index.push_back(batch_start + row);
            out.obs_id.push_back(static_cast<std::int64_t>(obs_view->value(row)));
          }
          out.cell_idx.push_back(static_cast<int>(cell_view.value(row)));
          out.gene_idx.push_back(static_cast<int>(gene_view.value(row)));
          out.x.push_back(x_view.value(row));
          out.y.push_back(y_view.value(row));
          out.z.push_back(z_view.value(row));
          if (qv_view.has_value()) out.qv.push_back(qv_view->value(row));
          if (overlaps_view.has_value()) out.overlaps_nucleus.push_back(static_cast<int>(overlaps_view->value(row)));
          if (nucleus_distance_view.has_value()) out.nucleus_distance.push_back(nucleus_distance_view->value(row));
          if (crop_view.has_value()) out.crop_id.push_back(crop_view->value(row));
        }
        batch_start += batch->num_rows();
      }
    }
    return out;
  }
};

InputStoreMoleculeReader::InputStoreMoleculeReader(const std::string& store_dir, bool use_threads)
    : impl_(std::make_unique<Impl>()) {
  impl_->path = make_input_store_paths(store_dir).molecules_parquet;
  impl_->open(use_threads);
}

InputStoreMoleculeReader::InputStoreMoleculeReader(const InputStoreMoleculeReader& other, bool use_threads)
    : impl_(std::make_unique<Impl>()) {
  impl_->path = other.impl_->path;
  impl_->metadata = other.impl_->metadata;
  impl_->starts = other.impl_->starts;
  impl_->open(use_threads);
}

InputStoreMoleculeReader::InputStoreMoleculeReader(InputStoreMoleculeReader&&) noexcept = default;

InputStoreMoleculeReader::~InputStoreMoleculeReader() = default;

std::int64_t InputStoreMoleculeReader::n_rows() const { return impl_->starts->back(); }

InputStoreMoleculeBlock InputStoreMoleculeReader::read(std::int64_t start, std::int64_t end) {
  return impl_->read(start, end, false);
}

InputStoreMoleculeBlock InputStoreMoleculeReader::read_positions(std::int64_t start, std::int64_t end) {
  return impl_->read(start, end, true);
}

InputStoreMoleculeBlock load_input_store_molecule_range(
    const std::string& store_dir,
    std::int64_t start,
    std::int64_t end) {
  if (start < 0 || end < start) {
    throw std::runtime_error("invalid input-store molecule row range");
  }
  if (end == start) {
    return {};
  }
  return InputStoreMoleculeReader(store_dir).read(start, end);
}

// The store's cell-gene counts as a matrix with one row per cell. The file
// is read row group by row group, twice: once for the number of entries of
// each cell, once to place them, so that only the matrix itself is held.
// The row groups are read on num_threads threads. The first pass also tells
// whether the rows of the file are in the order of the cells, as a store
// writes them: each row then goes to the position it has in the file, and
// the second pass places the row groups independently of each other. A file
// in another order is placed by one thread, cell by cell in file order.
CellCountMatrix load_input_store_counts(const std::string& store_dir, int num_threads) {
  const auto paths = make_input_store_paths(store_dir);
  CellCountMatrix out;
  out.genes = load_input_store_gene_names(paths);
  out.cells = load_input_store_cell_table(paths, &out.transcript_counts, &out.crop_ids);

  std::shared_ptr<parquet::FileMetaData> metadata;
  int cell_col = -1;
  int gene_col = -1;
  int count_col = -1;
  {
    auto input = arrow_unwrap(arrow::io::ReadableFile::Open(paths.counts_parquet), "Open input-store counts parquet");
    parquet::arrow::FileReaderBuilder builder;
    arrow_check(builder.Open(input), "Open input-store counts parquet reader");
    auto reader = arrow_unwrap(builder.Build(), "Build input-store counts parquet reader");
    std::shared_ptr<arrow::Schema> schema;
    arrow_check(reader->GetSchema(&schema), "Read input-store counts schema");
    cell_col = schema->GetFieldIndex("cell_idx");
    gene_col = schema->GetFieldIndex("gene_idx");
    count_col = schema->GetFieldIndex("count");
    metadata = reader->parquet_reader()->metadata();
  }
  if (cell_col < 0 || gene_col < 0 || count_col < 0) {
    throw std::runtime_error("input-store counts parquet is missing required columns");
  }
  const int n_row_groups = metadata->num_row_groups();
  std::vector<std::int64_t> group_start(static_cast<std::size_t>(n_row_groups) + 1, 0);
  for (int rg = 0; rg < n_row_groups; ++rg) {
    group_start[static_cast<std::size_t>(rg) + 1] =
        group_start[static_cast<std::size_t>(rg)] + metadata->RowGroup(rg)->num_rows();
  }
  const std::size_t n_cells = out.cells.cell_ids.size();
  const int threads = threads_within_open_file_limit(
      std::max(1, std::min(num_threads, std::max(n_row_groups, 1))), 1,
      "Reading the store's cell-gene counts (one reader per thread)");
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
  auto reader_of = [&](int worker) -> parquet::arrow::FileReader& {
    auto& reader = readers[static_cast<std::size_t>(worker)];
    if (!reader) {
      auto input = arrow_unwrap(arrow::io::ReadableFile::Open(paths.counts_parquet), "Open input-store counts parquet");
      parquet::arrow::FileReaderBuilder builder;
      arrow_check(
          builder.Open(input, parquet::default_reader_properties(), metadata),
          "Open input-store counts parquet reader");
      reader = arrow_unwrap(builder.Build(), "Build input-store counts parquet reader");
      reader->set_use_threads(threads == 1);
    }
    return *reader;
  };

  // First pass: the entries of each cell, as runs of rows of one cell.
  struct CellRuns {
    std::vector<int> cell;
    std::vector<std::int64_t> rows;
    bool ascending = true;   // the cells of the row group do not decrease
  };
  out.indptr.assign(n_cells + 1, 0);
  bool in_cell_order = true;
  int last_cell = -1;
  ordered_parallel<CellRuns>(
      n_row_groups, threads,
      [&](int worker, int rg) {
        std::shared_ptr<arrow::Table> table;
        arrow_check(reader_of(worker).ReadRowGroup(rg, {cell_col}, &table), "Read input-store counts row group");
        CellRuns runs;
        for (const int cell : read_int32_column(table, "cell_idx")) {
          if (cell < 0 || static_cast<std::size_t>(cell) >= n_cells) {
            throw std::runtime_error("cell_idx out of range in the input store's cell-gene counts");
          }
          if (!runs.cell.empty() && runs.cell.back() == cell) {
            runs.rows.back() += 1;
          } else {
            if (!runs.cell.empty() && cell < runs.cell.back()) runs.ascending = false;
            runs.cell.push_back(cell);
            runs.rows.push_back(1);
          }
        }
        return runs;
      },
      [&](int, CellRuns& runs) {
        if (!runs.ascending || (!runs.cell.empty() && runs.cell.front() < last_cell)) in_cell_order = false;
        if (!runs.cell.empty()) last_cell = runs.cell.back();
        for (std::size_t r = 0; r < runs.cell.size(); ++r) {
          out.indptr[static_cast<std::size_t>(runs.cell[r]) + 1] += runs.rows[r];
        }
      });
  for (std::size_t i = 1; i < out.indptr.size(); ++i) {
    out.indptr[i] += out.indptr[i - 1];
  }
  const std::size_t n_entries = static_cast<std::size_t>(out.indptr.back());
  out.indices.assign(n_entries, 0);
  out.values.assign(n_entries, 0.0);
  if (in_cell_order) {
    // Rows in the order of the cells: the entry of row r is entry r.
    parallelize_on_demand(threads, n_row_groups, 1, [&](int worker, int first, int length) {
      for (int rg = first; rg < first + length; ++rg) {
        std::shared_ptr<arrow::Table> table;
        arrow_check(
            reader_of(worker).ReadRowGroup(rg, {gene_col, count_col}, &table),
            "Read input-store counts row group");
        const auto count_gene = read_int32_column(table, "gene_idx");
        const auto count_value = read_int32_column(table, "count");
        const std::size_t start = static_cast<std::size_t>(group_start[static_cast<std::size_t>(rg)]);
        for (std::size_t i = 0; i < count_gene.size(); ++i) {
          out.indices[start + i] = count_gene[i];
          out.values[start + i] = static_cast<double>(count_value[i]);
        }
      }
    });
    return out;
  }
  std::vector<std::int64_t> write_pos = out.indptr;
  for (int rg = 0; rg < n_row_groups; ++rg) {
    std::shared_ptr<arrow::Table> table;
    arrow_check(
        reader_of(0).ReadRowGroup(rg, {cell_col, gene_col, count_col}, &table),
        "Read input-store counts row group");
    const auto count_cell = read_int32_column(table, "cell_idx");
    const auto count_gene = read_int32_column(table, "gene_idx");
    const auto count_value = read_int32_column(table, "count");
    for (std::size_t i = 0; i < count_cell.size(); ++i) {
      const std::int64_t pos = write_pos[static_cast<std::size_t>(count_cell[i])]++;
      out.indices[static_cast<std::size_t>(pos)] = count_gene[i];
      out.values[static_cast<std::size_t>(pos)] = static_cast<double>(count_value[i]);
    }
  }
  return out;
}

CellGeneCounts collect_store_cell_gene_counts(const std::string& store_dir) {
  const auto paths = make_input_store_paths(store_dir);
  CellGeneCounts out;
  out.genes = load_input_store_gene_names(paths);
  {
    const CellTable cells = load_input_store_cell_table(paths, nullptr, nullptr);
    out.cell_ids = cells.cell_ids;
    out.cell_x = cells.centroid_x;
    out.cell_y = cells.centroid_y;
  }
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(paths.counts_parquet), "Open input-store counts parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open input-store counts parquet reader");
  auto reader = arrow_unwrap(builder.Build(), "Build input-store counts parquet reader");
  reader->set_use_threads(true);
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Read input-store counts schema");
  const int cell_col = schema->GetFieldIndex("cell_idx");
  const int gene_col = schema->GetFieldIndex("gene_idx");
  const int count_col = schema->GetFieldIndex("count");
  if (cell_col < 0 || gene_col < 0 || count_col < 0) {
    throw std::runtime_error("input-store counts parquet is missing required columns");
  }
  const int n_row_groups = reader->num_row_groups();
  const std::size_t n_cells = out.cell_ids.size();
  const std::size_t n_genes = out.genes.size();

  // First pass: the entries of each cell; second pass: every entry at its
  // cell's next free position, as load_input_store_counts places them.
  std::vector<std::int64_t> indptr(n_cells + 1, 0);
  for (int rg = 0; rg < n_row_groups; ++rg) {
    std::shared_ptr<arrow::Table> table;
    arrow_check(reader->ReadRowGroup(rg, {cell_col}, &table), "Read input-store counts row group");
    for (const int cell : read_int32_column(table, "cell_idx")) {
      if (cell < 0 || static_cast<std::size_t>(cell) >= n_cells) {
        throw std::runtime_error("cell_idx out of range in the input store's cell-gene counts");
      }
      indptr[static_cast<std::size_t>(cell) + 1] += 1;
    }
  }
  for (std::size_t i = 1; i < indptr.size(); ++i) indptr[i] += indptr[i - 1];
  out.begin.assign(indptr.begin(), indptr.end() - 1);
  out.end.assign(indptr.begin() + 1, indptr.end());
  const std::size_t n_entries = static_cast<std::size_t>(indptr.back());
  out.gene.assign(n_entries, 0);
  out.count.assign(n_entries, 0U);
  std::vector<std::int64_t>& write_pos = indptr;
  for (int rg = 0; rg < n_row_groups; ++rg) {
    std::shared_ptr<arrow::Table> table;
    arrow_check(
        reader->ReadRowGroup(rg, {cell_col, gene_col, count_col}, &table),
        "Read input-store counts row group");
    const auto count_cell = read_int32_column(table, "cell_idx");
    const auto count_gene = read_int32_column(table, "gene_idx");
    const auto count_value = read_int32_column(table, "count");
    for (std::size_t i = 0; i < count_cell.size(); ++i) {
      if (count_gene[i] < 0 || static_cast<std::size_t>(count_gene[i]) >= n_genes) {
        throw std::runtime_error("gene_idx out of range in the input store's cell-gene counts");
      }
      // A count of zero is kept as an entry of zero, as the accessor
      // loads it. A count below zero has no place among numbers of
      // molecules.
      if (count_value[i] < 0) {
        throw std::runtime_error("count below zero in the input store's cell-gene counts");
      }
      const std::int64_t pos = write_pos[static_cast<std::size_t>(count_cell[i])]++;
      out.gene[static_cast<std::size_t>(pos)] = count_gene[i];
      out.count[static_cast<std::size_t>(pos)] = static_cast<std::uint32_t>(count_value[i]);
    }
  }
  return out;
}

InputStoreData load_input_store_numeric_data(const std::string& store_dir) {
  InputStoreData out;
  out.manifest = read_input_store_manifest(store_dir);
  const auto paths = make_input_store_paths(store_dir);
  if (!out.manifest.has_molecules) {
    throw std::runtime_error("input store does not contain materialized molecules");
  }
  require_molecule_table_capacity(
      static_cast<std::int64_t>(out.manifest.n_molecules),
      "Loading every molecule of the input store into one table (the fit reads the store in blocks of cells instead)");

  const auto gene_names = load_input_store_gene_names(paths);
  out.cells = load_input_store_cell_table(paths, nullptr, nullptr);
  const auto molecules = read_parquet_table(paths.molecules_parquet);
  const auto cell_idx = read_int32_column(molecules, "cell_idx");
  const auto gene_idx = read_int32_column(molecules, "gene_idx");

  out.transcripts.x = read_double_column(molecules, "x");
  out.transcripts.y = read_double_column(molecules, "y");
  out.transcripts.z = read_double_column(molecules, "z");
  if (has_column(molecules, "qv")) out.transcripts.qv = read_double_column(molecules, "qv");
  if (has_column(molecules, "overlaps_nucleus")) {
    out.transcripts.overlaps_nucleus = read_int32_column(molecules, "overlaps_nucleus");
  }
  if (has_column(molecules, "nucleus_distance")) {
    out.transcripts.nucleus_distance = read_double_column(molecules, "nucleus_distance");
  }
  if (has_column(molecules, "transcript_id")) {
    out.transcripts.transcript_ids = read_string_column(molecules, "transcript_id");
  }
  if (has_column(molecules, "crop_id")) out.transcript_crop_ids = read_string_column(molecules, "crop_id");

  out.transcripts.genes = gene_names;
  out.transcripts.cells = out.cells.cell_ids;
  out.transcripts.gene_index = gene_idx;
  out.transcripts.cell_index = cell_idx;
  return out;
}

InputStoreData load_input_store_data(const std::string& store_dir) {
  InputStoreData out;
  out.manifest = read_input_store_manifest(store_dir);
  const auto paths = make_input_store_paths(store_dir);
  if (!out.manifest.has_molecules) {
    throw std::runtime_error("input store does not contain materialized molecules");
  }
  require_molecule_table_capacity(
      static_cast<std::int64_t>(out.manifest.n_molecules),
      "Loading every molecule of the input store into one table (the fit reads the store in blocks of cells instead)");
  const auto gene_names = load_input_store_gene_names(paths);
  out.cells = load_input_store_cell_table(paths, nullptr, nullptr);
  const auto molecules = read_parquet_table(paths.molecules_parquet);
  const auto obs_id = read_int64_column(molecules, "obs_id");
  const auto cell_idx = read_int32_column(molecules, "cell_idx");
  const auto gene_idx = read_int32_column(molecules, "gene_idx");
  out.transcripts.x = read_double_column(molecules, "x");
  out.transcripts.y = read_double_column(molecules, "y");
  out.transcripts.z = read_double_column(molecules, "z");
  if (has_column(molecules, "qv")) out.transcripts.qv = read_double_column(molecules, "qv");
  if (has_column(molecules, "overlaps_nucleus")) out.transcripts.overlaps_nucleus = read_int32_column(molecules, "overlaps_nucleus");
  if (has_column(molecules, "nucleus_distance")) out.transcripts.nucleus_distance = read_double_column(molecules, "nucleus_distance");
  if (has_column(molecules, "transcript_id")) out.transcripts.transcript_ids = read_string_column(molecules, "transcript_id");
  if (has_column(molecules, "crop_id")) out.transcript_crop_ids = read_string_column(molecules, "crop_id");

  out.transcripts.genes = gene_names;
  out.transcripts.cells = out.cells.cell_ids;
  out.transcripts.gene_index = gene_idx;
  out.transcripts.cell_index = cell_idx;
  out.transcripts.gene_key.reserve(gene_idx.size());
  out.transcripts.orig_cell_id.reserve(cell_idx.size());
  for (std::size_t i = 0; i < gene_idx.size(); ++i) {
    out.transcripts.gene_key.push_back(gene_names[static_cast<std::size_t>(gene_idx[i])]);
    out.transcripts.orig_cell_id.push_back(out.cells.cell_ids[static_cast<std::size_t>(cell_idx[i])]);
  }
  if (!out.cells.cell_types.empty()) {
    out.transcripts.cell_types.reserve(cell_idx.size());
    for (const int cell : cell_idx) out.transcripts.cell_types.push_back(out.cells.cell_types[static_cast<std::size_t>(cell)]);
  }
  if (!out.cells.sample_ids.empty()) {
    out.transcripts.sample_ids.reserve(cell_idx.size());
    for (const int cell : cell_idx) out.transcripts.sample_ids.push_back(out.cells.sample_ids[static_cast<std::size_t>(cell)]);
  }
  if (!out.cells.fov_ids.empty()) {
    out.transcripts.fov_ids.reserve(cell_idx.size());
    for (const int cell : cell_idx) out.transcripts.fov_ids.push_back(out.cells.fov_ids[static_cast<std::size_t>(cell)]);
  }
  (void) obs_id;
  return out;
}

CellControlCounts load_xenium_cell_controls(
    const std::string& manifest_path_or_dir,
    const XeniumLoadOptions& input_options) {
  const std::string manifest_path = resolve_xenium_manifest_path(manifest_path_or_dir);
  const auto manifest = read_xenium_manifest(manifest_path);
  const std::string dataset_dir = dirname_of(manifest_path);
  const XeniumLoadOptions options = with_xenium_panel_controls(input_options, dataset_dir);
  const std::string path = join_path(dataset_dir, manifest.transcripts_parquet_path);
  if (!file_exists(path)) {
    throw std::runtime_error("Control counts need the bundle's transcripts parquet: " + path);
  }
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open Xenium transcript parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open Xenium transcript parquet reader");
  auto reader = arrow_unwrap(builder.Build(), "Build Xenium transcript parquet reader");
  reader->set_use_threads(true);
  reader->set_batch_size(65536);
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Read Xenium transcript parquet schema");
  const auto gene_col = find_first_field(schema, {"feature_name", "gene", "gene_name", "gene_id"}, "gene");
  const auto cell_col = find_first_field(schema, {"cell_id", "cell"}, "cell id");
  const auto x_col = find_first_field(schema, {"x_location", "x"}, "x");
  const auto y_col = find_first_field(schema, {"y_location", "y"}, "y");
  const auto z_col = find_optional_field(schema, {"z_location", "z"});
  const auto qv_col = find_optional_field(schema, {"qv"});
  const auto category_col = find_optional_field(schema, {"codeword_category"});
  // is_gene is read only for bundles without a codeword category
  const auto is_gene_col = category_col.has_value() ? std::nullopt : find_optional_field(schema, {"is_gene"});
  const UnionBounds bounds = union_bounds(options.crops);

  std::vector<int> projected = {static_cast<int>(x_col), static_cast<int>(y_col)};
  if (z_col.has_value()) projected.push_back(static_cast<int>(*z_col));
  if (qv_col.has_value()) projected.push_back(static_cast<int>(*qv_col));
  projected.push_back(static_cast<int>(gene_col));
  projected.push_back(static_cast<int>(cell_col));
  if (category_col.has_value()) projected.push_back(static_cast<int>(*category_col));
  if (is_gene_col.has_value()) projected.push_back(static_cast<int>(*is_gene_col));
  const auto row_groups = select_row_groups_for_numeric_filters(
      path, x_col, y_col, z_col, qv_col, bounds, options.min_qv);

  const auto cell_filter = make_string_filter_set(options.cell_filter);
  std::unordered_map<std::string, std::size_t> cell_index;
  std::unordered_map<std::string, std::size_t> class_index;
  std::unordered_map<std::string, std::size_t> feature_index;
  CellControlCounts out;
  if (!row_groups.empty()) {
    auto batch_reader = arrow_unwrap(
        reader->GetRecordBatchReader(row_groups, projected), "Create Xenium transcript batch reader");
    std::shared_ptr<arrow::RecordBatch> batch;
    while (true) {
      arrow_check(batch_reader->ReadNext(&batch), "Read Xenium transcript batch");
      if (!batch) break;
      int col = 0;
      NumericArrayView x_view(batch->column(col++));
      NumericArrayView y_view(batch->column(col++));
      std::optional<NumericArrayView> z_view;
      if (z_col.has_value()) z_view.emplace(batch->column(col++));
      std::optional<NumericArrayView> qv_view;
      if (qv_col.has_value()) qv_view.emplace(batch->column(col++));
      StringArrayView gene_view(batch->column(col++));
      StringArrayView cell_view(batch->column(col++));
      std::optional<StringArrayView> category_view;
      if (category_col.has_value()) category_view.emplace(batch->column(col++));
      std::optional<StringArrayView> is_gene_view;
      if (is_gene_col.has_value()) is_gene_view.emplace(batch->column(col++));
      for (int64_t row = 0; row < batch->num_rows(); ++row) {
        const std::string feature = gene_view.value(row);
        const std::string cls = xenium_feature_class(
            options,
            feature,
            category_view.has_value() ? category_view->value(row) : std::string(),
            is_gene_view.has_value() ? is_gene_view->value(row) : std::string());
        if (cls.empty()) continue;
        const double x = x_view.value(row);
        const double y = y_view.value(row);
        const double z = z_view.has_value() ? z_view->value(row) : 0.0;
        if (!passes_union_bounds(x, y, z, bounds)) continue;
        const double qv = qv_view.has_value() ? qv_view->value(row) : 0.0;
        if (options.min_qv >= 0.0 && qv_view.has_value() && (!std::isfinite(qv) || qv < options.min_qv)) continue;
        if (!options.crops.empty() && assign_crop_id(x, y, z, options.crops).empty()) continue;
        const std::string cell_id = cell_view.value(row);
        if (is_unassigned_cell_id(cell_id) || !passes_string_filter(cell_id, cell_filter)) continue;
        auto [cit, new_cell] = cell_index.emplace(cell_id, out.cell_ids.size());
        if (new_cell) {
          out.cell_ids.push_back(cell_id);
          for (auto& v : out.counts) v.push_back(0);
        }
        auto [kit, new_class] = class_index.emplace(cls, out.classes.size());
        if (new_class) {
          out.classes.push_back(cls);
          out.counts.emplace_back(out.cell_ids.size(), 0);
        }
        ++out.counts[kit->second][cit->second];
        auto [fit, new_feature] = feature_index.emplace(feature, out.features.size());
        if (new_feature) {
          out.features.push_back(feature);
          out.feature_classes.push_back(cls);
          out.feature_molecules.push_back(0);
        }
        ++out.feature_molecules[fit->second];
      }
    }
  }
  // the cells' areas, for every cell of cells.parquet (cells without a
  // control molecule get zero counts)
  out.cell_area.assign(out.cell_ids.size(), std::numeric_limits<double>::quiet_NaN());
  out.nucleus_area = out.cell_area;
  const std::string cells_parquet = (std::filesystem::path(dataset_dir) / "cells.parquet").string();
  if (file_exists(cells_parquet)) {
    const auto table = read_parquet_table(cells_parquet);
    const auto cells_schema = table->schema();
    const auto id_idx = find_first_field(cells_schema, {"cell_id", "cell"}, "cell id");
    const auto ids = read_string_column(table, cells_schema->field(static_cast<int>(id_idx))->name());
    const auto area_of = [&](const char* name) {
      return cells_schema->GetFieldIndex(name) >= 0 ? read_double_column(table, name)
                                                    : std::vector<double>(ids.size(), std::numeric_limits<double>::quiet_NaN());
    };
    const auto cell_area = area_of("cell_area");
    const auto nucleus_area = area_of("nucleus_area");
    for (std::size_t i = 0; i < ids.size(); ++i) {
      if (!passes_string_filter(ids[i], cell_filter)) continue;
      auto [cit, new_cell] = cell_index.emplace(ids[i], out.cell_ids.size());
      if (new_cell) {
        out.cell_ids.push_back(ids[i]);
        for (auto& v : out.counts) v.push_back(0);
        out.cell_area.push_back(cell_area[i]);
        out.nucleus_area.push_back(nucleus_area[i]);
      } else {
        out.cell_area[cit->second] = cell_area[i];
        out.nucleus_area[cit->second] = nucleus_area[i];
      }
    }
  }
  return out;
}

// --- Rows of the source file that a store holds ---

namespace {

// A 64-bit mark of the gene and cell of a molecule (the finalizer of
// splitmix64 over the two indices).
std::uint64_t molecule_mark(std::int64_t gene_idx, std::int64_t cell_idx) {
  std::uint64_t v = (static_cast<std::uint64_t>(gene_idx) << 32) ^
      static_cast<std::uint64_t>(static_cast<std::uint32_t>(cell_idx));
  v += 0x9E3779B97F4A7C15ULL;
  v = (v ^ (v >> 30)) * 0xBF58476D1CE4E5B9ULL;
  v = (v ^ (v >> 27)) * 0x94D049BB133111EBULL;
  return v ^ (v >> 31);
}

// Calls fn(row_group, reader) for every row group of a Parquet file, on up
// to num_threads threads, each with a reader of its own. An exception stops
// the reading, and the error of the first failing row group is thrown again
// here.
template <class Fn>
void for_each_row_group(
    const std::string& path,
    int num_threads,
    const std::vector<int>& dictionary_columns,
    Fn&& fn) {
  // The file's metadata is read once and shared by the readers of the threads.
  std::shared_ptr<parquet::FileMetaData> metadata;
  {
    auto reader = parquet::ParquetFileReader::OpenFile(path, false);
    metadata = reader->metadata();
  }
  const int n_groups = metadata->num_row_groups();
  const int threads = threads_within_open_file_limit(
      std::max(1, std::min(num_threads, n_groups)), 1, "Reading " + path);
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
  parallelize_on_demand(threads, n_groups, 1, [&](int worker, int first, int length) {
    auto& reader = readers[static_cast<std::size_t>(worker)];
    if (!reader) {
      auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open parquet input");
      parquet::ArrowReaderProperties properties;
      properties.set_use_threads(false);
      properties.set_batch_size(1 << 16);
      for (const int column : dictionary_columns) properties.set_read_dictionary(column, true);
      parquet::arrow::FileReaderBuilder builder;
      arrow_check(builder.Open(input, parquet::default_reader_properties(), metadata), "Open parquet reader");
      builder.properties(properties);
      reader = arrow_unwrap(builder.Build(), "Build parquet reader");
    }
    for (int group = first; group < first + length; ++group) fn(group, *reader);
  });
}

// First row of every row group of a Parquet file, then the number of rows.
std::vector<std::int64_t> parquet_row_group_starts(const std::string& path) {
  auto reader = parquet::ParquetFileReader::OpenFile(path, false);
  const auto metadata = reader->metadata();
  std::vector<std::int64_t> starts;
  std::int64_t offset = 0;
  for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
    starts.push_back(offset);
    offset += metadata->RowGroup(rg)->num_rows();
  }
  starts.push_back(offset);
  return starts;
}

// One integer code per row of a string column of a batch, computed once per
// distinct value: per dictionary entry when the column is read as a
// dictionary, per distinct string otherwise.
class StringCodes {
 public:
  template <class Coder>
  StringCodes(const std::shared_ptr<arrow::Array>& array, Coder&& coder) : view_(array) {
    const std::int64_t n = array->length();
    codes_.resize(static_cast<std::size_t>(n));
    if (view_.dict_arr != nullptr) {
      constexpr std::int32_t kUnset = std::numeric_limits<std::int32_t>::min();
      std::vector<std::int32_t> by_entry(static_cast<std::size_t>(view_.dict_arr->dictionary()->length()), kUnset);
      std::int32_t null_code = kUnset;
      for (std::int64_t i = 0; i < n; ++i) {
        if (view_.dict_arr->IsNull(i)) {
          if (null_code == kUnset) null_code = coder(std::string());
          codes_[static_cast<std::size_t>(i)] = null_code;
          continue;
        }
        auto& code = by_entry[static_cast<std::size_t>(view_.dict_indices.int64_value(i))];
        if (code == kUnset) code = coder(view_.value(i));
        codes_[static_cast<std::size_t>(i)] = code;
      }
      return;
    }
    std::unordered_map<std::string, std::int32_t> by_value;
    for (std::int64_t i = 0; i < n; ++i) {
      const std::string value = view_.value(i);
      auto it = by_value.find(value);
      if (it == by_value.end()) it = by_value.emplace(value, coder(value)).first;
      codes_[static_cast<std::size_t>(i)] = it->second;
    }
  }

  std::int32_t operator[](std::int64_t i) const { return codes_[static_cast<std::size_t>(i)]; }

 private:
  StringArrayView view_;
  std::vector<std::int32_t> codes_;
};

// The size a store recorded for one of its source files, by file name: from
// the content signature when the store has one, else from the fingerprint.
// The content signature of the file is returned when recorded.
struct RecordedSourceFile {
  bool found = false;
  std::uint64_t size = 0;
  std::string signature;
};

RecordedSourceFile recorded_source_file(const InputStoreManifest& manifest, const std::string& file_name) {
  RecordedSourceFile out;
  for (const auto& line : split_lines(manifest.source_signature)) {
    // name|size|signature
    const auto first = line.find('|');
    const auto second = first == std::string::npos ? std::string::npos : line.find('|', first + 1);
    if (second == std::string::npos) continue;
    if (std::filesystem::path(line.substr(0, first)).filename().generic_string() != file_name) continue;
    try {
      out.size = static_cast<std::uint64_t>(std::stoull(line.substr(first + 1, second - first - 1)));
    } catch (...) {
      continue;
    }
    out.signature = line.substr(second + 1);
    out.found = true;
    return out;
  }
  for (const auto& [name, size] : fingerprint_names_and_sizes(manifest.source_fingerprint)) {
    if (name != file_name) continue;
    try {
      out.size = static_cast<std::uint64_t>(std::stoull(size));
    } catch (...) {
      continue;
    }
    out.found = true;
    return out;
  }
  return out;
}

// The transcript file a Xenium store was built from, as the store recorded
// it: the source file listed after the manifest.
std::string recorded_xenium_transcript_file(const InputStoreManifest& manifest) {
  if (!manifest.molecule_source_file.empty()) return manifest.molecule_source_file;
  const auto lines = split_lines(manifest.source_fingerprint);
  if (lines.size() >= 2) {
    const auto& line = lines[1];
    const auto last = line.rfind('|');
    if (last != std::string::npos) {
      if (line.compare(last + 1, std::string::npos, "missing") == 0) return line.substr(0, last);
      const auto middle = line.rfind('|', last == 0 ? 0 : last - 1);
      if (middle != std::string::npos) return line.substr(0, middle);
    }
  }
  return (std::filesystem::path(manifest.source_path).parent_path() / "transcripts.parquet").string();
}

// The row filters a Xenium store recorded in its filter signature.
struct RecordedRowFilters {
  std::vector<CropBox> crops;
  double min_qv = -1.0;
  bool keep_unassigned = false;
  std::unordered_set<std::string> cell_filter;
};

RecordedRowFilters recorded_row_filters(const InputStoreManifest& manifest) {
  RecordedRowFilters out;
  nlohmann::json json;
  try {
    json = nlohmann::json::parse(manifest.filter_signature);
  } catch (const std::exception&) {
    throw std::runtime_error(
        "input store " + manifest.root_dir + " records no readable row filters; the rows of the source file "
        "that it holds cannot be derived");
  }
  for (const auto& entry : json.value("crops", nlohmann::json::array())) {
    CropBox crop;
    crop.crop_id = entry.value("crop_id", "");
    crop.xmin = entry.value("xmin", 0.0);
    crop.xmax = entry.value("xmax", 0.0);
    crop.ymin = entry.value("ymin", 0.0);
    crop.ymax = entry.value("ymax", 0.0);
    crop.zmin = entry.value("zmin", 0.0);
    crop.zmax = entry.value("zmax", 0.0);
    crop.has_z = entry.value("has_z", false);
    out.crops.push_back(crop);
  }
  out.min_qv = json.value("min_qv", -1.0);
  out.keep_unassigned = json.value("keep_unassigned", false);
  out.cell_filter = make_string_filter_set(json.value("cell_filter", std::vector<std::string>{}));
  return out;
}

// source_rows.parquet of a store.
std::vector<bool> read_source_rows(const std::string& path, std::int64_t expected_rows) {
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open source rows");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open source rows reader");
  auto reader = arrow_unwrap(builder.Build(), "Build source rows reader");
  const std::int64_t n = reader->parquet_reader()->metadata()->num_rows();
  if (n != expected_rows) {
    throw std::runtime_error(
        path + " holds " + std::to_string(n) + " rows, the store's manifest records " +
        std::to_string(expected_rows) + " rows of the source file");
  }
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Read source rows schema");
  const int column = schema->GetFieldIndex("in_store");
  if (column < 0) throw std::runtime_error(path + " has no column in_store");
  std::vector<bool> out(static_cast<std::size_t>(n), false);
  std::int64_t row = 0;
  for (int rg = 0; rg < reader->num_row_groups(); ++rg) {
    auto batches = arrow_unwrap(reader->GetRecordBatchReader({rg}, {column}), "Read source rows");
    std::shared_ptr<arrow::RecordBatch> batch;
    while (true) {
      arrow_check(batches->ReadNext(&batch), "Read source rows batch");
      if (!batch) break;
      const auto flags = std::static_pointer_cast<arrow::BooleanArray>(batch->column(0));
      for (std::int64_t i = 0; i < flags->length(); ++i, ++row) {
        if (flags->Value(i)) out[static_cast<std::size_t>(row)] = true;
      }
    }
  }
  return out;
}

// The sum, over the molecules of a store, of the mark of the molecule's gene
// and cell times its position in the input plus one (modulo 2^64): equal for
// two orderings of molecules only when they place the same gene and cell at
// every position, up to coincidences of a 64-bit sum.
std::uint64_t store_order_mark(const InputStorePaths& paths, int num_threads) {
  std::shared_ptr<arrow::Schema> schema;
  {
    auto input = arrow_unwrap(arrow::io::ReadableFile::Open(paths.molecules_parquet), "Open store molecules");
    parquet::arrow::FileReaderBuilder builder;
    arrow_check(builder.Open(input), "Open store molecules reader");
    auto reader = arrow_unwrap(builder.Build(), "Build store molecules reader");
    arrow_check(reader->GetSchema(&schema), "Read store molecules schema");
  }
  std::vector<int> columns;
  for (const char* name : {"obs_id", "gene_idx", "cell_idx"}) {
    const int column = schema->GetFieldIndex(name);
    if (column < 0) {
      throw std::runtime_error(paths.molecules_parquet + " has no column " + name);
    }
    columns.push_back(column);
  }
  std::mutex mutex;
  std::uint64_t total = 0;
  for_each_row_group(paths.molecules_parquet, num_threads, {}, [&](int group, parquet::arrow::FileReader& reader) {
    auto batches = arrow_unwrap(reader.GetRecordBatchReader({group}, columns), "Read store molecules");
    std::shared_ptr<arrow::RecordBatch> batch;
    std::uint64_t sum = 0;
    while (true) {
      arrow_check(batches->ReadNext(&batch), "Read store molecule batch");
      if (!batch) break;
      NumericArrayView obs(batch->GetColumnByName("obs_id"));
      NumericArrayView gene(batch->GetColumnByName("gene_idx"));
      NumericArrayView cell(batch->GetColumnByName("cell_idx"));
      for (std::int64_t i = 0; i < batch->num_rows(); ++i) {
        sum += molecule_mark(gene.int64_value(i), cell.int64_value(i)) *
            (static_cast<std::uint64_t>(obs.int64_value(i)) + 1U);
      }
    }
    std::lock_guard<std::mutex> lock(mutex);
    total += sum;
  });
  return total;
}

// The rows of a Xenium Parquet transcript file that pass the row filters
// and the gene list a store recorded, with the check that they reproduce
// the store's molecules.
std::vector<bool> replay_xenium_source_rows(
    const InputStoreManifest& manifest,
    const InputStorePaths& paths,
    const std::string& transcripts,
    int num_threads) {
  const auto filters = recorded_row_filters(manifest);
  const UnionBounds bounds = union_bounds(filters.crops);
  std::unordered_map<std::string, std::int32_t> gene_index;
  {
    const auto genes = load_input_store_gene_names(paths);
    for (std::size_t g = 0; g < genes.size(); ++g) gene_index.emplace(genes[g], static_cast<std::int32_t>(g));
  }
  std::unordered_map<std::string, std::int32_t> cell_index;
  {
    const auto cells = read_string_column(read_parquet_table(paths.cells_parquet), "cell_id");
    cell_index.reserve(cells.size());
    for (std::size_t c = 0; c < cells.size(); ++c) cell_index.emplace(cells[c], static_cast<std::int32_t>(c));
  }

  std::shared_ptr<arrow::Schema> schema;
  {
    auto input = arrow_unwrap(arrow::io::ReadableFile::Open(transcripts), "Open Xenium transcript parquet");
    parquet::arrow::FileReaderBuilder builder;
    arrow_check(builder.Open(input), "Open Xenium transcript parquet reader");
    auto reader = arrow_unwrap(builder.Build(), "Build Xenium transcript parquet reader");
    arrow_check(reader->GetSchema(&schema), "Read Xenium transcript parquet schema");
  }
  const auto gene_col = find_first_field(schema, {"feature_name", "gene", "gene_name", "gene_id"}, "gene");
  const auto cell_col = find_first_field(schema, {"cell_id", "cell"}, "cell id");
  const auto x_col = find_first_field(schema, {"x_location", "x"}, "x");
  const auto y_col = find_first_field(schema, {"y_location", "y"}, "y");
  const auto z_col = find_optional_field(schema, {"z_location", "z"});
  const auto qv_col = find_optional_field(schema, {"qv"});
  std::vector<int> projected = {static_cast<int>(x_col), static_cast<int>(y_col)};
  if (z_col.has_value()) projected.push_back(static_cast<int>(*z_col));
  if (qv_col.has_value()) projected.push_back(static_cast<int>(*qv_col));
  projected.push_back(static_cast<int>(gene_col));
  projected.push_back(static_cast<int>(cell_col));
  std::vector<int> dictionary_columns;
  for (const auto column : {gene_col, cell_col}) {
    const auto type = schema->field(static_cast<int>(column))->type()->id();
    if (type == arrow::Type::STRING || type == arrow::Type::LARGE_STRING) {
      dictionary_columns.push_back(static_cast<int>(column));
    }
  }

  // Codes: a gene of the store's gene list has its index, any other feature
  // -1; a cell that passes the cell filters has its index in the store (-2
  // when the store has no such cell), any other cell -1.
  const auto gene_code = [&](const std::string& gene) -> std::int32_t {
    const auto it = gene.empty() ? gene_index.end() : gene_index.find(gene);
    return it == gene_index.end() ? -1 : it->second;
  };
  const auto cell_code = [&](const std::string& cell) -> std::int32_t {
    if (!filters.keep_unassigned && is_unassigned_cell_id(cell)) return -1;
    if (!passes_string_filter(cell, filters.cell_filter)) return -1;
    const auto it = cell_index.find(cell);
    return it == cell_index.end() ? -2 : it->second;
  };

  // Per row group: the rows kept, their number, and the two sums from which
  // the order mark follows once the number of rows kept before the group is
  // known (sum of marks times rank within the group plus one; sum of marks).
  struct Group {
    std::vector<bool> kept;
    std::int64_t n_kept = 0;
    std::uint64_t ranked = 0;
    std::uint64_t plain = 0;
  };
  const auto starts = parquet_row_group_starts(transcripts);
  std::vector<Group> groups(starts.size() - 1);
  for_each_row_group(transcripts, num_threads, dictionary_columns, [&](int g, parquet::arrow::FileReader& reader) {
    auto& group = groups[static_cast<std::size_t>(g)];
    group.kept.assign(static_cast<std::size_t>(starts[static_cast<std::size_t>(g) + 1] - starts[static_cast<std::size_t>(g)]), false);
    auto batches = arrow_unwrap(reader.GetRecordBatchReader({g}, projected), "Read Xenium transcript row group");
    std::shared_ptr<arrow::RecordBatch> batch;
    std::size_t row_in_group = 0;
    while (true) {
      arrow_check(batches->ReadNext(&batch), "Read Xenium transcript batch");
      if (!batch) break;
      int col = 0;
      NumericArrayView x_view(batch->column(col++));
      NumericArrayView y_view(batch->column(col++));
      std::optional<NumericArrayView> z_view;
      if (z_col.has_value()) z_view.emplace(batch->column(col++));
      std::optional<NumericArrayView> qv_view;
      if (qv_col.has_value()) qv_view.emplace(batch->column(col++));
      const StringCodes genes(batch->column(col++), gene_code);
      const StringCodes cells(batch->column(col++), cell_code);
      for (std::int64_t row = 0; row < batch->num_rows(); ++row, ++row_in_group) {
        const double x = x_view.value(row);
        const double y = y_view.value(row);
        const double z = z_view.has_value() ? z_view->value(row) : 0.0;
        if (!passes_union_bounds(x, y, z, bounds)) continue;
        if (filters.min_qv >= 0.0 && qv_view.has_value()) {
          const double qv = qv_view->value(row);
          if (!std::isfinite(qv) || qv < filters.min_qv) continue;
        }
        if (!filters.crops.empty() && assign_crop_id(x, y, z, filters.crops).empty()) continue;
        const std::int32_t cell = cells[row];
        if (cell == -1) continue;
        const std::int32_t gene = genes[row];
        if (gene < 0) continue;
        group.kept[row_in_group] = true;
        ++group.n_kept;
        const std::uint64_t mark = molecule_mark(gene, cell);
        group.ranked += mark * static_cast<std::uint64_t>(group.n_kept);
        group.plain += mark;
      }
    }
  });

  std::vector<bool> out(static_cast<std::size_t>(starts.back()), false);
  std::int64_t n_kept = 0;
  std::uint64_t mark = 0;
  for (std::size_t g = 0; g < groups.size(); ++g) {
    const auto& group = groups[g];
    mark += group.ranked + static_cast<std::uint64_t>(n_kept) * group.plain;
    n_kept += group.n_kept;
    const auto first = static_cast<std::size_t>(starts[g]);
    for (std::size_t i = 0; i < group.kept.size(); ++i) {
      if (group.kept[i]) out[first + i] = true;
    }
    groups[g].kept = std::vector<bool>();
  }
  const std::string what =
      "the row filters and gene list recorded by input store " + manifest.root_dir + ", applied to " + transcripts;
  if (n_kept != static_cast<std::int64_t>(manifest.n_molecules)) {
    throw std::runtime_error(
        what + ", keep " + std::to_string(n_kept) + " rows, but the store holds " +
        std::to_string(manifest.n_molecules) + " molecules: the file is not the one the store was built "
        "from, or the store was built with filters that it does not record");
  }
  if (mark != store_order_mark(paths, num_threads)) {
    throw std::runtime_error(
        what + ", keep as many rows as the store holds molecules, but not the same gene and cell at every "
        "position in the input: the file is not the one the store was built from");
  }
  return out;
}

}  // namespace

InputStoreSourceRows read_input_store_source_rows(
    const std::string& store_dir,
    const InputStoreSourceRowsOptions& options) {
  const auto manifest = read_input_store_manifest(store_dir);
  const auto paths = make_input_store_paths(store_dir);
  if (!manifest.has_molecule_rows) {
    throw std::runtime_error("input store " + store_dir + " holds no molecule rows");
  }
  InputStoreSourceRows out;
  out.store_dir = std::filesystem::absolute(std::filesystem::path(store_dir)).string();
  out.n_molecules = static_cast<std::int64_t>(manifest.n_molecules);

  if (!options.rows) {
    // What the store records about its molecule file.
    if (manifest.has_source_rows || !manifest.molecule_source_file.empty()) {
      out.source_file = manifest.molecule_source_file;
      out.source_size = manifest.molecule_source_size;
      out.source_signature = manifest.molecule_source_signature;
    } else if (manifest.source_type == "xenium") {
      out.source_file = recorded_xenium_transcript_file(manifest);
      const auto known = recorded_source_file(
          manifest, std::filesystem::path(out.source_file).filename().generic_string());
      out.source_size = known.found ? known.size : 0;
      out.source_signature = known.signature;
    }
    out.n_source_rows = manifest.has_source_rows ? manifest.n_source_rows : -1;
    out.source_name = std::filesystem::path(out.source_file).filename().generic_string();
    return out;
  }

  if (manifest.has_source_rows) {
    if (!file_exists(paths.source_rows_parquet)) {
      throw std::runtime_error(
          "input store " + store_dir + " records source rows but has no " + paths.source_rows_parquet);
    }
    out.origin = "stored";
    out.source_file = manifest.molecule_source_file;
    out.source_size = manifest.molecule_source_size;
    out.source_signature = manifest.molecule_source_signature;
    out.n_source_rows = manifest.n_source_rows;
    out.in_store = read_source_rows(paths.source_rows_parquet, manifest.n_source_rows);
    const auto marked = static_cast<std::int64_t>(std::count(out.in_store.begin(), out.in_store.end(), true));
    if (marked != out.n_molecules) {
      throw std::runtime_error(
          paths.source_rows_parquet + " marks " + std::to_string(marked) + " rows, the store holds " +
          std::to_string(out.n_molecules) + " molecules");
    }
  } else {
    if (manifest.source_type != "xenium") {
      throw std::runtime_error(
          "input store " + store_dir + " (source type \"" + manifest.source_type + "\") does not record "
          "which rows of its source file it holds, and they can be derived only for a Xenium Parquet "
          "transcript file");
    }
    const std::string recorded = recorded_xenium_transcript_file(manifest);
    const std::string recorded_name = std::filesystem::path(recorded).filename().generic_string();
    if (!is_parquet_extension(file_extension_lower(recorded))) {
      throw std::runtime_error(
          "input store " + store_dir + " was built from " + recorded_name + " and does not record which "
          "rows of it it holds; they can be derived only for a Parquet transcript file");
    }
    const std::string transcripts = options.source_file.empty() ? recorded : options.source_file;
    if (!file_exists(transcripts)) {
      throw std::runtime_error(
          "the transcript file of input store " + store_dir + " was not found at " + transcripts +
          (options.source_file.empty() ? " (the path the store recorded); pass source_file" : ""));
    }
    const auto size = static_cast<std::uint64_t>(file_size_or_zero(transcripts));
    const std::string signature = input_file_content_signature(transcripts);
    const auto known = recorded_source_file(manifest, recorded_name);
    if (known.found && known.size != size) {
      throw std::runtime_error(
          transcripts + " has " + std::to_string(size) + " bytes, the transcript file input store " + store_dir +
          " was built from had " + std::to_string(known.size) + ": not the same file");
    }
    if (known.found && !known.signature.empty() && known.signature != signature) {
      throw std::runtime_error(
          "the content signature of " + transcripts + " differs from the one input store " + store_dir +
          " recorded for its transcript file: not the same file");
    }
    out.origin = "replayed";
    out.source_file = options.source_file.empty() ? recorded : normalize_path_for_store(transcripts);
    out.source_size = size;
    out.source_signature = signature;
    out.in_store = replay_xenium_source_rows(manifest, paths, transcripts, std::max(options.num_threads, 1));
    out.n_source_rows = static_cast<std::int64_t>(out.in_store.size());
  }
  out.source_name = std::filesystem::path(out.source_file).filename().generic_string();
  return out;
}

}  // namespace celladmix
