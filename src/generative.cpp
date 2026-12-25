#include "celladmix/generative.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <random>
#include <thread>
#include <unordered_map>

// Largest number of contamination sources, and of own-expression programs,
// a target type may carry: the per-entry weight buffers of the inner loop
// are stack arrays of this size.
constexpr int kMaxComponents = 32;

#include <arrow/api.h>
#include <arrow/io/api.h>
#include <arrow/util/key_value_metadata.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/file_reader.h>

#include "celladmix/cell_gene_counts.hpp"
#include "celladmix/clustering.hpp"
#include "celladmix/parallel.hpp"
#include "celladmix/run_stream.hpp"

namespace celladmix {

namespace {

// ---- small utilities --------------------------------------------------------

template <typename T>
T arrow_unwrap(arrow::Result<T>&& result, const char* context) {
  if (!result.ok()) {
    throw std::runtime_error(std::string(context) + ": " + result.status().ToString());
  }
  return std::move(result).ValueUnsafe();
}

void arrow_check(const arrow::Status& status, const char* context) {
  if (!status.ok()) {
    throw std::runtime_error(std::string(context) + ": " + status.ToString());
  }
}

std::shared_ptr<arrow::Table> read_parquet(const std::string& path) {
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open parquet input");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open parquet reader");
  auto reader = arrow_unwrap(builder.Build(), "Build parquet reader");
  std::shared_ptr<arrow::Table> table;
  arrow_check(reader->ReadTable(&table), "Read parquet table");
  return table;
}

bool table_has_column(const arrow::Table& table, const std::string& name) {
  return table.schema()->GetFieldIndex(name) >= 0;
}

std::vector<int> extract_int_column(const arrow::Table& table, const std::string& name) {
  const auto column = table.GetColumnByName(name);
  if (!column) {
    throw std::runtime_error("generative: missing parquet column " + name);
  }
  std::vector<int> out;
  out.reserve(static_cast<std::size_t>(table.num_rows()));
  for (const auto& chunk : column->chunks()) {
    if (chunk->type_id() == arrow::Type::INT32) {
      const auto& arr = static_cast<const arrow::Int32Array&>(*chunk);
      for (std::int64_t i = 0; i < arr.length(); ++i) out.push_back(arr.Value(i));
    } else if (chunk->type_id() == arrow::Type::INT64) {
      const auto& arr = static_cast<const arrow::Int64Array&>(*chunk);
      for (std::int64_t i = 0; i < arr.length(); ++i) out.push_back(static_cast<int>(arr.Value(i)));
    } else {
      throw std::runtime_error("generative: unexpected type for column " + name);
    }
  }
  return out;
}

std::vector<std::string> extract_string_column(const arrow::Table& table, const std::string& name) {
  const auto column = table.GetColumnByName(name);
  if (!column) {
    throw std::runtime_error("generative: missing parquet column " + name);
  }
  std::vector<std::string> out;
  out.reserve(static_cast<std::size_t>(table.num_rows()));
  for (const auto& chunk : column->chunks()) {
    if (chunk->type_id() == arrow::Type::STRING) {
      const auto& arr = static_cast<const arrow::StringArray&>(*chunk);
      for (std::int64_t i = 0; i < arr.length(); ++i) out.push_back(arr.GetString(i));
    } else if (chunk->type_id() == arrow::Type::LARGE_STRING) {
      const auto& arr = static_cast<const arrow::LargeStringArray&>(*chunk);
      for (std::int64_t i = 0; i < arr.length(); ++i) out.push_back(arr.GetString(i));
    } else {
      throw std::runtime_error("generative: unexpected type for column " + name);
    }
  }
  return out;
}

// A fixed set of worker threads that run the tasks of one loop at a time.
// The calling thread takes tasks too, and each task goes to whichever
// thread is free, so a thread the system holds back delays at most the task
// it is on. With one thread, or one task, the tasks run on the caller.
class WorkPool {
 public:
  explicit WorkPool(int num_threads) {
    for (int w = 1; w < num_threads; ++w) threads_.emplace_back([this]() { work(); });
  }
  ~WorkPool() {
    {
      std::lock_guard<std::mutex> lock(mutex_);
      stop_ = true;
    }
    wake_.notify_all();
    for (auto& t : threads_) t.join();
  }
  WorkPool(const WorkPool&) = delete;
  WorkPool& operator=(const WorkPool&) = delete;

  void run(int n_tasks, const std::function<void(int)>& fn) {
    if (n_tasks <= 0) return;
    if (threads_.empty() || n_tasks == 1) {
      for (int t = 0; t < n_tasks; ++t) fn(t);
      return;
    }
    auto job = std::make_shared<Job>();
    job->fn = &fn;
    job->n = n_tasks;
    {
      std::lock_guard<std::mutex> lock(mutex_);
      job_ = job;
      ++generation_;
    }
    wake_.notify_all();
    take_tasks(*job);
    {
      std::unique_lock<std::mutex> lock(mutex_);
      done_.wait(lock, [&]() { return job->done.load() == n_tasks; });
      job_.reset();
    }
    if (job->error) std::rethrow_exception(job->error);
  }

 private:
  // One loop's tasks; a worker that wakes after the loop has finished finds
  // no task left in it and never calls its function.
  struct Job {
    const std::function<void(int)>* fn = nullptr;
    int n = 0;
    std::atomic<int> next{0};
    std::atomic<int> done{0};
    std::exception_ptr error;
  };

  void take_tasks(Job& job) {
    for (int t = job.next.fetch_add(1); t < job.n; t = job.next.fetch_add(1)) {
      try {
        (*job.fn)(t);
      } catch (...) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!job.error) job.error = std::current_exception();
      }
      if (job.done.fetch_add(1) + 1 == job.n) {
        std::lock_guard<std::mutex> lock(mutex_);
        done_.notify_all();
      }
    }
  }
  void work() {
    long seen = 0;
    for (;;) {
      std::shared_ptr<Job> job;
      {
        std::unique_lock<std::mutex> lock(mutex_);
        wake_.wait(lock, [&]() { return stop_ || generation_ != seen; });
        if (stop_) return;
        seen = generation_;
        job = job_;
      }
      if (job) take_tasks(*job);
    }
  }

  std::vector<std::thread> threads_;
  std::mutex mutex_;
  std::condition_variable wake_, done_;
  std::shared_ptr<Job> job_;
  long generation_ = 0;
  bool stop_ = false;
};

// Contiguous row ranges of about kChunkNonzeros nonzero counts each, at most
// kMaxChunks of them, as boundaries (first row of each range, then n). The
// ranges depend on the data alone, so sums reduced range by range in order
// are the same for any number of threads; a small block is one range and
// runs on the calling thread.
constexpr std::size_t kChunkNonzeros = 65536;
constexpr int kMaxChunks = 64;

std::vector<int> row_chunks(const std::vector<std::int64_t>& rowptr, int n) {
  const std::size_t nnz = n > 0 ? static_cast<std::size_t>(rowptr[static_cast<std::size_t>(n)]) : 0;
  const int n_chunks = static_cast<int>(std::max<std::size_t>(1, std::min<std::size_t>(
      static_cast<std::size_t>(kMaxChunks), (nnz + kChunkNonzeros - 1) / kChunkNonzeros)));
  std::vector<int> bounds{0};
  for (int c = 1; c < n_chunks; ++c) {
    const auto target = static_cast<std::int64_t>(nnz * static_cast<std::size_t>(c) / static_cast<std::size_t>(n_chunks));
    const int row = static_cast<int>(std::upper_bound(rowptr.begin(), rowptr.begin() + n + 1, target) - rowptr.begin()) - 1;
    if (row > bounds.back() && row < n) bounds.push_back(row);
  }
  bounds.push_back(n);
  return bounds;
}

// Run fn(begin, end, chunk) on each row range of bounds.
void run_chunks(WorkPool& pool, const std::vector<int>& bounds,
                const std::function<void(int, int, int)>& fn) {
  pool.run(static_cast<int>(bounds.size()) - 1, [&](int c) {
    fn(bounds[static_cast<std::size_t>(c)], bounds[static_cast<std::size_t>(c + 1)], c);
  });
}

// ---- progress reporting -----------------------------------------------------

// Concatenate values into one message; floating-point values are written
// with four significant digits.
template <typename... Args>
std::string msg(const Args&... args) {
  std::ostringstream out;
  out << std::setprecision(4);
  (out << ... << args);
  return out.str();
}

// Molecule counts and log-likelihoods are reported rounded to integers.
long long whole(double v) { return std::llround(v); }

// "1 source", "3 sources".
std::string count_of(std::size_t n, const std::string& noun) {
  return msg(n, " ", noun, n == 1 ? "" : "s");
}
std::string count_of(int n, const std::string& noun) {
  return count_of(static_cast<std::size_t>(std::max(n, 0)), noun);
}

// Forwards messages to GenerativeOptions::progress together with the
// seconds elapsed since the previous message. Stage boundaries call emit()
// directly; long loops test due() first, so that they report at most once
// per progress_interval_sec. Messages are emitted from the calling thread
// only, never from worker threads.
class FitProgress {
 public:
  explicit FitProgress(const GenerativeOptions& opt)
      : fn_(opt.progress),
        interval_(opt.progress_interval_sec),
        last_(std::chrono::steady_clock::now()) {}

  bool on() const { return static_cast<bool>(fn_); }

  bool due() const {
    return on() && std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - last_).count() >= interval_;
  }

  void emit(const std::string& message) {
    if (!fn_) return;
    const auto now = std::chrono::steady_clock::now();
    fn_(message, std::chrono::duration<double>(now - last_).count());
    last_ = now;
  }

 private:
  const std::function<void(const std::string&, double)>& fn_;
  double interval_;
  std::chrono::steady_clock::time_point last_;
};

// ---- per-target-type working state ------------------------------------------

// The counts the fit reads, where they are held: the entries of cell c are
// gene[begin[c] .. end[c]) with their values, which are either the doubles
// of a sparse matrix or the whole counts held in the core (read as doubles,
// which is exact). The cells need not lie one after another in the arrays;
// offset gives each cell's first position among the entries taken cell
// after cell in the order of the cells (n_cells + 1 positions), which is
// where the removal of an entry is written. All positions are 64-bit.
struct CountsView {
  int n_cells = 0;
  std::int64_t n_entries = 0;
  const std::int64_t* begin = nullptr;
  const std::int64_t* end = nullptr;
  const std::int64_t* offset = nullptr;
  const std::int32_t* gene = nullptr;
  const double* values = nullptr;          // one of the two
  const std::uint32_t* whole = nullptr;

  double value(std::int64_t p) const {
    return whole != nullptr ? static_cast<double>(whole[p]) : values[p];
  }
};

// The cells of one target type as rows of a block (in the order of the
// cells), with a row pointer over their entries: position p of the block,
// for row i from rowptr[i] to rowptr[i + 1], is entry source(i) + p of the
// counts and position target(i) + p of the removal. The entries themselves
// are read from the counts in place.
struct TypeBlock {
  const CountsView* counts = nullptr;
  std::vector<int> cols;        // cell of each row
  std::vector<std::int64_t> rowptr;
  std::vector<double> totals;   // per-row molecule totals

  std::int64_t source(int i) const {
    return counts->begin[cols[static_cast<std::size_t>(i)]] - rowptr[static_cast<std::size_t>(i)];
  }
  std::int64_t target(int i) const {
    return counts->offset[cols[static_cast<std::size_t>(i)]] - rowptr[static_cast<std::size_t>(i)];
  }
};

struct PairState {
  int pair_index = 0;
  const GenerativePairSpec* spec = nullptr;
  std::vector<int> rows;        // row index within the block per target cell
  std::vector<double> exposure;
  std::vector<double> psi;      // G, decontaminated, zeroed on target genes
  std::vector<int> guide;
  double share_guide = 0.0;
  std::vector<double> stratum;  // ordered dose covariate per row
  std::vector<double> lam_cell; // dose prior per row of the block
  double cross_attributed = 0.0; // guide molecules explained by other sources
};

// Molecules of each gene in each cell, as the source profiles sum them:
// the entries of cell c are gene[begin[c] .. end[c]), valued by whole
// counts (a tally of the molecule file) or by the values of the count
// matrix (without a molecule file). A value enters the sums as a float.
struct TallyView {
  const std::int64_t* begin = nullptr;
  const std::int64_t* end = nullptr;
  const std::int32_t* gene = nullptr;
  const std::uint32_t* count = nullptr;
  const double* value = nullptr;

  float at(std::int64_t p) const {
    return count != nullptr ? static_cast<float>(count[p]) : static_cast<float>(value[p]);
  }
};

}  // namespace

// ---- exported helpers --------------------------------------------------------

std::vector<double> pava_increasing(
    const std::vector<double>& y, const std::vector<double>& w) {
  const std::size_t n = y.size();
  std::vector<double> val;
  std::vector<double> wt;
  std::vector<std::vector<std::size_t>> idx;
  for (std::size_t i = 0; i < n; ++i) {
    val.push_back(y[i]);
    wt.push_back(w[i]);
    idx.push_back({i});
    while (val.size() > 1 && val[val.size() - 2] > val.back() + 1e-15) {
      const std::size_t a = val.size() - 2;
      const std::size_t b = val.size() - 1;
      const double merged_w = wt[a] + wt[b];
      const double merged_v = (val[a] * wt[a] + val[b] * wt[b]) / merged_w;
      val[a] = merged_v;
      wt[a] = merged_w;
      idx[a].insert(idx[a].end(), idx[b].begin(), idx[b].end());
      val.pop_back();
      wt.pop_back();
      idx.pop_back();
    }
  }
  std::vector<double> out(n, 0.0);
  for (std::size_t j = 0; j < val.size(); ++j) {
    for (const std::size_t i : idx[j]) out[i] = val[j];
  }
  return out;
}

AdditiveIsotonicFit additive_isotonic_fit(
    const std::vector<double>& y,
    const std::vector<double>& w,
    const std::vector<std::vector<int>>& strata,
    const std::vector<int>& n_levels,
    const std::vector<int>& reference,
    int max_cycles,
    double tol,
    const std::vector<int>& cap_upto) {
  const std::size_t n = y.size();
  const int C = static_cast<int>(strata.size());
  if (w.size() != n || static_cast<int>(n_levels.size()) != C ||
      static_cast<int>(reference.size()) != C) {
    throw std::runtime_error("additive_isotonic_fit: inconsistent inputs");
  }
  AdditiveIsotonicFit fit;
  fit.components.resize(static_cast<std::size_t>(C));
  for (int c = 0; c < C; ++c) {
    if (strata[static_cast<std::size_t>(c)].size() != n) {
      throw std::runtime_error("additive_isotonic_fit: strata do not match rows");
    }
    fit.components[static_cast<std::size_t>(c)].assign(
        static_cast<std::size_t>(std::max(n_levels[static_cast<std::size_t>(c)], 1)), 0.0);
  }
  double wsum = 0.0;
  for (std::size_t i = 0; i < n; ++i) wsum += w[i];
  if (n == 0 || wsum <= 0.0) return fit;
  // the sum of all components at each row, kept current as each component
  // changes, so that a component's update costs one pass over the rows
  std::vector<double> pred(n, 0.0);
  {
    double acc = 0.0;
    for (std::size_t i = 0; i < n; ++i) acc += w[i] * y[i];
    fit.intercept = acc / wsum;
  }
  for (int cycle = 0; cycle < max_cycles; ++cycle) {
    double max_change = 0.0;
    for (int c = 0; c < C; ++c) {
      auto& comp = fit.components[static_cast<std::size_t>(c)];
      const std::size_t nl = comp.size();
      std::vector<double> m(nl, 0.0);
      std::vector<double> ww(nl, 0.0);
      const auto& st = strata[static_cast<std::size_t>(c)];
      for (std::size_t i = 0; i < n; ++i) {
        const auto s = static_cast<std::size_t>(st[i]);
        const double r = y[i] - fit.intercept - (pred[i] - comp[s]);
        m[s] += w[i] * r;
        ww[s] += w[i];
      }
      std::vector<double> rate(nl, 0.0);
      std::vector<double> wt(nl, 1e-12);
      for (std::size_t l = 0; l < nl; ++l) {
        if (ww[l] > 0.0) {
          rate[l] = m[l] / ww[l];
          wt[l] = ww[l];
        }
      }
      const auto fitted = pava_increasing(rate, wt);
      double base = fitted[static_cast<std::size_t>(
          std::min(std::max(reference[static_cast<std::size_t>(c)], 0), static_cast<int>(nl) - 1))];
      if (c < static_cast<int>(cap_upto.size()) && cap_upto[static_cast<std::size_t>(c)] >= 0) {
        double num = 0.0, den = 0.0;
        const int upto = std::min(cap_upto[static_cast<std::size_t>(c)], static_cast<int>(nl) - 1);
        for (int l = 0; l <= upto; ++l) {
          num += wt[static_cast<std::size_t>(l)] * fitted[static_cast<std::size_t>(l)];
          den += wt[static_cast<std::size_t>(l)];
        }
        if (den > 0.0) base = std::min(base, num / den);
      }
      std::vector<double> change(nl, 0.0);
      for (std::size_t l = 0; l < nl; ++l) {
        const double v = std::max(fitted[l] - base, 0.0);
        change[l] = v - comp[l];
        max_change = std::max(max_change, std::fabs(change[l]));
        comp[l] = v;
      }
      for (std::size_t i = 0; i < n; ++i) pred[i] += change[static_cast<std::size_t>(st[i])];
    }
    double acc = 0.0;
    for (std::size_t i = 0; i < n; ++i) acc += w[i] * (y[i] - pred[i]);
    fit.intercept = acc / wsum;
    fit.cycles = cycle + 1;
    if (max_change < tol) break;
  }
  return fit;
}

// ---- the fit -----------------------------------------------------------------

std::vector<int> generative_row_chunks(const std::vector<std::int64_t>& rowptr, int n) {
  return row_chunks(rowptr, n);
}

namespace {

GenerativeResult fit_generative_view(
    const CountsView& counts,
    int n_genes,
    const std::vector<std::string>& cell_ids,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& opt) {
  const int n_cells = static_cast<int>(cell_ids.size());
  const int G = n_genes;
  WorkPool pool(std::max(1, opt.num_threads));
  if (counts.n_cells != n_cells) {
    throw std::runtime_error("generative: counts indptr does not match cells");
  }
  if (x.size() != cell_ids.size() || y.size() != cell_ids.size() ||
      type_codes.size() != cell_ids.size()) {
    throw std::runtime_error("generative: cell metadata does not match cells");
  }
  FitProgress progress(opt);
  const auto type_label = [&](int t) {
    return static_cast<int>(opt.type_names.size()) == n_types
        ? opt.type_names[static_cast<std::size_t>(t)]
        : msg("type ", t);
  };
  // Source groups: the codes that act as sources, and the group of each type.
  const bool grouped = !opt.source_codes.empty();
  if (grouped && opt.source_codes.size() != cell_ids.size()) {
    throw std::runtime_error("generative: source_codes does not match cells");
  }
  const std::vector<int>& src_codes = grouped ? opt.source_codes : type_codes;
  const int n_src = grouped ? opt.n_source_types : n_types;
  std::vector<int> group_of_type(static_cast<std::size_t>(std::max(n_types, 0)), -1);
  for (int c = 0; c < n_cells; ++c) {
    const int t = type_codes[static_cast<std::size_t>(c)];
    if (t < 0) continue;
    const int sg = src_codes[static_cast<std::size_t>(c)];
    if (t >= n_types || sg < 0 || sg >= n_src) {
      throw std::runtime_error("generative: a typed cell has no source group or a code out of range");
    }
    int& g = group_of_type[static_cast<std::size_t>(t)];
    if (g < 0) g = sg;
    else if (g != sg) throw std::runtime_error(msg("generative: cells of ", type_label(t), " lie in two source groups"));
  }
  for (const auto& pr : pairs) {
    if (pr.source_type < 0 || pr.source_type >= n_src || pr.target_type < 0 || pr.target_type >= n_types) {
      throw std::runtime_error("generative: a pair's source group or target type is out of range");
    }
  }
  const auto source_label = [&](int sg) {
    if (!grouped) return type_label(sg);
    return static_cast<int>(opt.source_names.size()) == n_src ? opt.source_names[static_cast<std::size_t>(sg)]
                                                               : msg("group ", sg);
  };
  progress.emit(msg("Generative fit: ", count_of(n_cells, "cell"), ", ", count_of(G, "gene"),
                    ", ", count_of(n_types, "type"), grouped ? msg(" in ", count_of(n_src, "source group")) : std::string(), ", ",
                    count_of(pairs.size(), "source-target pair"), ", ",
                    counts.n_entries, " nonzero counts; ",
                    count_of(opt.outer_rounds, "outer round"), ", ",
                    count_of(opt.num_threads, "thread")));
  GenerativeResult result;
  result.n_programs_used.assign(static_cast<std::size_t>(n_types), 0);
  result.ambient_scale.assign(static_cast<std::size_t>(n_cells), 0.0);
  result.pair_cells.resize(pairs.size());
  result.pair_dose.resize(pairs.size());
  result.pair_alpha.resize(pairs.size());
  result.pair_rho.resize(pairs.size());
  result.pair_induced.resize(pairs.size());
  result.type_programs.resize(static_cast<std::size_t>(n_types));
  result.cell_weights.resize(static_cast<std::size_t>(n_cells));
  result.pair_profile.resize(pairs.size());
  result.pair_induced_profile.resize(pairs.size());
  result.type_ambient_profile.resize(static_cast<std::size_t>(n_types));

  // Per-cell totals and per-type pseudobulk profiles (counts per million).
  std::vector<double> totals(static_cast<std::size_t>(n_cells), 0.0);
  for (int c = 0; c < n_cells; ++c) {
    for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
      totals[static_cast<std::size_t>(c)] += counts.value(p);
    }
  }
  DenseMatrix profiles_cpm(G, n_types, 0.0);
  {
    std::vector<double> type_totals(static_cast<std::size_t>(n_types), 0.0);
    for (int c = 0; c < n_cells; ++c) {
      const int t = type_codes[static_cast<std::size_t>(c)];
      if (t < 0) continue;
      type_totals[static_cast<std::size_t>(t)] += totals[static_cast<std::size_t>(c)];
      for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
        profiles_cpm(counts.gene[p], t) +=
            counts.value(p);
      }
    }
    for (int t = 0; t < n_types; ++t) {
      const double denom = std::max(type_totals[static_cast<std::size_t>(t)], 1.0);
      for (int g = 0; g < G; ++g) profiles_cpm(g, t) *= 1e6 / denom;
    }
  }
  // The ownership groups' profiles (counts per million) and the group that
  // owns each gene (the highest level): the source groups unless
  // owner_codes names another level. A source or a target owns a gene when
  // its cells lie in the gene's ownership group.
  const bool own_level = !opt.owner_codes.empty();
  if (own_level && (opt.owner_codes.size() != cell_ids.size() || opt.n_owner_types <= 0)) {
    throw std::runtime_error("generative: owner_codes does not match cells");
  }
  const std::vector<int>& own_codes = own_level ? opt.owner_codes : src_codes;
  const int n_own = own_level ? opt.n_owner_types : n_src;
  std::vector<char> owns_src(static_cast<std::size_t>(n_src) * n_own, 0);
  std::vector<char> owns_type(static_cast<std::size_t>(std::max(n_types, 0)) * n_own, 0);
  DenseMatrix own_cpm(G, n_own, 0.0);
  {
    std::vector<double> own_totals(static_cast<std::size_t>(n_own), 0.0);
    for (int c = 0; c < n_cells; ++c) {
      const int og = own_codes[static_cast<std::size_t>(c)];
      const int sg = src_codes[static_cast<std::size_t>(c)];
      const int t = type_codes[static_cast<std::size_t>(c)];
      if (og < 0) continue;
      if (og >= n_own) throw std::runtime_error("generative: an owner code is out of range");
      if (sg >= 0) owns_src[static_cast<std::size_t>(sg) * n_own + og] = 1;
      if (t >= 0) owns_type[static_cast<std::size_t>(t) * n_own + og] = 1;
      own_totals[static_cast<std::size_t>(og)] += totals[static_cast<std::size_t>(c)];
      for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
        own_cpm(counts.gene[p], og) += counts.value(p);
      }
    }
    for (int og = 0; og < n_own; ++og) {
      const double denom = std::max(own_totals[static_cast<std::size_t>(og)], 1.0);
      for (int g = 0; g < G; ++g) own_cpm(g, og) *= 1e6 / denom;
    }
  }
  std::vector<int> top_type(static_cast<std::size_t>(G), -1);
  std::vector<int> second_type(static_cast<std::size_t>(G), -1);
  if (!opt.gene_owner.empty() && opt.gene_owner.size() != static_cast<std::size_t>(G)) {
    throw std::runtime_error("generative: gene_owner must hold one code per gene");
  }
  if (!opt.gene_owner2.empty() && opt.gene_owner2.size() != static_cast<std::size_t>(G)) {
    throw std::runtime_error("generative: gene_owner2 must hold one code per gene");
  }
  if (!(opt.owner_margin >= 1.0)) throw std::runtime_error("generative: owner_margin must be at least 1");
  for (int g = 0; g < G; ++g) {
    const int given = opt.gene_owner.empty() ? -1 : opt.gene_owner[static_cast<std::size_t>(g)];
    const int given2 = opt.gene_owner2.empty() ? -1 : opt.gene_owner2[static_cast<std::size_t>(g)];
    if (given >= n_own || given2 >= n_own) throw std::runtime_error("generative: a gene_owner code is out of range");
    if (given >= 0) {
      top_type[static_cast<std::size_t>(g)] = given;
      if (given2 >= 0 && given2 != given) second_type[static_cast<std::size_t>(g)] = given2;
      continue;
    }
    double best = -1.0, second = -1.0;
    int best_og = -1, second_og = -1;
    for (int og = 0; og < n_own; ++og) {
      const double v = own_cpm(g, og);
      if (v > best) {
        second = best; second_og = best_og;
        best = v; best_og = og;
      } else if (v > second) {
        second = v; second_og = og;
      }
    }
    top_type[static_cast<std::size_t>(g)] = best_og;
    // a contested gene: the second level within the margin of the first
    if (opt.owner_margin > 1.0 && second_og >= 0 && second > 0.0 && second * opt.owner_margin >= best) {
      second_type[static_cast<std::size_t>(g)] = second_og;
    }
  }
  result.gene_owner = top_type;
  result.gene_owner2 = second_type;
  // Source types whose pooled profiles are nearly the same: reported, since
  // the fit treats each one's material in the other as contamination.
  if (opt.close_types_tv > 0.0 && n_src > 1) {
    DenseMatrix src_prof(G, n_src, 0.0);
    std::vector<double> src_tot(static_cast<std::size_t>(n_src), 0.0);
    for (int c = 0; c < n_cells; ++c) {
      const int sg = src_codes[static_cast<std::size_t>(c)];
      if (sg < 0) continue;
      src_tot[static_cast<std::size_t>(sg)] += totals[static_cast<std::size_t>(c)];
      for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
        src_prof(counts.gene[p], sg) += counts.value(p);
      }
    }
    for (int a = 0; a < n_src; ++a) {
      if (!(src_tot[static_cast<std::size_t>(a)] > 0.0)) continue;
      for (int b = a + 1; b < n_src; ++b) {
        if (!(src_tot[static_cast<std::size_t>(b)] > 0.0)) continue;
        double tv = 0.0;
        for (int g = 0; g < G; ++g) {
          tv += std::abs(src_prof(g, a) / src_tot[static_cast<std::size_t>(a)] -
                         src_prof(g, b) / src_tot[static_cast<std::size_t>(b)]);
        }
        tv *= 0.5;
        if (tv < opt.close_types_tv) result.close_types.push_back({a, b, tv});
      }
    }
    std::sort(result.close_types.begin(), result.close_types.end(),
              [](const GenerativeCloseTypes& u, const GenerativeCloseTypes& v) { return u.tv_distance < v.tv_distance; });
    for (const auto& ct : result.close_types) {
      progress.emit(msg("Close source types: ", source_label(ct.type_a), " and ", source_label(ct.type_b),
                        " have nearly the same expression profile (total variation ", ct.tv_distance,
                        "): two labels of one type, or one type made largely of the other's material; ",
                        "each one's material in the other is treated as contamination"));
    }
  }
  const auto source_owns = [&](int S, int g) {
    const int og = top_type[static_cast<std::size_t>(g)];
    const int og2 = second_type[static_cast<std::size_t>(g)];
    return (og >= 0 && owns_src[static_cast<std::size_t>(S) * n_own + og] != 0) ||
        (og2 >= 0 && owns_src[static_cast<std::size_t>(S) * n_own + og2] != 0);
  };
  const auto target_owns = [&](int T, int g) {
    const int og = top_type[static_cast<std::size_t>(g)];
    const int og2 = second_type[static_cast<std::size_t>(g)];
    return (og >= 0 && owns_type[static_cast<std::size_t>(T) * n_own + og] != 0) ||
        (og2 >= 0 && owns_type[static_cast<std::size_t>(T) * n_own + og2] != 0);
  };

  // Spatial covariates: exposure counts, nearest-type distances, and (with
  // a dose ladder) the rank of the nearest cell of each type.
  if (opt.dose_mode != "marginal" && opt.dose_mode != "joint") {
    throw std::runtime_error("generative: dose_mode must be \"marginal\" or \"joint\"");
  }
  const int ladder_n = static_cast<int>(opt.dose_ladder.size());
  for (int l = 0; l < ladder_n; ++l) {
    const int k = opt.dose_ladder[static_cast<std::size_t>(l)];
    const int prev = l == 0 ? opt.neighbor_k : opt.dose_ladder[static_cast<std::size_t>(l - 1)];
    if (k <= prev) {
      throw std::runtime_error("generative: dose_ladder must ascend and exceed neighbor_k");
    }
  }
  const bool joint_dose = opt.dose_mode == "joint";
  if (opt.induced_share != "cluster" && opt.induced_share != "group") {
    throw std::runtime_error("generative: induced_share must be \"cluster\" or \"group\"");
  }
  const bool share_induced = opt.induced_share == "group";
  if (opt.owned_gene_profile != "zero" && opt.owned_gene_profile != "measured" &&
      opt.owned_gene_profile != "unexposed") {
    throw std::runtime_error("generative: owned_gene_profile must be \"zero\", \"measured\" or \"unexposed\"");
  }
  if (opt.profile_compartment != "outside" && opt.profile_compartment != "whole" &&
      opt.profile_compartment != "fitted") {
    throw std::runtime_error(
        "generative: profile_compartment must be \"outside\", \"whole\" or \"fitted\"");
  }
  if (opt.profile_update != "own_share" && opt.profile_update != "kept_counts") {
    throw std::runtime_error("generative: profile_update must be \"own_share\" or \"kept_counts\"");
  }
  const bool kept_count_profiles = opt.profile_update == "kept_counts";
  // Position of a gene within a column of the count matrix (-1 when absent),
  // for weighting a tallied molecule count by what a round kept of it.
  // Needed only for source profiles rebuilt from kept counts. The entries
  // of a cell are searched by gene where they ascend; otherwise through
  // the ranks of the cell's entries in the order of their genes.
  bool indices_sorted = true;
  for (int c = 0; kept_count_profiles && c < n_cells && indices_sorted; ++c) {
    for (std::int64_t p = counts.begin[c] + 1; p < counts.end[c]; ++p) {
      if (counts.gene[p] <= counts.gene[p - 1]) {
        indices_sorted = false;
        break;
      }
    }
  }
  std::vector<std::int32_t> rank_order;
  if (!indices_sorted) {
    rank_order.resize(static_cast<std::size_t>(counts.n_entries));
    for (int c = 0; c < n_cells; ++c) {
      const auto first = rank_order.begin() + static_cast<std::ptrdiff_t>(counts.offset[c]);
      const auto last = rank_order.begin() + static_cast<std::ptrdiff_t>(counts.offset[c + 1]);
      std::iota(first, last, 0);
      const std::int32_t* genes = counts.gene + counts.begin[c];
      std::sort(first, last, [&](std::int32_t a, std::int32_t b) { return genes[a] < genes[b]; });
    }
  }
  const auto count_position = [&](int c, int g) -> std::int64_t {
    const std::int32_t* genes = counts.gene + counts.begin[c];
    const std::int64_t n = counts.end[c] - counts.begin[c];
    if (indices_sorted) {
      const auto it = std::lower_bound(genes, genes + n, g);
      return (it != genes + n && *it == g) ? counts.offset[c] + (it - genes) : -1;
    }
    const auto first = rank_order.begin() + static_cast<std::ptrdiff_t>(counts.offset[c]);
    const auto last = first + static_cast<std::ptrdiff_t>(n);
    const auto it = std::lower_bound(first, last, g, [&](std::int32_t rank, int gene) { return genes[rank] < gene; });
    return (it != last && genes[*it] == g) ? counts.offset[c] + *it : -1;
  };
  progress.emit("Computed per-cell totals and per-type expression profiles");
  const DenseMatrix exposure_counts =
      cell_neighbor_type_counts(x, y, src_codes, n_src, opt.neighbor_k);
  progress.emit(msg("Counted the cell types among each cell's ", opt.neighbor_k,
                    " nearest neighbors (exposure)"));
  if (opt.alpha_prior_strength < 0.0 || !(opt.alpha_strength_start > 0.0) ||
      !(opt.alpha_strength_min > 0.0) || opt.alpha_strength_max < opt.alpha_strength_min) {
    throw std::runtime_error("generative: alpha_prior_strength must be non-negative (0 to estimate it), "
                             "alpha_strength_start and alpha_strength_min positive, "
                             "alpha_strength_max at least alpha_strength_min");
  }
  const DenseMatrix nearest_dist = cell_nearest_type_distance(x, y, src_codes, n_src);
  // the distance to the nearest cell of every target type, for the bordering source cells
  const DenseMatrix nearest_dist_target = grouped ? cell_nearest_type_distance(x, y, type_codes, n_types)
                                                  : DenseMatrix(1, 1, 0.0);
  const auto nearest_target = [&](int c, int T) { return grouped ? nearest_dist_target(c, T) : nearest_dist(c, T); };
  progress.emit("Computed each cell's distance to the nearest cell of every type");
  const DenseMatrix nearest_rank = ladder_n > 0
      ? cell_nearest_type_rank(x, y, src_codes, n_src,
                               opt.dose_ladder[static_cast<std::size_t>(ladder_n - 1)])
      : DenseMatrix(1, 1, 0.0);
  if (ladder_n > 0) {
    progress.emit(msg("Ranked the nearest cell of every type among each cell's ",
                      opt.dose_ladder[static_cast<std::size_t>(ladder_n - 1)],
                      " nearest neighbors (dose ladder)"));
  }

  // Cells of each type, and of each source group, in column order.
  std::vector<std::vector<int>> type_cols(static_cast<std::size_t>(n_types));
  std::vector<std::vector<int>> src_cols(static_cast<std::size_t>(n_src));
  for (int c = 0; c < n_cells; ++c) {
    const int t = type_codes[static_cast<std::size_t>(c)];
    if (t >= 0) type_cols[static_cast<std::size_t>(t)].push_back(c);
    const int sg = src_codes[static_cast<std::size_t>(c)];
    if (sg >= 0) src_cols[static_cast<std::size_t>(sg)].push_back(c);
  }

  // ---- molecule-derived preparation ----------------------------------------
  // Per-cell gene counts of the molecules outside nuclei (for interface-local
  // transfer profiles) and per-type expression-program initializations from
  // factor-labeled molecules. Without a molecule table, whole-cell counts and
  // pseudobulk programs serve. The per-cell counts are only ever summed over
  // subsets of cells, so they are held by cell as (gene, count) entries.
  RunMoleculeTally tally;
  TallyView cyto;
  // The molecules inside nuclei, tallied apart only when the profile mixes
  // the two compartments (profile_compartment "fitted" with a flagged run).
  TallyView nucl;
  bool split_compartments = false;
  const bool have_molecules = !molecules_parquet.empty();
  const bool explicit_programs = !programs_flat.empty();
  if (explicit_programs) {
    if (programs_flat.size() != program_type.size() * static_cast<std::size_t>(G)) {
      throw std::runtime_error("generative: programs_flat does not match program_type x genes");
    }
  }
  // Program source: explicit programs override the mode; "factors" needs a
  // molecule table and otherwise falls back to pseudobulk.
  const bool factor_programs = !explicit_programs && have_molecules &&
      opt.init_mode == "factors";
  const bool cluster_programs = !explicit_programs && opt.init_mode == "clusters";
  std::vector<DenseMatrix> program_init(static_cast<std::size_t>(n_types));
  result.whole_cell_profiles = true;
  std::vector<int> alignment = factor_to_type;
  if (have_molecules) {
    const auto cells_table = read_parquet(cells_parquet);
    const auto run_cell_ids = extract_string_column(*cells_table, "cell_id");
    std::vector<int> run_cell_idx;
    if (table_has_column(*cells_table, "cell_idx")) {
      run_cell_idx = extract_int_column(*cells_table, "cell_idx");
    } else {
      run_cell_idx.resize(run_cell_ids.size());
      for (std::size_t i = 0; i < run_cell_ids.size(); ++i) {
        run_cell_idx[i] = static_cast<int>(i);
      }
    }
    std::unordered_map<std::string, int> col_of_id;
    col_of_id.reserve(cell_ids.size() * 2);
    for (int c = 0; c < n_cells; ++c) col_of_id[cell_ids[static_cast<std::size_t>(c)]] = c;
    int max_run_idx = 0;
    for (const int i : run_cell_idx) max_run_idx = std::max(max_run_idx, i);
    std::vector<int> col_of_run(static_cast<std::size_t>(max_run_idx + 1), -1);
    std::size_t n_matched = 0;
    for (std::size_t i = 0; i < run_cell_ids.size(); ++i) {
      const auto it = col_of_id.find(run_cell_ids[i]);
      if (it != col_of_id.end()) {
        col_of_run[static_cast<std::size_t>(run_cell_idx[i])] = it->second;
        ++n_matched;
      }
    }
    progress.emit(msg("Read the run's cell table: ", run_cell_ids.size(), " cells, ",
                      n_matched, " matched to count-matrix columns"));

    // One pass over the row groups of the molecule file gives everything
    // needed: the per-cell gene counts outside (and inside) nuclei, the
    // per-factor global gene profiles (for alignment), the per-(type, factor)
    // gene profiles (for program initializations), and per-type factor shares.
    tally = tally_run_molecules(
        molecules_parquet, col_of_run, n_cells, type_codes, n_types, G,
        opt.profile_compartment == "whole" ? MoleculeCompartments::Whole
            : opt.profile_compartment == "fitted" ? MoleculeCompartments::Split
                                                  : MoleculeCompartments::Outside,
        std::max(1, opt.num_threads), counts.n_entries);
    const bool has_nucleus = tally.has_nucleus;
    const bool count_all = !has_nucleus || opt.profile_compartment == "whole";
    split_compartments = has_nucleus && opt.profile_compartment == "fitted";
    result.whole_cell_profiles = count_all;
    const int n_factors = tally.n_factors;
    const auto& factor_gene = tally.factor_gene;
    const auto& type_factor_gene = tally.type_factor_gene;
    const auto& type_factor_share = tally.type_factor_share;
    cyto = TallyView{tally.outside.begin.data(), tally.outside.end.data(), tally.outside.gene.data(),
                     tally.outside.count.data(), nullptr};
    nucl = TallyView{tally.inside.begin.data(), tally.inside.end.data(), tally.inside.gene.data(),
                     tally.inside.count.data(), nullptr};
    progress.emit(msg("Read the molecule table by row groups: ", tally.n_molecules, " molecules, ",
                      count_of(n_factors, "factor"),
                      has_nucleus ? "" : ", no nucleus-overlap flag"));
    progress.emit(msg("Tallied factor-labeled molecules and ",
                      count_all ? "whole-cell counts"
                                : split_compartments ? "counts inside and outside nuclei"
                                                     : "cytoplasmic counts (molecules outside nuclei)",
                      ": ", tally.molecules_outside + tally.molecules_inside, " molecules in ",
                      tally.outside.n_entries(), " nonzero cell-gene entries outside nuclei"));

    // Factor-to-type alignment: supplied, or derived by cosine similarity of
    // square-root profiles with a required margin over the second-best type.
    if (alignment.empty() && factor_programs) {
      alignment.assign(static_cast<std::size_t>(n_factors), -1);
      for (int k = 0; k < n_factors; ++k) {
        double total = 0.0;
        for (int g = 0; g < G; ++g) total += factor_gene[static_cast<std::size_t>(k)][static_cast<std::size_t>(g)];
        if (total < opt.program_min_molecules) continue;
        std::vector<double> fk(static_cast<std::size_t>(G));
        double fk_norm = 0.0;
        for (int g = 0; g < G; ++g) {
          fk[static_cast<std::size_t>(g)] = std::sqrt(
              factor_gene[static_cast<std::size_t>(k)][static_cast<std::size_t>(g)] / total);
          fk_norm += fk[static_cast<std::size_t>(g)] * fk[static_cast<std::size_t>(g)];
        }
        fk_norm = std::sqrt(std::max(fk_norm, 1e-12));
        double best = -1.0;
        double second = -1.0;
        int best_t = -1;
        for (int t = 0; t < n_types; ++t) {
          double dot = 0.0;
          double tn = 0.0;
          double tsum = 0.0;
          for (int g = 0; g < G; ++g) tsum += profiles_cpm(g, t);
          for (int g = 0; g < G; ++g) {
            const double tv = std::sqrt(profiles_cpm(g, t) / std::max(tsum, 1.0));
            dot += fk[static_cast<std::size_t>(g)] * tv;
            tn += tv * tv;
          }
          const double cosv = dot / (fk_norm * std::sqrt(std::max(tn, 1e-12)));
          if (cosv > best) {
            second = best;
            best = cosv;
            best_t = t;
          } else if (cosv > second) {
            second = cosv;
          }
        }
        if (best >= opt.align_min_cosine && best >= opt.align_margin * std::max(second, 1e-9)) {
          alignment[static_cast<std::size_t>(k)] = best_t;
        }
      }
    }
    result.factor_alignment = alignment;
    if (factor_programs) {
      int n_aligned = 0;
      for (const int t : alignment) n_aligned += t >= 0 ? 1 : 0;
      progress.emit(msg(factor_to_type.empty() ? "Derived" : "Using the supplied",
                        " factor-to-type alignment: ", n_aligned, " of ", alignment.size(),
                        " factors aligned to a type"));
    }

    // Program initializations: the type's aligned factors plus unaligned
    // factors carrying at least program_share_min of the type's molecules;
    // pseudobulk fallback when none qualify.
    for (int t = 0; factor_programs && t < n_types; ++t) {
      double type_total = 0.0;
      for (int k = 0; k < n_factors; ++k) type_total += type_factor_share(t, k);
      std::vector<int> own;
      for (int k = 0; k < n_factors; ++k) {
        const bool aligned_here =
            k < static_cast<int>(alignment.size()) && alignment[static_cast<std::size_t>(k)] == t;
        const bool unaligned = k >= static_cast<int>(alignment.size()) ||
            alignment[static_cast<std::size_t>(k)] == -1;
        const double share = type_factor_share(t, k) / std::max(type_total, 1.0);
        if (aligned_here || (unaligned && share >= opt.program_share_min)) own.push_back(k);
      }
      std::vector<std::vector<double>> progs;
      for (const int k : own) {
        double s = 0.0;
        for (int g = 0; g < G; ++g) s += type_factor_gene[static_cast<std::size_t>(t)](k, g);
        if (s < opt.program_min_molecules) continue;
        std::vector<double> prog(static_cast<std::size_t>(G));
        for (int g = 0; g < G; ++g) prog[static_cast<std::size_t>(g)] = type_factor_gene[static_cast<std::size_t>(t)](k, g) / s;
        progs.push_back(std::move(prog));
      }
      if (progs.empty()) {
        std::vector<double> prog(static_cast<std::size_t>(G));
        double s = 0.0;
        for (int g = 0; g < G; ++g) s += profiles_cpm(g, t);
        for (int g = 0; g < G; ++g) prog[static_cast<std::size_t>(g)] = profiles_cpm(g, t) / std::max(s, 1.0);
        progs.push_back(std::move(prog));
      }
      DenseMatrix F(static_cast<int>(progs.size()), G, 0.0);
      for (std::size_t k = 0; k < progs.size(); ++k) {
        for (int g = 0; g < G; ++g) F(static_cast<int>(k), g) = progs[k][static_cast<std::size_t>(g)];
      }
      program_init[static_cast<std::size_t>(t)] = std::move(F);
    }
  } else {
    // No molecule table: whole-cell counts serve as the transfer profiles,
    // read where the count matrix holds them.
    cyto = TallyView{counts.begin, counts.end, counts.gene, counts.whole, counts.values};
    tally.inside.begin.assign(static_cast<std::size_t>(n_cells), 0);
    nucl = TallyView{tally.inside.begin.data(), tally.inside.begin.data(), nullptr, nullptr, nullptr};
  }
  if (explicit_programs) {
    for (int t = 0; t < n_types; ++t) {
      std::vector<int> rows;
      for (std::size_t r = 0; r < program_type.size(); ++r) {
        if (program_type[r] == t) rows.push_back(static_cast<int>(r));
      }
      if (rows.empty()) continue;
      DenseMatrix F(static_cast<int>(rows.size()), G, 0.0);
      for (std::size_t k = 0; k < rows.size(); ++k) {
        double sum = 0.0;
        for (int g = 0; g < G; ++g) {
          const double v = std::max(
              programs_flat[static_cast<std::size_t>(rows[k]) * G + g], 0.0);
          F(static_cast<int>(k), g) = v;
          sum += v;
        }
        for (int g = 0; g < G; ++g) F(static_cast<int>(k), g) /= std::max(sum, 1e-12);
      }
      program_init[static_cast<std::size_t>(t)] = std::move(F);
    }
  }
  // Any type still without programs (pseudobulk mode, "factors" without a
  // molecule table, explicit programs omitting a type, or a type whose
  // factor programs were all too small): one pooled profile. The "clusters"
  // mode replaces this per type inside the fit, where the dose weights are
  // available.
  for (int t = 0; t < n_types; ++t) {
    if (program_init[static_cast<std::size_t>(t)].rows() > 0) continue;
    DenseMatrix F(1, G, 0.0);
    double sum = 0.0;
    for (int g = 0; g < G; ++g) sum += profiles_cpm(g, t);
    for (int g = 0; g < G; ++g) F(0, g) = profiles_cpm(g, t) / std::max(sum, 1.0);
    program_init[static_cast<std::size_t>(t)] = std::move(F);
  }
  {
    int n_init = 0;
    for (const auto& F : program_init) n_init += F.rows();
    progress.emit(msg("Initialized ", count_of(n_init, "expression program"), " over ",
                      count_of(n_types, "type"), " (",
                      explicit_programs ? "explicit programs"
                          : factor_programs ? "factor-labeled molecules"
                          : cluster_programs
                          ? "pooled profiles; clustered programs are derived per type"
                          : "pooled profiles",
                      ")"));
  }

  // Interface-local raw profile of source S toward target type T: the
  // tallied molecules of the S cells within near_um of the nearest T cell,
  // widening to 100 um and then all S cells while the cells hold fewer than
  // near_min_molecules. Both tallies (outside nuclei; inside, when kept
  // apart) are summed over the same cells. A weight per count position,
  // when given, multiplies each cell-gene count (the share a round kept).
  const auto near_sums = [&](int S, int T, const std::vector<double>* weight,
                             std::vector<double>& sum_out, std::vector<double>& sum_in,
                             double& tot_out, double& tot_in) {
    const double radii[3] = {opt.near_um, 100.0, std::numeric_limits<double>::infinity()};
    for (const double r : radii) {
      sum_out.assign(static_cast<std::size_t>(G), 0.0);
      sum_in.assign(static_cast<std::size_t>(G), 0.0);
      tot_out = 0.0;
      tot_in = 0.0;
      for (const int c : src_cols[static_cast<std::size_t>(S)]) {
        const double d = nearest_target(c, T);
        if (!(d <= r)) continue;
        for (std::int64_t e = cyto.begin[c]; e < cyto.end[c]; ++e) {
          const int g = cyto.gene[e];
          const float v = cyto.at(e);
          double w = 1.0;
          if (weight) {
            const std::int64_t pos = count_position(c, g);
            if (pos >= 0) w = (*weight)[static_cast<std::size_t>(pos)];
          }
          sum_out[static_cast<std::size_t>(g)] += v * w;
          tot_out += v * w;
        }
        for (std::int64_t e = nucl.begin[c]; e < nucl.end[c]; ++e) {
          const int g = nucl.gene[e];
          const float v = nucl.at(e);
          double w = 1.0;
          if (weight) {
            const std::int64_t pos = count_position(c, g);
            if (pos >= 0) w = (*weight)[static_cast<std::size_t>(pos)];
          }
          sum_in[static_cast<std::size_t>(g)] += v * w;
          tot_in += v * w;
        }
      }
      if (tot_out + tot_in >= opt.near_min_molecules || std::isinf(r)) return;
    }
  };
  // The pair profiles: the outside-nuclei (or whole-cell) profile, mixed with
  // the inside-nuclei profile at the source type's nuclear share when the
  // compartments are kept apart.
  std::vector<std::vector<double>> psi_raw(pairs.size());
  std::vector<double> type_nuclear_share(static_cast<std::size_t>(n_src), 0.0);
  std::vector<double> pair_nuclear_share(pairs.size(), 0.0);
  std::vector<std::vector<double>> raw_out(pairs.size()), raw_in(pairs.size());
  std::vector<double> raw_tot_out(pairs.size(), 0.0), raw_tot_in(pairs.size(), 0.0);
  const auto build_profiles = [&](const std::vector<double>* weight) {
    for (std::size_t j = 0; j < pairs.size(); ++j) {
      near_sums(pairs[j].source_type, pairs[j].target_type, weight, raw_out[j], raw_in[j],
                raw_tot_out[j], raw_tot_in[j]);
      if (progress.due()) {
        progress.emit(msg("Interface-local source profiles: pair ", j + 1, "/", pairs.size()));
      }
      auto& prof = psi_raw[j];
      prof.assign(static_cast<std::size_t>(G), 0.0);
      const double pi = split_compartments ? type_nuclear_share[static_cast<std::size_t>(pairs[j].source_type)] : 0.0;
      pair_nuclear_share[j] = pi;
      for (int g = 0; g < G; ++g) {
        prof[static_cast<std::size_t>(g)] = pi * raw_in[j][static_cast<std::size_t>(g)] / std::max(raw_tot_in[j], 1.0) +
            (1.0 - pi) * raw_out[j][static_cast<std::size_t>(g)] / std::max(raw_tot_out[j], 1.0);
      }
      if (opt.owned_gene_profile == "unexposed") {
        // the genes the target's group owns take the level of the source's
        // cells with no cell of that group among their nearest neighbors
        // (all the source's cells when those hold too few molecules), scaled
        // so that the two profiles agree in total over the other genes
        const int tg = group_of_type[static_cast<std::size_t>(pairs[j].target_type)];
        const int tT = pairs[j].target_type;
        std::vector<double> far_out(static_cast<std::size_t>(G), 0.0), far_in(static_cast<std::size_t>(G), 0.0);
        double ftot_out = 0.0, ftot_in = 0.0;
        for (const bool only_unexposed : {true, false}) {
          std::fill(far_out.begin(), far_out.end(), 0.0);
          std::fill(far_in.begin(), far_in.end(), 0.0);
          ftot_out = ftot_in = 0.0;
          for (const int c : src_cols[static_cast<std::size_t>(pairs[j].source_type)]) {
            if (only_unexposed && exposure_counts(c, tg) > 0.0) continue;
            for (std::int64_t e = cyto.begin[c]; e < cyto.end[c]; ++e) {
              const int g = cyto.gene[e];
              const float v = cyto.at(e);
              double w = 1.0;
              if (weight) {
                const std::int64_t pos = count_position(c, g);
                if (pos >= 0) w = (*weight)[static_cast<std::size_t>(pos)];
              }
              far_out[static_cast<std::size_t>(g)] += v * w;
              ftot_out += v * w;
            }
            for (std::int64_t e = nucl.begin[c]; e < nucl.end[c]; ++e) {
              const int g = nucl.gene[e];
              const float v = nucl.at(e);
              double w = 1.0;
              if (weight) {
                const std::int64_t pos = count_position(c, g);
                if (pos >= 0) w = (*weight)[static_cast<std::size_t>(pos)];
              }
              far_in[static_cast<std::size_t>(g)] += v * w;
              ftot_in += v * w;
            }
          }
          if (ftot_out + ftot_in >= opt.near_min_molecules) break;
        }
        double sum_prof = 0.0, sum_far = 0.0;
        std::vector<double> far(static_cast<std::size_t>(G), 0.0);
        for (int g = 0; g < G; ++g) {
          far[static_cast<std::size_t>(g)] = pi * far_in[static_cast<std::size_t>(g)] / std::max(ftot_in, 1.0) +
              (1.0 - pi) * far_out[static_cast<std::size_t>(g)] / std::max(ftot_out, 1.0);
          if (target_owns(tT, g)) continue;
          sum_prof += prof[static_cast<std::size_t>(g)];
          sum_far += far[static_cast<std::size_t>(g)];
        }
        const double scale = sum_far > 0.0 ? sum_prof / sum_far : 0.0;
        for (int g = 0; g < G; ++g) {
          if (target_owns(tT, g)) {
            prof[static_cast<std::size_t>(g)] = scale * far[static_cast<std::size_t>(g)];
          }
        }
      }
    }
  };
  build_profiles(nullptr);
  progress.emit(msg("Computed interface-local source profiles for ",
                    count_of(pairs.size(), "pair")));

  // One nuclear share per source type: the mix of the inside and outside
  // profiles that best predicts, over the type's pairs, the excess of the
  // source-owned genes in the target cells, with the weights of the
  // induced-expression screen and the same allowance for genes that are
  // disproportionate under either single profile (candidate responses of
  // the target, left out). The amount of each pair is free; the share is
  // searched on a grid of 0.05. pair_data fills, for one pair, the excess
  // of each gene over the unexposed cells' rate, the part of its variance
  // that does not depend on the fitted amount, and the source-owned gene
  // set; it returns false for a pair without enough cells.
  const auto estimate_shares = [&](const std::function<bool(std::size_t, std::vector<double>&, std::vector<double>&,
                                                            std::vector<int>&)>& pair_data,
                                   const std::string& what) {
    constexpr int kGrid = 20;
    std::vector<std::vector<double>> objective(static_cast<std::size_t>(n_src),
                                               std::vector<double>(kGrid + 1, 0.0));
    std::vector<int> contributing(static_cast<std::size_t>(n_src), 0);
    std::vector<double> excess(static_cast<std::size_t>(G)), base_var(static_cast<std::size_t>(G));
    std::vector<int> gset;
    for (std::size_t j = 0; j < pairs.size(); ++j) {
      const int S = pairs[j].source_type;
      std::fill(excess.begin(), excess.end(), 0.0);
      std::fill(base_var.begin(), base_var.end(), 0.0);
      gset.clear();
      if (!pair_data(j, excess, base_var, gset)) continue;
      if (gset.size() < 2) continue;
      std::vector<double> p_out(static_cast<std::size_t>(G)), p_in(static_cast<std::size_t>(G)), p_whole(static_cast<std::size_t>(G));
      for (int g = 0; g < G; ++g) {
        p_out[static_cast<std::size_t>(g)] = raw_out[j][static_cast<std::size_t>(g)] / std::max(raw_tot_out[j], 1.0);
        p_in[static_cast<std::size_t>(g)] = raw_in[j][static_cast<std::size_t>(g)] / std::max(raw_tot_in[j], 1.0);
        p_whole[static_cast<std::size_t>(g)] = (raw_out[j][static_cast<std::size_t>(g)] + raw_in[j][static_cast<std::size_t>(g)]) /
            std::max(raw_tot_out[j] + raw_tot_in[j], 1.0);
      }
      // the screen's proportional fit of one profile; flags the genes it finds disproportionate
      const auto single_fit = [&](const std::vector<double>& prof, std::vector<char>& flag) {
        double sum_excess = 0.0, sum_p = 0.0;
        for (const int g : gset) {
          sum_excess += excess[static_cast<std::size_t>(g)];
          sum_p += prof[static_cast<std::size_t>(g)];
        }
        double slope = std::max(sum_excess / std::max(sum_p, 1e-12), 0.0);
        for (int iter = 0; iter < 10; ++iter) {
          double num = 0.0, den = 0.0;
          for (const int g : gset) {
            const double pr = prof[static_cast<std::size_t>(g)];
            const double vr = base_var[static_cast<std::size_t>(g)] + slope * pr + 1.0;
            num += excess[static_cast<std::size_t>(g)] * pr / vr;
            den += pr * pr / vr;
          }
          slope = std::max(num / std::max(den, 1e-12), 0.0);
        }
        for (const int g : gset) {
          const double expected = slope * prof[static_cast<std::size_t>(g)];
          const double var = excess[static_cast<std::size_t>(g)] + base_var[static_cast<std::size_t>(g)] + 1.0;
          const double z = (excess[static_cast<std::size_t>(g)] - expected) /
              std::sqrt(var + (opt.profile_cv * expected) * (opt.profile_cv * expected));
          if (z > opt.induced_z && excess[static_cast<std::size_t>(g)] > opt.induced_min_excess) flag[static_cast<std::size_t>(g)] = 1;
        }
        return slope;
      };
      std::vector<char> flag_out(static_cast<std::size_t>(G), 0), flag_whole(static_cast<std::size_t>(G), 0);
      single_fit(p_out, flag_out);
      const double slope_whole = single_fit(p_whole, flag_whole);
      std::vector<double> weight(static_cast<std::size_t>(G), 0.0);
      int n_used = 0;
      for (const int g : gset) {
        if (flag_out[static_cast<std::size_t>(g)] && flag_whole[static_cast<std::size_t>(g)]) continue;
        weight[static_cast<std::size_t>(g)] = 1.0 / (base_var[static_cast<std::size_t>(g)] +
                                                  slope_whole * p_whole[static_cast<std::size_t>(g)] + 1.0);
        ++n_used;
      }
      if (n_used < 2) continue;
      for (int k = 0; k <= kGrid; ++k) {
        const double pi = static_cast<double>(k) / kGrid;
        double num = 0.0, den = 0.0;
        for (const int g : gset) {
          const double w = weight[static_cast<std::size_t>(g)];
          if (w == 0.0) continue;
          const double xg = pi * p_in[static_cast<std::size_t>(g)] + (1.0 - pi) * p_out[static_cast<std::size_t>(g)];
          num += w * xg * excess[static_cast<std::size_t>(g)];
          den += w * xg * xg;
        }
        const double amount = std::max(num / std::max(den, 1e-300), 0.0);
        double obj = 0.0;
        for (const int g : gset) {
          const double w = weight[static_cast<std::size_t>(g)];
          if (w == 0.0) continue;
          const double xg = pi * p_in[static_cast<std::size_t>(g)] + (1.0 - pi) * p_out[static_cast<std::size_t>(g)];
          const double r = excess[static_cast<std::size_t>(g)] - amount * xg;
          obj += w * r * r;
        }
        objective[static_cast<std::size_t>(S)][static_cast<std::size_t>(k)] += obj;
      }
      ++contributing[static_cast<std::size_t>(S)];
    }
    std::ostringstream shares;
    for (int S = 0; S < n_src; ++S) {
      if (contributing[static_cast<std::size_t>(S)] == 0) continue;
      const auto& o = objective[static_cast<std::size_t>(S)];
      const int best = static_cast<int>(std::min_element(o.begin(), o.end()) - o.begin());
      type_nuclear_share[static_cast<std::size_t>(S)] = static_cast<double>(best) / kGrid;
      shares << (shares.tellp() > 0 ? ", " : "") << source_label(S) << " "
             << type_nuclear_share[static_cast<std::size_t>(S)] << " (" << contributing[static_cast<std::size_t>(S)] << " pairs)";
    }
    progress.emit(msg(what, shares.str()));
  };
  // Whether a pair has enough exposed and unexposed target cells for the
  // share estimate, and the source-owned genes.
  const auto share_pair_cells = [&](std::size_t j, int& n_exp, int& n_un) {
    n_exp = 0;
    n_un = 0;
    for (const int c : type_cols[static_cast<std::size_t>(pairs[j].target_type)]) {
      (exposure_counts(c, pairs[j].source_type) > 0.0 ? n_exp : n_un) += 1;
    }
    return n_exp >= 50 && n_un >= 50;
  };
  const auto source_owned = [&](int S, std::vector<int>& gset) {
    for (int g = 0; g < G; ++g) {
      if (source_owns(S, g)) gset.push_back(g);
    }
  };
  if (split_compartments) {
    estimate_shares(
        [&](std::size_t j, std::vector<double>& excess, std::vector<double>& base_var, std::vector<int>& gset) {
          int n_exp = 0, n_un = 0;
          if (!share_pair_cells(j, n_exp, n_un)) return false;
          const int S = pairs[j].source_type;
          const int T = pairs[j].target_type;
          std::vector<double> c_exp(static_cast<std::size_t>(G), 0.0), c_un(static_cast<std::size_t>(G), 0.0);
          double t_exp = 0.0, t_un = 0.0;
          for (const int c : type_cols[static_cast<std::size_t>(T)]) {
            const bool exposed = exposure_counts(c, S) > 0.0;
            auto& acc = exposed ? c_exp : c_un;
            double tc = 0.0;
            for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
              acc[static_cast<std::size_t>(counts.gene[p])] += counts.value(p);
              tc += counts.value(p);
            }
            (exposed ? t_exp : t_un) += tc;
          }
          const double ratio = t_exp / std::max(t_un, 1.0);
          source_owned(S, gset);
          gset.erase(std::remove_if(gset.begin(), gset.end(), [&](int g) { return target_owns(T, g); }), gset.end());
          for (const int g : gset) {
            excess[static_cast<std::size_t>(g)] = c_exp[static_cast<std::size_t>(g)] - c_un[static_cast<std::size_t>(g)] * ratio;
            base_var[static_cast<std::size_t>(g)] = ratio * c_un[static_cast<std::size_t>(g)] + ratio * ratio * c_un[static_cast<std::size_t>(g)];
          }
          return true;
        },
        "Nuclear share of the source profiles, fitted per source type: ");
    build_profiles(nullptr);
  }

  // The tallies have served, unless the source profiles are rebuilt from the
  // kept counts between the rounds.
  if (!kept_count_profiles) {
    tally = RunMoleculeTally();
    cyto = TallyView();
    nucl = TallyView();
  }

  // Target types fitted in each outer round (those with pairs and cells),
  // for reporting progress through the rounds.
  int n_blocks = 0;
  for (int T = 0; T < n_types; ++T) {
    if (type_cols[static_cast<std::size_t>(T)].empty()) continue;
    if (std::any_of(pairs.begin(), pairs.end(),
                    [T](const GenerativePairSpec& p) { return p.target_type == T; })) {
      ++n_blocks;
    }
  }
  int block = 0;

  // Per-gene own-expression fraction of each source group (its types'
  // molecules pooled), from the previous outer round, used to decontaminate
  // the source profiles.
  std::vector<std::vector<double>> own_frac(static_cast<std::size_t>(n_src));
  // Per count position, the share the previous round kept (own, induced and
  // floor), for source profiles rebuilt from kept counts.
  std::vector<double> kept_frac;
  if (kept_count_profiles) kept_frac.assign(static_cast<std::size_t>(counts.n_entries), 1.0);
  // The removal of every entry, at its position among the entries taken cell
  // after cell. Each round writes the entries of the types it fits.
  result.removed.assign(static_cast<std::size_t>(counts.n_entries), 0.0);
  result.removed_without_retention.assign(static_cast<std::size_t>(counts.n_entries), 0.0);
  // Per (source group, target group): the genes the screen selected in any
  // target of the group so far, shared with its other targets.
  std::unordered_map<long long, std::vector<char>> group_selected;
  const auto group_key = [&](int S, int T) {
    return static_cast<long long>(S) * static_cast<long long>(std::max(n_types, 1)) +
        static_cast<long long>(group_of_type[static_cast<std::size_t>(T)]);
  };

  for (int round = 0; round < opt.outer_rounds; ++round) {
    const bool last_round = round == opt.outer_rounds - 1;
    std::vector<std::vector<double>> own_num_new(static_cast<std::size_t>(n_types)), own_den_new(static_cast<std::size_t>(n_types));

    for (int T = 0; T < n_types; ++T) {
      // Pairs into this target type.
      std::vector<PairState> plist;
      for (std::size_t j = 0; j < pairs.size(); ++j) {
        if (pairs[j].target_type == T) {
          PairState ps;
          ps.pair_index = static_cast<int>(j);
          ps.spec = &pairs[j];
          plist.push_back(std::move(ps));
        }
      }
      if (plist.empty() || type_cols[static_cast<std::size_t>(T)].empty()) continue;

      // The block of this type's cells: their rows and a row pointer over
      // their entries, which stay where the counts hold them.
      TypeBlock blk;
      blk.counts = &counts;
      blk.cols = type_cols[static_cast<std::size_t>(T)];
      const int n = static_cast<int>(blk.cols.size());
      blk.rowptr.assign(static_cast<std::size_t>(n + 1), 0);
      std::int64_t nnz = 0;
      blk.totals.assign(static_cast<std::size_t>(n), 0.0);
      for (int i = 0; i < n; ++i) {
        const int c = blk.cols[static_cast<std::size_t>(i)];
        for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
          blk.totals[static_cast<std::size_t>(i)] += counts.value(p);
        }
        nnz += counts.end[c] - counts.begin[c];
        blk.rowptr[static_cast<std::size_t>(i + 1)] = nnz;
      }
      const std::vector<int> chunks = row_chunks(blk.rowptr, n);

      const int S_n = static_cast<int>(plist.size());
      ++block;
      const std::string block_label =
          msg("round ", round + 1, "/", opt.outer_rounds, ", target ", type_label(T), " (",
              block, "/", n_blocks * opt.outer_rounds, ")");
      progress.emit(msg("Fitting ", block_label, ": ", count_of(n, "cell"), ", ",
                        count_of(S_n, "source"), ", ", nnz, " nonzero counts"));
      if (S_n > kMaxComponents || program_init[static_cast<std::size_t>(T)].rows() > kMaxComponents) {
        throw std::runtime_error("generative: more than " + std::to_string(kMaxComponents) +
                                 " sources or programs per type");
      }

      // Decontaminated transfer profiles, zeroed on target-owned genes; a
      // profile given with the pair replaces the measured one and its
      // between-round correction.
      for (auto& ps : plist) {
        const bool given = !ps.spec->profile.empty();
        if (given && ps.spec->profile.size() != static_cast<std::size_t>(G)) {
          throw std::runtime_error("generative: a pair's profile must hold one share per gene");
        }
        ps.psi = given ? ps.spec->profile : psi_raw[static_cast<std::size_t>(ps.pair_index)];
        if (given) {
          double s = 0.0;
          for (auto& v : ps.psi) {
            v = std::max(v, 0.0);
            s += v;
          }
          for (auto& v : ps.psi) v /= std::max(s, 1e-12);
        }
        const auto& of = own_frac[static_cast<std::size_t>(ps.spec->source_type)];
        if (!given && !kept_count_profiles && !of.empty()) {
          double s = 0.0;
          for (int g = 0; g < G; ++g) {
            ps.psi[static_cast<std::size_t>(g)] *= of[static_cast<std::size_t>(g)];
            s += ps.psi[static_cast<std::size_t>(g)];
          }
          for (auto& v : ps.psi) v /= std::max(s, 1e-12);
        }
        if (opt.owned_gene_profile == "zero") {
          for (int g = 0; g < G; ++g) {
            if (target_owns(T, g)) {
              ps.psi[static_cast<std::size_t>(g)] = 0.0;
            }
          }
        }
      }

      // Exposure and target-cell rows per pair (all target cells of the type).
      for (auto& ps : plist) {
        ps.rows.resize(static_cast<std::size_t>(n));
        ps.exposure.resize(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
          ps.rows[static_cast<std::size_t>(i)] = i;
          ps.exposure[static_cast<std::size_t>(i)] = ps.spec->exposure.empty()
              ? exposure_counts(blk.cols[static_cast<std::size_t>(i)], ps.spec->source_type)
              : ps.spec->exposure[static_cast<std::size_t>(i)];
        }
        ps.guide = ps.spec->guide.empty() ? ps.spec->pool : ps.spec->guide;
        ps.share_guide = 0.0;
        for (const int g : ps.guide) ps.share_guide += ps.psi[static_cast<std::size_t>(g)];
      }

      // Ordered dose covariate per pair: the exposure count for exposed
      // cells; with a ladder, unexposed cells are placed by how many nearest
      // neighbors must be inspected before a source cell appears, deepest
      // stratum first, so contamination is monotone along the axis.
      for (auto& ps : plist) {
        ps.stratum.resize(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
          const double e = ps.exposure[static_cast<std::size_t>(i)];
          if (ladder_n == 0) {
            ps.stratum[static_cast<std::size_t>(i)] = e;
            continue;
          }
          if (e > 0.0) {
            ps.stratum[static_cast<std::size_t>(i)] = ladder_n + e;
            continue;
          }
          const double r = nearest_rank(blk.cols[static_cast<std::size_t>(i)], ps.spec->source_type);
          int d = ladder_n;
          for (int l = 0; l < ladder_n; ++l) {
            if (r <= opt.dose_ladder[static_cast<std::size_t>(l)]) {
              d = l;
              break;
            }
          }
          ps.stratum[static_cast<std::size_t>(i)] = d == ladder_n ? 0.0 : static_cast<double>(ladder_n - d);
        }
      }
      if (opt.permute_covariates_seed != 0) {
        std::vector<int> perm(static_cast<std::size_t>(n));
        std::iota(perm.begin(), perm.end(), 0);
        std::mt19937 rng(opt.permute_covariates_seed + static_cast<unsigned int>(T));
        std::shuffle(perm.begin(), perm.end(), rng);
        for (auto& ps : plist) {
          const auto e = ps.exposure;
          const auto s = ps.stratum;
          for (int i = 0; i < n; ++i) {
            ps.exposure[static_cast<std::size_t>(i)] = e[static_cast<std::size_t>(perm[static_cast<std::size_t>(i)])];
            ps.stratum[static_cast<std::size_t>(i)] = s[static_cast<std::size_t>(perm[static_cast<std::size_t>(i)])];
          }
        }
      }

      // Guide-gene content per row, from the counts.
      const auto row_guide_content = [&](const std::vector<int>& guide) {
        std::vector<char> in_guide(static_cast<std::size_t>(G), 0);
        for (const int g : guide) in_guide[static_cast<std::size_t>(g)] = 1;
        std::vector<double> row_guide(static_cast<std::size_t>(n), 0.0);
        run_chunks(pool, chunks, [&](int begin, int end, int) {
          for (int i = begin; i < end; ++i) {
            double s = 0.0;
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              if (in_guide[static_cast<std::size_t>(counts.gene[src + p])]) {
                s += counts.value(src + p);
              }
            }
            row_guide[static_cast<std::size_t>(i)] = s;
          }
        });
        return row_guide;
      };

      // Reference stratum of a sorted level list with per-level molecule
      // weights: without a ladder, the unexposed stratum (which must be
      // present); with one, the deepest stratum at which the accumulated
      // molecules reach the reference minimum - the audit's rule - and, when
      // the unexposed strata together fall short of it, the last unexposed
      // stratum (all of them pooled, as without a ladder).
      const auto reference_index = [&](const std::vector<double>& levels,
                                       const std::vector<double>& weight) -> int {
        if (levels.empty()) return -1;
        if (ladder_n == 0) return levels.front() == 0.0 ? 0 : -1;
        if (levels.front() > ladder_n) return -1;  // no unexposed cells at all
        double cum = 0.0;
        int last_unexposed = 0;
        for (std::size_t s = 0; s < levels.size(); ++s) {
          if (levels[s] > ladder_n) break;
          last_unexposed = static_cast<int>(s);
          cum += weight[s];
          if (cum >= opt.dose_reference_min_molecules) return static_cast<int>(s);
        }
        return last_unexposed;
      };

      // Trend test for a dose covariate: the weighted mean rate of the rows
      // above the split level against that of the rows at or below it, in
      // standard errors from the between-row variation. The split is the
      // last unexposed level (exposed against all unexposed cells, as the
      // audit detects pairs), so a deep stratum whose cells differ
      // biologically neither dilutes nor carries the test.
      const auto trend_z = [&](const std::vector<double>& rate_rows,
                               const std::vector<int>& level_rows, int s0) {
        double w1 = 0.0, w0 = 0.0, m1 = 0.0, m0 = 0.0;
        int n1 = 0, n0 = 0;
        for (int i = 0; i < n; ++i) {
          const double w = blk.totals[static_cast<std::size_t>(i)];
          const double r = rate_rows[static_cast<std::size_t>(i)];
          if (level_rows[static_cast<std::size_t>(i)] > s0) {
            w1 += w; m1 += w * r; ++n1;
          } else {
            w0 += w; m0 += w * r; ++n0;
          }
        }
        if (n1 < 2 || n0 < 2 || w1 <= 0.0 || w0 <= 0.0) return -std::numeric_limits<double>::infinity();
        m1 /= w1;
        m0 /= w0;
        // variance of a weighted mean: sum of w^2 (r - m)^2 over the
        // squared total weight (cells with large totals carry the mean
        // and its uncertainty alike; a per-cell variance over n would
        // overstate the effective sample size)
        double v1 = 0.0, v0 = 0.0;
        for (int i = 0; i < n; ++i) {
          const double w = blk.totals[static_cast<std::size_t>(i)];
          const double r = rate_rows[static_cast<std::size_t>(i)];
          if (level_rows[static_cast<std::size_t>(i)] > s0) {
            v1 += w * w * (r - m1) * (r - m1);
          } else {
            v0 += w * w * (r - m0) * (r - m0);
          }
        }
        const double se2 = v1 / (w1 * w1) + v0 / (w0 * w0);
        if (se2 <= 0.0) return m1 > m0 ? std::numeric_limits<double>::infinity() : 0.0;
        return (m1 - m0) / std::sqrt(se2);
      };

      // Marginal dose-response: isotonic fit of a pair's guide-gene content
      // on its own stratum axis, converted to a whole-profile contamination
      // fraction per stratum.
      const auto dose_response = [&](const PairState& ps, const std::vector<int>& guide) {
        const auto row_guide = row_guide_content(guide);
        std::unordered_map<double, std::pair<double, double>> strata;  // level -> (m, t)
        for (int i = 0; i < n; ++i) {
          auto& slot = strata[ps.stratum[static_cast<std::size_t>(i)]];
          slot.first += row_guide[static_cast<std::size_t>(i)];
          slot.second += blk.totals[static_cast<std::size_t>(i)];
        }
        std::vector<double> levels;
        for (const auto& [e, mt] : strata) levels.push_back(e);
        std::sort(levels.begin(), levels.end());
        std::vector<double> rate;
        std::vector<double> weight;
        for (const double e : levels) {
          const auto& mt = strata[e];
          rate.push_back(mt.first / std::max(mt.second, 1.0));
          weight.push_back(mt.second);
        }
        const int s0 = reference_index(levels, weight);
        if (s0 < 0) {
          return std::unordered_map<double, double>{};
        }
        if (opt.dose_min_z > 0.0) {
          std::vector<double> rate_rows(static_cast<std::size_t>(n));
          std::vector<int> level_rows(static_cast<std::size_t>(n));
          for (int i = 0; i < n; ++i) {
            rate_rows[static_cast<std::size_t>(i)] = row_guide[static_cast<std::size_t>(i)] /
                std::max(blk.totals[static_cast<std::size_t>(i)], 1.0);
            level_rows[static_cast<std::size_t>(i)] = static_cast<int>(
                std::lower_bound(levels.begin(), levels.end(), ps.stratum[static_cast<std::size_t>(i)]) -
                levels.begin());
          }
          int split = s0;
          if (ladder_n > 0) {
            for (std::size_t s = 0; s < levels.size(); ++s) {
              if (levels[s] <= ladder_n) split = static_cast<int>(s);
            }
          }
          if (trend_z(rate_rows, level_rows, split) < opt.dose_min_z) {
            return std::unordered_map<double, double>{};
          }
        }
        const auto fitted = pava_increasing(rate, weight);
        double base = fitted[static_cast<std::size_t>(s0)];
        if (ladder_n > 0) {
          // never above the pooled unexposed rate (the audit's cap on its
          // reference): a deep stratum whose cells differ biologically
          // cannot raise the reference level
          double m = 0.0, w = 0.0;
          for (std::size_t s = 0; s < levels.size() && levels[s] <= ladder_n; ++s) {
            m += rate[s] * weight[s];
            w += weight[s];
          }
          if (w > 0.0) base = std::min(base, m / w);
        }
        std::unordered_map<double, double> lam;
        const double share = std::max(ps.share_guide, 1e-6);
        for (std::size_t s = 0; s < levels.size(); ++s) {
          lam[levels[s]] = std::min(std::max(fitted[s] - base, 0.0) / share, opt.lambda_max);
        }
        return lam;
      };

      // Joint dose: every pair's guide-gene rate is fitted additively on all
      // sources' stratum axes; a pair's prior is its own-source component,
      // and the content its other components explain is reported as
      // cross-attributed.
      const auto dose_joint = [&](const std::vector<std::vector<int>>& guides,
                                  const std::vector<double>& shares,
                                  std::vector<std::vector<double>>& lam_rows,
                                  std::vector<double>& cross) {
        std::vector<std::vector<int>> strata(static_cast<std::size_t>(S_n),
                                             std::vector<int>(static_cast<std::size_t>(n), 0));
        std::vector<int> n_levels(static_cast<std::size_t>(S_n), 1);
        std::vector<int> ref(static_cast<std::size_t>(S_n), -1);
        std::vector<int> ref_clipped(static_cast<std::size_t>(S_n), 0);
        std::vector<int> cap_upto(static_cast<std::size_t>(S_n), -1);
        for (int j = 0; j < S_n; ++j) {
          const auto& ps = plist[static_cast<std::size_t>(j)];
          std::vector<double> levels = ps.stratum;
          std::sort(levels.begin(), levels.end());
          levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
          if (ladder_n > 0) {
            for (std::size_t s = 0; s < levels.size(); ++s) {
              if (levels[s] <= ladder_n) cap_upto[static_cast<std::size_t>(j)] = static_cast<int>(s);
            }
          }
          std::vector<double> wl(levels.size(), 0.0);
          for (int i = 0; i < n; ++i) {
            const auto idx = static_cast<int>(
                std::lower_bound(levels.begin(), levels.end(), ps.stratum[static_cast<std::size_t>(i)]) -
                levels.begin());
            strata[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = idx;
            wl[static_cast<std::size_t>(idx)] += blk.totals[static_cast<std::size_t>(i)];
          }
          n_levels[static_cast<std::size_t>(j)] = static_cast<int>(levels.size());
          ref[static_cast<std::size_t>(j)] = reference_index(levels, wl);
          ref_clipped[static_cast<std::size_t>(j)] = std::max(ref[static_cast<std::size_t>(j)], 0);
        }
        std::vector<double> wrow(blk.totals.begin(), blk.totals.end());
        // each source's fit is separate: its guide-gene content first, then
        // the fits side by side
        std::vector<std::vector<double>> guide_rows(static_cast<std::size_t>(S_n));
        for (int j = 0; j < S_n; ++j) {
          if (ref[static_cast<std::size_t>(j)] >= 0) {
            guide_rows[static_cast<std::size_t>(j)] = row_guide_content(guides[static_cast<std::size_t>(j)]);
          }
        }
        pool.run(S_n, [&](int j) {
          if (ref[static_cast<std::size_t>(j)] < 0) return;
          const auto& row_guide = guide_rows[static_cast<std::size_t>(j)];
          std::vector<double> yrate(static_cast<std::size_t>(n), 0.0);
          for (int i = 0; i < n; ++i) {
            yrate[static_cast<std::size_t>(i)] = row_guide[static_cast<std::size_t>(i)] /
                std::max(blk.totals[static_cast<std::size_t>(i)], 1.0);
          }
          const auto fit = additive_isotonic_fit(yrate, wrow, strata, n_levels, ref_clipped,
                                                 100, 1e-10, cap_upto);
          const double share = std::max(shares[static_cast<std::size_t>(j)], 1e-6);
          const auto& own = fit.components[static_cast<std::size_t>(j)];
          bool accept = true;
          if (opt.dose_min_z > 0.0) {
            // partial residual: the rate net of the other sources' components
            std::vector<double> partial(static_cast<std::size_t>(n));
            for (int i = 0; i < n; ++i) {
              double others = 0.0;
              for (int s = 0; s < S_n; ++s) {
                if (s == j) continue;
                others += fit.components[static_cast<std::size_t>(s)][static_cast<std::size_t>(
                    strata[static_cast<std::size_t>(s)][static_cast<std::size_t>(i)])];
              }
              partial[static_cast<std::size_t>(i)] = yrate[static_cast<std::size_t>(i)] - others;
            }
            const int split = cap_upto[static_cast<std::size_t>(j)] >= 0
                ? cap_upto[static_cast<std::size_t>(j)] : ref[static_cast<std::size_t>(j)];
            accept = trend_z(partial, strata[static_cast<std::size_t>(j)], split) >= opt.dose_min_z;
          }
          double other = 0.0;
          for (int i = 0; i < n; ++i) {
            lam_rows[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = !accept ? 0.0 : std::min(
                own[static_cast<std::size_t>(strata[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)])] / share,
                opt.lambda_max);
            for (int s = 0; s < S_n; ++s) {
              if (s == j) continue;
              other += blk.totals[static_cast<std::size_t>(i)] *
                  fit.components[static_cast<std::size_t>(s)][static_cast<std::size_t>(
                      strata[static_cast<std::size_t>(s)][static_cast<std::size_t>(i)])];
            }
          }
          cross[static_cast<std::size_t>(j)] = other;
        });
      };

      // Dose prior per pair from the counts and the guide sets.
      const auto dose_all = [&](const std::vector<std::vector<int>>& guides,
                                const std::vector<double>& shares,
                                std::vector<std::vector<double>>& lam_rows,
                                std::vector<double>& cross) {
        lam_rows.assign(static_cast<std::size_t>(S_n), std::vector<double>(static_cast<std::size_t>(n), 0.0));
        cross.assign(static_cast<std::size_t>(S_n), 0.0);
        if (joint_dose) {
          dose_joint(guides, shares, lam_rows, cross);
          return;
        }
        for (int j = 0; j < S_n; ++j) {
          PairState tmp = plist[static_cast<std::size_t>(j)];
          tmp.share_guide = shares[static_cast<std::size_t>(j)];
          const auto lam = dose_response(tmp, guides[static_cast<std::size_t>(j)]);
          for (int i = 0; i < n; ++i) {
            const auto it = lam.find(tmp.stratum[static_cast<std::size_t>(i)]);
            if (it != lam.end()) lam_rows[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = it->second;
          }
        }
      };

      {
        std::vector<std::vector<int>> guides(static_cast<std::size_t>(S_n));
        std::vector<double> shares(static_cast<std::size_t>(S_n));
        for (int j = 0; j < S_n; ++j) {
          guides[static_cast<std::size_t>(j)] = plist[static_cast<std::size_t>(j)].guide;
          shares[static_cast<std::size_t>(j)] = plist[static_cast<std::size_t>(j)].share_guide;
        }
        std::vector<std::vector<double>> lam_rows;
        std::vector<double> cross;
        dose_all(guides, shares, lam_rows, cross);
        for (int j = 0; j < S_n; ++j) {
          plist[static_cast<std::size_t>(j)].lam_cell = lam_rows[static_cast<std::size_t>(j)];
          plist[static_cast<std::size_t>(j)].cross_attributed = cross[static_cast<std::size_t>(j)];
        }
        if (progress.on()) {
          int n_dosed = 0;
          double prior_mol = 0.0;
          for (int j = 0; j < S_n; ++j) {
            double s = 0.0;
            for (int i = 0; i < n; ++i) {
              s += lam_rows[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] *
                  blk.totals[static_cast<std::size_t>(i)];
            }
            n_dosed += s > 0.0 ? 1 : 0;
            prior_mol += s;
          }
          progress.emit(msg("  dose prior (", joint_dose ? "joint" : "marginal", "): ", n_dosed,
                            " of ", S_n, " sources with an accepted dose-response, ",
                            whole(prior_mol), " molecules of prior contamination"));
        }
      }

      // Ambient tier: union of strict genes; level and profile from target
      // cells far from every source of this type's pairs, falling back to
      // half the pooled zero-exposure rate.
      std::vector<char> strictU(static_cast<std::size_t>(G), 0);
      for (const auto& ps : plist) {
        for (const int g : ps.spec->strict) strictU[static_cast<std::size_t>(g)] = 1;
      }
      bool any_strict = std::any_of(strictU.begin(), strictU.end(), [](char v) { return v != 0; });
      std::vector<double> a_prof(static_cast<std::size_t>(G), 0.0);
      double lam_a = 0.0;
      const bool use_ambient = opt.use_ambient && any_strict;
      if (use_ambient) {
        std::vector<char> far(static_cast<std::size_t>(n), 1);
        for (int i = 0; i < n; ++i) {
          const int c = blk.cols[static_cast<std::size_t>(i)];
          for (const auto& ps : plist) {
            if (nearest_dist(c, ps.spec->source_type) <= opt.far_um) {
              far[static_cast<std::size_t>(i)] = 0;
              break;
            }
          }
        }
        double far_mol = 0.0;
        for (int i = 0; i < n; ++i) {
          if (far[static_cast<std::size_t>(i)]) far_mol += blk.totals[static_cast<std::size_t>(i)];
        }
        std::vector<double> rates(static_cast<std::size_t>(G), 0.0);
        if (far_mol >= opt.far_min_molecules) {
          for (int i = 0; i < n; ++i) {
            if (!far[static_cast<std::size_t>(i)]) continue;
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              rates[static_cast<std::size_t>(counts.gene[src + p])] += counts.value(src + p);
            }
          }
          for (auto& v : rates) v /= far_mol;
        } else {
          std::vector<char> e0(static_cast<std::size_t>(n), 0);
          for (const auto& ps : plist) {
            for (int i = 0; i < n; ++i) {
              if (ps.exposure[static_cast<std::size_t>(i)] == 0.0) e0[static_cast<std::size_t>(i)] = 1;
            }
          }
          double t0 = 0.0;
          for (int i = 0; i < n; ++i) {
            if (!e0[static_cast<std::size_t>(i)]) continue;
            t0 += blk.totals[static_cast<std::size_t>(i)];
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              rates[static_cast<std::size_t>(counts.gene[src + p])] += counts.value(src + p);
            }
          }
          for (auto& v : rates) v = 0.5 * v / std::max(t0, 1.0);
        }
        for (int g = 0; g < G; ++g) {
          if (strictU[static_cast<std::size_t>(g)]) lam_a += rates[static_cast<std::size_t>(g)];
        }
        if (lam_a > 0.0) {
          for (int g = 0; g < G; ++g) {
            a_prof[static_cast<std::size_t>(g)] =
                strictU[static_cast<std::size_t>(g)] ? rates[static_cast<std::size_t>(g)] / lam_a : 0.0;
          }
        }
      }

      // Own programs; the production configuration zeroes them on strict
      // genes (a gene the target does not express cannot be a program's).
      // The "clusters" mode derives the programs here, where the dose
      // priors are available: the type's cells are clustered on their gene
      // fractions by weighted k-means, with weights favoring lightly dosed
      // cells so that a contamination pattern cannot seed a program.
      DenseMatrix F = program_init[static_cast<std::size_t>(T)];
      if (cluster_programs && n >= 20) {
        std::vector<double> lam_tot(static_cast<std::size_t>(n), 0.0);
        for (const auto& ps : plist) {
          for (int i = 0; i < n; ++i) {
            lam_tot[static_cast<std::size_t>(i)] += ps.lam_cell[static_cast<std::size_t>(i)];
          }
        }
        std::vector<double> wgt(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
          wgt[static_cast<std::size_t>(i)] = blk.totals[static_cast<std::size_t>(i)] /
              (1.0 + opt.dose_weight * lam_tot[static_cast<std::size_t>(i)]);
        }
        const int Kc = std::min(opt.n_programs, n);
        // squared norms of the per-cell gene-fraction vectors
        std::vector<double> xnorm(static_cast<std::size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) {
          const double ti = std::max(blk.totals[static_cast<std::size_t>(i)], 1.0);
          for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
            const double f = counts.value(src + p) / ti;
            xnorm[static_cast<std::size_t>(i)] += f * f;
          }
        }
        // weighted k-means++ seeding, deterministic per type
        std::mt19937 rng(opt.seed + static_cast<unsigned int>(T) * 7919u);
        std::vector<std::vector<double>> cent;
        {
          std::discrete_distribution<int> first(wgt.begin(), wgt.end());
          std::vector<double> d2(static_cast<std::size_t>(n),
                                 std::numeric_limits<double>::max());
          int pick = first(rng);
          while (static_cast<int>(cent.size()) < Kc) {
            std::vector<double> c(static_cast<std::size_t>(G), 0.0);
            const double ti = std::max(blk.totals[static_cast<std::size_t>(pick)], 1.0);
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(pick)], src = blk.source(pick); p < blk.rowptr[static_cast<std::size_t>(pick + 1)]; ++p) {
              c[static_cast<std::size_t>(counts.gene[src + p])] =
                  counts.value(src + p) / ti;
            }
            cent.push_back(std::move(c));
            if (static_cast<int>(cent.size()) == Kc) break;
            const auto& cc = cent.back();
            double cn = 0.0;
            for (const double v : cc) cn += v * v;
            std::vector<double> probs(static_cast<std::size_t>(n), 0.0);
            for (int i = 0; i < n; ++i) {
              double dot = 0.0;
              const double ti2 = std::max(blk.totals[static_cast<std::size_t>(i)], 1.0);
              for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
                dot += counts.value(src + p) / ti2 *
                    cc[static_cast<std::size_t>(counts.gene[src + p])];
              }
              const double d = std::max(xnorm[static_cast<std::size_t>(i)] - 2.0 * dot + cn, 0.0);
              d2[static_cast<std::size_t>(i)] = std::min(d2[static_cast<std::size_t>(i)], d);
              probs[static_cast<std::size_t>(i)] = d2[static_cast<std::size_t>(i)] * wgt[static_cast<std::size_t>(i)];
            }
            std::discrete_distribution<int> next(probs.begin(), probs.end());
            pick = next(rng);
          }
        }
        // Lloyd iterations with weights
        std::vector<int> assign(static_cast<std::size_t>(n), 0);
        for (int it = 0; it < 10; ++it) {
          if (progress.due()) {
            progress.emit(msg("  program clustering: iteration ", it + 1, "/10"));
          }
          std::vector<double> cn(cent.size(), 0.0);
          for (std::size_t k = 0; k < cent.size(); ++k) {
            for (const double v : cent[k]) cn[k] += v * v;
          }
          run_chunks(pool, chunks, [&](int begin, int end, int) {
            for (int i = begin; i < end; ++i) {
              const double ti = std::max(blk.totals[static_cast<std::size_t>(i)], 1.0);
              double best = std::numeric_limits<double>::max();
              int bk = 0;
              for (std::size_t k = 0; k < cent.size(); ++k) {
                double dot = 0.0;
                for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
                  dot += counts.value(src + p) / ti *
                      cent[k][static_cast<std::size_t>(counts.gene[src + p])];
                }
                const double d = xnorm[static_cast<std::size_t>(i)] - 2.0 * dot + cn[k];
                if (d < best) { best = d; bk = static_cast<int>(k); }
              }
              assign[static_cast<std::size_t>(i)] = bk;
            }
          });
          std::vector<std::vector<double>> nc(cent.size(),
              std::vector<double>(static_cast<std::size_t>(G), 0.0));
          std::vector<double> nw(cent.size(), 0.0);
          for (int i = 0; i < n; ++i) {
            const int k = assign[static_cast<std::size_t>(i)];
            const double w = wgt[static_cast<std::size_t>(i)];
            const double ti = std::max(blk.totals[static_cast<std::size_t>(i)], 1.0);
            nw[static_cast<std::size_t>(k)] += w;
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              nc[static_cast<std::size_t>(k)][static_cast<std::size_t>(counts.gene[src + p])] +=
                  w * counts.value(src + p) / ti;
            }
          }
          for (std::size_t k = 0; k < cent.size(); ++k) {
            if (nw[k] <= 0.0) continue;
            for (int g = 0; g < G; ++g) nc[k][static_cast<std::size_t>(g)] /= nw[k];
            cent[k] = std::move(nc[k]);
          }
        }
        // programs: dose-weighted count sums per cluster, keeping clusters
        // with enough molecules and share
        std::vector<std::vector<double>> progs;
        double type_mol = 0.0;
        for (int i = 0; i < n; ++i) type_mol += blk.totals[static_cast<std::size_t>(i)];
        for (std::size_t k = 0; k < cent.size(); ++k) {
          std::vector<double> prog(static_cast<std::size_t>(G), 0.0);
          double mol = 0.0;
          for (int i = 0; i < n; ++i) {
            if (assign[static_cast<std::size_t>(i)] != static_cast<int>(k)) continue;
            mol += blk.totals[static_cast<std::size_t>(i)];
            const double w = 1.0 / (1.0 + opt.dose_weight * lam_tot[static_cast<std::size_t>(i)]);
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              prog[static_cast<std::size_t>(counts.gene[src + p])] +=
                  w * counts.value(src + p);
            }
          }
          if (mol < opt.program_min_molecules || mol < opt.program_share_min * type_mol) {
            continue;
          }
          double sum = 0.0;
          for (const double v : prog) sum += v;
          for (auto& v : prog) v /= std::max(sum, 1e-12);
          progs.push_back(std::move(prog));
        }
        if (!progs.empty()) {
          F = DenseMatrix(static_cast<int>(progs.size()), G, 0.0);
          for (std::size_t k = 0; k < progs.size(); ++k) {
            for (int g = 0; g < G; ++g) F(static_cast<int>(k), g) = progs[k][static_cast<std::size_t>(g)];
          }
        }
      }
      result.n_programs_used[static_cast<std::size_t>(T)] = F.rows();
      const int K = F.rows();
      if (opt.use_ambient && any_strict) {
        for (int k = 0; k < K; ++k) {
          double s = 0.0;
          for (int g = 0; g < G; ++g) {
            if (strictU[static_cast<std::size_t>(g)]) F(k, g) = 0.0;
            s += F(k, g);
          }
          for (int g = 0; g < G; ++g) F(k, g) /= std::max(s, 1e-12);
        }
      }

      // Induced-expression support: per pair, genes owned by the source whose
      // exposure-linked excess is disproportionate to the transfer profile.
      DenseMatrix M(S_n, G, 0.0);
      std::vector<GenerativeInducedGene> induced_rows;
      if (opt.use_induced) {
        for (int j = 0; j < S_n; ++j) {
          const auto& ps = plist[static_cast<std::size_t>(j)];
          std::vector<double> c_exp(static_cast<std::size_t>(G), 0.0);
          std::vector<double> c_un(static_cast<std::size_t>(G), 0.0);
          double t_exp = 0.0;
          double t_un = 0.0;
          int n_exp = 0;
          int n_un = 0;
          for (int i = 0; i < n; ++i) {
            const bool exposed = ps.exposure[static_cast<std::size_t>(i)] > 0.0;
            auto& acc = exposed ? c_exp : c_un;
            (exposed ? t_exp : t_un) += blk.totals[static_cast<std::size_t>(i)];
            (exposed ? n_exp : n_un) += 1;
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              acc[static_cast<std::size_t>(counts.gene[src + p])] += counts.value(src + p);
            }
          }
          if (n_exp < 50 || n_un < 50) continue;
          double dose_tot = 0.0;
          for (int i = 0; i < n; ++i) {
            dose_tot += blk.totals[static_cast<std::size_t>(i)] * ps.lam_cell[static_cast<std::size_t>(i)];
          }
          dose_tot = std::max(dose_tot, 1.0);
          // proportional fit over source-owned genes, each gene weighted by the
          // variance of its count expected under the fit, so that a gene's
          // weight does not rise because its count fell below the proportion
          std::vector<int> gset;
          std::vector<double> excess(static_cast<std::size_t>(G), 0.0);
          std::vector<double> var(static_cast<std::size_t>(G), 0.0);
          for (int g = 0; g < G; ++g) {
            // source-owned genes the target does not own (a contested gene
            // owned by both is untouchable and has no transfer expectation)
            if (!source_owns(ps.spec->source_type, g) || target_owns(T, g)) continue;
            gset.push_back(g);
            const double ex = c_exp[static_cast<std::size_t>(g)] -
                c_un[static_cast<std::size_t>(g)] / std::max(t_un, 1.0) * t_exp;
            const double vr = c_exp[static_cast<std::size_t>(g)] +
                (t_exp / std::max(t_un, 1.0)) * (t_exp / std::max(t_un, 1.0)) *
                    c_un[static_cast<std::size_t>(g)] + 1.0;
            excess[static_cast<std::size_t>(g)] = ex;
            var[static_cast<std::size_t>(g)] = vr;
          }
          const double ratio = t_exp / std::max(t_un, 1.0);
          double sum_excess = 0.0;
          double sum_psi = 0.0;
          for (const int g : gset) {
            sum_excess += excess[static_cast<std::size_t>(g)];
            sum_psi += ps.psi[static_cast<std::size_t>(g)];
          }
          double slope = std::max(sum_excess / std::max(sum_psi, 1e-12), 0.0);
          for (int iter = 0; iter < 10; ++iter) {
            double num = 0.0;
            double den = 0.0;
            for (const int g : gset) {
              const double p = ps.psi[static_cast<std::size_t>(g)];
              const double reference = c_un[static_cast<std::size_t>(g)];
              const double vr = ratio * reference + ratio * ratio * reference + slope * p + 1.0;
              num += excess[static_cast<std::size_t>(g)] * p / vr;
              den += p * p / vr;
            }
            slope = std::max(num / std::max(den, 1e-12), 0.0);
          }
          std::vector<char>* shared = nullptr;
          if (share_induced) {
            auto& v = group_selected[group_key(ps.spec->source_type, T)];
            if (v.empty()) v.assign(static_cast<std::size_t>(G), 0);
            shared = &v;
          }
          for (const int g : gset) {
            const double expected = slope * ps.psi[static_cast<std::size_t>(g)];
            const double z = (excess[static_cast<std::size_t>(g)] - expected) /
                std::sqrt(var[static_cast<std::size_t>(g)] +
                          (opt.profile_cv * expected) * (opt.profile_cv * expected));
            const bool selected = z > opt.induced_z && excess[static_cast<std::size_t>(g)] > opt.induced_min_excess;
            // a gene selected in another target of the group, or granted to
            // the pair from outside, keeps the part of its excess here that
            // the transfer profile does not explain
            const bool granted = !selected && excess[static_cast<std::size_t>(g)] > expected &&
                ((shared && (*shared)[static_cast<std::size_t>(g)]) ||
                 (!ps.spec->induced_grant.empty() &&
                  std::find(ps.spec->induced_grant.begin(), ps.spec->induced_grant.end(), g) != ps.spec->induced_grant.end()));
            if (selected || granted) {
              M(j, g) = std::max(excess[static_cast<std::size_t>(g)] - expected, 0.0) / dose_tot;
              induced_rows.push_back({plist[static_cast<std::size_t>(j)].pair_index, g,
                                      excess[static_cast<std::size_t>(g)], expected, z});
              if (selected && shared) (*shared)[static_cast<std::size_t>(g)] = 1;
            }
          }
        }
      }

      {
        int n_induced_genes = 0;
        for (int j = 0; j < S_n; ++j) {
          for (int g = 0; g < G; ++g) n_induced_genes += M(j, g) > 0.0 ? 1 : 0;
        }
        progress.emit(msg("  ", count_of(K, cluster_programs ? "clustered expression program"
                                                             : "expression program"),
                          "; ",
                          use_ambient ? msg("ambient background fraction ", lam_a)
                                      : std::string("no ambient term"),
                          "; induced-expression screen: ",
                          count_of(n_induced_genes, "source-gene pair"), " retained"));
      }

      // ---- expectation-maximization on the nonzero pattern ------------------
      const std::size_t bn = static_cast<std::size_t>(nnz);
      std::vector<double> Theta(static_cast<std::size_t>(n) * K, 0.0);
      std::vector<double> Alpha(static_cast<std::size_t>(n) * S_n, 0.0);
      std::vector<double> Lam(static_cast<std::size_t>(n) * S_n, 0.0);
      std::vector<double> U(static_cast<std::size_t>(n) * S_n, 0.0);
      std::vector<double> Rho(static_cast<std::size_t>(n) * S_n, 1.0);
      // per-pair prior strength of the per-cell fraction, and each cell's
      // fraction as its counts attribute it at the last update
      const bool estimate_strength = !(opt.alpha_prior_strength > 0.0);
      std::vector<double> strength(static_cast<std::size_t>(S_n),
          estimate_strength ? opt.alpha_strength_start : opt.alpha_prior_strength);
      std::vector<double> Ev(static_cast<std::size_t>(n) * S_n, 0.0);
      std::vector<double> beta(static_cast<std::size_t>(n), lam_a);
      for (int j = 0; j < S_n; ++j) {
        const auto& ps = plist[static_cast<std::size_t>(j)];
        for (int i = 0; i < n; ++i) {
          Lam[static_cast<std::size_t>(i) * S_n + j] = ps.lam_cell[static_cast<std::size_t>(i)];
        }
      }
      Alpha = Lam;
      U = Lam;
      const double eps_g = opt.floor_total / G;
      {
        // Theta init: own share of the cell spread over the programs by the
        // programs' share of the type's pooled expression.
        std::vector<double> colsum(static_cast<std::size_t>(G), 0.0);
        double total_sum = 0.0;
        for (int i = 0; i < n; ++i) {
          for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
            colsum[static_cast<std::size_t>(counts.gene[src + p])] += counts.value(src + p);
            total_sum += counts.value(src + p);
          }
        }
        std::vector<double> prog_share(static_cast<std::size_t>(K), 0.0);
        double ps_sum = 0.0;
        for (int k = 0; k < K; ++k) {
          double s = 0.0;
          for (int g = 0; g < G; ++g) s += F(k, g) * colsum[static_cast<std::size_t>(g)] / std::max(total_sum, 1.0);
          prog_share[static_cast<std::size_t>(k)] = std::max(s, 1e-3);
          ps_sum += prog_share[static_cast<std::size_t>(k)];
        }
        for (int k = 0; k < K; ++k) prog_share[static_cast<std::size_t>(k)] /= ps_sum;
        for (int i = 0; i < n; ++i) {
          double lam_tot = 0.0;
          for (int j = 0; j < S_n; ++j) lam_tot += Lam[static_cast<std::size_t>(i) * S_n + j];
          const double own0 = std::max(1.0 - lam_tot - lam_a, 0.2);
          for (int k = 0; k < K; ++k) {
            Theta[static_cast<std::size_t>(i) * K + k] = own0 * prog_share[static_cast<std::size_t>(k)];
          }
        }
      }
      std::vector<double> w_dose(static_cast<std::size_t>(n));
      for (int i = 0; i < n; ++i) {
        double lam_tot = 0.0;
        for (int j = 0; j < S_n; ++j) lam_tot += Lam[static_cast<std::size_t>(i) * S_n + j];
        w_dose[static_cast<std::size_t>(i)] = 1.0 / (1.0 + opt.dose_weight * lam_tot);
      }
      std::vector<double> share_psi(static_cast<std::size_t>(S_n), 0.0);
      for (int j = 0; j < S_n; ++j) {
        double s = 0.0;
        for (int g = 0; g < G; ++g) s += plist[static_cast<std::size_t>(j)].psi[static_cast<std::size_t>(g)];
        share_psi[static_cast<std::size_t>(j)] = std::max(s, 1e-6);
      }
      std::vector<double> M_rowsum(static_cast<std::size_t>(S_n), 0.0);
      const auto refresh_M_rowsum = [&]() {
        for (int j = 0; j < S_n; ++j) {
          double s = 0.0;
          for (int g = 0; g < G; ++g) s += M(j, g);
          M_rowsum[static_cast<std::size_t>(j)] = s;
        }
      };
      refresh_M_rowsum();
      const bool any_induced = opt.use_induced &&
          std::any_of(M_rowsum.begin(), M_rowsum.end(), [](double v) { return v > 0.0; });

      std::vector<double> rate_nz(bn);
      const auto compute_rates = [&]() {
        run_chunks(pool, chunks, [&](int begin, int end, int) {
          for (int i = begin; i < end; ++i) {
            const double* th = &Theta[static_cast<std::size_t>(i) * K];
            const double* al = &Alpha[static_cast<std::size_t>(i) * S_n];
            const double* uu = &U[static_cast<std::size_t>(i) * S_n];
            const double* rr = &Rho[static_cast<std::size_t>(i) * S_n];
            const double bi = beta[static_cast<std::size_t>(i)];
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              const int g = counts.gene[src + p];
              double r = eps_g;
              for (int k = 0; k < K; ++k) r += th[k] * F(k, g);
              for (int j = 0; j < S_n; ++j) {
                r += al[j] * plist[static_cast<std::size_t>(j)].psi[static_cast<std::size_t>(g)];
              }
              if (lam_a > 0.0) r += bi * a_prof[static_cast<std::size_t>(g)];
              if (any_induced) {
                for (int j = 0; j < S_n; ++j) r += uu[j] * rr[j] * M(j, g);
              }
              rate_nz[static_cast<std::size_t>(p)] = r;
            }
          }
        });
      };
      const auto expected_total = [&]() {
        double tot = 0.0;
        std::vector<double> f_row(static_cast<std::size_t>(K), 0.0);
        for (int k = 0; k < K; ++k) {
          double s = 0.0;
          for (int g = 0; g < G; ++g) s += F(k, g);
          f_row[static_cast<std::size_t>(k)] = s;
        }
        double t_sum = 0.0;
        std::vector<double> th_sum(static_cast<std::size_t>(K), 0.0);
        std::vector<double> al_sum(static_cast<std::size_t>(S_n), 0.0);
        std::vector<double> ur_sum(static_cast<std::size_t>(S_n), 0.0);
        double tb = 0.0;
        for (int i = 0; i < n; ++i) {
          const double ti = blk.totals[static_cast<std::size_t>(i)];
          t_sum += ti;
          tb += ti * beta[static_cast<std::size_t>(i)];
          for (int k = 0; k < K; ++k) th_sum[static_cast<std::size_t>(k)] += ti * Theta[static_cast<std::size_t>(i) * K + k];
          for (int j = 0; j < S_n; ++j) {
            al_sum[static_cast<std::size_t>(j)] += ti * Alpha[static_cast<std::size_t>(i) * S_n + j];
            ur_sum[static_cast<std::size_t>(j)] += ti * U[static_cast<std::size_t>(i) * S_n + j] * Rho[static_cast<std::size_t>(i) * S_n + j];
          }
        }
        for (int k = 0; k < K; ++k) tot += th_sum[static_cast<std::size_t>(k)] * f_row[static_cast<std::size_t>(k)];
        for (int j = 0; j < S_n; ++j) tot += al_sum[static_cast<std::size_t>(j)] * share_psi[static_cast<std::size_t>(j)];
        if (lam_a > 0.0) tot += tb;  // a_prof sums to one
        if (any_induced) {
          for (int j = 0; j < S_n; ++j) tot += ur_sum[static_cast<std::size_t>(j)] * M_rowsum[static_cast<std::size_t>(j)];
        }
        return tot + t_sum * G * eps_g;
      };

      // The gene-side factors packed gene by gene for the passes over the
      // nonzero counts: per gene its programs, the transfer profiles, the
      // ambient profile (with an ambient term) and the induced profiles
      // (with induced genes), in that order. A cell's rate at a gene is the
      // floor plus the products of this row with the cell's coefficients in
      // the same order, added term by term.
      const bool with_ambient = lam_a > 0.0;
      const int d_amb = K + S_n;
      const int d_ind = d_amb + (with_ambient ? 1 : 0);
      const int D = d_ind + (any_induced ? S_n : 0);
      std::vector<double> gene_tab(static_cast<std::size_t>(G) * static_cast<std::size_t>(D));
      const auto pack_genes = [&]() {
        for (int g = 0; g < G; ++g) {
          double* row = &gene_tab[static_cast<std::size_t>(g) * static_cast<std::size_t>(D)];
          for (int k = 0; k < K; ++k) row[k] = F(k, g);
          for (int j = 0; j < S_n; ++j) row[K + j] = plist[static_cast<std::size_t>(j)].psi[static_cast<std::size_t>(g)];
          if (with_ambient) row[d_amb] = a_prof[static_cast<std::size_t>(g)];
          if (any_induced) {
            for (int j = 0; j < S_n; ++j) row[d_ind + j] = M(j, g);
          }
        }
      };
      std::int64_t max_row = 0;
      for (int i = 0; i < n; ++i) {
        max_row = std::max(max_row, blk.rowptr[static_cast<std::size_t>(i + 1)] - blk.rowptr[static_cast<std::size_t>(i)]);
      }
      const int n_chunks = static_cast<int>(chunks.size()) - 1;

      double ll_prev = -std::numeric_limits<double>::infinity();
      // Each pass reports its iteration count and final log-likelihood; the
      // relative change is that between the last two log-likelihood
      // evaluations (every ten iterations), the quantity the convergence
      // test compares with 1e-7. An iteration is one pass over each cell's
      // nonzero counts: the rates, the ratio of count to rate, its products
      // with the gene-side factors, the cell's updates, and then the cell's
      // share of the gene-side numerators, summed per chunk of cells and
      // over the chunks in order.
      const auto em_pass = [&](int n_iter, bool update_F, const std::string& label) {
        int iters_done = 0;
        bool converged = false;
        double rel_change = std::numeric_limits<double>::quiet_NaN();
        const bool need_M = any_induced;
        // per gene: the programs' numerators, then the induced profiles'
        const int e_ind = update_F ? K : 0;
        const int E = e_ind + (need_M ? S_n : 0);
        std::vector<double> chunk_sums(static_cast<std::size_t>(n_chunks) * static_cast<std::size_t>(G) *
                                       static_cast<std::size_t>(E));
        std::vector<double> chunk_ll(static_cast<std::size_t>(n_chunks), 0.0);
        std::vector<double> sums(static_cast<std::size_t>(G) * static_cast<std::size_t>(E));
        for (int it = 0; it < n_iter; ++it) {
          iters_done = it + 1;
          if (progress.due()) {
            progress.emit(msg("  ", label, ": iteration ", it + 1, "/", n_iter,
                              std::isfinite(ll_prev) ? msg(", log-likelihood ", whole(ll_prev))
                                                     : std::string(),
                              std::isfinite(rel_change) ? msg(", relative change ", rel_change)
                                                        : std::string()));
          }
          const bool check_ll = (it + 1) % 10 == 0 || it == n_iter - 1;
          const double exp_tot = check_ll ? expected_total() : 0.0;
          pack_genes();

          run_chunks(pool, chunks, [&](int begin, int end, int c) {
            double* csum = E > 0 ? &chunk_sums[static_cast<std::size_t>(c) * static_cast<std::size_t>(G) *
                                               static_cast<std::size_t>(E)] : nullptr;
            if (E > 0) std::fill(csum, csum + static_cast<std::size_t>(G) * static_cast<std::size_t>(E), 0.0);
            std::vector<double> wrow(static_cast<std::size_t>(max_row));
            double coef[3 * kMaxComponents + 1];
            double acc[3 * kMaxComponents + 1];
            double cf[2 * kMaxComponents];
            double ll_local = 0.0;
            for (int i = begin; i < end; ++i) {
              const double ti = blk.totals[static_cast<std::size_t>(i)];
              double* th = &Theta[static_cast<std::size_t>(i) * K];
              double* al = &Alpha[static_cast<std::size_t>(i) * S_n];
              double* uu = &U[static_cast<std::size_t>(i) * S_n];
              double* rr = &Rho[static_cast<std::size_t>(i) * S_n];
              for (int k = 0; k < K; ++k) coef[k] = th[k];
              for (int j = 0; j < S_n; ++j) coef[K + j] = al[j];
              if (with_ambient) coef[d_amb] = beta[static_cast<std::size_t>(i)];
              if (any_induced) {
                for (int j = 0; j < S_n; ++j) coef[d_ind + j] = uu[j] * rr[j];
              }
              for (int d = 0; d < D; ++d) acc[d] = 0.0;
              const std::int64_t p0 = blk.rowptr[static_cast<std::size_t>(i)];
              const std::int64_t p1 = blk.rowptr[static_cast<std::size_t>(i + 1)];
              const std::int64_t src = blk.source(i);
              for (std::int64_t p = p0; p < p1; ++p) {
                const double* row = &gene_tab[static_cast<std::size_t>(counts.gene[src + p]) *
                                              static_cast<std::size_t>(D)];
                double r = eps_g;
                for (int d = 0; d < D; ++d) r += coef[d] * row[d];
                const double tr = std::max(ti * r, 1e-300);
                const double wv = counts.value(src + p) / tr;
                wrow[static_cast<std::size_t>(p - p0)] = wv;
                if (check_ll) ll_local += counts.value(src + p) * std::log(tr);
                for (int d = 0; d < D; ++d) acc[d] += wv * row[d];
              }
              const double* wf = acc;
              const double* wp = acc + K;
              const double* wm = acc + d_ind;
              const double wa = with_ambient ? acc[d_amb] : 0.0;
              // own-program weights (no prior); the F numerator below uses
              // the updated weights, matching the reference update order.
              const double tw = ti * w_dose[static_cast<std::size_t>(i)];
              for (int k = 0; k < K; ++k) th[k] *= wf[k];
              // contamination fractions: bounded evidence update
              for (int j = 0; j < S_n; ++j) {
                const double lam_ij = Lam[static_cast<std::size_t>(i) * S_n + j];
                const double ev = al[j] * wp[j] * ti / share_psi[static_cast<std::size_t>(j)];
                Ev[static_cast<std::size_t>(i) * S_n + static_cast<std::size_t>(j)] = ev;
                const double sj = strength[static_cast<std::size_t>(j)];
                double a_new = (ev + sj * lam_ij) / (ti + sj);
                al[j] = std::min(a_new, opt.alpha_cap * lam_ij);
              }
              // ambient scale
              if (with_ambient) {
                const double evb = beta[static_cast<std::size_t>(i)] * wa * ti;
                beta[static_cast<std::size_t>(i)] = std::min(
                    (evb + opt.ambient_prior_strength * lam_a) / (ti + opt.ambient_prior_strength),
                    opt.ambient_cap * lam_a);
              }
              // induced per-cell activity
              if (need_M) {
                for (int j = 0; j < S_n; ++j) {
                  const double zind = uu[j] * rr[j] * wm[j] * ti;
                  const double denom = ti * uu[j] * M_rowsum[static_cast<std::size_t>(j)];
                  rr[j] = std::min((opt.rho_shape + zind) / (opt.rho_shape + denom), opt.rho_cap);
                }
              }
              // gene-side numerators use the UPDATED Theta/Rho, matching
              // the reference implementation's update order.
              if (E > 0) {
                if (update_F) {
                  for (int k = 0; k < K; ++k) cf[k] = th[k] * tw;
                }
                if (need_M) {
                  for (int j = 0; j < S_n; ++j) cf[e_ind + j] = ti * uu[j] * rr[j];
                }
                for (std::int64_t p = p0; p < p1; ++p) {
                  const double wv = wrow[static_cast<std::size_t>(p - p0)];
                  double* s = &csum[static_cast<std::size_t>(counts.gene[src + p]) *
                                    static_cast<std::size_t>(E)];
                  for (int e = 0; e < E; ++e) s[e] += cf[e] * wv;
                }
              }
            }
            chunk_ll[static_cast<std::size_t>(c)] = ll_local;
          });
          if (E > 0) {
            // the chunks' sums, gene by gene, added in chunk order
            const int gene_tasks = std::min(G, 16);
            pool.run(gene_tasks, [&](int t) {
              const std::size_t lo = static_cast<std::size_t>(G) * static_cast<std::size_t>(t) /
                  static_cast<std::size_t>(gene_tasks) * static_cast<std::size_t>(E);
              const std::size_t hi = static_cast<std::size_t>(G) * static_cast<std::size_t>(t + 1) /
                  static_cast<std::size_t>(gene_tasks) * static_cast<std::size_t>(E);
              for (std::size_t x = lo; x < hi; ++x) sums[x] = 0.0;
              for (int c = 0; c < n_chunks; ++c) {
                const double* cs = &chunk_sums[static_cast<std::size_t>(c) * static_cast<std::size_t>(G) *
                                               static_cast<std::size_t>(E)];
                for (std::size_t x = lo; x < hi; ++x) sums[x] += cs[x];
              }
            });
          }

          if (need_M) {
            std::vector<double> dsum(static_cast<std::size_t>(S_n), 0.0);
            for (int i = 0; i < n; ++i) {
              const double ti = blk.totals[static_cast<std::size_t>(i)];
              for (int j = 0; j < S_n; ++j) {
                dsum[static_cast<std::size_t>(j)] += ti * U[static_cast<std::size_t>(i) * S_n + j] * Rho[static_cast<std::size_t>(i) * S_n + j];
              }
            }
            for (int j = 0; j < S_n; ++j) {
              for (int g = 0; g < G; ++g) {
                const double ws = sums[static_cast<std::size_t>(g) * static_cast<std::size_t>(E) +
                                       static_cast<std::size_t>(e_ind + j)];
                M(j, g) *= ws / std::max(dsum[static_cast<std::size_t>(j)], 1e-9);
              }
            }
            refresh_M_rowsum();
          }
          if (update_F) {
            for (int k = 0; k < K; ++k) {
              double s = 0.0;
              for (int g = 0; g < G; ++g) {
                const double acc_g = sums[static_cast<std::size_t>(g) * static_cast<std::size_t>(E) +
                                          static_cast<std::size_t>(k)];
                double v = F(k, g) * acc_g;
                if (opt.use_ambient && any_strict && strictU[static_cast<std::size_t>(g)]) v = 0.0;
                v += 1e-8;
                F(k, g) = v;
                s += v;
              }
              for (int g = 0; g < G; ++g) F(k, g) /= std::max(s, 1e-12);
            }
          }

          if (check_ll) {
            // log-likelihood at the pre-update rates, as in the reference.
            double lsum = 0.0;
            for (const double v : chunk_ll) lsum += v;
            const double ll = lsum - exp_tot;
            const double gain = ll - ll_prev;
            ll_prev = ll;
            rel_change = std::isfinite(gain) ? std::abs(gain) / std::max(std::abs(ll), 1e-300)
                                             : std::numeric_limits<double>::quiet_NaN();
            if (it > 10 && std::abs(gain) < 1e-7 * std::abs(ll)) {
              converged = true;
              break;
            }
          }
        }
        progress.emit(msg("  ", label, ": ", iters_done, " iterations, log-likelihood ",
                          whole(ll_prev),
                          std::isfinite(rel_change) ? msg(", relative change ", rel_change)
                                                    : std::string(),
                          converged ? " (converged)" : " (iteration limit)"));
      };

      em_pass(opt.em_iterations, opt.update_programs, "expectation-maximization");
      if (estimate_strength) {
        // the between-cell variance of the attributed fraction around the
        // prior, net of binomial counting variance, molecule-weighted over
        // the cells with a prior; the beta prior's pseudo-count follows
        for (int j = 0; j < S_n; ++j) {
          double w = 0.0, dev = 0.0, noise = 0.0, spread = 0.0;
          for (int i = 0; i < n; ++i) {
            const double ti = blk.totals[static_cast<std::size_t>(i)];
            const double l = Lam[static_cast<std::size_t>(i) * S_n + j];
            if (!(l > 0.0) || !(ti > 0.0)) continue;
            const double e = Ev[static_cast<std::size_t>(i) * S_n + j] / ti;
            w += ti;
            dev += ti * (e - l) * (e - l);
            noise += l * (1.0 - l);  // ti * l (1 - l) / ti
            spread += ti * l * (1.0 - l);
          }
          double sj = opt.alpha_strength_max;
          if (w > 0.0) {
            const double tau2 = (dev - noise) / w;
            const double m = spread / w;
            if (tau2 > 0.0) sj = m / tau2 - 1.0;
          }
          strength[static_cast<std::size_t>(j)] =
              std::min(std::max(sj, opt.alpha_strength_min), opt.alpha_strength_max);
        }
        if (progress.on()) {
          std::ostringstream os;
          for (int j = 0; j < S_n; ++j) {
            os << (j ? ", " : "") << source_label(plist[static_cast<std::size_t>(j)].spec->source_type)
               << " " << whole(strength[static_cast<std::size_t>(j)]);
          }
          progress.emit(msg("  prior strength of the per-cell fraction estimated per source: ", os.str()));
        }
        em_pass(opt.em_iterations, opt.update_programs, "expectation-maximization with the estimated prior strength");
      }

      // The kept count of each molecule position is the own share of its
      // rate; the removal is the count less the kept count, written at the
      // entry's position among the entries of all cells (every round writes
      // it, and the last round's values stand). With source profiles rebuilt
      // from kept counts, the kept share of each position is recorded too.
      const auto split_counts = [&]() {
        compute_rates();
        run_chunks(pool, chunks, [&](int begin, int end, int) {
          for (int i = begin; i < end; ++i) {
            const double* th = &Theta[static_cast<std::size_t>(i) * K];
            const double* uu = &U[static_cast<std::size_t>(i) * S_n];
            const double* rr = &Rho[static_cast<std::size_t>(i) * S_n];
            const std::int64_t dst = blk.target(i);
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              const int g = counts.gene[src + p];
              double own = eps_g;
              for (int k = 0; k < K; ++k) own += th[k] * F(k, g);
              if (any_induced) {
                for (int j = 0; j < S_n; ++j) own += uu[j] * rr[j] * M(j, g);
              }
              const double value = counts.value(src + p);
              const double kept = value * own / std::max(rate_nz[static_cast<std::size_t>(p)], 1e-300);
              result.removed[static_cast<std::size_t>(dst + p)] = value - kept;
              if (kept_count_profiles) {
                kept_frac[static_cast<std::size_t>(dst + p)] = kept / std::max(value, 1e-300);
              }
            }
          }
        });
      };

      double t_all = 0.0;
      for (int i = 0; i < n; ++i) t_all += blk.totals[static_cast<std::size_t>(i)];

      // Final split, own fractions, removed mass, and per-pair outputs.
      split_counts();
      std::vector<double> own_num(static_cast<std::size_t>(G), 0.0);
      std::vector<double> own_den(static_cast<std::size_t>(G), 0.0);
      for (int i = 0; i < n; ++i) {
        const double* th = &Theta[static_cast<std::size_t>(i) * K];
        for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
          const int g = counts.gene[src + p];
          double own_rate = 0.0;
          for (int k = 0; k < K; ++k) own_rate += th[k] * F(k, g);
          own_num[static_cast<std::size_t>(g)] += counts.value(src + p) * own_rate /
              std::max(rate_nz[static_cast<std::size_t>(p)], 1e-300);
          own_den[static_cast<std::size_t>(g)] += counts.value(src + p);
        }
      }
      if (progress.on()) {
        double removed_mol = 0.0;
        for (int i = 0; i < n; ++i) {
          const std::int64_t dst = blk.target(i);
          for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)]; p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
            removed_mol += result.removed[static_cast<std::size_t>(dst + p)];
          }
        }
        progress.emit(msg("Finished ", block_label, ": ", whole(removed_mol), " of ", whole(t_all),
                          " molecules (", 100.0 * removed_mol / std::max(t_all, 1.0),
                          "%) attributed to contamination and ambient background"));
      }
      own_num_new[static_cast<std::size_t>(T)] = own_num;
      own_den_new[static_cast<std::size_t>(T)] = own_den;

      if (last_round) {
        // Both removal policies from the same fit: with retention (the
        // induced share stays; written above) and without (it is removed
        // too).
        compute_rates();
        run_chunks(pool, chunks, [&](int begin, int end, int) {
          for (int i = begin; i < end; ++i) {
            const double* th = &Theta[static_cast<std::size_t>(i) * K];
            const std::int64_t dst = blk.target(i);
            for (std::int64_t p = blk.rowptr[static_cast<std::size_t>(i)], src = blk.source(i); p < blk.rowptr[static_cast<std::size_t>(i + 1)]; ++p) {
              const int g = counts.gene[src + p];
              double own = eps_g;
              for (int k = 0; k < K; ++k) own += th[k] * F(k, g);
              const double keep2 = own / std::max(rate_nz[static_cast<std::size_t>(p)], 1e-300);
              result.removed_without_retention[static_cast<std::size_t>(dst + p)] =
                  counts.value(src + p) * (1.0 - keep2);
            }
          }
        });
        for (int i = 0; i < n; ++i) {
          result.ambient_scale[static_cast<std::size_t>(blk.cols[static_cast<std::size_t>(i)])] =
              lam_a > 0.0 ? beta[static_cast<std::size_t>(i)] : 0.0;
        }
        for (int j = 0; j < S_n; ++j) {
          const auto& ps = plist[static_cast<std::size_t>(j)];
          const int pj = ps.pair_index;
          auto& cells_out = result.pair_cells[static_cast<std::size_t>(pj)];
          auto& dose_out = result.pair_dose[static_cast<std::size_t>(pj)];
          auto& alpha_out = result.pair_alpha[static_cast<std::size_t>(pj)];
          auto& rho_out = result.pair_rho[static_cast<std::size_t>(pj)];
          auto& ind_out = result.pair_induced[static_cast<std::size_t>(pj)];
          cells_out.resize(static_cast<std::size_t>(n));
          dose_out.resize(static_cast<std::size_t>(n));
          alpha_out.resize(static_cast<std::size_t>(n));
          rho_out.resize(static_cast<std::size_t>(n));
          ind_out.resize(static_cast<std::size_t>(n));
          GenerativePairSummary summary;
          summary.pair = pj;
          double dose_sum = 0.0;
          int n_exposed = 0;
          for (int i = 0; i < n; ++i) {
            cells_out[static_cast<std::size_t>(i)] = blk.cols[static_cast<std::size_t>(i)];
            dose_out[static_cast<std::size_t>(i)] = Lam[static_cast<std::size_t>(i) * S_n + j];
            alpha_out[static_cast<std::size_t>(i)] = Alpha[static_cast<std::size_t>(i) * S_n + j];
            rho_out[static_cast<std::size_t>(i)] = Rho[static_cast<std::size_t>(i) * S_n + j];
            ind_out[static_cast<std::size_t>(i)] = U[static_cast<std::size_t>(i) * S_n + j] *
                Rho[static_cast<std::size_t>(i) * S_n + j] * M_rowsum[static_cast<std::size_t>(j)];
            const double ti = blk.totals[static_cast<std::size_t>(i)];
            summary.prior_molecules += Lam[static_cast<std::size_t>(i) * S_n + j] * ti;
            summary.posterior_molecules += Alpha[static_cast<std::size_t>(i) * S_n + j] * ti;
            summary.induced_molecules += U[static_cast<std::size_t>(i) * S_n + j] *
                Rho[static_cast<std::size_t>(i) * S_n + j] * ti * M_rowsum[static_cast<std::size_t>(j)];
            if (ps.exposure[static_cast<std::size_t>(i)] > 0.0) {
              dose_sum += Lam[static_cast<std::size_t>(i) * S_n + j];
              ++n_exposed;
            } else {
              summary.prior_unexposed_molecules += Lam[static_cast<std::size_t>(i) * S_n + j] * ti;
            }
          }
          summary.mean_dose_exposed = n_exposed > 0 ? dose_sum / n_exposed : 0.0;
          summary.cross_attributed_molecules = ps.cross_attributed;
          summary.prior_strength = strength[static_cast<std::size_t>(j)];
          summary.nuclear_share = pair_nuclear_share[static_cast<std::size_t>(pj)];
          result.pairs.push_back(summary);
          // the pair's transfer profile and induced profile
          result.pair_profile[static_cast<std::size_t>(pj)] = ps.psi;
          auto& ind_prof = result.pair_induced_profile[static_cast<std::size_t>(pj)];
          ind_prof.assign(static_cast<std::size_t>(G), 0.0);
          if (M_rowsum[static_cast<std::size_t>(j)] > 0.0) {
            for (int g = 0; g < G; ++g) {
              ind_prof[static_cast<std::size_t>(g)] = M(j, g) / M_rowsum[static_cast<std::size_t>(j)];
            }
          }
        }
        for (const auto& row : induced_rows) result.induced.push_back(row);
        // the type's programs, each cell's weights and the ambient profile
        {
          auto& progs = result.type_programs[static_cast<std::size_t>(T)];
          progs.assign(static_cast<std::size_t>(K) * G, 0.0);
          for (int k = 0; k < K; ++k) {
            for (int g = 0; g < G; ++g) progs[static_cast<std::size_t>(k) * G + static_cast<std::size_t>(g)] = F(k, g);
          }
          for (int i = 0; i < n; ++i) {
            auto& w = result.cell_weights[static_cast<std::size_t>(blk.cols[static_cast<std::size_t>(i)])];
            w.assign(static_cast<std::size_t>(K), 0.0);
            for (int k = 0; k < K; ++k) w[static_cast<std::size_t>(k)] = Theta[static_cast<std::size_t>(i) * K + k];
          }
          auto& amb = result.type_ambient_profile[static_cast<std::size_t>(T)];
          amb.assign(static_cast<std::size_t>(G), 0.0);
          if (lam_a > 0.0) {
            for (int g = 0; g < G; ++g) amb[static_cast<std::size_t>(g)] = a_prof[static_cast<std::size_t>(g)];
          }
        }
      }
    }
    for (int sg = 0; sg < n_src; ++sg) {
      std::vector<double> num(static_cast<std::size_t>(G), 0.0), den(static_cast<std::size_t>(G), 0.0);
      bool any = false;
      for (int t = 0; t < n_types; ++t) {
        if (group_of_type[static_cast<std::size_t>(t)] != sg || own_num_new[static_cast<std::size_t>(t)].empty()) continue;
        any = true;
        for (int g = 0; g < G; ++g) {
          num[static_cast<std::size_t>(g)] += own_num_new[static_cast<std::size_t>(t)][static_cast<std::size_t>(g)];
          den[static_cast<std::size_t>(g)] += own_den_new[static_cast<std::size_t>(t)][static_cast<std::size_t>(g)];
        }
      }
      auto& of = own_frac[static_cast<std::size_t>(sg)];
      if (!any) {
        of.clear();
        continue;
      }
      of.assign(static_cast<std::size_t>(G), 0.0);
      for (int g = 0; g < G; ++g) of[static_cast<std::size_t>(g)] = num[static_cast<std::size_t>(g)] / std::max(den[static_cast<std::size_t>(g)], 1.0);
    }
    if (kept_count_profiles && !last_round) {
      // The source profiles of the next round: the bordering cells' counted
      // molecules weighted by what this round kept of them.
      const auto previous = psi_raw;
      build_profiles(&kept_frac);
      double change = 0.0;
      for (std::size_t j = 0; j < pairs.size(); ++j) {
        double tv = 0.0;
        for (int g = 0; g < G; ++g) {
          tv += std::abs(psi_raw[j][static_cast<std::size_t>(g)] - previous[j][static_cast<std::size_t>(g)]);
        }
        change += 0.5 * tv;
      }
      progress.emit(msg("Rebuilt the source profiles from the kept counts of the bordering cells; mean change ",
                        change / std::max<double>(static_cast<double>(pairs.size()), 1.0),
                        " (total variation per pair)"));
    }
  }

  if (progress.on()) {
    double removed_mol = 0.0;
    double total_mol = 0.0;
    for (const double v : result.removed) removed_mol += v;
    for (int c = 0; c < n_cells; ++c) {
      for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) total_mol += counts.value(p);
    }
    progress.emit(msg("Generative fit finished: ", whole(removed_mol), " of ", whole(total_mol),
                      " molecules (", 100.0 * removed_mol / std::max(total_mol, 1.0),
                      "%) removed with induced expression retained; ",
                      count_of(result.induced.size(), "induced source-gene pair")));
  }
  return result;
}

}  // namespace

GenerativeRemoval take_removal(GenerativeResult& result, std::vector<std::int64_t> row_pointer) {
  if (row_pointer.empty() || row_pointer.front() != 0 ||
      static_cast<std::size_t>(row_pointer.back()) != result.removed.size() ||
      result.removed_without_retention.size() != result.removed.size()) {
    throw std::runtime_error("generative: the row pointer does not match the removal of the result");
  }
  GenerativeRemoval out;
  out.row_pointer = std::move(row_pointer);
  out.removed = std::make_shared<std::vector<double>>(std::move(result.removed));
  out.removed_without_retention = std::make_shared<std::vector<double>>(std::move(result.removed_without_retention));
  result.removed = {};
  result.removed_without_retention = {};
  return out;
}

std::vector<double> removal_cell_sums(
    const GenerativeRemoval& removal,
    bool retain_induced,
    bool extended_precision,
    int num_threads) {
  const std::vector<double>& values = removal.values(retain_induced);
  const int n_cells = static_cast<int>(removal.n_cells());
  std::vector<double> out(removal.n_cells(), 0.0);
  parallelize_on_demand(std::max(1, num_threads), n_cells, 4096, [&](int, int start, int length) {
    for (int c = start; c < start + length; ++c) {
      const std::int64_t first = removal.row_pointer[static_cast<std::size_t>(c)];
      const std::int64_t last = removal.row_pointer[static_cast<std::size_t>(c) + 1];
      if (extended_precision) {
        long double sum = 0.0L;
        for (std::int64_t p = first; p < last; ++p) sum += values[static_cast<std::size_t>(p)];
        out[static_cast<std::size_t>(c)] = static_cast<double>(sum);
      } else {
        double sum = 0.0;
        for (std::int64_t p = first; p < last; ++p) sum += values[static_cast<std::size_t>(p)];
        out[static_cast<std::size_t>(c)] = sum;
      }
    }
  });
  return out;
}

namespace {

// The row pointer of a sparse matrix as the view's positions: the entries
// of the cells lie one after another, so the first entry of a cell, the end
// of the cell before it and its position among all entries are one array.
CountsView view_of_arrays(const GenerativeCountArrays& counts) {
  if (counts.n_cells < 0 || counts.indptr == nullptr || counts.indptr[0] != 0 ||
      counts.n_cells > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
    throw std::runtime_error("generative: the row pointer of the counts must start at zero, with one position per cell and one more");
  }
  for (std::int64_t c = 0; c < counts.n_cells; ++c) {
    if (counts.indptr[c + 1] < counts.indptr[c]) {
      throw std::runtime_error("generative: the row pointer of the counts decreases");
    }
  }
  CountsView view;
  view.n_cells = static_cast<int>(counts.n_cells);
  view.n_entries = counts.indptr[counts.n_cells];
  view.begin = counts.indptr;
  view.end = counts.indptr + 1;
  view.offset = counts.indptr;
  view.gene = counts.indices;
  view.values = counts.values;
  return view;
}

}  // namespace

GenerativeResult fit_generative(
    const GenerativeCountArrays& counts,
    int n_genes,
    const std::vector<std::string>& cell_ids,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& options) {
  if (counts.n_cells != static_cast<std::int64_t>(cell_ids.size())) {
    throw std::runtime_error("generative: counts indptr does not match cells");
  }
  return fit_generative_view(view_of_arrays(counts), n_genes, cell_ids, x, y, type_codes, n_types, molecules_parquet,
                             cells_parquet, pairs, factor_to_type, programs_flat, program_type, options);
}

GenerativeResult fit_generative(
    const std::vector<std::int64_t>& counts_indptr,
    const std::vector<int>& counts_indices,
    const std::vector<double>& counts_values,
    int n_genes,
    const std::vector<std::string>& cell_ids,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& options) {
  if (counts_indptr.size() != cell_ids.size() + 1 ||
      counts_indices.size() != counts_values.size() ||
      (!counts_indptr.empty() && counts_indptr.back() != static_cast<std::int64_t>(counts_values.size()))) {
    throw std::runtime_error("generative: counts indptr does not match cells");
  }
  const GenerativeCountArrays arrays{static_cast<std::int64_t>(cell_ids.size()), counts_indptr.data(),
                                     counts_indices.data(), counts_values.data()};
  return fit_generative(arrays, n_genes, cell_ids, x, y, type_codes, n_types, molecules_parquet, cells_parquet,
                        pairs, factor_to_type, programs_flat, program_type, options);
}

GenerativeResult fit_generative(
    const std::vector<int>& counts_indptr,
    const std::vector<int>& counts_indices,
    const std::vector<double>& counts_values,
    int n_genes,
    const std::vector<std::string>& cell_ids,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& options) {
  const std::vector<std::int64_t> indptr(counts_indptr.begin(), counts_indptr.end());
  return fit_generative(indptr, counts_indices, counts_values, n_genes, cell_ids, x, y, type_codes, n_types,
                        molecules_parquet, cells_parquet, pairs, factor_to_type, programs_flat, program_type,
                        options);
}

// ---- the count-level correction as a file ------------------------------------

namespace {

constexpr const char* kCorrectedCountsFormat = "celladmix_corrected_counts/1";
// names are joined with a character that no gene name or cell id holds
constexpr char kNameSeparator = '\x1f';

std::string join_names(const std::vector<std::string>& names) {
  std::string out;
  for (std::size_t i = 0; i < names.size(); ++i) {
    if (names[i].find(kNameSeparator) != std::string::npos) {
      throw std::runtime_error("corrected counts: a gene name or cell id holds the unit separator character");
    }
    if (i > 0) out.push_back(kNameSeparator);
    out += names[i];
  }
  return out;
}

std::vector<std::string> split_names(const std::string& joined, std::size_t n) {
  std::vector<std::string> out;
  if (n == 0) return out;
  std::size_t start = 0;
  while (true) {
    const std::size_t end = joined.find(kNameSeparator, start);
    out.push_back(joined.substr(start, end == std::string::npos ? std::string::npos : end - start));
    if (end == std::string::npos) break;
    start = end + 1;
  }
  if (out.size() != n) throw std::runtime_error("corrected counts: the stored names do not match their number");
  return out;
}

std::int64_t write_corrected_view(
    const CountsView& view,
    const std::vector<std::string>& genes,
    const std::vector<std::string>& cell_ids,
    const GenerativeRemoval& removal,
    bool retain_induced,
    const std::string& path,
    std::int64_t rows_per_group) {
  if (static_cast<std::size_t>(view.n_cells) != cell_ids.size() || removal.n_cells() != cell_ids.size() ||
      removal.n_entries() != view.n_entries) {
    throw std::runtime_error("corrected counts: the removal does not match the counts");
  }
  for (int c = 0; c < view.n_cells; ++c) {
    if (removal.row_pointer[static_cast<std::size_t>(c)] != view.offset[c]) {
      throw std::runtime_error("corrected counts: the removal is not aligned with the entries of the counts");
    }
  }
  const std::vector<double>& removed = removal.values(retain_induced);
  rows_per_group = std::max<std::int64_t>(1, rows_per_group);
  // The id of the cell is a column: each row group stores the ids of its
  // cells once (as the dictionary of the column), so their total size is
  // not bounded by what the footer of a Parquet file may hold. A cell
  // without counts has one row with empty gene, count and corrected fields.
  const auto id_type = arrow::dictionary(arrow::int32(), arrow::utf8());
  const auto schema = arrow::schema({arrow::field("cell_idx", arrow::int32(), false),
                                     arrow::field("cell_id", id_type, false),
                                     arrow::field("gene_idx", arrow::int32(), true),
                                     arrow::field("count", arrow::float64(), true),
                                     arrow::field("corrected", arrow::float64(), true)});
  auto metadata = std::make_shared<arrow::KeyValueMetadata>();
  metadata->Append("celladmix_format", kCorrectedCountsFormat);
  metadata->Append("n_genes", std::to_string(genes.size()));
  metadata->Append("n_cells", std::to_string(cell_ids.size()));
  metadata->Append("retained_induced", retain_induced ? "true" : "false");
  metadata->Append("genes", join_names(genes));
  // written under a temporary name and renamed when complete
  const std::string temporary = path + ".writing";
  auto sink = arrow_unwrap(arrow::io::FileOutputStream::Open(temporary), "Open corrected counts file");
  const auto compression = arrow::util::Codec::IsAvailable(arrow::Compression::ZSTD)
      ? arrow::Compression::ZSTD
      : arrow::Compression::UNCOMPRESSED;
  const auto properties = parquet::WriterProperties::Builder()
      .compression(compression)
      ->max_row_group_length(rows_per_group)
      ->build();
  auto writer = arrow_unwrap(
      parquet::arrow::FileWriter::Open(*schema, arrow::default_memory_pool(), sink, properties),
      "Open corrected counts writer");
  arrow_check(writer->AddKeyValueMetadata(metadata), "Attach the names of the corrected counts");
  // the rows of the row group being filled; `present` is false in the row of a cell without counts
  std::vector<std::int32_t> cell, gene;
  std::vector<double> count, corrected;
  std::vector<bool> present;
  const auto flush = [&]() {
    if (cell.empty()) return;
    const auto int_array = [](const std::vector<std::int32_t>& values, const std::vector<bool>* valid) {
      arrow::Int32Builder builder;
      arrow_check(valid ? builder.AppendValues(values, *valid) : builder.AppendValues(values),
                  "Build a column of corrected counts");
      return arrow_unwrap(builder.Finish(), "Finish a column of corrected counts");
    };
    const auto double_array = [&](const std::vector<double>& values) {
      arrow::DoubleBuilder builder;
      arrow_check(builder.AppendValues(values, present), "Build a column of corrected counts");
      return arrow_unwrap(builder.Finish(), "Finish a column of corrected counts");
    };
    // the ids of the cells of this row group (the rows hold the cells in ascending order), and per row
    // the position of its cell among them
    arrow::StringBuilder ids;
    std::vector<std::int32_t> id_position(cell.size());
    std::int32_t position = -1;
    for (std::size_t i = 0; i < cell.size(); ++i) {
      if (i == 0 || cell[i] != cell[i - 1]) {
        arrow_check(ids.Append(cell_ids[static_cast<std::size_t>(cell[i])]), "Build the cell ids of corrected counts");
        ++position;
      }
      id_position[i] = position;
    }
    const auto id_array = arrow_unwrap(
        arrow::DictionaryArray::FromArrays(id_type, int_array(id_position, nullptr),
                                           arrow_unwrap(ids.Finish(), "Finish the cell ids of corrected counts")),
        "Build the cell id column of corrected counts");
    const auto table = arrow::Table::Make(
        schema, {int_array(cell, nullptr), id_array, int_array(gene, &present), double_array(count), double_array(corrected)});
    arrow_check(writer->WriteTable(*table, rows_per_group), "Write a row group of corrected counts");
    cell.clear();
    gene.clear();
    count.clear();
    corrected.clear();
    present.clear();
  };
  const std::size_t room = static_cast<std::size_t>(std::min<std::int64_t>(rows_per_group, std::max<std::int64_t>(view.n_entries, 1)));
  cell.reserve(room);
  gene.reserve(room);
  count.reserve(room);
  corrected.reserve(room);
  present.reserve(room);
  std::int64_t written = 0;
  for (int c = 0; c < view.n_cells; ++c) {
    std::int64_t at = view.offset[c];
    if (view.begin[c] == view.end[c]) {
      cell.push_back(c);
      gene.push_back(0);
      count.push_back(0.0);
      corrected.push_back(0.0);
      present.push_back(false);
      if (static_cast<std::int64_t>(cell.size()) >= rows_per_group) flush();
    }
    for (std::int64_t p = view.begin[c]; p < view.end[c]; ++p, ++at) {
      const double value = view.value(p);
      cell.push_back(c);
      gene.push_back(view.gene[p]);
      count.push_back(value);
      corrected.push_back(std::max(value - removed[static_cast<std::size_t>(at)], 0.0));
      present.push_back(true);
      ++written;
      if (static_cast<std::int64_t>(cell.size()) >= rows_per_group) flush();
    }
  }
  flush();
  arrow_check(writer->Close(), "Close corrected counts writer");
  arrow_check(sink->Close(), "Close corrected counts file");
  std::filesystem::rename(temporary, path);
  return written;
}

}  // namespace

std::int64_t write_corrected_counts(
    const CellGeneCounts& counts,
    const GenerativeRemoval& removal,
    bool retain_induced,
    const std::string& path,
    std::int64_t rows_per_group) {
  const std::vector<std::int64_t> offset = cell_row_pointer(counts);
  CountsView view;
  view.n_cells = static_cast<int>(counts.n_cells());
  view.n_entries = offset.back();
  view.begin = counts.begin.data();
  view.end = counts.end.data();
  view.offset = offset.data();
  view.gene = counts.gene.data();
  view.whole = counts.count.data();
  return write_corrected_view(view, counts.genes, counts.cell_ids, removal, retain_induced, path, rows_per_group);
}

std::int64_t write_corrected_counts(
    const GenerativeCountArrays& counts,
    const std::vector<std::string>& genes,
    const std::vector<std::string>& cell_ids,
    const GenerativeRemoval& removal,
    bool retain_induced,
    const std::string& path,
    std::int64_t rows_per_group) {
  return write_corrected_view(view_of_arrays(counts), genes, cell_ids, removal, retain_induced, path, rows_per_group);
}

CorrectedCounts read_corrected_counts(const std::string& path) {
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open corrected counts file");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open corrected counts reader");
  auto reader = arrow_unwrap(builder.Build(), "Build corrected counts reader");
  reader->set_use_threads(false);
  const auto file_metadata = reader->parquet_reader()->metadata();
  const auto key_values = file_metadata->key_value_metadata();
  const auto stored = [&](const std::string& key) {
    if (!key_values || !key_values->Contains(key)) {
      throw std::runtime_error("corrected counts: " + path + " is not a file of corrected counts (no " + key + ")");
    }
    return arrow_unwrap(key_values->Get(key), "Read the names of the corrected counts");
  };
  if (stored("celladmix_format") != kCorrectedCountsFormat) {
    throw std::runtime_error("corrected counts: " + path + " has another format than " + kCorrectedCountsFormat);
  }
  CorrectedCounts out;
  out.genes = split_names(stored("genes"), static_cast<std::size_t>(std::stoull(stored("n_genes"))));
  out.cell_ids.assign(static_cast<std::size_t>(std::stoull(stored("n_cells"))), std::string());
  std::vector<bool> named(out.cell_ids.size(), false);
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Read the schema of the corrected counts");
  std::vector<int> columns;
  for (const char* name : {"cell_idx", "gene_idx", "count", "corrected", "cell_id"}) {
    const int idx = schema->GetFieldIndex(name);
    if (idx < 0) throw std::runtime_error(std::string("corrected counts: missing column ") + name);
    columns.push_back(idx);
  }
  const std::size_t n_rows = static_cast<std::size_t>(file_metadata->num_rows());
  out.indptr.assign(out.cell_ids.size() + 1, 0);
  out.indices.reserve(n_rows);
  out.corrected.reserve(n_rows);
  out.counts.reserve(n_rows);
  std::int32_t last_cell = -1;
  for (int group = 0; group < file_metadata->num_row_groups(); ++group) {
    std::shared_ptr<arrow::Table> table;
    arrow_check(reader->ReadRowGroup(group, columns, &table), "Read a row group of corrected counts");
    const auto combined = arrow_unwrap(table->CombineChunks(), "Combine a row group of corrected counts");
    if (combined->num_rows() == 0) continue;
    if (combined->column(4)->type()->id() != arrow::Type::STRING) {
      throw std::runtime_error("corrected counts: the column cell_id of " + path + " does not hold text");
    }
    const auto& cell = static_cast<const arrow::Int32Array&>(*combined->column(0)->chunk(0));
    const auto& gene = static_cast<const arrow::Int32Array&>(*combined->column(1)->chunk(0));
    const auto& count = static_cast<const arrow::DoubleArray&>(*combined->column(2)->chunk(0));
    const auto& corrected = static_cast<const arrow::DoubleArray&>(*combined->column(3)->chunk(0));
    const auto& id = static_cast<const arrow::StringArray&>(*combined->column(4)->chunk(0));
    for (std::int64_t i = 0; i < combined->num_rows(); ++i) {
      const std::int32_t c = cell.Value(i);
      if (c < last_cell || static_cast<std::size_t>(c) >= out.cell_ids.size()) {
        throw std::runtime_error("corrected counts: the rows of " + path + " are not in the order of its cells and genes");
      }
      if (c != last_cell) {
        // the first row of a cell names it
        out.cell_ids[static_cast<std::size_t>(c)] = id.GetString(i);
        named[static_cast<std::size_t>(c)] = true;
        last_cell = c;
      }
      // (the row of a cell without counts has no gene)
      if (gene.IsNull(i)) continue;
      const std::int32_t g = gene.Value(i);
      if (g < 0 || static_cast<std::size_t>(g) >= out.genes.size()) {
        throw std::runtime_error("corrected counts: the rows of " + path + " are not in the order of its cells and genes");
      }
      out.indptr[static_cast<std::size_t>(c) + 1] += 1;
      out.indices.push_back(g);
      out.counts.push_back(count.Value(i));
      out.corrected.push_back(corrected.Value(i));
    }
  }
  for (std::size_t c = 0; c < out.cell_ids.size(); ++c) {
    if (!named[c]) throw std::runtime_error("corrected counts: " + path + " holds no row of one of its cells");
    out.indptr[c + 1] += out.indptr[c];
  }
  return out;
}

GenerativeResult fit_generative(
    const CellGeneCounts& counts,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& options) {
  if (counts.begin.size() != counts.n_cells() || counts.end.size() != counts.n_cells() ||
      counts.n_cells() > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
      counts.n_genes() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    throw std::runtime_error("generative: the counts held in the core do not match their cells");
  }
  // where each cell's entries lie among the entries taken cell after cell
  const std::vector<std::int64_t> offset = cell_row_pointer(counts);
  CountsView view;
  view.n_cells = static_cast<int>(counts.n_cells());
  view.n_entries = offset.back();
  view.begin = counts.begin.data();
  view.end = counts.end.data();
  view.offset = offset.data();
  view.gene = counts.gene.data();
  view.whole = counts.count.data();
  return fit_generative_view(view, static_cast<int>(counts.n_genes()), counts.cell_ids, x, y, type_codes, n_types,
                             molecules_parquet, cells_parquet, pairs, factor_to_type, programs_flat, program_type,
                             options);
}

}  // namespace celladmix
