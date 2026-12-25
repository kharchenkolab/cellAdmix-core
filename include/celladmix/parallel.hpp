// Thread pool loops: tasks of uneven cost in any order, and tasks whose
// results are taken in task order; and the number of threads a pass with
// files open on every thread may use.
//
// When tasks fail, the loops throw the error of the task with the smallest
// index (for parallelize_on_demand: of the chunk with the smallest start),
// whichever failed first in time, so that the message does not depend on
// the timing of the threads.

#pragma once

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <vector>

#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

namespace celladmix {

// Run fn(worker, start, length) over the tasks 0 .. n - 1 on up to `workers`
// threads. Tasks are handed out in chunks of `chunk` as threads become free,
// so every thread stays busy when the tasks differ in cost (a split of the
// tasks into one equal range per thread leaves threads idle once their range
// is done). A worker receives several chunks, in no fixed order, and fn is
// called once per chunk: results must not depend on which worker handles a
// task. An exception stops the handing out of chunks; the chunks already
// handed out are finished, and the error of the failed chunk with the
// smallest start is thrown again here (every chunk before it was handed out
// and has run, so this is the first failing chunk in task order).
template <class Fn>
void parallelize_on_demand(int workers, int n, int chunk, Fn&& fn) {
  if (n <= 0) return;
  workers = std::max(1, std::min(workers, n));
  chunk = std::max(1, chunk);
  if (workers == 1) {
    fn(0, 0, n);
    return;
  }
  std::atomic<int> next{0};
  std::exception_ptr error;
  int error_start = n;
  std::mutex error_mutex;
  auto run = [&](int worker) {
    int start = 0;
    try {
      while (true) {
        start = next.fetch_add(chunk);
        if (start >= n) break;
        fn(worker, start, std::min(chunk, n - start));
      }
    } catch (...) {
      std::lock_guard<std::mutex> lock(error_mutex);
      if (start < error_start) {
        error_start = start;
        error = std::current_exception();
      }
      next.store(n);
    }
  };
  std::vector<std::thread> pool;
  pool.reserve(static_cast<std::size_t>(workers));
  for (int worker = 0; worker < workers; ++worker) pool.emplace_back(run, worker);
  for (auto& thread : pool) thread.join();
  if (error) std::rethrow_exception(error);
}

// Run map(worker, task) for tasks 0 .. n_tasks - 1 on up to `threads`
// threads and pass each result to reduce(task, block) on the calling thread
// in task order. A task is handed out only while fewer than `threads` x 2
// tasks are handed out and not yet reduced, and while the cost(task) of
// those tasks together with its own stays within `budget`; a task whose
// cost alone exceeds the budget is handed out when no other task is
// outstanding, so that it runs on its own. The memory of the results that
// wait for the reducer is thus bounded by the budget when cost measures it.
// When map fails for a task, no later task is handed out; the tasks before
// it run and are reduced, and the error of the first failing task (of map
// or of reduce) in task order is thrown again here.
template <class Block, class Map, class Reduce, class Cost>
void ordered_parallel_within(int n_tasks, int threads, std::int64_t budget, Cost&& cost, Map&& map,
                             Reduce&& reduce) {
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
  std::vector<std::int64_t> task_cost(static_cast<std::size_t>(n_tasks), 0);
  int next = 0;              // the next task to hand out
  int reduced = 0;           // tasks reduced
  std::int64_t in_flight = 0;   // cost of the tasks handed out and not reduced
  int failed = n_tasks;      // the first task (in task order) that failed
  std::exception_ptr error;  // its error
  bool done = false;         // the reducer has finished
  // All under the mutex.
  auto may_hand_out = [&]() {
    if (next >= n_tasks || next >= reduced + window) return false;
    if (in_flight == 0) return true;
    return in_flight + std::max<std::int64_t>(0, cost(next)) <= budget;
  };
  auto record_failure = [&](int task) {
    if (task < failed) {
      failed = task;
      error = std::current_exception();
    }
  };

  auto worker = [&](int id) {
    while (true) {
      int task = 0;
      {
        std::unique_lock<std::mutex> lock(mutex);
        work_cv.wait(lock, [&] { return done || failed < n_tasks || next >= n_tasks || may_hand_out(); });
        if (done || failed < n_tasks || next >= n_tasks) return;
        task = next++;
        task_cost[static_cast<std::size_t>(task)] = std::max<std::int64_t>(0, cost(task));
        in_flight += task_cost[static_cast<std::size_t>(task)];
      }
      try {
        Block block = map(id, task);
        std::lock_guard<std::mutex> lock(mutex);
        slots[static_cast<std::size_t>(task)] = std::move(block);
      } catch (...) {
        std::lock_guard<std::mutex> lock(mutex);
        record_failure(task);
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
      // Every task before the first failure was handed out, so the reducer
      // never waits for a task that no thread will run.
      done_cv.wait(lock, [&] { return failed <= task || slots[static_cast<std::size_t>(task)].has_value(); });
      if (failed <= task) break;
      block = std::move(slots[static_cast<std::size_t>(task)]);
      slots[static_cast<std::size_t>(task)].reset();
    }
    bool reduce_failed = false;
    try {
      reduce(task, *block);
    } catch (...) {
      std::lock_guard<std::mutex> lock(mutex);
      record_failure(task);
      reduce_failed = true;
    }
    block.reset();
    {
      std::lock_guard<std::mutex> lock(mutex);
      reduced = task + 1;
      in_flight -= task_cost[static_cast<std::size_t>(task)];
    }
    work_cv.notify_all();
    if (reduce_failed) break;
  }
  {
    std::lock_guard<std::mutex> lock(mutex);
    done = true;
  }
  work_cv.notify_all();
  for (auto& thread : pool) thread.join();
  if (error) std::rethrow_exception(error);
}

// ordered_parallel_within with every task of cost one: at most `threads` x 2
// results wait for the reducer.
template <class Block, class Map, class Reduce>
void ordered_parallel(int n_tasks, int threads, Map&& map, Reduce&& reduce) {
  ordered_parallel_within<Block>(
      n_tasks, threads, std::numeric_limits<std::int64_t>::max(), [](int) { return std::int64_t(1); },
      std::forward<Map>(map), std::forward<Reduce>(reduce));
}

// The soft limit of open files of the process (0 where it cannot be read or
// is unlimited).
inline std::int64_t open_file_soft_limit() {
#if defined(__unix__) || defined(__APPLE__)
  struct rlimit limit {};
  if (getrlimit(RLIMIT_NOFILE, &limit) != 0 || limit.rlim_cur == RLIM_INFINITY) return 0;
  return static_cast<std::int64_t>(limit.rlim_cur);
#else
  return 0;
#endif
}

// Threads for a pass in which each thread holds `files_per_thread` files
// open: at most `threads`, and few enough that the files of all threads
// stay within half the soft limit of open files of the process (the other
// half is left to the rest of the process). At least one thread. When the
// limit lowers the number, a line on the standard error says so; `pass`
// names the pass in it. The results of every pass that uses this do not
// depend on the number of threads.
inline int threads_within_open_file_limit(int threads, int files_per_thread, const std::string& pass) {
  threads = std::max(1, threads);
  files_per_thread = std::max(1, files_per_thread);
  const std::int64_t limit = open_file_soft_limit();
  if (limit <= 0) return threads;
  const std::int64_t allowed = std::max<std::int64_t>(1, limit / 2 / files_per_thread);
  if (static_cast<std::int64_t>(threads) <= allowed) return threads;
  const int lowered = static_cast<int>(allowed);
  std::cerr << "[INFO] " << pass << ": " << lowered << " reader threads instead of " << threads
            << ": each holds " << files_per_thread << " open files, and the process may open " << limit
            << " files (soft limit; half of it is used for the readers)" << std::endl;
  return lowered;
}

}  // namespace celladmix
