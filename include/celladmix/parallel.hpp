// Thread pool loops: tasks of uneven cost in any order, and tasks whose
// results are taken in task order.

#pragma once

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <exception>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

namespace celladmix {

// Run fn(worker, start, length) over the tasks 0 .. n - 1 on up to `workers`
// threads. Tasks are handed out in chunks of `chunk` as threads become free,
// so every thread stays busy when the tasks differ in cost (a split of the
// tasks into one equal range per thread leaves threads idle once their range
// is done). A worker receives several chunks, in no fixed order, and fn is
// called once per chunk: results must not depend on which worker handles a
// task. The first exception stops the loop and is thrown again here.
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
  std::mutex error_mutex;
  auto run = [&](int worker) {
    try {
      while (true) {
        const int start = next.fetch_add(chunk);
        if (start >= n) break;
        fn(worker, start, std::min(chunk, n - start));
      }
    } catch (...) {
      std::lock_guard<std::mutex> lock(error_mutex);
      if (!error) error = std::current_exception();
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

}  // namespace celladmix
