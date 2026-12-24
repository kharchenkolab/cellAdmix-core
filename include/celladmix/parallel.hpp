// Thread pool loop for tasks of uneven cost.

#pragma once

#include <algorithm>
#include <atomic>
#include <exception>
#include <mutex>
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

}  // namespace celladmix
