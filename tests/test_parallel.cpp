// Tests of the thread pool loops of parallel.hpp: the order of the results,
// the bound on the work handed out, the error that is reported when tasks
// fail, and the number of threads allowed by the limit of open files.

#include "celladmix/parallel.hpp"

#include "test_framework.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#if defined(__linux__)
#include <sys/resource.h>
#endif

using namespace celladmix;

namespace {

template <class Call>
std::string thrown_message(Call&& call) {
  try {
    call();
  } catch (const std::exception& error) {
    return error.what();
  }
  return std::string();
}

void pause_ms(int ms) { std::this_thread::sleep_for(std::chrono::milliseconds(ms)); }

}  // namespace

TEST_CASE("ordered_parallel reduces every task once and in task order on any number of threads") {
  for (const int threads : {1, 2, 3, 8, 40}) {
    std::vector<int> order;
    ordered_parallel<int>(
        37, threads,
        [&](int, int task) {
          if (task % 5 == 0) pause_ms(1);
          return task * task;
        },
        [&](int task, int& value) {
          REQUIRE(value == task * task);
          order.push_back(task);
        });
    REQUIRE(order.size() == 37);
    for (int task = 0; task < 37; ++task) REQUIRE(order[static_cast<std::size_t>(task)] == task);
  }
}

TEST_CASE("ordered_parallel_within keeps the cost handed out and not reduced within the budget") {
  // Costs of 1 to 9 against a budget of 12: at most 12 at a time, except a
  // task above the budget, which runs alone; the task order is kept.
  std::vector<std::int64_t> cost;
  for (int task = 0; task < 60; ++task) cost.push_back(1 + (task * 7) % 9);
  cost[20] = 30;   // above the budget
  cost[45] = 12;   // exactly the budget
  for (const int threads : {2, 4, 8}) {
    std::atomic<std::int64_t> outstanding{0};
    std::atomic<std::int64_t> most{0};
    std::atomic<int> alone_violations{0};
    std::vector<int> order;
    ordered_parallel_within<int>(
        60, threads, 12, [&](int task) { return cost[static_cast<std::size_t>(task)]; },
        [&](int, int task) {
          const std::int64_t now = outstanding.fetch_add(cost[static_cast<std::size_t>(task)]) +
              cost[static_cast<std::size_t>(task)];
          std::int64_t seen = most.load();
          while (now > seen && !most.compare_exchange_weak(seen, now)) {
          }
          if (cost[static_cast<std::size_t>(task)] > 12 && now != cost[static_cast<std::size_t>(task)]) {
            alone_violations.fetch_add(1);
          }
          pause_ms(1 + task % 3);
          return task;
        },
        [&](int task, int& value) {
          REQUIRE(value == task);
          order.push_back(task);
          outstanding.fetch_sub(cost[static_cast<std::size_t>(task)]);
        });
    REQUIRE(order.size() == 60);
    for (int task = 0; task < 60; ++task) REQUIRE(order[static_cast<std::size_t>(task)] == task);
    REQUIRE(alone_violations.load() == 0);
    REQUIRE(most.load() <= 30);
    // Without the task above the budget the outstanding cost stays within it.
    std::atomic<std::int64_t> most_small{0};
    std::atomic<std::int64_t> outstanding_small{0};
    ordered_parallel_within<int>(
        60, threads, 12, [&](int task) { return task == 20 ? std::int64_t(5) : cost[static_cast<std::size_t>(task)]; },
        [&](int, int task) {
          const std::int64_t c = task == 20 ? 5 : cost[static_cast<std::size_t>(task)];
          const std::int64_t now = outstanding_small.fetch_add(c) + c;
          std::int64_t seen = most_small.load();
          while (now > seen && !most_small.compare_exchange_weak(seen, now)) {
          }
          pause_ms(1);
          return task;
        },
        [&](int task, int&) { outstanding_small.fetch_sub(task == 20 ? 5 : cost[static_cast<std::size_t>(task)]); });
    REQUIRE(most_small.load() <= 12);
    REQUIRE(most_small.load() > 1);   // several tasks did run side by side
  }
  // One task larger than the budget, as a file of one large row group.
  int reduced = 0;
  ordered_parallel_within<int>(
      1, 8, 4, [](int) { return std::int64_t(1000); }, [](int, int task) { return task; },
      [&](int, int&) { ++reduced; });
  REQUIRE(reduced == 1);
}

TEST_CASE("ordered_parallel reports the error of the first failing task, not of the first to fail in time") {
  for (const int threads : {1, 2, 4, 8}) {
    for (int round = 0; round < 5; ++round) {
      std::vector<int> reduced;
      const auto message = thrown_message([&] {
        ordered_parallel<int>(
            20, threads,
            [&](int, int task) {
              if (task == 3) {
                pause_ms(30);   // fails last in time
                throw std::runtime_error("task 3");
              }
              if (task == 5 || task == 6) throw std::runtime_error("task " + std::to_string(task));
              return task;
            },
            [&](int task, int&) { reduced.push_back(task); });
      });
      REQUIRE(message == "task 3");
      REQUIRE(reduced == std::vector<int>({0, 1, 2}));
    }
    // An error of the reducer before the first failing task of map wins.
    const auto reduce_first = thrown_message([&] {
      ordered_parallel<int>(
          20, threads,
          [&](int, int task) {
            if (task == 9) throw std::runtime_error("map 9");
            return task;
          },
          [&](int task, int&) {
            if (task == 4) throw std::runtime_error("reduce 4");
          });
    });
    REQUIRE(reduce_first == "reduce 4");
  }
}

TEST_CASE("parallelize_on_demand reports the error of the first failing chunk") {
  for (const int workers : {1, 2, 4, 8}) {
    for (int round = 0; round < 5; ++round) {
      const auto message = thrown_message([&] {
        parallelize_on_demand(workers, 40, 2, [&](int, int start, int length) {
          for (int task = start; task < start + length; ++task) {
            if (task == 2) {
              pause_ms(30);
              throw std::runtime_error("task 2");
            }
            if (task >= 10 && task % 7 == 0) throw std::runtime_error("task " + std::to_string(task));
          }
        });
      });
      REQUIRE(message == "task 2");
    }
  }
}

#if defined(__linux__)
TEST_CASE("The threads holding files open stay within half the limit of open files") {
  struct rlimit before {};
  REQUIRE(getrlimit(RLIMIT_NOFILE, &before) == 0);
  REQUIRE(threads_within_open_file_limit(8, 11, "test") ==
          std::min<std::int64_t>(8, std::max<std::int64_t>(1, open_file_soft_limit() / 2 / 11)));
  struct rlimit low = before;
  low.rlim_cur = std::min<rlim_t>(200, before.rlim_max);
  REQUIRE(setrlimit(RLIMIT_NOFILE, &low) == 0);
  std::ostringstream captured;
  auto* old = std::cerr.rdbuf(captured.rdbuf());
  const int many = threads_within_open_file_limit(64, 11, "Votes of a test");
  const int few = threads_within_open_file_limit(4, 11, "Votes of a test");
  const int one = threads_within_open_file_limit(8, 500, "Votes of a test");
  std::cerr.rdbuf(old);
  REQUIRE(setrlimit(RLIMIT_NOFILE, &before) == 0);
  if (low.rlim_cur == 200) {
    REQUIRE(many == 9);   // 200 / 2 / 11
    REQUIRE(captured.str().find("Votes of a test: 9 reader threads instead of 64") != std::string::npos);
  }
  REQUIRE(few == 4);
  REQUIRE(one == 1);
}
#endif
