// The generative fit of a small run against the results stored from the
// build that read the whole molecule table into memory and fitted from the
// arrays of a sparse matrix (generative_identity_digests.inc): every vector
// and table of the result, bit for bit, for several configurations, on one,
// three and eight threads, and for molecule files whose rows are in the
// order of the cells, split over distant stretches, and in no order.
//
// The stored digests are written by this file itself when it is compiled
// with CELLADMIX_IDENTITY_REFERENCE against the sources of that build: the
// one test then prints the lines of generative_identity_digests.inc.

#include "celladmix/generative.hpp"

#include <cstdio>
#include <functional>
#include <iostream>
#include <map>
#include <random>

#include "generative_fixture.hpp"
#include "test_framework.hpp"

#ifndef CELLADMIX_IDENTITY_REFERENCE
#include "celladmix/cell_gene_counts.hpp"
#endif

#if defined(__GLIBC__)
#include <gnu/libc-version.h>
#endif

using namespace celladmix;
using namespace celladmix::test;

namespace {

std::filesystem::path identity_dir(const std::string& stem) {
  static int counter = 0;
  static const unsigned int tag = std::random_device{}();
  auto path = std::filesystem::temp_directory_path() /
      ("celladmix_generative_identity_" + stem + "_" + std::to_string(tag) + "_" + std::to_string(counter++));
  std::filesystem::remove_all(path);
  std::filesystem::create_directories(path);
  return path;
}

// The machine and C library the digests depend on: the fit uses the
// library's exp and log, whose last digits another library may round
// differently.
std::string digest_platform() {
#if defined(__x86_64__) || defined(_M_X64)
  std::string out = "x86_64";
#elif defined(__aarch64__) || defined(_M_ARM64)
  std::string out = "aarch64";
#else
  std::string out = "another machine";
#endif
#if defined(__GLIBC__)
  return out + " glibc " + gnu_get_libc_version();
#else
  return out + " another C library";
#endif
}

// One configuration of the fit on the fixture.
struct Scenario {
  std::string name;
  bool molecules = true;        // fitted with the run's molecule file
  bool nucleus_flag = true;     // the file holds overlaps_nucleus
  std::function<void(GenerativeOptions&, std::vector<GenerativePairSpec>&, const GenerativeRunFixture&)> set;
};

std::vector<Scenario> scenarios() {
  std::vector<Scenario> out;
  out.push_back({"default", true, true, nullptr});
  out.push_back({"no_nucleus_flag", true, false, nullptr});
  out.push_back({"outside_profiles", true, true,
                 [](GenerativeOptions& opt, std::vector<GenerativePairSpec>&, const GenerativeRunFixture&) {
                   opt.profile_compartment = "outside";
                 }});
  out.push_back({"whole_profiles", true, true,
                 [](GenerativeOptions& opt, std::vector<GenerativePairSpec>&, const GenerativeRunFixture&) {
                   opt.profile_compartment = "whole";
                 }});
  out.push_back({"kept_counts_unexposed", true, true,
                 [](GenerativeOptions& opt, std::vector<GenerativePairSpec>&, const GenerativeRunFixture&) {
                   opt.profile_update = "kept_counts";
                   opt.owned_gene_profile = "unexposed";
                   opt.outer_rounds = 3;
                 }});
  out.push_back({"no_molecule_file_clusters", false, true,
                 [](GenerativeOptions& opt, std::vector<GenerativePairSpec>&, const GenerativeRunFixture&) {
                   opt.init_mode = "clusters";
                   opt.n_programs = 3;
                 }});
  out.push_back({"no_molecule_file_kept_counts", false, true,
                 [](GenerativeOptions& opt, std::vector<GenerativePairSpec>&, const GenerativeRunFixture&) {
                   opt.init_mode = "pseudobulk";
                   opt.profile_update = "kept_counts";
                   opt.dose_mode = "marginal";
                 }});
  // source groups (the two outer bands as one group), an ownership level of
  // its own, ownership and a profile given from outside, and a granted gene
  out.push_back({"groups_and_given_decisions", true, true,
                 [](GenerativeOptions& opt, std::vector<GenerativePairSpec>& pairs, const GenerativeRunFixture& fx) {
                   opt.source_codes.resize(fx.type_codes.size());
                   opt.owner_codes.resize(fx.type_codes.size());
                   for (std::size_t c = 0; c < fx.type_codes.size(); ++c) {
                     const int t = fx.type_codes[c];
                     opt.source_codes[c] = t < 0 ? -1 : (t == 1 ? 1 : 0);
                     opt.owner_codes[c] = t < 0 ? -1 : (t == 1 ? 1 : 0);
                   }
                   opt.n_source_types = 2;
                   opt.n_owner_types = 2;
                   opt.source_names = {"outer", "middle"};
                   opt.gene_owner.assign(static_cast<std::size_t>(fx.n_genes), -1);
                   opt.gene_owner2.assign(static_cast<std::size_t>(fx.n_genes), -1);
                   opt.gene_owner[3] = 0;
                   opt.gene_owner[14] = 1;
                   opt.gene_owner2[14] = 0;
                   opt.owner_margin = 1.5;
                   pairs.clear();
                   GenerativePairSpec to_middle;
                   to_middle.source_type = 0;
                   to_middle.target_type = 1;
                   for (int g = 0; g < 10; ++g) to_middle.pool.push_back(g);
                   to_middle.strict = {0, 1, 2};
                   to_middle.induced_grant = {8, 9};
                   GenerativePairSpec to_left;
                   to_left.source_type = 1;
                   to_left.target_type = 0;
                   for (int g = 10; g < 20; ++g) to_left.pool.push_back(g);
                   to_left.strict = {10, 11, 12};
                   to_left.profile.assign(static_cast<std::size_t>(fx.n_genes), 0.0);
                   for (int g = 10; g < 20; ++g) to_left.profile[static_cast<std::size_t>(g)] = (g % 10 < 3 ? 3.0 : 1.0) / 16.0;
                   GenerativePairSpec to_right = to_left;
                   to_right.target_type = 2;
                   to_right.profile.clear();
                   pairs = {to_middle, to_left, to_right};
                 }});
  out.push_back({"fixed_strength_no_ladder", true, true,
                 [](GenerativeOptions& opt, std::vector<GenerativePairSpec>&, const GenerativeRunFixture&) {
                   opt.alpha_prior_strength = 25.0;
                   opt.dose_ladder.clear();
                   opt.use_ambient = false;
                   opt.permute_covariates_seed = 5;
                 }});
  return out;
}

GenerativeOptions identity_options(int threads) {
  GenerativeOptions opt;
  opt.neighbor_k = 12;
  opt.near_min_molecules = 2000.0;
  opt.far_min_molecules = 1e18;
  opt.induced_min_excess = 20.0;
  opt.program_min_molecules = 500.0;
  opt.dose_reference_min_molecules = 2000.0;
  opt.em_iterations = 25;
  opt.num_threads = threads;
  return opt;
}

GenerativeResult run_scenario(const Scenario& sc, const GenerativeRunFixture& fx, const std::string& molecules,
                              const std::string& cells, int threads) {
  auto opt = identity_options(threads);
  auto pairs = fx.pairs;
  if (sc.set) sc.set(opt, pairs, fx);
  return fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y, fx.type_codes,
                        fx.n_types, sc.molecules ? molecules : std::string(), sc.molecules ? cells : std::string(),
                        pairs, {}, {}, {}, opt);
}

#ifndef CELLADMIX_IDENTITY_REFERENCE
// The counts of the fixture held in the core. In place: every cell's entries
// one after another in the order of the cells. Otherwise the cells lie in
// the reverse order with unused entries between them, as the counts of a
// run stored in another order of cells with merged stretches do.
CellGeneCounts core_counts(const GenerativeRunFixture& fx, bool in_place) {
  CellGeneCounts counts;
  counts.cell_ids = fx.cell_ids;
  for (int g = 0; g < fx.n_genes; ++g) counts.genes.push_back("gene_" + std::to_string(g));
  const std::size_t n_cells = fx.cell_ids.size();
  counts.begin.assign(n_cells, 0);
  counts.end.assign(n_cells, 0);
  for (std::size_t k = 0; k < n_cells; ++k) {
    const std::size_t c = in_place ? k : n_cells - 1 - k;
    if (!in_place && k % 5 == 0) {
      // entries that belong to no cell
      counts.gene.push_back(static_cast<std::int32_t>(k % static_cast<std::size_t>(fx.n_genes)));
      counts.count.push_back(1000u);
    }
    counts.begin[c] = static_cast<std::int64_t>(counts.gene.size());
    for (int p = fx.indptr[c]; p < fx.indptr[c + 1]; ++p) {
      counts.gene.push_back(fx.indices[static_cast<std::size_t>(p)]);
      counts.count.push_back(static_cast<std::uint32_t>(fx.values[static_cast<std::size_t>(p)]));
    }
    counts.end[c] = static_cast<std::int64_t>(counts.gene.size());
  }
  return counts;
}

GenerativeResult run_scenario_from_core(const Scenario& sc, const GenerativeRunFixture& fx, const CellGeneCounts& counts,
                                        const std::string& molecules, const std::string& cells, int threads) {
  auto opt = identity_options(threads);
  auto pairs = fx.pairs;
  if (sc.set) sc.set(opt, pairs, fx);
  return fit_generative(counts, fx.x, fx.y, fx.type_codes, fx.n_types, sc.molecules ? molecules : std::string(),
                        sc.molecules ? cells : std::string(), pairs, {}, {}, {}, opt);
}

const std::map<std::string, std::uint64_t>& stored_digests() {
  static const std::map<std::string, std::uint64_t> stored = {
#include "generative_identity_digests.inc"
  };
  return stored;
}

// Whether the stored digests were made on this platform; when not, the
// tests compare the fits with each other and leave the stored digests out.
bool stored_platform() {
  static const bool same = [] {
    const bool match = stored_digests().count("platform/" + digest_platform()) > 0;
    if (!match) {
      std::cout << "[note] the stored digests of the generative fit were made on another platform than "
                << digest_platform() << "; the fits are compared with each other only\n";
    }
    return match;
  }();
  return same;
}

// The digests of the first fit of each scenario in this process, with which
// every other fit of the scenario is compared.
std::map<std::string, std::uint64_t>& first_digests() {
  static std::map<std::string, std::uint64_t> first;
  return first;
}

void require_stored(const std::string& scenario, const GenerativeResult& res, const std::string& how) {
  for (const auto& [group, value] : result_digests(res)) {
    const std::string name = scenario + "/" + group;
    const auto seen = first_digests().emplace(name, value).first;
    if (seen->second != value) {
      throw std::runtime_error("the fit differs from the first fit of its scenario in " + name + " (" + how + ")");
    }
    if (!stored_platform()) continue;
    const auto it = stored_digests().find(scenario + "/" + group);
    if (it == stored_digests().end()) throw std::runtime_error("no stored digest for " + scenario + "/" + group);
    if (it->second != value) {
      throw std::runtime_error("the fit differs from the stored result in " + scenario + "/" + group + " (" + how + ")");
    }
  }
}
#endif

}  // namespace

#ifdef CELLADMIX_IDENTITY_REFERENCE

TEST_CASE("Write the digests of the generative fit of the fixture run") {
  const auto fx = make_generative_run_fixture();
  for (const auto& sc : scenarios()) {
    const auto dir = identity_dir(sc.name);
    const auto [molecules, cells] = write_generative_run(fx, dir, MoleculeOrder::ByCell, 4096, sc.nucleus_flag);
    const auto res = run_scenario(sc, fx, molecules, cells, 1);
    for (const auto& [group, value] : result_digests(res)) {
      std::printf("{\"%s/%s\", 0x%016llxull},\n", sc.name.c_str(), group.c_str(), static_cast<unsigned long long>(value));
    }
    std::filesystem::remove_all(dir);
  }
  std::printf("{\"platform/%s\", 0x0ull},\n", digest_platform().c_str());
}

#else

TEST_CASE("The generative fit of the fixture run equals the stored result on one, three and eight threads") {
  const auto fx = make_generative_run_fixture();
  double removed = 0.0;
  for (const auto& sc : scenarios()) {
    const auto dir = identity_dir(sc.name);
    const auto [molecules, cells] = write_generative_run(fx, dir, MoleculeOrder::ByCell, 4096, sc.nucleus_flag);
    for (const int threads : {1, 3, 8}) {
      const auto res = run_scenario(sc, fx, molecules, cells, threads);
      require_stored(sc.name, res, std::to_string(threads) + " threads");
      if (sc.name == "default" && threads == 1) {
        for (const double v : res.removed) removed += v;
        REQUIRE(!res.induced.empty());
        REQUIRE(res.pairs.size() == fx.pairs.size());
      }
    }
    std::filesystem::remove_all(dir);
  }
  // the fixture exercises the model: molecules are removed, and the nuclear share is fitted
  REQUIRE_GT(removed, 1000.0);
}

TEST_CASE("The generative fit does not depend on the order of the molecule file or its row groups") {
  const auto fx = make_generative_run_fixture();
  for (const auto& sc : scenarios()) {
    if (!sc.molecules) continue;
    for (const auto order : {MoleculeOrder::SplitCells, MoleculeOrder::Shuffled}) {
      for (const int rows : {700, 100000}) {
        const auto dir = identity_dir(sc.name);
        const auto [molecules, cells] = write_generative_run(fx, dir, order, rows, sc.nucleus_flag);
        const auto res = run_scenario(sc, fx, molecules, cells, rows == 700 ? 7 : 2);
        require_stored(sc.name, res, std::string(order == MoleculeOrder::Shuffled ? "shuffled rows" : "split cells") +
                                         ", row groups of " + std::to_string(rows));
        std::filesystem::remove_all(dir);
      }
    }
  }
}

TEST_CASE("The generative fit from counts held in the core equals the stored result of the fit from a matrix") {
  const auto fx = make_generative_run_fixture();
  const auto in_place = core_counts(fx, true);
  const auto scattered = core_counts(fx, false);
  REQUIRE(scattered.gene.size() > in_place.gene.size());
  REQUIRE(scattered.n_entries() == in_place.n_entries());
  for (const auto& sc : scenarios()) {
    const auto dir = identity_dir(sc.name);
    const auto [molecules, cells] = write_generative_run(fx, dir, MoleculeOrder::SplitCells, 4096, sc.nucleus_flag);
    for (const int threads : {1, 3, 8}) {
      require_stored(sc.name, run_scenario_from_core(sc, fx, in_place, molecules, cells, threads),
                     "counts held in the core, " + std::to_string(threads) + " threads");
    }
    require_stored(sc.name, run_scenario_from_core(sc, fx, scattered, molecules, cells, 3),
                   "counts held in the core in another order of cells");
    std::filesystem::remove_all(dir);
  }
}

TEST_CASE("The generative fit takes the arrays of a matrix with a 64-bit row pointer in place") {
  const auto fx = make_generative_run_fixture();
  const auto sc = scenarios().front();
  const auto dir = identity_dir(sc.name);
  const auto [molecules, cells] = write_generative_run(fx, dir, MoleculeOrder::ByCell, 4096, sc.nucleus_flag);
  const std::vector<std::int64_t> indptr(fx.indptr.begin(), fx.indptr.end());
  const auto opt = identity_options(2);
  require_stored(sc.name,
                 fit_generative(indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y, fx.type_codes,
                                fx.n_types, molecules, cells, fx.pairs, {}, {}, {}, opt),
                 "vectors with a 64-bit row pointer");
  const GenerativeCountArrays arrays{static_cast<std::int64_t>(fx.cell_ids.size()), indptr.data(), fx.indices.data(),
                                     fx.values.data()};
  require_stored(sc.name,
                 fit_generative(arrays, fx.n_genes, fx.cell_ids, fx.x, fx.y, fx.type_codes, fx.n_types, molecules, cells,
                                fx.pairs, {}, {}, {}, opt),
                 "arrays read in place");
  // a row pointer that does not start at zero, decreases, or does not match the cells is refused
  for (int kind = 0; kind < 3; ++kind) {
    auto bad = indptr;
    if (kind == 0) bad[0] = 1;
    if (kind == 1) bad[5] = bad[4] - 1;
    if (kind == 2) bad.pop_back();
    bool threw = false;
    try {
      if (kind == 2) {
        fit_generative(bad, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y, fx.type_codes, fx.n_types, "", "",
                       fx.pairs, {}, {}, {}, opt);
      } else {
        const GenerativeCountArrays wrong{static_cast<std::int64_t>(fx.cell_ids.size()), bad.data(), fx.indices.data(),
                                          fx.values.data()};
        fit_generative(wrong, fx.n_genes, fx.cell_ids, fx.x, fx.y, fx.type_codes, fx.n_types, "", "", fx.pairs, {}, {}, {}, opt);
      }
    } catch (const std::runtime_error&) {
      threw = true;
    }
    REQUIRE(threw);
  }
  std::filesystem::remove_all(dir);
}

TEST_CASE("Positions of count entries beyond 2^31 keep their arithmetic") {
  // the row ranges of a type whose entries number more than 2^31: boundaries at the rows that hold each 64th of them
  const std::int64_t per_row = 1500;
  const int n = 4000000;                          // 6 billion entries
  std::vector<std::int64_t> rowptr(static_cast<std::size_t>(n) + 1);
  for (int i = 0; i <= n; ++i) rowptr[static_cast<std::size_t>(i)] = per_row * i;
  REQUIRE_GT(rowptr.back(), std::int64_t(1) << 32);
  const auto bounds = generative_row_chunks(rowptr, n);
  REQUIRE(bounds.size() == 65);
  REQUIRE(bounds.front() == 0);
  REQUIRE(bounds.back() == n);
  for (std::size_t c = 1; c + 1 < bounds.size(); ++c) {
    const std::int64_t target = rowptr.back() / 64 * static_cast<std::int64_t>(c);
    // the last row whose first entry lies at or before the target
    REQUIRE(rowptr[static_cast<std::size_t>(bounds[c])] <= target + 64);
    REQUIRE(rowptr[static_cast<std::size_t>(bounds[c]) + 1] > target - 64);
    REQUIRE(bounds[c] > bounds[c - 1]);
  }
  // a small type is one range, and the ranges of a type below 2^31 entries are those of 32-bit positions
  REQUIRE(generative_row_chunks({0, 10, 20}, 2) == std::vector<int>({0, 2}));
  std::vector<std::int64_t> small(1001);
  for (int i = 0; i <= 1000; ++i) small[static_cast<std::size_t>(i)] = 700 * i;
  const auto small_bounds = generative_row_chunks(small, 1000);
  REQUIRE(small_bounds.size() == 12);             // 700,000 entries in ranges of about 65,536
  for (std::size_t c = 1; c + 1 < small_bounds.size(); ++c) {
    const int target = static_cast<int>(700000ull * c / 11ull);
    REQUIRE(small_bounds[c] == target / 700);
  }
  // the row pointer of counts whose entries lie beyond 2^31 in their arrays
  CellGeneCounts mock;
  mock.cell_ids = {"a", "b", "c"};
  const std::int64_t far = (std::int64_t(1) << 33) + 7;
  mock.begin = {far, 5, far + 100};
  mock.end = {far + 40, 5, far + (std::int64_t(1) << 32)};
  const auto pointer = cell_row_pointer(mock);
  REQUIRE(pointer == std::vector<std::int64_t>({0, 40, 40, 40 + (std::int64_t(1) << 32) - 100}));
  REQUIRE(mock.n_entries() == pointer.back());
}

#endif

