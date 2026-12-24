// Bridge and membrane scoring of a persisted run.
//
// A score uses a capped number of cell pairs per pair of cell types, so it
// needs the molecules of the sampled cells only. The functions here choose
// the candidate pairs from a per-cell summary of the molecule table
// (run_stream.hpp), read the molecules of the sampled cells from
// molecules.parquet, and run the test on them; the result equals that of the
// test on a table of all molecules. A table of all (or all filtered)
// molecules is loaded only where the candidates themselves need every
// molecule: with a crop or region filter, and for bridge scoring with
// molecule_global candidates.

#pragma once

#include <string>

#include "celladmix/bridge.hpp"
#include "celladmix/membrane.hpp"
#include "celladmix/run_store.hpp"
#include "celladmix/types.hpp"

namespace celladmix {

// Whether a score of the run with these load options reads the molecules of
// sampled cells only (true) or loads a table of all molecules that pass the
// filters (false). Setting the environment variable
// CELLADMIX_SCORE_WHOLE_TABLE (to anything but 0) selects the table for
// every score; the tests of the bindings use it to compare the two.
bool run_score_reads_sampled_cells(const RunLoadOptions& load);

// Bridge scoring of a run under its own labels or an ensemble member's
// (load.ensemble_member). `cells` is the run's cell table (load_run_cells)
// with the cell types to score against.
BridgeTestResult score_bridge_run(
    const std::string& run_path_or_dir,
    const CellTable& cells,
    const RunLoadOptions& load,
    const BridgeTestOptions& options);

// Membrane scoring of a run, as score_bridge_run.
MembraneTestResult score_membrane_run(
    const std::string& run_path_or_dir,
    const CellTable& cells,
    const RunLoadOptions& load,
    const MembraneImageOptions& image_options,
    const MembraneTestOptions& options);

}  // namespace celladmix
