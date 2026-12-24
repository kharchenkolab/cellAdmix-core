// The part of the cellAdmix-core C++ library that other tools may rely on.
//
// A tool that links the installed library (find_package(celladmix CONFIG),
// target celladmix::core) and includes only this header uses the functions
// and types listed below. CELLADMIX_INTERFACE_VERSION increases with every
// change of this list, whether a name, an argument or a meaning changes or a
// declaration is added, so the number names one exact set of declarations.
// Every other header of the library is internal to cellAdmix and may change
// with any version. docs/interface.md describes the same list for readers of
// the documentation.
//
// What the interface covers:
//
//   Version
//     CELLADMIX_VERSION, kCelladmixVersion   version of the headers
//     version()                              version of the linked library
//     CELLADMIX_INTERFACE_VERSION,
//     kCelladmixInterfaceVersion             version of this interface
//     interface_version()                    the same, from the library
//
//   Input store (input_store.hpp)
//     InputStoreManifest, read_input_store_manifest(store_dir)
//       the store's store.json: source type and path, the content signature
//       of the source files, the molecule file with its size, signature and
//       number of rows, molecule, cell and gene counts, and the column flags.
//     input_file_content_signature(path)
//       the content signature of one file, independent of its location and
//       file times; the store records it for every source file.
//     InputStoreSourceRowsOptions, InputStoreSourceRows,
//     read_input_store_source_rows(store_dir, options)
//       for every row of the source molecule file, whether the store holds
//       it as a molecule.
//
//   Xenium feature classification (xenium.hpp)
//     XeniumLoadOptions (feature_classes, panel_feature_classes,
//       keep_non_gene, and the row filters crops, cell_filter, gene_filter,
//       min_qv, keep_unassigned)
//     with_xenium_panel_controls(options, bundle_dir)
//       fills panel_feature_classes from the bundle's gene_panel.json.
//     xenium_keeps_feature(options, name, codeword_category, is_gene)
//       whether a feature enters the gene matrix.
//     xenium_parse_bool(value, default)
//       the boolean reading of Xenium text columns such as is_gene.
//
//   Corrections (run_store.hpp)
//     CorrectionRemovalOptions, CorrectionRemoval,
//     read_correction_removal(corrected_run, options)
//       for every molecule of the input, whether a stored correction kept
//       it, removed it, or did not see it, in the order of the input.
//     CorrectionSourceRowsOptions, CorrectionSourceRows,
//     read_correction_source_rows(corrected_run_or_removal_file, options)
//       the same for every row of the source molecule file, with the size,
//       content signature and number of rows of that file and the identity
//       of the correction; read from a corrected run or from a removal file.
//     write_correction_removal_file(rows, path)
//       writes that result as a removal file, one Parquet file that is read
//       without the runs and the store.

#pragma once

#include "celladmix/input_store.hpp"
#include "celladmix/run_store.hpp"
#include "celladmix/types.hpp"
#include "celladmix/version.hpp"
#include "celladmix/xenium.hpp"

#define CELLADMIX_INTERFACE_VERSION 2

namespace celladmix {

inline constexpr int kCelladmixInterfaceVersion = CELLADMIX_INTERFACE_VERSION;

// Version string of the linked library. A tool can compare it with
// CELLADMIX_VERSION to check that headers and library belong together.
const char* version();

// Interface version of the linked library.
int interface_version();

}  // namespace celladmix
