// Version of cellAdmix-core.
//
// CELLADMIX_VERSION is the one place where the version is written. The CMake
// project, the CMake package version file, the Python package metadata
// (python/pyproject.toml reads this line) and celladmix::kCelladmixVersion
// take it from here; r/DESCRIPTION repeats it, and the CMake configuration
// and the R tests check that the two agree.

#pragma once

#define CELLADMIX_VERSION "0.1.0"
