# Third-Party Notices

RHBM-GEM
Copyright 2024-2026 Yu-Hsiang Lien

Unless otherwise noted, the original source code, build scripts, example
programs, and documentation in this repository are licensed under the MIT
License. See [`LICENSE`](/LICENSE).

This file summarizes third-party components that may be used when building,
testing, installing, or redistributing the project. It is provided for
attribution and compliance guidance and does not modify the license terms of
this project or of any third-party component.

## Scope and Dependency Selection

- `RHBM_GEM_ENABLE_UMAP` defaults to `ON`; set it to `OFF` to omit `atom_feature_embedding` and avoid resolving the umappp dependency stack.
- The build option `RHBM_GEM_DEP_PROVIDER=SYSTEM` requires system packages for Eigen3, CLI11, SQLite3, and Boost. It also requires `pybind11` plus a Python 3 interpreter/development module when `BUILD_PYTHON_BINDINGS=ON` and GoogleTest when `BUILD_TESTING=ON`. When UMAP is enabled, installed UMAP packages are preferred and each missing UMAP component uses its pinned FetchContent source; this fallback does not apply to Eigen or any other core dependency.
- The build option `RHBM_GEM_DEP_PROVIDER=FETCH` uses CMake `FetchContent` with pinned release sources and SHA256 checksums for Eigen3, CLI11, SQLite3, and Boost. It additionally fetches `pybind11` when `BUILD_PYTHON_BINDINGS=ON`, GoogleTest when `BUILD_TESTING=ON`, and the pinned umappp dependency stack when `RHBM_GEM_ENABLE_UMAP=ON`.
- Release builds define `EIGEN_MPL2_ONLY` to constrain Eigen header usage to MPL-2.0-only subsets.
- In `FETCH` mode, the install/export flow redistributes fetched Eigen, CLI11, Boost, and SQLite artifacts as part of the installed package.
- Any fetched umappp dependency subtree is used to compile the optional `atom_feature_embedding` command, but remains build-only and excluded from the RHBM-GEM install/export flow.

## Components

| Component | Usage in this project | License | Source mode | Upstream license file(s) |
|---|---|---|---|---|
| aarand | Random distributions used transitively by umappp/irlba | MIT | Used only with `RHBM_GEM_ENABLE_UMAP=ON`: installed package preferred in `SYSTEM`, otherwise pinned v1.1.0 fallback; `FETCH` uses pinned v1.1.0 | `https://github.com/LTLA/aarand/blob/v1.1.0/LICENSE` |
| Boost | Math/statistics helper headers and header-only multiprecision for UMAP model responses | Boost Software License 1.0 | Required in both modes: `SYSTEM` mode uses system package discovery; `FETCH` mode provides pinned header fallback | `https://github.com/boostorg/boost/blob/boost-1.90.0/LICENSE_1_0.txt` |
| CLI11 | Command-line parsing | BSD-3-Clause | `SYSTEM` provider uses system package; `FETCH` provider uses pinned FetchContent | `https://github.com/CLIUtils/CLI11/blob/v2.5.0/LICENSE` |
| Eigen | Linear algebra templates | MPL-2.0 (primary), with additional notices in upstream package | `SYSTEM` provider supports `>=5.0.0,<6.0.0`; `FETCH` provider uses pinned 5.0.0; release builds define `EIGEN_MPL2_ONLY` | `https://gitlab.com/libeigen/eigen/-/blob/5.0.0/COPYING.README`, `https://gitlab.com/libeigen/eigen/-/blob/5.0.0/COPYING.MPL2`, `https://gitlab.com/libeigen/eigen/-/blob/5.0.0/COPYING.BSD`, `https://gitlab.com/libeigen/eigen/-/blob/5.0.0/COPYING.LGPL`, `https://gitlab.com/libeigen/eigen/-/blob/5.0.0/COPYING.GPL`, `https://gitlab.com/libeigen/eigen/-/blob/5.0.0/COPYING.APACHE`, `https://gitlab.com/libeigen/eigen/-/blob/5.0.0/COPYING.MINPACK` |
| pybind11 | Python bindings | BSD-3-Clause | Used only when `BUILD_PYTHON_BINDINGS=ON`: `SYSTEM` provider uses system package; `FETCH` provider uses pinned FetchContent | `https://github.com/pybind/pybind11/blob/v3.0.2/LICENSE` |
| SQLite (amalgamation) | Database backend: system SQLite library in `SYSTEM` mode; embedded amalgamation (`sqlite3.c`/`sqlite3.h`) in `FETCH` mode | Public Domain (upstream declaration) | `SYSTEM` provider uses system package; `FETCH` provider uses pinned FetchContent (`sqlite-amalgamation-3490100`) | `https://www.sqlite.org/copyright.html` |
| GoogleTest | Unit tests only | BSD-3-Clause | Used only when `BUILD_TESTING=ON`: `SYSTEM` provider uses system package; `FETCH` provider uses pinned FetchContent | `https://github.com/google/googletest/blob/v1.17.0/LICENSE` |
| irlba | Truncated singular value decomposition used transitively by umappp | MIT | Used only with `RHBM_GEM_ENABLE_UMAP=ON`: installed package preferred in `SYSTEM`, otherwise pinned v3.1.0 fallback; `FETCH` uses pinned v3.1.0 | `https://github.com/libscran/irlba/blob/v3.1.0/LICENSE` |
| knncolle | Euclidean VP-tree nearest-neighbor search used by umappp for `atom_feature_embedding` | MIT | Used only with `RHBM_GEM_ENABLE_UMAP=ON`: installed package preferred in `SYSTEM`, otherwise pinned v3.1.0 fallback; `FETCH` uses pinned v3.1.0 | `https://github.com/knncolle/knncolle/blob/v3.1.0/LICENSE` |
| sanisizer | Integer-size validation used transitively by umappp | MIT | Used only with `RHBM_GEM_ENABLE_UMAP=ON`: installed package preferred in `SYSTEM`, otherwise pinned v0.2.0 fallback; `FETCH` uses pinned v0.2.0 | `https://github.com/LTLA/sanisizer/blob/v0.2.0/LICENSE` |
| subpar | Parallelization abstraction used transitively by umappp | MIT | Used only with `RHBM_GEM_ENABLE_UMAP=ON`: installed package preferred in `SYSTEM`, otherwise pinned v0.5.0 fallback; `FETCH` uses pinned v0.5.0 | `https://github.com/LTLA/subpar/blob/v0.5.0/LICENSE` |
| umappp | Header-only native C++ implementation used by the `atom_feature_embedding` command | BSD-2-Clause | Used only with `RHBM_GEM_ENABLE_UMAP=ON`: installed v3.3.2 preferred in `SYSTEM`, otherwise pinned v3.3.2 fallback; `FETCH` uses pinned v3.3.2 | `https://github.com/libscran/umappp/blob/v3.3.2/LICENSE` |

The bounded LM driver in `src/core/detail/joint_component/BoundedLmDriver.hpp`
contains portions adapted from Eigen 5.0.1's
`NonLinearOptimization/LevenbergMarquardt.h`. That source file retains the
upstream copyright and is covered by [MPL 2.0](https://www.mozilla.org/MPL/2.0/).
Eigen identifies this module as a port of MINPACK. The upstream MINPACK notice
is reproduced below.

## Optional System Dependencies (Not Bundled)

- ROOT (optional plotting features): discovered via `find_package(ROOT ...)` and not bundled in this repository.
- OpenMP runtime (optional parallelism): provided by compiler toolchain or system packages and not bundled in this repository.
- Python 3 interpreter and development module (required only when `BUILD_PYTHON_BINDINGS=ON`): discovered via `find_package(Python ...)` and not bundled in this repository.

## Redistribution Notes

- Keep `LICENSE` and this file in source and binary distributions.
- In `FETCH` installs or binary packages, account for the fetched Eigen, CLI11, Boost, and SQLite artifacts redistributed by the install/export rules.
- Preserve copyright and license notices required by third-party licenses.
- If shipping binaries, include attribution/notice documents and the applicable upstream third-party license texts in the package and/or accompanying documentation.
- If enabling optional system integrations such as ROOT, OpenMP, or Python, verify the selected local packages' license terms separately because they are not bundled by this repository.
- If distributing large data artifacts (for example `.sqlite` datasets), verify data-source-specific license terms separately from software license compliance.

## MINPACK Notice

This product includes software developed by the University of Chicago, as
Operator of Argonne National Laboratory.

```text
Minpack Copyright Notice (1999) University of Chicago.  All rights reserved

Redistribution and use in source and binary forms, with or
without modification, are permitted provided that the
following conditions are met:

1. Redistributions of source code must retain the above
copyright notice, this list of conditions and the following
disclaimer.

2. Redistributions in binary form must reproduce the above
copyright notice, this list of conditions and the following
disclaimer in the documentation and/or other materials
provided with the distribution.

3. The end-user documentation included with the
redistribution, if any, must include the following
acknowledgment:

   "This product includes software developed by the
   University of Chicago, as Operator of Argonne National
   Laboratory.

Alternately, this acknowledgment may appear in the software
itself, if and wherever such third-party acknowledgments
normally appear.

4. WARRANTY DISCLAIMER. THE SOFTWARE IS SUPPLIED "AS IS"
WITHOUT WARRANTY OF ANY KIND. THE COPYRIGHT HOLDER, THE
UNITED STATES, THE UNITED STATES DEPARTMENT OF ENERGY, AND
THEIR EMPLOYEES: (1) DISCLAIM ANY WARRANTIES, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO ANY IMPLIED WARRANTIES
OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE, TITLE
OR NON-INFRINGEMENT, (2) DO NOT ASSUME ANY LEGAL LIABILITY
OR RESPONSIBILITY FOR THE ACCURACY, COMPLETENESS, OR
USEFULNESS OF THE SOFTWARE, (3) DO NOT REPRESENT THAT USE OF
THE SOFTWARE WOULD NOT INFRINGE PRIVATELY OWNED RIGHTS, (4)
DO NOT WARRANT THAT THE SOFTWARE WILL FUNCTION
UNINTERRUPTED, THAT IT IS ERROR-FREE OR THAT ANY ERRORS WILL
BE CORRECTED.

5. LIMITATION OF LIABILITY. IN NO EVENT WILL THE COPYRIGHT
HOLDER, THE UNITED STATES, THE UNITED STATES DEPARTMENT OF
ENERGY, OR THEIR EMPLOYEES: BE LIABLE FOR ANY INDIRECT,
INCIDENTAL, CONSEQUENTIAL, SPECIAL OR PUNITIVE DAMAGES OF
ANY KIND OR NATURE, INCLUDING BUT NOT LIMITED TO LOSS OF
PROFITS OR LOSS OF DATA, FOR ANY REASON WHATSOEVER, WHETHER
SUCH LIABILITY IS ASSERTED ON THE BASIS OF CONTRACT, TORT
(INCLUDING NEGLIGENCE OR STRICT LIABILITY), OR OTHERWISE,
EVEN IF ANY OF SAID PARTIES HAS BEEN WARNED OF THE
POSSIBILITY OF SUCH LOSS OR DAMAGES.
```
