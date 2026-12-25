# Third-Party Notices

SISim as a whole is licensed under the [Apache License 2.0](LICENSE).
Files ported or derived from third-party code keep their original copyright
notice and license in addition to the Apache-2.0 notice for SISim
modifications. This file lists every such file.

## Licenses

| ID | Upstream | License text |
| --- | --- | --- |
| `ngspice-bsd` | ngspice 47, Modified BSD portions | [licenses/ngspice-BSD-3-Clause.txt](licenses/ngspice-BSD-3-Clause.txt) |
| `sparse-1.3` | ngspice 47, `src/maths/sparse` (Kundert) | [licenses/Sparse-1.3.txt](licenses/Sparse-1.3.txt) |
| `scikit-rf-bsd` | scikit-rf, `skrf/vectorFitting.py` | [licenses/scikit-rf-BSD-3-Clause.txt](licenses/scikit-rf-BSD-3-Clause.txt) |

## Not used as source

| Upstream | License | Policy |
| --- | --- | --- |
| ngspice `src/maths/KLU` (KLU, AMD, BTF, COLAMD from SuiteSparse 3.7.0) | LGPL-2.1 | Independent implementation from published papers; used only as behavioral and numerical reference. No code is copied or translated. |
| ngspice `src/frontend/numparam`, `src/tclspice.c` | LGPL | Not ported. |
| ngspice `src/xspice/icm/table` | GPL-2.0+ | Not ported. |
| ngspice `src/osdi` | MPL-2.0 | Not ported. |

## Derived files

| SISim file | Upstream file(s) | License ID | Modifications |
| --- | --- | --- | --- |
| `crates/sisim-linalg/src/markowitz/mod.rs` | `src/maths/sparse/spalloc.c`, `spbuild.c`, `spfactor.c`, `spsolve.c` | `sparse-1.3` | Rust safe port with `SparseLu` trait wrapper |
| `crates/sisim-linalg/src/markowitz/matrix.rs` | `src/maths/sparse/spalloc.c`, `spbuild.c`, `spdefs.h` | `sparse-1.3` | Arena-backed orthogonal linked-list storage in safe Rust |
| `crates/sisim-linalg/src/markowitz/factor.rs` | `src/maths/sparse/spfactor.c` | `sparse-1.3` | Markowitz pivot selection, threshold pivoting, and numeric refactor in Rust |
| `crates/sisim-linalg/src/markowitz/solve.rs` | `src/maths/sparse/spsolve.c` | `sparse-1.3` | Forward/backward and transpose sparse solves in Rust |
| `crates/sisim-engine/src/tline_ideal.rs` | `src/spicelib/devices/tra/traload.c` | `ngspice-bsd` | Branin characteristic ideal transmission line runtime in safe Rust |
| `crates/sisim-fit/src/spice.rs` | `skrf/vectorFitting.py` (`write_spice_subcircuit_s`) | `scikit-rf-bsd` | Frequency-normalized state-space broadband S-parameter to SPICE subcircuit synthesis in safe Rust |
