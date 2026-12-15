# GMS portable: MCP and NCP mapping and sparse Jacobian evaluation

Release: `gms_portable` v1.1 (see `VERSION`). MATLAB problem serialization: `gms-standalone-mcp-v1.1`.

This package accompanies the manuscript **A Portable C++17 Framework for Evaluating Scalarized GAMS Mixed Complementarity Problems**. It provides a standalone C++17 parser, expression evaluator, MCP equation–variable matching, and reverse-mode automatic differentiation for a restricted class of scalarized GAMS files. The same core is accessible through MATLAB MEX, a native shared library, Python, Julia, and a MATLAB/GNU Octave subprocess bridge.

The package includes 598 source files (597 supported scalarized MCP instances), the `TE.mat` benchmark database, evaluation and validation scripts, and recorded numerical results. For 333 MCPs with one-sided variable bounds, it provides equivalent same-dimension nonlinear complementarity problem (NCP) mappings and Jacobians.

**Standalone evaluation requires no GAMS installation, GAMS license, PATH executable, or complementarity solver.** GAMS is required only to regenerate independent reference evaluations. The standard evaluation workflows evaluate mappings and derivatives without invoking a complementarity solver. An optional NLsolve.jl example demonstrates integration with an existing MCP solver on three selected instances; it is illustrative and makes no solver-performance claims.

## Authors

- Morteza Kimiaei
- Vyacheslav Kungurtsev
- Claudia Sagastizábal
- Mikhail Solodov

## Associated manuscript

M. Kimiaei, V. Kungurtsev, C. Sagastizábal,
and M. Solodov (2026).

**A Portable C++17 Framework for Evaluating
Scalarized GAMS Mixed Complementarity Problems.**

[arXiv:2612.10059](https://arxiv.org/abs/2612.10059)

## Citation

If you use this software or its benchmark database
in your research, please cite the associated manuscript.
See [CITATION.cff](CITATION.cff) for citation metadata.

## License

The original GMS Portable software is licensed under the Apache License, Version 2.0 (Apache-2.0). See the LICENSE file for details.

Third-party benchmark files are subject to their respective copyright and licensing terms.

## Contents

1. [Requirements](#1-requirements)
2. [Package structure](#2-package-structure)
3. [Build and native regression tests](#3-build-and-native-regression-tests)
4. [Supported scalar GAMS semantics](#4-supported-scalar-gams-semantics)
5. [Sparse Jacobians and numerical conventions](#5-sparse-jacobians-and-numerical-conventions)
6. [MATLAB MEX interface](#6-matlab-mex-interface)
7. [MATLAB and GNU Octave portable bridge](#7-matlab-and-gnu-octave-portable-bridge)
8. [Python interface](#8-python-interface)
9. [Julia interface](#9-julia-interface)
10. [MCP benchmark database and evaluation reports](#10-mcp-benchmark-database-and-evaluation-reports)
11. [Cross-language diagnostics](#11-cross-language-diagnostics)
12. [Same-dimension MCP-to-NCP evaluation](#12-same-dimension-mcp-to-ncp-evaluation)
13. [Derivative validation](#13-derivative-validation)
14. [Independent GAMS reference generation and comparison](#14-independent-gams-reference-generation-and-comparison)
15. [Reproducibility and recorded evidence](#15-reproducibility-and-recorded-evidence)

## 1. Requirements

The reported native validation environment is Linux. Install only the dependencies needed for the interface you intend to use.

- A C++17 compiler, CMake >= 3.13, and a build tool such as Make or Ninja.
- Python >= 3.10 with NumPy and SciPy for Python bindings, sparse matrices, and native Python audits. Install dependencies with `python3 -m pip install -r requirements.txt`.
- MATLAB and a compatible C++ MEX compiler for the MATLAB MEX interface.
- GNU Octave or MATLAB for the subprocess bridge and `.m` reporting scripts.
- Julia 1.x with its standard `SparseArrays` library for the optional Julia interface.
- NLsolve.jl 4.5.1 for the optional Julia MCP solver integration example in Section 9; install it separately as described there. It is not required for mapping or Jacobian evaluation.
- TeX Live `pdflatex`, with `geometry`, `booktabs`, `longtable`, `array`, `fontenc`, and `lmodern`, for optional PDF reports. CSV and TeX output do not require a PDF build.
- GNU `timeout` for the optional remaining-case timeout diagnostic.
- GAMS with CONVERT and `gdxdump` only for independent reference generation or refreshed GDX exports (Section 14).
- Tim Mitchell's external `gradCheck` package for the optional MATLAB directional derivative diagnostic (Section 13).
- Bash and the Linux command-line utilities used by the independent GAMS workflow. The strict `VERIFY_ALL.py --final-release` mode requires all host environments, PDF reporting, gradCheck and GAMS; ordinary evaluation does not (Section 15).

Unless explicitly stated otherwise, run all commands from the extracted `gms_portable/` root. Replace `/path/to/gms_portable` with your actual directory. Generated binaries and local build directories are not distributed.

## 2. Package structure

### Native library and portable interfaces

| File | Purpose |
|---|---|
| `CMakeLists.txt` | C++17 native build and CTest configuration |
| `gms_api.cpp` | Shared-library API, including native CSR Jacobians |
| `gms_cli.cpp` | Basic native command-line evaluator |
| `gms_matrix_cli.cpp` | Native dense/CSR matrix exporter |
| `gms_portable.py`, `gms_matrix_py.py` | Python ctypes interface and matrix exporter |
| `GMSPortable.jl`, `gms_matrix_jl.jl` | Julia interface and matrix exporter |
| `GMSbridge.m` | MATLAB/Octave subprocess interface |
| `requirements.txt` | Python dependencies |
| `test_portable.py` | Python MCP regressions |
| `test_scalar_semantics.py` | Analytical scalar syntax, matching, power and derivative regressions |

### MCP and NCP workflows

| File | Purpose |
|---|---|
| `RUN_ALL.m`, `RUN_REPORTS.m`, `STATlatex.m` | MCP smoke test, original/interior evaluation and CSV/TeX/PDF reports |
| `RUN_SPARSE_REMAINING.m` | Remaining-case interior diagnostics and dimensional exclusions |
| `TESTbridge.m` | Bridge smoke tests |
| `TESTall_multilang.m`, `RUN_MULTILANG.m` | Cross-language evaluation diagnostics |
| `run_mcp_audit.py` | Native MCP metadata and sparse evaluation audit |
| `MCP2NCP.m`, `GMSNCPbridge.m` | One-sided affine transformation and MATLAB/Octave NCP bridge |
| `TESTncp_portable.m` | NCP algebra and sparse smoke tests |
| `RUN_NCP_ALL.m`, `RUN_NCP_REPORTS.m` | MATLAB/Octave projected/interior NCP reports and selection audit |
| `gms_ncp_portable.py`, `test_ncp_portable.py` | Python NCP wrapper and regression tests |
| `run_ncp_reports.py` | Python NCP CSV/TeX/PDF reports and selection audit |
| `GMSNCPPortable.jl`, `test_ncp_portable.jl` | Julia NCP wrapper and smoke test |
| `run_nlsolve_examples.jl` | Optional NLsolve.jl MCP solver integration example |
| `run_derivative_validation.py` | Bound-aware finite differences and optional external-reference import |
| `RUN_GAMS_ALL_MCP.sh`, `compare_gams_references.py` | Independent GAMS reference generation and numerical comparison |

### MATLAB MEX sources and utilities (`gms_standalone_mex/`)

| File | Purpose |
|---|---|
| `gms_mcp_core.hpp` | Shared parser, expression compiler, matching, evaluator and reverse differentiation |
| `mex_common.hpp` | MATLAB conversion, serialization and validation |
| `gms_init_mex.cpp`, `gms_F_mex.cpp`, `gms_J_mex.cpp` | MATLAB initialization, mapping and sparse Jacobian entry points |
| `build_gms_mex.m` | MEX build script |
| `core_test.cpp`, `smoke_v1.cpp` | Standalone C++ diagnostics |
| `billups1_example.gms` | Minimal scalar MCP fixture |
| `test_billups.m`, `test_partial_matching.m`, `test_v1_regressions.m` | MATLAB regression tests |
| `test_all_gms_crashdiag.m` | Batch crash diagnostic with stage checkpoints |
| `build_MCPLIB_TE_from_GMS.m`, `verify_MCPLIB_GMS_TE.m` | MCP database construction and verification |
| `audit_MCPLIB_NCP_candidates.m`, `classify_mcp_for_ncp.m` | NCP eligibility audit and bound classification |
| `mcp_to_ncp_transform.m`, `gms_ncp_F.m`, `gms_ncp_J.m` | MATLAB MEX affine NCP callbacks |
| `build_MCPLIB_NCP_TE.m`, `verify_MCPLIB_NCP_TE.m` | Separate MATLAB NCP database construction and verification |
| `RUN_DERIVATIVE_VALIDATION.m` | MATLAB/MEX finite-difference diagnostics |
| `RUN_GRADCHECK_VALIDATION.m`, `gms_gradcheck_callback.m` | Optional external gradCheck driver and adapter |

### Data, recorded results and release files

| File or directory | Purpose |
|---|---|
| `TE.mat` | Metadata for 597 supported MCPs; solver-result records are empty or unevaluated |
| `MCPLIB/` | Benchmark GAMS source collection, including the excluded indexed `pies.gms` |
| `gams_reference/` | Optional external `.npz`/`.mat` reference imports (create if absent) |
| `results_multilang_TE_all/` | Recorded MCP evaluations and native audit |
| `results_ncp_TE_all/` | Recorded NCP evaluations and selection audit |
| `results_derivative_validation/` | Recorded finite-difference diagnostics |
| `results_gams_reference_all/` | Independent GAMS references, generation status, logs and comparison results |
| `README.md` | Unified package documentation |
| `VERSION` | Package release identifier |
| `VERIFY_ALL.py` | Unified verification driver, isolated builds and audits, optional fresh references, and strict release checks |
| `SHA256SUMS.txt` | Distribution integrity manifest |
| `build/` | Locally generated CMake targets (not distributed) |

## 3. Build and native regression tests

```bash
cd /path/to/gms_portable
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
python3 -m pip install -r requirements.txt  # needed for Python workflows
```

The native build produces `libgms_portable.so`, `gms_cli`, `gms_matrix_cli`, `core_test`, and `smoke_v1` on Linux.

Run the minimal native CSR example:

```bash
./build/gms_matrix_cli --csr \
    gms_standalone_mex/billups1_example.gms \
    /tmp/gms_cpp_csr.txt
head -n 3 /tmp/gms_cpp_csr.txt
./build/gms_cli gms_standalone_mex/billups1_example.gms
```

The fixture is a one-dimensional MCP with `x0 = 0`, `l = 0`, `u = +Inf`, and `F(x) = (x-1)^2 - 1.01`. Its analytical values at the initial point are `F(0) = -0.01` and `J(0) = -2` (up to floating-point rounding).

Run the native and Python regressions:

```bash
(cd build && ctest --output-on-failure)
python3 test_portable.py
python3 test_scalar_semantics.py
python3 test_ncp_portable.py
```

The scalar-semantics suite contains 11 test methods covering multiple analytical and rejection cases. These include scalar parsing, operator precedence, directive rejection, fixed-variable restoration, matching, distinct power conventions, `errorf`, and nonsmooth derivative conventions. See Section 15 for the recorded execution status.

## 4. Supported scalar GAMS semantics

The evaluator supports scalar variable and equation declarations, scalar equations with `=E=`, `=G=`, `=L=`, or `=N=`, numeric `.l`, `.lo`, `.up`, and `.fx` attributes, and a unique MCP Model/Solve selection. Scalar `.m` assignments and selected-model `.limrow`/`.limcol` assignments are accepted but do not affect evaluation. Binary and integer declarations are interpreted as continuous variables with their declaration bounds, not as discrete optimization variables.

General indexed model generation, sets, aliases, symbolic sums/products, parameters, tables, conditional compilation, includes, and arbitrary execution logic are unsupported. Model-affecting directives are rejected; only permitted presentation directives may be ignored. Whole-line `*` comments in column 1 and `$ontext`/`$offtext` blocks are removed; indented multiplication stars are retained. The parser rejects unsupported model-affecting statements and post-solve statements. `eps` is interpreted as arithmetic zero, not as GAMS extended-range sparse-record metadata.

The input `pies.gms` is indexed and intentionally excluded. Its scalarized counterpart `pies1.gms` is supported.

### Equation–variable matching

The mapping component is the left-hand side minus the right-hand side of its paired scalar equation. The equation sense is metadata; `=L=` rows are not negated. MCP complementarity conditions are determined by the paired variable bounds under the supported sense/bound checks.

The parser installs explicit `equation.variable` pairs, rejects duplicate or incompatible pairs, removes explicitly matched fixed columns and their paired rows, and restores fixed variables at their common finite bounds even when their stored levels are stale. Unused declarations are omitted. Unmatched used fixed variables become constants. All remaining unmatched used nonfixed variables must be free and all remaining unmatched rows must be equalities. Counts must agree. Rows in selected-model order are paired with free variables in declaration order, and the final rows are aligned with the reduced variable order. This implementation does not reproduce every GAMS `REDEF` diagnostic.

For example, `MCPLIB/cammcf1.gms` contains 243 selected equations, 232 explicit pairs, 11 bare rows (`e231` through `e241`), 11 unmatched free variables (`x270` through `x280`), and additional unmatched fixed constants. Following fixed-pair reduction, the expected MATLAB metadata are `P.n = 242`, `P.nFull = 280`, and `P.matchingMode = 'explicit-plus-free-auto'`.

### Expressions and powers

Supported operations include arithmetic, trigonometric and hyperbolic functions, logarithms, exponentials, square roots, `sqr`, `abs`, `min`, `max`, `sign`, `mod`, rounding functions, `erf`, and `errorf`. Exponentiation `**` (or evaluator alias `^`) is left-associative: `2**2**3 = 64` and `-2**2 = -4`.

| Form | Supported interpretation |
|---|---|
| `power(a,N)` | Constant integer exponent; negative bases permitted |
| `rpower(a,b)`, `a**b`, `a^b` | Real power with nonnegative base |
| `vcpower(a,B)` | Nonnegative base and constant exponent |
| `cvpower(A,b)` | Nonnegative constant base |
| `erf(a)` | Gaussian error function |
| `errorf(a)` | Standard normal CDF; `errorf(0)=1/2` |

The four power functions retain their distinct zero-base conventions. In particular, `power(0,0)`, `rpower(0,0)`, and `vcpower(0,0)` equal 1, whereas `cvpower(0,b)` equals 0 for finite `b`, including zero. Domain-invalid operations may return nonfinite values.

The MATLAB-owned problem structure `P` uses the serialization signature `gms-standalone-mcp-v1.1`. Its expression matrices contain five columns `[op,a,b,var,value]`, with one-based child/variable indices (zero for unused fields). Opcode 6 (`POW`) represents integer power; opcodes 32–35 are `RPOWER`, `VCPOWER`, `CVPOWER`, and `ERRORF`. There are 36 operation codes (0–35). Initialize problems using MEX binaries compiled from the matching release; `P` is not a public interchange format. Do not mix saved structures from incompatible serialization formats.

## 5. Sparse Jacobians and numerical conventions

The native library exports zero-based compressed sparse row (CSR) arrays without forming a dense intermediate Jacobian. Python exposes SciPy CSR matrices; Julia converts to its native sparse representation; the portable MATLAB/Octave bridge constructs a real sparse matrix when called with `'Sparse',true`. The MATLAB MEX interface assembles sparse CSC matrices. Host-level MATLAB and Julia indices are one-based.

Sparse storage is numerical rather than structural: zero entries are omitted, and the number of stored entries may depend on the evaluation point. Nonfinite derivative entries are retained. For large problems, avoid the dense Jacobian API and dense matrix exports.

Norms in the reports are the vector infinity norm `max_i abs(F_i)` and induced matrix infinity norm `max_i sum_j abs(J_ij)`, not the maximum absolute Jacobian entry.

Reverse accumulation returns the classical Jacobian when all evaluated primitives are differentiable and forward/reverse computations are finite. At primitive nonsmooth points the implementation uses documented graph conventions: `abs(0)` propagates zero; binary `min`/`max` ties split weights equally; rounding and sign primitives propagate zero; and `mod(a,b)` uses local factors `1` and `-trunc(a/b)` away from jumps. Such graph derivatives need not be classical derivatives or elements of the Clarke generalized Jacobian of the composed mapping. Discontinuous primitives carry no generalized-derivative claim.

The shared-library Python/Julia bindings keep a native problem object. MATLAB MEX stores `P` in MATLAB and reconstructs and validates expression graphs on each callback. `GMSbridge.m` launches external processes instead of preserving in-process native handles. No timing speedup is claimed.

Floating-point domain violations can propagate `NaN` or `Inf`; bound feasibility does not ensure expression-domain validity. In MATLAB/Octave, explicitly reject nonfinite results if required:

```matlab
if any(~isfinite(F(:))) || any(~isfinite(nonzeros(J)))
    error('Nonfinite mapping or Jacobian');
end
```

## 6. MATLAB MEX interface

This route requires MATLAB with a compatible C++ compiler, but does not require the CMake shared-library build or GAMS. From MATLAB:

```matlab
cd('/path/to/gms_portable/gms_standalone_mex');
mex -setup C++
clear gms_init_mex gms_F_mex gms_J_mex
build_gms_mex
clear gms_init_mex gms_F_mex gms_J_mex
rehash
which gms_init_mex -all
which gms_F_mex -all
which gms_J_mex -all
```

The build script uses the classic matrix API (`-R2017b`) and C++17 with `-O2`. On 64-bit Linux, MATLAB produces `.mexa64` files. Do not assume MATLAB MEX binaries will load in GNU Octave; use the portable bridge there.

Evaluate the example:

```matlab
[x0,l,u,P] = gms_init_mex('billups1_example.gms');
F = gms_F_mex(P,x0);
J = gms_J_mex(P,x0);
assert(strcmp(P.magic,'gms-standalone-mcp-v1.1'));
assert(issparse(J));
assert(norm(F+0.01,inf)<1e-12 && norm(J+2,inf)<1e-12);
```

Check the partially matched benchmark and run the MATLAB regressions:

```matlab
folder = fullfile(fileparts(pwd),'MCPLIB');
[x,l,u,P] = gms_init_mex(fullfile(folder,'cammcf1.gms'));
F = gms_F_mex(P,x);
J = gms_J_mex(P,x);
fprintf('n=%d nFull=%d matching=%s ||F||inf=%g nnz(J)=%d\n', ...
    P.n,P.nFull,P.matchingMode,norm(F,inf),nnz(J));
test_billups;
test_partial_matching;
test_v1_regressions;
S = test_all_gms_crashdiag(folder);  % full batch; resource-intensive
```

The batch diagnostic checkpoints initialization, mapping and Jacobian stages to localize failures. Treat `P` as opaque; integer-field and topology validation do not make it an untrusted public serialization format. See Section 15 for validation boundaries.

## 7. MATLAB and GNU Octave portable bridge

Build the native library first (Section 3). Start Octave if using that host:

```bash
octave --no-gui --quiet
```

From MATLAB or Octave:

```matlab
cd('/path/to/gms_portable');
file = fullfile(pwd,'gms_standalone_mex','billups1_example.gms');
r = GMSbridge('cpp',file,'Sparse',true);
assert(issparse(r.J));
assert(norm(r.F+0.01,inf)<1e-12 && norm(r.J+2,inf)<1e-12);
```

The returned fields include `x0`, `lb`, `ub`, `x`, `F`, `J`, `n`, `language`, and `commandOutput`. Select another point using `'X',x`. For example:

```matlab
r = GMSbridge('cpp',file,'X',0.25,'Sparse',true);
```

To compare language backends (install the relevant interpreters and dependencies first):

```matlab
a = GMSbridge('cpp',file,'Sparse',true);
b = GMSbridge('python',file,'Sparse',true);
c = GMSbridge('julia',file,'Sparse',true);
assert(norm(a.F-b.F,inf)<1e-10 && norm(a.F-c.F,inf)<1e-10);
assert(norm(a.J-b.J,inf)<1e-10 && norm(a.J-c.J,inf)<1e-10);
TESTbridge({'cpp','python','julia'},file);
```

`TESTbridge` defaults to `python3` and `julia` on PATH. Omit unavailable languages or specify a custom interpreter in a direct bridge call:

```matlab
p = GMSbridge('python',file,'Python','/my/env/bin/python');
j = GMSbridge('julia',file,'Julia','/usr/bin/julia','X',0.25);
```

No MATLAB `pyenv`, embedded Python or embedded Julia runtime is needed. The bridge uses `system()` and temporary decimal-text interchange files, with automatic cleanup. Dense exports have `n` rows and `n+5` columns; sparse exports contain metadata and Jacobian triplets. Each call incurs subprocess startup, so the bridge is intended for testing, evaluation and batch reporting rather than high-frequency solver callbacks. Use MEX or the native bindings for repeated in-process evaluation.

If CMake fails, check the compiler and build tools. If Python cannot import NumPy/SciPy, use an interpreter with the installed dependencies. If Julia is missing, omit it from the test. On POSIX, the bridge quotes input and executable paths, including spaces.

## 8. Python interface

After Section 3, run:

```bash
python3 test_portable.py
python3 gms_matrix_py.py --csr \
    gms_standalone_mex/billups1_example.gms /tmp/gms_py_csr.txt
head -n 3 /tmp/gms_py_csr.txt
```

Direct API usage:

```python
from gms_portable import MCP

with MCP('gms_standalone_mex/billups1_example.gms') as p:
    x = p.x0.copy()
    F = p.F(x)
    J = p.J_sparse(x)  # scipy.sparse.csr_matrix
    print(p.n, F, J.nnz, abs(J).sum(axis=1).max())
```

The context manager releases the native object; alternatively call `p.close()` explicitly. See Section 12 for the NCP wrapper and Sections 10 and 13 for batch audits.

## 9. Julia interface

After building the native library:

```bash
julia gms_matrix_jl.jl --csr \
    gms_standalone_mex/billups1_example.gms /tmp/gms_jl_csr.txt
head -n 3 /tmp/gms_jl_csr.txt
```

Direct API usage:

```julia
include("GMSPortable.jl")
using .GMSPortable
using SparseArrays
p = MCP("gms_standalone_mex/billups1_example.gms")
try
    F = residual(p,p.x0)
    J = jacobian_sparse(p,p.x0)
    println((length(F),size(J),nnz(J)))
finally
    close!(p)
end
```

The final Linux release verification passed the Julia dense/CSR Billups matrix-exporter and NCP regression tests. Julia also participated in the limited cross-language parity checks described in Section 11. The Julia NCP example appears in Section 12.

### Optional NLsolve.jl MCP solver integration

The optional driver `run_nlsolve_examples.jl` demonstrates use of NLsolve.jl's MCP solver with the portable Julia interface. The mapping and sparse Jacobian are evaluated by `GMSPortable.jl` and the native C++ shared library. This example is separate from the standard mapping and derivative evaluation workflows.

Install NLsolve.jl once:

```bash
julia -e 'using Pkg; Pkg.add(PackageSpec(name="NLsolve", version="4.5.1"))'
```

After building the native shared library (Section 3), run the three default examples from the package root:

```bash
julia run_nlsolve_examples.jl
```

The default instances are:

- `gms_standalone_mex/billups1_example.gms`
- `MCPLIB/cycle1.gms`
- `MCPLIB/munson42.gms`

For `billups1_example`, the driver uses an initial point of `1.5` instead of the original GAMS starting level of zero. The other default instances use the starting levels stored in their GAMS files.

The driver uses NLsolve's smooth MCP reformulation and trust-region method, with `ftol = 1e-8` and a maximum of 1,000 iterations. It reports the iteration count, NLsolve convergence flag, and the infinity norm of the natural MCP residual,
`norm(x - clamp(x - F(x), lb, ub), Inf)`. The separate residual check is satisfied only when the solution and mapping are finite and this residual is no larger than `ftol`. A solver convergence flag alone is therefore not treated as the residual check.

You can pass other scalarized GAMS files relative to the package root; supplying file arguments replaces the three defaults. For example:

```bash
julia run_nlsolve_examples.jl MCPLIB/cycle1.gms MCPLIB/munson42.gms
```

The driver is an integration example, not a benchmark of solver performance. Its results depend on the selected instances, starting points, and solver settings.

## 10. MCP benchmark database and evaluation reports

### Database and construction

`TE.mat` contains the scalar structure `TE`, with 597 benchmark records in `TE.problem`, keyed by problem names. Each record includes `x`, `gmsfile`, `dim`, `l`, and `u`, as well as parser metadata. The `gmsfile` paths are relative to the package root and identify the bundled sources under `MCPLIB/`.

```matlab
S = load('TE.mat');
names = sort(fieldnames(S.TE.problem));
q = S.TE.problem.(names{1});
disp(q.dim);
disp(q.gmsfile);
```

If parser semantics or bound defaults change, rebuild the database rather than relying on stale metadata. After building the MEX files, the following commands construct a separate database and verify it:

```matlab
addpath('gms_standalone_mex');
[TE,report] = build_MCPLIB_TE_from_GMS( ...
    fullfile(pwd,'MCPLIB'),fullfile(pwd,'generated_MCP_TE'));
verify_MCPLIB_GMS_TE(fullfile(pwd,'generated_MCP_TE','TE.mat'),597);
```

The distributed `TE.mat` is not overwritten by this command. Replace it only after confirming the reconstructed metadata and validation results.

### Native Python MCP audit

```bash
python3 run_mcp_audit.py
```

The audit checks stored dimensions, full dimensions, initial points, bounds and matching modes against the source files, then evaluates the mapping and native sparse Jacobian under the dimension policy. New outputs go to `results_mcp_runs/` by default. Options include `--output-dir`, `--max-dimension`, and `--delta`.

### MATLAB/Octave reports

```matlab
reports = RUN_ALL('MaxProblems',10, ...
    'OutputDir','results_mcp_smoke','BuildPDF',true,'Verbose',true);
reports = RUN_ALL('MaxDimension',10000, ...
    'Sparse',true,'BuildPDF',true,'Verbose',true);
disp(reports.original);
disp(reports.interior);
```

`RUN_ALL` runs a native CSR smoke test and calls `RUN_REPORTS`, which invokes `STATlatex` for original and interior points. For an original-only report:

```matlab
STATlatex('OutputDir',fullfile(pwd,'results_mcp_runs'), ...
    'InitialPointMode','original','Sparse',true,'MaxDimension',10000);
```

New report files in `results_mcp_runs/` are:

- `results_norms.csv`, `results.tex`, `results.pdf` (original points).
- `results_interior_norms.csv`, `results_interior.tex`, `results_interior.pdf` (interior points).

Use `'BuildPDF',false` if `pdflatex` is not available. The full report includes 597 rows, including five dimension exclusions. Archived reports are in `results_multilang_TE_all/`.

### Evaluation policy and recorded MCP results

The resource rule is strictly `n < 10000`, not `n <= 10000`. Exclusions are deliberate and do not establish that the sparse engine cannot handle the larger dimensions.

| Excluded problem (`SKIP_DIMENSION`) | Dimension |
|---|---:|
| `opt_cont5111_defx0` | 16384 |
| `tinloilp1_defx0` | 25597 |
| `tinloilp2_defx0` | 26065 |
| `tinloilp3_defx0` | 25201 |
| `tinloilp4_defx0` | 33121 |

At original supplied starts, 589 of the 592 eligible MCPs evaluate finitely and three are nonfinite. For interior diagnostics, the native audit projects onto the bounds and perturbs active finite bounds by `delta = 1e-6`. The three initially nonfinite cases recover at the interior points:

| Problem | Dimension | `norm(F,inf)` | `norm(J,inf)` |
|---|---:|---:|---:|
| `pgvon1052_defx0` | 105 | 12.2158568 | 65209.1656 |
| `pgvon1062_defx0` | 106 | 24.3396027 | 65209.1973 |
| `spillmcp1_defx0` | 110 | 8.46092099 | 501 |

To diagnose these cases and the five exclusions separately:

```matlab
RUN_SPARSE_REMAINING('MaxDimension',10000,'Resume',false);
```

The original report must retain the three `NONFINITE` statuses. The interior report is a separate evaluation, not a replacement of the original starting points. `OK` indicates finite evaluation, not a complementarity solution or independent derivative accuracy.

## 11. Cross-language diagnostics

`TESTall_multilang.m` evaluates the same scalar source and points through selected C++, Python and Julia backends. It can use `MCPLIB/` directly or the distributed `TE.mat`. Its dense evaluation limit is distinct from the sparse benchmark dimension rule.

Small preflight from a terminal:

```bash
octave --no-gui --quiet --eval "r=TESTall_multilang('ProblemDir',fullfile(pwd,'MCPLIB'),'MaxProblems',10,'MaxDenseN',200,'Resume',false);disp(r)"
```

After a successful preflight, run the larger diagnostic in a separate output directory:

```bash
octave --no-gui --quiet --eval "r=TESTall_multilang('ProblemDir',fullfile(pwd,'MCPLIB'),'MaxDenseN',350,'OutputDir',fullfile(pwd,'results_multilang_full'),'Resume',true);disp(r)"
```

For the TE-driven workflow, from MATLAB/Octave:

```matlab
r = TESTall_multilang('TEFile',fullfile(pwd,'TE.mat'), ...
    'OutputDir',fullfile(pwd,'results_multilang_TE'), ...
    'MaxProblems',10,'MaxDenseN',200,'Resume',false);
disp(r);
```

If Julia is unavailable, specify `'Languages',{'cpp','python'}`. `RUN_MULTILANG.m` is the provided TE-driven runner using all three backends, `MaxDenseN=350`, `Resume=true`, and `NumPoints=2`. Use a fresh output directory or clear the preflight results before running it to avoid mixing configurations.

The default `NumPoints=2` selects the source initial point and a small deterministic bound-feasible perturbation. `multilang_results.csv` contains one row per problem/backend/point, with statuses including `PASS`, `MISMATCH`, `ERROR`, and `SKIP_DENSE_LIMIT`. The implementation uses elementwise mixed absolute and relative tolerances (`AbsTol=1e-10`, `RelTol=1e-9` by default). Changing points, dimensions, tolerances or backends requires a fresh `OutputDir` or `Resume=false`.

Matching NaNs or infinities do not establish mathematical derivative accuracy. Reported timings include process startup, parsing and matrix interchange; they are not isolated mapping or AD timings. Agreement between wrappers around the same C++ core checks host adaptation and marshalling, not independent GAMS fidelity. The final release verification used `--parity-limit 10` with `MaxDenseN=350` and two evaluation points. In each of the MATLAB and GNU Octave host runs, 24 backend/point comparisons passed and 18 problem/backend records were skipped by the dense dimension limit. These counts do not represent 24 distinct problems; comprehensive cross-language parity remains unverified.

## 12. Same-dimension MCP-to-NCP evaluation

### Mathematical transformation

The original MCP uses mapping `F(x)` and variable bounds `l <= x <= u`. A same-dimension standard NCP reformulation is available only if every active variable has exactly one finite bound.

For a lower-only variable set `s_i=+1`, `c_i=l_i`; for an upper-only variable set `s_i=-1`, `c_i=u_i`. With `S=diag(s)`, the equivalent NCP is

$$
 x=c+Sy,\qquad y\geq 0,\qquad
 G(y)=SF(c+Sy),\qquad J_G(y)=SJ_F(c+Sy)S.
$$

The NCP requires `y >= 0`, `G(y) >= 0`, and `y_i G_i(y) = 0` for every component. Its starting point is `y0=max(S*(x0-c),0)` componentwise. The interior diagnostic changes only zero coordinates of `y0` to `delta=1e-6`. Projection and interior perturbation change evaluation points, not the mapping or solution set. Free and double-bounded MCPs are excluded from this particular same-dimension reformulation.

### MATLAB and GNU Octave

From the package root after the native build:

```matlab
TESTncp_portable;
q = GMSNCPbridge('cpp', ...
    'gms_standalone_mex/billups1_example.gms','Sparse',true);
assert(issparse(q.JG));
assert(norm(q.G+0.01,inf)<1e-12 && norm(q.JG+2,inf)<1e-12);

short = RUN_NCP_ALL('MaxProblems',10,'BuildPDF',true);
reports = RUN_NCP_ALL('MaxDimension',10000, ...
    'BuildPDF',true,'Verbose',true);
disp(reports.original);
disp(reports.interior);
```

`RUN_NCP_ALL` calls `TESTncp_portable` and `RUN_NCP_REPORTS`. New report files are written to `results_ncp_runs/`. For a full audit, each main report contains exactly 333 eligible NCP rows:

- `ncp_results_norms.csv`, `ncp_results.tex`, `ncp_results.pdf` (projected starts).
- `ncp_results_interior_norms.csv`, `ncp_results_interior.tex`, `ncp_results_interior.pdf` (interior starts).
- `ncp_selection_audit.csv` (all 597 MCP entries).

### Python

```bash
python3 test_ncp_portable.py
python3 gms_ncp_portable.py gms_standalone_mex/billups1_example.gms
python3 run_ncp_reports.py --max-problems 10 --pdf
python3 run_ncp_reports.py --pdf
```

The `--max-problems` option selects the first eligible NCPs after filtering. Omit `--pdf` to generate CSV/TeX without PDF compilation. Use `--output-dir` to isolate runs.

```python
from gms_ncp_portable import NCP

with NCP('gms_standalone_mex/billups1_example.gms') as p:
    y = p.point('interior', delta=1e-6)
    G = p.G(y)
    JG = p.J_sparse(y)
    print(p.n, p.transform.kind, G, JG.nnz)
```

### Julia

```bash
julia test_ncp_portable.jl
```

```julia
include("GMSNCPPortable.jl")
using .GMSNCPPortable
p = NCP("gms_standalone_mex/billups1_example.gms")
try
    y = ncp_point(p; mode="interior", delta=1e-6)
    println(ncp_residual(p,y))
    println(ncp_jacobian_sparse(p,y))
finally
    close!(p)
end
```

### Separate MATLAB/MEX NCP database (optional)

The portable NCP workflows classify the MCP database on demand and do not require a separate NCP database. For MATLAB/MEX users, the separate database utilities remain available. After building MEX, from the package root:

```matlab
addpath('gms_standalone_mex');
R = audit_MCPLIB_NCP_candidates(fullfile(pwd,'TE.mat'));
[TE,report] = build_MCPLIB_NCP_TE( ...
    fullfile(pwd,'TE.mat'),fullfile(pwd,'generated_NCP_TE','TE.mat'));
verify_MCPLIB_NCP_TE(fullfile(pwd,'generated_NCP_TE','TE.mat'),inf);
```

The audit is read-only. The builder writes a separate database with transformation metadata (`sign`, `shift`, `kind`) and callbacks `gms_ncp_F.m` and `gms_ncp_J.m`; it does not rewrite the original GAMS sources or MCP database.

### Recorded NCP results

The full 597-MCP collection admits 333 same-dimension NCPs: 269 native NCPs, 64 lower-bound-shifted NCPs, and no upper-bound-reflected corpus instances. The remaining problems are 77 double-bounded MCPs and 187 MCPs containing free active variables, according to the classification rule. The resource filter removes one double-bounded and four free-variable cases before classification.

| Status after dimension filtering | Projected starts | Interior points |
|---|---:|---:|
| `OK` | 332 | 333 |
| `NONFINITE` | 1 | 0 |
| `SKIP_DIMENSION` | 5 | 5 |
| `SKIP_DOUBLE_BOUNDED` | 76 | 76 |
| `SKIP_FREE` | 183 | 183 |
| Total audit entries | 597 | 597 |

The sole nonfinite projected-start NCP is `spillmcp1_defx0`. All 333 NCPs evaluate finitely at the interior points. The selection audit classifies the 333 eligible problems as `OK`; the evaluation report separately records the nonfinite projected start. Archived Python NCP reports are in `results_ncp_TE_all/`. The norm `normJGinf` is the induced row-sum norm.

MATLAB/MEX transformation checks and native Python evaluations are distinct experiments. The final Linux release verification completed the full MATLAB and GNU Octave NCP report workflows, with the expected projected/interior status counts, and passed the MATLAB/MEX database integration and Julia NCP regression. No NCP solver is invoked.

## 13. Derivative validation

The package provides local bound-aware finite-difference diagnostics, optional external-reference comparisons, and separate corpus-wide GAMS/CONVERT validation (Section 14).

The default finite-difference set consists of `billups1.gms`, `dirkse11.gms`, `choi1.gms`, `trig1.gms`, `bertsekas1.gms`, and `cammcf1.gms`. These cases exercise arithmetic, transcendental functions, powers, fixed variables and matching modes.

### Python finite-difference run (no GAMS)

```bash
python3 run_derivative_validation.py
```

The driver uses `rho = eps^(1/3)` and the scale factors `0.1, 1, 10`. For coordinate `j`, the nominal increment is `h = scale*rho*max(1,abs(x_j))`; the actual forward/backward increments respect the bounds. Where both increments are available, the weighted two-sided formula uses the forward and backward slopes with opposite increment weights. Otherwise, a one-sided formula is used.

New outputs go to `results_derivative_runs/` by default:

- `finite_difference_details.csv`
- `gams_reference_comparison.csv`
- `derivative_validation_summary.csv`
- `derivative_validation_summary.tex`

Archived results are in `results_derivative_validation/`. The default run without optional reference files reports `PENDING_EXTERNAL_REFERENCE` for the optional import workflow, not a successful independent comparison.

At the nominal scale, the reported results are:

| Stencil | Columns | Maximum scaled error | Unresolved/failed evaluations |
|---|---:|---:|---:|
| Two-sided | 252 | 6.78835e-9 | 0 |
| One-sided | 31 | 6.05543e-6 | 0 |

Across the three step scales, 849 evaluations were resolved (283 columns at each scale). The final Python and MATLAB/MEX runs reproduced these counts and the reported nominal-scale maxima. The drivers report numerical discrepancies and unresolved/failed evaluations; they do not impose an explicit finite-difference error acceptance threshold. Thus completion without unresolved evaluations is not an independent tolerance-based pass claim.

### MATLAB/MEX finite-difference run (no GAMS)

After the MEX build, from the package root:

```matlab
addpath('gms_standalone_mex');
RUN_DERIVATIVE_VALIDATION('OutputDir',fullfile(pwd,'results_derivative_runs'));
```

Outputs are `finite_difference_details_matlab.csv` and `derivative_validation_summary_matlab.csv`. The explicit output directory keeps fresh runs separate from archived results.

### Optional Tim Mitchell gradCheck diagnostic (no GAMS)

`gradCheck` is an external AGPL-licensed tool and is not redistributed here. Install it separately from <https://gitlab.com/timmitchell/gradCheck>. For example, from a Linux terminal (requires Git):

```bash
git clone https://gitlab.com/timmitchell/gradCheck.git "$HOME/gradCheck"
test -f "$HOME/gradCheck/gradCheck.m"
```

If already installed, reuse its directory rather than cloning again. For a direct MATLAB run, add the directory containing `gradCheck.m` to the MATLAB path. After compiling MEX, from the package root in MATLAB:

```matlab
addpath(fullfile(getenv('HOME'),'gradCheck'));
addpath('gms_standalone_mex');
RUN_GRADCHECK_VALIDATION('OutputFile', ...
    fullfile(pwd,'results_derivative_runs','gradcheck_results.csv'));
```

The adapter `gms_gradcheck_callback.m` returns `F` and `J.'` as required by `gradCheck` for a vector of scalar functions. The default driver tests smooth selected rows of `dirkse11.gms` and `trig1.gms` using multiple random directions and a fixed RNG seed. This optional diagnostic is separate from the recorded native finite-difference results. The final release run completed 25 directional trials; the maximum of the trial minimum errors was `6.57191e-8`, and the maximum final error was `2.45559`. These are diagnostic results, not a tolerance-based accuracy certificate. In particular, the larger final error is not suppressed or treated as a numerical acceptance test. `VERIFY_ALL.py --gradcheck-dir` adds the external directory to the MATLAB path for this diagnostic; `--require-gradcheck` makes the tool mandatory (Section 15).

### Optional independent external reference files

The directory `gams_reference/` is reserved for optional independently generated reference data, distinct from the archived corpus-wide GAMS/CONVERT exports. Create it if necessary and place references there as `<problem>.npz` or `<problem>.mat`, for example `gams_reference/trig1.npz`.

Required arrays:

- `x`: active reference evaluation point.
- `F`: independent mapping vector.
- `J`: independent Jacobian matrix.

Recommended name arrays: `variable_names` (or `varNames`) and `equation_names` (or `eqNames`). When supplied, names reconcile the reference ordering with the package ordering. Without names, identical active ordering is assumed and must be justified independently.

```bash
python3 run_derivative_validation.py --reference-dir gams_reference
```

Missing references are marked `PENDING_EXTERNAL_REFERENCE` and are never counted as successful comparisons.

### Interpretation

Finite differences check derivatives of the implemented mapping, not independent fidelity to the source GAMS model. GAMS reference comparisons address the latter question at the reference points. Primitive nonsmooth points and domain-invalid perturbations must not be interpreted as classical-Jacobian validation.

## 14. Independent GAMS reference generation and comparison

### Compare the distributed references (no GAMS installation required)

After building the native library and installing Python dependencies, run:

```bash
python3 compare_gams_references.py --root . \
    --output-csv /tmp/gms_comparison.csv \
    --summary /tmp/gms_comparison.txt
```

This compares archived GAMS/CONVERT CSV exports against fresh native evaluations and writes new comparison files outside the archived results directory. It does not regenerate the GAMS references.

### Install GAMS on GNU/Linux (optional external dependency)

Install GAMS outside the portable package. Obtain a distribution appropriate for your platform and a valid license that permits the intended use. The official download and installation/licensing guides are:

- <https://www.gams.com/latest/>
- <https://www.gams.com/latest/docs/UG_UNIX_INSTALL.html>
- <https://www.gams.com/latest/docs/UG_License.html>

For x86-64 AMD/Intel Linux, the self-extracting installer is named `linux_x64_64_sfx.exe`. Despite its extension, it is a Linux executable. Verify the SHA-256 checksum against the value published for the downloaded release. For example, after downloading the installer into `$HOME/GAMS`:

```bash
mkdir -p "$HOME/GAMS"
cd "$HOME/GAMS"
sha256sum linux_x64_64_sfx.exe
# Compare the displayed digest with the official download page.
chmod +x linux_x64_64_sfx.exe
./linux_x64_64_sfx.exe
```

Adjust the installation directory to the actual extracted version. The following example uses GAMS 54.7.0, as used in the final verification:

```bash
export GAMS_INSTALL="$HOME/GAMS/gams54.7_linux_x64_64_sfx"
cd "$GAMS_INSTALL"
./gamsinst

export GAMSDIR="$GAMS_INSTALL"
export GAMS_CMD="$GAMSDIR/gams"
export PATH="$GAMSDIR:$PATH"
"$GAMS_CMD" '?'
```

Choose appropriate file permissions and retain the solver defaults if suitable. The reference workflow explicitly selects CONVERT, so the default MCP solver is not used. Check the reported license validity and expiration. If the bundled demo license is expired or does not permit the intended use, install an appropriate license following the official license guide. For a personal writable installation and a license access code issued by GAMS, for example:

```bash
read -rs -p "GAMS license access code: " CODE
echo
"$GAMS_INSTALL/gamsgetkey" "$CODE" -o "$GAMS_INSTALL/gamslice.txt"
unset CODE
"$GAMS_CMD" '?'
```

For other license types or system-wide installations, follow the vendor's instructions. Do not distribute license files, access codes or GAMS binaries with this package. Demo licenses may expire and have model-size and usage restrictions. A valid license message does not establish that the required solver can actually execute.

### Test CONVERT and gdxdump

Return to the package root before executing this test. The subshell uses a fresh temporary directory, so no archived files are changed; it prints the directory containing the diagnostic output.

```bash
(
    set -e
    ROOT="$PWD"
    TESTDIR=$(mktemp -d)
    cd "$TESTDIR"
    printf 'Test directory: %s\n' "$TESTDIR"
    printf 'DumpGDX dump.gdx\nDictMap dictmap.gdx\n' > convert.opt

    "$GAMS_CMD" \
        "$ROOT/gms_standalone_mex/billups1_example.gms" \
        mcp=convert optfile=1 lo=3

    test -s dump.gdx
    test -s dictmap.gdx
    "$GAMSDIR/gdxdump" dump.gdx
)
```

Both GDX files must be nonempty and `gdxdump` must execute successfully. Inspect the GAMS log for solver failures even if it reports `Normal completion`. For the Billups fixture, the exported equation level is 1, the right-hand side is 1.01, and the Jacobian entry is -2; hence `F(0) = -0.01` and `J(0) = -2`. The temporary directory may be removed after inspecting the output.

### Troubleshooting Linux C++ runtime compatibility

This workaround is conditional, not a normal installation requirement. On the final Linux verification host, GAMS 54.7.0 reported a valid license but CONVERT failed because the system C++ runtime did not provide `CXXABI_1.3.15`:

```text
libstdc++.so.6: version `CXXABI_1.3.15' not found
```

The GAMS distribution contained a compatible `libstdc++.so.6`. Setting `LD_LIBRARY_PATH` alone did not resolve the failure on that host; explicitly preloading the bundled library did. If the same issue occurs, first check the actual installation directory (not a wrapper directory):

```bash
export GAMS_INSTALL="$HOME/GAMS/gams54.7_linux_x64_64_sfx"
strings "$GAMS_INSTALL/libstdc++.so.6" | grep -x 'CXXABI_1.3.15'
```

If the symbol version is present and the installation is trusted, the following process-local launchers reproduce the successful workaround for this version. Adjust the embedded installation path for other versions. Use a new external launcher directory or review any existing launchers before replacing them.

```bash
mkdir -p "$HOME/GAMS/gams54.7_wrappers"

for exe in gams gdxdump; do
    cat > "$HOME/GAMS/gams54.7_wrappers/$exe" <<'EOF'
#!/bin/bash
GAMSDIR="$HOME/GAMS/gams54.7_linux_x64_64_sfx"
export LD_PRELOAD="$GAMSDIR/libstdc++.so.6"
export LD_LIBRARY_PATH="$GAMSDIR"
exec "$GAMSDIR/$(basename "$0")" "$@"
EOF
    chmod +x "$HOME/GAMS/gams54.7_wrappers/$exe"
done

export GAMSDIR="$HOME/GAMS/gams54.7_wrappers"
export GAMS_CMD="$GAMSDIR/gams"
export PATH="$GAMSDIR:$PATH"
"$GAMS_CMD" '?'
```

Repeat the CONVERT/GDX test above with the launchers. Both launchers are needed for the tested workflow. The `LD_PRELOAD` and `LD_LIBRARY_PATH` settings apply only to the launched GAMS programs and their descendants, not to the invoking shell or other host environments. Do not replace system C++ libraries or globally export these loader variables. If the bundled library is absent or incompatible, consult the system administrator or GAMS support rather than forcing an unrelated runtime.

### Regenerate the references (GAMS required)

Configure `GAMSDIR`, `GAMS_CMD` and PATH as above. Use the actual GAMS directory on unaffected systems, or the external launcher directory on affected systems. GAMS license restrictions apply to generation. The preferred isolated workflow is `VERIFY_ALL.py --regenerate-gams` (Section 15), which generates new references in a temporary working copy and saves evidence in a separate verification output directory.

**Use a separate working copy of the package**, since this workflow writes to `results_gams_reference_all/` and may overwrite archived evidence. From that working copy:

```bash
bash RUN_GAMS_ALL_MCP.sh .
```

To use the shell workflow without reference regeneration:

```bash
bash RUN_GAMS_ALL_MCP.sh . --compare-only
```

This updates the comparison records in the working copy. `gdxdump` is required for missing or refreshed CSV exports, not for direct comparison of already archived CSVs. The optional `.npz`/`.mat` import described in Section 13 is a separate workflow.

### Independent comparison criterion and recorded results

The comparison aligns rows and columns by GAMS names and evaluates the standalone model at the GAMS-exported point (different from the stored default start in 66 cases). With independent GAMS equation level `L_i`, right-hand side `b_i`, and reference Jacobian `J^G`, the mapping reference is `F_i^G=L_i-b_i`. The cancellation-safe scaled mapping error uses the row scale

$$
 s_i=\max\{1,|b_i|,|L_i|,\sum_j |J^G_{ij}|\max(1,|x_j|)\},
 \qquad e_F=\max_i |F_i^P-F_i^G|/s_i.
$$

The classical Jacobian error is

$$
 e_J=\max_{i,j}\frac{|J^P_{ij}-J^G_{ij}|}{\max(1,|J^P_{ij}|,|J^G_{ij}|)}.
$$

Both scaled acceptance thresholds are `1e-10`. The unscaled-by-row relative mapping discrepancy is retained as a diagnostic, not the acceptance test.

| Quantity | Recorded result |
|---|---:|
| Reference generation attempted | 597 |
| References generated | 528 |
| Demo-license exclusions | 69 |
| Generation failures | 0 |
| Mapping comparisons passed | 528 |
| Classical Jacobian comparisons passed | 527 |
| Nonfinite/nonclassical Jacobian cases | 1 |
| Mapping/classical Jacobian comparison failures | 0 |
| Maximum raw mapping scaled discrepancy | 5.01e-6 |
| Maximum row-scaled mapping discrepancy | 4.340770e-15 |
| Maximum elementwise-scaled classical Jacobian discrepancy | 2.475797e-14 |

The archived reference-generation records report GAMS 54.6.1 on Linux. The final release verification on December 1, 2026 regenerated the references using GAMS 54.7.0 and reproduced the archived coverage (528 mapping and 527 classical Jacobian comparisons, one nonclassical/nonfinite Jacobian, and 69 license exclusions) with zero comparison failures and the same reported maximum scaled errors. The fresh run preserved the original archived evidence. Archived generation statuses, GDX data, CSV exports, comparison records and diagnostic logs are in `results_gams_reference_all/`. Distributed log copies omit local installation paths and license identifiers; redundant compilation listings are not distributed. The original numerical exports and generation statuses are preserved.

The comparisons establish pointwise agreement on the license-accessible subset under the declared thresholds. They do not establish fidelity for the 69 excluded models, arbitrary untested points, or the separately reported nonfinite/nonclassical Jacobian case. Fresh reference coverage depends on the installed GAMS version, applicable license and model compatibility. The strict final-release verification requires at least the archived mapping and classical Jacobian coverage, not necessarily exactly the archived counts.

## 15. Reproducibility and recorded evidence

### Release-validation environment and scope

The earlier recorded native validation environment used GNU C++ 14.2.0, Python 3.13.5, NumPy 2.3.5 and SciPy 1.17.0 on Linux. The native CMake build, CTest, Python MCP tests, all 11 scalar-semantics test methods, and Python NCP smoke tests passed. The C++ and Python Billups output files were also byte-for-byte equal in the earlier Linux bridge validation.

The final release verification on a Linux host on December 1, 2026, using `VERIFY_ALL.py`, GAMS 54.7.0 and an external gradCheck installation, completed all 40 defined stages with zero failures and zero skipped stages. The compiler and Python dependency versions reported for earlier experiments describe those environments, not necessarily the final verification environment.

| Verification component | Final observed result |
|---|---|
| Release integrity | 6,187 manifest-listed files verified in the recorded run |
| Release metadata | 598 source files, 597 supported MCP records, v1.1 serialization, 333 one-sided MCPs |
| C++17 and Python regressions | Passed, including dense/CSR Billups exports and scalar semantics |
| Julia | NCP regression and dense/CSR Billups exports passed |
| MATLAB/MEX | Build, regressions, TE and NCP database integration, fixture crash diagnostic and finite differences passed |
| MATLAB and GNU Octave bridge | Smoke tests, 11 affected/exceptional starts, and full MCP/NCP reporting passed |
| Native MCP audit | 589/592 original and 592/592 interior finite; five exclusions |
| Native NCP audit | 332/333 projected and 333/333 interior finite |
| Python and MATLAB finite differences | 849 resolved evaluations per implementation; diagnostic only |
| External gradCheck | 25 directional trials completed; diagnostic only |
| Archived and fresh GAMS | 528 mapping and 527 classical Jacobian comparisons passed; 69 license exclusions |
| Limited parity (each of MATLAB and Octave) | 24 PASS, 18 SKIP_DENSE_LIMIT; first 10 records, dense limit n <= 350 |
| Sparse exceptional cases | Three recovered, five excluded |
| PDF reporting | Passed |

### Unified verification driver (`VERIFY_ALL.py`)

Run the driver from a Linux terminal, not from inside MATLAB. It verifies distribution checksums, builds and tests the native library, checks the database, evaluates the full native MCP/NCP audits, runs derivative diagnostics and compares the distributed GAMS references. It also executes available Julia, MATLAB and GNU Octave workflows. New builds and tests run in an isolated temporary copy, preserving the original sources and archived reference data. The driver does not install external dependencies.

Install Python dependencies and inspect the supported options:

```bash
python3 -m pip install -r requirements.txt
python3 VERIFY_ALL.py --help
```

For the ordinary verification run (GAMS and gradCheck are not mandatory):

```bash
python3 VERIFY_ALL.py
```

This mode runs the native audits and archived GAMS comparison without GAMS. Available host workflows are tested, with a 10-record preflight for host reports and parity by default. Missing optional software and unrequested fresh GAMS regeneration are explicitly reported as `SKIP`, not `PASS`.

For the complete release verification as performed on December 1, 2026, install all required hosts, `pdflatex`, GAMS/CONVERT/`gdxdump` (Section 14), and gradCheck (Section 13). Set `GAMSDIR` to the actual installation or the tested wrapper directory. Then, from the package root:

```bash
python3 VERIFY_ALL.py \
    --final-release \
    --gams-dir "$GAMSDIR" \
    --gradcheck-dir "$HOME/gradCheck" \
    --parity-limit 10
```

The observed final summary was:

```text
VERIFICATION SUMMARY: {'PASS': 40}
```

The `--final-release` flag requires checksum verification, all hosts, full host MCP/NCP reports, gradCheck and fresh GAMS reference regeneration retaining the archived comparison coverage. The explicit `--parity-limit 10` reproduces the recorded workload; without it the full TE selection is considered, still subject to the dense dimension limit of 350. Neither mode performs unrestricted dense parity or a solver performance benchmark. Larger parity selections have not been verified by the reported final run.

| Option | Purpose |
|---|---|
| `--full-host` | Full host MCP/NCP reports; full parity selection unless limited explicitly |
| `--regenerate-gams` | Fresh independent GAMS reference generation in an isolated copy |
| `--gams-dir PATH` | Directory containing `gams` (or `gams54`) and `gdxdump`; may be the external launcher directory |
| `--gradcheck-dir PATH` | External directory containing `gradCheck.m` |
| `--require-gradcheck` | Treat missing gradCheck as a failure |
| `--require-all-hosts` | Require MATLAB, GNU Octave, Julia and `pdflatex` |
| `--final-release` | Strict release mode as described above |
| `--parity-limit N` | Restrict parity selection independently of full host reports |
| `--output-dir PATH` | New output directory (must not already exist) |
| `--host-only` | Repeat host workflows, not the complete native audit |
| `--matlab-only` | Repeat MATLAB workflows only; Julia may still be a parity backend |
| `--matlab-executable PATH` | Select MATLAB executable |
| `--matlab-mode legacy\|batch` | Select MATLAB launch mode (legacy with explicit exit by default) |
| `--host-timeout SECONDS` | Maximum time per host subprocess (default 7200 seconds) |
| `--jobs N` | Native build parallelism (default 2) |
| `--skip-checksums` | Development only; incompatible with `--final-release` |
| `--write-checksums-only` | Separate maintainer operation; regenerate and verify the checksum manifest in a clean release tree |

By default, the verification evidence is saved in a new `results_verification_<timestamp>/` directory. To keep evidence outside the release tree, append `--output-dir /path/to/new-verification-directory` to a verification command, selecting a path that does not exist. The output contains `verification_summary.csv`, `environment.txt`, `logs/`, and generated reports and diagnostics (including `fresh_gams/` when regeneration is requested). Existing output directories are not overwritten. The driver reports long-running subprocess activity and preserves completed checks if interrupted.

An exit code of 0 means no recorded stage failed; optional skipped stages may remain. A nonzero exit indicates failure, interruption or a setup error. Inspect the summary and logs rather than relying solely on the exit code. Even in strict mode, a stage PASS describes the defined test scope; in particular, expected dimension and license exclusions can occur inside passed stages. The checksum stage covers listed files only, not additional files.

### Validation limitations

- The parser supports the restricted scalarized GAMS syntax in Section 4, not the full GAMS language. The indexed `pies.gms` input is excluded.
- The full sparse audit uses `n < 10000`, excluding five instances. Three original MCP starts and one projected NCP start are nonfinite; interior evaluations are separate diagnostics, not solutions.
- Only 333 one-sided MCPs admit the stated same-dimension NCP reformulation. No solver convergence, performance or speedup claims follow.
- Independent GAMS validation is pointwise and license-dependent. The recorded demo license excludes 69 models; one Jacobian is reported as nonclassical/nonfinite. The runtime compatibility workaround is host-specific and does not guarantee portability to every GAMS or Linux version.
- Python/MATLAB finite differences and external gradCheck are diagnostic, with no numerical error acceptance threshold. Graph derivatives at nonsmooth points do not establish classical or generalized derivative validity.
- Cross-language parity is limited to the reported selection and dense dimension limit; the shared core also means this is not an independent implementation comparison. No unrestricted dense parity or unbounded crash-diagnostic batch was performed. The crash diagnostic was tested on a fixture.
- The native validation and final full-host verification were performed on Linux. Other platforms, software versions and arbitrary evaluation points are not certified by these tests.

### Reproduce the native numerical evidence

After the build and regressions in Section 3:

```bash
python3 run_mcp_audit.py
python3 run_ncp_reports.py --pdf
python3 run_derivative_validation.py
python3 compare_gams_references.py --root . \
    --output-csv /tmp/gms_comparison.csv \
    --summary /tmp/gms_comparison.txt
```

| Quantity | Expected result |
|---|---:|
| GAMS source files | 598 |
| Supported scalar MCPs | 597 |
| Indexed input excluded | 1 |
| Dimension exclusions | 5 |
| Finite original-point MCP evaluations | 589 |
| Nonfinite original-point MCP evaluations | 3 |
| Finite interior-point MCP evaluations | 592 |
| Eligible NCPs | 333 |
| Finite projected NCP evaluations | 332 |
| Finite interior NCP evaluations | 333 |
| Nominal two-sided finite-difference columns | 252 |
| Nominal one-sided finite-difference columns | 31 |
| Nominal unresolved/failed finite-difference evaluations | 0 |
| Resolved finite-difference evaluations across three scales (per implementation) | 849 |
| External gradCheck directional trials | 25 |
| Independent GAMS mapping comparisons | 528 |
| Independent classical Jacobian comparisons | 527 |

Reproducing the numerical results requires matching source files, software revisions, evaluation points, dimension limits, perturbations and tolerances. The archived results are not solver outputs.

### Keep recorded evidence separate from newly generated files

| Distributed archived directory | New output location |
|---|---|
| `results_multilang_TE_all/` | `results_mcp_runs/` |
| `results_ncp_TE_all/` | `results_ncp_runs/` |
| `results_derivative_validation/` | `results_derivative_runs/` (use explicit paths for MATLAB diagnostics) |
| `results_gams_reference_all/` | Explicit comparison paths, a separate working copy, or `fresh_gams/` within a verification output directory |
| (No distributed verification-run directory required) | `results_verification_<timestamp>/` or a new external `--output-dir` |

Do not overwrite archived evidence merely to rerun an experiment. Keep local build files, caches, regenerated reports and temporary output out of the distributed archive.

### Distribution integrity

Verify the distributed files before building or changing the package:

```bash
sha256sum -c SHA256SUMS.txt
```

The manifest is intended to cover all distributed regular files except the manifest itself. Verification checks the listed files and does not detect every additional unlisted file. Its checksums identify the distributed release, not subsequent local outputs.

Maintainers only: after intentional documentation or source changes, preserve previous verification evidence outside the package, review the intended file inventory, and remove or relocate local build products, caches, temporary reports and other unlisted development artifacts. From the clean release tree, regenerate the manifest using:

```bash
python3 VERIFY_ALL.py --write-checksums-only
sha256sum -c SHA256SUMS.txt
```

The maintenance command refuses known development artifacts but is not a substitute for inspecting the intended release contents. It must be run separately from other verification flags. Repeat strict final-release verification against the updated manifest before publishing a new archive; keep generated evidence out of the archive. Users verifying an extracted distribution should not regenerate its manifest to bypass a checksum failure.
