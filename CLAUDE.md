# FlowLabLite — Project Brief for Claude Code

## Overview

2D lid-driven cavity flow CFD solver written in MoonBit, compiled to WebAssembly (wasm-gc),
visualized in the browser. Zero runtime dependencies.

- Author: Fenfen Yu (余芬芬)
- Affiliations: Beihang University, Ezhou Hi-Modeling Technology Co., Ltd.
- License: Apache-2.0

---

## Four Independent Solvers

| Solver | Algorithm | Global state | Purpose |
|---|---|---|---|
| **Chorin** | Projection method, explicit time-marching | `g_u`, `g_v`, `g_p` | Transient, 500 time steps |
| **SIMPLE** | Pressure-correction, under-relaxation | `g_u_s`, `g_v_s`, `g_p_s` | Steady-state iterative (no direct solver exists) |
| **Chorin-PCG** | Projection + PCG pressure (4 preconditioners) | `g_u_pcg`, `g_v_pcg`, `g_p_pcg` | Transient, collocated grid |
| **MAC** | Harlow-Welch staggered grid + PCG | `g_u_mac`(40×41), `g_v_mac`(41×40), `g_p_mac`(40×40) | Transient, staggered grid |

All four state arrays are completely independent. SIMPLE is the **only steady-state solver**, and it is iterative — there is no steady-state direct solver.

---

## Key Parameters

```
Grid:            nx = ny = 41  (41×41 nodes)
Time step:       dt = 0.001,  total steps nt = 500
Pressure solver: nit = 50 Gauss-Seidel inner iterations per step
Fluid:           rho = 1.0,  nu = 0.1,  Re = 20
Domain:          2×2,  dx = dy = 0.05

SIMPLE under-relaxation:  alpha_p = 0.3 (pressure),  alpha_u = 0.7 (velocity)
```

---

## Critical Implementation Constraints

### Boundary condition order (must be respected)
Wall BCs **before** lid BC — otherwise the loop that sets side walls overwrites
the lid corners `u[ny-1][0]` and `u[ny-1][nx-1]` back to 0:

```moonbit
// Correct order
for i = 0; i < ny; i = i + 1 { u[i][0] = 0.0; u[i][nx-1] = 0.0 }  // walls first
for j = 0; j < nx; j = j + 1 { u[ny-1][j] = 1.0 }                  // lid last
```

### MoonBit line-continuation syntax
Leading `+` on a continuation line is not valid. Split into intermediate variables:

```moonbit
// Compile error
let visc = nu * dt / dx2 * (...)
          + nu * dt / dy2 * (...)   // ← invalid

// Correct
let visc_x = nu * dt / dx2 * (...)
let visc_y = nu * dt / dy2 * (...)
let visc   = visc_x + visc_y
```

---

## Critical Numerical Design Decisions

These decisions were established through debugging and mathematical analysis.
Violating any of them silently produces wrong results.

### 1. SND sign convention — pressure is negative for positive RHS
The discrete Laplacian A is **symmetric negative definite** (diagonal = −a\_diag = −1600 < 0).
Solving A·p = b with b > 0 gives p\* < 0 at all interior nodes.
**Do NOT write tests that assert p[i][j] > 0 when b > 0.**

### 2. GAMG Richardson iteration sign — subtract, never add
The GAMG V-cycle computes z ≈ (−A)⁻¹·r (B = −A is SPD, B·z = r).
The outer loop update must be:
```moonbit
p[i][j] = p[i][j] - z[i][j]   // CORRECT: spectral radius → 0
// p[i][j] = p[i][j] + z[i][j]   // WRONG: spectral radius = 2, diverges
```
Proof: with T = (−A)⁻¹, the error recurrence is e_{k+1} = (I + T·A)·e_k = (I − I)·e_k = 0.

### 3. GAMG restriction operator — divide by 4
`gamg_restrict` uses injection with averaging weights (1, 0.5, 0.25).
The raw weights sum to 4 for interior nodes; the output **must** be divided by 4.
Without the division the coarse correction is 4× amplified → α ≈ −0.25 → solver stalls.

### 4. GAMG coarse solver — CG, not damped Jacobi
`gamg_coarse_solve` uses CG on the 21×21 SPD system (−A on the coarse grid).
Damped Jacobi on the coarse grid has spectral radius ≈ 1 for smooth (low-frequency) modes
and fails to reduce the error that restriction passes down.

### 5. GAMG outer loop — stationary Richardson, not PCG
`pressure_poisson_pcg_gamg` is a **stationary Richardson** iteration, not PCG.
Using a GAMG V-cycle as the PCG preconditioner breaks orthogonality because
the coarse CG has a variable iteration count → non-linear, non-symmetric operator.
Stationary iteration converges reliably without requiring symmetry of the preconditioner.

### 7. Monitor functions: pure functions receiving arrays, not reading globals
All functions in `monitor.mbt` accept arrays as parameters instead of reading
`g_u`, `g_v`, `g_p` directly. This enables unit-testing with synthetic data,
decouples monitors from solver internals, and prevents accidental side-effects.
The call site (`io_cli.mbt`) passes the current global arrays to the monitor functions.
This mirrors OpenFOAM's `functionObjects` design.

### 8. SIMPLE residual: two modes
- `div` (default): simplified residual = `div_norm` (already implemented)
- `eq` (strict): normalized equation imbalance (OpenFOAM-style, Step M6)
Both are read-only post-processing and do not affect numerical results.

### 6. MoonBit: no Double.sin()
`Double` in MoonBit has no `.sin()` method (compiler error [4015]).
Use polynomial fields for non-uniform test RHS, e.g.:
```moonbit
b[i][j] = (fi * (ny1 - fi)) * (fj * (nx1 - fj))   // smooth, zero at boundary
```

---

## Build & Test Commands

```bash
# Run all tests (currently 165)
moon test --target wasm

# Build WASM (must use the script — moon build alone does not export functions)
bash build_wasm.sh release   # optimised build
bash build_wasm.sh           # debug build

# Run solver locally and produce results.json
bash run_local.sh

# Serve for browser (must be HTTP, not file://)
python -m http.server 8080
# Then open: http://localhost:8080/cmd/main/main.html
```

---

## Known Issues

- **moon 0.1.20260309 does not pass `-exported_functions` to the linker.**
  `moon build` produces a WASM with only `_start`. Always use `build_wasm.sh`
  to re-link with the full export list.

- **Chrome 115+ required.** The WASM uses wasm-gc stringref (type code `0x77`).
  Node.js cannot load it directly; it is only used to verify the export section.

---

## WASM Exports (121 total)

**Chorin solver (27):**
`init_simulation`, `run_all_steps`, `run_n_steps`,
`get_nx`, `get_ny`, `get_nt`, `get_nit`, `get_re`, `get_dx`, `get_dy`, `get_dt`, `get_rho`, `get_nu`,
`get_step_count`, `get_u_at`, `get_v_at`, `get_p_at`,
`get_velocity_magnitude_at`, `get_max_velocity_magnitude`,
`get_u_center`, `get_v_center`, `get_p_center`,
`get_divergence_norm`, `get_max_u`, `get_max_v`, `get_max_p`, `get_min_p`

**SIMPLE solver (11):**
`init_simple`, `run_simple_n_iter`,
`get_simple_step_count`, `get_simple_residual`,
`get_u_simple_at`, `get_v_simple_at`, `get_p_simple_at`,
`get_max_u_simple`, `get_simple_divergence_norm`

**Chorin-PCG collocated solver (13):**
`init_chorin_pcg`, `run_chorin_pcg_n_steps`,
`get_pcg_step_count`, `get_pcg_last_iters`,
`get_u_pcg_at`, `get_v_pcg_at`, `get_p_pcg_at`,
`get_velocity_magnitude_pcg_at`, `get_max_u_pcg`, `get_max_v_pcg`,
`get_max_p_pcg`, `get_min_p_pcg`, `get_pcg_divergence_norm`

**MAC staggered solver (14):**
`init_mac`, `run_mac_n_steps`,
`get_mac_step_count`, `get_mac_last_iters`, `get_mac_nc`,
`get_u_mac_at`, `get_v_mac_at`, `get_p_mac_at`,
`get_velocity_magnitude_mac_at`,
`get_max_u_mac`, `get_max_v_mac`, `get_max_p_mac`, `get_min_p_mac`,
`get_mac_divergence_norm`

**Monitor (4, future WASM export when main.html monitor panel added):**
`get_kinetic_energy`, `get_cfl_max`, `get_ru`, `get_rv`

---

## File Layout

```
cmd/main/main.mbt              # All solver code (Chorin + SIMPLE + PCG + MAC + RK3 + FVM + Scalar + Boussinesq + Channel)
cmd/main/bc_library.mbt        # Boundary condition utilities
cmd/main/curvilinear_grid.mbt  # Curvilinear coordinate transformation
cmd/main/stretched_grid.mbt    # Non-uniform tanh grid spacing
cmd/main/schemes.mbt           # Convection schemes (QUICK, TVD, SOR/SSOR)
cmd/main/solver_3d.mbt         # RK3 3D Chorin solver
cmd/main/solver_3d_pcg.mbt     # 3D Chorin-PCG solver
cmd/main/solver_3d_simple.mbt  # 3D SIMPLE solver
cmd/main/solver_fvm.mbt        # Finite volume method solver
cmd/main/solver_scalar.mbt     # Scalar transport equation
cmd/main/solver_boussinesq.mbt # Boussinesq thermal solver
cmd/main/io_formats.mbt        # SolverExport struct + CSV/VTK/Tecplot/VTI format generators
cmd/main/io_netcdf_stub.mbt    # NetCDF-4 stub (always compiles, returns Err)
cmd/main/io_cli.mbt            # CLI argument parsing + format dispatch
cmd/main/monitor.mbt           # Monitor functions: CFL, KE, R_u/R_v, divergence norm
cmd/main/validation.mbt        # Ghia (1982) benchmark data + L2/max error calculation
cmd/main/main_wbtest.mbt       # 58 white-box tests (T1–T58)
cmd/main/main_ext_wbtest.mbt   # 94 extended tests (T59–T152)
cmd/main/moon.pkg.json         # WASM export list (121 functions)
cmd/main/main.html             # Browser visualization page (real-time WASM)
cmd/main/local_viewer.html     # Local JSON results viewer
cmd/main3d/main3d.mbt          # 3D solver implementations
cmd/main3d/main3d_wbtest.mbt   # 13 3D tests
cmd/main3d/moon.pkg.json       # 3D WASM export list
cmd/main3d/main3d.html         # 3D browser visualization
build_wasm.sh                  # WASM build script (2D, includes full export list)
build_wasm_3d.sh               # WASM build script (3D)
run_local.sh                   # Local run + format output + JSON extraction
scan_re.sh                     # Parameter sweep script
solver_monitor.md              # Monitor parameter specification
features.md                    # Implemented feature inventory (regression baseline)
docs/SKILL.md                  # Important bug solutions and architecture decisions
docs/test_report.md            # Complete test validation report (165 tests, T1–T152 + 3D)
```

---

## Test Status

**165 tests, all passing** (`moon test --target wasm`).

**Original suite (T1–T58) — `cmd/main/main_wbtest.mbt`:**
- Tests 1–16: Chorin solver (array utilities, boundary conditions, physics validation)
- Tests 17–26: SIMPLE solver (state reset, BCs, residual, vortex formation, isolation)
- Tests 27–34: Chorin-PCG solver (state, BCs, divergence, vortex)
- Tests 35–42: MAC staggered solver (grid size, BCs, divergence, vortex)
- Tests 43–48: DILU preconditioner (modified diagonal, BC preservation, Jacobi match)
- Tests 49–54: DIC preconditioner (IC(0) Cholesky, BC preservation, Jacobi match)
- Tests 55–58: GAMG preconditioner (2-level V-cycle, BC preservation, Jacobi match)

**Extended suite (T59–T152) — `cmd/main/main_ext_wbtest.mbt`:**
- Tests 59–75: Array utilities, Laplacian, BCs, RHS, GAMG components, PCG convergence, preconditioner consistency
- Tests 76–83: System physics tests and regression (SND sign convention, determinism, time-stepping, SIMPLE conservation, MAC decay, Laplacian exactness)
- Tests 84–91: I/O module (CSV, VTK, Tecplot, NetCDF stub format validation)
- Tests 92–108: Advanced features (VTI format, MonitorRecord, Ghia benchmark validation, QUICK scheme, SOR/SSOR, HTML report, convergence monitoring)
- Tests 109–113: TVD convection schemes (Van Leer limiter, Superbee, uniform and linear field exactness)
- Tests 114–117: RK3 3D solver (initialization, step counter, vortex detection, boundary preservation)
- Tests 118–122: FVM solver (initialization, boundary conditions, divergence, vortex formation, state isolation)
- Tests 123–127: Scalar transport solver (initialization, boundary conditions, diffusion, step counter, state isolation)
- Tests 128–132: Boussinesq thermal energy equation (initialization, velocity/scalar BCs, buoyancy-driven circulation, isolation)
- Tests 133–137: Channel flow with periodic LR boundary conditions (Neumann/periodic setup, Poiseuille analytical profile, isolation)
- Tests 138–142: Non-uniform grid with tanh spacing (coordinate endpoints, monotonicity guarantee, uniform limit recovery, stretching ratio, Laplacian exactness)
- Tests 143–147: Curvilinear grid distortion (identity mapping recovery, Jacobian computation, boundary preservation, non-orthogonality, displacement fields)
- Tests 148–152: Runtime grid size adjustment (dynamic nx/ny updates, small grid execution, bounded divergence, reset to 41×41 baseline, minimum clamping)

**3D solver tests (13 basic) — `cmd/main3d/main3d_wbtest.mbt`:**
- GS Chorin (5): Grid accessors, state initialization, interior values after 2 steps, divergence finiteness, lid BC preservation
- PCG Chorin (4): State initialization, 2-step interior activity, divergence finiteness, lid BC preservation
- SIMPLE (4): State initialization, 2-iteration activity, divergence finiteness, lid BC preservation
