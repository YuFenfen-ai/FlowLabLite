# FlowLabLite

## 项目简介

FlowLabLite 是一个使用 MoonBit 编写并编译到 WebAssembly（wasm-gc）的轻量级 CFD 求解器与科学计算实验库。项目以顶盖驱动方腔流为基础基准案例，实现了四套状态相互独立并经过测试验证的二维经典求解器：Chorin 投影法、SIMPLE 压力修正法、Chorin-PCG 和 MAC 交错网格法。其中 Chorin、Chorin-PCG 与 MAC 用于瞬态推进，SIMPLE 是稳态迭代求解器。

项目面向使用 MoonBit 开展科学计算、CFD 数值方法研究、WASM 工程集成和浏览器应用开发的用户。数值求解、网格与边界条件、数据导出和 WASM 接口主要由 MoonBit 实现；浏览器端提供求解控制、参数交互、流场可视化和结果下载。仓库同时提供三维顶盖驱动流求解器和独立的二维、三维浏览器入口。

### 核心功能范围

- **二维经典求解器**：实现 Chorin、SIMPLE、Chorin-PCG 和 MAC 四套独立的初始化、迭代或时间推进、边界条件、压力求解、场量访问和诊断接口。
- **压力求解与预条件**：实现 Gauss-Seidel 压力迭代、Jacobi-PCG、DILU、DIC 和两层 GAMG，并通过残差收敛、边界保持和跨预条件器一致性测试。
- **三维顶盖驱动流**：在结构化网格上实现三维 Chorin、Chorin-PCG 和 SIMPLE，提供三分量速度、压力、散度、PCG 迭代数及整体诊断量，并支持浏览器切片查看。
- **网格与边界条件**：提供二维结构化笛卡尔网格、运行时网格尺寸调整、tanh 拉伸网格、非均匀差分和曲线坐标度量，以及 Dirichlet、Neumann、周期和对称边界条件工具。
- **数据导出与后处理**：支持 JSON、RFC 4180 CSV、VTK Legacy、VTK XML ImageData（VTI）、Tecplot、中心线 CSV、监控 CSV 和自包含 HTML 报告，可用于 ParaView、Tecplot 或自定义后处理流程。
- **浏览器运行与可视化**：支持 WASM 加载、求解器切换、分块运行、播放、暂停、单步、重置和参数交互；支持速度模、压力、速度分量、矢量、RK4 流线、等值线和收敛曲线绘制。
- **离线结果查看**：`local_viewer.html` 支持选择、拖放或粘贴 JSON 数据，切换四套二维求解器结果，显示统计量并导出图片或 CSV。
- **监控与验证**：提供散度范数、SIMPLE 残差、PCG 迭代次数、速度变化残差、最大 CFL、动能、压力范围、涡量和壁面剪切等指标。当前回归测试共 260 个，覆盖离散算子、边界条件、求解器状态隔离、质量守恒、涡旋形成、预条件器、I/O、网格和二维、三维求解器。
- **文档与使用流程**：README 及架构、API、理论、验证和测试报告文档给出了构建、运行、浏览器访问、数据导出与常见开发流程。

### 参考说明

- 参考项目：[OpenFOAM-dev](https://github.com/OpenFOAM/OpenFOAM-dev)，许可证 GPLv3。
- FlowLabLite 自身采用 Apache-2.0 许可证，不直接复制或使用 OpenFOAM 代码。
- 项目主要依据 CFD 文献独立实现算法，并将 OpenFOAM 用作求解器类型选择、残差与监控设计、数值结果分析和工程规模评估的参考。
- FlowLabLite 的目标是提供可阅读、可测试、可在浏览器运行的 MoonBit 数值方法实现，而不是复刻 OpenFOAM 的工业级规模、网格生态、湍流模型和多物理场能力。

---

FlowLabLite is a lightweight, AI-native CFD solver for 2D lid-driven cavity flow,
written in [MoonBit](https://www.moonbitlang.com/).
It compiles to WebAssembly (wasm-gc) and ships an interactive browser-based
visualization page (`cmd/main/main.html`) — including velocity heatmaps, pressure
heatmaps, and **streamline** overlay — with no runtime dependencies. A separate
3D browser application provides Chorin, Chorin-PCG, and SIMPLE cavity solvers.

> **Online Demo**: serve the repo over HTTP and open `cmd/main/main.html` in Chrome 115+.  
> See [INSTALL.md](INSTALL.md) for one-command local serving instructions.

You can also view local data by opening `cmd/main/local_viewer.html` in a browser.

![Application Screenshot](./images/local_viewer.png) 

Four independent baseline 2D solvers are provided:

| Solver | Algorithm | Grid | Use case |
|---|---|---|---|
| **Chorin** | Projection method, explicit time-marching | 41×41 nodes | Transient simulation, 500 time steps |
| **SIMPLE** | Pressure-correction iteration, under-relaxation | 41×41 nodes | Steady-state iterative solve |
| **Chorin-PCG** | Projection method + PCG pressure solve | 41×41 nodes (collocated) | Transient, faster pressure convergence |
| **MAC** | Harlow-Welch staggered grid, PCG pressure | 40×40 cells | Transient, divergence-free by construction |

---


## Code Structure

```
FlowLabLite/
├── cmd/main/
│   ├── main.mbt              # Chorin/SIMPLE/PCG/MAC/RK3 core + shared WASM API
│   ├── solver_fvm.mbt        # FVM-SIMPLE solver
│   ├── solver_scalar.mbt     # Passive scalar transport
│   ├── solver_boussinesq.mbt # Thermal buoyancy coupling
│   ├── solver_airfoil.mbt    # 2D airfoil geometry/case prototype
│   ├── solver_turbine.mbt    # 2D turbine-passage case prototype
│   ├── bc_library.mbt        # Boundary-condition tools + periodic channel flow
│   ├── schemes.mbt           # QUICK/TVD/SOR/SSOR numerical components
│   ├── main_bench.mbt        # Micro-benchmark (fib baseline)
│   ├── main_wbtest.mbt       # White-box tests T1–T58 (original suite)
│   ├── main_ext_wbtest.mbt   # White-box tests T59–T193 (extended 2D suite)
│   ├── main.html             # Browser visualization (heatmaps + streamline overlay)
│   ├── local_viewer.html     # Browser viewer for locally computed JSON (4-solver tabs)
│   ├── moon.pkg.json         # Declared 2D WASM exports (158 functions)
│   └── ...                   # Other solver and I/O modules
├── cmd/main3d/               # 3D solver (main3d.mbt, main3d.html, etc.)
├── lib/
│   └── moon.pkg.json         # Library package placeholder
├── docs/                     # Documentation (see below for details)
├── examples/                 # Example CLI and AI workflow
├── build_wasm.sh             # 2D WASM build script (full export)
├── build_wasm_3d.sh          # 3D WASM build script
├── run_local.sh              # Run solver locally + extract JSON results
├── server.js                 # Node.js static server (npm alternative to python)
├── LICENSE                   # Apache-2.0
└── ...
```

---


## Test Suite

**260 tests, all passing** (`moon test --target wasm`)

- `cmd/main/main_wbtest.mbt` — T1–T58 (core/physics/preconditioner)
- `cmd/main/main_ext_wbtest.mbt` — T59–T193 (unit/integration/system/regression/I/O/grid/case extensions)
- `cmd/main3d/main3d_wbtest.mbt` — 3D T1–T67

See [docs/test_report.md](docs/test_report.md) for details.

---

## Runtime & Build Environment

| Tool/Env         | Minimum Version | Install/Usage |
|------------------|-----------------|--------------|
| moon (MoonBit)   | 0.1.20260309    | [Official website](https://www.moonbitlang.com/download/) |
| moonc (compiler) | 0.8.3           | bundled      |
| node             | 18+             | [Node.js official](https://nodejs.org/) (for npm server) |
| python           | 3.x             | (for python http.server) |
| Chrome/Edge/Brave| 115+            | Browser support for wasm-gc stringref |
| Any HTTP server  |                 | Recommended: python or node (server.js) |

### Starting Local Server

1. **Python**:
	```bash
	python -m http.server 8080
	# Open http://localhost:8080/cmd/main/main.html
	```
2. **Node.js (npm server)**:
	```bash
	npm install
	node server.js 8080
	# Or directly: node server.js
	# Open http://localhost:8080/cmd/main/main.html
	```

---

## docs/ Directory Reference

| File | Description |
|---|---|
| [arch.md](docs/arch.md) | System architecture layers, modules, data flow |
| [api_reference.md](docs/api_reference.md) | All WASM exported function signatures |
| [dev_guide.md](docs/dev_guide.md) | Development environment, AI-assisted workflow |
| [ghia_validation.md](docs/ghia_validation.md) | Ghia (1982) numerical benchmark validation |
| [test_report.md](docs/test_report.md) | Test validation report (current executable suite: 260 tests) |
| [preconditioner_theory.md](docs/preconditioner_theory.md) | Preconditioner mathematical theory |
| [preconditioner_plan.md](docs/preconditioner_plan.md) | Preconditioner implementation plan |
| [flow.md](docs/flow.md) | Execution flow diagrams (Mermaid) |
| [validation_report.md](docs/validation_report.md) | Cross-version consistency validation |
| [design_pcg_solver.md](docs/design_pcg_solver.md) | PCG solver design notes |
| [cfd_terminology.md](docs/cfd_terminology.md) | CFD terminology glossary |
| [SKILL.md](docs/SKILL.md) | Common bugs and architecture decisions |
| [solver_monitor.md](docs/solver_monitor.md) | Monitor quantities definition |
| [theory.md](docs/theory.md) | Theoretical background and derivations |

---

### Key source file: `cmd/main/main.mbt`

**Chorin solver**

| Section | Description |
|---|---|
| `init_simulation()` | Zeroes Chorin state (`g_u`, `g_v`, `g_p`), resets step counter |
| `run_n_steps(n)` | Advances Chorin by *n* time steps |
| `cavity_flow_array()` | Core Navier-Stokes loop (explicit projection, finite-difference) |
| `pressure_poisson_array()` | Gauss-Seidel pressure solve (`nit` iterations) |
| `get_u/v/p_at(i,j)` | Point access to Chorin fields |
| `get_divergence_norm()` | Mean \|div u\| over interior cells |

**SIMPLE solver**

| Section | Description |
|---|---|
| `init_simple()` | Zeroes SIMPLE state (`g_u_s`, `g_v_s`, `g_p_s`) |
| `run_simple_n_iter(n)` | Runs *n* SIMPLE iterations with under-relaxation |
| `simple_one_iter()` | One SIMPLE sweep: predictor → pressure correction → update |
| `get_u/v/p_simple_at(i,j)` | Point access to SIMPLE fields |

**Chorin-PCG solver**

| Section | Description |
|---|---|
| `init_chorin_pcg()` | Zeroes PCG state (`g_u_pcg`, `g_v_pcg`, `g_p_pcg`) |
| `run_chorin_pcg_n_steps(n)` | Advances PCG solver by *n* time steps |
| `pressure_poisson_pcg()` | PCG pressure solve with Jacobi preconditioner |
| `laplacian_apply()` | Matrix-free 5-point Laplacian (collocated grid) |
| `get_u/v/p_pcg_at(i,j)` | Point access to PCG fields |

**MAC staggered-grid solver**

| Section | Description |
|---|---|
| `init_mac()` | Zeroes MAC state (`g_u_mac`, `g_v_mac`, `g_p_mac`) |
| `run_mac_n_steps(n)` | Advances MAC solver by *n* time steps |
| `cavity_flow_mac()` | MAC main loop: predictor → divergence → PCG → correction |
| `mac_u_predictor()` / `mac_v_predictor()` | Advection-diffusion step with ghost-cell BCs |
| `pressure_poisson_pcg_mac()` | PCG pressure solve on `mac_nc × mac_nc` grid |
| `mac_correct_velocity()` | Velocity correction: u -= dt/ρ/dx · ∂p/∂x |
| `apply_pressure_bcs_mac()` | Dirichlet p=0 at top lid; Neumann on other walls |
| `get_u/v/p_mac_at(i,j)` | Point access to MAC fields |
| `get_mac_divergence_norm()` | Mean \|div u\| over PCG-interior cells (i,j = 1..nc-2) |

---

## Prerequisites

| Tool | Minimum version | Install |
|---|---|---|
| `moon` (MoonBit build tool) | 0.1.20260309 | https://www.moonbitlang.com/download/ |
| `moonc` (MoonBit compiler) | 0.8.3 | bundled with moon |
| `node` (for export verification only) | 18+ | https://nodejs.org/ |
| Chrome / Edge / Brave | 115+ | required to run wasm-gc with stringref |
| Any HTTP server | — | see "Serving the page" below |

---

## Quick Start — From Source to Browser

### 1. Install dependencies

```bash
moon version
moonc -v
node --version   # 18+ required
```

### 2. Clone and enter the project

```bash
git clone https://github.com/YuFenfen-ai/FlowLabLite.git
cd FlowLabLite
```

### 3. Run the tests

```bash
moon test --target wasm    # runs all 260 tests (2D T1–T193 + 3D T1–T67)
```

Expected output:
```
Total tests: 260, passed: 260, failed: 0
```

### 4. Build the WASM binary

```bash
bash build_wasm.sh release    # optimised build
bash build_wasm.sh            # debug build
```

The script explicitly requests 156 2D API functions; the resulting module also
contains runtime exports such as `_start` and `memory`.

### 5. Serve over HTTP

```bash
python -m http.server 8080
```

### 6. Open in Chrome 115+

```
http://localhost:8080/cmd/main/main.html
```

---

## How to Build

### Step 1 – Compile

```bash
moon build --target wasm-gc          # debug build
moon build --target wasm-gc --release  # release build
```

> **Known issue in moon 0.1.20260309:** `moon build` alone does not export
> the API functions. Use `build_wasm.sh` to re-link with full exports.

### Step 2 – Re-link with exported functions (required)

```bash
bash build_wasm.sh          # debug WASM
bash build_wasm.sh release  # release WASM
```

### Step 3 – Run the tests

```bash
moon test --target wasm
```

---

## How to Use – Local Run + Browser Viewer

### Step 1 – Configure the run (optional)

Edit the constants at the top of `cmd/main/main.mbt`:

| Constant | Default | Description |
|---|---|---|
| `timing_enabled` | `true` | Master timing switch |
| `run_chorin` | `true` | Run Chorin solver |
| `local_nt` | `nt` (500) | Chorin time steps |
| `run_simple` | `true` | Run SIMPLE solver |
| `local_simple_n` | `100` | SIMPLE iterations |
| `run_pcg` | `true` | Run Chorin-PCG solver |
| `local_pcg_nt` | `nt` (500) | PCG time steps |
| `run_mac` | `true` | Run MAC solver |
| `local_mac_nt` | `nt` (500) | MAC time steps |

### Step 2 – Run the simulation locally

```bash
bash run_local.sh                  # → results.json (all four solvers)
bash run_local.sh my_results.json  # → custom filename
```

### Step 3 – Open the local viewer

Open `cmd/main/local_viewer.html` in a browser.

### Step 4 – Load results

Drag & drop `data/sample_results.json` onto the page. Solver tabs **Chorin / SIMPLE / PCG / MAC**
appear when the JSON contains multiple solvers. Clicking a tab switches all plots
and statistics to that solver. For MAC, the grid size shown is 40×40 (cell centres).

---

## Solver Algorithms

### Chorin Projection Method (1968)

Explicit fractional-step time-marching:
1. Solve momentum equations explicitly for intermediate velocity u*
2. Solve pressure Poisson equation: ∇²p = ρ/dt · div(u*)  (Gauss-Seidel, `nit` iterations)
3. Correct velocity: u = u* − (dt/ρ) · ∇p
4. Apply boundary conditions

### SIMPLE (Patankar & Spalding 1972)

Steady-state pressure-correction iteration with under-relaxation:
1. Momentum predictor (explicit, under-relaxation α_u = 0.7)
2. Build pressure-correction source: b = −∇·u*
3. Solve ∇²p' = b (Gauss-Seidel, 50 inner iterations)
4. Update: p ← p* + α_p · p'  (α_p = 0.3); u/v corrected

### Chorin-PCG

Same fractional-step structure as Chorin but the pressure Poisson solve uses
**Preconditioned Conjugate Gradient** (PCG) with Jacobi preconditioner instead
of Gauss-Seidel:
- Matrix-free 5-point Laplacian (`laplacian_apply`)
- Jacobi preconditioner: M⁻¹r = r / (2/dx² + 2/dy²)
- Tolerance: 1×10⁻⁶, max iterations: 200
- Boundary conditions: Dirichlet p=0 at top, Neumann elsewhere

### MAC Staggered Grid (Harlow & Welch 1965)

Staggered arrangement with PCG pressure solve:
- **p** at cell centres — mac_nc × mac_nc (40×40)
- **u** at x-face centres — mac_nc × (mac_nc+1)
- **v** at y-face centres — (mac_nc+1) × mac_nc
- Ghost-cell BCs: top lid u = 2·U_lid − u[ny-1][j] (linear interpolation), no-slip on other walls
- Divergence-free guarantee: PCG-interior cells (i,j = 1..38) have exact ∇·u = 0 by construction

---

## Core 2D Solver WASM Exports

The following lists the four baseline solver APIs. The complete 2D build script
also exports RK3, FVM, scalar, Boussinesq, channel-flow, grid, airfoil, turbine,
and diagnostic APIs (156 explicitly requested functions in total).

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

---

## Test Report

### Running tests

```bash
moon test --target wasm      # 260 tests on wasm target
```

### Test summary (260 tests, all passing)

Three test files are discovered automatically:
- `cmd/main/main_wbtest.mbt` — T1–T58 (core solvers + preconditioners)
- `cmd/main/main_ext_wbtest.mbt` — T59–T193 (extended 2D tests)
- `cmd/main3d/main3d_wbtest.mbt` — 3D T1–T67

#### Chorin solver (T1–T16)

| # | Test name | Validates |
|---|---|---|
| 1 | `create_zeros_2d` | Array utility: correct dimensions, all-zero init |
| 2 | `copy_2d_array` | Deep copy, source independence |
| 3 | `generate_mesh_grid` | Coordinate range [0,2]×[0,2], monotonicity |
| 4 | `init_simulation_resets_state` | Global arrays zeroed, step counter reset |
| 5 | `boundary_conditions_after_run` | Lid u=1, no-slip walls after 10 steps |
| 6 | `step_counter` | Counter increments across multiple run_n_steps calls |
| 7 | `out_of_range_returns_zero` | get_*_at returns 0 for out-of-bounds indices |
| 8 | `constant_accessors` | nx=41, ny=41, Re=20, rho=1, nu=0.1, dt=0.001 |
| 9 | `velocity_magnitude_consistency` | get_velocity_magnitude_at = sqrt(u²+v²) |
| 10 | `max_velocity_magnitude_bounds` | max_mag >= 0, max_mag >= max_u |
| 11 | `pressure_bounded` | Pressure finite within ±1000 after 50 steps |
| 12 | `center_getters_consistent` | get_u/v/p_center = get_*_at(ny/2, nx/2) |
| 13 | `divergence_norm_nonnegative` | Mean \|div u\| >= 0 |
| 14 | `build_up_b_nonzero` | Pressure source term non-trivial with lid velocity |
| 15 | `full_simulation_produces_vortex` | After 500 steps: negative u at centre, max_u >= 1 |
| 16 | `pressure_boundary_dp_zero` | dp/dy=0 at y=0, p=0 at y=2 |

#### SIMPLE solver (T17–T26)

| # | Test name | Validates |
|---|---|---|
| 17 | `simple_init_resets_state` | All SIMPLE fields zeroed, counter reset |
| 18 | `simple_step_counter` | Counter increments correctly across batches |
| 19 | `simple_boundary_conditions` | Lid u=1, no-slip walls, v=0 at top after 20 iters |
| 20 | `simple_out_of_range_returns_zero` | get_*_simple_at returns 0 for out-of-bounds |
| 21 | `simple_residual_nonnegative` | get_simple_residual() >= 0, divergence_norm >= 0 |
| 22 | `simple_produces_flow` | Non-zero interior u, v after 50 iterations |
| 23 | `simple_max_u_bounds` | 0 <= max_u_simple <= 2 (under-relaxation bounds field) |
| 24 | `simple_pressure_boundary` | p=0 at top; p[0,:]=p[1,:] (Neumann at bottom) |
| 25 | `simple_vs_chorin_qualitative` | Both solvers show negative u at centre after 200 iters |
| 26 | `simple_independent_of_chorin` | SIMPLE iterations do not modify Chorin global state |

#### Chorin-PCG solver (T27–T34)

| # | Test name | Validates |
|---|---|---|
| 27 | `pcg_init_resets_state` | PCG fields zeroed, step counter reset |
| 28 | `pcg_step_counter` | Counter increments with run_chorin_pcg_n_steps |
| 29 | `pcg_boundary_conditions` | Lid u=1, no-slip walls (side walls only, not lid row) |
| 30 | `pcg_out_of_range_returns_zero` | get_*_pcg_at returns 0 for out-of-bounds |
| 31 | `pcg_divergence_nonnegative` | get_pcg_divergence_norm() >= 0 |
| 32 | `pcg_divergence_near_zero` | After 50 steps, divergence norm < 1×10⁻⁴ |
| 33 | `pcg_produces_flow` | Non-zero interior velocity after 10 steps |
| 34 | `pcg_vortex_formation` | After 200 steps: negative u at centre (backflow vortex) |

#### MAC staggered solver (T35–T42)

| # | Test name | Validates |
|---|---|---|
| 35 | `mac_grid_size` | get_mac_nc() = mac_nc = nx-1 = 40 |
| 36 | `mac_pressure_bc` | Dirichlet p=0 at top row (i = mac_nc-1) |
| 37 | `mac_step_counter` | Counter increments with run_mac_n_steps |
| 38 | `mac_out_of_range_returns_zero` | get_*_mac_at returns 0 for out-of-bounds |
| 39 | `mac_boundary_u` | No-slip: u=0 at left/right walls; lid: u = U_lid at top ghost |
| 40 | `mac_boundary_v` | No-slip: v=0 at bottom wall and left/right walls |
| 41 | `mac_divergence_near_zero` | After 50 steps, divergence norm (interior cells) < 1×10⁻⁴ |
| 42 | `mac_vortex_formation` | After 200 steps: negative u at centre; divergence < 1×10⁻⁴ |

#### Preconditioner tests (T43–T58)

| Range | Group | Validates |
|---|---|---|
| T43–T48 | DILU preconditioner | Modified diagonal, BC preservation, < 1% error vs Jacobi PCG |
| T49–T54 | DIC preconditioner | IC(0) Cholesky, BC preservation, < 1% error vs Jacobi PCG |
| T55–T58 | GAMG preconditioner | 2-level V-cycle, BC preservation, < 1% error vs Jacobi PCG |

#### Extended 2D suite (T59–T193) and 3D suite (T1–T67)

Core tests (T59–T83) plus advanced features (T84–T152):
|---|---|---|
| T59–T60 | Unit — array utilities | Deep-copy isolation, row independence |
| T61–T63 | Unit — Laplacian operator | x²/y² polynomial exactness, harmonic zero |
| T64–T65 | Unit — boundary conditions | Idempotency, coarse-grid apply |
| T66–T67 | Unit — RHS source term | Divergence-free oracle, formula verification |
| T68–T70 | Unit — GAMG sub-components | Prolongate constant field, restrict normalisation /4, smoother descent |
| T71–T74 | Integration — PCG residual | All 4 preconditioners satisfy ‖r‖/‖b‖ < 10·tol after solve |
| T75 | Integration — cross-preconditioner | Agreement < 1% on non-uniform polynomial RHS |
| T76–T79 | System — physics | SND sign convention, determinism, additive steps, SIMPLE mass conservation |
| T80–T83 | Regression — numerical | Modified-diag range, MAC divergence @200 steps, coarse Laplacian, vortex sign |
| T84–T91 | I/O | CSV、VTK、Tecplot、NetCDF Stub 的格式结构与错误路径 |
| T92–T108 | Validation / monitoring / schemes | VTI、监控记录、Ghia 数据、QUICK、SOR/SSOR、HTML 报告与收敛监控 |
| T109–T113 | TVD | Van Leer、Superbee、均匀场与线性场性质 |
| T114–T117 | SSP-RK3 | 初始化、边界条件、计数器与涡旋方向 |
| T118–T122 | FVM-SIMPLE | 初始化、顶盖边界、散度、涡旋和状态隔离 |
| T123–T127 | Passive scalar | 标量边界、扩散、步数和速度场隔离 |
| T128–T132 | Boussinesq | 热边界、无滑移、浮力循环和状态隔离 |
| T133–T137 | Periodic channel | Neumann/周期边界、Poiseuille 剖面和状态隔离 |
| T138–T147 | Grid components | tanh 拉伸网格、非均匀差分、曲线坐标和度量性质 |
| T148–T152 | Runtime grid | 动态尺寸、小网格运行、散度有界和尺寸恢复 |
| T153–T193 | 2D case prototypes | 翼型/水轮机几何、掩膜、状态推进及力、流量、尾迹和出口代理诊断 |
| 3D T1–T67 | 3D solvers and cases | 三套顶盖求解器、三维翼型/水轮机原型、场量与诊断接口 |

### Physical validation

**Chorin solver (Re = 20, 500 time steps):**
- Centre u-velocity ≈ −0.06 (backflow confirms clockwise primary vortex)
- Max u-velocity ≥ 1.0 (lid velocity maintained)
- Divergence norm decreases to O(10⁻²)

**SIMPLE solver (Re = 20):**
- Negative u at centre after 200 iterations confirms vortex
- Residual ‖div u‖ non-negative and decreasing
- Under-relaxation keeps max \|u\| bounded within [0, 2]

**Chorin-PCG solver (Re = 20):**
- PCG pressure convergence < 1×10⁻⁶ in typically 50–130 iterations per step
- Interior divergence norm < 1×10⁻⁴ after 50 steps
- Vortex structure (negative u at centre) confirmed after 200 steps

**MAC staggered solver (Re = 20):**
- PCG-interior cells (i,j = 1..38) guaranteed divergence-free by construction
- Divergence norm < 1×10⁻⁴ after 50 steps
- Vortex confirmed after 200 steps
- PCG iteration count decreases as flow reaches quasi-steady state (~120 → ~50 iters/step)

---

## Simulation Parameters

| Parameter | Value | Description |
|---|---|---|
| `nx`, `ny` | 41 × 41 | Grid nodes in x and y (Chorin / SIMPLE / PCG) |
| `mac_nc` | 40 | MAC cell count per direction (= nx − 1) |
| `nt` | 500 | Chorin / PCG / MAC time steps |
| `nit` | 50 | Pressure-Poisson inner iterations (Chorin / SIMPLE) |
| `dx`, `dy` | 0.05 | Grid spacing (domain = 2 × 2) |
| `dt` | 0.001 | Time step |
| `rho` | 1.0 | Fluid density |
| `nu` | 0.1 | Kinematic viscosity |
| Re | 20 | Reynolds number (u_lid × L / nu = 1 × 2 / 0.1) |
| `simple_alpha_p` | 0.3 | SIMPLE pressure under-relaxation factor |
| `simple_alpha_u` | 0.7 | SIMPLE velocity under-relaxation factor |
| `pcg_tol` | 1×10⁻⁶ | PCG convergence tolerance |
| `pcg_max_iter` | 200 | PCG maximum iterations per step |

---

## License

Apache-2.0 — see [LICENSE](LICENSE).

Developed by Fenfen Yu (余芬芬) in collaboration with
Beihang University (北京航空航天大学) and
Ezhou Hi-Modeling Technology Co., Ltd. (鄂州海慕科技有限公司).
