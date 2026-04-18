# FlowLabLite — MoonBit 在 CFD/HPC/科学计算中的优缺点分析

> 本文档基于 FlowLabLite 项目（2D 顶盖驱动流 CFD 求解器）的实际开发经验，
> 结合项目中使用的 MoonBit 语法、特性和工具链，系统总结 MoonBit 在科学计算场景下的优缺点，
> 并提出改进路径与后续计划。
> 不纳入 git 版本管理（仅供参考）。

---

## 第一部分：项目中使用的 MoonBit 语法、特性与工具

### 1.1 核心语法特性

#### 使用到的语法

| 语法特性 | 项目中的用法 | 文件 |
|---|---|---|
| `Array[T]` 嵌套二维 | `let u : Array[Array[Double]] = ...` | main.mbt |
| `for i = 0; i < n; i = i + 1` | 所有 CFD 循环（无 `i++`）| main.mbt |
| `let mut x = v` | 函数内局部可变变量 | 全部 .mbt |
| `struct` 定义 | `MonitorRecord`, `GhiaResult`, `SolverExport` | io_formats.mbt, monitor.mbt |
| `fn name(args) -> T` | 全部函数定义 | 全部 .mbt |
| `match` 表达式 | CLI 参数解析（格式分发）| io_cli.mbt |
| `Option[T]` | 函数可选返回 | io_cli.mbt |
| `Array[T].length()` | 网格尺寸查询 | 全部 .mbt |
| `"\{val}"` 字符串插值 | CSV/VTK/HTML 输出 | io_formats.mbt |
| `test "name" { ... }` | 白盒测试（108 个）| main_wbtest.mbt, main_ext_wbtest.mbt |
| `@test.assert_eq!` | 测试断言 | 同上 |
| `@test.assert_true!` | 布尔断言 | 同上 |
| `println` / `print` | 调试输出 | io_cli.mbt |
| `iter()` / `.each(fn(c: Char) {...})` | 字符串逐字符解析 | io_cli.mbt |
| `type alias` | 无（项目未使用）| — |
| `trait` | 无（项目未使用）| — |

#### 未使用 / 验证不存在的语法

| 语法 | 实际情况 | 原因 |
|---|---|---|
| `let mut g_x = 0.0`（顶层）| **不支持** | 顶层 `let` 是不可变的 |
| `phi.sin()`, `phi.cos()` | **不支持**（[4015]）| `Double` 无这些方法 |
| `a += b` | **不支持** | MoonBit 使用 `a = a + b` |
| `a[i..j]`（切片）| **不支持** | MoonBit 无切片语法 |
| 行首 `+` 续行 | **语法错误**（[0035]）| 必须拆成中间变量 |
| `import math` | **不存在** | 无标准数学库 |
| `Array.fill(n, v)` | 需手动循环填充 | 无内建 fill |

---

### 1.2 可变全局状态模式（项目自创约定）

MoonBit 顶层 `let` 不支持 `mut`，项目使用**单元素数组**模拟可变全局状态：

```moonbit
// 运行时可变参数（通过 arr[0] = x 修改）
let g_nu_runtime    : Array[Double] = [0.1]    // 运行时 nu（Re 参数）
let g_steps_override: Array[Int]    = [-1]     // CLI 步数覆盖（-1=不覆盖）
let g_quiet_mode    : Array[Bool]   = [false]  // 静默输出模式

// 四套求解器全局状态（均为 Array[Array[Double]]）
let g_u : Array[Array[Double]] = Array::make(ny, Array::make(nx, 0.0))
let g_v : Array[Array[Double]] = ...
let g_p : Array[Array[Double]] = ...
// + g_u_s/g_v_s/g_p_s (SIMPLE)
// + g_u_pcg/g_v_pcg/g_p_pcg (PCG)
// + g_u_mac/g_v_mac/g_p_mac (MAC 交错)
```

这个模式在函数调用时传引用（MoonBit 数组是引用语义），无需返回值即可修改状态。

---

### 1.3 工具链使用情况

| 工具 | 实际用法 | 版本 |
|---|---|---|
| `moon test --target wasm` | 108 个测试，每次 60-90s | 0.1.20260309 |
| `moon build --target wasm` | 构建（但不导出函数）| 同上 |
| `moon run cmd/main --target wasm` | 运行求解器输出结果 | 同上 |
| `build_wasm.sh` | 重新链接 WASM 并导出 62 个函数 | 自定义脚本 |
| `run_local.sh` | 本地运行 + 提取 JSON 结果 | 自定义脚本 |

---

## 第二部分：MoonBit 在科学计算场景下的优缺点

### 2.1 优点

#### A. 零依赖 WebAssembly 部署

MoonBit 的 `--target wasm`（wasm-gc 规范）生成的二进制文件可直接在 Chrome 115+ 中运行，
无需任何 C 扩展、FFI、或 Python 运行时。这对科学计算的交互式可视化有独特价值：

- 浏览器即是运行平台，无需安装环境
- 数值结果（62 个 WASM 导出函数）通过 JS 调用，实时渲染
- 不依赖 NumPy/SciPy/Matplotlib 等 Python 生态

**量化：** FlowLabLite 的 HTML 界面 + WASM 文件总大小约 200KB，打开即用。

#### B. 强类型系统防止物理量混淆

在 CFD 代码中，容易出现将压力场误传给速度函数、或混淆行/列索引等错误。
MoonBit 的静态类型系统在编译期捕获：

```moonbit
// 假设函数签名
fn compute_divergence(u: Array[Array[Double]], v: Array[Array[Double]]) -> Double

// 传错参数 → 编译器立即报 [4016] 类型不匹配
let d = compute_divergence(g_p, g_u)  // ← 编译错误，不会运行到
```

相比 Python 的 `numpy.ndarray`，MoonBit 的类型错误在编译期捕获，
不会产生"代码运行但物理量单位错误"的隐患。

#### C. 内置测试框架，天然适合 TDD

`test "名称" { ... }` 语法内置于语言，无需任何测试框架依赖。
FlowLabLite 项目在 108 个测试中验证了：
- 数值算法正确性（Ghia 基准对比）
- 边界条件幂等性
- 求解器独立性（运行 SIMPLE 不影响 Chorin 状态）
- 数值符号惯例（SND：对称负定拉普拉斯，压力为负）

**量化：** 108 个测试，单次 `moon test --target wasm` 约 60-90 秒，每次提交前强制运行。

#### D. 纯函数风格天然适合科学计算验证

项目中 `monitor.mbt`、`schemes.mbt`、`validation.mbt` 全部是纯函数：

```moonbit
// 纯函数：输入数组 → 输出标量，无副作用
fn compute_kinetic_energy(u: Array[Array[Double]], v: Array[Array[Double]],
                           nr: Int, nc: Int, dx_: Double, dy_: Double) -> Double
```

纯函数特性：
- 可独立单元测试（无需初始化求解器状态）
- 可与参考解析解直接对比（无中间状态污染）
- 符合 OpenFOAM `functionObjects` 的设计思路

#### E. 不可变默认，减少并发数据竞争（面向未来）

MoonBit 的不可变默认意味着，一旦 MoonBit 支持并发（如 Actor 模型），
CFD 区域分解中的只读共享数据（网格参数、物理常数）不需要额外的同步机制。

---

### 2.2 缺点与改进需求

#### X1. 无标准数学函数库（最大制约）

**现状：** `Double` 类型没有 `sin`, `cos`, `exp`, `log`, `abs`（除 `sqrt`）。
这直接限制了科学计算场景的实用性：

- 无法实现解析解验证（如 Taylor-Green 涡、Beltrami 流需要 sin/cos）
- 无法实现物理场 RHS（如 Taylor-Hood 元素的右端项需要 exp）
- 无法进行量纲分析或无量纲化（雷诺数、Peclet 数的 exp 形式）

**项目中的替代方案：** 多项式近似
```moonbit
// 替代 sin(π·i/N)·sin(π·j/N) 的平滑场
b[i][j] = (fi * (nr1 - fi)) * (fj * (nc1 - fj))
```

**改进建议：**
- 短期：MoonBit 标准库添加 `@math.sin`, `@math.cos`, `@math.exp`, `@math.log`
- 中期：支持 FFI 调用 C 数学库（`libm`）
- 长期：编译器内联优化（LLVM `llvm.sin` 内建函数）

#### X2. 无 BLAS/LAPACK 绑定（高性能数值计算的瓶颈）

**现状：** MoonBit 没有线性代数库绑定。项目中实现的线性代数操作：
- Gauss-Seidel 迭代（50 次内迭代）
- PCG（预条件共轭梯度）+ 4 种预条件子（Jacobi/DILU/DIC/GAMG）
- SOR/SSOR

这些是**完全手写**的 MoonBit 实现，性能比 OpenBLAS 差约 5-10×。

**量化：**

| 方法 | 性能（41×41/500步）| 参考 |
|---|---|---|
| MoonBit（wasm-gc, Wasmtime）| 4021ms | 本项目 |
| Java（JDK JIT）| 47ms | bench/ |
| C（gcc -O2）| 约 6ms* | 估算 |
| Python numpy | 约 180ms* | 估算 |

*C/Python 数据来自 bench/ 基准程序，MoonBit 仅运行 Chorin 求解器。

**改进建议：**
- 短期：FFI 绑定 `libopenblas`（`dgemm`, `dgemv`, `ddot` 等）
- 中期：生成 WASM SIMD 指令（wasm-simd128 扩展，已有提案）
- 长期：支持 wasm-threads（共享内存 + SharedArrayBuffer）

#### X3. 无并行支持（SIMD/多线程）

**现状：** MoonBit wasm-gc 目标不支持：
- SIMD（wasm-simd128，4×f64 向量）
- 多线程（wasm-threads，SharedArrayBuffer）
- GPU 计算（WebGPU 计算着色器）

CFD 中，雷诺数较高时需要细密网格（≥161×161），单线程计算瓶颈明显。

**改进建议：**
- 短期：生成 wasm-simd128（对向量化内积有 4× 加速）
- 中期：wasm-threads 支持（区域分解并行）
- 长期：WebGPU 后端（计算着色器，适合密集矩阵运算）

#### X4. 无稀疏矩阵数据结构

**现状：** 项目中所有矩阵均使用 `Array[Array[Double]]`（密集格式）。
对于高雷诺数 CFD（大网格）或 FEM 问题，压力 Poisson 方程的系数矩阵是稀疏的（5 点模板），
密集存储浪费大量内存且阻碍向量化。

**改进建议：**
- 短期：项目内实现简单 CSR（压缩行存储）格式
- 中期：MoonBit 标准库提供 `SparseMatrix[T]` 类型
- 长期：支持 WASM 内存视图（`Int32Array` / `Float64Array` 互操作）

#### X5. 顶层不可变性导致非惯用代码

**现状：** `let mut` 只在函数体内有效，顶层必须用 `Array[T]` 包装：
```moonbit
let g_nu_runtime : Array[Double] = [0.1]
// 修改：g_nu_runtime[0] = new_nu
```

这对科学计算中常见的"全局物理参数可配置化"（Re, dt, nx, ny 等）非常不便，
且容易被初学者误写为 `let mut g_nu = 0.1`（顶层不支持）。

**改进建议：** 支持 `let mut` 顶层绑定，或提供 `var` 关键字。

#### X6. `moon test` 无测试过滤

**现状：** 运行 `moon test --target wasm` 总是运行全部 117 个测试（60-90 秒）。
无法仅运行某个子集（如 `--filter T114`），阻碍快速迭代验证。

**改进建议：** 支持 `moon test --filter "rk3_*"` 或 `moon test --test T114`。

---

#### X7. 大写字母值标识符被解析为类型构造器（2026-04-19 新增）

**现状：** MoonBit 的标识符命名规则与 Python/C/Fortran 不同：大写字母开头的标识符（如 `L`、`L1u`、`A`、`B`）在 `let` 值绑定中被编译器解析为类型名，触发 `Error [4021]: unbound`。

**实际影响（Step J SSP-RK3 实现中发现）：**

```moonbit
fn rhs_u_dt(...) -> Array[Array[Double]] {
  let L = create_zeros_2d(nr, nc)   // ← Error [4021]: L is unbound
  ...
}
```

数学/CFD 代码中常见的大写命名（`L`=算子、`A`=矩阵、`B`=右端向量）在 MoonBit 中全部失效，需要改为小写描述性名称（`rhs`、`mat_a`、`bvec`）。

**改进建议：** 允许局部 `let` 绑定中使用大写字母标识符，或提供更清晰的错误提示区分"类型上下文中的大写标识符"与"值上下文中的大写标识符"。

---

#### X8. `for _` 通配符不能作为循环计数器（2026-04-19 新增）

**现状：** C 风格 `for _ = 0; _ < n; _ = _ + 1` 触发 `Error [3002]: unexpected token '='`，因为 `_` 是通配符模式，MoonBit 解析器将其与函数式 `for _ in ...` 混淆。

**实际影响（Step J `run_rk3_n_steps` 函数）：**

需要将 `for _ = 0` 改为 `for _k = 0`，对于 CFD 初学者不直观，与 Python/C 习惯不同。

**改进建议：** 允许 `for _ = 0` 作为丢弃计数器的语法糖，或给出更明确的错误提示引导用户使用 `_k`。

---

## 第三部分：与 CFD/HPC 生态结合的改进路径

### 3.1 短期可行（无需语言改动）

| 改进项 | 实现方式 | 难度 |
|---|---|---|
| 数学函数 | FFI 调用 `libm`（C 库）| 低 |
| VTK/STL 文件读取 | 纯 MoonBit 文本解析 | 低 |
| 参数化网格尺寸（nx/ny）| 动态分配 `Array::make(n, ...)` | 高 |
| BLAS 密集矩阵乘法 | FFI 绑定 `libopenblas` `dgemm` | 中 |

### 3.2 中期需要工具链支持

| 改进项 | 所需工具链特性 | 影响 |
|---|---|---|
| 向量化运算 | wasm-simd128 codegen | 4× 内积加速 |
| 多线程区域分解 | wasm-threads + SharedArrayBuffer | 8-16× 并行加速 |
| 稀疏矩阵标准库 | MoonBit stdlib `sparse` 包 | 大网格内存效率 |

### 3.3 长期研究方向

| 改进项 | 技术路径 |
|---|---|
| GPU 计算（密集矩阵）| WebGPU 计算着色器，MoonBit → WGSL 代码生成 |
| CGNS/HDF5 文件格式 | FFI → libcgns + libhdf5（大型 CFD 网格交换格式）|
| 区域分解（MPI 类）| Actor 模型（如果 MoonBit 实现 Actor 并发）|
| 高阶 FEM | MoonBit → WASM → 调用 Firedrake/FEniCS Python 求解器 |

---

## 第四部分：FlowLabLite 项目后续改进计划（todo3）

详见 `todo3.md`（正在编写），摘要如下：

| 阶段 | 内容 | 依赖 |
|---|---|---|
| P1（近期）| TVD 限流器（Van Leer, Superbee）| 无 |
| P1 | RK3 时间推进 | 无 |
| P1 | HTML 界面改进（导航链接、图例单位、颜色主题）| 无 |
| P2（中期）| FVM 基础求解器（5th SolverExport）| 无 |
| P2 | 被动标量输运 | 速度场 |
| P2 | 能量方程 + Boussinesq 近似 | 被动标量 |
| P2 | 边界条件库扩展 | FVM |
| P3（远期）| 3D 顶盖驱动流（独立包 cmd/main3d/）| 运行时 nx/ny/nz |
| P3 | 拉伸网格 | 运行时网格 |
| P3 | 曲线网格基础 | 拉伸网格 + FVM |

---

## 总结

MoonBit 在 FlowLabLite 这类**教学/演示级 CFD 求解器**中表现良好：
- 零依赖 WASM 部署是独特优势
- 强类型 + 内置测试 + 纯函数风格适合 AI 协同开发
- 编译器错误信息精准，减少调试成本

但在**HPC/生产级 CFD**场景中，当前版本还缺少：
- 数学函数库（sin/cos/exp）
- 高性能线性代数（BLAS/LAPACK 绑定）
- 并行计算支持（SIMD/多线程）
- 稀疏矩阵数据结构

这些是未来 MoonBit 进入 HPC 领域的必要条件。

---

*作者：Fenfen Yu（余芬芬），AI 协作：Claude Sonnet 4.6*
*日期：2026-04-18*
