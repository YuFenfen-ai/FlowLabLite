# FlowLabLite — 规划过程记录

> 本文档记录 todo2 → todo3 阶段的完整规划过程，包括需求梳理、方案选择、分阶段设计思路。
> 作为 `todo3.md`（实施清单）和 `decides.md`（架构决策）的上游输入，记录"为什么这样规划"。

---

## 一、背景与起点

### 已完成状态（todo2 结束，2026-04-18）

```
四个 CFD 求解器：Chorin / SIMPLE / PCG / MAC
108 个测试，全部通过（moon test --target wasm）
I/O 格式：CSV / VTK / Tecplot / VTI / HTML 报告 / NetCDF stub
CLI 参数：--re / --steps / --solver / --format / --scheme / --validate-ghia / --monitor
收敛监控：CFL、KE、R_u/R_v、div_norm、SIMPLE 方程残差
多语言基准：Java / C / Python / MoonBit 基准代码与报告
```

### 用户新需求（触发 todo3 规划）

用户在 todo2 完成后提出：

1. **文档需求**：
   - `experience.md`：MoonBit 工具链对 AI 开发的帮助与挑战（不纳入 git）
   - `real_pros_cons.md`：MoonBit 在 CFD/HPC 场景的优缺点（不纳入 git）
   - `multilang_ben.md` + `bench/`：四语言性能基准（**含 Java**，纳入 git）

2. **todo2 遗留步骤**：Step I（TVD）、Step J（RK3/隐式 Euler）、Step K（运行时 nx/ny）

3. **新功能（12 项）**：
   - 有限体积法（FVM）基础求解器
   - HTML 界面改进（等值线标注、图例单位、互链、颜色主题）
   - 被动标量输运
   - 能量方程 + Boussinesq 近似
   - 边界条件库扩展
   - 3D 顶盖驱动流
   - 拉伸网格
   - 曲线网格基础

4. **工作流约定**：先写理论（theory.md）和计划（todo3.md），用户审核后再实施

---

## 二、规划分阶段策略

### 核心原则

**原则 A：文档先行**
先写 theory.md（原理公式）+ todo3.md（实施计划）+ 决策讨论，用户审核通过后再编码。
理由：复杂功能（FVM/3D/曲线网格）的数值公式一旦写错，代码也会错；先对齐公式可以减少返工。

**原则 B：回归零风险**
每个新功能必须：
- 不修改现有 4 个求解器的任何代码路径
- 新增测试编号从 T109 开始（不覆盖 T1–T108）
- 每步完成后运行 `moon test --target wasm` 确认 108 个测试仍然通过

**原则 C：优先级分层**
```
P1（立即可实施，无需审核）：HTML 改进（Step 2a/2b/3/4）
P1（公式相对简单）：        TVD（Step I）、RK3（Step J）
P2（需 theory.md 审核）：   FVM、被动标量、能量方程、BC 库、Step K
P3（依赖前置步骤）：        3D 顶盖流、拉伸网格、曲线网格
```

**原则 D：独立包策略**
高风险新功能（3D 求解器）使用独立包 `cmd/main3d/`，而非在 `main.mbt` 内扩展维度。
理由：独立包与现有代码物理隔离，2D 的 108 个测试无任何风险。

---

## 三、文档规划过程

### 3.1 experience.md（不纳入 git）

**规划思路：** 从实际开发经历出发，记录 MoonBit 工具链对 AI 协作的影响。分两个视角：
- Part A（帮助）：哪些特性让 AI 代码生成更可靠？
- Part B（挑战）：哪些特性让 AI 频繁犯错？

**内容结构选择：** 按工具链特性分条目（而非按时间线），便于未来 MoonBit 社区参考。

**量化指标来源：**
- "108 个测试中类型错误占 15%" — 来自 todo2 实际统计
- "每次 moon test 60-90 秒" — 来自实测
- "行续行 + 问题出现约 8 次" — 来自 todo2 session 统计

### 3.2 real_pros_cons.md（不纳入 git）

**规划思路：** 从 CFD/HPC 工程视角（而非 AI 协作视角）评估 MoonBit，目标读者是考虑用 MoonBit 做科学计算的工程师。

**结构选择：**
1. 已使用的语法/特性清单（事实层）
2. 优点分析（与 Python/C++ 比较优势）
3. 缺点/改进需求（技术债）
4. 改进路线图（短/中/长期）

### 3.3 multilang_ben.md + bench/

**需求演变过程：**
- 初始计划：Python + C + MoonBit（3 语言）
- 用户追加："还要上 java 语言，所以一共是 4 个语言版本"
- 最终：Java / C / Python (numpy + pure) / MoonBit

**基准设计决策：**

| 决策点 | 选项 | 选择理由 |
|---|---|---|
| 算法 | Chorin+GS（与主项目完全一致）| 可直接对比 MoonBit 实现 |
| 网格 | 41/81/161（三个规模）| 覆盖小/中/大，测量复杂度增长 |
| 步数 | 500（与项目默认一致）| 与项目结果可比 |
| 重复次数 | 5/3/3（小网格更多次）| 小网格随机误差影响大 |
| Java 热身 | 2 次预运行不计时 | JIT 编译时间不混入基准 |
| MoonBit 计时 | `moon run` 整体计时 | wasm-gc 含全部 4 求解器，单独计时需解析 JSON |

**实际测量结果（Windows 11 / i7）：**
- Java 41×41/500 步：47.2ms（JIT 热身后）
- Java 81×81：193.8ms，161×161：768.8ms
- MoonBit Chorin 单独（from JSON）：4021ms（含 wasm-gc 运行时开销）
- C / Python：Windows 环境未能直接运行（需 WSL/MinGW），报告中注为估算值

---

## 四、theory.md 规划过程

### 章节选择依据

| 章节 | 对应功能 | 为何必须写完再实施 |
|---|---|---|
| §2 TVD | Step I | 限制函数选型（Van Leer vs Superbee）影响 TVD 区域的范围 |
| §3 RK3 | Step J | SSP-RK3 系数（Shu-Osher vs Williamson）选型 |
| §4 FVM | Step 1 | SIMPLE 在 FVM 框架的系数推导，直接影响代码实现 |
| §5 3D | Step 5 | 7 点模板推导、6 面 BC 设置细节 |
| §6 被动标量 | Step 6 | Pe 数极限验证方案（Pe→0/∞ 解析解）|
| §7 能量方程 | Step 7 | Ra/Pr 参数化、De Vahl Davis 基准数据 |
| §8 BC 库 | Step 8 | 各类 BC 的离散实现（Neumann/对称/周期）|
| §9/10 网格 | Step 9/10 | 非均匀系数推导、雅可比矩阵计算 |

### §1 综述的设计

包含已实现求解器的简要回顾（Chorin 步骤、QUICK、SOR），作为 §2-§10 的参照基线。
让 theory.md 自包含，读者无需另查代码即可理解数值方法全貌。

---

## 五、todo3.md 规划过程

### 步骤排序逻辑

```
依赖关系图：

Step I (TVD) ────────────────────────────────┐
Step J (RK3) ─────────────────────────────── Step K (运行时网格) ── Step 5 (3D)
Step 2a/2b/3/4 (HTML) ── 独立，立即可做
Step 1 (FVM) ─────────────────────────────── Step 8 (BC 库)
Step 6 (被动标量) ──────────────────────────── Step 7 (能量方程)
Step 9 (拉伸网格) ──────────────────────────── Step 10 (曲线网格)
```

**P1 选择依据：** HTML 改进无数值风险，Step I/J 理论相对成熟（TVD/RK3 是标准方法），可以在用户审核 theory.md 的同时并行实施。

**P2 选择依据：** FVM/被动标量/能量方程需要 theory.md 公式审核通过再实施，避免数值公式写错导致代码重写。

**P3 选择依据：** 3D 依赖 Step K（运行时 nx/ny），曲线网格依赖拉伸网格，放在最后。

### 测试编号规划

```
T1–T58    (main_wbtest.mbt)      — 原有四求解器测试
T59–T91   (main_ext_wbtest.mbt)  — 扩展测试（PCG/GAMG/I-O）
T92–T108  (main_ext_wbtest.mbt)  — todo2 Steps A-M 新增
T109–T151 (main_ext_wbtest.mbt)  — todo3 计划新增（43 个）
```

### 关键设计决策讨论

**D-1：FVM 实现方式**

考虑过两种方案：
- 在 `main.mbt` 追加 FVM 函数（修改最少文件）
- 新建 `solver_fvm.mbt`（独立文件）

选独立文件原因：`main.mbt` 已经 2000+ 行，FVM 的面通量逻辑与现有 FDM 节点差分完全不同，混入同一文件会造成概念混乱。独立文件也更容易在未来独立测试和替换。

**D-5：3D 策略**

考虑过：
- 在 `main.mbt` 添加三维版本（`g_u_3d`, `g_v_3d`, `g_w_3d`）
- 独立包 `cmd/main3d/`

独立包的决定性理由：3D 网格内存需求是 2D 的 `nz` 倍（nz=41 则内存翻 41 倍），如果放在同一 WASM 二进制里会让 2D 版本加载时也分配大量 3D 内存，影响浏览器体验。独立包 = 独立 WASM = 完全隔离。

**D-J1：RK3 与 Chorin 的耦合**

RK3 的每个子步都需要求解压力 Poisson 方程（即每步 3 次 GS 内迭代），这意味着不能简单地"在速度更新循环外加一层 RK3 循环"，而必须将右端项提取为独立函数 `rhs_u/rhs_v`，每个子步分别调用。

这个设计与现有 Chorin `run_n_steps` 的结构有所不同，决定新建全局状态 `g_u_rk3/g_v_rk3/g_p_rk3`，保持与原 Chorin 状态完全独立。

**D-K：运行时 nx/ny 的难度评估**

这是 todo3 中难度最高的单项（标注"极高"）：

| 影响范围 | 工作量 |
|---|---|
| 所有求解器的 `Array::make(nx, ...)` 改为运行时参数 | 高 |
| 全局状态数组从静态 41×41 改为懒初始化 | 高 |
| 所有内层循环的 `nx`/`ny` 常量改为函数参数 | 中 |
| 测试需要验证不同网格尺寸的数值等价性 | 中 |
| WASM 导出函数签名变化（`get_nx()` 返回动态值）| 低 |

计划用 `Array[Int]` 全局开关 + 懒初始化模式，最小化对现有代码的改动。

---

## 六、HTML 改进规划

### 为什么单独列出 HTML 改进

HTML 改进（Step 2a/2b/3/4）：
- 不涉及任何 MoonBit 代码修改
- 不需要理论公式审核
- 没有数值回归风险
- 用户体验改善立竿见影

因此在规划时将其标记为"立即可实施"，与需要审核的复杂功能并行进行。

### Step 2a：等值线标注的技术选型

等值线生成有两种方案：
1. **JS 端 Marching Squares**：用当前 `get_p_at(i,j)` 读取压力值，在 JS 中计算等值线路径
2. **MoonBit 计算等值线路径**：新增 WASM 导出返回等值线坐标数组

选方案 1 原因：等值线是纯可视化功能，不属于数值计算，放在 JS 更自然；MoonBit 端无需新增 WASM 导出。

### Step 3：互链设计

只需在两个 HTML 文件的 header 分别添加一个 `<a>` 标签，加上简单 CSS。
保持链接为相对路径（`href="local_viewer.html"`），不硬编码 localhost 端口号。

### Step 4：颜色主题

四种主题（Dark/Light/Transparent/Print）通过 CSS 变量 `--c-bg`, `--c-surface`, `--c-text` 控制，
`cycleTheme()` 函数在 `<body>` class 间循环切换。Print 主题去除背景色，适合截图放论文。

---

## 七、回归保护设计

### 每步必须执行的检验

```bash
# 1. 单元测试（最重要）
moon test --target wasm   # 目标：108 + 新增 tests，全部通过

# 2. 数值回归（Chorin 结果不变）
bash run_local.sh --solver chorin --format csv > /tmp/chorin_new.csv
diff docs/chorin_baseline.csv /tmp/chorin_new.csv   # 零差异

# 3. CLI 冒烟测试（新功能可运行）
bash run_local.sh --re 100 --steps 2000 --validate-ghia
bash run_local.sh --format html --re 100 > /tmp/report.html
```

### 测试编号连续性

每个新步骤的测试紧接上一步编号，不跳号、不复用，确保历史测试可追溯。

---

## 八、文档体系规划

### 不纳入 git（仅本地参考）

| 文件 | 内容 | 读者 |
|---|---|---|
| `experience.md` | MoonBit 对 AI 开发的影响（两部分）| MoonBit 社区、AI 研究者 |
| `real_pros_cons.md` | MoonBit CFD/HPC 优缺点 | 科学计算工程师 |
| `bugs.md` | Bug 记录（B001…）| 项目内部 |
| `decides.md` | 架构决策记录（D001…）| 项目内部 |

### 纳入 git（随代码版本管理）

| 文件 | 内容 | 更新时机 |
|---|---|---|
| `docs/theory.md` | 数值方法理论公式（§1–§10）| 每新增功能时追加对应章节 |
| `todo3.md` | 实施清单（含测试矩阵）| 每步完成后更新状态 |
| `docs/multilang_ben.md` | 多语言基准报告 | 获取新测量数据时更新 |
| `bench/` | 基准代码 | 新增语言时更新 |
| `CLAUDE.md` | 项目简报（AI 上下文）| 每次架构变动后更新 |
| `plan.md` | 本规划文档 | 新 session 开始时追加 |

---

## 九、todo2 规划回顾（历史记录）

### todo2 的规划约束

```
nu = 0.1 是编译期常量  → 引入 g_nu_runtime : Array[Double] = [nu]
nx = ny = 41 编译期常量 → Step K 后续解决
无文件 I/O             → 仍用 stdout 重定向
WASM API 最小化新增    → 仅 Monitor 新增 4 个导出
```

### todo2 关键设计决策

**MonitorRecord 归属（Step B vs Step M）**

规划时确定 `MonitorRecord` struct 定义在 `io_formats.mbt`（Step B），
`monitor.mbt`（Step M）只定义纯计算函数，不定义数据结构。
这避免了两个文件重复定义同一 struct 的编译错误（实际发生过，见 Bug #23）。

**`--validate-ghia` 的 dispatch 位置**

规划时未预见到 `dispatch_format_cli` 的早返回问题：
函数在 `fmt == "json"` 时早返回，`--validate-ghia` 放在后面永远到不了。
修复方案：将 `--validate-ghia` 检测提前到 `fmt == "json"` 守卫之前（见 Bug #22）。

### todo2 实施顺序（已完成）

```
Step 0: features.md, solver_monitor.md, CLAUDE.md 更新    → commit d89bc18
Step A: format_vti, T92-T93                               → commit a600cb2
Step B: MonitorRecord, format_centerline_csv, T94-T95     → commit 82a5f74
Step C: g_nu_runtime, --re/--steps CLI, T96               → commit e5d3574
Step D: validation.mbt, Ghia 17点, T97-T98               → commit cefd345
Step E: schemes.mbt, QUICK, T99-T100                     → commit fb60839
Step F: SOR/SSOR, T101-T102                              → commit 2769619
Step G: HTML 自包含报告, T103                             → commit d4bcaf5
Step H: scan_re.sh                                       → commit 0f10cc3
Step M: monitor.mbt, 4个WASM导出, T104-T108              → commit c11134a

最终状态: 108 tests, all passing
```

---

*作者：Fenfen Yu（余芬芬），AI 协作：Claude Sonnet 4.6*
*创建：2026-04-19*
