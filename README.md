# 二维超晶格紧束缚参数计算

本代码库用于从二维连续空间超晶格势能出发，计算最低两个能带对应的两子格紧束缚模型参数。标准方法是严格的全 \(U(2)\) Marzari-Vanderbilt 最大局域 Wannier 函数方法。

## 中文版

### 1. 计算目标

连续模型为

$$
H=\frac{\mathbf p^2}{2m}+V(x,y),
$$

$$
V(x,y)=-
\left[
V_x\cos^2(kx)
+V_y\cos^2(ky)
+V_{\mathrm{int}}\cos(kx)\cos(ky)
\right].
$$

程序内部使用

$$
k=1,\qquad
E_r=\frac{\hbar^2k^2}{2m}=1,\qquad
a=\frac{\pi}{k}=\pi.
$$

当 \(V_{\mathrm{int}}\neq 0\) 时，晶格包含两个不等价子格 \(A/B\)。代码将最低两个连续能带映射为两子格紧束缚哈密顿量

$$
H_{\mathrm{TB}}(\mathbf q)=
\begin{pmatrix}
\xi_A(\mathbf q) & \gamma(\mathbf q)\\
\gamma^*(\mathbf q) & \xi_B(\mathbf q)
\end{pmatrix},
$$

其中 \(\mathbf q=(q_1,q_2)\)，对应超晶胞基矢

$$
\mathbf a_1=\pi(\hat x+\hat y),\qquad
\mathbf a_2=\pi(\hat x-\hat y).
$$

本代码输出的 TB 模型为

$$
\begin{aligned}
\xi_A(\mathbf q)
&=\epsilon_A
-2t_{Ad}\left[\cos(2\pi q_1)+\cos(2\pi q_2)\right]\\
&\quad
-2t_{A2x}\cos\!\left[2\pi(q_1+q_2)\right]
-2t_{A2y}\cos\!\left[2\pi(q_1-q_2)\right],
\end{aligned}
$$

$$
\begin{aligned}
\xi_B(\mathbf q)
&=\epsilon_B
-2t_{Bd}\left[\cos(2\pi q_1)+\cos(2\pi q_2)\right]\\
&\quad
-2t_{B2x}\cos\!\left[2\pi(q_1+q_2)\right]
-2t_{B2y}\cos\!\left[2\pi(q_1-q_2)\right],
\end{aligned}
$$

$$
\gamma(\mathbf q)=
-t_x\left[1+e^{-i2\pi(q_1+q_2)}\right]
-t_y\left[e^{-i2\pi q_1}+e^{-i2\pi q_2}\right].
$$

| 参数 | 物理含义 |
|---|---|
| `epsilonA`, `epsilonB` | \(A/B\) 子格 onsite energy |
| `Delta` | 子格能量差，\(\Delta=\epsilon_B-\epsilon_A\) |
| `tx`, `ty` | 沿物理 \(x/y\) 方向的最近邻 \(A-B\) hopping |
| `tAd`, `tBd` | 沿超晶胞对角方向的 \(A-A\)、\(B-B\) hopping |
| `tA2x`, `tA2y` | \(A-A\) 沿 \(2a\hat x\)、\(2a\hat y\) 的次近邻 hopping |
| `tB2x`, `tB2y` | \(B-B\) 沿 \(2a\hat x\)、\(2a\hat y\) 的次近邻 hopping |

### 2. 方法概述

标准计算入口为

```matlab
result = calculate_superlattice_tb_parameters(cfg);
```

算法步骤：

1. 使用平面波展开求解连续哈密顿量。
2. 取最低两个能带构成孤立两带子空间。
3. 在每个 \(\mathbf q\) 点对两带子空间做完整 \(U(2)\) gauge 优化。
4. 最小化离散 Marzari-Vanderbilt spread functional，得到最大局域 Wannier gauge。
5. 在该 gauge 下构造两带 Bloch 哈密顿量。
6. Fourier 变换到实空间 Wannier 矩阵元，并读出命名 TB 参数。

关键文件：

| 文件 | 作用 |
|---|---|
| `main_calculate_superlattice_tb.m` | 主脚本，直接修改参数并运行 |
| `calculate_superlattice_tb_parameters.m` | 标准计算函数 |
| `run_superlattice_tb_standard_benchmarks.m` | benchmark 与数值验证 |
| `private/*.m` | PWE、MLWF、Fourier 提参和绘图重构等内部函数 |

### 3. 代码结构

```text
superlattice_tb_standard/
  README.md
  main_calculate_superlattice_tb.m
  calculate_superlattice_tb_parameters.m
  run_superlattice_tb_standard_benchmarks.m
  private/
    *.m
```

主程序是 `main_calculate_superlattice_tb.m`。如果需要在其他脚本中调用，则使用 `calculate_superlattice_tb_parameters(cfg)`。

### 4. 运行方式

直接运行：

```matlab
cd('D:/huzhongshu/code/AICoding/BasicParameters/superlattice_tb_standard');
run('main_calculate_superlattice_tb.m');
```

主程序开头显式给出参数，例如

```matlab
Vx = 6.0;
Vy = 6.0;
Vint = 2.0;

npw = 4;
nk = 15;
maxIter = 2;
siteMaxIter = 12;
stepScale = 0.20;
```

函数式调用：

```matlab
cfg = struct();
cfg.Vx = 6.0;
cfg.Vy = 6.0;
cfg.Vint = 2.0;
cfg.npw = 4;
cfg.nk = 15;

result = calculate_superlattice_tb_parameters(cfg);
disp(result.tb);
```

最重要输入：

| 字段 | 含义 |
|---|---|
| `Vx`, `Vy`, `Vint` | 势能深度，单位为 \(E_r\) |
| `npw` | 平面波截断 |
| `nk` | 每个倒空间方向的准动量网格数 |
| `maxIter`, `siteMaxIter` | MV-MLWF 全局和局域优化步数 |
| `stepScale` | 局域 \(U(2)\) 更新阻尼 |
| `wannierGridPoints` | Wannier 函数实空间网格数 |

### 5. 输出接口

`result.tb` 是最终 TB 参数，包含

```text
epsilonA, epsilonB, Delta,
tx, ty,
tAd, tBd,
tA2x, tA2y,
tB2x, tB2y
```

主要诊断量：

| 字段 | 含义 |
|---|---|
| `result.bandsPwe` | 连续模型最低两条 PWE 能带 |
| `result.tbBands` | 用 TB 参数重构的两条能带 |
| `result.bandError` | TB 与 PWE 能带差 |
| `result.diagnostics.maxBandError` | 最大能带重构误差 |
| `result.diagnostics.initialSpread` | MLWF 优化前 spread |
| `result.diagnostics.finalSpread` | MLWF 优化后 spread |
| `result.strictMlwf.finalCenters` | Wannier 中心 |
| `result.wannier` | 实空间 Wannier 函数 |

主脚本会同时以 \(E_r\) 和 Hz 打印参数。Hz 换算默认使用 \(^{87}\mathrm{Rb}\) 原子和 1064 nm 激光。

### 6. HTML 可视化

本仓库提供一个静态 HTML 可视化页面：

```text
visualize_superlattice_tb.html
```

它读取 MATLAB 导出的 JSON 数据，展示势能图、A/B 格点、代表性 hopping 箭头、TB 参数、Wannier 密度以及 PWE/TB 能带对比。生成 JSON 的命令为

```matlab
cfg = struct('Vx',6,'Vy',6,'Vint',2,'npw',4,'nk',15);
export_superlattice_tb_visualization_data(cfg);
```

默认会写入

```text
visualization_data/superlattice_tb_default.json
```

打开 HTML 后，可以直接拖入这个 JSON 文件；如果通过本地服务器或 GitHub Pages 打开，也可以点击页面中的 `Load bundled default JSON`。

### 7. 验证方法

运行

```matlab
report = run_superlattice_tb_standard_benchmarks();
```

benchmark 会检查：

- 一维 PWE 与独立 Floquet/Mathieu 参考解的一致性。
- \(V_{\mathrm{int}}=0\) 时 \(\epsilon_A=\epsilon_B\)，且 \(t_x,t_y\) 回到一维结果。
- \(V_x=V_y\) 时 \(x/y\) hopping 的对称性。
- TB 能带对 PWE 最低两带的重构误差。
- 命名 TB 参数与 Fourier/Wannier 矩阵元的一致性。
- `npw`、`nk` 收敛性和长程 hopping 尾项。

用于正式结果时，建议扫描 `npw` 和 `nk`，并将残余变化作为数值误差估计。

---

# Tight-Binding Parameter Extraction for a 2D Superlattice

This repository extracts two-sublattice tight-binding parameters for the lowest two bands of a continuous 2D optical superlattice. The standard method is a strict full-\(U(2)\) Marzari-Vanderbilt maximally localized Wannier function calculation.

## English Version

### 1. Goal

The continuous model is

$$
H=\frac{\mathbf p^2}{2m}+V(x,y),
$$

$$
V(x,y)=-
\left[
V_x\cos^2(kx)
+V_y\cos^2(ky)
+V_{\mathrm{int}}\cos(kx)\cos(ky)
\right].
$$

The internal units are

$$
k=1,\qquad
E_r=\frac{\hbar^2k^2}{2m}=1,\qquad
a=\frac{\pi}{k}=\pi.
$$

For \(V_{\mathrm{int}}\neq 0\), the lattice has two inequivalent sublattices \(A/B\). The code maps the lowest two continuous bands to

$$
H_{\mathrm{TB}}(\mathbf q)=
\begin{pmatrix}
\xi_A(\mathbf q) & \gamma(\mathbf q)\\
\gamma^*(\mathbf q) & \xi_B(\mathbf q)
\end{pmatrix},
$$

where \(\mathbf q=(q_1,q_2)\) is expressed in the reciprocal coordinates of

$$
\mathbf a_1=\pi(\hat x+\hat y),\qquad
\mathbf a_2=\pi(\hat x-\hat y).
$$

The named TB model is

$$
\begin{aligned}
\xi_A(\mathbf q)
&=\epsilon_A
-2t_{Ad}\left[\cos(2\pi q_1)+\cos(2\pi q_2)\right]\\
&\quad
-2t_{A2x}\cos\!\left[2\pi(q_1+q_2)\right]
-2t_{A2y}\cos\!\left[2\pi(q_1-q_2)\right],
\end{aligned}
$$

$$
\begin{aligned}
\xi_B(\mathbf q)
&=\epsilon_B
-2t_{Bd}\left[\cos(2\pi q_1)+\cos(2\pi q_2)\right]\\
&\quad
-2t_{B2x}\cos\!\left[2\pi(q_1+q_2)\right]
-2t_{B2y}\cos\!\left[2\pi(q_1-q_2)\right],
\end{aligned}
$$

$$
\gamma(\mathbf q)=
-t_x\left[1+e^{-i2\pi(q_1+q_2)}\right]
-t_y\left[e^{-i2\pi q_1}+e^{-i2\pi q_2}\right].
$$

| Parameter | Meaning |
|---|---|
| `epsilonA`, `epsilonB` | onsite energies of the \(A/B\) sublattices |
| `Delta` | detuning, \(\Delta=\epsilon_B-\epsilon_A\) |
| `tx`, `ty` | nearest-neighbor \(A-B\) hopping along physical \(x/y\) |
| `tAd`, `tBd` | same-sublattice hopping along diagonal supercell directions |
| `tA2x`, `tA2y` | \(A-A\) next-nearest hopping over \(2a\hat x\), \(2a\hat y\) |
| `tB2x`, `tB2y` | \(B-B\) next-nearest hopping over \(2a\hat x\), \(2a\hat y\) |

### 2. Method

Standard entry point:

```matlab
result = calculate_superlattice_tb_parameters(cfg);
```

Algorithm:

1. Solve the continuous Hamiltonian with a plane-wave expansion.
2. Keep the isolated lowest two-band subspace.
3. Optimize a full \(U(2)\) gauge at each \(\mathbf q\) point.
4. Minimize the discrete Marzari-Vanderbilt spread functional.
5. Build the two-band Bloch Hamiltonian in the MLWF gauge.
6. Fourier transform it to real-space Wannier matrix elements and read out the named TB parameters.

Key files:

| File | Role |
|---|---|
| `main_calculate_superlattice_tb.m` | main script |
| `calculate_superlattice_tb_parameters.m` | standard calculation function |
| `run_superlattice_tb_standard_benchmarks.m` | benchmark suite |
| `private/*.m` | internal PWE, MLWF, Fourier extraction, and reconstruction helpers |

### 3. Structure

```text
superlattice_tb_standard/
  README.md
  main_calculate_superlattice_tb.m
  calculate_superlattice_tb_parameters.m
  run_superlattice_tb_standard_benchmarks.m
  private/
    *.m
```

Use `main_calculate_superlattice_tb.m` for direct runs, or call `calculate_superlattice_tb_parameters(cfg)` from another MATLAB script.

### 4. Running

Direct run:

```matlab
cd('D:/huzhongshu/code/AICoding/BasicParameters/superlattice_tb_standard');
run('main_calculate_superlattice_tb.m');
```

The main script exposes parameters at the top:

```matlab
Vx = 6.0;
Vy = 6.0;
Vint = 2.0;

npw = 4;
nk = 15;
maxIter = 2;
siteMaxIter = 12;
stepScale = 0.20;
```

Function call:

```matlab
cfg = struct();
cfg.Vx = 6.0;
cfg.Vy = 6.0;
cfg.Vint = 2.0;
cfg.npw = 4;
cfg.nk = 15;

result = calculate_superlattice_tb_parameters(cfg);
disp(result.tb);
```

Main inputs:

| Field | Meaning |
|---|---|
| `Vx`, `Vy`, `Vint` | potential depths in \(E_r\) |
| `npw` | plane-wave cutoff |
| `nk` | number of momentum grid points per reciprocal direction |
| `maxIter`, `siteMaxIter` | global and local MV-MLWF optimization steps |
| `stepScale` | damping factor for local \(U(2)\) updates |
| `wannierGridPoints` | real-space grid size for Wannier functions |

### 5. Output

`result.tb` is the final TB parameter set:

```text
epsilonA, epsilonB, Delta,
tx, ty,
tAd, tBd,
tA2x, tA2y,
tB2x, tB2y
```

Important diagnostic fields:

| Field | Meaning |
|---|---|
| `result.bandsPwe` | lowest two PWE bands |
| `result.tbBands` | TB bands reconstructed from `result.tb` |
| `result.bandError` | difference between TB and PWE bands |
| `result.diagnostics.maxBandError` | maximum band reconstruction error |
| `result.diagnostics.initialSpread` | spread before MLWF optimization |
| `result.diagnostics.finalSpread` | spread after MLWF optimization |
| `result.strictMlwf.finalCenters` | Wannier centers |
| `result.wannier` | real-space Wannier functions |

The main script prints parameters in both \(E_r\) and Hz. The Hz conversion uses \(^{87}\mathrm{Rb}\) and a 1064 nm laser by default.

### 6. HTML Visualization

This repository includes a static HTML viewer:

```text
visualize_superlattice_tb.html
```

It reads MATLAB-exported JSON data and displays the potential landscape, A/B sites, representative hopping arrows, TB parameters, Wannier densities, and PWE/TB band comparison. Generate JSON data with

```matlab
cfg = struct('Vx',6,'Vy',6,'Vint',2,'npw',4,'nk',15);
export_superlattice_tb_visualization_data(cfg);
```

By default, the JSON file is written to

```text
visualization_data/superlattice_tb_default.json
```

Open the HTML page and drop this JSON file into the viewer. If the page is served through a local server or GitHub Pages, the `Load bundled default JSON` button can load the bundled file directly.

### 7. Validation

Run

```matlab
report = run_superlattice_tb_standard_benchmarks();
```

The benchmark checks:

- 1D PWE against an independent Floquet/Mathieu reference.
- \(V_{\mathrm{int}}=0\): \(\epsilon_A=\epsilon_B\), and \(t_x,t_y\) reduce to 1D results.
- \(V_x=V_y\): symmetry between \(x\) and \(y\) hopping.
- TB reconstruction error for the two lowest PWE bands.
- Consistency between named TB parameters and Fourier/Wannier matrix elements.
- `npw`, `nk` convergence and long-range hopping tails.

For production-quality parameters, scan `npw` and `nk` and use the remaining variation as the numerical uncertainty.
