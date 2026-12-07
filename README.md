# tunnelSigma

**便携式电磁感应仪（EMI）的全域三维快速线性正演——柱坐标系 · Born 近似 · 1D/2D FFT 加速。**

一套线性近似框架，同时覆盖三种受限工作空间与两类物性异常：

| 环境 | 约束 | 物性异常 |
|---|---|---|
| 浅地表 | 开放工作空间 | **电导率**（→ OP 响应主导） |
| 巷道 | 一维约束 | **磁化率**（→ IP 响应主导） |
| 钻孔 / 井下 | 二维约束 | 任意**各向异性**介质 |

核心是把二次响应按积分方程观点分解为 **感应（induction）/ 磁化（magnetization）/ 耦合（coupling）**
三部分，在 Born 近似下忽略只含二次场源的耦合项，再在空间–波数域用 FFT 把三维卷积压成秒级计算。

本仓库是该方法的 C++/Cython 实现，支撑以下两篇论文。

> **状态说明（请先读）：** 这是 2023–2024 年的研究代码，**未做工程化整理**——无统一入口、
> 无自动化测试、构建路径与本机环境绑定（见「编译」）。代码随论文完成而冻结，后续的大规模
> 反演工作已迁移到 [octreeEM](https://github.com/jinTai-GitHub/octreeEM)。

## 论文

**1)** Li, J., J. Liu, W. Liu, J. Ou, and R. Liu, 2026, 3D linear approximation modeling of borehole EM
response for underground whole-space prospecting: ***Geophysics***, 91(2), D89–D100.
doi:[10.1190/GEO-2024-0563](https://doi.org/10.1190/GEO-2024-0563)

**2)** 同一套线性近似框架下、**巷道环境**的实现与论文（*Tunnelling and Underground Space Technology*
2024, 147:105708）见姊妹仓库
[**tunnel-linear-inv**](https://github.com/jinTai-GitHub/tunnel-linear-inv)；
**浅地表**环境见 [surface-emi-linear](https://github.com/jinTai-GitHub/surface-emi-linear)；
**重力场**推广见 [tunnel-gravity](https://github.com/jinTai-GitHub/tunnel-gravity)。

### 这个方法能做到什么


- 对一维模型，线性近似精度较高，**相对误差 < 2%**；
- 与三维混合有限元–积分方程（FE-IE）方法对比：同一钻孔算例中，本方法采用**预存储灵敏度矩阵**，
  在**个人笔记本上耗时 1.4 秒**；FE-IE 采用 64 核 × 60 节点并行，**总用时超过 7000 秒**；
- 对三维模型能正确反映异常体位置，**可为三维反演提供初始模型**；
- 弱磁性环境下，系统 OP 响应中 **>95%** 由电导率异常的感应效应主导，磁化效应可忽略（Geophysics 2026）。

## 它做什么

- **正演**：`forwardPt_CylinGrid(...)` 在给定源方向、接收方向、频率、磁矩与柱网格模型
  `mod3d_RhoPhiZ` 下，计算接收点三分量复响应；
- **背景场**：层状背景响应由 Python 侧调用 [`empymod`](https://empymod.github.io/) 计算，
  再与柱网格异常体响应组合；
- **二次场分解**：`sources/evaluateLayerResponse.py` 把总异常拆成感应（`IP_I`）/ 磁化（`IP_M`）/
  耦合（`IP_C`）三项，与论文的分类一致；
- **全空间 Green 函数**：`greenFuncField(...)` 给出均匀全空间点源到接收点的磁 / 电 Green 函数；
- **反演**：`include/` 中标注 `/*inversion*/` 的部分使用 `MUMPS` 稀疏直接求解器。

线圈类型区分 `HCP`（水平共面）、`PERPX`（垂直），以及 `WALL_HCP` / `WALL_PERPX`（巷道 / 井壁贴附布置）。

## 技术栈

| 层 | 内容 |
|---|---|
| 数值核心 | **C++**（Eigen 稠密/稀疏、FFTW3 二维 FFT、MUMPS 稀疏直接求解） |
| Python 绑定 | **Cython**（`cyLinear.pyx` / `cyLinear.pxd`，经 `eigency` 传递 Eigen 类型） |
| 上层脚本 | Python 3.9（`empymod` 求层状背景、`numpy`、`matplotlib`） |
| 开发环境 | **WSL / Linux**（`gcc`，`-O3`，`-DEIGEN_NO_DEBUG`） |

## 目录

```text
include/              C++ 核心 + Cython 绑定
  CylinLinear_cpp.cpp/h    EMICylin 类：柱网格正演主实现
  greenFuncField.h         全空间 Green 函数
  gaussIntegral_cpp.h      高斯积分
  fftGen_cpp.h             二维 FFT（FFTW3）
  matrixTrans_cpp.h        矩阵变换
  getTriElems.h            三角单元（反演侧）
  multiPara.h              多参数（IP 相关）
  eigenVectorDefine_cpp.h  Eigen 类型定义
  cyLinear.pyx/.pxd        Cython 接口
  setup.py                 构建脚本（含本机绝对路径，需改）
sources/              Python 侧辅助
  evaluateLayerResponse.py 层状背景响应（empymod）+ 感应/磁化/耦合异常分离
  evaluateOP.py            观测/正演辅助
experiment_01..03/    论文算例脚本；各目录 figures/ 下的 PNG 即论文图件原图
test/                 冒烟测试脚本
```

## 编译

> ⚠️ **开箱不可编译。** `include/setup.py` 里是本机的绝对路径，必须按你的环境修改：

```python
include_dirs   = [numpy.get_include(), "/usr/include/eigen3/", ".", ...]
library_dirs   = ["/opt/fftw/lib", "/opt/Libs_jintai/libSolverMUMPS"]
libraries      = ["fftw3", "m", "solverMUMPS"]
```

准备好 `eigen3`、`fftw3`、`solverMUMPS`（MUMPS 封装）与 `eigency` 之后：

```bash
cd include
python setup.py build_ext --inplace
```

## 先看哪几个文件

按这个顺序读，约 15 分钟能看清全貌：

1. `include/CylinLinear_cpp.h` — `EMICylin` 类的接口与柱网格结构体，看它定义了哪些量；
2. `include/cyLinear.pyx` — Python 能调用的两个入口：`greenFuncField` 与 `forwardPt_CylinGrid`；
3. `sources/evaluateLayerResponse.py` — 背景场怎么算、二次场怎么分解（`IP_T/IP_I/IP_M/IP_C`）；
4. `include/fftGen_cpp.h` — 2D FFT 加速的核心；
5. `experiment_02/FFT_fwd_IP.py` — 一条完整的正演调用链。

## 已知问题

- 早期代码，**未做工程化整理**：无统一入口、无配置文件、无回归测试；
- `include/setup.py` 与本机环境绑定（见上）；
- `test/` 下是手写冒烟脚本，不是自动化测试；
- 编译产物（`.so`、`__pycache__`）已从仓库移除，需自行构建。

## 引用

```bibtex
@article{li3DImagingWholeSpace2024,
  title   = {3-D imaging of whole-space environments with electromagnetic induction
             sensors based on linear approximation},
  journal = {Tunnelling and Underground Space Technology},
  volume  = {147},
  pages   = {105708},
  year    = {2024},
  author  = {Li, J. and Liu, J. and Liu, W. and Guo, R. and Du, K. and Liu, R.}
}

@article{li3DLinearApproximation2026,
  title   = {{3D} linear approximation modeling of borehole {EM} response for
             underground whole-space prospecting},
  volume  = {91},
  issn    = {0016-8033},
  doi     = {10.1190/GEO-2024-0563},
  number  = {2},
  journal = {Geophysics},
  author  = {Li, Jintai and Liu, Jianxin and Liu, Wenxiang and Ou, Jian and Liu, Rong},
  year    = {2026},
  pages   = {D89--D100}
}
```

## License

MIT，见 [LICENSE](LICENSE)。
