# tunnelSigma

**巷道 / 钻孔全空间电磁感应（EMI）三维快速正演的柱坐标系线性近似实现——已发表于 *Geophysics* (2026)。**

本仓库是论文 *3D linear approximation modeling of borehole EM response for underground whole-space
prospecting* 的方法实现：在柱坐标系（`rho`–`phi`–`z`）上离散模型，用 **2D FFT** 加速空间–波数域卷积，
把三维正演压到秒级，并把二次场分解为 **感应（induction）/ 磁化（magnetization）/ 耦合（coupling）** 三类。

> **状态说明（请先读）：** 这是 2023 年的研究代码，**未做工程化整理**——无统一入口、无自动化测试、
> 构建路径与本机环境绑定（见「编译」）。代码随论文完成而冻结，后续工作已迁移到
> [octreeEM](https://github.com/jinTai-GitHub/octreeEM)。**这里保留的是论文方法本身，不是可直接复用的工具链。**

## 论文

Li, J., J. Liu, W. Liu, J. Ou, and R. Liu, 2026, 3D linear approximation modeling of borehole EM
response for underground whole-space prospecting: **Geophysics**, 91(2), D89–D100.
doi:[10.1190/GEO-2024-0563](https://doi.org/10.1190/GEO-2024-0563)

论文的主要结论（用于判断这份代码在做什么）：

- 把线性近似理论从近地表环–环 FD-EMI 系统扩展到**地下钻孔**环境；
- 在**弱磁性环境**下，系统 out-of-phase（OP）响应中**超过 95%** 由电导率异常的**感应效应**主导，
  磁化效应可忽略；
- 三维线性方法对 OP 响应中感应效应的近似，**相对误差小于 2%**；
- 2D FFT 使三维正演达到**秒级**，可用于钻孔电磁资料的即时三维成像。

## 它做什么

- **正演**：`forwardPt_CylinGrid(...)` 在给定源方向、接收方向、频率、磁矩与柱网格模型
  `mod3d_RhoPhiZ` 下，计算接收点三分量复响应；
- **背景场**：层状背景响应由 Python 侧调用 [`empymod`](https://empymod.github.io/) 计算，
  再与柱网格异常体响应组合；
- **二次场分解**：`sources/evaluateLayerResponse.py` 把总异常拆成
  感应（`IP_I`）/ 磁化（`IP_M`）/ 耦合（`IP_C`）三项，与论文的分类一致；
- **全空间 Green 函数**：`greenFuncField(...)` 给出均匀全空间点源到接收点的磁 / 电 Green 函数；
- **反演**：`include/` 中标注 `/*inversion*/` 的部分使用 `MUMPS` 稀疏直接求解器。

线圈类型区分 `HCP`（水平共面）、`PERPX`（垂直），以及 `WALL_HCP` / `WALL_PERPX`
（巷道 / 井壁贴附布置）——后者是钻孔场景的核心。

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
experiment_01..03/    论文算例脚本与结果图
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
- `experiment_*/figures/` 里的大图是当时的出图结果，仅作记录，未压缩；
- 编译产物（`.so`、`__pycache__`）已从仓库移除，需自行构建；
- 论文中的最终图件与统计由当时的算例脚本产出，**不保证与当前脚本逐位一致**。

## 引用

```bibtex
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
