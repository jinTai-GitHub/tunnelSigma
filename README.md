# tunnelSigma

**巷道 / 全空间环境下的电磁感应（EMI）快速正演与反演——柱坐标系 + 线性近似 + Green 函数实现。**

> **早期研究代码，已停止维护。** 这是本项目 2023 年的实现，随后的工作已迁移到
> [octreeEM](https://github.com/jinTai-GitHub/octreeEM)。保留此仓库仅作为原始实现的记录。
> 代码未重构、无完整测试、依赖路径与本机环境绑定（见「编译」一节）。

## 它做什么

在柱坐标系（`rho`–`phi`–`z`）网格上，把三维介质离散为柱形单元，用**线性近似**
（Born 型一阶近似）计算电磁感应响应，并在此基础上做反演。

- **正演**：`forwardPt_CylinGrid(...)` 在给定源方向、接收方向、频率、磁矩、柱网格模型
  `mod3d_RhoPhiZ` 下，计算接收点的三分量复响应；
- **背景场**：层状背景响应由 Python 侧调用 [`empymod`](https://empymod.github.io/) 计算，
  再与柱网格异常体响应组合，得到总响应与各类相对异常（全异常 / 电异常 / 磁异常 / 耦合项）；
- **全空间 Green 函数**：`greenFuncField(...)` 给出均匀全空间下点源到接收点的磁 / 电 Green 函数；
- **反演**：包含部分注释为 `/*inversion*/`，使用 `MUMPS` 稀疏直接求解器。

线圈类型上区分 `HCP`（水平共面）、`PERPX`（垂直）、以及 `WALL_HCP` / `WALL_PERPX`
（巷道 / 井壁贴附布置）。

## 技术栈

| 层 | 内容 |
|---|---|
| 数值核心 | **C++**（Eigen 稠密/稀疏、FFTW3、MUMPS 稀疏直接求解） |
| Python 绑定 | **Cython**（`cyLinear.pyx` / `cyLinear.pxd`，经 `eigency` 传递 Eigen 类型） |
| 上层脚本 | Python 3.9（`empymod` 求层状背景、`numpy`、`matplotlib`） |
| 开发环境 | **WSL / Linux**（`gcc`，`-O3`，`-DEIGEN_NO_DEBUG`） |

## 目录

```text
include/              C++ 核心 + Cython 绑定
  CylinLinear_cpp.cpp/h    EMICylin 类：柱网格正演主实现
  greenFuncField.h         全空间 Green 函数
  gaussIntegral_cpp.h      高斯积分
  fftGen_cpp.h             FFT（FFTW3）
  matrixTrans_cpp.h        矩阵变换
  getTriElems.h            三角单元（反演侧）
  multiPara.h              多参数（IP 相关）
  eigenVectorDefine_cpp.h  Eigen 类型定义
  cyLinear.pyx/.pxd        Cython 接口
  setup.py                 构建脚本（含本机绝对路径，需改）
sources/              Python 侧辅助
  evaluateLayerResponse.py 层状背景响应（empymod）+ 各类异常分离
  evaluateOP.py            观测/正演辅助
experiment_01..03/    算例脚本与结果图
test/                 冒烟测试脚本
```

## 编译

> ⚠️ **开箱不可编译。** `include/setup.py` 里的依赖路径是作者本机的绝对路径，
> 必须按你自己的环境修改后才能构建：

```python
include_dirs   = [numpy.get_include(), "/usr/include/eigen3/", ".", ...]
library_dirs   = ["/opt/fftw/lib", "/opt/Libs_jintai/libSolverMUMPS"]
libraries      = ["fftw3", "m", "solverMUMPS"]
```

准备好 `eigen3`、`fftw3`、`solverMUMPS`（MUMPS 的封装）与 `eigency` 之后：

```bash
cd include
python setup.py build_ext --inplace
```

## 先看哪几个文件

按这个顺序读，大约 15 分钟能看清全貌：

1. `include/CylinLinear_cpp.h` — `EMICylin` 类的接口与柱网格结构体定义，看它定义了哪些量；
2. `include/cyLinear.pyx` — Python 能调用的两个入口：`greenFuncField` 与 `forwardPt_CylinGrid`；
3. `sources/evaluateLayerResponse.py` — 背景场怎么算、异常怎么分解（`IP_T/IP_I/IP_M/IP_C`）；
4. `experiment_02/FFT_fwd_IP.py` — 一个完整的正演调用链。

## 状态与已知问题

- 早期代码，**未做工程化整理**：无统一入口、无配置文件、无回归测试；
- `include/setup.py` 与本机环境绑定（见上）；
- `test/` 下是手写的冒烟脚本，不是自动化测试；
- `experiment_*/figures/` 里的大图是当时的出图结果，仅作记录，未压缩；
- 编译产物（`.so`、`__pycache__`）已从仓库移除，需自行构建。

## License

MIT，见 [LICENSE](LICENSE)。
