# Mini State-Space Theory（迷你状态空间理论）

**从零开始、零依赖的 C 语言实现**，涵盖大学级状态空间控制理论。每个模块对应 MIT（及其他顶尖大学）的一门或多门课程，将教科书中的公式转化为可运行的 C 代码，实现理论与实践的桥接。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|--------|-------------|
| [mini-canonical-forms](mini-canonical-forms/) | 矩阵运算、系统互联、能控/能观/Jordan 标准型 | MIT 6.241J, Stanford EE363 |
| [mini-controllability](mini-controllability/) | Kalman 秩判据、能控性格拉姆矩阵、PBH 检验、分解、最小能量控制 | MIT 6.241J, MIT 2.151 |
| [mini-minimal-realization](mini-minimal-realization/) | 平衡实现、Ho-Kalman 算法、Kalman 分解、模型降阶 | MIT 6.241J, Stanford EE363 |
| [mini-observability](mini-observability/) | 能观性秩判据、格拉姆矩阵、PBH 检验、可检测性、非线性能观性 | MIT 6.241J, MIT 2.151 |
| [mini-output-feedback](mini-output-feedback/) | LQG 控制器、基于观测器的控制器、静态/动态输出反馈、稳定性分析 | MIT 6.241J, Stanford ENGR205 |
| [mini-similarity-transform](mini-similarity-transform/) | 平衡实现、标准型变换、模态分解、不变量验证 | MIT 6.241J, Stanford AA203 |
| [mini-state-feedback](mini-state-feedback/) | 极点配置、LQR、死拍控制、增益调度、积分控制 | MIT 6.241J, Stanford AA203 |
| [mini-state-space-models](mini-state-space-models/) | 状态空间表示、传递函数转换、稳定性分析、数值求解器 | MIT 6.241J, MIT 16.30 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明
- **实用演示程序** — 控制器、观测器、标准型分解、模型降阶等

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-canonical-forms
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-state-space-theory/
├── mini-canonical-forms/        # 矩阵运算、系统互联、标准型
├── mini-controllability/        # 能控性分析、格拉姆矩阵、PBH 检验、分解
├── mini-minimal-realization/    # 平衡实现、Ho-Kalman 算法、模型降阶
├── mini-observability/          # 能观性矩阵、格拉姆矩阵、PBH、可检测性
├── mini-output-feedback/        # LQG、基于观测器的控制器、输出反馈设计
├── mini-similarity-transform/   # 相似变换、平衡型、模态分解
├── mini-state-feedback/         # 极点配置、LQR、死拍控制、增益调度
└── mini-state-space-models/     # 状态空间模型、转换、稳定性分析
```

## 完成状态

**COMPLETE** ✅ — 全部 8 个子模块通过 `make test`。

| 子模块 | 代码行数 (include+src) | 测试 | 状态 |
|--------|------|-------|--------|
| mini-canonical-forms | 3,942 | 13/13 | ✅ |
| mini-controllability | 5,095 | 20/20 | ✅ |
| mini-minimal-realization | 7,837 | 29/29 | ✅ |
| mini-observability | 5,630 | ALL | ✅ |
| mini-output-feedback | 3,782 | 18/18 | ✅ |
| mini-similarity-transform | 4,122 | 41/41 | ✅ |
| mini-state-feedback | 6,560 | 22/22 | ✅ |
| mini-state-space-models | 4,455 | 62/62 | ✅ |
| **总计** | **41,423** | **227+** | **PASS** |

## 许可证

MIT
