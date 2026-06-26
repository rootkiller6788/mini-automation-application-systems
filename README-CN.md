# Mini Automation Application Systems（迷你自动化应用系统）

**从零开始、零依赖的 C 语言实现**，涵盖自动化与控制理论在真实工程系统中的应用。每个模块对应 MIT（及其他顶尖大学）的一门或多门课程，将物理系统动力学、控制算法与估计技术转化为可运行的 C 代码，实现理论与实践的桥接。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|--------|-------------|
| [mini-aerospace-gnc](mini-aerospace-gnc/) | 航天器姿态运动学/动力学、姿态与轨道控制、执行机构分配、参考坐标系 | MIT 16.30, MIT 16.842, Stanford AA271A |
| [mini-automotive-control](mini-automotive-control/) | 汽车控制系统、制动/转向控制（ABS、ESC、EPS、AFS）、巡航控制 | MIT 6.302, Stanford ME227 |
| [mini-autonomous-vehicle](mini-autonomous-vehicle/) | 碰撞检测、障碍物规避、路径规划、路径跟踪 | MIT 6.4200, Stanford CS330 |
| [mini-building-energy-control](mini-building-energy-control/) | 建筑热动力学模型（RC 网络、区域模型）、热管理 MPC、能源优化 | MIT 4.463, Stanford CEE241 |
| [mini-motion-control-servo](mini-motion-control-servo/) | 伺服 PID/级联/前馈/LQR、DC/BLDC/PMSM 电机模型、状态/扰动观测器、运动轨迹规划 | MIT 6.302, Stanford ENGR207B |
| [mini-power-grid-control](mini-power-grid-control/) | AGC/负荷频率控制、经济调度、电力系统建模（Ybus）、智能电网/DER、稳定性分析、状态估计 | MIT 6.061, Stanford EE261 |
| [mini-process-control-reactor](mini-process-control-reactor/) | 过程控制数值工具、反应器控制策略（PID、MPC、级联）、反应器动态模型 | MIT 10.450, Stanford CEE261C |
| [mini-robotics-manipulation](mini-robotics-manipulation/) | DH 运动学（正/逆/微分）、Newton-Euler/Lagrange 动力学、计算力矩/阻抗/自适应控制、轨迹规划 | MIT 6.302, Stanford ENGR207B |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明与物理系统推导
- **实用控制系统** — GNC 飞控、汽车 ECU、机器人关节伺服、电力调度器等

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-aerospace-gnc
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-automation-application-systems/
├── mini-aerospace-gnc/            # 航天器制导、导航与控制
├── mini-automotive-control/       # 汽车控制系统
├── mini-autonomous-vehicle/       # 自动驾驶规划与控制
├── mini-building-energy-control/  # 建筑能源管理与 MPC
├── mini-motion-control-servo/     # 运动控制与伺服系统
├── mini-power-grid-control/       # 电网控制与稳定性
├── mini-process-control-reactor/  # 过程控制与反应器系统
└── mini-robotics-manipulation/    # 机器人操作与控制
```

## 许可证

MIT
