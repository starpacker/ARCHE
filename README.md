<p align="center">
  <img src="assets/arche.svg" alt="ARCHÉ — The Inverse Theory of Emergence" width="900">
</p>

# ARCHÉ

The Inverse Theory of Emergence.

Uncovering microscopic necessities beneath macroscopic universality.

## 本地接续 · 2026-12-16

给定宏观规律和误差，在所有相容微观实现中，哪些组织必不可少？目标是给出全类下界、同阶构造、可证伪的独立预测，并拓展到弹性和电导。每个体系单独论证。

从 [ROADMAP.md 第六、八节](ROADMAP.md) 和 [当前三位协议](docs/D6.md) 开始。前期方案按推导顺序保留，进度以本节和路线图末节为准。

- Gate A–C 已通过项目内部数学验收。限定的高温二体 Ising 类中，双温磁化积分约束直接隐藏点的最小密度，其量级为 J/(β²L³)。[定理](docs/C.md) 的充分条件极严，包括 βJ < 10⁻²⁷。尚无一般温区或跨体系普适性结论。
- Phase 03 · Gate D 仍为 INCONCLUSIVE。确认集未开。三位法检验隐藏态必要性，不能单独验证三次反比律。原宏观仪器与多体要求保留。

## 唯一当前目标

判定三位零场双温协议能否在真实装置上给出可信的隐藏态下界。先查候选硬件实际实现与寄存器，再用独立标定约束八态转移、定点截断、烧入、相关、温比、漂移和读出误差。检查固定能量、均匀计数与翻转对称。区分真实物理系统和数字采样器，写明每种证据能支持的主张。

温比在 [1.99, 2.01] 内，每温每样品 32768 条独立记录，每个概率的总系统偏差上限 0.004。按路线图复核竞争类、正负对照、99% 同时覆盖、至少 90% 功效与预注册。无设备时完成离线转移矩阵误差传播、标定数据接口、反例与拒判测试，列明还缺哪些原始回执。不得以仿真验收或开启确认集。

## 复算

以下环境用 Python 3.12.16 测过。在仓库根目录创建并激活独立环境后运行

```sh
python -m pip install -r requirements.txt
python scripts/verify.py
python scripts/simulate.py
python reproduce.py
```

前两项分别做三位盲表回放和两种尺寸的开发模拟。最后一项重跑全部九个入口。真实盲表另用 `python scripts/audit.py PATH.csv`，字段见 [D6](docs/D6.md)。分析器只做格式检查和条件统计，不验证独立性或校准。模拟数据不入库。运行成功仅说明程序能执行。

本次三位回放的有符号下界为 +0.32680055、−0.30593971。240 位阳性 k=1.99 的解析保守密度下界为 0.00073974。固定种子复算与旧笔记的中位数差异见 D6。

## 研究记录

- [ARCHÉ 研究路线图](ROADMAP.md)
- [早期推导与五点复算](docs/draft.md)
- [Phase 00 · 小系统验收](docs/A.md)
- [Phase 01 · 直接隐藏自由度下界](docs/B.md)
- [Phase 02 · 连通构造](docs/C.md)
- [Phase 03.1 · 四点有限温度证书](docs/D1.md)
- [Phase 03.2 · 有限场密度界](docs/D2.md)
- [Phase 03.3 · 整体磁化与样本预算](docs/D3.md)
- [Phase 03.4 · 三路参照与双温容差](docs/D4.md)
- [Phase 03.5 · 通道交换与计数恢复](docs/D5.md)
- [Phase 03.6 · 双温权重界与三位实验](docs/D6.md)
- [交叉复读笔记：同一、限制与代价](literature/ref0.md)
- [普适性与临界现象](literature/ref1.md)
- [概率、动力系统与数学涌现](literature/ref2.md)
- [量子场论与微观实现的限制](literature/ref3.md)
- [对称性富集临界点与实验](literature/ref4.md)
- [逆问题、粗粒化与不可辨识](literature/ref5.md)
- [普适模拟、可实现性与不可计算性](literature/ref6.md)
- [资源下界与无普适下界的反例](literature/ref7.md)
- [AI 标度律、涌现能力与计算机制](literature/ref8.md)
- [复杂系统、动力学与信息尺度](literature/ref9.md)
