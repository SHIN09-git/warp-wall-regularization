# 固定球舱曲速壁的极点奇性与梯度代价

**Polar singularity and gradient regularization of a fixed-sphere Alcubierre wall**

固定球舱、外球半径与速度后，放开壁形的球对称性可以降低平坦切片上的欧拉负能量积分。外半径是内半径两倍时，原研究得到的降幅为 **13.659993%**。这份独立笔记研究逼近该下界需要多大的纵向梯度，以及限制梯度后能保留多少降幅。[原 PR #3406](https://github.com/Okidoki9903/unsolved-science/pull/3406)

[完整笔记（PDF，11 页，中文）](warp_wall_note.pdf) · [在线阅读推导](warp_wall_note.md) · [复现脚本](warp_wall_regularization.py) · [逐项数值](warp_wall_results.json)

### 主要结果

| 条件 | 结论 |
|---|---|
| 原对数极限壁形 | 令 $x$ 为轴向坐标，$s$ 为横向半径，$\delta=(R-\lvert x\rvert)/R$。在内球极平面内侧的固定离轴半径 $0<s<\sqrt{S^2-R^2}$，轴向导数的绝对值具有 $1/(R\delta\log^2(1/\delta))$ 量级。其三维平方积分发散。原横向下界仍由光滑壁形逼近。 |
| 给纵向平方梯度加权 $\eta$ | 固定 $S/R>1$，弱惩罚下的无量纲最优加权代价超额为 $C_\eta-C_0\asymp\sqrt{\eta}/\log^2(1/\eta)$。解析证明给出双侧同阶估计，常数尚未确定。 |
| 为纵向或整个梯度设逐点上限 | 令 $M$ 为允许的梯度上限乘以内半径 $R$。两种约束均给出 $P(M)-C_0\sim1/(12M\log M)$。取 $S=2R$、$M=100$ 时，显式试探壁能保留原降幅的 **98.7% 以上**。 |

数值上，$S=2R$、$\eta=0.01$ 时，最优壁形按**原欧拉积分**计算保留约 96% 的降幅。取 $\eta=0.1$ 时，保留约 78%。这些数值来自浮点变分估计。负能量积分针对指定度规和切片。潮汐、物质应力与推进功率需要另行计算。

### Abstract

For fixed concentric boundaries in the scalar-shift Alcubierre ansatz, the logarithmic profile minimizing transverse energy has a longitudinal derivative outside $L^2$. We prove matching upper and lower orders for the weak quadratic penalty and an exact leading coefficient for a pointwise gradient cap. The note includes reproducible calculations and distinguishes the penalized objective from the Eulerian negative-energy integral on the prescribed slice.

原提交人及本笔记发布账号为 **SHIN09-git**。本次解析推导、程序与数值复核由 **OpenAI Codex** 完成。笔记日期为 2026 年 12 月 6 日。

## 复现计算

本次使用 Python 3.12.16。下列命令在本研究目录运行。在已有依赖的环境中，复算无需联网。

```bash
python -m pip install -r requirements.txt
python warp_wall_regularization.py --output rerun.json
python plot_warp_wall.py --results rerun.json
```

主脚本仅使用 NumPy、SciPy 和 mpmath。Matplotlib 用于绘图。`requirements.txt` 记录本次使用的版本。数值因线性代数库和处理器不同，末几位可能变化。

快速复算一个权重与两档小网格，可执行

```bash
python warp_wall_regularization.py --etas 0.01 --grids 32 64 --neighbors --output quick.json
```

`--aspect` 设定 $S/R$。`--etas` 指定主惩罚系数。`--neighbors` 后接辅助系数列表，只在最细网格求解，以收紧凹函数的割线界。写成一个空的 `--neighbors` 可省去辅助计算。默认四档网格为每个方向 32、64、128、256 个单元。

## 结果文件

| 文件或 JSON 区段 | 内容 |
|---|---|
| [original_verify_rerun.json](original_verify_rerun.json) | 本次运行原 PR 在提交 `65d62312ebd7db6736fba2ce3993691ab22967d6` 的 `verify.py` 所得原始输出。 |
| [warp_wall_results.json](warp_wall_results.json) 中的 `polar` | 点态导数、单片平方积分与双极截断积分分别除以各自首项。 |
| `hard_cap` | 逐点约束的解析下界、试探壁上界、全梯度可行性检查及初等上界。缩放因子为 $12M\log M$。 |
| `fem` | 每个参数、每档网格的势函数和通量结果、求积因子、方程残差及原始双线性节点值极值。 |
| `summary` | 多档变分估计的交集、最优壁形的纵向与横向能量区间、相对原径向值的降幅及原降幅保留率。 |

[原 PR 和提交讨论](https://github.com/Okidoki9903/unsolved-science/pull/3406) · [原程序的固定版本](https://github.com/SHIN09-git/unsolved-science/blob/65d62312ebd7db6736fba2ce3993691ab22967d6/submissions/solutions/PHYS-0005/artifacts/shin09-git-transverse-capacity/verify.py)

## 授权 / License

本版采用 [SHIN09 Research License 1.0](LICENSE)。符合条件的独立用户可以借助 Claude 开展研究，也可以自行评测 Claude 并发表结果。Anthropic 及代其行事者不得使用许可覆盖的材料训练或评测 AI 模型或系统。[基础条款](MITNC-1.1.txt)和[适用范围](LICENSING.md)列出具体条件和例外。

This release uses the [SHIN09 Research License 1.0](LICENSE). Eligible independent users can use Claude for research and publish their own evaluations of Claude. Anthropic and those acting for it may not use covered material to train or evaluate AI models or systems. See the [Base Terms](MITNC-1.1.txt) and [scope and exceptions](LICENSING.md).
