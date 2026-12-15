# 两种梯度上限的代价，相差几个量级？

在[精确解](../exact-pointwise-caps/proof.md)中，横向能量的最小值满足 $C_0<P_x<P_\nabla$：只限制纵向斜率比限制所有方向便宜。现在可以定量回答差多少。固定外内半径比 $k>1$，上限 $M\to\infty$ 时，

$$
P_x-C_0\sim P_\nabla-C_0\sim \frac{1}{12M\log M},
\qquad P_\nabla-P_x\sim\frac{1}{48M^2\log^2 M}.
$$

即把纵向限制换成全梯度限制，额外代价只占原先上限代价的约 $1/(4M\log M)$。例如 $k=2,M=100$ 的数值复算约为 $9.393\times10^{-5}$ 和 $3.621\times10^{-8}$，分别是纵向上限代价和换成全梯度上限的额外代价。

[解析推导](proof.md)保留到 $M^{-3}$ 这一层的完整系数，误差为 $O_k(M^{-4}/\log^2 M)$。关键是切点处一个导数恰为平方，移动切点到二阶都没有额外项。不是拟合，不是联合薄壳极限，也不涉及实际物质模型是否可实现。

## Reproduce the checks

Tested with Python 3.12, SymPy 1.14.0 and mpmath 1.3.0. From this folder:

```sh
sha256sum -c SHA256SUMS
python3 -B coefficients.py
python3 -B numerical.py | diff -u numerical.txt -
```

The first script checks the coefficient identities exactly using the moment rules in the proof. The second independently integrates the unexpanded exact caps by 76- and 104-point Gauss–Legendre rules at 78 decimal digits. It reports:

* the axial excess and the difference of the two minima;
* the ratio of the difference minus $h^2Q$ to the predicted next term $h^3S$;
* the two residuals after the third scale, multiplied by $M^4\Lambda^2$.

The quadrature is a **numerical cross-check**, not interval certification. The asymptotic error estimate follows from the proof, not the finite table. See the [previous certificate](../exact-pointwise-caps/) for separate, rigorous finite comparisons.
