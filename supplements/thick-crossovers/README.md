# 壳很厚时，两种梯度约束还差多少？

给球壳里的过渡函数限速，目标是让最低横向能量正好降到无约束的径向基准。只限制轴向变化，和限制全部方向，所需上限不同。按[已有精确解](../exact-pointwise-caps/proof.md)，把两个临界上限分别取倒数，当外内半径比 $k$ 很大时：

* 两者主项都是 $2\log k$。
* 全梯度一项要再减去 $\log\log k$，仅轴向一项没有这个修正。
* [本文](proof.md) 还算出两边的常数和 $1/\log k$ 项。全梯度推导中必须单独考虑靠近中央截面的一小段，否则这一阶会多出一个对数。

这里固定内半径为 1、外半径为 $k$。这是受约束能量模型中的渐近结论，不是物理可行性判断。与固定壳比下放宽上限的[另一极限](../cap-splitting/proof.md)不同。

## Reproduction

Run in this folder with Python 3.12; the three tests can use separate
environments (tested with SymPy 1.14.0, python-flint 0.9.0, mpmath 1.3.0).

~~~sh
sha256sum -c SHA256SUMS
python3 -B algebra.py   | diff -u algebra.txt -
python3 -B constants.py | diff -u constants.txt -
python3 -B profiles.py  | diff -u profiles.txt -
~~~

The first checks symbolic identities and the second encloses coefficients
with Arb. The last is an optional numerical test on the original contact
profiles at the predicted reciprocal caps. Its first column is **log k**,
not k. The next two columns show the scaled residuals defined in §5;
small last-digit variation in this test need not affect the interval
enclosures. No upper bound on the finite-shell error is claimed, nor
external review, priority, or a machine-checked proof of the analysis.
