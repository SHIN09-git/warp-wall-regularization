# The full-cap crossover in a thin shell

若壳厚为 δ，最小可行的**全梯度**上限为 1/δ。上限放松多少，最低横向能量才会与**不加上限的径向最优值**相等？本补充从[已有精确解](../exact-pointwise-caps/proof.md)推出：所需增量趋于 **0.39721650087…**，而非随 δ 一起趋于零。进一步，三阶修正必须带对数，不能用普通三次多项式代替。还给出了**任意固定壳比**下，刚刚放松上限时的能量曲率发散率。

[Derivation](proof.md): one universal contact response gives both
a sharp onset law at fixed radius ratio and an analytic description
of the thin-shell crossover in two small variables. For a different
geometry of the constraint, see [the axial classification](../axial-crossover/proof.md).

This is a statement about a constrained variational model, not about
a physically realizable wall. It uses the earlier minimizer theorem
on this branch. There is no assertion of external review or priority.

## Checks

In this directory on Python 3.12, using SymPy 1.14.0, python-flint
0.9.0 and mpmath 1.3.0 (the three checks may use separate environments):

```sh
sha256sum -c SHA256SUMS
python3 -B algebra.py   | diff -u algebra.txt -
python3 -B constants.py | diff -u constants.txt -
python3 -B profiles.py  | diff -u profiles.txt -
```

* The first verifies exact finite manipulations, the second encloses
  constants using Arb. The two quantities named `J` and `u` in
  the output are $J_3$ and $u_0$; `a_log` is $A_L$.
* The third solves the contact equation numerically without
  the expansion. Its two columns use 20- and 32-point quadrature
  per panel. Both approach the predicted constant
  $E=0.00960538035549\ldots$ in the response after subtracting
  terms through order $e^{5/2}$, dividing by $e^3$ and removing
  the logarithm. This is a consistency test only; tiny last-digit
  differences in that file need not invalidate an enclosure.
