# 只限制纵向斜率时，什么时候会失去横向能量优势？

内半径取 1，外半径取 $k$，比较对象是**不加上限时最好的球对称方案**。纵向导数上限 $M$ 再紧也不能小于 $1/(k-1)$，否则根本没有可行方案。

[前一篇](../exact-pointwise-caps/proof.md)给出精确解，并在 $k=1.1$ 和 $k=2$ 看到了两种不同情况。这里把所有半径比都分清了：只存在一个分界

$$
1.308135 < k_* < 1.308136 .
$$

- 比它小：即使把纵向上限卡到最紧，最小横向能量仍严格低于球对称基准。
- 恰在分界：最紧时打平，放松一点就严格更低。
- 比它大：最紧时反而更高，随上限放宽会且只会穿过基准一次。

从分界右侧刚刚越过时，需要额外放宽的上限与 $k-k_*$ 一阶成正比，比例常数严格在 0.80 和 0.82 之间。

[证明](proof.md)不是把一批采样点连起来。薄壳用显式试函数，厚壳用解析下界，中间利用缩放后能量的凸性把整个连续区间覆盖。积分误差用切片导数的总变差控制。结果只讨论数学模型中的能量比较。

## Reproduction

Tested with Python 3.12, python-flint 0.9.0 and SymPy 1.14.0.
Keep the adjacent exact-pointwise-caps directory in place; the finite
verifier imports its bracket **proposal**, not its evaluations or results.

~~~sh
sha256sum -c SHA256SUMS
python3 -B competitor.py
python3 -B curve.py | diff -u certificate.txt -
~~~

The symbolic expansion and the interval certificate are separate checks.
The analysis is not a formal proof checked by a theorem-prover kernel.
