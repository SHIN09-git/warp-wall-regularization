# 固定球壳：逐点梯度限幅的精确解

原笔记第 6–7 节给出大上限的共同首项。这里改问：给定任意**有限**且可行的上限，横向能量至少要花多少？

- 答案是每个横截面求至多一个切点，再积一个一维函数。不是把近轴奇性直接剪平。内侧跟着斜率上限走，外侧以对数曲线相切。证明的关键是，独立优化各截面后，拼回三维仍满足原来的梯度上限。
- 两者的首项虽相同，但任何有限上限下，限制**整个梯度**都比只限**轴向分量**更贵。把外半径固定为内半径两倍，若想优于不设限的最优球对称壁形，轴向限幅的临界值在 (1.178, 1.179)，全梯度限幅在 (1.339, 1.340)；上限越大越宽松。
- 同一半径比下，上限取 100，二者均能保留原本相对球对称最优值的 **99.58% 以上降幅**。这不是说总量减少了 99.58%。这是指定数学目标上的比较，不给出材料、潮汐或建造可行性。

[推导与证书说明](proof.md) · [原问题](../../warp_wall_note.md)

Reproduce in an isolated Python environment with `python-flint==0.9.0`
(tested on Python 3.12, FLINT 3.6.0):

```sh
sha256sum -c SHA256SUMS
python -B certify.py | diff -u certificate.txt -
```

The script uses no external data. Arb checks all signs and final inequalities;
floating-point bisection only proposes tangency brackets. This is a
mathematical proof draft plus interval calculations, not a Lean proof
or independent physical validation.
