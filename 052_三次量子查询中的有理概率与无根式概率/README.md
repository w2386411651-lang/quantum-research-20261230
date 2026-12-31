# 三次量子查询中的有理概率与无根式概率

2026 年 12 月 30 日 UTC。RuoyuLiu，仅为本地研究稿，未对外发布。署名与贡献待确认，未经独立同行评审或硬件验证。

[八页英文稿](twentyseven.pdf)独立于本系列其他卷。三块各九个地址，恰有一个标记。最多进行三次标准位查询。允许拒答且给定拒答率，最优联合误判率按所有试验计算。第一至四页给出策略和匹配下界。第五页证明一个明确的无根式族，包含拒答率 1% 的例子。第六、七页给出稠密性和按分母计数的结果。第八页为复查路径和文献。

在任一固定的正误判开区间内，按最简分数的分母不超过 B 计，可取得有理数最优误判率的有理拒答率数量为 Θ(B 的四分之一次方)。同时，除去至多 O(B 的二分之三次方乘 log B) 个例外，其余均对应八次、伽罗瓦群 S8 的最优误判率。此结论依赖文中引用的定量希尔伯特不可约定理。没有根据有限数表推断密度。

## Reproduction

Extract the archive. Run the following command with Python 3.11 or newer and assertions enabled. No external packages are required.

~~~text
python -B verify_twentyseven.py
~~~

The program checks the interval signs, polynomial identities, numerical brackets, factorizations, and the rational and degree-eight examples. It does not machine-check the full proofs. SHA256SUMS.txt lists file digests. The source has an optional branch for local Times fonts, which are excluded. The default LaTeX fonts can change pagination.
