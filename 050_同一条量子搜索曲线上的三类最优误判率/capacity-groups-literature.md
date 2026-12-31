# 文献、问题范围和待验证的部分

2026 年 12 月 30 日 UTC。RuoyuLiu，对应[等长小块计划](plan-unequal-groups.md)。本地研究记录，待独立复核。

## 1. 什么是已经知道的

**部分搜索。** Grover 与 Radhakrishnan 的[问题定义](https://arxiv.org/pdf/quant-ph/0407122#page=5)考虑已知标记存在时找出所在等块。公开问题 [PA11](https://openquantumproblems.com/np/PA11) 讨论普通部分搜索在指定小错误率下的渐近节省量。Moenius [第 28 页第 5 问](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=28)另提出不等长分块。此处研究带全空输入的精确报块。若把全空解释为外部大块有标记，限定查询只发生在其余地址。这个限定会影响下界。本卷没有解决一般不等长块问题，亦不把普通部分搜索的查询数当作本卷模型的最优值。

**判空。** He、Sun、Yang、Yuan [第 3 页定理 1](https://arxiv.org/pdf/1801.05717#page=3)给出精确区分两种汉明重量的算法。Moenius [对称承诺论文第 34 页命题 B.2](https://zenodo.org/records/25482016/files/Moenius_symmetric_promise.pdf#page=34)给出区分重量零与指定正重量的查询数。只判空的 \(T\) 和先找候选再核验一次的 \(T+1\) 是起点。前卷[文献记录](capacity-unequal-literature.md)给出参数代入和小端点处理。判空只要求有标记的终态与空态正交。不同块的终态彼此正交是一项额外约束。

**有限规划。** Moenius [第 5 至 6 页的定理 A](https://zenodo.org/records/25482016/files/Moenius_symmetric_promise.pdf#page=5)说明怎样利用群作用减少精确查询规划中的变量。对空或单标记的模型，块置换和每块内部的置换都是对称性。即使有限规模可写成一个规划，仍须证明临界曲线，或给出能严格核验的具体可行与不可行证书。

## 2. 如何判断本卷证据

[必要条件](capacity-groups-lower.md)及[改进下界](capacity-groups-refine.md)允许任意算法，没有将优化限制为逐次平面旋转。中间的连续时间曲线只在证明中使用。构造使用理想的输入无关酉操作，未计算基本量子门数量，也不估计实际设备噪声。

[整数分界](capacity-groups-integers.md)使用现有齐性动力学定理来选择整数，不是对该领域原定理的改进。无穷族允许数据库和块数一起增长，不能由此推出固定 \(K=2\) 时仍有无穷多个必须多查一次的整数。四段有限区间里的 22 个例子也不提供这种频率结论。

[不等长小块](capacity-groups-irregular.md)给出依赖最短块长的充分条件。等长的必要条件不能直接套给最小块。对于外部大块可查询的版本，前卷[一个大块加单点](capacity-unequal-threshold.md)已有另一条临界曲线。两者不能直接互换。

本次检索核对了精确重量判别、部分搜索和对称查询规划的相关文献。尚未在这些原文中核到本卷的完整过渡公式。检索不能证明优先权。研究稿中的证明与复算尚须独立同行检查。
