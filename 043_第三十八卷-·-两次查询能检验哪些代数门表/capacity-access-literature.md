# 研究范围与文献对照

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[可查大块计划](plan-unequal-access.md)。本地文献记录，待独立复核。

## 1. 和已知部分搜索结果的关系

Grover 与 Radhakrishnan 的[部分搜索模型第 5 页](https://arxiv.org/pdf/quant-ph/0407122#page=5)把数据库等分，在恰有一个标记的承诺下只输出其块号。Senge [第一版第 1 页](https://hexagonmath.org/pdf/2612.04929v1#page=1)同样明确采用等分。把小侧分成等块并额外保留一个长度可能更大的块时，总体已经不再是这个等分模型。

Moenius 的[第 5 至 6 页命题 2.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=5)对等块、固定查询次数、零错误部分搜索给出了精确约化。均匀层、块间层和块内层的三维反射，以及用正半定矩阵表示各查询扇区的办法，都有明确的文献依据。[第 21 页推论 6.3](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=21)对任意分拆给出依赖最大块的角度下界。[第 28 页第 8 节第 5 问](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=28)指出等分约化对块长的依赖。

本卷[转移证明](capacity-access-transfer.md)保留外部态与小侧均值的联合内积，另外用两个非负平方长度跟踪小侧。对不等分采用两个正半定矩阵分解均匀层的正交补，并给出不同方向的转移。这使某些无法直接通过合并整块比较的情形也能得到严格排序。没有主张把不等长块全部压成两个数后总能保持原最优值。

## 2. 本卷实际证明的范围

- 可查大块的[上界](capacity-access-upper.md)和[下界](capacity-access-lower.md)均为单槽、零错误、最坏次数，假设大块长度至少等于其余地址的总和。临界公式对所有其余等分一致，但仍允许一个随规模缩小的未判区间。真实量子门数、运行时间和噪声并未建模。
- [有限区间](capacity-access-windows.md)给出指定规模的严格证书。证明分解为等距映射、正半定矩阵和实区间比较。此处的证明不依赖优化器找到全局最佳参数。一般不等分的最短块和最长块两个判据之间仍有缺口。
- [比例极值](capacity-access-count.md)针对固定大块比例和近等长小块比例。自由选择分拆的结果要求每个数据库的块形在查询前已知。所比较的是特定任务之间相差一次查询的出现频率。没有证明对任意分布的平均运行时间能降低同样的百分比。
- 同包内附[前卷文献说明](capacity-groups-literature.md)及[更早的两侧判别和定理归属](capacity-unequal-literature.md)。前卷引用的文献结论、前卷自行推导的结果及本卷的进一步论证需要分别审阅。

本次还检索了部分搜索的块数单调性、不同块长和等分比较。核到的资料中尚未发现覆盖上述全部结论的同一套定理。此检索不足以判定首创性。
