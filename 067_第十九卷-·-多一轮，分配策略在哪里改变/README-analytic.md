# 并行量子分块搜索 · 第十二卷

RuoyuLiu，2026 年 12 月 30 日 UTC。仅供本地研究，人工贡献范围和全文审阅待确认，没有外部同行审查或真机实验。由用户本人决定是否发布。

[研究稿](analytic.pdf) · [总论](capacity-analytic.md) · [两轮精确解](capacity-analytic-two.md) · [三轮与四轮](capacity-analytic-short.md) · [上一卷](README-parity.md)

## 读数

把只有一个标记的数据库分成 K 块，每块 12q 个位置，每轮至多 13q 个标准位查询，q 为正整数。目标是报对所在块。若同时放大块长和并行查询量，最早哪一轮的最优最坏成功率会改变？

| 块数 | 最早轮数 | 在这一轮严格优于一倍的规模 |
|:--|:--|:--|
| 1 至 11 | 无 | 无 |
| 12 至 16 | 2 | 两倍起 |
| 17 | 2 | 十九倍起 |
| 18 至 21 | 无 | 无 |
| 22 至 273 | 3 | 两倍起 |
| 274 起 | 4 | 两倍起 |

前三轮与四轮的精确数量分界、固定轮数充分大块数的解析延拓是两项分开的结论。四轮从 69 块起，所有偶数倍达到连续模型最优值，奇数倍严格递增并趋于此值。未推断所有轮数都在 69 块转折。数值差非常小，不能直接推算硬件加速。

## 离线核验

推荐 Python 3.11 或更新版。启用断言，使用 python-flint 0.9.0。依赖库本体与中文字体未收录。若已安装依赖，在解压目录执行以下命令。

~~~text
python -B -X utf8 verify.py
~~~

本机依赖另存于工作区。可用以下命令直接指定。如果只使用一般安装的 python-flint，无需这个参数。

~~~text
python -B -X utf8 verify.py --flint-dir D:/ai/paper/.research-deps
~~~

增加 --previous 可同时复核第十一卷及它原有的附加检查。这不表示重新验证了更早各卷的全部论证。总程序先逐个核对 SHA256SUMS.txt 校验清单。子程序在临时目录工作。脚本列表如下。

- [一轮和零错误边界](verify_analytic_one.py)使用有理数。
- [两轮](verify_analytic_two.py)复核区间根、消元与全部网格的符号条件。
- [单步比较](verify_analytic_quadratic.py)和[大块数单步](verify_analytic_shape.py)核对有理数余量、矩阵恒等式及有限分拆。
- [小块数](verify_analytic_low.py)核对 320 个区间根和输入三层的正性，适用[严格改进引理](capacity-analytic-improve.md)。
- [大块数](verify_analytic_short.py)用 120 位球算术包住相应参数段。[表中差值](verify_analytic_samples.py)复核 8 个表项。

数值核验不代替正文中的全域比较、隐函数定理或量词论证。压缩包包括前卷引用材料。当前卷的 [TeX 稿](analytic.tex) 引用 localcn.ttc 与 localbd.ttc 两个本地字体名，重新排版时可在同目录放置支持中文的常规和粗体字体，或修改这两个名称。直接阅读 PDF 不需要另装字体。
