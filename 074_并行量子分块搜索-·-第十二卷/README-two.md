# 并行量子分块搜索 · 从 58 块起的取整定理与五类反例

2026 年 12 月 29 日。RuoyuLiu。具体人工贡献和全文审阅待核实。仅供本地研究，未对外发布。尚未独立同行复核，未确认首创性，未进行量子硬件实验。

## 读者入口

- [离线展示页](two.html)可独立打开。输入块数可查看分类，五个大整数样本可分段浏览、复制或导出。
- [31 页的两轮分类证明](two.pdf)第 1 页概览，第 28 至 31 页汇总全部情况和新的四份整数证书。另有[完整分类原文](capacity-exceptions.md)。
- [36 页的一般轮数研究](many.pdf)第 3 至 7 页推导成功率和槽数的上下界，第 8 至 13 页证明大块数下对所有块长的精确取整。第 33 至 36 页介绍求解程序。
- [十一块精确查询](capacity.html)可直接计算 1 至 10 的 1000 次方内的所有块长。分类页面中的四个新例没有宣称是各自最小例子。

## 怎样理解结果

只考虑唯一标记、等长块、标准并行位查询。只需报告正确的块。计数单位为每轮同时查询的槽数，允许辅助空间、闲置和轮间控制。轮数取最坏分支，成功率取所有合法输入中的最小值。

在最多两轮、必须保证正确的情形，先求允许实数比例分配时的连续门槛 c，再乘块长 n 向上取整。恰好对 **11、19、27、42、57** 这五个块数，存在块长会让这个答案偏小。每个所列块数都给出一个严格差一的例子。在其他块数上，上取整覆盖全部正整数块长。因此最小的永久起点是 58。

| 块数 | 示例块长位数 | 查阅证书 |
|---:|---:|---|
| 11 | 41 | [首例](capacity-first.md)及[千位普查](capacity-census.md) |
| 19 | 3026 | [整数数据](threshold-19.txt) |
| 27 | 6438 | [整数数据](threshold-27.txt) |
| 42 | 5091 | [整数数据](threshold-42.txt) |
| 57 | 327812 | [整数数据](threshold-57.txt) |

后四个文件的第三行是完整块长。验证时不需要自行复制长数字。它们来自连分数搜索，程序无需依赖搜索过程便可直接验证。每个证书都比较了原预算和相邻两个整数预算。程序在精度不足或断言失败时不能作为验证通过的依据。

一般轮数下，对任意固定轮数和固定成功率目标，块数充分大时上述精确取整结论也成立。具体起点可依赖轮数和成功率。另一个只使用全局搜索角速度的下界 a 可能更低。比如 100 万块、每块 100 万个位置、两轮保证答对时，最少需要 146,269,876,960 个并行查询槽，比按 a 上取整多 76 个，与按 c 上取整相同。

## 离线复算

将所有文件解压到同一目录。建议用 Python 3.11 或以上版本，开启断言，不需要第三方库。第一条命令先校验全部文件的 SHA-256，再复核本次的分类、整数证书、通用界和计数例子。第二条只验证四个新整数样本，后两条查询指定问题。

```text
python -B verify.py
python -B verify_capacity_exceptions.py
python -B verify_capacity_many.py 1000000 2 1000000
python -B verify_capacity_many.py 11 2 13 --slots 14
```

通用查询依次输入块数、轮数、每块位置数和可选的成功率目标。它只使用双边界，可能给出区间或返回 undecided。最后一例的通用界不能判定 14 个槽，而前卷的专门证书已排除 14。[使用说明](capacity-many-checks.md)列出更多测试。网页复核可单独运行 `python -B test_two_html.py`。如已安装 Node.js，会另行执行网页中的实际计算与交互处理函数。

[完整取整证明](capacity-eventual.md)、[二阶推导](capacity-second-short.md)、[较长的另一套推导](capacity-second.md)、[极限分布](capacity-distribution.md)、[精细计数](capacity-window.md)及各项研究计划均保留在包内。公式和理论证明仍需人工独立核查，程序复核只涉及其中明确列出的有限证书与数值。

## 前六卷

[第六卷](capacity.pdf) · [第五卷](uniform.pdf) · [第四卷](scaling.pdf) · [第三卷](wide.pdf) · [第二卷](complete.pdf) · [第一卷](rounds.pdf)

[第六卷说明](README-capacity.md)与[第五卷说明](README-uniform.md)中原先的 verify.py 在此包中分别为 verify_capacity_all.py 和 verify_uniform_all.py。前各卷复算入口按从新到旧排列。

```text
python -B verify_capacity_all.py
python -B verify_uniform_all.py
python -B verify_scaling_all.py
python -B verify_wide_all.py
python -B verify_narrow.py
python -B verify_previous.py
```

打开 PDF 无须另装字体。如需从 [two.tex](two.tex) 或 [many.tex](many.tex) 重排，在副本中将 localcn.ttc 和 localbd.ttc 换成本机的中文常规与粗体字库，再使用支持 XeTeX 的工具。包内不附字库。
