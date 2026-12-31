# 三轮并行分块搜索中的整数平台

2026 年 12 月 30 日 UTC。RuoyuLiu，仅在本地保存，尚待独立同行复核。

## 先读什么

从 [42 页中文稿](critical.pdf) 的第 1 章或[八个小例子](capacity-critical-plateau.md)开始。另附[英文摘要与证明路线](OVERVIEW-critical.md)。

一个标记藏在 K 个等长块中，任务只需报出块号。每块有 bq 个位置，每轮可用 aq 个并行标准位查询。考察最坏输入上的最优成功率。放大 q 同时增加问题规模和每轮查询预算。

- [任意长平台](capacity-critical-unbounded.md)证明只做三轮就能让任意指定个数的初始奇数倍有完全相同的成功率，之后每个奇数倍都严格提高。同一配置还可在任意多的连续块数上保持这种次序。偶数倍一直都达到连续上界。文末给出一百万项的例子，在证明覆盖的 K 至少为 200 万的范围内，恰好对应 29445415 个连续整数。
- [增长指数](capacity-critical-scale.md)给出同时跨越多个块数时，能保留的初始相等项数的最优增长指数。只需保持至少这么长和必须恰在这里结束，答案不同。此处用到 Roth 定理，起点尚未定量。
- [代数次数](capacity-critical-degree.md)证明三轮极限临界比例的代数次数为 96。[系数表](critical-three-coefficients.txt)对应临界比例减一。[位移](capacity-critical-shift.md)和[定位](capacity-critical-wide.md)把这个极限值与真实整数问题联系起来。
- [纯集中](capacity-critical-pure.md)、[混合分配](capacity-critical-mix.md)、[一阶变化](capacity-critical-uniform.md)和[无限末段](capacity-critical-infinite.md)讨论增加轮数后的边界。对每个固定轮数的一阶展开尚需单独证明才能用于同时增加轮数和块数的情形。

所有结论都限于文中注明的查询模型。极小的概率差用来区分严格次序。没有硬件实验，也未确立文献优先权。

## 离线复算

建议使用 Python 3.11 或更新版本及 python-flint 0.9.0，保持断言启用。解压后在同一目录运行

~~~text
python -B -X utf8 verify.py --quick
python -B -X utf8 verify.py
~~~

快速项检查清单、代数次数、百万项例子、八个有限例子和前卷的单步界。默认另查无限末段、纯解、混合解、有限位移和一阶导数。若依赖已单独安装，可加 --flint-dir 后接该目录的绝对路径。加 --previous 可一并执行第十七卷默认核验。各程序在临时目录中执行。清单 SHA256SUMS.txt 核对解压后文件的字节内容。

复算确认有限代数和区间条件。取等、单调性、无穷极限、数论推论仍需阅读证明。第十七卷的入口是 [README-span.md](README-span.md) 和 [verify_span_volume.py](verify_span_volume.py)。[排版源文件](critical.tex)使用 XeTeX 与 localcn.ttc、localbd.ttc 两款本地字体，字体及软件依赖未打包。
