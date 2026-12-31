# 同一条量子搜索曲线上的三类最优误判率

2026 年 12 月 30 日 UTC。RuoyuLiu，本地研究稿，待独立复核。

先看[中文稿](fibers.pdf)和[交互页](fibers.html)。数据库有一个标记，要求报告它所在的等长块。给定拒答概率，最小化按全部试验统计的报错概率。

1. [27 地址实例](capacity-abstain-typical.md)和[英文短稿](twentyseven.pdf)给出两个稠密集合。[三次查询](capacity-abstain-family.md)确定哪些规模可以出现这种过渡。
2. [一般伽罗瓦群](capacity-abstain-monodromy.md)证明有正长度全局段、一次内部过渡、正长度块内尾段的正误判区间给出八次全对称群。[高度计数](capacity-abstain-height.md)算出有理答案的渐近主项，另给出没有块内尾段时的结果。
3. [有限例外](capacity-abstain-exception.md)给出有理数、七次和八次的分类及明确的七次例。[四条实弧](capacity-abstain-counts.md)证明在 27 地址的整段正误判区间，剔除八次全群答案后，七次全群答案的渐近占比约为 64.78%。这是有条件的极限。
4. [临界值重合](capacity-abstain-collisions.md)用更弱的分支条件将有限例外结论推广到第 2 项指明的全部八次过渡段。已知例外有限，尚未给出完整例外列表或有效分母门槛。

程序分别核验具体曲线、整数多项式、数域、分支与积分包围。全包保留前卷证明及配套文件。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 67 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 7 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。本卷交互页通过 Node 模拟页面元素测试，另用本地浏览器检查过七种宽度。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-radicals.md)
