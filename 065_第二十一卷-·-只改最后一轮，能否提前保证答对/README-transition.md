# 第十九卷 · 多一轮，分配策略在哪里改变

2026 年 12 月 30 日 UTC。RuoyuLiu，仅在本地留存，尚待独立同行复核。

## 阅读路线

[28 页研究稿](transition.pdf) · [离线整数平台演示](transition.html)

K 个等长块中只有一个标记，任务只需报出标记所在的块。每轮有略多于一个块的并行查询预算。把一块查满后再在下一块用完预算称为集中分配。固定查询轮数时，混入接近平分的分配有时能严格提高最优最坏输入成功率。

- [切换条件](capacity-transition-law.md)给出比例趋近 1.09236508544… 的特定配置上，集中分配严格落后的最后一个块数。多一轮，这个门槛与前一门槛的比值趋于 4.00143011520282…，首项系数为 5.98552124261915…。条件包含实际整数构造，不可任取一个固定小数比例替代。
- [十组整数门槛](capacity-transition-examples.md)分别给出 16、17、25、26、33、34、50、51、100 和 101 轮的严格判号。有限例子的最后一位通过相邻整数直接检验。
- [任意长平台](capacity-transition-integers.md)证明，先指定初始相等的奇数倍个数及要持续的块数，再取任意充分大的轮数，均能设计相应的最简查询比例。更强的增长下界可能有少量例外。
- [两组大型算例](capacity-transition-large.md)分别给出 50 轮、100 轮的比例和整数区间。它们与前述十组门槛的比例不同。100 轮的例子在块数至少为 10 的 56 次方这一范围内核验。极小概率差只用于判断严格次序，未做真机实验。
- [驻点稳定性](capacity-transition-stability.md)、[首项常数](capacity-transition-constant.md)和[二阶系数](capacity-transition-curvature.md)给出推导及数值包围。各自注明了固定轮数与轮数变化时的适用条件。

## 离线复算

建议使用 Python 3.11 或更新版本及 python-flint 0.9.0。解压后在同一目录执行，保持断言开启。

~~~text
python -B -X utf8 verify.py --quick
python -B -X utf8 verify.py
~~~

快速项检查 SHA256SUMS.txt 所列各文件、两个极限常数程序、离线页面和单步比较。离线页的完整交互检查需要 Node.js 18 或以上，未安装时只核对数据。默认核验再加入两组大平台、十组整数门槛、一阶位移、纯解和混合解的程序。依赖若已装在单独的目录，可加 --flint-dir 后接其绝对路径。加 --previous 会同时运行第十八卷的默认复算。数字核验不能替代取等、极限与单调性的分析证明。

第十八卷见 [README-critical.md](README-critical.md) 和 [verify_critical_volume.py](verify_critical_volume.py)。[排版源文件](transition.tex)使用 XeTeX 与 localcn.ttc、localbd.ttc 本地字体，字体及软件依赖未打包。
