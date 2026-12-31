# 允许拒答时的最优误判率 · 第三十二卷

2026 年 12 月 30 日 UTC。RuoyuLiu，本地理论稿，未对外发布，待独立复核、文献核查和作者贡献确认。没有硬件实验。

[31 页中文稿](abstain.pdf) · [离线交互](abstain.html) · [十二地址例子](capacity-abstain-example.md) · [最小无根式例子](capacity-abstain-degree.md)

## 先看一个数

27 个地址分成三块，每块九个地址。只有一个标记，至多三次标准位查询，可以拒答 1%。按全部输入统计，最低误判率在 0.003320991714439648% 与 0.003320991714439649% 之间。这个数不能从有理数用有限次四则运算和开任意整数次方写出。它的最小多项式为八次，伽罗瓦群是 S8。对有理拒答率，任何地址更少或查询更少的等块问题都能用根式解。[第 6 章](capacity-abstain-degree.md)与 [verify_abstain_degree.py](verify_abstain_degree.py) 给出全部代数证书。

## 模型与结论

按所有分支的最大查询次数计费。每次一个标准位查询，可相干闲置。到期报对、报错、拒答互斥。拒答率为 R，联合错误率为 E。作答条件下的错误率为 E/(1−R)，只在 R 小于一时使用。

[读出](capacity-abstain-read.md)、[加权最优定理](capacity-abstain-support.md)及[完整曲线](capacity-abstain-curve.md)适用于等长块。每个查询预算单独优化。不能保证正确时，正误差段可用一个实参数确定，必要时要同时调节查询和测量。[代数与判定](capacity-abstain-algebra.md)给出有理拒答率下八次上界、零错拒答门槛的四次上界，以及精确比较算法。[交叉检查](capacity-abstain-check.md)记录 1979 条路径的复核。

[一半边界](capacity-abstain-two.md)还允许其中一半任意细分，允许报错时按均匀标记位置平均，两侧错误率可以不同。[一次查询](capacity-abstain-one.md)给出任意分拆的零错平均拒答与最坏输入拒答。一般不等长问题的多次完整曲线仍未知。

## 单独试算

在解压目录运行。以下三条只需 Python 标准库，保留 exact.py、abstain.py 和 abstain_decide.py。
~~~text
python -B abstain.py 3 9 3 --reject 1/100 --digits 18
python -B abstain_decide.py 4 3 2 --reject 5/81 --error 0
python -B abstain_decide.py 3 9 3 --reject 1/100 --error 1/30000
~~~

首行给出有理上下界转换的显示区间。后两行分别得到恰好取等和严格可行。标示的近似策略只保证给出的误差区间，不能把有限位显示当成精确代数数。复算本卷数学部分用 python -B verify.py --quick 即可。

## 已修正的问题

早期计算器曾将负过渡系数的小数显示错误，已修正，概率不受影响。第 7 章原稿一处不等式方向有误，已用更强的角度余量补足证明，保持原常数并增加了 1377 组检查。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 53 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 5 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，未在浏览器目视验收。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-angle.md)
