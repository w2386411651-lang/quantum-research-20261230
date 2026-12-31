# 第二十卷 · 从哪一轮开始改变查询分配

2026 年 12 月 30 日 UTC。RuoyuLiu，仅在本地留存，尚待独立同行复核。

[38 页中文研究稿](onset.pdf) · [离线计算页](onset.html) · [40 个最小值与五组概率差](capacity-onset-example.md)

有 K 个等长块，每块 n 个地址。只需报出唯一标记所在的块，每轮可用 m 个并行标准位查询。只用集中分配时，允许查满一块后在另一块用完余额，也允许闲置。这里比较两类算法在相同轮数和预算下各自最好的最坏输入成功率。

## 先看一个可复算的例子

65,536 个块，每块 14,377 个地址。每轮用 15,704 个查询，在第 7 轮首次严格优于集中分配。每轮增加 1 个查询，首次严格改善推迟到第 8 轮。把块长和预算同时乘任意正整数，两项结论保持。原配置两项概率差约为 6.80×10⁻¹⁴ 和 1.56×10⁻¹⁸。没有将这些微小差异视为实际硬件加速。

- [全轮判据](capacity-onset-global.md)证明在 1.09230 ≤ m/n ≤ 1.09242 且块数充分大时，严格改善若出现，便持续到集中分配也能保证正确为止。一般结论的统一块数起点尚未确定，上述有限算例另有证明。
- [反向设计](capacity-onset-design.md)研究在同一块长上能否只改变预算，任选从第 7 轮到第 R 轮中的一轮作为首次改善的轮数。[高阶位移](capacity-onset-orders.md)研究轮数怎样随比例的精细调整而改变。
- [短链](capacity-transition-short.md)、[长链](capacity-transition-prefix.md)、[相邻轮数](capacity-transition-monotone.md)和[饱和拼接](capacity-transition-cap.md)给出关键证明。[文献对照](capacity-onset-literature.md)说明适用范围、检索局限和可推翻结论的情形。

## 离线复算

建议使用 Python 3.11 或更新版本及 python-flint 0.9.0。解压后在同一目录执行，保持断言开启。

~~~text
python -B -X utf8 verify.py --quick
python -B -X utf8 verify.py
~~~

快速项检查 SHA256SUMS.txt 所列各文件、短链、40 个整数最小值、离线页面和单步比较。离线页的完整交互检查需要 Node.js 18 或以上，未安装时只核对数据。默认核验再加入极限常数、二阶系数、一阶位移、纯解和混合解的程序。依赖若已装在单独的目录，可加 --flint-dir 后接其绝对路径。加 --previous 会同时运行第十九卷的默认复算。数字核验不能替代取等、极限与单调性的分析证明。

第十九卷见 [README-transition.md](README-transition.md) 和 [verify_transition_volume.py](verify_transition_volume.py)。[排版源文件](onset.tex)使用 XeTeX 与 localcn.ttc、localbd.ttc 本地字体，字体及软件依赖未打包。
