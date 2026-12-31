# 并行量子分块搜索 · 第十五卷

RuoyuLiu，2026 年 12 月 30 日 UTC。本地研究稿。未经人工同行复核或硬件实验，作者贡献和全文审阅待本人确认，由用户自行决定是否发布。

[25 页研究稿](joint.pdf) · [完整定理](capacity-joint-order.md) · [误差与最少轮数](capacity-joint-rate.md) · [已有有限范围的分类](turn.html) · [前卷说明](README-turn.md)

## 结论是什么

每块 12q 个位置，每轮最多查 13q 个位置，报出唯一标记所在块。块数 K 充分大时，有一个与轮数、倍数都无关的共同门槛。零至三轮的成功率不区分倍数。从第四轮起，偶数倍都达到连续松弛的最优值。按奇数倍从小到大排列，最优最坏输入成功率在达到一之前严格递增，此后保持一。对尚未保证正确的两个不同格距，成功角度差的相对误差为 O(1/K)。

门槛的最小整数值未知。第六章的 69 块条件只管满足附加假设的单个读出步骤。不能把 69 当成整链的门槛。研究没有给出可直接运行的硬件电路，也不主张首次发现。

## 复核顺序

1. [局部坐标](capacity-joint-local.md)把接近成功率一的步骤和其他步骤放在同一组方程中。[原矩阵核验](capacity-joint-tests.md)可用于检查变号、相邻项抵消及质量拼接。
2. [单步全域比较](capacity-joint-comparison.md)排除其他分配，并给出不满足条件时少查可能占优的例子。[第六章](capacity-turn-sign.md)独立研究更一般查询比例的读出条件。
3. [整链证明](capacity-joint-order.md)借助[极限递推](capacity-terminal-recurrence.md)、[末步压缩](capacity-terminal-grid.md)、[短链斜率](capacity-parity-small.md)与[反向读出](capacity-terminal-reverse.md)建立不动点及跨网格的比较。最后看[定量误差](capacity-joint-rate.md)。[公开资料对照](capacity-terminal-literature.md)注明了相关工作和模型差别。

## 本地复算

默认复算使用 Python 3.11 或更新版本的标准库，保留断言。解压后在本目录运行第一条。第二条只检查文件和本卷新增程序。第三条另行复算第十四卷，才需要 python-flint 0.9.0，可用 Node.js 复核旧版离线页。

~~~text
python -B -X utf8 verify.py
python -B -X utf8 verify.py --quick
python -B -X utf8 verify.py --previous --flint-dir D:/ai/paper/.research-deps
~~~

默认程序检查全部文件校验值，随后运行[局部矩阵](verify_joint_local.py)、[单步不等式](verify_joint_comparison.py)、[读出符号](verify_turn_sign.py)以及前卷的[极限递推](verify_terminal_recurrence.py)、[分配形状](verify_terminal_shape.py)、[读出盒](verify_terminal_grid.py)、[短链](verify_parity_small.py)和[两网格](verify_terminal_pair.py)核验。程序验证的是其中的恒等式、有限实例和区间证书。不动点、统一收敛和渐近误差证明仍需人工审阅。本包包含前卷资料，不等于已经重新证明全部历史结论。

重排 [TeX](joint.tex) 需本地提供中文字体 localcn.ttc、localbd.ttc。直接阅读 PDF 无需另装字体。
