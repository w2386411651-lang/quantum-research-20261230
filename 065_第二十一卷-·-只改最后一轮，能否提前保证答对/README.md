# 第二十一卷 · 只改最后一轮，能否提前保证答对

2026 年 12 月 30 日 UTC。RuoyuLiu，仅在本地留存，尚待独立同行复核。

[37 页中文研究稿](saving.pdf) · [离线演示](saving.html) · [七轮数据表](saving-replay.csv) · [重演方法](capacity-saving-replay.md)

## 先验一组 99 块的结果

99 个块，每块 3434 个地址，只有一个标记，只报块号。每轮最多用 3751 个并行标准位查询。两类算法都允许辅助空间、相干控制和闲置。

- 只允许 3434 加 317 的变号地址分配及闲置，保证正确需要八轮。七轮的最优失败概率仍约为 3.98×10⁻¹⁶。
- 只在最后一轮额外允许 1876 加 1875 的分配，七轮即可保证正确。最后一轮近乎平分的两支合计概率约为 0.24851544%。即使允许任意分配，六轮也不够。
- [五组有限证明](capacity-saving-example.md)全部保持任意正整数同比放大。表内小数方向单独使用仍有严格正的舍入误差。按[二次修正](capacity-saving-replay.md)保留代数根，才给出精确的七轮证书。19 维重演表示三层质量，实际酉操作需按对称化后的状态族做等距拼接。

## 从有限实例到长期计数

[有符号角度和积分公式](capacity-saving-angle.md) · [长链极限](capacity-saving-limit.md) · [临界区增益](capacity-saving-critical.md)

给定固定成功率目标，每个充分大的轮数都有真正节省一轮的整数实例。另固定每块 65 个地址、每轮 71 次查询，按块数统计，少用一轮的长期比例约为 1.36×10⁻¹⁰。这个比例与目标无关，具体获益的块数依赖目标。目标为 50% 和 100% 时，块数充分大后两者不可能同时获益。目标为 80% 和 100% 时可以同时获益。

[整数门槛](capacity-saving-profiles.md) · [自然密度](capacity-saving-count.md) · [多个目标](capacity-saving-joint.md) · [尾部极限](capacity-saving-tail.md) · [文献与限制](capacity-saving-literature.md)

长期定理的共同起点未定。有限证明不依赖该起点。只比较理想并行查询轮数，不代表硬件速度、容错开销或可观测性。结果没有宣称全球优先权。

## 离线复算

建议使用 Python 3.11 或更新版本及 python-flint 0.9.0。解压后在同一目录执行，保持断言开启。

~~~text
python -B -X utf8 verify_saving_replay.py --csv-only
python -B -X utf8 verify.py --quick
python -B -X utf8 verify.py
~~~

第一条从七行数据独立重演，无需原非线性方程求根器。快速项检查 SHA256SUMS.txt 所列各文件、重演、五组算例、离线页与门槛修正符号。完整交互测试需要 Node.js 18 或以上，缺失时只核对页面数据。默认复算另含重新求解七轮参数、长链常数和前卷所用的六项证书。依赖装在单独目录时可加 --flint-dir 后接其绝对路径。加 --previous 会同时运行第二十卷的默认复算。程序只验证所列数字、符号和有限证书，极限和全域最优性还需要分析证明。

第二十卷见 [README-onset.md](README-onset.md) 和 [verify_onset_volume.py](verify_onset_volume.py)。[排版源文件](saving.tex)使用 XeTeX 与 localcn.ttc、localbd.ttc 本地字体，字体及软件依赖未打包。
