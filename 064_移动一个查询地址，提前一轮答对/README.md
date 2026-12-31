# 移动一个查询地址，提前一轮答对

2026 年 12 月 30 日 UTC · 第二十二卷。RuoyuLiu，供本地复核，未投稿，未经独立同行评审。

[中文报告](spread.pdf) · [离线计算页](spread.html) · [上卷](README-saving.md)

## 在哪里看结论

99 个块，每块 3434 个地址，每轮至多 3751 个并行标准位查询。已知恰有一个标记，只需报出块号。每条查询串可自选主块。允许任意辅助空间、轮间变换、相干控制和闲置。

- [精确门槛](capacity-spread-threshold.md)和[前缀证明](capacity-spread-prefix.md)说明，即使只在第七轮要求主块外至多 317 个地址，七轮仍不能保证正确。若前六轮各允许 317 个，最后一轮允许 318 个，则七轮足够。[构造](capacity-spread-example.md)可直接使用末轮 3433 加 318 的分配。六轮无论如何分配都不够。
- 同比放大时，先将实数门槛乘倍数再向上取整。[显式构造](capacity-spread-explicit.md)给出不同于第 1 章微分延拓的可行性证明。五组均可用 34 位小数包围对不超过 64000000000000000 的全部倍数判定，更高倍数如遇歧义只报告整数上下界。[错误率](capacity-spread-loss.md)给出未达门槛时的双侧估计。
- [预留总数](capacity-spread-transfer.md)至少 2220 个主块外名额，[加权平均](capacity-spread-mean.md)最少约 2219.022062。第三、四、五组不能同时最小化这两种成本。平均数按查询扇区平方范数加权，五例的平均最优结论只适用于原始网格。
- [并行宽度](capacity-spread-width.md)证明在每轮不超过 3751 的前提下，即使放开全部主块限制，也没有一轮能少给一个名额。允许轮间转移并突破此上限的情形未由此定理解决。
- [大块数极限](capacity-spread-band.md)研究每轮预算与块长之比在 1.09230 至 1.09242 的区间。结论适用于充分大的块数，没有声称适用于所有有限实例。

## 离线复算

使用 Python 3.11 或以上、python-flint 0.9.0，保持断言开启。离线页交互逻辑核验使用 Node.js 18 或以上。解压后在同一目录运行。

~~~text
python -B -X utf8 verify_spread_threshold.py --scale 100
python -B -X utf8 verify.py --quick
python -B -X utf8 verify.py
~~~

第一条单独核验门槛并计算指定倍数。快速项检查 SHA256SUMS.txt 所列文件、门槛、构造、宽度和离线页。默认项还核对前缀、显式取整、逐轮交换、加权平均、临界误差、大块数常数和前卷的两项基础结果。加 --previous 可同时运行[第二十一卷的默认复算](verify_saving_volume.py)。若 python-flint 单独安装，可在 verify.py 后加 --flint-dir 和对应的绝对路径。

程序验证区间界、方程和有限证书。全域最优性与极限仍依赖正文的数学推导。[排版源文件](spread.tex)使用 XeTeX 与本地字体 localcn.ttc、localbd.ttc。软件依赖和字体未打包。离线页的逻辑测试不能验证浏览器视觉布局。

这些结果只针对理想查询模型，未计地址制备、辅助门和读取成本。未做真机实验。研究背景见[上卷文献对照](capacity-saving-literature.md)，当前未主张全球优先权。
