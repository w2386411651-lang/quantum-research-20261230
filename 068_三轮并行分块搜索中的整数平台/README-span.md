# 两段查询比例的全轮数定理和末段精确衰减

2026 年 12 月 30 日 UTC。RuoyuLiu，本地研究稿，未获独立同行复核，未对外发布。

## 怎样读

先看[中文研究稿](span.pdf)。有 K 个等长块，每块 n 个位置，每轮至多 m 个并行位查询，报出唯一标记所在块。所有“成功率”均指理想查询模型的最优最坏输入保证。总地址数和实际查询数会随同比放大改变。没有进行硬件实验。

- [任意轮数和倍数](capacity-band-general.md)覆盖 13/12 两侧各万分之一。超过共同块数门槛后，前三轮放大无效，第四轮起，奇数查询配置尚未保证正确时，加倍就能严格改善。[短链](capacity-band-short.md)和[单步比较](capacity-band-step.md)提供证明用的区间界。
- [末段误差](capacity-band-tail.md)给出精确衰减首项。在 13/12 处，每多保留一轮，极限得分的截断误差与前一误差之比趋于约 0.2727713011。数字核对使用相邻增量之比，极限系数的数值只作估计。
- [零势拼接](capacity-band-clipped.md)证明在 1.1 到 2 之间，块数充分大时所有轮数及配置都达到各自的连续上界。[纯集中证书](capacity-band-pure.md)及[过渡区间](capacity-band-bridge-box.md)包含各自的适用边界。以上共同门槛均未定出最小整数值。
- [四轮补篇](capacity-band-skip.md)在第十六卷的基础上，精确统计一万块起最小反超块长的 19172 个取值，证明最后跳过候选的起点为 14384 块。此项结论针对有限块数。

## 复算

Python 3.11 或更新版本，python-flint 0.9.0。启用断言，在解压后的目录内执行

~~~text
python -B -X utf8 verify.py --quick
python -B -X utf8 verify.py
~~~

首条核验清单、短链、单步、纯集中和过渡区间。第二条增加衰减算例、四轮跳跃和三项前置核验。依赖若另装在单独目录，可加 --flint-dir 后接其绝对路径。增加 --previous 可同时运行第十六卷默认核验。若 Node.js 不可用，前卷离线图只检查数据。

所有程序都只负责相应数值、代数和区间条件。不动点、取等与极限过程仍需阅读分析证明。清单中的校验值用于检查文件一致性。[排版源文件](span.tex)使用 XeTeX 和 localcn.ttc、localbd.ttc 字体，字体和依赖没有打包。第十六卷入口为 [README-band.md](README-band.md) 和 [verify_band_volume.py](verify_band_volume.py)。
