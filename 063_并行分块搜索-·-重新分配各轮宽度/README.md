# 并行分块搜索 · 重新分配各轮宽度

本地研究材料，2026 年 12 月 30 日 UTC。RuoyuLiu，尚无外部复现、同行评议或硬件验证。由发起人自行决定发布。请先独立复核推导、文献及贡献说明。

## 从哪里开始

先看 [53 页中文报告](redistribute.pdf)，封面链接可跳章。[离线计算页](redistribute.html) 展示五个实例的两套方案，可比较峰值和逐轮宽度，选择同比倍数。放大后只保证给出的方案仍可行，最优性限于原始块长。网页不执行下界证明。

| 块数 | 块长 | 轮数 | 等宽最少 | 变宽最少 | 减少 |
|---:|---:|---:|---:|---:|---:|
| 99 | 3434 | 7 | 26257 | 26207 | 50 |
| 99 | 3499 | 7 | 26754 | 26703 | 51 |
| 894 | 6332 | 22 | 152174 | 152064 | 110 |
| 1336 | 26843 | 27 | 791667 | 791191 | 476 |
| 1336 | 38033 | 27 | 1121688 | 1121013 | 675 |

对比使用相同的零错误要求和轮数。每轮宽度是开始前约定的标准位查询上限，成本按所有上限的和计。允许各轮峰值改变，仍允许地址与响应位相干控制。无结论涉及按中间测量临时修改上限的路径成本，亦无硬件速度推断。第 1、2 章表格展示第一阶段的界。更新的最优值来自 [相干构造](capacity-redistribute-mixed.md)、[七轮下界](capacity-redistribute-bound.md) 和 [更多轮下界](capacity-redistribute-sharp.md)。

一般性结论见 [统一优势](capacity-redistribute-uniform.md)、[离散预算](capacity-redistribute-rounding.md)、[渐变衔接](capacity-redistribute-ramp.md)、[必要修正](capacity-redistribute-drift.md)。统一优势式 (6) 已在推导中补正归一化因子，最终代码按完整等式核验。第 9 章万轮表中未合拢的三项在第 10、12 章得到精确值。[末段证明](capacity-redistribute-fine.md) 使用完整整数分配上界。相关基础工具见 [文献对照](capacity-redistribute-literature.md)。本卷是同一问题的阶段报告，没有主张首创或解决所有分块问题。

## 离线复核

推荐 Python 3.11 或更新版本，安装 python-flint 0.9.0，网页行为复算还需 Node.js。完整解压后执行

~~~text
python -B verify.py
~~~

程序逐项核对 SHA256SUMS.txt，随后运行本卷 13 个程序及上一卷两个相关检查。保留 Python 断言。可用 --quick 先跑五项核心检查，--flint-dir 后面可接包含 flint 模块的目录，--previous 追加上一卷默认检查。不能只根据程序成功就推断所有解析步骤正确。完整论证需结合各章阅读。网页通过 Node 的离线数据与交互逻辑核验，未做浏览器目视验收。

单独复演实际可行的五组安排只需 Python 标准库和对应 CSV 表。

~~~text
python -B verify_redistribute_replay.py
python -B verify_redistribute_mixed.py
~~~

随附各章 Markdown、TeX、计划、参数表及必要的先前材料。[上卷说明](README-spread.md) 中的入口 verify.py 在此包内改名为 verify_spread_volume.py。哈希清单以本卷为准。
