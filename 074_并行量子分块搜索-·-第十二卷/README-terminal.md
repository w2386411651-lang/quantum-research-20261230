# 并行分块搜索 · 最后几轮与整数效应

2026 年 12 月 29 日。RuoyuLiu，仅在本地交付给本人，具体人工贡献和全文审阅待确认。结果尚未经独立同行评议，未确认优先权，未在物理量子设备上验证。

## 先看什么

- [50 页研究稿](terminal.pdf)给出数学模型和推导。[离线演示](terminal.html)可输入每轮槽数和块长，展示最后若干轮怎样影响结果，两个整数各支持到 100 万。
- 第一、三章推导固定查询比例下的最优轮数常数，并把短轮数的成功率与长轮数界连接起来。结论适用于任意相干策略。整数轮数靠近边界时需按上下界分别取整。第四章给出能用一轮最优值计算所有轮数的精确条件。
- 第二、五、六章比较三种现象。有限步取等，任意有限步仍有损失，或仅上界需要无穷逼近。单槽且块长至少为二时，只有块长八能使自由起点的上界在有限步取到。
- 第七章证明固定块长为 12q、每轮 13q 个槽时，偶数倍的增益精确等于连续值，奇数倍严格递增趋近它，差距与倍数平方成反比。要先看小样例可读第八章的 30 步双边证书。第九、十章支撑全体倍数定理。第十一章列出公开原文和比较范围。
- 本卷使用的早期研究在[前卷说明](README-minimal.md)。上一包的总核验程序名为 verify_minimal_all.py。前卷的离线计算页 [slots.html](slots.html) 专门计算两轮保证正确的最少槽数。

## 如何复算

解压到同一个目录。需要 Python 3.9 或以上版本，保持断言开启。数学证书仅用标准库及目录内文件，离线页面的脚本测试需要 Node.js 18 或更高版本。任选以下一种方式。

~~~text
python -B verify.py
python -B verify.py --math-only
python -B verify.py --previous
~~~

默认核对所有文件指纹和本卷数学程序、离线页。第二行不检查网页代码。第三行加跑前卷的默认总核验。核验脚本执行数值检查、验证区间和有限证书，解析证明请对照正文，特别是极限、收敛、一致误差与所有倍数的论证。测试通过不等于正式形式化证明。

## 主要核验文件

- [有限块数的准确判据](verify_terminal_fast.py)、[末段分类](verify_terminal_one.py)、[窄槽公式](verify_terminal_narrow.py)、[单槽上界的数值对照](verify_terminal_short.py)。
- [两组 30 步证书](verify_terminal_pair.py)及[数据](terminal-grid-data.txt)、[所有分配](verify_terminal_shape.py)、[任意长度递推](verify_terminal_recurrence.py)和[末轮混合解](verify_terminal_grid.py)。后三个需要合在一起看，单个通过不能代替整体证明。
- [离线页生成及检查](make_terminal.py)用于重建页面和测试交互，打开页面本身无需其他依赖。
- 本卷有[末段计划](plan-capacity-terminal.md)、[反向分析计划](plan-capacity-terminal-reverse.md)、[同步放大计划](plan-capacity-terminal-grid.md)和逐章原文。阅读证明和复算均不必重新排版，排版源依赖本机中文字体，包内未分发字体。
