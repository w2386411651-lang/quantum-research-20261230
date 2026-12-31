# 并行量子分块搜索 · 第十四卷

RuoyuLiu，2026 年 12 月 30 日 UTC。本地研究稿，未经人工同行复核或硬件实验。作者贡献和全文审阅待本人确认。由用户自行决定是否发布。

[16 页研究稿](turn.pdf) · [离线查询](turn.html) · [前四轮首峰](grid-first.csv) · [五轮首峰](turn-five.csv) · [五轮高精度表](turn-five-alpha.csv) · [前卷说明](README-peaks.md)

## 怎么读

每块 12q 个地址，每轮至多 13q 个标准并行位查询。报出唯一标记所在块。固定块数和轮数，考察两个资源一起放大时，最优最坏输入成功率的升降。

- [前十二轮分类](capacity-turn.md)覆盖任意正整数块数及倍数。318 块以内还可覆盖任意轮数。三、四、五轮在 68 块时首次下降分别在第 173、81、70 倍之后，在 69 块时都变成从两倍到三倍下降。六至十二轮只剩保证正确或奇偶差异两类。
- [变号判据](capacity-turn-shape.md)说明两个不同分配平局时，什么条件决定中间分配更好或更差。[集中前缀递推](capacity-turn-prefix.md)在指定前缀的条件下把方程压缩到三或四个实未知量。它们不自动推广前十二轮的分类。
- 离线查询页支持前十二轮。102 组邻格情形可查到 10 的 100 次方倍，给出末轮候选分配。仅在已复算的首峰附近展示成功率。页面计算、输入及事件逻辑经过程序测试，未在浏览器中目视核验。表格导入时，请将高精度列和大整数列按文本读取。
- 随包的十二卷 [PDF](analytic.pdf) 和 [TeX 源文件](analytic.tex)已补回第 4 章式（5）排版遗漏的因子 Z−u+uc。[原始推导](capacity-analytic-quadratic.md)与复算程序已包含该因子，结果未变。

## 本地复算

使用 Python 3.11 或更新版本、python-flint 0.9.0，保留断言。可选 Node.js 用于测试离线页操作。依赖已安装时运行第一条，使用本机已有依赖目录时运行第二条。

~~~text
python -B -X utf8 verify.py
python -B -X utf8 verify.py --flint-dir D:/ai/paper/.research-deps
~~~

默认检查文件清单、[交互逻辑](verify_turn_html.py)、[递推](verify_turn_prefix.py)、[变号判据和边界链](verify_turn_shape.py)、[五轮邻格](verify_turn_five.py)、[保证正确的边界](verify_parity_first.py)及[五至十二轮的奇偶次序](verify_turn_high.py)。最多四个并发任务，完整检查需数分钟或更长。追加 --quick 可跳过最后一项，追加 --previous 可加跑第十三卷配套检查。上述检查没有涵盖全部历史卷的每一处论证。

依赖库与本机字体需另行提供。重排 [TeX 源文件](turn.tex)时请指定本地中文字体 localcn.ttc 和 localbd.ttc。直接阅读 PDF 无需另装字体。
