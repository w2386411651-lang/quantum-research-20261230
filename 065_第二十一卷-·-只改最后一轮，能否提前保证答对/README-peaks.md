# 并行量子分块搜索 · 第十三卷

RuoyuLiu，2026 年 12 月 30 日 UTC。本地研究稿，未经人工同行复核或硬件实验。作者贡献和全文审阅仍待本人确认。由用户自行决定是否发布。

[17 页研究稿](peaks.pdf) · [离线查询](peaks.html) · [全部首峰](grid-first.csv) · [高精度参数](grid-alpha.csv) · [前卷说明](README-analytic.md)

## 阅读

每块 12q 个地址，每轮至多 13q 个并行查询，报出唯一标记所在块。对固定块数和轮数，考察 q 从一个整数增加到下一个时最优成功率的升降。

- [首峰分类](capacity-grid-first.md)给出一至四轮全部正整数块数的第一次下降。17 块两轮时，十九倍开始提高，19289 倍首次达到严格峰值。四轮 50 块时，第一个峰在 63 倍。
- [两邻格定理](capacity-grid-local.md)与首峰分类第 3、4 节把 86 组离散问题的末轮精确压缩至两个候选，任意倍数有效。其余情形由上一卷解决。
- [长期频率](capacity-grid-oscillation.md)说明 86 组各自的严格峰和严格谷都具有相同自然密度。三、四轮的连续点是否无理尚未解决。
- 查询页可单独使用，不联网。点图或切换轮数、块数，在输入框填写正整数倍数，最大为 10 的 100 次方。只对每组首峰附近的三个倍数显示已核验概率，其他倍数仅提供精确候选。页面操作逻辑经过程序测试，未在浏览器中目视复核。
- CSV 保留完整有效数字。若用电子表格打开，应把小数及长整数列按文本导入，避免四舍五入。

## 本地复算

使用 Python 3.11 或更新版本、python-flint 0.9.0，保留断言。可选 Node.js 用于测试离线交互逻辑。已安装依赖时在解压目录运行第一条。使用本机已有依赖目录并复跑十二卷检查时运行第二条。

~~~text
python -B -X utf8 verify.py
python -B -X utf8 verify.py --previous --flint-dir D:/ai/paper/.research-deps
~~~

总程序验证校验清单。随后检查[全部网格](verify_grid_all.py)、[首次下降](verify_grid_first.py)、[高精度表](verify_grid_alpha.py)、[三阶展开](verify_grid_oscillation.py)和[离线页](verify_grid_html.py)。--previous 加跑第十二卷的数学程序，并不代表已复核所有历史卷的全部论证。所有依赖库和本机字体需单独提供。重排 [TeX 源文件](peaks.tex)时请指定本地中文字体 localcn.ttc 和 localbd.ttc。直接阅读 PDF 无需另装字体。
