# 两轮内保证找到标记块，每轮至少需要多少个查询槽？

2026 年 12 月 29 日。RuoyuLiu。具体人工贡献和全文审阅待确认。仅供本地研究，本轮未对外发布。尚未经过独立同行复核，未确认首创性，未进行量子硬件实验。

## 直接查一个块长

双击[离线查询页](capacity.html)，浏览器需支持大整数 BigInt。页面可单独使用，无须联网。题设限定为 11 个等长块、唯一标记、最多两轮标准位查询，要求对每个标记位置都能保证答对所在块。输入的是一个块内的位置数，输出的是**每一轮**同时需要的最少查询槽数。查询范围是 1 至 10 的 1000 次方，含两个端点。

[42 页研究稿](capacity.pdf)第一页给出首个例外。在例外处，按连续模型的临界比例上取整仍然少了一个槽。可以先在网页看首例，再对比相邻两个块长。计算时必须使用足够多的数位，直接复制论文里的短小数会给出错误答案。

也可用[查询程序](capacity_lookup.py)，只需同目录的[整数表](capacity-census.json)。结果里的 n 是块长，slots 是每轮最少槽数，extra 是相对上取整多出的槽数。

```text
python -B capacity_lookup.py 213 38669629832973598183262668231985341368556
python -B capacity_lookup.py "10^1000"
python -B capacity_lookup.py --exceptions --json
```

第一行两例的每轮答案分别是 230 和 41755918398242682256154882879076134603102。第三行列出全部 24 个例外，长整数存成字符串，便于精确复制。

## 证明与范围

- [一般门槛](capacity-threshold.md)与[显式有限界](capacity-finite.md)允许任意固定块数、轮数和非平凡成功率目标。块长足够大时，连续下界上取整至多还需要再加一个槽。
- [窄槽及一轮](capacity-narrow.md)证明保证答对时的一些更强结论。七块三轮时，在所有正整数中恰有块长 3 需要多一个槽。可运行 `python -B verify_capacity_narrow.py 7 3 3`。
- 对十一块两轮，[临界点](capacity-eleven.md)和[首例](capacity-first.md)确定了第一次需要额外查询槽的位置。[代数次数](capacity-eleven-degree.md)证明连续临界比例的代数次数为 42，结合一般门槛可知例外密度为零。
- [任意块长](capacity-grid.md)给出两种相邻末轮分配和精确判据。按输入位长的平方计的理论上界包含实代数消元。查询程序只实现了有限范围的认证整数表。例外是否有无穷多个仍未解决。
- [千位范围普查](capacity-census.md)用 1979 段相邻分数覆盖全部分母，筛出 52 个候选，逐一给出可行构造或不可行证书并验证加一可行。其中 24 个需要再多一个槽。[交叉检验](test_capacity_table.py)另外应用相位公式，使用相同的临界根和候选清单。

## 解压后复算

建议用 Python 3.11 或更新版本，保留断言。以下命令均可离线运行。第一行检查文件清单并复核本卷程序，第二行可单独重建和逐项核对 52 个候选，第三行核对网页。如已安装 Node.js，第三行会直接执行网页中的计算与复制逻辑。

```text
python -B verify.py
python -B verify_capacity_census.py
python -B test_capacity_html.py
```

[上卷说明](README-uniform.md)保留原包的使用说明，其中原先的 verify.py 在此包内改名为 verify_uniform_all.py。更早各卷的复算入口如下。各卷正文分别为[全尺度判定](uniform.pdf)、[等比例放大](scaling.pdf)、[宽槽](wide.pdf)、[曲线补全](complete.pdf)及[基础理论](rounds.pdf)。早期未决项请结合后续结论阅读。

```text
python -B verify_uniform_all.py
python -B verify_scaling_all.py
python -B verify_wide_all.py
python -B verify_narrow.py
python -B verify_previous.py
```

包内附有原研究计划、证明、计算程序和 [TeX 源文件](capacity.tex)。阅读 PDF 无须另外安装字体。若要重新排版，在副本中将 localcn.ttc 和 localbd.ttc 替换为本机的中文常规、粗体字库，再用支持 XeTeX 的工具排版。包内不附字库。
