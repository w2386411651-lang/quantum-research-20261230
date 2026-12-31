# 任意分拆的精确量子部分搜索 · 第二十九卷

2026 年 12 月 30 日 UTC。RuoyuLiu，本地研究稿，未对外发布。尚待独立同行复核、文献优先权调查及作者贡献确认。无真机测试。

[28 页中文稿](continuum.pdf) · [离线交互页](continuum.html) · [问题范围与文献](capacity-continuum-literature.md)

## 最容易复核的结论

在 N 个地址中恰有一个标记，允许查询所有地址，单槽标准位查询，要求保证报告标记所在块。块长不限。把 22 个地址分为 5、4、3、3、3、2、1、1 八块时，最少要四次。将两个长 3 的块改为 4 和 2，最少只要三次。合并两个单点后也成立。

[第 1 章](capacity-continuum-example.md)分类任意规模两次以内可解的情形，确定 N≤22 全部 4507 种分拆的最少查询次数。[独立验证](verify_continuum_example.py)仅需 Python 标准库，含 16 份可行和 27 份排除证书。页面支持逐项查询。超出本卷分类范围只报下界。

## 不限规模的结果

- [第 2 章](capacity-continuum-finite.md)和[第 3 章](capacity-continuum-triangle.md)给出指定次数下的逐步判据，可按相同长度合并。可行和不可行都需要证明，数值求解不收敛不能用来排除算法。
- [第 4 章](capacity-continuum-lower.md)至[第 6 章](capacity-continuum-round.md)用连续最短时间 V 估计精确最优次数 Q。[构造](capacity-continuum-approx.md)包含预备步骤和终端正交。对所有分拆，|Q−V| 为 O(N 的四分之一次方)。固定块数时改善到 O(N 的十分之一次方)。
- [第 7 章](capacity-continuum-limit.md)给出排序占比逐项收敛时的极限值，包含一部分地址分散到无穷多个小块的情形。连续表达式一般仍需优化，不能单靠首项确定相邻两个整数。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 35 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 2 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，未在浏览器目视验收。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-shape.md)
