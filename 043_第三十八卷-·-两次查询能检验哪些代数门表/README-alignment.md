# 为什么 30 个地址要查五次

2026 年 12 月 30 日 UTC。本地研究第三十六卷，RuoyuLiu，未经独立同行复核或硬件验证，未上传或投稿。建议先读[31 页中文研究稿](alignment.pdf)和[11 页英文短稿](exactdj.pdf)，可打开[离线交互页](alignment.html)。

## 主要结论

1. [精确查询数](capacity-alignment-length.md)针对任意偶数个地址的常值与平衡判定。四种固定门和标准 Clifford 加 T 的精确查询代价，恰是最大奇素数幂因子，无奇因子时取一。即使允许任意初态也有下界。[三十地址电路](capacity-alignment-thirty.md)展示两种具体的五查询实现。
2. [两层计数](capacity-alignment-quarter.md)证明四分之一和四分之三两层在任意整数模数下的精确单侧次数，附上已有上界和有限域结论的文献定位。[门集层级](capacity-alignment-oracle.md)构造同一可计算预言机下的精确语言类和模计数类对照。没有推出非相对化分离。
3. [读出分母](capacity-alignment-boolean.md)、[十五位](capacity-alignment-boolean-check.md)、[七位](capacity-alignment-compact.md)和[四位关系](capacity-alignment-relation.md)处理更细的困难。即使查询前后的内积证书和最终概率都可由二进有理数给出，精确读出仍可能需要额外分母。七位的最小性仅对文中限制的偏布尔函数成立。

严格区分查询数和普通门数。有限算例只用于检查构造，未确认学术优先权。中文和英文的主证明分别选用全集合及半区子集构造，两者均达到同一查询上界。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 81 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 7 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，未在浏览器目视验收。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-dyadic.md)
