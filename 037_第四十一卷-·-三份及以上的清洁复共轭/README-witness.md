# 第三十七卷 · 有限门集上精确量子查询的可实现性

RuoyuLiu，2026 年 12 月 30 日 UTC。本地研究稿，未经独立同行评审或真机验证。

[46 页中文稿](witness.pdf) · [离线交互](witness.html) · [可判定性证明](capacity-witness-decision.md) · [局部判定附录](capacity-witness-local.md)

## 先按问题选择入口

- [一次查询的偏函数](capacity-witness-function.md)给出多项式时间判据。[小表程序](verify_witness_function.py)采用穷举方式复核，没有实现多项式时间线性规划。
- 若已给定所有层的内积矩阵，可用[固定见证程序](verify_witness_maximal.py)中的 decide(inputs, layers, outputs) 直接判定。用整数或标准库 Fraction 输入，禁止浮点数。返回的生成行按统一奇数模数表示，需要同时保留各矩阵的有理支撑。
- 对三位以内任意关系，可用[分类程序](verify_witness_small.py)中的 classify(allowed)。参数是从输入比特串到合法标签列表的字典。
- [两位输入的反例](capacity-witness-extension.md)只含整数线性要求，却把一项概率精确锁定为根号二除以 512。使用给出的额外单比特旋转可一次满足。Clifford 加 T 与四门在有理线性任务下始终等价。
- 有限轮、任意大有限工作空间的判定定理在第 6 和 7 章。没有给出多项式时间界或实现通用求解器。第 10 章的复门编译器验证还可单独加 --full-local 逐门重放。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 90 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 8 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，未在浏览器目视验收。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-alignment.md)
