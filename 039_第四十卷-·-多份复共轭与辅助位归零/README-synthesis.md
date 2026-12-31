# 第三十九卷 · 未知量子门的清洁反演和复共轭

2026 年 12 月 30 日 UTC。RuoyuLiu，仅限本地审阅，未经外部同行评审或硬件验证。

## 从哪里开始

- [中文稿](synthesis.pdf)分九章给出两个最优次数、一般反演上界、有理概率和有理等距综合、Deutsch–Jozsa 承诺问题的精确查询公式。固定门均允许使用任意有限次，只计对相应未知对象的原样调用。
- [英文研究稿](invert.pdf)单独展开七次反演的上下界。所需 LaTeX 正文已全部放进 [invert.tex](invert.tex)。随附的 synthesis-invert-body.tex 是写作阶段的正文片段。
- [交互页](synthesis.html)离线比较两种旋转单独与共同加入的效果。
- [五次下界](capacity-synthesis-five.md)、[七次构造](capacity-synthesis-seven.md)和[复共轭下界](capacity-synthesis-minors.md)均可直接读。其他卷旧稿中提出的条件或未决点以本卷注明的更强结果为准。

单比特的七次最优以基础四门、固定顺序、酉电路、辅助位全部回零为前提。辅助位仍可携带未知门信息时不能套用这一结论。多比特逆门只有上界。多比特复共轭有精确最优次数。不要把查询次数解释为局域门总数或运行时间。英文稿的条件版扩充定理只用正文里的自足证明，任意有限扩充的推广另依赖中文版。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 102 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 6 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，另做过七种浏览器宽度检查。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-rotation.md)
