# 怎样让零误判经得起舍入

2026 年 12 月 30 日 UTC。本地研究第三十五卷，RuoyuLiu，未经独立同行复核或硬件验证，未上传或投稿。

先读 [22 页中文稿](dyadic.pdf)。可离线打开[交互页](dyadic.html)。[七地址算例](capacity-dyadic-example.md)和[坐标门序列](dyadic-gates.txt)给出一次查询实例。序列按时间排列，共 1152 行。O 代表唯一一次位查询，Z、X、H 分别代表单坐标翻号、两坐标交换和四坐标 Hadamard。这里用坐标操作数计费，不等于物理芯片的门数。

[逼近定理](capacity-dyadic-preserve.md)对任意有限布尔承诺和固定查询预算，允许额外拒答，把每个非拒答概率逐项从下方逼近，精确保留零点。第 9 节说明只取得输出概率的带界近似已经足够，经典搜索可能很慢。[收缩综合](capacity-dyadic-contraction.md)给出实现及临时空间界。[下界](capacity-dyadic-lower.md)给出有限代数门集上的最优量级与适用范围。

另附上卷相关的[九页英文研究稿](fields.pdf)与其复算文件。两项工作的区别在于，一个考察固定门集上的逼近，一个考察精确实现时电路系数的扩域次数。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 73 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 4 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，未在浏览器目视验收。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-fibers.md)
