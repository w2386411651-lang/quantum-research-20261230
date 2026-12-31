# 三次查询的边界与停止时间 · 第三十卷

2026 年 12 月 30 日 UTC。RuoyuLiu，本地研究稿，未对外发布。尚待独立同行复核、文献优先权调查及作者贡献确认。无真机测试。

[24 页中文稿](three.pdf) · [离线计算器](three.html) · [文献与适用范围](capacity-three-references.md)

## 任意分拆能否三次完成

数据库中恰有一个标记。单槽标准位查询，允许访问所有地址，要求保证报告所在块。[第 1 章](capacity-three-small.md)和[第 2 章](capacity-three-large.md)给出任意总长下三次可行的充要条件。总长不超过 33 的 53962 种分拆，以及最大块之外至多 25 个地址的所有分拆，都有精确次数。29 个地址中把分拆 (14,11,2,1,1) 变成 (14,12,1,1,1)，最少次数从四次降为三次。

[第 3 章](capacity-three-major.md)给出最大块不超过一半时的下界及严格余量。[第 4 章](capacity-three-half.md)给出匹配的另一侧比较，并将第 3 章最后一节中的充分大规模限制去掉。同总长下，最大块占比至少一半的任何分拆，其最少查询数不超过最大块至多占一半的任何分拆。一般主序问题仍未解决。

## 若可以提前停止或答错

[第 5 章](capacity-three-stop.md)在每个区满足指定的块长条件时，匹配原算法在区内均匀输入下的停止分布，逐时保证答对且停止的概率不降。[第 6 章](capacity-three-check.md)给出另一种反射证明与有理复算，[第 7 章](capacity-three-references.md)讨论能转用的等分结果及适用范围。

## 复算注意事项

核验三次证书只需标准库，在解压目录分别运行 verify_continuum_example.py、verify_three_large.py 和 verify_three_small.py。静态证书在各核验程序和 three_certificates.py 中。求解器只用于寻找候选，不随包提供。跨半数程序初稿中，异址内积的二次项漏乘 S，首次检查已发现并修正，正文方程不变。第 4 章记录了修正和 159201 组检查。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 40 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 4 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，未在浏览器目视验收。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-continuum.md)
