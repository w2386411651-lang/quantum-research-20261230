# 一次查询的代数次数与工作空间

2026 年 12 月 30 日 UTC。RuoyuLiu，只在本地准备，供独立复核。

先读[中文合订稿](radicals.pdf)或打开[离线交互页](radicals.html)。模型中恰有一个标记，按地址均匀平均。最多使用一次标准位查询，允许拒答，但一旦报告块号就必须正确。

- [首例与最小规模](capacity-abstain-average.md)与[次数上界表](capacity-abstain-records.md)给出达到不同代数次数所需的最少地址数。[一般证明](capacity-abstain-growth.md)在固定小侧时给出次数增长的密度一定理。对特定输入不能用密度代替核验。
- [固定门集](capacity-abstain-gates.md)讨论精确实现。允许的门参数与近似门数是不同问题。
- [输入](capacity-abstain-input.md)、[整套电路](capacity-abstain-space.md)及[实电路](capacity-abstain-real.md)证明工作位如何改变最小数域。若最优概率的代数次数为 d 且 d 大于一，复振幅无工作位或实振幅加一个工作位的答案均为 2d。对于 24 个地址的分拆 (18,3,2,1)，只许实振幅且不给工作位时为 112，给一个工作位后为 14。
- [基础优化](capacity-abstain-one.md)在前卷。全包保留前卷推导与验证依赖。后续出现的“前章”等指各章引用的相应文章。

七地址例完整核验了 14 维实电路。大例的复算验证数域、符号、秩和局部存在条件，未逐个输出完整酉矩阵。程序不验证文献优先权。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 59 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 5 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，未在浏览器目视验收。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-abstain.md)
