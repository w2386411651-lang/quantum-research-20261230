# 代数门表与两次精确查询的文献定位

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[检索计划](plan-unequal-rotation-literature.md)。本地研究稿，未发布。

## 1. 需要比对的两个命题

**在这次核对的论文中，未找到同时给出任意有限代数扩充门表的充要条件和完整布尔立方上两次关系查询分离的定理。** 最接近正向模拟的是 Tupker 的全实数域与 CM 域模拟。最接近查询次数的是 Ye、Yang、Huang 与 Li 对两次精确查询所能计算的布尔函数的研究。两条线索分别覆盖了本地论证的重要部分。检索结果不能确立优先权。

为避免把不同的“精确”直接等同，以下比较固定 \(D=\mathbb Z[1/2]\) 和基础门表 \(\mathcal G=\{X,\mathrm{CX},\mathrm{CCX},H\otimes H\}\)。只增添有限个固定代数酉门。允许零初始化的有限辅助位、计算基测量和有限经典控制，计标准位查询的最坏次数。没有免费外部资源态，原生受控门要另列。

* [一般分类稿第 1、4 至 7 节](capacity-rotation-general.md)将每一门展平为 \((u_i)\)，检查 \(B_{ij}=\operatorname{Re}(u_i\overline{u_j})\) 是否整于 \(D\)，以及每个数域嵌入下 \(B\) 是否实对称半正定。稿中主张，两项检查均通过等价于所有有限关系的精确查询次数保持不变，也等价于任意预算下能实现的有限组有理仿射概率测试的联合符号模式保持不变。任一检查失败时，存在允许全部输入的关系，扩充门表恰需两次，四门至少三次。每个输入可以有多个合法标签。
* [最早预算稿第 1 至 5 节](capacity-rotation-stages.md)允许规定整张输出概率表上有限多个有理仿射式的联合符号。令 \(A=D[B_{ij}^U]\)，生成元取遍全部新增门。若 \(A\cap\mathbb Q\ne D\)，最早分离预算为零。否则，嵌入检查失败时为一。若嵌入检查通过而整性失败，则为二。两项均通过则永不分离。**这张分段表的任务允许指定概率条件。** 单纯的合法标签关系在零查询时只需检查有无共同合法标签。

以上是待复核的本地命题。下文引用的公开论文各自支持其所述的背景结论。

## 2. 最直接的正向先例

**全实数域与 CM 域。** Quinten Tupker 的 2026 年预印本 [Unitary RQL Equals RQL，第 3.4 节定理 3.5](https://arxiv.org/pdf/2610.06231#page=17) 允许给每个门分别乘整体相位后进入同一固定 CM 域。另要求门表能用常数个可归零辅助位精确实现标准门表 \(\Gamma=\{H,T,\mathrm{CNOT}\}\) 的每个门，允许整体相位。结论是
\[
\mathrm{RQL}_{G}=\mathrm{RQUL}_{G}=\mathrm{RQUL}_{\Gamma}.
\]
新增门不必自带逆门、共轭门或受控版。这里保留多项式时间、对数空间和否实例严格零接受概率。

其中[引理 3.6 与式 (17)](https://arxiv.org/pdf/2610.06231#page=18)的重合最实质。对次数 \(d\) 的固定全实数域或 CM 域，以有理正交门模拟，接受概率变成
\[
\widetilde p=d^{-1}\sum_{\sigma}p_\sigma,\qquad
p=0\ \Longrightarrow\ \widetilde p=0,\qquad \widetilde p\ge p/d.
\]
按嵌入平均、通过正权保持零值以及处理逐门整体相位，已有明确先例。[本地模拟稿第 2、3 节](capacity-witness-extension.md)另需在有限自由 \(D\) 模上实现取值于 \(D\) 的正权泛函，使物理嵌入权重任意接近一，并让每次位查询直接作用于数据。等权平均一般不能保证所有非零有理仿射式保持原符号。例如从零态依次施 Hadamard、\(T\)、Hadamard 后，测零概率 \(p=(2+\sqrt 2)/4\) 满足 \(p-3/4>0\)，等权共轭平均后变为 \(1/2-3/4<0\)。

一个具体差别是，有理正交门 \((I_3-2J_3/3)\oplus 1\) 作用于首个基态，测到该基态的概率为 \(1/9\)，其中 \(J_3\) 为全一阵。四门的有限电路概率都属于 \(D\)。因此，即使已经得到有理正交模拟，仍需处理奇分母，才能把这一步用于四门的精确概率任务。

**催化嵌入。** Amy、Crawford、Glaudell、Macasieb、Mendelson 和 Ross 的 [Catalytic Embeddings of Quantum Circuits，定理 2](https://arxiv.org/pdf/2305.07720#page=18) 在其规定的数环假设下，以自同构和投影分解描述线性催化嵌入的结构。[第 21 页](https://arxiv.org/pdf/2305.07720#page=21)具体讨论 \(D[\omega]\to D[\mathrm i]\to D\) 的复合。利用扩域的不同共轭分量编码电路已有系统论述。直接套用催化结论时还要说明所需催化态怎样从零态获得。本地模拟允许忽略编码寄存器，要求保留给定有限组概率测试，无需把物理嵌入的任意振幅原样读出。

**同一四门与完美完备性。** Dorian Rudolph 的 [Towards a universal gateset for QMA₁，v2 定理 3.4、命题 3.5](https://arxiv.org/pdf/2411.02681v2#page=11) 将矩阵元都在 \(\mathbb Q(\zeta_{2^k})\) 中的有限门表 \(G\) 上的 \(\mathrm{BQP}_1\) 包含到同一四门模型的 \(\mathrm{BQP}_1\)，并单独说明任一固定分圆域中取值的有限门表无法合成全部有理单比特酉门。[引理 3.16](https://arxiv.org/pdf/2411.02681v2#page=16)和[定理 3.4 的证明](https://arxiv.org/pdf/2411.02681v2#page=17)给出从分圆域到有理正交矩阵的编码及后续转换。Grewal 与 Rudolph 的 2026 年预印本 [QMA has perfect completeness，定理 1.1 与推论 1.2](https://arxiv.org/pdf/2609.13032#page=2) 也直接使用这四门，证明其完美完备验证器可覆盖 QMA。这里应区分允许证明态的验证、单侧误差判定和无证明态的双侧零错关系求解。前两者的类包含不提供每个任务逐次查询的等价性。

## 3. 两次查询、关系与算术限制

**一次和两次查询。** Xu 与 Qiu 的 [Partial Boolean functions with exact quantum 1-query complexity，定理 1](https://arxiv.org/pdf/2007.10924#page=3) 给出非恒定部分布尔函数的一次查询非负权重判据。Ye、Yang 与 Huang 的 [Characterization of exact two-query quantum algorithms，2024 年，摘要](https://doi.org/10.1016/j.ic.2024.105166) 研究总布尔函数的两次查询分类。Yaqiao Li 的 2026 年预印本 [Two exact quantum queries use at most six variables，v2 第 2 页定理 1.1 及其前文](https://arxiv.org/pdf/2610.34079v2#page=2) 说明此前分类所依赖的四变量数值前提，并独立证明至多两次精确查询可计算的总布尔函数至多依赖六个变量。

本地两次查询构造用许多独立输入符号，输出允许多个合法标签。若把每行任挑一个合法标签固定下来，原电路仍可能报告别的合法标签。即使再将标签映成一位，也必须先证明同一输入上会出现的标签都映到同一个值。因此不能把本地的关系分离直接改称总布尔函数分离，也不与六变量上界冲突。

**关系任务与标准下界。** Belovs 的 [Variations on Quantum Adversary，第 6 节定义 31](https://arxiv.org/pdf/1504.06943#page=19) 明确给出关系求值模型，[定理 32 与式 (22)](https://arxiv.org/pdf/1504.06943#page=20)给出精确求值的对手法下界。Beals 等的 [Quantum Lower Bounds by Polynomials，引理 4.1、4.2](https://arxiv.org/pdf/quant-ph/9802049#page=4) 分别界定振幅次数至多 \(T\)、事件概率次数至多 \(2T\)。这些工具对本地构造同样适用。由于扩充门表已给出两次算法，对全部酉门都有效的下界不可能单独推出四门至少三次。

**Gram 矩阵的限度。** Montanaro、Jozsa 与 Mitchison 的 [On exact quantum query complexity，定理 4 与引理 5](https://arxiv.org/pdf/1111.0475#page=6) 重述 Barnum、Saks 和 Szegedy 的半正定规划判据，并用相同 Gram 矩阵恢复酉变换。2026 年 Xu、Zhang、Wu、Xue 与 Liu 在[五位对称函数论文的定理 1.1](https://arxiv.org/pdf/2610.24518#page=3)、[引理 2.1](https://arxiv.org/pdf/2610.24518#page=5)和[引理 2.3](https://arxiv.org/pdf/2610.24518#page=7)中以 Gram 递推和有理对偶证书排除三次精确查询。Xu、Xue、Zhang 与 Wu 的 [Estimating Exact Quantum Query Complexity，主定理 2.1](https://arxiv.org/pdf/2612.09507#page=3) 研究显式带标签输入表的精确查询次数区间。下界证明可用有理数复核，和要求可行电路的每个振幅属于 \(D\)，是两个不同条件。

本地论证需额外核查的是[一般分类稿式 (2) 与第 6、7 节](capacity-rotation-general.md)。先从禁止输出的零点确定有理二次振幅空间，再证明末次查询分块及输出标签分块的两个投影保持同一坐标行模。压缩算子 \(PQP\) 一方面作用成数域对偶上的乘法，另一方面与物理正收缩的限制相似。前一部分连同行模给出整性，后一部分限制共轭值。上列通用查询文献没有替本地稿证明这两步。

## 4. 相邻结果与可引用的边界

| 研究问题 | 原文定位与结论 | 对本地命题的限制 |
|---|---|---|
| 四门精确合成 | Amy、Glaudell 与 Ross，[定理 5.5、推论 5.6](https://arxiv.org/pdf/1908.06076#page=10)，四门精确实现的酉矩阵恰为元素在 \(D\) 中者，一个辅助位足够。 | 基础门表的矩阵级刻画属于已知结果。关系任务只要求输出合法，允许换算法。 |
| 分圆门表合成 | Deaconu，2026 年预印本 [An Arithmetic Characterization of Clifford-Cyclotomic Circuits，定理 1.2](https://arxiv.org/pdf/2612.11384#page=3)，在规定的素数维和阶数范围内刻画一个干净辅助位下的精确实现。 | 刻画指定酉矩阵的可实现性与比较两种门表所需的最少查询次数各有不同量词。 |
| 精确振幅求值 | Liu 与 Meng，2026 年预印本 [A Dichotomy for Exact Quantum Circuit Amplitudes，定理 1.1](https://arxiv.org/pdf/2611.22899#page=3)，给出对固定门表的经典精确振幅求值二分。 | 输入是待求值的电路。本地问题固定任务，问是否存在另一电路满足相同的有限测试。 |
| EQP 与统一性 | Nishimura 与 Ozawa，[定理 3.5、推论 3.6](https://arxiv.org/pdf/quant-ph/0511117#page=8)，比较具有多项式时间可计算振幅的量子图灵机和有限生成的一致电路族。de Beaudrap，[命题 2](https://arxiv.org/pdf/1509.07789#page=5)，给出 \(\mathrm{EQP}\subseteq\mathrm{LPWPP}\)。 | 跨模型等价、计数类上界均未逐对比较指定门表的查询预算。本地有限任务结论也不提供多项式时间的一致模拟。 |
| 相对化分离 | Oral 与 Podder，2026 年预印本 [EQP ⊆ IP Does Not Relativize，定理 1.1](https://arxiv.org/pdf/2611.12746#page=3)，构造递归布尔预言机，使某个一元语言属于相对化 EQP 而不属于相对化 IP 或 PH，量子算法至多三次相位查询。 | 分离的是计算类，原文给出的三次上界针对该语言。 |
| 模环量子模型 | de Beaudrap，[On computation with ‘probabilities’ modulo k，定理 1](https://arxiv.org/pdf/1405.7381#page=3)，对素数幂 \(k\) 在模环上联系酉、可逆电路与 \(\mathrm{Mod}_k\mathrm P\)。 | 本地始终使用通常的实概率。环约束来自电路坐标，模素数运算只参与算术判据。 |

## 5. 检索范围与尚待查证之处

检索覆盖公开网页索引、arXiv 标题摘要与论文正文，并沿相关论文参考文献回查。主题词包括 exact quantum query complexity、two-query、evaluation of relation、gate-set independence、EQP、exact synthesis、dyadic、totally real、CM field、catalytic embedding、perfect completeness 和 computation over rings。2026 年预印本按核对时的版本和 PDF 页码引用。Ye 等 2024 年论文的公开摘要与 Li 文中的前提说明分别引用。

在已核对原文中，仍需另找先例的具体内容是从**每个门的二次乘积矩阵**得到必要条件，把失败情形统一转为**只规定合法标签的两次查询关系**，以及在更宽的有理仿射测试下分出 **\(0,1,2,\infty\)** 四种最早预算。另需留意以状态转换、零点支撑或系数环表述而不使用上述关键词的研究。未检出同一定理并不能排除这些方向的等价表述，也不能替代对本地证明的独立复核。
