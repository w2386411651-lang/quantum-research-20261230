# 不等长分拆的停止时间比较 · 文献和可转用的界

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[文献核对计划](plan-unequal-three-references.md)及[逐时比较计划](plan-unequal-three-stop.md)。本地理论稿，待独立复核。

**核心区别。** 等长块的固定次数、允许报错和零错误期望这三类最优首项已有专文研究。不等长块也已有依赖最大块的下界。[本卷定理](capacity-three-stop.md)把分拆之间的比较做到每次停止时，因而能把几类等分结果同时用到一整类不等分问题上。以下先交代前人做到了哪里，再写出具体推论和限制。

## 1. 核对的模型和资料

全文只计标准位查询，每次一个槽，恰好有一个标记，目标是输出含标记的块。允许相干闲置、中途测量及按测量结果停止。只要某条运行分支执行了查询，就在该分支计一次。若无特别说明，输入平均按地址等权，因而各块权重与块长成正比。

- Grover 与 Radhakrishnan 的[第 5 页 §2.2](https://arxiv.org/pdf/quant-ph/0407122#page=5)给出 \(N\) 个地址分成 \(k\) 个等长块的部分搜索问题。该条件关系到块与块之间能否靠随机置换互换。
- Marlon Moenius 的 [*Optimal query complexity of partial search with a fixed number of blocks*](https://doi.org/10.5281/zenodo.25436454) 下称 M。页码和编号以本地保存的 2026 年 12 月 33 页[正文](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf)为准，下文附相应公开链接。M [第 4 页 §2.1](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=4)的等分问题取 \(N=kn\)，\(k,n\ge2\)。M [第 28 页 §8 第 5 项](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=28)指出不等长问题的现有限制，包括推论 6.3 只用到最大块、命题 2.2 依赖等长。该条没有提出任意主序关系下单调的具体猜想。
- Sebastian Senge 的 [The optimal saving constant of quantum partial search 第 1 版第 1–2 页](https://hexagonmath.org/pdf/2612.04929v1#page=2)下称 S。S 讨论事先规定总次数的等分问题，给出精确搜索及小平均误差的有限下界。[版本记录](https://hexagonmath.org/2612.04929v1)标明第 2 版保留了定理。
- 对“期望次数”至少要区分两种相近说法。Jiang、Wang、Zhang 和 Korepin 的[第 3–5 页和第 7 页定理 4](https://arxiv.org/pdf/2603.01462#page=7)涉及单次成本除以成功概率的重试指标及 GRK 族优化。要使失败重试成为零错误算法，还需说明何时能知道失败以及怎样计入验证。Belovs 和 Yolcu 的[第 12 页定义 4.1](https://arxiv.org/pdf/2301.02003#page=12)将各次送入预言机的态的平方范数相加，容许相干旁路。本卷的停止时间直接数已经执行的查询，与 M 第 5 节口径一致。

这里核对的是所列原文。M 用本地正文核读，[作者的形式化证明仓库](https://github.com/doubleMcyber/query-complexity-lean)用于核对论文标识与证明范围，未重新运行其全部补充证明、区间证书或 Lean 工程。下面对外部定理的转用均以所引结论成立为前提。

## 2. 哪些部分已有，哪些依赖本卷

**不等长块已有的界。** 设最长块为 \(r\)，\(\phi=\arccos\sqrt{r/N}\)，\(\omega=2\arcsin(1/\sqrt N)\)。M [第 21 页推论 6.3 及第 32 页附录 C 结尾](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=21)已经证明
\[
  T\ge\frac{\phi-\arcsin\sqrt\epsilon}{\omega},\qquad
  \mathbb E_{\rm av}\tau\ge\frac{\pi/4+1/2-r/N}{\omega}.
\]
前式要求各分支查询至多 \(T\) 次，平均成功率至少 \(1-\epsilon\)。后式只针对零错误且 \(r\le N/2\)，并且[附录推导](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=32)直接给出均匀输入下的期望下界。若实际 \(r\) 远小于某个比较块长，保留这两条界与后述新推论取最大值有用。

**等分的操作和终态。** M [第 5–6 页命题 2.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=5)把等分的精确查询归结为均匀、块间和块内三层质量的演化。M [第 20 页引理 6.1、命题 6.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=20)还给出三层质量 \(p_0,p_1,p_2\) 的最佳读出式
\[
 S_k(p)=p_2+\frac{(\sqrt{p_0}+\sqrt{(k-1)p_1})^2}{k}.
\]
在等分标签空间里，任意 Gram 矩阵的平均成功率都受这个式子上界控制，置换不变时可以逐输入取到。若总质量为停止事件概率，按齐次性可直接给出答对且停止的联合概率界。M [第 15–16 页命题 5.1、5.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=15)已为等分的零错误随机停止写出动态规划和对偶下界。允许移除的停止质量满足 \(p_1=(k-1)p_0\)，正是 \(S_k(p)=\sum_i p_i\) 的条件。等分内部可以随机重标号，把输入平均分布实现为每个输入上的分布，见 M [第 31 页 G3](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=31)。

**跨分拆的步骤。** [第二十六卷](capacity-access-transfer.md)已经用投影构造证明了固定最坏次数、零错误的双向长度比较，包括虚拟等分。若新旧块不能整块合并，单靠等分内部随机重标号没有给出所需变换。[逐时比较第 2 至 4 节](capacity-three-stop.md)保留各区均值的联合 Gram，以及每区另外两层的质量。对停止事件和继续查询的部分，这些数据可相加。对每次读出，即使旧块不等长，也通过正确输出分量控制上式的误差，再在新块上构造读出。这是后续同时比较报错和停止时间所需的环节。

更确切地，第 \(g\) 区共有 \(S_g\) 个地址。若某个整数 \(k_g\ge1\) 使旧区内最长块 \(\le S_g/k_g\le\) 新区内最短块，则对各区同时比较。令
\[
 h_{g,t}=\Pr_{\rm av,g}(\tau=t),\qquad
 c_{g,t}=\Pr_{\rm av,g}(\tau=t,\ {\rm ok}).
\]
同一个新算法在第 \(g\) 区每个输入上都满足 \(h'_t=h_{g,t}\)、\(c'_t\ge c_{g,t}\)。所有时刻 \(t\ge0\) 同时成立。所报区号也能随停止时刻一起匹配。区内平均后各区可以按任意概率加权。比较本身允许 \(S_g/k_g\) 非整数，下面直接套用真实等分文献时则保留整除条件。

对任意一组停止时刻 \(A\)，只要 \(\sum_{t\in A}h_{g,t}>0\)，新算法在该事件上的条件成功率至少是
\[
 \frac{\sum_{t\in A}c_{g,t}}{\sum_{t\in A}h_{g,t}}.
\]
这里先给原输入均匀抽样，再按停止事件筛选。若逐输入先取条件概率再取算术平均，会改变权重。本结论也没有承诺同时胜过每个原输入。若原算法逐输入在有定义时都满足同一个条件成功率下界，乘以各自停止概率再求和，就能保留这个共同下界。

## 3. 从等分转用三类最优首项

取单区 \(S=N\)，固定整数 \(k\ge2\)，以下令 \(k\mid N,\ N\ge2k\)。设 \(\mathcal P\) 的最长块 \(r\le N/k\)。记 \(T_{\epsilon,\rm av}(\mathcal P)\) 为平均成功率至少 \(1-\epsilon\) 时所需的最小统一查询上限，\(E_{\rm av}(\mathcal P)\) 为零错误的均匀输入期望次数下确界。下标 \(k\) 表示 \(k\) 等分。这两个成本在等分时与要求逐输入保证或取最坏输入期望的值相同。由第 2 节先逐算法比较，再取下确界，得到
\[
 T_{\epsilon,\rm av}(\mathcal P)\ge T_{\epsilon,k},\qquad
 E_{\rm av}(\mathcal P)\ge E_k .
\]
第一条包括 \(\epsilon=0\)。第二条用 \(\Pr(\tau=t)\) 全部分布相同及原算法从不答错。等分本身是允许的分拆，所以两式分别给出该类分拆中可实现的最小成本，换成最坏输入指标也成立。若改为最短块 \(\ge N/k\)，从等分向该分拆转移，等分就是这一类中两种指标的最大值。固定 \(N\) 时无需假设数值最优算法一定达到期望的下确界。

这给出三类随 \(N\) 变化的统一下界。设每个 \(N\) 可独立选择 \(\mathcal P_N\)，只要求满足最长块条件，原块数可以变化。

| 要求 | 该成本除以 \(\sqrt N\) 的下极限至少为 | 等分所依据的结果 |
|---|---|---|
| 零错误或 \(\epsilon_N\to0\) 的统一查询上限 | \(V_k\) | M [第 8 页定理 3.1](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=8)、[第 21 页定理 6.4](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=21) |
| 固定 \(0<\epsilon<1-1/k\) 的统一查询上限 | \(V_k(\epsilon)\) | M [第 22–23 页命题 6.6、定理 6.7](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=22) |
| 零错误的期望次数 | \(J_k\) | M [第 16–17 页定义 5.4、定理 5.5、5.7](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=16) |

表中三条对等分均取等，指各自的极限。第一行可写为
\[
 V_k=\frac\pi4+\frac{\alpha_k-\eta_k}{\sqrt k},\qquad
 \alpha_k=\tfrac12\arccos\frac{k-2}{2(k-1)},\qquad
 \eta_k=\frac{\sqrt k}{2}\arcsin\sqrt{\frac{3k-4}{k(k-1)}} .
\]
第二行在 \(\epsilon\downarrow0\) 时为 \(V_k-\sqrt\epsilon/2+O_k(\epsilon)\)。这是固定误差的极限常数再取小误差展开，不能据此给随 \(N\) 缩小的误差任意代入并声称有限次数精度。第三行是连续停止问题的值，\(J_2=V_2\)，对 \(k\ge3\) 有 \(J_k<V_k\)。例如 M [第 18–19 页定理 5.8 及计算说明](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=18)报告 \(0.585296\le J_3\le0.585368\)，正文说明有两项附加条件采用浮点比较。这里若援引该区间，对最长块至多 \(N/3\) 的分拆能取来的是左端的渐近下界。该表中另列的数值拟合及 M 第 5.11 猜想均未作为定理使用。

## 4. 有限总长下能用哪些公式

**保证正确的统一上限。** M [第 24 页定理 7.3](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=24)与 S [第 2 页定理 5 的陈述](https://hexagonmath.org/pdf/2612.04929v1#page=2)分别给出等分的两条有限下界。因此只要 \(r\le N/k\)，就有
\[
 Q(\mathcal P)\ \ge\
 \left\lceil\frac{\sqrt k\,V_k}{\arcsin\sqrt{k/N}}\right\rceil
 \ \ge\ \left\lceil V_k\sqrt{N-k}\right\rceil .
\]
这里 S 的 \(\tau_*(k)\) 即 \(V_k\)，第二个不等号源于
\(\arcsin x\le x/\sqrt{1-x^2}\)。例如 \(N=30,\ \mathcal P=(8,8,8,6)\)，可取 \(k=3\)。最大块角度界向上取整只到 3，等分比较给出至少 4。旧块无论如何整块合并都得不到一个长度为 10 的块。

**方向相反的例子。** M [第 26 页定理 7.7](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=26)给三等分、四等分的上界。按该定理，若 \(3\mid N\)、\(N\ge6\) 且最短块至少 \(N/3\)，则 \(Q(\mathcal P)\le \lceil V_3\sqrt N\rceil\)。若 \(4\mid N\)、\(N\ge20\) 且最短块至少 \(N/4\)，则 \(Q(\mathcal P)\le\lceil V_4\sqrt N+0.1134/\sqrt N\rceil\)。只有最长块条件时不能按这个方向转用。以上固定次数零错误推论已经可以从第二十六卷导出。

**两等分的显式结果。** 令 \(N\) 为偶数且 \(N\ge4\)，\(\beta=\arcsin\sqrt{2/N}\)，\(t_0=\lfloor\pi/(4\beta)\rfloor\)。M [第 13 页定理 4.1](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=13)、[第 16 页定理 5.3](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=16)、[第 23 页定理 6.8](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=23)给出两等分的准确值。于是对每个最长块不超过一半的分拆，
\[
 T_{\epsilon,\rm av}(\mathcal P)
 \ge\left\lceil\frac{\arccos\sqrt{2\epsilon}}{2\beta}\right\rceil
 \quad (0\le\epsilon<1/2),\qquad
 E_{\rm av}(\mathcal P)\ge
 t_0+\frac{\cos(2\beta t_0)}{\sin(2\beta)} .
\]
这两个下界分别在两等分达到。奇数 \(N\) 的固定次数零错误比较另见[主序与严格下界](capacity-three-major.md)，此处没有借用不存在的真实两等分。M 中定理 5.3、6.8 的详细证明分别有正文提纲和补充材料，本文按其定理陈述引用。

## 5. 给允许报错、可提前停止的算法一个联合约束

仍设 \(r\le N/k\)，记 \(P^*_{T,k}\) 为等分时至多查询 \(T\) 次的最大平均成功率，可用 M 命题 6.2 求得。在不等分的某个随机停止算法上取
\[
 H_T=\Pr_{\rm av}(\tau\le T),\qquad
 C_T=\Pr_{\rm av}(\tau\le T,\ {\rm ok}).
\]
先把整个算法转为等分算法。到 \(T\) 次时保留已经作答的分支，其余分支强制在 \(k\) 个块中均匀猜测。后者的成功率恰为 \(1/k\)，无须知道条件输入分布。由此
\[
 \boxed{\quad C_T+\frac{1-H_T}{k}\le P^*_{T,k}.\quad}
\]
若此前停止者的条件成功率至少 \(s>1/k\)，就有 \(H_T\le(P^*_{T,k}-1/k)/(s-1/k)\)。对零错误取 \(s=1\)。特别地，\(k=2,\ 2T\beta<\pi/2\) 时，M 定理 6.8 及 \(T=0\) 的直接猜测给出
\[
       2C_T-H_T\le\sin^2(2T\beta),\qquad
       H_T\le\sin^2(2T\beta)\quad\text{（零错误时）}.
\]
这是每个截止时刻的必要条件。逐时分别优化可能需要不同算法，故将这些尾概率下界求和未必等于最优期望。反过来，仅知道期望最优值也没有给出全部逐时约束。

**边界。** 本次核对的公开资料中，未找到同时给出上述跨分拆、允许报错、逐停止时刻并适用多区的比较定理。该检索不足以证明优先权。本卷也没有由此求出全部不等长分拆的准确代价、一般主序猜想、允许任意错误时的最优停止策略或多槽并行版本。对等分 \(k\ge3\)，M [第 28 页 §8](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=28)所列的 \(J_k\) 闭式、有限次数下所有误差的准确值等问题，不能靠转用现有界直接解决。
