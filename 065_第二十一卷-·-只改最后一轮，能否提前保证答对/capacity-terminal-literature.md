# 并行部分搜索的轮数节省与现有结果

2026 年 12 月 29 日。RuoyuLiu，依据[固定比例的轮数计划](plan-capacity-terminal.md)。本地研究对照稿，尚未独立同行复核。页码按链接中的 PDF 从第一页起算。

## 1. 哪些结论已有来源

考虑唯一标记，\(N=Kn\) 个地址分成 \(K\) 个等长块。每轮可同时调用至多 \(m\) 个标准位查询，允许任意辅助空间、相干闲置和轮间操作。只需报对标记所在块。记 \(P_T\) 为至多 \(T\) 轮的最优最坏输入成功率，\(T_A\) 为达到固定 \(A\in(0,1]\) 的最少轮数。关注 \(K\to\infty\)、\(\rho=m/n>0\) 固定、\(T\) 与 \(\sqrt K\) 同阶的情形。先固定整数 \(m,n\)，也可问将二者同时放大是否改变结果。

**检索结论。** 在本次核对的原文中，尚未见作者明确求出这一模型对任意固定非整数 \(\rho\) 的普遍最优加性节省量。以下三类结果已很接近，必须分别对照。

- Ito 与 Mori 的信道分组判别定理允许任意自适应控制。代入本模型便有一般角度界，还可用任意较短轮数的最优值给更长轮数作界。第 2 节写出推导。
- 单槽查询的部分搜索已有具体节省常数。Korepin 优化了 GRK 参数，Zhang 等人研究全局与局部算子的切换。Senge 的预印本更给出一般单槽算法的下界。重要差别在于块长增长的极限及估计的余项。
- 用多个处理器分别运行搜索、拼接地址片段，或计入扩散算子的门深度，都有相关研究。它们与同时访问同一黑箱、最后只需报出一个块的最坏分支轮数有不同的可行集或目标。

检索覆盖 arXiv 摘要与全文、期刊记录及 Hexagon 预印本，主要用 partial quantum search、GRK、parallel quantum queries、oracle discrimination、block search 等公开术语，并回查主要原文。这是有范围的检索结论，不能据此认定优先权。

## 2. 任意相干策略已经有怎样的角度界

### 2.1 原定理及模型

Ryo Ito、Ryuhei Mori 的[信道判别论文](https://arxiv.org/abs/2107.03948)第 3 页定义 6 至 8 允许按先验选取未知信道，经过多轮自适应使用后，报告包含该信道的一个集合。每轮间允许一般量子信道，最后使用一般测量。该文[第 5 页定理 3](https://arxiv.org/pdf/2107.03948#page=5)给出以参考信道和 Bures 角表示的误差下界，且可从较短查询数的最优误差出发。第 6 至 7 页第 V.B 节的应用研究找出任一标记元素。下面把定理用于分块输出和多槽输入，推导由本稿给出。

### 2.2 代入本模型

令
\[
   a_T=\arcsin\sqrt{P_T},\qquad
   \omega=\arcsin(1/\sqrt K),\qquad
   \beta=2\arcsin\sqrt{m/N},\qquad 1\le m\le N/2 .
\]
未知信道的标号取标记地址 \(x\)，先验均匀，允许的输出集合取 \(K\) 个块。块置换及块内置换在地址上可迁。把算法的地址先随机置换，最后逆置换块名，能把均匀平均成功率变成逐输入相同的成功率，故最优均匀平均值等于 \(P_T\)。回答寄存器可放在位翻转的正本征态，实现闲置和补齐轮数。

把一整轮视作一个信道，酉为 \(O_x^{\otimes m}=I-2E_x\)。在地址基与各回答位的正负本征基中，\(E_x\) 指示负本征位上出现奇数次的地址 \(x\)。每个基向量上至多 \(m\) 个地址有此性质，故
\[
                    \sum_x E_x\preceq mI .
\]
在定理 3 取参考信道为恒等信道。对任意含辅助寄存器的单位向量 \(\psi\)，平均保真度满足
\[
 \frac1N\sum_x\left|\langle\psi,(O_x^{\otimes m}\otimes I)\psi\rangle\right|
       \ge 1-\frac{2m}N.
\]
把 \(m\) 个不同地址的有序元组作均匀叠加且回答位均取负本征态，可以取等。故定理中的单步角为 \(\arccos(1-2m/N)=\beta\)。误差角 \(\arccos\sqrt{1-P_t}\) 正是 \(a_t\)。代入得到
\[
 \boxed{\qquad a_T\le \min\{\pi/2,\ a_t+(T-t)\beta\}\qquad(0\le t\le T). \qquad} \tag{1}
\]
当第二项大于 \(\pi/2\) 时直接用平凡界，其余范围才调用原定理。这里 \(t\) 表示一个独立的较短搜索问题的轮数，无需假设长算法的前 \(t\) 轮自身已经最优。

因此 \(a_t-t\beta\) 随 \(t\) 非增，且 \(a_0=\omega\)。记 \(\lambda=\arcsin\sqrt A\)，取 \(1/K<A\)，得
\[
 T_A\ge\left\lceil\frac{\lambda-\omega}{\beta}\right\rceil,\qquad
 \frac{\lambda-\omega}{\beta}
   =\frac{\lambda\sqrt K}{2\sqrt\rho}-\frac1{2\sqrt\rho}
       +O_{A,\rho}(K^{-1/2}). \tag{2}
\]
对于块数趋于无穷的任意固定 \(t\)，(2) 保证最终 \(T_A\ge t\)，且 (1) 给出
\[
  T_A\ge t+\frac{\lambda-a_t}{\beta}
       =\frac{\lambda\sqrt K}{2\sqrt\rho}
        -\frac{\sqrt{K P_t}-2t\sqrt\rho}{2\sqrt\rho}
        +O_{A,\rho,t}(K^{-1/2}). \tag{3}
\]
最后一步用了 \(a_t\le\omega+t\beta=O_{\rho,t}(K^{-1/2})\)。仅有这些单边界还需要匹配构造，才能确定最优节省。

### 2.3 用一轮作进一步比较

以下是 (1) 与本地[三层读出](capacity-many.md)合用的推论。记 \(w=\{\rho\}(1-\{\rho\})\)。任意首轮变号分配的块比例 \(x_i\) 满足 \(y=\sum_i x_i\le\rho\)。在全体均匀层与块间零和层上的质量满足
\[
 u_0=(1-2y/K)^2\ge(1-2\rho/K)^2,\qquad
 u_1=\frac4K\left(\sum_i x_i^2-\frac{y^2}K\right)
                  \le\frac4K(\rho-w).
\]
固定总量时填满尽可能多的块使平方和最大，且 \(\lfloor y\rfloor+\{y\}^2\) 非减。上述不等式对扇区混合仍成立。满槽集中分配达到第一界，第二界只差 \(4\rho^2/K^2\)。将两界用于读出式
\(1-(\cos\omega\sqrt{u_0}-\sin\omega\sqrt{u_1})^2\)，其中括号在 \(K\) 充分大时为正，得到
\[
             KP_1=1+4\rho+4\sqrt{\rho-w}+O_\rho(K^{-1}).
\]
于是 (3) 在 \(t=1\) 时，节省量分子 \(\sqrt{K P_1}-2\sqrt\rho\) 趋于
\[
                 \sqrt{1+4\rho+4\sqrt{\rho-w}}-2\sqrt\rho .
\]
非整数 \(\rho\) 时此值严格小于 1，故 (2) 单独给出的实数端点还可提高。这里的展开对相同 \(\rho\) 的合法网格一致，尚不能据此判定所有接近整数的端点。

## 3. 部分搜索的直接先行工作

下面用 \(b\) 表示论文中的每块地址数，即本稿的 \(n\)。原文中有些 \(m,n\) 表示的是比特数。

**问题与早期一般下界。** Lov K. Grover、Jaikumar Radhakrishnan 的 [Is partial quantum search of a database any easier?](https://arxiv.org/pdf/quant-ph/0407122#page=3) 第 3 页定理 1 假设 \(N\) 远大于 \(K\)。对固定 \(K\)，若成功率至少 \(1-O(N^{-1/4})\)、查询数至多 \((\pi/4)(1-d_K)\sqrt N\)，则 \(d_K\le1/\sqrt K\)。这是对一般串行算法的约束，也给出相应量级的算法。定理把 \(K\) 固定，不能直接换成固定块长、块数增长的加性常数。

**优化单槽的全局与局部迭代。** Vladimir Korepin 的 [Optimization of Partial Search](https://arxiv.org/pdf/quant-ph/0503238#page=3) 第 3 至 4 页式 (15) 至 (17)、(20)、(23) 先令 \(b\to\infty\)，把两段迭代数写为
\[
   j_1\simeq\frac{\pi}{4}\sqrt N-\eta_K\sqrt b,\qquad
   j_2\simeq\alpha_K\sqrt b .
\]
优化后 \(c_*(K)=\eta_K-\alpha_K\)，再令 \(K\to\infty\) 有 \(c_*(K)\to\sqrt3/2-\pi/6\)。原文总数是 \(j_1+j_2+1\)。大块极限下可忽略的末步与迭代取整，在 \(b\) 固定时正处于要研究的尺度。局部扩散同时作用于所有块，仍只用一次地址查询。

**相位校正与整数轮数。** Byung-Soo Choi、Thomas A. Walker、Samuel L. Braunstein 的 [Sure success partial search](https://arxiv.org/pdf/quant-ph/0603136#page=3) 第 3 至 4 页式 (15)、(18)、(21) 至 (24) 给末次全局迭代引入两相位，提出整数迭代数的数值选法。该文报告在 \(Kb\le10^6\) 的数值范围内有 \(K=b=2\) 例外。引用时需区分相位条件、数值覆盖和标准位查询的实现成本。任意标记相位若经计算、转相位、反计算实现，需要单独核算黑箱调用。

**允许何种控制。** Kun Zhang、Kang-Yuan Chen、Xiao-Hui Wang、Vladimir Korepin 的 [Asymptotic optimality of Grover–Radhakrishnan–Korepin algorithm](https://arxiv.org/pdf/2604.15886#page=7) 第 6 至 7 页式 (3.1) 至 (3.3) 将控制限定为两种生成元之间的分段常值切换，取 \(N,b\to\infty\)。[第 19 至 20 页定理 6.3、6.4 与随后的说明](https://arxiv.org/pdf/2604.15886#page=19)讨论该连续问题中的正则正常极值轨道，并明确保留 \(O(1)\) 的离散奇偶修正。由此不能推出任意辅助空间和任意并行查询轮之间的控制都归约为这种切换。

**一般单槽策略已有新的公开下界。** Sebastian Senge 的 [The optimal saving constant of quantum partial search，Hexagon 预印本 v2](https://hexagonmath.org/2612.04929v2) 给出一般串行算法的下界。平台记录标明主要文本本次核对了 v2 摘要和版本记录、[v1 正文第 3 至 5 页](https://hexagonmath.org/pdf/2612.04929v1#page=3)以及[第 15 页定理 5](https://hexagonmath.org/pdf/2612.04929v1#page=15)。版本记录称主要定理未变，v2 正文未能直接读取。这里使用 Hexagon 的编号，不能将相同数字当作 arXiv 编号。

该文允许任意工作空间和轮间酉，单次黑箱为 \(I-2E_x\)，对不同地址要求 \(E_x E_y=0\)。第 5 页定理 1(a) 的零错误角界与 (2) 在 \(m=1,A=1\) 时相同。定理 5 对每个 \(N=Kb\) 的零错误算法给出
\[
 T\ge\frac{(\pi/4)\sqrt K-c_*(K)}{\arcsin(1/\sqrt b)}
 \ge \frac\pi4\sqrt N-c_*(K)\sqrt b-\frac\pi4\frac K{\sqrt N}.
\]
它也处理小平均误差。固定 \(K\) 增大 \(b\) 时，最后的误差项趋零。固定 \(b\) 增大 \(K\) 时，该误差项为 \((\pi/4)\sqrt{K/b}\)，而且第一项分母 \(\arcsin(1/\sqrt b)>1/\sqrt b\)，故该控制界不足以确定固定块长的加性节省。对 \(m\ge2\)，在同一查询基向量上两个不同地址都可出现奇数次，故一轮的负号投影未必两两正交。直接把 \(b\) 换成 \(n/m\) 还需新的论证。

## 4. 公开文献中的几种并行模式

**同一黑箱的并行访问。** Christof Zalka 在 [Grover's quantum searching algorithm is optimal](https://arxiv.org/pdf/quant-ph/9711070#page=8) 第 8 至 10 页第 4 节式 (23) 至 (26) 允许向 \(S\) 个相同黑箱输入纠缠态，研究定位完整标记地址的时间，给出 \(\sqrt S\) 的加速尺度。输出完整地址是更强要求，因此完整搜索的下界不能直接作为分块搜索的下界。Stacey Jeffery、Frédéric Magniez、Ronald de Wolf 在 [Optimal parallel quantum query algorithms](https://arxiv.org/pdf/1309.6116#page=4) 第 4 页给出允许闲置及免费中间计算的并行查询模型。第 5 页定理 2 给布尔函数有界错误并行查询复杂度的 \(\Theta\) 级刻画，第 6 页讨论 OR 的 \(\sqrt{N/m}\) 尺度。这种精度不足以确定加性常数。

**只用一批并行调用。** Xiaodi Wu、Runyao Duan 的 [Exact Quantum Search by Parallel Unitary Discrimination Schemes](https://arxiv.org/pdf/0709.3627#page=3) 第 3 页第 II 节比较 \(f_i^{\otimes t}|\psi\rangle\) 的两两正交性。\(t\) 计同一批中的副本数，要求精确区分各地址。这里没有多轮间的控制。

**多个处理器拼接完整地址。** Yan-Bo Jiang、Xiao-Hui Wang、Kun Zhang、Vladimir Korepin 的 [Asymptotic bounds on quantum partial search algorithm and its applications to parallel search](https://arxiv.org/pdf/2603.01462#page=6) 采用修订版。第 6 至 7 页定理 1、式 (33)、(39) 在 GRK 形式的优化假设及 \(b,K\gg1\) 下，令 \(k_{\rm tot}=1+\alpha\sqrt N\)，得到成功率展开
\[
   \sin^2(2\alpha)+\epsilon\gamma\sin(4\alpha)
                 +O(\gamma^2)+O(b^{-1/2}),
   \quad \sin\gamma=1/\sqrt K,\quad \epsilon\simeq0.6849 .
\]
固定 \(b\) 时最后的余项不能分辨 \(K^{-1/2}\) 级修正。在 \(\alpha=\pi/4\) 时，显式的一阶修正也为零，不能用这一概率展开作零错误整数判定。

该文[第 8 至 11 页第 V 节](https://arxiv.org/pdf/2603.01462#page=8)定义 5 至 7、9 讨论子库划分、独立重复、拼接不同处理器所得的地址片段及混合验证。式 (54)、(64) 和定理 8、10 比较相应的期望迭代数。拼接方案最终要求恢复完整地址，混合方案另有经典验证，无法据此给任意相干并行分块算法作最坏轮数下界。

同一作者组的 [Circuit-depth optimization of quantum partial-search algorithms](https://arxiv.org/pdf/2609.28147#page=1) 第 3 页式 (15) 在 GRK 族内将概率展开的余项写为 \(O(K^{-1})+O(N^{-1/2})\)。固定 \(b\) 时第二项与 \(K^{-1/2}\) 仍同阶。第 4 页第 III.A 节改用期望电路深度，计入全局与局部扩散的不同代价，引用时需另列资源模型。

## 5. “节省几轮”要说明相对哪个基准

以下由 (2) 和本地[多块稿第 2 节定理 2](capacity-many.md)直接推出，供后续比较使用。

1. **整块比例。** 若 \(\rho\) 为正整数，每轮选满 \(\rho\) 个块，块内零和质量恒为零。多块稿的两侧界相等，在饱和前最优成功率为 \(\sin^2(\omega+T\beta)\)，达到 \(\omega+T\beta\ge\pi/2\) 后可保证答对。因此 (2) 的向上取整在此情形精确。对非整数比例，单凭 (1) 不能证明角界可达。
2. **完整地址基准。** 将同一个数据库看成 \(N\) 个单元素块，比例为整数 \(m\)，上项给出
\[
     T_A^{\rm full}=
       \left\lceil\frac{\lambda-\arcsin(1/\sqrt N)}{\beta}\right\rceil
       \quad(A>1/N).
\]
因此，若比较对象是找完整地址，取整前应在主项 \(\lambda\sqrt K/(2\sqrt\rho)\) 中先减去 \(1/(2\sqrt m)+O_{A,\rho}(K^{-1/2})\)。即使 \(m/n\) 不变，这一项也可能随放大倍数改变。两个整数轮数的差要分别取整后再相减。
3. **分组模拟。** 若 \(m\mid n\)，每块可拆成 \(n/m\) 组，每组 \(m\) 个地址。借助唯一标记承诺和回答位相位回踢，一轮可实现“所选组是否含标记”的相位查询。它给出一种可行方案。一般并行算法还允许每个扇区自行选择跨组、跨块的地址，故仅从这个构造得不到相反方向的不可能性证明。
4. **精度。** \(0<A<1\) 时，在目标附近偏移常数轮会造成 \(K^{-1/2}\) 级成功率变化。\(A=1\) 时相应的角度差仍为 \(K^{-1/2}\) 级，但平方后的错误率可仅为 \(K^{-1}\) 级。趋近于一与逐输入保证正确需分别判定。[多块稿第 1 节](capacity-many.md)的首项修正要求 \(T=o(\sqrt K)\)，此处只能调用该稿的有限规模界。

本卷[轮数常数项定理](capacity-terminal.md)选择全局转到 \(\lambda\) 作为基准。上式 (1) 提供上界，而证明足够紧的下界还要把末轮构造匹配到合法前缀。
