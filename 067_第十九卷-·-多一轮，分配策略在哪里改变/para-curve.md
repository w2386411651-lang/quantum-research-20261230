# 并行量子分块搜索的整条成功率曲线

2026 年 12 月 29 日。RuoyuLiu，依据[有限并行计划](plan-parallel-exact.md)。在下述范围内，主定理包含块数整除槽数的全部规模及满足比例条件的更多规模。仅作本地理论稿。

## 1. 记号和范围

把 \(N=Kn\) 个地址分为 \(K\) 个等长块，恰有一个标记，任务是输出标记所在的块。一轮最多同时调用 \(m\) 个标准位查询，允许重叠地址、叠加、任意已知操作以及轮间自适应。\(P_T\) 是最多 \(T\) 轮的最优最坏输入成功率。随机重标块与块内地址使这个值也等于最优均匀平均成功率。本文参照[双块公式](parallel.md)和[整块并行公式](para-global.md)，取
\[
 K\ge3,\quad 1\le m<n,\quad
 k=K-1,\quad \rho=m/n,\quad L=N/m,\quad M=\sqrt{L-K},
\]
\[
 \delta=2\arcsin\sqrt\rho,\qquad
 \theta=\arcsin(1/\sqrt L),\quad a=\sqrt{k/K},\quad c=(K-2)/K .
\]
\(L\) 无需为整数。对角度 \(\phi\) 定义
\[
 A(\phi)=c+(1-c)\cos\phi,\quad C(\phi)=c-(1+c)\cos\phi,\quad
 B(\phi)=2\sin\phi/\sqrt K.
\]
记 \(\phi_c=\arccos[c/(1+c)]\)。取唯一正整数 \(\ell\) 使
\[
 (\ell-\tfrac12)\delta < \arccos\!\big(\cos\phi_c\cos(\delta/2)\big)
 \le(\ell+\tfrac12)\delta . \tag{1}
\]
简记 \(\phi_0=\ell\delta,\ A_0=A(\phi_0),\ B_0=B(\phi_0),\ C_0=C(\phi_0)\)，并令
\[
 W=\sqrt{B_0^2+C_0^2/k},\quad
 H_*=\frac{C_0^2}{kW^2},\qquad
 H_-=\frac{j(K-j)}{m(N-m)},\quad j=m\bmod K .
\]

**定理。** 写 \([z]_+=\max(z,0),\ G=\lceil(\pi/2-\theta)/(2\theta)\rceil\)。对所有块数、块长和槽数满足上述范围的情形，
\[
 P_T=1-a^2[A(T\delta)]_+^2 \quad(0\le T\le\ell),\qquad
 P_T=1\quad(T\ge G).
\]
对 \(\ell<T<G\)，置 \(t=T-\ell,\ \alpha=2t\theta\)。则
\[
 \boxed{\quad P_T\ \le\ 1-a^2[A_0\cos\alpha-W\sin\alpha]_+^2 .\quad}\tag{2}
\]
若 \(H_-\le H_*\)，(2) 对每个 \(T\) 取等。特别地，\(K\mid m\) 时得到整条曲线，**不需要 \(m\mid n\)**。只要满足比例条件，最佳算法可先做 \(t\) 轮全局搜索，再做 \(\ell\) 轮单块扇区旋转。第一段内的并行分配按同一比例混合。若要求零错误，在末差非正时允许与闲置路径相干组合。

上界还可写为 \(1-[\cos(\chi+\alpha)]_+^2\)，其中 \(\chi=\arccos(aA_0)\)。这是因为 \(A^2+C^2/k+B^2=K/k\)。一旦比例条件成立，晚段在饱和前的读出角每轮增加 \(2\theta\)。若 \(H_->H_*\) 且方括号内未截断的值非负，(2) 严格不等。即使在两轮时，这个限制也可能实际起作用，见[两轮稿](para-example.md)。

**已有工作。** [Moenius 补充材料 S.2](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf#page=3)讨论单块扇区与并行分组。[并行轮数稿](parallel.md)给出一般扇区的连续插值以及早段的精确式。本稿使用有限对偶核条件和三层反射。新增的自由度是全局段保持最快速度时，可以调整剩余两层的比例。最大和最小比例由槽的整数分配决定，最有利的中间比例则由局部后缀的角度决定。

## 2. 选定最后的轮数

有 \(0<\ell\delta<\pi\) 且 \((\ell-1)\delta<\phi_c\)。事实上 (1) 中的反余弦严格小于 \(\pi/2\)，大于 \(\delta/2\)，并且小于 \(\phi_c+\delta/2\)，最后一步由余弦和角公式得到。故
\[
 \cos(\phi_0+\delta/2)\le\cos\phi_c\cos(\delta/2)
 <\cos(\phi_0-\delta/2) .
\]
左边即使角度超过 \(\pi\) 仍成立，因为 \(\phi_0+\delta/2<3\pi/2\)。用 \(\tan(\delta/2)=\sqrt K/M\) 改写，两式等价于
\[
 -kB_0\le M C_0<kB_0,\qquad
 H_*\le H_+=\frac{k}{L-1}.
 \tag{3}
\]
这里第二个界由第一个推出。还可将右侧余弦条件用在前一角度。对 \(1\le d\le\ell\) 有
\[
 M C((d-1)\delta)+k B((d-1)\delta)<0. \tag{4}
\]
另外 \(\ell\le G\)，因为 \(2\theta\le\delta/\sqrt K\) 且
\(2(\ell-1)\theta<\pi/(2\sqrt K)<\pi/2-\theta\)，末一式在 \(K=3\) 已成立，两边的差随 \(K\) 增大。

## 3. 可以实际执行的搜索

采用[全局段稿](para-global.md)中的三个投影，质量用 \((p^2,k s^2,r^2)\) 表示。全局段后只要 \(\alpha=2t\theta<\pi/2\)，就可得到
\[
 p=\cos\alpha,\qquad k s^2=H\sin^2\alpha,\qquad
 r=\sqrt{1-H}\sin\alpha,\qquad H_-\le H\le H_+ .
\]
这里 \(H\) 为在两种分配间的质量加权平均。一种把查询地址尽量均分，另一种集中。固定这一比例并每轮对所有置换作相干平均即可，具体 Gram 实现和可行区间见该稿。全局搜索取集中分配时 \(s=\sin\alpha/\sqrt{L-1}\)，可一直旋转至 \(t=G\)，此时 \(|p|\le s\)，与闲置混合可全对。这证明饱和部分。

**局部旋转。** 首次使用时 \(s\) 可有符号。由[并行轮数稿第 3 节](parallel.md)，只选集中到一个块里的满槽扇区，可以在一个三维基上反射。对
\(f=(p,-\sqrt k\,s,r)^\top\) 反射，法向量为 \(e=(1,\sqrt k,M)^\top/\sqrt L\)，再把输出的第二和第三项变号，即
\[
 g=2(p-ks+Mr)/L,\qquad
 p^+=p-g,\quad s^+=s+g,\quad r^+=Mg-r .\tag{5}
\]
坐标符号只用于实现相应的 Gram 分解。这个操作保持 \(p+s\)，使 \(((p-ks)/\sqrt K,r)\) 转过角 \(\delta\)。剩余总角为 \(\phi\) 时，最终坐标满足
\[
 v=p_f-s_f=A p+C s-B r,\qquad
 r_f=r\cos\phi+(p-ks)\sin\phi/\sqrt K. \tag{6}
\]
先保留 \(H_*\) 作为目标，即
\[
 p=\cos\alpha,\quad
 s=-\frac{C_0}{kW}\sin\alpha,\quad r=\frac{B_0}{W}\sin\alpha .\tag{7}
\]
这给出 (2) 中的差值。即使比例目标在实际范围之外，仍可用这个单位向量构造对偶上界。\(T\le\ell\) 时直接从 \((1,0,0)\) 做 \(T\) 轮 (5)，此时 \(v=A(T\delta)\)。

在 (7) 中，\(|s|\le\sin\alpha/\sqrt{L-1}\) 由 (3) 得到。因 \(T<G\) 故 \(p+s>0\)，局部旋转始终保留此和。若 \(v\le0\)，末端 \(p_f^2-s_f^2\le0\)，可与全程闲置作相干直和，调到末端两项平方相等。这时可零错误读出。若 \(v>0\)，下文证明末端两项均正，最优读出达到 \(1-a^2 v^2\)。这些可实现性陈述使用 (7) 时要求 \(H_*\) 可达。

## 4. 局部旋转的符号和势

先在 \(v>0\) 时证明上界，第 6 节再处理临界等号。\(T=0\) 无查询可用，\(P_0=1/K\)。先看 \(\ell<T<G\)，从 (7) 旋转到终点。因为 \(v>0\)，有 \(A_0>0\)。由 \(C+2\cos\phi=A\)，
\[
 r_f=\frac{\sin\phi_0}{\sqrt K}
       \left(p+\frac{A_0\sin\alpha}{W}\right)>0 .
\]
在总角小于 \(\pi\) 的旋转中，第三坐标在中途是两端值的正系数线性组合，故 \(r>0\) 始终成立。以已转角为自变量时，\(p'=-r/\sqrt K,\ s'=r/\sqrt K\)。所以 \(p\) 降到 \(p_f=(p+s+v)/2>0\)，而 \(s\) 严格增加。暂时还不知道首次旋转后 \(s^+\) 的符号。

令 \(D=(D_0,D_1,D_2)\) 表示三层势的系数。对剩余角 \(\phi\) 取
\[
 D_0=A/p,\qquad D_1=C/(k s),\qquad D_2=-B/r .\tag{8}
\]
在 (7) 处使用 \(D_1=D_2=-W/\sin\alpha\)，即使 \(s=0\) 也如此约定。此后只在正 \(s\) 处使用分式。将 (8) 当对角矩阵时，
\(Df=(A,-C/\sqrt k,-B)^\top\)。
若 \(R=I-2ee^\top,\ f'=Rf=(p^+,-\sqrt k\,s^+,-r^+)^\top\)，下一点权重写作 \(D^+\)，则
\[
 Df=R D^+ f' .
\]
这是由保持最终线性函数 (6) 和正交旋转立即得到的关系。即使尚未确定 \(s^+\) 正性，也可先将 \(D^+ f'\) 解释为 \((A^+,-C^+/\sqrt k,B^+)^\top\)，上标加表示在 \(\phi-\delta\) 取值。

**第一步。** 设
\[
 \eta=\frac{2(A-C-MB)}{L g}.
\]
这里 \(g>0\) 由 \(p\) 严格下降给出。对任一局部整步，因 \(\delta\le\phi<\pi\)，
\[
 A-C-MB=\frac{2\sin(\delta/2-\phi)}{\sin(\delta/2)}<0 .
\]
第二坐标给出
\[
 C^+/k-D_1 s^+=(\eta-D_1)g
   =\frac{2p}{L}(D_0-D_1)>0\tag{9}
\]
其中最后一步只用于 (7)。因 \(C^+<0\) 而 \(D_1<0\)，(9) 同时证明 \(s^+>0\) 和 \(D_1^+>D_1\)。该步以后所有 \(s\) 都为正。

**单调性。** 在 (8) 定义的整段，\(D_0\) 递增，因 \(p\) 递减且 \(A\) 为正并递增。对已转角求导，
\[
 D_2'=\frac{2r_f}{\sqrt K\,r^2}>0,\qquad
 D_1'=\frac{r}{\sqrt K\,s}(D_2-D_1)\qquad(s>0). \tag{10}
\]
第一式由 \(r_f=r\cos\phi+r'\sin\phi\) 得到。由 \(D^+f'=R D f\) 在第二、三坐标上的关系，(7) 的首步有
\[
 (D_1^+-D_1)s^+=(\eta-D_1)g,\qquad
 (D_2^+-D_2)r^+=(\eta-D_2)Mg .
\]
此时 \(s^+-r^+/M=s+r/M\ge0\)，所以 \(D_2^+\ge D_1^+\)。接着由 (10)，差值 \(D_2-D_1\) 满足具有正源项的线性微分方程，保持非负。因此每个网格步均有 \(D_i^+\ge D_i\)。

**纯局部的起点。** 若 \(1\le T\le\ell\)，首轮满槽集中给 \(p=1-2/L,\ s=2/L,\ r=2M/L\)。此后旋转角 \((T-1)\delta\) 小于 \(\phi_c\)。因为从初态算有 \(r_f=\sin(T\delta)/\sqrt K>0\)，全部正性均成立。首轮结束时由 (4) 有 \(D_1\le D_2\)，再用 (10) 可知以后每步势都逐项非减。

## 5. 从三维旋转到任意并行扇区

现在检查 (8) 对没有采用 (5) 的算法也给出下界。写 \(\Delta_i=D_i^+-D_i\)，沿用[两轮稿第 4 节](para-example.md)的配方判据。令
\[
 b_i=\frac{(D_i^+-\eta)(\eta-D_i)}{\Delta_i}\quad(\Delta_i>0).
\]
若 \(\Delta_i=0\) 则要有 \(D_i=D_i^+=\eta\)，并令 \(b_i=0\)。由上节的 \(D^+f'=R D f\) 可得
\[
 \Delta_0 p=(D_0^+-\eta)g,\qquad
 -\Delta_1 s=(D_1^+-\eta)g,\qquad
 \Delta_2 r=(D_2^+-\eta)Mg .
\]
这也检查了零增量情形。于是
\[
 b_0=(\eta p-A)/g,\qquad b_1=(C/k-\eta s)/g,\qquad
 b_2=(\eta r+B)/(Mg).
\]
有 \(b_0+k b_1+M^2 b_2=0\)。因为 \(A+C/k=(K-2)/k\)，
\[
 b_1-b_0=\frac{(K-2)/k-\eta(p+s)}g>0 .
\]
又由 (10) 及 \((D_2^+-D_2)r^+=(\eta-D_2)Mg\)，有 \(b_2>0\)。只要 \(s\ge0\)，就有 \(D_1^+\le\eta\)，从而 \(b_1\le0\)。唯一需要允许负 \(s\) 的是 (7) 的第一步，此时
\[
 b_2-b_1=(\eta-D_2)(r/M+s)/g\ge0 .
\]
事实上 (3) 的严格一侧排除了 \(s=-r/M\)，所以无论哪一种情形，\(b_0<b_1<b_2\)。

具体地，令 \(\Pi_i\) 为三层投影，\(P_S\) 为一次查询所翻相的输入标签的投影，\(R_S=I-2P_S\)，写 \(y=P_Sw\)。对任意向量 \(w\)，将 \(D,D^+\) 解释为 \(\sum_i D_i\Pi_i,\sum_i D_i^+\Pi_i\)。配方给出
\[
 \begin{aligned}
 \langle w,(R_S D^+ R_S-D)w\rangle
 &=\sum_{\Delta_i>0}\Delta_i
 \left\|\Pi_i w-\frac{2(D_i^+-\eta)}{\Delta_i}\Pi_i y\right\|^2
 +4\sum_i b_i\|\Pi_i y\|^2\\
 &\ge 4(b_0+k b_1+M^2 b_2)\|y\|^2/L=0 .
 \end{aligned}\tag{11}
\]
最后一步用了 \(\|\Pi_0 y\|^2\le\|y\|^2/L\) 及 \(\|(\Pi_0+\Pi_1)y\|^2\le \rho\|y\|^2\)。这两条由 Cauchy–Schwarz 和每个扇区至多有 \(m\) 个变号地址直接得到。对各扇区 Gram 的秩一项求和，势值在每一完整轮非减。

## 6. 什么时候真实算法能达到上界

以 \(x_i\) 表示任意算法当前各层质量。若 \(1\le T\le\ell\)，首轮后势有 \(D_0>D_2\ge D_1\)。首轮用满槽集中同时最小化 \(x_0\)、最大化 \(x_1\)，故也最小化势
\(D_2+(D_0-D_2)x_0+(D_1-D_2)x_1\)。若 \(T>\ell\)，在完成 \(t\) 轮全局的比较时刻，任意算法有 \(x_0\ge\cos^2\alpha\)，而 (7) 满足 \(D_0>D_1=D_2\)。故任何算法此时的势值均不小于 (7) 给出的值。

此后使用 (11) 逐轮比较。用于给出比较值的三维旋转每步取等，且最后的 \(D=(1/p_f,-1/(k s_f),0)\)。所以任意算法末端的 \(\tilde p=\sqrt{x_0},\ \tilde s=\sqrt{x_1/k}\) 满足
\[
 \frac{\tilde p^2}{p_f}-\frac{\tilde s^2}{s_f}\ge v,\qquad
 (\tilde p-\tilde s)^2-
 v\left(\frac{\tilde p^2}{p_f}-\frac{\tilde s^2}{s_f}\right)
 =\left(\sqrt{\frac{s_f}{p_f}}\tilde p-
       \sqrt{\frac{p_f}{s_f}}\tilde s\right)^2 .
\]
这迫使末端差值绝对值至少为 \(v\)。由[原文引理 6.1 和命题 6.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=19)的读出界和可达性，上界成立。若 \(H_-\le H_*\)，则 (3) 和第 3 节实现 (7)，故得到全部预算的精确式。

**严格性。** 对 \(\ell<T<G\) 且 \(A_0\cos\alpha-W\sin\alpha\ge0\)，比例条件还是必要的。先补充等号边界。在 \(v=0\) 时，由 \(p+s>0\) 得 \(p_f=s_f>0\)，其余正性和 (11) 的证明不变。若算法达到成功率一，必有 \(\tilde p=\tilde s\)，于是末端势恰为零。若 \(v>0\) 且达到上界，从上面的平方恒等式也知末端势必须取等。所以从全局比较时刻到终点，每一步势都必须取等。

这要求 \(x_0=\cos^2\alpha\)。在它之后的第一步，三个 \(\Delta_i\) 均严格为正，且 (11) 中 \(b_0<b_1<b_2\)。每个非零的秩一项 \(w\) 必有 \(y\ne0\)，否则平方项迫使 \(w=0\)。上述两条投影界必须同时取等。第一条要求 \(|S|=m\) 和 \(y\) 在 \(S\) 上为常数，第二条又要求这 \(m\) 个地址全部在同一块。故 \(y\) 的三层长度之比为 \(1:\sqrt k:M\)。由 (11) 的平方项和它上方的三条增量等式，\(w\) 的三层长度之比必为 \(p:\sqrt k\,|s|:r\)，正是 (7) 的长度比。对所有秩一项求和，得到 \(x_1/(1-x_0)=H_*\)。[全局段取等定理](para-global.md)要求此比值至少为 \(H_-\)。固定轮数的可行 Gram 及终点测量分解有界且闭，因而最优值可取到。若比例条件失败，则 (2) 严格不等。

上述必要性未覆盖 \(v<0\)。该处 (2) 等于一，其他分配也可能做到零错误。即使 (2) 严格，实际最优值仍可按[全局段稿的支撑函数递推](para-global.md)求解。这里未给出这个区域通用的闭式。
