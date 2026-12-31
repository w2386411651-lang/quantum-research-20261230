# 分块搜索的并行轮次、有限规模下界与双块精确解

2026 年 12 月 29 日。RuoyuLiu，依据[有限规模与并行查询计划](plan-stopping-finite.md)，仅作本地研究。

## 1. 计费方式与结论

把 \(N=Kn\) 个位置分为 \(K\ge2\) 个等长块，每块 \(n\ge1\) 个位置。恰有一个标记，输出其所在块。每轮最多同时作 \(m\) 次标准位查询，\(1\le m\le n\)，所有参数均为整数。允许任意工作空间、已知操作、测量以及轮间自适应控制。轮内各槽同时作用，允许叠加地址、重复地址和闲置。成本按轮数计算。

以 \(E_m^*(N,K)\) 记几乎必然停止且零错误时最坏输入期望轮数的下确界。令

\[
 k=K-1,\qquad s=\sqrt{m/n},\qquad \beta=\arcsin s,\qquad
 \delta_m=\frac{\beta}{\sqrt K}.
\]

记 \(J_K\) 为[连续问题](stopping.pdf#page=3)的最优期望常数，亦即单槽 \(E_1^*(N,K)/\sqrt N\) 在固定 \(K\)、\(n\to\infty\) 时的极限。

**有限下界及误差阶。** 对上述全部参数有

\[
 \boxed{\quad \delta_m E_m^*(N,K)\ \ge\ J_K .\quad} \tag{1}
\]

\(K\ge3\) 时有限规模下严格大于。结合[顺序有限误差界](stopping.pdf#page=27)，对固定 \(K\ge3\)、\(m/n\to0\)，有

\[
 \delta_m E_m^*(N,K)-J_K=\Theta_K(m/n),\qquad
 \sqrt{m/N}\,E_m^*(N,K)=J_K+O_K(m/n). \tag{2}
\]

这里允许 \(m\) 随 \(n\) 增长，无需 \(m\mid n\)。第二种归一化的误差符号不能从第一式直接推出。第 4 节还给出第一式的正下界系数。

**双块的精确值。** 对 \(K=2\)，若 \(2m\ge n\)，则 \(E_m^*(2n,2)=1\)。若 \(2m\le n\)，置 \(\omega=2\beta,\ L=\lfloor\pi/(2\omega)\rfloor\)，则

\[
 \boxed{\quad E_m^*(2n,2)=L+\frac{\cos(L\omega)}{\sin\omega}.\quad} \tag{3}
\]

两个公式在 \(2m=n\) 一致。第 6 节另给固定轮数下的成功率界，并求出全部 \(K\) 的早段和双块的全曲线。

**与已知工作的关系。** [Zalka 的并行搜索分析](https://arxiv.org/pdf/quant-ph/9711070)讨论完整搜索。[Senge 引理 F 及其后旋转插值](https://hexagonmath.org/pdf/2612.04929v1#page=14)给出单查询的精确时间长度。[Moenius 补充材料 S.2](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf#page=3)对每轮多个槽给出一阶速度盒和分组模拟，并讨论仅含单块扇区的实现。[配套预印本第 19 页推论 7.3](https://zenodo.org/records/25482016/files/Moenius_symmetric_promise.pdf#page=19)已给出固定槽数下匹配的期望轮数首项下界。[原文定理 5.3](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=16)及[补充材料 S.4](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf#page=6)给出单槽双块公式和对偶。本文把多块同时翻相的操作逐轮嵌入连续路径，并在双块有限对偶中处理任意扇区。另查了[Jiang 等人的并行搜索论文](https://journals.aps.org/pra/abstract/10.1103/jlsp-78n7)及公开论文索引。所查材料未见上述一般扇区下的有限双块期望公式。检索不足以证明优先权。

## 2. 一轮并行查询的精确插值

在输入标签空间 \(\mathbb C^N\) 上，令 \(u_j\) 为第 \(j\) 块的均匀单位向量。三个投影 \(\Pi_0,\Pi_1,\Pi_2\) 分别对应全体均匀、块内常数且全体零和、各块内零和。令 \(V=\operatorname{span}\{u_j\}\)，则 \(P_V=\Pi_0+\Pi_1\)。输入态族的 Gram 矩阵除以 \(N\) 后记为 \(\Gamma\)，存活质量为 \(p_i=\operatorname{Tr}(\Pi_i\Gamma)\)，总量 \(M=\sum_i p_i\)。所有测量历史均可分支求和。仅保留继续查询的分支时，\(M\) 是均匀输入的存活概率。

将每个回答位写在比特翻转算子的本征基中。固定地址和本征值的一个扇区只在集合 \(S\) 的输入标签上变号，其中 \(S\) 是负号槽内出现奇数次的地址集合，\(|S|\le m\)。因此查询把分解 \(\Gamma=\sum_S\Gamma_S\) 变成 \(\sum_S D_S\Gamma_S D_S\)，其中 \(\Gamma_S\succeq0,\ D_S=I-2P_S\)，\(P_S\) 是地址集合 \(S\) 的坐标投影。不同历史和同类扇区的 Gram 均可相加。该分解适用于任意算法，没有假设块间对称。

**每块分别旋转。** 令 \(m_j\) 是 \(S\) 在第 \(j\) 块内的大小，\(\beta_j=\arcsin\sqrt{m_j/n}\)。当 \(0<m_j<n\) 时，选该块内单位向量 \(v_j\perp u_j\)，使被选子集的均匀单位向量为
\(\sin\beta_j\,u_j+\cos\beta_j\,v_j\)。于是

\[
 D_S u_j=\cos(2\beta_j)u_j-\sin(2\beta_j)v_j .
\]

若 \(m_j=n\)，任选该块内一个 \(v_j\perp u_j\)，上式仍成立。若 \(n=1\)，每块可形式上附加一个正交方向，归入第三层，端点质量始终为零。空块无需旋转。

在 \(0\le t\le\delta_m\) 内，取平面旋转的直和 \(U_S(t)\)，其余方向保持不动。选择旋转的符号使

\[
 U_S(t)^\dagger u_j=
 \cos(2\beta_j t/\delta_m)u_j-\sin(2\beta_j t/\delta_m)v_j .
\]

在终点 \(U_S(\delta_m)^\dagger u_j=D_Su_j\)，故 \(U_S(\delta_m)D_S\) 逐点固定 \(V\)，与三个投影都对易。于是

\[
 \operatorname{Tr}(\Pi_i U_S(\delta_m)\Gamma_S U_S(\delta_m)^\dagger)
 =\operatorname{Tr}(\Pi_i D_S\Gamma_S D_S).
\]

端点只需匹配三个质量。下一个时间步直接使用算法实际状态。这里不主张以免费操作模拟分数次查询。

**同时控制前两层。** 记 \(d_0=1,\ d_1=k\)。对 \(i=0,1\) 有 \(\|\Pi_i u_j\|^2=d_i/K\)。令
\(A_S=\sum_j(\beta_j/\delta_m)|u_j\rangle\langle v_j|\)，略去空块。由于 \(\arcsin x/x\) 在 \([0,1]\) 上按连续延拓递增，

\[
 \sum_j\beta_j^2\le\sum_j\frac{m_j}{m}\beta^2\le\beta^2.
\]

故正交的输入方向 \(v_j\) 给出

\[
 \|\Pi_i A_S\|^2\le\|\Pi_i A_S\|_{\rm HS}^2
 =\frac{d_i}{K\delta_m^2}\sum_j\beta_j^2\le d_i. \tag{4}
\]

把各 \(\Gamma_S\) 分成秩一项 \(xx^\dagger\)，按 \(U_S(t)\) 演化每个 \(x\)。向量导数为 \(2(A_S^\dagger-A_S)x\)，故前两层变化只来自第三层。先对单个向量使用 (4)，再用 Cauchy–Schwarz 对全部秩一项和扇区求和，可得

\[
 \sum_i p_i'=0,\qquad
 |p_i'|\le4\sqrt{d_i p_i p_2},\qquad i=0,1 . \tag{5}
\]

同样作用在投影向量的直和范数上，几乎处处有
\(|(\sqrt{p_i})'|\le2\sqrt{d_i p_2}\)，即使经过零点也适用。式 (5) 恰为连续模型的速度盒，不含逐轮余项。

## 3. 期望成本与单块扇区的可实现性

**下界。** 每一轮末端删去所有停止分支。零错误意味着每个输出结果的 Gram 支撑在同一块内，而 \(\Pi_1\) 在任一块内的压缩恰等于 \(k\Pi_0\) 的压缩。因此删去的质量在
\(C=\operatorname{cone}\{(1,k,0),(0,0,1)\}\) 中。输入无关操作在合并所有结果时不改变 Gram。把每一轮按第 2 节插值并在网格点记录停止量，恰得到可行的连续轨道，初始质量 \((1,0,0)\)。其成本是

\[
 \int_0^\infty M(t)\,dt
 =\delta_m\sum_{\ell\ge0}\Pr_{\rm unif}(\text{执行第 }\ell+1\text{ 轮})
 \ \le\ \delta_m\max_x\mathbb E_x T .
\]

取下确界即为 (1)。任意算法的平均与最坏输入最优值一致，因可随机置换各块及块内位置并对输出逆置换。

**单块扇区。** 下面给出无需 \(m\mid n\) 的构造。令 \(S\) 均匀遍历一个块内的所有大小为 \(m\) 的子集，块也均匀取遍。对固定的 \(S\) 及其块号 \(j\)，用

\[
 f_0=K^{-1/2}\sum_i u_i,\qquad
 f_1=(u_j-f_0/\sqrt K)/\sqrt{k/K},\qquad f_2=v_j
\]

作三列正交基，记列矩阵为 \(F_S\)。当 \(m<n\)，在这三维上 \(D_S\) 的作用为

\[
 D=I-2ee^\top,\qquad
 e=(s/\sqrt K,\ s\sqrt{k/K},\ \cos\beta)^\top . \tag{6}
\]

这是因为子集均匀向量为 \(F_Se\)，三维中垂直于它的部分在 \(S\) 上为零。对任意三阶正半定阵 \(H\) 且 \(H_{ii}\le p_i\)，可把不变输入 Gram 的主动扇区指定为 \(F_S H F_S^\dagger\) 除以扇区总数。它们的和在置换群下不变，三层质量为 \(\operatorname{diag} H\)。具体地，不变矩阵的元素只按相同位置、同块不同位置、不同块三类取值，故是三投影的线性组合。把剩余质量放入闲置扇区，即得所需的初始 Gram。查询后总 Gram 再次不变，质量为

\[
 p-\operatorname{diag} H+\operatorname{diag}(D H D).
\]

给定各扇区 Gram 的正半定分解，可把原态族等距映到对应向量族的直和，因为这两个态族有相同 Gram。主动扇区查询 \(S\) 中全部 \(m\) 个位置，回答位均置于负号态，闲置扇区用正号态。不同扇区可保留正交标签。由此得到精确的物理实现。任一可扣除的 \(g\in C,\ 0\le g\le p\) 均对应可分离的不变块对角 Gram，可以等距分支后直接读出正确块。[原文命题 5.1](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=15)给出这一 Gram 分解的原理。当 \(m=n\) 时下文只需从初值作一个全块查询，省去第三列即可。

## 4. 顺序误差界如何转移到并行轮数

固定 \(K\ge3\)。先看一个独立于插值的有限下界。记

\[
 Z(p)=p_0-p_1/k,\qquad
 D_0=\Pi_0-\Pi_1/k=\frac1k\sum_{i\ne j}|u_i\rangle\langle u_j|.
\]

停止不改变 \(Z\)。在扇区 \(S\) 上，\(D_0-D_SD_0D_S\) 在 \(P_S\) 与其正交补之间只有一对非对角块。因而置 \(r_j=m_j/n\)，有

\[
 \begin{aligned}
 \|D_0-D_SD_0D_S\|^2
 &=4\|P_S D_0(I-P_S)\|^2\\
 &\le \frac4{k^2}\sum_{i\ne j}r_i(1-r_j)
 \ \le\ \frac{4s^2}k .
 \end{aligned}
\]

第一条不等式由 Hilbert–Schmidt 范数及各矩阵元的块支撑互异得到。因此每轮 \(Z\) 的下降量不超过 \(2sM/\sqrt k\)。从某个网格时刻 \(t\) 起后续各轮求和，因有限成本保证 \(M\to0\)，余下轮数的均匀输入期望至少为 \(\sqrt{k}Z(p(t))/(2s)\)，此处保留存活概率权重。

令 \(Y_*=\sqrt{k/K}/2\)，\(p^\circ\) 为[最优连续路径](stopping.pdf#page=3)，\(t_L\) 为进入指数尾段的时刻。取 \(t=\delta_m\lceil t_L/\delta_m\rceil\)。在此之前用主证书积分到网格点，此后用上一段的离散界。若 \(J(p)\) 表示插值成本，则

\[
 J(p)-J_K\ \ge\
 Y_*\left(\frac{\beta}{\sin\beta}-1\right) Z(p(t)). \tag{7}
\]

有限参数时，(1) 已可严格化。若一列算法的插值成本趋于 \(J_K\)，由[稳定性不等式 (11)](stopping.pdf#page=3)有 \(p\to p^\circ\) 于 \(L^1\)。所有 \(Z(p)\) 一致 Lipschitz，因为跳停不改变它且 (5) 控制导数。故 \(Z(p)\to Z(p^\circ)\) 一致成立。固定网格时 \(Z(p^\circ(t))>0\)，而 \(\beta>\sin\beta\)，与 (7) 矛盾。

现在令 \(m/n\to0\)。即使暂不引用顺序误差界，也有
\(\delta_m E_m^*\to J_K\)。事实上，把每块划成 \(\lceil n/m\rceil\) 个大小至多为 \(m\) 的非空组。按组地址制备相应并行查询，用闲置槽补齐。将回答位切换到翻转本征基，仅当本征值为负时让有效槽产生相位。唯一标记保证组内奇偶就是组标记位。撤销制备并恢复回答基即可逐轮模拟，保留停止分布，故

\[
 E_m^*(N,K)\le E_1^*(K\lceil n/m\rceil,K). \tag{8}
\]

由单槽极限和 \(\beta/s\to1\) 即得所称收敛。沿任意趋零序列选择插值成本距 \(\delta_m E_m^*\) 至多 \(o(s^2)\) 的对称近优算法。仍由稳定性知 \(Z(p(t))\to Z(p^\circ(t_L))\)。把 (7) 除以 \(s^2\) 可得

\[
 \boxed{\quad
 \liminf_{m/n\to0}\frac{\delta_m E_m^*(N,K)-J_K}{m/n}
 \ \ge\ \frac{Y_* Z(p^\circ(t_L))}{6}
 =\frac{M^\circ(t_L)}{6\rho}>0,\qquad
 \rho=\frac{4\sqrt{Kk}}{k-1}.
 \quad} \tag{9}
\]

若采用[顺序有限误差界](stopping.pdf#page=27)
\(E_1^*(Kn',K)/\sqrt{Kn'}=J_K+O_K(1/n')\)，则 (8) 及
\(s\sqrt{\lceil n/m\rceil}=1+O(s^2)\) 给出
\(\sqrt{m/N}\,E_m^*\le J_K+O_K(s^2)\)。这一步是上界误差的唯一额外输入。再由 \(\beta/s=1+s^2/6+O(s^4)\)，即得 (2)。若改用 \(\sqrt{m/N}\)，(9) 右端应相应减掉 \(J_K/6\)。两种归一化的误差不可混用。

**全参数的阶界。** 对固定 \(K\ge3\)，存在正数 \(c_K,C_K\)，使全部 \(1\le m\le n\) 均满足
\[
 c_K m/n\le\delta_m E_m^*-J_K\le C_K m/n.
\]
由[路径稿第 7 节](stopping.pdf#page=3)的线性方程误差表示与 \(W\le1\)，若 \(\eta=J(p)-J_K\)，则所有时刻的 \(|Z(p)-Z(p^\circ)|\) 受 \(C\sqrt{J(p)\eta}\) 控制。令 \(z_{\min}=Z(p^\circ(t_L+\pi/(2\sqrt K)))>0\)。若 \(\eta\) 小于某个只依赖 \(K\) 的正常数，则 (7) 的 \(Z(p(t))\ge z_{\min}/2\)。再用 \(\beta/\sin\beta\ge1+s^2/6\)，即得下界。否则直接用 \(s^2\le1\)。上界在 \(s\to0\) 时已证，其余范围由 (8) 和按组逐项查找的有界轮数给出。

## 5. 双块有限期望轮数

对 \(K=2\)，第一种停止方向为 \((1,1,0)\)。先设 \(m\le n/2\)，从而 \(0<\omega=2\beta\le\pi/2\)。沿用[Moenius 补充材料 S.4](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf#page=6)的对偶序列。这里先证明它对任意并行扇区也可用。

令 \(J=\Pi_0-\Pi_1=|u_1\rangle\langle u_2|+|u_2\rangle\langle u_1|\)。在第 \(t\) 轮结束时取势 \(A_t=\sigma_t I+\lambda_t J\)，其中 \(\sigma_t\le0,\ \lambda_t\ge0\)。停止量对势的贡献为 \(\sigma_t\) 乘以停止概率，故删去停止分支不降低势。在固定扇区 \(S\) 中，令 \(w_i=D_Su_i,\ c_i=\langle u_i,w_i\rangle=1-2m_i/n\)。因为

\[
 c_1c_2=1-2|S|/n+4m_1m_2/n^2\ge 1-2m/n=\cos\omega,
\]

算子 \(\lambda_{t+1}D_SJD_S-\lambda_tJ\) 的范数等于其块间矩阵的范数，后者满足

\[
 \|\lambda_{t+1}|w_1\rangle\langle w_2|-
       \lambda_t|u_1\rangle\langle u_2|\|^2
 \le \lambda_{t+1}^2+\lambda_t^2-2\lambda_t\lambda_{t+1}c_1c_2
 \le d_t^2,
\]

其中第一步用 Hilbert–Schmidt 范数，\(d_t^2\) 由中间式用 \(\cos\omega\) 代替 \(c_1c_2\)。所以 \(1+\sigma_{t+1}-\sigma_t\ge d_t\) 保证
\(I+D_S A_{t+1}D_S-A_t\succeq0\)。

设 \(L=\lfloor\pi/(2\omega)\rfloor,\ h=\sin(L\omega)/\sin\omega\)，并取

\[
 \lambda_t=\frac{h}{\sin(t\omega)}\quad(1\le t\le L),\qquad
 \lambda_{t+1}=\lambda_t\cos\omega,\quad \sigma_t=0\quad(t\ge L).
\]

对 \(1\le t<L\) 反推 \(\sigma_t=\sigma_{t+1}+1-d_t\)。此段
\[
 d_t=h\bigl(\cot(t\omega)-\cot((t+1)\omega)\bigr)
 =\frac{\sin(L\omega)}{\sin(t\omega)\sin((t+1)\omega)}\ge1,
\]
故 \(\sigma_t\le0\)。随后 \(d_t=\lambda_t\sin\omega\le1\)。第一轮输入 Gram 为均匀秩一投影，因此其正半定扇区分解中每一项均与它成比例。在任一扇区，查询后 \(J\) 的单位质量期望为 \(c_1c_2\ge\cos\omega\)。将第一轮和后续矩阵不等式相加，势有界且存活概率趋零，得

\[
 E_m^*\ge 1+\sigma_1+\lambda_1\cos\omega
   =L+h\cot(L\omega)=L+\frac{\cos(L\omega)}{\sin\omega}.
\]

**构造。** 用第 3 节的单块扇区，每轮把三层质量平方根 \((a,b,c)\) 的中间分量反号，作 (6) 的反射，反射后再将第二、三分量反号。最后的符号选择只用于描述质量，不需额外查询。此变换保持 \((a+b)/\sqrt2\)，并以 \(\omega\) 旋转 \(((a-b)/\sqrt2,c)\)。从初值执行 \(L\) 轮后取
\(C_0=\cos(L\omega),\ S_0=\sin(L\omega)\)，得到振幅
\(((1+C_0)/2,(1-C_0)/2,S_0/\sqrt2)\)。

若 \(C_0=0\)，立刻全停。否则令 \(U=\sqrt{C_0/\sin\omega},\ V=U\sin\omega\)，保留振幅

\[
 \left(\frac{U+V}2,\frac{U-V}2,\frac{U\cos\omega}{\sqrt2}\right).
\]

因为 \(0\le V\le U\le1,\ UV=C_0\)，前两层质量的差未变，且 \(U+V\le1+C_0\)。第三层能保留，因为 \(S_0\ge\cos\omega\)。余下的全部质量可停止。保留质量为 \(U^2=C_0/\sin\omega\)，再作一轮同样的旋转使前两层相等，即可全部停止，得到 (3) 的上界。

当 \(m\ge n/2\)，一次单块扇区操作使前两层质量差为 \(\cos\omega\le0\)。将此操作与全闲置按适当权重作正交相干分支，使质量差恰好为零，便能准确读出块。没有任何查询时不能零错误地输出，故最优期望为 1。

## 6. 固定轮数的成功率与最小深度

设 \(P_T^{(m)}\) 为至多执行 \(T\) 轮的最优最坏输入成功率，\(Q_m(P)\) 为要求成功率 \(P\) 的最小轮数。令

\[
 a=\sqrt{k/K},\quad c=(K-2)/K,\quad
 u_c=c/a,\quad P_c=1-u_c^2,\quad
 \phi_c=\arccos\frac{c}{1+c}.
\]
对 \(0\le d\le a\)，定义
\[
 \mathcal L(d)=
 \begin{cases}
 \arccos((d/a-c)/(1-c)),&u_c\le d\le a,\\
 \phi_c+\sqrt K(\arcsin u_c-\arcsin d),&0\le d\le u_c .
 \end{cases}
\]
则对于 \(1/K\le P\le1\)，

\[
 Q_m(P)\ge\left\lceil\frac{\mathcal L(\sqrt{1-P})}{2\beta}\right\rceil .
 \tag{10}
\]

若 \(1/K\le P\le P_c\)，(10) 恰取等。具体地，若 \(2T\beta\le\phi_c\)，则

\[
 P_T^{(m)}=1-a^2[c+(1-c)\cos(2T\beta)]^2 . \tag{11}
\]

若 \(P\le1/K\)，猜块无需任何轮次。两块时 \(P_c=1,\ \phi_c=\pi/2\)，故 \(P_T^{(m)}=1-\tfrac12\cos^2(2T\beta)\) 直至 \(2T\beta=\pi/2\)，之后恒为 1。

**下界。** 提前停止分支可保留并用正号回答位填满轮数。总质量恒为 1。由[原文引理 6.1 与定理 6.5](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=19)及[补充材料 S.5 的路径证明](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf#page=8)，成功率 \(P\) 要求
\(\big|a(\sqrt{p_0}-\sqrt{p_1/k})\big|\le d=\sqrt{1-P}\)，而从初值到达该区域的 (5) 路径至少需要时间 \(\mathcal L(d)/(2\sqrt K)\)。为核对显式式子，置 \(\nu=d/a\)。[原文命题 6.6 和定理 6.7 的证明](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=22)在 \(\nu\ge (K-2)/k\) 直接给出第一支。在互补区间内，最优切换点满足 \(1-Q=(K/k-\nu^2)/4\)，故最优时间对 \(\nu\) 的导数为 \(-1/(4\sqrt{1-Q})\)，对 \(d\) 的导数即 \(-1/(2\sqrt{1-d^2})\)。在分界处接上第一支，得到第二支。由第 2 节给出的精确插值时间 \(T\beta/\sqrt K\) 得 (10)，反解早段即为 (11) 的上界。

**达到早段。** 以 \(X=(A,\sqrt{k}B,C)\) 表示有符号的三层振幅。将中间分量反号，使用第 3 节的 (6)，再将第二、三分量反号来表示下一轮振幅，因而 \(A+B\) 保持不变，\(((A-kB)/\sqrt K,C)\) 以 \(2\beta\) 旋转。由初值出发，写 \(\varphi=2T\beta\)。在 \(0\le\varphi\le\pi\) 内有

\[
 A=(k+\cos\varphi)/K,\qquad B=(1-\cos\varphi)/K,\qquad
 C=\sin\varphi/\sqrt K .
\]

三者均非负，\(a(A-B)=a[c+(1-c)\cos\varphi]\)。不变 Gram 的最优读出能对每个输入达到 \(1-a^2(A-B)^2\)，见[原文命题 6.2](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=20)。这证明 (11)。

若 \(1/K<P\le P_c\)，取 (10) 右端的整数 \(T\)。此时 \(2T\beta\le\pi\)，因为 \(T=1\) 时显然，\(T\ge2\) 时 \(2(T-1)\beta<\mathcal L(d)\le\phi_c\le\pi/2\)。故 \(a(A-B)\le d\)。若它已经非负，直接测量即可。若为负，则把该方案与全程闲置作相干直和，调节权重使末端 \(p_0=p_1/k\)，可以零错误读出。这覆盖取整越过早段的情形。

**一轮的完整曲线。** 无论是否在 (11) 的范围内，都有
\[
 P_1^{(m)}=1-\frac{k}{K}\left[\max\{0,1-4m/N\}\right]^2 .
\]
对任意首轮扇区，初态为均匀秩一态乘以权重。记 \(r_i=m_i/n,\ R_0=\sum_i r_i\le m/n\)，单位权重部分满足
\[
 p_0=(1-2R_0/K)^2\ge(1-2m/N)^2,\qquad
 p_1=\frac4K\left(\sum_i r_i^2-R_0^2/K\right)\le4k(m/N)^2 .
\]
这些界在加权平均后保持，由单块用满 \(m\) 个槽同时达到。故若 \(4m\le N\)，用前述读出判据即得等号。若 \(4m>N\)，单块扇区使 \(p_0-p_1/k<0\)，与闲置相干混合至差为零即可。因此一轮零错误的充要条件为 \(4m\ge N\)。当 \(n=1\) 时用单个位置的翻相，第三层质量为零，同一公式仍适用。

## 7. 晚段严格性

当 \(K\ge3,\ P_c<P\le1\) 时可将 (10) 加强为

\[
 2\beta Q_m(P)>\mathcal L(\sqrt{1-P}),\qquad
 Q_m(P)\ge\left\lfloor\frac{\mathcal L(\sqrt{1-P})}{2\beta}\right\rfloor+1.
 \tag{12}
\]

仅在未取整实数恰好为整数时，第二式才比 (10) 多出一轮。这里不主张已经求出三块以上晚段的全部精确成功率。

**证明。** 固定轮数后，扇区 Gram 的阶数、个数有限，迹至多为一，总和及翻相均是闭约束。故即使先取逼近最优值的序列，也可取收敛子列，在极限保留终点的质量必要条件。记 \(u=\sqrt{p_0}+\sqrt{p_1/k},\ v=\sqrt{p_0}-\sqrt{p_1/k}\)，目标是首次到达 \(v=\nu=d/a\)。置
\[
 Q(u,v)=\tfrac14[(u+v)^2+k(u-v)^2],\qquad
 w(u,v)=1/(4\sqrt{1-Q(u,v)}).
\]
则 \(1-Q=p_2,\ |u'|+|v'|\le1/w\)。用[原文第 10 至 11 页的验证函数](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=10)及[补充材料 S.5 第 8 页的误差版](https://zenodo.org/records/25481936/files/Moenius_partial_search_supplement.pdf#page=8)，从 \(Q<1,\ u\ge v>\nu\) 到该目标的剩余时间至少为 \(V_\nu(u,v)\)。这里 \(V_\nu\) 是取切换参数 \(\xi\) 的最小值。后续即使触及边界，仍可将路径和目标同时乘 \(\rho<1\)，用原文的梯度界积分再令 \(\rho\uparrow1\)。起点处的值为 \(\mathcal L(d)/(2\sqrt K)\)。

当 \((u,v)\) 从内部足够靠近 \((1,1)\) 时，最小化参数等于从起点出发的唯一最小点 \(\xi_*<1\)。为说明这一步，原文命题 6.6 给出 \(\nu<(K-2)/k\) 下的严格内部最小点。对 \(\xi\le v\)，目标函数为
\[
 G_\nu(\xi;u,v)=
 \int_v^u w(t,v)\,dt+\tfrac12(\arcsin v-\arcsin\xi)
 +\int_\nu^\xi w(\xi,t)\,dt.
\]
其后两项对 \(\xi\) 的依赖与起点相同，首项趋零，因为 \(Q_t(t,v)\ge v\)，从而该项至多为 \(\sqrt{1-v^2}/(2v)\)。若存在趋近起点且取 \(\xi\ge v\) 的最小点序列，则 \(\xi\to1\)，由可行性 \(Q(1,\nu)\le1\)。这支函数是
\(\int_\xi^u w(t,v)\,dt+\int_\nu^v w(\xi,t)\,dt\)。
由 Fatou 引理，其下极限至少为 \(\int_\nu^1 w(1,t)\,dt\)，严格大于 \(\xi_*\) 对应的最小值，矛盾。故在所需邻域内只用上面的 \(\xi_*\) 分支。由梯度公式
\[
 \partial_u V_\nu=w(u,v),\qquad
 w(u,v)-\partial_v V_\nu
   =\int_v^u(w_u-w_v)(t,v)\,dt,
\]
右侧在 \(u>v\) 时严格正，因为 \(Q_u-Q_v=k(t-v)\)。另有 \(|\partial_v V_\nu|\le w\)。

考虑第一次查询。初始 Gram 秩一，所以扇区按非负权重作用于同一个均匀输入向量。若全部闲置，则严格耗时。否则在充分小的正时间 \(t\)，各扇区的块均匀坐标等于 \(\cos(2\beta_j t/\delta_m)/\sqrt K\)。因此 \(\sqrt{p_0}\) 严格下降，\(p_2>0\)。若有正权重的扇区的各块角度不全相同，\(p_1\) 为这些余弦的块间方差的加权和，在零点有严格正的四次首项，故小正时间内 \(u>v,\ v'<0\)。这时
\[
 (V_\nu)' > w(u,v)(u'+v')\ \ge\ -1 .
\]
若每个正权重扇区的各块角度都相同，则 \(u=v\)，且每个非空扇区必跨越所有块。因 \(\arcsin x/x\) 严格递增，(4) 中的角度平方和严格小于 \(\beta^2\)，空扇区也严格小于。扇区数有限，故 (5) 的两个速度界可同时乘同一个小于 1 的常数，仍得 \((V_\nu)'>-1\)。两种情况下，初段耗时加剩余下界都严格超过起点值，证毕。

## 8. 数值交叉检查的范围

本稿的上下界均依赖解析推导。另以双精度复核 \(K=2,3,4,5,6,7,8,11,16,32,64\)，\(n=1,2,3,5,8,11\)，并行度取 1、块长的一半向下取整且至少 1、块长减一且至少 1、整个块长，去重。每组核对空扇区、单块扇区、跨块分配及一次随机分配，共 792 项。使用各块二维表示检验旋转端点、(4) 和单轮停止不变量的下降界。另对 \(2\le n\le75,\ 1\le m\le\lfloor n/2\rfloor\) 的 1,406 组双块参数核对保留质量、停止锥和对偶求和。各项等式绝对残差或不等式正向超出量均小于 \(1.6\times10^{-14}\)。另在 前卷的 diagnostics.py 中附可重复的同规模交叉检查。随机分配使用固定种子。该程序还在 \(2\le K\le64,\ 2\le n\le100\) 的正负两侧做了 12,474 项离散尾段本征值及停止条件检查，最大绝对残差小于 \(2\times10^{-14}\)。这些检验仅用于查错。
