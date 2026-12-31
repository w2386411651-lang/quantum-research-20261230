# 分块搜索的最优读出与有限次查询的精确刻画

2026 年 12 月 29 日。RuoyuLiu，供本地研究，待独立复核。对应[阶段计划](plan.md)。

**结论。** 用 Senge 的坐标 \(u=\sqrt{(K-1)/K}\,(p-s)\)，任意态族的均匀平均成功率至多为 \(1-u^2\)。当输入态的 Gram 矩阵对所有保块置换不变时，同一个测量在每个输入上都能取到该值。进一步，任意算法每次查询后的三个分量范数，都可在只有地址和一个回答位的空间中逐步重现。由此得到每次查询只增加三个二阶锥约束的精确优化问题。下文的“精确”指有限 \(K,b,T\) 下的数学等价性，浮点求解器的输出仍需核验。

## 1. 模型与已知结果

设 \(K\ge2,\ b\ge1,\ N=Kb\)。唯一标记为 \(x=(j,\ell)\)，要输出 \(j\)。位查询把地址 \(y\) 的回答位异或上 \([x=y]\)。允许任意有限辅助空间和输入无关的酉操作，所有执行路径最多查询 \(T\) 次。可以保留随机性和中间测量的纯化寄存器，延迟测量，用回答位 \(|+\rangle\) 给早停分支补齐查询。终端只需考虑 \(K\) 个结果的正算子值测量 \(\{M_j\}\)，因为把拒答指派给任意块不会降低成功率。这里没有后选择。

采用 [Sebastian Senge 预印本第 2、3 节](https://hexagonmath.org/pdf/2612.04929v1#page=3)的记号。设 \(\psi_x\) 是测量前的归一化纯态，\(J\) 为全一矩阵，\(B\) 在各块内取平均，定义

\[
 \Psi=N^{-1/2}\sum_x |x\rangle\otimes\psi_x,\qquad
 \Pi_1=J/N,\quad \Pi_2=B-J/N,\quad \Pi_3=I-B .
\]

投影作用在用于分析的输入标签上。记

\[
 X=(p,\sqrt{K-1}\,s,r),\qquad X_i=\|(\Pi_i\otimes I)\Psi\|,
 \quad q_i=X_i^2,\quad \sum_i q_i=1.
\]
\[
 e_i=\sqrt{\operatorname{rank}(\Pi_i)/N},\qquad
 e=\frac1{\sqrt N}(1,\sqrt{K-1},\sqrt{N-K}),\qquad
 u_0=\sqrt{(K-1)/K},\quad u=u_0(p-s).
\]

\(b=1\) 时删去第三分量，亦可固定 \(q_3=0\)。输入无关的酉操作保持所有 \(q_i\)。初值为 \(q=(1,0,0)\)。[Senge 的引理 B、D](https://hexagonmath.org/pdf/2612.04929v1#page=12)分别给出零误差的必要条件 \(p=s\) 和平均错误率为 \(\delta\) 时的单侧必要条件 \(u\le\sqrt\delta\)。[引理 A、F](https://hexagonmath.org/pdf/2612.04929v1#page=14)给出单步投影范数与反射表示，并从离散查询构造连续路径。

**文献对照。** [Moenius v1.2 引理 6.1、命题 6.2，第 20 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=20)已经证明下文定理 1、2 的成功率公式，以及对称读出逐输入取等和两种优化目标的等价性。其 \(n=b,\ (p_0,p_1,p_2)=(q_1,q_2,q_3),\ v=p-s\)，其归一化 Gram 矩阵为本文的 \(G/N\)。第 2 至 4 节给出另一种直接证明并分解取等条件。一般纯态判别的背景见[平方根测量理论（Eldar 与 Forney）](https://dsp-group.mit.edu/wp-content/uploads/2024/11/OnQuantumDet.pdf)，一般查询的半正定规划见 [Barnum、Saks 与 Szegedy](https://digital.library.unt.edu/ark%3A/67531/metadc934210/m2/1/high_res_d/975874.pdf)。

[Moenius 定义 2.1、命题 2.2、引理 2.4，第 5–6 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=5)给出每步一个三阶半正定矩阵的精确约化，其层基中的反射 \(D'\) 即第 6.1 节的 \(R\)。[其引理 7.1 的证明，第 24 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=24)已包含下文式 (3) 对每个分量的必要性。第 5、6 节具体说明如何用 Senge 的反射变量反向构造每个满足式 (3) 的步骤，给出至多秩一的查询部分、维数 \(2N\) 的电路实现及等价的二阶锥约束。第 6.1 节沿用 Moenius 命题 2.2(c) 的逐步矩阵不等式，换成有界错误的末端条件并核对强对偶。本文不主张这些改写的文献优先权，更多出处见[文献核对](landscape.md)。

## 2. 任意态族的双侧读出界

令
\[
 \phi_j=\frac1b\sum_\ell\psi_{j\ell},\qquad
 \bar\phi=\frac1K\sum_j\phi_j,\quad
 d_j=\phi_j-\bar\phi,\quad z_{j\ell}=\psi_{j\ell}-\phi_j .
\]
按投影定义，
\[
 \|\bar\phi\|=p,\qquad
 \sum_j\|d_j\|^2=K(K-1)s^2,\qquad
 \frac1N\sum_{j,\ell}\|z_{j\ell}\|^2=r^2 .
\]
记 \(P_{\rm av}\) 为对标记位置均匀平均的成功率，\(P_{\rm min}\) 为最坏输入成功率。

**定理 1。** 对任意态族和任意测量，
\[
 \boxed{\quad P_{\rm min}\le P_{\rm av}\le
 r^2+\frac{[p+(K-1)s]^2}{K}
 =1-\frac{K-1}{K}(p-s)^2=1-u^2 .\quad} \tag{1}
\]

**证明。** 每块内余项的和为零，展开后交叉项消失，故
\[
 P_{\rm av}
 =\frac1K\sum_j\|\sqrt{M_j}\phi_j\|^2
 +\frac1N\sum_{j,\ell}\|\sqrt{M_j}z_{j\ell}\|^2 .
\]
第二项至多为 \(r^2\)。在直和空间记
\(A=(\sqrt{M_j}\bar\phi)_j,\ D=(\sqrt{M_j}d_j)_j\)，则第一项为 \(\|A+D\|^2/K\)，且 \(\|A\|=p\)。因 \(\sum_i d_i=0\)，有
\[
 \|\sqrt{M_j}d_j\|^2
 =\left\|\sum_i(\delta_{ij}-1/K)\sqrt{M_j}d_i\right\|^2
 \le\frac{K-1}{K}\sum_i\|\sqrt{M_j}d_i\|^2 .
\]
对 \(j\) 求和并用 \(\sum_j M_j=I\)，得 \(\|D\|\le(K-1)s\)。三角不等式与 \(p^2+(K-1)s^2+r^2=1\) 即给出式 (1)。证毕。

更具体地，写 \(L=(K-1)s\)，则上界与平均成功率之差为
\[
 \frac1N\sum_{j,\ell}
 \langle z_{j\ell},(I-M_j)z_{j\ell}\rangle
 +\frac{L^2-\|D\|^2}{K}
 +\frac{2(pL-\operatorname{Re}\langle A,D\rangle)}{K}.
\]
三项都非负。它们同时为零恰好给出平均取等的条件，包括 \(p=0\) 或 \(s=0\)。

## 3. 对称 Gram 矩阵的逐输入等号

设 \(G_{xy}=\langle\psi_x,\psi_y\rangle\)。称 \(G\) 对称，指对所有把块映到块的置换 \(g\) 都有 \(G_{gx,gy}=G_{xy}\)，允许任意块间置换及每块内任意置换。

**定理 2。** 若 \(G\) 对称，则有一个与标记无关的测量，在每个输入上成功率均等于式 (1) 右端。因而最优平均成功率和最优最坏输入成功率都恰为 \(1-u^2\)。

**证明。** 有序位置对按对角、同块异位、异块分成三个轨道。故 \(G\) 是 \(I,B,J\) 的线性组合。由 \(Nq_i=\operatorname{Tr}(\Pi_iG)\) 可知
\[
 G=\sum_{i:e_i>0}\frac{q_i}{e_i^2}\Pi_i
   =Np^2\Pi_1+Ns^2\Pi_2+\frac{b}{b-1}r^2\Pi_3 ,
\]
其中 \(b=1\) 时略去最后一项。定义地址空间中的单位向量
\[
 |f_j\rangle=\frac1{\sqrt b}\sum_\ell |j,\ell\rangle,\qquad
 |f\rangle=\frac1{\sqrt K}\sum_j |f_j\rangle,\qquad
 |v_{i,x}\rangle=\Pi_i|x\rangle/e_i\quad(e_i>0).
\]
最后一个定义用到 \((\Pi_i)_{xx}=e_i^2\)。于是规范态族为
\[
 \begin{aligned}
 |\chi_{j\ell}\rangle
 &=\sqrt G\,|j,\ell\rangle=\sum_i X_i|v_{i,(j,\ell)}\rangle\\
 &=p|f\rangle+\sqrt K\,s\left(|f_j\rangle-\frac{|f\rangle}{\sqrt K}\right)
 +r\sqrt{\frac b{b-1}}\left(|j,\ell\rangle-\frac{|f_j\rangle}{\sqrt b}\right).
 \end{aligned} \tag{2}
\]
它与原态族有相同的 Gram 矩阵。因此将所有 \(\psi_x\) 同时送到 \(\chi_x\) 的线性映射在其张成空间上良定义且等距，因为任意线性组合的范数平方均由 \(G\) 决定。可以扩充空间后延拓成酉操作，也可直接拉回测量并在正交补上任意补全。论证不要求 \(G\) 可逆。

测量规范态的块地址。对任一错误块 \(k\ne j\)，投影结果为 \((p-s)|f_k\rangle/\sqrt K\)，所以每个错误块概率为 \((p-s)^2/K\)。对正确块，均匀分量与块内余项正交，概率为 \([p+(K-1)s]^2/K+r^2\)。结合式 (1) 即证。

**两个限制。** 首先，一组固定的非对称态可能无法取等。例如 \(K=b=2,\ \psi_{j\ell}=|\ell\rangle\)，则 \(p=r=1/\sqrt2,\ s=0\)，式 (1) 给 \(3/4\)，但状态没有携带块名，最优平均和最优最坏成功率均为 \(1/2\)。

其次，给定电路直接测地址的效果取决于相位。若式 (2) 三个系数 \(p,s,r\) 换成复数 \(a_1,a_2,a_3\)，其模分别为 \(p,s,r\)，则直接测得错误块的总概率为 \(u_0^2|a_1-a_2|^2\)。分别在三个投影空间乘已知相位可使系数非负，无需额外查询。比如一次相位查询作用于全局均匀态后直接读地址，仅有 \(1/K\) 的成功率。取 \(N=4\) 时，调整相位后可达到 \(1\)。

## 4. 对一般算法的归约

对任何 \(T\) 次查询算法，可以在辅助寄存器中相干地制备所有保块置换的均匀叠加，受控运行原算法在标记 \(g(x)\) 上的分支。每次真实查询前在地址上施加 \(g^{-1}\)，查询后再施加 \(g\)，故一个模拟查询只用一次真实查询。保留置换标签时，得到
\[
 \psi'_x=|\mathcal G|^{-1/2}\sum_{g\in\mathcal G}|g\rangle\otimes\psi_{g(x)},
 \qquad
 G'_{xy}=|\mathcal G|^{-1}\sum_{g\in\mathcal G}G_{g(x),g(y)} .
\]
\(G'\) 对称，且每个 \(\Pi_i\) 与群作用对易，故所有查询时刻的 \(q_i\) 保持原值。结合定理 2，可用相同查询预算将任意算法的三个终点坐标转化为每个输入上都成功 \(1-u^2\) 的算法。这里需保留相干标签，直接丢弃标签只得到混态平均。

下面给出一个占用空间更小的归约，同时刻画有限步的全部可达坐标。

## 5. 单步充要条件与只用一个回答位的实现

令 \(q,q'\) 是两个分量非负、和为一的向量，零维分量固定为零。这里讨论某个坐标路径能否实现，允许在每步自由选择输入无关操作。

**定理 3。** 任意算法单次查询前后的坐标必满足以下条件。反过来，从式 (2) 的规范态出发，满足条件的任一目标坐标都可用一次位查询达到，并恢复成相应的规范态。条件为存在同一个 \(0\le h\le1\)，使每个正维分量都满足
\[
 \boxed{\quad
 |\sqrt{q_i}-\sqrt{q'_i}|\le2e_i\sqrt h
 \le\sqrt{q_i}+\sqrt{q'_i} .\quad} \tag{3}
\]

**必要性。** 按 [Senge 引理 A](https://hexagonmath.org/pdf/2612.04929v1#page=4)，令 \(E_x\) 为实际算法空间上地址为 \(x\) 且回答位为 \(|-\rangle\) 的投影，\(F=\sum_x|x\rangle\langle x|\otimes E_x\)。一次查询把 \(\Psi\) 送至 \(\Psi'=\Psi-2F\Psi\)。由于 \(E_xE_y=0\ (x\ne y)\)，有 \(F(\Pi_i\otimes I)F=e_i^2F\)。取 \(h=\|F\Psi\|^2\)，则 \((\Pi_i\otimes I)\Psi\) 与 \((\Pi_i\otimes I)\Psi'\) 间的距离为 \(2e_i\sqrt h\)。三角不等式和反三角不等式即为式 (3)。

**充分性。** 当 \(h=0\) 时 \(q'=q\)，把回答位放在 \(|+\rangle\) 即可。其余情况，定义
\[
 A_i=\frac{q_i-q'_i+4e_i^2h}{4e_i\sqrt h},\qquad
 B_i=\sqrt{q_i-A_i^2}.
\]
式 (3) 等价于 \((q_i-q'_i+4e_i^2h)^2\le16e_i^2 h q_i\)，故 \(B_i\) 为实数。由两边归一化及 \(\sum_i e_i^2=1\)，得到
\[
 \sum_i e_i A_i=\sqrt h .
\]
这正是 [Senge 引理 F 证明中的反射变量](https://hexagonmath.org/pdf/2612.04929v1#page=14)。现在反向构造查询。给规范态加一个初始为 \(|+\rangle\) 的回答位，按 \(\Pi_i\) 子空间分别对该位作实正交变换，使查询前的态为
\[
 \sum_i |v_{i,x}\rangle\otimes(A_i|-\rangle+B_i|+\rangle).
\]
每个变换只须把长度 \(\sqrt{q_i}\) 的一个实向量送到同长度向量，零向量可任取变换。所有变换合成 \(\sum_i\Pi_i\otimes U_i\)，与实际标记无关。因 \(\langle x|v_{i,x}\rangle=e_i\) 且 \(|x\rangle=\sum_i e_i|v_{i,x}\rangle\)，位查询恰把
\[
 A_i\longmapsto A_i-2e_i\sqrt h,\qquad B_i\longmapsto B_i .
\]
新系数的平方和为 \((A_i-2e_i\sqrt h)^2+B_i^2=q'_i\)。再按各子空间旋转回答位，将系数归到 \(\sqrt{q'_i}|+\rangle\)，即为目标规范态。证毕。

由初始规范态 \(|f\rangle\) 归纳，任意可行路径都能在维数 \(2N\) 内逐步实现，最后直接读块。该结论保留各步 \(q_i\) 和最优成功率，不要求复现原算法的其他输出或中间态。充分性使用了位查询的静止分支 \(|+\rangle\)，对于无受控选项、无静止地址的裸相位查询不能直接照搬。

## 6. 有限预算下的精确凸规划

从 \(q^0=(1,0,0)\) 出发，每步引入 \(h_t\in[0,1]\) 和新的概率向量 \(q^{t+1}\)。把式 (3) 平方整理为
\[
 \left\|
 \begin{pmatrix}
 q_i^t-q_i^{t+1}\\
 q_i^t+q_i^{t+1}-4e_i^2h_t
 \end{pmatrix}\right\|_2\le q_i^t+q_i^{t+1}
 \qquad(0\le t<T). \tag{4}
\]
确实，移项后即为
\((q_i^t+q_i^{t+1}-4e_i^2h_t)^2\le4q_i^t q_i^{t+1}\)。
式 (4) 每步至多三个二阶锥约束。记 \(a=q_1^T,\ d=q_2^T/(K-1)\)，另取 \(z\ge0\) 满足
\[
 \|(a-d,2z)\|_2\le a+d .
\]
则最优最坏成功率与最优均匀平均成功率均为
\[
 \boxed{\quad P_T(K,b)=
 \max\left\{1-\frac{K-1}{K}(a+d-2z)\right\} .\quad} \tag{5}
\]
约束正是上述归一化、非负性、边界和锥约束。因为最优时 \(z=\sqrt{ad}\)，目标就是 \(1-u^2\)。式 (4) 给出所有算法的必要条件，定理 3 和定理 2 逐点实现等号。所有变量均有界，约束闭，故最优值实际取到。式 (4) 和式 (5) 中的系数为有理数，模型只需 \(O(T+1)\) 个标量变量与约束，规模按个数计，忽略整数参数的位长。

记 \(\mathcal R_T\) 为终点 \(q^T\) 的集合。它是凸集，且包含初始点。若某终点 \(p<s\)，与初始点作凸组合，给该终点权重 \(1/(1+s^2-p^2)\)，即可得到 \(p=s\) 的新终点。因此
\[
 P_T=1-\min_{\mathcal R_T} u^2
 =1-\left(\max\{0,\min_{\mathcal R_T}u\}\right)^2. \tag{6}
\]
对任意 \(1/K<P\le1\)，存在成功率至少 \(P\) 的算法，当且仅当存在可达终点满足 \(u\le\sqrt{1-P}\)。对固定态族仍应检验双侧条件 \(|u|\le\sqrt{1-P}\)。式 (6) 中消除负号越界利用了重新设计算法的自由。

### 6.1 可用有理数复核的上界证书

式 (5) 还有一个只需检查小矩阵的对偶。令 \(R=I-2ee^\top\)，为每一时刻选择实向量 \(d^t\)，并记 \(D_t=\operatorname{diag}(d^t)\)。若
\[
 D_t-D_{t+1}\succeq0,\qquad D_t-RD_{t+1}R\succeq0\quad(0\le t<T),
\]
\[
 \begin{pmatrix}
 d_1^T-1/K&-u_0^2\\
 -u_0^2 &(K-1)(d_2^T-(K-1)/K)
 \end{pmatrix}\succeq0,\qquad d_3^T\ge1 ,
\]
则 \(P_T\le d_1^0\)。这里上标 \(T\) 表示末次查询，\(b=1\) 时仍删第三分量及其条件。

事实上，单步由定理 3 的实向量 \(A,B\) 实现，故
\[
 (d^t)^\top q^t-(d^{t+1})^\top q^{t+1}
 =A^\top(D_t-RD_{t+1}R)A+B^\top(D_t-D_{t+1})B\ge0.
\]
末端二阶矩阵在向量 \((p,s)\) 上的二次型，加上 \((d_3^T-1)r^2\)，恰等于 \((d^T)^\top q^T-(1-u^2)\)。各步相加给出证书。若各 \(d_i^t\) 为有理数，令 \(E=\operatorname{diag}(e)\)，对第二个单步矩阵左右同乘 \(E\)。变换可逆，且
\[
 E R D_{t+1}R E
 =(I-2v\mathbf1^\top)\operatorname{diag}(v_i d_i^{t+1})(I-2\mathbf1 v^\top),
 \qquad v_i=e_i^2 ,
\]
故只需对至多三阶的有理对称矩阵核验所有主子式非负。

这些上界的下确界恰为 \(P_T\)。为核对强对偶，可用等价的实半正定规划。每步取 \(H_t\succeq0,\ w_t\ge0\)，令
\[
 q^t=\operatorname{diag}(H_t)+w_t,\qquad
 q^{t+1}=\operatorname{diag}(RH_tR)+w_t ,
\]
这里对矩阵取 \(\operatorname{diag}\) 表示抽取对角向量。取 \(H_t=AA^\top,\ (w_t)_i=B_i^2\) 可实现任一可行步。反过来，将 \(H_t\) 谱分解，特征向量分支各自作反射，\(w_t\) 分支闲置。各分支按迹和分量权重作凸组合，权重和为一，由式 (4) 的凸性知仍是可行步。两端归一化由初值与迹守恒自动得到。

末端以 \(Z=\left(\begin{smallmatrix}q_1^T&z\\z&q_2^T/(K-1)\end{smallmatrix}\right)\succeq0\) 及 \(q_3^T\ge0\) 表示，最大化 \(q_1^T/K+(K-1)q_2^T/K+q_3^T+2u_0^2z\)，此处只要 \(Z\) 半正定，无需再限制 \(z\) 符号。将相邻步骤间的 \(q\) 对接等式及首末端等式配以向量乘子 \(d^t\)，分别收集 \(H_t,w_t,Z,q_3^T\) 的系数，就得到上面的对偶条件。原问题可行且有界，对偶取 \(D_t=(3+T-t)I\) 即严格可行，半正定规划的强对偶定理给出所述下确界。把任意近最优对偶解与严格可行解作任意小的正权重混合后，再充分精细地用有理数逼近，仍可行。因此有理证书可任意逼近最优值，不必假定存在精确取等的有理证书。

## 7. 边界和小预算的独立检验

**零次与一次。** 初值给出 \(P_0=1/K\)。第一次查询前只有第一分量非零。由式 (3) 知 \(q'_i=4e_i^2h\ (i=2,3)\)，进而 \(q'_1=1-4(1-1/N)h\)。第一分量的约束等价于 \(0\le h\le1/N\)。置 \(v=Nh\in[0,1]\)，得
\[
 p^2=1-\frac{4(N-1)}{N^2}v,\qquad
 s^2=\frac{4v}{N^2},\qquad r^2=\frac{4(N-K)v}{N^2}.
\]
因 \(p-s\) 随 \(v\) 递减，式 (6) 给出
\[
 P_1=1-\frac{K-1}{K}\bigl(\max\{0,1-4/N\}\bigr)^2 .
\]
当 \(N\le4\) 取 \(v=N/4\) 即可精确成功，含 \(K=2,b=1\)。若 \(b=1\)，一般式中 \(r=0\)，任务退化成确定标记位置。

**小预算。** 设 \(\theta=\arcsin(1/\sqrt N),\ \beta=\arcsin(1/\sqrt b)\)。对 \(T\ge1\) 且 \((2T-1)\theta\le\pi/2\)，有
\[
 1-u_0^2\left(1-\frac4K\sin^2(T\beta)\right)^2
 \ \le\ P_T\ \le\
 1-u_0^2\left(\max\{0,1-4\sin^2(T\theta)\}\right)^2 . \tag{7}
\]

上界沿用 [Senge 第 4 节的角度估计](https://hexagonmath.org/pdf/2612.04929v1#page=5)。置 \(\omega_t=\arccos p_t\)，由定理 3 中 \(A_i\le X_i\) 及柯西不等式得
\[
 \sqrt{h_t}\le e\cdot X^t\le
 \sin\theta\cos\omega_t+\cos\theta\sin\omega_t .
\]
故 \(p_{t+1}\ge \cos(\omega_t+2\theta)\)。从 \(\omega_0=0\) 归纳，在 \(t<T\) 时有 \(\omega_t\le2t\theta\)，于是 \(\sqrt{h_t}\le\sin((2t+1)\theta)\)。式 (3) 给
\[
 p_T-s_T\ge 1-4\sin\theta\sum_{t=0}^{T-1}\sin((2t+1)\theta)
 =1-4\sin^2(T\theta).
\]
再用式 (6)。

下界从全局均匀态出发，每次先查询翻相，再同时在各块内关于均匀态反射。无标记块不变，有标记块内归一化后的态在均匀方向上的投影系数为 \(a_T=\cos(2T\beta)\)。这是两次反射在标记位置和块内其余位置的均匀方向所张成平面上旋转 \(2\beta\) 的结果，\(b=1\) 时直接为 \((-1)^T\)。对块内标记位置取平均消去垂直分量，故
\[
 \phi_j=|f\rangle-\frac{1-a_T}{\sqrt K}|f_j\rangle,\qquad
 p=1-\frac{1-a_T}{K},\qquad s=\frac{1-a_T}{K}.
\]
该态族对称，施加定理 2 的相位调整后即达式 (7) 左端。未经调整直接读块的成功率仍是 \(1/K\)。

固定 \(K\)，令 \(b\to\infty\) 且 \(1\le T=o(\sqrt b)\)。式 (7) 两端展开一致，
\[
 \boxed{\quad
 P_T=\frac1K+\frac{8(K-1)}{K^2}\frac{T^2}{b}
 +O_K\!\left(\frac{T^4}{b^2}\right).\quad} \tag{8}
\]
因而小预算时最优成功率从随机猜测值二次增长。式 (8) 不直接覆盖 \(T/\sqrt b\) 趋于正数的情形。[Moenius 定理 6.7、6.8，第 23 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=23)已经给出固定错误率的渐近首项和双块的有限规模精确解。更多块的有限查询下界、早段精确值及与上述极限的对应见[分段曲线](curve.md)。
