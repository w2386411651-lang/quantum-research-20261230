# 完整块内迭代对任意并行扇区的证书

2026 年 12 月 29 日。RuoyuLiu，依据[有限并行查询计划](plan-parallel-exact.md)，本地研究稿，待独立复核。

## 1. 范围与结论

有 \(K\ge3\) 个块，每块 \(n\) 个位置，每轮至多 \(m\) 个并行位查询。写
\[
 \rho=m/n,\qquad b=1/\rho,\qquad h=K-1,\qquad
 M=\sqrt{K(b-1)},\qquad \delta=2\arcsin(1/\sqrt b).
\]
以下讨论第一卷中完整块内迭代的局部证书，允许有效块长 \(b\) 非整数。仅需在剩余角 \(\phi\ge\delta\) 且
\(\phi<\phi_c=\arccos((K-2)/(2h))\) 时讨论，这自动给出 \(0<\rho<1/2\)。

以 \(u_i\) 表示第 \(i\) 块的归一化均匀向量，\(u=\sum_i u_i/\sqrt K\)。三个投影为
\[
 \Pi_0=uu^\top,\qquad \Pi_1=\sum_i u_i u_i^\top-\Pi_0,\qquad
 \Pi_2=I-\Pi_0-\Pi_1 .
\]
用 \(D_1,D_2,D_3\) 表示三层势，依次作用于 \(\Pi_0,\Pi_1,\Pi_2\)。令 \(\mathcal D=\sum_{j=0}^2 D_{j+1}\Pi_j\)，用上标 \(+\) 表示步后。对任意 \(S\) 满足 \(|S|\le m\)，令 \(F_S\) 为对 \(S\) 内地址翻相的对角阵。重复地址按奇偶抵消，任一并行扇区均有此形式，见[并行稿](parallel.md)。

**定理。** 若沿第一卷的块内段行进，满足下节给出的振幅、剩余角和势差条件，则每个完整块内步都有
\[
 \boxed{ F_S\mathcal D^+ F_S-\mathcal D\succeq0\qquad
    \text{对每个 } |S|\le m. } \tag{1}
\]
单块用满 \(m\) 个槽时取等。这将第一卷式 (7) 的局部结论扩展到不限制地址分布的全部并行扇区。本文只对块内迭代证明这一点。要从头求出最优值，还须处理全局步、第一次查询和可能的过渡步，使各步证书完全衔接。

证明会把问题化为各块一个分式函数的求和。一个要点是第一步的 \(D_3-D_2\) 允许为负，步前步后的 \(D_2\) 也允许相等。因此不能预设各层差已有固定严格符号，或跳过奇异情形。

## 2. 块内步的局部条件

步前振幅为 \((p,\sqrt h\,s,r)\)，满足 \(p^2+hs^2+r^2=1\)，取 \(Q=p+s\le1\)。按已转角 \(x\) 在一个步长内作连续插值，
\[
 \dot p=-r/\sqrt K,\qquad \dot s=r/\sqrt K,\qquad
 \dot r=(p-hs)/\sqrt K,\qquad 0\le x\le\delta.
\]
\(Q\) 沿步不变，步后值记为 \(p^+,s^+,r^+\)。假设步内三项均正，按这一旋转继续走完整个剩余角 \(\phi\) 后有 \(r_f>0\)。按角度 \(\psi=\phi-x\) 定义
\[
 A_\psi=\frac{K-2+2\cos\psi}{K},\quad
 C_\psi=\frac{K-2-2h\cos\psi}{K},\quad
 B_\psi=\frac{2\sin\psi}{\sqrt K},\qquad
 (D_1,D_2,D_3)=\left(\frac{A_\psi}{p},\frac{C_\psi}{hs},-\frac{B_\psi}{r}\right).
\]
下文 \(D_j\) 单独出现时取 \(x=0\)，\(D_j^+\) 取 \(x=\delta\)。最后假设
\[
 B=D_2^+-D_2\ge0. \tag{2}
\]

**与第一卷的联系。** 第一卷第 5 节在返回差值为正的块内段验证了这些正性条件和 (2)。其全局点 \(X_j\) 有 \(p+s=\cos((2j-1)\theta)/\cos\theta\le1\)，其中 \(\theta=\arcsin(1/\sqrt{Kb})\)。过渡时 \(p\) 减去 \(g\ge0\)，而第二层振幅参数至多增加 \(g\)，故仍有 \(Q\le1\)。当使用非整数 \(b\) 时，可将第一卷对 \(r_f>0\) 的分情况验证补充如下。若 \(2<b<4\)，则 \(\delta>\pi/3\)，只可能一整步，\(\phi=\delta<\phi_c\) 给出 \(b>4h/K\)，故
\(M\sqrt K\cot\delta=K(b-2)/2>K-2\)。
当 \(b\ge4\) 时原估计直接适用。这仅核对局部条件，不预设全局部分已实现并行最优。

置
\[
 \begin{gathered}
 d=D_3^+-D_3,\quad a=D_3-D_2,\quad e=D_3^+-D_2^+,\qquad
 B=d+a-e,\\
 A=D_1-D_2,\quad L=D_1^+-D_2^+,\quad H=A p,\quad H'=L p^+,\\
 U=H-aQ,\quad V=H'-e Q.
 \end{gathered}
\]
\(A,L,H,H'\) 都正，因为 \(C_\psi<0\)。由 \(A_\psi+C_\psi/h=(K-2)/h\) 得
\[
 U=\frac{K-2}{h}-Q D_3,\qquad
 V=\frac{K-2}{h}-Q D_3^+,\qquad H-H'=B Q.
 \tag{3}
\]
最后一个恒等式来自 \(H=(K-2)/h-QD_2\)。由于 \(\dot D_3=2r_f/(\sqrt K\,r^2)>0\)，有 \(d>0,\ U>V>0\)。

**一个符号引理。** 即使 \(a<0\)，仍有
\[
 e>0,\qquad as+e s^+>0. \tag{4}
\]
为证明它，沿步记 \(w=-1/s,\ g=s(D_3-D_2)\)。直接微分，
\[
 \dot D_2=\frac{r}{\sqrt K\,s}(D_3-D_2),\quad
 \frac{d D_2}{dw}=g,\qquad \frac{dg}{dw}=2 r_f(s/r)^3 .
\]
\(w\) 严格递增，且 \(d(s/r)/dx=(1-pQ)/(\sqrt K\,r^2)>0\)。故 \(g\) 关于 \(w\) 严格凸且严格递增。由 (2)，\(g\) 在该区间的积分非负。严格凸函数的端点平均严格大于积分平均，故两端值之和为正，右端严格为正。

## 3. 单块取等提供的线性方程

在第 \(i\) 块令 \(q_i=|S\cap\text{块 }i|/n,\ w_i=F_S u_i,\ c_i=1-2q_i=\langle u_i,w_i\rangle\)。有 \(0\le q_i\le\rho,\ \sum_i q_i\le\rho\)。式 (1) 的左边为
\[
 \bigoplus_i T_i+L(F_S u)(F_S u)^\top-Auu^\top,\qquad
 T_i=d I_i+a u_i u_i^\top-e w_i w_i^\top. \tag{5}
\]
在 \(q_i>0\) 的块，\(T_i\) 限制到 \(u_i,w_i\) 张成的平面的行列式为
\[
 \Delta(q_i)=dB-4ae q_i(1-q_i).
\]

先考虑 \(S\) 把 \(m\) 个槽都放在第一个块。令 \(t\) 为该块中把翻相集合的指示向量去均值后归一化的方向，\(F_S u_1=(1-2\rho)u_1-2\sqrt{\rho(1-\rho)}\,t\)。取
\[
 f=\frac{p-h s}{\sqrt K}u_1+\frac{Q}{\sqrt K}\sum_{i>1}u_i+r t .
\]
它在全局均匀向量上的分量为 \(p\)，在 \((\sqrt K u_1-u)/\sqrt h\) 上的分量为 \(-\sqrt h s\)。反射 \(F_S\) 在这两轴与 \(t\) 组成的三维空间中为
\[
 I-2 vv^\top,\qquad v=(1,\sqrt h,M)^\top/\sqrt{Kb}.
\]
作用后坐标变成 \((p^+,-\sqrt h\,s^+,-r^+)\)。剩余角旋转给出终点差值 \(p_f-s_f=A_\phi p+C_\phi s-B_\phi r\)。把同一线性泛函改用步后振幅表示，角度减少 \(\delta\)。对任意起始坐标的两个线性表达式相等，故按正交变换回推其系数，有
\(\mathcal D f=F_S\mathcal D^+ F_S f\)。
于是由 (5)，每块都满足
\[
 T_i(\sqrt K f_i)=H u_i-H'w_i, \tag{6}
\]
其中 \(f_i\) 是 \(f\) 在块 \(i\) 的分量。

为阐明 (6)，在任一 \(q=q_i>0\) 的块中记 \(c=1-2q\)。记 \(z\) 在翻相和未翻相位置上相对于均匀向量的振幅比分别为 \(x,y\)，即 \(z=x(I_i-F_S)u_i/2+y(I_i+F_S)u_i/2\)。令
\[
 l_q=(x+y)/2,\quad r_q=(x-y)/2 .
\]
故 \(\langle u_i,z\rangle,\langle w_i,z\rangle\) 依次为 \(l_q-c r_q,\ c l_q-r_q\)。方程 \(T_i z=H u_i-H'w_i\) 在这两个未知量下为
\[
 (d+a)l_q-a c r_q=H,\qquad e c l_q+(d-e)r_q=H'. \tag{7}
\]
系数行列式也是 \(\Delta(q)\)。为避免混淆，\(r_q\) 带下标时不是步内第三层振幅。

在 \(q=\rho\) 处，(6) 给出一个已知解。由于 \(p-hs\) 按步长旋转后成为 \(p^+-hs^+\)，而 \(t\) 轴振幅从 \(r\) 变成 \(-r^+\)，有
\[
 l_\rho=\frac{M r^+}{2(1-\rho)}>0,\qquad
 r_\rho=\frac{M r}{2(1-\rho)}>0 .
\]
具体地，翻相位置振幅比为 \(p-hs+Mr\)，未翻相位置为 \(p-hs-\rho Mr/(1-\rho)\)。用 \(r^+=2\rho M(p-hs+Mr)/K-r\) 即得。再用 (7) 消元得
\[
 \Delta(\rho)r_\rho=(d+a)H'-e(1-2\rho)H
   =B V+2\rho eH>0 . \tag{8}
\]
若 \(a\ge0\)，则 \(\Delta(q)\) 在 \(0<q\le\rho<1/2\) 上不增。若 \(a<0\)，则 \(\Delta(q)>0\) 直接成立。故 \(q_i>0\) 时 \(T_i\) 正定，因为 \(d I_i+a u_i u_i^\top\) 正定，由 \(d+a=e+B>0\) 可见，之后只减去一个秩一项且平面行列式为正。\(q_i=0\) 时，\(T_i\) 在均匀向量上的特征值为 \(B\ge0\)，在其余方向为 \(d>0\)。

## 4. 从每块二阶方程到一个标量不等式

记 \(T_i^\dagger\) 为在正谱上求逆、在核上保持零的广义逆。令
\[
 G(q_i)=\langle H u_i-H'w_i,T_i^\dagger(H u_i-H'w_i)\rangle.
\]
右边只依赖块内比例。当 \(q_i=0\) 时由 (3) 知 \(G(0)=BQ^2\)，即使 \(B=0\) 也成立，且向量始终属于 \(T_i\) 的值域。记 \(T=\bigoplus T_i\)。对任意向量 \(z\)，用 \(H u=(H u-H'F_Su)+H'F_Su\) 和柯西不等式得
\[
 H^2|\langle u,z\rangle|^2
 \le\left(\frac1K\sum_i G(q_i)+\frac{(H')^2}{L}\right)
 \left(\langle z,Tz\rangle+L|\langle F_Su,z\rangle|^2\right).
\]
单块用满时，(6) 给出
\[
 \frac{G(\rho)+(K-1)G(0)}K
  =\langle H u-H'F_S u,f\rangle=Hp-H'p^+=H^2/A-(H')^2/L.
\]
因此要得到 (1)，只需证明
\[
 W(q):=\frac{G(q)-G(0)}{2q}\le W(\rho),\qquad 0<q\le\rho,\quad W(\rho)>0 .\tag{9}
\]
事实上由 \(\sum_i q_i\le\rho\)，求和即得所需不等式。

由 (7) 有 \(G(q)=H(l_q-c r_q)-H'(c l_q-r_q)\)。再用
\(B Q=B(l_q-r_q)+2q(a r_q+e l_q)\)
以及 (3)，得到
\[
 W(q)=U r_q+V l_q.
 \tag{10}
\]
特别地 \(W(\rho)>0\)。从 (7) 可见 \(\Delta(q)W(q)\) 是 \(q\) 的仿射函数。故
\[
 P(q)=\Delta(q)[W(\rho)-W(q)]
\]
至多为二次式，二次项系数 \(4aeW(\rho)\)，且 \(P(\rho)=0\)。

## 5. 两端的判别

**当 \(a<0\)。** 二次式 \(P\) 严格凹，只需 \(P(0)\ge0\)。若 \(B=0\)，则 \(H'=H,\ e=d+a\)，(7) 的两个克拉默分子
\[
 (d-e)H+a cH',\qquad (d+a)H'-e cH
\]
在 \(q=0\) 均为零，\(\Delta(0)=0\)，故多项式延拓给 \(P(0)=0\)。

若 \(B>0\)，由 (7) 得 \(l_0=U/d,\ r_0=V/d\)。在 \(q=\rho\) 时，\(l_\rho-c r_\rho=p-hs\) 和 \(c l_\rho-r_\rho=p^+-hs^+\)。因而
\[
 d l_\rho=U+aK s,\qquad d r_\rho=V+eK s^+ .
\]
故 \(d[W(\rho)-W(0)]=K(Ue s^++Va s)>0\)。最后用 (4) 和 \(U>V>0\)。这就证明 \(P(0)>0\)。

**当 \(a\ge0\)。** 由 (8) 知 \(dB>0\)。此时 \(P\) 凸，只需 \(P'(\rho)<0\)，即 \(W'(\rho)>0\)。这里给出导数计算，免去对两次求逆表达式的逐项整理。对 \(0<q\le\rho\)，设 \(X\) 为向量 \(z\) 在翻相位置相对于均匀向量的振幅比，\(Y=\langle u_i,z\rangle\)。只考虑在两组位置上分别为常数的实向量，则
\[
 \|z\|^2=Y^2+\frac q{1-q}(X-Y)^2,\qquad \langle w_i,z\rangle=Y-2qX.
\]
在这二维空间上最大化 \(2\langle H u_i-H'w_i,z\rangle-\langle z,T_i z\rangle\) 即为 \(G(q)\)。扣除 \(BQ^2\) 再除以 \(q\) 得
\[
 2W(q)=\max_{X,Y}\left[
  -\frac Bq(Y-Q)^2-\frac d{1-q}(X-Y)^2
  +4(H'-eY)X+4eqX^2\right]. \tag{11}
\]
唯一极大点 \(X=l_q+r_q,\ Y=l_q-c r_q\) 已由 (7) 给出，对 \(q\) 光滑。对 \(Y\) 的驻点条件为
\[
 B(Q-Y)/q=2(eX-d r_q).
\]
沿极大点对 (11) 求导，因对两变量的偏导为零，只剩对 \(q\) 的显式偏导。用 \((X-Y)/(1-q)=2r_q\) 得
\[
 \begin{aligned}
 2W'(q)&=B(Q-Y)^2/q^2-4d r_q^2+4eX^2,\\
 B W'(q)/2&=ae(l_q+r_q)^2+d(e l_q^2-a r_q^2).
 \end{aligned}
\]
在 \(q=\rho\) 处 \(Q-Y=Ks>0\)，故 \(d r_\rho<e(l_\rho+r_\rho)\)。于是最后一式右端至少为
\[
 ae(l_\rho+r_\rho)l_\rho+d e\,l_\rho^2>0 .
\]
这给出 (9)，由第 4 节即得定理。

## 6. 第一步允许负的第二层有符号振幅

以下是上面证明的一个重要边界情形。保留单块取等 (6) 的线性关系，假设 \(0<\rho<1\)，
\[
 a=0,\quad p,p^+,r,r^+,s^+,A,L,V>0,\qquad s\ge-r/M.
\]
保留 \(Q=p+s=p^++s^+\) 和 (3)。若 \(s=0\)，不作除以 \(s\) 的操作，要求 \(C_\phi=0\)，并直接取 \(D_2=D_3\)。不要求 \(s>0\)，也不要求步前剩余角小于 \(\phi_c\)。

式 (7) 先在单块取等点给出 \(d l_\rho=H>0\)。又由 \(Q=l_\rho-(1-2\rho)r_\rho+Ks\) 和步后均匀分量得
\[
 B K s^+=2\rho H,\qquad
 d=\frac{2(1-\rho)H}{M r^+},\qquad
 e=d-B=d\left(1-\frac{r^+}{M s^+}\right).
\]
第一式也可直接将 \(H-H'=BQ\) 和 \(a=0\) 代入 (7) 得到。因为 \(s^+=s+g,\ r^+=M g-r\)，故 \(e\ge0\) 恰好等价于 \(s\ge-r/M\)。于是 \(d,B>0\)，且 \(\Delta(q)=dB\)。仍有 \(W(\rho)>0\)。式 (11) 给出 \(B W'(q)/2=de l_q^2\ge0\)，证得 (1)。当 \(s=-r/M\) 时，\(e=0\)，所以 \(W(q)\) 恒定。

此推广只用到步前步后及其线性系数。若 \(0\le\phi-\delta<\phi_c\)，步后 \(p^+,s^+,r^+>0\)，则必有 \(L>0\)。若还有 \(Q>0\)，则由 (3) 知 \(V>0\)。若步前第二、第三层权重相同，必须由系数 \(C_\phi=hsD_3\) 验证 (6)，这一点不能从任意 \(s\) 自由指定。

## 7. 可继续使用的过渡步与部分全局步

**过渡步。** 沿用第一卷式 (4) 及第 4 节的过渡，设 \(p,s,r>0,\ p^+,s^+,r^+>0\)，步后满足第一卷式 (10)。按第一卷回推，\(A,L,d>0,\ B=0,\ a<0<e,\ H=H'>0\)。主动坐标为 \((p,\kappa\sqrt h\,s,r)\)，其余第二层质量闲置，\(-1\le\kappa\le1\)。单块用满的取等关系 (6) 对主动向量仍然成立。为直接核对，令 \(z_0=D_2=D_2^+\)，则
\[
 p(D_1-z_0)=p^+(D_1^+-z_0)=M r^+(D_3^+-z_0)>0,
 \qquad r(D_3-z_0)=-r^+(D_3^+-z_0).
\]
反射前后减去 \(z_0 I\) 的势作用到对应的主动向量后相同，且与反射轴正交，故 (6) 成立。只要 \(0<\rho<1\)，每个 \(0<q\le\rho\) 均有 \(\Delta(q)=-4ae q(1-q)>0\)。用第 4 节的同一柯西估计。这里 \(G(0)=0\)，平面求逆给
\[
 G(q)=-\frac{H^2 d}{ae}\frac q{1-q}.
\]
所以 \(G(q)/q\) 递增，所有并行扇区均满足 (1)。第二层闲置部分由 \(B=0\) 取等。

**部分全局步。** 设单块扇区上的完整全局迭代满足 (6)，以及
\[
 0<\rho<1,\quad A,L,d>0,\quad a<0<e,\quad B\ge0,\qquad
 p,p^+,s,s^+,r,r^+>0.
\]
现置 \(Q=p-s=p^++s^+\)，假设 \(U=H-aQ,\ V=H'-eQ\) 都正。全局步主动坐标为 \((p,\sqrt h\,s,r)\)，步后反射结果为 \((p^+,-\sqrt h\,s^+,-r^+)\)。单块取等时，未被选中的块仍有振幅比 \(Q\)，由 (6) 得 \(H-H'=BQ\)。第 3 节的 \(l_\rho,r_\rho\) 公式仍成立，只把步前第一块均匀振幅比改为 \(p+hs\)。由 \(ae<0\) 得 \(\Delta(q)>0\) 对 \(0<q<1\) 成立。式 (10) 以及 \(W(\rho)>0\) 仍成立。若 \(B>0\)，改动后的端点公式为
\[
 d[W(\rho)-W(0)]=K(Ue s^+-Va s)>0 .
\]
若 \(B=0\)，仍有 \(P(0)=0\)。故由凹性得到 (1)。这些论证不包括所有全局步，特别是层差反向变号 \(a>0>e\) 时，不能直接套用第 5 节的端点符号。

## 8. 不经逐块求逆的另一种证明

还可以用[两轮稿第 4 节](para-example.md)的配方直接核对第 1 节及第 6 节。这给出较短的证书，与逐块求逆法相互核对。沿用本文从 1 开始的下标。设 \(0<\rho<1,\ \delta\le\phi\le\pi\)，步前、步后使用第 2 节的角度势和单块取等关系。令
\[
 g=p-p^+=s^+-s=(r+r^+)/M,\qquad
 \eta=\frac{2(A_\phi-C_\phi-MB_\phi)}{K b\,g}.
\]
使用 \(r,r^+>0\)。因
\(A_\phi-C_\phi-MB_\phi=2\sqrt b\sin(\delta/2-\phi)\le-2\)，有 \(\eta<0\)。由单块反射取等，记 \(\Delta_j=D_j^+-D_j\)，则
\[
 \Delta_1 p=(D_1^+-\eta)g,\qquad
 -\Delta_2 s=(D_2^+-\eta)g,\qquad
 \Delta_3 r=(D_3^+-\eta)M g .
\]
这些式子可从 \(\mathcal D f=F_S\mathcal D^+ F_S f\) 在三维基上逐项展开，反射前势向量为 \((A_\phi,-C_\phi/\sqrt h,-B_\phi)\)。只需 \(D_1^+>0,\ p>0\) 即有 \(\Delta_1>0\)。由 \(r_f>0\) 有
\[
 \Delta_3=\frac{2 r_f\sin\delta}{\sqrt K\, r r^+}>0.
\]
而 \(\Delta_2\ge0\) 可由 (2) 给出，或在第 6 节由 \(B K s^+=2\rho H\) 验证。

令 \(T_j=(D_j^+-\eta)(\eta-D_j)/\Delta_j\)，其中 \(\Delta_j=0\) 时取 \(T_j=0\)，此时 \(D_j=D_j^+=\eta\)。由上式
\[
 T_1=(\eta p-A_\phi)/g,\qquad
 T_2=(C_\phi/h-\eta s)/g,\qquad
 T_3=(\eta r+B_\phi)/(Mg).
\]
直接相加得到 \(T_1+hT_2+M^2T_3=0\)。当 \(Q=p+s>0\)，有
\[
 T_2-T_1=\frac{(K-2)/h-\eta Q}{g}>0 .
\]
又 \(\eta-D_3=\Delta_3 r^+/(M g)>0\)，所以 \(T_3>0\)。当 \(s>0\) 时 \(D_2\le D_2^+\le\eta\)，故 \(T_2=-(\eta-D_2)s/g\le0\)。若 \(s\le0\) 而 \(D_2=D_3,\ s\ge-r/M\)，则
\[
 T_3-T_2=(\eta-D_3)(r/M+s)/g\ge0 .
\]
把任意向量 \(z\) 在翻相位置的部分记为 \(y=P_S z\)。由 \(\|\Pi_0 y\|^2\le(\rho/K)\|y\|^2\) 及 \(\|(\Pi_0+\Pi_1)y\|^2\le\rho\|y\|^2\)，结合 \(T_1\le T_2\le T_3\) 知
\(\sum_j T_j\|\Pi_{j-1} y\|^2\ge0\)。再由两轮稿的配方即得 (1)。本证明覆盖第 6 节在实际旋转上 \(Q>0,\ D_1^+>0,\ r_f>0,\ \delta\le\phi\le\pi\) 的情形。
