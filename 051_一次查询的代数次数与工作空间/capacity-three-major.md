# 主序的已证范围与不过半分拆的严格下界

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[主序检查计划](plan-unequal-three-major.md)和[三次边界计划](plan-unequal-three.md)。本地理论稿，待独立复核。

## 1. 结论

在 \(N\) 个地址中恰有一个标记。每次一个标准位查询，允许任意相干控制、闲置、工作空间和中途测量，要求保证报出标记所在块。记最小最坏查询次数为 \(Q(n)\)。长度分拆 \(n_1\ge n_2\ge\cdots\) 按降序排列，缺项补零。若总长相同，且 \(x\) 的每个前缀和都至少为 \(y\) 的对应前缀和，记 \(x\succeq y\)。问题是这能否推出 \(Q(x)\le Q(y)\)。

这里给出以下结果。

1. 全部 \(N\) 上，\(Q\le2\) 的集合向主序较大的一侧封闭。在 \(N\le22\) 上，完整次数满足上述主序单调性。
2. 对所有 \(n_1\le N/2\)，有
\[
 Q(n)\ \ge\ \left\lceil\frac{\pi/4}{\arcsin\sqrt{2/N}}\right\rceil .
                                                                    \tag{1}
\]
这适用于奇数总长及不能将整块拼成两个等长集合的情形。例如不过半且 \(N\ge30\) 时至少需要四次。
3. 若严格不过半，则在未取整的角度下界上还可增加一项。固定正实比例的[连续最优值](capacity-continuum-lower.md)满足
\[
   V(n)>\frac\pi4\sqrt{N/2}\qquad(n_1<N/2).
                                                                    \tag{2}
\]
在 \(n_1=N/2\) 时恰为等号，在 \(n_1>N/2\) 时严格小于右端。故跨越一半的比较对连续值成立。
4. 对充分大的整数 \(N\)，只要 \(x_1\ge N/2>y_1\)，就有 \(Q(x)\le Q(y)\)。这条有限次数结论甚至不要求后续各个前缀和有序。其证明要保留第 3 项中对变化比例仍有效的余量。

[第 4 章](capacity-three-half.md)进一步给出所有规模的跨半数比较，[第 1 章](capacity-three-small.md)把三次可行性的主序关系扩展到所有规模。一般主序问题仍待解决。[前卷的逐次查询转移](capacity-access-transfer.md)已有等分及虚拟等分的比较。这里取两个方向，重点是把严格不过半的余量保留下来。

## 2. 已有小次数分类中的主序

直接使用[小规模完整分类](capacity-continuum-example.md)。\(Q=0\) 对应单块。对 \(Q\le1\)，\(N\le4\) 时全部可行，较大 \(N\) 时只需检查是否至多两块且第二块长至多二。若 \(y\) 至多两块，主序条件已强制 \(x\) 至多两块且第二块不更大。

现在设 \(Q(y)\le2,\ x\succeq y\)。

- \(N\le10\) 无限制。\(N=11\) 时，若 \(x_1<4\)，则 \(y\) 前三块都必须为 3，故 \(x\) 前三块也都是 3。
- \(N=12\) 时，若 \(x_1<5\)，则 \(y=(4,4,4)\)，只能 \(x=y\)。
- \(N=13\) 时，若 \(x_1<7\)，则 \(y\) 只能是 \((6,5,2)\) 或 \((6,6,1)\)。前两项之和至少为 11 且前三项之和为 13，故 \(x\) 也只能在这两项中选。
- \(N\ge14\) 时，若 \(N-x_1>5\)，必须有 \(x_1=y_1=N-6\)，故 \(x_2\ge y_2\)。分类中的条件原样保留。

对三次，\(N\le20\) 全部可行。\(N=21\) 且 \(x_1<5\) 时，\(Q(y)\le3\) 强制 \(x_1=y_1=4,\ x_2\ge y_2\ge3\)。\(N=22\) 时只须考虑 \(x_1\le5,\ x_2\le4\)。若 \(y_1=5\)，则只能 \(y_2=y_3=4\)，由前三项之和得 \(x_2=x_3=4\)。否则 \(y\) 前五项必须全为 4。要使 \(x\) 前五项之和至少为 20，若 \(x_1=4\) 就须五项全为 4，若 \(x_1=5\) 就须 \(x_2=x_3=4\)，因为 \(5+4+3+3+3<20\)。这些都在可行集中。其余次数由 \(N\le22\) 一律至多四次得到。

## 3. 由平面方向构造虚拟的两列

令 \(p_i=n_i/N\)，设 \(p_1\le1/2\)。给各块选实平面单位向量 \(z_i\)，满足
\[
              \sum_i p_i z_i=0,\qquad
              \Sigma=\sum_i p_i z_i z_i^*,\qquad
              \kappa=\lambda_{\max}(\Sigma),\qquad
              \zeta=\frac{1-\kappa}{\kappa}.
\]
\(\operatorname{tr}\Sigma=1\)，故 \(1/2\le\kappa\le1,\ 0\le\zeta\le1\)。\(p_1=1/2\) 时第一块与其余各块取相反单位向量即可。若 \(p_1<1/2\)，可选 \(\kappa<1\)。对于整数分拆还可同时保证
\[
                         \zeta\ge\frac3{4N}.                        \tag{3}
\]
证明如下。反复合并最短两块，直到剩三组。在五组及以上时最短两组占比之和至多为 \(2/5\)，在四组时至多为 \(1/2\)，等号只可能四组全相等。后一个特例直接在正方形的四个顶点取单位向量，此时 \(\kappa=1/2\)。对剩余三组，设占比为 \(a\ge b\ge c>0,\ a<1/2\)，可用三角形的三条有向边的单位方向。同组原块取同一方向。

记该三角形面积为 \(F\)。按二阶子式展开及海伦公式，
\[
 \det\Sigma=\sum_{i<j}p_i p_j\det(z_i,z_j)^2
       =\frac{4F^2}{abc}
       =\frac{(1-2a)(1-2b)(1-2c)}{4abc}.
\]
这里中间两式按三个合并组计算。由 \(b+c=1-a,\ (1-a)/2\le b\le a\)，有 \(bc\ge a(1-2a)\)。所以
\[
 \frac{\det\Sigma}{1-2a}
   =\frac{4-(1-2a)/(bc)}{4a}\ \ge\ \frac{4a-1}{4a^2}\ \ge\ \frac34 .
\]
对整数分拆 \(1-2a\ge1/N\)，又 \(\zeta\ge\kappa(1-\kappa)=\det\Sigma\)，得到式 (3)。

**虚拟两列。** 纯化并补闲置，在全空输入的随动坐标中将工作空间实化。地址 \(x\) 所在块的方向记为 \(z(x)\)，标记在 \(x\) 时的算法态为 \(\psi_x\)。令
\[
    b=\frac1N\sum_x\psi_x,\quad
    a=\frac1N\sum_x z(x)\otimes\psi_x,\quad
    b_\pm=b\oplus(\pm a).
\]
起点 \(b\) 为共同单位向量，\(a=0\)。终点异块工作态相互正交，按同块合并求和并用 \(\|z_i\|=1\)，得 \(\|b\|=\|a\|\)，即 \(b_+\perp b_-\)。

令标签态 \(\Psi=N^{-1/2}\sum_x |x\rangle\otimes\psi_x\)。标签算子 \(\ell,L\) 的第 \(x\) 列分别为 \(1/\sqrt N,\ z(x)/\sqrt N\)，故
\[
 \ell L^*=0,\qquad LL^*=\Sigma,\qquad
 R=I-\ell^*\ell-L^*L\succeq0 .
\]
默认在工作空间张量恒等。将标签等距嵌入 \((\ell,L,\sqrt R)\) 的直和，得到 \((b,a,\xi)\)，其中
\(\xi=\sqrt R\Psi,\ \|\xi\|^2=1-\|b\|^2-\|a\|^2\)。
在每步中地址增量 \(\Delta\psi_x\) 两两正交，所以
\[
 \langle\Delta b_+,\Delta b_-\rangle=0,\qquad
 \|\Delta b_\pm\|^2=\frac2{N^2}\sum_x\|\Delta\psi_x\|^2=:d_*,
 \qquad
 \|\Delta\xi\|^2=(N/2-1)d_* .
\]
这正是[单步矩阵条件](capacity-continuum-finite.md)中两列各长 \(N/2\) 时的条件。若 \(N\) 为奇数，上述关系仍为实数恒等式。以下直接证明所需角度下界，并量化 \(\kappa<1\) 的收益。

## 4. 保留每轮没有参加旋转的余量

设 \(N>2\)，置
\[
             \beta=2\arcsin\sqrt{2/N},\qquad
             \delta=1/\sqrt{N-2}.
\]
用长度 \(\beta\) 的时间插值一轮。令 \(P_x\) 为本轮查询地址 \(x\) 并在响应负号态的投影，允许有正交的闲置补空间。在扇区 \(P_x\) 中，上节嵌入把地址标签 \(|x\rangle\) 送到
\[
 \sqrt{2/N}\,d_x\oplus\sqrt{1-2/N}\,r_x,\quad
 d_x=(1,z(x))/\sqrt2,\qquad r_x=\sqrt R|x\rangle/\sqrt{1-2/N}.
\]
\(d_x,r_x\) 都是单位向量。变号恰是沿此方向的反射。令 \(J_d,J_r,J_z\) 分别把各 \(P_x\) 中的工作分量附上 \(d_x,r_x,z(x)\) 标记并求和，定义域取各 \(P_x\) 的正交直和。三者都是等距映射。

写一轮起始的 \(W=(b,a)\) 和 \(\xi\) 为
\[
       W= W_\perp+J_d U,\qquad \xi=\xi_\perp-J_r V ,
\]
其中 \(W_\perp,\xi_\perp\) 分别与对应映射的像正交。按反射公式，轮末 \(W\) 为下面插值在 \(s=\beta\) 处的值，
\[
         W(s)= W_\perp+J_d(U\cos s+V\sin s),\qquad 0\le s\le\beta .
\]
标签嵌入可在每轮边界重用，故 \(W\) 各段连续衔接。由 \(J_d\) 的两部分均给出一半的平方长度，
\[
 \|\dot b\|^2=\|\dot a\|^2
     =\tfrac12\big(1-\|b\|^2-\|a\|^2-\|\xi_\perp\|^2\big).
                                                                    \tag{4}
\]

**余量估计。** 对整轮任意时刻，
\[
             \|\xi_\perp\|^2\ \ge\
                   \zeta\,(\|a(s)\|-\delta)_+^2 .                   \tag{5}
\]
这里 \(x_+=\max(x,0)\)。由 \(LR=(I-\Sigma)L\)，谱分解给出 \(L\sqrt R=\sqrt{I-\Sigma}\,L\)。在轮初代入 \(\xi_\perp=\sqrt R\Psi+J_r V\)，得到
\[
       L\xi_\perp=\sqrt{I-\Sigma}\,
                         (a(0)+\delta J_z V).
\]
括号内的向量与 \(a(s)\) 之差是
\[
       2^{-1/2}J_z\big((1-\cos s)U+(\tan(\beta/2)-\sin s)V\big).
\]
因 \(0\le s\le\beta<\pi\)，有
\[
       (1-\cos s)^2+(\tan(\beta/2)-\sin s)^2
                                  \le\tan^2(\beta/2).
\]
又 \(\|U\|^2+\|V\|^2\le1\)，故差的范数不超过 \(\tan(\beta/2)/\sqrt2=\delta\)。使用
\(\|L\|=\sqrt\kappa\) 和 \(\sqrt{I-\Sigma}\succeq\sqrt{1-\kappa}\,I\) 即得式 (5)。

## 5. 角度下界

设 \(T\) 次查询精确成功。全程时间为 \(T\beta\)，只考虑从零到第一次 \(\|a\|=\|b\|\) 的时间 \(t_*\)。记
\[
             u=\|b\|+\|a\|,\qquad v=\|b\|-\|a\| .
\]
初值 \(u=v=1\)，末端 \(v=0\)，期间 \(0\le v\le1\)。由式 (4)，几乎处处
\[
     |\dot u|+|\dot v|\le
           \sqrt{2-u^2-v^2-2\|\xi_\perp\|^2}.                       \tag{6}
\]
因为两绝对值之和等于两个范数导数绝对值中较大者的两倍。

取 \(\epsilon>0,\ \bar u=\min(u,1)\)，令
\[
 F_\epsilon=\arcsin\frac{v}{\sqrt{2+\epsilon-\bar u^2}},\qquad
 D_\epsilon=\sqrt{2+\epsilon-\bar u^2-v^2}.
\]
关于 \(v\) 的偏导为 \(1/D_\epsilon\)。关于 \(u\) 的偏导在 \(u<1\) 时为
\(uv/[(2+\epsilon-u^2)D_\epsilon]\le u/D_\epsilon\)，在 \(u>1\) 时为零。在 \(u=1\) 的水平集上几乎处处有 \(\dot u=0\)。因此
\[
 \begin{aligned}
  1+\dot F_\epsilon
   &\ge 1-\frac{|\dot v|+|\dot u|}{D_\epsilon}
             +\frac{(1-u)_+|\dot u|}{D_\epsilon}\\
   &\ge \frac{\|\xi_\perp\|^2}{2+\epsilon}
             +\frac{(1-u)_+|\dot u|}{\sqrt{2+\epsilon}} .
 \end{aligned}
\]
后一步用了式 (6) 和 \(1-\sqrt{1-z}\ge z/2\) 于 \([0,1]\)。

置 \(x=(1-\min_{[0,t_*]}u)_+\in[0,1]\)，\(D=(1-2\delta)_+\)。积分再令 \(\epsilon\downarrow0\)，由式 (5) 得
\[
 \begin{aligned}
 T\beta-\pi/2
 &\ge \frac{x^2}{2\sqrt2}
             +\frac{\zeta}{8}\int_0^{t_*}(1-x-v-2\delta)_+^2\,dt\\
 &\ge \frac{12x^2+\zeta(D-x)_+^3}{24\sqrt2}.
 \end{aligned}                                                       \tag{7}
\]
第一项来自 \((1-u)_+^2/2\) 的总变差。第二行因为 \(v\) 从一到零且 \(|\dot v|\le\sqrt2\)，非负连续函数 \(g(v)\) 的时间积分至少为 \(\int_0^1 g(v)\,dv/\sqrt2\)，无需 \(v\) 单调。

式 (7) 已证式 (1)。\(N=2\) 时两个单点直接需要一次，也符合式 (1)。再用 \((D-x)_+^3\ge D^3-3D^2 x\)，将关于 \(x\) 的二次多项式配方，得到
\[
 \boxed{\quad
 T\beta\ \ge\ \frac{\pi}2+
    \frac{\zeta D^3}{24\sqrt2}
            \left(1-\frac{3\zeta D}{16}\right).
 \quad}                                                             \tag{8}
\]
当 \(N\ge7\) 且严格不过半时式 (3) 保证它严格强于未取整的两半下界。代 \(T=3\)，原下界已要求 \(N\le2\csc^2(\pi/12)=16+8\sqrt3<30\)。

## 6. 连续最优值与跨越半数的比较

**固定比例。** 对正有理分拆 \(n\) 统一放大为 \(L n\) 并令 \(L\to\infty\)，取能使各长度为整数的倍数。由[一致次数界](capacity-continuum-round.md)，\(Q(Ln)/\sqrt L\to V(n)\)。固定第 3 节的单位方向，不随倍数改变。式 (8) 给出
\[
 V(n)\ \ge\
        \frac\pi4\sqrt{N/2}
                +\frac{\sqrt N}{96}\,\zeta(1-3\zeta/16).
                                                                    \tag{9}
\]
此式也适用于正实分拆。严格不过半时，若第 3 节取到三个合并组，可用正有理比例逼近并保持分组，三角形仍非退化，且由行列式公式 \(\kappa,\zeta\) 连续。若取到等重的四个合并组，则可保持四组的占比均为 \(1/4\)，各组内分别以有理比例逼近。用[连续性](capacity-continuum-lower.md)取极限。恰好一半及更大时，已知 \(V(n)=(\pi/4)\sqrt{N-n_1}\)。于是得到式 (2)，也确定了与两半连续值相等的全部分拆。

**变化比例下的整数次数。** 设同一 \(N\) 上有分拆 \(x,y\)，且 \(x_1\ge N/2>y_1\)。若结论 \(Q(x)\le Q(y)\) 对任意大的 \(N\) 有反例，沿反例序列令 \(N\to\infty\)。写 \(S=N-x_1,\ A=x_1\)。若 \(S\) 有界，逐个查询小侧已与式 (1) 矛盾，故可设 \(S\to\infty\)。置
\[
       \gamma(s)=2\arcsin(1/\sqrt s),\qquad
       T(s)=\left\lceil\frac{\pi}{2\gamma(s)}\right\rceil .
\]
由[两侧判别与定位上界](capacity-unequal-threshold.md)和式 (1)，反例必须满足
\[
       T(S)+1\ge Q(x)>Q(y)\ge T(N/2)\ge T(S).
\]
因均为整数，\(Q(y)=T(N/2)=T(S)=:T\)。又 \(T(s)\sim(\pi/4)\sqrt s\)，故 \(S/N\to1/2,\ A/S\to1\)。另一方面，式 (8) 和式 (3) 给出
\[
 S\big(T\gamma(S)-\pi/2\big)
       \ \ge\ S\big(T\gamma(N/2)-\pi/2\big)
       \ \ge\ \frac{S}{24\sqrt2}\cdot\frac3{4N}\cdot D^3
                                         \left(1-\frac3{16}\right).
\]
右端下极限严格为正。但[两侧旋转定理二](capacity-unequal-threshold.md)在单槽下的充分条件为
\[
 S\big(T\gamma(S)-\pi/2\big)>
      E\big(\gamma(A)/\gamma(S)\big)+C_0/S
\]
时查询 \(T\) 次就可精确定位小侧地址或报告大块，\(C_0\) 是绝对常数。这里 \(E(1)=0\)，该条件右端趋于零。因此 \(Q(x)\le T\)，矛盾。此证明给出对所有充分大 \(N\) 的结论，没有从渐近常数推出具体的最早门槛。

另外，只要 \(x_1\ge N/2\) 且 \(x\succeq y\)，就总有 \(Q(x)\le Q(y)+1\)。若 \(y_1\le N/2\)，用式 (1) 即可。若 \(y_1\ge N/2\)，用两侧判别下界 \(Q(y)\ge T(N-y_1)\) 和 \(N-y_1\ge S\)。单块及 \(S\le1\) 可直接处理。以上不排除在两份都严格不过半、或最大块相同且不小于一半时仍需新的比较方法。
