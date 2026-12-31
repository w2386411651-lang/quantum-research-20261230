# 逐块代价如何在同一套查询中实现

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[逐块临界函数计划](plan-unequal-arbitrary-transition.md)。本地理论稿，待独立复核。

## 1. 定理和短块处理

小侧 \(S\) 个地址任意分成非空小块，要求精确报块。允许全空或恰有一个标记，空时要报告全空。也可另设一个大块 \(A\ge S\)，此时承诺全局恰有一个标记，可查两侧，标记在大块时只须报告大块。每轮一次标准位查询。记
\[
 \begin{gathered}
 h=S^{-1/2},\quad p=\pi/2,\quad \beta=2\arcsin h,\quad
 T=\lceil p/\beta\rceil,\qquad \Delta=T\beta-p,\qquad d=S\Delta,\\
 \lambda=\arcsin(1/\sqrt A)/\arcsin h,\qquad
 E=\frac{\pi(1-\lambda^2)}8+
         \frac{1+\lambda^2}{8\lambda}\sin(\pi\lambda).
 \end{gathered}
\]
空或单标记时取 \(\lambda=0,\ E=\pi/4\)。统一有 \(0\le E\le\pi/4\)。对任一分拆 \(\mathcal P\)，令
\[
 f(x)=5/2-4x+3x^2/2,\qquad
 W_E(\mathcal P)=\sum_{n\in\mathcal P}\min_{0\le x\le1}
                   \{ E(n/S)x^2+h f(x)\}.                            \tag{1}
\]
每个块单独计一次，等长块重复计。极小点是 \(\min(1,4/(3+2Enh))\)。

**定理。** 存在绝对常数 \(C,S_0\)。对所有 \(S\ge S_0\) 和所有分拆，
\[
                   d\ge W_E(\mathcal P)+C\sqrt h
                          \quad\Longrightarrow\quad Q=T .           \tag{2}
\]
证明使用一个允许局部精确定位的构造。[直接构造](capacity-arbitrary-direct.md)另研究如何减小余量。无论哪种构造，精确性均来自有限维等距映射。

若 \(d>2\)，由[大块可查上界](capacity-access-upper.md)第 2 节可直接定位小侧地址。分辨两侧至少需 \(T\) 次。以下设 \(d\le2\)。取绝对常数 \(M\) 充分大，置 \(\gamma=M\sqrt h\)，要求 \(S\) 充分大使 \(\gamma<1/4\)。

将短于 \(\sqrt S/4\) 的所有块合并成一个特殊组，在此组内输出具体地址。原来各短块的极小点均为一，故其代价之和等于 \(E\) 乘该组的地址占比。若组存在而占比不足 \(\gamma\)，从其他块顺次拨入若干地址，直到至少 \(\lceil\gamma S\rceil\) 个。末个被切块若剩下不足 \(\sqrt S/4\) 个地址，则把它全部拨入。新拨入的占比至多为 \(\gamma+O(h)\)。每个剩余块的极小值不大于原值，由式 (1) 的逐点单调性可见。若没有短块则不设特殊组。此后普通组能确定原块，特殊组由具体地址确定原块。

重新编号各组，写
\[
 \begin{gathered}
 n_i=\text{组长},\quad p_i=n_i/S,\quad u_i=\sqrt{p_i},\quad
 e_i=1/n_i,\quad \Pi=I-uu^*,\quad 1\le i\le K,\\
 e_i\le4h,\qquad K\le 4/h,\qquad p_i e_i=h^2.
 \end{gathered}
\]
普通组将式 (1) 的极小点截到 \([\gamma,1-\gamma]\) 得 \(a_i\)，特殊组取 \(a_i=1\)。置 \(D=\operatorname{diag}(a_i)\)，\(\eta=\|Du\|\)。由 \(|f'|\le4\) 及 \(Kh\le4\)，有绝对常数 \(C_1\) 满足
\[
      \gamma\le\eta\le1,\qquad
      W'=E\eta^2+h\sum_i f(a_i)\le W_E(\mathcal P)+C_1\gamma .        \tag{3}
\]
下文若有特殊组，它的占比至少为 \(\gamma\)。

## 2. 最后两次查询之前

采用[大块可查上界](capacity-access-upper.md)第 3 节的两侧旋转，参数 \(\varepsilon=h\eta\)。大块不存在时，空态不动。记前 \(T-2\) 步后的大侧均值或空态为 \(a\)，小侧均值为 \(b\)，完整小侧单纯形系数为 \(\zeta\)。定义
\[
 N=\frac a{\|a\|},\qquad P=\frac{N^* b}h,\qquad
 \eta_0=\frac{\|(I-NN^*)b\|}h,\qquad c=\frac{\zeta}{\sqrt{1-h^2}} .
\]
在 \(0\le\eta\le1,\ 0\le d\le2\) 时一致有
\[
            P=4-h(d-E\eta^2)+O(h^2),\qquad
        \eta_0=\eta+O(h),\qquad c=1+O(h^2).                          \tag{4}
\]
具体地，若仍按原旋转走完，终点满足
\(a_T^*b_T=-\Delta+E h^2\eta^2+O(h^4)\)、\(b_{T,y}=-h\eta+O(h^3)\)。
在末两步附近，大侧均值为 \((1+O(h^2),O(h))\)，大侧差异系数为 \(O(h)\)，小侧均值为 \(O(h)\)，\(\zeta=1+O(h^2)\)。这些由旋转对参数的有界导数、横向分量的奇性和归一得到。每步 \(a\) 改变 \(O(h^2)\)，\(b\) 的水平增量为 \(-2h+O(h^3)\)，竖直增量为 \(O(h^2)\)。代回上式便得式 (4)。

记 \(E_i\) 为各组均匀单位向量，若 \(x\) 属于组 \(i\)，设 \(w_x=|x\rangle-E_i/\sqrt{n_i}\)。组内零和空间与均值空间正交。把各组均值乘 \(\sqrt{n_i}\) 排成矩阵 \(M_0\)，则此时各小侧输入态为
\[
 \begin{gathered}
      (M_0)_i/\sqrt{n_i}+c w_x,\qquad N^*M_0=P u^*,\\
      M_0^*M_0=c^2\Pi+(P^2+\eta_0^2)uu^* .
 \end{gathered}                                                       \tag{5}
\]
事实上，在地址零和空间上原始差异是 \(c(|x\rangle-h\sum_j u_j E_j)\)，按组求均值即得式 (5)。大侧自身的差异空间始终正交闲置。最后两步只查询小侧，对大侧输入的查询作用为恒等。式 (4)、(5) 本身不需要关于组长的假设。

## 3. 从正确答案逆推一轮

设
\[
      g=D^2u/\eta,\quad \Phi=(D^2-gg^*)^{1/2},\qquad
      C_i=\sqrt{(1-e_i a_i^2)/(1-e_i)} .
\]
因 \(\|Du/\eta\|=1\)，根号内半正定。且 \(\Phi u=0,\ \|g\|\le1,\ g^*u=\eta\)。取单位向量 \(Y\perp N\)，取 \(W\) 把 \(u^\perp\) 等距地嵌入 \(\{N,Y\}^\perp\)，在 \(u\) 方向为零，故 \(W^*W=\Pi\)。这些方向均正交于组内零和空间和大侧差异空间。设
\[
           M_2=Yg^*+W\Phi,\qquad V=Nu^*-W .
\]
于是 \(M_2^*M_2=D^2,\ N^*M_2=0,\ V^*V=I,\ V^*M_2=-\Phi\)。要求 \(x\) 的终态为
\[
                       (M_2)_i/\sqrt{n_i}-C_i w_x .
\]
这些向量归一，不同组终态正交，且正交于大侧各态。特殊组内 \(a_i=C_i=1\)，不同地址的内积为 \(1/n_i-1/n_i=0\)。故达到目标便足够。

让 \(V_i\) 对应于 \(E_i|-\rangle\)，将组内零和空间也放入同一个负相位响应分支。一次查询对 \(|x\rangle|-\rangle\) 的变号是自身的逆。因此倒推后所需的均值矩阵和组内系数为
\[
 \begin{aligned}
  F_{2i}&=2\left[\sqrt{(1-e_i)(1-e_i a_i^2)}+e_i\Phi_{ii}\right],\\
  M_1&=M_2+V F_2,\qquad F_{2i}-C_i,\\
  N^*M_1&=u^* F_2,\qquad J=(I-NN^*)M_1=Yg^*+W(\Phi-\Pi F_2).
 \end{aligned}                                                       \tag{6}
\]
\(F_j\) 表示相应的对角矩阵。定义倒数第二次的反射量
\[
          F_{1i}=c+\sqrt{\frac{1-e_i\|(M_1)_i\|^2}{1-e_i}} .          \tag{7}
\]
由逆推归一可知根号总有意义。

## 4. 有限判据与查询实现

定义三个实对称矩阵
\[
 \begin{aligned}
    H&=c^2\Pi+\eta_0^2uu^*,\quad G=J^*J,\\
    L&=F_1^2-(Pu-F_2u)(Pu-F_2u)^* .
 \end{aligned}                                                       \tag{8}
\]
若 \(F_1\) 正定，\(L\succeq0\)，且对每个实列向量 \(z\)，下列三个长度满足三角不等式，则式 (6)、(7) 可由两次查询实现，
\[
            A_z=\sqrt{z^*Hz},\qquad B_z=\|Jz\|,\qquad R_z=\sqrt{z^*Lz}.
                                                                        \tag{9}
\]

**矩阵三角引理。** 对任意实半正定 \(H,G,L\)，式 (9) 的逐方向三角条件等价于存在同一实空间中的两个列组 \(B,J\)，满足
\[
       B^*B=H,\qquad J^*J=G,\qquad (B-J)^*(B-J)=L .
\]
必要性即欧氏三角不等式。先设 \(H,G\) 正定。两列组间的交叉内积可以取 \(G^{1/2}XH^{1/2}\)，其中 \(X\) 为任意压缩算子。具体地，把 \(J\) 放在上半部为 \(G^{1/2}\)，令 \(B\) 的两部分为 \(XH^{1/2},(I-X^*X)^{1/2}H^{1/2}\)。所以只需此交叉内积的对称部分为 \((G+H-L)/2\)。由[凸分离与秩一方向](capacity-arbitrary-upper.md)第 4.1 节，取其中 \(F=G^{1/2}\)、右因子为 \(H^{1/2}\)，该节极分解证明只需两因子实对称正定。它把条件恰好化为
\[
                 |z^*(G+H-L)z|\le2 A_z B_z .
\]
平方展开即与三角条件等价。对奇异情形，将 \(G,H\) 同时加 \(\delta I\)，两长度之和增加、差的绝对值不增，故仍满足条件。令 \(\delta\downarrow0\)，在固定的 \(2K\) 维空间中取收敛子列。若预先指定了 \(J\)，可用共同等距映射把所得第二列组对齐到它，必要时增添辅助维度。引理得证。

将引理用在 \(N^\perp\) 中，避开所有差异空间，取
\[
    \widetilde M_0=NPu^*+B,\qquad
    U=(\widetilde M_0-M_1)F_1^{-1}.
\]
由式 (8) 有 \(U^*U=I\)。\(\widetilde M_0,N\) 的 Gram 矩阵就是式 (5)，故可通过已知酉操作把各列对齐。以 \(U_i\) 为倒数第二轮的负相位均匀方向，即送到 \(E_i|-\rangle\)，并把 \(w_x\) 也放入此分支。用 \(U_i\) 为单位向量和列相减式得
\[
    2 F_{1i} U_i^*(\widetilde M_0)_i
       =\|(\widetilde M_0)_i\|^2-\|(M_1)_i\|^2+F_{1i}^2 .
\]
用起点归一化和式 (7) 化简为
\[
            F_{1i}=2\left(e_i U_i^*(\widetilde M_0)_i+c(1-e_i)\right).
\]
右边恰是实际反射量。查询后的均值组正好等于 \(M_1\)，组内系数为 \(c-F_{1i}\)，由归一知其绝对值与 \(F_{2i}-C_i\) 相同。在各组零和空间中独立调号，随后用式 (6) 的查询方向即达目标。两次的坐标映射均对 \(N\) 与全部均值同时执行，各次查询在大侧输入上都不变号。因此对齐不要求已知标记，所有辅助方向可通过有限扩维提供。

## 5. 平均方向的精确余量

写 \(\ell_i=a_i-\Phi_{ii}\)。由 \(0\preceq\Phi\preceq D\)，有 \(\ell_i\ge0\)。这里用到平方根保持半正定序，可对
\[
       X^{1/2}=\frac1\pi\int_0^\infty t^{-1/2}X(X+tI)^{-1}\,dt
\]
逐项应用正定矩阵取逆的反序性，积分恒等式由对角化得到。又 \(D^2\) 减一个秩一半正定矩阵后，本征值交错。具体地，把 \(D^2\) 的前 \(j+1\) 个本征方向的张成空间与 \(g^\perp\) 相交，至少留下 \(j\) 维，其 Rayleigh 商至少是第 \(j+1\) 大本征值。开平方再逐项求和即得 \(\sum_i\ell_i\le\max_i a_i\le1\)。

展开式 (6)、(7)，一致有
\[
 \begin{aligned}
 F_{2i}&=2-e_i(1-a_i)^2+O(h^2+e_i\ell_i),\\
 \|(M_1)_i\|^2&=a_i^2+F_{2i}^2-2F_{2i}\Phi_{ii}
                   =(2-a_i)^2+O(h+\ell_i),\\
 F_{1i}&=2-\tfrac12 e_i((2-a_i)^2-1)+O(h^2+e_i\ell_i).
 \end{aligned}                                                       \tag{10}
\]
两矩阵都为 \(2I+O(h)\)，且 \(F_1\) 正定。下文矩阵误差按算子范数计。以 \(p_i\) 为权的余项平均为 \(O(h^2)\)，因为 \(\sum_i p_i e_i\ell_i\le h^2\)。由式 (8) 得
\[
 \begin{aligned}
 L&=4\Pi+O(h),\\
 u^*Lu&=\sum_i p_i F_{1i}^2-\left(P-\sum_i p_i F_{2i}\right)^2
       =4h(d-W')+O(h^2).
 \end{aligned}                                                       \tag{11}
\]
最后一步使用 \((1-x)^2+((2-x)^2-1)/2=f(x)\)。选 \(C\ge C_1 M+1\)，式 (2)、(3) 给 \(u^*Lu\ge3h^{3/2}\)。

## 6. 对每个方向验证三角不等式

写 \(z=y+\tau u,\ y\perp u\)。先由式 (5)、(6)、(8) 得
\[
 \begin{aligned}
   A_z&=\|(\eta\tau,y)\|+O(h)\|z\|,\\
   B_z&=\|(\eta\tau+g^*y,(2\Pi-\Phi)y)\|+O(h)\|z\|.
 \end{aligned}                                                       \tag{12}
\]
因 \(\|g\|\le1,\ \|\Pi-\Phi\|\le1\)，两长度之差的绝对值至多为 \(\sqrt2\|y\|+O(h)\|z\|\)。其平方至多 \(3\|y\|^2+O(h^2)\tau^2\)。同时由式 (11)，
\[
 z^*Lz\ge (4-O(h))\|y\|^2-O(h)|\tau|\|y\|+3h^{3/2}\tau^2 .
\]
交叉项至多耗去 \(\|y\|^2/2+O(h^2)\tau^2\)。故充分大时 \(L\succeq0,\ R_z\ge|A_z-B_z|\)。

再看两长度之和。若有特殊组 \(s\)，由 \(y=\Pi y\) 得 \(|y_s|^2\le(1-p_s)\|y\|^2\le(1-\gamma)\|y\|^2\)。普通组上的质量因此至少为 \(\gamma\|y\|^2\)，无特殊组时也成立。于是
\[
       \|\Phi y\|^2\le\|Dy\|^2\le(1-\gamma^2)\|y\|^2,\qquad
       B_z\ge (1+\gamma^2/2)\|y\|-O(h)\|z\| .
\]
第二式利用 \(\Phi\) 在 \(u^\perp\) 上的谱界及式 (12)。又由式 (4)、(8)，
\[
          A_z^2\ge(1-O(h^2))\|y\|^2+(\gamma^2/4)\tau^2 .
\]
展开 \((A_z+B_z)^2\) 并用 \(A_z\ge c\|y\|\)，得到
\[
          (A_z+B_z)^2\ge 4\|y\|^2+c_0\gamma^2\|z\|^2-C_0 h\|z\|^2 .
\]
这里可固定 \(c_0=1/8\)，所有误差常数与 \(M,C\) 无关。由式 (11)，先取 \(M\) 充分大，再取 \(C\ge C_1M+1\)，最后取 \(S_0\) 充分大，就有 \(A_z+B_z\ge R_z\)。这完成式 (9) 和定理的证明。近似展开只用来检验不等式的方向，真正查询采用式 (4) 之前的实际旋转值以及式 (6)、(7) 的精确数值。
