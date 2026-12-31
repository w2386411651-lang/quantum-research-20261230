# 任意分拆的逐块上界，含单点块

RuoyuLiu，接续[逐块函数计划](plan-unequal-arbitrary-transition.md)、[逐块代价的联合构造](capacity-arbitrary-joint.md)、[两侧旋转](capacity-access-upper.md)和[矩阵可行性判据](capacity-arbitrary-upper.md)。本地理论稿，待独立复核。

## 1. 结论

共有 \(S\) 个地址，分成 \(K\ge1\) 个非空块，块长分别为 \(n_i\)，和为 \(S\)。考虑两个单槽标准位查询问题。

- 输入为全空或恰有一个标记，要求零错误地报告空或标记所在块。
- 另有一个可查的外部大块，长为 \(A\ge S\)，全体恰有一个标记，要求零错误地报告所在块。

允许辅助系统、相干闲置和任意已知控制。令
\[
 \begin{gathered}
 h=S^{-1/2},\quad t=h^2,\quad e_i=1/n_i,\quad p_i=n_i/S,\quad
 u_i=\sqrt{p_i},\quad \Pi=I-uu^*,\\
 p=\pi/2,\qquad \beta=2\arcsin h,\quad
 T=\lceil p/\beta\rceil,\qquad \Delta=T\beta-p .
 \end{gathered}
\]
第一种问题取 \(\lambda=0\)，第二种取
\(\lambda=\arcsin(1/\sqrt A)/\arcsin h\)。写
\[
 \begin{aligned}
 E&=\frac{\pi(1-\lambda^2)}8+
         \frac{1+\lambda^2}{8\lambda}\sin(\pi\lambda),\qquad E(0)=\pi/4,\\
 f(x)&=5/2-4x+3x^2/2=(1-x)+3(1-x)^2/2,\\
 \mathcal F&=\sum_{i=1}^K\min_{0\le x\le1}
                       \{E p_i x^2+h f(x)\}.
 \end{aligned}                                                       \tag{1}
\]
这里 \(\mathcal F\) 就是[联合构造](capacity-arbitrary-joint.md)的 \(W_E(\mathcal P)\)。有 \(0\le \mathcal F\le E\le\pi/4\)，其中第一项上界用 \(x=1\)，第二项上界用 \(\sin(\pi\lambda)\le\pi\lambda\)。

**定理。** 存在绝对常数 \(C_*,S_0>0\)。当 \(S\ge S_0\) 时，
\[
              \boxed{\quad S\Delta\ge\mathcal F+C_*h
              \quad\Longrightarrow\quad
              \text{最少查询次数为 }T .\quad}                        \tag{2}
\]
常数对所有整数分拆及 \(0\le\lambda\le1\) 一致。允许任意数量的单点块。这里的 \(O(h)\) 是 \(S\Delta\) 这一尺度的绝对误差。若 \(\mathcal F\) 自身也在 \(h\) 的量级，式 (2) 不给出相对精度。

只判空或分清两侧至少需要 \(T\) 次，见[两侧下界](capacity-unequal-threshold.md)第 4 节。若 \(\Delta>2h^2\)，仅查小侧即可在 \(T\) 次中认出具体地址或报告空，见[两侧旋转](capacity-access-upper.md)第 2 节。因此下文限于 \(0\le\Delta\le2h^2\)。证明的要点是按不同块长保留不同的终态均值。对终态均值较长的块，倒数第二轮主动减小变号振幅。这样可以使矩阵三角不等式留有余量，同时控制所有块合计的角度损失。

## 2. 终点参数和前缀

只用实向量，星号表示转置，向量范数为欧氏范数，矩阵范数为算子范数。\(M,\Lambda\) 是待定的绝对常数，先设 \(1\le M\le\Lambda,\ \Lambda h\le1/16\)。取
\[
 \begin{aligned}
 x_i&=\min\{1,4h/(2Ep_i+3h)\},\qquad
 a_i=\max\{x_i,\sqrt{\Lambda h}\},\qquad D=\operatorname{diag}(a_i),\\
 \eta&=\|Du\|,\qquad g=D^2u/\eta,\qquad \Phi=(D^2-gg^*)^{1/2},\\
 \mathcal H&=\{i:a_i\ge3/4\},\qquad \mathcal L=\{i:a_i<3/4\}.
 \end{aligned}                                                       \tag{3}
\]
\(x_i\) 是式 (1) 逐项的极小点。由 \(f\) 递减，
\[
 \begin{gathered}
   \Lambda h\le\eta^2\le1,\qquad
   \sum_{i\in\mathcal H}p_i\le16\eta^2/9,\qquad
   E\eta^2+h\sum_i f(a_i)\le\mathcal F+E\Lambda h,\\
   a_i<1\quad\Longrightarrow\quad e_i<2Eh .
 \end{gathered}                                                       \tag{4}
\]
最后一式由 \(h<2Ep_i\) 和 \(p_i e_i=t\) 得到。特别地，所有单点块都取 \(a_i=1\)。在以下各估计中，除显式写出的系数外，隐含常数均与 \(M,\Lambda\) 无关。这是因为 \(\eta\ge\sqrt{\Lambda h}\)、\(M t/\eta^2\le h\)，并且单独保留了含 \(t/\eta^2\) 的项。

对每块，将有标记输入的算法态在该块内取平均并乘 \(\sqrt{n_i}\)，把结果按块排成列。用 \(M_0,M_1,M_2\) 分别表示最后两步之前、中间和完成后的列矩阵。本文的目标是 \(M_2^*M_2=D^2\)，并使这些列都与外部输入态或空态正交。块内的差异方向会放在另外的正交空间。

**前缀数据。** 前 \(T-2\) 次取[两侧旋转](capacity-access-upper.md)第 3 节的完整单纯形方案，方向参数为 \(\varepsilon=h\eta\)。最后两次只查询小侧。空输入问题记空态为 \(N\)。外部大块可查时，记此刻归一化的大侧均值为 \(N\)，大侧其余差异空间全程留在与小侧正交的闲置方向。前缀给出
\[
 \begin{aligned}
 N^*M_0&=P u^*,\qquad
 G_0:=M_0^*M_0=c^2\Pi+(P^2+\eta_0^2)uu^*,\\
 P&=4-h(S\Delta-E\eta^2)+O(h^2),\qquad
 \eta_0=\eta+O(h),\qquad c=1+O(h^2).
 \end{aligned}                                                       \tag{5}
\]
这里 \(P\) 为前缀小侧均值在 \(N\) 上的投影除以 \(h\)，\(\eta_0\) 为其垂直分量的长度除以 \(h\)。

简述这些估计的来源。若按基准旋转走到第 \(T\) 步，两侧均值的点乘为 \(-\Delta+h^2E\eta^2+O(h^4)\)，小侧均值的第二坐标为 \(-h\eta+O(h^3)\)。在末三处边界，小侧均值长 \(O(h)\)，完整单纯形系数为 \(1+O(h^2)\)，大侧均值为 \((1+O(h^2),O(h))\)。从第 \(T\) 步回退两次，基准每次小侧均值沿 \((1+O(h^2),O(h))\) 增加 \(2h+O(h^3)\)，大侧均值每次变化 \(O(h^2)\)。所以点乘共增加 \(4h+O(h^3)\)，小侧第二坐标共变化 \(O(h^2)\)。大侧均值归一化再除以 \(h\) 得到式 (5)。若小侧前缀均值为 \(b_0\)，则 \(c=\sqrt{(1-\|b_0\|^2)/(1-t)}\)。标记 \(x\) 在第 \(i\) 块时，定义
\[
 E_i=\frac1{\sqrt{n_i}}\sum_{x\text{ 在块 }i}|x\rangle,\qquad
 w_x=|x\rangle-E_i/\sqrt{n_i}.
\]
由完整单纯形分解，前缀态可写为 \((M_0)_i/\sqrt{n_i}+c w_x\)，其中 \(w_x\) 位于独立的块内零和空间。由此得到式 (5) 第一行以及
\[
               e_i(G_0)_{ii}+(1-e_i)c^2=1 .                        \tag{6}
\]
不同块内的差异空间彼此正交，均与 \(N\) 和 \(M_0\) 的列正交。单点时 \(w_x=0\)。

## 3. 从所需答案倒推末轮

有 \(D^2-gg^*=D(I-(Du)(Du)^*/\eta^2)D\succeq0\)，所以 \(\Phi\) 有定义，\(\Phi u=0,\ g^*u=\eta,\ \|g\|\le1\)。取与 \(N\) 正交的单位向量 \(Y\)，再取列矩阵 \(W\) 满足 \(W^*W=\Pi\) 且列空间与 \(N,Y\) 正交。以下所有块均值列及块均匀变号方向都取在块内零和空间与大侧差异空间的正交补中。令
\[
          M_2=Yg^*+W\Phi,\qquad V=N u^*-W .
\]
于是
\[
 M_2^*M_2=D^2,\quad N^*M_2=0,\quad V^*V=I,\quad
 N^*V=u^*,\quad V^*M_2=-\Phi .                                      \tag{7}
\]
在末轮以 \(V_i\) 为第 \(i\) 块均匀的负相位方向，以独立的块内零和方向配负相位响应。具体地，查询的正交变号方向为 \(V_i/\sqrt{n_i}+w_x\)。这些向量可整体映到真实查询地址，其余正交补闲置。取标记 \(x\) 的目标态为
\[
 \frac{(M_2)_i}{\sqrt{n_i}}-\sqrt{\frac{1-e_i a_i^2}{1-e_i}}\,w_x
                         \quad(n_i\ge2).
\]
单点块目标态直接取 \((M_2)_i\)，不定义分母为零的系数。目标态均为单位向量。不同块之间的内积和与空态或外部态的内积均为零。对目标态作一次同地址反射，得到末轮查询前的列矩阵
\[
 \begin{gathered}
 F_{2i}=2\big[\sqrt{(1-e_i)(1-e_i a_i^2)}+e_i\Phi_{ii}\big],
 \qquad F_2=\operatorname{diag}(F_{2i}),\qquad M_1=M_2+VF_2,\\
 G_1=M_1^*M_1=D^2-\Phi F_2-F_2\Phi+F_2^2,\qquad N^*M_1=u^*F_2 .
 \end{gathered}                                                       \tag{8}
\]
该式在单点块上给出 \(F_{2i}=2\Phi_{ii},\ (G_1)_{ii}=1\)。逆推只是指定已知向量族，实际算法的末次查询仍然正向执行。

## 4. 倒数第二轮可减小的振幅

令 \(F_1\) 为正对角矩阵，要求存在 \(U\) 满足
\[
 \begin{gathered}
 U^*U=I,\qquad M_0=M_1+UF_1,\qquad U^*N=s,\qquad
 s=F_1^{-1}(Pu-F_2u).
 \end{gathered}                                                       \tag{9}
\]
在这里 \(M_0\) 可以换成具有式 (5) 数据的任意等距副本。类似末轮，用 \(U_i\) 作为块均匀的负相位方向。取
\[
 F_{1i}^{\max}=
    \begin{cases}
     c+\sqrt{(1-e_i(G_1)_{ii})/(1-e_i)},& n_i\ge2,\\
     2,&n_i=1,
    \end{cases}
 \qquad F_{1i}=F_{1i}^{\max}-\mathbf 1_{i\in\mathcal H}\,M t/\eta^2 .  \tag{10}
\]
第 5 节会证明根号内为 \(1+O(h)\)，且 \(F_{1i}=2+O(h)\)。

**非单点块。** 将块内零和方向配上响应位
\(\nu_i|-\rangle+\sqrt{1-\nu_i^2}|+\rangle\)。记 \(X=U^*M_0\)，则式 (9) 给出
\[
 2 F_{1i} X_{ii}=(G_0)_{ii}+F_{1i}^2-(G_1)_{ii}.
\]
标记 \(x\) 所在变号方向上的振幅是 \(e_i X_{ii}+(1-e_i)c\nu_i\)。要使反射减去的系数为 \(F_{1i}\)，只需取
\[
 \begin{aligned}
 \nu_i&=\frac{F_{1i}^2-e_i((G_0)_{ii}-(G_1)_{ii})/(1-e_i)}
                 {2c F_{1i}}\\
      &=\frac{F_{1i}^2+c^2-\chi_i^2}{2c F_{1i}},\qquad
 \chi_i=\sqrt{\frac{1-e_i(G_1)_{ii}}{1-e_i}} .
 \end{aligned}                                                       \tag{11}
\]
第一式由反射方程两边乘 \(F_{1i}\)，再移去 \(e_i((G_0)_{ii}-(G_1)_{ii})\) 得到。第二式用了式 (6)。由于 \(c,\chi_i=1+O(h)\)，式 (10) 选取的 \(F_{1i}\) 介于 \(c-\chi_i\) 与 \(c+\chi_i\) 之间，且接近二。因此 \(0<\nu_i\le1\)。这样就在真实查询中实现了所需的振幅削减。

**单点块。** 此时没有块内零和方向，故不能使用式 (11)。由 \((G_0)_{ii}=(G_1)_{ii}=1\) 和式 (9) 直接有 \(2X_{ii}=F_{1i}\)。这正是沿唯一变号方向 \(U_i\) 反射所需的条件。该方向的投影由式 (9) 统一安排，单点处无需增加任何块内残差。式 (10) 中单点的数值二仅表示单位输入可有的最大反射系数。

这次查询后，各块均值列为 \(M_1\)。每个非单点块的零和部分仍具有 \(w_x\) 乘同一个响应向量的形式。该响应向量的平方长度由归一化唯一确定为 \((1-e_i(G_1)_{ii})/(1-e_i)\)，恰与式 (8) 的逆推态相同。因而可用同一个输入无关等距映射接到末次查询。相同 Gram 矩阵的两族向量可用等距映射逐个对应，补维后扩成酉操作。此处包括 \(N\) 和所有外部态，大侧差异空间始终另行闲置。

### 4.1. 只须验证长度的三角不等式

对于实向量 \(w=y+\tau u,\ y\perp u\)，定义
\[
 \begin{aligned}
 A_w&=\big(c^2\|y\|^2+\eta_0^2\tau^2\big)^{1/2},\\
 B_w&=\big(\|(\Pi F_2-\Phi)w\|^2+|g^*w|^2\big)^{1/2},\\
 C_w&=\big(\|F_1w\|^2-|s^*F_1w|^2\big)^{1/2}.
 \end{aligned}                                                       \tag{12}
\]
若 \(\|s\|\le1\)，则式 (9) 的可行性等价于对全部 \(w\) 有
\[
                       |A_w-B_w|\le C_w\le A_w+B_w .                 \tag{13}
\]
事实上，投影到 \(N^\perp\) 后，\(M_0,M_1\) 作用在 \(w\) 上的长度分别为 \(A_w,B_w\)，差向量应有长度 \(C_w\)。这用到 \(\Pi W^*=W^*\) 及式 (7)、(8)。反之，若能实现这三种长度，按式 (5)、(8) 加回 \(N\) 分量，取 \(U=(M_0-M_1)F_1^{-1}\)，即得式 (9)。在 \(N^\perp\) 内可用等距映射把实现的第二组列对准已选定的 \(M_1\) 的正交分量。

为说明充分性，设三种平方长度的 Gram 矩阵分别为 \(L_A,L_B,L_C\)。两个列矩阵的交叉 Gram 可以写成 \(L_A^{1/2}J L_B^{1/2}\)，其中 \(\|J\|\le1\)。反过来每个这样的 \(J\) 都能实现，例如第一组列取 \(\binom{L_A^{1/2}}0\)，第二组列取 \(\binom{J}{(I-J^*J)^{1/2}}L_B^{1/2}\)。只需交叉 Gram 的对称部分等于 \((L_A+L_B-L_C)/2\)。由[矩阵可行性判据](capacity-arbitrary-upper.md)第 4 节式 (12)、(13) 的凸分离和极分解证明，当 \(L_A,L_B\) 正定时，这恰等价于
\(\left|A_w^2+B_w^2-C_w^2\right|\le2A_wB_w\) 对全部 \(w\) 成立。该证明中的两个正定因子在此分别取 \(L_A^{1/2},L_B^{1/2}\)，不要求它们交换。若有奇异情形，同时给 \(L_A,L_B\) 加 \(\epsilon I\)，保持 \(L_C\) 不动。两长度之和不减，差的绝对值不增。令 \(\epsilon\downarrow0\)，由算子范数单位球的紧性取极限即可。

## 5. 按块估计振幅，按地址平均损失

令 \(d_i=1-a_i,\ \ell_i=a_i-\Phi_{ii}\)。先证明
\[
 \ell_i\ge0,\qquad \sum_i\ell_i\le1,\qquad
              \ell_i\le 2p_i/\eta^2\quad(i\in\mathcal H).             \tag{14}
\]
由 \(\Phi^2\preceq D^2\) 得 \(\Phi\preceq D\)，可用平方根的积分表示
\(\sqrt{x}=\pi^{-1}\int_0^\infty x(x+s)^{-1}s^{-1/2}\,ds\)
和正定矩阵求逆反序验证。\(D^2\) 减去一个秩一正半定矩阵得到 \(\Phi^2\)。按特征值从大到小排列，\(\Phi^2\) 的第 \(j\) 个特征值至少为 \(D^2\) 的第 \(j+1\) 个，因为前 \(j+1\) 个特征方向张成的空间与 \(g^\perp\) 的交至少有 \(j\) 维。开平方后相加即得
\(\operatorname{tr}(D-\Phi)\le\|D\|\le1\)。令 \(H=D-\Phi\)。由 \(0\preceq H\preceq I\) 和 \(DH+HD-H^2=gg^*\)，有
\[
            (2a_i-1)\ell_i\le 2a_i\ell_i-(H^2)_{ii}
                        =g_i^2=a_i^4p_i/\eta^2 .
\]
这证明式 (14)。尤其
\[
                        \sum_i p_i e_i\ell_i\le t .                   \tag{15}
\]

置 \(\delta_{2i}=2-F_{2i}\)。非单点块由式 (8) 有
\[
 \delta_{2i}=2e_i\ell_i+
 \frac{2e_i d_i^2}
 {1-e_i a_i+\sqrt{(1-e_i)(1-e_i a_i^2)}} .
\]
单点块只有第一项。第二项只在 \(a_i<1\) 时出现，此时 \(e_i<2Eh\)。于是
\[
 \delta_{2i}=2e_i\ell_i+e_i d_i^2+O(t),\qquad
 0\le\delta_{2i}\le2e_i\ell_i+C_1 h d_i^2 .                          \tag{16}
\]
下文 \(C_1,C_2,\ldots\) 均为绝对正常数。对 \(\mathcal L\) 有 \(e_i=O(h)\)，对 \(\mathcal H\) 有 \(e_i\ell_i\le2t/\eta^2\)。故 \(\delta_{2i}=O(h)\)，且
\[
 F_{2i}-a_i\ \ge\
 \begin{cases}
    1+1/10,&i\in\mathcal L,\\
    1-4t/\eta^2,&i\in\mathcal H .
 \end{cases}                                                        \tag{17}
\]
在第二行用了 \(d_i-C_1 h d_i^2\ge0\)。

式 (8) 给出
\[
               (G_1)_{ii}=(F_{2i}-a_i)^2+2F_{2i}\ell_i .             \tag{18}
\]
因此对 \(\mathcal L\) 有 \((G_1)_{ii}\ge1\)，对 \(\mathcal H\) 有 \((G_1)_{ii}\ge1-8t/\eta^2\)。又
\[
 \begin{aligned}
 e_i((G_1)_{ii}-1)
     &=e_i\big[(2-a_i)^2-1\big]+O(e_i\ell_i+t)\\
     &=O(h) .
 \end{aligned}
\]
第一步使用 \(e_i\delta_{2i}=O(e_i\ell_i+t)\)，因为 \(d_i>0\) 时 \(e_i^2=O(t)\)。非单点有 \(1-e_i\ge1/2\)，所以式 (11) 的根号内为 \(1+O(h)\)。由式 (5)、(10) 得 \(F_1=2I+O(h)\)，并有
\[
 F_{1i}\le
 \begin{cases}
   2+C_2 t,&i\in\mathcal L,\\
   2-(M-C_2)t/\eta^2,&i\in\mathcal H .
 \end{cases}                                                        \tag{19}
\]
对式 (10) 的未削减量展开平方根，
\[
    2-F_{1i}^{\max}=
           \frac{e_i}2\big[(2-a_i)^2-1\big]+O(e_i\ell_i+t).           \tag{20}
\]
其中把首项里的 \(1/(1-e_i)\) 换成一只损失 \(O(t)\)，因为 \((2-a_i)^2-1\ne0\) 时 \(e_i=O(h)\)。在单点块上，式 (20) 两边的主项都为零，直接成立。

记 \(\delta_{1i}=2-F_{1i}\)。由式 (15)、(16)、(20)，
\[
 \sum_i p_i(\delta_{1i}+\delta_{2i})
       =t\sum_i f(a_i)+M\frac{t}{\eta^2}\sum_{i\in\mathcal H}p_i+O(t).
                                                                         \tag{21}
\]
这是使用 \(\sum p_i e_i\ell_i\) 而非逐项使用 \(\max_i e_i\) 的地方。由式 (4)，主动减小的振幅合计不超过 \(16Mt/9\)。这里没有限制 \(K\) 的增长速度。

由式 (5)、(9)，逐项有
\[
 \frac{s_i}{u_i}=
    1+\frac{\delta_{1i}+\delta_{2i}-h(S\Delta-E\eta^2)}2+O(t).
\]
各 \(\delta_{ji}=O(h)\)，所以 \(\|s-u\|=O(h)\)。平方后求和并用式 (21)，
\[
 \boxed{\quad
 1-\|s\|^2=h\left[S\Delta-E\eta^2-h\sum_i f(a_i)\right]
                -M\frac{t}{\eta^2}\sum_{i\in\mathcal H}p_i+O(t).
 \quad}                                                              \tag{22}
\]
给定任意固定 \(J>0\)，在 \(M,\Lambda\) 确定后，把式 (2) 的 \(C_*\) 选得大于
\(J+(\pi/4)\Lambda+16M/9\) 再加式 (22) 的误差常数。由式 (4) 有
\[
                       Jt\le1-\|s\|^2\le C_3 h .                    \tag{23}
\]
右端来自 \(\|s-u\|=O(h)\)，与 \(J,C_*\) 无关。以下证明可预先选定 \(M,\Lambda,J\)，使式 (23) 足以保证式 (13)。

## 6. 同时检验所有方向上的三角不等式

令 \(r=\|y\|\)，\(r_{\mathcal H}^2=\sum_{i\in\mathcal H} y_i^2\)，\(r_{\mathcal L}^2=r^2-r_{\mathcal H}^2\)。记 \(L_C=F_1(I-ss^*)F_1\)。由第 5 节的一致估计，
\[
       L_C=4\Pi+O(h),\qquad |y^*L_Cu|\le C_4hr,\qquad
                 Jt\le u^*L_C u\le C_4 h .                          \tag{24}
\]
下界因 \(I-ss^*\succeq JtI\) 且 \(\|F_1u\|\ge1\)。所有矩阵的误差都按算子范数计，例如 \(F_1-2I\) 为对角矩阵，\(ss^*-uu^*\) 用 \(\|s-u\|=O(h)\) 即可控制。

### 6.1. 差不超过第三边

将式 (12) 的头两项看作向量
\((cy,\eta_0\tau)\) 和
\(((\Pi F_2-\Phi)w,\eta\tau+g^*y)\)
的长度。由 \(0\preceq\Phi\preceq I,\ \Phi u=0,\ \|g\|\le1\) 得
\[
 \begin{aligned}
 |A_w-B_w|
 &\le\sqrt{\|(\Pi-\Phi)y\|^2+|g^*y|^2}+C_5h(r+|\tau|)\\
 &\le\sqrt2\,r+C_5h(r+|\tau|).
 \end{aligned}
\]
故充分小的 \(h\) 下，\((A_w-B_w)^2\le3r^2+C_6t\tau^2\)。另一方面，式 (24) 给出
\[
    C_w^2\ge(4-C_7h)r^2-2C_4hr|\tau|+Jt\tau^2
             \ge \tfrac72 r^2+(J-C_8)t\tau^2 .
\]
第二步用平方配方。取 \(J>C_6+C_8\) 即可保证式 (13) 的左边。

### 6.2. 两边之和不小于第三边

取 \(M>C_2+1\)。由式 (19)、(24)，
\[
 \begin{aligned}
 C_w^2
 &\le \|F_1y\|^2+2C_4hr|\tau|+C_4h\tau^2\\
 &\le 4r^2+C_9t\,r_{\mathcal L}^2
     -(M-C_2)\frac{t}{\eta^2}\,r_{\mathcal H}^2
              +C_{10}h(r|\tau|+\tau^2).
 \end{aligned}                                                       \tag{25}
\]
这里 \((M-C_2)t/\eta^2\le h\)，所以平方后的负项可保留所写系数。

先处理 \(\eta|\tau|>10r\)。式 (5) 及 \(\eta\ge\sqrt{\Lambda h}\) 保证 \(\eta/2\le\eta_0\le2\eta\)。由式 (12)、(24)，
\[
 A_w\ge\tfrac12\eta|\tau|,\qquad
 C_w\le3r+\sqrt{C_4h}|\tau|
      \le\left(\tfrac3{10}+\sqrt{C_4/\Lambda}\right)\eta|\tau|.
\]
取 \(\Lambda\) 充分大即有 \(A_w\ge C_w\)。这覆盖了 \(r=0,\ \tau\ne0\)。

余下 \(\eta|\tau|\le10r\)，零向量情形直接成立，可设 \(r>0\)。对 \(A_w\) 利用
\(A_w-cr=\eta_0^2\tau^2/(A_w+cr)\)，在此范围内分母至多 \(24r\)，得
\[
                  A_w\ge(1-C_{11}t)r+\sigma\eta^2\tau^2/r ,          \tag{26}
\]
其中可取 \(\sigma=1/100\)。把 \(B_w\) 的向量分量投影到 \(y/r\) 上，利用 \(\Phi\preceq D\)、\(y\perp u\)、\(F_2=2I+O(h)\) 和式 (17)，有
\[
 \begin{aligned}
 B_w&\ge \frac{y^*(F_2-\Phi)y+\tau y^*(F_2-2I)u}{r}\\
    &\ge r+\frac{r_{\mathcal L}^2}{10r}
                -4\frac{t\,r_{\mathcal H}^2}{\eta^2 r}-C_{12}h|\tau|.
 \end{aligned}                                                       \tag{27}
\]
用平方根的切线界 \(C_w\le2r+(C_w^2-4r^2)/(4r)\)，结合式 (25) 至 (27) 得
\[
 \begin{aligned}
 A_w+B_w-C_w
 &\ge \frac{r_{\mathcal L}^2}{10r}
       +\left(\frac{M-C_2}{4}-4\right)
                         \frac{t\,r_{\mathcal H}^2}{\eta^2 r}
       +\sigma\frac{\eta^2\tau^2}{r}\\
 &\hspace{12mm}-C_{13}\big(tr+h|\tau|+h\tau^2/r\big).
 \end{aligned}                                                       \tag{28}
\]
使用
\[
 C_{13}h|\tau|\le\frac{\sigma}{4}\frac{\eta^2\tau^2}{r}
                 +\frac{C_{13}^2}{\sigma}\frac{tr}{\eta^2},
 \qquad
 C_{13}h\tau^2/r\le (C_{13}/\Lambda)\eta^2\tau^2/r .
\]
由于 \(\eta\le1\)，\(tr\le tr/\eta^2\)。令
\(C_{14}=C_{13}+C_{13}^2/\sigma\)。先取 \(M\) 使
\((M-C_2)/4-4>C_{14}\)，再令 \(\Lambda\ge M\) 足够大，使
\(C_{13}/\Lambda<\sigma/4\) 且满足上段大 \(|\tau|\) 情形的要求。于是式 (28) 中涉及 \(r_{\mathcal H}^2\) 和 \(\tau^2\) 的项都非负，剩余不低于
\[
                    \left(\tfrac1{10}-C_{14}t/\eta^2\right)
                               r_{\mathcal L}^2/r \ \ge\ 0
\]
对充分小的 \(h\) 成立。这就完成了式 (13) 的右边。即使所有块都为单点，\(\mathcal L\) 为空，式 (28) 仍然有效。

## 7. 误差和精确性的界限

先在 \(M\le\Lambda,\ \Lambda h\le1/16\) 下统一取以上各估计常数，再按第 6 节选定 \(M,\Lambda,J\)。由第 5 节确定 \(C_*\)，最后选 \(S_0\) 保证小量估计及 \(\Lambda h\le1/16\)。故整个过程没有按具体块数或最短块长另选误差常数。

式 (2) 给出的余量保证式 (13) 在所有方向上成立，从而式 (9) 精确可行。第 4 节和第 3 节依次完成最后两次查询，末端的跨块内积与外部内积都严格等于零。展开只参与参数存在性的证明。该上界覆盖单点与长块混合的情形，不声称式 (2) 的反向不等式也由本构造得到。
