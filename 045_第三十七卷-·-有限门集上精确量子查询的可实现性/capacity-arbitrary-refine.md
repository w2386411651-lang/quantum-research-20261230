# 任意分拆的有限必要条件与一致 \(O(h)\) 误差

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[误差阶计划](plan-unequal-arbitrary-extrema.md)、[逐块下界](capacity-arbitrary-weighted.md)和[可查询大块的必要条件](capacity-access-lower.md)。本地理论稿，待独立复核。

## 1. 结论

小侧 \(S\) 个地址分成 \(K\ge2\) 个任意非空块，长度 \(n_k\)，占比 \(p_k=n_k/S\)。每轮一次标准位查询，允许任意工作空间、相干控制、闲置与中途测量，要求最坏情形精确报出所在块。考虑两种承诺。

- 小侧可以全空或恰有一个标记。全空须报告空。此时置 \(\lambda=0\)。
- 另有一个可查大块，长 \(A\ge S\)，全局恰有一个标记。此时置 \(\lambda=\arcsin(A^{-1/2})/\arcsin(S^{-1/2})\)。

沿用[逐块下界第 1 节](capacity-arbitrary-weighted.md)的记号，
\[
 \begin{aligned}
 h&=S^{-1/2},\quad p=\pi/2,\quad\beta=2\arcsin h,\quad
 T=\lceil p/\beta\rceil,\quad L=T\beta=p+\Delta,\\
 E&=\frac{\pi(1-\lambda^2)}8+
                 \frac{1+\lambda^2}{8\lambda}\sin(\pi\lambda),
                 \qquad E(0)=\pi/4,\\
 B(e,y)&=\min_{0\le x\le1}\{ex^2+y(5/2-4x+3x^2/2)\}
 =\begin{cases}
 5y/2-8y^2/(2e+3y),&0<y\le2e,\\
 e,&y\ge2e,\ y>0 ,
 \end{cases}\\
 W_E&=\sum_{k=1}^K B(Ep_k,h).
 \end{aligned}
\]
这里 \(W_E\) 即前稿的 \(F_0\)。最少次数属于 \(\{T,T+1\}\)。

**定理。** 若 \(T\) 步可行，则充分大时
\[
                   \boxed{\ S\Delta\ge W_E-O(h).\ }                \tag{1}
\]
常数对 \(S,A,K\) 及整个分拆一致。允许单点块和占比接近一的块同时出现。第 2 至 5 节给出保留全部常数的有限必要条件，见式 (13)。若该式被严格违反，最少次数就是 \(T+1\)。当 \(W_E\) 也只有 \(O(h)\) 时，仅靠式 (1) 不保证有判别力。

## 2. 均值代价与正交分解

以下有限检验设
\[
                  E>0,\qquad 0\le\Delta<\beta/2,\qquad
                  1\le r,\quad 2r<T,\quad r\in\mathbb Z .
\]
先计算
\[
 \begin{aligned}
 b_*&=\sqrt{\Delta/E},\qquad h_*=(\beta-\Delta)/2,\qquad
 \bar E=Eh/h_*,\\
 \mathcal E&=\frac{\Delta+E\Delta(2b_*+\Delta)}{h h_*},\\
 X&=\begin{cases}
 0,&\lambda=0,\\
 (b_*+\Delta)\big[(\sin(\lambda p)/\lambda-2E)b_*
                      +\sqrt{2p\Delta}+\lambda\Delta\big],&\lambda>0 ,
 \end{cases}
 \qquad
 \Gamma=\frac{X+\sin\Delta}{\cos\Delta}.
 \end{aligned}                                                       \tag{2}
\]
纯化算法，补足闲置，在全空输入的随动坐标中记共同初态为 \(N\)，小侧各标记输入态的工作均值为 \(b(t)\)。使用[共同下界第 2 节](capacity-arbitrary-lower.md)的轮内插值，\(t\) 从零到 \(L\)。内积取实部。第 \(j\) 轮的 \(R_j=1-\|b\|^2-\|\dot b\|^2\ge0\) 在轮内恒定。令 \(B_0(t)=b(t)-N\cos t\)，有
\[
 \begin{aligned}
 \|b(p)\|&\le b_*,\qquad
       \bar E\,\|b(L)/h\|^2+\sum_{j=1}^T R_j/h\le\mathcal E,\\
 |N\cdot b(L)|&\le X,\qquad
       \int_0^L(\|B_0\|^2+\|\dot B_0\|^2)\,dt\le2\Gamma .
 \end{aligned}                                                       \tag{3}
\]
第一行是共同下界式 (3)、(4)。第二行在 \(\lambda>0\) 时为[可查大块下界式 (4)、(5)](capacity-access-lower.md)，推导只用均值运动、两侧速度正交以及两侧终端正交。在 \(\lambda=0\) 时有 \(N\cdot b(L)=0\)，将共同下界第 2 节的 \((N\cdot B_0/\sin t)'\) 积分至 \(L\) 即得。

在小侧地址标签空间，记 \(e_k\) 为第 \(k\) 块的均匀单位向量，\(e_0\) 为全小侧均匀单位向量。在基 \(e_1,\ldots,e_K\) 中令
\[
      u=(\sqrt{p_k})_{k=1}^K,\quad e_0=\sum_k u_k e_k,\quad
      \Pi=I-uu^*,\quad D_p=\operatorname{diag}(p_1,\ldots,p_K).
\]
取 \(\Pi D_p^{-1}\Pi\) 在 \(u^\perp\) 上的实标准正交本征基 \(z_1,\ldots,z_{K-1}\)，对应本征值 \(1/\rho_i\)。把 \(z_i\) 同时视为标签向量，在第 \(k\) 块的地址 \(x\) 上有 \(z_i(x)=z_{ik}/\sqrt{n_k}\)。令 \(Z_0\) 的列为这些基向量在块基下的坐标。则
\[
 \sum_i\rho_i z_i z_i^*
       =Z_0(Z_0^*D_p^{-1}Z_0)^{-1}Z_0^*
       \preceq D_p .                                                  \tag{4}
\]
这条矩阵不等式写在块基中。左右各乘 \(D_p^{-1/2}\) 后，左端就是到 \(D_p^{-1/2}Z_0\) 列空间的正交投影。将 \(p_k,\rho_i\) 分别按升序排列，压缩到余维一子空间的特征值交错给出 \(p_i\le\rho_i\le p_{i+1}\)。这也可直接由极小极大原理得到，将任一维数为 \(j+1\) 的试验子空间与 \(u^\perp\) 相交至少保留 \(j\) 维，再对倒数反序。因此
\[
 W_E-\tfrac52h\le\sum_i B(E\rho_i,h)\le W_E ,                         \tag{5}
\]
因为 \(B(e,h)\) 随 \(e\) 不减且不超过 \(5h/2\)。

第 \(j\) 步后的标签态为 \(\Psi_j=h\sum_x|x\rangle\otimes\psi_x\)，其中每个工作态 \(\psi_x\) 的范数都是一。所有标签算子默认张量工作空间恒等。由终点倒数，定义
\[
 \begin{aligned}
 Q_{i,l}&=z_i^*\Psi_{T-l}/h,\quad q_{i,l}=\|Q_{i,l}\|,\quad
 g_i=\bar E\rho_i,\quad b_i=\min(h,2g_i),\quad Z=\sum_i b_i,\\
 c_k&=\frac1{p_k}\sum_i b_i z_{ik}^2,\quad
 c_+=\max_k c_k,\qquad c_*=\max_k|c_k-Z|.
 \end{aligned}                                                       \tag{6}
\]
这里 \(b_i\) 是标量权重。\(e_k^*\Psi_T\) 对不同小块两两正交，故式 (4) 给出
\[
 \sum_i g_i q_{i,0}^2
 \le\bar E\sum_k p_k\|e_k^*\Psi_T/h\|^2
 =\bar E\|b(L)/h\|^2 .
\]
另由式 (4) 对角元和 \(b_i\le2\bar E\rho_i\) 有
\[
      \sum_k p_k c_k=Z,\qquad 0\le Z\le c_+\le2\bar E,\qquad
      \sum_i b_i |z_i(x)|^2=h^2 c_k \quad(x\text{ 在第 }k\text{ 块}).
\]
这使终点代价和每个地址上的权重同时受控。

## 3. 单轮恒等式

由终点倒数第 \(l\) 轮对应 \(j=T-l+1\)。记本轮小侧地址变号扇区的两两正交投影为 \(P_x\)，并置
\[
 P=\sum_xP_x,\qquad Jv=\sum_x|x\rangle\otimes P_xv,\qquad
 M=\sum_x |x\rangle\langle x|\otimes P_x,\qquad
 Y_l=(I-M)\Psi_{j-1}.
\]
则 \(\Psi_j=Y_l-M\Psi_{j-1}\)。这些算子均可随轮变化。令
\[
 \begin{aligned}
 g&=\sqrt{1-h^2},\quad \ell=h/g,\quad
 t_l=L-(l-1/2)\beta,\quad s_l=\sin t_l,\quad
 U_l=\dot b(t_l),\quad V_l=P b(t_l),\\
 \zeta_l&=\ell\cot t_l,\qquad
 B_l=\min(1,b_*+(l-1/2)\beta-\Delta)/g,\quad
 D_b=\beta+2(1/g-1).
 \end{aligned}
\]
前 \(2r\) 个倒数中点满足 \(\beta/2<t_l<p\)，故 \(0<\zeta_l<1\)，随 \(l\) 增大。沿用[可查大块下界第 4 节](capacity-access-lower.md)，
\[
 \begin{aligned}
 e'_l&=s_l+N\cdot U_l\ge0,\quad
 s_l^2-2e'_l\le\|U_l\|^2\le s_l^2,\qquad
 \sum_{l=1}^{2r}e'_l\le\frac{X+\sin\Delta}{2h},\\
 \sum_{l=1}^{2r}\|V_l+\cot t_l\,U_l\|^2&\le
                            \frac{2\Gamma}{\beta s_{2r}^2}.
 \end{aligned}                                                       \tag{7}
\]
具体地，\(\arccos(N\cdot b)\) 增长速度至多为一，故全部中点上 \(\|U_l\|\le s_l\)。用 \(2hU_l=b(j\beta)-b((j-1)\beta)\) 对全部轮次求和即得第一行。第二行用 \(V_l+\cot t_l\,U_l=P(B_0+\cot t_l\,\dot B_0)(t_l)\)、轮内 \(\|PB_0\|^2+\|P\dot B_0\|^2\) 恒定和式 (3)。

由[逐块下界第 3 节](capacity-arbitrary-weighted.md)的分解，
\[
 \begin{aligned}
 M\Psi_{j-1}&=-JU_l,\qquad
 Y_l=e_0\otimes\widetilde b_l-hJ\widetilde b_l+w_l,\\
 \widetilde b_l&=(I-P)b(t_l)+V_l/g,\quad
 Mw_l=0,\quad\|w_l\|^2=R_j,\quad
 \|\widetilde b_l\|\le B_l,\quad
 \|\widetilde b_{l+1}-\widetilde b_l\|\le D_b .
 \end{aligned}                                                       \tag{8}
\]
为核对符号，把输入写成
\(e_0\otimes(u_0+u_1)+(h e_0\otimes v-Jv)/g+w_l\)，
其中 \(Pu_0=0,\ Pu_1=u_1,\ Pv=v\)。中点有
\(V_l=g u_1+hv,\ U_l=-hu_1+gv\)，代入即得。末两个上界由 \(\|\dot b\|\le1\)、式 (3) 和 \(\|\widetilde b_l-b(t_l)\|\le1/g-1\) 给出。

定义
\[
 \begin{aligned}
 \nu_{i,l}&=z_i^*M\Psi_{j-1}/h,\quad H_l=\sum_i b_i\|\nu_{i,l}\|^2,\qquad
 \mathcal H=\ell\sqrt{\frac{2c_+\Gamma}{\beta s_{2r}^2}},\\
 M_{i,l}&=\tfrac12(1+\zeta_l)q_{i,l}^2+\tfrac12(1-\zeta_l)q_{i,l-1}^2 .
 \end{aligned}
\]
有 \(Q_{i,l}-Q_{i,l-1}=2\nu_{i,l}\)。展开加权平方并利用 \(z_i\perp e_0\) 得
\[
 M_{i,l}=(1-\zeta_l^2)\|\nu_{i,l}\|^2+
    h^{-2}\|z_i^*w_l-\ell z_i^*J(V_l+\cot t_l\,U_l)\|^2.
\]
由 \(z_i\) 正交且 \(b_i\le h\)，有 \(\sum_i b_i\|z_i^*w_l\|^2/h^2\le R_j/h\)。由不同 \(P_x\) 正交和式 (6)，有 \(\sum_i b_i\|z_i^*Jv\|^2/h^2\le c_+\|v\|^2\)。于是任取 \(0\le v_l\le1\)，由式 (3)、(7) 及向量直和上的三角不等式，
\[
 \sum_i g_i q_{i,0}^2+
 \sum_{l=1}^{2r} v_l\left[\sum_i b_i M_{i,l}-(1-\zeta_l^2)H_l\right]
 \le(\sqrt{\mathcal E}+\mathcal H)^2.                               \tag{9}
\]
此处把终点项作为直和中的独立分量加入。

## 4. 配对和相邻两轮的抵消

取
\[
 \begin{aligned}
 w'_j&=\frac{(r-j)(r-j+1)}{r(r+1)},\quad
 v_{2j+1}=v_{2j+2}=w'_j\quad(0\le j<r),\qquad w'_r=0,\\
 \alpha_l&=\tfrac12v_l(1+\zeta_l)+\tfrac12v_{l+1}(1-\zeta_{l+1})
                  \quad(0\le l\le2r).
 \end{aligned}
\]
\(\alpha_l\) 中下标越界的项直接省略。令
\[
 \begin{aligned}
 P_{i,0}&=\frac{4(\alpha_0+g_i/b_i)\alpha_1}
                     {\alpha_0+g_i/b_i+\alpha_1},\qquad
 P_j=\frac{4\alpha_{2j}\alpha_{2j+1}}
                  {\alpha_{2j}+\alpha_{2j+1}}\quad(1\le j<r),\\
 \omega_l&=-v_l(1-\zeta_l^2)+
 \begin{cases}
 P_j,&l=2j+1,\quad 1\le j<r,\\
 0,&\text{其他}.
 \end{cases}
 \end{aligned}                                                       \tag{10}
\]
利用 \(a\|v\|^2+b\|w\|^2\ge ab\|v-w\|^2/(a+b)\)，将 \(Q_{i,0},Q_{i,1}\) 配成首对，随后将 \(Q_{i,2j},Q_{i,2j+1}\) 配对，舍去末个未配对项。式 (9) 左端至少为
\[
           \sum_i b_i P_{i,0}\|\nu_{i,1}\|^2+\sum_l\omega_l H_l ,
\]
以下无特别标明的 \(l\) 求和均从 1 到 \(2r\)。

设 \(A_c\) 为标签对角算子，在第 \(k\) 块上取 \(c_k\)。由于 \(M\Psi_{j-1}\) 在不同地址上的工作分量正交，且同一地址在 \(\Psi_{j-1}\) 中的工作分量长度为 \(h\)，可得
\[
 \begin{aligned}
 H_l&=\langle M\Psi_{j-1},A_cM\Psi_{j-1}\rangle,\qquad
 0\le\|\nu_{i,l}\|^2\le1 ,\\
 Z-H_l&=\langle Y_l,A_cY_l\rangle\le c_+(1-\|U_l\|^2).
 \end{aligned}
\]
因为 \(\alpha_1\le1\)，故 \(P_{i,0}\le4\)。从式 (3)、(7) 得到
\[
 \begin{aligned}
 C_1&=4c_+\min\{h\mathcal E+B_1^2,\quad
                   1-s_1^2+(X+\sin\Delta)/h\},\\
 \sum_i b_iP_{i,0}+\sum_l\omega_l H_l
 &\le(\sqrt{\mathcal E}+\mathcal H)^2+C_1.
 \end{aligned}                                                       \tag{11}
\]
第一项上界用了 \(1-\|U_1\|^2=R_T+\|b(t_1)\|^2\)。

**保留轮间公共的标签态。** 将 \(A'=A_c-ZI\) 作中心化，故 \(\|A'\|=c_*\)，且对任意 \(j\) 有 \(\langle\Psi_j,A'\Psi_j\rangle=\langle e_0,A'e_0\rangle=0\)。定义
\[
      Z_l'=Y_l-e_0\otimes\widetilde b_l,\qquad
      \xi_l=(A'e_0)^*\Psi_{T-l}\quad(0\le l\le2r).
\]
用 \(2Y_l=\Psi_{T-l}+\Psi_{T-l+1}\)，得到
\[
 \begin{aligned}
 H_l&=Z\|U_l\|^2-\langle Y_l,A'Y_l\rangle,\\
 \langle Y_l,A'Y_l\rangle
 &=\widetilde b_l\cdot(\xi_{l-1}+\xi_l)
                         +\langle Z_l',A' Z_l'\rangle .
 \end{aligned}                                                       \tag{12}
\]
式 (8) 中 \(-hJ\widetilde b_l\) 与 \(w_l\) 正交，所以 \(\|Z_l'\|^2\le h^2/g^2+R_j\)。另一方面，\(\|(A'e_0)^*J\|\le h c_*\) 由各 \(P_x\) 正交得到。对本轮输入和输出均有
\[
 \max(\|\xi_{l-1}\|,\|\xi_l\|)
     \le c_*\big[h(1+1/g)+\sqrt{R_j}\big].
\]
例如输入可展开为 \(e_0\otimes\widetilde b_l+Z_l'-JU_l\)，其中第一项被 \((A'e_0)^*\) 消去。关键是式 (12) 的线性项在相邻两轮共用同一个 \(\xi_l\)。先把其系数相加，再取范数，上界分别为
\[
 \begin{aligned}
 d'_0&=|\omega_1|B_1,\qquad d'_{2r}=|\omega_{2r}| B_{2r},\\
 d'_l&=|\omega_l+\omega_{l+1}| B_l+|\omega_{l+1}|D_b
                                  \quad(1\le l<2r),\qquad
 d'=\max_{0\le l\le2r}d'_l .
 \end{aligned}
\]
由式 (3) 得 \(\sum_{l=0}^{2r}\|\xi_l\|\le c_*[(2r+1)h(1+1/g)+\sqrt{(2r+1)\,2h\mathcal E}]\)，这里选择相邻的 \(R_j\) 时每轮至多计两次。

## 5. 有限必要条件及无需求本征值的版本

令
\[
 \begin{aligned}
 \Omega&=\sum_l\omega_l s_l^2,\qquad
 C_2=c_*\bigg[
 \max_l|\omega_l|\,(2r h^2/g^2+h\mathcal E)
   +d'\Big((2r+1)h(1+1/g)+\sqrt{(2r+1)\,2h\mathcal E}\Big)\bigg],\\
 C_3&= Z\max(0,\max_l\omega_l)(X+\sin\Delta)/h .
 \end{aligned}
\]
式 (12) 中两项按上节估计后，总误差上界为 \(C_2\)。由式 (7)，\(\sum_l\omega_l Z\|U_l\|^2\ge Z\Omega-C_3\)。代入式 (11)，得到有限必要条件
\[
 \boxed{\qquad
             \sum_i b_i P_{i,0}+Z\Omega
       \ \le\ (\sqrt{\mathcal E}+\mathcal H)^2+C_1+C_2+C_3 .
 \qquad}                                                            \tag{13}
\]
从给定的分块和整数 \(r\) 即可计算。等长块时，每个 \(\rho_i=1/K\)，每个 \(c_k=Z\)，故 \(C_2=0\)。

**只按长度求和。** 若块数很大，可用下列稍弱版本。定义
\[
  y(e)=\min(h,2e),\qquad
  G(e)=y(e)\left[
  \frac{4(\alpha_0+e/y(e))\alpha_1}{\alpha_0+e/y(e)+\alpha_1}
                                      +\Omega\right]\qquad(e>0).
\]
若 \(G(h/2)\ge0\)，则 \(G\) 在 \((0,h/2]\) 上为非降线性函数，在 \([h/2,\infty)\) 上也非降。式 (13) 左端恰为 \(\sum_i G(\bar E\rho_i)\)，故由交错性可改用
\[
 \boxed{\quad
 \sum_{k=1}^K G(\bar E p_k)-G(\bar E\max_k p_k)
 \ \le\
 \left[(\sqrt{\mathcal E}+\mathcal H)^2+C_1+C_2+C_3\right]_
                           {c_+=c_*=Z=2\bar E}.
 \quad}                                                             \tag{14}
\]
右端只在各误差界中统一代换常数，因为 \(0\le c_k,Z\le2\bar E\)。算式 (14) 时只需每种长度及其重数，无须构造任何大矩阵。

若恰有两种占比 \(a,b\)，重数 \(m,n\)，满足 \(ma+nb=1\)，式 (13) 也容易直接计算。两类内部零和方向分别给出 \(m-1,n-1\) 个 \(\rho_i=a,b\)，余下方向在两类上分别取常数 \(\sqrt{nb/m},-\sqrt{ma/n}\)，所以
\[
 \begin{aligned}
 \rho_\circ&=ab/(nb^2+ma^2),\\
 c_a&=\big[(1-1/m)y(\bar E a)+(nb/m)y(\bar E\rho_\circ)\big]/a,\\
 c_b&=\big[(1-1/n)y(\bar E b)+(ma/n)y(\bar E\rho_\circ)\big]/b .
 \end{aligned}
\]

## 6. 一致误差的证明

由 \(0\le W_E\le E\le\pi/4\)，只须处理 \(S\Delta<W_E\) 的情形。这给出 \(E>0,\ \Delta\le E h^2,\ b_*\le h\)。取 \(r=\lfloor1/(8h)\rfloor\)。充分大时满足全部有限检验假设，且 \(s_{2r}\) 有绝对正常数下界。式 (2)、(6) 给出
\[
 \mathcal E=S\Delta+O(h),\quad
 \bar E=E+O(h),\quad X,\Gamma=O(h^2),\quad
 c_+,c_*,Z=O(1),\quad
 \mathcal H=O(h^{3/2}).
\]
以上各式对 \(\lambda\) 接近一仍一致，因为 \(b_*\le h\) 且 \(\sin(\lambda p)/\lambda\le p\)。

全段上 \(\zeta_l=O(h)\)，相邻 \(w'_j\) 之差为 \(O(h)\)。于是
\(\alpha_{2j},\alpha_{2j+1}=w'_j+O(h)\)（\(1\le j<r\)）。函数 \(4xy/(x+y)\) 对两个正变量的偏导均不超过四，故 \(P_j=2w'_j+O(h)\)。代回式 (10) 得 \(\max_l|\omega_l|=O(1)\)，且
\[
 |\omega_l+\omega_{l+1}|=O(h)\quad(2\le l<2r),\qquad
 |\omega_{2r}|=O(h^2).
\]
虽未对 \(l=1\) 要求抵消，但 \(B_1=O(h)\)。又 \(D_b=O(h)\)，故 \(d'=O(h)\)，进而 \(C_1,C_2,C_3=O(h)\)。这一步避免了把各轮的线性偏差先取绝对值再累加。

最后单独估计 \(\Omega\)。用[等分精化第 4 节](capacity-groups-refine.md)的正弦数列
\[
     u'_l=\sin(L-l\beta)/g,\qquad
     u'_{l-1}=(1+\zeta_l)s_l,\quad u'_l=(1-\zeta_l)s_l .
\]
因此 \(\sum_l v_l(1-\zeta_l^2)s_l^2=\sum_{l=0}^{2r}\alpha_l(u'_l)^2\)。对 \(m=2j,\ 1\le j<r\)，有
\[
 P_j s_{m+1}^2-\alpha_m(u'_m)^2-\alpha_{m+1}(u'_{m+1})^2
       =-\frac{(\alpha_m u'_m-\alpha_{m+1}u'_{m+1})^2}
                    {\alpha_m+\alpha_{m+1}} .
\]
\(\alpha_m\) 与 \(w'_{j-1}\) 同阶，\(\alpha_{m+1}\le w'_j\)，
\(|u'_m-u'_{m+1}|=O(h)\)，且
\[
 |\alpha_m-\alpha_{m+1}|=O(w'_{j-1}-w'_j+h w'_{j-1}),\qquad
          (w'_{j-1}-w'_j)^2/w'_{j-1}\le4/[r(r+1)] .
\]
故全体右端的绝对值之和为 \(O(1/r+rh^2)=O(h)\)。末个未配对项贡献 \(O(1/r^2)\)。首对有 \(\alpha_0=1/2+O(h^2),\ \alpha_1=1+O(h^2),\ u'_0,u'_1=1+O(h^2)\)，从而
\[
                          \Omega=-3/2+O(h).
\]
再用同一偏导上界和 \(Z=O(1)\)，
\[
 \begin{aligned}
 \sum_i b_iP_{i,0}+Z\Omega
   &=\sum_i b_i\left[\frac{4(1/2+g_i/b_i)}{3/2+g_i/b_i}-\frac32\right]+O(h)\\
   &=\sum_i B(\bar E\rho_i,h)+O(h)=W_E+O(h).
 \end{aligned}
\]
第二行用了 \(b_i=\min(h,2g_i)\)、式 (5) 和 \(B(e,h)\) 对 \(e\) 的 Lipschitz 常数至多一，且 \(\sum_i\rho_i\le1\)。式 (13) 右端为 \(S\Delta+O(h)\)，故式 (1) 得证。

## 7. 两种相差一倍的块长同时存在

取 \(S=98\,301\,600,\ A=147\,452\,400\)，小侧恰有 \(2\,400\) 个长 \(13\,653\) 的块和 \(2\,400\) 个长 \(27\,306\) 的块。两类各占小侧地址数的三分之一和三分之二。取 \(T=7787,\ r=1239\)。此时 \(0<\Delta<\beta/2\)，故 \(T=\lceil p/\beta\rceil\)。用 192 位 Arb 实球代入，得到下列向外放宽的区间。

| 量 | 下界 | 上界 |
|---|---:|---:|
| \(S\Delta\) | 0.26226685 | 0.26226686 |
| \(\bar E\) | 0.26998506 | 0.26998507 |
| \(\mathcal E\) | 0.26228439 | 0.26228440 |
| \(\Omega\) | −1.50038863 | −1.50038862 |
| \(d'\) | 0.00060226 | 0.00060227 |
| \(G(h/2)\) | 0.00005039 | 0.00005040 |
| 式 (14) 左端 | 0.26334824 | 0.26334825 |
| 式 (14) 右端 | 0.26274756 | 0.26274757 |
| 式 (13) 左端 | 0.26335573 | 0.26335574 |
| 式 (13) 右端 | 0.26248552 | 0.26248553 |

复算时可直接用 \(a=1/7200,\ b=1/3600,\ m=n=2400\)。先用式 (2)、(7)、(10) 附近的定义计算 \(2r\) 个中点和权重，再按第 4 节末尾取相邻两项的系数上界。式 (14) 左端为 \(2400G(\bar E/7200)+2399G(\bar E/3600)\)，右端的 \(\mathcal H,C_1,C_2,C_3\) 分别低于 \(0.00000113,\ 0.00005723,\ 0.00030830,\ 0.00009649\)。仅式 (14) 已严格违反，故该例最少需要 **7788 次**。式 (13) 用第 5 节的两类公式，给出更大裕量。这项结论只涉及理想查询模型。
