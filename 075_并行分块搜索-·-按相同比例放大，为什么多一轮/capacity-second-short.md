# 最优门槛相对全局集中方案的二阶修正

2026 年 12 月 29 日。RuoyuLiu，依据[多块极限计划及补充计划](plan-capacity-many.md)。本地理论研究稿，待独立复核。

## 1. 定理

唯一标记、等长分块、并行位查询，要求报告标记所在的块。固定轮数上限 \(T\ge1\) 和最坏输入成功率目标 \(0<A\le1\)，令块数 \(K\) 趋于无穷。记 \(c\) 为[连续分配模型](wide-limit.md)的最小预算比例，\(c_{\rm g}\) 为每轮都把所查地址集中到尽量少的块、沿最快全局角速度前进的方案达到同一目标的最小比例。允许与全程闲置作相干混合。

记
\[
 \begin{gathered}
 h=K^{-1/2},\quad \omega=\arcsin h,\quad
 \lambda=\arcsin\sqrt A,\quad a=K\sin^2\frac{\lambda-\omega}{2T},\\
 \beta_0=\lambda/T,\quad s_*=\sin\beta_0,\quad p_*=\cos\beta_0,\quad
 S_j=\sin(j\beta_0),\quad
 \Gamma_j=\frac{s_*}{2S_{j-1}S_j}\quad(2\le j\le T),\\
 w(x)=\{x\}(1-\{x\}),\qquad \tau(x)=1-2\{x\}.
 \end{gathered}
\]
花括号取小数部分。对 \(-1\le t\le1\) 置 \(t_+=\max(t,0)\)。定义
\[
 \mathcal B_1(t)=0,\qquad
 \mathcal B_j(t)=\frac{1}{\Gamma_j}
        \left(1-\frac{t_+^2}{1+\Gamma_j\mathcal B_{j-1}(t)}\right).
 \tag{1}
\]
各 \(\mathcal B_j\) 非负、有界且为 Lipschitz 函数。

**定理。** 对固定的 \(A,T\)，有
\[
 \begin{aligned}
 c_{\rm g}
 &= a+\frac{h w(a)}{T s_*}\\
 &\quad+\frac{h^2w(a)}{T^2s_*^2}
       \left(p_*+\tau(a)-T s_*\sqrt{\frac{1-A}{A}}\right)
       +O_{A,T}(h^3w(a)),
 \end{aligned} \tag{2}
\]
\[
 \boxed{\quad
 c_{\rm g}-c
      =\frac{h^2w(a)}{2T A s_*}\mathcal B_T(\tau(a))
       +O_{A,T}(h^3w(a)).
 \quad} \tag{3}
\]
误差一致覆盖 \(a\) 任意接近整数的情形。整数 \(a\) 时两者恰为 \(a\)，一轮时充分大的 \(K\) 上两者相等。若 \(T\ge2\) 且 \(\{a\}\) 留在 \((0,1)\) 的紧子区间，则改进量与 \(1/K\) 同阶。若 \(\{a\}\to0\)，\(\mathcal B_T(\tau(a))\to0\)，式 (3) 给出绝对误差控制。本文不对随 \(K\) 增长的 \(T\) 主张同一余项界。

例如零错误且 \(T\ge2\) 时，若 \(\{a\}\ge1/2\)，则 \(\mathcal B_T=1/\Gamma_T=2p_*/s_*\)，故
\[
 c=a+\frac{h w(a)}{T s_*}
     +\frac{h^2w(a)}{T^2s_*^2}\bigl[\tau(a)-(T-1)p_*\bigr]
     +O_T(h^3 w(a)).
\]
两轮零错误在整个相位区间上的改进为
\[
 c_{\rm g}-c=\frac{w(a)}{\sqrt2\,K}
                (1-\tau(a)_+^2)+O(w(a)K^{-3/2}).
\]

以下用[全块长取整定理](capacity-eventual.md)中的有限维极小问题证明。另一份[不依赖该定理的证明](capacity-second.md)从任意混合路径的角度损失入手。两份证明的递推相同，因为式 (1) 的右端可写成
\((1-t_+^2)/\Gamma_j+t_+^2\mathcal B_{j-1}/(1+\Gamma_j\mathcal B_{j-1})\)。

## 2. 先求集中门槛

对预算比例 \(\rho\) 置
\[
 \beta=2\arcsin\sqrt{\rho/K},\quad p=\cos\beta,\quad v=\sin\beta,
 \quad R_j=\sin(j\beta),\quad
 t=\tau(\rho),\quad r=\frac{2h\sqrt{w(\rho)}}v .
\]
终点三层质量记为 \(u_0,u_1,u_2\)。由读出公式，达标等价于存在路径使
\[
             F=\cos\omega\sqrt{u_0}-h\sqrt{u_1}\le\cos\lambda .
\]
若 \(F<0\)，与全程闲置混合可调至零。全局角界给出 \(c\ge a\)。在 \([a,a+1]\) 上，充分大 \(K\) 时 \(T\beta<\pi/2\)，因为 \(T\beta(a)=\lambda-\omega\) 且 \(\beta'=2h^2/v\)。集中方案给出
\[
 F_{\rm g}=\cos(T\beta+\omega)+hR_T(1-\sqrt{1-r^2}).
 \tag{4}
\]
若 \(a\) 为整数，则在 \(a\) 处取等。以下设 \(w(a)>0\)。在 \([a,\lceil a\rceil]\) 内上式严格递减，内部导数为
\(-2T\sqrt A\,h^2/s_*+O(h^3)\)。在 \(a\) 处高出目标 \(O(h^3w(a))\)，在右端严格低于目标。故
\[
 a\le c\le c_{\rm g}<\lceil a\rceil,\qquad
 \Delta=c_{\rm g}-a=O(h w(a)).
\]
换言之，整个 \([a,c_{\rm g}]\) 落在取整定理的有效区间且不跨整数。后文的大 \(O\) 常数只依赖 \(A,T\)。

在 \(F_{\rm g}(a+\Delta)=\cos\lambda\) 中展开，令 \(v_a=\sin\beta(a)\)，得
\[
 \Delta=\frac{h}{T v_a}\frac{\sin(\lambda-\omega)}{\sin\lambda}
                       w(a+\Delta)+O(h^3w(a)).
\]
确实，(4) 的第一项在 \(a\) 处斜率为 \(-2T h^2\sin\lambda/v_a\)，二阶导数为 \(O(h^4)\)。第二项展开根号并将 \(R_T,v\) 换回其在 \(a\) 处的值，误差为 \(O(h^5 w(a))\)。代入
\[
 w(a+\Delta)=w(a)+\tau(a)\Delta-\Delta^2,\qquad
 v_a=s_*-hp_*/T+O(h^2)
\]
即得 (2)。当 \(T=1\)，取整定理的极小问题只有集中首轮，故 \(c=c_{\rm g}\)。下文取 \(T\ge2\)，且 \(\rho\in[a,c_{\rm g}]\)。此时 \(0<r=O(h)\)，无需假设 \(r/h\) 有正下界。

## 3. 从相邻轮的乘子消去前缀

沿用[取整稿第 2 至 5 节](capacity-eventual.md)的记号。对其极小解，\(P_j=\cos\alpha_j\) 是第 \(j\) 轮后均匀层长度，\(Y_j\) 是与全局旋转平面正交的调整向量，\(i_j,o_j\) 是第三层的带符号输入输出坐标。这里 \(P_0=1,\ Y_1=0,\ P_1=p,\ L_1=v,\ o_1=rv\)。对 \(j\ge2\)，
\[
 \begin{gathered}
 B_j=\sqrt{1-P_{j-1}^2-\|Y_j\|^2},\qquad
 P_j=pP_{j-1}-vB_j,\qquad L_j=vP_{j-1}+pB_j,\\
 i_j=r B_j-\langle g,Y_j\rangle,\qquad
 o_j=r L_j+\langle g',Y_j\rangle,\qquad o_{j-1}\le i_j,\\
 \|g\|^2=\|g'\|^2=G=1-r^2,\qquad
 \langle g,g'\rangle=-J,\qquad J=t-pr^2.
 \end{gathered}
\]
极小解的相应坐标为正，因此可直接比较长度。这里的 \(B_j\) 是平面坐标，递推系数始终用 \(\mathcal B_j\) 表示。令
\[
 Q_T=\sqrt{1-P_T^2-o_T^2},\qquad F_*=\cos\omega\,P_T-hQ_T .
\]
取整稿证明该解可以实现，最优成功率为 \(1-[F_*]_+^2\)。

写 \(\ell_j=w_j o_j\)，其中 \(w_j\) 为取整稿的非负乘子，\(w_T=h/Q_T\)。由该稿 (9)、(11)、(12) 及互补性，
\[
 \begin{gathered}
 \ell_{j-1}=w_{j-1}i_j,\qquad
 \ell_{j-1}(o_{j-1}-i_j)=0,\qquad
 Z_jY_j=-\ell_j g'-\ell_{j-1}g,\\
 0\le\ell_{j-1}\le(1+o(1))\ell_j,\qquad
 Z_j\longrightarrow 2\sqrt A\,\Gamma_j>0.
 \end{gathered} \tag{5}
\]
由 \(o_T=O(r),\ Q_T\to\sqrt A\)，从末轮倒推得
\[
 \ell_j=O(hr),\qquad \|Y_j\|=O(hr).
\]
这还推出
\[
 \begin{aligned}
 &j\beta-\alpha_j=O(h^2r^2),\qquad
 L_j=R_j+O(h^2r^2),\qquad B_j=R_{j-1}+O(h^2r^2),\\
 &Z_j=2\sqrt A\,\Gamma_j+O(h),\qquad
 \ell_T=hr(1+O(h)).
 \end{aligned} \tag{6}
\]
第一行来自 \(P_j-\cos(\alpha_{j-1}+\beta)=v\|Y_j\|^2/(\sin\alpha_{j-1}+B_j)\)，因 \(j\ge2\) 时相关的正弦均有正下界。第二行中，\(o_T=rR_T+O(hr),\ Q_T=R_T+O(r^2)\) 给出 \(\ell_T\)。再由取整稿 (8) 从 \(a_TP_T=\cos\omega+w_TP_T=1+O(h)\) 倒推，各步 \(a_jP_j=S_T/S_j+O(h)\)，故 \(Z_j\) 的误差也为 \(O(h)\)。这里仅追踪乘积，不要求 \(a_T\) 有界。

令 \(d_j=\ell_j/(hr)\)，则 \(d_T=1+O(h)\)，各 \(d_j\) 非负且有界。由 (5) 可写
\[
 i_j=rB_j+\frac{G\ell_{j-1}-J\ell_j}{Z_j},\qquad
 o_j=rL_j-\frac{G\ell_j-J\ell_{j-1}}{Z_j}.
 \tag{7}
\]
将 \(o_{j-1}\le i_j\) 与互补性一起代入，得到精确关系
\[
 G\ell_{j-1}\left(\frac1{Z_j}+\frac1{Z_{j-1}}\right)
 =\left[J\left(\frac{\ell_j}{Z_j}+\frac{\ell_{j-2}}{Z_{j-1}}\right)
                  +r(L_{j-1}-B_j)\right]_+ .
 \tag{8}
\]
当 \(j=2\) 时删去所有带 \(1/Z_1\) 的项。若 \(\ell_{j-1}>0\)，则相邻长度相等。若 \(\ell_{j-1}=0\)，则方括号内非正，故同一公式仍成立。这涵盖乘子比 \(\mu=0\) 的分支，包括 \(w_j=0\) 时由 (5) 强制 \(w_{j-1}=0\) 的情况。

将 (8) 除以 \(hr\)，用 \(L_{j-1}-B_j=O(h^2r^2)\)、\(G=1+O(h^2), J=t+O(h^2)\) 及正部函数的 Lipschitz 性，得到
\[
 d_{j-1}\left(\frac1{\Gamma_j}+\frac1{\Gamma_{j-1}}\right)
   = t_+\left(\frac{d_j}{\Gamma_j}+\frac{d_{j-2}}{\Gamma_{j-1}}\right)+O(h).
 \tag{9}
\]
仍删去带 \(1/\Gamma_1\) 的项。现在由 \(j=2\) 起向前逐个消元，得到
\[
          d_{j-1}=\frac{t_+ d_j}{1+\Gamma_j\mathcal B_{j-1}(t)}+O(h).
 \tag{10}
\]
首步为 \(d_1=t_+ d_2+O(h)\)。在后续步骤，用上一步替换 \(d_{j-2}\)，移项后 \(d_{j-1}\) 的系数正是 \(1/\Gamma_j+\mathcal B_{j-1}(t)\)，由此得到 (1)。整个计算都未除以 \(t\) 或某个可能为零的乘子。

## 4. 末端收益与角度损失

将 (10) 代回 (7) 的末轮，利用 \(t t_+=t_+^2\) 和 \(d_T=1+O(h)\)，得到
\[
        rL_T-o_T=\frac{hr}{2\sqrt A}\mathcal B_T(t)+O(h^2r).
 \tag{11}
\]
还须扣除调整所付的角度损失。将 (5) 中的向量方程与 \(Y_j\) 作内积求和，由互补性，所有中间的 \(\ell_j(i_{j+1}-o_j)\) 消去。再用 \(o_1=rL_1\)，恰得
\[
 \sum_{j=2}^T Z_j\|Y_j\|^2
    =\ell_T(rL_T-o_T)+r\sum_{j=1}^{T-1}\ell_j(L_j-B_{j+1}).
 \tag{12}
\]
右端第二项为 \(O(h^3r^4)\)。由本章第 3 节的余弦差公式逐轮展开，记 \(\delta=T\beta-\alpha_T\)，则
\[
 \begin{aligned}
 \delta
 &=\sum_{j=2}^T\bigl(\Gamma_j+O(h)\bigr)\|Y_j\|^2\\
 &=\frac{1}{2\sqrt A}\sum_{j=2}^T Z_j\|Y_j\|^2+O(h^3r^2)\\
 &=\frac{h^2r^2}{4A}\mathcal B_T(t)+O(h^3r^2).
 \end{aligned} \tag{13}
\]
特别地，角度损失抵消了第三层改善所带来收益首项的一半。确实，
\[
 \begin{aligned}
 Q_T-R_T\sqrt{1-r^2}
 &=\frac{\sin^2(T\beta-\delta)-R_T^2+r^2R_T^2-o_T^2}
         {Q_T+R_T\sqrt{1-r^2}}\\
 &=r(rL_T-o_T)+O(h^2r^2),
 \end{aligned}
\]
其中用到 \(L_T-R_T=O(h^2r^2)\) 和分母有正下界。因而由 (11)、(13)，
\[
 \begin{aligned}
 F_*-F_{\rm g}
 &=\sqrt A\,\delta-hr(rL_T-o_T)+O(h^3r^2)\\
 &=-\frac{h^2r^2}{4\sqrt A}\mathcal B_T(t)+O(h^3r^2)\\
 &=-\frac{h^4 w(\rho)}{\sqrt A\,s_*^2}\mathcal B_T(\tau(\rho))
             +O(h^5w(\rho)).
 \end{aligned} \tag{14}
\]

最后在 \(\rho=c\) 处有 \(F_*=\cos\lambda\)。若 \(A<1\)，这是因为[连续门槛处的成功率](capacity-threshold.md)恰为 \(A\)。若 \(A=1\)，最优成功率为一只给出 \(F_*\le0\)。但若严格小于零，由取整稿的可实现性，连续模型在 \(c\) 处有严格负的读出差。保持轮间正交映射不变、略缩小所有分配比例，连续性保证读出差仍负，混入闲置后仍可零错误，与门槛最小性矛盾。

现有 \(F_*(c)=F_{\rm g}(c_{\rm g})\)，且 \(w(c)=w(a)(1+O(h))\)，\(\tau(c)=\tau(a)+O(hw(a))\)。在 (14) 中代入第 2 节的集中斜率及 (1) 的 Lipschitz 性，便得 (3)。

**有限块长。** 对充分大的 \(K\)，取整定理已给出所有 \(n\ge1\) 上 \(M_A(n)=\lceil nc\rceil\)。若以 \(\widehat c\) 表示 (2) 减去 (3) 后略掉余项的值，则存在只依赖 \(A,T\) 的常数 \(C>0\)，对所有 \(n\) 同时成立
\[
 \left\lceil n\bigl(\widehat c-C h^3w(a)\bigr)\right\rceil
   \le M_A(n)\le
 \left\lceil n\bigl(\widehat c+C h^3w(a)\bigr)\right\rceil .
\]
当 \(n=o(K^{3/2})\) 时，两端至多相差一个槽。若只使用截断式 \(\widehat c\)，未控制余项就直接上取整仍可能越过整数边界。
