# 大块可查时的统一必要条件

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[研究计划](plan-unequal-access.md)、[两侧旋转](capacity-unequal-threshold.md)和[等分末段的加权估计](capacity-groups-refine.md)。本地理论稿，待独立复核。

## 1. 结论

一个大块有 \(A\) 个地址，另有 \(K\ge2\) 个各长 \(n\ge1\) 的小块，\(S=Kn\le A\)。全局恰有一个标记，要求保证报对所在块。每轮一次标准位查询，可以访问全部地址，允许任意辅助系统、相干闲置、轮间控制和中途测量。记最少最坏查询次数为 \(Q_*\)。沿用[充分条件](capacity-access-upper.md)的符号，
\[
 \begin{aligned}
 &h=S^{-1/2},\quad p=\pi/2,\quad \beta=2\arcsin h,\quad
 T=\lceil p/\beta\rceil,\quad L=T\beta=p+\Delta,\\
 &\lambda=\frac{\arcsin(1/\sqrt A)}{\arcsin h},\quad
 \kappa=(K-1)h,\quad d=\sqrt{K-1}\,h,\qquad d^2=\kappa h,\\
 &E=E(\lambda)=\frac{\pi(1-\lambda^2)}8+
                      \frac{1+\lambda^2}{8\lambda}\sin(\pi\lambda),\\
 &\mathcal F(\lambda,\kappa)
 =\min_{0\le x\le1}\left\{Ex^2+\kappa(5/2-4x+3x^2/2)\right\}
 =\begin{cases}
 5\kappa/2-8\kappa^2/(2E+3\kappa),& \kappa\le2E,\\
 E,& \kappa\ge2E .
 \end{cases}
 \end{aligned}
\]
合并所有小块，再用[两侧旋转第 4 节](capacity-unequal-threshold.md)的判别下界，得到 \(Q_*\ge T\)。只在小侧按存在标记的承诺定位，再核查一次候选地址，得到 \(Q_*\le T+1\)。

**定理。** 存在绝对常数 \(C_*,S_0>0\)，当 \(S\ge S_0\) 时，
\[
 \boxed{\qquad Q_*=T\quad\Longrightarrow\quad
            S\Delta\ge(1-C_* h)\mathcal F(\lambda,\kappa).\qquad}    \tag{1}
\]
常数对所有 \(A\ge S\) 和所有等分一致。\(A=S\) 时右侧为零。即使 \(A>S\) 且 \(A/S\to1\)，也能保留相对误差。第 4 节的式 (9) 是无渐近常数的必要条件。用它可同时判定 \(S=98\,301\,600,\ A\ge147\,452\,400\) 时全部 \(K\ge3936\) 的 216 种等分。

证明中的两项分别控制两侧均值和小侧块间长度。单槽查询使两侧的均值速度正交，因而均值估计可以保留小侧全部未用的平方范数。另一个困难是末态小侧均值不必与初始方向正交。下面通过两侧均值的稳定性控制这项偏差，再把它作为整个末段的一次误差计入。

## 2. 加强两侧均值的角度界

假设有 \(T\) 次算法。将中途测量纯化，提前停止的分支补闲置。在全空输入的随动坐标系中，记共同初态为单位向量 \(N\)。全空只用作参考。大、小两侧各自对所有可能的标记位置取算法态的算术平均，得到 \(a,b\)。复内积取实部。两侧算法态都从 \(N\) 出发，完美读出要求 \(a(L)\cdot b(L)=0\)。

用[两侧旋转第 2 节](capacity-unequal-threshold.md)的插值，每轮时间长 \(\beta\)。在响应位的正负本征基中，同一工作扇区只能让一个地址变号。故几乎处处有
\[
 R_b=1-\|b\|^2-\|\dot b\|^2\ge0,\qquad
 R_a=1-\|a\|^2-\|\dot a\|^2/\lambda^2\ge0,\qquad
                           \dot a\cdot\dot b=0 .
\]
进入本节的估计只需要这些条件与共同初值，无须假定小侧每个地址都是独立答案。

置 \(D=a-N,\ B=b-N\cos t,\ g=-b(p)\)，并记
\[
             k_0=\sin(\lambda p)/\lambda,\qquad V_p=k_0-2E .
\]
我们先证
\[
 \boxed{\quad
 \Delta\ \ge\ a(p)\cdot b(p)
 \ \ge\ E\|g\|^2+\frac{\|D(p)-V_p g\|^2}{2p}
                  +\frac12\int_0^p\frac{R_b}{\sin^2t}\,dt .
 \quad}                                                             \tag{2}
\]
第一步由终端正交及
\[
 |(a\cdot b)'|
 \le\sqrt{1-\|a\|^2}\,\|b\|+\|a\|\sqrt{1-\|b\|^2}\le1
\]
积分得到。

**保留小侧剩余项。** 复用[两侧旋转第 3 节式 (7) 至 (10)](capacity-unequal-threshold.md)。为避免与下文的块间长度混淆，将该节的 \(f,Q,q\) 在这里记为 \(\varphi,Q_c,q_c\)。置
\[
 \begin{aligned}
 \varphi&=-\dot B/\sin t,\quad u=\lambda(p-t),\quad
 F_\lambda(t)=k_0-(1-\lambda^2)\sin u/\lambda,\\
 V(t)&=\lambda\int_0^t\sin(\lambda(t-s)) F_\lambda(s)\,ds,\\
 W(t)&=V'(t)/\lambda
   =\tfrac12\big[(1+\lambda^2)k_0\sin(\lambda t)-(1-\lambda^2)t\sin u\big],
 \qquad Q_c=\sin u/W,\quad q_c=-Q_c'.
 \end{aligned}
\]
有 \(V(p)=V_p,\ 0\le V_p\le p\)，因为 \(F_\lambda\ge0\) 且 \(V_p=k_0-2E\)。对 \(0<t\le p\) 有 \(W>0\)。固定 \(\lambda>0\) 时，零点附近 \(Q_c=O(1/t),\ q_c=O(1/t^2),\ \dot D=O(t),\ B,D=O(t^2)\)，各项可先从正时间积分再取极限。

把前文式 (9) 的二次式用积分写成
\[
 \begin{aligned}
 \mathcal J(\varphi,D)={}&-D(p)\cdot g+
  \frac12\int_0^p\left(\|\varphi\|^2+
   \frac{\|\int_0^t \varphi(s)\sin s\,ds\|^2}{\sin^2t}\right)dt\\
 &+\frac12\int_0^p
   \left[q_c\big(\|\dot D\|^2/\lambda^2+\|D\|^2\big)
                 -2Q_c\varphi\cdot\dot D\right]dt .
 \end{aligned}
\]
推导该式时，将大侧速度恒等式乘 \(q_c/2\) 积分得到的附加量是
\(-\tfrac12\int_0^p q_c R_a\,dt+\int_0^p Q_c(\dot a\cdot\dot b)/\sin t\,dt\)。
本题第二项精确为零。故由前文式 (7) 得到等式
\[
 a(p)\cdot b(p)=\mathcal J(\varphi,D)
       +\tfrac12\int_0^p\left(q_cR_a+\frac{R_b}{\sin^2t}\right)dt .
\]

**稳定性。** 固定 \(g=\int_0^p\varphi\sin t\,dt\)，前文式 (10) 说明极小点为 \((F_\lambda g,Vg)\)，极小值为 \(E\|g\|^2\)。写 \(\psi=\varphi-F_\lambda g,\ D_1=D-Vg\)。由一次变分为零，展开二次项得
\[
 \begin{aligned}
 2(\mathcal J-E\|g\|^2)
  =\int_0^p \bigg[&
    \|\psi-Q_c\dot D_1\|^2+
       (q_c/\lambda^2-Q_c^2)\|\dot D_1\|^2+q_c\|D_1\|^2\\
    &+\frac{\|\int_0^t\psi(s)\sin s\,ds\|^2}{\sin^2t}\bigg]dt .
 \end{aligned}
\]
这里可以统一保留整个 \(\|\dot D_1\|^2\)。事实上由前文式 (8)，
\[
 \frac{q_c}{\lambda^2}-Q_c^2
 =\frac{(1+\lambda^2)\big(\sin^2(\lambda p)-\sin^2 u\big)}
             {2\lambda^2 W^2}
 \ \ge\ \frac{2}{(1+\lambda^2)\sin^2(\lambda p)}\ \ge\ 1 .             \tag{3}
\]
第一处不等号用到 \(W\le(1+\lambda^2)k_0\sin(\lambda t)/2\) 和
\(\sin^2(\lambda p)-\sin^2 u
=\sin(\lambda(2p-t))\sin(\lambda t)\ge\sin^2(\lambda t)\)，后者因两个正弦的辐角之和为 \(2\lambda p\le\pi\)。故 \(q_c\ge0\)。由 \(D_1(0)=0\) 和柯西不等式，积分至少为 \(\|D_1(p)\|^2/p\)。这就证明了式 (2)。

## 3. 终点偏差和每轮的剩余量

以下有限检验设 \(A>S,\ 0\le\Delta<\beta/2,\ 1\le r,\ 2r<T\)。此时 \(E>0\)。定义
\[
 b_*=\sqrt{\Delta/E},\qquad
 X=(b_*+\Delta)(V_pb_*+\sqrt{2p\Delta}+\lambda\Delta),\qquad
 \Gamma=\frac{X+\sin\Delta}{\cos\Delta}.
\]
由式 (2)，\(\|b(p)\|\le b_*,\ \|D(p)\|\le V_pb_*+\sqrt{2p\Delta}\)。分别使用两侧的速度界，从 \(p\) 走到 \(L\)，再用 \(a(L)\cdot b(L)=0\)，得到
\[
 |N\cdot b(L)|\le\|D(L)\|\|b(L)\|\le X,\qquad
 \|b(p)\|^2\ge \|b(L)\|^2-\Delta(2b_*+\Delta).                        \tag{4}
\]
将 \(R_b\) 的定义展开，有
\[
 \left(\frac{N\cdot B}{\sin t}\right)'
   =\frac{\|B\|^2+\|\dot B\|^2+R_b}{2\sin^2t}.
\]
积分到 \(L\)，利用式 (4) 与 \(\sin t\le1\)，可得
\[
           \int_0^L(\|B\|^2+\|\dot B\|^2)\,dt\le2\Gamma .             \tag{5}
\]
式 (5) 只用于控制末段误差，不把这一积分再加到式 (2) 的下界上。

**小侧的标签分解。** 第 \(j\) 步后，把小侧各标记输入态按 \(1/\sqrt S\) 缩放，加上互相正交的地址标签，得到单位向量 \(\Psi_j\)。记 \(C\) 为标签上块内常数且全体零和的投影。由终点倒数，置
\[
           q_i=\|C\Psi_{T-i}\|/d,\qquad 0\le i\le T.
\]
终端不同小块的工作态之和两两正交，故 \(\|C\Psi_T\|^2=(K-1)\|b(L)\|^2\)，即 \(q_0=\|b(L)\|/h\)。

沿用[等分下界第 2、3 节](capacity-groups-lower.md)的单步标签分解。对于小侧输入，查询大块的工作扇区都归入小侧闲置扇区。设 \(e\) 为标签均匀向量，\(P\) 为本轮小侧变号扇区的工作空间投影。将 \(\Psi_{j-1}\) 分为
\[
                   e\otimes(u+u_{\rm idle})+Z_1v+w .
\]
这里 \(u,v\) 属于 \(P\) 的像，\(u_{\rm idle}\) 属于其正交补。\(Z_1\) 对查询地址 \(x\) 的工作分量附加单位标签
\(((I-2|x\rangle\langle x|)e-e\cos\beta)/\sin\beta\)，\(w\) 正交于均匀层与 \(Z_1\) 的像。置 \(c_0=\sqrt{1-h^2},\ \ell=h/c_0\)。因 \(C\) 的对角元均为 \(d^2\)，\(J=c_0 C Z_1/d\) 是等距映射。每轮的这些投影和等距映射可以不同。

轮内使用局部时间 \(\tau\in[0,\beta]\)，有 \(b=u_{\rm idle}+u\cos\tau+v\sin\tau\)，故 \(R_b\) 在该轮恒为 \(R_j=\|w\|^2\)。式 (2) 的积分只截去末轮最后长度 \(\Delta\) 的一段。用 \(\sin^2t\le1\)，每轮对 \(R_j\) 的系数至少是 \(h_*=(\beta-\Delta)/2\)。任选 \(0<d_0^2\le d^2\)，置
\[
 \mathcal E=\frac{\Delta+E\Delta(2b_*+\Delta)}{h_*d_0^2},
 \qquad Z=\frac{Eh^2}{h_*d_0^2}.
\]
于是由式 (2)、(4) 得
\[
                 \sum_{j=1}^T R_j/d^2\le\mathcal E-Zq_0^2 .         \tag{6}
\]

## 4. 有限必要条件

对 \(1\le i\le T\) 记
\[
 t_i=L-(i-1/2)\beta,\quad s_i=\sin t_i,\quad
 j=T-i+1,\quad V_i=P b(t_i),\quad U_i=\dot b(t_i).
\]
所有中点都位于 \((0,p)\)。由 \(\|\dot b\|\le\sqrt{1-\|b\|^2}\)，角度 \(\arccos(N\cdot b(t))\) 至多以单位速度增长。端点处可先把内积乘 \(1-\varepsilon\)，再取极限。因此 \(N\cdot b(t_i)\ge\cos t_i\)，给出 \(\|U_i\|\le s_i\)。置 \(e_i=s_i+N\cdot U_i\ge0\)。轮内正弦公式给出 \(2hU_i=b_j-b_{j-1}\)，这里 \(b_j=b(j\beta)\)。同时 \(2hs_i=\cos((j-1)\beta)-\cos(j\beta)\)，相加后
\[
        \sum_{i=1}^T e_i=\frac{N\cdot b(L)+\sin\Delta}{2h}
                    \le\frac{X+\sin\Delta}{2h}.                    \tag{7}
\]
所有用于配对的误差共同受这一总量限制。

在中点有 \(V_i=c_0u+hv,\ U_i=-hu+c_0v\)。将标签反射前后的两分量用中点坐标表示，得到
\[
 C\Psi_{j-1}/d=Cw/d+\ell JV_i+JU_i,\qquad
 C\Psi_j/d=Cw/d+\ell JV_i-JU_i .
\]
因此 \(q_i+q_{i-1}\ge2\|U_i\|\ge2|s_i-e_i|\)。对 \(1\le i\le2r\)，令 \(\zeta_i=\ell\cot t_i\)，有 \(0<\zeta_i<1\)，因为 \(t_i>\beta/2\)。按相反的权重相加，得到
\[
 \begin{aligned}
 M_i&=\tfrac12(1+\zeta_i)q_i^2+\tfrac12(1-\zeta_i)q_{i-1}^2\\
    &=(1-\zeta_i^2)\|U_i\|^2+
                 \|Cw/d+\ell J(V_i+\cot t_i\,U_i)\|^2 .
 \end{aligned}
\]
注意 \(V_i+\cot t_i\,U_i=P B(t_i)+\cot t_i\,P\dot B(t_i)\)。轮内 \(PB\) 是正弦与余弦的线性组合，所以 \(\|PB\|^2+\|P\dot B\|^2\) 在该轮恒定。由式 (5)，
\[
 \ell^2\sum_{i=1}^{2r}\|V_i+\cot t_i\,U_i\|^2
 \le \frac{2\ell^2\Gamma}{\beta s_{2r}^2}=:H^2 .
\]
用式 (6) 及各轮向量直和的三角不等式，对任意 \(v_i\in[0,1]\) 有
\[
 \begin{aligned}
 Zq_0^2+\sum_{i=1}^{2r}v_i[M_i-(1-\zeta_i^2)s_i^2]
 &\le Zq_0^2+\left(\sqrt{\mathcal E-Zq_0^2}+H\right)^2\\
 &\le\mathcal E+2H\sqrt{\mathcal E}+H^2 .
 \end{aligned}                                                       \tag{8}
\]

**配对。** 取
\[
 w_j=\frac{(r-j)(r-j+1)}{r(r+1)},\qquad
 v_{2j+1}=v_{2j+2}=w_j\quad(0\le j<r),\qquad w_r=0 .
\]
令 \(\alpha_i\) 为 \(\sum v_i M_i\) 中 \(q_i^2\) 的系数，
\[
 \alpha_i=\tfrac12 v_i(1+\zeta_i)+\tfrac12 v_{i+1}(1-\zeta_{i+1})
      \quad(0\le i\le2r),
 \qquad A_i=\alpha_i+\mathbf 1_{i=0} Z ,
\]
缺项取零。对 \(0\le j<r\)，置
\[
 P_j=\frac{4A_{2j}A_{2j+1}}{A_{2j}+A_{2j+1}} .
\]
由 \(\zeta_i\) 递增，\(\alpha_{2j+1}\le w_j\le1\)，故 \(P_j\le4\)。加权柯西不等式给出
\[
 A_{2j}q_{2j}^2+A_{2j+1}q_{2j+1}^2
 \ge P_j(s_{2j+1}-e_{2j+1})^2\ge P_j s_{2j+1}^2-8e_{2j+1}.
\]
舍去非负项 \(A_{2r}q_{2r}^2\)，结合式 (7)、(8)，即得 \(T\) 次可行的有限必要条件
\[
 \boxed{\quad
 \sum_{j=0}^{r-1}P_j s_{2j+1}^2-\sum_{i=1}^{2r}v_i(1-\zeta_i^2)s_i^2
 \ \le\ \mathcal E+2H\sqrt{\mathcal E}+H^2+\frac{4(X+\sin\Delta)}h .
 \quad}                                                             \tag{9}
\]

## 5. 一致相对误差

若 \(E=0\) 或 \(S\Delta\ge\mathcal F\)，式 (1) 已成立。余下设 \(E>0,\ S\Delta<\mathcal F\)，取
\[
 \kappa_0=\min(\kappa,2E),\qquad d_0^2=\kappa_0 h,\qquad
 r=\lfloor1/(8h)\rfloor .
\]
有 \(\kappa_0/2\le\mathcal F\le\min(E,5\kappa_0/2)\)，且 \(E\le\pi/4\)。因此 \(\Delta=O(\kappa_0 h^2),\ b_*\le h,\ X=O(h^2)\)。充分大时 \(\Delta<\beta/2,\ 2r<T\)，且 \(t_{2r}\) 与零有固定正距离。于是 \(H=O(h^{3/2})\)，
\[
 h_*/h=1+O(h^2+\kappa_0 h),\quad
 \mathcal E=S\Delta/\kappa_0+O(h),\quad
 Z=E/\kappa_0+O(h).
\]
最后一式用到 \(E/\kappa_0=\max(E/\kappa,1/2)=O(1/h)\)，且 \((E/\kappa_0)\kappa_0 h=O(h)\)。即使 \(E\) 趋于零，上述估计也一致。故式 (9) 右侧为 \(S\Delta/\kappa_0+O(h)\)。

左侧使用[等分末段的加权估计第 4 节](capacity-groups-refine.md)的正弦基准，写 \(u_i=\sin(L-i\beta)/c_0\)。由
\(u_{i-1}=(1+\zeta_i)s_i,\ u_i=(1-\zeta_i)s_i\)，有
\[
 \sum_{i=1}^{2r}v_i(1-\zeta_i^2)s_i^2
       =\sum_{i=0}^{2r}\alpha_i u_i^2 .
\]
对 \(1\le j<r,\ m=2j\)，配对后的差精确为
\[
 P_j s_{m+1}^2-\alpha_m u_m^2-\alpha_{m+1}u_{m+1}^2
   =-\frac{(\alpha_m u_m-\alpha_{m+1}u_{m+1})^2}
            {\alpha_m+\alpha_{m+1}} .
\]
这些差的绝对值之和为 \(O(1/r+rh^2)=O(h)\)。确实 \(\zeta_i=O(h)\)，\(|u_m-u_{m+1}|=O(h)\)，\(\alpha_m\ge w_{j-1}/2\)，且
\[
 |\alpha_m-\alpha_{m+1}|=O(w_{j-1}-w_j+h w_{j-1}),\qquad
 (w_{j-1}-w_j)^2/w_{j-1}\le4/(r(r+1)).
\]
未配对的 \(\alpha_{2r}u_{2r}^2\) 为 \(O(1/r^2)\)。

最后，\(\alpha_0=1/2+O(h^2),\ \alpha_1=1+O(h^2)\)，且 \(u_0,u_1,s_1\) 均为 \(1+O(h^2)\)。函数 \(4xy/(x+y)\) 在正参数上的两个偏导绝对值都不超过四。首对的差因此为
\[
 \begin{aligned}
 P_0s_1^2-\alpha_0 u_0^2-\alpha_1 u_1^2
 &=\frac{4(1/2+E/\kappa_0)}{3/2+E/\kappa_0}-\frac32+O(h)\\
 &=\mathcal F(\lambda,\kappa)/\kappa_0+O(h).
 \end{aligned}
\]
比较式 (9) 两侧得 \(S\Delta\ge\mathcal F-O(\kappa_0 h)\)。由于 \(\mathcal F\ge\kappa_0/2\)，遂得式 (1)。整个证明没有把 \(E\) 假定为远离零的常数。

## 6. 同一个地址规模的完整整数分界

取 \(S=98\,301\,600,\ A=147\,452\,400=3S/2,\ T=7787,\ r=1000\)，令 \(d_0^2=3935/S\)。[区间核验](verify_access_lower.py)以 192 位二进制精度的 Arb 向外包围，直接检查 \(0<\Delta<\beta/2,\ 2r<T\)，并得到
\[
 S\Delta\approx0.2622668513,\qquad E\approx0.2699814906,\qquad
 X\approx1.53694149\times10^{-8}.
\]
式 (9) 的左侧严格大于 \(0.66486\)，右侧严格小于 \(0.66158\)，相差超过 \(0.00328\)。所有 \(K\ge3936\) 的等分都满足 \(d^2\ge d_0^2\)，所以同一个矛盾覆盖这 216 种等分，包括单点情形。

结合[可行端的逐项证书](capacity-access-upper.md)，在上述 \(S,A\) 下得到全部 359 个块数的分类。表中只计 \(S\) 的正约数，不含 1。

| 小侧块数 \(K\) | 等分数 | 最少查询次数 | 靠近分界的 \((K,n)\) |
|---|---:|---:|---:|
| \(2\le K\le3700\) | 143 | 7787 | \((3700,26568)\) |
| \(K\ge3936\) | 216 | 7788 | \((3936,24975)\) |

两行之间没有其他约数。本下界不要求关于块数的单调性。若把大块增加到任意 \(A'>A\)，较小大块的实例可以通过在新增地址上模拟已知的零来调用较大实例算法。因此第二行仍恰需 7788 次。第一行这里只对 \(A=3S/2\) 作出判定。

使用 Python 3.11 或更新版本和 python-flint 0.9.0，保留断言。第一条命令复算式 (9) 及约数范围，第二条复算可行端。

~~~text
python -B verify_access_lower.py
python -B verify_access_upper.py
~~~
