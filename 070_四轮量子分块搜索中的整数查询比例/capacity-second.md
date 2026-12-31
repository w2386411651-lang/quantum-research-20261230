# 大块数下最优前缀与全局集中方案的二阶差

2026 年 12 月 29 日。RuoyuLiu，依据[大块数研究计划及补充计划](plan-capacity-many.md)。本地理论研究稿，待独立复核。

## 1. 结论

采用[连续分配模型](wide-limit.md)，考虑 \(K\) 个等长块中恰有一个标记，最多作 \(T\) 轮并行位查询，报告标记所在的块。预算 \(\rho\) 是每个变号扇区各块选取比例之和的上限。记达到最坏输入成功率 \(A\) 的最小连续预算为 \(c\)。记 \(c_{\rm g}\) 是以下特定方案达到同一目标的最小预算。每轮把变号地址尽量集中在最少的块上，按最快的全局角速度前进，末端允许与全程闲置混合。

固定 \(T\ge2,\ 0<A\le1\)，令整数 \(K\to\infty\)。记
\[
 \begin{gathered}
 h=K^{-1/2},\qquad \lambda=\arcsin\sqrt A,\qquad \omega=\arcsin h,\qquad
 a=K\sin^2\!\frac{\lambda-\omega}{2T},\\
 d_*=\lambda/T,\quad s_*=\sin d_*,\quad p_*=\cos d_*,
 \qquad S_j=\sin(jd_*),\qquad
 \Gamma_j=\frac{s_*}{2S_{j-1}S_j}\quad(2\le j\le T),\\
 w(x)=\{x\}(1-\{x\}),\qquad \tau(x)=1-2\{x\}.
 \end{gathered}
\]
花括号取小数部分。给定 \(-1\le t\le1\)，令 \(t_+=\max(t,0)\)，定义非负函数
\[
 B_1(t)=0,\qquad
 \boxed{\quad B_j(t)=
 \frac{1-t_+^2}{\Gamma_j}
 +\frac{t_+^2 B_{j-1}(t)}{1+\Gamma_j B_{j-1}(t)} .\quad} \tag{1}
\]

**定理。** 上述两种预算满足
\[
 \boxed{\quad
 c_{\rm g}-c=
       \frac{w(a)}{K}\frac{B_T(\tau(a))}{2T A s_*}
       +O_{A,T}\!\left(\frac{w(a)}{K^{3/2}}\right).
 \quad} \tag{2}
\]
其中
\[
 \begin{aligned}
 c_{\rm g}
 &=a+\frac{w(a)}{T s_*\sqrt K}\\
 &\quad+\frac{w(a)}{T^2s_*^2K}
       \left(p_*+\tau(a)-T s_*\sqrt{\frac{1-A}{A}}\right)
       +O_{A,T}\!\left(\frac{w(a)}{K^{3/2}}\right).
 \end{aligned} \tag{3}
\]
误差一致覆盖小数部分趋向零或一的情形。若 \(a\) 为整数，直接有 \(c_{\rm g}=c=a\)。本章中所有大 \(O\) 常数允许依赖固定的 \(A,T\)，不主张对增长的轮数一致。

**零错误。** 取 \(A=1\)，则 \(S_T=1,\ d_*=\pi/(2T)\)。在 \(\{a\}\ge1/2\) 这一半区间，\(B_T=1/\Gamma_T=2p_*/s_*\)，故
\[
 c=a+\frac{w(a)}{T s_*\sqrt K}
    +\frac{w(a)}{T^2s_*^2K}\bigl[\tau(a)-(T-1)p_*\bigr]
    +O_T(w(a)K^{-3/2}).
\]
另一半区间必须计入前缀约束。以两轮为例，
\[
  c_{\rm g}-c=\frac{w(a)}{\sqrt2 K}\bigl(1-\tau(a)_+^2\bigr)
                   +O(w(a)K^{-3/2})\qquad(A=1,\ T=2).
\]
小数部分留在 \((0,1)\) 的任意紧子区间时，式 (2) 首项严格为正，量级为 \(1/K\)。若它从右趋近零，\(B_T\) 也趋零，式 (2) 仍给出绝对误差界，未必给出相对误差趋零的等价式。

## 2. 有符号读出差与集中门槛

沿用[门槛稿](capacity-threshold.md)的三层投影 \(\Pi_0,\Pi_1,\Pi_2\)。三层依次表示全体均匀方向、块间零和的块常数空间、块内零和空间。对终点质量 \(z\)，定义
\[
 g(z)=\sqrt{z_0}-\frac h{\sqrt{1-h^2}}\sqrt{z_1},
 \qquad g_A=\frac{\cos\lambda}{\sqrt{1-h^2}}.
\]
达标等价于存在 \(g\le g_A\) 的轨道。若 \(g<0\)，可以混入全程闲置调至零。将 \(g\) 在连续模型中的最小值记为 \(g_{\min}(\rho)\)。由有限项紧表示及固定层间正交映射的缩放论证，它随预算连续且非增，故 \(g_{\min}(c)=g_A\)，也包括 \(A=1\)。

在给定的比例 \(\rho\) 处，另记
\[
 d=2\arcsin\sqrt{\rho/K},\quad s=\sin d,\quad p=\cos d,\quad
 R_j=\sin(jd),\quad t=\tau(\rho),\quad b=\sqrt{1-t^2}=2\sqrt{w(\rho)},
 \quad r=\frac{hb}{s}.
\]
以下只在 \(a\le\rho\le a+1\) 上工作。充分大 \(K\) 时 \(Td<\pi/2\)，因为 \(Td(a)=\lambda-\omega\) 且 \(d'=2h^2/s\)。还有 \(d=d_*+O(h)\)，\(s\) 和所有 \(R_j\)（\(1\le j\le T\)）有严格正的统一下界。按[全局角界及取等区间](para-global.md)，均匀层长度至少为 \(\cos(Td)\)，第二层长度至多为 \(R_T\)。集中方案的第三层长度为 \(r R_j\)，其余两层长度为 \(\cos(jd),R_j\sqrt{1-r^2}\)。可直接对集中分配作平面旋转，见第 6 节。于是
\[
 g_0(\rho)=\frac{\cos(Td+\omega)}{\sqrt{1-h^2}},\qquad
 g_{\rm g}(\rho)=g_0(\rho)
     +\frac{h R_T}{\sqrt{1-h^2}}\left(1-\sqrt{1-r^2}\right)
\]
分别给出普遍下界与集中方案的差值。特别地 \(g_0(a)=g_A\)，更小的预算不能达标。若 \(w(a)=0\)，两界在 \(a\) 重合，定理已得。

以下设 \(w(a)>0\)。在 \([a,\lceil a\rceil]\) 内，\(g_0'\) 为负，绝对值至少为正常数乘 \(h^2\)。集中修正项为 \(O(h^3w(\rho))\)，在区间内部导数为 \(O(h^3)\)。故 \(g_{\rm g}\) 严格递减，在右端与 \(g_0\) 重合。因此
\[
 a\le c\le c_{\rm g}<\lceil a\rceil,\qquad
 c_{\rm g}-a=O(h w(a)).
\]
最后一个界可在 \(a\) 处用集中修正项与斜率下界得到。以后只取 \(\rho\in[a,c_{\rm g}]\)，于是 \(b>0,\ w(\rho)=w(a)(1+O(h))\)。这些估计允许 \(b\) 任意小。

写 \(\Delta=c_{\rm g}-a,\ s_a=\sin d(a)\)。在集中根处展开 \(g_{\rm g}=g_A\)，得
\[
 \Delta=\frac{h}{T s_a}
     \frac{\sin(\lambda-\omega)}{\sin\lambda}\,w(a+\Delta)
     +O(h^3 w(a)).
\]
事实上 \(g_0'(a)=-2T h^2\sin\lambda/(s_a\sqrt{1-h^2})\)，二阶导数为 \(O(h^4)\)。根号展开的余项为 \(O(h^5w(a))\)，将 \(s,R_T\) 换回在 \(a\) 处的值也在此误差内。代入
\[
 w(a+\Delta)=w(a)+\tau(a)\Delta-\Delta^2,\qquad
 s_a=s_*-hp_*/T+O(h^2)
\]
即得式 (3)。

## 3. 接近最优时逐轮的角度损失

取任一末态满足 \(g\le g_{\rm g}(\rho)\) 的轨道，所求最优轨道包含在内。第 \(j\) 轮后均匀层长度记为 \(\cos\alpha_j\)，第三层**平方**长度记为 \(U_j\)。令
\[
 L_j=d+\alpha_{j-1}-\alpha_j\ge0,\qquad
 L=\sum_{j=1}^T L_j=Td-\alpha_T,\qquad \alpha_0=0 .
\]
因为 \(g\le g_{\rm g}\)，有
\[
 U_T\le r^2R_T^2,\qquad
 L\le C h(r^2R_T^2-U_T)=O(h^3b^2). \tag{4}
\]
这里及下文 \(C\) 表示可变的正常数。确实，均匀层长度不小于集中值，故第二层长度也必须不小于集中值。两者的第二层长度之和有固定正下界，长度差最多是平方差乘常数。另一方面 \(\cos\alpha_T-\cos(Td)\ge C^{-1}L\)，这可由余弦差公式及 \(Td\to\lambda>0\) 得到。

### 3.1 针对任意混合的精确配方

按[连续模型第 2 节](wide-limit.md)，第 \(j\) 轮用实向量直和表示，混合权重的平方根吸收入各向量。每一项在选中比例为 \(f\) 的块内，对块常数与块内零和两个坐标作用为
\[
 \begin{pmatrix}
 1-2f & 2\sqrt{f(1-f)}\\
 2\sqrt{f(1-f)} & 2f-1
 \end{pmatrix}.
\]
另可有恒等作用于第三层的闲置坐标。相邻两轮只需匹配三层质量，因此每轮都可以重新选取直和分解。下标 \(i\) 标记直和项。令 \(e\) 为一项空间内的全体均匀单位向量，\(\mathcal R_i\) 为反射，\(f_{il}\) 为它在块 \(l\) 的选取比例。记
\[
 \rho_i=\sum_l f_{il}\le\rho,\quad
 p_i=1-2h^2\rho_i,\quad s_i=\sqrt{1-p_i^2},\quad
 v_i=(\mathcal R_i e-p_i e)/s_i,\quad r_i=\|\Pi_2 v_i\|.
\]
若 \(s_i=0\)，约定 \(v_i=0,\ r_i=0\)，下文的 \(z_i,z'_i\) 均取零。其余情形 \(v_i\perp e\) 为单位向量，\(\mathcal R_i v_i=s_i e-p_i v_i\)。

写 \(P=\cos\alpha_{j-1},\,R=\sin\alpha_{j-1}\)。各项输入与输出分别为
\[
 \begin{aligned}
 &P l_i e-z_i v_i-y_i,\qquad y_i\perp e,v_i,\quad
   \sum_i l_i^2=1,\quad \sum_i z_i^2+\|y\|^2=R^2,\\
 &(p_i P l_i-s_i z_i)e+z'_i v_i-\mathcal R_i y_i,
                  \qquad z'_i=s_i P l_i+p_i z_i .
 \end{aligned}
\]
这里 \(y=(y_i)_i\)，记 \(\langle F_i\rangle=\sum_i l_i^2F_i\)。当 \(j\ge2\)，式 (4) 保证 \(R\) 有正下界。将输出均匀坐标列投到单位向量 \((l_i)_i\)，配方得
\[
 \begin{aligned}
 \cos\alpha_j-\cos(\alpha_{j-1}+d)
 &\ge P\langle p_i-p\rangle+\frac{s}{2R}\|y\|^2\\
 &\quad+\frac{s}{2R}\sum_i(z_i-Rs_i l_i/s)^2
              +\frac{R}{2s}\langle s^2-s_i^2\rangle .
 \end{aligned} \tag{5}
\]
右端全非负。第一轮直接有 \(\cos\alpha_1-p\ge\langle p_i-p\rangle\)，且 \(z_i=0,\ y_i=0\)。因 \(P\) 对全部 \(j\le T\) 都有统一正下界，由 (5)、\(s^2-s_i^2\le2(p_i-p)\) 及余弦的 Lipschitz 性有
\[
 \begin{aligned}
 &\langle p_i-p\rangle=O(L),\quad
 \|y\|+\|z-R_{j-1}l\|+\|z'-R_jl\|=O(\sqrt L),\\
 &L_j\ge\frac{s}{2R\sin(\alpha_{j-1}+d)}\|y\|^2
                \quad(j\ge2).
 \end{aligned} \tag{6}
\]
第二行用了余弦差至多为 \(L_j\sin(\alpha_{j-1}+d)\)。

### 3.2 角度损失实际上还小一阶

令 \(q(x)=x(1-x)\)（\(0\le x\le1\)）。反射矩阵给出
\[
 s_i^2r_i^2=4h^2\sum_l q(f_{il})\ge4h^2w(\rho_i).
\]
不等式来自固定总量时集中使平方和最大。由 \(s_i\le s\)、\(w\) 的 1-Lipschitz 性及 (6)，
\[
 \left\langle(r^2-r_i^2)_+\right\rangle
 \le \frac{4h^2}{s^2}\langle\rho-\rho_i\rangle=O(L). \tag{7}
\]
对本轮置 \(m_j^2=\langle r_i^2\rangle\)。由第三层长度的三角不等式及 (6)，
\[
 |\sqrt{U_j}-R_jm_j|=O(\sqrt L),\qquad
 |\sqrt{U_{j-1}}-R_{j-1}m_j|=O(\sqrt L).
\]
于是 \(r^2R_T^2-U_T\le O(L+r\sqrt L)\)，因 \(m_T^2\ge r^2-O(L)\) 且 \(\sqrt{U_T}\le rR_T\)。代回 (4)，吸收 \(O(hL)\) 后得到
\[
 \boxed{\quad L=O(h^4 b^2),\qquad
 m_j=r+O(h^2 b),\qquad
 \sqrt{U_j}=rR_j+O(h^2 b).\quad} \tag{8}
\]
后两式从末轮反推。先由 \(m_T^2\ge r^2-O(L)\) 与末端上界得到 \(m_T=r+O(\sqrt L)\)，再逐步用相邻两轮共享的第三层长度及 \(R_j\) 的正下界。

## 4. 两个实数控制第三层的一阶变化

令 \(u_j\) 为第 \(j\) 个接点的归一化第三层偏差，\(\beta_j\) 为第 \(j\) 轮的分配偏差，定义为
\[
 u_j=\frac{U_j-r^2R_j^2}{2rR_j h^2 b},\qquad
 \beta_j=\frac{m_j^2-r^2}{2r h^2 b},\qquad
 \eta_j=h+\sqrt{h(\beta_j)_+}\qquad(1\le j\le T).
\]
由 (7)、(8)，\(u_j,\beta_j\) 一致有界，\(\beta_j\ge-Ch\)。第一轮更有
\[
 u_1\ge-Ch.
\]
这是由于 \(U_1=\langle s_i^2 r_i^2\rangle\)，其相对 \(r^2 R_1^2\) 的短缺至多为 \(4h^2\langle\rho-\rho_i\rangle=O(h^4b^2)\)。

**逐轮引理。** 对 \(2\le j\le T\)，存在有界实数 \(X_j,Y_j\)，使
\[
 \begin{aligned}
 u_{j-1}&=S_{j-1}\beta_j+X_j+O(\eta_j),\\
 u_j&=S_j\beta_j+t X_j+bY_j+O(\eta_j),\\
 \frac{L_j}{h^4b^2}&\ge \Gamma_j(X_j^2+Y_j^2)-Ch.
 \end{aligned} \tag{9}
\]
这里的 \(t,b\) 都在当前预算 \(\rho\) 处取值，\(S_j,\Gamma_j\) 则取极限值。保留第一、二行中 \(\beta_j\) 对误差的影响很重要。若把这两行的误差粗略地写成 \(O(\sqrt h)\)，末尾将得不到式 (2) 的精度。

### 4.1 线性化

下文固定本轮，令 \(\eta=\eta_j\)。由 (7)、(8) 和 \(\beta_j\) 的定义，
\[
 \left\langle |r_i^2-r^2|\right\rangle=O(h^2 b^2\eta^2),\qquad
 \langle r_i^4\rangle\le r^4+2\left\langle(r_i^2-r^2)_+\right\rangle
                    =O(h^2 b^2\eta^2).
 \tag{10}
\]
这里用到 \(\eta^2\) 与 \(h^2+h(\beta_j)_+\) 同阶。定义直和向量
\[
 D=(l_i\Pi_2v_i/r)_i,\qquad E=(-l_i\mathcal R_i\Pi_2v_i/r)_i,\qquad
 Z=(y_i)_i/(h^2b).
\]
有 \(\|Z\|=O(1)\)。由第 3 节的精确输入输出式，
\[
 \begin{aligned}
 U_{j-1}&=\sum_i z_i^2r_i^2+2\sum_i z_i\,(\Pi_2v_i,y_i)
                       +\|\Pi_2 y\|^2,\\
 U_j&=\sum_i (z'_i)^2r_i^2-2\sum_i z'_i\,(\mathcal R_i\Pi_2v_i,y_i)
                       +\sum_i\|\Pi_2\mathcal R_i y_i\|^2 .
 \end{aligned}
\]
圆括号表示实内积。将 \(z_i,z'_i\) 各自换成 \(R_{j-1}l_i,R_jl_i\)，略去最后的平方项。按 (6)、(8) 及 Cauchy 不等式，每行总误差至多
\[
 O\!\left(h^2 b\sqrt{\langle r_i^4\rangle}+h^4b^2\right)
       =O(h^3b^2\eta).
\]
例如第一行首项的线性误差由
\(2R_{j-1}\|z-R_{j-1}l\|\sqrt{\langle r_i^4\rangle}\) 控制。除以 \(u_j\) 或 \(u_{j-1}\) 的分母，再用 \(R_j=S_j+O(h)\)，得到
\[
 u_{j-1}=S_{j-1}\beta_j+(D,Z)+O(\eta),\qquad
 u_j=S_j\beta_j+(E,Z)+O(\eta). \tag{11}
\]

### 4.2 两个方向的内积

要证明
\[
 \|D\|^2=\|E\|^2=1+O(\eta^2),\qquad (D,E)=t+O(\eta^2). \tag{12}
\]
长度式由 (10) 立得。内积要用到分配在各块之间怎样集中。写 \(q_1(x)=q(x)(1-2x)\)。对每一项有
\[
 \left|\sum_l q_1(f_{il})-w(\rho_i)\tau(\rho_i)\right|
 \le 3\left(\sum_l q(f_{il})-w(\rho_i)\right). \tag{13}
\]
实际上，取任意两个内点 \(x,y\) 作保和集中。若 \(x+y\le1\)，换成 \(x+y,0\) 时 \(q\) 的总和下降 \(2xy\)，\(q_1\) 的总和下降 \(6xy(1-x-y)\)。若 \(x+y>1\)，对补数使用同一计算，\(q_1\) 变号。重复直至至多留下一个内点即得 (13)。

由于 \(s_i^2r_i^2=4h^2\sum_l q(f_{il})\)，
\[
 m_j^2-\frac{4h^2}{s^2}\left\langle\sum_l q(f_{il})\right\rangle
 =\left\langle(1-s_i^2/s^2)r_i^2\right\rangle=O(h^4b^2).
\]
由此与 (10)、\(\langle\rho-\rho_i\rangle=O(h^2 b^2)\)，
\[
 \left\langle\sum_l q(f_{il})-w(\rho_i)\right\rangle=O(b^2\eta^2).
\]
周期函数 \(w,w\tau\) 均为 Lipschitz 函数。于是由 (13)，
\[
 \left\langle\sum_l q_1(f_{il})\right\rangle=w(\rho)t+O(b^2\eta^2).
\]
用[连续模型的反射矩阵](wide-limit.md)直接计算，
\[
 -(\Pi_2v_i,\mathcal R_i\Pi_2v_i)
   =\frac{4h^2}{s_i^2}\sum_l q_1(f_{il}).
\]
当 \(s_i=0\) 时右端按零计。将分母 \(s_i^2\) 改为 \(s^2\)，因 \(|q_1|\le q\)，加权平均后的误差至多为
\(\langle(1-s_i^2/s^2)r_i^2\rangle=O(h^4b^2)\)。最后除以 \(r^2=4h^2w(\rho)/s^2\)，得到 (12)。

令 \(X_j\) 是 \(Z\) 沿 \(D\) 单位方向的坐标，\(Y_j\) 是沿 \(E\) 垂直于 \(D\) 的分量归一化后的坐标。若后一个方向不存在，令 \(Y_j=0\)。两单位向量的内积为 \(t+O(\eta^2)\)，垂直分量的长度为 \(b+O(\eta)\)，后者用平方根的 \(1/2\) 阶 Hölder 界即可，不需除以 \(b\)。因 \(X_j^2+Y_j^2\le\|Z\|^2\)，将 (12) 代入 (11)，再用 (6) 中的角度下界及
\[
 \frac{s}{2R\sin(\alpha_{j-1}+d)}=\Gamma_j+O(h),
\]
逐轮引理得证。

## 5. 为什么前缀会改变常数

记
\[
 F_1=0,\qquad F_j=\sum_{i=2}^j\Gamma_i(X_i^2+Y_i^2).
\]
下文简记 \(B_j=B_j(t)\)。声称对任意满足第 3 节条件的路径，
\[
                  (-u_j)_+\le\sqrt{B_j F_j}+O(h). \tag{14}
\]
第一轮已经证明。对于 \(j\ge2\)，先用 (9) 的第二行。因 \(S_j>0\)，有
\[
                  -u_j\le -t X_j-bY_j+O(h). \tag{15}
\]
这里用到如下吸收。对任意有固定正下界与上界的系数 \(D_0\)，由 \(\beta_j\ge-Ch\)，配方有
\[
             -D_0\beta_j+C\eta_j\le C' h.
\]
当 \(t\le0\)，由 \(t^2+b^2=1\) 和 (15)，式 (14) 对 \(B_j=1/\Gamma_j\) 成立。

当 \(t>0\)，用 (9) 第一行消去第二行的 \(X_j\)。由于 \(S_j-tS_{j-1}\ge S_j-S_{j-1}>0\)，同样吸收后有
\[
                  -u_j\le t(-u_{j-1})_++b|Y_j|+O(h).
\]
结合 (15) 和归纳假设可得
\[
 -u_j\le t\min\left(|X_j|,\sqrt{B_{j-1}F_{j-1}}\right)+b|Y_j|+O(h).
\]
最小值的平方至多为
\[
 \frac{B_{j-1}}{1+\Gamma_j B_{j-1}}\bigl(F_{j-1}+\Gamma_jX_j^2\bigr),
\]
当 \(B_{j-1}=0\) 时也成立。与 \(b|Y_j|\) 一起用 Cauchy 不等式，即得 (1) 和 (14)。这正是前缀限制的来源。当 \(t>0\) 时，有利的负向输入偏差需要由前一轮产生，不能只计算末轮代价。

最后展开读出差。由 (8) 和 \(R_T=\sqrt A+O(h)\)，
\[
 \begin{aligned}
 g-g_{\rm g}
 &=\cos(Td-L)-\cos(Td)\\
 &\quad+\frac{h}{\sqrt{1-h^2}}
    \frac{R_T^2-\sin^2(Td-L)+U_T-r^2R_T^2}
         {R_T\sqrt{1-r^2}+\sqrt{\sin^2(Td-L)-U_T}}\\
 &=\sqrt A\,L+\frac{h^4b^2}{s_*}u_T+O(h^5b^2).
 \end{aligned} \tag{16}
\]
由 (9)、(14) 及 \(L_1\ge0\)，
\[
 \begin{aligned}
 g-g_{\rm g}
 &\ge h^4b^2\left(\sqrt A F_T-\frac{\sqrt{B_T F_T}}{s_*}-Ch\right)\\
 &\ge -h^4b^2\frac{B_T}{4\sqrt A\,s_*^2}-O(h^5b^2).
 \end{aligned} \tag{17}
\]
上述证明允许所有直和、任意非满槽分配和相邻轮次采用不同的混合。

## 6. 达到同一常数的可行路径

下面构造与 (17) 匹配的路径。先指定控制数，再逐轮匹配真实的层长度。令
\[
                   \nu_T=\frac1{2s_*\sqrt A}.
\]

### 6.1 两种前缀

**当 \(t>0\)。** 逆序定义
\[
 \nu_{j-1}=\frac{t\nu_j}{1+\Gamma_j B_{j-1}},\qquad
 X_j=-B_{j-1}\nu_{j-1},\qquad Y_j=-\frac{b\nu_j}{\Gamma_j}
                     \qquad(j=T,T-1,\ldots,2).
\]
目标接点值为 \(\bar u_j=-B_j\nu_j\)。从集中第一轮开始，\(\bar u_1=0\)。由 (1) 有
\[
 X_j=\bar u_{j-1},\qquad t X_j+bY_j=\bar u_j,\qquad
                F_j=B_j\nu_j^2. \tag{18}
\]
最后一式用 \(F_1=0\) 归纳即得。

**当 \(t\le0\)。** 只在末轮付出角度损失。令
\[
 X_T=-t\nu_T/\Gamma_T\ge0,\qquad Y_T=-b\nu_T/\Gamma_T,\qquad
 \bar u_T=-B_T\nu_T .
\]
有 \(tX_T+bY_T=\bar u_T,\ F_T=\Gamma_T(X_T^2+Y_T^2)=B_T\nu_T^2\)。前 \(T-1\) 轮按最快全局角速度行进，第三层长度比例取
\[
                  \widetilde r=r+\frac{h^2b X_T}{R_{T-1}}\in[r,1].
\]
这样末轮所需的正向输入偏差无需付出角度损失。具体地，对固定满额分配令 \(v=(\mathcal R e-pe)/s\)。平面输入
\(\cos((j-1)d)e-\sin((j-1)d)v\) 反射后正好是
\(\cos(jd)e+\sin(jd)v\)。相邻两轮只需保持三层质量匹配。集中分配给出 \(\|\Pi_2v\|=r\)，各块均分 \(f_l=\rho/K\) 给出 \(\|\Pi_2v\|=1\)。对这两条前缀按固定权重作直和，第三层平方长度比例可以取到整个 \([r^2,1]\)，故可精确实现 \(\widetilde r\)。

### 6.2 集中分配的两个可调方向

所有需要付角度代价的步骤都用单项集中分配。省去项下标，令
\[
 e_2=\Pi_2v/r,\qquad
 a_1=\frac{e_2-rv}{\sqrt{1-r^2}},\qquad
 \gamma=(a_1,-\mathcal R a_1)=\frac{t-pr^2}{1-r^2}.
\]
此处 \(e_2\) 只对应唯一的部分选中块，\((e_2,\mathcal R e_2)=-t\)。向量 \(a_1\) 垂直于 \(e,v\)，\(\Pi_2 a_1=\sqrt{1-r^2}\,e_2\)。由于 \(\gamma=t+O(h^2b^2)\)，
\[
 \sigma=\sqrt{1-\gamma^2}=b(1+O(h^2))>0,\qquad
 a_2=\frac{-\mathcal R a_1-\gamma a_1}{\sigma}.
\]
向量 \(a_1,a_2\) 是 \(e,v\) 的正交补内的正交单位向量，并有 \(\Pi_2a_2=0\)。最后一点可由 \(\Pi_2(-\mathcal R a_1)=\gamma\sqrt{1-r^2}\,e_2\) 直接检验。又因 \(\mathcal R^2=I\)，有 \(-\mathcal R a_2=\sigma a_1-\gamma a_2\)。这些关系在 \(b\) 很小时仍然成立。

### 6.3 精确接合与误差传播

令第 \(j\) 轮为需调整的一步。归纳假设此前总角度损失为 \(O(h^4b^2)\)，且第三层实际输入长度为
\[
             r R_{j-1}+h^2 b\,[X_j+O(h)].
\]
在第一个调整步骤，这由第 6.1 节的两种前缀保证。用 \(P=\cos\alpha_{j-1}, R=\sin\alpha_{j-1}\)，取输入
\[
 P e-zv-h^2 b(X a_1+Y_j a_2),\qquad
 z=\sqrt{R^2-h^4b^2(X^2+Y_j^2)}.
\]
其第三层长度为 \(r z+h^2 b\sqrt{1-r^2}\,X\)。对有界 \(X\)，这个量为正，因为 \(rR_{j-1}\) 与 \(hb\) 同阶。减去 \(rR_{j-1}\) 再除以 \(h^2 b\) 后，它等于 \(X+O(h^2)\)，对 \(X\) 的导数是 \(1+O(h^2)\)。所以可取 \(X=X_j+O(h)\) **精确**匹配第三层输入长度。均匀层已经匹配，余下的第二层由总质量守恒自动匹配。

反射后均匀坐标为
\[
              pP-sz=\cos(\alpha_{j-1}+d)+s(R-z)>0.
\]
用 \(R-z=h^4b^2(X^2+Y_j^2)/(R+z)\) 并展开反余弦，得
\[
              L_j=h^4b^2\Gamma_j(X_j^2+Y_j^2)+O(h^5 b^2).
\]
第三层输出长度为
\[
 \begin{aligned}
 &r(sP+pz)+h^2 b\sqrt{1-r^2}\,(\gamma X+\sigma Y_j)\\
 &\qquad=rR_j+h^2 b\, [\bar u_j+O(h)].
 \end{aligned}
\]
同样因主项与 \(hb\) 同阶，括号外的总长度严格为正。若还有下一步，(18) 给出 \(X_{j+1}=\bar u_j\)，故归纳成立。到达终点时有
\[
 L=h^4 b^2 F_T+O(h^5b^2),\qquad
 u_T=\bar u_T+O(h)=-B_T\nu_T+O(h).
\]
式 (16) 在此只用到 \(L=O(h^4b^2)\) 及末端 \(u_T\) 有界，故适用于所构造的路径。代入 \(F_T=B_T\nu_T^2\) 与 \(\nu_T\) 的数值，得到匹配 (17) 的上界。

## 7. 回到门槛和有限网格

合并两边界，得到整个 \([a,c_{\rm g}]\) 上的一致公式
\[
 g_{\min}(\rho)=g_{\rm g}(\rho)
 -\frac{h^4 w(\rho)}{\sqrt A\,s_*^2}B_T(\tau(\rho))
 +O(h^5w(\rho)). \tag{19}
\]
在 \(\rho=c\) 处，左端为 \(g_A=g_{\rm g}(c_{\rm g})\)。又因
\[
 g_{\rm g}'=-2T\sqrt A\,h^2/s_*+O(h^3),\qquad
 w(c)=w(a)(1+O(h)),\qquad \tau(c)-\tau(a)=O(hw(a)),
\]
且 (1) 给出的 \(B_T\) 在 \([-1,1]\) 上为 Lipschitz 函数，用中值定理即得 (2)。这里没有对成功率在一附近作逆函数展开，故零错误与其他固定正目标共用一个证明。

**有限网格推论。** 记 \(M_A(n)\) 为每块 \(n\) 个地址时每轮最少整数槽数。以 \(\widehat c\) 表示用 (3) 减去 (2)、各自略去余项后的值。存在只依赖 \(A,T\) 的常数 \(C>0\)，使充分大 \(K\) 时，对每个 \(n\ge1\) 同时有
\[
 \boxed{\quad \lceil nc\rceil\le M_A(n)
           \le\left\lceil n\bigl(c+C h^3w(a)\bigr)\right\rceil .\quad} \tag{20}
\]
特别地，适当放大 \(C\) 后，
\[
 \left\lceil n\bigl(\widehat c-C h^3w(a)\bigr)\right\rceil
 \le M_A(n)\le
 \left\lceil n\bigl(\widehat c+C h^3w(a)\bigr)\right\rceil.
\]
当 \(n=o(K^{3/2})\) 时，后一对上取整的差至多为一。常数的存在由渐近证明保证，本文未计算有限规模所需的具体数值。

先看 \(\rho\in[a,c_{\rm g}]\) 且 \(n\rho\) 为整数的网格点。非整数 \(a\) 时，此处必有 \(n\ge2\)。第 6 节中，所有集中分配都在网格上。若要用均分分配，改用选中数相差至多一的网格分配即可。写 \(x=\rho/K\)，该分配的第三层比例平方为
\[
       \|\Pi_2v\|^2
       =1-\frac{w(nx)}{n^2 x(1-x)}
       \ge1-\frac1n\ge\frac12 .
\]
等式用各块选中比例的方差 \(w(nx)/n^2\)，不等式用 \(w(nx)\le n q(x)\)，后者来自将 \(n\) 个数 \(x\) 保和集中。由于 \(\widetilde r=O(h)\)，混合仍可精确给出所需比例。因此式 (19) 对网格上的最小读出差也成立，余项常数与 \(n\) 无关。

右侧主表达式
\[
 G(\rho)=g_{\rm g}(\rho)
       -\frac{h^4 w(\rho)}{\sqrt A\,s_*^2} B_T(\tau(\rho))
\]
在 \([a,c_{\rm g}]\) 上每增加单位预算的下降速率至少为固定正数乘 \(h^2\)。这是因为修正项的 Lipschitz 常数为 \(O(h^4)\)，而集中斜率的绝对值与 \(h^2\) 同阶。比较 \(G(c)\) 与任一不小于 \(c+C h^3 w(a)\) 的区间内网格点，取 \(C\) 足够大即可抵消两端总共 \(O(h^5 w(a))\) 的误差。若向上取整所得网格点已达到 \(c_{\rm g}\)，则在该点与 \(\lceil a\rceil\) 中取较小者，第 2 节的集中方案已经达标。整数 \(a\) 时直接取集中方案，故证 (20)。

**单轮边界。** 若 \(T=1\)，充分大的 \(K\) 保证 \(a>1\)。由[首轮公式第 4 节](wide-first.md)，在此区间集中查询与必要的闲置混合已最优。连续模型也可直接沿用该节的支撑不等式。因此 \(c=c_{\rm g}\)，且 \(M_A(n)=\lceil nc\rceil\)。第 2 节的展开仍成立，式 (2) 用 \(B_1=0\) 即可。第 3 至 6 节的前缀调整只在至少两轮时才会出现。
