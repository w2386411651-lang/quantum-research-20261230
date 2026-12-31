# 接近临界比例时的二次增益和整数轮数

2026 年 12 月 30 日 UTC。RuoyuLiu，对应[节省轮数计划](plan-capacity-saving.md)前两项。本地理论稿，待独立复核。

## 1. 不丢失小量的公式

沿用[角度微分定理](capacity-saving-angle.md)。每轮预算是块长的 \(\rho=1+f\) 倍，单标记、只报块号。\(K\) 个等长块，\(t=1/K,\ h=\sqrt t,\ N=J-1,\ \beta=2\arcsin(h\sqrt\rho)\)。\(P_J^E\) 是只准集中与闲置的最优成功率，\(P_J\) 允许全部分配。角度 \(\theta=\arcsin\sqrt P\) 取值不超过 \(\pi/2\)，形式角度 \(\Theta\) 可以超过。记 \(g=G(0)\) 为纯解上的末步势差，\(F_J(t,z)\) 是它关于 \(f\) 的唯一局部零点。

令 \(J,K\to\infty,\ J\beta<\pi/2-0.8h,\ f\to f_\infty,\ z\to0\)。其中 \(f_\infty=0.09236508544\ldots\)。令 \(A,C,D\) 分别为[末步灵敏度](capacity-transition-curvature.md)的三个正数，置
\[
       H_0=\frac{A^2}{2D},\qquad r=\frac CA,\qquad \rho_\infty=1+f_\infty.
\]
对于接近饱和的 \(J\)，比较零点时要确保各试探比例上满足角度条件。下文若直接使用 \(F_J\)，假定从当前比例到该根的邻域内都满足此条件。使用 \(g\) 的公式不需此假设。

**定理一。** 记 \(d=\Theta_z-\Theta_E\)。则
\[
 \boxed{\quad
 d=\frac{h\,g_+^2}{2D}(1+o(1))
   = h H_0\big(F_J(t,z)-f\big)_+^2(1+o(1)) .
 \quad}                                                            \tag{1}
\]
第一处等价不要求 \(g\) 与零保持可估计的距离。实际角度和概率分别满足
\[
 \begin{aligned}
 u&=\theta_z-\theta_E=\min\{d,\pi/2-\theta_E\},\\
 P_J-P_J^E&=\sin u\,\sin(2\theta_E+u).                             
 \end{aligned}                                                       \tag{2}
\]
若 \(z_1<z_2\) 同时趋零，设 \(g_i=g(t,f,z_i)\)，两形式角还满足
\[
 \Theta_{z_1}-\Theta_{z_2}
       =\frac h{2D}\big[(g_1)_+^2-(g_2)_+^2\big]\,(1+o(1)).          \tag{3}
\]
当两个正部同时为零时，两角严格相等。

**证明。** 全轮判据的末步解具有一致二阶导数界。在 \(t=z=\tau=0,\ f=f_J^0\) 处，三个导数 \(-G_f,-G_z,-G_\tau\) 分别趋于 \(A,C,D\)，其中 \(f_J^0\to f_\infty\)。若固定 \(J\) 而沿 \(t\) 向零比较，角度条件一直成立，故现在的 \(g=o(1)\)。由 \(-G_\tau>2.9\)，有 \(\tau_*=o(1)\)。在整个积分段，\(-G_\tau=D+o(1)\)。于是
\[
        \int_0^{\tau_*}G(\tau)\,d\tau
                  =\frac{g_+^2}{2D}(1+o(1)).
\]
第一式由角度定理式 (3)、(4) 和关于 \(f\) 的中值定理得出。式 (2) 是截顶和三角恒等式。对式 (3)，在 \(g>0\) 的区域内，由角度定理式 (12) 得
\[
 -\partial_z B_J=\frac{g}{D}(C+o(1)),\qquad
             -\partial_z g=C+o(1).
\]
纯根与 \(z\) 无关，故这里的第二个极限也适用于在混合根固定三元组求出的 \(-\partial_z\Delta\)，两根距离是 \(O(\tau_*)\)。对两个导数的比值作一致估计再积分，即使网格极近也得到式 (3) 的相对精度。

## 2. 轮数与块数平方根同阶

令 \(s_\infty=0.95511283850\ldots\) 为[一阶位移](capacity-critical-uniform.md)中的极限。若
\[
 \frac J{\sqrt K}\to c,\quad 0<c<\frac\pi{4\sqrt{\rho_\infty}},
 \qquad K(f-f_\infty)\to x,\qquad Kz\to w,
\]
则
\[
 \boxed{\quad
 K^{5/2}(P_J-P_J^E)
       \longrightarrow H_0\sin(4c\sqrt{\rho_\infty})\,
                    (s_\infty-x-rw)_+^2 .
 \quad}                                                            \tag{4}
\]
趋近饱和时要额外考虑截顶。仍取相同的 \(f,z\) 缩放，若 \(J/\sqrt K\to\pi/(4\sqrt{\rho_\infty})\)，且
\[
      K^{5/2}(\pi/2-\Theta_E)\to b\in\mathbb R,\qquad
      L=H_0(s_\infty-x-rw)_+^2 ,
\]
则
\[
             K^5(P_J-P_J^E)\longrightarrow b_+^2-(b-L)_+^2.         \tag{5}
\]
若 \(0<b<L\)，充分大的配置上恰有 \(P_J=1>P_J^E\)。

确实，零端根距 \(f_\infty\) 按 \(O(\lambda^{J-1})\) 衰减，\(0<\lambda<1\)。在两种缩放下都比 \(1/K\) 小任意多阶。由统一二阶导数界和临界导数的极限，
\[
                 Kg\longrightarrow A(s_\infty-x-rw).
\]
可以先沿当前 \(f,z\) 把 \(t\) 变到零，再改动比例。代入 (1) 得 \(K^{5/2}d\to L\)。第一种情形用 \(\theta_E\to2c\sqrt{\rho_\infty}\) 及式 (2)，第二种用
\[
  1-P_J^E=\sin^2((\pi/2-\Theta_E)_+),\quad
  1-P_J=\sin^2((\pi/2-\Theta_E-d)_+)
\]
即可。这里使用的 \(\Theta_E\) 均指第 1 节角度条件内的形式解。

## 3. 只改变整数预算，让第 \(J\) 轮恰好达标

给定固定目标 \(0<p\le1\)，写 \(\Omega=\arcsin\sqrt p\)。目标意指在每个输入上成功概率至少为 \(p\)。\(T_p,T_p^E\) 是两种算法集合所需的最少轮数。

**定理二。** 任取趋零的正数列 \(\varepsilon_J\)，且 \(\varepsilon_J\ge J^{-2}\)。对每个充分大的整数 \(J\)，能选整数 \(K\) 和实数 \(f_0\)，使
\[
 K\sim\frac{4\rho_\infty}{\Omega^2}J^2,\qquad
 f_\infty-f_0\asymp\varepsilon_J,\qquad
 \Theta_E(K,J,f_0)=\Omega .
\]
固定 \(K,J\) 后，存在一个完全位于 \(f_0\) 左侧的开区间，长度为 \(\asymp h\varepsilon_J^2\)。取其中任何比例 \(f=m/n-1\)，只要 \(n\ge C_1\sqrt K/\varepsilon_J^2\)，都有
\[
       \boxed{\qquad T_p=J,\qquad T_p^E=J+1 .\qquad}                 \tag{6}
\]
对每一个该范围内的块长，可同时找到一对相邻的奇偶预算落在区间内。结论保持全部正整数同比倍数。另在 \(f_0\) 右侧最近的可用预算处，两种策略都只需 \(J\) 轮。常数可依赖目标，给出的块长是充分上界。

特别地，选 \(\varepsilon_J=J^{-2}\) 可在逆块数量级的临界区域里实现真正少一轮，块长只需 \(O(J^5)\)。选 \(\varepsilon_J=1/J\) 则有 \(O(J^3)\) 的构造。下文还将给出固定块长的另一种构造，其比例与临界点保持固定距离。

## 4. 证明与选点原则

先允许 \(K\) 取实数。对 \(f\to f_\infty\)，在
\[
               0.90<(\Omega-J\beta)/h<1.10                          \tag{7}
\]
内解 \(\Theta_E=\Omega\)。两端都满足首节条件。中项为
\(\Omega\sqrt K-2J\sqrt K\arcsin\sqrt{\rho/K}\)，关于 \(K\) 严格增加，因为 \(\arcsin u/u\) 在 \(0<u<1\) 严格增加。两端的解都满足 \(K\sim4\rho_\infty J^2/\Omega^2\)。角度常数在 \(0.95,1.01\) 之间，故由介值定理存在解。

由角度定理的一阶导数界，在 (7) 中一致有
\[
   \partial_f\Theta_E=\frac{\Omega}{2\rho_\infty}+o(1),\qquad
   K\partial_K\Theta_E=-\frac{\Omega}{2}+o(1).                      \tag{8}
\]
主项分别是 \(Jh/\sqrt{\rho(1-\rho t)}\) 和
\(-Jh\sqrt{\rho/(1-\rho t)}\)，其余均为 \(O(h)\)。因此上面的实根唯一，记作 \(k_E(f)\)，且
\[
                 k_E'(f)\sim k_E(f)/\rho_\infty
                       \sim 4J^2/\Omega^2 .
\]
令 \(f\) 从 \(f_\infty-3\varepsilon_J\) 走到 \(f_\infty-\varepsilon_J\)。像区间长为 \((8/\Omega^2+o(1))J^2\varepsilon_J>2\)。可在内部取整数 \(K=k_E(f_0)\)。

令 \(w_J=f_\infty-f_0+s_\infty/K\asymp\varepsilon_J\)。选取
\[
       f=f_0-\xi h w_J^2,\qquad
       \frac{\rho_\infty H_0}{2\Omega}<\xi<
                       \frac{\rho_\infty H_0}{\Omega}.               \tag{9}
\]
仍在 (7) 内。若 \(n\ge C_1/(h\varepsilon_J^2)\)，则全部倍数均有 \(z=O(h^2\varepsilon_J^4)=o(w_J)\)。在当前点把 \(g\) 先沿 \(t\) 再沿 \(f,z\) 展开，由临界导数收敛和 \(f_\infty-f_J^0=o(J^{-2})\) 得
\[
 \begin{aligned}
        g&=A w_J+o(w_J),\qquad d=(H_0+o(1))h w_J^2,\\
        \Omega-\Theta_E&=\left(\frac{\Omega\xi}{2\rho_\infty}
                        +o(1)\right)h w_J^2 .
 \end{aligned}
\]
所以 \(\Theta_E<\Omega<\Theta_z\)。取足够大的 \(C_1\)，式 (9) 的区间宽度大于 \(3/n\)，因而含有两种奇偶的相邻预算。最靠近 \(f_0\) 右侧的预算则由 (8) 使 \(\Theta_E>\Omega\)。这两种情形都有 \(J\beta=\Omega-h b_J\)，其中 \(0.90<b_J<1.10\)。

单步角度界给出 \(\theta_{J-1}\le\arcsin h+(J-1)\beta<\Omega\)。再用 \(\beta/h\to2\sqrt{\rho_\infty}>2\)，知 \((J+1)\beta>\Omega\)。从读出端取集中方向每步增加 \(\beta\) 即达标，若超出 \(\pi/2\) 则用饱和拼接。这就证明了式 (6) 和右端的断言。
