# 集中分配的临界比例随链长严格增加，并有精确的几何收敛率

RuoyuLiu，依据[比例区间研究计划](plan-capacity-band.md)第 2 项。本地研究稿，待独立同行复核。

## 1. 结论和范围

考虑唯一标记、等长分块、每轮并行查询量与单块长度之比为 \(\rho=1+f\) 的[极限末段问题](capacity-terminal.md)。记 \(J=N+1\ge2\)，本章固定
\[
                         0.079\le f\le0.100 .
\]
先在每一步都使用集中分配 \(E=(1,f)\)，解出归一化和相邻质量匹配方程。前缀长 \(N\)，记末步的输入、输出势为 \(U_N,V_N\)。本章的 \(U_N\) 表示势，区别于其他章节的最优值符号。与精确平分 \(F=(H,H),\ H=(1+f)/2\) 比较，定义
\[
       \Delta_N(f)=\Phi_E(V_N,U_N)-\Phi_F(V_N,U_N).
\]
两项均在**同一个集中归一化根**上计算。即使此时集中分配不占优，该差仍有定义。

**定理一。** 在第 2 节给定的区域，纯集中方程对每个 \(N\ge1\) 有唯一解。固定 \(f\)，\(U_N,V_N\) 随 \(N\) 严格增加，\(\Delta_N\) 严格减少。三者均一致收敛。固定 \(N\)，有
\[
 -5<U_N'(f)<-0.425,\qquad 0<V_N'(f)<0.2,\qquad \Delta_N'(f)>0.002 .
\]
无限链相应结论也成立。

**定理二。** \(J=2\) 整段均有 \(\Delta_1>0\)。对 \(J\ge3\)，存在唯一 \(f_J\) 满足 \(\Delta_{J-1}(f_J)=0\)，且
\[
 \operatorname{sgn}\Delta_{J-1}(f)=\operatorname{sgn}(f-f_J),\qquad
                 f_3<f_4<\cdots<f_\infty .
\]
这里 \(f_\infty=\lim_J f_J\) 也是无限链方程 \(\Delta_\infty(f)=0\) 的唯一根。严格包围为
\[
 \boxed{0.092365085441342878810679<f_\infty<
        0.092365085441342878810680 .}
\]
所有前缀步都以 \(E\) 为唯一全域最大分配。末步若 \(\Delta_N>0\)，则唯一全域最大分配是 \(E\)。若 \(\Delta_N=0\)，仅 \(E,F\) 并列。若 \(\Delta_N<0\)，则在这组势上 \(F\) 严格优于 \(E\)。故对 \(f\ge f_\infty\)，**每个有限长度**的集中链都给出连续与全部合法整数网格的共同最优值。对 \(f<f_\infty\) 本章仅判定该归一化链的单步最大性，不推断混合分配的权重或奇偶网格的最优值差。

**定理三。** 令 \(\alpha=\alpha(f)\) 为
\[
 (1-2f-f^2)(1+\alpha^2)=2(1+f^2)\alpha
\]
的小根。存在常数 \(c_*>0\) 使
\[
              f_\infty-f_J\ \sim\ c_*\,\alpha(f_\infty)^{2(J-1)} .
\]
因此相邻误差之比趋于 \(\alpha(f_\infty)^2\)，其严格范围为
\[
                 (0.24991064974511321919,\ 0.24991064974511321921).
\]
以上结论都限于极限归一化方程和由其给出的取等证书。有限块数的一致转移还要控制接近零的末步优势。

## 2. 单步导数和前缀证书

用[集中分配公式](capacity-band-pure.md)第 2 节的记号。设 \(c=f(1-f)\)，\(d=1-2f\)，
\[
 \begin{aligned}
 D&=Z(Z+v-u)-4cuv,\quad t=Z+f(v-u),\quad W=c(v+u)^2,\quad T=t^2+W,\\
 X&=Z^{-2}+fT/D^2,\qquad
 R=c(Z+2fv)^2/D^2,\qquad Q=c(Z-2fu)^2/D^2.
 \end{aligned}                                                     \tag{1}
\]
每次先由 \(X=1\) 解 \(Z=Z(v,u;f)\)，再取 \(R,Q\)。区域为
\[
 \begin{aligned}
 \mathcal T&=\{0\le v\le0.26,\quad 0\le u\le s v\},\qquad s=0.56,\\
 \mathcal D&=[V_l,V_h]\times[U_l,U_h]=[0.509,0.514]\times[0.17,0.26].
 \end{aligned}
\]
在两区域 \(1<Z<1.05\)。为验证此点，写
\[
 \begin{aligned}
 a&=Z+2fv,\quad b=Z-2fu,\quad S=2c/D^3,\\
 e&=Sa[Z^2+4fvZ+2fv(v+du)],\\
 q&=Sb[Z^2-4fuZ+2fu(u+dv)],\\
 T_*&=2/Z^3+2f[tT+W(2Z+v-u)]/D^3 .
 \end{aligned}
\]
直接求导得 \(X_Z=-T_*<0,\ X_v=-q<0,\ X_u=e>0,\ X_f>0\) 对 \(Z\ge1\) 成立。两区域 \(X(1)>1\)。在前缀令 \(x=v/Z,\ y=u/Z\)，\(A=D/Z^2,\ T_0=T/Z^2\)。第 7 节证书给出 \(A^2\ge T_0\)，故 \(X(1.05)<1\) 且根满足 \(Z\le\sqrt{1+f}\)。在末步由单调性只需在 \(V_l,U_h,f=0.100\) 验证 \(X(1.05)<1\)。

以下所有偏导都包含归一化根的变化。记 \(B=-R_v=Q_u,\ P=R_u,\ M=-Q_v\)，则
\[
 B=SabdZ-eq/T_*,\qquad P=Sa^2(Z+4cv)-e^2/T_*,\qquad
 M=Sb^2(Z-4cu)-q^2/T_* .
\]
再令
\[
 \ell_0=\frac{1-2f}{c}-\frac1{1+f},\qquad
 \ell_R=\partial_f\log R-\ell_0,\quad
 \ell_Q=\partial_f\log Q-\ell_0,\qquad L(v)=0.063-0.155v .
\]
**前缀不等式。** 在 \(\mathcal T\) 内，
\[
 \begin{aligned}
 &0<B<0.114,\quad P,M>0,\quad 0<R<0.082,\\
 &M-s B>L(v)>0,\qquad P+L(u)>\max\{0.13,B/s\},\\
 &4x\le\ell_R\le6.25x,\qquad -1.5x\le\ell_Q\le2.5x .
 \end{aligned}                                                     \tag{2}
\]
若 \(x\ge0.16\)，另有 \(M<0.125\)。这些界的整系数验证见第 7 节。

## 3. 前缀的双重单调性

置 \(g_1(v;f)=0\)，以
\[
 R(v,u)=Q(u,g_i(u)),\qquad u=g_{i+1}(v),\qquad
 Q_i(v)=Q(v,g_i(v))                                                \tag{3}
\]
递推。为简洁省略参数 \(f\)，本节的撇号表示对势求导。对所有 \(i\)，有 \(g_i(0)=0,\ 0\le g_i'<s\)。事实上 (3) 左减右的 \(u\) 导数为
\[
 D_i(v,u)=P(v,u)+M(u,g_i(u))-B(u,g_i(u))g_i'(u)>\max\{0.13,B(v,u)/s\}.
\]
在 \(u=0\) 时，左减右对 \(v>0\) 严格负。在 \(u=sv\) 边上，沿 \(v\) 的导数为 \(-B+sD_i>0\)，起点值为零。故根唯一，\(g_{i+1}'(v)=B(v,u)/D_i(v,u)\in(0,s)\)，归纳成立。特别有 \(Q_i'<-L\)。

因 \(Q_u>0\)，从 \(g_2(v)>g_1(v)\) 对 \(v>0\) 出发，(3) 逐次给出
\[
                g_{i+1}(v)>g_i(v),\qquad Q_{i+1}(v)>Q_i(v).
\]
以满足相同斜率界的另一函数替换右侧 \(g_i\)，新根的变化至多为两函数一致距离乘 \(\theta=0.114/0.13<1\)。因而 \(g_i\) 一致几何收敛到固定点 \(g\)。

研究 \(f\) 方向时，匹配等式使共同的对数导数 \(\ell_0\) 完全消去。取 \(u=g_{i+1}(v)\)，则
\[
 D_i(v,u)\partial_f g_{i+1}(v)
 =R(v,u)[\ell_Q(u,g_i(u))-\ell_R(v,u)]
       +B(u,g_i(u))\partial_f g_i(u).
\]
由 \(2.5s<4/1.05\) 及 (2)，当 \(v>0\) 时方括号严格负。又有
\[
 0.082(6.25+1.5s)+0.114\cdot9s<0.13\cdot9 .
\]
故 \(-9v\le\partial_f g_i(v)\le0\)，且 \(i\ge2,\ v>0\) 时后一个不等号严格。

还需保证导数能传到极限。对 (3) 再求导，令 \(m_{i,ab}\) 表示 \(g_i\) 在两个变量 \(a,b\in\{v,f\}\) 上二阶偏导的最大绝对值。一阶导已有一致界，(1) 的所有二阶导在紧区间上有界。将内层 \(g_i\) 的二阶项单列，外层 \(g_{i+1}\) 的二阶导移至左侧除以 \(D_i\)，就有某个与 \(i\) 无关的 \(C\) 满足
\[
 \begin{aligned}
 m_{i+1,vv}&\le C+\theta s^2m_{i,vv},\\
 m_{i+1,vf}&\le C+\theta s(m_{i,vf}+9U_h m_{i,vv}),\\
 m_{i+1,ff}&\le C+\theta(m_{i,ff}+18U_h m_{i,vf}+81U_h^2m_{i,vv}).
 \end{aligned}
\]
依次得到全部二阶导一致有界。对 \(g_k-g_i,\ k>i\) 在每个坐标作步长 \(\theta^{i/2}\) 的单边差分，取朝向区间内部的一侧，得一阶导差为 \(O(\theta^{i/2})\)。因此 \(g_i\to g\) 在 \(C^1\) 下几何收敛，且 \(g'\) 为 Lipschitz 函数。取 \(Q_\infty(v)=Q(v,g(v))\)。

## 4. 末步方程与导数

在 \(\mathcal D\) 上先解第二个条件，记 \(V=\mathcal V(U,f)\)，再解第一个条件。
\[
 \begin{aligned}
 F_N(U,f)&=R(\mathcal V(U,f),U)-Q_N(U)=0,\\
 W_*(V,U,f)&=Q(V,U)-1+1/(4V^2)=0 .
 \end{aligned}                                                     \tag{4}
\]
下文 \(N=\infty\) 时也适用。第 7 节在整个 \(\mathcal D\) 上验证 \(P,M>0,\ 0<B<0.1\) 和四个边界符号
\[
 \begin{aligned}
 W_*(V_l,U_l,f)&>0>W_*(V_h,U_h,f),\\
 R(V_l,U_l)&<Q(U_l,0),\qquad R(V_h,U_h)>Q(U_h,sU_h).
 \end{aligned}
\]
因 \(W_{*,V}=-M-1/(2V^3)<-3,\ W_{*,U}=B>0\)，\(\mathcal V\) 唯一且
\[
   \eta=\mathcal V_U=\frac{B}{M+1/(2V^3)},\qquad
   \tau=\mathcal V_f=\frac{Q_f}{M+1/(2V^3)} .
\]
以下无参数的 \(B,P,M,R,\ell_R\) 都按末步取值。定义
\[
 \begin{aligned}
 D_-&=P-B\eta+L(U),& D_+&=P-B\eta+0.125,\\
 k_-&=\frac{R(\ell_R-2.5U)-B\tau}{D_+},&
 k_+&=\frac{R(\ell_R+1.5U)-B\tau+0.114\cdot9U}{D_-}.
 \end{aligned}
\]
末步区间证书给出
\[
 \begin{aligned}
 &0<\eta<0.03,\qquad 0<\tau-\eta k_+,\qquad \tau<0.2,\\
 &D_->0.09,\qquad k_->0.425,\qquad k_+<5 .
 \end{aligned}                                                     \tag{5}
\]
由于 \(U/Z(U,g_N(U))\ge0.17/1.05>0.16\)，(2) 给出
\(D_-<F_{N,U}<D_+\)。由两边符号，\(F_N\) 有唯一根 \(U_N\)，取 \(V_N=\mathcal V(U_N,f)\)。由 \(Q_{N+1}>Q_N\)，得 \(U_{N+1}>U_N,\ V_{N+1}>V_N\)。由第 3 节的 \(C^1\) 收敛及 \(F_{N,U}>0.09\)，两者都在 \(C^1\) 下一致收敛。

在根处再次消去 \(\ell_0\)，得
\[
 F_{N,f}=R[\ell_R-\ell_Q(U,g_N(U))]-B\tau-
                    B(U,g_N(U))\partial_f g_N(U).
\]
前缀界给出 \(k_-\le F_{N,f}/F_{N,U}\le k_+\)。所以
\[
   -5<U_N'=-F_{N,f}/F_{N,U}<-0.425,\qquad
   0<V_N'=\tau+\eta U_N'<0.2 .
\]

## 5. 同时控制符号判据和真实差值

对任一 \(v>u\)，令
\[
 \begin{aligned}
 \lambda&=\frac{v-u}{Z+v-u},\qquad w=\frac{4vu}{Z(Z+v-u)},\qquad
 r=\frac{w}{\lambda},\qquad D_w(X)=1-wX(1-X),\\
 C&=1-r(H+f)-wfH(1-r),\\
 G&=\Phi_E-\Phi_F
 =\frac{(1-f)^2\lambda}{2Z D_w(f)D_w(H)}\,C .
 \end{aligned}                                                     \tag{6}
\]
恒等式见[集中与平分的比较](capacity-band-pure.md)第 5 节。在末步 \(\Delta_N(f)=G(V_N,U_N,f)\)，记 \(C_N(f)=C(V_N,U_N,f)\)。对 \(Y\in\{G,C\}\) 写
\[
               b_Y=-(Y_U+\eta Y_V),\qquad a_Y=Y_f+\tau Y_V .
\]
第 7 节证书还给出
\[
 \begin{aligned}
 &0.6<b_G<0.95,\qquad 5<b_C<11,\qquad |G_V|<1,\\
 &a_G+0.425 b_G>0.002,\qquad a_C+0.425 b_C>0.4 .
 \end{aligned}                                                     \tag{7}
\]
沿 \(V=\mathcal V(U,f)\) 对 \(U\) 的偏导是 \(-b_Y\)，故 \(\Delta_N,C_N\) 随 \(N\) 都严格减小。沿 \(f\) 的全导数为 \(a_Y-b_Y U_N'\)，故 \(\Delta_N'>0.002,\ C_N'>0.4\)。这证明定理一，并给出两种等价判据。

**为何非负号足够。** 第 2 节的区域内 \(w<0.43\)。在前缀 \(v>0\) 时有 \(w<0.16,\ r<1.33\)，于是 \(C>0\)。在末步若 \(C\ge0\)，则
\[
   r\rho\le\frac{\rho(1-wfH)}{H+f-wfH}<1.78<2(1-w/4).
\]
中间的分式随 \(w\) 递增，代入 \(0.43\) 后的严格不等式由第 7 节的三次多项式检验。前缀也满足 \(r\rho<2(1-w/4)\)。

为看清在 \(w<0.43\) 的范围上述条件仍然充分，令
\(A_w(X)=[X-\lambda X(1-X)]/D_w(X)\)。其导数与 \(1-\lambda+2\lambda X-wX^2\) 同号，为正。固定两项和，按积通分，两端较大值记作 \(m\le \rho/(1-w/4)\)。分子减去 \(m\) 倍分母的二次系数是 \(w(2\lambda-wm)\)。故 \(w>0\) 时严格凸，内部取值严格较差。\(w=0\) 时两项和随积严格减小。若有三项或更多正项，取最小两项，其和 \(s_0\le2\rho/3<1\)。按[合并公式](capacity-band-pure.md)第 5 节，\(A_w(s_0)>2A_w(s_0/2)\) 由
\[
  1+(r-w)(1-3s_0/2)-ws_0^2/2
  \ge 1-2f/\rho-0.43(2\rho/3)^2/2>0
\]
保证。故合并严格改进。最后两项仅需比较 \(E,F\)，(6) 给出所述唯一性或并列情形。各步最大性一旦成立，由[平方余量和取等构造](capacity-terminal-pair.md)即得共同最优值，因为 \(E\) 始终在合法网格内。

第 7 节给出 \(\Delta_1(0.079)>0\)、\(\Delta_2(0.079)<0\)、\(\Delta_\infty(0.100)>0\) 的证书，其中后两式用更窄的包围和已证单调性推出。因此每个 \(J\ge3\) 都有唯一根 \(f_J\)，严格递增且小于 \(f_\infty\)。由 \(\Delta_N\) 一致收敛，极限即 \(f_\infty\)，定理二得证。特别在 \(f=f_\infty\) 处，有限链的末步差全部严格为正，但这些正数没有共同的正下界。

## 6. 临界值的精确收敛率

以下先固定 \(f\)。原点 \(P_0=M_0\)，\(B_0/M_0=(1-2f-f^2)/(1+f^2)\)。在 (3) 固定点对 \(v\) 求导并代入零，得
\[
             g'(0)=\frac{B_0}{2M_0-B_0 g'(0)}=\alpha(f).
\]
由 \(0<g'(0)<s<1\)，这正是定理三的小根。

固定 \(x_0=U_\infty(f)\)，置 \(x_{i+1}=g(x_i)\)。因 \(0<x_i\le s^i x_0\) 且 \(g'\) 为 Lipschitz 函数，有 \(g(x_i)/(\alpha x_i)=1+O(x_i)\)。乘积收敛到正数，故 \(x_N/\alpha^N\) 收敛到正数。

令 \(e_j(v)=g(v)-g_j(v)\)。用 \(u_j=g_{j+1}(v),\ u_*=g(v)\)，记两条线段上的平均导数比为
\[
 h_j(v)=\frac{\int_0^1 B(u_*,g_j(u_*)+t[g(u_*)-g_j(u_*)])\,dt}
                   {\int_0^1 D_j(v,u_j+t[u_*-u_j])\,dt}.
\]
将 (3) 在 \(u_j,u_*\) 相减，得到精确式
\[
       e_{j+1}(v)=h_j(v)e_j(g(v)),\qquad
       e_N(x_0)=x_N\prod_{i=0}^{N-2}h_{N-1-i}(x_i).                 \tag{8}
\]
由第 3 节的 \(C^1\) 几何收敛，\(h_j\) 一致几何收敛到将上式中所有 \(g_j,g_{j+1}\) 换成 \(g\) 的 \(h_\infty\)。后者为 Lipschitz 函数，且 \(h_\infty(0)=\alpha\)。所有 \(h_j,h_\infty\) 都有共同的正下界，因为 \(B\) 在紧域内严格正，且 \(D_j\) 一致有上界。

在 (8) 的乘积中将每个因子除以 \(\alpha\) 后取对数。拆成
\[
 \sum_{i=0}^{N-2}\log\frac{h_\infty(x_i)}{\alpha}
 \quad+\quad
 \sum_{j=1}^{N-1}\log\frac{h_j(x_{N-1-j})}{h_\infty(x_{N-1-j})}.
\]
第一项由 \(\sum x_i<\infty\) 绝对收敛。第二项每项以 \(O(\theta^{j/2})\) 控制，固定 \(j\) 时趋于 \(\log[h_j(0)/\alpha]\)，故整和收敛到有限数。由此
\[
                 e_N(U_\infty)\sim c_0(f)\,\alpha^{2N},
                 \qquad c_0(f)>0 .
\]

在 (4) 的第一式取 \(U=U_\infty\)，右侧残量为 \(Q_\infty(U_\infty)-Q_N(U_\infty)\)，与 \(B(U_\infty,g(U_\infty)) e_N(U_\infty)\) 渐近等价。因 \(F_{N,U}\) 一致收敛且严格正，均值定理给出 \(U_\infty-U_N\) 与 \(\alpha^{2N}\) 的正倍数渐近等价。再由 \(\eta>0,\ b_G>0,\ b_C>0\)，同样结论适用于 \(V_\infty-V_N,\ \Delta_N-\Delta_\infty,\ C_N-C_\infty\)。最后取 \(f=f_\infty\)，在 \(f_J,f_\infty\) 之间应用均值定理，
\[
      f_\infty-f_J=\frac{\Delta_N(f_\infty)-\Delta_\infty(f_\infty)}
                             {\Delta_N'(\xi_J)},\qquad N=J-1.
\]
分母趋于 \(\Delta_\infty'(f_\infty)>0\)，证明定理三。

## 7. 可复核的有理证书

运行 [verify_critical_pure.py](verify_critical_pure.py)，同目录保留它所引用的本地核验模块。程序只需 Python 标准库。前缀使用整数系数，矩形和残量检验使用有理数与向外舍入的整数区间。十进制牛顿迭代只负责建议检验中心。所有证明所需的不等式都会重新精确核验。

### 7.1 前缀多项式

在第 2 节的 \(x,y,A,T_0\) 记号下，置
\[
 \begin{aligned}
 &t_0=1+f(x-y),\quad T_0=t_0^2+c(x+y)^2,\quad
 \mathcal A=A^3+f[t_0 T_0+c(x+y)^2(2+x-y)],\\
 &a_0=1+2fx,\quad b_0=1-2fy,\quad
 e_0=1+4fx+2fx(x+dy),\quad q_0=1-4fy+2fy(y+dx),\\
 &J_0=A[T_0+f(2t_0(x-y)+d(x+y)^2)]+8dfxyT_0 .
 \end{aligned}
\]
由 (1) 得 \(Z_f/Z=J_0/(2\mathcal A)\)，于是
\[
 \begin{aligned}
 \ell_R&=\frac{4x}{a_0}+\frac{8dxy}{A}
           -\frac{e_0 J_0}{a_0 A\mathcal A}+\frac1{1+f},\\
 \ell_Q&=-\frac{4y}{b_0}+\frac{8dxy}{A}
           -\frac{q_0 J_0}{b_0 A\mathcal A}+\frac1{1+f}.
 \end{aligned}
\]
\(B,P,M\) 用[集中前缀导数程序](verify_band_pure.py)中的多项式分子，公分母为 \(A^3\mathcal A Z^3\)。利用
\[
        1+\frac{3fT_0}{2A^2}\le Z^3\le(1+f/2)^3,\qquad
        x\le v,\quad u\le(1+f/2)y
\]
作保守代换。先对 \(A^2-T_0\) 除去因子 \(x\) 后验证严格正，由此使用上述上界没有循环依赖。对两个对数导数同样约去 \(x\)。把 \(y=xr_0\) 代入，在 \((x,r_0,f)\in[0,0.26]\times[0,0.56]\times[0.079,0.100]\) 上逐一检验。检验 \(M<0.125\) 时把第一段下界改为 \(0.16\)。

具体把每个区间 \([l,h]\) 的变量换成 \((l+ht)/(1+t)\)，按该变量次数通分。所有单项式系数均严格正，包括各变量取最高次时的系数，闭端点也覆盖。程序共核验 14 个多项式，16,439 个正系数。

### 7.2 末步盒

用 \(X_v<0,\ X_u>0,\ X_f>0\) 包围每个盒的归一化根。根用有理二分法，区间宽至多 \(10^{-35}\)。四个边界符号在 64 个等分的 \(f\) 区间上检验，严格余量均大于 \(10^{-6}\)。另在 \(\mathcal D\) 把 \(U\) 等分为 24 段，\(f\) 等分为 8 段，\(V\) 保留全段。共 192 个闭盒。用 (1) 的直接导数和
\[
 Z_v=-q/T_*,\qquad Z_u=e/T_*,\qquad
 Z_f=\frac{(T+f[2t(v-u)+d(v+u)^2])/D^2+8fdvuT/D^3}{T_*}
\]
验证第 4 节的符号、(5) 与 (7)。对 (6) 的三偏导使用区间自动微分。

### 7.3 由有限残量严格包围无限链

用任意有理试探链 \(z_0=0,z_1,\ldots,z_n=\widetilde U,z_{n+1}=\widetilde V\)，每对相邻点均在相应区域内。这里 \(z_i\) 表示试探势。设
\[
   r_i=\left|R(z_{i+1},z_i)-Q(z_i,z_{i-1})\right|,\qquad 1\le i\le n.
\]
有限链取 \(d_0=0\)，无限链取 \(d_0=s z_1\)。后者来自 \(0\le g(z_1)\le s z_1\)，无需假设未知更早前缀正好为零。递推
\[
 d_i=(r_i+0.114d_{i-1})/0.13,\quad 1\le i<n .
\]
由 (3) 的斜率下界，有 \(|z_i-g_{i+1}(z_{i+1})|\le d_i\)。无限链时同一递推控制 \(|z_i-g(z_{i+1})|\)。令
\[
    \epsilon_v=|W_*(\widetilde V,\widetilde U,f)|/3,\qquad
    \epsilon_u=(r_n+0.114d_{n-1}+0.1\epsilon_v)/0.09 .
\]
则 \(|\widetilde V-\mathcal V(\widetilde U,f)|\le\epsilon_v\)。由 \(B<0.1,\ F_{N,U}>0.09\)，得 \(|\widetilde U-U_N|\le\epsilon_u\)，其中 \(N=n\) 或 \(\infty\)。由 (7) 先沿竖直方向、再沿消元曲线比较，
\[
     |G(\widetilde V,\widetilde U,f)-\Delta_N(f)|
          \le\epsilon_v+0.95\epsilon_u .
\]
所有检验中心的 \(\epsilon_v+\epsilon_u<10^{-26}\)。无限链检验用 \(n=96\)。下表给出各根的严格下界，严格上界一律为该数加 \(10^{-24}\)。两端差值的符号分别严格负、严格正。

| \(J\) | \(f_J\) 的严格下界 |
|---:|---:|
| 3 | 0.079666461527637769073705 |
| 4 | 0.089674183847013219448915 |
| 5 | 0.091727233278336486522567 |
| 6 | 0.092208358789947864744177 |
| 7 | 0.092326123903086027748297 |
| 8 | 0.092355364016881598759460 |
| 9 | 0.092362657088060626363644 |
| 10 | 0.092364478651407743488015 |
| 16 | 0.092365085293525951534598 |
| 33 | 0.092365085441342878802127 |
| \(\infty\) | 0.092365085441342878810679 |

由同一次无限链残量和第 4 节的导数界，还得到
\[
 \begin{aligned}
 0.22718068633870468132&<U_\infty(f_\infty)<0.22718068633870468133,\\
 0.51221356013896418259&<V_\infty(f_\infty)<0.51221356013896418260 .
 \end{aligned}
\]
最后将 \(f_\infty\) 的两端代入定理三的二次式检验小根，
\(0.49991064176021820229<\alpha(f_\infty)<0.49991064176021820230\)，由此得到收敛率的严格包围。
