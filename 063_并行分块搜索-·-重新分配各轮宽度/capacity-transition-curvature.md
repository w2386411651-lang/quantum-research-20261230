# 末步临界点的灵敏度、混合曲率与逆块数二阶项

RuoyuLiu，对应[联合过渡研究计划](plan-capacity-transition.md)第 3 项。本地研究稿，待独立复核。

## 1. 结论与归一化

写 \(t=1/K,\ J=N+1,\ \rho=1+f\)。集中分配为 \(E=(1,f)\)，近平分为 \(F_z=(\rho/2+\sqrt z,\rho/2-\sqrt z)\)。在[每个边界重新归一化的反向链](capacity-critical-uniform.md)上，前缀全用集中分配，末步近平分的平方权重记为 \(\tau\)。解归一化、相邻质量匹配和读出方程后，比较
\[
                G=(V_{F_z}-V_E)/4
\]
在末步的取值。这里使用该章式 (4) 的带帽变量，正文省去帽子。令 \(f_J^0=f_J(0,0)\) 为[纯集中临界点](capacity-critical-pure.md)。下列偏导均在 \(t=z=\tau=0,\ f=f_J^0\) 处计算，偏导时其他外部参数固定，内部链变量随方程变化。

**定理。** 当 \(J\to\infty\)，下列极限存在且严格为正，
\[
  A=\lim(-G_f),\qquad B=\lim G_t,\qquad C=\lim(-G_z),\qquad
  D=\lim(-G_\tau).
\]
每个固定 \(J\ge60\) 的纯集中平局分支有
\[
 f_J(t,0)=f_J^0+s_Jt+d_Jt^2+O_J(t^3),\qquad
 s_J\to s_\infty=B/A,\quad d_J\to d_\infty .
\]
特别地，二阶系数是 \(d_J=\tfrac12\partial_t^2 f_J(0,0)\)。结论只涉及各阶系数在原点的极限，未断言三阶余项对 \(J\) 一致，也无需假定无限链在正 \(t\) 处可解析延拓。

令 \(f_\infty=\lim f_J^0\)。写 \(f_\infty-f_J^0\sim c_*\lambda^{J-1}\) 如[首项常数定理](capacity-transition-constant.md)。下表每项**严格上界等于所列严格下界加 \(10^{-40}\)**。

| 量 | 严格下界 |
|---|---:|
| \(A\) | 0.7717478162033103791213644125539612653428 |
| \(B\) | 0.7371062473408585820058467798114325018273 |
| \(C\) | 0.0052439345176554266149011174352645319146 |
| \(D\) | 3.3972881104322150465722433331549173392865 |
| \(s_\infty=B/A\) | 0.9551128385009569352724086294934270583984 |
| \(d_\infty\) | 0.8493953189505733698887021084809651223850 |
| \(s_\infty/c_*\) | 5.9855212426191566252068807694377087880726 |
| \(1/\lambda\) | 4.0014301152028200506382565813652800507090 |
| \(C/A\) | 0.0067948809281424086301735071427438504460 |
| \(A/D\) | 0.2271658426123670399791430386647560038569 |
| \(A^2/(2D)\) | 0.0876573714760395856396164338336861363935 |
| \(2\sqrt{1+f_\infty}\,A^2/D\) | 0.3664648628660057719380649400399570120012 |

\(G\) 的符号约定是近平分减集中，与[首项常数定理](capacity-transition-constant.md)的集中减平分相反。因而该章的 \(S_f,\psi\) 在这里分别就是 \(A,C\)。

## 2. 从末步起计数，消去三个变量

从本章开始，末步编号 \(i=0\)，向更早的步骤逐一编号到 \(i=N\)。记单步参数为 \(Z_i,u_i,v_i,g_i\)，暂省下标。写
\[
 \begin{aligned}
 D_x&=Z(Z+v-u)-4uvx(1-x),\\
 \Phi&=\sum_x\frac{x[Z+(v-u)x]}{D_x},\quad
 Y=\sum_x\frac{x[Z+v+(1-2x)u]}{D_x},\quad
 W=\sum_x\frac{u(1+v/Z)x(1-x)}{D_x},\\
 L&=(V-g)/4=\Phi-\frac{tZ(g+2Y)^2}{4[1+tZ(g+4W)]},\\
 c&=1-\frac{tZ(g+2Y)}{1+tZ(g+4W)},\qquad
 X=-L_Z,\quad R=L_u,\quad Q=-L_v .
 \end{aligned}                                                       \tag{1}
\]
在这些偏导中 \(g\) 独立。仅用 \(E\) 时，链方程为
\[
 \begin{gathered}
 X_i=1,\qquad R_i=Q_{i+1}\ (0\le i<N),\qquad
 Q_0+c_0^2/(4v_0^2)=1,\\
 u_N=0,\quad u_i=v_{i+1}/c_{i+1},\quad
 g_0=1/v_0,\quad g_{i+1}=(g_i+4L_i)/c_{i+1}.                         \tag{2}
 \end{gathered}
\]
在 \(t=0\) 有 \(c_i=1\)，\(L_i=\Phi_i\)。用 \(X_i=1\) 消去 \(Z_i\)，将消元后的 \(R_i,Q_i\) 写成 \(\mathcal R_i,\mathcal Q_i\)。令
\[
 T_i=-X_{Z,i},\quad P_i=\mathcal R_{u,i},\qquad
 B_i=-\mathcal R_{v,i}=\mathcal Q_{u,i},\quad M_i=-\mathcal Q_{v,i}.
\]
有下标的 \(B_i\) 是质量导数，区别于表中的 \(B\)。在前缀的零阶匹配中，记
\(dv_{i+1}=e_i\,dv_i+p_i\,df\)。第 3 节列出求 \(e_i,p_i\) 的递推。令
\[
 \begin{aligned}
 \Omega&=M_0+1/(2v_0^3),\qquad \eta=B_0/\Omega,\quad
 \sigma=\mathcal Q_{f,0}/\Omega,\\
 F_U&=P_0-B_0\eta+M_1-B_1 e_1,\\
 F_f&=\mathcal R_{f,0}-B_0\sigma-\mathcal Q_{f,1}-B_1p_1 .
 \end{aligned}                                                       \tag{3}
\]
这些量与[首项常数计算](capacity-transition-constant.md)一致，\(F_U>0.09\)。

令 \(\Delta=\Phi(F_0)-\Phi(E)\)，\(b=\nabla_{Z,u,v}\Delta\)，并记消去 \(Z\) 后的三偏导为 \(\delta_v,\delta_u,\delta_f\)。例如 \(\delta_u=b_u+b_ZZ_u\)。记 \(\ell=\delta_u+\eta\delta_v\)。纯解对 \(f\) 求导时，\(dv_1/df=-F_f/F_U\)，所以
\[
               A_J=-G_f=-(\delta_f+\sigma\delta_v)+\ell F_f/F_U .
\]
而 \(C_J=-G_z=-\phi''(\rho/2)\)，其中 \(\phi(x)=x[Z+(v-u)x]/D_x\) 在纯解末步计算。

对于混合曲率，令 \(\mathsf H\) 表示[临界混合定理](capacity-critical-mix.md)式 (4) 的末步雅可比矩阵。该定理给出 \(D_J=-G_\tau=b^{\mathsf T}\mathsf H^{-1}b\)。先消去 \(Z\)，矩阵的 Schur 补与右端为
\[
 \begin{pmatrix}
 P_0+M_1-B_1 e_1&-B_0\\ -B_0&\Omega
 \end{pmatrix},
 \qquad
 \binom{\delta_u}{\delta_v}.
\]
再消去 \(v_0\)，得到无矩阵求逆的标量公式
\[
 \boxed{\quad D_J=\frac{b_Z^2}{T_0}+
               \frac{\delta_v^2}{\Omega}+\frac{\ell^2}{F_U}.\quad}    \tag{4}
\]
在 \(t=0\) 处，从任意固定深度 \(i\) 向末步看，纯解和 \(e_i,p_i\) 随 \(J\to\infty\) 收敛。这由[纯集中临界定理](capacity-critical-pure.md)的 \(C^1\) 收敛及 \(f_J^0\to f_\infty\) 保证。因此 \(A_J,C_J,D_J\) 都收敛。程序另在未消去 \(Z\) 的三阶矩阵上直接解方程，交叉核对 (4)。

## 3. 两个阶次共用同一个线性方程组

沿 \(f=f_J(t,0)\) 展开。\([t^k]\) 一律取幂级数系数，\(k=1,2\)。令 \(a_i=[t^k]v_i,\ h=[t^k]f\)。把所有未知量只保留到 \(k-1\) 阶代入 (1)，仍保留显式 \(t\)。在该代入下取出的 \(k\) 阶系数用方括号加星号表示。定义
\[
 \begin{aligned}
 \xi_i&=[t^k]_*X_i,\quad
 r_i=[t^k]_*R_i-Z_{u,i}\xi_i,\quad
 q_i=[t^k]_*Q_i+Z_{v,i}\xi_i,\\
 S_i&=[t^k]_*(v_i/c_i),\qquad S_{N+1}=0,\\
 \mathcal E&=[t^k]_*\frac{c_0^2}{4v_0^2},\qquad
 \mathcal G=[t^k]_*(L_{0,F_0}-L_{0,E})+b_Z\xi_0/T_0 .
 \end{aligned}                                                       \tag{5}
\]
由于 \(g_i\) 仅在乘有 \(t\) 的项中进入 \(L,c\)，求第 \(k\) 阶质量不需要第 \(k\) 阶 \(g_i\)。同理 \(c_i\) 的第 \(k\) 阶也完全已知。由 \(R_Z=-T_iZ_u,\ Q_Z=T_iZ_v\) 与 \(X=1\)，有
\[
 \begin{aligned}
 [t^k]u_i&=a_{i+1}+S_{i+1},\\
 [t^k]Z_i&=Z_{v,i}a_i+Z_{u,i}(a_{i+1}+S_{i+1})+Z_{f,i}h+\xi_i/T_i,\\
 [t^k]R_i&=-B_ia_i+P_i(a_{i+1}+S_{i+1})+\mathcal R_{f,i}h+r_i,\\
 [t^k]Q_i&=-M_ia_i+B_i(a_{i+1}+S_{i+1})+\mathcal Q_{f,i}h+q_i .
 \end{aligned}                                                       \tag{6}
\]
置 \(a_{N+1}=0\)。对 \(0\le i<N\)，记 \(j_i=B_{i+1}S_{i+2}-P_i S_{i+1}+q_{i+1}-r_i\)。从 \(e_N=p_N=w_N=0\) 起，对 \(i=N-1,\ldots,1\) 消元。将
\(a_{i+1}=e_i a_i+p_i h+w_i\) 代入 (6) 的匹配式，得到
\[
 \begin{aligned}
 D_i^*&=P_i+M_{i+1}-B_{i+1}e_{i+1},\\
 e_i&=B_i/D_i^*,\\
 p_i&=(\mathcal Q_{f,i+1}-\mathcal R_{f,i}+B_{i+1}p_{i+1})/D_i^*,\\
 w_i&=(j_i+B_{i+1}w_{i+1})/D_i^* .
 \end{aligned}                                                       \tag{7}
\]
其中 \(e_i,p_i\) 两阶完全相同。末步读出和第一条匹配式分别给出
\[
 \begin{aligned}
 \theta&=(B_0 S_1+q_0+\mathcal E)/\Omega,\qquad
       a_0=\eta a_1+\sigma h+\theta,\\
 U_*&=(j_0+B_1 w_1+B_0\theta)/F_U,\qquad
       a_1=U_*-F_f h/F_U .
 \end{aligned}
\]
最后用 \([t^k]G=0\)，得
\[
  \boxed{\quad h=\frac{\ell U_*+\delta_v\theta+\delta_u S_1+\mathcal G}{A_J}.\quad} \tag{8}
\]
取 \(k=1\)，分子即 \(B_J=G_t\)，而 \(h=s_J\)。由 (6)、(7) 回代得到各步一次系数。再沿 (2) 计算 \([t]g_i\)，从而得到二阶所需全部输入。取 \(k=2\)，(8) 给出 \(h=d_J\)。

## 4. 早期步骤的一致多项式界

固定 \(J\ge60\)，令 \(m_i=i+1\)。逐步使用
\[
 \begin{gathered}
 0\le e_i\le0.56,\qquad |p_i|\le9v_i,\qquad
 D_i^*>0.13,\qquad B_{i+1}/D_i^*<0.88\quad(1\le i<N),\\
 0<g_i\le5m_i,\quad 1<Z_i<1.05,\quad
 0\le v_i\le0.514,\qquad 0\le u_i\le0.26 .
 \end{gathered}
\]
第一行由[纯集中前缀界](capacity-critical-pure.md)得出，因为 \(e_i,p_i\) 分别是该前缀函数的两个偏导，且 \(0.114/0.13<0.88\)。第二行来自该章的纯解区域，以及 \(g_0<2,\ 4\Phi_i(E)<5\)。由同一章的导数公式，\(T_i>1,\ |Z_{v,i}|,|Z_{u,i}|<1,\ |Z_{f,i}|<5,\ |\mathcal R_{f,i}|,|\mathcal Q_{f,i}|<10\)，并有 \(P_i,M_i,B_i<1\)。这些宽界也可由 (1) 在 \(t=0\) 直接求导，使用 \(D_x\ge1\) 对 \(x=1,f\) 验证。

**缩放后的直接项。** 取 \(\mu=1/m_i\)，设 \(t=\mu^2 y,\ \gamma=\mu g_i\)，则
\[
 L=\Phi-\frac{yZ(\gamma+2\mu Y)^2}{4[1+y\mu Z(\gamma+4\mu W)]},
 \qquad
 c=1-\frac{y\mu Z(\gamma+2\mu Y)}{1+y\mu Z(\gamma+4\mu W)} .
\]
于是 \([y^k]\) 等于原来的 \([t^k]\) 除以 \(m_i^{2k}\)。程序将 \(\mu,\gamma(0)\) 分别放在 \([0,1],[0,5]\)，将 \(Z,u,v\) 放在上面给出的整盒，\(f\) 放在 \([0.09230,0.09242]\)，直接用实球幂级数验算。对 \(X,R,Q,c,v/c,L\) 六项同时得到
\[
             |[t^k]_*|\ < L_k\,m_i^{2k},\qquad
             L_1=10^6,\qquad L_2=10^{55}.                            \tag{9}
\]
一阶检验只用常数输入。二阶检验还需要下面的一阶界，先在 \(k=1\) 完成估计后才使用 \(k=2\)。

**消元的累积误差。** 由 (5)、(9)，有 \(|j_i|\le6L_k(i+3)^{2k}\)。将 (7) 向更早步骤展开，
\[
 |w_i|\le\frac{6L_k}{0.13}\,m_i^{2k}
                       \sum_{r\ge0}0.88^r(r+3)^{2k}.
\]
两阶的和分别小于 \(3000,\ 3000000\)。程序按
\((1-\theta)M_j=3^j+\theta\sum_{\ell<j}\binom{j}{\ell}M_\ell\)
用有理数核算，其中 \(M_j=\sum_{r\ge0}\theta^r(r+3)^j,\ \theta=0.88\)。故有
\[
 \begin{array}{ll}
 k=1:& |w_i|<10^{12}m_i^2,\\
 k=2:& |w_i|<10^{64}m_i^4 .
 \end{array}                                                       \tag{10}
\]

**二阶检验的输入为何有效。** 此段只使用 (9)、(10) 的一阶部分。点号表示沿平局曲线的一阶导。已有[一阶定理](capacity-critical-uniform.md)给出 \(|s_J|<2\)。又 \(c_i'=-Z_i(g_i+2Y_i)\)，由 \(|Y_i|<3\) 得 \(|c_i'|<12m_i\)。在 (8) 上方两式中，\(|\theta|<10^7,\ |F_f|<50\)，由 \(F_U>0.09\) 及 \(|w_1|<4\cdot10^{12}\) 得 \(|\dot v_0|,|\dot v_1|<10^{14}\)。按 (7) 中的仿射关系向更早步骤回代，利用 \(e_i\le0.56\)、\(|p_i|\le9v_i\)，再按 (6) 求其余变量，得到
\[
 |\dot v_i|<10^{15}m_i^2,\quad
 |\dot u_i|<10^{16}m_i^2,\quad
 |\dot Z_i|<10^{17}m_i^2 .
\]
由 (2)，
\(\dot g_0=-\dot v_0/v_0^2,\ 
\dot g_{i+1}=\dot g_i+4\dot L_i-c_{i+1}'g_{i+1}\)。
在 (1) 的纯解处，\(\Phi_Z=-1,\ |\Phi_u|,|\Phi_v|<1,\ |\Phi_f|<3\)。故 \(|\dot L_i|<2\cdot10^{17}m_i^2\)，累加得
\(|\dot g_i|<10^{20}m_i^3\)。相应地，二阶检验向 \(Z,u,v,f,\gamma\) 输入的 \(y\) 一次系数绝对值依次用
\(10^{17},10^{16},10^{15},10,10^{20}\)
包围。这正是 (9) 的第二组实球检验，以上推导没有用到二阶假设。

## 5. 极限存在与数值核验

对每个固定深度 \(i\)，零阶变量及 \(g_i\) 都收敛，因 \(g_i\) 从末步起只需有限次加法即可得到。因而一阶的 \(j_i\) 逐项收敛。在 (7) 展开 \(w_i\)，第 4 节的可求和控制给出 \(w_i\) 的极限。式 (8) 和回代给出一阶的全部逐点极限，含 \(\dot g_i\)。由此二阶的 \(j_i\) 也逐项收敛，再用同一可求和控制，即得二阶 \(w_i\) 及 \(d_\infty\) 存在。这里只需固定深度的逐项收敛和几何控制，不交换无界长度与非零 \(t\) 的解析展开。

[区间核验程序](verify_transition_curvature.py)复用[首项常数程序](verify_transition_constant.py)及[无限链试探点生成函数](verify_critical_infinite.py)，使用 python-flint 0.9.0。运行时须保持断言开启。

~~~text
python -B verify_transition_curvature.py
~~~

程序先通过归一化和质量匹配的实际残量包围 \(f_\infty\) 及其零阶轨道。对一阶在深度 \(m=850\)，对二阶在深度 \(m=480\)，分别以 \(e_m\in[0,0.56],\ |p_m|\le9v_m\) 和 (10) 初始化，向末步计算。这样更早的无限段也在核验范围内。为检验二阶系数的符号和归一化因子，程序还把结果反代入从末步起 60 组原始方程，核对零阶、一次和二次残量均包含零且绝对值小于 \(10^{-40}\)。最后将表中每项球区间乘 \(10^{40}\)，逐一验证严格处于相邻整数之间。
