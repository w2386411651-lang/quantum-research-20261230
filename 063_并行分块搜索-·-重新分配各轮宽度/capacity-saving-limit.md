# 集中与最优分配的角度常数及收敛首项

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[节省轮数研究计划](plan-capacity-saving.md)第 3 项。本地理论稿，待独立复核。

## 1. 两个常数与差的符号

固定
\[
  0.09230\le f\le0.09242,\qquad \rho=1+f,\qquad
  0\le z\le1/16900,\qquad J=N+1,\quad N\ge12 .
\]
每轮的集中分配为 \(E=(1,f)\)，近平分为 \(F_z=(\rho/2+\sqrt z,\rho/2-\sqrt z)\)。实际网格 \(\rho=m/n\) 在 \(m\) 偶数时取 \(z=0\)，奇数时取 \(z=1/(4n^2)\)。连续模型取 \(z=0\)，其他 \(z\) 仅用于辅助方程。只报唯一标记所在的块。

写 \(h=K^{-1/2},\ t=1/K,\ \beta=2\arcsin(h\sqrt\rho)\)。这里计算[形式角度](capacity-saving-angle.md) \(\Theta=J\beta+hB_J(t,f,z)\) 的零端系数，集中受限时记为 \(B_{J,E}(t,f)\)。在 \(t=0\) 处两者分别等于[临界混合定理](capacity-critical-mix.md)中的 \(V_N,V_N^E\)，详见第 2 节。用 \(B(f,z),B_E(f)\) 表示这两个零端系数在 \(J\to\infty\) 时的极限。

**定理一。** 上述参数上一致有
\[
 \begin{aligned}
 0.00154\cdot0.18^{2N-1}
  &< B_{J,E}(0,f)-B_E(f)<0.00172\cdot0.492^{N-1},\\
 0.00154\cdot0.18^{2N-1}
  &< B_J(0,f,z)-B(f,z)<0.00172\cdot0.492^{N-1}.
 \end{aligned}                                                       \tag{1}
\]
两列均严格递减。记 \(I_J=B_J(0,f,z)-B_{J,E}(0,f)\)，\(I=B-B_E\)。则
\[
 \begin{gathered}
 0\le I-I_J <0.00000223\cdot0.492^{N-1},\\
 I>0\quad\Longleftrightarrow\quad
 G_\infty(0;f,z)>0\quad\Longleftrightarrow\quad
 f<\eta_\infty(z).
 \end{gathered}                                                       \tag{2}
\]
这里 \(G_\infty(0;f,z)\) 是在纯集中无限链末步三元组上取的 \(\Phi(F_z)-\Phi(E)\)，可只解纯集中方程后判号。若 \(I>0\)，则每个有限 \(I_J<I\)，且一旦 \(I_J\) 为正便严格递增。否则所有 \(I_J\) 均为零。特别地，在 \(f=f_\infty=\eta_\infty(0)\) 时，允许的全部 \(z\) 都与集中相等。这个结论只对零端常数成立，不能从中推断实际有限块数上的两种成功率必相等。

令 \(\alpha=\alpha(f)\) 是
\[
       (1-2f-f^2)(1+\alpha^2)=2(1+f^2)\alpha
\]
的小根，记 \(\lambda(f)=\alpha^2\)。第 4 节给出正的可计算系数 \(\kappa_E(f),\kappa(f,z)\)，使
\[
 \begin{aligned}
  B_{J,E}(0,f)-B_E(f)&=[\kappa_E(f)+o(1)]\lambda(f)^N,\\
  B_J(0,f,z)-B(f,z)&=[\kappa(f,z)+o(1)]\lambda(f)^N .
 \end{aligned}                                                        \tag{3}
\]
余项对整个参数矩形一致。恰在 \(I>0\) 时 \(\kappa_E>\kappa\)，此时固定参数有 \(I-I_J\sim(\kappa_E-\kappa)\lambda(f)^N\)。若参数逼近分界，两个系数可能同时趋于同一个正数，式 (3) 中的两个余项相减一般只给出绝对误差。

## 2. 从角度系数到前缀积分

对末步试探三元组 \(y=(Z,u,v)\)，记
\[
 \Phi_A(y)=\sum_{x\in A}\frac{x[Z+(v-u)x]}{Z(Z+v-u)-4uvx(1-x)},\quad
 X=-\Phi_Z,\quad R=\Phi_u,\quad Q=-\Phi_v,\quad
 \Delta=\Phi_{F_z}-\Phi_E.
\]
取闭盒 \(\|y-(1.03238,0.22718,0.512213)\|_\infty\le0.00032\)，固定权重 \(0\le\tau\le T=0.00003\)。末步按 \(1-\tau,\tau\) 加权，记 \(\bar\Phi=\Phi_E+\tau\Delta\)。前 \(N\) 步只取 \(E\)。把各步的 \((Z_i,v_{i-1},v_i)\) 按顺序连接，\(v_0=0,\ v_N=u,\ v_J=v,\ Z_J=Z\)。每步 \(X_i=1\)，相邻 \(Q_i=R_{i+1}\)，读出端 \(Q_J=1-1/(4v^2)\)，末步各量均用加权值。由临界混合定理式 (4) 至 (7)，上述方程有唯一的盒内解。

**核对角度。** 固定 \(J\) 时，[反向集中方程](capacity-joint-local.md)第 3 节式 (5) 给出零端前缀方向余弦 \(x_i\)。其中 \(\sqrt\rho\, x_i=\Phi_i\)。确实，该式与[单步矩阵公式](capacity-terminal-pair.md)第 2 节通过正交变换 \(-D_0\) 对应，右端在极限分块坐标中为向量 \(d\)。也可把式 (5) 与单位解取内积，直接得到 \(\sqrt\rho\,x_i=Z_i+v_iQ_i-v_{i-1}R_i=\Phi_i\)，末式用 \(\Phi\) 对三个变量的负一次齐次性。

[全轮方程](capacity-onset-global.md)的末步指定 \(p_N=h V_E/2\)，在零端 \(V_E=1/v+4\Phi_E\)。由 \(p_{i-1}=\cos\beta\,p_i+\sin\beta\sqrt{1-p_i^2}\,x_i\)，固定 \(J\) 时从末步到首步每项的角度一阶系数为 \(2\sqrt\rho\,x_i\)。所以在 \(\tau=0\) 或 \(\Delta=0\) 时，扣去 \(J\beta\) 后的零端系数为
\[
 2\sum_{i=1}^N \Phi_i+2\Phi_E+\frac1{2v}-2J\sqrt\rho
   =v+\frac1{4v}+\sum_{i=1}^J(Z_i+\Phi_i-2\sqrt\rho).               \tag{4}
\]
右侧 \(\Phi_J=\bar\Phi\)。等号由逐项 \(\Phi_i=Z_i+v_iQ_i-v_{i-1}R_i\) 及匹配、读出条件得到。固定权重但未满足平局时，右侧比左侧多 \(2\tau\Delta\)。下述驻点函数采用右侧。这里先识别每个固定 \(J\) 的零端系数，未把固定长度的低阶展开用到 \(J\) 与 \(\sqrt K\) 同阶的情形。

**消去前缀。** 把 \(E\) 的 \(Z\) 由 \(X=1\) 消去，写 \(R(v,u), Q(v,u)\) 为归一化量。令 \(g_1(x)=0\)，递推
\[
 R(x,g_{j+1}(x))=Q(g_{j+1}(x),g_j(g_{j+1}(x))),\qquad
 \mathcal P_N(x)=Q(x,g_N(x)).
\]
由[纯集中临界定理](capacity-critical-pure.md)第 3 节，\(g_N\to g\)，取 \(\mathcal P_\infty(x)=Q(x,g(x))\)。对每个 \(u\in[0,0.232]\)，前缀由 \(v_N=u,\ v_{i-1}=g_i(v_i)\) 唯一给出。式 (4) 右侧前缀和对所有内部变量驻定，故对 \(u\) 的导数为 \(-\mathcal P_N(u)\)。在 \(u=0\) 时各步 \(Z_i=\Phi_i=\sqrt\rho\)，前缀和为零。因此对 \(N\) 有限或无穷均可定义
\[
 \begin{aligned}
 L_N(y,\tau)&= v+\frac1{4v}+Z+\bar\Phi-2\sqrt\rho
                          -\int_0^u\mathcal P_N(x)\,dx,\\
 Y_N(\tau)&=\operatorname*{argmin}_y L_N(y,\tau),\qquad
 W_N(\tau)=L_N(Y_N(\tau),\tau),\qquad G_N(\tau)=\Delta(Y_N(\tau)).
 \end{aligned}                                                       \tag{5}
\]
最小化只取上述共同闭盒。由临界混合定理，海森矩阵正定，驻点在内部，\(W_N'=G_N,\ -3.8<G_N'<-3,\ G_N(T)<0\)。因此最大点 \(\tau_N\) 等于零或是 \(G_N\) 的唯一内部零点，且
\[
 B_{J,E}(0,f)=W_N(0),\qquad B_J(0,f,z)=\max_{0\le\tau\le T}W_N(\tau),
 \qquad I_J=\int_0^T (G_N(\tau))_+\,d\tau .                           \tag{6}
\]
把 \(N\) 改为 \(\infty\)，这三式右侧依次给出所求 \(B_E,B,I\)。相应的极限交换由下一节的显式界保证。对真实网格及连续模型，零端最优性已由临界混合定理的全域比较给出。

## 3. 统一误差和严格性

设 \(s=0.56,\ \theta=0.114/0.13\)。前缀三角形 \(0\le x\le0.232,\ 0\le y\le sx\) 上，综合纯集中临界定理式 (2) 与临界混合定理第 7 节，
\[
 0.06<Q_u=-R_v<0.114,\qquad
 0\le g_j',g'\le s,\qquad
 g_{j+1}(x)-g_j(x)\ge0.18^{2j-1}x .
\]
设 \(e_N(x)=g(x)-g_N(x)\)。在新旧根之间用匹配方程的斜率下界 \(0.13\)，得 \(e_{j+1}(x)\le\theta e_j(g(x))\)。由 \(e_1=g\)，
\[
 0.18^{2N-1}x\le e_N(x)\le s(s\theta)^{N-1}x,\qquad s\theta<0.492.
\]
因此对盒中的 \(u\) 有
\[
 \begin{aligned}
 D_N(u)&=L_N(y,\tau)-L_\infty(y,\tau)
        =\int_0^u(\mathcal P_\infty-\mathcal P_N)(x)\,dx,\\
 \frac{0.06u^2}{2}\cdot0.18^{2N-1}
 &\le D_N(u)\le\frac{0.114s u^2}{2}(s\theta)^{N-1}.
 \end{aligned}                                                       \tag{7}
\]
代入 \(0.22686\le u<0.232\) 后，两端给出 (1)。这些界在取最小值和最大值后都保留。又因 \(\mathcal P_{N+1}(x)>\mathcal P_N(x)\) 对 \(x>0\) 成立，盒中 \(L_{N+1}<L_N\)，紧性给出两个最优值的严格递减。

固定 \(\tau\)，记 \(u_N(\tau)\) 为 \(Y_N(\tau)\) 的第二坐标。在 \(Y_N,Y_\infty\) 间的线段上分别平均 \(\nabla_y^2 L_\infty,\nabla_y\Delta\)，记作 \(\bar H,\bar b\)。因 \(\nabla_y L_\infty(Y_N,\tau)\) 只有第二分量非零，得
\[
 G_\infty-G_N=(\bar H^{-1}\bar b)_2
              (\mathcal P_\infty-\mathcal P_N)(u_N).
\]
临界混合定理第 7 节的区间核验给出 \(4<(\bar H^{-1}\bar b)_2<5\)，其中矩阵和向量允许独立平均。故此差严格正，且小于 \(5\cdot0.114s\cdot0.232\cdot0.492^{N-1}\)。同法得 \(G_{N+1}>G_N\)。在 (6) 取正部积分即得 (2) 的误差和严格性。判号由 \(G_\infty'<-3\) 及临界混合定理式 (1) 得到。

还有共同的粗界
\[
 \boxed{\quad
 \{B_E, B, B_{J,E}(0,f), B_J(0,f,z)\}\subset(0.965,0.976).\quad}     \tag{8}
\]
事实上 \(\mathcal P_N\) 递减，且对有限及无限 \(N\)，
\[
 0.05<\frac{f(1-f)}{(1.05+0.232)^2}
   \le Q(x,0)\le\mathcal P_N(x)\le\frac{f(1-f)}{1+f}<0.08 .
\]
在最终最优权重及纯集中权重处 \(\tau\Delta=0\)，故 (5) 的末步项采用
\(\Phi_E=1/Z+f[Z+(v-u)f]/[Z(Z+v-u)-4uvf(1-f)]\)。代入共同盒，分别扣去 \(0.08u\) 与 \(0.05u\) 就给出 (8)。核验程序中的 common_bounds 直接验证此区间。

**固定权重时的参数光滑性。** 对每个固定整数 \(k\ge0\)，\(G_N(\tau;f,z)\to G_\infty(\tau;f,z)\) 在上述闭参数长方体上按 \(C^k\) 一致收敛。因此 \(G_\infty\) 对 \((\tau,f,z)\) 有任意指定阶的有界连续偏导，边界按内部连续延拓。确实，[前缀定理](capacity-transition-prefix.md)式 (3) 取 \(t=0\) 时给出末步输入质量对 \((y,f)\) 的统一导数界。由[全轮方程](capacity-onset-global.md)第 2 节的隐导论证和 \(\Phi_{F_z}\) 的对称有理式，\(Y_N,G_N\) 直到 \(k+1\) 阶均一致有界。Arzelà–Ascoli 定理给出 \(C^k\) 相对紧性，每一个聚点的函数值都由已证的一致极限唯一决定，故整列收敛。该论证同样给出 \(Y_N\to Y_\infty\) 的任意固定阶收敛。在 \(I>0\) 的开区域，因平局根斜率小于 \(-3\)，\(\tau_\infty\) 光滑。对 (5) 的驻点值求导有
\[
    \partial_z B(f,z)=
       \tau_\infty\,\partial_z\Delta(Y_\infty(\tau_\infty);f,z).
\]
此处右端偏导固定末步三元组，\(z=0\) 取右导数。截断权重在 \(I=0\) 的边界没有这项高阶光滑性保证。

还可以给出导数收敛率。令 \(q_N=0.492^{N-1}\)，对每个固定 \(j\ge0\) 及 \(0<\epsilon<1\)，
\[
 \|G_N-G_\infty\|_{C^j}+\|Y_N-Y_\infty\|_{C^j}
     =O_{j,\epsilon}(q_N^{1-\epsilon}).
\]
函数值的 \(O(q_N)\) 界已由上面的平均矩阵公式给出，其中 \(Y_N\) 直接使用平均矩阵的一致逆界。取整数 \(k>j/\epsilon\)。在任一参数点，向长方体内部逐坐标作步长 \(q_N^{1/k}\) 的 \(k\) 点单边插值。三个坐标上的权重取张量积，能精确微分各坐标次数小于 \(k\) 的多项式。对任意总阶数 \(i\le j\) 的偏导，权重绝对值和为 \(O(q_N^{-i/k})\)。泰勒公式至 \(k-1\) 阶的函数值余项为 \(O(q_N)\)，故该偏导差为 \(O(q_N^{1-i/k})\)。这也允许在网格很密时先比较导数再积分。

## 4. 首项是一个轨道极限的平方

在零势附近记 \(b_\circ(f)=Q_u(0,0)\)，令 \(g^{\circ m}\) 表示 \(g\) 的 \(m\) 次复合，定义
\[
  \mathcal H_f(x)=\lim_{m\to\infty}\frac{g^{\circ m}(x)}{\alpha^m},
  \qquad
  C_f(x)=\frac{b_\circ(f)(1-\alpha^2)}{2\alpha}\,\mathcal H_f(x)^2 .
\]
两个系数为
\[
 \boxed{\quad \kappa_E(f)=C_f(u_\infty(0)),\qquad
              \kappa(f,z)=C_f(u_\infty(\tau_\infty)) .\quad}           \tag{9}
\]

**证明。** 给出把[首项常数](capacity-transition-constant.md)第 2 节的单点极限扩展到整个积分区间的细节。置 \(x_0=x,\ x_{i+1}=g(x_i)\)。由纯集中临界定理第 3、6 节，\(g'(0)=\alpha,\ g'\) 一致 Lipschitz，且 \(g_j\to g\) 在 \(C^1\) 下一致几何收敛。这里一致性来自该稿在更宽 \(f\) 区间上给出的压缩和二阶导数界。因 \(x_i\le s^i x\)，
\[
 \frac{x_m}{\alpha^m}=x\prod_{i=0}^{m-1}\frac{g(x_i)}{\alpha x_i},\qquad
 \partial_x\frac{x_m}{\alpha^m}=\prod_{i=0}^{m-1}\frac{g'(x_i)}\alpha .
\]
原点的第一乘积按连续延拓理解。两组因子都为 \(1+O(s^i)\)，且由匹配方程的正导数界与紧性有共同正下界，故两个乘积均一致收敛到正函数。特别地，\(\mathcal H_f(0)=0,\ \mathcal H_f'>0\)，第二个极限就是 \(\mathcal H_f'\)。

为核对比例和指数，记 \(b(v,u)=Q_u(v,u)=-R_v(v,u)\)，\(b_i=b(x_i,x_{i+1})\)，
\[
  D_j^*(x,y)=\partial_y[R(x,y)-Q(y,g_j(y))] .
\]
用匹配方程相减，取
\[
 h_j(x)=
 \frac{\int_0^1 b(g(x),g_j(g(x))+t e_j(g(x)))\,dt}
      {\int_0^1 D_j^*(x,g_{j+1}(x)+t e_{j+1}(x))\,dt}
\]
得到 \(e_{j+1}(x)=h_j(x)e_j(g(x))\)。故
\[
       e_N(x)=x_N\prod_{i=0}^{N-2}h_{N-1-i}(x_i).
\]
各 \(h_j\) 有共同正下界，一致几何收敛到把 \(g_j,g_{j+1}\) 均换成 \(g\) 的 \(h_\infty\)。由隐导，
\[
 h_\infty(x_i)=\frac{b_{i+1}}{b_i}g'(x_i),\qquad
 h_j(0)=g_{j+1}'(0)=\alpha\frac{1-\alpha^{2j}}{1-\alpha^{2j+2}} .
\]
后一式由原点匹配方程的导数递推得到，见首项常数第 2 节。把乘积各因子除以 \(\alpha\)，先把 \(h_{N-1-i}\) 换成 \(h_\infty\)，其乘积极限为 \(b_\circ \mathcal H_f'(x)/b_0\)。所需补乘的因子为 \(h_j(x_{N-1-j})/h_\infty(x_{N-1-j})\)，其中 \(1\le j<N\)。固定 \(j\) 时一致趋于 \(h_j(0)/\alpha\)，对数的绝对值受关于 \(j\) 的共同可求和几何列控制。故补乘极限为 \(1-\alpha^2\)。于是
\[
 \frac{(\mathcal P_\infty-\mathcal P_N)(x)}{\lambda(f)^N}
 = \frac{[b_0+o(1)] e_N(x)}{\alpha^{2N}}
 \longrightarrow
      \frac{b_\circ(1-\alpha^2)}{\alpha}
            \mathcal H_f(x)\mathcal H_f'(x)
\]
在 \(x\in[0,0.232]\) 及全部 \(f\) 上一致成立。对 (7) 积分得到 \(D_N(u)/\lambda(f)^N\to C_f(u)\)。

固定权重的两次极小化给出
\[
 D_N(u_N(\tau))\le W_N(\tau)-W_\infty(\tau)\le D_N(u_\infty(\tau)).
\]
极大化后的差下界可取左端在 \(\tau=\tau_\infty\) 的值，上界可取右端在 \(\tau=\tau_N\) 的值。由 \(Y_N,\tau_N\) 的一致收敛及极限的连续性，即得 (3)、(9)。再由 \(\partial_\tau u_\infty=-(H^{-1}\nabla\Delta)_2\in(-5,-4)\) 以及 \(C_f\) 在正半轴上严格递增，得到 \(\kappa_E>\kappa\) 的充要条件。

## 5. 临界点与 \(71/65\) 的有理包围

以下两表每项均为严格下界，严格上界为所列数加 \(10^{-40}\)。第一行用 \(f=f_\infty,\ z=0\)，此时与集中相同。另三行均取 \(f=6/65\)。在此比例下，偶数倍网格与连续相等，原网格的 \(z=1/16900\)。

| 配置 | 角度常数 | 式 (9) 的系数 |
|---|---:|---:|
| 临界 | 0.9694533488323404347981037359211069957738 | 0.0034071001106927762103981729288495932995 |
| \(71/65\) 集中 | 0.9694673779909997057944276505064776289507 | 0.0034066771109584816476852294481438401211 |
| \(71/65\) 连续 | 0.9694673782797036789034431139122822199672 | 0.0034050720202304050181770733215501807988 |
| \(71/65\) 原网格 | 0.9694673782756755267951274308824325667084 | 0.0034050832562170416040866996816398873944 |

| \(71/65\) 两项相减 | 角度常数差 | 常数差除以 \(2\sqrt{71/65}\) |
|---|---:|---:|
| 连续减集中 | 0.0000000002887039731090154634058045910165 | 0.0000000001381179961678577819152910035608 |
| 原网格减集中 | 0.0000000002846758210006997803759549377577 | 0.0000000001361909000788482604550427608310 |
| 连续减原网格 | 0.0000000000040281521083156830298496532588 | 0.0000000000019270960890095214602482427297 |

第二表用未截断的区间直接相减和相除。临界时 \(\lambda(f)\) 约为 \(0.24991065\)，在 \(71/65\) 则约为 \(0.25004890\)。第二表最后一列是取整前的轮数常数差。将它解释为按块数计的少用一轮频率时，还须有相应的轮数取整定理。

**连续点附近的网格影响。** 在 \(f=6/65,\ z=0\) 令 \(\gamma=-\partial_z B(6/65,0)\)。下式也是严格下界，两个严格上界分别为右端加 \(10^{-40}\)。
\[
 \begin{aligned}
  \gamma &>0.0000000683161251722878860297132996819494,\\
  \frac{\gamma}{2\sqrt{71/65}}&>0.0000000326829111949422604052651198881758 .
 \end{aligned}                                                        \tag{10}
\]
所以 \(B(6/65,0)-B(6/65,z)=\gamma z+O(z^2)\)。并且对 \(0\le z'<z\to0\)，有 \(B(6/65,z')-B(6/65,z)=(\gamma+O(z))(z-z')\)，此式允许网格间距远小于 \(z^2\)。这两式都由第 3 节混合区的光滑性得到。

## 6. 复算和误差控制

[核验程序](verify_saving_limit.py)用 Python 和 python-flint，另需同目录的 [verify_transition_constant.py](verify_transition_constant.py) 和 [verify_critical_infinite.py](verify_critical_infinite.py)。保持断言开启。

~~~text
python -B verify_saving_limit.py
~~~

程序先由首项常数第 5 节的无限链残量法给出 \(f_\infty\) 的包围。随后用 \(N=380\) 的链试算。通过逐步消元和末步小矩阵的牛顿迭代产生试探值，以下核验不依赖迭代收敛性。

**数值包围角度常数。** 记 \(\mathcal L(p,\tau)\) 为式 (4) 右侧在未消去内部变量时的值，\(p=(Z_i,v_i)_{1\le i\le J}\)。在 \(Z_i>v_{i-1}\ge0,\ v_i>0\) 的区域上它对 \(p\) 联合凸。因为各项
\[
 \Phi=\langle d,M^{-1}d\rangle
      =\sup_w(2\langle d,w\rangle-\langle w,Mw\rangle)
\]
中正定矩阵 \(M=ZI-u\Pi_2+vD\Pi_2D\) 是势的仿射函数，而 \(1/v\) 凸。对任一固定权重，真驻点的所有坐标均在 \((0,2)\) 内，且使 \(\mathcal L\) 取全局最小值。对同一区间内可行的试探点 \((\hat p,\hat\tau)\)，凸函数的切平面和固定点试算分别给出
\[
 \mathcal L(\hat p,\hat\tau)-2\|\nabla_p\mathcal L(\hat p,\hat\tau)\|_1
 \ \le B_J(0,f,z)\le\
 \mathcal L(\hat p,\hat\tau)+T|\Delta(\hat y)|.
\]
左端使用权重 \(\hat\tau\)，右端对全部权重共用同一试探点。纯集中时取 \(\hat\tau=0\) 并删去右端的最后一项。梯度用 \(1-X_i,\ R_{i+1}-Q_i,\ 1-Q_J-1/(4v_J^2)\) 直接核验。加上 (1) 的截断误差即可包围无限角度常数。

**数值包围式 (9)。** 第 \(i\) 步按 \(|1-X_i|\) 加宽试探 \(Z_i\) 后计算归一化的 \(R_i,Q_i\)，因为 \(1<Z_i<1.05\) 间有 \(-X_Z>1\)。对前缀使用无限递推的残量
\[
 e_1^*=0.56\hat v_1,\qquad
 e_i^*=(|R_i-Q_{i-1}|+0.12 e_{i-1}^*)/0.13,\qquad 2\le i\le N.
\]
于是 \(|g(\hat v_i)-\hat v_{i-1}|\le e_i^*\)，证明同纯集中临界定理第 7.3 节。把 \(Q_N\) 再加宽 \(0.12e_N^*\) 后就包括无限前缀的 \(\mathcal P_\infty(\hat v_N)\)。末步直接用未校正的 \(\hat y\) 计算 (5) 的梯度一范数上界 \(a\)。

程序用 \(-\mathcal P_\infty'\in[0.057,0.060]\) 和整个末步盒核验端点海森矩阵及其线段平均的逆矩阵最大行绝对和小于 100，且 \(\|\nabla\Delta\|_1<10\)。因此 \(\|\hat y-Y_\infty(\hat\tau)\|_\infty\le 100a=:d_y\)。混合时
\[
 d_\tau=(|\Delta(\hat y)|+10d_y)/3,\qquad d_u=d_y+1000d_\tau
\]
依次控制权重和整个末步三元组的误差，使用 \(G_\infty'<-3\) 及 \(\|\partial_\tau Y_\infty\|_\infty<1000\)。纯集中置 \(d_\tau=0\)。因 \(g\) 为 \(0.56\) 压缩，从真实起点 \(u_\infty\) 倒推 \(m=175\) 项的轨道值 \(x_m\)，离 \(\hat v_{N-m}\) 至多 \(d_u+\max_i e_i^*/0.44\)。

由首项常数第 3 节的乘积尾界，取 \(S=10^5 x_m/(0.44\alpha)<1/2\)，则 \(\mathcal H_f(u_\infty)\in (x_m/\alpha^m)[1-2S,1+2S]\)。该节导数估计在这里同样有效，因为两处测试比例都满足 \(0.49<\alpha<0.501\)，代入仍有 \(1000[1+\alpha(1+0.56+0.56\alpha)]/0.13<16000\) 和 \(0.114\alpha/0.13<0.5\)。把该区间代入 (9) 即得两个收敛系数。

**核验式 (10)。** 取 \(H=\rho/2\)，令 \(\phi(x)\) 为第 2 节定义 \(\Phi\) 时的单项，则 \(\partial_z\Delta|_{z=0}=\phi''(H)\)。用 \(Y_\infty(\tau_\infty)\) 和 \(\tau_\infty\) 的已证区间直接算 \(-\tau_\infty\phi''(H)\)，再用临界混合定理式 (8) 在平局处的 \(-\phi''(H)=C\) 作独立交叉核对。所有表项均用球算术核对其乘以 \(10^{40}\) 后严格落在两个相邻整数之间。
