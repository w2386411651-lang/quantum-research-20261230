# 逆块数的一阶变化将临界比例向上推

2026 年 12 月 30 日 UTC。RuoyuLiu，对应[临界问题计划](plan-capacity-critical.md)第 3 项。仅供本地研究，待独立复核。

## 1. 结果

令 \(J=N+1,\ t=1/K,\ \rho=1+f,\ E=(1,f)\)，以及
\[
 F_z=(\rho/2+\sqrt z,\rho/2-\sqrt z).
\]
在[有限反向链](capacity-analytic-chain.md)中固定每步只用 \(E\)，解归一化、质量匹配与读出方程。考察这条解上末步 \(F_z\) 与 \(E\) 的势差。记其过零的局部分支为 \(f=f_J(t,z)\)，满足
\[
 f_J(0,z)=\eta_{J-1}(z).
\]
其中 \(\eta_N\) 由[临界混合定理](capacity-critical-mix.md)给出。取 \(z=0\) 即连续均分的分界。偏导 \(\partial_t\) 保持 \(z\) 固定。此处允许连续变化的 \(f,z,t\)，真实整数网格还需单独满足整除条件。

**定理。** 对每个固定的 \(J\ge33\)，上述分支在 \(t=0\) 附近实解析，并有
\[
 \begin{aligned}
 0.57&<\partial_t f_J(0,z)<1.43
                &&(0\le z\le 1/16900),\\
 0.9548&<\partial_t f_J(0,0)<0.9554 .
 \end{aligned}                                                        \tag{1}
\]
对全部 \(J\ge60\)，有更窄的共同区间
\[
 \boxed{\quad 0.95511283849<\partial_t f_J(0,0)<0.95511283851 .\quad}   \tag{2}
\]
一阶系数随 \(J\to\infty\) 收敛。式 (1) 的 \(z\) 范围已覆盖 \(f\in[0.09230,0.09242]\) 内全部整数网格，因为此处至少有 \(65\) 个地址才可能使 \(nf\) 为整数。对每个固定 \(J,z\)，有
\[
 f_J(1/K,z)=\eta_{J-1}(z)+\frac{\partial_t f_J(0,z)}K+O_{J,z}(K^{-2}).
\]
本章不主张最后的余项对无界 \(J\) 一致，也未以这条局部展开取代有限模型的全域分配比较。

## 2. 在每个边界重新归一化

沿用[反向链公式](capacity-analytic-chain.md)式 (1)、(3)、(5)、(6)。反向顺序由第 \(J\) 步到第 1 步。单步变量是 \(Z,u,v,g\)，其中 \(u_j=v_{j-1},v_0=0,g_J=1/v_J\)，且 \(g_{j-1}=V_j\)。对一个分配写
\[
 \begin{gathered}
 a=Z+v-u,\qquad D(x)=Za-4uvx(1-x),\\
 \Phi=\sum_x\frac{x[Z+(v-u)x]}{D(x)},\quad
 Y=\sum_x\frac{x[a+2u(1-x)]}{D(x)},\quad
 W=\sum_x\frac{u(1+v/Z)x(1-x)}{D(x)},\\
 V=g+4\Phi-\frac{t Z(g+2Y)^2}{1+tZ(g+4W)},\qquad
 c=1-\frac{t Z(g+2Y)}{1+tZ(g+4W)},\\
             X=-V_Z/4,\qquad R=V_u/4,\qquad Q=-V_v/4 .
 \end{gathered}                                                        \tag{3}
\]
最后一行把 \(g\) 当成独立参数。定义 \(\Gamma_1=1,\ \Gamma_{j+1}=\Gamma_j c_j^2\)。对每个固定 \(J\)，在 \(t=0\) 附近 \(c_j>0\)。每步作如下变换
\[
  (\widehat Z_j,\widehat u_j,\widehat v_j)
           =(Z_j,u_j,v_j)/\sqrt{\Gamma_j},\qquad
  \widehat g_j=\sqrt{\Gamma_j}\,g_j .
\]
由式 (3)，\(c\) 不变，\(\widehat V_j=\sqrt{\Gamma_j} V_j\)，而 \(\widehat X_j,\widehat R_j,\widehat Q_j\) 都等于原量乘 \(\Gamma_j\)。所以有限链方程恰变成
\[
 \begin{gathered}
 \widehat X_j=1,\qquad
 \widehat Q_i=\widehat R_{i+1}\ (1\le i<J),\qquad
 \widehat Q_J+c_J^2/(4\widehat v_J^2)=1,\\
 \widehat u_1=0,\quad
 \widehat u_{i+1}=\widehat v_i/c_i,\qquad
 \widehat g_J=1/\widehat v_J,\quad
 \widehat g_i=\widehat V_{i+1}/c_i\quad(1\le i<J).
 \end{gathered}                                                        \tag{4}
\]
这一步去掉了从链首累积至末步的因子。所有 \(c_i,\widehat V_i\) 均在纯 \(E\) 分配上算。比较候选时
\((\widehat V_{J,F_z}-\widehat V_{J,E})/4\) 与原势差同号，零点完全一致。

下文省略帽子，所有势均按式 (4) 归一化。从此 \(u_{i+1}=v_i\) 仅在 \(t=0\) 自动成立。零点处
\[
 g_i=1/v_J+4\sum_{j=i+1}^J\Phi_{j,E}.
\]
令
\[
 L_i=Z_i(g_i+2Y_{i,E}),\qquad S_i=v_i L_i,\qquad S_0=0,\qquad
 E_i^{(1)}=-Z_i(g_i+2Y_{i,E})^2/4 .
\]
在 \(t=0\) 有 \(\dot u_{i+1}=\dot v_i+S_i\)，点号表示沿解对 \(t\) 求导。由 \(V/4=g/4+\Phi+t E^{(1)}+O(t^2)\)，在 \(X,R,Q\) 及归一化势差的一阶变动中，均不需要 \(\dot g_i\)。正是这一点允许我们给出不依赖总长度的估计。

## 3. 逐步传递一阶变化

对前缀 \(1\le i\le N\) 用 \(X=1\) 消去 \(Z_i\)。在 \(t=0\)，记由此得到的两个质量为 \(\mathcal R(v,u),\mathcal Q(v,u)\)。用下标 \(i\) 表示在 \((v_i,u_i)\) 计算。记
\[
 B_i=-\mathcal R_{v,i}=\mathcal Q_{u,i},\quad
 P_i=\mathcal R_{u,i},\quad M_i=-\mathcal Q_{v,i}.
\]
在 \(v,u,g,f\) 固定时，\(X=1\) 要求 \(Z_t=E^{(1)}_Z/X_Z\)，因为 \(X_t=-E^{(1)}_Z\)。于是消元后的两项直接变化为
\[
 \mathcal R_i^{(1)}=E^{(1)}_u+R_Z E^{(1)}_Z/X_Z,\qquad
 \mathcal Q_i^{(1)}=-E^{(1)}_v+Q_Z E^{(1)}_Z/X_Z .                    \tag{5}
\]
右边全在第 \(i\) 步零点计算。类似地
\(\mathcal R_f=R_f-R_Z X_f/X_Z\)，\(\mathcal Q_f=Q_f-Q_Z X_f/X_Z\)，对其他未消去变量同理。

从 \(e_1=d_1=w_1=0\) 起，将消元后的变化写成
\[
       dv_{i-1}=e_i\,dv_i+d_i\,df+w_i\,dt .
\]
把式 (5) 及 \(du_{i+1}=dv_i+S_i\,dt\) 代入 \(\mathcal Q_i=\mathcal R_{i+1}\) 的微分，得 \(1\le i<N\) 时
\[
 \begin{aligned}
 D_i&=P_{i+1}+M_i-B_i e_i,\\
 e_{i+1}&=B_{i+1}/D_i,\\
 d_{i+1}&=(B_i d_i+\mathcal Q_{f,i}-\mathcal R_{f,i+1})/D_i,\\
 w_{i+1}&=\big[B_i(w_i+S_{i-1})+\mathcal Q_i^{(1)}
                         -P_{i+1}S_i-\mathcal R_{i+1}^{(1)}\big]/D_i .
 \end{aligned}                                                        \tag{6}
\]
由[临界混合定理](capacity-critical-mix.md)式 (11)、(12)，
\(D_i>0.13,\ 0\le e_i\le0.56,\ |d_i|\le400,\ 0<B_i<0.12\)。

末步的独立变量取 \(y=(Z,u,v)=(Z_J,u_J,v_J)\)。前缀给出的质量记为 \(\mathcal P=\mathcal Q_N\)，其零点处三偏导为
\[
 \begin{aligned}
 \mathcal P_u&=-M_N+B_N e_N,\qquad
 \mathcal P_f=\mathcal Q_{f,N}+B_N d_N,\\
 \mathcal P_t&=B_N(w_N+S_{N-1})+\mathcal Q_N^{(1)}-\mathcal P_u S_N .
 \end{aligned}                                                        \tag{7}
\]
最后一项来自保持 \(u_J\) 固定时 \(\dot v_N=-S_N\)。这些式子只用于零点微分。在非零 \(t\) 下，前缀还可经 \(g_i\) 依赖末步变量。

写末步三条方程
\[
 A=(1-X_E,\ R_E-\mathcal P,\ 1-Q_E-c_E^2/(4v^2))^{\mathsf T}=0 .
\]
在零点令 \(H=A_y,\ k=A_f\)，均用式 (7) 的前两项。由式 (3)、(7)，显式 \(t\) 列为
\[
 a_t=\big(E^{(1)}_Z,\ E^{(1)}_u-\mathcal P_t,\
                      E^{(1)}_v+L_J/(2v^2)\big)^{\mathsf T}.           \tag{8}
\]
其中 \(E^{(1)}\) 用末步 \(E\) 计算，求偏导时先固定 \(g\)，再令 \(g=1/v\)。第三分量已包含 \(c_J^2\) 的变化。

**非奇异性。** 取齐次微分 \(df=dt=0\)。此时 \(du_{i+1}=dv_i\)，\(g_i\) 的变动不进入质量方程。前缀的 \(X_Z<0\) 和 \(D_i>0\) 允许逐步消元，末步只剩 \(H\,dy=0\)。这正是[临界混合证明](capacity-critical-mix.md)式 (6) 的正定矩阵，故全部 \(Z,u,v\) 的微分为零。再由式 (4) 从后向前得全部 \(dg_i=0\)。相同的消元在给定 \(dy\) 时也说明前缀和 \(g_i\) 局部可解析消去。各方程数量等于对应未知量数，故每个固定长度有解析纯 \(E\) 分支。

沿此分支记 \(G=(V_{J,F_z}-V_{J,E})/4,\ \Delta=\Phi(F_z)-\Phi(E),\ b=\nabla_y\Delta\)。由式 (8) 得
\[
 \begin{aligned}
 G_f&=\Delta_f-b^{\mathsf T}H^{-1}k,\\
 G_t&=E^{(1)}_{J,F_z}-E^{(1)}_{J,E}-b^{\mathsf T}H^{-1}a_t,\\
 \partial_t f_J(0,z)&=-G_t/G_f .
 \end{aligned}                                                        \tag{9}
\]
\(G_f\) 在当前区间严格负，见临界混合定理式 (6)。因此最后一行由解析隐函数定理成立。两项对称和在 \(z=0\) 仍可解析延拓。

## 4. 截去任意多的早期步骤

用
\[
 \mathcal I=[0.0923644,0.0923651],\qquad
 \mathcal I_0=[0.09236508544134287880,0.09236508544134287882].
\]
由[集中分配定理第 7 节](capacity-critical-pure.md)对 \(J=33,\infty\) 的严格包围及单调性，全部 \(J\ge33\) 的 \(\eta_{J-1}(0)\) 落在 \(\mathcal I_0\)。再由临界混合定理式 (2) 的 \(-0.011<\eta_N'(z)<0\)，对 \(0\le z\le1/16900\) 有 \(\eta_{J-1}(z)\in\mathcal I\)。

令 \(m_0=32\) 或 \(59\)，假设 \(N\ge m_0\)。只保留前缀最靠近末步的 \(m_0\) 步。第一步的原编号为 \(i_0=N-m_0+1\)。置 \(s_i=J-i+1\)，于是 \(s_{i_0}=m_0+1\)。对 \(i\le i_0\) 有
\[
   0\le u_i\le0.56v_i,\qquad 0<v_i\le0.232(0.56)^{31}<10^{-8}.
\]
由于 \(v_J>1/2\) 且各步 \(\Phi_E\le\rho/[Z(1-w/4)]<1.25\)，其中 \(w=4uv/[Z(Z+v-u)]<0.36\)，故 \(0<g_i<5s_i\)。

在 \(v,u\in[0,10^{-8}]\) 上以 \(g_i/s_i\in[0,5]\) 和 \(1/s_i\in[0,1]\) 估计
\[
 E^{(1)}_i/s_i^2=-Z_i(g_i/s_i+2Y_i/s_i)^2/4 .
\]
程序用式 (5) 及自动微分核验
\[
 0<B_i<0.11,\quad 0.13<P_i,M_i<0.14,\quad
 |\mathcal R_i^{(1)}|,|\mathcal Q_i^{(1)}|<3s_i^2,\quad 0\le S_i<10^{-7}s_i .
\]
从而对 \(i<i_0\) 有 \(D_i>0.19,\ B_i/D_i<0.6\)。若 \(|w_i|\le1000s_i^2\)，则式 (6) 给出
\[
 |w_{i+1}|\le640s_i^2<1000s_{i+1}^2 .
\]
这里 \(s_i/s_{i+1}\le34/33\)。故从任意更长前缀进入所保留的段时，只需
\[
 \begin{gathered}
 e_{i_0}\in[0,0.56],\qquad d_{i_0}\in[-400,400],\\
 |w_{i_0}|\le1000(m_0+1)^2,\qquad 0\le S_{i_0-1}\le10^{-5}.
 \end{gathered}                                                        \tag{10}
\]
当 \(i_0=1\) 时这些初值允许实际的零值。

## 5. 保留段的区间包围

[核验程序](verify_critical_uniform.py)使用 Python 标准库和同目录的核验模块。十进制迭代只提供试探点，所有断言依靠有理数及向外舍入的整数区间。

~~~text
python -B verify_critical_uniform.py
~~~

**先包围零点。** 取一个闭的 \(f\) 子区间，令保留段编号为 \(1,\ldots,m_0\)，末步为 \(m_0+1\)。记试探势为 \(x_0=0,x_1,\ldots,x_{m_0+1}\)，验证前缀在递推三角形内。用 \(X=1\) 求各步的 \(Z\)，以 \(X_Z,X_v<0,\ X_u,X_f>0\) 比较端点，二分至 \(10^{-30}\)。这些符号来自[集中分配定理](capacity-critical-pure.md)第 2 节。以 \(R_i^*,Q_i^*\) 表示试探相邻势在归一化后的两项质量。记
\[
 h_1=0.56x_1,\qquad
 h_{i+1}=(|R_{i+1}^*-Q_i^*|+0.12h_i)/0.13,\qquad 1\le i<m_0 .
\]
由式 (6) 使用的单调性和斜率界，\(h_i\) 控制试探 \(x_{i-1}\) 与给定 \(x_i\) 后实际长度递推所得前一势的差。第一项允许未知的更早前缀。于是试探末步在式 (8) 上方的三条方程中，最大残差不超过
\[
 \epsilon=\max\left\{|R_{m_0+1}^*-Q_{m_0}^*|+0.12h_{m_0},\
             \left|Q_{m_0+1}^*-1+\frac{1}{4x_{m_0+1}^2}\right|\right\}.
\]
在临界混合定理式 (5) 的全盒中，程序以式 (13) 的 \(\mathcal P_u\) 区间核验平均矩阵 \(H\) 的逆范数小于 10，范数为最大行绝对和。故真实末步在试探末步的 \(10\epsilon\) 邻域内，程序同时核验整个邻域包含在全盒内。设 \(\delta_{m_0}=10\epsilon\)，由
\[
       \delta_{i-1}=h_i+0.56\delta_i,\qquad i=m_0,\ldots,2
\]
倒推得各势与 \(x_i\) 之差的上界。段前一势取零至段首势上界的 \(0.56\) 倍。

**再算导数。** 从末步 \(g_J=1/v_J\) 开始向前计算 \(g_i\) 的区间。用式 (10) 起步，按相反次序逐步代入式 (6)，最后求式 (7)、(8)、(9)。矩阵逆用对称三阶矩阵的余子式公式。区间表各行同时覆盖所列全部固定长度，列中为严格范围。

| 长度 | 参数 | \(G_f\) | \(G_t\) |
|---|---|---|---|
| \(J\ge33\) | \(\mathcal I,\ 0\le\sqrt z\le1/130\) | \((-0.84,-0.71)\) | \((0.48,1.01)\) |
| \(J\ge33\) | \(\mathcal I_0,\ z=0\) | \((-0.771749,-0.771747)\) | \((0.7368,0.7374)\) |
| \(J\ge60\) | \(\mathcal I_0,\ z=0\) | \((-0.771747817,-0.771747816)\) | \((0.7371062473,0.7371062474)\) |

第一行把 \(\mathcal I\) 等分为七段，另两行保留 \(\mathcal I_0\) 全段。程序在每一段内**先除再包围**，以完整区间算式 (9) 最后一行，得到式 (1)、(2)。表中的数值已向外放宽，不用于重新计算最窄的商界。

## 6. 一阶系数的极限

对固定离末步距离，零点的势及其对 \(f\) 的一阶导数一致收敛，见临界混合定理第 5 节。故同一距离处的 \(g_i\)、式 (5) 和式 (6) 中除 \(w\) 外的系数均一致收敛。把 \(w\) 的递推写为
\[
            w_{i+1}=r_iw_i+b_i,\qquad r_i=B_i/D_i\le12/13 .
\]
由式 (3)、(5) 在公共紧盒中的分母下界和 \(g_i<5s_i\)，有 \(|b_i|\le C s_i^2\)，其中常数与长度无关。展开 \(w_N\) 后，来自离末步距离 \(l\) 的项由固定常数乘 \((l+1)^2(12/13)^{l-2}\) 控制。该级数可求和，故 \(w_N\) 一致收敛。再由式 (7) 至 (9) 及 \(\eta_N\) 一致收敛得所述一阶系数的极限。这里没有交换固定正 \(t\) 与无穷长度两个极限。
