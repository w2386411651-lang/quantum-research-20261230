# 块数和轮数一起增加时的驻点稳定性

2026 年 12 月 30 日 UTC。RuoyuLiu，对应[联合变化计划](plan-capacity-transition.md)第 1 项。本地理论研究稿，待独立复核。

## 1. 估计范围与结论

令 \(J=N+1,\ t=1/K,\ \rho=1+f\)。用[纯集中临界点](capacity-critical-pure.md)的记号，\(f_J^0\) 为长度 \(J\) 在 \(t=0\) 的临界点，\(f_\infty=\lim_J f_J^0\)。置
\[
 \alpha=\alpha(f_\infty),\qquad \lambda=\alpha^2,\qquad
 0<\alpha<0.5,\qquad f_\infty-f_J^0\sim c_*\lambda^N,\quad c_*>0 .
\]
每个前缀步骤只取 \(E=(1,f)\)。末步将 \(E\) 和 \(F_z=(\rho/2+\sqrt z,\rho/2-\sqrt z)\) 按固定权重 \(1-\tau,\tau\) 加权。我们先解[有限反向链](capacity-analytic-chain.md)的质量方程，暂不施加末步平局。

记 \(p=(Z_1,v_1,\ldots,Z_J,v_J)\)，\(p^0=p^0_J\) 为 \(t=0,f=f_J^0,\tau=z=0\) 的纯集中解。为使各长度的展开中心都严格打平，取
\[
 w=(t,f-f_J^0,\tau,z),\qquad
 \sigma=\max\{J^2|t|,|f-f_J^0|,|\tau|,|z|\}.
\]
对势用最大坐标范数。令 \(G_J\) 为代入固定权重驻点后末步的 \((V_{J,F_z}-V_{J,E})/4\)，与[有限临界位移](capacity-critical-shift.md)的 \(G\) 同尺度。

**定理。** 存在与 \(J\) 无关的 \(r,C>0\)，对所有充分大的 \(J\)，在 \(\sigma<r\) 内有唯一靠近 \(p^0\) 的实解析驻点分支 \(p=p_J(w)\)。取 \(Q=p_J\) 或 \(Q=G_J\)，适当缩小 \(r\) 后，
\[
 \begin{aligned}
 \|Q(w)-Q(0)\|_\infty &\le C\sigma,\\
 \|Q(w)-Q(0)-DQ(0)w\|_\infty &\le C\sigma^2,\\
 \|\partial_\mu Q(w)-\partial_\mu Q(0)\|_\infty
    &\le C d_\mu\sigma,\qquad
 \|\partial_{\mu\nu}Q(w)\|_\infty\le C d_\mu d_\nu ,
 \end{aligned}                                                       \tag{1}
\]
其中 \(d_t=J^2,\ d_f=d_\tau=d_z=1\)。同样的界适用于第 2 节的所有 \(c_{j,x},\Gamma_j\)，以及 \(g_j/J,\mathcal L_t/J\)。这里的唯一性限于一个与 \(J\) 无关的最大范数邻域，不涉及其他驻点。

对任意固定 \(A>0\)，考虑
\[
      0\le t,z,\tau\le A\lambda^N,\qquad |f-f_\infty|\le A\lambda^N .  \tag{2}
\]
此时式 (1) 对 \(p,G_J\) 的一次展开余项为 \(O_A(J^4\lambda^{2N})\)，任意一阶偏导的变化至多 \(O_A(J^4\lambda^N)\)。此外，
\[
 \begin{gathered}
 v_i\asymp\alpha^{N-i}\quad(1\le i\le N),\qquad
 0\le v_{i-1}/v_i<0.56\quad(1\le i\le N),\\
 1.01<Z_j<1.07,\qquad
 0<v_i<0.232\ (i\le N),\quad
 0.51<v_J<0.514,\quad 0.226<v_N<0.228 .                              \tag{3}
 \end{gathered}
\]
其中 \(v_0=0\)。以上对足够大 \(N\) 成立，常数与步骤编号无关。尤其整条链都满足 \(Z_j>v_{j-1}\)。式 (3) 的正号断言使用较小范围 (2)。式 (1) 的较宽解析邻域只用于估计导数。

## 2. 在平局前就能使用的方程

各步令 \(u_j=v_{j-1}\)。省略下标，置 \(a=Z+v-u,\ D(x)=Za-4uvx(1-x)\)，对分配 \(B\) 定义
\[
 \begin{aligned}
 \Phi_B&=\sum_{x\in B}\frac{x[Z+(v-u)x]}{D(x)},&
 Y_B&=\sum_{x\in B}\frac{x[a+2u(1-x)]}{D(x)},\\
 W_B&=\sum_{x\in B}\frac{u(1+v/Z)x(1-x)}{D(x)},&
 c_B&=1-\frac{tZ(g+2Y_B)}{1+tZ(g+4W_B)},\\
 V_B&=g+4\Phi_B-\frac{tZ(g+2Y_B)^2}{1+tZ(g+4W_B)} .
 \end{aligned}
\]
固定其余局部变量时，\(V_g=c_B^2\)，记 \(X_B=-V_Z/4,\ R_B=V_u/4,\ Q_B=-V_v/4\)。按步骤的分配权重取平均，以横线表示。用原链的尺度置
\[
 \begin{gathered}
 g_J=1/v_J,\quad g_{j-1}=\overline{V_j(g_j)},\quad
 \Gamma_1=1,\quad \Gamma_{j+1}=\Gamma_j\overline{c_j^2},\\
 \mathcal L_t(p)=\sum_{j=1}^J Z_j+v_J+g_0/4 .
 \end{gathered}
\]
特别地
\[
 g_{J-1}=(1-\tau)V_{J,E}+\tau V_{J,F_z},\qquad
 \Gamma_{J+1}=\Gamma_J\big[(1-\tau)c_{J,E}^2+\tau c_{J,F_z}^2\big].
\]
离开平局时也必须保留 \(V\) 的加权平均及 \(c\) 的平方平均，不能先把两种 \(V\) 设成相等，或先平均 \(c\) 再平方。

由链式法则，\(\mathcal R=\nabla_p\mathcal L_t\) 的各分量为
\[
 \begin{aligned}
 \mathcal R_{Z_j}&=1-\Gamma_j\overline X_j,\\
 \mathcal R_{v_j}&=-\Gamma_j\overline Q_j+
                        \Gamma_{j+1}\overline R_{j+1} &&(j<J),\\
 \mathcal R_{v_J}&=1-\Gamma_J\overline Q_J-\Gamma_{J+1}/(4v_J^2).
 \end{aligned}                                                       \tag{4}
\]
解 \(\mathcal R=0\) 后，驻点值的权重偏导恰为
\[
             \frac{d}{d\tau}\mathcal L_t(p_J(w))=\Gamma_J G_J(w).   \tag{5}
\]
这个等式不要求平局。只有在所用分配都达到单步最大时，才可进一步使用有限反向链的取等定理。特别是 \(\tau\) 在内部而 \(G_J\ne0\) 时，此处只讨论参数方程。

## 3. 零端雅可比的逆与长度无关

在中心 \(w=0\) 有
\[
 \mathcal L_0(p)=\sum_{j=1}^J(Z_j+\Phi_{E,j})+v_J+1/(4v_J).
\]
由[纯集中定理](capacity-critical-pure.md)第 2 至 4 节，中心解的前 \(N\) 步落在
\[
 1\le Z\le1.05,\quad 0\le v\le0.26,\quad 0\le u\le0.56v,
\]
末步落在 \(1\le Z\le1.05,\ 0.17\le u\le0.26,\ 0.509\le v\le0.514\)。下文也使用[临界混合证明](capacity-critical-mix.md)式 (5) 的更窄末步盒，因为 \(f_J^0\in[0.09230,0.09242]\) 且 \(N\ge12\)。该盒中的纯驻点属于前述唯一性区域。

令 \(H_J^0=\partial_p\mathcal R(p^0,0)\)。对原尺度的实对称矩阵，有与 \(J\) 无关的常数 \(0<c<C\)，使
\[
                         cI\preceq H_J^0\preceq CI .                 \tag{6}
\]
下面说明[驻点 Hessian 稿](capacity-analytic-hessian.md)第 3 节的逐步论证为何在这里给出统一界。令 \(\Pi\) 为块内投影，\(D_E\) 为对应反射，\(d\) 为各块上 \((x,-\sqrt{x(1-x)})\) 的直和。取
\[
 M=ZI-u\Pi+vD_E\Pi D_E,\quad y=M^{-1}d,\quad
 T=\dot Z I-\dot u\Pi+\dot vD_E\Pi D_E .
\]
单步 \(\Phi_E=d^{\mathsf T}M^{-1}d\) 的二阶型为 \(2(Ty)^{\mathsf T}M^{-1}(Ty)\)。在上列紧盒，\(M\) 一致正定且一致有界。只看 \(Ty\) 在两个块的第一坐标，得到
\[
      \dot Z/Z,\qquad y_{f,1}\dot Z+
            \frac{2f(1-f)(Z-2uf)}{Z(Z+v-u)-4uvf(1-f)}\,\dot v .
\]
这两个坐标都不含 \(\dot u\)。\(\dot v\) 的系数有严格正下界，故单步二阶型至少为 \(c(\dot Z^2+\dot v^2)\)，至多为 \(C(\dot Z^2+\dot v^2+\dot u^2)\)。相加时 \(\dot u_j=\dot v_{j-1}\)，末端 \(1/(4v_J)\) 只增加一致有界的非负二阶型。这证明式 (6)。

按相邻两坐标一组，\(H_J^0\) 为块三对角。取 \(T_0=I-H_J^0/C\)，得 \(\|T_0\|_2\le\theta=1-c/C<1\)。\(T_0^k\) 每行至多有 \(2(2k+1)\) 个非零元素，因此
\[
 \|(H_J^0)^{-1}\|_\infty
   \le C^{-1}\sum_{k\ge0}\sqrt{2(2k+1)}\,\theta^k <\infty .            \tag{7}
\]
矩阵范数为最大行绝对和。这一步在解出全部变量时也没有随长度增长的损失。

## 4. 有限方程的公共解析域

把 \(\vartheta=(J^2 t,f-f_J^0,\tau,z)\) 与 \(p\) 复化。在所有 \(J\) 共同的充分小多圆盘
\[
             \|p-p^0\|_\infty<r_1,\qquad
             \|\vartheta\|_\infty<r_1                              \tag{8}
\]
中，单步的 \(Z,D(x)\) 和末步 \(v_J\) 的模有统一正下界。确实零端位于第 3 节的紧盒，且 \(F_z\) 中取任一平方根后，两项之和均是 \(\sqrt z\) 的偶解析函数。因此在复 \(z=0\) 也全纯。各步的 \(\Phi,Y,W\) 及其局部变量的一阶偏导一致有界。这里允许前缀的个别 \(v_j\) 在复邻域越过零，式 (4) 不含 \(1/v_j\)（\(j<J\)）。

**递推不会产生指数增长。** 先以 \(C_0\) 控制 \(|1/v_J|\) 和各步 \(|4\overline\Phi|\)，并控制 \(|1-\tau|+|\tau|\)。取固定 \(B>2(C_0+1)\)。若 \(|g_j|\le BJ\)，则
\[
 |tZ(g_j+4W)|=O_B(r_1/J),\qquad
 |tZ(g_j+2Y)^2|=O_B(r_1).
\]
先把 \(r_1\) 取得足够小，使所有最后分母的模至少 \(1/2\)，且加权修正项的模不超过 1。由于权重之和严格为 1，平均后的 \(g_j\) 主项原样保留，故
\[
    |g_{j-1}-g_j|\le C_0+1,\qquad
    |g_j|\le C_0+(J-j)(C_0+1)\le BJ .
\]
从 \(g_J\) 反向归纳即可。由相同的分母估计，
\[
 |c_{j,x}-1|\le C_1 J|t|,\qquad
 |\Gamma_j|\le\exp(C_2 J^2 |t|),\qquad
 |\Gamma_j-1|\le C_3 J^2 |t| .                                      \tag{9}
\]
固定 \(g_j\) 求 \(V\) 对 \(Z,u,v\) 的局部偏导，修正项的导数至多为常数乘
\(|t|(1+|g_j|)^2\)。因此 \(X,R,Q\) 均一致有界。式 (4) 直接给出 \(\mathcal R\) 各坐标一致有界。末步 \(g_J=1/v_J\) 有界，故势差 \(G\) 在代入驻点之前就一致有界。另有 \(|\mathcal L_t|\le C_4 J\)。

**导数界和解分支。** 在式 (8) 的一半半径内，\(\mathcal R\) 的一、二阶导数以最大范数计均有与 \(J\) 无关的算子范数上界。为看清维数没有进入常数，可取任意两个最大范数不超过 1 的方向，把每个坐标函数限制到以这两方向张成的复二变量圆盘上。两个圆盘的半径均可取 \(r_1/8\)。对该坐标用柯西估计再取最大值即可。

于是由式 (7)，可取与 \(J\) 无关的 \(r_p,r_2>0\)，使
\[
 p\ \longmapsto\ p-(H_J^0)^{-1}\mathcal R(p,\vartheta)
\]
在 \(\|p-p^0\|_\infty\le r_p,\ \|\vartheta\|_\infty\le r_2\) 内关于 \(p\) 的压缩率小于 \(1/2\)，中心移动小于 \(r_p/4\)。具体先用二阶导数界把雅可比的变化控制在 \(C_5(r_p+r_2)\)，再用一阶导数界把中心残差控制在 \(C_5r_2\)。不动点唯一且严格在内部，雅可比逆的范数不超过式 (7) 右端的两倍。由解析隐函数定理得到全纯解。代回后，对缩小一半的参数盘再用柯西估计，得到式 (1) 的全部结论。注意原变量 \(t\) 每求导一次才引入 \(J^2\)。


## 5. 最早一步的正势不会被绝对误差盖住

为区别第 2 节的 \(g_j\)，用 \(h_i(x;f)\) 表示[纯集中稿](capacity-critical-pure.md)式 (3) 的前缀根函数，\(h_1=0\)。在中心 \(f=f_J^0\)，有
\[
 v_{i-1}^0=h_i(v_i^0;f),\qquad i=2,\ldots,N .
\]
该稿第 3 节中 \(h_i'=B/D\)，且 \(D> B/0.56\)。在 \(v,u\) 的闭三角形、\(f\in[0.09230,0.09242]\) 以及进入分母的上一层导数 \([0,0.56]\) 上，这条严格不等式有共同余量。\(B\) 有严格正下界，\(D\) 有统一上界。因此存在 \(m>0,\ a_*<0.56\)，使 \(m\le h_i'\le a_*\) 对所有 \(i\ge2\) 成立。

记极限函数为 \(h_\infty\)。由该稿第 3、6 节，存在 \(0<\theta_1<1\)，使
\[
 \|h_i'-h_\infty'\|_\infty=O(\theta_1^i),\qquad
 h_\infty'(0;f)=\alpha(f),
\]
且 \(h_\infty'\) 关于首变量一致 Lipschitz。这里撇号只对首变量求导。因为 \(h_i(0;f)=0\)，故
\[
 \left|\frac{v_{i-1}^0}{v_i^0}-\alpha(f)\right|
       \le C(\theta_1^i+v_i^0) .
\]
又 \(v_i^0\le0.26(0.56)^{N-i}\)，上式右侧求和有统一上界。把比值和 \(\alpha(f)\) 取对数，两者均在共同的正紧区间，故对任意一段求和仍有一致界。由此
\[
    v_i^0\asymp v_N^0\alpha(f_J^0)^{N-i}\asymp\alpha^{N-i}
                       \qquad (1\le i\le N).                        \tag{10}
\]
最后使用 \(0.17\le v_N^0\le0.26\) 及小根 \(\alpha(f)\) 的光滑性。事实上 \(N|\log\alpha(f_J^0)-\log\alpha|=O(N\lambda^N)=o(1)\)。

在式 (2) 中，式 (1) 与式 (10) 给出
\[
 \max_{1\le i\le N}\left|\frac{v_i}{v_i^0}-1\right|
          \le C_A\,\frac{J^2\lambda^N}{\alpha^{N-1}}
          = O_A(J^2\alpha^N)=o(1) .                                 \tag{11}
\]
因此所有前缀势同时严格正，且相邻比至多 \(a_*+o(1)<0.56\)。由临界混合稿第 4 节，中心前缀有 \(1.02<Z_i^0<1.06\)。中心末步在该稿式 (5) 的盒内，即
\[
 \|(Z_J^0,v_N^0,v_J^0)-(1.03238,0.22718,0.512213)\|_\infty\le0.00032 .
\]
与式 (1) 合用即得式 (3)。因此 \(a=Z+v-u\) 一致离开零，前缀有 \(v_i/Z_i<0.24,\ u_i/Z_i<0.14\)。

在式 (2) 的实参数上，纯前缀的 \(4\Phi_E\ge4/Z_i\)，末步两个分配的 \(4\Phi\) 也有共同正下界。由第 4 节，有限修正项为 \(O_A(J^2\lambda^N)=o(1)\)，故 \(g_i\asymp J-i+1\)，且所有步骤的 \(t v_i g_i=o(1)\)。由 \(Y_B>0,\ W_B\ge0\) 和式 (9) 得
\[
 0<c_{j,B}\le1,\quad 1-c_{j,B}=O_A(Jt),\quad
 0<\Gamma_j\le1,\quad 1-\Gamma_j=O_A(J^2 t) .
\]
这些界不要求末步打平。

**与局部边界变量的关系。** 若改用[长链局部方程](capacity-joint-local.md)的 \(a_i\)，在前缀令
\[
 p_i^{\rm in}=\sqrt{t\,\Gamma_{i+1}}\,g_i/2,\qquad
 C_i=\sqrt{1-(p_i^{\rm in})^2},\qquad
 a_i=\frac{C_i v_i}{\sqrt{1-\rho t}\sqrt{\Gamma_{i+1}}}
             \qquad(1\le i\le N).
\]
这些是由第 \(i\) 个纯集中步骤的反向输入得到的量，\(a_0=0\)。式 (2) 下 \(p_i^{\rm in}=O_A(J\sqrt t)\)，故 \(a_i/v_i=1+O_A(J^2t)\)，同样有 \(0<a_i<0.232,\ a_{i-1}/a_i<0.56\)。这里只在平局或仅有单一末步分配时把 \(p_N^{\rm in}\) 认作末步的真实输出均匀长度。一般固定权重下，末步形式输出均匀质量为 \(t\Gamma_J\overline{V_J^2}/4\)，前缀所需为 \(t\Gamma_J(\overline V_J)^2/4\)，两者之差为 \(t\Gamma_J\tau(1-\tau)(V_{J,F_z}-V_{J,E})^2/4\)。

## 6. 末步势差的可用展开

中心 \(G_J(0)=0\)。在中心定义
\[
 A_J=-\partial_fG_J,\quad T_J=\partial_tG_J,\quad
 C_J=-\partial_zG_J,\quad D_J=-\partial_\tau G_J .
\]
于是式 (1) 给出
\[
 G_J=T_Jt-A_J(f-f_J^0)-C_J z-D_J\tau+O_A(J^4\lambda^{2N}) .            \tag{12}
\]
式 (2) 中所有一阶偏导都等于式 (12) 的对应线性系数加 \(o(1)\)。对充分大 \(J\)，各系数满足
\[
 \begin{aligned}
 0.771747816&<A_J<0.771747817,\qquad
 0.7371062473<T_J<0.7371062474,\\
 0.0049&<C_J<0.0055,\qquad 3<D_J<3.8 .
 \end{aligned}                                                       \tag{13}
\]
前两项来自[临界点导数证明](capacity-critical-uniform.md)第 5 节。该稿用每步归一化的势差 \(\widehat G=\sqrt{\Gamma_J}G\)，但在中心 \(\Gamma_J=1,\ G=0\)，故两者的 \(t,f\) 偏导完全相同。第三项由[临界混合定理](capacity-critical-mix.md)式 (8)、(9) 在平局处求导而得，因 \(\tau=0\) 时纯驻点不含 \(z\)。第四项由同稿式 (6)、(7) 得到。在 \(t=0\) 时该稿消去前缀后的根和这里的全链驻点满足相同方程，前缀递推与局部唯一性保证导数一致。各系数都有极限，分别由该稿第 5 节的函数及一阶导数一致收敛和临界点导数稿第 6 节得出。

若改在 \(t=0,f=f_\infty,\tau=z=0\) 处展开，式 (1) 同样给出一次展开余项 \(O_A(J^4\lambda^{2N})\)。此时常数项为
\[
 -A_J(f_\infty-f_J^0)+O(\lambda^{2N})
       =-A_Jc_*\lambda^N+o(\lambda^N) ,
\]
因为只移动 \(f\)，其二阶导数有共同界。这样把有限长度的偏移与逆块数、均分偏移和混合权重的作用放在同一尺度上，仍需另行检查单步全域最大性及实际网格可行性。
