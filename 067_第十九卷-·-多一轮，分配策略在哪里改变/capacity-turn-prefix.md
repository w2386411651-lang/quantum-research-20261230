# 有限块数下，集中前缀可以逐步开平方求出

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[轮数转折计划](plan-capacity-turn.md)第 3 项。仅供本地研究，尚待独立复核。

## 1. 结论与适用范围

考虑唯一标记的并行报块问题。\(K\ge3\) 个等长块，轮数上限 \(J\ge2\)，每轮可查询的块数比例为 \(\rho=1+f,\ 0<f\le1/4\)。集中分配 \(E=(1,f)\) 表示查满一块，在另一块查比例 \(f\)，其余为空。允许[三层模型](wide-limit.md)中的连续分配或 \(nf\) 为整数的网格。重点例子为 \(f=1/12,\ n=12q\)。

**定理。** 在[有限反向链](capacity-analytic-chain.md)的取等条件下，假定按正向编号的前 \(J-1\) 步都用 \(E\)，且满足下文的符号条件 (1)。则这些步骤由两个初值 \(p_0,r_0\) 唯一确定，每步只传递三个实数，每次只需求一个二次方程的较大根。末步可直接接任意有限组分配。若末步指定一或两种两块分配，驻点方程组可分别缩减至 **三个或四个实未知量**，与轮数无关。再作代数消去，给定两初值后，剩余的末步参数只须解至多二次的方程和线性方程。成功率恰为 \(p_0^2\)。

这是有限 \(K\) 的精确递推。每个候选解仍须检验每一步的全域分配比较。没有假设集中前缀在所有轮数上都最优，也没有证明上述两个初值在可行域中只有一组。第 6 节用三或四个变量直接核验八个实例，包括十二轮。

### 取等条件

沿用反向链的记号，令 \(P=ee^{\mathsf T}\) 为全体均匀投影，\(B\) 为块内零和投影，\(L=I-P-B\) 为块间投影，\(D=D_x\) 为分配 \(x\) 的反射。第 \(j\) 步反向输入 \(W\)，反向输出 \(Y=DW\)。编号按正向递增，故本步的反向输入和下一步的反向输出匹配。记
\[
 H_i=s_iP+v_iB,\qquad s_i=K/g_i,\qquad v_0=0,\quad s_J=K v_J .
\]
所有 \(s_i\) 及 \(v_1,\ldots,v_J\) 均正。可将所有 \(s_i,v_i,Z_i\) 乘以相同的正数，取 \(s_0=1\)。在第 \(j\) 步简写
\[
 s=s_{j-1},\quad u=v_{j-1},\quad s'=s_j,\quad v=v_j,\quad Z=Z_j>u .
\]
要检验的单步上界和取等式为
\[
 S_x=ZI+H_j-DH_{j-1}D\succeq0,\qquad S_x W=0.
\]
上界对所有合法分配成立，等号只要求在使用的扇区上成立。由秩一判据，等价于该步 \(V_x(K/s')\le K/s\)，有权扇区取等。若该步只用 \(E\)，核为一维，故可以合并相同分配的拷贝并取实单位向量。用 \(c\) 表示该步 \(V_E\) 的极小参数。

**前缀的符号条件。** 对每个 \(j<J\) 要求
\[
 \frac{v}{Z+v}<c\le1,\qquad
 w=\frac{4uv}{Z(Z+v-u)}\le1,\qquad
 R_c=v-uc^2-\frac{uv}{Z}(1-c)^2>0 .                            \tag{1}
\]
这里 \(R_c\) 是[单步二次式](capacity-analytic-quadratic.md)的 \(r(c)\)。例如[短链判据](capacity-analytic-short.md)第 2 节的严格符号已蕴含这些条件。式 (1) 单独用来确定二次根方向，不替代全域判据。

## 2. 三个状态量与每步的显式递推

令 \(t=1/K,\ \ell=1-2f,\ b=\sqrt{(1-\ell^2)t},\ A=1-2(1+f)t\)。在部分查询的块中，取单位块内方向 \(e_b\)，使该块常数方向和 \(e_b\) 上的反射为
\[
 \begin{pmatrix}\ell&\sqrt{1-\ell^2}\\ \sqrt{1-\ell^2}&-\ell\end{pmatrix}.
\]
核向量只用满块常数、部分块常数、空块常数的汇总方向及 \(e_b\)。事实上这些方向张成的不变子空间含 \(e\)，而取等向量在反向输出坐标中正比于
\((ZI-uB+DH_jD)^{-1}e\)。记 \(\mathcal E=(e,e_b)\) 为列等距矩阵，定义
\[
 T=\mathcal E^{\mathsf T}D\mathcal E
   =\begin{pmatrix}A&b\\ b&-\ell\end{pmatrix},\quad
 C=LD\mathcal E,\quad U=C^{\mathsf T}C=I_2-T^2 .
\]
有 \(A>0\)，且
\[
 D_0=A\ell+b^2=\ell+(1-3\ell)t\in[1/3,1),\qquad
 T^{-1}=D_0^{-1}\begin{pmatrix}\ell&b\\b&-A\end{pmatrix}.
\]
还有 \(U\succ0\)。若 \(C(x_1,x_2)^{\mathsf T}=0\)，反射后的块常数坐标全相同。满块与空块的符号相反，故 \(x_1=0\)，再由部分块得 \(x_2=0\)。

**从第 \(j-1\) 个边界推进到第 \(j\) 个边界。** 已知状态
\[
       p=\|PY\|,\qquad r=\|BY\|,\qquad \omega=u/s .
\]
初值为 \((p_0,r_0,0)\)，其中 \(p_0,r_0>0,\ p_0^2+r_0^2\le1\)。令
\[
 x=(p,-r)^{\mathsf T},\quad \beta=(p,-\omega r)^{\mathsf T},\qquad
 d_0=T^{-1}x,\quad d_1=T^{-1}U\beta .
\]
计算
\[
 \begin{aligned}
 m&=\|d_1\|^2+\beta^{\mathsf T}U\beta,\qquad n_1=d_0^{\mathsf T}d_1,\\
 z&=\frac{n_1+\sqrt{n_1^2-m(\|d_0\|^2-1)}}{m},\qquad
 (p',r')^{\mathsf T}=d_0-zd_1,\\
 \zeta&=1/z,\qquad
 \sigma=\frac{(T\beta)_1}{p'}-\zeta,\qquad
 \eta=\frac{(T\beta)_2}{r'}-\zeta .                              \tag{2}
 \end{aligned}
\]
解的含义为 \(Z=s\zeta,\ s'=s\sigma,\ v=s\eta\)。下一步只须保留
\[
                            (p',r',\eta/\sigma).
\]
使用时检查根号内严格正，\(z,p',r',\sigma,\eta>0,\ \zeta>\omega\)，以及 (1) 和单步全域判据。因为单步上界齐次，检验可以直接使用
\[
   (Z,u,v,g,g_{\rm out})=(\zeta,\omega,\eta,K/\sigma,K)
\]
这一归一化元组。

**推导。** 选择全局符号使 \(\langle e,Y\rangle=p>0\)。由核方程及极小点公式，
\[
 (ZI-uB+DH_jD)Y=s p e,\qquad s'\langle e,W\rangle=c s p .
\]
例如第二式可由反向链式 (4) 的两个均匀振幅相除得到。设 \(\widetilde r=\langle e_b,Y\rangle,\ r'=\langle e_b,W\rangle\)。将核方程分别在反向输入、输出坐标中投到 \(e_b\)，有
\[
 (Z+v)r'=bsp-\ell u\widetilde r,\qquad
 (Z-u)\widetilde r=-bcsp+\ell vr' .
\]
消去 \(r'\) 得
\[
 \left(Z-u+\frac{\ell^2uv}{Z+v}\right)\widetilde r
           =-bsp\left(c-\frac{\ell v}{Z+v}\right)<0 .
\]
所以 \(\widetilde r=-r<0,\ r'>0,\ p'=\langle e,W\rangle>0\)。这解释了输入和输出的块内坐标为何异号。步间只匹配长度。

把 \(W\) 在 \(\mathcal E\) 上的两坐标记为 \(d\)。由 \((ZI+H_j)W=DH_{j-1}Y\) 分别看块间空间和另外两层，得到
\[
 LW=zC\beta,\qquad T\beta=(\zeta I_2+\operatorname{diag}(\sigma,\eta))d .
\]
又 \(\mathcal E^{\mathsf T}Y=\mathcal E^{\mathsf T}DW=Td+zU\beta=x\)，故 \(d=d_0-zd_1\)。单位长度等价于
\[
 \Psi(z)=\|d_0-zd_1\|^2+z^2\beta^{\mathsf T}U\beta-1=0.             \tag{3}
\]
反过来，按 (2) 构造 \(W=\mathcal E d+z C\beta,\ Y=DW\)，上述各式逐一成立，给出真实单位取等向量。式 (3) 的首项 \(m>0\)。只剩证明选根不丢失所述解。

## 3. 较小根为何不必考虑

先控制 \(\chi=\omega r/p\)。由刚才的块内等式，
\[
 0\le\chi\le b\,\frac{uc}{Z-u}.
\]
若 \(u\le Z/2\)，右侧至多为 \(b\)。若 \(u>Z/2\)，令
\[
 \theta=\frac{uc}{Z-u},\qquad \gamma=\frac uZ,\qquad
 \delta=\frac{uv}{Z(Z-u)} .
\]
由 \(w\le1\) 得 \(\delta\le\gamma/(4\gamma-1)<1/2\)。将 \(R_c>0\) 乘以 \(u/(Z-u)^2\) 并整理，
\[
       \theta^2<\delta(1+2\theta-\theta c)\le\delta(1+2\theta).
\]
故 \(\theta<(1+\sqrt3)/2<2\)。两种情形都给出 \(0\le\chi<2b\)。

在任一可行根上，对 (3) 求导。利用 \(U=I_2-T^2\) 与 \(T\) 交换，得到
\[
 \frac{\Psi'(z)}2
    =z\,\beta^{\mathsf T}(T^{-1}-T)
                        \operatorname{diag}(\sigma,\eta)d .
\]
右端最后一列是 \((\sigma p',\eta r')^{\mathsf T}>0\)。而
\[
 \frac{D_0}{p}\beta^{\mathsf T}(T^{-1}-T)
 =\big(\ell-A D_0-\chi b(1-D_0),\
                  b(1-D_0)+\chi(A-\ell D_0)\big).
\]
第二项严格正，因为 \(A-\ell D_0=(1-\ell^2)(1-3t)\ge0\)。第一项也严格正，确实
\[
 \begin{aligned}
 \ell-A D_0
   &=t[6\ell-\ell^2-1-(3-\ell)(3\ell-1)t]\ge 8\ell t/3,\\
 \chi b(1-D_0)&<2b^2(1-D_0)\le 4(1-\ell^2)t/3<8\ell t/3 .
 \end{aligned}
\]
这里用到 \(t\le1/3,\ \ell\ge1/2\)。于是 \(\Psi'(z)>0\)，可行根必为较大单根。每步的选择不需回溯，也可在这样的根附近对 (2) 直接微分。

## 4. 末步的两个驻点条件

完成 \(J-1\) 次递推，用 \((p,r,\omega)\) 表示此时的状态。末步取 \(s=s_{J-1}\)，并在本节把全部势除以 \(s\)。设 \(\nu=v_J/s,\ \zeta=Z_J/s\)。对偶取等给出
\[
          a=p^2+\omega r^2=\zeta+\nu .
\]
因为反向读出起点满足 \(K\|PW\|^2+\|BW\|^2=1\)，上式只须对末步取等式作总期望。又有 \(0<\omega<\zeta,\ \nu>0\)，故 \(0<\omega<a<1\)。最后一个严格号由 \(a>\omega\) 和 \(p^2+r^2\le1,\ r>0\) 推出。

对任一分配 \(x\)，记
\[
 \begin{aligned}
 N_x&=aI-\omega B+\nu D_x(KP+B-I)D_x,\\
 y_x&=N_x^{-1}e,\qquad \lambda_x=\langle e,y_x\rangle .
 \end{aligned}
\]
这里 \(N_x\succeq(a-\nu-\omega)I\succ0\)。末步对偶条件为
\(N_x-P\succeq0\)，即 \(\lambda_x\le1\)。取等时 \(\lambda_x=1\)，且 \(y_x\) 张成该核。用 \(V_x\) 计算时，\(\lambda_x=V_x(1/\nu)/K\)，参数为 \(Z=a-\nu,\ u=\omega,\ v=\nu\)。

对 \(\nu,\omega\) 求偏导，保持 \(p,r\) 固定，特别是 \(\partial_\omega a=r^2\)。于是
\[
 \begin{aligned}
 \lambda_{x,\nu}
    &=\|y_x\|^2-\|BD_xy_x\|^2-K\|PD_xy_x\|^2,\\
 \lambda_{x,\omega}
    &=\|By_x\|^2-r^2\|y_x\|^2 .                                     \tag{4}
 \end{aligned}
\]
第二个偏导是单步函数的偏导。它不要求改变前缀参数之后中间状态 \(p,r\) 仍固定。

**末步充要条件。** 在已通过比较的前缀之后，要求 \(\lambda_x\le1\) 对全部合法分配成立。给定列出的分配和非负权重，权重和为一，横线表示按这些权重求平均。具有所述对偶取等链的充要条件是
\[
        \lambda_x=1\quad\text{在每个正权分配上},\qquad
        \overline{\lambda_\nu}=\overline{\lambda_\omega}=0 .         \tag{5}
\]
证明中用到每个取等扇区的 \(\langle e,y_x\rangle=1\)。所以反向输出必可写为
\(\bigoplus_x p\sqrt{w_x}\,y_x\)，其中 \(w_x\) 是该扇区均匀质量占所有均匀质量的比例。同类拷贝可合并。若有匹配的单位向量与读出起点，(4) 的平均立即为零。反之，(5) 先给出
\[
  1=\overline{\langle y_x,N_xy_x\rangle}
    =a\,\overline{\|y_x\|^2}-\omega\,\overline{\|By_x\|^2}
                            -\nu\,\overline{\lambda_\nu}
    =p^2\,\overline{\|y_x\|^2}.
\]
故构造的反向输出是单位向量，均匀、块内质量分别为 \(p^2,r^2\)，恰能接上前缀。将各扇区反射回去，由第一行 (4) 知所得输入满足读出条件。至此已构造完整链。把每一步的半正定上界相加，任意反向链末端的均匀质量至多为 \((\sum_j Z_j+v_J)/s_0\)，构造链逐步取等，末端均匀质量恰为 \(p_0^2\)。由[反向读出定理](capacity-terminal-reverse.md)即得真实最优成功率。

因此，指定一个末步分配时，未知量只需 \(p_0,r_0,\nu\)。指定两个时增加第二分配的权重 \(\tau\)。若要与旧的驻点坐标完全对应，从 \(s_0=1\) 开始把全部势乘以 \(\sqrt K/(2p_0)\)，即有 \(g_0=4(\sum Z_j+v_J)\)。再由逐步取等的均匀振幅和三层匹配，恢复反向链式 (5) 的全部质量方程。

**关于极小方向。** 固定 \(p,r,\omega\)，每个 \(\lambda_x\) 关于 \(\nu\) 严格凸。令 \(N'_x=D_x(KP+B-I)D_x\)，有
\[
       \lambda_{x,\nu\nu}=2\|N_x^{-1/2} N'_x y_x\|^2>0.
\]
若为零，则 \(y_x=(aI-\omega B)^{-1}e=e/a\)，且 \(D_xe\) 完全落在块内层。这与 \(\langle e,D_xe\rangle\ge1-2\rho/K>0\) 矛盾。故 \(\max_x\lambda_x\) 也严格凸，取中间点处的最大分配即可证明。由 (5) 的第一个平均导数，任何可行的 \(\nu\) 必是此最大值函数唯一的内部极小点。这个唯一性只固定了给定状态后的末步标量。

## 5. 两正项末步只须再解一次二次方程

令 \(x=(x_1,x_2)\)，两项之和为 \(\rho\)。压缩至两个块各自的块常数与块内方向，加上其余块的汇总常数方向，共五维。若某项为一，可保留一个与核无关的块内方向。记
\[
 \begin{gathered}
 e_0=(\sqrt t,\sqrt t,\sqrt{1-2t})^{\mathsf T},\qquad
 t_i=1-2x_i\ (i=1,2),\quad t_3=1,\qquad b_i=(e_0)_i t_i,\\
 L_0=K e_0 e_0^{\mathsf T}-I_3,\quad
 R_x=\operatorname{diag}\left(\frac{t_i^2}{a}+
                        \frac{1-t_i^2}{a-\omega}\right)_{i=1}^3
                       +\frac{bb^{\mathsf T}}{a(a-1)},\\
 C_x(\nu)=\det(I_3+\nu L_0R_x)
          =1+c_1(x)\nu+c_2(x)\nu^2+c_3(x)\nu^3 .                   \tag{6}
 \end{gathered}
\]
这里 \(b\) 是三维向量，与第 2 节的标量分开使用。令 \(X\) 的三列为上述三个常数方向各自经 \(D_x\) 反射的结果，则 \(N'_x=X L_0 X^{\mathsf T}\)。有
\[
       X^{\mathsf T}(aI-\omega B-P)^{-1}X=R_x .
\]
基础矩阵在均匀层、块间层、块内层的特征值分别为 \(a-1,a,a-\omega\)。用行列式引理，
\[
    \det(N_x)(1-\lambda_x)
       =\det(N_x-P)=\det(aI-\omega B-P)\, C_x(\nu).
\]
式子在五维空间中计算。因右侧常数因子严格负，\(C_x\) 与 \(\lambda_x-1\) 同号，且取等时的零点重数相同。

**单分配。** (5) 要求 \(C_x=C'_x=0\)。先解至多二次的 \(C'_x=0\)，再检验其余条件。若导数恒为零，则 \(C_x\equiv1\)，无解。

**双分配。** 设 \(x,x'\) 的两项积不同。两三次式相减后可除去 \(\nu>0\)，剩下至多二次。它一定不恒为零。事实上，\(c_1(x)=\operatorname{tr}(L_0R_x)\)，\(L_0\) 前两个对角元均为零，而 \(e_0^{\mathsf T}b=1-2\rho t\) 固定，故
\[
       c_1(x')-c_1(x)=
            \frac{8t(x'_1x'_2-x_1x_2)}{a(a-1)}\ne0 .
\]
对候选 \(\nu\) 再核验两式各自为零、全域上界和 (5)。两个平均导数条件关于权重均为一次，允许其中任何一个恒等，不必除以可能为零的导数差。

这给出另一种使用方式。给定两初值后，逐步按 (2) 推进，已知末步候选分配时只需以上低次运算。若末步内点分配本身未知，仍需决定其位置并证明全域比较。这里没有把未知分配算作已给定参数。即使代数上可消去 \(\nu,\tau\)，实际区间验算也可以保留这两个量，避免重根附近消元。

## 6. 三、四维的独立数值核验

[核验程序](verify_turn_prefix.py)使用 python-flint 0.9.0、[反向单步公式](verify_analytic_short.py)和[左端斜率](verify_analytic_low.py)。保留断言，在同目录执行

~~~text
python -B verify_turn_prefix.py
~~~

程序以先前整链方程给出的近似值作为初猜。此后只对 (2)、(5) 组成的三维或四维系统迭代和证明。工作精度为 600 位二进制。记方程组为 \(F\)，中心为 \(y\)，中心雅可比的逆为 \(M\)，无穷范数半径 \(d=10^{-95}\)。对每个实例均验证
\[
       \|MF(y)\|_\infty<d/4,\qquad
       \sup_{\|z-y\|_\infty\le d}\|I-MF'(z)\|_\infty<1/4 .
\]
第二式使用行绝对值和。由压缩映射得盒中存在唯一根。区间自动微分逐步通过正的平方根，全部选根、分母、权重及全域分配判据均在外包盒上检查。程序里的单步函数返回的是 \(y_x/(2\sqrt t)\) 所对应的 \(X,R,Q\)，所以 (5) 的两个零条件在代码中分别写成 \(X-Q-c^2g^2/4=0,\ R-r^2X=0\)，混合时取加权和。末步三次式另作代数一致性核对。

全域判据用[短链稿](capacity-analytic-short.md)第 2 节的 \(c_-,c^+,\ell(c),r(c)\) 等记号。保留该节的正性条件，取 \(w<1/2,\ w\ell(c^+)/r(c^+)<4\)。补满和合并仍严格成立，因为 \(1-(13/12)^2/8-4/12>0\)。前缀以两项积的差多项式判定 \(E\) 唯一胜出。末步若与近平分支混合，差多项式开口向上，两根为可行积的最小与最大值。若与首个邻格混合，差多项式开口向下，两根之间没有可行格点。单分配例用同一前缀判据。

下表中 \(F=(13/24,13/24)\)，\(D_q=((1+1/q)/12,1-1/(12q))\)。与 \(F\) 混合时，连续问题和所有偶数倍网格共用同一解。纯 \(E\) 时覆盖所有网格。小数误差小于所示末位的一个单位。

| \(J\) | \(K\) | 末步正权分配 | 适用网格 | 未知量数 | 成功率 |
|---:|---:|:---|:---|---:|---:|
| 2 | 17 | \(E,D_{19}\) | \(q=19\) | 4 | 0.905332255124214172 |
| 3 | 68 | \(E,D_1\) | \(q=1\) | 4 | 0.591454059273437421 |
| 3 | 274 | \(E\) | 全部及连续 | 3 | 0.178552198200286780 |
| 4 | 69 | \(E,F\) | 偶数及连续 | 4 | 0.811899142880427474 |
| 5 | 69 | \(E,F\) | 偶数及连续 | 4 | 0.961557664652581731 |
| 6 | 100 | \(E,F\) | 偶数及连续 | 4 | 0.951403407210588923 |
| 8 | 200 | \(E,F\) | 偶数及连续 | 4 | 0.898995641035911338 |
| 12 | 1000 | \(E,F\) | 偶数及连续 | 4 | 0.535383004190611838 |

这八例只检验给出的参数。递推公式本身不限轮数。数值上，推进映射的导数可能随步数放大，减少方程维数不保证所需精度或区间细分次数与轮数无关。
