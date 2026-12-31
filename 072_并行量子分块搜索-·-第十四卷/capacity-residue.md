# 两轮混合分配的余数判据与显式误差

2026 年 12 月 29 日。RuoyuLiu，依据[最小例外计划第 1 项](plan-capacity-minimal.md)。本地研究稿，待独立复核。

## 1. 上取整何时足够

唯一标记，分成 \(K\) 个等长块，每块 \(n\) 个地址。允许至多两轮并行位查询，要求保证报告正确的块。记每轮最少槽数为 \(M_K(n)\)，连续模型的临界比例为 \(c=c_K\)。本章讨论[两轮分类定理](capacity-exceptions.md)中四个需要混合分配的块数。记
\[
 \begin{gathered}
 L=\lfloor c\rfloor,\quad Q=L+1,\quad f_*=c-L,\quad h=1/n,\\
 m=\lceil nc\rceil,\qquad j=m\bmod Q,\qquad
 V_j=\frac{j(Q-j)}{Q},\qquad \delta=n(m-nc).
 \end{gathered}
\]
\(V_j\) 描述在 \(Q\) 块中尽量均分 \(m\) 个地址时的平方偏差之和。

**定理。** 对下表四个 \(K\)，当 \(n\ge10^{15}\) 时，存在第 4 节给出的精确门槛 \(\Xi_j(h)\)，使
\[
 \boxed{
 M_K(n)=
 \begin{cases}
 m,&\delta\ge \Xi_j(h),\\
 m+1,&\delta<\Xi_j(h),
 \end{cases}
 \qquad
 \left|\Xi_j(h)-H_K V_j\right|\le\frac{40}{n}.}
 \tag{1}
\]
这里 \(\Xi_0(h)=0\)，其余 \(\Xi_j(h)\) 严格为正。表中 \(H_K\) 为向下截断值，精确定义见 (9)。

| \(K\) | \(L\) | \(Q\) | \(H_K\) |
|---:|---:|---:|---:|
| 19 | 2 | 3 | \(0.00014326765257516059145617\ldots\) |
| 27 | 3 | 4 | \(0.00004897530415012791733282\ldots\) |
| 42 | 5 | 6 | \(0.00003991867868004205075447\ldots\) |
| 57 | 7 | 8 | \(0.00000444912813375997681946\ldots\) |

因此 \(Q\mid m\) 时上取整必然够用。一般情形若 \(\delta>H_K V_j+10^{-12}\)，则 \(m\) 足够。若 \(\delta<H_K V_j-10^{-12}\)，则 \(m\) 不足。两条判断在使用表中截断值时也都成立。判据无需假设 \(\delta<0.03\)，特别覆盖 \(n\ge10^{40}\) 时的全部候选。精确门槛处取等仍可保证正确。有限 \(n\) 时，仅凭常数 \(H_K\) 不宜把余数 \(j\) 与 \(Q-j\) 的临界点视作完全相同。

## 2. 由三个有理方程求末态判别量的最小值

沿用[混合例外稿第 2、3 节](capacity-exceptions.md)的记号。取实参数
\[
             f=f_*+x,\quad 0\le x\le2\cdot10^{-15},
             \qquad 0\le s\le10^{-15}.
\]
写 \(\rho=L+f,\ q=\rho/Q\)。第二轮比较两个分配，集中分配 \(E\) 在 \(L\) 块取一，另一块取 \(f\)，而 \(F_j(s)\) 在 \(Q\) 块取
\[
 q+s v_i,\qquad
 v_i=\begin{cases}
          (Q-j)/Q,&1\le i\le j,\\
          -j/Q,&j<i\le Q .
      \end{cases}
\]
其余坐标取零。有 \(\sum_i v_i=0,\ \sum_i v_i^2=V_j\)。当 \(s=0\) 时为均分 \(F\)。当 \(s=h\)、\(n\rho\) 为整数且对 \(Q\) 余 \(j\) 时为实际网格上的尽量均分方案。中间的实参数只用于延拓方程。

令 \(e\) 为全体均匀单位向量，\(T_B\) 为分配 \(B\) 的反射，\(\Pi_0,\Pi_1,\Pi_2\) 为均匀、块间零和、块内零和三个投影。首轮取 \(E\)，置
\[
 p=1-2\rho/K,\qquad I_2=4f(1-f)/K,\qquad I_1=1-p^2-I_2.
\]
对 \(B=E,F_j(s)\)，取 \(Z>\mu>0\)，写
\[
 \begin{gathered}
 A_B=Z I-\mu\Pi_2+T_B(K\Pi_0+\Pi_2)T_B,\quad
 \Phi_B=\langle e,A_B^{-1}e\rangle,\quad U_B=pA_B^{-1}e/\Phi_B,\\
 W_B=p^2/\Phi_B-Z-1+\mu I_2,\qquad
 E_{i,B}=\|\Pi_iU_B\|^2-I_i \quad(i=1,2).
 \end{gathered}
\]
这些标量均为参数的有理函数，显式表达式见[混合例外稿](capacity-exceptions.md)。对任意一对数用横线记加权平均
\(\overline W=(1-\alpha)W_E+\alpha W_{F_j(s)}\)。以 \(y=(Z,\mu,\alpha)\) 为未知数，解
\[
              \mathcal R(y;f,s)=
        (W_E-W_{F_j(s)},\,\overline E_1,\,\overline E_2)=0 .
 \tag{2}
\]

**基点。** 令 \(x=s=0\)，取[三组混合解](capacity-mixed.md)或[五十七块混合解](capacity-57.md)给出的 \(Z_*,\mu_*\)。若 \(\theta\) 是其中归一化后的 \(F\) 质量，\(X_F\) 是该分配归一化输入的第一层质量，则
\[
 \alpha_*=\theta X_F/p_*^2
          =\frac{-E_{2,E}}{E_{2,F}-E_{2,E}},
 \qquad p_*=1-2c/K .
 \tag{3}
\]
确实，\(U_B\) 的第一层长度固定为 \(p_*\)，平方范数为 \(p_*^2/X_B\)。按 (3) 混合，两个向量的实际质量恰为 \(1-\theta,\theta\)，各层匹配，且 \(W_E=W_F=0\)。核验程序验证 \(E_{2,E}<0<E_{2,F}\)，所以第二个比值合法。因而 \(y_*=(Z_*,\mu_*,\alpha_*)\) 解 (2)，不能直接用 \(\theta\) 代替 \(\alpha_*\)。

**延拓与网格。** 第 5 节在上述整个实参数矩形内证明，(2) 在指定小盒内有唯一光滑解 \(y_j(f,s)\)，其 \(Z,\mu\) 均距基点小于 \(10^{-12}\)，且
\[
       0<\alpha<1,\qquad Z>\mu>0,\qquad
       \nu p>\mu,\qquad \nu=1/\Phi_E=1/\Phi_{F_j(s)} .
\]
定义 \(\mathcal W_j(x,s)=\overline W(y_j(f,s);f,s)\)。

在 \(s=1/n\) 和合法余数条件成立时，由[三组网格定理](capacity-mixed.md)和[五十七块网格定理](capacity-57-grid.md)，所有合法第二轮分配中最大的 \(\Phi\) 正是两者相同的 \(\Phi_E\)。由首轮支撑不等式和第二轮势界，任一终点质量 \(u\) 都有
\[
                   K u_0+u_2-1\ge\mathcal W_j(x,h).
\]
另一方面，按权重平方根将 \(U_E,U_{F_j(h)}\) 作直和。由 (2) 输入的三层质量正是 \(p^2,I_1,I_2\)，无需进一步修正，故可与首轮拼接。两项都在势的取等核内，所以上界也取到。于是实际网格上
\[
       \boxed{\qquad
       \min_u(K u_0+u_2-1)=\mathcal W_j(x,h).
       \qquad} \tag{4}
\]
若此值为负，与全程闲置混合可调至零。因此零错误恰好等价于 \(\mathcal W_j(x,h)\le0\)。

## 3. 斜率、曲率与余数因子

有一个消去隐函数导数的恒等式。对固定 \(f,s\)，由逆矩阵求导可得
\[
 \partial_Z W_B=\|U_B\|^2-1=E_{1,B}+E_{2,B},\qquad
 \partial_\mu W_B=I_2-\|\Pi_2U_B\|^2=-E_{2,B}.
\]
另有 \(\partial_\alpha\overline W=W_{F_j(s)}-W_E\)。故 (2) 正好蕴含 \(\nabla_y\overline W=0\)。沿解支求 \(\mathcal W_j\) 关于 \(x,s\) 的一阶导数时，只需计算固定 \(y\) 的偏导数。

令 \(D=Z+1-\mu,\ a=(Z-\mu)(Z+1)\)。对单个坐标 \(b\) 置 \(t=1-2b,\ \Delta=a+\mu t^2\)，写
\[
 h_g(b)=\frac{Z-\mu+t^2-2gDt+g^2(Z+1-\mu t^2)}{\Delta}.
\]
沿用[压缩引理的辅助参数](capacity-108.md)，
\(\Phi_B=\min_g(\sum_i h_g(b_i)+g^2)/K\)，极小参数为 \(\gamma_B\)。因对 \(g\) 的导数消失，
\[
 \begin{gathered}
 \partial_f\Phi_E=h'_{\gamma_E}(f)/K,\qquad
 \partial_f\Phi_{F_j(s)}
     =\frac1{KQ}\sum_{i=1}^{Q}h'_{\gamma_{F_j(s)}}(q+s v_i),\\
 S_B=\frac{4p}{K\Phi_B}+
             \frac{p^2}{\Phi_B^2}\partial_f\Phi_B-\frac{4\mu(1-2f)}{K},
 \qquad S=(1-\alpha)S_E+\alpha S_{F_j(s)}.
 \end{gathered}
\]
于是
\[
              \partial_x\mathcal W_j(x,s)=-S. \tag{5}
\]

为得到网格的二阶效应，对 \(Q\) 个均分坐标写 \(g=\gamma_{F_j(s)}\)。由于 \(\sum_i v_i=0\)，
\[
 \begin{aligned}
 \partial_s\Phi_{F_j(s)}
   &=\frac1K\sum_i v_i\bigl(h'_g(q+s v_i)-h'_g(q)\bigr)\\
   &=\frac{s}{K}\sum_i v_i^2\int_0^1 h''_g(q+u s v_i)\,du .
 \end{aligned}
\]
这里积分时保持 \(g\) 为当前分配的极小参数。定义
\[
 \mathcal C(g,b)=-\frac{h_g''(b)}{2K},\qquad
 B(y,f,s,z)=\alpha\,\frac{p^2}{\Phi_{F_j(s)}^2}\mathcal C(g,q+z).
 \tag{6}
\]
本式及下文不带分配下标的 \(B\) 专指曲率因子。取 \(y=y_j(f,s)\) 后，
\[
      \partial_s\mathcal W_j(x,s)
          =2s\sum_i v_i^2\int_0^1 B(y,f,s,u s v_i)\,du. \tag{7}
\]
这同时给出首阶项消失的原因和精确的二次权重。若余数为零，右端恒为零。

用星号表示取 \(y=y_*,\ f=f_*,\ s=z=0\)。第 5 节在区间内验证
\[
        1<S<3,\qquad 0<B<10^{-3},\qquad
        \|\nabla S\|_1<1,\quad \|\nabla B\|_1<1 . \tag{8}
\]
梯度对独立的六个实变量 \((Z,\mu,\alpha,f,s,z)\) 而言，其中 \(S\) 不依赖 \(z\)。所求常数为
\[
 \boxed{\qquad H_K=\frac{B_*}{S_*}
   =\frac{\alpha_*p_*^2\nu_*^2}{S_*}
        \mathcal C(\gamma_{F,*},c/Q) .\qquad} \tag{9}
\]
在 \(s=0\) 时均分分配与余数无关，因此每个块数仅有一个常数。下表数值只用于复算对照，均为截断值。

| \(K\) | \(\alpha_*\) | \(S_*\) | \(B_*\) |
|---:|---:|---:|---:|
| 19 | \(0.0030922683777764\) | \(2.4320874196877184\) | \(0.0003484394554762388\) |
| 27 | \(0.0010578749945402\) | \(2.0906706378431558\) | \(0.0001023912303661104\) |
| 42 | \(0.0009296838983770\) | \(1.6807487258698901\) | \(0.0000670932683298902\) |
| 57 | \(0.0001246476089552\) | \(1.4563340792879351\) | \(0.0000064794169243133\) |

## 4. 精确门槛与两侧的比较

由 \(\mathcal W_j(0,0)=0\)，先沿 \(x=0\) 的线段对 (7) 从 \(0\) 积到 \(h\)，再固定 \(s=h\) 对 (5) 从 \(0\) 积到 \(x\)，得到
\[
       \mathcal W_j(x,h)=h^2 V_j B^{\rm av}-x S^{\rm av}.
 \tag{10}
\]
\(S^{\rm av}\) 是对应线段上 \(S\) 的平均值。当 \(V_j>0\)，\(B^{\rm av}\) 是曲率因子按 \(2s\,ds/h^2\)、\(v_i^2/V_j\) 和 \(du\) 加权的平均值，权重总和为一。若 \(V_j=0\) 或 \(x=0\)，相应的零项无需取平均。

由 (8)，当 \(V_j>0\) 时 \(\mathcal W_j(0,h)>0\)，当 \(V_j=0\) 时该值为零。又因 \(V_j\le Q/4\le2\)，有 \(\mathcal W_j(h,h)<0\)。由 (5)，函数关于 \(x\) 严格递减。因此在 \([0,h]\) 中存在唯一 \(x_j(h)\) 使 \(\mathcal W_j(x_j(h),h)=0\)。定义
\[
                 \Xi_j(h)=x_j(h)/h^2 .
\]
对 \(m=\lceil nc\rceil\)，取 \(x=m/n-c=\delta h^2\)，则 (4) 表明 \(m\) 够用当且仅当 \(\delta\ge\Xi_j(h)\)。若改用 \(m+1\)，余数也相应改为 \((j+1)\bmod Q\)，且新偏移 \(x+h\in[h,2h)\)。上面的严格负值与单调性保证加一总是足够。连续模型的下界排除 \(m\) 以下的全部预算。

现在估计余项。第 5 节证明解支对 \((f,s)\) 的 Jacobian 最大行绝对和小于七。因此在 \(0\le x\le2h,\ 0\le s\le h,\ |z|\le h\) 上，六个变量距基点的最大坐标差至多为 \(14h\)。由 (8)，两项平均值与对应基点值之差各至多为 \(14h\)。对 \(j>0\)，在根处用 (10) 得
\[
 \left|\Xi_j(h)-V_j H_K\right|
   =V_j\left|\frac{B^{\rm av}}{S^{\rm av}}-\frac{B_*}{S_*}\right|
   \le 2\cdot14h(1+10^{-3})<40h .
\]
若 \(j=0\)，两边主项均为零。这就证明了 (1)。

**精确比较。** 无需把上式截断当作临界条件。给定 \(n\ge10^{15},\ m=\lceil nc\rceil\)，使用 \(f=m/n-L,\ s=1/n\)，在第 5 节的固定小盒内求解 (2)，并比较共同的 \(W_E=W_{F_j(s)}\) 与零。实际公式只有三元有理方程和一条弱不等式。分母已证非零，故可用[固定规模实代数判定](wide-decision.md)保留等号。求 \(m=\lceil nc\rceil\) 本身也可按隔离方程比较 \(nc\) 与整数。这里给出精确数学判据，不要求对数十万位的输入直接执行通用消元。

## 5. 一致的局部解证书

在本目录运行 `python -B verify_capacity_residue.py`，须保持断言开启。程序使用 Python 标准库和同目录的[例外函数](verify_capacity_exceptions.py)、[三组混合解证书](verify_capacity_mixed.py)、[五十七块连续证书](verify_capacity_57.py)、[五十七块网格证书](verify_capacity_57_grid.py)等模块。`verify(K)` 返回 \(H_K\) 的包围区间。程序按以下步骤对四个块数的全部 21 个余数作有理区间核验。

**解盒。** 调用前稿的隔离区间，用 (3) 求出包住 \(y_*\) 的有理盒 \(X\)，同时得到包住 \(f_*\) 的区间 \(I_*\)，各宽度至多 \(10^{-80}\)。记 \(u\) 为 \(X\) 的坐标中点，取
\[
 b=5\cdot10^{-13},\qquad
 \mathcal Y=X+[-b,b]^3,\qquad
 \mathcal I=I_*+[0,2\cdot10^{-15}],\qquad \mathcal J=[0,10^{-15}] .
\]
指定的求解盒是 \(\|y-u\|_\infty\le b\)，包含于 \(\mathcal Y\)。根 \(y_*\) 位于盒内。\(Z,\mu,f\) 位于前稿网格定理的参数邻域内。仅在 \(s=1/n\) 且预算和余数合法时调用网格结论。

**压缩检验。** 记 \(J=\partial_y\mathcal R,\ P=\partial_{(f,s)}\mathcal R\)，在 \(\mathcal Y\times\mathcal I\times\mathcal J\) 上用自动微分包围。取 \(J\) 区间中点矩阵的逆，经向外舍入后，在所得区间矩阵中任选一个固定矩阵 \(N\)。逐行验证
\[
 \begin{aligned}
   \|N\mathcal R(u;f,s)\|_\infty&<b/5,\\
   \|I-NJ\|_\infty&<1/100,\qquad
                \|NP\|_\infty<343/50 .
 \end{aligned}
\]
第一项在整个 \(X\) 及参数范围上检查，后两项在整个扩张盒上检查。矩阵范数均为最大行绝对和。因此 \(y\mapsto y-N\mathcal R(y;f,s)\) 是求解盒内的压缩自映射，且 \(N,J\) 可逆。每一参数点都有唯一根，隐函数定理保证这些根局部光滑，唯一性使其接合。导数矩阵为 \(-(NJ)^{-1}NP\)，范数小于 \((343/50)/(1-1/100)<7\)，即第 4 节所需的界。

**标量检验。** 直接核验混合系数、首轮质量和势系数的正性。为避免用网格步长除极小的数值差，(8) 用解析导数
\[
 \begin{gathered}
 R(g)=Z-\mu-\mu(Z+1)g^2,\qquad
 h'_g(b)=\frac{4D[g(a-\mu t^2)-R(g)t]}{\Delta^2},\\
 \mathcal C(g,b)=
  -\frac{4D[2g\mu t(3a-\mu t^2)+R(g)(a-3\mu t^2)]}{K\Delta^3}
 \end{gathered}
\]
及六变量自动微分检查，另将 \(z\) 独立放宽到 \([-10^{-15},10^{-15}]\)。程序还直接对 \(-\partial_f\overline W\) 做独立区间求导，与 (5) 交叉核对。所有运算均用整数、有理数和分母为 \(10^{110}\) 的向外舍入区间。结论覆盖参数矩形内所有实数，未逐点采样 \(n\) 或 \(f\)。
