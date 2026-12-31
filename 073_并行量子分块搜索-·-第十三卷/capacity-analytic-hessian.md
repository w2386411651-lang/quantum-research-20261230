# 固定轮数的极限驻点与可逆性

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[解析延拓计划](plan-capacity-analytic.md)第 2 项，承接[第十一卷的短链分类](capacity-parity-small.md)。本地研究稿，待独立复核。

## 1. 要研究的光滑函数

固定 \(\rho=13/12,\ f=1/12\)，令
\[
 E=(1,f),\quad F_s=(13/24+s,13/24-s),\quad z=s^2,\quad
                 0\le s\le1/24 .
\]
偶数倍和连续模型对应 \(z=0\)，奇数倍 \(q\) 对应 \(z=1/(576q^2)\)。下文在整个闭区间 \(0\le z\le1/576\) 证明可逆性。

一个分配的每个比例 \(x\) 对应
\[
 d_x=(x,-w_x)^{\mathsf T},\quad w_x=\sqrt{x(1-x)},\qquad
 D_x=\begin{pmatrix}1-2x&2w_x\\2w_x&2x-1\end{pmatrix}.
\]
各块取直和得到 \(d,D\)，以 \(\Pi\) 表示每对坐标中保留第二坐标的投影。对分配 \(A\in\{E,F_s\}\) 记
\[
 M=ZI-u\Pi+vD\Pi D,\quad y=M^{-1}d,\quad
 \Phi_A(Z,u,v)=d^{\mathsf T}M^{-1}d
     =\sum_{x\in A}\frac{x[Z+(v-u)x]}{Z(Z+v-u)-4uvx(1-x)} .
\]
各次出现的 \(x\) 分别计入求和。设轮数 \(J\ge1\)，取
\[
 \mathbf p=(Z_1,\ldots,Z_J,v_1,\ldots,v_J),\qquad
 v_0=0,\quad u_j=v_{j-1},\quad \Phi_{A,j}=\Phi_A(Z_j,u_j,v_j).
\]
略去与参数无关的常数 \(-2J\sqrt\rho\)，定义
\[
 \begin{aligned}
 \mathcal L(\mathbf p,\tau;z)
      &= \mathcal A(\mathbf p)+\mathcal B(\mathbf p,\tau;z),\\
 \mathcal A&=v_J+\sum_{j=1}^J Z_j,\\
 \mathcal B&=\frac1{4v_J}+\sum_{j=1}^J\Phi_{E,j}
                          +\tau(\Phi_{F_s,J}-\Phi_{E,J}).
 \end{aligned}                                                            \tag{1}
\]
在 \(J\le3\) 固定 \(\tau=0\)，只求解 \(\nabla_{\mathbf p}\mathcal L=0\)。在 \(J\ge4\) 同时求解 \(\partial_\tau\mathcal L=0\)，这条方程要求末步两个分配取相同的值。此处对固定分配的加权函数求导，避免直接对两值的最大值在交点处求导。

**定理。** 在下列整个参数盒中，均有关于 \(\mathbf p\) 的严格正定界
\[
 \begin{gathered}
  1\le Z_j\le1.07,\qquad 0\le v_j\le1/4\ (j<J),\qquad
         1/2\le v_J\le0.52,\qquad 0\le\tau\le0.01,\\
 \boxed{\quad
       \frac1{100}I\prec H:=\nabla_{\mathbf p}^2\mathcal L\prec36 I .
       \quad}                                                            \tag{2}
 \end{gathered}
\]
若 \(J\ge4\)，完整方程的雅可比是加边 Hessian
\[
 \mathcal H=\begin{pmatrix}H&b\\ b^{\mathsf T}&0\end{pmatrix},
    \qquad b=\nabla_{\mathbf p}(\Phi_{F_s,J}-\Phi_{E,J}).
\]
它有 \(2J\) 个正特征值、一个负特征值，且
\[
                 b^{\mathsf T}H^{-1}b>1/576,\qquad
                 \|\mathcal H^{-1}\|_2<676 .                              \tag{3}
\]
这里使用欧氏范数和相应的算子范数。这些界与 \(J,z\) 均无关。第十一卷的真实网格解及插值解全部落在本盒内部。第 5 节另处理乘积目标保留的尺度自由度。

## 2. 极限驻点落在盒中

记 \(X=\|y\|^2,\ R=\|\Pi y\|^2,\ Q=\|\Pi Dy\|^2\)。矩阵微分给出
\(\Phi_Z=-X,\ \Phi_u=R,\ \Phi_v=-Q\)。在末步用横线表示按 \(1-\tau,\tau\) 加权，之前各步只用 \(E\)。于是
\[
 \begin{aligned}
 \partial_{Z_j}\mathcal L&=1-\overline X_j,\\
 \partial_{v_j}\mathcal L&=\overline R_{j+1}-\overline Q_j\quad(j<J),\\
 \partial_{v_J}\mathcal L&=1-\frac1{4v_J^2}-\overline Q_J .
 \end{aligned}
\]
这些正是[短链分类第 2 至 4 节](capacity-parity-small.md)的归一化、相邻步占比和末端读出条件。对 \(J\ge2\)，该稿的前缀递推和末步解盒给出 \(1.02<Z_j<1.06,\ 0<v_j<0.232\ (j<J)\)，以及 \(1<Z_J<1.07,\ 1/2<v_J<0.52\)。混合时还有 \(0<\tau<0.002\)。纯集中时不把固定的零权重当作自由变量。

对 \(J=1\) 可直接计算。此时 \(u_1=0\)，置 \(S=1+f^2,\ W=f(1-f)\)，有
\[
       \Phi_E=\frac S Z+\frac W{Z+v}.
\]
令 \(a=\sqrt S+1/2,\ Y=Z+v\)。固定 \(Y\) 时
\(S/Z+1/(4v)\ge a^2/Y\)，在 \(Z:v=\sqrt S:1/2\) 取等。再极小化 \(Y+(a^2+W)/Y\) 得
\[
    Y=\sqrt{a^2+W},\qquad Z=\sqrt S\,Y/a,\qquad v=Y/(2a).
\]
由 \(1<\sqrt S<1.01,\ 1<Y/a<1.02\) 知驻点在所述盒内。此时任一分配的 \(\Phi\) 为查询总比例和比例平方和的正线性组合，集中分配取到最大值。代入 (1) 得 \(2Y=\sqrt{1+4\rho+4\sqrt S}\)，与[自由末轮公式](capacity-terminal-one.md)一致。

## 3. 每一步都有两个独立的正平方项

固定分配与 \(z\)，取方向
\(\dot{\mathbf p}=(\dot Z_1,\ldots,\dot Z_J,\dot v_1,\ldots,\dot v_J)\)，置 \(\dot v_0=0\)。第 \(j\) 步省略下标，有
\[
     L=\dot Z I-\dot u\Pi+\dot vD\Pi D,\qquad
     \dot u=\dot v_{j-1},\quad \dot v=\dot v_j .
\]
因 \(M\) 随参数仿射变化，沿此方向的二阶导数为
\[
     \frac{d^2}{d\epsilon^2}\bigg|_{\epsilon=0}
       d^{\mathsf T}(M+\epsilon L)^{-1}d
                 =2(Ly)^{\mathsf T}M^{-1}(Ly)\ge0 .                      \tag{4}
\]
这是两次微分逆矩阵所得的平方项。由 (2) 中参数范围，
\[
                 \tfrac34 I\preceq M\preceq (Z+v)I\prec\tfrac85 I.
\]

只用 \(E\) 的两个块就可控制 \(\dot Z,\dot v\)，无需估计相邻步的相消。令 \(r_1,r_f\) 分别为 \(Ly\) 在整块和部分块的第一坐标。整块的 \(y=(1/Z,0)^{\mathsf T}\)。在部分块令 \(W=f(1-f)\)，
\[
 \Delta=Z(Z+v-u)-4uvW,\qquad
 y_{f,1}=\frac{f[Z-u+v(2f-1)]}{\Delta},\qquad
 (D_fy_f)_2=\frac{\sqrt W\,(Z-2uf)}{\Delta}.
\]
因 \(\Pi y\) 的第一坐标为零，得到三角关系
\[
 \begin{aligned}
     r_1&=\dot Z/Z,\\
     r_f&=y_{f,1}\dot Z+\gamma\dot v,\qquad
             \gamma=\frac{2W(Z-2uf)}{\Delta}.
 \end{aligned}                                                            \tag{5}
\]
两式中都没有 \(\dot u\)。这直接证明只要 \(Ly=0\)，便有 \(\dot Z=\dot v=0\)。

为得到统一常数，注意 \(0<Z-u+v(2f-1)\le Z-u\)，且
\(\Delta\ge(Z-u)(Z+v)\)，故 \(0<Z y_{f,1}\le f\)。另外 \(2f(Z+v)\le Z\)，于是
\[
         \Delta\le Z(Z+v-u)\le(Z-2uf)(Z+v),\qquad
         \gamma\ge\frac{2W}{Z+v}>\frac3{32}.
\]
反解 (5) 并用 Cauchy 不等式可得
\[
   \dot Z^2+\dot v^2
    \le \left[1.07^2+(1+f^2)(32/3)^2\right]\,(r_1^2+r_f^2)
    <120\,(r_1^2+r_f^2)                                                    \tag{6}
\]
对 \((r_1,r_f)\ne(0,0)\) 成立，二者为零时用非严格不等式。每步的 \(E\) 权重至少 \(0.99\)，其余项的 (4) 均非负，末端 \(1/(4v_J)\) 的二阶导数也非负。因此
\[
      \dot{\mathbf p}^{\mathsf T}H\dot{\mathbf p}
       \ge \frac{2\cdot0.99}{(8/5)\cdot120}
                          \|\dot{\mathbf p}\|_2^2
       >\frac1{100}\|\dot{\mathbf p}\|_2^2\qquad(\dot{\mathbf p}\ne0).
\]

反向估计时，两个分配均有 \(\|d\|^2=\rho\)，故
\(\|y\|^2\le(4/3)^2\rho<2\)。又有
\[
       \|L\|^2\le3(\dot Z_j^2+\dot v_{j-1}^2+\dot v_j^2).
\]
代入 (4)，在每步按权重求和，再对 \(j\) 求和，系数严格小于 \(2(4/3)\cdot2\cdot6=32\)。末端额外的二阶导数 \(1/(2v_J^3)\le4\)，从而得到 (2) 的上界。

## 4. 混合权重给出的加边方程

只需考察 \(b\) 的一个坐标。末步的 \(u=v_{J-1}\) 是独立变量，故
\[
      b_{v_{J-1}}=R(F_s)-R(E),\qquad
      R(A)=\sum_{x\in A}
              \frac{x(1-x)(Z+2vx)^2}{[Z(Z+v-u)-4uvx(1-x)]^2}.
\]
以下给出独立于精细解盒的估计。在 \(F_s\) 中两项都位于 \([1/2,7/12]\)，故
\(x(1-x)\ge35/144,\ Z+2vx\ge Z+v\)，且分母中的括号至多为 \(Z(Z+v)\)。对 \(E\)，只有部分块贡献，利用 \(\Delta\ge(Z-u)(Z+v)\)。因此
\[
      R(F_s)\ge\frac{70}{144 Z^2}
                 \ge\frac{70}{144\cdot1.07^2},\qquad
      R(E)\le\frac{11}{144(Z-u)^2}\le\frac{11}{81}.
\]
两界之差大于 \(1/4\)。由 (2)，令 \(\sigma=b^{\mathsf T}H^{-1}b\)，便有
\(\sigma>\|b\|_2^2/36>1/576\)。加边矩阵的 Schur 补为 \(-\sigma\)，给出 (3) 的惯性和可逆性。其逆为
\[
    \mathcal H^{-1}=
       \begin{pmatrix}H^{-1}&0\\0&0\end{pmatrix}
           -\frac1{\sigma}
              \binom{H^{-1}b}{-1}\binom{H^{-1}b}{-1}^{\mathsf T}.
\]
第一项的范数小于 \(100\)，被减的半正定矩阵范数为
\((1+\|H^{-1}b\|_2^2)/\sigma\le 1/\sigma+\|H^{-1}\|_2<676\)。两者均半正定，差的算子范数至多为两者范数的较大值。于是 (3) 全部成立。

## 5. 乘积目标的尺度方向

[有限对偶稿](capacity-parity-finite.md)中出现的是两个因子的乘积。若直接保留同次缩放，就必须区分乘积与和的二阶条件。具体地，(1) 中 \(\mathcal A,\mathcal B\) 关于 \(\mathbf p\) 的齐次次数分别为 \(1,-1\)，\(\tau\) 不缩放。令
\[
               \mathcal P=\mathcal A\mathcal B .
\]
\(\mathcal P\) 沿每条正射线恒定。因此它在驻点的完整 Hessian 必有零方向。对固定射线，\(\mathcal L\) 在该射线上取唯一最小值 \(2\sqrt{\mathcal P}\)，恰在 \(\mathcal A=\mathcal B\) 处。故处理这一乘积时可先保持 (1) 的加法形式。

也可显式固定一个尺度。以下在 (1) 的驻点计算，记 \(\mathbf a=\nabla_{\mathbf p}\mathcal A\)。Euler 公式与驻点条件给出
\[
       \mathcal A=\mathcal B,\quad
       \nabla_{\mathbf p}\mathcal B=-\mathbf a,\quad
       H\mathbf p=2\mathbf a,\quad
       b^{\mathsf T}\mathbf p=0
\]
其中最后一项用于混合情形，因 \(\partial_\tau\mathcal B\) 为 \(-1\) 次齐次且在该点为零。乘积的 \(\mathbf p\) 块和交叉列分别为
\[
          \mathcal A H-2\mathbf a\mathbf a^{\mathsf T},\qquad
          \mathcal A b .
\]
由 \(\mathbf p^{\mathsf T}H\mathbf p=2\mathcal A\)，前一矩阵在任意方向 \(x\) 上的二次型为
\[
        \mathcal A\left(x^{\mathsf T}Hx-
                    \frac{(x^{\mathsf T}H\mathbf p)^2}
                         {\mathbf p^{\mathsf T}H\mathbf p}\right).
\]
由严格正定性，核恰为 \(\mathbf p\) 张成的直线。在任意横截于该方向的仿射超平面上，其限制正定。若混合，交叉列在该超平面的切空间上仍为非零线性泛函，因为它本来就消去尺度方向，又不恒为零。再作一次 Schur 补，便知固定尺度的完整驻点方程可逆。例如可以固定 \(v_J\) 为其驻点值，或先把整条射线归一到 \(v_J=1\) 后用齐次性转移结论。正的固定倍数以及对乘积作导数非零的光滑标量变换，也不改变驻点方程的非退化性。

## 6. 用于固定轮数的解析延拓

每个固定 \(J\) 的极限解随 \(z\) 连续，见[短链解盒](capacity-parity-small.md)的唯一性及[集中递推](capacity-terminal-recurrence.md)的逐步唯一性。\(F_s\) 的两项交换 \(s\) 和 \(-s\) 后不变，通分得到关于 \(z=s^2\) 的有理表达式，分母在极限解图像上严格为正，包括 \(z=0\)。因此驻点方程在解图像附近实解析。纯集中时可以忽略 \(z\)。

由 (2)、(3) 及实解析隐函数定理，以下结论可直接用于有限问题。设以 \(\epsilon=1/K\) 为参数的方程组在极限解图像附近有实解析延拓，\(\epsilon=0\) 时化为上述驻点方程，或经可逆的方程变换、变量变换得到它。若用乘积形式，先依第 5 节去掉尺度方向。则对每个固定 \(J\)，存在 \(\epsilon_J>0\)，使得在
\[
               |\epsilon|<\epsilon_J,\qquad 0\le z\le1/576
\]
上有连续选择的局部唯一解，在每点附近对 \((\epsilon,z)\) 实解析。为看出一致性，对紧的极限解图像用有限张局部隐函数图覆盖。若不存在统一的局部唯一性半径，就有趋近于同一个极限解点的两支不同解，与该点的隐函数定理矛盾。缩小各图后可在公共区间拼接。对所有实际网格，代入各自的 \(z\) 即可。

这里证明的是极限驻点的非退化性及上述条件下的局部延拓。有限分配的全域比较和真实链取等还需另证。虽然 (2)、(3) 的矩阵界与轮数无关，解析扰动的大小、到其他约束边界的距离仍可能依赖 \(J\)，本章不主张可取与 \(J\) 无关的 \(\epsilon_J\)。

