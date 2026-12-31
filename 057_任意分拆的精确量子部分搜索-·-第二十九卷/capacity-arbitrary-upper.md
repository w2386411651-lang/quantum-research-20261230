# 不等长小块的两种末段构造和加权首项

RuoyuLiu，接续[不等长小块计划](plan-unequal-arbitrary.md)和[最后两次查询](capacity-groups-irregular.md)。本地理论稿，待独立复核。

## 1. 结论与适用范围

把 \(S\) 个地址分成 \(K\ge2\) 块，长度 \(n_i\ge2\)，长度之和为 \(S\)。输入为全空或恰有一个标记，要求零错误地报告全空或标记所在块。允许一次标准位查询、辅助系统、相干闲置与任意已知控制组成一轮。下文只用实向量，星号表示转置。设
\[
 \begin{gathered}
 h=S^{-1/2},\quad t=h^2,\quad g=\sqrt{1-t},\quad b=\arcsin h,\quad
 \beta=2b,\quad p=\pi/2,\quad T=\lceil p/\beta\rceil,\quad
 \Delta=T\beta-p,\\
 e_i=1/n_i,\quad D_i=\sqrt{1-e_i},\quad
 r_i=n_i/S,\quad u_i=\sqrt{r_i},\quad
 R=Kt,\quad \bar e=\frac1K\sum_i e_i .
 \end{gathered}
\]
特别地 \(\sum_i r_i=1,\ r_i e_i=t,\ \sum_i r_i e_i=R\)。只判空恰需 \(T\) 轮，见[空输入定位](capacity-unequal-locate.md)第 2、3 节。因此下文凡能构造 \(T\) 轮算法，最优轮数即为 \(T\)。

**定理一，有限判据。** 设 \(S\ge7\)，任选 \(0\le\widehat\Delta\le\Delta\)，定义
\[
 \begin{gathered}
 \theta=p-4b+\widehat\Delta,\quad
 P=\cos\theta/h,\quad c=\sin\theta/g,\quad C=P^2-c^2,\\
 F(c,e)=c+\frac{1-2e}{\sqrt{1-e}},\qquad F_i=F(c,e_i),\qquad
 L(e)=4-\frac1{1-e},\qquad L_i=L(e_i).
 \end{gathered}                                                       \tag{1}
\]
对 \(0\le s\le1\) 置
\[
 B(c,e,s)=\frac{s(1-s)}
 {(1-s)F(c,e)^2+4s(1-e)-c^2s(1-s)} .
\]
若每个 \(2cD_i\ge1\) 且
\[
              \boxed{\quad \mathcal R_1
                :=C\max_{0\le s\le1}\sum_i r_i B(c,e_i,s)\le1,\quad}  \tag{2}
\]
则 \(T\) 轮可行。只需检验一个实变量。分母处处为正，所以也可清分母后检验区间上的多项式符号。

还有一个无须取最大值的版本。设每个 \(2cD_i>1\)，定义
\[
 b_i=\frac1{2F_i},\quad Y_i=c-L_i b_i,\quad Q_i=c^2-Y_i^2,\qquad
 \langle z\rangle=\sum_i r_i z_i .
\]
其中 \(b_i\) 是逐块的系数，角度 \(b\) 无下标。若
\[
 \boxed{\quad
 \mathcal R_0:=Cc^2\left\langle\frac{b_i^2}{Q_i}\right\rangle
       -\frac{(1-C\langle Y_i b_i/Q_i\rangle)^2}
                    {C\langle 1/Q_i\rangle}\le1,
 \quad}                                                             \tag{3}
\]
则 \(T\) 轮也可行。只检验第一项至多一就足够。式 (3) 精确判定下文给定的对称选取，式 (2) 精确判定其中允许全部反对称自由度后的矩阵可行性。两者都只给出一般查询问题的充分条件。两式均允许等号。

**定理二，加权首项。** 置
\[
 \begin{aligned}
 H_0(c,e)&=L(e)\big(4cF(c,e)-L(e)\big),\\
 H_1(c,e)&=2F(c,e)^2+8(1-e)-c^2,\\
 \phi_j(e)&=\frac{225}{8e}
    \left(\frac1{H_j(1,e)}-\frac1{15}\right),\quad
 \phi_j(0)=5/2,\quad j=0,1 .
 \end{aligned}
\]
存在绝对常数 \(M_0>0,\ R_0>0\)。当 \(R=K/S\le R_0\) 时，对任意 \(j=0,1\)，以下条件保证相应构造能用 \(T\) 轮完成任务，
\[
 \boxed{\qquad \frac{\Delta}{h}
   \ \ge\ t\left(\sum_i\phi_j(e_i)-\frac52\right)+M_0 R^2 .\qquad}     \tag{4}
\]
两种权重满足 \(5/2\le\phi_1(e)\le\phi_0(e)\) 于 \(0\le e\le1/2\)。例如长为二的块对应 \(\phi_1(1/2)=15/2,\ \phi_0(1/2)=165/16\)。式 (4) 允许有固定短块，只要求平均块长充分大。

**推论。** 存在绝对常数 \(M_1>0\)，当 \(\bar e\) 充分小时，
\[
              \Delta\ge(5/2+M_1\bar e)(K-1)S^{-3/2}                  \tag{5}
\]
即足以用 \(T\) 轮报块。因而只要各块长度倒数的算术平均趋于零，就有统一系数 \(5/2+o(1)\) 的上界。最短块长趋于无穷是其中一种情形。这是充分条件的首项，尚未从中推出任意不等长分块的最优系数。

若另有一个大块 \(A\ge S\)，承诺全局恰有一个标记，则把空输出改报大块即可。算法全程不查大块。此时即使允许查大块，分辨两侧仍需要 \(T\) 轮，见[两侧下界](capacity-unequal-threshold.md)。

## 2. 首轮补角及最后两次查询的目标

### 2.1. 前缀和空态

由 \(S\ge7\) 有 \(b<\pi/8,\ T\ge3\)。因 \(0\le\Delta<\beta\)，
\[
 0<\theta\le(T-2)\beta<p-\beta,\qquad
 \psi=\beta-\Delta+\widehat\Delta\in(0,\beta],\qquad
 \theta=(T-3)\beta+\psi .
\]
故 \(P>2g>1,\ c>0\)。由归一化 \(tP^2+(1-t)c^2=1\)，有
\[
                     Ct=1-c^2,\qquad 0<c<1,\quad C>0.             \tag{6}
\]

记 \(E\) 为地址空间的均匀单位向量，\(E_i\) 为第 \(i\) 块的均匀单位向量。对块 \(i\) 内的地址 \(x\) 写
\[
 |x\rangle=hE+q_i+w_x,\qquad
 q_i=E_i/\sqrt{n_i}-hE,\qquad w_x=|x\rangle-E_i/\sqrt{n_i}.
\]
各 \(w_x\) 在块内和为零，长度 \(D_i\)。各块内零和空间两两正交，并与全部 \(E_i\) 正交。

前 \(T-2\) 轮使有标记 \(x\) 的输入态为
\[
                      \cos\theta\,E+c(q_i+w_x).                    \tag{7}
\]
同时空态为单位向量 \(N\)，与整个地址零和空间正交。具体地，首轮以平方权重 \(\sin^2\psi/\sin^2\beta\) 使用均匀相位查询，其余闲置。因 \(0<\psi\le\beta<\pi/2\)，此权重合法。均匀相位查询后，标记 \(x\) 的态为
\(\cos\beta\,E-\sin\beta\,(|x\rangle-hE)/g\)。加上闲置分支后，公共均值长度为 \(\cos\psi\)，差异层长度为 \(\sin\psi\)。把公共均值对准 \(E\)，把差异层统一调为正号，空态在公共均值以外的部分放入额外正交闲置方向。接着在地址空间做 \(T-3\) 次标准搜索旋转，空态的额外分量闲置，便得到式 (7)。选择 \(\widehat\Delta<\Delta\) 时不能直接假定 \(N=E\)。

将每块标记态的均值乘 \(\sqrt{n_i}\) 后记成列，所得矩阵记为 \(M\)，其第 \(i\) 列为 \(cE_i+(P-c)u_i E\)。于是
\[
              M^*M=G=c^2 I+Cuu^*,\qquad G_{ii}=c^2+C r_i .          \tag{8}
\]
完整标记态写成 \(M_i/\sqrt{n_i}+c w_x\)。\(G\) 正定，且 \(N\) 与所有 \(w_x\) 正交。

### 2.2. 倒数第二轮的矩阵问题

以下把 \(D,F\) 也用作以 \(D_i,F_i\) 为对角元的矩阵。取实矩阵 \(X\) 满足
\[
                X^*X\preceq G,\qquad FX+X^*F=G+F^2-4D^2.           \tag{9}
\]
由半正定性取 \(Y_{\rm idle}\) 满足 \(Y_{\rm idle}^*Y_{\rm idle}=G-X^*X\)。将 \(M\) 的列等距映到
\(\binom{X}{Y_{\rm idle}}\) 的列。上半部分以 \(E_i|-\rangle\) 为基，其中 \(|-\rangle\) 是响应位的负相位方向，下半部分放入独立闲置空间。同时将块内差异 \(w_x\) 映到 \(w_x|-\rangle\)。这些空间互相正交。空态在 \(M\) 张成空间上的投影跟随同一个映射，其余部分可映到新的正交闲置方向。由于所有已指定向量的 Gram 矩阵保持不变，该映射可扩成输入无关的酉操作。

标记 \(x\) 在第 \(i\) 块时，查询对 \(|x\rangle|-\rangle\) 变号，其上的振幅为 \(X_{ii}/n_i+cD_i^2\)。要使反射减去 \(F_i|x\rangle|-\rangle\)，须有
\[
                 F_i=2X_{ii}/n_i+2cD_i^2 .
\]
由式 (9) 的对角元，这等价于
\[
       (F_i-c)^2=c^2+\frac{G_{ii}-4D_i^2}{n_i-1}
                 =\frac{(1-2e_i)^2}{1-e_i}.
\]
末个等号用到式 (6)、(8) 以及 \(r_ie_i=t\)。式 (1) 正好取非负平方根。因 \(n_i\ge2\)，有 \(F_i\ge c>0\)，即使 \(n_i=2\) 时根号为零也成立。

查询后，新的块均值列及块内差异分别为
\[
           M'=\binom{X-F}{Y_{\rm idle}},\qquad
           (c-F_i)w_x|-\rangle,\qquad (M')^*M'=4D^2 .              \tag{10}
\]
空态记为 \(N'\)，查询没有改变它。它仍与全部块内零和方向正交。

### 2.3. 末次查询怎样同时处理空态

希望标记 \(x\) 的最终态为
\(\Omega_x=-w_x|-\rangle/D_i\)。记 \(O_x\) 为该标记的变号反射。计算其原像，
\[
 O_x\Omega_x=
     \frac{2D_i}{\sqrt{n_i}} E_i|-\rangle+
               (2D_i-1/D_i)w_x|-\rangle .                         \tag{11}
\]
式 (10) 的各 \(M'_i/(2D_i)\) 构成标准正交组。将其分别映到 \(E_i|-\rangle\)，同时给各块内零和方向乘负号。由 \(F_i-c=2D_i-1/D_i\)，这把全部标记态映到式 (11)，也覆盖块长为二时块内系数为零的情形。

空态在该正交组上的系数是 \(\langle M'_i,N'\rangle/(2D_i)\)。由 Bessel 不等式，这些系数的平方和至多一。保持这些系数，余量放到额外的闲置单位方向，就完成了包含空态的同一个等距映射，继而扩成酉操作。末次查询使标记态变为 \(\Omega_x\)，空态不变。各块的输出空间彼此正交，空态也与这些空间正交，所以一次测量即可零错误报告答案。整个构造只需解决式 (9)。

## 3. 对称选取及其精确判据

先指定 \(FX\) 为对称矩阵。式 (9) 的第二个条件唯一给出
\[
       X=\tfrac12 F^{-1}(G+F^2-4D^2)
        =\operatorname{diag}(Y_i)+C\,\operatorname{diag}(b_i)uu^* .
\]
这里用了 \((F_i-c)^2-4D_i^2=-L_i\)。因 \(L_i\ge2\) 且
\[
 \begin{aligned}
 Q_i&=L_i b_i^2(4cF_i-L_i),\\
 4cF_i-L_i&=(2c-1/D_i)(2c+4D_i-1/D_i),
 \end{aligned}
\]
在 \(2cD_i>1\) 时 \(Q_i>0\)，并有 \(b_i^2/Q_i=1/H_0(c,e_i)\)。

令 \(H=G-X^*X\)。当 \(u^*y=0\) 时，\(y^*Hy=\sum_i Q_i y_i^2\)。检验其余向量可以用齐次性归一为 \(u^*y=1\)。直接配方得
\[
 y^*Hy=\sum_i Q_i
       \left(y_i-\frac{C Y_i b_i u_i}{Q_i}\right)^2
       +C-C^2c^2\left\langle\frac{b_i^2}{Q_i}\right\rangle .
\]
在该仿射超平面上，平方和最小值恰为
\((1-C\langle Y_i b_i/Q_i\rangle)^2/\langle 1/Q_i\rangle\)，由带权柯西不等式得到，偏移向量与 \((u_i/Q_i)_i\) 成比例时取等。故 \(H\succeq0\) 当且仅当式 (3) 成立。

## 4. 放开反对称部分后的精确判据

### 4.1. 凸分离只需检验秩一方向

写 \(W=(G+F^2-4D^2)/2\)，\(\operatorname{sym}(M)=(M+M^*)/2\)。令 \(X=JG^{1/2}\)，其中平方根取正定平方根。式 (9) 等价于
\[
               \|J\|_{\rm op}\le1,\qquad
               \operatorname{sym}(FJG^{1/2})=W.
\]
左边单位球在线性映射下的像为紧凸中心对称集。按有限维凸分离，存在所需 \(J\) 当且仅当对所有实对称 \(Z\)，
\[
              |\operatorname{tr}(ZW)|
                      \le \|FZG^{1/2}\|_* .                         \tag{12}
\]
右边为奇异值之和。这是因为迹配对下目标函数为
\(\operatorname{tr}((FZG^{1/2})^*J)\)，奇异值分解后在算子范数单位球上的最大值恰为奇异值之和。

式 (12) 等价于只检验秩一的 \(Z=yy^*\)，即
\[
               |y^*Wy|\le \|Fy\|\ \|G^{1/2}y\| .                    \tag{13}
\]
必要性直接成立。证明充分性时先取可逆对称 \(Z\)，作实极分解
\(FZG^{1/2}=O V\)，其中 \(O\) 正交，\(V\) 正定。置 \(P_0=G^{1/2}F^{-1}O\)。因为 \(P_0V=G^{1/2}ZG^{1/2}\) 对称，故
\(V^{-1/2}P_0 V^{1/2}=V^{-1/2}(P_0 V)V^{-1/2}\) 对称。取其标准正交特征基 \(w_j\)，特征值 \(\mu_j\)，置 \(v_j=V^{1/2}w_j,\ y_j=G^{-1/2}v_j\)。于是
\[
 V=\sum_j v_j v_j^*,\qquad P_0v_j=\mu_j v_j,\qquad
 Z=\sum_j\mu_j y_j y_j^*,\qquad O v_j=\mu_j F y_j .
\]
所以用式 (13) 逐项相加得到
\[
 |\operatorname{tr}(ZW)|\le
 \sum_j|\mu_j|\,\|F y_j\|\,\|G^{1/2}y_j\|
 =\sum_j\|v_j\|^2=\operatorname{tr} V=\|FZG^{1/2}\|_* .
\]
任意实对称 \(Z\) 均为可逆实对称矩阵的极限，由连续性得式 (12)。

### 4.2. 化成单变量不等式

式 (13) 等价于三个长度 \(\|G^{1/2}y\|,\ \|Fy\|,\ 2\|Dy\|\) 满足三角不等式，允许退化三角形。这是把
\[
  \big(\|G^{1/2}y\|-\|Fy\|\big)^2
        \le 4\|Dy\|^2\le
  \big(\|G^{1/2}y\|+\|Fy\|\big)^2
\]
展开所得。由 \(C>0\) 有 \(\|G^{1/2}y\|\ge c\|y\|\)。当 \(2cD_i\ge1\) 时，对各 \(i\) 有
\[
                  F_i\le c+2D_i,\qquad 2D_i\le c+F_i .
\]
因此以 \(\|Fy\|\)、\(2\|Dy\|\) 为左边的两条三角不等式由逐项比较和欧氏范数的三角不等式自动满足。

剩下一条为 \(\|G^{1/2}y\|\le\|Fy\|+2\|Dy\|\)。利用非负数 \(a,b'\) 的恒等式
\((a+b')^2=\inf_{0<s<1}(a^2/s+(b')^2/(1-s))\)，它对所有 \(y\) 成立当且仅当
\[
                   G\preceq F^2/s+4D^2/(1-s),\qquad 0<s<1.
\]
减去 \(c^2 I\) 后右端正定，因为 \(F_i\ge c>0,\ D_i>0\)。左端成为 \(Cuu^*\)。将右端的逆平方根分别乘到两侧，秩一矩阵的唯一非零特征值须至多为一，恰好给出式 (2)。在 \(s=0,1\) 时函数 \(B\) 连续取零，原分母分别为 \(F_i^2,4D_i^2\)。这证明了定理一。

## 5. 对全部短块统一的加权展开

设 \(R=Kt\to0\)，允许各 \(e_i\) 在整个 \((0,1/2]\) 取值。先固定任意常数 \(M>0\)，记 \(z=\widehat\Delta/h\)。以下在 \(0\le z\le MR\) 内所有误差对块数和分拆一致，常数可以依赖 \(M\)。此处可以先把式 (1) 当作实数表达式展开，实际选角时再检查 \(\widehat\Delta\le\Delta\)。

利用 \(P=\sin(4b-hz)/h\)、\(\sin(4b)=4hg(1-2t)\) 及式 (6)，有
\[
 \begin{aligned}
 P&=4-10t-z+O(R^2),\qquad c=1-\tfrac{15}2t+O(R^2),\\
 C&=15-65t-8z+O(R^2),\qquad Cc^2=15-290t-8z+O(R^2).                \tag{14}
 \end{aligned}
\]
例如第一式由 \(\cos(4b)=1+O(t)\)、\(\sin(hz)/h=z+O(tz^3)\) 得到。充分小的 \(R\) 保证 \(2cD_i>1\) 且有一致正余量。以下所有关于 \((c,e)\) 的光滑函数只需在 \(c=1\) 的固定小闭邻域、\(0\le e\le1/2\) 上考虑。式 (2) 的分母在额外的 \(0\le s\le1\) 上也有一致正下界，由正性和紧性即得。

### 5.1. 处理两个判据中的修正项

对光滑标量函数 \(U(c,e)\)，由 \(\sum_i r_i e_i=R\) 和 \(c=1+O(t)\) 有
\[
               \sum_i r_i U(c,e_i)=U(1,0)+O(R).
\]
对式 (3) 取 \(U=Y_i b_i/Q_i\)，在 \(c=1,e_i=0\) 时 \(Y_i=b_i=1/4,\ Q_i=15/16\)，故 \(U=1/15\)。由式 (14)，式 (3) 中被减去的一项是 \(O(R^2)\)。于是
\[
                 \mathcal R_0=Cc^2\sum_i\frac{r_i}{H_0(c,e_i)}
                                           +O(R^2).                 \tag{15}
\]

对式 (2)，记 \(J(s)=\sum_i r_i B(c,e_i,s)\)。上面的光滑估计对函数本身及其关于 \(s\) 的一阶导数都适用，故
\[
        \|J-J_0\|_{C^1[0,1]}=O(R),\qquad
        J_0(s)=B(1,0,s)=\frac{s(1-s)}{4-s(1-s)} .
\]
存在绝对常数 \(c_0>0\) 使
\(J_0(1/2)-J_0(s)\ge c_0(s-1/2)^2\)，由 \(s(1-s)=1/4-(s-1/2)^2\) 可见。因此
\[
 J(s)-J(1/2)\le -c_0(s-1/2)^2+O(R)|s-1/2|\le O(R^2).
\]
最大值与中点值之差为 \(O(R^2)\)，所有最大值点距中点为 \(O(R)\)。又 \(B(c,e,1/2)=1/H_1(c,e)\)，故
\[
                 \mathcal R_1=C\sum_i\frac{r_i}{H_1(c,e_i)}
                                           +O(R^2).                 \tag{16}
\]

### 5.2. 保留每种块长的代价

计算得到
\[
 \begin{array}{c|ccc}
 j&H_j(1,0)&\partial_c H_j(1,0)&\partial_e H_j(1,0)\\ \hline
 0&15&36&-20\\
 1&15&6&-20
 \end{array}
\]
记 \(a_0=36,\ a_1=6\)。对 \(1/H_j\) 只按 \(c\) 在 \(c=1\) 处展开。偏导 \(\partial_c(1/H_j)(1,e_i)\) 的加权平均为 \(-a_j/225+O(R)\)。因 \(t\le R\)，得到
\[
 \begin{aligned}
 \sum_i\frac{r_i}{H_j(c,e_i)}
 &=\sum_i\frac{r_i}{H_j(1,e_i)}
       -(c-1)\frac{a_j}{225}+O(R^2)\\
 &=\frac1{15}+\frac{8t}{225}\sum_i\phi_j(e_i)
             +\frac{15a_j}{450}t+O(R^2).
 \end{aligned}                                                      \tag{17}
\]
第二步用 \(r_i e_i=t\)，逐块保留 \(H_j(1,e_i)\) 的真实值。将式 (14)、(17) 分别代入式 (15)、(16)，两种判据给出相同形式，
\[
 \boxed{\quad
 \mathcal R_j=1+\frac8{15}
       \left[t\left(\sum_i\phi_j(e_i)-\frac52\right)-z\right]
            +O(R^2),\qquad j=0,1 .
 \quad}                                                              \tag{18}
\]
例如式 (15) 中来自 \(c-1\) 的一阶贡献是 \(270t/15\)，抵消 \(Cc^2\) 中的 \(-290t/15\) 至 \(-20t/15\)。式 (16) 中相应两项为 \(45t/15\) 和 \(-65t/15\)，相加也为 \(-20t/15\)。式 (18) 对式 (3) 只保留第一项的简单充分条件同样成立。

### 5.3. 选角及平均误差

两条 \(\phi_j\) 在零点连续延拓后光滑且有界，零点值均为 \(5/2\)。置 \(\rho=(1-2e)/\sqrt{1-e}\)，则
\[
 H_1(1,e)-H_0(1,e)=(1+2\rho-L(e))^2\ge0.
\]
故 \(\phi_1\le\phi_0\)。写 \(D=\sqrt{1-e}\)，有
\(1-\rho=e(2+1/D)/(1+D)\ge3e/2\)。因 \(F(1,e)=1+\rho\)，
\[
 H_1(1,e)\le15-20e+\tfrac92 e^2,\qquad
 (15-20e+\tfrac92 e^2)(15+20e)\le225
                 \quad(0\le e\le1/2).
\]
这给出 \(\phi_1\ge5/2\)。将 \(e=1/2\) 代入，\(H_0(1,1/2)=4,\ H_1(1,1/2)=5\)，给出定理二中两种长度为二的权重。

取 \(M>1+\max_{j,e}\phi_j(e)\)。设式 (18) 在 \(0\le z\le MR\) 中的误差绝对值至多为 \(C_1R^2\)。先取 \(M_0>15C_1/8\)，再令 \(R_0\) 足够小，使 \(M_0R_0\le1\) 且以上各一致估计成立。对任一 \(j\) 选
\[
                  z=t\left(\sum_i\phi_j(e_i)-\frac52\right)+M_0R^2.
\]
因 \(K\ge2\) 及上述权重界，\(0<z\le MR\)。式 (4) 保证 \(\widehat\Delta=hz\le\Delta\)，所以首轮补角可执行。由式 (18) 有 \(\mathcal R_j<1\)，定理二得证。此处仅要求所选的 \(z\) 位于展开范围，实际余量 \(\Delta\) 可以更大。

最后 \(\phi_j(e)=5/2+O(e)\) 在整个 \([0,1/2]\) 上一致成立。用算术平均与调和平均的关系得 \(R=K/S\le\bar e\)。故式 (4) 右侧为
\[
       \tfrac52(K-1)t+O(Kt\bar e+R^2)
              =\big(\tfrac52+O(\bar e)\big)(K-1)t .
\]
这证明式 (5)。若有单点块，\(D_i=0\)，式 (11) 中指定的目标态不存在，这类分拆不在本构造内。
