# 固定查询次数下的分块搜索精确值

2026 年 12 月 29 日。RuoyuLiu，本地研究稿，待独立复核。对应[有限规模计划](plan-finite.md)。

给定块数 \(K\ge3\)、块长 \(b\ge2\) 和路径上的查询上限 \(T\)，本文给出一般位查询算法的最优成功率公式。只需若干次标量比较和最多一次根式求值来选择切换步骤。前段用全局查询，中间至多一次查询只激活部分块间分量，后段用局部查询。下文从一般算法的逐步约束出发，给出与这一构造取等的对偶证书。

**文献定位。** 采用 [Moenius v1.2，第 2、6 节](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=5)的三层质量、一般算法的约化和最优读出。该文命题 2.2(c) 已用逐步矩阵不等式作对偶证书。[第 7 节，第 25–28 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=25)的定理 7.6 已引入中间部分查询，定理 7.8 用逐例证书判定多组精确深度，猜想 7.9 提出三段安排对零误差最优，第 8 节问题 3 询问更多块的有限规模有界错误。下文针对每个整数预算直接证明成功率公式，含首次达到零误差的判定。若以连续插值定义末段命中时刻，还要另行核对允许的插值及取整条件。我们不据此声称解决该文的二阶渐近猜想或取得文献优先权。单步反射和读出也见[本地推导](readout.md)。

## 1. 公式

模型、查询上限、允许的工作空间和测量同[读出证明](readout.md)。最优均匀平均成功率与最优最坏输入成功率相等，记为 \(P_T\)。定义
\[
 N=Kb,\quad j=K-1,\quad l=N-K,\quad
 \omega=\arcsin(1/\sqrt N),\quad
 \delta=2\arcsin(1/\sqrt b),\quad
 c=(K-2)/K,\quad \phi_c=\arccos\frac{c}{1+c}.
\]
为简化反射，本文用坐标 \(x=(p,s,z)\)，三层质量分别为 \(p^2,j s^2,l z^2\)。与 Senge 坐标的关系为 \(r=\sqrt l\,z\)。允许在构造中使用带符号坐标，实际范数取其绝对值。

记全局查询 \(k\) 次后的坐标为
\[
 \Gamma_k=(p_k,s_k,s_k),\qquad
 p_k=\cos(2k\omega),\qquad s_k=\frac{\sin(2k\omega)}{\sqrt{N-1}}.
\]
定义剩余 \(n\) 次局部查询的系数
\[
 A_n=c+(1-c)\cos(n\delta),\qquad
 g_n=(1+c)\cos(n\delta)-c,\qquad
 D_n=2\sqrt{l/K}\,\sin(n\delta).
\]
若 \(n\delta<\phi_c\)，则 \(A_n,g_n>0,\ D_n\ge0\)。

**定理。** 零次查询有 \(P_0=1/K\)。令 \(M=\lceil\pi/(4\omega)-1/2\rceil\)。若 \(T\ge M\)，有 \(P_T=1\)。其余情形 \(1\le T<M\) 按下述规则计算 \(V\)，则
\[
 \boxed{\displaystyle P_T=1-\frac jK [V]_+^2,\qquad [V]_+=\max(V,0).} \tag{1}
\]

从 \(m=1,\ldots,T\) 中选第一个满足以下两项的整数，其中 \(n=T-m\)。
\[
 n\delta<\phi_c,\qquad
 \Lambda_{m,n}:=g_n(p_m+l s_m)-j s_m(D_n-A_n)\ge0. \tag{2}
\]
当 \(m=T\) 时必满足。再置
\[
 J_{m,n}=j s_m(A_n+D_n)-g_n(l s_m-p_m).
\]

- 若 \(m=1\) 或 \(J_{m,n}\ge0\)，取 \(m\) 次全局后接 \(n\) 次局部。令
\[
 V=A_n p_m-(g_n+D_n)s_m. \tag{3}
\]
- 若 \(m>1\) 且 \(J_{m,n}<0\)，取 \(m-1\) 次全局、一次部分查询、\(n\) 次局部。以 \(p=p_{m-1},\ s=s_{m-1}\)，计算
\[
 H=p+l s,\quad h=\frac{H}{1+l},\quad
 \alpha=\frac{1+l}{j},\quad
 B=s^2+\frac{H^2}{j(1+l)},\quad W=A_n+D_n .
\]
\[
 t=h+W\sqrt{\frac B{\alpha(W^2+\alpha g_n^2)}},\qquad
 \kappa=\frac{Nt/2-H}{j s}\in(-1,1).
 \tag{4}
\]
该步只查询第二层质量的 \(\kappa^2\) 部分，符号由 \(\kappa\) 决定。其余两层全部参与。令
\[
 \boxed{\displaystyle
 V=A_n p+D_n s-W h-\sqrt{B\left(g_n^2+W^2/\alpha\right)} .
 } \tag{5}
\]

对 \(1/K<P\le1\)，首次达到 \(P_T\ge P\) 的整数就是所求查询数，因闲置查询使 \(P_T\) 非减，可以在 \([0,M]\) 内二分。下面说明如何省去对 \(m\) 的逐个扫描。

### 只需两个相邻局部步数，最优值的代数次数至多为二

令
\[
 n_0=\lceil\phi_c/\delta\rceil-1,\qquad
 n_*=\min(T-1,n_0),\qquad m_*=T-n_* .
\]
在式 (2) 中只须先检验 \((m_*,n_*)\)。若通过就选该项，否则必有 \(n_*\ge1\)，直接选 \((m_*+1,n_*-1)\)。后一种情形必使用部分查询。

证明如下。当 \((n+1)\delta\le\phi_c\) 时，记 \(W_n^*=A_n+g_n+D_n\)，由下文 (10) 得 \(g_n\ge 2j W_n^*/N\)。因 \(l\ge N/2\)，
\[
 \Lambda_{m,n}\ge j s_m[W_n^*-(D_n-A_n)]>0.
\]
同时当 \(m>1\) 时，
\[
 J_{m,n}=j s_m W_n^*-g_n((N-1)s_m-p_m)<0 ,
\]
因为 \(p_m/s_m=\sqrt{N-1}\cot(2m\omega)<p_1/s_1=(N-2)/2\)。所有 \(n>n_*\) 在给定下标范围内都不合角度条件，而 \(n=n_*-1\) 若非负便满足以上两个严格不等式，证毕。

这些选择都可用有理数精确判断。全局坐标满足
\[
 \binom{p_{k+1}}{s_{k+1}}=
 \frac1N\begin{pmatrix}N-2&-2(N-1)\\2&N-2\end{pmatrix}
 \binom{p_k}{s_k}.
\]
局部系数使用 (10) 的有理递推。\(M\) 是 \(p_k\le s_k\) 首次成立的正整数，\(n_0+1\) 是 \(g_n\le0\) 首次成立的正整数。两者分别可在 \([0,\lceil\sqrt N\rceil]\)、\([0,\lceil\sqrt b\rceil]\) 内二分。对整数 \(d\ge2\)，由 \(\lceil\sqrt d\rceil\le\sqrt{2d}\) 及 \(\arcsin\) 的凸性有
\[
 2\le 2\lceil\sqrt d\rceil\arcsin(1/\sqrt d)\le\pi .
\]
这里用到 \(0\le x\le1/\sqrt2\) 时 \(\arcsin x\le\pi x/(2\sqrt2)\)。故二分范围含首次越界，且不会进入下一周期。定长矩阵用重复平方法求幂即可。式 (3) 为有理数，式 (5) 为有理数减去一个非负有理数的平方根。因此 \(P_T\) 总是有理数或二次代数数。当目标概率也为有理数时，符号判定和必要的平方比较均可用有理运算完成。这是对代数次数的结论，分子分母的位长仍可随查询次数增长。

### 两次和三次查询

若 \(T\ge M\) 直接取 \(1\)。否则定义
\[
 B_{k,n}=A_n p_k-(g_n+D_n)s_k,\qquad
 F_{k,n}=\text{式 (5) 在 }(p,s)=(p_k,s_k)\text{ 的值}.
\]
记 \(C_{k,n}\) 表示式 (2) 两条件均成立，\(R_{k,n}=B_{k,n}\) 当 \(J_{k,n}\ge0\)，否则 \(R_{k,n}=F_{k-1,n}\)。代入式 (1) 的 \(V\) 分别是
\[
 V_2=
 \begin{cases}
 B_{1,1},&C_{1,1},\\
 R_{2,0},&\text{其余情况},
 \end{cases}
 \qquad
 V_3=
 \begin{cases}
 B_{1,2},&C_{1,2},\\
 R_{2,1},&\text{前项未取且 }C_{2,1},\\
 R_{3,0},&\text{其余情况}.
 \end{cases}
\]
这里只出现固定次数的四则运算、开方和比较。初始正余弦为
\(\cos(2\omega)=1-2/N,\ \sin(2\omega)=2\sqrt{N-1}/N,\ \cos\delta=1-2/b,\ \sin\delta=2\sqrt{b-1}/b\)，而 \(n\le2\) 时 \(n\delta\le\pi\)，可直接比较余弦。

例如 \(K=4,\ b=3,\ T=2\) 时，\(\delta=\phi_c\)，故 \(m=2,n=0\)。有 \(p_1=5/6,\ s_1=1/6,\ p_2=7/18,\ s_2=5/18\)，得到 \(J_{2,0}=-1\)。部分查询取 \(\kappa=1/9,\ t=10/27\)，终点为 \((25/54,7/18,11/54)\)，所以
\[
 V=\frac{2}{27},\qquad P_2=\frac{242}{243}.
\]
全局两次和局部两次在这个例子均给出 \(V=1/9\)，最优读出后成功率为 \(107/108\)。直接把中间一步限定为这两种极端操作会损失成功率。

## 2. 一步可达性与匹配证书

记 \(w=(1,j,l)\)，\(\langle x,y\rangle_w=\sum_i w_i x_i y_i\)。对三个非负分量 \(x\) 的任意单步，存在实向量 \(u\) 满足 \(|u_i|\le x_i\)，令
\[
 t=\frac2N\sum_i w_i u_i,\qquad
 x_i'^2=x_i^2-u_i^2+(u_i-t)^2. \tag{6}
\]
反之任一这样的步都可实现。这是[单步刻画](readout.md)定理 3 的重标度，把该文 \(A_i\) 除以 \(\sqrt{w_i}\) 即得到 \(u_i\)。固定 \(u_i\) 的符号由已知子空间上的相位实现，剩余质量闲置。

对任一实三元组 \(d\)，令 \(Q_d(x)=\sum_i w_i d_i x_i^2\)。给定一步候选 \(x\mapsto x'\) 及前后两个向量 \(d^-,d^+\)，设 \(t>0\)。若存在实数 \(\rho\)，使
\[
 \begin{split}
 k_i&=d_i^+-d_i^-\ge0,\qquad
 k_i u_i=t(d_i^+-\rho),\\
 \rho&=-\frac2{Nt}\sum_i w_i d_i^+(u_i-t),\qquad
 k_i(x_i^2-u_i^2)=0,
 \end{split} \tag{7}
\]
则所有可行步 \(y\mapsto y'\) 都有 \(Q_{d^+}(y')\ge Q_{d^-}(y)\)，候选步取等。确实，对另一可行步用 \(v,\tau\) 表示式 (6) 的查询向量和位移。直接展开得
\[
 Q_{d^+}(y')-Q_{d^-}(y)
 =\sum_i w_i k_i
 \left[y_i^2-v_i^2+\left(v_i-\frac{\tau}{t}u_i\right)^2\right].
 \tag{8}
\]
这里 \(\sum_i w_i k_i u_i^2/t^2=\sum_i w_i(d_i^+-\rho)\) 来自 (7) 的两条等式。这是逐步对偶矩阵的平方和分解，后续只须检查符号。

当候选终点 \(x_f=(p_f,s_f,z_f)\) 有 \(p_f>s_f>0\)，令
\[
 d^f=(1/p_f,-1/(j s_f),0),\qquad V=p_f-s_f .
\]
任意终点 \(y\) 都满足
\[
 (y_1-y_2)^2\ge V Q_{d^f}(y),
\]
因为差为 \((\sqrt{s_f/p_f}\,y_1-\sqrt{p_f/s_f}\,y_2)^2\)。若从末步向前逐步建立式 (8)，并证明第一步也取等，则任意算法都有 \(Q_{d^f}(y)\ge Q_{d^f}(x_f)=V\)，从而错误率至少为 \(j V^2/K\)。另一方面，候选态族按[最优读出](readout.md)达到这一界。

若候选终点为带符号坐标且 \(p_f-s_f\le0,\ p_f+s_f>0\)，则 \(p_f^2\le s_f^2\)。将整个算法与闲置算法相干混合，执行前者的权重取 \(1/(1+s_f^2-p_f^2)\)，可达到两者质量归一化后相等的终点 \(p=s\)，故零误差可达。这时无需对偶证书。

## 3. 构造与切换规则

所有坐标变化都由式 (6) 给出。用 \(u=(p,s,z)\) 作全局查询，输出取 \((p-t,t-s,t-z)\)。这使 \(\Gamma_k\) 变成 \(\Gamma_{k+1}\)，可由角度相加验证。若 \(T\ge M\)，在 \(M\) 次全局后有 \(2M\omega\in[\pi/2-\omega,\pi/2+\omega)\)，故 \(-s_M<p_M\le s_M\)，混合后可精确成功。以下只考虑 \(T<M\)，于是所有前缀 \(1\le k\le T\) 都有 \(p_k>s_k>0\)。

局部查询用 \(u=(p,-s,z)\)，输出取
\[
 (p',s',z')=(p-t,s+t,t-z),\qquad
 t=\frac2N(p-j s+l z).
\]
\(p+s\) 保持不变，\((p-j s,\sqrt{Kl}\,z)\) 旋转 \(\delta\)，方向使第二分量的导数为第一分量。故再做 \(n\) 个局部查询的末端差恰为
\[
 U_n(p,s,z)=A_n p-g_n s-D_n z. \tag{9}
\]
特别地 \(A_0=g_0=1,\ D_0=0\)。记 \(W_n^*=A_n+g_n+D_n\)，则
\[
 A_{n+1}=A_n-\frac2N W_n^*,\quad
 g_{n+1}=g_n-\frac{2j}N W_n^*,\quad
 D_{n+1}=-D_n+\frac{2l}N W_n^*,\quad
 D_{n+1}-A_{n+1}-g_{n+1}=W_n^* . \tag{10}
\]

现在证明选择部分查询的情形确有内点极值。固定 \(m>1,n=T-m\)，从 \(\Gamma_{m-1}=(p,s,s)\) 出发，用 \(u=(p,\kappa s,s)\)。设此步输出为 \((P,S,Z)\)，则
\[
 t_-=\frac{2(H-j s)}N\le t\le\frac{2(H+j s)}N=t_+,\qquad
 P=p-t,\quad S=\sqrt{B-\alpha(t-h)^2},\quad Z=t-s. \tag{11}
\]
两端分别对应 \(\kappa=-1,1\)，有 \(S(t_-)=s+t_->0\) 和 \(S(t_+)=s_m>0\)。所以整段 \(S>0\)。用 \(A=A_n,\ g=g_n,\ D=D_n\) 缩写，有
\[
 U_n=A p+D s-(A+D)t-g S,\qquad
 \frac{dU_n}{dt}
 =\frac{g(l Z-P)-j S(A+D)}{j S}. \tag{12}
\]
\(g>0\)，故 \(U_n\) 严格凸。导数分子在 \(t_+\) 等于 \(-J_{m,n}\)，在 \(t_-\) 等于 \(\Lambda_{m-1,n+1}\)，后一式由 (10) 代入得出。

因 \(m\) 为首个通过 (2) 的下标，左端导数必负。若上一项因角度未通过，则 \(\phi_c\le(n+1)\delta<\pi\)，有 \(g_{n+1}\le0\)。此时仍有
\[
 \Lambda_{m-1,n+1}
 =g_{n+1}(H-j s)-j s W_n^*<0,
\]
其中 \(H-j s>0\)。故 \(J_{m,n}<0\) 时确有唯一内点极小，解导数为零得 (4)、(5)。\(J_{m,n}\ge0\) 时右端点即为这一段的极小。这里尚未限制一般算法的结构，以上仅用于构造候选。

纯全局前缀后的局部段起点显然有 \(P+S>0\)。内点步后 \(S\ge t-s\)，故 \(P+S\ge p-s>0\)。由于后续局部段保持该和，\(V\le0\) 时均可如第 2 节所述达到零误差。以下假设 \(V>0\)。

## 4. 局部后缀的证书

写局部段起点为 \((P,S,Z)\)。若 \(n=0\)，直接使用终端向量。若 \(n\ge1\)，有 \(S,Z>0\)，并且
\[
 g_n(P+l Z)\ \ge\ j S(D_n-A_n). \tag{13}
\]
纯前缀情形这就是 (2)。内点情形由 (12) 得 \(g_n(l Z-P)=j S(A_n+D_n)\)，且 \(P=p-t\ge p-t_+=p_m>0\)，因此 \(Z>0\) 且 (13) 成立。

**先核对全段坐标和位移的符号。** 记 \(x\in[0,n\delta]\) 为从局部段起点起算的角度，连续旋转只用于证明三角不等式。由第 3 节的旋转，
\[
 z(x)=Z\cos x+\frac{P-j S}{\sqrt{Kl}}\sin x,\qquad
 s'(x)=\sqrt{l/K}\,z(x),\qquad p(x)+s(x)=P+S .
\]
令 \(F=\sqrt{l/K}\tan(n\delta)\)。因 \(0<\delta\le n\delta<\phi_c<\pi/2\)，必有 \(b>2\)，故 \(F\ge 2(b-1)/(b-2)>1\)。又 \(D_n=(A_n+g_n)F\)。由 (13)，
\[
 l Z+F(P-j S)\ \ge\ (F-1)(P+j S A_n/g_n)>0.
\]
这给出 \(z(n\delta)>0\)。由于 \(z(x)/\cos x\) 对 \(\tan x\) 为仿射函数，全段 \(z(x)>0\)。于是 \(s(x)\) 严格增加，每步位移 \(t>0\)，而 \(p(x)\) 递减。由 \(V>0\) 得末端 \(p_f>s_f>0\)，从而全段 \(p(x)>0\)。

**向后递推。** 当还剩 \(r\) 个局部查询，当前坐标记为 \((p,s,z)\)，取
\[
 d=\left(\frac{A_r}p,\ -\frac{g_r}{j s},\ -\frac{D_r}{l z}\right). \tag{14}
\]
在 \(r=0\) 时这就是 \(d^f\)。取 \(d^-,d^+\) 分别为当前和下一时刻的 (14)。由 (10) 及 \(u=(p,-s,z)\)，逐分量有
\[
 d_i^- u_i=d_i^+(u_i-t)+t\rho,\qquad
 \rho=-\frac{2W_{r-1}^*}{Nt}.
\]
这给出式 (7) 的等式部分。只须验证 \(d_i^+\ge d_i^-\)。

第一分量由 \(p\) 递减及 \(A_{r-1}\ge A_r>0\) 立即成立。第三分量由下列恒等式成立，其中 \(x=(n-r)\delta\)，\(z'=z(x+\delta)\)，\(z=z(x)\)。
\[
 D_r z'-D_{r-1}z
 =2\sqrt{l/K}\,\sin\delta\, z(n\delta)>0.
\]
第二分量的条件为
\[
 g_r s(x+\delta)-g_{r-1}s(x)\ge0. \tag{15}
\]
在 \(x=0\) 时，用 \(s(\delta)-s(0)=2(P-j S+l Z)/N\) 和 (10) 即得左端等于
\(2[g_n(P+l Z)-j S(D_n-A_n)]/N\)，由 (13) 成立。

为向后续每步推广，写 \(G(x)=(1+c)\cos(n\delta-x)-c\)，有 \(G''+G=-c\) 和 \(s''+s=(P+S)/K\)。令
\[
 H(x)=G(x)s(x+\delta)-G(x+\delta)s(x).
\]
对所有使 \(x-\delta,x,x+\delta\) 均在局部段内的格点，三角加法给出
\[
 H(x)-H(x-\delta)
 =2(1-\cos\delta)
 \left[G(x)\frac{P+S}{K}+c\,s(x)\right]>0.
\]
故 (15) 一直成立，式 (7) 得证。这样只用局部第一步的测试就认证了整个后缀。

## 5. 部分查询的证书

若采用 (4)，仍用第 3 节中 \((p,s,s)\) 和 \((P,S,Z)\) 表示部分查询的前后坐标。置
\[
 \lambda=\frac{g_n}{j S}>0,\qquad
 \lambda(l Z-P)=A_n+D_n.
\]
后式是 (12) 的驻点条件。由 (14) 知
\(d^+=(A_n/P,-\lambda,-D_n/(l Z))\)。在部分查询前取
\[
 d^-=\left(\frac{A_n-\lambda t}p,\ -\lambda,\
                \frac{D_n/l-\lambda t}s\right),\quad
 \rho=-\lambda .
\]
由 \(u=(p,\kappa s,s)\) 与驻点条件，可直接验证式 (7) 的等式。特别地，第二分量允许保留未查询质量，因其前后乘子相等。第一分量满足 \(d_1^+>d_1^-\)。第三分量满足
\[
 \lambda Z-D_n/l=(A_n+\lambda P)/l>0,
 \qquad d_3^+-d_3^-=\frac t s\left(\lambda-\frac{D_n}{l Z}\right)>0.
\]
故部分查询也有取等证书。

## 6. 全局前缀的证书

令 \(h\) 为完整全局步数。在式 (3) 的情形 \(h=m\)，在式 (4) 的情形 \(h=m-1\)，两者均有 \(h\ge1\)。现在已知 \(\Gamma_h\) 处的乘子 \(d^h\)。对第 \(k\) 次全局查询后 \(1\le k\le h\) 的乘子定义
\[
 a_k=p_k d_1^k,\qquad
 L_k=-s_k(j d_2^k+l d_3^k),\qquad
 E_k=s_k(d_2^k-d_3^k).
\]
候选路径取等给出 \(a_h p_h-L_h s_h=V>0\)。下面用两个不变量把整个前缀的符号检查压缩到末端一次。

**前缀末端。** 简写 \(p=p_h,\ s=s_h,\ a=a_h,\ L=L_h,\ E=E_h\)，并定义
\[
 \sigma=(N-1)a s+L p .
\]
两种情形均有下列条件，若前缀只有一步则省去第二项。
\[
 L\ge0,\qquad l|E|\,((N-1)s-p)\le\sigma . \tag{16}
\]
先看部分查询前。由第 5 节有
\[
 lE=A_n+\lambda P>0,\quad
 a=lE-\lambda p,\qquad L=lE+\lambda(N-1)s .
\]
故 \(\sigma=lE((N-1)s+p)\)，满足 (16)。

纯全局前缀后直接接局部时，有
\[
 a=A_n,\qquad L=g_n+D_n,\qquad E=D_n/l-g_n/j .
\]
若 \(E\ge0\)，则
\[
 \sigma-l E((N-1)s-p)
 =\frac{N-1}{j}\Lambda_{m,n}+2l E p\ge0 .
\]
若 \(E<0\)，则
\[
 \sigma+l E((N-1)s-p)
 =\frac{N-1}{j}J_{m,n}.
\]
因此 \(m>1\) 时 (16) 成立。\(m=1\) 时前缀只有第一步，无需 (16) 的第二个条件，只需 \(L\ge0\)。这一例外也可从 \(J_{1,n}\) 的检验中略去。

**逐步递推。** 对 \(k=h-1,\ldots,1\)，从 \(d^{k+1}\) 向前构造 \(d^k\)。取
\[
 u=(p_k,s_k,s_k),\qquad
 t=s_k+s_{k+1}=\frac2N\big((N-1)s_{k+1}-p_{k+1}\big)>0 .
\]
反射后带符号的向量是 \((p_{k+1},-s_{k+1},-s_{k+1})\)。因此式 (7) 的等式指定
\[
 \rho=-\frac{2(a_{k+1}+L_{k+1})}{Nt},\qquad
 d_i^k u_i=d_i^{k+1}(u_i-t)+t\rho .
\]
这等价于
\[
 \begin{aligned}
 a_k&=(1-2/N)a_{k+1}-(2/N)L_{k+1},\\
 L_k&=(2(N-1)/N)a_{k+1}+(1-2/N)L_{k+1},\\
 E_k&=-E_{k+1}.
 \end{aligned} \tag{17}
\]
将 \(\Gamma_k\) 的三角公式代入，得
\[
 a_k p_k-L_k s_k=V,\qquad
 (N-1)a_k s_k+L_k p_k=\sigma,\qquad |E_k|=|E|.
\]
由 \(L_h\ge0\)、\(V>0\) 和 (17) 归纳有 \(L_k\ge0,\ a_k>0\)。于是 \(\rho<0<d_1^{k+1}\)。

式 (7) 余下的符号条件为 \(\min(d_2^{k+1},d_3^{k+1})\ge\rho\)。简写 \(a'=a_{k+1}, L'=L_{k+1}, E'=E_{k+1}, p'=p_{k+1},s'=s_{k+1}\)，两乘子中的较小者为
\[
 \frac{-L'-\max\{j E',-l E'\}}{(N-1)s'}.
\]
代入 \(\rho\) 并消去 \(L'\)，所需条件恰为
\[
 \max\{j E',-l E'\}\,((N-1)s'-p')\le\sigma .
\]
因为 \(l\ge j\)，且前缀上 \(s_k\) 递增、\(p_k\) 递减，(16) 保证每一步均成立。由此式 (8) 一直推至 \(\Gamma_1\)。

**第一步。** 从 \((1,0,0)\) 出发，任意第一步的三层质量都是原点质量与 \(\Gamma_1\) 质量的凸组合，见式 (6) 中 \(u=(\eta,0,0)\)，组合权重为 \(\eta^2\)。在 \(Q_{d^1}\) 下选择完整第一步使值最小，因为
\[
 d_1^1=a_1/p_1>0,\qquad
 \frac{j d_2^1+l d_3^1}{N-1}=-\frac{L_1}{(N-1)s_1}\le0 .
\]
这核对了从初态开始的所有查询。第 2 节的终点不等式遂给出所需的最优性，定理得证。

## 7. 边界与结论范围

若 \(K=2,\ b\ge2\)，由 [Moenius 定理 6.8](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=23) 有 \(P_T=1-\frac12\cos^2(\min\{T\delta,\pi/2\})\)。若 \(b=1\)，问题退化为完整搜索，\(P_T=\sin^2(\min\{(2T+1)\omega,\pi/2\})\)。后一式在 \(T<M\) 时由[角度估计](readout.md)的 \(p_T\ge\cos(2T\omega)\)、\(s_T=\sqrt{(1-p_T^2)/(K-1)}\) 和全局迭代得到，\(T\ge M\) 时按第 2 节相干调节即可。

完整全局一步从初态出发与完整局部一步给出相同三层质量。故当式 (2) 取 \(m=1\) 时，式 (3) 给出纯局部迭代的末态差，代入式 (1) 得到最优成功率，和[早段曲线](curve.md)一致。三段公式还包括局部步数为零、部分步退化为端点以及在最后一步越过精确读出线的情况。该实现借助位查询回答位的 \(|+\rangle\) 分支保留闲置质量，不把裸相位查询自动视为具有该能力。

## 8. 反解查询数，无需在预算上搜索

当 \(K,b\) 固定而 \(T\) 变化时，所有预算只需三种表达式。它们在整数轴上各占一个区间，允许某些区间为空。这里写出区间和各自的反函数，给出对所有 \(P\) 统一的取整公式。仍假定 \(K\ge3,b\ge2\)。

### 分界点

取第 1 节的 \(n_0\)，令 \(a=\sqrt{j/K}\)，用 \(A,g,D\) 表示 \(A_{n_0},g_{n_0},D_{n_0}\)。定义
\[
 H=\max(0,M-1-n_0),\qquad
 u_\Lambda=\frac{j(D-A)}g-l,\qquad
 u_J=l-\frac{j(A+D)}g .
\]
对实数 \(u\) 置
\[
 k(u)=\min\left(H,
 \left\lfloor\frac{\operatorname{atan2}(\sqrt{N-1},u)}{2\omega}\right\rfloor\right),
 \quad k_\Lambda=k(u_\Lambda),\quad k_J=k(u_J),\quad
 k_*=\min(k_\Lambda,\max(1,k_J)).
\]
\(\operatorname{atan2}(y,x)\) 是向量 \((x,y)\) 的辐角，\(y>0\) 时取 \((0,\pi)\)。在 \(n=n_0,\ m=T-n_0\) 时，\(\Lambda_{m,n}\ge0\)、\(J_{m,n}\ge0\) 分别等价于 \(p_m/s_m\ge u_\Lambda,\ p_m/s_m\ge u_J\)。该比值为 \(\sqrt{N-1}\cot(2m\omega)\)，在 \(m=1,\ldots,H\) 严格递减且为正。故 \(k_\Lambda,k_J\) 恰为相应通过的下标数。特别地，
\[
 u_\Lambda+u_J=-2j A/g<0 .
\]
两个测试至多有一个会在此范围失败。这给出三段划分。

| 预算范围 | 取等算法 |
|---|---|
| \(0\le T\le\min(n_0,M-1)\) | 全部局部查询 |
| \(n_0+1\le T\le n_0+k_*\) | 全局 \(T-n_0\) 步，局部 \(n_0\) 步 |
| \(n_0+k_*+1\le T\le M-1\) | 全局 \(T-n-1\) 步，一次部分查询，局部 \(n\) 步 |

第一段由第 1 节中 \((n+1)\delta\le\phi_c\) 的充分条件得到，\(T=0\) 直接成立。第二段中 \(m=1\) 时免去 \(J\) 的测试。第三段若非空，则 \(n\) 对全段恒定。若 \(k_\Lambda<H\)，取 \(n=n_0-1\)，因为 \(J\) 在所有下标均通过，而 \(\Lambda\) 从 \(m=k_\Lambda+1\) 起失败。此时 \(n_0\ge1\)。若 \(k_\Lambda=H\)，取 \(n=n_0\)，因为 \(\Lambda\) 一直通过而 \(J\) 在需要检查时失败。

### 末段的三角式

仅当第三段非空时，计算下列参数。以 \(A',g',D'\) 表示 \(A_n,g_n,D_n\)，令
\[
 \eta=\frac{l}{1+l},\qquad
 \xi=\frac{l A'-D'}{1+l},\qquad
 \zeta=\frac{(g')^2}j+\frac{(A'+D')^2}{1+l}.
\]
在式 (5) 中，令 \(v=p-s\) 为部分查询前的差，利用 \(p^2+(N-1)s^2=1\) 有
\(j B=1-\eta v^2\)，故
\[
 V=\xi v-\sqrt\zeta\sqrt{1-\eta v^2},\qquad
 \xi^2/\eta+\zeta=(A')^2+(g')^2/j+(D')^2/l=1/a^2 .
\]
最后的恒等式可直接代入三角式，也可由 (9) 的线性泛函在加权正交变换下保持对偶范数得到。令
\[
 \chi=\arccos(a\xi/\sqrt\eta),\qquad
 \gamma=\sqrt{\frac{l N}{(1+l)(N-1)}}<1 .
\]
则 \(h=T-n-1\) 次全局后的 \(v=\cos((2h+1)\omega)/\cos\omega\)，因此
\[
 a V=\cos\!\left(\chi+\arccos[\gamma\cos((2h+1)\omega)]\right).
 \tag{18}
\]
这条式子只用于第三段。实际构造的 \(\kappa\) 随预算变化，不能用同一个比例代替整个区间内的部分查询。

### 三个候选整数

记目标 \(1/K<P\le1,\ d=\sqrt{1-P},\ x=\arccos d\)。对整数区间 \([L,U]\)，定义 \(\mathcal C_{L,U}(y)=\max(L,\lceil y\rceil)\) 若该数不超过 \(U\)，否则为 \(+\infty\)。空区间的候选直接取 \(+\infty\)，不用计算相应角度。置
\[
 R=a\sqrt{A^2+\frac{(g+D)^2}{N-1}},\qquad
 \psi=\operatorname{atan2}\!\left(\frac{g+D}{\sqrt{N-1}},A\right),
 \qquad \operatorname{clip}(z)=\min(1,\max(-1,z)).
\]
则
\[
 \begin{aligned}
 T_1&=\mathcal C_{0,\min(n_0,M-1)}\left(
 \frac{\arccos(\operatorname{clip}((d/a-c)/(1-c)))}{\delta}\right),\\
 T_2&=\mathcal C_{n_0+1,n_0+k_*}\left(
 n_0+\frac{\arccos(\min(1,d/R))-\psi}{2\omega}\right),\\
 T_3&=\mathcal C_{n_0+k_*+1,M-1}\left(
 n+\frac12+\frac{\arccos(\min(1,\cos([x-\chi]_+)/\gamma))}{2\omega}\right).
 \end{aligned}
\]
\[
 \boxed{\displaystyle Q_K(b,P)=\min(M,T_1,T_2,T_3).} \tag{19}
\]
证明只需逐段解 \(a V\le d\)。第一段 \(V=c+(1-c)\cos(T\delta)\)，且 \(T\delta<\phi_c\)。若反余弦参数低于 \(-1\)，截到 \(-1\) 所给角度为 \(\pi\)，该候选仍被区间上端排除。第二段用式 (3) 得 \(aV=R\cos(2(T-n_0)\omega+\psi)\)，其角度在 \((0,\pi)\)。第三段用式 (18)。其内层角 \(\arccos[\gamma\cos((2h+1)\omega)]\) 在 \((0,\pi/2)\)，加上 \(\chi\in[0,\pi]\) 后即使超过 \(\pi\) 仍小于 \(3\pi/2\)，此时余弦非正。因此所需条件等价于内层角至少为 \([x-\chi]_+\)。因 \((2h+1)\omega\in(0,\pi/2)\)，继续反解即得第三式。预算 \(M\) 始终可行，所以 (19) 对零错误也成立。

式 (19) 是数学上的闭式取整表达，靠近整数边界时建议回到第 1 节的有理数和二次根式检验，以免把舍入误差计为一次查询。
