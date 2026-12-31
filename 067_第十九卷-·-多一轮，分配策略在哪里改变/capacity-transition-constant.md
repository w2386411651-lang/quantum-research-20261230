# 临界比例收敛的首项常数

RuoyuLiu，对应[联合过渡研究计划](plan-capacity-transition.md)第 3 项。本地研究稿，待独立复核。

## 1. 结论

沿用[纯集中临界定理](capacity-critical-pure.md)的符号。\(J=N+1\)，\(f_J\) 为长度 \(J\) 的纯集中链恰与连续平分末步平局的比例参数，\(f_\infty=\lim f_J\)。令 \(\alpha\) 为下式的小根，
\[
 (1-2f_\infty-f_\infty^2)(1+\alpha^2)=2(1+f_\infty^2)\alpha,\qquad
 \lambda=\alpha^2 .
\]
则
\[
 f_\infty-f_J\ \sim\ c_*\lambda^N,\qquad
 \boxed{0.15957053693172037031<c_*<0.15957053693172037032}.
\]
更精确地，将下列五行数字顺次拼成整数 \(A\)，每行 50 位，有
\[
                    A<10^{250}c_*<A+1.
\]

~~~text
15957053693172037031813690021542765446862531952323
90558209104263621249794406760626735684241109244603
58322125622806847713314487039883695110123966206161
99350403202525464350982362067486763961519101739641
22318208099066752574312381136040018210178506651356
~~~

以下三项也在 \(f=f_\infty\) 求值。\(U_N,V_N\) 指纯集中归一化解的末步输入和输出势。令 \(\Delta_N\) 为同一归一化根上，集中分配 \(E=(1,f)\) 减去连续平分 \(F=(H,H)\) 的单步势差，其中 \(H=(1+f)/2\)。则
\[
 U_\infty-U_N\sim C_U\lambda^N,\quad
 V_\infty-V_N\sim C_V\lambda^N,\quad
 \Delta_N(f_\infty)\sim C_G\lambda^N .
\]
下表每项的严格上界等于所列严格下界加 \(10^{-40}\)。\(\psi\) 是平分偏差平方的一阶系数，见第 4 节。

| 量 | 严格下界 |
|---|---:|
| \(\lambda\) | 0.2499106497451132191930475668633571208289 |
| \(C_U\) | 0.1659120065079454112445866282058064671626 |
| \(C_V\) | 0.0028145773471473057946334504762111566731 |
| \(C_G\) | 0.1231482134074448832759211280173054090410 |
| \(S_f=\Delta_\infty'(f_\infty)\) | 0.7717478162033103791213644125539612653428 |
| \(c_*=C_G/S_f\) | 0.1595705369317203703181369002154276544686 |
| \(\psi\) | 0.0052439345176554266149011174352645319146 |
| \(\psi/S_f\) | 0.0067948809281424086301735071427438504460 |

这些是首项系数的严格包围。它们没有给出某个具体有限 \(J\) 下余项的绝对界。这里也不涉及有限块数 \(K\) 的位移系数。

## 2. 从两端的乘积得到闭合公式

固定 \(f=f_\infty\)。采用[纯集中临界定理](capacity-critical-pure.md)的归一化函数 \(R(v,u),Q(v,u)\) 及偏导
\[
       B=-R_v=Q_u,\qquad P=R_u,\qquad M=-Q_v .
\]
令 \(g_1=0\)，由 \(R(v,g_{j+1}(v))=Q(g_{j+1}(v),g_j(g_{j+1}(v)))\) 定义 \(g_{j+1}\)，记固定点为 \(g\)。有 \(g_j\to g\) 在 \(C^1\) 下几何收敛，\(g'\) 为 Lipschitz 函数，\(g'(0)=\alpha\)，\(0\le g'\le s=0.56\)。令 \(U=U_\infty,\ V=V_\infty\)，\(x_0=U,\ x_{i+1}=g(x_i)\)，再定义
\[
 \mathcal H=\lim_{m\to\infty}\frac{x_m}{\alpha^m},\qquad
 \mathcal D=\lim_{m\to\infty}\prod_{i=0}^{m-1}\frac{g'(x_i)}{\alpha}.
\]
两个极限均为正。第 3 节还将给出明确尾界。用 \(B_\circ=B(0,0),\, M_\circ=M(0,0)\) 表示原点值，使用 \(B_i=B(x_i,x_{i+1})\) 表示轨道上的值。注意 \(B_0\) 与 \(B_\circ\) 有区别。

记 \(e_N(v)=g(v)-g_N(v)\)。由[纯集中临界定理](capacity-critical-pure.md)第 6 节式 (8)，
\[
   e_N(U)=x_N\prod_{i=0}^{N-2}h_{N-1-i}(x_i).
\]
其中 \(h_j\) 是对匹配等式取平均导数后得到的比值。该节已证，将乘积的每个因子除以 \(\alpha\) 后，其极限为
\[
 \prod_{i\ge0}\frac{h_\infty(x_i)}{\alpha}
       \ \prod_{j\ge1}\frac{h_j(0)}{\alpha}.
\]
两个乘积可以分别化简。首先，由 \(g\) 的隐导公式，
\[
 h_\infty(x_i)=
 \frac{B_{i+1}}{P_i+M_{i+1}-B_{i+1}g'(x_{i+1})}
 =\frac{B_{i+1}}{B_i}\,g'(x_i).
\]
因此第一个乘积为 \(B_\circ\mathcal D/B_0\)。其次，令 \(a_j=g_j'(0)\)。因 \(P_\circ=M_\circ\)，有
\[
 a_1=0,\qquad h_j(0)=a_{j+1}=\frac{B_\circ}{2M_\circ-B_\circ a_j}
 =\alpha\frac{1-\alpha^{2j}}{1-\alpha^{2j+2}} .
\]
最后一个等号由 \(\alpha+\alpha^{-1}=2M_\circ/B_\circ\) 归纳得到。第二个乘积故为 \(1-\alpha^2\)。于是
\[
 \lim_{N\to\infty}\frac{B_0e_N(U)}{\lambda^N}
       =\frac{B_\circ(1-\alpha^2)}{\alpha}\,\mathcal H\mathcal D
       =:L_* .                                                     \tag{1}
\]
这里 \(x_N\) 中有 \(N\) 个比值，而原来的乘积只有 \(N-1\) 个因子，故保留一个 \(1/\alpha\)。

用 \(\mathcal V(u,f)\) 表示由 \(Q(\mathcal V,u)=1-1/(4\mathcal V^2)\) 得到的末步输出势。令
\[
 \begin{aligned}
 F(u,f)&=R(\mathcal V(u,f),u)-Q(u,g(u;f)),\\
 G(v,u,f)&=\Phi_E(v,u;f)-\Phi_F(v,u;f),\\
 \eta&=\mathcal V_u,\qquad \tau=\mathcal V_f,\qquad
 b_G=-(G_u+\eta G_v),\qquad a_G=G_f+\tau G_v .
 \end{aligned}
\]
上述偏导在 \(U,V,f_\infty\) 处求值。以 \(g_N\) 替换 \(g\) 时，\(F(U,f_\infty)\) 从零变为 \(B_0 e_N(U)+o(e_N(U))\)。由 \(C^1\) 收敛及 \(F_U>0\)，各系数为
\[
 \boxed{\quad C_U=\frac{L_*}{F_U},\quad
        C_V=\eta C_U,\quad C_G=b_G C_U,\quad
        S_f=a_G+b_G F_f/F_U,\quad c_*=\frac{C_G}{S_f} .\quad}        \tag{2}
\]
最后一式由 \(\Delta_{J-1}(f_J)=0\) 在 \(f_J,f_\infty\) 之间用均值定理得到。全程用 \(N=J-1\) 作指数。

## 3. 可求和的显式尾界

先给一条宽松但足够的估计。沿 \(v=t,u=\beta t,\ 0\le\beta\le s,\ 0\le t\le0.26\) 有
\[
 \max\{|B(v,u)-B_\circ|,\ |P(v,u)-P_\circ|,\ |M(v,u)-M_\circ|\}
       \le 1000v .                                                 \tag{3}
\]
为核实常数，沿用[纯集中临界定理](capacity-critical-pure.md)第 2 节的 \(D,a,b,e,q,T_*,S\)。以下点号指沿射线的导数。由 \(1<Z<1.05,\ D\ge1,\ T_*>1\)，\(Z_v=-q/T_*,\ Z_u=e/T_*\) 及 \(0<e,q<1\)，得 \(|\dot Z|<1\)。直接按乘积法则，用 \(f\le0.1,\ c\le0.1\)，可逐项取
\[
 \begin{aligned}
 &|\dot D|\le4,\quad 0<S\le0.2,\quad|\dot S|\le2.4,\qquad
 |a|,|b|,|\dot a|,|\dot b|<2,\\
 &|\dot e|,|\dot q|<20,\qquad |\dot T_*|<100 .
 \end{aligned}
\]
例如 \(T_*=2/Z^3+2f[t_0T+W(2Z+v-u)]/D^3\)，其中 \(t_0=Z+f(v-u), W=c(v+u)^2,T=t_0^2+W\)。三者绝对值小于 2，导数绝对值小于 4，故 \(|\dot T_*|<100\)。代入 \(B=Sab(1-2f)Z-eq/T_*\) 及 \(P,M\) 的同类表达式即得 (3)。

对任意起点 \(x\) 令 \(y=g(x)\)，比较 \(g'(x)\) 与 \(\alpha\) 的隐导式。两分母均大于 \(0.13\)，\(B<0.114\)，由 (3) 得
\[
 \begin{aligned}
 |g'(x)-\alpha|
 &\le\frac{1000[1+\alpha(1+s+\alpha s)]}{0.13}x
      +\frac{0.114\alpha}{0.13}|g'(y)-\alpha|\\
 &\le16000x+0.5|g'(y)-\alpha|.
 \end{aligned}
\]
迭代并用 \(y\le sx\)，再从零积分，得到
\[
 |g'(x)-\alpha|\le10^5x,\qquad |g(x)/x-\alpha|\le10^5x\quad(x>0).
\]
因此两种乘积在第 \(m\) 项之后所略去的因子，其相对偏离 1 的绝对值之和至多为
\[
                   S_m=\frac{10^5 x_m}{\alpha(1-s)} .
\]
若 \(S_m<1/2\)，尾乘积偏离 1 的绝对值至多 \(S_m/(1-S_m)\le2S_m\)。所以
\[
 \mathcal H\in\frac{x_m}{\alpha^m}[1-2S_m,1+2S_m],\qquad
 \mathcal D\in
 \left(\prod_{i=0}^{m-1}\frac{g'(x_i)}{\alpha}\right)[1-2S_m,1+2S_m].
\]

## 4. 末步灵敏度与平分偏差

程序取 \(m=870\)。在轨道上将导数写成 \(d_i=\partial_xg(x_i;f)\) 和 \(k_i=\partial_fg(x_i;f)\)，偏导 \(k_i\) 固定输入 \(x_i\)。用 \(d_m=\alpha\pm10^5 x_m,\ |k_m|\le 9x_m\) 起步，后一界见[前缀的双重单调性](capacity-critical-pure.md)第 3 节。按下式倒推。
\[
 D_i=P_i+M_{i+1}-B_{i+1}d_{i+1},\qquad
 d_i=B_i/D_i,\qquad
 k_i=\frac{Q_{f,i+1}+B_{i+1}k_{i+1}-R_{f,i}}{D_i}.
\]
用下标 \({\rm t}\) 表示末步，前缀下标仍从 \(x_0=U\) 起。由隐导，
\[
 \begin{aligned}
  \eta&=\frac{B_{\rm t}}{M_{\rm t}+1/(2V^3)},&
  \tau&=\frac{Q_{f,{\rm t}}}{M_{\rm t}+1/(2V^3)},\\
  F_U&=P_{\rm t}-B_{\rm t}\eta+M_0-B_0d_0,&
  F_f&=R_{f,{\rm t}}-B_{\rm t}\tau-Q_{f,0}-B_0 k_0 .
 \end{aligned}
\]
对 \(G\) 可直接微分。令
\[
 D_x=Z(Z+V-U)-4VUx(1-x),\qquad
 \phi(x)=x[Z+(V-U)x]/D_x .
\]
在 \(G=\phi(1)+\phi(f)-2\phi(H)\) 中，记 \((X_H,R_H,Q_H)\) 为 \(2\phi(H)\) 对 \((-Z,U,-V)\) 的三个偏导，均在固定其余变量时求取。由 \(X_E=1\)，
\[
 \begin{aligned}
 G_v&=Q_H-Q_{\rm t}+(X_H-1) Z_v,\\
 G_u&=R_{\rm t}-R_H+(X_H-1) Z_u,\\
 G_f&=\phi'(f)-\phi'(H)+(X_H-1) Z_f .
 \end{aligned}
\]
程序另用平局因子的乘积公式求导，交叉核对以上三式所给的 \(a_G,b_G\)。同时直接微分归一化式 \(X\)，核对 \(X_v=Q_Z=-q,\ X_u=-R_Z=e\)。此处 \(Q_Z,R_Z\) 在消去 \(Z\) 前求取。

若半分被网格迫使偏离 \(\sqrt z\)，则纯集中归一化参数保持不动时
\[
  \Phi_E-\phi(H+\sqrt z)-\phi(H-\sqrt z)
          =G+\psi z+O(z^2),\quad
  \psi=-\phi''(H).
\]
在临界点处，\(D'_H=4VU(2H-1)\)，
\[
 \psi=-\frac{2(V-U)D_H-8VU H[Z+(V-U)H]-2D'_H D_H\phi'(H)}{D_H^2}.
\]
故[无限链的混合分界](capacity-critical-mix.md)满足 \(\eta_\infty'(0)=-\psi/S_f\)，其中 \(\eta_\infty\) 是关于平方偏差的分界函数，区别于本章的局部偏导 \(\eta\)。

## 5. 区间证书与复算

运行 [verify_transition_constant.py](verify_transition_constant.py)。依赖同目录的 [verify_critical_infinite.py](verify_critical_infinite.py) 和 Python 包 python-flint，本次验证使用 0.9.0。程序不需要预先计算或读取 10,000 位临界值，也不使用已列出的有限链临界值。只借用原程序的试探点生成函数。所用的数学前提是[纯集中临界定理](capacity-critical-pure.md)的导数界、固定点和乘积极限。

~~~text
python -B verify_transition_constant.py
~~~

具体使用 \(1,810\) 个前缀试探势和一个末步试探势。计算过程如下。

1. 用精确二进制试探参数 \(f_0\) 及整条试探链，对每步用 \(|X-1|\) 包围归一化根误差。首个前缀输入取零，初始误差用 \(s\) 乘首个试探势。按[临界定理第 7.3 节](capacity-critical-pure.md)递推残量，得到末步消元误差 \(e_u,e_v\)。若试探势上的归一化势差为 \(G_0\)，则 \(|f_0-f_\infty|\le500(|G_0|+e_u+e_v)\)。
2. 在该 \(f_\infty\) 区间重算全部残量。保留前缀各步误差的最大上界 \(d\)。由 \(g\) 的斜率上界 \(s\)，每个反向轨道点 \(x_i\) 到相应试探点距离不超过 \(e_u+d/(1-s)\)。末步两势的误差分别不超过 \(e_u\) 和 \(e_v+0.03 e_u\)。
3. 在各区间重算导数和乘积。由第 3 节同时包围两处无限乘积尾，最终按 (2) 得所需系数。所有严格小数包围均通过把球区间乘以相应的十次幂，核对其严格落在两个相邻整数之间得到。

便于独立复核的中间量如下，每行上界仍为下界加 \(10^{-40}\)。

| 量 | 严格下界 |
|---|---:|
| \(\mathcal H\) | 0.2046284382474524707283213212390864357356 |
| \(\mathcal D\) | 0.8103414423586044384984401464523507349784 |
| \(b_G\) | 0.7422501601868542317151487790843931923842 |
| \(F_U\) | 0.1626444076288787057183880898878694601617 |
| \(F_f\) | 0.2057414545420752396056452011510244377352 |
