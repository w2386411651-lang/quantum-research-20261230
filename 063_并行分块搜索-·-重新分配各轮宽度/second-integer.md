# 固定块数的整数查询阈值，含取整前的二阶项与相位修正

2026 年 12 月 29 日。RuoyuLiu，本地研究稿，待独立复核。对应[第二阶计划](plan-second.md)。

本文以[整数预算精确解](short.md)为前提。固定块数 \(K\ge3\)，固定目标成功率 \(P_c<P\le1\)，令 \(N=Kb\) 随整数块长 \(b\) 趋于无穷。我们求一个取上整后恰为最小查询数的实阈值。它通过延拓全局步数定义，保留局部步数为整数。此定义与允许末段走非整数角度的连续优化有别。

[Moenius v1.2，第 25 页命题 7.5](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=25)已给出零误差时的二阶候选系数，[第 27 页猜想 7.10](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=27)将它用于三段连续命中时间 \(\Lambda_3\) 及整数查询数。本稿证明其中的**整数推论**，并给出固定有界错误的对应式。关于 \(\Lambda_3\) 本身，需要按原文允许的末段插值另证。本稿不主张文献优先权。

## 1. 结论

记
\[
 \begin{gathered}
 j=K-1,\quad l=N-K,\quad
 a=\sqrt{j/K},\quad c=(K-2)/K,\quad P_c=1-(c/a)^2,\\
 \phi=\arccos\frac{c}{1+c},\quad
 \psi_c=\arccos(c/a),\quad d=\sqrt{1-P},\quad
 x=\arccos d,\quad \alpha=x-\psi_c>0,\\
 e=N^{-1/2},\qquad
 \omega=\arcsin e,\qquad \beta=\arcsin(\sqrt K\, e).
 \end{gathered}
\]
再令
\[
 V=\frac{\alpha+\phi/\sqrt K}{2},\qquad
 A_*=\frac{\alpha+\sqrt K\,\phi}{12},\qquad
 Y=\frac{\phi}{2\beta},\qquad r=\{Y-\tfrac12\}\in[0,1),
\]
其中 \(\{\cdot\}\) 表示小数部分。由[分段曲线](curve.md)或 [Moenius 第 6 节](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=22)，\(V=V_K(1-P)\)。

**定理。** 在标准位查询、任意辅助空间、所有路径至多 \(T\) 次查询的模型中，设 \(Q_K(b,P)\) 为最小所需整数上限。对充分大 \(b\)，有实数 \(B_N\) 满足
\[
 \boxed{\quad
 Q_K(b,P)=\lceil B_N\rceil,\qquad
 B_N=V\sqrt N-\frac{A_*}{\sqrt N}
       +\frac{2j}{3N}r(1-r^2)+O_{K,P}(N^{-3/2}).
 \quad} \tag{1}
\]
这里的 \(r\) 按实际局部查询角 \(\beta\) 计算。系数 \(2jr(1-r^2)/3\) 在 \(0\) 与 \(4j/(9\sqrt3)\) 之间。误差符号始终位于取整内部。特别地，当 \(P=1\) 时，\(\alpha=\arcsin(c/a)=\arccos\sqrt{(3K-4)/(K(K-1))}\)，故
\[
 A_*=\frac{2K V_K(0)-(K-1)\alpha}{12}.
\]
这等于猜想 7.10 的 \(a_K\)。若 \(V_K(0)\sqrt N-a_K/\sqrt N\) 距离最近整数超过 \(C_K/N\)，则对充分大 \(N\) 直接取其上整即为精确查询数。保留 (1) 的 \(1/N\) 项后，判断的不确定范围缩至 \(O_K(N^{-3/2})\)。

双块时 \(P_c=1\)，没有 \(P>P_c\) 的区间。其零误差整数推论直接来自 [Moenius 定理 6.8](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=23) 的精确值
\[
 Q_2(b,1)=\left\lceil\frac{\pi}{4\arcsin\sqrt{2/N}}\right\rceil
 =\left\lceil\frac{\pi\sqrt N}{4\sqrt2}
   -\frac{\pi\sqrt2}{24\sqrt N}+O(N^{-3/2})\right\rceil .
\]

**再保留一阶。** 令
\[
 C=\cot\psi_c,\quad H=\cot\alpha,\quad L=C+H,\quad
 G_N=\frac{\phi}{2\beta}+\frac{\alpha}{2\omega}.
\]
用 \([z]_+=\max(0,z)\) 定义
\[
 \mathcal E_N=
 \frac{[L-C/2-2r/e]_+^2+[L+C/2-2(1-r)/e]_+^2}{4L}.
\]
同一个 \(B_N\) 满足
\[
 \boxed{\displaystyle
 B_N=G_N+\frac{2j}{3}r(1-r^2)e^2
  +j e^3\left[
   -\frac C{16}(1-4r^2)^2-\frac H4+\mathcal E_N
  \right]+O_{K,P}(e^4).} \tag{2}
\]
若 \(r\) 到 \(0,1\) 的距离均远大于 \(e\)，则 \(\mathcal E_N=0\)。保留这一项是为了覆盖接近两端时从部分查询切换为完整查询的情形。展开基础项有
\[
 G_N=\frac Ve-A_* e-
 \frac{17}{720}(\alpha+K^{3/2}\phi)e^3+O_K(e^5). \tag{3}
\]
式 (1) 随即从 (2) 得到。以下估计对固定 \(K\) 和 \(P\) 的任意闭区间 \([P_0,1]\subset(P_c,1]\) 一致。因出现 \(\cot\alpha\)，不将该余项无条件延至 \(P\downarrow P_c\)。

## 2. 在整数阈值附近拼接两个精确表达式

以下只需研究实预算 \(|T-G_N|\le2\)。令
\[
 n_0=\lceil Y\rceil-1,\qquad u_0=2(Y-n_0)\in(0,2],\qquad
 m=T-n_0,\qquad \mu_m=\sqrt{N-1}\cot(2m\omega).
\]
此处 \(u_0\) 仅表示局部查询角到临界角的差除以 \(\beta\)。在上述窗口，
\(2m\omega=\alpha+O(e)\)，故 \(m>1\) 且 \(\mu_m=H/e+O(1)>0\)。窗口也严格早于完整搜索饱和时刻，因为
\[
 \sqrt K\,\psi_c\ \ge\ \sqrt K\sin\psi_c
 =\sqrt{(3K-4)/(K-1)}\ge\sqrt{5/2}>\phi,
\]
所以 \(V<\pi/4\)。这使[精确解第 1、8 节](short.md)的后两种情形覆盖窗口内所有整数。

为便于同时写两种情形，对角 \(y\) 定义
\[
 A(y)=c+\frac2K\cos y,\qquad
 D(y)=\sqrt l\,B(y),\qquad B(y)=\frac2{\sqrt K}\sin y,\qquad
 g(y)=(1+c)\cos y-c.
\]
以 \(y_0=2n_0\beta=\phi-u_0\beta\) 处的值加下标 \(0\)。把[精确解](short.md)的 \(\Lambda_{m,n_0},J_{m,n_0}\) 除以 \(s_m\)，得到 \(Z_m+\Omega,\ Z_m-\Omega\)，其中
\[
 Z_m=j A_0+g_0\mu_m>0,\qquad
 \Omega=l g_0-j D_0
 =l(1+c)\left[\frac{\cos(y_0+\beta)}{\cos\beta}-\cos\phi\right].
 \tag{4}
\]
最后一步用 \(l=K\cot^2\beta\)。

当 \(|\Omega|\le Z_m\) 时选完整全局前缀和 \(n_0\) 次局部查询。将最优公式中待取正部的末态差乘以 \(a\)，记所得带符号量为 \(F(T)\)。该分支为
\[
 F(T)=R\cos(2m\omega+\psi),\qquad
 R=a\sqrt{A_0^2+\frac{(g_0+D_0)^2}{N-1}},\qquad
 \psi=\arctan\frac{g_0+D_0}{A_0\sqrt{N-1}}. \tag{5}
\]
当 \(|\Omega|>Z_m\) 时，中间有一次部分查询。若 \(\Omega>Z_m\)，取 \(n=n_0\)。若 \(\Omega<-Z_m\)，取 \(n=n_0-1\)。对充分大 \(N\)，这两个下标均非负。令
\[
 u=2(Y-n),\quad y=\phi-u\beta,\quad
 \theta=\arcsin(1/\sqrt{1+l}),\quad
 \gamma=\sqrt{\frac{lN}{(1+l)(N-1)}} .
\]
由[精确解式 (18)](short.md)得
\[
 \begin{aligned}
 \chi&=\arccos\!\left(a[A(y)\cos\theta-B(y)\sin\theta]\right),\\
 F(T)&=\cos\!\left(\chi+
  \arccos[\gamma\cos((2(T-n)-1)\omega)]\right).
 \end{aligned} \tag{6}
\]
在两个分支中，整数预算达到所需成功率的充要条件都是 \(F(T)\le d\)，包括 \(P=1\)。

**为何可以使用实阈值。** 我们将 (4) 至 (6) 延拓到上述实窗口。因为 \(g_0>0\)，\(Z_m\) 随 \(T\) 严格递减，至多有一次切换。两式在切换处相等。具体说，[精确解式 (11)、(12)](short.md) 把中间查询前后的差写成一个关于位移的严格凸函数。若 \(\Omega=Z_m\)，其右端点 \(\kappa=1\) 为驻点，恰是又做一次全局查询。若 \(\Omega=-Z_m\)，则对少一次局部查询的表达式，左端点 \(\kappa=-1\) 为驻点，恰是又做一次局部查询。两条端点导数恒等式只用旋转的加法公式，对实 \(m\) 也成立。故驻点值与端点值相同。该延拓只用于取整分析，不要求存在分数次真实查询。

窗口内 \(2m\omega\) 及 \((2(T-n)-1)\omega\) 均趋于 \(\alpha\in(0,\pi/2)\)，\(\psi,\chi\to\psi_c,\ R,\gamma\to1\)。因此每段导数均为 \(-2e\sin x+o(e)\)，严格为负。下面的展开还将证明每个实际使用的分支，其反解 \(F(T)=d\) 所得的未限制实根均为 \(G_N+O(e^2)\)。故左端 \(G_N-2\) 处大于 \(d\)，右端 \(G_N+2\) 处小于 \(d\)。两段连续拼接，唯一实根定义为 \(B_N\)。根两侧的相邻整数都在窗口内，若根为整数则取等也算成功。结合预算单调性，\(Q_K(b,P)=\lceil B_N\rceil\)。

## 3. 切换条件与相位

记 \(U=\cos\psi_c,\ S=\sin\psi_c\)，于是 \(aA(\phi)=U,\ aB(\phi)=S\)。在式 (4) 中对 \(u_0\in(0,2]\) 一致展开有
\[
 \Omega=\frac{j S}{a}\frac{u_0-1}{e}+O(1),\qquad
 Z_m=O(1). \tag{7}
\]
若使用完整分支，必有 \(u_0=1+O(e)\)。此外 \(\Omega\) 随 \(u_0\) 增加，且在 \(u_0=1\) 时
\[
 \Omega=lc(\sec\beta-1)=Kc\,\frac{\cos\beta}{1+\cos\beta}
 <Kc\le j A_0 .
\]
故 \(u_0\le1\) 时不可能有 \(\Omega>Z_m\)，而 \(u_0\ge1\) 时不可能有 \(\Omega<-Z_m\)。于是使用部分查询的分支必有
\[
 u=
 \begin{cases}
 u_0,&u_0>1,\\
 u_0+2,&u_0<1
 \end{cases}
 =1+2r . \tag{8}
\]
在完整分支也可把 \(1+2r\) 用作形式参数，以便合并展开。

令 \(\lambda=(u_0-1)/e\)。当 \(\lambda\) 有界时，更精确地，
\[
 \Omega=\frac{j S}{a}(\lambda+C/2)+O(e),\qquad
 Z_m=\frac{j S}{a}(C+H)+O(e). \tag{9}
\]
确实，(4) 中 \(y_0+\beta=\phi-\lambda e\beta\)，且
\(j A_0=j U/a+O(e),\ g_0=(j S/a)e+O(e^2)\)。这就得到 (9)。因此在切换附近，完整分支的条件在主阶上为 \(|\lambda+C/2|\le L\)，边界误差为 \(O(e)\)。后文将保留边界两侧的平方差，不以主阶条件替代近等号时的精确判别。

## 4. 含一次部分查询的分支

把 (6) 在窗口内反解为
\[
 T_{\rm p}=n+\frac12+\frac1{2\omega}
   \arccos\!\left(\frac{\cos(x-\chi)}{\gamma}\right).
 \tag{10}
\]
这里和下一节的反解均选窗口附近的根，不预先要求该根落在实际采用这一分支的子区间内。因 \(x-\chi\to\alpha>0\)，反余弦在此无端点奇性。

令 \(q=(y-\phi)/\sqrt K=-u\beta/\sqrt K\)。对有界 \(u\) 一致有
\[
 \begin{aligned}
 aA(y)&=\cos(\psi_c+q)
       +j\left(\frac{S q^3}{6}+\frac{U q^4}{24}\right)+O(e^5),\\
 aB(y)&=\sin(\psi_c+q)
       -j\left(\frac{S q^2}{2}+\frac{U q^3}{6}\right)+O(e^4).
 \end{aligned} \tag{11}
\]
这是在 \(q=0\) 处逐项求导的结果，利用 \(2\cos\phi=A(\phi)\)。特别地，\(aA\) 与第一行的余弦函数直到二次项均相等。代入 \(\chi\) 的公式并展开反余弦，
\[
 \chi=\psi_c+q+\theta
 -j(q^3/6+q^2\theta/2)
 +\frac{j C}{8}q^2(q+2\theta)^2+O(e^5). \tag{12}
\]
为核对四次项，先看余弦的偏差
\(j[S(q^3/6+q^2\theta/2)+U(q^4/24+q^3\theta/6)]+O(e^5)\)。
乘以 \(-1/\sin(\psi_c+q+\theta)\) 后，四次系数除以 \(jC\) 为
\[
 (q^3/6+q^2\theta/2)(q+\theta)-q^4/24-q^3\theta/6
 =q^2(q+2\theta)^2/8.
\]

使用
\[
 q=-u\omega-ju e^3/6+O(e^5),\qquad
 \theta=\omega+j e^3/2+O(e^5),\qquad
 \gamma=1-j e^4/2+O(e^6),
\]
得到
\[
 \chi=\psi_c+(1-u)\omega+
 \frac j6(u-3)(u^2-1)e^3+\frac{j C}8 u^2(2-u)^2e^4+O(e^5).
\]
(10) 中 \(\gamma\) 带来的角度修正为 \(-j H e^4/2+O(e^5)\)。由 \(n=Y-u/2\) 得
\[
 T_{\rm p}=G_N+
 \frac j{12}(3-u)(u^2-1)e^2
 +j e^3\left[-\frac C{16}u^2(2-u)^2-\frac H4\right]+O(e^4).
 \tag{13}
\]
令 \(u=1+2r\) 即给出 (2) 中除 \(\mathcal E_N\) 以外的部分。由于推导只用 \(u\) 有界，即使完整分支正在使用，也可用 \(u=1+2r\) 把 (13) 作为比较值。

## 5. 使用完整查询的分支

在 (5) 中反解，
\[
 T_{\rm f}=n_0+\frac{\arccos(d/R)-\psi}{2\omega}.
\]
本节实际使用该分支时 \(\lambda=O(1)\)。由
\(A_0^2+g_0^2/j+D_0^2/l=1/a^2\) 和 (4)，
\[
 1-R^2=\frac{a^2\Omega^2}{j l(N-1)},\qquad
 1-R=\frac{j S^2}2(\lambda+C/2)^2 e^4+O(e^5). \tag{14}
\]
在 (11) 中取 \(q=-u_0\beta/\sqrt K\)。因 \(\psi=\arccos(aA_0/R)\)，同样的反余弦展开给出
\[
 \begin{aligned}
 \psi
 &=\psi_c-u_0\omega+\frac{j}{6}(u_0^3-u_0)e^3
    +\frac{j C}{8}u_0^4 e^4-(1-R)C+O(e^5),\\
 \arccos(d/R)&=x-(1-R)\cot x+O(e^8).
 \end{aligned}
\]
利用 \(u_0=1+\lambda e\) 以及
\[
 S^2(C-\cot x)
 =\frac{\sin\psi_c\sin\alpha}{\sin(\psi_c+\alpha)}
 =\frac1{C+H}=\frac1L,
\]
得到
\[
 T_{\rm f}=G_N+j e^3
 \left[-\frac{\lambda}{6}-\frac C{16}
      +\frac{(\lambda+C/2)^2}{4L}\right]+O(e^4). \tag{15}
\]
式 (13)、(15) 同时给出第 2 节所需的 \(G_N+O(e^2)\) 根估计。

## 6. 在切换处合并两种展开

若 \(\lambda\ge0\) 有界，则 \(r=\lambda e/2\)。将 \(u=1+\lambda e\) 代入 (13) 与 (15) 作差，得
\[
 T_{\rm f}-T_{\rm p}
 =j e^3\frac{(L-C/2-\lambda)^2}{4L}+O(e^4).
\]
若 \(\lambda<0\) 有界，则 \(r=1+\lambda e/2\)，这时取 \(u=3+\lambda e\) 得
\[
 T_{\rm f}-T_{\rm p}
 =j e^3\frac{(L+C/2+\lambda)^2}{4L}+O(e^4).
\]
由 (9)，在第一种情形完整分支要求 \(L-C/2-\lambda\ge -O(e)\)，部分分支要求同一量 \(\le O(e)\)。在第二种情形对应的量为 \(L+C/2+\lambda\)。因此用其正部平方代替按实际分支选取的平方或零，括号内产生的误差至多 \(O(e^2)\)。这给出 (2) 的 \(\mathcal E_N\)，对总阈值造成的额外误差至多 \(O(e^5)\)。

若 \(|\lambda|\) 超过一个足够大的固定常数，(7) 排除了完整分支，且 \(\mathcal E_N=0\)。从而 (2) 对所有相位成立。所有角度展开均在固定的光滑区间内进行，因 \(\sin\psi_c,\ \sin\alpha,\ \sin x\) 在所述范围有正下界，余项可取统一常数。证毕。

## 7. 示例与复核办法

下表先列 [Moenius 第 27 页表 2 附近](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=27)所讨论的二阶取整例外。原文直接给出 \(K=3\) 的两个位置，另列出 \(K=8,16\) 的例外总数。其余三个位置由本地检查得到。为便于读出差别，记 \(t=Q-1\)，列出实阈值相对该整数的偏移乘 \(10^6\)。\(B^{(0)}=V\sqrt N-A_*/\sqrt N\)，\(B^{(1)}=B^{(0)}+2jr(1-r^2)/(3N)\)，\(B^{(2)}\) 取 (2) 的显式部分。

| \(K\) | \(N\) | \(t\) | \(10^6(B^{(0)}-t)\) | \(10^6(B^{(1)}-t)\) | \(10^6(B^{(2)}-t)\) | \(10^6(B_N-t)\) | 精确 \(Q\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 6330 | 47 | −46.066458 | 19.752998 | 16.980912 | 17.103203 | 48 |
| 3 | 2060385 | 848 | −0.213300 | 0.022848 | 0.022398 | 0.022399 | 849 |
| 8 | 38272 | 130 | −9.411398 | 36.449141 | 36.191478 | 36.199996 | 131 |
| 8 | 59432 | 162 | −4.609832 | 3.624021 | 3.453937 | 3.454839 | 163 |
| 16 | 1049696 | 717 | −3.020018 | 0.525675 | 0.522470 | 0.522514 | 718 |

五个例子中，单用 \(B^{(0)}\) 均少算一次。加入 \(1/N\) 项已移到整数的正确一侧。这里没有用渐近余项推断任一有限规模例子的精确深度。

下一表刻意选 \(b\) 为最接近 \(1/\sin^2(\phi/49)\) 的整数，使 \(Y\) 接近半整数 \(24.5\)，检查完整查询分支。最后一列为 \(N^2(B_N-B^{(2)})\)，用于检查 (2) 的余项尺度。数值只作诊断。

| \(K\) | \(b\) | \(P\) | \(r\) 近似 | 精确 \(Q\) | 余项乘 \(N^2\) |
|---:|---:|---:|---:|---:|---:|
| 3 | 1382 | 1 | 0.997699 | 39 | −0.30718 |
| 4 | 1585 | 1 | 0.000937 | 50 | −0.00395 |
| 8 | 1888 | 1 | 0.001777 | 82 | −0.00409 |
| 16 | 2039 | 1 | 0.001022 | 127 | −0.00275 |
| 5 | 1706 | 3/4 | 0.998983 | 35 | −0.95097 |
| 7 | 1845 | 3/5 | 0.003186 | 36 | −0.02278 |
| 11 | 1970 | 1/2 | 0.998959 | 43 | −7.21902 |
| 17 | 2048 | 3/8 | 0.001715 | 46 | −0.09512 |

**复核。** 两表各行均用 [exact.py](exact.py) 的有理数与根式符号比较，分别检验 \(\operatorname{solve}(K,b,Q-1)\) 未达到目标、\(\operatorname{solve}(K,b,Q)\) 达到目标。输入成功率为表中的精确分数。对每行相邻两个预算，算法选择了相同分支和相同局部步数，因此可以直接用第一表的 (10) 或第二表的 (5) 反解实根。角度和表列偏移以 150 位二进制精度的 Arb 球算术核对，表中显示舍入值。若要判定其他近整数样本，应继续按[整数预算精确解](short.md)进行符号比较。仅凭渐近式中未指定的余项常数无法对单个 \(N\) 作出严格取整判定。
