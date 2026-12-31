# 同一规模、两种等分，无穷多个严格分界

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[同规模分界计划](plan-unequal-groups-refine.md)。本地理论稿，待独立复核。

## 1. 分块数只增加很小比例也可能多查一次

仍然要求全空或单标记时精确报块。记 \(Q(K,n)\) 为 \(K\) 个长度为 \(n\) 的等块的最少单槽查询数。\(S=Kn\)，判空次数 \(T=\lceil\pi/(4\arcsin(1/\sqrt S))\rceil\)，\(\delta=2T\arcsin(1/\sqrt S)-\pi/2\)。

**定理。** 固定任意正整数 \(b>a\)。存在趋于无穷的正整数 \(m,l\)，同一地址数 \(S=abml\) 具有两种等分，
\[
 \boxed{\qquad
  Q(am,bl)=T,\qquad Q(bm,al)=T+1 .
 \qquad}                                                            \tag{1}
\]
可任取常数 \(0<c<\pi/2\)，令 \(am/\sqrt S\to c\)。若再指定
\(F(c)<D<F(bc/a)\)，还可同时使 \(S\delta\to D\)。这里 \(F\) 为[临界曲线](capacity-groups-crossover.md)式 (1)。对这些规模，精确报出具体地址也恰需 \(T+1\) 次。

取 \(a=1,b=2\)，把每个块等分为两半，能够在无穷多个规模上触发这一次成本。取 \(b=a+1\) 且把 \(a\) 预先选得很大，块数增加的百分比可以任意小。后一情形允许重新分块，不能由此断言只增加一个块。更一般地，对任意 \(c,D>0\)，不要求式 (1) 的分界时，\(((K-1)/\sqrt S,S\delta)\) 均可趋于 \((c,D)\)。特别是临界曲线的两侧都有整数例子。

## 2. 需要控制方向的整数逼近

设 \(M=ab\)，取三元二次型
\[
                 \mathcal Q(t,m,l)=16t^2/\pi^2-Mml .
\]
目标是让 \(\mathcal Q\) 接近 \(\alpha=4D/\pi-1/3\)，同时让三个坐标按指定比例增长。这里只凭二次型值的稠密性无法保证坐标比例。下文给出带方向的论证，采用两个已知定理。

- 记 \(\mathcal L=\mathrm{SL}_3(\mathbb R),\ \Gamma=\mathrm{SL}_3(\mathbb Z),\ G=\mathrm{SO}(\mathcal Q)^\circ\)。在格空间 \(\mathcal L/\Gamma\) 中，\(G\) 作用下标准格的轨道稠密。这里二次型非退化、符号为 \((2,1)\)，系数比无理。确切依据是 Dave Witte Morris [专著第 15 至 16 页式 (1.2.7) 及其后一种情形](https://deductivepress.ca/dmorris/books/Ratner.pdf#page=25)对三元型的论证。书中用行向量，将 \(\Gamma gH\) 的稠密性右乘 \(g^{-1}\) 再转置，即得列向量表述。
- 对非紧单李群 \(G\) 中一个不属于任何紧子群的半单元 \(A\)，在其扩张的 horospherical 子群上取相对于 Haar 测度绝对连续的概率分布。作用在标准格后再左乘 \(A^j\)，所得测度弱收敛到格空间的不变概率测度。见 Shah [1996 年论文第 108 页定理 1.4](https://people.math.osu.edu/shah.595/expandinghorosphere.pdf#page=4)及[作者综述第 4 页定理 2.3](https://people.math.osu.edu/shah.595/ICM2010.pdf#page=4)。这里使用已验证的稠密轨道假设。下面只用固定小区间的均匀分布。

## 3. 在固定方向附近找到很多正整数点

写
\[
 \begin{aligned}
 w&=(\pi/4,c/a,1/(bc))^\top,\quad y=(0,c/a,-1/(bc))^\top,\\
 w'&=(\pi/4,-c/a,-1/(bc))^\top/2,\qquad B=[w\ y\ w'] .
 \end{aligned}
\]
直接展开得到 \(\mathcal Q(Bx)=2x_1x_3+x_2^2\)。定义
\[
 A=B\,\operatorname{diag}(\mathrm e^{-1},1,\mathrm e)\,B^{-1},
 \qquad
 U(u)=B\begin{pmatrix}1&0&0\\u&1&0\\-u^2/2&-u&1\end{pmatrix}B^{-1}.
\]
二者均保持 \(\mathcal Q\)，且可连续接到恒等元。群 \(G\) 同构于 \(\mathrm{PSL}_2(\mathbb R)\)，为非紧单李群。\(A\) 可对角化且幂无界。由 \(A^{-j}U(u)A^j=U(\mathrm e^{-j}u)\)，并检查保持标准型的下三角幺幂矩阵，可知 \(U(\mathbb R)\) 正是该定理中的扩张子群。

给定 \(\alpha\in\mathbb R\)，令 \(z=B(1,0,\alpha/2)^\top\)。含本原格向量落在开球 \(B_\varepsilon(z)\) 的格组成非空开集。本原指该向量可补成格的一组基。任一非零实向量都能成为行列式一的矩阵的第一列，故开集非空，其不变测度严格为正。

对固定小数 \(\varepsilon>0\)，在 \(|u|<\varepsilon\) 上取均匀概率。由 Shah 定理及弱收敛对开集的下界，所有充分大的 \(j\) 均有长度至少 \(\tau_\varepsilon>0\) 的参数集合，使得存在本原整数列向量 \(v=(t,m,l)^\top\) 满足
\[
                  A^j U(u)v\in B_\varepsilon(z) .                    \tag{2}
\]
令 \(R=\mathrm e^j\)。对每个这样的点，有
\[
 \mathcal Q(v)=\alpha+O(\varepsilon),\qquad
         R^{-1}v=w+O(\varepsilon+R^{-1}).
\]
第一式由不变性及连续可微性得到。第二式由
\(v=U(-u)B\operatorname{diag}(R,1,R^{-1})B^{-1}(A^jU(u)v)\)
得到。因此在 \(\varepsilon\) 充分小、\(j\) 充分大时三个分量均为正且与 \(R\) 同阶。

还可估计不同三元组的个数。设 \(B^{-1}v=(v_1,v_2,v_3)^\top\)，则式 (2) 要求
\[
                  |v_1/R-1|\le C\varepsilon,\qquad
                  |uv_1+v_2|\le C\varepsilon
\]
其中 \(C\) 只依赖 \(B\)。故一个固定三元组只覆盖长度至多 \(4C\varepsilon/R\) 的参数集合。于是每个充分大的 \(j\) 都有至少 \(\tau_\varepsilon R/(4C\varepsilon)\) 个不同的本原三元组。这个计数没有去除同一 \(S\) 的不同因数分解。

## 4. 从二次型回到整数查询数

取 \(\alpha=4D/\pi-1/3\)，\(D>0\)。在每个固定精度下先取充分大的 \(j\)，再让精度逐级提高，可得 \(v/R\to w,\ \mathcal Q(v)\to\alpha\)。所以 \(S=abml\) 满足 \(S/R^2\to1,\ am/\sqrt S\to c,\ bm/\sqrt S\to bc/a\)。又
\[
 U_t=\csc^2(\pi/(4t))=\frac{16t^2}{\pi^2}+\frac13+O(t^{-2}),\qquad
 U_t-S\to\frac{4D}{\pi}>0 .
\]
由于 \(U_t-U_{t-1}\) 趋于无穷，最终 \(U_{t-1}<S<U_t\)，即 \(t=T\)。将 \(2t\arcsin(1/\sqrt S)\) 在 \(U_t\) 处按 \(S\) 展开，得到
\[
 S\delta=\frac{\pi}{4}(U_t-S)+o(1)\ \longrightarrow\ D .
\]
对单一目标 \((c,D)\) 不再需要其他约束。对同规模分界，临界曲线 \(F\) 在 \((0,\pi/2)\) 严格递增，之后保持常数，故 \(F(c)<F(bc/a)\)。选二者之间的 \(D\)，由[临界曲线](capacity-groups-crossover.md)得出结论。定位地址至少要能报出第二种等分的块，至多只需 \(T+1\) 次。

当 \(D\) 严格位于两者之间时，固定足够小的 \(\varepsilon\) 就能得到式 (1)。所以第 3 节的计数下界也适用。它没有给出首例的有效上限，也没有说明这种情形在全部数据库中的比例。

## 5. 按不同数据库规模去重

固定 \(a,b\)。令 \(N_{a,b}(X)\) 计数所有 \(S\le X\) 中至少有一对满足式 (1) 的分解的不同整数。则
\[
                   N_{a,b}(X)=X^{1/2+o(1)} .                          \tag{3}
\]
这是对数尺度的增长率，没有给出比例常数。

**上界。** 满足式 (1) 就意味着 \(T\) 步不能精确定位到地址。由[空输入定位](capacity-unequal-locate.md)定理二，每个充分大的 \(T\) 至多有最后两个整数能出现这种情形。由于 \(T=O(\sqrt X)\)，总数至多 \(O(\sqrt X)\)。

**下界。** 选 \(F(c)<D<F(bc/a)\) 并固定小的 \(\varepsilon\)。第 3 节给出至少常数乘 \(R\) 个三元组，\(S\) 均在 \(R^2/2\) 与 \(2R^2\) 之间。对任意充分大的 \(X\)，取使 \(2\mathrm e^{2j}\le X\) 的最大整数 \(j\)，仍有 \(R=\mathrm e^j\) 与 \(\sqrt X\) 同阶。对每个 \(S\)，\(t=T\) 唯一，所以重复次数不超过 \(S/(ab)\) 的正约数个数。

给定 \(\eta>0\)，任意正整数 \(m\) 的正约数个数不超过 \(C_\eta m^\eta\)。确实，对 \(p^\eta\ge2\) 的素数有 \(j+1\le 2^j\le p^{j\eta}\)。其余只有有限个素数，各自的 \((j+1)p^{-j\eta}\) 关于 \(j\ge0\) 有界。按素因子分解相乘即可。故去重后仍有至少 \(c_\eta X^{1/2-\eta}\) 个不同的 \(S\)。由于 \(\eta\) 任意，结合上界即得式 (3)。
