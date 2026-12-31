# 任意错误率的有限下界与等分局部搜索的准确最优区间

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[有限误差计划](plan-unequal-angle-error.md)和[多块连续比较](capacity-angle-many.md)。本地理论稿，待独立复核。

## 1. 等分情形先看结论

共 \(N=kn\) 个地址，分成 \(k\ge2\) 个等长块，恰有一个标记。采用每次一个标准位查询的模型，允许相干闲置、中途测量，所有分支至多查询 \(T\) 次。记 \(T_\epsilon(N,k)\) 为使每个输入的报块错误率至多为 \(\epsilon\) 所需的最小查询上限。改成对均匀输入的平均错误率提出要求，答案完全相同，因为可以把输入地址在保持分块的置换下随机重标号。这里的 \(T\) 是统一上限，未将成功概率与查询期望相除。

置
\[
 \theta=2\arcsin\sqrt{k/N},\quad
 m_k=\frac{k-2}{k-1},\quad
 \epsilon_k=\frac{(k-2)^2}{k(k-1)},\quad
 \nu=\sqrt{\frac{k\epsilon}{k-1}},\qquad
 \phi_k=\arccos\frac{k-2}{2(k-1)} .
\]

**定理一。** 在 \(n\ge1\) 的全部有限规模上，

1. 若 \(\epsilon_k\le\epsilon\le(k-1)/k\)，有
\[
       \boxed{\displaystyle
 T_\epsilon(N,k)=
     \left\lceil\frac{\arccos((k\nu-k+2)/2)}{\theta}\right\rceil .}    \tag{1}
\]
若 \(\epsilon\ge(k-1)/k\)，零次查询、均匀猜块已足够。
2. 对给定整数 \(T\ge0\)，只要 \(0\le T\theta\le\phi_k\)，所有算法中能达到的最小错误率恰为
\[
       \boxed{\displaystyle
      \frac{k-1}{k}\left(\frac{k-2+2\cos(T\theta)}{k}\right)^2 .}    \tag{2}
\]
只需在各块内同时作局部搜索，然后作一次不再查询的读出。特别地，式 (2) 的有限次数最优性涵盖任意辅助空间及适应性算法。
3. 更低错误率也有式 (6) 的显式有限下界。它还可以用于不等长分拆以及没有对应真实等分的实参数。

例如 \(N=300,\ k=3\)，\(\epsilon_k=1/6\)，\(\theta=2\arcsin(1/10)\)。前六次查询均适用式 (2)，达到错误率 \(1/6\) 恰需七次。这个例子只用解析计算。

**与已列公开问题的关系。** Marlon Moenius 在 [2026 年 12 月正文第 22–23 页，命题 6.6、定理 6.7](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=22)给出了等分固定错误率的最优渐近首项与切换条件，\(k=2\) 时[第 23 页定理 6.8](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=23)已有所有有限次数的误差门槛。该页猜想 6.9 把 \(k\ge3\) 时的式 (1) 及相应局部搜索的最优性列为待证问题，原文模型 \(n\ge2\)。核对使用[原文第 23 页](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=23)，另见[论文记录](https://doi.org/10.5281/zenodo.25436454)。

式 (1) 证明该猜想中的最小次数公式。式 (2) 给出了从零次起至切换角的有限最优性。**原文若只写 \(v(T)=(k-2+2\cos(T\theta))/k\ge m_k\)，必须另限第一段角度。** 否则由于余弦周期，字面上的任意 \(T\) 断言不成立。例如 \(k=3,n=2\)，\(\theta=\pi/2\)，取 \(T=4\) 会有 \(v(T)=1\)，据此将预言错误率 \(2/3\)。实际只用第 1 次局部搜索便能达到 \(2/27\)，再闲置即可。故不能删去角度范围，最小次数公式则没有此歧义。

## 2. 任意实参数的有限次数下界

考虑任意分拆 \(n_1,\ldots,n_m\)，总长 \(N\)，\(p_i=n_i/N\)，\(e_i=\sqrt{p_i}\) 组成列向量 \(e\)。选实数 \(R\ge2\)，满足有一个实对称矩阵
\[
           ee^\top\preceq H\preceq I,\qquad H_{ii}=R p_i .          \tag{3}
\]
这自动给出 \(R\le m\le N\)。只要 \(R=k\) 为整数且最大块不超过 \(N/k\)，就可以作这种选择。即使没有整除关系，该条件仍可用。若所有块都严格小于 \(N/k\)，还可用[多块比较定理二](capacity-angle-many.md)给出的 \(R>k\)。

给定 \(0\le\epsilon\le(R-1)/R\)，本节改取
\[
 \nu=\sqrt{\frac{R\epsilon}{R-1}},\qquad
 Q_R(d,\nu)=\frac{(d+\nu)^2+(R-1)(d-\nu)^2}{4},
 \qquad A_R(d)=R-(R-1)d^2 .
\]
在闭区间 \(I_\nu=\{d\in[\nu,1]:Q_R(d,\nu)\le1\}\) 定义
\[
 \begin{split}
 \tau_R(d;\nu)
  &=\frac{\arccos d}{2}
       +\int_0^{(d-\nu)/2}\frac{dy}
             {2\sqrt{1-(d-y)^2-(R-1)y^2}}\\
  &=\frac{\arccos d}{2}+\frac{1}{2\sqrt R}
     \left[\arcsin\frac{d}{\sqrt{A_R(d)}}+
     \arcsin\frac{(R-2)d-R\nu}{2\sqrt{A_R(d)}}\right] .             \tag{4}
 \end{split}
\]
当上下限相同时取积分为零。第二行是对平方根配方后积分。记
\[
 \begin{split}
 d_*&=
 \begin{cases}
 \displaystyle\frac{(R-2)\nu+
        \sqrt{(3R-4)(R-(R-1)\nu^2)/(R-1)}}{R},
                         &0\le\nu\le (R-2)/(R-1),\\[3pt]
 1,                       &(R-2)/(R-1)\le\nu\le1,
 \end{cases}\\
 \mathcal V_R(\epsilon)&=\tau_R(d_*;\nu)=\min_{d\in I_\nu}\tau_R(d;\nu).
                                                                    \tag{5}
 \end{split}
\]
两条分支在共同端点相等。零误差给出[多块比较式 (2)](capacity-angle-many.md)的 \(\mathcal V(R)\)。

**定理二。** 若算法在均匀输入下报错概率不超过 \(\epsilon\)，且所有分支至多查询 \(T\) 次，则
\[
  \boxed{\displaystyle T\ \ge\
     \frac{\sqrt R\,\mathcal V_R(\epsilon)}{\arcsin\sqrt{R/N}} .}    \tag{6}
\]
当 \(R>2\) 且 \(0\le\nu<(R-2)/(R-1)\) 时，这里甚至是严格大于。该严格性只在右端恰为整数时加强取整结论。

## 3. 每步转角如何保留到允许误差的终点

**终点约束。** 将提前停止的分支补闲置，纯化并保留正交的答案标签。将式 (3) 的矩阵放到各块的单位均匀向量组成的基上，在其余方向置零，得地址空间上的 \(\widehat H\)。任一同块内的每项均为 \(R/N\)。令 \(e_0\) 是地址空间的单位均匀向量，\(F=\widehat H-e_0e_0^\top\)。在任一查询边界记
\[
  \Psi=\frac1{\sqrt N}\sum_{j=1}^N |j\rangle\otimes\psi_j,\qquad
  x=\|(e_0^\top\otimes I)\Psi\|,\quad
  y=\frac{\|(\sqrt F\otimes I)\Psi\|}{\sqrt{R-1}}.
\]
其中 \(\psi_j\) 是标记在地址 \(j\) 时的算法态。起点 \(x=1,y=0\)。

在终点只保留对应正确答案的分量得 \(\Psi_{\rm ok}\)，于是 \(\|\Psi-\Psi_{\rm ok}\|^2\le\epsilon\)。正确分量在不同块之间正交，而同块内的 \(\widehat H\) 与 \(R e_0e_0^\top\) 一致，故对它计算的两长度满足 \(y_{\rm ok}=x_{\rm ok}\)。由 \(e_0 e_0^\top+F\preceq I\) 和范数反三角不等式，
\[
 \epsilon\ge (x-x_{\rm ok})^2+(R-1)(y-x_{\rm ok})^2
                   \ge\frac{R-1}{R}(x-y)^2 .
\]
所以终点有 \(|x-y|\le\nu\)。这是[逐时比较第 4 节](capacity-three-stop.md)的读出上界证明，对实数 \(R\) 原样成立。

**有限步的插值。** [虚拟等分第 4 节](capacity-access-transfer.md)把记录分成三列。三列长度为 \(x,\sqrt{R-1}\,y,\sqrt{1-x^2-(R-1)y^2}\)。那里的操作分解只用半正定性、对角元和单槽变号，不使用终点零错误。按[多块比较第 6 节](capacity-angle-many.md)，每次查询可用时长 \(\arcsin\sqrt{R/N}/\sqrt R\) 插值，使两条连续的非负长度几乎处处满足
\[
        |\dot x|,\ |\dot y|\le2\sqrt{1-x^2-(R-1)y^2}.               \tag{7}
\]
此处的单位时间直接由一次反射的转角得到，没有令 \(N\) 趋于无穷。

**最短时间。** 以 \(s\) 记式 (7) 右端从起点到当前的时间积分，终值记 \(L\)，总时长记 \(t_{\rm end}\)。各长度的变化均不超过 \(s\) 的增量。因此 \(x\ge1-s\)，终点 \(y\ge 1-L-\nu\)，特别 \(L\ge(1-\nu)/2\)。若 \(L\ge1-\nu\)，在 \(s\le1-\nu\) 上只用 \(x\ge1-s\) 积分即得
\(t_{\rm end}\ge\arccos(\nu)/2=\tau_R(\nu;\nu)\)。

若 \(L<1-\nu\)，令 \(d=2-2L-\nu\)，则 \(\nu<d\le1\)。从终点倒推，整段满足
\[
                    x\ge1-s,\qquad y\ge(s-1+d)_+ .
\]
终点这两个下界分别是 \((d+\nu)/2,(d-\nu)/2\)，所以 \(Q_R(d,\nu)\le1\)。以 \(s\) 积分得
\[
 t_{\rm end}\ge
 \int_0^L\frac{ds}{2\sqrt{1-(1-s)^2-(R-1)(s-1+d)_+^2}}
                        =\tau_R(d;\nu).
\]
可先截断根号奇点再取单调极限。因此
\(t_{\rm end}=T\arcsin\sqrt{R/N}/\sqrt R\ge\min_{I_\nu}\tau_R\)。

## 4. 极小点及严格性

以下给出式 (5) 的直接核算，对应 Moenius 命题 6.6 的计算，允许实参数。设 \(0\le\nu<1\)，在 \(I_\nu\) 内部令
\[
 \begin{split}
  L_1&=R-2-(R-1)d\nu,\qquad
  L_2=2(R-1)\sqrt{(1-d^2)(1-Q_R(d,\nu))},\\
  q(d)&=(R-1)(4Q_R(d,\nu)-\nu^2)-(3R-4).
 \end{split}
\]
由式 (4) 微分及展开，
\[
 \partial_d\tau_R=\frac{L_1-L_2}{4A_R(d)\sqrt{1-Q_R(d,\nu)}},
 \qquad L_1^2-L_2^2=A_R(d)\,q(d).
\]
由于 \(Q_R\) 在 \(d\ge\nu\) 上严格递增，\(q\) 也严格递增。

- 若 \(0\le\nu\le m_R=(R-2)/(R-1)\)，则 \(L_1\ge0\)，\(q(\nu)=3(R-1)\nu^2-(3R-4)<0\)。在 \(I_\nu\) 的右端 \(L_2=0\)，故 \(q\ge0\)。导数先负后正，允许零点恰在右端。解 \(q(d)=0\) 即得式 (5) 第一行。当 \(\nu<m_R\) 时右端 \(L_1>0\)，极小点在内部。
- 若 \(m_R<\nu<1\)，则 \(Q_R(1,\nu)<1\)，可从关于 \(\nu\) 的凸二次式及 \(Q_R(1,m_R)=1-(3R-4)/(4(R-1)^2)\)、\(Q_R(1,1)=1\) 得到。因此 \(I_\nu=[\nu,1]\)。\(L_1(1)<0\)，而 \(L_1\) 递减。在 \(L_1\le0\) 的内部显然导数为负。若前段 \(L_1>0\)，在其后的 \(L_1=0\) 处有 \(q<0\)，故前段仍有 \(q<0\)，导数也为负。于是极小点在 1。
- \(\nu=1\) 时只有 \(d=1\)，值为零。

由此证明式 (5)、(6)。在 \(\nu<m_R\) 时，极小点 \(\nu<d_*<1\)。若式 (6) 等号成立，必须有 \(L<1-\nu,\ d=d_*\)，并在整个插值段保持 \(x=1-s,\ y=(s-1+d_*)_+\)。理由与[多块比较第 3 节](capacity-angle-many.md)的积分取等相同，根号内在 \(0<s\le L\) 上严格为正。因此开头有一段正时长满足 \(y=0\)，且没有正时长停在起点。可是一次查询内部，前两列的所有改变量逐坐标平行于 \((1,\sqrt{R-1})\)。在第一步开头的这段时间里，第二列的长度恒为零，各坐标全部为零，第一列也只能保持原值。这与立即离开起点矛盾。故式 (6) 在所述范围严格。

## 5. 直接实现有限次数上界

令 \(R=k\) 并取等分。若 \(\nu\ge m_k\)，由 \(d_*=1\) 将式 (4) 化简得
\[
        \mathcal V_k(\epsilon)=
             \frac1{2\sqrt k}\arccos\frac{k\nu-k+2}{2}.
\]
式 (6) 就给出式 (1) 的下界。再设 \(0\le T\theta\le\phi_k\)，则 \(v=(k-2+2\cos(T\theta))/k\ge m_k\)。若算法能使错误小于 \((k-1)v^2/k\)，且 \(v>m_k\)，可选一个介于实际错误与该值之间、又至少为 \(\epsilon_k\) 的容许错误率，式 (6) 的右端就会严格大于 \(T\)。若 \(v=m_k>0\)，任何 \(\nu<m_k\) 都有
\(\mathcal V_k(\epsilon)>\mathcal V_k(\epsilon_k)\)。确实，对较低错误率的最优 \(d_*\)，若 \(d_*\ge m_k\)，式 (4) 直接缩短正长度积分段便给出严格比较。若 \(d_*<m_k\)，其第一项就严格大于 \(\tau_k(m_k;m_k)\)。若 \(v=m_k=0\)，非负性已经给出所需下界。故式 (2) 右端是所有算法的错误下界。

**局部搜索与读出。** 设各块单位均匀态为 \(e_1,\ldots,e_k\)，初态为 \(E=\sum_j e_j/\sqrt k\)。每次相位查询后，分别在各块中关于该块均匀态反射。若标记在第 \(j\) 块，查询 \(T\) 次后所得态为
\[
       \frac1{\sqrt k}\left(\sum_{\ell\ne j}e_\ell+
                       \cos(T\theta)e_j+\sin(T\theta)u_j\right),
\]
其中 \(u_j\) 是该块内垂直于 \(e_j\) 的单位向量，按标记地址方向选取。公式由两次反射的乘积逐步旋转 \(\theta\) 得到。对单点块，\(\theta=\pi\)，正弦项恒为零，省去 \(u_j\)。

最后只在均匀态张成的空间内关于 \(E\) 反射，保持块内零和空间不动。每个错误块上的振幅都是
\[
 \frac1{\sqrt k}\left(2\,\frac{k-1+\cos(T\theta)}{k}-1\right)
     =\frac1{\sqrt k}\,\frac{k-2+2\cos(T\theta)}k.
\]
直接测量块号即得式 (2)，对每个输入都相同。

**处理式 (1) 中最后一次的取整。** 令 \(\alpha=\arccos((k\nu-k+2)/2)\in[0,\phi_k]\)，\(T=\lceil\alpha/\theta\rceil\)。若 \(\alpha=0\) 可零次结束。否则当 \(n\ge2\)，
\(T\theta<\alpha+\theta\le\pi\)，当 \(n=1\) 则 \(T=1,\ T\theta=\pi\)。因此 \(v(T)\le\nu\)。对 \(k\ge3\)，还满足
\[
                   v(T)\ge(k-4)/k\ge-m_k\ge-\nu .
\]
所以即使 \(v(T)\) 越过零点，局部搜索的错误率仍不超过 \(\epsilon\)。

对 \(k=2,\ n\ge2\)，若 \(T\theta\le\pi/2\) 直接使用上式。若 \(T\theta>\pi/2\)，前 \(T-1\) 次照常查询，末次前将各块零和分量的振幅按比例 \(r\in[0,1]\) 留在活跃副本，余量放入闲置副本，块均匀方向仍全部活跃。末次之后标记所在块的均匀系数可取
\[
  \cos((T-1)\theta)\cos\theta
             -r\sin((T-1)\theta)\sin\theta .
\]
在 \(r=0,1\) 时分别非负和负，故可取零。未标记块均匀方向不变，闲置副本仍在原块中。按上面的读出，两块可完全区分，详见[末轮调节构造](capacity-three-half.md)。最后 \(k=2,n=1\) 时查询第一个地址一次即可确定块号。定理一得证。

## 6. 从等分转到不等分时要保留的方向

每块至多 \(N/k\) 时，取 \(R=k\)，式 (1) 右端是相同误差要求下所需查询次数的下界，式 (2) 右端是相同截止次数下错误率的下界。这些方向对奇数总长或没有真实 \(k\) 等分时也有效，只要按给出的公式定义实角度与允许区间。若存在真实等分，还可由[逐时比较定理](capacity-three-stop.md)得到相关推论。若每块至少 \(N/k\) 且 \(k\mid N\)，从等分向原问题转移，得到对应的上界。

更一般地，任意满足式 (3) 的 \(R\) 都给出式 (6)，可分别计算并取最强者。该式在零误差且等分时的转角尺度与 Senge [第 1 版第 2 页定理 5](https://hexagonmath.org/pdf/2612.04929v1#page=2)一致。Senge 还给出小平均错误的界。这里对任意允许的错误率直接使用同一有限转角和 Moenius 的极小值表达式，并给出可取等的局部区间。本章的几何证明只在所述区间给出一般的匹配上界。此前本系列的《任意有限块长和查询次数下分块搜索的精确解》另用逐轮对偶处理等长块的全部整数预算。两项推导都待复核，未对文献优先权作断言。
