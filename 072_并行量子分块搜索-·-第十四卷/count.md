# 哪些块长会让查询次数的估算差一步

2026 年 12 月 29 日。RuoyuLiu，供本地复核。对应[计数计划](plan-count.md)。

固定块数 \(K\ge2\) 和要求的成功率 \(1/K<P\le1\)。在每块有 \(b\) 个位置、唯一标记的标准量子位查询问题中，最小查询上限为 \(Q_b=Q_K(b,P)\)。给定固定的目标成功率，哪些规模的实际查询数小于渐近主项直接向上取整的答案？哪些规模的实际查询数又严格大于连续角度下界向上取整的答案？

[Moenius 第 7.3 节的原表](https://zenodo.org/records/25481936/files/Moenius_partial_search.pdf#page=26)记录了零错误时第一类例外，并提出更精细的近整数判据。本文利用[整数阈值展开](second-integer.md)，证明两类例外在任意固定代数成功率下的计数公式。还给出非代数成功率的完整有理与无理分类。这里按块长计数，\(N=Kb\)。

## 1. 主结果

定义 \(a=\sqrt{(K-1)/K},\ c=(K-2)/K,\ d=\sqrt{1-P}\)，令 \(P_c=1-(c/a)^2\)。记
\[
 (\alpha,\phi)=
 \begin{cases}
 \displaystyle\left(0,\arccos\frac{d/a-c}{1-c}\right),&P\le P_c,\\[4pt]
 \displaystyle\left(\arcsin(c/a)-\arcsin d,\arccos\frac{c}{1+c}\right),&P>P_c .
 \end{cases}
\]
定义块长尺度的常数
\[
 v=\frac{\sqrt K\,\alpha+\phi}{2},\qquad
 A=\frac{\alpha/\sqrt K+\phi}{12},\qquad w=\frac{2A}{v}.
\]
有 \(0<w\le1/3\)，恰在 \(\alpha=0\) 取上端。下文 \(A\) 是以 \(b\) 为规模的二阶系数，等于按 \(N\) 计算的 \(A_*/\sqrt K\)。记两个取整值
\[
 M_b=\lceil v\sqrt b\rceil,\qquad
 L_b=\left\lceil\frac{v}{\arcsin(1/\sqrt b)}\right\rceil .
\]
以整数 \(2\le b\le B\) 为范围，定义 \(E(B)\) 为 \(Q_b<M_b\) 的个数，\(F(B)\) 为 \(Q_b>L_b\) 的个数。

**定理 1。** 对固定 \(K,P\)，充分大 \(b\) 满足
\[
 M_b-1\le L_b\le Q_b\le M_b .
\]
若 \(1/v^2\) 为无理数，则
\[
 \boxed{\begin{aligned}
 E(B)&=2A\sqrt B+o(\sqrt B),\\
 F(B)&=\left(\frac v3-2A\right)\sqrt B+o(\sqrt B)
       =\frac{(K-1)\alpha}{6\sqrt K}\sqrt B+o(\sqrt B).
 \end{aligned}}\tag{1}
\]
**每个代数成功率都满足这一无理数条件。** 这涵盖所有有理成功率，包括零错误。在上述无理条件下，两类例外在充分大规模下互斥，且各自的自然密度均为零。第一类有无穷多项，第二类在 \(P>P_c\) 时也有无穷多项。\(P\le P_c\) 时 \(F(B)=0\)，因为[早段精确解](curve.md)对每个规模都成立。

特别地，若改按总位置数 \(N\le X\) 计数，(1) 右边应把 \(\sqrt B\) 换成 \(\sqrt{X/K}\)。例如四块零错误，\(\phi=\arccos(1/3)=2\alpha\)，故 \(v=\phi,\ w=5/24\)。在两种估计给出不同整数的全部块长中，实际答案取低端的极限占比为 \(3w=5/8\)，取高端为 \(3/8\)。

## 2. 每个整数预算至多一个候选

记 \(\beta_b=\arcsin(1/\sqrt b)\)。早段有 \(Q_b=L_b\)，晚段使用[整数阈值展开第 1 节](second-integer.md)。合并得到
\[
 Q_b=\left\lceil v\sqrt b-\frac{A}{\sqrt b}+O_{K,P}(b^{-1})\right\rceil,
 \qquad
 \frac{v}{\beta_b}=v\sqrt b-\frac{v}{6\sqrt b}+O_{K,P}(b^{-3/2}).
 \tag{2}
\]
第二式由反正弦泰勒展开得到。由于 \(A>0\) 且有[角度下界](curve.md)，立即得到定理 1 的整数链。所有 \(O\) 项均在取整内部使用。

对每个充分大的正整数 \(m\)，置
\[
 x_m=m^2/v^2,\qquad b_m=\lfloor x_m\rfloor+1,\qquad
 \Delta_m=b_m-x_m=1-\{x_m\}\in(0,1].
\]
即使 \(x_m\) 是整数，仍严格取下一个整数。对 \(M_b=m+1\) 的块长有 \(b>x_m\)，且 \(M_b>L_b\) 当且仅当
\[
 b\le \csc^2(v/m)=x_m+\frac13+\frac{v^2}{15m^2}+O_{K,P}(m^{-4}). \tag{3}
\]
所以充分大 \(m\) 时只有 \(b_m\) 可能使两端不同。反过来 \(M_{b_m}=m+1\) 对充分大的 \(m\) 总成立，各 \(b_m\) 也互异。在此处
\[
 v\sqrt{b_m}-\frac A{\sqrt{b_m}}-m
 =\frac{v^2}{2m}(\Delta_m-w)+O_{K,P}(m^{-3}).
\]
结合 (2) 内部的 \(O(m^{-2})\)，存在常数 \(C>0\)，使
\[
 \Delta_m<w-C/m\Longrightarrow Q_{b_m}=m,\qquad
 \Delta_m>w+C/m\Longrightarrow Q_{b_m}=m+1 .\tag{4}
\]
有限个初值与上端截断只改变 \(O(1)\) 项。事实上 \(b_m\le B\) 等价于 \(m<v\sqrt B\)，这里 \(B\) 按整数取。

## 3. 无理参数的计数

若 \(\rho=1/v^2\notin\mathbb Q\)，则 \(\{\rho m^2\}\) 在单位区间等分布，这里采用 [Weyl 多项式等分布定理](https://math.ucla.edu/~allenlin/documents/classpapers/EquidistributionOfPolynomialSequencesOnTheTorus.pdf#page=1)。故 \(\Delta_m\) 也等分布。对任意固定的 \(\eta>0\)，除有限项外，(4) 中不确定的所有下标都落在 \([w-\eta,w+\eta]\)，其上密度至多 \(2\eta\)。令 \(\eta\downarrow0\)，得到 \(Q_{b_m}=m\) 的下标密度为 \(w\)。同理 (3) 给出 \(L_{b_m}=m\) 的下标密度为 \(1/3\)。以候选总数 \(v\sqrt B+O(1)\) 相乘，得
\[
 E(B)=v w\sqrt B+o(\sqrt B),\qquad
 E(B)+F(B)=v\sqrt B/3+o(\sqrt B).
\]
这就证明 (1)。这里只需固定区间的等分布定理，没有将其直接当作缩小区间的相对误差估计。

若 \(P\) 是代数数，定义 \(\alpha\) 与 \(\phi\) 所需各角的正弦、余弦均为代数数。每个这样的实角 \(\xi\) 可写成 \(-i\log(\cos\xi+i\sin\xi)\)，取相应的对数分支。因此 \(v>0\) 是代数数的对数的非零代数系数线性组合。由 [Baker 的线性形式定理](https://www.cambridge.org/core/journals/mathematika/article/abs/linear-forms-in-the-logarithms-of-algebraic-numbers-iii/C3A7D8C6F454E237D6A3FBAD8DBD006D)，\(v\) 是超越数，\(\rho\) 必为无理数。

**例外中的偏差。** 对 \(Q_b<M_b\) 的块长，考察
\[
 D_b=\sqrt b\,(v\sqrt b-Q_b).
\]
因为 \(b=b_m\) 且 \(D_b=(v/2)\Delta_m+O_{K,P}(m^{-2})\)，在这些例外中 \(D_b\) 的经验分布趋于 \([0,A]\) 上的均匀分布。等价地，对任意 \(0\le y\le A\)，其中 \(D_b\le y\) 的极限比例为 \(y/A\)。这是因为除零密度的下标外，例外等价于 \(\Delta_m<w\)。同理当 \(\alpha>0\)，在 \(Q_b>L_b\) 的例外中，\(\sqrt b(v\sqrt b-L_b)\) 趋于 \([A,v/6]\) 上的均匀分布。两个结论均以 \(b\le B\) 中相应例外总数为分母。

## 4. 有理参数与端点

若 \(\rho=p/q\) 为最简正分数，令
\[
 H(x)=\frac1q\,\#\{0\le j<q:\ 1-\{p j^2/q\}\le x\}.
\]
**定理 2。** 此时有
\[
 \boxed{\begin{aligned}
 E(B)&=v H(w)\sqrt B+O_{K,P}(1),\\
 F(B)&=v[H(1/3)-H(w)]\sqrt B+O_{K,P}(1).
 \end{aligned}}\tag{5}
\]
若一类的系数为零，则这类例外只出现有限次。

证明只需处理边界。序列 \(\Delta_m\) 按 \(q\) 周期重复。由 (3) 的正修正项，\(\Delta_m=1/3\) 应计入两端不一致的情形。若 \(\alpha=0\)，有 \(w=1/3,\ Q_b=L_b\)，故全部计入第一类。若 \(\alpha>0\)，
\[
 w=\frac{1}{3K}+\frac{(K-1)\phi}{6K v}.
\]
此时 \(v\) 为非零代数数，而 \(\phi=\arccos((K-2)/(2(K-1)))\) 是超越数，仍由上节的对数定理得到。因此 \(w\) 不可能等于任一有理的 \(\Delta_m\)。有限种周期值距 \(w\) 有正间隔，(4) 最终确定每一项。周期平均即证 (5)。

例如对 \(K=3\)，令 \(\phi=\arccos(1/4)\)，取
\[
 \alpha=(2-\phi)/\sqrt3,\qquad
 P=\cos^2(\arcsin(1/\sqrt6)-\alpha).
\]
有 \(0<\alpha<\arcsin(1/\sqrt6)\)，可由 \(\phi\in(1.31,1.32)\) 和 \(\arcsin(1/\sqrt6)>1/\sqrt6\) 验证。这里 \(v=1,\ \Delta_m=1\)，两类例外都只有有限个。故不带算术条件的“所有固定目标都有无限多例外”是错误的。

## 5. 适用边界

计数中的逻辑顺序是从精确查询问题得到渐近误差区间，再按该区间计数。若只知道 \(Q_b=v\sqrt b+o(\sqrt b)\)，不能推出 (1)。定理也没有给出任何具体规模下余项的数值上限。单个输入仍应使用[精确判据](exact.md)。关于何时需要过渡查询，另见[相位分析](phase.md)。
