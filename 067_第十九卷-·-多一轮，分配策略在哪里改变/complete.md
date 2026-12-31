# 比例条件失败时的完整解

2026 年 12 月 29 日。RuoyuLiu，依据[补全计划](plan-full-parallel.md)。本文是《跨块并行查询能省几轮》的续稿。前稿第 10 章中的未决区间是本章出发点。

## 1. 有限并行成功率公式

把 \(N=Kn\) 个位置等分成 \(K\) 个块，恰有一处标记。每轮允许 \(m\) 个同时作用的标准位查询，轮间允许任意已知操作、辅助空间及自适应控制，输出标记所在块。以 \(P_T\) 表示最多 \(T\) 轮的最优最坏输入成功率。本文与[前稿第 3 章](para-curve.md)合起来处理 \(K\ge3,\ 2\le m<n\) 的全部预算。单槽有[单查询公式](exact.md)，双块及整块查询的边界由[双块稿](parallel.md)和[全局段稿](para-global.md)给出。故合并后覆盖 \(K\ge2,\ 1\le m\le n\) 的全部情形。

设
\[
 k=K-1,\quad L=N/m,\quad M=\sqrt{L-K},\quad
 \rho=m/n,\quad \theta=\arcsin(1/\sqrt L),\quad \delta=2\arcsin\sqrt\rho .
\]
记 \(\phi_c=\arccos((K-2)/(2k))\)，令 \(\ell\) 为距
\(\arccos(\cos\phi_c\cos(\delta/2))/\delta\)
最近的整数，等距时取较小者。写
\[
 G_*=\left\lceil\frac{\pi/2-\theta}{2\theta}\right\rceil,\qquad
 A(y)=\frac{K-2+2\cos y}K,\quad
 B(y)=\frac{2\sin y}{\sqrt K},\quad C(y)=\frac{K-2-2k\cos y}K .
\]
取 \(\phi=\ell\delta\)，简记 \(A=A(\phi),\ B=B(\phi),\ C=C(\phi),\ c=|C|/\sqrt k\)。有
\(A^2+B^2+c^2=K/k\)。令 \(j=m\bmod K\)，
\[
 H_-=\frac{j(K-j)}{m(N-m)},\quad
 H_+=\frac{k}{L-1},\quad H_*=\frac{c^2}{c^2+B^2}.
\]
已知 \(H_*\le H_+\)。对 \(T\le\ell\)，前稿给出 \(P_T=1-(k/K)[A(T\delta)]_+^2\)。对 \(T\ge G_*\)，有 \(P_T=1\)。对中间预算 \(\ell<T<G_*\)，若 \(H_-\le H_*\)，前稿亦给出了精确解。下文专门处理剩下的情况
\[
 \ell<T<G_*,\qquad H_->H_* .\tag{1}
\]

第一轮作最均分查询时的三层长度写成
\[
 p=1-2/L,\qquad u=\sqrt{(1-p^2)H_-},\qquad r=\sqrt{(1-p^2)(1-H_-)}.
\]
定义
\[
 \begin{aligned}
 S&=1+M^2=L-k,\quad F=MA+B,\quad G=MB-A,\quad Q=\sqrt{G^2+Sc^2},\\
 J&=Mp-r,\quad P=p+Mr,\qquad D=\sqrt{S-J^2}=\sqrt{P^2+Su^2}.
 \end{aligned}
\]
注意 \(G\) 与饱和轮数 \(G_*\) 不同，\(P\) 是振幅组合。下式只需选一次分支，与总预算无关。
\[
 d_0=
 \begin{cases}
 Ap-cu-Br,&Gu\le cP,\\[2pt]
 (FJ-QD)/S,&Gu>cP .
 \end{cases}\tag{2}
\]

**定理。** 在 (1) 的条件下，置
\(\alpha=2(T-\ell-1)\theta\)。最优值为
\[
 \boxed{\quad
 P_T=1-\frac{k}{K}
 \left[d_0\cos\alpha-\sqrt{K/k-d_0^2}\sin\alpha\right]_+^2 .
 \quad}\tag{3}
\]
这给出任意辅助空间下的上下界及取等构造。所有预算可以共用同一个 \(d_0\)。特别地，当 \(d_0>0\)，中间区间在成功率达到一之前，读出角从 \(\arccos(\sqrt{k/K}\,d_0)\) 起每轮增加 \(2\theta\)。

**构造概要。** 先做 \(T-\ell-1\) 轮全局查询，调整三层质量比例。随后做一轮最均分的查询，每个扇区都把槽尽量分散到各块。最后做 \(\ell\) 轮单块查询。式 (2) 第一支使用完整的块内旋转。第二支在第一次块内旋转时允许第二层有一部分质量闲置。达到一之后可少用角度或混合闲置。各扇区允许相干组合，查询地址可以叠加。一般均分扇区未必只在三维子空间中反射，第 3 节直接在完整输入空间给出所需映射。

## 2. 只涉及输入参数的不等式

由 (1)，\(G_*\ge3\)，故 \(\theta<\pi/10\)，\(L>10\)。有 \(p>0,\ u>0,\ r>0\)。设
\[
 A_1=A(\phi-\delta),\qquad B_1=B(\phi-\delta),\qquad
 C_1=C(\phi-\delta),\qquad R=A_1+MB_1 .
\]
前稿第 3 章的选取规则给出 \(0<\phi<\pi,\ \phi-\delta<\phi_c\)，所以 \(C_1<0,\ A_1>0,\ R>0\)。将一次块内反射作用在末差函数上，或直接代入加角公式，有
\[
 \begin{aligned}
 F&=M A_1-B_1,\qquad Q^2=R^2+SC_1^2/k,\quad F^2+Q^2=SK/k,\\
 R&=((S-k)G+2S C)/L . \end{aligned}\tag{4}
\]

下面证明
\[
 L>3k/2,\quad A>0,\quad G>0,\quad F>0,\quad J>0,\quad
 |S-k|u<\sqrt k\,P .\tag{5}
\]
若 \(\ell\ge2\)，则 \(\rho<K/(8k)\le3/16\)，见[前稿一轮界](para-one.md)。此时 \(L>8k\)，\(\phi<\pi/2+\delta/2\)，故 \(\cos\phi>-\sqrt\rho>-1/2\)，给出 \(A>0\)。又 \(\sin\phi\ge\sin\delta\)，因为 \(\delta\le\phi<\pi/2+\delta/2\)，且 \(\cos(\delta/2)\ge\sin\delta\)。所以 \(MB\ge4(1-\rho)>1\)，有 \(G>0\)。

若 \(\ell=1\)，则 \(A=1-4/L>0,\ B=4M/L,\ C=4k/L-1\)。从 \(m\ge2\) 得 \(H_-/H_+=j(K-j)/(km^2)\le1/2\)。若 \(m<K\)，直接用 \(j=m\)，若 \(m\ge K\)，用 \(j(K-j)\le K^2/4\)。假设 \(L\le3k/2\)，写 \(x=4k/L\ge8/3\)。由 \(H_*<H_-\le H_+/2\)，
\[
 \frac{(x-1)^2}{x^2}<\frac{M^2}{k+2M^2}.
\]
左边至少 \(25/64\)，右边因 \(M^2<k/2\) 而小于 \(1/4\)，矛盾。于是 \(G=3-4k/L>0\)。

综上 \(F>0\)，且 \(M^2=L-k-1>L/3-1>7/3\)，故 \(Mp>1\ge r\)。最后 \(u\le2\sqrt k/L,\ r\ge2M/L\)，所以 \(LP\ge L-2+2M^2=3L-2k-4\)。若 \(L\ge2k\)，有 \(2|S-k|=2(L-2k)<3L-2k-4\)。若 \(L<2k\)，则 \(2|S-k|<k<L-2\)，最后一步由 \(L>10,\ k<2L/3\) 得到。故 (5) 成立。

## 3. 均分查询前的比例为什么可行

把归一化输入 Gram 按全局均匀、块间零和、块内零和三个投影 \(\Pi_0,\Pi_1,\Pi_2\) 分解。三层长度指三层质量的非负平方根。记 \(e\) 为全局均匀单位向量，\(E\) 为含 \(m\) 个位置、各块数量尽量平均的集合，\(R_E\) 为在该集合上变号的反射。写
\[
 R_E e=p e+u v_1+r v_2,\qquad \Pi_i v_i=v_i,\quad \|v_i\|=1 .
\]
每个均分扇区中的向量同时按所有块置换和块内置换平均，得到不变 Gram。由[全局段稿第 3 节](para-global.md)，只要三层质量相同，就可用已知等距映射完成两步拼接。这里没有把 \(R_E\) 限制在三维空间。

考虑下列两种向量 \(f\)，及其反射 \(\xi=R_E f\)。
\[
 \begin{cases}
 f=A e-c v_1-B v_2,&Gu\le cP,\\
 f=M e-v_2,&Gu>cP.
 \end{cases}
\]
**比例引理。** 对这两种选择，都有
\[
 H_-\ \le\ H_{\rm pre}:=\frac{\|\Pi_1\xi\|^2}
 {\|\Pi_1\xi\|^2+\|\Pi_2\xi\|^2}\ \le\ H_+ .\tag{6}
\]

**证明。** 均分集合在第 \(i\) 块有 \(m_i\) 个位置，令 \(t_i=1-2m_i/n\)。写 \(q=\lfloor m/K\rfloor\)，则 \(t_i\) 取两个值 \(1-2q/n\) 和 \(1-2(q+1)/n\)，两值之和记作 \(Q_0\)。这里 \(j>0\) 保证两值都出现。二者均非负，因为 \(q+1\le\lceil(n-1)/3\rceil\le n/2\)。令 \(T_0\) 表示逐块乘以 \(t_i\) 的算子。则
\[
 \Pi_1 R_Ee=(T_0-pI)e,\qquad \Pi_2R_Ee=(R_E-T_0)e .
\]
对第一种 \(f\)，
\[
 \xi=(b_0 I+b_1 T_0)R_E e-(B/r)e,\qquad
 b_0=A+cp/u,\qquad b_1=B/r-c/u .
\]
有 \(b_0>0,\ b_1>0\)，第二个正号来自 \(H_->H_*\)。并且 \(Gu\le cP\) 正好给出 \(b_1/b_0\le1/(Mr)\)。对第二种 \(f\)，对应系数为 \(b_0=M,\ b_1=1/r\)，常数向量项改为 \(-e/r\)。

令 \(w_i=(1-t_i^2)/K\)，有 \(\sum_i w_i=r^2\)。由于二值变量 \(t_i^2-Q_0 t_i\) 为常数，投影得
\[
 \frac{H_{\rm pre}}{1-H_{\rm pre}}
 =\frac{u^2(b_0+b_1Q_0)^2}{\sum_i w_i(b_0+b_1t_i)^2}.
\]
此比值随 \(b_1/b_0\) 非减，因为各 \(t_i\le Q_0\)。下端 \(b_1/b_0=0\) 给出 \(u^2/r^2=H_-/(1-H_-)\)。只需证明上端 \(b_1/b_0=1/(Mr)\) 处也满足所需上界。

若 \(2\le m<K\)，令 \(x=\sqrt{(n-m)/(n-1)}\)。只有 \(m_i=1\) 的块给出非零 \(w_i\)。于是把上端的比值除以 \(H_+/(1-H_+)=k/M^2\) 再开平方，得到
\[
 \sqrt{\frac{K-m}{km}}\,
 x\left(1+\frac1{2\sqrt{(n-m)(n-1)}/n+1-2/n}\right) .
\]
固定 \(n\)，后两因子之积形如 \(x+x/(a x+b)\)，其中 \(a,b>0\)，随 \(x\) 递增。取 \(m=2\) 时该乘积化为 \(2(x+1)/(x+2)\le4/3\)。所以整个表达式不超过 \(4/(3\sqrt2)<1\)。

若 \(m\ge K\)，则 \(Q_0-t_i\le1\)。同样除以 \(k/M^2\) 再开平方，结果至多为
\[
 \begin{aligned}
 \frac{M u}{\sqrt k\,r}\left(1+\frac1{Mr}\right)
 &\le\sqrt{\frac{H_-}{H_+}}
 \left(1+\frac{L}{2(L-1)(1-H_-)}\right).
 \end{aligned}
\]
这里用了 \(r^2=4(L-1)(1-H_-)/L^2\) 和 \(M^2=(L-1)(1-H_+)\)。由于 \(H_-/H_+\le1/(4k)\)，有 \((L-1)(1-H_-)\ge L-5/4\)，括号内小于二。上式因此小于一。比例引理得证。

**拼接公式。** 记 \(d=\langle e,\xi\rangle,\ D_f=\sqrt{\|f\|^2-d^2}\)。对任意 \(0\le\beta\le\alpha\)，取
\[
 \Delta=\sin\beta/D_f,\quad
 \Gamma=\cos\beta+d\Delta,\qquad w=\Gamma e-\Delta\xi . \tag{7}
\]
\(D_f>0\) 由上述第三层正性得到。向量 \(w\) 的均匀坐标为 \(\cos\beta\)，另两层质量之比满足 (6)。由全局段稿的可达区间，使用至多 \(T-\ell-1\) 轮即可制备与它匹配的三层质量。随后均分查询，得到
\[
 R_Ew=\Gamma(p e+u v_1+r v_2)-\Delta f.
\]
这一步紧接在全局段之后，可以改变三层比例，其均匀坐标也可能不再达到最小值。

## 4. 完整块内旋转分支的跨块一步

设 \(Gu\le cP\)。此时 \(c>0\)。式 (7) 的第一种 \(f\) 有 \(d=d_0,\ D_f=\sqrt{K/k-d_0^2}\)。先假定式 (3) 内未截断的量 \(v=d_0\cos\alpha-D_f\sin\alpha\) 严格为正。于是 \(d_0>0\)。取 \(\beta=\alpha\)，均分查询后的三层长度为
\[
 P_0=\Gamma p-\Delta A,\qquad Y_0=\Gamma u+\Delta c,\qquad
 R_0=\Gamma r+\Delta B .\tag{8}
\]
实际上 \(A P_0-cY_0-BR_0=v>0\)，故三者全为正。又
\[
 c/B<Y_0/R_0\le u/r\le\sqrt k/M .
\]
设势为 \(D^{(0)}=(A/P_0,-c/Y_0,-B/R_0)\)。三项严格递减。下面证明任何算法此时的势均不低于候选的势 \(v\)。

若 \(\Delta=0\)，这一步就是第一轮，[前稿第 10 章第 3 节](para-bridge.md)已经证明满槽均分可以同时最小化第一层、最大化第三层，故结论成立。若 \(\Delta>0\)，令 \(Z=1/\Delta\)，则 \(D^{(0)}+ZI\) 正定，三项分别是
\[
 Z\Gamma(p/P_0,\ u/Y_0,\ r/R_0).
\]
对任意变号集合 \(E'\) 和任意秩一项向量 \(w'\)，由加权 Cauchy–Schwarz，
\[
 |\langle e,w'\rangle|^2
 \le \langle R_{E'}e,(D^{(0)}+ZI)^{-1}R_{E'}e\rangle
 \langle R_{E'}w',(D^{(0)}+ZI)R_{E'}w'\rangle .
\]
因为逆矩阵权重递增，第一个因子仍由满槽均分取最大值，等于
\[
 (pP_0+uY_0+rR_0)/(Z\Gamma)=\cos\alpha/(Z\Gamma).
\]
对均分候选取等。对所有项相加，左边为步前均匀质量，至少是 \(\cos^2\alpha\)，候选恰为这个数。因此步后势不小于候选值 \(Z\Gamma\cos\alpha-Z=d_0\cos\alpha-D_f\sin\alpha=v\)。

## 5. 完整分支的第一轮块内旋转

在 (8) 处取 \(s=-\operatorname{sgn}(C)Y_0/\sqrt k\)。则
\[
 v=A P_0+C s-BR_0,\qquad
 P_0>|s| .
\]
最后一式由 \(A P_0\ge B R_0,\ R_0\ge M|s|,\ MB>A\) 得到。按前稿第 3 章的完整旋转公式，令
\[
 g=2(P_0-ks+M R_0)/L,\qquad
 p_1=P_0-g,\quad s_1=s+g,\quad r_1=Mg-R_0 .
\]
有 \(g>0\)。若 \(s<0\) 立即成立。若 \(s>0\)，则 \(C<0\)。当 \(\ell=1\) 这意味着 \(L>4k\)，当 \(\ell\ge2\) 已有 \(L>8k\)。故 \(M^2>k,\ M R_0\ge k s\)。

写 \(D_i\) 为 \(D^{(0)}\) 三项，令 \(\eta=2(A-C-MB)/(Lg)<0\)，该符号由前稿第 3 章式 (9) 前的三角恒等式给出。此时
\[
 \eta\ge D_1
 \quad\Longleftrightarrow\quad
 c(P_0+M R_0)\ge G Y_0
 \quad\Longleftrightarrow\quad cP\ge Gu .\tag{9}
\]
确切地，\((Lg/2)Y_0(\eta-D_1)=\Gamma(cP-Gu)\)。最后一步用了 \(P_0+M R_0=\Gamma P+\Delta G\)。这说明式 (2) 的分界与预算无关。由旋转的伴随关系，
\[
 C_1/k-D_1 s_1=(\eta-D_1)g,\qquad
 -B_1-D_2 r_1=(\eta-D_2)Mg .
\]
因 \(C_1<0,\ B_1\ge0,\ D_2<D_1<0\)，可知 \(s_1>0,\ r_1>0\)。再由
\(v=A_1p_1+C_1s_1-B_1r_1\) 得 \(p_1>0\)。设步后势为
\[
 D^+=(A_1/p_1,\ C_1/(ks_1),\ -B_1/r_1).
\]
于是 \(D_i^+\ge D_i\)，第一项利用 \(A_1>A,\ p_1<P_0\)。还有 \(D_2^+\ge D_1^+\)，因为
\[
 D_1^+=\eta+(D_1-\eta)s/s_1,\qquad
 D_2^+=\eta+(\eta-D_2)R_0/r_1 .
\]
当 \(s<0\)，用 \(|s|\le R_0/M\) 和 \(s_1-r_1/M=s+R_0/M\ge0\) 比较右端。其余情形直接成立。

前稿第 3 章配方 (11) 中的系数仍满足
\[
 \begin{aligned}
 b_0+k b_1+M^2 b_2&=0,\\
 b_1-b_0&=((K-2)/k-\eta(P_0+s))/g>0,\\
 b_2-b_1&=\big((\eta-D_2)R_0/M+(\eta-D_1)s\big)/g\ge0 .
 \end{aligned}
\]
第二层增量为零时，由 (9) 及步后公式，\(D_1=D_1^+=\eta\)，此时取 \(b_1=0\) 也成立。故该步的势比较对任意扇区成立，候选取等。

## 6. 部分旋转分支的几何下界

设 \(Gu>cP\)。令
\[
 \lambda=\arccos(J/\sqrt S),\qquad
 \mu=\arccos\left(F/\sqrt{SK/k}\right).
\]
由 (5) 与 \(D,Q>0\)，两角均在 \((0,\pi/2)\)。此时
\[
 d_0=\sqrt{K/k}\cos(\lambda+\mu),\qquad
 v=\sqrt{K/k}\cos(\lambda+\mu+\alpha).
\]
先设 \(v>0\)，则角度和小于 \(\pi/2\)，因为它严格小于 \(3\pi/2\)。令
\[
 Z=J\cos\alpha-D\sin\alpha>0,\qquad
 W=D\cos\alpha+J\sin\alpha>0 .
\]
于是 \(Z^2+W^2=S,\ v=(F Z-Q W)/S\)。

对任何算法，在还剩 \(\ell+1\) 轮时，均匀长度至少为 \(\cos\alpha\)。接着的任意一步后，设第一、三层长度为 \(p',r'\)。我们证明
\[
 M p'-r'\ge Z . \tag{10}
\]
把所有扇区秩一项作直和，记步前单位向量为 \(w\)，各反射的直和为 \(\mathcal R\)，各投影也按直和解释。令 \(e'\) 为 \(\Pi_0 w\) 的单位方向，\(z'\) 为 \(\Pi_2\mathcal R w\) 的单位方向，第三层为零时任取其单位方向。从均匀层出发，任意扇区的均匀反射系数至少为 \(p\)，第三层长度至多为 \(r\)。前稿第 10 章说明这两个极值均由均分实现。因此
\[
 \operatorname{Re}\langle e',\mathcal R(M e'-z')\rangle\ge J,\qquad
 \|\mathcal R(M e'-z')\|=\sqrt S .
\]

对实部内积按 \(e'\) 及其正交补作分解，得到
\[
 M p'-r'\ \ge\ \operatorname{Re}\langle w,\mathcal R(M e'-z')\rangle
 \ge J\cos\alpha-D\sin\alpha .
\]
再过一轮，设第一、三层长度为 \(\tilde p,\tilde r\)。使用这一步新的秩一项直和，令 \(y\) 为变号投影作用在步前向量上的结果。任一扇区的变号地址总计至多有 \(m\) 个，故每块内也至多有 \(m\) 个。逐块使用 Cauchy–Schwarz 再求和，结合全局支撑界，得到
\[
 \|\Pi_2 y\|^2\ge (1-m/n)\|y\|^2
 \ge M^2\|\Pi_0 y\|^2 .
\]
因此
\[
 M\tilde p+\tilde r\ \ge\
 M(p'-2\|\Pi_0 y\|)+2\|\Pi_2 y\|-r'
 \ \ge\ Z .\tag{11}
\]
这一步允许任意跨块集合。

**最佳比较点。** 取
\[
 p_1=\frac{M Z-R W/Q}{S},\qquad
 s_1=-\frac{C_1 W}{kQ},\qquad
 r_1=\frac{Z+M R W/Q}{S} .\tag{12}
\]
有 \(s_1,r_1>0\)。由 (4) 和 \(Z^2+W^2=S\) 得
\[
 p_1^2+k s_1^2+r_1^2=1,\quad M p_1+r_1=Z,\qquad
 A_1p_1+C_1s_1-B_1r_1=v.
\]
故 \(p_1>0\)。用第 5 节定义的 \(D^+\) 作势。其第二个系数为 \(D_1^+=-Q/W\)，且
\[
 A_1-D_1^+p_1=M h,\qquad -B_1-D_1^+r_1=h,\qquad
 h=(F+QZ/W)/S>0 .
\]
特别地 \(D_2^+>D_1^+\)。对任意算法此时的长度 \(\tilde p,\tilde r\)，步后势等于
\[
 D_1^+ + h\left(\frac{M\tilde p^2}{p_1}+
                       \frac{\tilde r^2}{r_1}\right)
 \ge D_1^+ + h\,\frac{(M\tilde p+\tilde r)^2}{M p_1+r_1}
 \ge D_1^+ + hZ = v .
\]
这样完成了对所有算法的比较，尚须证明比较点可达。

## 7. 部分旋转分支的取等构造

用第 3 节第二种 \(f\) 及 \(\beta=\alpha\) 做均分查询。此时式 (7) 有 \(d=J,\ D_f=D\)。均分查询后的三层长度为
\[
 P_0=\Gamma p-M\Delta,\qquad Y_0=\Gamma u,\qquad
 R_0=\Gamma r+\Delta .
\]
由 \(M P_0-R_0=Z>0,\ P_0+M R_0=\Gamma P,\ W=\Gamma D\) 得到正性。取
\[
 x=\frac{(k-S)P+L D R/Q}{2S\sqrt k} .\tag{13}
\]
下一轮单块反射的主动向量为 \((P_0,\Gamma x,R_0)\)，剩余第二层质量 \(\Gamma^2(u^2-x^2)\) 闲置。

**检查闲置量。** 令 \(t_0=D C/(\sqrt k Q)\)。由 \(Gu>cP\)，
\[
 u^2-t_0^2=(G^2u^2-c^2P^2)/Q^2>0,\qquad
 (DG/Q)^2-P^2=S(u^2-t_0^2).
\]
利用 (4) 把 (13) 改写为
\[
 x=t_0+\frac{(S-k)(u^2-t_0^2)}
 {2\sqrt k(DG/Q+P)} .
\]
由 (5) 得 \(|x-t_0|<u-|t_0|\)，所以 \(|x|<u\)。这是选择部分旋转的关键。如果 \(Gu=cP\)，则 \(x=t_0=\operatorname{sgn}(C)u\)，正好无闲置。此时 \(QD=GP+Scu\)，从
\(S(Ap-cu-Br)=FJ-GP-Scu\)
可知两支的 \(d_0\) 相同。

**反射的结果。** 置 \(g=2(P_0+\sqrt k\,\Gamma x+M R_0)/L\)。由单块反射的法向量 \((1,\sqrt k,M)/\sqrt L\)，第一、第三项取 \(p_1=P_0-g,\ r_1=Mg-R_0\)。则
\[
 M p_1+r_1=Z,\qquad
 p_1-M r_1=\Gamma P-Sg=-R W/Q .
\]
这就给出了 (12) 的第一、第三项。剩余总质量决定第二层，取正号即得 (12) 的第二项。该操作只用单块扇区及闲置，可由 Gram 分解实现。

## 8. 公共的完整局部后缀与读出

以上两支都在剩余 \(\ell-1\) 步时得到比较点 \((p_1,s_1,r_1)\)，其中三层质量是 \((p_1^2,k s_1^2,r_1^2)\)，各振幅严格为正。任意算法在势 \(D^+\) 下的值至少为 \(v\)，比较点取等。而 \(D_2^+\ge D_1^+\) 已经证明。

若 \(\ell=1\)，直接到达末端。否则使用完整的局部旋转，剩余总角为 \(\psi=\phi-\delta\)。先核对正性。末端第三振幅满足
\[
 r_f=r_1\cos\psi+(p_1-ks_1)\sin\psi/\sqrt K
 \ge r_1 A_1/2+p_1\sin\psi/\sqrt K>0 .
\]
中间一步用了 \(k B_1 s_1\le -C_1 r_1\) 及 \(2\cos\psi+C_1=A_1\)。第三振幅在中间角度处是两端的正系数线性组合。故第一振幅单调下降，第二振幅单调上升，最后 \(p_f-s_f=v>0\)，全程保持正性。

于是可直接沿用前稿第 3 章式 (8) 至 (11) 的局部势。具体地，剩余角为 \(y\) 时取
\[
 (D_0,D_1,D_2)=(A(y)/p',C(y)/(ks'),-B(y)/r'),
\]
其中 \((p',s',r')\) 是当前比较点。正性及 \(D_2\ge D_1\) 的初始条件使三项逐步非减，配方判据覆盖所有扇区，比较点每步取等。最后任意算法的非负振幅 \(\tilde p,\tilde s\) 满足
\[
 \frac{\tilde p^2}{p_f}-\frac{\tilde s^2}{s_f}\ge v,\qquad
 (\tilde p-\tilde s)^2\ge v
 \left(\frac{\tilde p^2}{p_f}-\frac{\tilde s^2}{s_f}\right)\ge v^2 .
\]
由[精确读出界](readout.md)，成功率至多为 \(1-(k/K)v^2\)，比较点能达到。这证明了 \(v>0\) 的部分。

## 9. 已能保证答对的情形

若 \(d_0>0\) 而 \(v\le0\)，可将式 (7) 中的 \(\beta\) 减到使
\[
 d_0\cos\beta-\sqrt{K/k-d_0^2}\sin\beta=0
\]
的角度。式 (6) 与全局段的可达性确保可以这样做。此时用 \(\beta\) 替换构造中的 \(\alpha\)，包括 \(Z,W,\Delta,\Gamma\) 的计算。完整分支仍有 \(P_0>0,\ P_0>|s|\)。部分分支中 \(\lambda+\mu+\beta=\pi/2\)，仍有 \(Z>0\) 和 \(P_0>0\)。末端 \(p_f=s_f\)，读出无误。

若 \(d_0\le0\)，取 \(\beta=0\)，即将均分查询放到第一轮。完整分支取第二层符号 \(s=-\operatorname{sgn}(C)u/\sqrt k\) 进行 \(\ell\) 次局部旋转，此时初始 \(p+s>0\)，因为 \(u/\sqrt k\le2/L<p\)。最终有符号差为 \(d_0\le0\)。部分分支取 \(Z=J,\ W=D,\ \Gamma=1\)，按 (13) 反射并使第二层为正。即使此步的第一振幅不为正，也有
\[
 p_1+s_1\ \ge\ p-g+|\sqrt k\,g-x|/\sqrt k
 \ \ge\ p-x/\sqrt k>0 .
\]
最后的 \(\ell-1\) 步保留此和，最终差值仍为 \(d_0\le0\)，这里用的是反射的有符号恒等式，与比较势的正性无关。两个分支均有 \(p_f^2-s_f^2\le0\)，与全程闲置的路径作相干直和，将该质量差调至零即可精确读出。式 (3) 的正部在此情形亦为零，证毕。

**由此得到的简化。** 对 \(\ell<T<G_*\) 的全部预算，可先算紧接在 \(\ell\) 轮之后的一个数，再用固定角速度推进。若 \(H_-\le H_*\)，这个数为
\[
 d_0=A\cos(2\theta)-\sqrt{B^2+c^2}\sin(2\theta).
\]
若 \(H_->H_*\)，用本文式 (2)。两者均可代入式 (3)。后一支取等所用的主动第二层比例与总预算无关。单槽须单独使用前卷公式，不能省去这里对 \(m\ge2\) 的限制。
