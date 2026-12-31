# 各种槽数下的实阈值与平均节省次数

2026 年 12 月 29 日。RuoyuLiu，依据[相位补全计划](plan-full-phase.md)。文中的读出角与相位沿用[前稿第 8 章](para-phase.md)。

## 1. 三种情形对应的同一个系数

固定 \(K\ge3,\ k=K-1,\ 2\le m<n\)，令 \(L=Kn/m\to\infty\)，允许 \(m\) 随 \(n\) 改变。记
\[
 e=L^{-1/2},\quad \theta=\arcsin e,\quad \beta=\arcsin(\sqrt K\,e),\qquad
 Y=\frac{\phi_c}{2\beta},\quad r_0=\{Y-1/2\},\quad
 w=2\|Y\|_{\mathbb Z}=|1-2r_0| .
\]
设 \(j=m\bmod K\)，令
\[
 R=\sqrt{H_-/H_+}=\frac1m\sqrt{\frac{j(K-j)}{k}}\le\frac1{\sqrt2}.
\]
此处 \(R\) 为比例参数，后文以不同记号区分[补全公式](complete.md)中局部后缀的系数。取目标 \(P\in(P_c,1]\)，其中
\[
 a=\sqrt{k/K},\quad P_c=1-\frac{(K-2)^2}{Kk},\quad
 x=\arccos\sqrt{1-P},\quad \psi_c=\arccos\frac{K-2}{\sqrt{Kk}} .
\]
在单块限制下，记实阈值为 \(B_L\)。一般并行算法的实阈值取为
\[
 T_L=\ell+1+\frac{x-\arccos(a d_0)}{2\theta},
\]
其中 \(d_0\) 在比例条件失败时按补全公式式 (2) 取值，在其余情形按该稿第 9 节末的式子取值。两个实阈值都只对全局前缀作实数延拓，局部步骤仍按整数计。

**定理 1。** 固定任意 \(P_{\min}>P_c\)。对 \(P_{\min}\le P\le1\)，充分大 \(L\) 下有
\(Q_{\rm all}=\lceil T_L\rceil,\ Q_{\rm one}=\lceil B_L\rceil\)，且
\[
 \boxed{\quad B_L-T_L=\frac{k}{L}\mathcal G_R(w)
 +O_{K,P_{\min}}(L^{-3/2}) .\quad}\tag{1}
\]
这里
\[
 \begin{aligned}
 \mathcal G_R(w)
 &=\frac{1-w^2}{4}-\frac{[R-w]_+^2}{2}
                  +\frac{[2R-3w]_+^2}{12}\\
 &=\begin{cases}
 1/4-R^2/6,&0\le w\le 2R/3,\\
 (1-w^2)/4-(R-w)^2/2,&2R/3\le w\le R,\\
 (1-w^2)/4,&R\le w\le1.
 \end{cases}
 \end{aligned}\tag{2}
\]
余项对所有上述 \(m,n\) 一致。当 \(R>0\) 时，系数在一段长度为 \(2R/3\) 的相位区间内为常数。两个接点处函数和一阶导数均连续。除 \(w=1\) 之外系数严格为正。

## 2. 从末差损失到阈值损失

本节用 \(A,B,c,M,S,F,G,Q,J,D,u,p,r\) 表示[补全公式第 1 节](complete.md)的量，用 \(P'=p+Mr\) 代替该处的 \(P\)。设 \(B_c=B(\phi_c)>0\)，则
\[
 \sqrt{B^2+c^2}=B_c+O_K(e),\qquad
 B_c=\sin\psi_c/a .
\]
令 \(d_*=Ap-\sqrt{B^2+c^2}\sin(2\theta)\) 表示忽略比例限制时的理想差。按[前稿第 8 章](para-phase.md)，相应实阈值为
\[
 R_L=\ell+1+\frac{x-\arccos(a d_*)}{2\theta}.
\]
事实上 \(\arccos(a d_*)=\arccos(aA)+2\theta\) 对充分大的规模成立。

**完整旋转的损失。** 定义 \(d_{\rm f}=Ap-cu-Br\)，
\(\lambda=\arcsin\sqrt{H_-},\ \lambda_*=\arcsin\sqrt{H_*}\)。
前稿式 (1) 的证明给出
\[
 \lambda=\sqrt k R e+O_K(e^3),\qquad
 \lambda_*=\sqrt k w e+O_K(e^2).
\]
完整分支相对理想分支的差为
\[
 d_{\rm f}-d_*=\sin(2\theta)\sqrt{B^2+c^2}\,(1-\cos(\lambda-\lambda_*)).
\]
若比例条件成立就直接用 \(d_*\)。故在考虑部分旋转之前，差值正好由上式中的 \(\lambda-\lambda_*\) 换为正部得到。即
\[
 kB_c e^3[R-w]_+^2+O_K(e^4).
\]
这个表达式在比例条件恰好切换处仍有效，因为正部函数为 Lipschitz 函数。

**部分旋转又能消去多少。** 若 \(H_-\le H_*\)，则 \(Bu\le cr\)，故 \(Gu-cP'=M(Bu-cr)-Au-cp\le0\)。因此只要 \(Gu>cP'\) 就必定进入部分分支。写 \(d_{\rm p}=(FJ-QD)/S\)。直接相减并有理化得
\[
 d_{\rm f}-d_{\rm p}
 =\frac{QD-GP'-Scu}{S}
 =\frac{(Gu-cP')^2}{QD+GP'+Scu}.
\]
在实际分支中，分子换为 \([Gu-cP']_+^2\) 即可。用
\[
 \begin{gathered}
 M=e^{-1}+O_K(e),\quad S=e^{-2}-k,\quad G=B_c/e+O_K(1),\\
 c=B_c\sqrt k\,w e+O_K(e^2),\quad
 u=2\sqrt k\,R e^2,\quad r=2e+O_K(e^3),\\
 P'=3+O_K(e^2),\quad D=3+O_K(e^2),\quad Q=B_c/e+O_K(1)
 \end{gathered}
\]
得到
\[
 \frac{[Gu-cP']_+^2}{QD+GP'+Scu}
 =\frac{kB_c}{6} e^3[2R-3w]_+^2+O_K(e^4).
\]
其中 \(u\) 的等式为精确式。所有近似均一致，因为 \(R,w\) 有界，\(B_c\) 是固定正常数，分母乘 \(e\) 后远离零。

**阈值。** 合并上述两段即得
\[
 d_0-d_*=k B_c e^3
 \left([R-w]_+^2-\frac16[2R-3w]_+^2\right)+O_K(e^4).
\]
实根 \(R_L\) 到两个分段端点的距离都随 \(\sqrt L\) 增长，故新根仍在同一中间区间。对反余弦用中值定理并代入 \(B_c=\sin\psi_c/a\) 得
\[
 T_L-R_L=\frac{d_0-d_*}{2 B_c e}+O_K(e^3).
\]
与前稿公式 \(B_L-R_L=k e^2 r_0(1-r_0)+O_{K,P_{\min}}(e^3)\) 相减，并用 \(r_0(1-r_0)=(1-w^2)/4\)，即得 (1)。展开正部平方即得 (2)。这一步不要求相位远离任何一个分界。

## 3. 对一段目标的平均次数

固定 \(K\ge3,m\ge2\) 与一个正长度闭区间 \(I\subset(P_c,1]\)。以区间上的均匀分布抽取一次目标 \(P\)。对每个整数 \(n\) 用这个相同的目标比较两种模型。记
\[
 \mathcal M(X)=\frac1{|I|}\int_I
 \#\{m<n\le X:Q_{\rm all}(n,P)<Q_{\rm one}(n,P)\}\,dP .
\]

**定理 2。** 用自然对数，有
\[
 \boxed{\quad
 \mathcal M(X)=\frac{k m}K
 \left(\frac16-\frac{5 R^3}{54}\right)\log X
 +C_{K,m,I}+O_{K,m,I}(X^{-1/2}).\quad}\tag{3}
\]
这里 \(C_{K,m,I}\) 是与截断点 \(X\) 无关的常数。如果只比较可预先等长分组的规模 \(n=mb\)，则按有效块长 \(2\le b\le X\) 统计时，主项的系数为 (3) 除以 \(m\)。当 \(m=1\) 时两模型恒同，不能代入本式。

**证明。** 固定充分大的 \(n\)，令 \(\mathcal S_n\) 为在 \(I\) 中能省一轮的目标集合。两模型的差距至多为一轮。按式 (1)，令
\[
 h=\frac{k}{L}\mathcal G_R(w),\qquad
 \varepsilon=C_{K,I} L^{-3/2}
\]
并取足够大的余项常数。当 \(T_L(P)\) 到其上整的距离严格小于 \([h-\varepsilon]_+\) 时必能节省一轮。反之能节省一轮必要求该距离严格小于 \(h+\varepsilon\)。这两个判据把 \(\mathcal S_n\) 夹在两组短区间之间。

令 \(v=T_L(P)\)，则 \(P=\sin^2(x)\)，其中 \(x=\arccos(a d_0)+2\theta(v-\ell-1)\)。对固定 \(n\)，\(d_0\) 与目标无关。所以密度为 \(2\theta\sin(2x)\)，导数绝对值至多 \(8\theta^2\)。按[前稿第 9 章第 3 节](para-frequency.md)的尾部积分，完整单位区间共有 \(O_I(1/\theta)\) 个，每个的误差为 \(O(\theta^2(h+\varepsilon))\)。首尾两个不完整区间总误差为 \(O(\theta(h+\varepsilon))\)。故即使在端点 \(P=1\) 处也有
\[
 |\mathcal S_n|/|I|=h+O_{K,I}(L^{-3/2}).
\]

对固定 \(m,K\)，相位 \(w_n\) 由 \(Y_n=\gamma\sqrt n+O_{K,m}(1/\sqrt n)\) 给出，\(\gamma=\phi_c/(2\sqrt m)\)。在每个区间 \(i\le\gamma\sqrt n<i+1\) 内按平方函数反解计数，得相位落入任意给定区间的个数与预测比例乘段长之差为 \(O_{K,m}(1)\)，见前稿第 8 章第 1 节。这里从单位区间到 \(w=2\|Y\|_{\mathbb Z}\) 的映射保持均匀分布。对分段光滑且单调的 \(\mathcal G_R\) 作超水平集积分，得到
\[
 \sum_{m<n\le X}\mathcal G_R(w_n)=\mu X+O_{K,m}(\sqrt X),
 \qquad
 \mu=\int_0^1\mathcal G_R(w)\,dw
 =\frac16-\frac{5R^3}{54}.
\]
对这个和进行分部求和，每项除以 \(n\)。误差部分在无穷远的积分收敛，截断后尾项为 \(O_{K,m}(X^{-1/2})\)。同样，上一段 \(O_{K,I}(L^{-3/2})\) 余项的尾和也是这个阶。代入 \(L=Kn/m\) 即得 (3)。若只用 \(n=mb\)，则相位按 \(\sqrt b\) 同样分段计数，权重变为 \(1/(Kb)\)，故得到所述系数。

**分支各自的覆盖率。** 同一计数法另给出全部比例条件成立、比例条件失败且取完整旋转、取部分旋转三类块长的自然密度，依次为
\[
 1-R,\qquad R/3,\qquad 2R/3 .
\]
具体地，两处判定只在 \(w\) 距 \(R\) 或 \(2R/3\) 为 \(O_K(e)\) 时可能不同于极限分支。每个完整相位周期只多出 \(O_{K,m}(1)\) 个待判整数，所以三项计数误差皆为 \(O_{K,m}(\sqrt X)\)。该结论指选择哪条精确公式，不意味着这条分支在有限规模一定能使整数轮数下降。

**适用范围。** 上式解决区间平均问题，对某个事先指定的目标，尤其保证答对，仍不能由平均次数直接推出节省一轮会无限多次发生。前稿第 9 章的逐目标上界和拓扑稠密性仍成立。
