# 任意有限预算下的一族加权最优查询

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[拒答率计划](plan-unequal-angle-abstain.md)。本地研究稿，未经同行评审。

## 1. 一次选择支持所有竞争算法的下界

采用[读出引理](capacity-abstain-read.md)的三层长度。本章只处理 \(K\ge3,\ b\ge2\)，其余规模见[完整曲线](capacity-abstain-curve.md)。以下 \(R\) 在过渡式中临时表示第三层有符号长度，不表示拒答率。置
\[
 \begin{gathered}
 N=Kb,\quad h=K-1,\quad M=\sqrt{N-K},\quad S=\sqrt{N-1},\\
 \theta=\arcsin(1/\sqrt N),\quad \delta=2\arcsin(1/\sqrt b),\quad
 G=\left\lceil\frac{\pi/2-\theta}{2\theta}\right\rceil ,\\
 \phi_c(\lambda)=\arccos\frac{h-\lambda}{h(1+\lambda)},\qquad
 X=(p,\sqrt h\,s,r)^\top .
 \end{gathered}
\]

**加权最优定理。** 设 \(1\le T<G\)，先用 \(\lambda=1\) 执行本节选择规则。若末端有符号差值 \(v\le0\)，就能保证报对。若 \(v>0\)，则不能保证报对。后一情况下，对每个 \(0\le\lambda\le1\) 再用相同规则，可得到一条长度为 \(T\) 的路径，末端记作 \((p_*,\sqrt h\,s_*,r_*)\)，有 \(p_*>s_*>0\)。对使用任意查询策略、任意辅助空间的末端长度 \((p,\sqrt h\,s,r)\) 都有
\[
 \boxed{\begin{aligned}
  p^2-\mu s^2&\ge p_*^2-\mu s_*^2,\qquad \mu=\lambda p_*/s_* ,\\
  p-\lambda s&\ge p_*-\lambda s_* .
 \end{aligned}}                                                     \tag{1}
\]
第二行在 \(\lambda>0\) 时取等要求前两个长度分别相同。这里的目标从先前等块稿的 \(p-s\) 改成带连续参数的 \(p-\lambda s\)。关键变化在块内角度、过渡权重和第 5 节的正号检查。保留逐步证明，以便复核每一项边界。

**全局段。** \(j\) 次全局迭代产生
\[
 X_j:\qquad p=\cos(2j\theta),\qquad s=\sin(2j\theta)/S,\qquad r=Ms .
\]
可由位查询反射与全局均匀态反射相乘得到。\(1\le j\le T<G\) 时 \(p>s>0\)。若 \(j=G\)，因 \(2G\theta\in[\pi/2-\theta,\pi/2+\theta)\)，有 \(|p|\le s\)，由读出引理混合闲置，故至少有 \(G\) 次时总能准确完成。

**块内段。** 对任意起点 \((p,s,r)\)，\(n\) 次块内迭代保持 \(p+s\)，把 \(((p-hs)/\sqrt K,r)\) 旋转 \(\phi=n\delta\)。末态加权差值 \(p_* - \lambda s_*\) 为
\[
 v=A p+C s-B r,\qquad
 \begin{cases}
 A=(h-\lambda+(1+\lambda)\cos\phi)/K,\\
 B=(1+\lambda)\sin\phi/\sqrt K,\\
 C=(h-\lambda-h(1+\lambda)\cos\phi)/K .
 \end{cases} \tag{2}
\]
记 \(D_i\) 是以下三项，后文作为对偶权重。
\[
 D_1=A/p,\qquad D_2=C/(hs),\qquad D_3=-B/r .
\]
仅在三个坐标均正时使用。再记
\[
 W^-=p(D_1-D_2)+Mr(D_2-D_3),\qquad
 W^+=p(D_1-D_2)-Mr(D_2-D_3).
 \tag{3}
\]
上标减号表示检验前面的全局段，加号表示检验以后的块内段。

**选取规则。** 若 \(\lambda=0\)，直接返回全部全局迭代，此时 \(n=0,W^-=W^+=1\)。以下取 \(\lambda>0\) 并简记 \(\phi_c=\phi_c(\lambda)\)。从 \(n=0\) 开始，每轮令 \(j=T-n\)，用 \(X_j\) 作为块内段起点，角度为 \(n\delta\)。以下证明循环中始终 \(j\ge1\)、\(0\le n\delta<\phi_c\) 且 \(W^+\ge0\)。

1. 若 \(j=1\) 或 \(W^-\ge0\)，使用 \(j\) 次全局、\(n\) 次块内，返回 (2)。
2. 否则在 \(X_{j-1}\) 后试一次过渡。下式中 \(p,s,r=Ms\) 属于 \(X_{j-1}\)。用参数 \(-1\le\kappa\le1\) 定义
\[
 \begin{aligned}
 g&=2\big[p+(M^2+h\kappa)s\big]/N,\\
 P&=p-g,\qquad Y=\sqrt{s^2+g^2-2\kappa s g},\qquad R=M(g-s),\\
 J(\kappa)&=A+MB-(P-MR)\,\frac{C}{hY}.
 \end{aligned}\tag{4}
\]
\(A,B,C\) 仍按 \(n\delta\) 计算。这里 \(P\) 是过渡之后的第一分量。若 \(J(-1)\ge0\)，取唯一满足 \(J(\kappa)=0\) 的参数，使用 \(j-1\) 次全局、这一次过渡和 \(n\) 次块内，返回 \(v=A P+C Y-B R\)。
3. 若 \(J(-1)<0\)，把 \(n\) 加一，回到第 1 步。

过渡的实际操作很直接。令 \(e=(1,\sqrt h,M)/\sqrt N,\ \mathcal R=I-2ee^\top\)。在有符号的规范态系数中，全局一步是对 \(X\) 施加 \(\mathcal R\)，随后翻转第二、三项的符号。块内一步在反射前另翻转第二项。过渡只对
\[
 f=(p,\kappa\sqrt h\,s,r)
\]
施加反射，在正交的闲置分支保留第二项长 \(\sqrt{1-\kappa^2}\sqrt h\,s\) 的部分。两分支共用一个回答位。反射后合并各分量的长度，正是 (4)，其中第三项取绝对值。用到的过渡均有 \(R>0\)。具体实现见[读出引理第 3 节](capacity-abstain-read.md)。

## 2. 选取规则为何总能停止

初始 \(n=0\) 时 \(A=1,\ C=-\lambda,\ B=0\)，故 \(W^+>0\)。现在假设已处于循环中，\(j>1,\ W^-<0,\ n\delta<\phi_c\)，所以 \(C<0\)。当 \(\kappa=1\) 时，(4) 的 \((P,Y,R)\) 等于 \(X_j\) 的三个相应坐标，\(J(1)=W^-<0\)。并且在整个区间上 \(g>0\)，因为 \(M^2>h\)。\(P\) 的最小值在 \(\kappa=1\) 且为正。\(Y\) 也恒正，因为 \(Y^2=(g-\kappa s)^2+(1-\kappa^2)s^2\)，端点亦不为零。

有 \(P^2+hY^2+R^2=1\)，即使中间尝试的 \(R\) 为负也成立。故将 \(Y\) 看成 \(g\) 的函数时，
\[
 hY\,\frac{dY}{dg}=P-MR,\qquad
 \frac{d}{dg}\frac{P-MR}{Y}
 =-\frac{1+M^2}{Y}-\frac{(P-MR)^2}{hY^3}<0 .
\]
由 \(C<0\) 得 \(J\) 随 \(\kappa\) 严格递减。因此第 2 步的根存在且唯一。只要 \(J\le0\) 就有 \(P-MR<0\)，所以此时 \(R>0\)。这也说明了为什么无需对试算的每个点都假定正号。

剩下 \(J(-1)<0\) 的情况。此时 \((P,Y,R)\) 正是 \(X_{j-1}\) 后接一步块内迭代，\(Y=s+g\)。设这一步前后的权重分别按剩余角 \((n+1)\delta,n\delta\) 计算，用撇号代表步后。直接代入块内旋转有
\[
 D'_2-D_2=-\frac{2}{Ns}J(-1)=\frac{2}{NY}W^+_{\rm pre} .\tag{5}
\]
这里 \(W^+_{\rm pre}\) 在 \(X_{j-1}\) 上用新的剩余角计算。下节也会从反射得到此恒等式。由此 \(W^+_{\rm pre}>0\) 且 \(D_2<D'_2<0\)。因 \((n+1)\delta<\phi_c+\delta\le\pi\)，新角度必小于 \(\phi_c\)。循环性质已经保持。每次继续时 \(j\) 减一，故必定停止。

根的计算只需一个二次方程。置 \(d_0=P-MR,\ w_0=MP+R=Mp-Ms\)，后者与 \(g\) 无关。再令 \(L=A+MB,\ H=1+M^2\)。由 \(hY^2=1-(d_0^2+w_0^2)/H\) 以及 \(d_0 C=hYL\)，得
\[
 d_0=-\sqrt{\frac{h L^2(H-w_0^2)}{H C^2+hL^2}},
 \qquad g=\frac{p+M^2s-d_0}{H}. \tag{6}
\]
然后由 (4) 线性求出 \(\kappa\)。选择负根来自 \(d_0<0\)，没有平方造成的多解。

## 3. 一条能同时限制全部算法的证书

若 \(\lambda=1\) 的候选差值非正，块内段保持的和 \(p_*+s_*\) 为正，因而 \(|p_*|\le s_*\)，由读出引理得到无拒答零错。其余情形先证明 \(\lambda=1,v>0\) 的下界，排除准确完成。然后再对 \(0\le\lambda<1\) 使用同一证明。两次论证的共同条件是所选路径的末端满足 \(p_*>s_*\)。第二次论证中，若该条件失败，由于 \(p_*+s_*>0\)，又可混合闲置达到准确完成，矛盾。

用 \(D=\operatorname{diag}(D_1,D_2,D_3)\) 和 \(D'\) 表示单步前后的权重矩阵。若
\[
 D'-D\succeq0,\qquad \mathcal R D'\mathcal R-D\succeq0, \tag{7}
\]
则对**任意**可达单步，\(X^\top D X\) 不减。事实上主动分量按 \(\mathcal R\) 反射，其余分量闲置，分别应用第二、第一条不等式再相加即可。一般算法的必要性见[单步反射](capacity-abstain-read.md)第 3 节。

这里有一个简化。对选取规则给出的路径，若主动分量 \(f\) 满足
\[
 e^\top f\ne0,\qquad Df=\mathcal R D'\mathcal R f,\tag{8}
\]
则只要逐项证明 \(D'_i\ge D_i\)，就得到 (7)。因为第二个矩阵在 \(e^\perp\) 上的二次型与第一个相同，又以 \(f\) 为零向量，任意向量均可分解到这两部分。主动部分取等。若 \(D_i=D'_i\) 也覆盖每个有闲置质量的分量，则整步取等。

为便于使用 (8)，记 \(f'=\mathcal R f,\ \eta=e^\top f,\ \nu=e^\top D'f'\)。展开 (8) 得
\[
 \begin{aligned}
 (D'_i-D_i) f_i&=2e_i(\nu+\eta D'_i),\\
 (D'_i-D_i) f'_i&=2e_i(\nu+\eta D_i),\qquad e^\top Df=-\nu .
 \end{aligned} \tag{9}
\]
全局或块内的完整一步是正交变换 \(X'=U X\)，仅在反射前后改变相应分量的符号。只需令 \(DX=U^\top D'X'\)，便等价于 (8)。对块内段，(2) 给出的 \(DX=(A,C/\sqrt h,-B)\) 正是剩余迭代后差值的线性系数向量，因而自动满足此回推关系。代入 \(f=(p,-\sqrt h\,s,r), f'=(P,-\sqrt h\,Y,-R)\)，(9) 的第二分量正是 (5)，此处 \(J(-1)\) 理解为步后 \(W^-\)。

## 4. 过渡把两侧的权重接起来

若使用 (4) 的根，置
\[
 D'_1=A/P,\qquad D'_2=z=C/(hY),\qquad D'_3=-B/R .
\]
\(J=0\) 等于步后 \(W^-=0\)，即
\[
 P(D'_1-z)=MR(D'_3-z)>0 . \tag{10}
\]
这给出 \(D'_3>z\) 和步后 \(W^+>0\)。又 \(f'=(P,\sqrt h(\kappa s-g),-R)\)，故 (10) 等价于 \(\nu+\eta z=0\)。取
\[
 D_2=z,\qquad D_1-z=\frac Pp(D'_1-z),\qquad
 D_3-z=-\frac Rr(D'_3-z).
\]
于是 \((D-zI)f=(D'-zI)f'\) 垂直于 \(e\)，所以 (8) 成立，且 \(\eta=\sqrt N g/2>0\)。由 \(0<P<p\) 和 (10)，三项权重均不减，唯一可能闲置的第二项权重不变。进一步，步前 \(D_1>D_2>D_3\)，且
\[
 p(D_1-D_2)=Mr(D_2-D_3)>0 .
\]
所以步前 \(W^+=0,\ W^->0\)。这一步同时给出了前段与后段需要的两组符号条件。

## 5. 块内段只需检查第一步

若 \(n=0\)，本节没有要检查的步。否则在块内段起始点 \((p,s,r)\)，有 \(W^+\ge0,\ p,s,r>0\)，剩余角 \(\phi<\phi_c\)。将这一段按真实旋转连续插值，已转过的角记为 \(x\in[0,\phi]\)，终点第三坐标为
\[
 r_f=r\cos\phi+(p-hs)\sin\phi/\sqrt K .
\]
先证明 \(r_f>0\)。

若刚经过过渡，由 (10) 有 \(D_3>D_2\)，即 \(-Cr>hsB\)。因 \(\cos\phi=(h-\lambda-KC)/(h(1+\lambda))\)，
\[
 r_f=\frac{(h-\lambda-KC)r/h+(p-hs)B}{1+\lambda}
 >\frac{(h-\lambda)r/h+(p+s)B}{1+\lambda}>0 .
\]
若起点是 \(X_j\)，则 \(r=Ms,\ p>s\)。只需证 \(M\sqrt K\cot\phi\ge K-2\)。当 \(b\ge4\) 时，
\[
 M\sqrt K\cot\phi
 \ge M\sqrt K\cot\phi_c(1)
 =\frac{M(K-2)}{\sqrt{3K-4}}\ge K-2 .
\]
若 \(b=2\)，\(\delta=\pi/2\)，不可能 \(n\ge1\)。若 \(b=3\)，由于 \(\cos\delta=1/3\) 和 \(0<\delta\le\phi<\phi_c\)，只能是 \(K=3,\ n=1\)。此时 \(M\sqrt K\cot\phi=3/2\)，结论也成立。

旋转全程第三分量为正，因为 \(r(x)\) 是两个正端值以 \(\sin(\phi-x)/\sin\phi,\sin x/\sin\phi\) 为系数的组合。有
\[
 \frac{dp}{dx}=-r(x)/\sqrt K,\qquad
 \frac{ds}{dx}=r(x)/\sqrt K .
\]
由第 3 节的共同条件，末端有 \(p_*>s_*\)，故 \(p(x)>s(x)>0\) 全程成立。每个完整步均有 \(\eta>0\)，因为前后第一坐标严格减小。

把 \(A,B,C\) 按剩余角 \(\phi-x\) 计算。\(D_1=A/p\) 非减。另两项直接求导得到
\[
 \frac{dD_3}{dx}=\frac{(1+\lambda)r_f}{\sqrt K\,r(x)^2}>0,\qquad
 \frac{dD_2}{dx}=\frac{r(x)}{\sqrt K\,s(x)}(D_3-D_2). \tag{11}
\]
这里用到 \(r(x)\cos(\phi-x)+r'(x)\sin(\phi-x)=r_f\)。由 (5) 和 \(W^+\ge0\)，第一整步满足 \(D_2(\delta)\ge D_2(0)\)。因此在第一步的某点有 \(D_3\ge D_2\)，否则 (11) 将给出严格下降。从该点起，\(D_3-D_2\) 解一个右端为 \(D_3'>0\) 的一阶线性方程，保持非负。故第二步起 \(D_2\) 连续非减，第一步也已有端点不等式。每一整步都满足 (7) 并取等。

## 6. 全局段的交替项

记全局段长度为 \(m\ge1\)，末步后的权重来自 (2) 或第 4 节。若 \(m\ge2\) 则此处 \(W^-\ge0,\ W^+\ge0\)。令
\[
 \rho=\frac{M^2}{S^2},\qquad
 Z=(1-\rho)D_2+\rho D_3 .
\]
因 \(M^2>h\)，有 \(\rho>1/2\)。无论 \(m\) 是否为一，在全局段末端总有 \(D_1>Z\)。未作过渡时第一项为正而其余非正，作了过渡则用 \(D_1>D_2>D_3\)。

从末端起，对第 \(m\) 步到第 2 步依次按 (8) 回推权重，保留第 1 步单独检验。在全局段每个正深度 \(i\)，置 \(\alpha=2i\theta\)，定义
\[
 V=X_i^\top D X_i,\quad
 F=(D_1-Z)\cos\alpha\sin\alpha,\quad
 E_i=(D_2-D_3)\sin\alpha .
\]
回推保持 \(V\) 与 \(F>0\) 不变，且 \(E_{i-1}=-E_i\)。这是因为全局一步在第一轴与 \(q=(0,\sqrt h,M)/S\) 张成的平面旋转 \(2\theta\)，在正交方向 \(q_\perp=(0,M,-\sqrt h)/S\) 取负。\(DX_i\) 在 \(X_i,\ \partial_\alpha X_i,\ q_\perp\) 上的坐标分别为
\(V,-F,\sqrt{\rho(1-\rho)}E_i\)。因此权重必有下式
\[
 \begin{aligned}
 D_1&=V+F\tan\alpha,\\
 D_2&=V-F\cot\alpha+\rho E_i/\sin\alpha,\\
 D_3&=V-F\cot\alpha-(1-\rho) E_i/\sin\alpha .
 \end{aligned}\tag{12}
\]

下面只考虑 \(m\ge2\)。在 \(i=m\) 处，(3) 两个不等式恰为
\[
 F\ge
 \begin{cases}
 \rho E_m\sin((2m+1)\theta)/\sin\theta,&E_m\ge0,\\
 \rho |E_m|\sin((2m-1)\theta)/\sin\theta,&E_m<0 .
 \end{cases} \tag{13}
\]
事实上 \(p=\cos\alpha,\ Mr=\rho S\sin\alpha\)，而 \(S=\cot\theta\)。在 \(2\le i\le m\) 上，置 \(U_i=\sin((2i-1)\theta)/\sin\theta>0\)。由 (12)，三项从 \(i-1\) 至 \(i\) 同时不减，当且仅当
\[
 F\ge\max\{-\rho E_i,\ (1-\rho)E_i\}\,U_i .\tag{14}
\]
这里用到 \((\sin\alpha+\sin(\alpha-2\theta))/\sin(2\theta)=U_i\)。因 \(m<G\)，\((2m+1)\theta<\pi/2\)，所以 \(U_i\) 递增。由 \(|E_i|=|E_m|\)、\(\rho>1/2\)，(13) 的任一行都蕴含 (14)。每一步的 \(\eta>0\) 来自 \(f=X_{i-1}\) 的正性，故满足 (7) 并取等。

回到第一次查询。任何算法第一次查询后的质量都是初值与完整全局一步所得质量的凸组合，见[单步反射](capacity-abstain-read.md)第 3 节。第一步后 \(D_1>Z\)，故初值对应的权重 \(D_1\) 严格大于完整一步的 \(V\)。这说明任何算法第一次查询后的加权值都至少为 \(V\)。也包括 \(m=1\)，此时无需 (13)。

## 7. 同时得到两个不等式

沿选定路径，每步都取等，所以 \(V\) 等于末端的加权值。由于剩余角为零，末端矩阵的对角为 \((1/p_*,-\lambda/(h s_*),0)\)。注意 \(s_*>0\)，因为全局段至少一步，过渡后 \(Y>0\)，局部段只增加第二长度。故所有竞争路径均有
\[
       p^2/p_*-\lambda s^2/s_*\ge p_*-\lambda s_*=v>0 .
\]
这就给出了式 (1) 的第一行。在 \(\lambda=1\) 时，右侧为正且 \(p_*/s_*>1\)，所以 \(p>s\)，排除所有零错且必须作答的算法，完成第 3 节所需的第一次论证。此后 \(\lambda<1\) 的证明中同样已知任意算法 \(p>s\)。

展开
\[
 (p-\lambda s)^2-v\left(p^2/p_*-\lambda s^2/s_*\right)
          =\lambda\,\frac{(s_*p-p_*s)^2}{p_*s_*}\ge0 .
\]
于是 \(p-\lambda s\ge v\)。若 \(\lambda>0\) 且取等，则 \(s_*p=p_*s\)，结合差值等于 \(v>0\)，可知 \(p=p_*,s=s_*\)。这也证明了第一节的唯一性。所谈的唯一性仅针对末端长度。
