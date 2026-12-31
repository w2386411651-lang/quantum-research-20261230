# 只用集中分配与闲置，怎样在首步达到成功率一

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[联合变化计划](plan-capacity-transition.md)第 4 项，接续[长链局部方程](capacity-joint-local.md)和[变比例长链构造](capacity-band-general.md)。本地研究稿，待独立同行复核。

## 1. 问题与结论

有 \(K\) 个等长块，每块 \(n\) 个位置，唯一标记。每轮至多 \(m\) 个标准并行位查询。只需报告标记所在块，允许辅助系统、轮间相干控制及闲置。令
\[
 \rho=m/n=1+f,\qquad 0.09230\le f\le0.09242,\qquad
 E=(1,f).
\]
每个使用 \(E\) 的查询扇区都查满一块，在另一块用完余额，允许置换块号和地址。记 \(P_J^E\) 为只准 \(E\) 和空分配时，至多 \(J\) 轮的最优最坏输入成功率。以下也适用于连续分配模型。辅助参数 \(0\le z\le1/16900\) 不进入本构造。

沿用局部方程的记号
\[
 \begin{aligned}
 h=K^{-1/2},\qquad &\beta=2\arcsin(h\sqrt{\rho}),\quad
 A=\cos\beta,\quad S=\sin\beta,\\
 d^2&=\frac{f(1-f)}{\rho(1-\rho/K)},\quad d>0,\quad
 k=1-d^2,\quad \lambda=\frac{1-2f-Ad^2}{k}.
 \end{aligned}
\]
边界编号按正向顺序。\(p_i,r_i\) 分别是第 \(i\) 个边界的全均匀层、块内层长度，\(C_i=\sqrt{1-p_i^2}\)，\(R_i=r_i/C_i\)，\(l_i=Sp_i/C_i\)。\(R_i\) 为长度比。只在 \(C_i>0\) 处使用后二式。

**定理一。** 已有一条从读出曲线反向走到边界 1 的匹配链，步骤 \(J,J-1,\ldots,2\) 全部使用 \(E\)。若首两步满足下列局部条件且形式解的 \(L_1\le0\)，则 \(P_J^E=1\)。

* \(K\ge1000,\ C_1,C_2>0,\ 0\le l_1\le1.3,\ 0\le l_2\le0.6\)。
* 首两步满足[局部方程](capacity-joint-local.md)式 (3) 和相邻匹配。\(a_0=0,\ 0\le a_1\le a_2\le0.003\)，\(x_1,x_2>0,\ 0\le R_1,R_2\le1\)。第二步与给定链为同一反向步骤，满足 \(p_1=Ap_2+SC_2x_2,\ C_1=C_2\Delta(0)\)，其中 \(\Delta\) 见第 3 节。第二步取 \(L_2,H_2>0\) 的分支，输出的有符号块内分量为 \(-C_1R_1\)。第一步只要求 \(n_1=0\) 时的形式方程，不要求其对偶为正。

在长链构造中，若 \(N=J-1\ge10,\ a_i\le0.232\cdot0.56^{N-i}\) 且 \(a_1\le0.56a_2\)，就有 \(a_2\le0.232\cdot0.56^8<0.003\)。因此给定上述分支和角度界后，无须再对 \(L_1\) 离零的距离作下界假设。此处 \(K\ge1000\) 是局部拼接的充分条件，未声称所有长链从该块数起都存在。

**定理二。** 对一切 \(K\ge3\)，无需给定任何驻点链，只要 \(J\beta\ge\pi/2-0.8h\)，就有 \(P_J^E=1\)。

定理一的关键是第二步。仅在正向首步把 \(E\) 与空分配相干混合，只能产生 \(R_1=d\)。当 \(L_1<0\) 时，给定链可能要求 \(R_1>d\)。我们保持边界 2 的三层长度，改变反向第二步在同一个 \(E\) 扇区中的方向，使新的 \(R_1\) 恰好等于 \(d\)。首步余量足以承担这次改变。

## 2. 首步的可用余量

对 \(K\ge1000\) 有
\[
 A>0.997,\qquad S^2<0.0044,\qquad
 0<d<0.3,\qquad k>0.91,\qquad 0<\lambda<0.82 .
\]
最后一项用 \(A>1-2f\)。本节记 \(a=a_1,\ L=L_1,\ x=x_1\)，以 \(\mu\) 表示局部方程中的第一步变量 \(m_1\)，与并行查询数区分。因 \(n_1=0\)，原式给出
\[
 \begin{aligned}
 \mu &=LaR_1/\sqrt{\rho}\le0,\qquad x^2+k\mu^2=1,\quad
 1-x=\frac{k\mu^2}{1+x},\\
 l_1-A&=|L|(1-Ad aR_1/\sqrt\rho)-A(1-x),\\
 R_1-d&=k|\mu|-d(1-x).
 \end{aligned} \tag{1}
\]
由 \(|L|(1-Ad aR_1/\sqrt\rho)=l_1-Ax\le1.3\) 及 \(a\le0.01\)，得 \(|L|<1.31\)。所以
\[
 0\le R_1-d\le |L|a,\qquad l_1-A\ge0.99|L|.
\]
第一式用 \(1-x\le k\mu^2\) 及 \(d|\mu|<1\)，第二式用 \(1-x\le |L|^2a^2\)。又因为
\[
 \frac{S}{C_1}=\sqrt{l_1^2+S^2}<1.31,\qquad A^2+S^2=1,
\]
故有关键的相对余量
\[
 \boxed{\quad
 \frac S{C_1}-1=
 \frac{(l_1-A)(l_1+A)}{\sqrt{l_1^2+S^2}+1}
 \ \ge\ 0.8|L|,\qquad 0\le R_1-d\le0.01|L| .
 \quad} \tag{2}
\]
两侧同含 \(|L|\)，在 \(L=0\) 时两项恰好都是零。

## 3. 在反向第二步内旋转

令 \(e\) 为均匀单位向量，\(D\) 为 \(E\) 的反射，\(B\) 为块内投影，令 \(F=(De-Ae)/S\)。这里的 \(F\) 只是单位方向。取部分查询的块内单位方向 \(b\)，使 \(BF=db\)，并置 \(b_\perp=b-dF\)。按[局部方程第 1 节](capacity-joint-local.md)，
\[
 \begin{aligned}
 De=Ae+SF,\qquad &DF=Se-AF,\\
 b_\perp,Db_\perp&\perp e,F,\qquad
 \|b_\perp\|^2=k,\qquad \langle b_\perp,Db_\perp\rangle=-k\lambda .
 \end{aligned}
\]
在 \(e,F,b_\perp,Db_\perp\) 的张成空间上，\(B=bb^\top\)。这些等式直接来自查满一块、在另一块反射比例 \(f\) 的二维矩阵，未用到 \(f=1/12\)。

反向第二步输入为 \(p_2e+C_2W\)。由局部方程取
\[
 W=x_2F-\mu_2 b_\perp-\nu_2Db_\perp,\quad
 \mu_2=L_2a_2R_2/\sqrt{\rho},\qquad
 \nu_2=H_2a_1R_1/\sqrt{\rho}.
\]
此时 \(W\perp e,\ \|W\|=1,\ \langle b,W\rangle=R_2\)。因为
\[
 H_2=x_2-Ad\nu_2+d\mu_2,\qquad
 L_2=Ax_2-l_2+Ad\mu_2-d\nu_2,
\]
两者至多为 \(1+d\mu_2\)。由 \(a_1,a_2\le0.003\)，得 \(0\le\mu_2,\nu_2<0.0031\)。用 \(x_2>0\) 及 \(1-x_2^2=\|\mu_2 b_\perp+\nu_2Db_\perp\|^2\) 即得
\[
 \|W-F\|\le\sqrt2(\mu_2+\nu_2)<0.01 .
 \tag{3}
\]

**选择保持输入三层长度的方向。** 置
\[
 \sigma=\sqrt{k(1-\lambda^2)}>0.53,\qquad
 q=(Db_\perp+\lambda b_\perp)/\sigma .
\]
于是 \(q\) 为单位向量，垂直于 \(e,F,b\)，且
\(\langle Db_\perp,q\rangle=\sigma\)。再置
\[
 \eta=\sqrt{1-R_2^2},\quad
 n=(W-R_2 b)/\eta,\quad
 \xi=\langle q,n\rangle,\qquad
 q_0=(q-\xi n)/\sqrt{1-\xi^2}.
\]
由 (3) 有 \(R_2<0.31,\ \eta>0.94,\ |\xi|<0.011\)，以及
\(\|q_0-q\|\le|\xi|+\xi^2<0.012\)。令
\[
 W(s)=R_2 b+\eta\,[n\cos(s/\eta)+q_0\sin(s/\eta)] .
 \tag{4}
\]
其中 \(n\) 仅在 (4) 的构造中表示单位向量。因 \(q_0,n\) 正交且均垂直于 \(e,b\)，\(W(s)\) 为单位向量，均匀分量为零，块内分量恒为 \(R_2 b\)。故新输入 \(p_2e+C_2W(s)\) 恰与原输入的三层长度相同。路径速度为一，且在 \(0\le s\le0.06\) 上
\[
 \|W(s)-F\|<0.07,\qquad \|W'(s)-q\|<0.012+0.06/0.94<0.08 .
\]

**输出的块内比例。** 记
\[
 X(s)=\langle F,W(s)\rangle,\qquad Y(s)=AX(s)-l_2,\qquad
 \Delta(s)=\sqrt{Y(s)^2+1-X(s)^2}.
\]
反射后的均匀长度为 \(Ap_2+SC_2X(s)>0\)，非均匀长度为 \(C_2\Delta(s)\)。反射后的块内有符号分量为
\[
 C_2[-dY(s)+\langle Db_\perp,W(s)\rangle] .
\]
因此，为使输出的块内长度占非均匀长度的比例恰为 \(d\)，只需解负号分支的方程
\[
 H(s)=dY(s)-\langle Db_\perp,W(s)\rangle-d\Delta(s)=0.
\]
初值满足 \(\Delta(0)=C_1/C_2\) 和
\[
 H(0)=\Delta(0)(R_1-d)\ge0 .
\]
沿整段路径，有 \(X>1-0.07^2/2,\ Y>0.39,\ 0<Y\le X\)，故 \(0.39<\Delta\le1\)。又 \(|X'|<0.08,\ \Delta'=(AY-X)X'/\Delta\)，所以
\[
 H'(s)
 \le 0.3(1+1/0.39)0.08-0.53+0.08<-1/4 .
\]
这里用 \(|AY-X|\le1\) 以及 \(\langle Db_\perp,W'(s)\rangle>0.53-0.08\)。由 (2) 得 \(4H(0)\le 4\cdot1.31\cdot0.01<0.06\)，故存在 \(s_*\in[0,4H(0)]\) 使 \(H(s_*)=0\)，包括 \(s_*=0\) 的情形。

## 4. 只用集中和闲置接回首步

记改变后的边界 1 非均匀长度为 \(\widetilde C_1=C_2\Delta(s_*)\)。反射保持距离，投影不增距离。由单位速度以及 (2)，
\[
 \begin{aligned}
 \widetilde C_1
 &\le C_1+C_2s_*\\
 &\le C_1[1+4(R_1-d)]
 \le C_1(1+0.04|L_1|)
 \le S .
 \end{aligned}
\]
同时块内长度恰好为 \(d\widetilde C_1\)。

正向从全均匀态开始，平方权重 \(\omega=\widetilde C_1^2/S^2\) 的分支用 \(E\)，其余分支闲置。这两个分支放在正交辅助空间并保持相干。一步后三层长度依次为
\[
  \left(\sqrt{1-\widetilde C_1^2},\
              \widetilde C_1\sqrt{1-d^2},\ d\widetilde C_1\right).
\]
这正是修改后的反向第二步输出。按[三层拼接与反向读出](capacity-terminal-reverse.md)第 1 节，接上该步的逆序和其余给定链，即到达读出曲线，成功率为一。第二步改变的是该扇区内允许的方向，未增加任何查询分配。定理一得证。

若给定链的读出端原来使用混合分配，这一证明仍能只用 \(E\) 与闲置修复首两步，但不能据此删去读出端原有的其他分配。要得 \(P_J^E=1\) 需定理一中给出的全程集中条件，或使用下节的独立构造。

## 5. 无需驻点的饱和区

对 \(K\ge3\)，有 \(0<\beta<\pi/2\) 和
\[
 d^2<0.1/[1.09(1-1.1/3)]<0.15 .
\]
在反向读出曲线上取 \(r_J=d C_J\)，由 \(Kp_J^2+r_J^2=1\) 得
\[
 p_J=h\sqrt{\frac{1-d^2}{1-h^2d^2}}>0.8h,\qquad
 \theta=\arcsin p_J>0.8h .
\]
事实上，足够的精确条件是 \(J\beta\ge\pi/2-\theta\)。取
\[
 j=\left\lceil\frac{\pi/2-\theta}{\beta}\right\rceil,\qquad
 \gamma=\pi/2-\theta-(j-1)\beta\in(0,\beta].
\]
则 \(1\le j\le J\)。从读出端反向执行 \(j-1\) 个集中步骤，每次利用
\[
 D(e\sin u+F\cos u)=e\sin(u+\beta)-F\cos(u+\beta).
\]
两侧非均匀部分中的块内长度比都是 \(d\)，故能逐步匹配。此时均匀长度为 \(\cos\gamma\)，非均匀长度为 \(\sin\gamma\)。正向首步以平方权重 \(\sin^2\gamma/S^2\) 使用 \(E\)，其余闲置，恰好给出所需三层长度。多出的轮数也可闲置。由于 \(J\beta\ge\pi/2-0.8h\) 蕴含上述精确条件，定理二成立。
