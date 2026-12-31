# 空输入与等长小块的精确判别，为什么末段至少损失 \(5/2\)

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[等长小块计划](plan-unequal-groups.md)。本地理论研究稿，待独立复核。

## 1. 结论和适用范围

把 \(S=Kn\) 个地址分成 \(K\ge2\) 个等长块。输入可能全空，也可能恰有一个标记。空时必须报告空，有标记时必须报告所在块。每步使用一次标准位查询，允许任意辅助系统、闲置、相干控制与中间测量，以最坏查询次数为准。记
\[
 h=S^{-1/2},\quad k=\sqrt{K-1}\,h,\quad
 \beta=2\arcsin h,\quad T=\left\lceil\frac{\pi}{2\beta}\right\rceil,
 \qquad \delta=T\beta-\pi/2 .
\]

**定理。** 若 \(T\) 步可以保证正确，则在 \(S\to\infty,\ K=o(\sqrt S)\) 时，
\[
 \boxed{\qquad
 \delta\ \ge\ \bigl(5/2-o(1)\bigr)(K-1)h^3 .
 \qquad}                                                        \tag{1}
\]
确切地说，沿任意满足上述条件且可行的序列，\(\delta/(hk^2)\) 的下极限至少是 \(5/2\)。允许块数随规模改变。将空输入解释为标记落在另一个大块时，结论适用于从不查询该大块的算法。

下面只用到任意固定长度的末段。最后一步把块间分量消至近零，迫使前一步的块间长度约为 \(2k\)。要看清这个变化的代价，还需要把更早的步骤两两配对。

## 2. 标签态和每一步的角损失

把中间测量的结果保存在辅助寄存器，提前停止的分支补闲置。每步以全空输入的已知演化为随动坐标系，所以空输入态始终是同一个单位向量 \(N\)。标记在 \(x\) 时，记算法态为 \(\psi_x\)。引入正交的地址标签，定义
\[
 e=h\sum_x|x\rangle,\qquad E=e\otimes N,\qquad
 \Psi=h\sum_x |x\rangle\otimes\psi_x,\qquad
 b=S^{-1}\sum_x\psi_x .
\]
\(E,\Psi\) 都是单位向量，初态 \(\Psi_0=E\)。以下用实内积 \(\Re\langle\cdot,\cdot\rangle\) 计算角度。令 \(\Pi\) 投影到标签均匀层，\(B\) 投影到标签上各块内常数、全局和为零的层。二者均对工作空间取恒等。于是
\[
 \Pi\Psi=e\otimes b,\qquad Q=B\Psi,\qquad q=\|Q\|.
\]
不同块的标记态必须彼此正交，每个标记态还必须与空态正交。因此终点有
\[
 E\cdot\Psi_T=0,\qquad
 \|b_T\|^2+q_T^2=\frac{1}{nS}\sum_{\text{块 }C}
                  \left\|\sum_{x\in C}\psi_x\right\|^2
               =K\|b_T\|^2 .                                    \tag{2}
\]
这不要求块内对称，也不要求同块输入得到同一终态。

在任一步，\(P_x\) 表示查询地址为 \(x\)、响应位在负相位方向的工作空间投影，已由随动坐标变换共轭。各 \(P_x\) 两两正交，\(P=\sum_xP_x\) 可以小于恒等。该步在标签态上的作用为
\[
 \Psi'=O\Psi,\quad O=I-2M,\qquad M=\sum_x|x\rangle\langle x|\otimes P_x .
\]
记 \(J=\sum_x|x\rangle\otimes P_xN,\ \alpha=\|J\|^2=\|PN\|^2\)。有 \(ME=hJ,\ MJ=J\)。对任意 \(V\) 都有
\[
             \|\Pi MV\|=h\|MV\|,\qquad \|BMV\|=k\|MV\| .            \tag{3}
\]
确实，\(MV\) 的不同标签对应正交的工作分量，所以平方范数只取决于标签投影的对角元。它们分别为 \(1/S\) 和 \(1/n-1/S\)。

写 \(\Psi=x_0 E+yW\)，其中 \(\theta=\arccos(E\cdot\Psi)\)，\(x_0=\cos\theta,\ y=\sin\theta\)，\(W\) 是与 \(E\) 正交的单位向量。若 \(y=0\)，任选这样的 \(W\)。置
\[
 \beta'=2\arcsin(h\sqrt\alpha),\qquad
 D=\frac{J-h\alpha E}{\sqrt{\alpha(1-h^2\alpha)}}\quad(\alpha>0).
\]
此时 \(D\perp E,\ \|D\|=1,\ OE=E\cos\beta'-D\sin\beta'\)。若 \(\alpha=0\)，有 \(OE=E\)，下式中含 \(\sin\beta'\) 的项取零。

由球面三角不等式，第 \(i\) 步后 \(\theta_i\le i\beta\)。每步的角损失
\(\Delta_i=\theta_{i-1}+\beta-\theta_i\) 非负，由式 (2) 得 \(\sum_i\Delta_i=\delta\)。以下用 \(\theta,\theta'\) 表示该步前后的角度。因为 \(\theta+\beta'\le T\beta\le\pi\)，
\[
 \cos\theta'-\cos(\theta+\beta')
        =\tfrac12 y\sin\beta'\|W-D\|^2 .
\]
余弦函数的斜率绝对值至多为一，故
\[
 \Delta_i\ \ge\ \beta-\beta'+\tfrac12 y\sin\beta'\|W-D\|^2,\qquad
 \beta-\beta'\ge 2h(1-\sqrt\alpha)\ge h(1-\alpha).                 \tag{4}
\]

## 3. 空输入方向以外的均值也很小

只需考虑 \(\delta/(hk^2)\) 有界的可行序列。由式 (4)，每步 \(1-\alpha=O(k^2)\)，从而充分大时 \(\alpha\ge1/2\)。于是
\[
       h(1-\alpha)+hy\|W-D\|^2\le C\Delta_i                      \tag{5}
\]
对所有步骤成立，\(C\) 可取绝对常数。

令 \(H\) 是均匀层内与 \(E\) 实正交的投影，即 \(HV=\Pi V-(E\cdot V)E\)。由 \(\Pi J=h e\otimes PN\) 和 \(\|PN-\alpha N\|^2=\alpha(1-\alpha)\)，有
\[
 \|HME\|=h^2\sqrt{\alpha(1-\alpha)},\qquad
 \|HMD\|=h\sqrt{(1-h^2\alpha)(1-\alpha)} .
\]
第二式用到 \(MD=\sqrt{1-h^2\alpha}\,J/\sqrt\alpha\)。将 \(\Psi\) 写成 \(x_0 E+yD+y(W-D)\)，对最后一项用式 (3)，得
\[
 \|H(\Psi'-\Psi)\|
 \le 2h\big[(h+1)\sqrt{1-\alpha}+y\|W-D\|\big]
 \le C_1\sqrt{h\Delta_i}.
\]
初始 \(H\Psi_0=0\)，终点 \(H\Psi_T=\Pi\Psi_T\)。求和再用柯西不等式及 \(Th=O(1)\)，得到
\[
 \|b_T\|\le C_1\sqrt{Th\delta}=O(\sqrt\delta),\qquad
 \frac{q_T}{k}=\frac{\|b_T\|}{h}
       =O\bigl(\sqrt{(K-1)h}\bigr)=o(1).                          \tag{6}
\]
这正是用到 \(K=o(\sqrt S)\) 的地方。仅有终点与空态正交，并不意味着标记态的均值为零。

## 4. 固定长度的末段

从终点往前编号，令 \(a_j=q_{T-j}/k\)。固定 \(j\ge0\)，考察第 \(i=T-j\) 步。其输入与输出块间向量记作 \(Q,Q'\)，对应的长度分别为 \(ka_{j+1},ka_j\)。由损失总和为 \(\delta\)，
\[
 \theta_{i-1}=\pi/2-(j+1)\beta+O(\delta),\qquad
 x_0=O_j(h),\qquad y=1-O_j(h^2).
\]
式 (5) 给出 \(\|W-D\|=O_j(k)\)。又因 \(1-\alpha=O(k^2)\) 且 \(h\le k\)，有 \(\|D-J\|=O(k)\)，从而 \(\|\Psi-J\|=O_j(k)\)。

由式 (3)，\(Z=BJ/(k\sqrt\alpha)\) 是单位向量，且 \(BD=kZ/\sqrt{1-h^2\alpha}\)。故 \(a_{j+1}=O_j(1)\)。反射给出
\[
 \frac{Q'}{k}
 =\frac Qk-\frac{2BJ}{k}-\frac{2BM(\Psi-J)}{k}
 =\frac Qk-2Z+O_j(k).                                            \tag{7}
\]
特别地，\(a_j+a_{j+1}\ge2-o(1)\)。结合式 (6)，在最后一步由式 (7) 得 \(a_1=2+o(1)\)。

对式 (4) 中的 \(W-D\) 只保留块间投影。利用 \(BW=Q/y\)，
\[
 \begin{aligned}
 \frac{\Delta_{T-j}}{hk^2}
 &\ge y\sqrt{\alpha(1-h^2\alpha)}
        \left\|\frac{Q}{ky}-\frac{Z}{\sqrt{1-h^2\alpha}}\right\|^2\\
 &=\left\|Q/k-Z\right\|^2+o(1)
 =\tfrac12(a_{j+1}^2+a_j^2)-1+o(1).                              \tag{8}
 \end{aligned}
\]
最后一步用了式 (7) 和平行四边形恒等式。这里的误差只要求对每个固定 \(j\) 趋于零。各步的 \(Z\) 可以不同，式 (7)、(8) 无须这些方向共线。

## 5. 为什么更早的步骤也要计入

取子列使 \(\delta/(hk^2)\) 趋于有限下极限 \(L_*\)。每个固定 \(j\) 的 \(a_j\) 有界，可再用对角子列使它们分别收敛，极限记作 \(A_j\)。由式 (6) 至 (8)，
\[
 A_0=0,\quad A_1=2,\quad A_j+A_{j+1}\ge2,\qquad
 c_j=\tfrac12(A_j^2+A_{j+1}^2)-1 .
\]
对每个固定 \(L\)，先对最后 \(L\) 步求和再取极限，得 \(\sum_{j=0}^{L-1}c_j\le L_*\)。由于
\[
 c_j=\frac{(A_j-A_{j+1})^2}{4}
       +\left(\frac{(A_j+A_{j+1})^2}{4}-1\right),
\]
两项都非负。因此 \(c_j\to0\)，进而 \(A_j-A_{j+1}\to0,\ A_j+A_{j+1}\to2\)，即 \(A_j\to1\)。

对偶数 \(L\ge2\)，将内部项从 \(A_2,A_3\) 起两两配对。每对平方和至少为二，所以
\[
 \begin{aligned}
 L_*&\ge\sum_{j=0}^{L-1}c_j\\
 &=\tfrac12 A_0^2+A_1^2+
        \sum_{i=1}^{L/2-1}(A_{2i}^2+A_{2i+1}^2)+\tfrac12 A_L^2-L\\
 &\ge 2+\tfrac12 A_L^2 .
 \end{aligned}
\]
令 \(L\to\infty\)，得到 \(L_*\ge5/2\)，即式 (1)。

若沿某个可行序列恰有 \(\delta/(hk^2)\to5/2\)，上面的每个固定内部配对都必须达到等号。于是 \(A_j=1\) 对所有 \(j\ge2\) 成立，最后一步与倒数第二步的损失下界分别为 \(1\) 与 \(3/2\) 个 \(hk^2\)。这说明更早地改变块间长度，或用相干叠加保留多个查询方向，均不能把首项压到 \(5/2\) 以下。
