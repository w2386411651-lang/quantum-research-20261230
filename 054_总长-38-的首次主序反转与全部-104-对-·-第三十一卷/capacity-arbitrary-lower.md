# 不等长小块的共同下界，最短块足够长时首项只看块数

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[不等长小块计划](plan-unequal-arbitrary.md)。本地理论稿，待独立复核。

## 1. 结论

将 \(S\) 个地址任意分成 \(K\ge2\) 个非空块，长度为 \(n_1,\ldots,n_K\)，令 \(m=\min_j n_j\)。输入全空或恰有一个标记，要求保证报告全空或正确的块。每次一个标准位查询，允许任意辅助系统、闲置、相干控制和中途测量，查询数按最坏情形计。记
\[
 h=S^{-1/2},\quad p=\pi/2,\quad \beta=2\arcsin h,\quad
 T=\lceil p/\beta\rceil,\quad L=T\beta=p+\Delta,\quad
 \kappa=(K-1)h .
\]
只判空至少要 \(T\) 次，先查出候选地址再核验至多要 \(T+1\) 次，见[空输入定位第 2 节](capacity-unequal-locate.md)。

**定理一。** 若 \(T\) 次可以完成，随 \(S\to\infty,\ m/\sqrt S\to\infty\)，有
\[
 \boxed{\qquad
 \Delta\ \ge\
 \left(\frac52-O\left(S^{-1/4}+\frac{\sqrt S}{m}\right)\right)
                      (K-1)S^{-3/2} .
 \qquad}                                                            \tag{1}
\]
误差常数与分块无关。特别地，固定 \(\eta>0\)，若 \(m\ge\eta S/K\) 且 \(K=o(\sqrt S)\)，则下界首项为 \((5/2)(K-1)S^{-3/2}\)。无需假设各块占比趋于相等。

证明也适用于有一个额外大块、可以查询所有地址的情形。设大块长为 \(A\ge S\)，全局恰有一个标记，要求精确报块。此时由[两侧旋转第 4 节](capacity-unequal-threshold.md)，最少次数仍在 \(T,T+1\) 中。为统一两种问题，额外大块可查时置 \(\lambda=\arcsin(1/\sqrt A)/\arcsin h\)，空或单标记时取 \(\lambda=0\)。沿用[大块可查时的必要条件](capacity-access-lower.md)中的函数，
\[
 \begin{aligned}
 E&=\frac{\pi(1-\lambda^2)}8+
              \frac{1+\lambda^2}{8\lambda}\sin(\pi\lambda),\qquad E(0)=\pi/4,\\
 \mathcal F(\lambda,y)&=\min_{0\le x\le1}
       \{Ex^2+y(5/2-4x+3x^2/2)\}\\
 &=\begin{cases}
 5y/2-8y^2/(2E+3y),&y\le2E,\\
 E,&y\ge2E .
 \end{cases}
 \end{aligned}
\]
设
\[
 d^2=\frac{K-1}{S}=\kappa h,\quad
 \sigma^2=\frac1m-\frac1S,\quad
 \chi=\frac{\sigma^2}{d^2}=\frac{S/m-1}{K-1}\ge1 .
\]

**定理二。** 存在绝对常数 \(C_*,S_0>0\)，对上述两种问题、所有分块及 \(S\ge S_0\)，若 \(T\) 次可行，则
\[
 \boxed{\qquad
 S\Delta\ \ge\ (1-C_*\sqrt h)\,
                     \frac{\mathcal F(\lambda,\chi\kappa)}{\chi}.
 \qquad}                                                            \tag{2}
\]
该式只给必要条件，不断言在短块也存在时分界恰等于右端的首项。等长情形 \(\chi=1\) 已有[更小的相对误差](capacity-access-lower.md)。对 \(\lambda=0\)，因
\(\chi\kappa=\sqrt S/m-h\)，式 (2) 直接给出式 (1)。可查询大块时，只要 \(\chi\kappa=o(E)\) 且 \(E>0\)，同样有 \((5/2-o(1))(K-1)S^{-3/2}\) 的下界。

## 2. 终点和均值代价

纯化算法并将提前停止的路径补闲置。在全空输入的随动坐标系中，记共同初态为单位向量 \(N\)。对小侧各标记位置的工作态作算术平均，得到 \(b\)。全空可作为输入时，令 \(a=N\)。若有额外大块，令 \(a\) 为该大块各标记输入态的平均。复空间的角度与点乘使用实内积。

用[两侧旋转第 2 节](capacity-unequal-threshold.md)的插值，每轮时间为 \(\beta\)。两侧的初值均为 \(N\)，终点 \(a(L)\cdot b(L)=0\)。在轮内
\[
 \|\dot b\|^2+\|b\|^2\le1,\quad
 \|\dot a\|^2\le\lambda^2(1-\|a\|^2),\quad
 \dot a\cdot\dot b=0 .
\]
最后一式由单槽给出，每个工作扇区的变号地址只可能落在一侧。令 \(R_j=1-\|b\|^2-\|\dot b\|^2\) 为第 \(j\) 轮的剩余量，它在轮内恒定，下一节将给出分解。因 \(|(a\cdot b)'|\le1\)，有
\[
 \Delta\ \ge\ a(p)\cdot b(p)\ \ge\
 E\|b(p)\|^2+\frac12\int_0^p\frac{R(t)}{\sin^2t}\,dt ,
 \qquad R(t)=R_j\ \text{于第 }j\text{ 轮}.                            \tag{3}
\]
对于 \(\lambda>0\)，这是[可查询大块下界式 (2)](capacity-access-lower.md)舍去非负稳定项。其推导只用到上述速度条件与初值。对于 \(\lambda=0\)，将[等分下界第 2 节](capacity-groups-lower.md)的均值积分算到 \(p\) 即可。具体地，令 \(B=b-N\cos t\)，则
\[
 \left(\frac{N\cdot B}{\sin t}\right)'=
       \frac{\|\dot B\|^2+\|B\|^2+R(t)}{2\sin^2t}.
\]
对 \(D(t)=\sin t-t\cos t\)，有 \((D'/\sin^2 t)'=D/\sin^2t\)。将
\(\|\dot B-BD'/D\|^2/\sin^2t\) 积分并分部积分，因 \(B=O(t^2)\) 在零端消去边界项，得到前两项的积分至少为 \(p\|B(p)\|^2/2\)。即得式 (3)。

以下设 \(E>0,\ \Delta<\beta/2\)。置
\[
 b_*=\sqrt{\Delta/E},\qquad h_*=(\beta-\Delta)/2.
\]
由 \(\|b(p)\|\le b_*\) 及速度上界一，有 \(\|b(p)\|^2\ge\|b(L)\|^2-\Delta(2b_*+\Delta)\)。积分只截去末轮最后长度 \(\Delta\) 的一段，故
\[
       h_*\sum_{j=1}^T R_j+E\|b(L)\|^2
          \le\Delta+E\Delta(2b_*+\Delta).                           \tag{4}
\]

第 \(j\) 步后用小侧标记地址作标签，把工作态 \(\psi_x\) 合成单位向量
\(\Psi_j=h\sum_x |x\rangle\otimes\psi_x\)。记 \(e=h\sum_x|x\rangle\)，\(C\) 为标签空间中各块内常数且全体零和的正交投影。在带工作寄存器的式子中，标签算子默认张量工作空间恒等。由终点向前编号，令
\[
                 q_i=\|C\Psi_{T-i}\|/d,\qquad 0\le i\le T .
\]
终端不同小块的工作态之和两两正交，因此
\[
 \|b(L)\|^2+d^2 q_0^2
 =\frac1S\sum_{\text{块 }D}\frac1{|D|}
              \left\|\sum_{x\in D}\psi_x\right\|^2
 \le \frac{S}{m}\|b(L)\|^2,\qquad
             \|b(L)\|^2\ge h^2q_0^2/\chi .                          \tag{5}
\]
这里保留了不等长带来的因子 \(\chi\)。

## 3. 实际块数怎样进入一步下界

对小侧地址 \(x\)，记所在块长为 \(n(x)\)。令 \(W\) 为标签上的对角算子，
\[
             W_{xx}=\|C|x\rangle\|=\sqrt{1/n(x)-1/S}\le\sigma .
\]
**关键恒等式**是
\[
             \|W\Psi_j\|^2=h^2\sum_x W_{xx}^2
                         =\frac{K-1}S=d^2 .                        \tag{6}
\]
每个标记态的范数都是一，每块对 \(\sum_x 1/n(x)\) 恰好贡献一。算法不必对称。

考虑任一轮，暂写输入、输出为 \(\Psi,\Psi'\)。工作空间中让小侧地址 \(x\) 变号的投影为 \(P_x\)，两两正交。设 \(P=\sum_xP_x\)，
\[
 Jv=\sum_x |x\rangle\otimes P_xv,\qquad
 M=\sum_x|x\rangle\langle x|\otimes P_x,\qquad
 Y=(I-M)\Psi .
\]
当有大块时，查询大块的工作扇区也包含在 \(I-P\) 内。由于 \(\Psi'=Y-M\Psi,\ \Psi=Y+M\Psi\)，且 \(M\Psi\) 的不同标签具有正交的工作分量，
\[
 \|CM\Psi\|^2=\|WM\Psi\|^2=d^2-\|WY\|^2 .
\]
最后一步用到 \(W\) 与 \(M\) 交换及式 (6)。第 \(j=T-i+1\) 轮因而满足
\[
 \begin{aligned}
   (q_i+q_{i-1})^2/4
       &\ge 1-\|WY\|^2/d^2,\\
   (q_i^2+q_{i-1}^2)/2-1
       &=(\|CY\|^2-\|WY\|^2)/d^2 .
 \end{aligned}                                                       \tag{7}
\]
第一式使用两向量之差，第二式使用平行四边形恒等式。这里的基准一来自所有地址的平均，不能逐个地址把 \(W_{xx}\) 换为最小值。

**控制 \(Y\) 的两个投影。** 令 \(c_0=\sqrt{1-h^2}\)，对 \(Pv=v\) 定义等距映射 \(Z_1v=(h e\otimes v-Jv)/c_0\)。其像与均匀层正交。这由 \(\|Jv\|=\|v\|\) 和 \((e^*\otimes I)Jv=hv\) 给出。设本轮初始均值为 \(b_{\rm in}=u_0+u\)，其中 \(u=Pb_{\rm in}\)，作正交分解
\[
              \Psi=e\otimes(u_0+u)+Z_1v+w .
\]
这里 \(w\) 正交于均匀层与 \(Z_1\) 的像，因而也正交于 \(J\) 的像，即 \(Mw=0\)。轮内时间为 \(\tau\in[0,\beta]\) 时，均值插值为 \(b=u_0+u\cos\tau+v\sin\tau\)。确实，对地址 \(x\) 的变号把均匀标签方向变成 \(e\cos\beta+(he-|x\rangle)\sin\beta/c_0\)。所以 \(R_j=\|w\|^2\)。

设 \(t_i=L-(i-1/2)\beta\) 为中点，则
\[
 \widetilde b=u_0+u+(h/c_0)v=u_0+P b(t_i)/c_0,\qquad
 Y=(I-M)(e\otimes\widetilde b)+w .
\]
由 \(\|W(e\otimes\widetilde b)\|=d\|\widetilde b\|\) 和交换性，
\[
 \frac{\|WY\|}{d}\le\|\widetilde b\|+\sqrt\chi\sqrt{R_j}.
\]
另一方面，\(Ce=0,\ M(e\otimes\widetilde b)=hJ\widetilde b\)，且
\(\|CJ\widetilde b\|=\|WJ\widetilde b\|\le\sigma\|\widetilde b\|\)，从而
\[
 \frac{\|CY\|}{d}\le h\sqrt\chi\|\widetilde b\|+\frac{\sqrt{R_j}}d .
                                                                    \tag{8}
\]
第一条估计中均值项的系数完全没有 \(\chi\)。这是用到逐个输入归一和按标签变号的另一个地方。

## 4. 末段配对的有限估计

取 \(r\ge1,\ 2r<T\) 和 \(0<d_0^2\le d^2\)，置
\[
 \begin{aligned}
 \mathcal E&=\frac{\Delta+E\Delta(2b_*+\Delta)}{h_*d_0^2},
 & Z&=\frac{E h^2}{\chi h_*d_0^2},\\
 J_0&=\frac1{1-h^2}\sum_{i=1}^{2r}\big(b_*+(i-1/2)\beta\big)^2,
 & H&=h\sqrt{\chi J_0}.
 \end{aligned}
\]
由式 (4)、(5)，\(\sum R_j/d_0^2\le\mathcal E-Z q_0^2\)。另由式 (3) 有 \(\sum R_j\le\Delta/h_*\)。因 \(\Delta<\beta/2\)，中点 \(t_i<p\)，故 \(\|b(t_i)\|\le b_*+(i-1/2)\beta\)。从而末 \(2r\) 轮的 \(\|\widetilde b\|^2\) 之和至多为 \(J_0\)。

取权重
\[
 w_j=\frac{(r-j)(r-j+1)}{r(r+1)},\qquad
 v_{2j+1}=v_{2j+2}=w_j\quad(0\le j<r),\qquad w_r=0 .
\]
考虑
\[
 \mathcal P=Zq_0^2+
       \sum_{i=1}^{2r}v_i\left[\frac{q_{i-1}^2+q_i^2}{2}-1\right].
\]
将式 (7) 第二行的负项舍去，利用式 (8) 和柯西不等式，
\[
 \mathcal P\le Z q_0^2+\sum_j R_j/d^2+
                     2H\sqrt{\sum_j R_j/d^2}+H^2
          \le\mathcal E+2H(d_0/d)\sqrt{\mathcal E}+H^2 .             \tag{9}
\]
交叉项保留 \(d_0/d\) 有助于处理很短的块。

另一方面，收集 \(\mathcal P\) 中 \(q_i^2\) 的系数。首对 \(q_0^2,q_1^2\) 的系数为 \(1/2+Z,1\)，其后第 \(j\) 对 \(q_{2j}^2,q_{2j+1}^2\) 的系数为
\(A_j=(w_{j-1}+w_j)/2,\ B_j=w_j\)（\(1\le j\le r\)，末对 \(B_r=0\)）。对 \(j<r\)，每对按式 (7) 第一行及加权柯西不等式，至少贡献
\[
        \frac{4A_j B_j}{A_j+B_j}
                 \left(1-\frac{\|WY\|^2}{d^2}\right),
\]
这里首对取 \(A_0=1/2+Z,\ B_0=1\)，\(Y\) 来自倒数第 \(2j+1\) 轮。前因子至多四。由第 3 节，
\[
     \sum_{i=1}^{2r}\|WY\|^2/d^2\le 2J_0+2\chi\Delta/h_* .
\]
对 \(1\le j\le r\)，有
\[
 \frac{4A_jB_j}{A_j+B_j}
 =A_j+B_j-\frac{(A_j-B_j)^2}{A_j+B_j},\qquad
 \frac{(A_j-B_j)^2}{A_j+B_j}
 =\frac{r-j+1}{r(r+1)(2(r-j)+1)}\le\frac1{r(r+1)}.
\]
末对因 \(B_r=0\)，前因子恰为零。所有平方项系数之和为 \(Z+\sum_i v_i\)。扣掉常数项 \(\sum_i v_i\)，结合式 (9)，得到有限必要条件
\[
 \boxed{\quad
 \Phi(Z)\le\mathcal E+2H(d_0/d)\sqrt{\mathcal E}+H^2
                   +\frac1{r+1}+8\left(J_0+\frac{\chi\Delta}{h_*}\right),
 \qquad
 \Phi(z)=\frac{4(1/2+z)}{3/2+z}-\frac32 .
 \quad}                                                             \tag{10}
\]
这一步把固定末两次所需的调整和更早的块间长度合并计费。

## 5. 误差对所有形状一致

若 \(E=0\)，式 (2) 平凡。以下设 \(E>0\)，记
\[
 \kappa_0=\min(\kappa,2E/\chi),\qquad
 z_0=E/(\chi\kappa_0),\qquad
 F_*=\mathcal F(\lambda,\chi\kappa)/\chi=\kappa_0\Phi(z_0).
\]
于是 \(z_0\ge1/2,\ \kappa_0/2\le F_*\le\min(5\kappa_0/2,E/\chi)\)。只须处理 \(S\Delta<F_*\)，此时
\[
 \Delta=O(\kappa_0h^2),\qquad
 b_*\le h/\sqrt\chi,\qquad
 \chi\Delta/h_*=O(h).
\]
取 \(d_0^2=\kappa_0h,\ r=\lfloor h^{-1/2}\rfloor\)。充分大时 \(2r<T,\ \Delta<\beta/2\)。故 \(J_0=O(h^2r^3)=O(\sqrt h)\)。即使 \(\chi\) 很大，由 \(\chi h^2=\sigma^2/(K-1)\le1\) 和 \(\chi\kappa_0\le2E\)，仍有
\[
 H^2\le J_0,\qquad
 (d_0/d)^2 H^2=\frac{\chi\kappa_0 h}{K-1}J_0
                           \le 2EhJ_0=O(h^{3/2}).
\]
又 \(h_*/h=1+O(h)\)，所以
\(\mathcal E=S\Delta/\kappa_0+O(h)\)，\(Z=z_0(1+O(h))\)。
因 \(z\Phi'(z)=4z/(3/2+z)^2\) 在正半轴有界，\(\Phi(Z)=\Phi(z_0)+O(h)\)，即使 \(z_0\) 无界也成立。

代入式 (10) 得 \(S\Delta\ge F_*-O(\kappa_0\sqrt h)\)。由 \(F_*\ge\kappa_0/2\) 得证式 (2)。特别地，在定理一的范围内，短块带来的放大只影响次项，首项中出现的是实际块数 \(K\)。
