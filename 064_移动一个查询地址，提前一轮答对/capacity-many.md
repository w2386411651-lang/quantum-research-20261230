# 块数增长时的并行查询门槛与首项修正

2026 年 12 月 29 日。RuoyuLiu，依据[多块极限计划](plan-capacity-many.md)。本地理论研究稿，尚未独立复核。

## 1. 问题与结论

在 \(K\ge2\) 个等长块中，每块 \(n\ge1\) 个位置，恰有一个标记。每轮至多同时作 \(m\) 次标准位查询，最多 \(T\ge1\) 轮，要求报告标记所在块。允许辅助空间、闲置与轮间控制，成功率取最坏输入。固定目标 \(1/K<A\le1\)，记每轮最少槽数为 \(M_A(n)\)。[一般门槛稿](capacity-threshold.md)中的 \(c=c_A(K,T)\) 是允许每块选中比例连续变化时，达到同一目标的最小总比例。所有有限问题满足 \(M_A(n)\ge\lceil nc\rceil\)。

设
\[
 \begin{gathered}
 \lambda=\arcsin\sqrt A,\qquad \omega=\arcsin(1/\sqrt K),\qquad
 x=\sin^2\frac{\lambda}{2T},\\
 a=K\sin^2\frac{\lambda-\omega}{2T},\qquad
 w(y)=\{y\}(1-\{y\}),\qquad
 H=\frac{1}{2T\sqrt{x(1-x)}}=\frac{1}{T\sin(\lambda/T)} .
 \end{gathered}
\]
这里 \(\{y\}\) 是小数部分。全局角速度直接给出 \(c\ge a\)。完全填满整数个块的分配可取等，所以 \(a\) 恰为整数时 \(M_A(n)=na\)。一般情况下，差值的首项只由 \(a\) 的小数部分和角参数决定。

**定理 1。** 令 \(K\) 增大，固定 \(0<A\le1\)。轮数可固定，也可随块数变化，满足 \(T=o(\sqrt K)\)。有
\[
 \boxed{\quad c=a+\frac{H w(a)}{\sqrt K}
                   + O_A\left(\frac{T w(a)}{K}\right).\quad} \tag{1}
\]
更准确地，存在只依赖 \(A\) 的常数 \(C>0\)，令
\[
        a_\pm=a+\frac{H w(a)}{\sqrt K}\ \pm\ \frac{CTw(a)}{K}.
\]
当 \(K\) 足够大、\(T/\sqrt K\) 足够小时，对每个正整数 \(n\) 同时成立
\[
 \boxed{\qquad a_-\le c\le a_+,\qquad
 \lceil n a_-\rceil\le M_A(n)\le \lceil n a_+\rceil .\qquad} \tag{2}
\]
上界可由每轮都用全局集中分配的方案实现，必要时混入闲置。式 (2) 的常数不随块长或 \(a\) 到最近整数的距离变化。若 \(a\) 接近整数，余项也相应减小。

例如，固定两轮且要求保证答对，\(\lambda=\pi/2,\ H=1/\sqrt2\)，得到
\[
 c=K\sin^2\!\left(\frac{\pi}{8}-\frac\omega4\right)
         +\frac{w(a)}{\sqrt{2K}}+O\left(\frac{w(a)}K\right).
\]
当 \(n=o(K/T)\)，式 (2) 的两个实数端点乘上 \(n\) 后距离趋于零。因而即使 \(n\) 远大于 \(\sqrt K\)，也可能只需判定两个相邻整数。下一节的有限界给出可直接核验的判据，不需要先确定 \(C\)。

## 2. 任意有限规模的双边界

固定总比例预算 \(0<\rho\le K/2\)。连续模型用任意实数，有限模型要求 \(\rho=m/n\)。沿用[连续模型的反射表示](wide-limit.md)，终点三层质量 \(u_0,u_1,u_2\) 分别对应全体均匀方向、块间零和与块内零和。定义
\[
 F=\min_{\text{轨道}}\left(\cos\omega\sqrt{u_0}-\sin\omega\sqrt{u_1}\right),
 \qquad P_{\rm opt}=1-[F]_+^2 .
\]
末式由读出公式和与全程闲置的混合得到。故达到目标的充要条件是 \(F\le\cos\lambda\)。

置
\[
 \beta=2\arcsin\sqrt{\rho/K},\quad v=\sin\beta,\quad
 b=T\beta,\quad R=\frac{4w(\rho)}{Kv^2}.
\]
当 \(b\ge\pi/2\) 时，[全局角界和构造](para-global.md)允许第一层质量达到零，故 \(P_{\rm opt}=1\)。以下取 \(0<b\le\pi/2\)。

**定理 2。** 在连续分配与每一个合法整数网格上均有
\[
 \begin{gathered}
 \cos(b+\omega)+\delta_-\sin b\ \le\ F\
                 \le\ \cos(b+\omega)+\delta_+\sin b,\\
 \delta_-=\frac R2\min\left(
      \cos\omega\, v,\
      \frac{\sin\omega}{1+\tan\omega\,\sin(b-\beta)/(v\sin b)}
                        \right),\qquad
 \delta_+=\frac{R\sin\omega}{1+\sqrt{1-R}} .
 \end{gathered}\tag{3}
\]
特别地，\(\rho\) 为整数时两边相等。在 \(b+\omega<\lambda\) 时必然不能达标，因此 \(a\) 是连续门槛的下界。

**可行的上界。** 在每个查询扇区，令 \(e\) 为全体均匀单位向量，\(D\) 为反射。若分配为 \(f_i\in[0,1]\)，总量 \(y=\sum_i f_i\)，则
\[
 \langle e,De\rangle=1-2y/K,\qquad
 \|\Pi_2De\|^2=\frac4K\sum_i f_i(1-f_i)\ge\frac4K w(y).
 \tag{4}
\]
不等式因固定和时尽量集中能最大化平方和。取 \(y=\rho\) 并集中到尽量少的块，网格上也可精确实行。这时 \(De\) 的非均匀部分长度为 \(v\)，其中第三层质量所占比例是 \(R\)，故 \(0\le R\le1\)。每轮沿同一全局平面转动 \(\beta\)，最后取到
\[
             (u_0,u_1,u_2)=
      (\cos^2 b,\ (1-R)\sin^2 b,\ R\sin^2 b).
\]
代入即得 (3) 右边。该平面旋转可按全局角界取等构造逐轮拼接。

## 3. 最后一轮的偏离代价

为证明左边，把末轮所有扇区作正交直和并吸收权重，每个扇区各有一个均匀方向。仍用 \(D\) 记整个反射，\(\Pi_i\) 记分层投影。写末轮输入为
\[
       z=p q+l y,\qquad p=\cos\alpha,\qquad l=\sin\alpha,
 \quad \Pi_0 q=q,\quad \Pi_0 y=0,\quad \|q\|=\|y\|=1.
\]
取实坐标即可。若 \(l=0\)，省去 \(y\)。全局角界给出 \(0\le\alpha\le b-\beta\)，故 \(p>0\)。定义
\[
 t=\alpha+\beta,\qquad s=\sin t,\qquad
 \xi=\langle q,Dq\rangle-\cos\beta,\qquad
 d=\|\Pi_0Dz\|-\cos t .
\]
(4) 及各项总量不超过 \(\rho\) 给出 \(\xi\ge0\)。周期函数 \(w\) 连续，分段导数绝对值不超过一。以 \(q\) 各扇区的质量作权重，对 (4) 求平均，注意总量短缺的均值为 \(K\xi/2\)，得到
\[
                \|\Pi_2 Dq\|^2\ge v^2R-2\xi .\tag{5}
\]

**恒等分解。** 设 \(l>0\)，取
\[
          q_0=\frac{\cos\beta\,q-Dq}{v},\qquad E=lD(y-q_0).
\]
\(q_0\) 未必是单位向量。用
\(\|q_0\|^2=1-2\cos\beta\,\xi/v^2\)
及 \(\langle y,q\rangle=0\) 展开平方，恰有
\[
 \begin{aligned}
 d&\ge \langle q,Dz\rangle-\cos t
         =\frac{s}{v}\xi+\frac{v}{2l}\|E\|^2,\\
 Dz&=\frac{s}{v}Dq-\frac{l}{v}q+E .
 \end{aligned}\tag{6}
\]
若 \(l=0\)，取 \(E=0\) 并删去含 \(1/l\) 的项，其余式子仍成立。这既证明 \(d\ge0\)，也把偏离最快平面造成的损失与没有用完预算的损失分开。

**把第三层的改善折回角度损失。** 由 \(u_0\ge\cos^2 t\)，
\(\sqrt{u_1}\le\sqrt{s^2-u_2}\le s-u_2/(2s)\)。所以
\[
 \cos\omega\sqrt{u_0}-\sin\omega\sqrt{u_1}
 \ge \cos(t+\omega)+\cos\omega\,d+\frac{\sin\omega}{2s}\|\Pi_2 Dz\|^2 .
 \tag{7}
\]
将 (6) 代入，对 \(\Pi_2 E\) 完成平方。具体地，对任意向量 \(X,Y\) 和正数 \(P,Q\)，
\[
 P\|Y\|^2+Q\|X+Y\|^2\ge\frac{Q}{1+Q/P}\|X\|^2 .
\]
取 \(P=v\cos\omega/(2l),\ Q=\sin\omega/(2s),\
X=(s/v)\Pi_2Dq,\ Y=\Pi_2E\)。若 \(l=0\) 取 \(Q/P=0\)。于是 (7) 右边超出余弦项的部分至少为
\[
 s\left(
    \frac{\cos\omega}{v}\xi+
    \frac{\sin\omega}{2v^2(1+\tan\omega\,l/(sv))}
                      \|\Pi_2 Dq\|^2
 \right).
\]
由 (5) 知 \(2\xi+\|\Pi_2Dq\|^2\ge v^2R\)。又
\[
        l/s=\cos\beta-\cot t\sin\beta
                       \le\sin(b-\beta)/\sin b .
\]
用 \(2\xi\) 与 \(\|\Pi_2Dq\|^2\) 的两个非负系数中较小者乘和，得到上述量至少是 \(s\delta_-\)。最后，函数
\[
   \cos(t+\omega)+\delta_-\sin t
   =\cos\omega\cos t-(\sin\omega-\delta_-)\sin t
\]
在 \([\beta,b]\) 上非增，因为 \(\delta_-\le\sin\omega/2\)。将 \(t\) 换成 \(b\)，即得 (3) 的左边。证明允许任意末轮分配混合、任一前缀和辅助空间，没有要求前几轮达到全局最大角度。

## 4. 块数增大时求逆

下文所有 \(O_A\) 常数只依赖固定的 \(\lambda>0\)。设
\[
     h=1/\sqrt K,\quad \eta=Th,\quad
     v_0=\sin(\lambda/T),\quad v_a=\sin((\lambda-\omega)/T).
\]
取 \(h,\eta\) 足够小。由正弦函数在 \([0,\pi/2]\) 上的线性上下界，\(v_a,v_0\) 均在仅依赖 \(A\) 的正常数乘 \(1/T\) 的范围内，\(H=1/(T v_0)\) 有一致的正上下界，且
\[
      v_a/v_0=1+O_A(h),\qquad
      a\ \text{在正常数乘}\ K/T^2\ \text{的范围内}.
\]
还需控制上端点，\(K/2-a=K\cos((\lambda-\omega)/T)/2\ge\sqrt K/2\)。因此区间 \([a,a+2]\) 始终位于 \((0,K/2)\)。

**邻域内的统一估计。** 写 \(\rho=a+\Delta,\ 0\le\Delta\le2\)。由
\[
  v^2=4\rho(1-\rho/K)/K,\qquad b'(\rho)=2T/(K v),
\]
得
\[
 v/v_a=1+O_A(\eta^2),\qquad
 b-(\lambda-\omega)=\frac{2T h^2}{v_a}\Delta(1+O_A(\eta^2)).
 \tag{8}
\]
于是 \(\sin b=\sin\lambda(1+O_A(h+\eta^2))\)，而
\[
  \cos\lambda-\cos(b+\omega)
   =\frac{2T h^2\sin\lambda}{v_a}\Delta(1+O_A(\eta^2)).
 \tag{9}
\]
(9) 在 \(\lambda=\pi/2\) 时仍成立，原因是比较有符号振幅，余弦在该点导数非零。

只在 \(b\le\pi/2\) 时使用 (3)。有 \(R=O_A(\eta^2)\)，并且 \(v\cos\omega>h\)，因为 \(v/h\) 至少是一个正常数除以 \(\eta\)。所以 (3) 的最小值取第二项，分母与 1 之差为 \(O_A(\eta)\)。两边均给出
\[
  \delta_\pm\sin b
        =\frac{2h^3 w(\rho)\sin\lambda}{v_a^2}
                        (1+O_A(\eta)).
 \tag{10}
\]
若 \(w(\rho)=0\)，(10) 两边同时为零。由 (9)、(10) 及 \(v_a/v_0=1+O_A(h)\)，可取只依赖 \(A\) 的 \(C_1>0\)，使
\[
 \begin{aligned}
 \text{达到目标}\quad &\Longrightarrow\quad
       \Delta\ge H h\,w(\rho)(1-C_1\eta),\\
 \Delta\ge H h\,w(\rho)(1+C_1\eta)
              \quad&\Longrightarrow\quad\text{集中方案达到目标}.
 \end{aligned}\tag{11}
\]
后一结论包括混合闲置的操作。

**在取整前后保持同一常数。** 利用 \(|w(\rho)-w(a)|\le\Delta\)，(11) 给出的必要下界及充分上界分别为
\[
 \frac{Hh(1-C_1\eta)}{1+Hh(1-C_1\eta)}\,w(a),\qquad
 \frac{Hh(1+C_1\eta)}{1-Hh(1+C_1\eta)}\,w(a).
 \tag{12}
\]
具体地，达标则 \(\Delta\) 不低于第一项，若 \(\Delta\) 不低于第二项就可以达标。两项都是 \(Hh\,w(a)+O_A(h\eta\,w(a))\)。选 \(C\) 足够大，使 (2) 的 \(a_\pm-a\) 从两侧包住 (12)。可再缩小 \(\eta\) 的上限，使 \(0\le a_--a\le a_+-a<1\)。

对 \(\rho\in[a,a_-]\)，由 (8) 得角度增量为 \(O_A(\eta^2 h)\)，严格小于 \(\omega\)。故 \(b\le\pi/2\)，(11) 的必要条件必适用。结合全局角度下界，得 \(c\ge a_-\)。对 \(\rho\in[a_+,a+2]\)，若 \(b\le\pi/2\)，用充分条件，若 \(b>\pi/2\)，则用全局饱和构造。在饱和时可先以集中分配和闲置混合，调小首轮的角度增量，并只用需要的后续轮数。故 \(c\le a_+\)。取整数预算 \(m=\lceil n a_+\rceil\) 时，
\[
                 a_+\le m/n<a_++1/n\le a+2.
\]
上述可行性对这个网格仍成立，得到 (2)。最后 \(h\eta=T/K\)，于是 (1) 成立。

## 5. 不受轮数增长限制的显式界

即使 \(T\) 不满足 (1) 所需的增长条件，仍有简单估计。设
\[
      D=\min(\sqrt A,\sqrt{1-1/K}),\qquad
      J=\frac1{2D\sqrt K}.
\]
对一切 \(K\ge2,\ T\ge1,\ 1/K<A\le1\)，有
\[
 \boxed{\quad a\le c\le a+J,\qquad
      \lceil na\rceil\le M_A(n)\le\lceil n(a+J)\rceil .\quad} \tag{13}
\]
因此在要求保证正确时，不论轮数，
\[
 0\le c-a\le\frac1{2\sqrt{K-1}},\qquad
 0\le M_1(n)-\lceil na\rceil\le
                       \left\lceil\frac n{2\sqrt{K-1}}\right\rceil .
 \tag{14}
\]
例如 \(n\le 2\sqrt{K-1}\) 时，直接从 \(a\) 就能将全部轮数的问题缩小到两个相邻整数，不用先求连续最优轨道。

**证明。** 取任一 \(\rho\in[a,K/2]\)。若 \(b\ge\pi/2\)，可保证正确。若 \(b\le\pi/2\)，则 \(\lambda\le b+\omega\le\pi/2+\omega\)。在这段区间上正弦不小于 \(D\)，且 \(b'\) 单调不增。于是
\[
  \cos\lambda-\cos(b+\omega)
       \ge D(b+\omega-\lambda)
       \ge \frac{2TD}{Kv}(\rho-a).
\]
同时，\(\sin b\le T v\)。由 (3)，
\[
   \delta_+\sin b
      \le \frac{4T w(\rho)}{K^{3/2}v(1+\sqrt{1-R})}.
\]
所以只要
\[
       \rho-a\ \ge\
       \frac{2w(\rho)}{D\sqrt K(1+\sqrt{1-R})},
 \tag{15}
\]
集中分配即达目标。右边至多为 \(J\)。在连续问题若 \(a+J>K/2\)，直接用 \(K/2\)。有限问题若 \(\lceil n(a+J)\rceil\ge\lfloor Kn/2\rfloor\)，直接用一轮饱和预算。其余情形应用 (15) 即得 (13)。

还有两个便于使用的推论。当 \(D\sqrt K>2\) 时，用 \(w(\rho)\le w(a)+\rho-a\) 得到更细的充分条件。式 (13) 中的 \(J\) 可换为
\[
                  \min\left(J,\frac{2w(a)}{D\sqrt K-2}\right).
\]
另一方面，若 \(m=\lceil na\rceil\) 恰为 \(n\) 的倍数，则 \(w(m/n)=0\)，该整数预算必达标。后者也覆盖所有 \(n=1\) 的情形。

## 6. 问题背景和范围

[Grover 与 Radhakrishnan](https://arxiv.org/abs/quant-ph/0407122)提出部分搜索问题，研究找出标记地址的一部分能节省多少查询。[Jeffery、Magniez 与 de Wolf](https://arxiv.org/abs/1309.6116)研究并行查询复杂度。[Jiang 等人](https://arxiv.org/abs/2603.01462)讨论 GRK 族的渐近成功率与并行组合策略。本章固定并行查询的轮数上限和最坏输入的成功率，研究任意相干方案所需的每轮最少查询槽数。此处的文献对照不构成优先权判断。

界 (3) 只使用末轮的偏离信息，放松了前缀需要匹配的第三层质量，因此通常仍有间隙。(1) 和 (2) 中的 \(T/\sqrt K\) 必须充分小。\(T\) 可与 \(\sqrt K\) 同阶甚至更大时，(13) 保持成立，不能由此继续主张 (1) 的首项正确。实际门数、硬件噪声和空间需求未计入本章的槽数。
