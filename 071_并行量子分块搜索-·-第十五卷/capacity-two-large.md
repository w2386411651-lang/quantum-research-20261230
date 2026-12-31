# 两轮保证正确时，170 块起对所有块长都可直接向上取整

2026 年 12 月 29 日。RuoyuLiu，依据[两轮具体起点计划](plan-capacity-two.md)。本地理论研究稿，尚未独立同行复核。

## 1. 定理与预算范围

唯一标记，\(K\) 个等长块，每块 \(n\) 个地址。每轮至多同时调用 \(m\) 个标准位查询，允许闲置、辅助空间和任意轮间控制。至多两轮，要求在每个输入上都正确输出标记所在的块。记 \(M_1(n)\) 为最少的 \(m\)，\(c=c_1(K,2)\) 为[连续模型](wide-limit.md)的临界比例。在连续模型内，一个变号扇区可在每块选任意比例，总和不超过 \(\rho\)。真实模型另要求各分量为 \(1/n\) 的整数倍。

**定理。** 对每个整数 \(K\ge170\) 及每个整数 \(n\ge1\)，有
\[
                        M_1(n)=\lceil n c\rceil . \tag{1}
\]
这里给出一个充分起点。[有限范围证明](capacity-two.md)将把起点降到 58。

记
\[
 h=1/\sqrt K,\quad \omega=\arcsin h,\qquad
 a_0=K\sin^2\frac{\pi/2-\omega}{4},\qquad J_0=\frac1{2\sqrt{K-1}} .
\]
由[多块稿式 (13)](capacity-many.md)，\(a_0\le c\le a_0+J_0\) 且 \(M_1(n)\le\lceil n(a_0+J_0)\rceil\)。下文证明对任意
\[
                  a_0\le\rho\le a_0+J_0,\qquad n\rho\in\mathbb Z, \tag{2}
\]
连续模型与实际网格的零错误可行性相同。取 \(\rho=\lceil nc\rceil/n\)，若超出 (2) 的上端，已有的槽数上界就够用。否则连续模型在该处可行，故网格也可行。反向由网格包含于连续模型，得 (1)。

沿用[一般轮数稿](capacity-eventual.md)的三层质量 \(u_0,u_1,u_2\)，依次对应全体均匀、块间零和、块内零和三个投影 \(\Pi_0,\Pi_1,\Pi_2\)。存在零错误算法等价于存在终点满足
\[
                    K u_0+u_2\le1 . \tag{3}
\]
这是因为 (3) 等价于 \((K-1)u_0\le u_1\)。严格小于时，与全程闲置混合到等号，按三层读出即可。以下直接比较 (3) 左端。

## 2. 两轮问题与可达构造

固定 (2) 中的预算，写
\[
 \begin{gathered}
  p=1-2\rho/K,\quad v=\sqrt{1-p^2},\quad p_a=\sqrt{(1+h)/2},\quad P_f=2p^2-1,\\
  f=\{\rho\},\quad t=1-2f,\qquad q=r^2=4h^2 f(1-f)/v^2,\quad r\ge0 .
 \end{gathered}
\]
所有有限小数均表示精确有理数。由 \(h<0.0767,\ J_0<0.502h,\ p_a-p\le2J_0/K<1.004h^3\)，得
\[
 \begin{gathered}
 0.707<p\le p_a<0.734,\quad 0.461<v^2<0.5,\quad
 0.982h<h(1-3h^2)\le P_f\le h,\\
 q<0.013,\qquad q\le0.052 f,\qquad \rho/K<1/4 .
 \end{gathered} \tag{4}
\]
其中 \(h-P_f=2(p_a+p)(p_a-p)\)。取集中分配 \(E\)，即 \(\lfloor\rho\rfloor\) 个整块和至多一个比例为 \(f\) 的部分块。全局最快两轮用 \(E\) 可达
\[
                   H_0=K P_f^2+4v^2p^2 q\le1+q .
\]
如果 \(H_0\le1\)，包括 \(f=0\)，网格直接可行。下文只需处理
\[
               0<f<1,\qquad H_0>1,\qquad P_f>h\sqrt{1-q}\ge h(1-q). \tag{5}
\]

记 \(D\) 为 \(E\) 的变号反射，\(e\) 为全体均匀单位向量。取
\[
 b_0=(De-pe)/v,\qquad \Pi_2 b_0=r d,\qquad
 g=d-r b_0,\quad g'=Dg,\quad W=\operatorname{span}(g,g').
\]
这里 \(d\) 是部分块的有效块内单位方向。由[一般轮数稿式 (3)、(4)](capacity-eventual.md)，\(W\perp e,b_0\)，\(DW=W\)，且
\[
 \|g\|^2=\|g'\|^2=G=1-q,\qquad
 \langle g,g'\rangle=-J,\quad J=t-pq,\quad |J|\le G .
\]
第二轮取实向量
\[
 \begin{aligned}
 &Y\in W,\quad \|Y\|\le v,\qquad b=\sqrt{1-\|Y\|^2/v^2},\\
 &\zeta=p e-vb b_0+Y,\qquad D\zeta=P e+pv(1+b)b_0+DY,\quad P=p^2-v^2 b,\\
 &i=b-\langle g,Y\rangle/(rv),\qquad o=p(1+b)+\langle g',Y\rangle/(rv).
 \end{aligned}
\]
于是 \(\Pi_2\zeta=-rv i\,d,\ \Pi_2D\zeta=rv o\,d\)。考虑紧集上的极小值
\[
                 \min_{Y:\,\|Y\|\le v,\ i\ge1} H(Y),
                 \qquad H(Y)=K P^2+v^2 q\,o^2 . \tag{6}
\]
\(Y=0\) 给出 \(H_0\)。先单独研究 (6)，随后以可达构造和对所有扇区成立的下界证明两模型均取到该极小值。无需预先断言这种向量形式或 \(i\ge1\) 对任意算法成立。

在任一极小点，\(H\le H_0\) 且 \(P\ge P_f\)，故
\[
 |o|\le2p,\quad P\le h\sqrt{1+q}<1.007h,\qquad
 1-b=\frac{P-P_f}{v^2}\le\frac{4p^2 q}{K(P+P_f)}<1.10h q .
\]
利用 (4) 进一步有
\[
 b>0.9988,\qquad
 \frac{\|Y\|}{rv}=\frac{\sqrt{1-b^2}}r<\sqrt{2.2h}<0.412,\quad
 1\le i<1.412,\quad 0<o\le2p. \tag{7}
\]

要实现这一极小点，第一轮需输出第一层质量 \(p^2\) 和第三层质量 \(v^2q i^2\)。集中分配给出第三层比例 \(q\)，所需比例满足 \(q\le q i^2<1/4\)。因 \(f>0\)，必有 \(n\ge2\)。把 \(n\rho\) 个位置尽量均衡地分给 \(K\) 个块，块比例 \(x_j\le\rho/K+1/n<3/4\)。此时第一层质量仍为 \(p^2\)，第三层比例
\[
             \frac{4\sum_j x_j(1-x_j)}{K v^2}
                  \ge \frac1{4(1-\rho/K)}\ge\frac14 .
\]
混合两种首轮方案，能取到所需比例。按置换平均后的 Gram 等距拼接，即可接上第二轮的 \(\zeta\)。连续模型也允许相同构造。此处的网格构造仅需一次混合。

## 3. 乘子方程和一致常数

由 (7)，球约束不活跃。\(rv i\) 的梯度为 \(-g-rY/(vb)\)，范数至少为 \(\sqrt G-0.412q/b>0\)。在 \(i>0\) 邻域内把约束写作 \(i^2\ge1\)，对 \(H/2+\mu v^2 q(1-i^2)/2\) 取一阶必要条件，得到
\[
 \begin{gathered}
 S=KP,\qquad \mu\ge0,\quad \mu(i-1)=0,\\
 Z b=S+q(\mu-p o),\qquad ZY+rv(\mu g+o g')=0,\\
 \nu p=p(Z+S)+v^2q o,\qquad \gamma=S/(\nu p) .
 \end{gathered} \tag{8}
\]
这里使用 \(\mu i=\mu\)。按 \(e,b_0,W\) 三个方向合并，(8) 给出整个空间中的等式
\[
          \big[ZI+D(K\Pi_0+\Pi_2)D-\nu\Pi_0-\mu\Pi_2\big]\zeta=0 . \tag{9}
\]

由 (4)、(5)、(7)、(8)，
\[
 Z\ge S-2p^2q\ge(1-1.1q)/h>0.980/h>12.7,
 \qquad
 Z(1-b)<\frac{1.10(1.007+h q\mu)}{0.9988}q
               <(1.11+0.0012\mu)q .
\]
若 \(\mu>0\)，由 \(i=1\) 和 (8) 得 \(G\mu=Z(1-b)+J o\)。故无论约束是否活跃，都有
\[
      G\mu\le(1.11+0.0012\mu)q+2pG.
\]
以 \(G>0.987,\ q<0.013\) 移项即得 \(\mu<1.5\)，进而 \(Z(1-b)<1.12q,\ Z<1.01/h\)。又
\[
 \frac JG=t+\frac{(t-p)q}G\le1-2f+0.30q,\quad
 \frac{\mu}{2p}\le0.81q+\max(0,J/G)
            \le\max(0.011,\,1-1.94f). \tag{10}
\]

由 (8) 可得
\[
    \nu p-2pS=\frac{p S(1-b)+q(p\mu-P o)}{b}
                  \ge-\frac{2pP q}{b}.
\]
利用 \(0.982/h<S<1.007/h,\ Z<1.01/h\) 和 (7)，从而
\[
 \nu p>\mu,\qquad
 0.65<\gamma\le\frac{1}{2p(1-q/(Kb))}
                 \le\frac{1+0.007q}{2p}<0.71 . \tag{11}
\]
以上界限对 \(f\) 任意接近零或一都成立。

## 4. 适合集中分配的折线界

令
\[
 a=(Z-\mu)(Z+1),\quad L=Z+1-\mu,\qquad Q=Z-\mu-\mu(Z+1)\gamma^2 .
\]
由 \(Z>12.7,\ \mu<1.5\) 得 \(a>150,\ a>3\mu\)，且 \(\gamma(a-\mu)>Z\ge Q\)。下面证明
\[
         Q>2\gamma\mu\left(1+2f+
                    \frac{8\mu f^2}{a+\mu(1-4f)}\right). \tag{12}
\]
括号内最后一项至多 \(0.09f^2\)。若 \(\mu/(2p)\le0.011\)，则 \(\mu<0.017\)，用 \(Z>12.7,\ \gamma<0.71\) 得 \(Q>12\)，而右边小于 \(0.1\)。

其余情形由 (10) 得 \(\mu/(2p)\le1-1.94f\)。由 (5)，\(p_a^2-p^2\le h q/2\)，故 \(p_a/p\le1+0.1q\)。结合 (11)，
\[
 \begin{aligned}
 \mu&\le2p_a(1-1.93 f),\qquad \gamma\mu\le1-1.93 f,\\
 \mu\gamma^2
   &\le \frac{(1-1.94 f)(1+0.007q)^2(1+0.1q)}{2p_a}
      \le\frac{1-1.93 f}{2p_a}.
 \end{aligned} \tag{13}
\]
最后用了 \((1+0.007q)^2(1+0.1q)\le1+0.12q\) 及 \(q\le0.052f\)。因 \(1.1q<0.058 f\)，有
\[
 Z(1-\mu\gamma^2)
  \ge\frac{1-1.1q}{h}\left(1-\frac{1-1.93f}{2p_a}\right)
  \ge\frac{1-1/(2p_a)}h .
\]
另有 \(2\gamma\mu(1+2f+0.09f^2)\le2(1-1.93 f)(1+2.09 f)\le2+0.32 f\)。将以上界代入 \(Q=Z(1-\mu\gamma^2)-\mu-\mu\gamma^2\)，由于 \(2p_a\cdot1.93>0.32\)，得到
\[
 Q-2\gamma\mu(1+2f+0.09f^2)
  \ge\frac{1-1/(2p_a)}h-2p_a-\frac1{2p_a}-2
  =\frac{1-p_a}h-2p_a-2>0.
\]
末个严格不等式等价于 \(p_a(1+2h)<1-2h\)，平方后即
\(1-13h-4h^3>0\)，可直接代入 \(h\le0.0767\) 核对。这证明 (12)。

对 \(0\le x\le1,\ y=1-2x\)，考虑[相邻势的单块函数](wide-stable.md)
\[
 \varphi(x)=\frac{Z-\mu+y^2-2\gamma L y+\gamma^2(Z+1-\mu y^2)}{a+\mu y^2}.
\]
它严格递增，因为
\[
 \varphi'(x)=4L\frac{\gamma(a-\mu y^2)-Qy}{(a+\mu y^2)^2}>0.
\]
本章只需一条凸折线作为上界。取 \(\ell\) 为连接 \(\varphi\) 在 \(0,f,1\) 三点函数值的分段线性插值。直接通分得到整段弦与函数之差
\[
 D_*(x)=(1-x)\varphi(0)+x\varphi(1)-\varphi(x)
   =\frac{4x(1-x)(Q+2\gamma\mu y)}{Z(a+\mu y^2)} . \tag{14}
\]
由 (12)，差在开区间为正，故 \(\ell\) 递增且凸。进一步有 \(\varphi\le\ell\)。

- 当 \(0<x\le f\)，比较 \(D_*(x)/x\) 和 \(D_*(f)/f\)。前者不小于后者，因为 \((1+y)/(a+\mu y^2)\) 在 \([-1,1]\) 递增，\(Q+2\gamma\mu y\) 为正且不减。
- 当 \(f\le x<1\)，需 \(D_*(x)/(1-x)\ge D_*(f)/(1-f)\)。令
\[
             \alpha=\frac{(1-t)(Q+2\gamma\mu t)}{a+\mu t^2}>0 .
\]
所需即 \((1-y)(Q+2\gamma\mu y)-\alpha(a+\mu y^2)\ge0\)。左端关于 \(y\) 凹，在 \(t\) 为零。在 \(-1\) 非负等价于
\[
      Q[a+\mu(1-4f)]\ge2\gamma\mu[a(1+2f)+\mu(1-2f)],
\]
这正由 (12) 保证，故整个 \([-1,t]\) 上成立。

对于任一分配 \(F=(x_j)\)，先把总量增至 \(\rho\)，再不断将两个内点中较小者的量向较大者转移，直至有一个成为端点。因 \(\ell\) 递增且凸，这些操作不会减小其和，最终恰为 \(E\) 的置换。因此
\[
       \sum_j\varphi(x_j)\le\sum_j\ell(x_j)
                  \le\sum_j\ell(E_j)=\sum_j\varphi(E_j). \tag{15}
\]

## 5. 对所有扇区的下界

取任一连续分配 \(F\) 的反射 \(D_F\)，置
\[
 M=ZI+D_F\Pi_2D_F-\mu\Pi_2,\qquad u=D_F e .
\]
由 \(Z>\mu\) 知 \(M\) 正定。所需的相邻势不等式
\[
        ZI+D_F(K\Pi_0+\Pi_2)D_F-\nu\Pi_0-\mu\Pi_2\succeq0 \tag{16}
\]
等价于 \(\nu\Phi(F)\le1\)，其中配方给出
\[
 \Phi(F)=\langle e,(M+Kuu^\top)^{-1}e\rangle
        =\min_s \left(\langle e-su,M^{-1}(e-su)\rangle+s^2/K\right).
\]
在 \(F=E\) 时，由 (9) 得 \((M+Kuu^\top)\zeta=\nu p e\)，
\(\langle e,\zeta\rangle=p,\ \langle u,\zeta\rangle=P\)。故 \(\nu\Phi(E)=1\)，且取极小的 \(s\) 为 \(KP/(\nu p)=\gamma\)。

对所有分配均固定 \(s=\gamma\)。按块求逆，得
\[
     \Phi(F)\le\gamma^2/K+\frac1K\sum_j\varphi(x_j).
\]
具体地，在每块均匀方向与有效块内方向上，取反射为
\(\left(\begin{smallmatrix}y&\sqrt{1-y^2}\\\sqrt{1-y^2}&-y\end{smallmatrix}\right)\)，
\(\Pi_2=\operatorname{diag}(0,1)\)。该块 \(M\) 的行列式为 \(a+\mu y^2\)，对向量
\((1-\gamma y,-\gamma\sqrt{1-y^2})\) 的逆二次型即 \(\varphi(x_j)\)。端点只需均匀方向，公式不变。其余块内方向与该向量正交且不耦合。由 (15) 和 \(E\) 处取等得 \(\Phi(F)\le\Phi(E)\)，证毕 (16)。

第一轮后，单个扇区的势为
\[
 \nu\left(1-\frac{2\sum_j x_j}{K}\right)^2+
        \frac{4\mu}K\sum_j x_j(1-x_j).
\]
每个偏导至多 \(4(-\nu p+\mu)/K<0\)。用满预算后，集中分配使平方和最大，故首轮势至少 \(\nu p^2+\mu v^2q\)。将 (16) 对第二轮各扇区的输入 Gram 求迹并相加，由层质量拼接，任意算法的终点均满足
\[
 \begin{aligned}
       K u_0+u_2 &\ge \nu p^2+\mu v^2q-Z\\
                 &= \nu p^2+\mu v^2q i^2-Z
                  = K P^2+v^2 q o^2 .
 \end{aligned}
\]
两处等号分别由互补性及 (9) 给出。此处可先做块和块内置换平均，故对原始非对称算法的零错误可行性也有效。第 2 节已经在两模型中构造出右端。于是 (6) 的极小值和 1 比较即可判定 (5) 中任一预算，(2) 的其余预算已由 \(H_0\) 判定，定理得证。

这里仅证明两轮保证正确的门槛及相应区间内的可行性判定。没有把 (6) 解释成任意成功率的优化公式，也没有假设连续门槛 \(c\) 为有理数或网格点。
