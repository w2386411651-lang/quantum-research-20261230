# 为什么离散角度门槛还要增加一个槽

RuoyuLiu，接续[相邻宽度衔接计划](plan-capacity-redistribute-ramp.md)第 2 项。本地理论稿，待独立复核。

## 1. 一个与块长无关的下界

考虑唯一标记、只报块号、保证正确的标准并行位查询。\(J\) 轮的宽度须事先给定，总代价 \(M\) 为各轮预留槽数之和，最小值记 \(C_{\rm var}\)。允许任意分配、闲置、相干控制、辅助空间与轮间操作。依[离散预算](capacity-redistribute-rounding.md)，每个块含 \(n\) 个地址，块数为 \(K\)，取
\[
 t=1/K,\qquad h=\sqrt t,\qquad \omega=\arcsin h,\qquad
 \beta(y)=2\arcsin(h\sqrt y),\qquad
 J\widehat\beta(T/(nJ))=\pi/2-\omega .
\]
这里 \(\widehat\beta\) 在线性插值网格 \(0,1/n,\ldots,K\) 上与 \(\beta\) 相同。固定正整数 \(k\)，令
\[
 n\ge2,\quad m=kn,\quad \epsilon=\pm1,\quad y_\star=k+\epsilon/n,\quad
 T/J=m+\epsilon\alpha,\qquad 0<a_0\le\alpha\le b_0<1.                 \tag{1}
\]

**定理。** 对充分大 \(J\)，有
\[
              \boxed{\ C_{\rm var}\ \ge\ \left\lceil T+\frac{0.09}{J}\right\rceil .\ }     \tag{2}
\]
起点只依赖 \(k,a_0,b_0\)，允许块长 \(n\) 随 \(J\) 任意增长。固定 \(n\) 时更具体地，
\[
 J(C_{\rm var}-T)\ \ge\
 \frac{n-1}{8n}\frac{\sqrt k(\sqrt k+\sqrt{y_\star})}{y_\star(1-\alpha)}-o(1).               \tag{3}
\]
当 \(n,J\) 同时趋于无穷时，有
\[
 J(C_{\rm var}-T)\ \ge\ \frac14
 \begin{cases}
       1/(1-\alpha), & \alpha\le1/2,\\
       3/(2-\alpha), & \alpha\ge1/2
 \end{cases}
 -o(1).                                                                                          \tag{4}
\]

每个固定 \(k,n,\epsilon\) 和任意非退化内区间里，均存在无穷多组整数 \(K,J\) 使
\[
         0<J(\lceil T\rceil-T)<0.09,\qquad C_{\rm var}=\lceil T\rceil+1 .       \tag{5}
\]
因此即使先作有利的向上取整，离散角度界仍可能低估。结合[渐变构造](capacity-redistribute-ramp.md)，在该构造覆盖的参数下，取整前需加的统一修正量级为 \(1/J\)。取整后 \(C_{\rm var}-T\) 还含整数余量，不能直接断言该差为 \(O(1/J)\)。

## 2. 每轮的角度损失如何限制块内长度

由[反向读出](capacity-terminal-reverse.md)第 1 节，按逆序从完美读出端走到均匀初态。每步在扇区直和中作用反射 \(D\)，第 \(\sigma\) 类扇区在 \(n\sigma\) 个地址上变号。以 \(P\) 记每个扇区的全体均匀投影，\(Q=I-P\)，\(B\le Q\) 记块内零和投影。单位向量 \(X\) 的三层由
\[
 p=\|PX\|=\sin\theta,\quad C=\|QX\|=\cos\theta,\quad
 r=\|BX\|,\quad R=r/C\quad(C>0)
\]
确定。轮间允许保持三层长度的旋转。下标 \(0\) 对应读出端，\(J\) 对应均匀初态，故 \(Kp_0^2+r_0^2=1,\ \theta_J=\pi/2\)。下文只需处理 \(M<nK/2\)。逆序第 \(i\) 轮宽度 \(w_i\)，令 \(y_i=w_i/n\)，定义
\[
 \delta_0=(\omega-\theta_0)/h,\qquad
 \delta_i=(\theta_{i-1}+\beta(y_i)-\theta_i)/h,\qquad
 \Delta=\sum_{i=0}^J\delta_i .
\]
由[单步角度界](capacity-terminal.md)各项非负。又因 \((\arcsin x)'\ge1\)，
\[
 R_0^2\le 2\delta_0/(1-t).
                                                                    \tag{6}
\]

固定输入满足 \(C>0\) 的一个正宽度步骤，省略 \(i\)，撇号代表输出。记 \(y=w/n\)，\(A=1-2ty>0,\ S=\sqrt{1-A^2}\)，并令 \(\mathcal A\) 在第 \(\sigma\) 类扇区上为 \(1-2t\sigma\)，其中 \(0\le\sigma\le y\)。于是 \(PDP=\mathcal A P,\ \|QDP\|\le S\)。取 \(e'=PDX/p'\)（若 \(p'=0\)，任取 \(P\) 内单位向量）。置
\[
  z_{\rm in}=QX/C,\qquad z=QD e'/S,\qquad
  E=PX-(p/A)PD e',\qquad C_*=\cos(\theta+\beta(y)).
\]
此处 \(z\) 无需归一化，\(\|z\|\le1\)。将 \(p'=\Re\langle X,D e'\rangle\) 配方，利用 \(\|PD e'\|^2=1-S^2\|z\|^2\)，得到恒等式
\[
 2[\sin(\theta+\beta(y))-p']
 =\frac{A}{p}\|E\|^2+CS\|z_{\rm in}-z\|^2
       +\frac{S}{A}C_*(1-\|z\|^2).                                  \tag{7}
\]
若 \(p=0\)，第一项取零。只要 \(\theta+\beta(y)<\pi/2\)，左边至多为 \(2C'h\delta_i\)，右边各项均非负。

由 \(D^2=I\)，有 \(QD z=-\mathcal A z\)，从而
\[
 QDX=-(C_*/A)\mathcal A z+QDE+C QD(z_{\rm in}-z).
\]
利用 \(B\) 与 \(\mathcal A\) 交换、\(C_*/A\le C\)，得
\[
 r'\le (C_*/A)R+2C\|z_{\rm in}-z\|+S\|E\| .
\]
除以 \(C'\ge C_*\)，对式 (7) 前两项应用加权柯西不等式，便有
\[
 R'\le A^{-1}R+D_i\sqrt{\delta_i},\qquad
 D_i^2=2h\left(\frac{4C}{SC'}+\frac{pS^2}{AC'}\right).
                                                                    \tag{8}
\]
并且 \(C/C'\le 1+S/C'\)，因为在上述角度范围内 \(C-C_*\le\sin\beta(y)=S\)。

## 3. 非整块宽度要求一定的块内长度

记 \(\chi(x)=\{x\}(1-\{x\})\)，其中花括号表示小数部分。该函数连续且 Lipschitz 常数为 1。令
\[
                d(y)^2=\frac{\chi(y)}{y(1-ty)} .
\]
扇区内的块占用比例为 \(x_j\)，总和为 \(\sigma\)，扇区的均匀单位向量记 \(e_\sigma\)。尽量填满整块使 \(\sum_j x_j^2\) 最大，故
\[
 \|BD e_\sigma\|^2=4t\sum_j x_j(1-x_j)\ge4t\chi(\sigma),\qquad
 S^2-\|QD e_\sigma\|^2=4t(y-\sigma)(1-t(y+\sigma))\ge4tA(y-\sigma).
\]
依 \(e'\) 各扇区的平方长度加权，再用 \(\chi(y)\le\chi(\sigma)+y-\sigma\)，得
\[
                d(y)^2\le\|Bz\|^2+(1-\|z\|^2)/A .                  \tag{9}
\]
因 \(\|Bz\|\le R+\|z_{\rm in}-z\|\)，对式 (7) 后两项应用加权柯西不等式，有
\[
 d(y)\le R+E_i\sqrt{\delta_i},\qquad
 E_i^2=\frac{2hC'}{S}(1/C+1/C_*)\le\frac{4h}{S}(1+h\Delta/C_*).      \tag{10}
\]
最后一个不等式用到 \(C'\le C_*+h\delta_i\)。

第 \(J\) 步若 \(p'=1\) 且 \(h\delta_J<\beta(y)\)，则 \(X=D e'\)，
\(C=S\|z\|=\sin(\beta(y)-h\delta_J)>0\)。于是 \(\|Bz\|\le R\)，
\(1-\|z\|^2\le2h\delta_J/S\)。此时无需 \(C_*>0\)，式 (9) 给出同样形式的下界，取 \(E_J^2=2h/(AS)\) 即可。

## 4. 角度与槽数的换算，及有限判据

令 \(g_h(y)=\beta(y)/h\)，\(\ell\) 为通过 \(k,y_\star\) 两点函数值的仿射函数。以 \(l=\min(m,m+\epsilon)\) 记较小宽度，定义
\[
 s_j=g_h((j+1)/n)-g_h(j/n),\quad s=s_l,\qquad
 \gamma=\min(s_{l-1}-s,\ s-s_{l+1}).
\]
要求相邻三格在 \([0,K/2]\) 中。严格凹性给出 \(\gamma>0\)，且网格上的 \(\ell-g_h\) 非负，在这对宽度外至少为 \(\gamma\)。由式 (1) 和 \(\theta_J=\pi/2\)，
\[
        \Delta+\sum_{i=1}^J[\ell(y_i)-g_h(y_i)]=s(M-T).              \tag{11}
\]
因此只要 \(s(M-T)<\gamma\)，每轮宽度必须是 \(m\) 或 \(m+\epsilon\)。

**可直接计算的必要条件。** 给定整数 \(1\le b<J\)，取 \(M=Jm+\epsilon b<nK/2,\ L=J-b,\ e=M-T\)。设 \(0\le e<1,\ se<\gamma\)，且
\[
 \omega+L\beta(k)+\beta(y_\star)<\pi/2,\qquad c=\cos(\omega+L\beta(k)+\beta(y_\star)).
\]
如果 \(M\) 可行，逆序第一个非整块宽度前至多有 \(L\) 个整块宽度。直至该非整块步骤，均有 \(C_*\ge c\)。以下取 \(A=1-2tk,\ S=\sin\beta(k),\ S_\star=\sin\beta(y_\star)\)，令
\[
 D^2=2h\left[\frac{4(1+S/c)}{S}+\frac{S^2}{Ac}\right],\qquad
 E_\star^2=\frac{4h}{S_\star}(1+hse/c).
\]
由式 (6)、(8) 迭代至该步之前，再接式 (10)，将各项 \(\sqrt{\delta_i}\) 用柯西不等式合并，得
\[
         e\ \ge\ \mathcal B=
 \frac{d(y_\star)^2}
 {s\left[2A^{-2L}/(1-t)+D^2\sum_{j=0}^{L-1}A^{-2j}+E_\star^2\right]} .    \tag{12}
\]
若 \(e<\mathcal B\)，则总数 \(M\) 不可行，所有更小总数也由闲置补齐排除。

**用于确认下一整数的充分条件。** 若 \(m\le K\)，令 \(d=d(y_\star)\)。在 \(m+\epsilon\) 这一宽度取最集中分配。在 \(m\) 这一宽度可从 \(k\) 个满块到 \(m\) 个不同块各占一个地址，最速方向的块内平方比值从零变为 \((1-1/n)/(1-tk)\)。当
\[
       d^2\le (1-1/n)/(1-tk),\qquad d^2<1
\]
时，相干混合这两种分配就可达到公共比值 \(R=d\)。取
\[
 \theta_d=\arcsin\left(h\sqrt{\frac{1-d^2}{1-td^2}}\right).
\]
从该读出角开始，每步均可保持比值并走满角度。具体说，同一宽度的满预算扇区中取均匀层单位向量 \(e_0\)，置 \(v=(De_0-Ae_0)/S\)，其中 \(A,S\) 取该步参数。则
\(D(e_0\sin\theta+v\cos\theta)=e_0\sin(\theta+\beta)-v\cos(\theta+\beta)\)。
若最后跨过目标，则从正向均匀初态用该步与闲置相干混合，将非均匀长度从 \(S\) 调到所需长度而保持其层比值，其余轮次闲置，见[离散预算](capacity-redistribute-rounding.md)第 2 节。所以取 \(b'=b+\epsilon\in[0,J]\)，只需
\[
        \theta_d+(J-b')\beta(k)+b'\beta(y_\star)\ge\pi/2               \tag{13}
\]
就得到 \(M+1\) 可行。

以下各行 \(M=\lceil T\rceil\)，两个小数均向下截到六位。配套 [Arb 区间核验](verify_redistribute_drift.py) 逐项检查式 (12) 的前提、严格反向不等式及式 (13)。

| \(k\) | \(n\) | \(\epsilon\) | \(K\) | \(J\) | \(b\) | \(M\) | \(e\) | \(\mathcal B\) | \(C_{\rm var}\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1|6|−1|108|8|4|44|0.012255|0.034159|45|
|1|6|+1|233|11|6|72|0.018931|0.025696|73|
|2|6|−1|220|8|3|93|0.009095|0.023044|94|
|2|6|+1|802|15|9|189|0.006297|0.023887|190|
|3|6|−1|326|8|4|140|0.024298|0.029835|141|
|3|6|+1|344|8|4|148|0.012755|0.027973|149|
|1|2|−1|154|11|6|16|0.014900|0.026178|17|
|1|2|+1|211|10|4|24|0.006124|0.010251|25|

## 5. 统一估计与增长的块长

式 (1) 给出 \(K\asymp_k J^2\)，因为 \(k,y_\star\) 均位于 \([1/2,k+1/2]\) 且在 \([0,1]\) 上 \(x\le\arcsin x\le\pi x/2\)。证明式 (2) 至 (4) 时只须处理 \(J(M-T)\) 有界的可行子列。此时 \(M<nK/2\)，\(s=O_k(1/n)\)，式 (11) 给出 \(\Delta=O(1/(nJ))\)。

固定 \(n\) 时，\(\gamma\) 有严格正的极限，所以充分大时只有两种宽度。当 \(n\to\infty\) 时，所有 \(y_i\) 一致趋于 \(k\)。事实上，\(\ell\) 在任何固定紧区间上一致趋于 \(2\sqrt y\) 在 \(k\) 处的切线，\(g_h\) 趋于 \(2\sqrt y\)。在 \(k\) 两边任意固定的小距离处，差值都有正下界。向外走差值只增不减，与式 (11) 合用即得结论。两种情形下所有 \(y_i\) 都一致远离零并有界。

对 \(i<J\)，将余下各步相加有
\[
 \pi/2-\theta_{i-1}-\beta(y_i)
   =\sum_{j>i}\beta(y_j)-h\sum_{j\ge i}\delta_j\ \ge\ c_1(J-i)h
\]
其中 \(c_1>0\)。故 \(C_{*i}\ge c_2(J-i)h\)，且 \(C'_i\ge C_{*i}\)。由式 (8)、(10) 和第 \(J\) 步的单独估计，
\[
     D_i^2\le4/\sqrt{y_i}+O(1/(J-i))\quad(i<J),\qquad E_i^2=O(1)\quad(i\le J).
\]
这里用 \(S_i=2h\sqrt{y_i}(1+O(t))\) 及 \(C_i^{\rm in}/C'_i\le1+S_i/C'_i\)。任意连续乘积 \(\prod A_i^{-1}=1+O(Jt)=1+O(1/J)\)。迭代式 (8)，将式 (6) 的起点与式 (10) 的末项一并应用柯西不等式，得到对每个 \(i\) 一致成立的
\[
       d(y_i)^2\le \Delta\left[4\sum_{j<i}1/\sqrt{y_j}+O(\log J)\right].       \tag{14}
\]

固定 \(n\) 时，在第一个非整块宽度处用式 (14)。此前整块步数至多 \((1-\alpha)J+O(1)\)，且
\[
 d(y_\star)^2\longrightarrow (n-1)/(n^2 y_\star),\qquad
 s\longrightarrow s_0=2|\sqrt{y_\star}-\sqrt k|.
\]
代入 \(\Delta\le s(M-T)\) 得式 (3)。

当 \(n\to\infty\) 时，令 \(z_i=w_i-m\in\mathbb Z\)。有
\(s\sim1/(n\sqrt k)\)，
\(d(y_i)^2=(1+o(1))|z_i|/(kn)\)，误差一致。式 (14) 给出
\[
           |z_i|\le 4J(M-T)i/J+o(1).
\]
再取子列使 \(4J(M-T)\to H,\ \alpha\to x\)。因
\(\sum_i |z_i|\ge|M-Jm|\)，
\[
              x\le \int_0^1\lfloor H u\rfloor\,du .
\]
确切地说，可先将上界换成 \(\lfloor Hi/J+\xi\rfloor\) 取黎曼和，再让 \(\xi\downarrow0\)。右侧在 \(0\le H\le1\) 时为零，在 \([1,2]\) 为 \(1-1/H\)，在 \([2,3]\) 为 \(2-3/H\)。因 \(0<x<1\)，反解便得式 (4)。

最后，式 (3) 中 \(1/(1-\alpha)\) 前的系数至少为 \((1+\sqrt{3/2})/24>0.09\)，因为 \(1/2\le y_\star/k\le3/2\) 且 \((n-1)/(8n)\ge1/16\)。式 (4) 的主项至少 \(1/4\)。若式 (2) 不一致成立，存在反例子列，其符号固定，且 \(n\) 固定或趋于无穷。两种情形均已排除。

## 6. 取整仍会多一槽的无穷序列

固定 \(k,n,\epsilon\)，在要求的开区间内任选有理 \(\alpha_0\)。令 \(J\) 跑过其分母的倍数，\(b=J\alpha_0,\ M=Jm+\epsilon b\)。暂将 \(K\) 看成实数变量，设
\[
 F_M(K)=\omega+(J-b)\beta(k)+b\beta(y_\star)-\pi/2,\qquad
 S_0=(1-\alpha_0)\sqrt k+\alpha_0\sqrt{y_\star},\quad
 B_0=(1-\alpha_0)k^{3/2}+\alpha_0 y_\star^{3/2}.
\]
充分大时，严格递减的 \(F_M\) 有唯一零点 \(X_J\asymp J^2\)。展开反正弦得
\[
 \tfrac\pi2\sqrt{X_J}=1+2S_0J+(1/6+JB_0/3)/X_J+O(J/X_J^2),\qquad
 X_J=\frac4{\pi^2}(1+2S_0J)^2+\frac{B_0}{3S_0}+O(1/J).
                                                                    \tag{15}
\]

式 (15) 的二次多项式中，二次项与一次项系数之比 \(S_0\) 无理。否则，移项后平方表明 \(\sqrt k,\sqrt{y_\star}\) 均有理。于是 \(k\) 为平方数，而既约分数 \((kn+\epsilon)/n\) 的分子、分母也都是平方数，使正整数 \(kn, kn+\epsilon\) 成为相邻平方数，矛盾。沿分母的倍数取 \(J\) 后，系数比仍无理。

为说明 \(\{X_J\}\) 落入任意开子区间的频率有正下界，记取倍数后的多项式为 \(P(v)\)。对任意非零整数 \(q\)，序列 \(\exp(2\pi\mathrm i qP(v))\) 的平均趋于零。若二次系数有理，可按其分母分余数类，在各类对无理一次项求几何和。若二次系数无理，将序列平均改为连续 \(H\) 个平移的平均，固定 \(H\) 时边界误差趋零。由柯西不等式，平均模的平方至多为平移平均的模平方的均值加 \(o(1)\)。展开后对角项为 \(1/H\)，异位项都是无理一次相位的几何平均，趋于零。再令 \(H\to\infty\)。式 (15) 的 \(o(1)\) 扰动不改变上述结论。在目标小区间中心 \(u_0\) 取
\[
         \left[(1+\cos(2\pi(u-u_0)))/2\right]^N .
\]
它沿序列的平均趋于常数项 \(4^{-N}\binom{2N}{N}\ge1/(2N+1)\)，而在区间外至多为某个 \(r^N,\ 0<r<1\)。固定充分大的 \(N\) 即得正下频率。

现取整数 \(K=\lfloor X_J\rfloor\)。当 \(\{X_J\}\) 位于 \((0,1)\) 中的固定闭子区间时，由
\[
 -F_M'(K)=K^{-3/2}\left[
 \frac1{2\sqrt{1-t}}+
 \frac{(J-b)\sqrt k}{\sqrt{1-tk}}+
 \frac{b\sqrt{y_\star}}{\sqrt{1-ty_\star}}
 \right]
\]
及中值定理，\(F_M(K)/(hs)=O(1/J)\)，故插值解仍在同一格内，且
\[
       J(M-T)=\frac{JF_M(K)}{hs}
              =\frac{\pi^2}{16 S_0 s_0}\{X_J\}+o(1).
\]
取足够接近零而不含零的闭子区间，可保证 \(0<J(M-T)<0.09\)。此时 \(\alpha\to\alpha_0\)，式 (2) 严格排除 \(M=\lceil T\rceil\)。

最后核实 \(M+1\) 可行。固定块长时最终必有 \(m\le K\)。且
\[
 d(y_\star)^2=\frac{1-1/n}{(kn+\epsilon)(1-ty_\star)}
        \le\frac{1-1/n}{1-tk}<1
\]
对充分大 \(K\) 成立，包括 \(kn+\epsilon=1\) 的情形（此时 \(y_\star<k\)）。置 \(\chi_n=(n-1)/n^2\)，则
\[
 \frac{\omega-\theta_d}{hs}\ \longrightarrow\
 \frac{1-\sqrt{1-\chi_n/y_\star}}{s_0}
 =\frac{n-1}{2n}\frac{\sqrt k+\sqrt{y_\star}}
            {y_\star(1+\sqrt{1-\chi_n/y_\star})}<1 .
\]
当 \(k\ge2\)，右侧至多为 \((1+2/\sqrt3)/\sqrt6<1\)。当 \(k=1,y_\star>1\)，由 \(1+\sqrt{y_\star}<2y_\star\) 即得。当 \(k=1,y_\star<1\)，用 \((n-1)/n=y_\star\) 可得该极限恰为 \(1/2\)，包含 \(n=2\) 的情形。因此增加一槽提供的角度 \(hs\) 足够支付起始损失，式 (13) 成立，证毕。

这里的正下频率只针对上述每个固定 \(\alpha_0\) 的整数倍序列并配以 \(K=\lfloor X_J\rfloor\)。没有对全部整数对的比例作断言。
