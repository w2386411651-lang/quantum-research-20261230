# 并行槽分配受限时的定量成功率损失

2026 年 12 月 29 日。RuoyuLiu，依据[比例失配计划](plan-para-gap.md)，仅供本地复核。

## 1. 问题与主界

使用[并行曲线稿](para-curve.md)中的位查询模型、符号和式号。\(N=Kn,\ K\ge3,\ k=K-1,\ 1\le m<n\)，一轮最多同时查询 \(m\) 个地址。记 \(P_T\) 为至多 \(T\) 轮的最优最坏输入成功率。本章处理
\[
 \ell<T<G,\quad t=T-\ell,\quad d=2\theta,\quad \alpha=td,\quad
 H_->H_*,\qquad v=A_0\cos\alpha-W\sin\alpha\ge0 . \tag{1}
\]
参数 \(\ell,G,A_0,B_0,C_0,W,H_-,H_*\) 的计算见该稿第 1 节。该稿已证明此时 \(P_T<1-a^2v^2,\ a=\sqrt{k/K}\)。下面给出仅用输入参数计算的正间距。方法只检查全局末轮和局部首轮的误差，允许真实算法在各处都不按两段结构执行。

令
\[
 p=\cos\alpha,\qquad
 s=-C_0\sin\alpha/(kW),\qquad r=B_0\sin\alpha/W,
\quad h=\sqrt{H_*}\sin\alpha,\qquad h_-=\sqrt{H_-}\sin\alpha .
\]
这里 \(h=\sqrt k\,|s|\)。由曲线稿式 (5) 对 \((p,s,r)\) 迭代 \(\ell\) 次，得末端振幅 \(p_f,s_f>0\)，也可直接用 \(p_f=(p+s+v)/2,\ s_f=(p+s-v)/2\)。这组振幅仅用于证明。即使真实算法不能在 \(t\) 轮达到比例 \(H_*\)，也可以把它作为比较点。

**定理。** 第 2 节定义的 \(\varepsilon>0\) 满足
\[
 \boxed{\quad
 P_T\le 1-a^2\max\left\{
 v^2+v\varepsilon,\quad
 \left(v+\frac{p_f\varepsilon}{1/a+v}\right)^2\right\} .
 \quad} \tag{2}
\]
当 \(v=0\) 时仍有 \(1-P_T\ge a^4p_f^2\varepsilon^2>0\)。这避免了在临界处除以零，也不依赖紧性论证来推断间距为正。

## 2. 显式常数

使用曲线稿式 (7) 处的势和其后的第一步局部旋转。记
\[
 \begin{gathered}
 L=N/m,\quad M=\sqrt{L-K},\quad
 g=2(p-ks+Mr)/L,\qquad
 (p^+,s^+,r^+)=(p-g,s+g,Mg-r),\\
 D=(A_0/p,-W/\sin\alpha,-W/\sin\alpha),\\
 D^+=\left(
 \frac{A(\phi_0-\delta)}{p^+},
 \frac{C(\phi_0-\delta)}{k s^+},
 -\frac{B(\phi_0-\delta)}{r^+}\right),\qquad
 \Delta_i=D_i^+-D_i .
 \end{gathered}
\]
由曲线稿第 4 至 6 节，即使 \(v=0\)，也有 \(g>0,\ \Delta_i>0\) 以及
\[
 \eta=\frac{2(A_0-C_0-M B_0)}{Lg}<0,\qquad
 b_1-b_0=\frac{(K-2)/k-\eta(p+s)}g>0 .
\]
这里 \(b_i\) 指曲线稿式 (11) 使用的配方系数。依次计算
\[
 \begin{aligned}
 \Lambda&=2p(D_0-D_1),\\
 U&=\frac{2\sin(\alpha-d)}{\sin d},\qquad
 V=\frac{Nh_-}{2\cos(\alpha-d)},\\
 F&=\frac{(1-h^2)^2}{\Delta_1}
 +\frac{h^2(1-h^2)}{\min(\Delta_0,\Delta_2)}
 +\frac{(1-h^2)s^2+h^2p^2}{g^2(b_1-b_0)},\\
 C_g&=U/\Lambda+F,\qquad B_g=V/\Lambda,\qquad D_g=h_--h,\\
 u&=\min\{D_g,C_g/(2B_g)\},\qquad
 \varepsilon=\frac{u^2}{C_g}+\frac{D_g-u}{B_g}.
 \end{aligned}\tag{3}
\]
\(C_g,B_g,D_g,\Lambda\) 都严格为正，因而 \(\varepsilon>0\)。第一轮就是整个全局前缀时 \(U=0\)，目标第二层质量为零时 \(h=0\)，两种边界均可直接代入。公式中出现的 \(\Delta_i\) 是三层势的增加量，可以用 \(\min_i\Delta_i\) 统一代替分母中的 \(\Delta_1\) 和 \(\min(\Delta_0,\Delta_2)\)，得到更简短但可能较弱的界。

## 3. 全局末轮的近取等

固定任意算法，所有中途停止分支保留，并用正号槽补齐到 \(T\) 轮。令 \((x_0,x_1,x_2)\) 是第 \(t\) 轮结束后的三层质量，\(X=\sqrt{x_1}\)。我们证明存在非负数 \(z_1,z_2\) 使
\[
 \sqrt{x_0}-p\ge z_1+z_2,\qquad
 h_--X\le\sqrt{U z_1}+V z_2 . \tag{4}
\]

沿用[全局段稿第 2 节](para-global.md)的变号集合 \(S\) 和秩一分解。把查询前的全部向量记为 \(w_j=\xi_j e+y_j,\ y_j\perp e\)，其中 \(e\) 是全体输入标签的均匀单位向量，\(j\) 标记秩一项及其扇区 \(S_j\)。记
\[
 c_0=\cos(\alpha-d),\quad s_0=\sin(\alpha-d),\quad
 c=\|(\xi_j)_j\|_2,\qquad a_j=\xi_j/c.
\]
全局角速度界保证 \(c\ge c_0>0\)，且 \(\sum_j\|y_j\|^2=1-c^2\)。置
\(d_j=2\arcsin\sqrt{|S_j|/N}\)。
非空扇区中取 \(v_j\perp e\) 为 \(P_{S_j}e\) 在 \(e^\perp\) 上投影的单位方向，空扇区令 \(v_j=0\)。查询后的均匀坐标列是
\[
 (\cos d_j\,\xi_j-\sin d_j\,\langle v_j,y_j\rangle)_j .
\]
该列的范数至少为与单位列 \((a_j)_j\) 内积的实部。因此取
\[
 \begin{aligned}
 z_1&=\cos d\,(c-c_0)+\sin d\,s_0
   -\operatorname{Re}\sum_j\sin d_j\,\bar a_j\langle v_j,y_j\rangle ,\\
 z_2&=c\sum_j(\cos d_j-\cos d)|a_j|^2 ,
 \end{aligned}
\]
即得 (4) 第一式。由于 \(0\le d_j\le d<\pi/2\)，Cauchy–Schwarz 和 \(\sum_j\|y_j\|^2\le s_0^2\) 给出 \(z_1,z_2\ge0\)。

构造对照列
\[
 \widehat w_j=a_j(c_0 e+s_0\,(\sin d_j/\sin d)v_j).
\]
此列总平方长度至多一，故
\[
 \begin{aligned}
 \sum_j\|w_j-\widehat w_j\|^2
 &\le2-2c_0c-
 \frac{2s_0}{\sin d}\operatorname{Re}\sum_j\sin d_j\,\bar a_j\langle v_j,y_j\rangle\\
 &=U z_1-2(c_0+s_0\cot d)(c-c_0)
 \le U z_1 .
 \end{aligned}
\]
对照列在 \(|S_j|=m\) 的项经变号变成 \(a_j(p e-\sin\alpha\,v_j)\)。全局段稿式 (1) 的分配界给 \(\|\Pi_1 v_j\|^2\ge H_-\)。记 \(\omega=\sum_{|S_j|<m}|a_j|^2\)，有 \(\omega\le N z_2/(2c_0)\)，因为少用一个不同地址就使 \(\cos d_j-\cos d\ge2/N\)。故变号后对照列的第二层长度至少为 \(h_-\sqrt{1-\omega}\)。变号保持范数，投影不扩张，于是
\[
 X\ge h_-\sqrt{1-\omega}-\sqrt{U z_1}
   \ge h_--V z_2-\sqrt{U z_1}.
\]
这就是 (4)。证明并未假设算法前 \(t-1\) 轮恰好使用全局搜索。

## 4. 局部首轮的比例损失

考察第 \(t+1\) 轮，不要求算法真的只在一个块内查询。把该轮的输入向量合为直和 \(w\)，按各扇区的变号投影取 \(y=(P_S w_S)_S\)。这里每个扇区也可有多个秩一项，投影在各直和项上分别作用。故 \(\|w\|=1,\ \|\Pi_1 w\|=X\)。令 \(e_1\) 为这一轮步后势值减去步前势值所得的增量。我们证明
\[
 X-h\le\sqrt{F e_1}. \tag{5}
\]

置
\[
 Q=\sum_i q_i\Pi_i,\qquad
 (q_0,q_1,q_2)=\frac2g(p,-s,r/M),\qquad z=Qy .
\]
曲线稿式 (11) 的系数恰是 \(q_i=2(D_i^+-\eta)/\Delta_i\)。记
\[
 \begin{aligned}
 Z_0&=\|y\|^2/L-\|\Pi_0 y\|^2,\\
 Z_V&=(K/L)\|y\|^2-\|(\Pi_0+\Pi_1)y\|^2,\\
 E_{\rm q}&=\sum_i\Delta_i\|\Pi_i(w-z)\|^2 .
 \end{aligned}
\]
按该稿的投影不等式 \(Z_0,Z_V\ge0\)。由 \(b_0+k b_1+M^2 b_2=0\) 及配方恒等式，
\[
 e_1=E_{\rm q}+4(b_1-b_0) Z_0+4(b_2-b_1) Z_V . \tag{6}
\]
特别地，\(e_1\ge E_{\rm q}+4(b_1-b_0)Z_0\)。

展开 \(z=Qy\) 的各层质量，并代入
\[
 \|\Pi_1y\|^2=k\|y\|^2/L+Z_0-Z_V,\qquad
 \|\Pi_2y\|^2=M^2\|y\|^2/L+Z_V .
\]
由于 \(h^2=ks^2,\ p^2+ks^2+r^2=1\)，公共项完全抵消，得
\[
 \begin{aligned}
 \|\Pi_1 z\|^2-h^2\|z\|^2
 &=\big((1-h^2)q_1^2+h^2q_0^2\big)Z_0\\
 &\quad-\big((1-h^2)q_1^2+h^2q_2^2\big)Z_V .
 \end{aligned}
\]
从而
\[
 [\|\Pi_1 z\|-h\|z\|]_+
   \le \frac2g\sqrt{\big((1-h^2)s^2+h^2p^2\big)Z_0}. \tag{7}
\]
这个估计不需要枚举查询的地址分配，也不需要除以目标比例 \(h\)。

为核对从 \(z\) 到 \(w\) 的误差，考虑非负三元组 \(l\) 上的函数
\(f(l)=[l_1-h\|l\|_2]_+\)。
当它为正，梯度中下标为 1 的项为 \(1-hl_1/\|l\|_2\)，介于零与 \(1-h^2\) 之间。另两项梯度平方和至多 \(h^2(1-h^2)\)。故
\[
 \sum_i\frac{|\partial_i f|^2}{\Delta_i}
 \le C_\Delta:=\frac{(1-h^2)^2}{\Delta_1}
       +\frac{h^2(1-h^2)}{\min(\Delta_0,\Delta_2)}.
\]
函数沿线段 Lipschitz，其值为零处沿线导数几乎处处为零。沿两组长度 \((\|\Pi_i z\|)_i\) 与 \((\|\Pi_i w\|)_i\) 的连线积分，再用每层范数差不超过该层向量差，得
\[
 [X-h]_+\le [\|\Pi_1 z\|-h\|z\|]_+ +\sqrt{C_\Delta E_{\rm q}}.
\]
将 (7) 代入，用 Cauchy–Schwarz 及 (6)，得到 (5)。

## 5. 从两步误差回到成功率

记任意算法末端非负振幅为 \(\tilde p,\sqrt k\,\tilde s,\tilde r\)，置
\[
 E=\frac{\tilde p^2}{p_f}-\frac{\tilde s^2}{s_f}-v .
\]
由于时刻 \(t\) 的比较势满足 \(D_1=D_2\)，而第 \(t+1\) 轮以后的每轮势值非减，曲线稿第 6 节给出
\[
 E\ge (D_0-D_1)(x_0-p^2)+e_1
   \ge\Lambda(z_1+z_2)+e_1 . \tag{8}
\]
合并 (4)、(5)，再对平方根项用 Cauchy–Schwarz，有
\[
 D_g\le\sqrt{U z_1}+\sqrt{F e_1}+V z_2
 \le\sqrt{C_g(\Lambda z_1+e_1)}+B_g\Lambda z_2 .
\]
设 \(w_0=\sqrt{C_g(\Lambda z_1+e_1)}\)，则
\[
 E\ge\frac{w_0^2}{C_g}+\frac{[D_g-w_0]_+}{B_g}
 \ge\frac{u^2}{C_g}+\frac{D_g-u}{B_g}=\varepsilon .
\]
中间一步是对非负 \(w_0\) 求一元二次函数与线性正部之和的最小值，最小点恰为式 (3) 的 \(u\)。

令 \(\tilde v=\tilde p-\tilde s\)。曲线稿的平方恒等式给
\(\tilde v^2\ge v^2+vE\)。
还需处理 \(v=0\)。由 \(p_f-s_f=v\) 展开可得另一恒等式
\[
 E=\frac{\tilde p+\tilde s+v}{p_f}(\tilde v-v)
       -\frac{v}{p_f s_f}(\tilde s-s_f)^2.
\]
右侧末项非正，且 \(E>0\)，故 \(\tilde v>v\)。由
\(\tilde p+\tilde s\le\sqrt{1+1/k}=1/a\)，得到
\[
 \tilde v\ge v+\frac{p_f\varepsilon}{1/a+v}.
\]
用读出界 \(P\le1-a^2\tilde v^2\) 即得 (2)。

特别地，若 \(D_g\le C_g/(2B_g)\)，则 \(\varepsilon=D_g^2/C_g\)。在该条件下，\(v>0\) 的成功率差距至少为 \(a^2 v D_g^2/C_g\)。临界 \(v=0\) 时得到 \(a^4p_f^2D_g^4/C_g^2\)。这些系数依赖实际参数，不能把它们当作对所有块数和并行度都统一的正常数。

## 6. 当未经截断的比较差值已经为负

**推导后的延伸。** 计划只要求处理 \(v\ge0\)。在推导中发现，可以把局部首轮的比较角选得比实际最快全局角更小。这样即使原上界已经等于一，仍有机会排除零错误。这部分是追加分析。

假设 \(A_0>0,\ v=A_0\cos\alpha-W\sin\alpha<0,\ H_->H_*\)。令
\[
 \alpha_0=\arctan(A_0/W)<\alpha,\qquad
 \cos\alpha_0=aW,\qquad \sin\alpha_0=aA_0 .
\]
在局部段的全部公式中用 \(\alpha_0\) 替换 \(\alpha\)，即 \(p=\cos\alpha_0,\ s=-C_0\sin\alpha_0/(kW),\ r=B_0\sin\alpha_0/W,\ h=\sqrt{H_*}\sin\alpha_0\)，比较差值恰为零。该段的正性及势比较仍成立。曲线稿第 4、5 节对全局角仅用 \(0<\alpha_0<\pi/2-\theta\) 以及差值非负，没有用它必须是整数轮的转角。

全局末轮的 \(h_-,U,V\) 仍按原来的 \(\alpha\) 计算。式 (3) 中 \(\Lambda\) 改为 \(2\cos\alpha\,(D_0-D_1)\)，\(D_g=h_--h>0\)。依此算出 \(\varepsilon\)。因式 (4) 左边现在是 \(\sqrt{x_0}-\cos\alpha\)，式 (8) 右边要减去 \((D_0-D_1)(\cos^2\alpha_0-\cos^2\alpha)\)。故定义
\[
 \varepsilon_0=\varepsilon-
      (D_0-D_1)(\cos^2\alpha_0-\cos^2\alpha) .
\]
只要 \(\varepsilon_0>0\)，就有
\[
 \boxed{\quad 1-P_T\ge a^4 p_f^2\varepsilon_0^2>0,\qquad
 p_f=(p+s)/2 .\quad} \tag{9}
\]
若 \(\varepsilon_0\le0\)，此判据未能决定是否可零错误。

**一个精确例子。** 取 \(K=10,\ n=18,\ m=5,\ T=4\)。此时 \(L=36,\ M=\sqrt{26},\ \sin\theta=1/6\)。有 \(\cos\delta=4/9=\cos\phi_c\)，故 \(\ell=1\)，而 \(\cos(8\theta)=3007/13122>1/6\)，\(\cos(10\theta)=-12223/118098\) 介于 \(-1/6\) 与 \(1/6\) 之间。由 \(0<10\theta<\pi\) 得 \(G=5\)。其余量为
\[
 \begin{gathered}
 A_0=8/9,\quad B_0=W=\sqrt{26}/9,\quad C_0=0,\quad
 H_*=0,\quad H_-=1/35,\\
 \cos\alpha=391/729,\quad \sin\alpha=104\sqrt{35}/729,\quad
 \cos^2\alpha_0-\cos^2\alpha=3232/2657205>0 .
 \end{gathered}
\]
原比较差值严格为负，未修正的成功率上界为一。取上述 \(\alpha_0\)，则 \(p=\sqrt{65}/15,\ s=h=0,\ p_f=p/2\)。直接代入得到
\[
 \begin{aligned}
 D_0-D_1&=15\sqrt{65}/52,\qquad \Delta_1=5\sqrt{65}/156,\\
 U&=34/9,\qquad V=2080/127,\qquad F=12\sqrt{65}/25,\\
 C_g&=384\sqrt{65}/575,\qquad B_g=202176\sqrt{65}/248285,\\
 D_g&=104/729<2159/5265=C_g/(2B_g),\\
 \varepsilon_0&=4891\sqrt{65}/41452398 .
 \end{aligned}
\]
故
\[
 1-P_4\ \ge\ \frac{23921881}{451887258369600}
   >5.29\times10^{-8}.
\]
五轮时全局搜索已能准确读出，故任意并行扇区下最少零错误轮数**恰为五**。这一例的证明只需有理数运算和正平方根，不依赖浮点阈值。

**同一个并行比例，最短轮数不同。** 更一般地，令 \(K=10,\ n=18q,\ m=5q\)，其中 \(q\ge1\) 为整数。上例的 \(L,\delta,\theta,G,\ell,A_0,B_0,C_0,H_*\) 全部保持不变。仅最均衡比例变为
\[
 H_-=
 \begin{cases}
 0,&q\text{ 为偶数},\\
 1/(35q^2),&q\text{ 为奇数}.
 \end{cases}
\]
三轮时全局比较角为 \(4\theta\)，因 \(\cos(4\theta)=127/162>\cos\alpha_0\)，曲线稿的比较差值严格为正，所以至少需要四轮。四轮时先做三次最均分的全局查询，再按曲线稿式 (5) 做一次局部查询。因 \(C_0=0\)，末端差值为
\[
 A_0\cos(6\theta)-B_0\sqrt{1-H_-}\sin(6\theta).
\]
只要
\[
 H_-\le 1-\frac{A_0^2\cos^2(6\theta)}{B_0^2\sin^2(6\theta)}
       =\frac{909}{153790},
\]
差值就非正。可取局部旋转前 \(s\ge0\)，故保留的 \(p+s>0\)，与闲置路径相干组合即可精确读出。对 \(q\ge2\)，必有 \(H_-\le1/315<909/153790\)。因此
\[
 \boxed{\qquad
 T^*_{5q}(180q,10)=
 \begin{cases}
 5,&q=1,\\
 4,&q\ge2.
 \end{cases}\qquad} \tag{10}
\]
此处 \(T^*_m(N,K)\) 表示最少零错误轮数。所有规模的块数、每轮查询占比 \(m/n\) 和等效总规模 \(N/m\) 都相同。即使只问最少整数轮数，这些比例也不足以确定答案。对奇数 \(q\ge3\)，虽然仍有 \(H_->H_*\)，但四轮已能准确读出。这同时说明 (1) 中的比较差值非负条件不能直接删去。

## 7. 核验范围

按计划以 \(K=3,4,8,16\) 为开发组，\(K=5,6,7,11,32,64\) 为交叉检查组。两组均枚举 \(1\le m<n\le75\) 和 \(\ell<T<G\)。双精度探索中筛选 \(H_--H_*>10^{-11}\) 且 \(v\ge0\) 的情形，分别有 4673、18060 组，其中前缀超过一轮的分别有 3620、15839 组。逐一检查三项 \(\Delta_i\) 为正、\(\varepsilon>0\)、局部首步振幅符号及损失下界不超过均分全局段后接给定局部段的可行损失，比较容差 \(10^{-11}\)。未发现反例。第二组中有 991 组使用了 \(u<D_g\) 的分支。两组均未遇到 \(|v|<10^{-11}\) 的临界例，所以临界定理依靠代数恒等式，未从样本推断。

针对负差值的延伸是在上述推导后才进行的探索。先在相同范围找到单槽 \(K=7,n=27,T=9\) 的正余量，再在若干块数、至多九槽及块长不超过 2000 的搜索中找到十块的例子。最后选择 \(C_0=0\) 的十块规模以简化精确算式，并沿共同倍数扩展为式 (10)。首轮及扩展搜索均只作查错和选择算例。式 (2)、(9)、(10) 不依靠浮点筛选。
