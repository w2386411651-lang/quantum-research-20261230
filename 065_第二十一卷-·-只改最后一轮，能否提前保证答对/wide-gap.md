# 每个轮数都有低估零错误代价的整数规模

2026 年 12 月 29 日。RuoyuLiu，依据[轮数差计划](plan-wide-gap.md)。承接[末轮松弛](wide-relax.md)。只作本地研究。

## 1. 结论和一个十三处的例子

在等长块、唯一标记的标准位查询模型中，保留最后一轮的完整限制，但在此前只要求全体均匀方向的长度不低于可能的最小值。这是前文定义的末轮松弛。记 \(Q_{\rm rel}(P)\) 为松弛问题达到目标成功率 \(P\) 的最少轮数，\(Q(P)\) 为实际所需最少轮数。令 \(N=Kn\)，本章取 \(n\le m\le\lfloor N/2\rfloor\)。

**定理。** 对任意 \(P\in[0,1]\)，有
\[
 Q_{\rm rel}(P)\le Q(P)\le Q_{\rm rel}(P)+1 .
\]
对每个整数 \(T\ge2\)，存在一个块数 \(K\) 和一个非空开区间 \(I_T\subset(0,1/4)\)，使得**全部**满足 \(m/n-1\in I_T\) 的整数规模均有
\[
 \boxed{\qquad Q_{\rm rel}(1)=T,\qquad Q(1)=T+1 .\qquad} \tag{1}
\]
可以取 \(K=\lfloor\csc^2(\pi/(4T+2))\rfloor+1\)。每个区间包含无穷多个不同的有理比值，分子分母任意同时放大，差距均保持。

**第一次遇到的反例。** 计划内的 6109 组检查只到块长 12，全部满足 \(Q(1)=Q_{\rm rel}(1)\)。选 \(K=11\) 后将块长允许到 13，就有
\[
 n=13,\quad m=14,\qquad Q_{\rm rel}(1)=2,\quad Q(1)=3.
\]
第 6 节将直接核对同一比值的全部整数放大。前一章的[最优值证书](wide-roots.md)另对原规模给出两轮的精确值，其最优成功率约为 \(0.99999784362520737\)。这两种证明相互独立。未在所有块数中求最小反例。

**一轮差界。** 令 \(\omega=\arcsin(1/\sqrt K)\)，\(d=2\arcsin\sqrt{m/N}\)，故 \(d\ge2\omega\)。末轮输入在 \(T-1\) 轮后即使只满足全局速度界，最后一轮仍只能把相对均匀方向的夹角再增加至多 \(d\)。把余下全部质量都算入第二层得到成功率上界。反向使用真实全局路径的最小第一层质量，必要时与闲置混合，得
\[
 P_T^{\rm rel}\le\sin^2\!\big(\min\{Td+\omega,\pi/2\}\big)
 \le\sin^2\!\big(\min\{(T+1)d,\pi/2\}\big)\le P_{T+1}.
\]
零轮的值均为 \(1/K\)。这就给出第一项结论。

## 2. 两个相反的长度要求

以下专取 \(K\ge11,\ m/n=1+s,\ 0<s\le1/4\)，沿用末轮松弛的记号
\[
 \begin{gathered}
 k=K-1,\quad W=\sqrt{K/k},\quad t=1-2s,\quad p=\cos d=1-2(1+s)/K,\quad \sigma=\sin d,\\
 r^2=4s(1-s)/K,\quad u^2=\sigma^2-r^2,\quad C=\sqrt k\,u,\quad H=1+(p-t)/C,\\
 d_0=p-u/\sqrt k,\qquad D=\sqrt{W^2-d_0^2}.
 \end{gathered}
\]
在此范围 \(p\ge17/22\)，\(d_0>0\)，\(C=2(k/K)\sqrt{1+s^2-2s/k}>9/5\)。取 \(T\ge2\) 且 \(0<\beta=(T-1)d<\pi/2\)，置
\[
 \gamma=(T-2)d,\quad A_0=\cos\beta,\quad A_*=D/W,\quad
 \varepsilon=W\sin\beta-d_0,\qquad e=A_*-A_0 .
\]
末轮松弛在 \(T\) 轮可以保证答对，等价于 \(\varepsilon\ge0\)，也等价于 \(e\ge0\)。在这种情形，令
\[
 \begin{aligned}
 L&=\frac{\sin\beta}{\sigma}
    \sqrt{\left[r^2-\frac{2\sigma e}{\sin\beta}\right]_+}
      -\sqrt{\frac{2\sin\gamma}{\sigma}e},\\
 U&=\frac{d_0}{WD}
 \left(\sqrt{r^2 H^2+20C\varepsilon}+\sqrt{\frac{2\varepsilon}{C}}\right)
 +\sqrt{\frac{2e}{A_*}} .
 \end{aligned} \tag{2}
\]
**排除判据。** 如果实际 \(T\) 轮可以保证答对，则末轮前第三层长度 \(b\) 满足 \(L\le b\le U\)。因此 \(L>U\) 就证明 (1)。这里也用到一轮差界。若松弛在 \(T-1\) 轮即可达标，实际至迟在 \(T\) 轮必能达标。

式 (2) 不含 \(n\) 本身。对临界点 \(\varepsilon=e=0\)，比较变成
\[
 L-U=\frac{r d_0}{W}\left(\frac1\sigma-\frac H D\right) .
\]
临界点可能不对应任何整数比值。以下证明在临界点及其右邻域比较两个长度界，使临界点右边一整个小区间也能判定。

## 3. 倒数第二轮迫使块内长度足够大

各轮使用秩一分解的直和表示，在复数空间中内积取实部。记最后一次查询前第一层长度为 \(A\)，有 \(A\ge A_0\)。由末轮松弛稿式 (6)，实际能保证答对时 \(A d_0-\sqrt{1-A^2}D\le0\)，故 \(A\le A_*\)。

考察倒数第二轮。令 \(R\) 为该轮扇区反射的直和，\(w\) 为该轮之后的单位向量。设 \(f\) 为该轮之前第一层投影归一化后的方向。于是
\[
 \langle Rf,w\rangle\ge\cos\gamma,\qquad
 \langle f,w\rangle\le A_*,\qquad \bar p=\langle f,Rf\rangle\ge p.
\]
令 \(\widehat w=(\sin\beta\,Rf-\sin\gamma\,f)/\sigma\)。利用
\(\sin\beta\cos\gamma-\sin\gamma\cos\beta=\sigma\)，展开平方即得
\[
 0\le\|w-\widehat w\|^2
 \le\frac{2\sin\gamma}{\sigma}
 \left(e-\frac{\sin\beta}{\sigma}(\bar p-p)\right) .
\]
当 \(T>2\) 时得 \(\bar p-p\le\sigma e/\sin\beta\)。当 \(T=2\) 时 \(w=Rf\)，故 \(\bar p\le A_*\)、\(A_0=p\)，相同结论成立。

在任一扇区，把第 \(i\) 块的变号比例记为 \(x_i\)，取 \(p_E=1-2\sum_i x_i/K\)。从均匀态反射后第三层质量是 \(\sum_i4x_i(1-x_i)/K\)。把各比例只增不减地补足总数 \(1+s\)，此和至少是 \(r^2\)，因为集中填满时最小。补足前后的和最多相差 \(2(p_E-p)\)，这是由 \(4x(1-x)\) 的导数绝对值至多为四得到。以 \(f\) 在各扇区的长度平方加权，得
\[
 \|\Pi_2 Rf\|^2\ge r^2-2(\bar p-p).
\]
而 \(\Pi_2\widehat w=(\sin\beta/\sigma)\Pi_2 Rf\)，三角不等式给出 \(b=\|\Pi_2 w\|\ge L\)。

## 4. 最后一轮迫使块内长度足够小

重新分解最后一轮，仍记其反射直和为 \(R\)，这一次 \(w\) 指末轮之前的单位向量，三层长度与第 3 节的末态相同。取 \(f=\Pi_0w/A\)，\(z\) 为 \(\Pi_1 Rw\) 的单位方向，零时任选第二层单位向量。定义
\[
 \xi=R(f-z/\sqrt k),\qquad \lambda=\langle f,\xi\rangle,\qquad v=\Pi_1 Rf .
\]
由保证答对及末轮松弛稿式 (6) 的前两个不等式，有
\[
 \langle w,\xi\rangle\le0,\qquad d_0\le\lambda\le W\sqrt{1-A^2}\le d_0+\varepsilon .
\]
向量 \(w_*=(f-d_0\xi/W^2)/A_*\) 长度不超过一，因为 \(\|\xi\|=W,\ \lambda\ge d_0\)。又 \(\langle w,w_*\rangle\ge A_0/A_*\)，所以
\[
 b\le \frac{d_0}{WD}\|\Pi_2\xi\|+\sqrt{2e/A_*}.
 \tag{3}
\]

各扇区用 \(f\) 的长度平方作权重，以横线记平均。置 \(u_E=\|\Pi_1 R_E e_0\|\)，其中 \(e_0\) 为输入空间的均匀单位向量。定义
\[
 \zeta=\overline{p_E}-p,\qquad
 B_E=u^2+\frac4K(p_E-p)-u_E^2 .
\]
由末轮松弛稿式 (4) 有 \(B_E\ge0\)。注意 \(\|v\|^2=\overline{u_E^2}\)。将内积展开给出精确恒等式
\[
 \lambda-d_0=\left(1-\frac2{KC}\right)\zeta+
   \frac{\overline{B_E}+\|v-uz\|^2}{2C}.
\]
于是
\[
 \overline{B_E}+\|v-uz\|^2+(2C-4/K)\zeta\le2C\varepsilon .
\]
现在用 \(v/u\) 代替 \(z\)，得到 \(\xi_0=R(f-v/C)\)。令
\[
 F(x,q)=4x(1-x)\big(1+(q-1+2x)/C\big)^2 .
\]
由于块间投影在每块上是常数，\(\|\Pi_2\xi_0\|^2\) 是各扇区 \(\sum_i F(x_i,p_E)/K\) 的加权平均。对 \(0\le x\le1,\ p\le q\le1\)，直接求导给出
\[
 |\partial_q F|\le3,\qquad \partial_x^2 F\ge-80 .
\]
例如写 \(G=1+(q-1+2x)/C\)，则 \(0<G<2.2,\ G_x<1.12\)，二阶导数为
\(-8G^2+16(1-2x)GG_x+8x(1-x)G_x^2\)。

固定 \(q=p_E\)，函数 \(g(x)=F(x,q)+40x^2\) 为凸函数。因 \(g'(0)>0\)，它还严格递增。先把 \(x_i\) 补足总和 \(1+s\)，再把两个非端点坐标沿相反方向推到一端，至少一种方向不会降低凸函数和。反复操作得 \(\sum_i g(x_i)\le g(1)+g(s)\)。仅在 \(s\) 处将 \(p_E\) 改为 \(p\)，有
\[
 \begin{aligned}
 \frac1K\sum_i F(x_i,p_E)
 &\le r^2H^2+\frac3K(p_E-p)
   +\frac{40}K\left(1+s^2-\sum_i x_i^2\right),\\
 \frac4K\left(1+s^2-\sum_i x_i^2\right)
 &=B_E+(2-p-p_E-4/K)(p_E-p)\\
 &\le B_E+(4s/K)(p_E-p).
 \end{aligned}
\]
因 \((40s+3)/K\le13/11<10(2C-4/K)\)，取平均得
\[
 \|\Pi_2\xi_0\|^2\le r^2H^2+10\overline{B_E}+\frac{40s+3}K\zeta
 \le r^2H^2+20C\varepsilon .
\]
最后 \(\|\xi-\xi_0\|=\|v-uz\|/C\le\sqrt{2\varepsilon/C}\)，代入 (3) 即得 \(b\le U\)。所有估计允许任意扇区的相干叠加。

## 5. 任意指定轮数的存在性

先在 \(0\le s\le1/4\) 上比较 \(H,D,\sigma\)。因为 \(C\ge 2(k/K)\sqrt{1-1/k^2}\)，
\[
 H\le1+\frac{1/2-2/K}{2(k/K)\sqrt{1-1/k^2}}<1.26.
\]
另一方面，由 \(\sigma^2\le5/K,\ 1-u^2\ge1-5/K,\ p\ge17/22,\ C>9/5\)，
\[
 \frac{D^2}{\sigma^2}=1+\frac{1-u^2+2pC}{k\sigma^2}
 >1+\frac{6/11+2(17/22)(9/5)}{5}>1.66 .
\]
因此 \(H<D/\sigma\)。

现在给定任意 \(T\ge2\)，令
\[
 X=\csc^2\!\big(\pi/(4T+2)\big),\quad K=\lfloor X\rfloor+1,\quad
 \omega(x)=\arcsin(1/\sqrt x).
\]
有 \(K\ge11\)。在连续变量 \(s\) 上定义
\[
 F_T(s)=(T-1)d+\arccos(d_0/W)-\pi/2 .
\]
这个函数严格递增。事实上 \(d\) 递增，且
\[
 d_0=1-\frac2K\left(1+s+\sqrt{1+s^2-2s/k}\right)
\]
严格递减。取 \(s=0\) 时 \(d_0/W=\cos(3\omega(K))\)，因此 \(F_T(0)=(2T+1)\omega(K)-\pi/2<0\)。

要证 \(F_T(1/4)>0\)，先设 \(T\ge3\)。此时 \(X\ge\csc^2(\pi/14)>19\)，且
\[
 \begin{aligned}
 -F_T(0)&=(2T+1)(\omega(X)-\omega(K))
 \le\frac{2T+1}{2X\sqrt{X-1}},\\
 F_T(1/4)-F_T(0)&\ge\frac{2(T-1)(\sqrt{5/4}-1)}{\sqrt K}.
 \end{aligned}
\]
第一行用 \(-\omega'(x)=1/(2x\sqrt{x-1})\)，第二行只计 \(d\) 的增加。第二个界严格大于第一个。约去 \(2T+1\) 并乘以 \(\sqrt K\)，左边所需的下界至少为 \(4(\sqrt{5/4}-1)/7>0.06\)，右边至多为 \(\sqrt{20/18}/38<0.03\)。若 \(T=2\)，则 \(X=6+2\sqrt5,\ K=11\)。在 \(s=1/4\) 有 \(d_0=(17-9/\sqrt5)/22<13/22\)，而 \(W\sin d>\sqrt{195}/22>13/22\)，同样成立。

故存在唯一 \(s_0\in(0,1/4)\) 满足 \(F_T(s_0)=0\)。在此点 \(0<\beta<\pi/2\)，\(\varepsilon=e=0\)。由 \(r>0,\ H<D/\sigma\) 得 \(L>U\)。在右侧充分小的非空开区间中，仍有 \(0<\beta<\pi/2,\ L>U\)，而 \(\varepsilon,e\) 已严格为正。对这个区间的每个有理比值，式 (2) 均适用于实际整数问题，式 (1) 随之成立。证明用到了实参数的连续性，未假定可以查询小数个地址。

## 6. 整数复核与探索记录

[区间程序](verify_wide_gap.py)只用整数和有理数，以平方根的向外舍入及旋转递推验证式 (2)。下列小数均为严格的单侧界。对任意正整数 \(q\) 把表中的 \(n,m\) 同时乘以 \(q\)，结论不变。

| \(T\) | \(K\) | \(n\) | \(m\) | \(L\) 大于 | \(U\) 小于 | 所需轮数 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 11 | 13 | 14 | 0.1600 | 0.1450 | 3 |
| 2 | 12 | 51 | 62 | 0.2368 | 0.2320 | 3 |
| 3 | 21 | 267 | 281 | 0.1719 | 0.1280 | 4 |
| 3 | 22 | 77 | 86 | 0.2336 | 0.2180 | 4 |
| 4 | 34 | 129 | 133 | 0.1474 | 0.1080 | 5 |
| 4 | 35 | 103 | 110 | 0.2008 | 0.1870 | 5 |
| 5 | 50 | 267 | 271 | 0.1014 | 0.0969 | 6 |
| 5 | 51 | 103 | 107 | 0.1635 | 0.1445 | 6 |

初筛在 \(T=2,\ K=11,\ldots,18\) 及 \(T=3,4,5,\ K=12,\ldots,160\) 检查临界点，先用浮点数定位，再在每个轮数选较小的块数和临界点右侧的有理数作为确定性例子。这是针对边界选样，不能据此估计反例频率。初算曾将 \(\|v-uz\|/C\) 的误差项写成 \(\sqrt{2C\varepsilon/k}\)，重新检查归一化后改为 \(\sqrt{2\varepsilon/C}\)。上表和程序均用修正值。复核时将式 (2) 第一项根号里的误差系数从 \(20C+19\) 改进至 \(20C\)，以更紧的界全量复算。
