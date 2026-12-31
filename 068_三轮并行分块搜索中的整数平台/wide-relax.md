# 槽数超过块长时的末轮松弛与最快前缀的局限

2026 年 12 月 29 日。RuoyuLiu，依据[宽槽计划](plan-wide.md)，仅供本地研究。

[全局段稿](para-global.md)已给出最快全局搜索的速度和各层质量比例。本稿考察一个更宽的可行集，末轮前只保留全局长度的下界，其余两层可任意分配。我们求出这个松弛问题的精确值，并给出实际算法达到该值的条件。当条件失败且松弛问题尚未达到满分时，只要预算至少三轮，任何一直到倒数第二轮都走最快轨道的算法都严格次优。第 7 节给出三十二块的反例，第 8 节说明饱和后取等条件的变化。

## 1. 模型与主要结论

把 \(N=Kn\) 个地址分成 \(K\) 个等长块，恰有一处标记，要求输出标记所在的块。每轮最多同时作 \(m\) 次标准位查询，允许辅助空间、闲置、重复地址及轮间控制。\(P_T\) 为所有路径至多 \(T\) 轮的最优最坏输入成功率。先设
\[
 K\ge3,\qquad n<m\le\lfloor N/2\rfloor,\qquad
 k=K-1,\qquad m/n=a+s,\quad a=\lfloor m/n\rfloor,\quad 0\le s<1 .
\]
记
\[
 \begin{gathered}
 t=1-2s,\qquad d=2\arcsin\sqrt{m/N},\qquad
 p=\cos d=1-2(a+s)/K,\qquad \sigma=\sin d,\\
 r^2=\frac{4s(1-s)}{K},\qquad
 u^2=1-p^2-r^2=\frac4{K^2}\left[a(K-a)-2as+ks^2\right].
 \end{gathered}
\]
平方根均取非负值。把 \(m\) 个变号地址先填满 \(a\) 个整块，余下 \(sn\) 个集中到另一个块，称为满槽集中分配。由均匀初态用此分配查一次，三层长度为 \((p,u,r)\)，且 \(u>0\)。设
\[
 \begin{gathered}
 j=m\bmod K,\qquad H_-=\frac{j(K-j)}{m(N-m)},\qquad
 H_+=\frac{u^2}{\sigma^2},\qquad
 \Omega=\arctan\sqrt{k/H_+},\\
 d_0=p-u/\sqrt k,\qquad D=\sqrt{K/k-d_0^2},\qquad
 [z]_+=\max(z,0).
 \end{gathered}
\]
以 \((x,y,1-x-y)\) 表示三层质量，三层依次为全体均匀方向、块间零和的块常数空间、各块内部零和空间。长度为质量的平方根。**最快前缀**是指完成前 \(T-1\) 轮时第一层质量达到允许的最小值。记
\[
 \beta=\min\{(T-1)d,\pi/2\}\qquad(T\ge1).
\]
**末轮松弛**允许用任意满足 \(x\ge\cos^2\beta\) 的归一化不变 Gram 作为末轮输入，保留完整的一轮查询约束和最优读出。其最优成功率记为 \(P_T^{\rm rel}\)。当 \(n=1\) 时没有第三层，此时 \(s=0\)，可直接用下文的整块公式。

**定理 1（松弛值与一般夹界）。** 有 \(P_0=1/K\)。对 \(T\ge1\)，
\[
 \boxed{\quad
 P_T\le P_T^{\rm rel}
 =1-\frac{k}{K}[d_0\cos\beta-D\sin\beta]_+^2 .
 \quad} \tag{1}
\]
一轮时取等。若 \(Td\ge\Omega\)，则 \(P_T=1\)，可以在末轮前保持最快。若 \(Td<\Omega\)，可达的下界为
\[
 P_T\ge 1-\frac{k}{K}
 \bigl(\cos(Td)-\sqrt{H_+/k}\sin(Td)\bigr)^2 . \tag{2}
\]

**定理 2（松弛取等）。** 若 \(s=0\)，每个预算都取等。以下设 \(0<s<1,\ d_0>0\)，置
\[
 h=p+\sqrt k\,u,\qquad
 H_{\rm req}=1-\frac{r^2(h-t)^2}{k u^2 D^2},\qquad
 \eta=\arcsin\!\bigl(\sqrt{k/K}\,d_0\bigr).
 \tag{3}
\]
总有 \(H_{\rm req}>1/2\ge H_-\)。若 \(H_{\rm req}\le H_+\)，则式 (1) 在所有轮数上取等，可选最快前缀。特别地，\(s\ge1/2\) 总是满足这一条件。若 \(T\ge2,\ \beta\le\eta\)，则 \(H_{\rm req}\le H_+\) 也是实际算法达到松弛值的必要条件，包括 \(\beta=\eta\) 的临界零错误情形。

**定理 3（提前偏离的必要性）。** 设 \(0<s<1,\ d_0>0,\ H_{\rm req}>H_+\)。若 \(T\ge3\) 且 \(\beta\le\eta\)，则每个最快前缀接任意末轮的算法都严格次优。若 \(T\ge3,\ \beta>\eta,\ Td<\Omega\)，则最快前缀只有在能保证答对时才可能最优。

定理 3 比松弛不能取等多一步。它给出真实可达的改进。对于 \(H_{\rm req}>H_+\) 且式 (1) 不可达的预算，本稿未给出真实最优成功率的通用闭式。

## 2. 三层表示及所有扇区的比较

记三层投影为 \(\Pi_0,\Pi_1,\Pi_2\)，均匀单位向量为 \(e\)。按回答位的本征态分解，每个查询扇区在输入标签空间上对应 \(R_E=I-2P_E\)，其中 \(P_E\) 是变号集合 \(E\) 的坐标投影，\(|E|\le m\)。将查询前的 Gram 除以 \(N\)，分成各扇区的正半定矩阵，再分为秩一项。把对应向量作直和得到单位向量 \(w\)，令 \(\mathcal R\) 为各 \(R_E\) 的直和，三层投影也按直和解释。步前步后质量分别为 \(w,\mathcal Rw\) 的各层长度平方。

按块置换和块内置换同时平均向量与扇区，得到由三层质量唯一确定的不变 Gram。相邻两次分解只要质量相同，就可用已知等距映射拼接。按质量作凸组合可由保留正交标记的相干直和实现。[全局段稿第 1 至 3、6 节](para-global.md)给出下列事实。

* \(l\) 轮后必有 \(x\ge\cos^2(\min\{ld,\pi/2\})\)。若 \(0<ld\le\pi/2\)，在取等时，恰可实现 \(H_-\le y/(1-x)\le H_+\) 的全部比例。
* 对任意 \(0\le\gamma\le\min\{ld,\pi/2\}\) 和 \(H\in[H_-,H_+]\)，都可实现 \(x=\cos^2\gamma,\ y=H\sin^2\gamma\)。
* 给定末态质量 \((x,y,1-x-y)\)，最优错误率为
  \[
  \frac{k}{K}\bigl(\sqrt x-\sqrt{y/k}\bigr)^2 .
  \]
  对一般算法这是错误率下界，置换平均后的不变 Gram 可逐输入取等。若两条可行路径的 \(x-y/k\) 异号，按质量混合到零即可保证答对。

对任意集合 \(E\)，置 \(p_E=\langle e,R_Ee\rangle=1-2|E|/N\)，\(u_E=\|\Pi_1R_Ee\|\)。若第 \(i\) 块有 \(m_i\) 个变号地址，则
\[
 u_E^2=\frac4K\sum_{i=1}^K(m_i/n)^2-\frac4{K^2}\left(\sum_{i=1}^K m_i/n\right)^2 .
\]
固定总数时，依次填满整块使平方和最大。考虑少用槽会引起的两层同时变化。我们有
\[
 p_E\ge p,\qquad
 u_E^2-u^2\le \frac{4a}{K}(p_E-p). \tag{4}
\]
若 \(|E|/n=a+v,\ 0\le v\le s\)，则
\[
 u_E^2-u^2\le\frac4{K^2}(s-v)(2a-k(s+v)),
 \qquad p_E-p=2(s-v)/K ,
\]
即得 (4)。若 \(|E|<an\)，则 \(p_E\ge 1-2a/K\ge0\)，故 \(u_E^2\le1-p_E^2\) 不超过填满 \(a\) 个整块的第二层质量，右端却更大。式 (4) 同样成立。

对任意非负且和为一的权重取平均，记 \(\bar p\) 为 \(p_E\) 的平均，\(\overline{u^2}\) 为 \(u_E^2\) 的平均。平方根的切线界给出
\[
 \bar p-\sqrt{\overline{u^2}/k}
 \ge d_0+\left(1-\frac{2a}{K\sqrt k\,u}\right)(\bar p-p)
 \ge d_0 . \tag{5}
\]
括号严格为正。事实上
\[
 K^2u^2/4\ge a(K-a)-a^2/k=Ka(k-a)/k>a^2/k ,
\]
其中 \(K(k-a)>a\) 由 \(a\le K/2,\ K\ge4\) 得到，\(K=3\) 时直接用 \(a=1\)。因此最终取等要求每个正权重扇区都用满槽，并且各自达到固定总数下的最大平方和。只有满槽集中分配的置换像满足这些条件。

## 3. 末轮松弛的精确解及取等必要性

若 \(d_0\le0\)，初态作一次满槽集中查询，再与闲置按质量混合，就能零错误。此时 \(d\ge\Omega\)，对所有 \(T\ge1\) 式 (1) 都为一。以下设 \(d_0>0\)。先处理未截断量
\[
 v=d_0\cos\beta-D\sin\beta\ge0 ,
\]
等价于 \(\beta\le\eta<\pi/2\)。令 \(A=\|\Pi_0w\|\ge\cos\beta>0\)，取 \(e'=\Pi_0w/A\)。在第二层取单位向量 \(z'\)，使 \(\operatorname{Re}\langle z',\mathcal Rw\rangle=\|\Pi_1\mathcal Rw\|\)，长度为零时任选。置
\[
 \xi'=\mathcal R(e'-z'/\sqrt k),\qquad
 \lambda=\operatorname{Re}\langle e',\xi'\rangle .
\]
用 \(e'\) 各直和分量的长度平方作权重。每份分量都平行于 \(e\)，故 \(\langle e',\mathcal R e'\rangle=\bar p\)，\(\|\Pi_1\mathcal R e'\|^2=\overline{u^2}\)。由 (5) 有 \(\lambda\ge d_0>0\)。又 \(\|\xi'\|^2=K/k\)。设末态前两层长度为 \(P_f,U_f\)。按实部内积沿 \(e'\) 及其正交补分解，得
\[
 \begin{aligned}
 P_f-U_f/\sqrt k
 &\ge\operatorname{Re}\langle w,\xi'\rangle\\
 &\ge A\lambda-\sqrt{1-A^2}\sqrt{K/k-\lambda^2}\\
 &\ge d_0\cos\beta-D\sin\beta=v .
 \end{aligned} \tag{6}
\]
中间一行随 \(A,\lambda\) 严格递增。由读出界得到式 (1) 的上界。若 \(v<0\)，上界为一。

**松弛取等。** 令 \(R\) 为一个满槽集中扇区的反射，写
\[
 Re=p e+u v_1+r v_2,\qquad \|\!v_i\!\|=1,\qquad \Pi_i v_i=v_i .
\]
若 \(r=0\)，省略第三项及相应方向。置
\[
 \xi=R(e-v_1/\sqrt k),\qquad
 w_\gamma=\cos\gamma\,e-\frac{\sin\gamma}{D}(\xi-d_0e).
 \tag{7}
\]
这里 \(\langle e,\xi\rangle=d_0,\ \|\xi-d_0e\|=D>0\)，故 \(w_\gamma\) 是单位向量。取 \(\gamma=\min\{\beta,\eta\}\)，令 \(\Delta=\sin\gamma/D,\ \Gamma=\cos\gamma+d_0\Delta\)，则
\[
 Rw_\gamma=(\Gamma p-\Delta)e+
 (\Gamma u+\Delta/\sqrt k)v_1+\Gamma r v_2 .
\]
前两项的有符号差为 \(d_0\cos\gamma-D\sin\gamma\ge0\)，这里第二项须除以 \(\sqrt k\)。第二项系数为正，故第一项系数也为正。将 \((w_\gamma,R)\) 按置换平均，输入第一层质量为 \(\cos^2\gamma\ge\cos^2\beta\)，且末态达到式 (1)。当 \(T=1\) 时输入就是初态，故一轮精确值也已得到。

**必要性。** 设 \(0<\beta\le\eta\)。若式 (1) 取等，即使 \(v=0\)，式 (6) 的每个不等式也必须取等。因此 \(A=\cos\beta,\ \lambda=d_0\)，每个在 \(e'\) 中出现的扇区都是满槽集中分配。还须有 \(z'=\Pi_1\mathcal R e'/u\)，由正交补上的 Cauchy–Schwarz 等号得到
\[
 w=\cos\beta\,e'-\frac{\sin\beta}{D}(\xi'-d_0e').
\]
因而在 \(e'\) 中权重为零的分量，在 \(w\) 中也为零。其余各份都与 (7) 在 \(\gamma=\beta\) 时的向量相差置换及复数倍。它们具有同一前缀比例
\[
 H_{\rm req}=\|\Pi_1\xi\|^2/D^2 .
\]
故该比例由等号唯一确定。按照全局段稿的取等区间，真实算法必须有 \(H_{\rm req}\in[H_-,H_+]\)。反过来，只要该比例在区间内，式 (7) 对任意 \(\gamma\le\beta\) 所需的质量都可由前缀制备。

## 4. 取等比例的显式判据

若 \(s=0\)，全部变号块均为整块。块常数空间在 \(R\) 下不变，故 \(H_{\rm req}=H_+=1\)。设 \(0<s<1\)。各块的符号平均 \(t_i\) 依次为 \(a\) 个 \(-1\)、一个 \(t=1-2s\)、\(k-a\) 个 \(1\)。记逐块乘以 \(t_i\) 的算子为 \(T_0\)，则 \(v_1=(T_0-pI)e/u\)。从而
\[
 \xi=\frac{h I-T_0}{\sqrt k\,u}Re,\qquad
 \|\Pi_2\xi\|^2=\frac{r^2(h-t)^2}{k u^2},\qquad
 kD^2=h^2+K r^2.
\]
第二式只需看部分块。由于 \(\|\Pi_1\xi\|^2+\|\Pi_2\xi\|^2=D^2\)，式 (3) 成立。

**下端自动满足。** 先证 \(h\ge1\)。由 \(a+1\le k\) 和 Cauchy–Schwarz，
\((a+s)^2\le(a+1)(a+s^2)\le k(a+s^2)\)，代入 \(u\) 的定义即得 \(\sqrt k\,u\ge1-p\)。

以均匀向量的坐标为单位，\(\xi\) 在整满块和空块上的平均值之差的绝对值为 \(2h/(\sqrt k\,u)\)。只计这两组块偏离共同平均的平方和，并允许用这两组自身的最佳平均，得到
\[
 \|\Pi_1\xi\|^2\ge
 \frac{4a(k-a)}{K k}\,\frac{h^2}{k u^2}.
\]
故
\[
 \frac{\|\Pi_2\xi\|^2}{\|\Pi_1\xi\|^2}
 \le\frac{k}{a(k-a)}s(1-s)(1-t/h)^2<1 .
\]
确实 \(1\le a\le k-1\)，故第一因子不超过二。若 \(s\le1/2\)，余下乘积至多 \(1/4\)。若 \(s>1/2\)，用 \(h\ge1,\ t<0\)，得余下乘积至多 \(4s^3(1-s)\le27/64\)。所以 \(H_{\rm req}>1/2\)。

另一方面，\(n\ge2\)。当 \(m<K\)，有 \(H_-=(K-m)/(Kn-m)\le1/n\)。当 \(m\ge K\)，因 \(m\le N/2\)，有 \(m(N-m)\ge K(N-K)\)，故 \(H_-\le1/[4(n-1)]\)。两者都不超过 \(1/2\)。

**上端可能失败。** 约去正数 \(r^2\)，可得
\[
 H_{\rm req}\le H_+
 \quad\Longleftrightarrow\quad
 (1-p^2)(h-t)^2\ge u^2(h^2+K r^2). \tag{8}
\]
若 \(s\ge1/2,\ d_0>0\)，则 \(t\le0\)，且 \(h>Ku/\sqrt k>\sqrt K\,u\)。于是
\[
 (1-p^2)(h-t)^2\ge(u^2+r^2)h^2\ge u^2(h^2+K r^2).
\]
这证明了定理 2 的比例结论。第 7、8 节给出上端失败的两个例子。

## 5. 饱和轮数及边界

令 \(c_+=\sqrt{H_+/k}\)。最快全局轨道取 \(H=H_+\) 时，在 \(Td<\Omega\) 的末差为 \(\cos(Td)-c_+\sin(Td)>0\)，给出式 (2)。当 \(Td\ge\Omega\)，全局段取角 \(\Omega\)、比例 \(H_+\) 即可零错误。

**保持最快前缀。** 仍设 \(Td\ge\Omega\)。先取第一层角度为 \(\beta\)、比例为 \(H_+\) 的前缀。写 \(v_*=(Re-pe)/\sigma\)，则 \(Rv_*=\sigma e-pv_*\)。所有形如 \(\cos\beta\,e\pm\sin\beta\,v_*\) 的输入均与该前缀质量匹配。以下比较末态的 \(x-y/k\)，与末轮闲置的结果异号时，只在末轮混合。

* 若 \(\beta\le\Omega\)，闲置给出非负差。若 \(\beta+d\le\pi/2\)，取负号输入并反射，第一层角度增到 \(\beta+d\ge\Omega\)，差非正。若 \(\beta+d>\pi/2\)，置 \(\lambda_0=\cos^2\beta/\sigma^2\le1\)。用质量 \(\lambda_0\) 反射 \(\sigma e-pv_*\)，其输出为 \(v_*\)。剩余质量在 \(v_*\) 上闲置。输入三层质量仍为 \((\cos^2\beta,H_+\sin^2\beta,(1-H_+)\sin^2\beta)\)，输出第一层质量为零，差非正。
* 若 \(\beta>\Omega\)，闲置给出负差。此时 \(\beta\ge d\)。取正号输入并反射，得到角度 \(\beta-d\)。因 \(\pi/2-\Omega=\arctan c_+\le\arcsin(1/\sqrt K)<d\)，有 \(0\le\beta-d<\Omega\)，差为正。

以上也覆盖 \(\beta=\pi/2\)。若要求每个较短前缀都取最小全局质量，可一直按 \(H_+\) 前进，首次越过 \(\pi/2\) 时用上面的 \(\lambda_0\) 构造将第一层调到零，之后闲置。此时不需要在饱和区使用未截断的余弦公式。

**松弛先饱和的情形。** 若 \(d_0>0\) 且 \(Td<\Omega\)，则 \(\beta+d=Td<\pi/2\)。当 \(\beta>\eta\)，式 (7) 仍可取 \(\gamma=\beta\)，无需减小前缀角。此时第一坐标至少为 \(p\cos\beta-\sigma\sin\beta>0\)，第二层系数为正，有符号差为负。另一方面，由 \(d>\arcsin(1/\sqrt K)\) 得到 \(\beta<\arctan\sqrt k\)。故对同一个输入质量，末轮闲置给出
\[
 \cos^2\beta-H_{\rm req}\sin^2\beta/k>0 .
\]
因此末轮反射与末轮闲置的质量混合就足以使错误率为零。若 \(H_{\rm req}\le H_+\)，这也证明了真实算法可用最快前缀取等。若 \(H_{\rm req}>H_+\)，这里只在松弛输入上得到零错误，供下一节使用。

**最少零错误轮数。** 记为 \(Q\)。当 \(d_0\le0\) 时 \(Q=1\)。当 \(d_0>0\) 时，
\[
 Q_{\rm rel}=1+\left\lceil\eta/d\right\rceil
 \ \le Q\le\ Q_{\rm fast}=\left\lceil\Omega/d\right\rceil
 \ \le Q_{\rm rel}+1 . \tag{9}
\]
这里 \(Q_{\rm fast}\) 只记录固定比例 \(H_+\) 的全局轨道能走到角度 \(\Omega\) 的最早预算。允许末轮改变方向时可能更早，见第 8 节。前三个量的关系由式 (1)、(2) 及饱和构造得到。为证最后一个不等式，令 \(\omega=\arccos(1/\sqrt K)\)。由 \(u\le\sin d\)，有
\[
 \sqrt{k/K}\,d_0\ge\sin(\omega-d),\qquad
 \eta\ge\omega-d .
\]
又 \(\Omega\le\pi/2<\omega+d\)，故 \(\Omega<\eta+2d\)。若 \(H_{\rm req}\le H_+\)，则 \(Q=Q_{\rm rel}\)。若 \(H_{\rm req}>H_+\) 且 \(\eta/d\) 为整数，由临界点取等的必要性得 \(Q=Q_{\rm rel}+1\)。两端相同的情形也已确定。剩余需要另判的是两端相差一、\(H_{\rm req}>H_+\) 且松弛首次满分时 \(\beta>\eta\) 的情形。

**整块与小块数。** 若 \(s=0\)，则 \(H_+=1,\ \Omega=\omega\)。由前述结论或全局段稿第 6 节，对每个 \(T\ge0\) 有
\[
 P_T=\sin^2\!\left(\min\{Td+\arcsin(1/\sqrt K),\,\pi/2\}\right).
\]
这也包括 \(n=1\)。\(K=3,4\) 时，只用一个整块已可在一轮保证答对，因为有符号差 \(1-4/K\le0\)。\(K=2\) 时 \(n<m\le\lfloor N/2\rfloor\) 的范围为空，边界 \(m=n\) 由整块式处理。\(m=N/2\) 时 \(p=0\)，一轮饱和。若允许的槽数更多，集合与补集对 Gram 的反射共轭相同，可以先截到 \(\lfloor N/2\rfloor\)。

**只用整块的对照。** 只用 \(an\) 个槽时，将整块式中的 \(d\) 换成 \(d_a=2\arcsin\sqrt{a/K}\) 即可。若 \(s>0\)，则在 \(T\ge1,\ Td<\Omega\) 时，式 (2) 已严格优于该对照。为证此事，置 \(q=(a+s)(K-a-s)\ge k\)。因为
\[
 1-H_+=K s(1-s)/q\le 2s(1-s)/(a+s)<1/2 ,
\]
有
\[
 \Omega-\omega
 \le\frac{1-\sqrt{H_+}}{\sqrt k}
 =\frac{K s(1-s)}{q\sqrt k(1+\sqrt{H_+})}
 <\frac{s}{\sqrt q}\le d-d_a .
\]
严格不等号用 \(k(1+\sqrt{H_+})>K\)，末一步在 \([a,a+s]\) 上积分角度导数 \(1/\sqrt{x(K-x)}\)。故 \(0<\Omega-Td<\omega-Td_a\)。式 (2) 的末差为 \(\sqrt{1+H_+/k}\sin(\Omega-Td)\)，小于整块对照的末差 \(\sqrt{1+1/k}\sin(\omega-Td_a)\)。在 \(Td\ge\Omega\) 时，前述饱和构造已达到一。

## 6. 为什么有时必须提前偏离

以下设 \(T\ge3,\ Td<\Omega,\ 0<s<1,\ H_{\rm req}>H_+\)。于是 \(0<\beta<\pi/2\)。令
\[
 x_0=\cos^2\beta,\qquad y_+=(1-x_0)H_+,\qquad
 y_R=(1-x_0)H_{\rm req}>y_+ .
\]
记 \(F(x,y)\) 为末轮输入质量指定为 \((x,y,1-x-y)\) 时的最小错误率。这里单独优化末轮，无需该输入能由前缀制备。单步输入输出质量对的集合是紧凸集，见全局段稿第 4 节。读出错误率是输出前两层质量的凸函数，因为它是线性函数减去正倍的几何平均。因此 \(F\) 在质量单纯形上为有限凸函数，且各点的最小值均可取到。

由第 3、5 节，\(F(x_0,y_R)=1-P_T^{\rm rel}\)。若 \(\beta\le\eta\)，取等必要性给出
\[
 F(x_0,y_R)<F(x_0,y_+). \tag{10}
\]
这里 \(Td<\Omega\) 自动满足。事实上当 \(s>0,\ d_0>0\) 时，
\[
 \sin\eta=\sqrt{(k+H_+)/K}\,\sin(\Omega-d)<\sin(\Omega-d),
\]
故 \(\eta<\Omega-d\)。若 \(\beta>\eta\)，则 \(F(x_0,y_R)=0\)。若此时最快前缀不能零错误，式 (10) 也成立。只要 (10) 成立，由凸性，对任意 \(y<y_+\) 都有 \(F(x_0,y)>F(x_0,y_+)\)。所以最快前缀接任意末轮的最佳错误率恰为 \(F(x_0,y_+)\)。

**倒数第二轮的扰动。** 先做 \(T-2\) 轮最快前缀，取 \(H_+\)。置 \(\gamma=(T-2)d>0\)。仍使用第 3 节的满槽集中反射 \(R\)。在第二层中取与 \(v_1\) 正交的单位向量 \(b\)，方向为 \(Rv_2\) 在这个子空间的投影。该投影非零。事实上 \(v_2\) 只支撑在部分块，\(Rv_2\) 的块平均也只在该块非零，由 \(\langle e,Rv_2\rangle=r>0\) 可知它确实非零。若其块平均属于 \(\operatorname{span}\{e,v_1\}\)，则该平均在每一块上都是 \(t_i\) 的同一个仿射函数。整满块、空块同时存在，函数在 \(-1,1\) 均为零，便也在 \(t\) 为零，矛盾。因此 \(\langle Rv_2,b\rangle>0\)。

取实向量
\[
 w_\varepsilon=\cos\gamma\,e-\frac{\sin\gamma}{\sigma}
 \left[u(\cos\varepsilon\,v_1+\sin\varepsilon\,b)+r v_2\right].
\]
步前三层质量与最快的 \(T-2\) 轮前缀完全匹配。按置换平均后可直接查询。零扰动时
\[
 Rw_0=\cos\beta\,e+\sin\beta\,(u v_1+r v_2)/\sigma.
\]
扰动后，第一坐标为
\[
 \langle e,Rw_\varepsilon\rangle
 =\cos\beta+\frac{u^2\sin\gamma}{\sigma}(1-\cos\varepsilon).
\]
第三层长度在零点的导数为
\[
 \left.\frac{d}{d\varepsilon}\|\Pi_2Rw_\varepsilon\|\right|_0
 =-\frac{u\sin\gamma}{\sigma}\langle Rv_2,b\rangle<0 ,
\]
这是因为零点处第三层长度为 \(r\sin\beta/\sigma>0\)。由总质量为一，步后前两层质量 \(x_\varepsilon,y_\varepsilon\) 满足
\[
 0<x_\varepsilon-x_0=O(\varepsilon^2),\qquad
 y_\varepsilon-y_+=c_1\varepsilon+O(\varepsilon^2),\qquad c_1>0
\]
对充分小的正 \(\varepsilon\) 成立。

**比较真实可达的末轮。** 令
\[
 \rho=\frac{x_\varepsilon-x_0}{1-x_0},\qquad
 \lambda=\frac{y_\varepsilon-(1-\rho)y_+}{y_R-y_+}.
\]
则 \(\rho=O(\varepsilon^2)\)，\(\lambda\) 为正且与 \(\varepsilon\) 同阶。充分小时有精确的凸组合
\[
 (x_\varepsilon,y_\varepsilon)=
 (1-\rho-\lambda)(x_0,y_+)+\lambda(x_0,y_R)+\rho(1,0) .
\]
由凸性，
\[
 \begin{aligned}
 F(x_\varepsilon,y_\varepsilon)-F(x_0,y_+)
 &\le-\lambda\big(F(x_0,y_+)-F(x_0,y_R)\big)\\
 &\quad+\rho\big(F(1,0)-F(x_0,y_+)\big)<0 .
 \end{aligned}
\]
最后一步用了 (10)。混合的是末轮输入输出的分解，输入总 Gram 已由前面的真实路径制备。即便单独的 \((x_0,y_R)\) 不能被最快前缀制备，末轮仍可通过同 Gram 的等距映射实现这个混合。这证明了定理 3。

## 7. 三十二块的严格反例

取 \(K=32,n=4,m=5,T=3\)。则
\[
 t=\tfrac12,\quad p=59/64,\quad u^2=519/4096,\quad
 r^2=96/4096,\qquad H_+=173/205 .
\]
有 \(d_0=(59-\sqrt{519/31})/64\)，所以
\[
 \frac{27}{32}<d_0<\frac{55}{64},\qquad
 \frac{1071}{4096}<D^2<\frac13 .
\]
又 \((h-t)/(\sqrt k\,u)=1+27/\sqrt{16089}<5/4\)，于是
\[
 (1-p^2)\frac{(h-t)^2}{k u^2}
 <\frac{615}{4096}\frac{25}{16}<D^2 .
\]
故 \(H_{\rm req}>H_+\)。这里 \(\beta=2d<\pi/2\)，且
\[
 \cos\beta=1433/2048>0.69,\qquad \sin\beta<0.73,\qquad D<0.58.
\]
从而 \(d_0\cos\beta-D\sin\beta>0\)。定理 3 表明，前两轮都达到最快全局速度后，即使第三轮完全自由，也严格次优。另有[有理势与显式三轮构造](widecheck_counter.md)独立给出这个样本的数值差距。本节的论证不依赖该数值证书。

## 8. 超过松弛饱和点后，取等比例可以失效

取 \(K=12,n=9,m=11,T=2\)。此时
\[
 p=43/54,\qquad u^2=899/2916,\qquad
 r=\sqrt{42}/27,\qquad t=5/9 .
\]
有 \(0<d_0=(43-\sqrt{899/11})/54<34/54\)，故 \(D^2>1/2\)。又
\[
 \frac{h-t}{\sqrt k\,u}=1+\frac{13}{\sqrt{9889}}<\frac87,\qquad
 (1-p^2)(8/7)^2<1/2 .
\]
因此 \(H_{\rm req}>H_+\)。若两轮都走最快的集中轨道，第二轮后的第一、三层坐标分别为 \(2p^2-1,\ 2pr\)，满足
\[
 12(2p^2-1)^2+(2pr)^2=2207/2187>1.
\]
这条轨道不能保证答对。

现在只改变末轮。取四个正交坐标，依次为整满块的均匀方向、部分块的均匀方向、其余十个空块的合并均匀方向及部分块内的零和方向。令 \(f=\sqrt{1-t^2}\)，选第四方向的符号使
\[
 e=(1,1,\sqrt{10},0)^\top/\sqrt{12},\quad
 R=\begin{pmatrix}
 -1&0&0&0\\
 0&t&0&0\\
 0&0&1&0\\
 0&0&0&-t
 \end{pmatrix}
 +f(e_2e_4^\top+e_4e_2^\top),
\]
其中 \(e_2,e_4\) 为第二、第四坐标单位向量。于是 \(v_2=e_4\)，\(v_1=(Re-pe-rv_2)/u\)。将 \(e,v_1\) 的前三项作叉积，再补零为第四项，得到第二层单位向量 \(b\)。\(v_1,b\) 在第二坐标上的分量分别为 \((t-p)/(\sqrt{12}\,u)\) 和 \(-2\sqrt{10}/(12u)\)。

首轮输出质量为 \((p^2,u^2,r^2)\)。在第二轮按置换平均使用主动向量
\[
 w=p e-u\bigl((99/101)v_1-(20/101)b\bigr)-r v_2 .
\]
因 \(99^2+20^2=101^2\)，它与首轮质量匹配。直接计算 \(Rw\)，其第一、三层长度为
\[
 P'=\frac{20195}{73629}<\frac{11}{40},\qquad
 R'=\frac{4330\sqrt{42}-1080\sqrt{35}}{73629}\in(0,3/10).
\]
根式上界只需 \(\sqrt{42}<6.5,\ \sqrt{35}>5.9\)。于是 \(12P'^2+R'^2<12(11/40)^2+(3/10)^2<1\)，即末态的 \(x-y/k<0\)。将这一轮和末轮闲置作相干混合即可调到零。首轮仍然最快。结合 \(d_0>0\) 可知最少恰需两轮。

这组参数在 \(H_{\rm req}>H_+\) 时仍达到松弛值一，由定理 2 必有 \(\beta>\eta\)。因此不能把未饱和区和临界点的必要条件直接延伸到整个满分区。

## 9. 计划范围内的零错误轮数核对

在[宽槽计划](plan-wide.md)的两组 \(K\) 上，各取 \(2\le n\le12,\ n<m\le\lfloor Kn/2\rfloor\) 的所有整数。为统一记数，在 \(d_0\le0\) 时把 \(Q_{\rm rel},Q_{\rm fast}\) 都记为一。最后一列按四元组计数，仅统计 \(0<s<1,\ d_0>0,\ H_{\rm req}>H_+,\ 3\le T<Q_{\rm rel}\) 的严格次优预算。

| 块数组别 | \((K,n,m)\) 数量 | 一轮饱和 | \(Q_{\rm rel}<Q_{\rm fast}\) | 严格次优预算数 |
|---|---:|---:|---:|---:|
| 开发组 \(5,8,12,16\) | 1268 | 494 | 2 | 0 |
| 复核组 \(3,4,7,11,19,32,64\) | 4841 | 1051 | 3 | 166 |

两端不同的五组均有 \(Q_{\rm rel}=2,\ Q_{\rm fast}=3\)。其中 \((16,7,12),(32,4,15),(32,8,30),(32,12,45)\) 由定理 2 取等，\((12,9,11)\) 由第 8 节单独处理。因此这 6109 组的最少零错误轮数都等于 \(Q_{\rm rel}\)。本节只核对了零错误阈值及所列严格次优条件，未据此判定所有预算的精确成功率。

**复算规则。** 运行 [verify_wide_relax.py](verify_wide_relax.py)，只依赖 Python 标准库。所有阈值比较都可用有理数和一个平方根完成。设 \(z=k u^2,\ c_0=1,\ c_1=p,\ c_{i+1}=2p c_i-c_{i-1}\)，则 \(c_i=\cos(id)\)。先用 \(kp^2\le u^2\) 判定一轮饱和。其余情形在 \(i=1,2,\ldots\) 逐次检查，首次 \(c_i\le0\) 或 \(k c_i^2\le H_+(1-c_i^2)\) 的 \(i\) 即为 \(Q_{\rm fast}\)。首次 \(c_{i-1}\le0\) 或
\[
 k p^2+u^2-K(1-c_{i-1}^2)-2p\sqrt z\le0
\]
的 \(i\) 即为 \(Q_{\rm rel}\)。这是在首次到达 \(\pi/2\) 以前分别比较角度 \(\Omega,\eta\)，跨过 \(\pi/2\) 的第一步用余弦非正直接停止。对 \(s>0\) 再将 \(h=p+\sqrt z\) 代入式 (8)。比较 \(a_0+b_0\sqrt z\) 与零时，先看两项符号，异号才比较 \(a_0^2\) 与 \(b_0^2 z\)。表中轮数未用浮点近似判定。
