# 任意块数与任意块长的一致查询次数界

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[五次根项计划](plan-unequal-continuum-power.md)和[可变块数计划](plan-unequal-continuum-many.md)。本地理论稿，待独立复核。

## 1. 主定理

有 \(N\) 个地址，任意分成 \(K\) 个非空块，长度向量为 \(n\)。全局恰有一个标记，须保证正确报出所在块。记 \(Q(n)\) 为最少标准单槽位查询次数，按最坏情形计。令 \(V=V(n)\) 为[连续问题](capacity-continuum-lower.md)式 (1) 的最优值，时间以查询次数为单位。

**定理。** 存在绝对常数 \(C\)，同时有
\[
 \begin{aligned}
       V-\tfrac{\pi}4\sqrt K&\le Q(n)
            \le V+C\left(\sqrt K+(KV)^{1/5}\right),\\
                       |Q(n)-V|&\le C N^{1/4}.
 \end{aligned}                                                       \tag{1}
\]
不需要有一块占到一半，不需要最短块长趋于无穷。第一行的下界已在[连续问题第 2 节](capacity-continuum-lower.md)证明。其上界在 \(K\) 固定时给出 \(O_K(N^{1/10})\) 的次数误差，即使比例走向边界。第二行对包括 \(K=N\) 在内的所有分拆同时成立。大常数只用于证明，对小规模先用[有限步判定](capacity-continuum-finite.md)。

证明分为四段。先给一段任意慢速化后的连续曲线配上可精确执行的查询。其起点需要各列独立的余量。然后用同一批查询提供这些余量，时间只按块数的平方根增长。接着平衡时间余量与起步成本。最后把极短块集中处理，兼顾任意多的小块。

## 2. 从时间平均到一轮查询

设一条连续可行曲线 \(B\) 用时 \(T\)，当前块数为 \(k\)。本节先设所有 \(n_i\) 充分大，稍后给出具体门槛。置
\[
 \begin{gathered}
 v_i=2/\sqrt{n_i},\qquad
 \tau_i=1/\sqrt{n_i-1},\qquad \beta_i=2\arcsin(1/\sqrt{n_i}),\\
 0<\sigma\le1/4,\quad d=1-\sigma,\quad w\ge1 .
 \end{gathered}
\]
用端点常值延拓 \(B\)，再取向后长 \(w\) 的时间平均 \(B_0\)。这仍是可行路径，零时刻保留初始矩阵，\(T+w\) 起等于原终点。用 \(u_i(t)=\sqrt{1-(B_0)_{ii}(t)}\) 表示余量，\(u_i\) 的 Lipschitz 常数至多为 \(v_i\)。在任一长 \(d\) 的区间上，对两端取上标 \(-,+\)，记 \(m_i=(u_i^-+u_i^+)/2\)。

用[平均估计](capacity-continuum-approx.md)第 4 节的证明，逐列写成
\[
                 \operatorname{avg}u_i^2
        \le m_i^2+\frac{v_i}{3w}m_i+\tfrac34 v_i^2 .                 \tag{2}
\]
此处平均仅对这一个步长。具体地，令 \(y_i=\sqrt{1-B_{ii}}\)。则 \(y_i\) 和 \(u_i\) 均为 \(v_i\)-Lipschitz。\(u_i^2\) 的一阶导为 \((y_i(t)^2-y_i(t-w)^2)/w\)，故二阶导的绝对值几乎处处至多为 \(4v_i(u_i+v_iw)/w\)。区间内有 \(u_i\le m_i+v_i d/2\)。用梯形平均误差界 \(d^2\|(u_i^2)''\|_\infty/12\) 并加上 \((u_i^--u_i^+)^2/4\)，得到式 (2)。

为了衔接[定量逼近第 8 节](capacity-continuum-approx.md)，记
\[
 \begin{gathered}
 H=\sqrt{4+1/(\sigma w^2)},\quad \epsilon_i=H v_i,\qquad
 M=\lceil2H\sqrt k\rceil,\quad n_i\ge4M^2,\\
 D_i=\sqrt{1-\epsilon_i^2},\qquad D=\operatorname{diag}(D_i),\qquad
 R_i=\sqrt{\epsilon_i^2+D_i^2u_i^2},\\
   \widetilde B=D B_0 D+\operatorname{diag}(2\tau_i^2 R_i^2),\qquad
   \widetilde y_i=\sqrt{1-2\tau_i^2}\,R_i .
 \end{gathered}                                                       \tag{3}
\]
有 \(\epsilon_i\le1/(2\sqrt k)\)。这里给出不用提取连续曲线向量因子的短证。它也说明在连续速度约束只按每个时刻要求存在矩阵时，该离散化仍有效。

相邻网格点间取 \(q_i=\tau_i(\widetilde y_i^-+\widetilde y_i^+)\)。验证[单步判据](capacity-continuum-triangle.md)式 (1)。上三角由
\[
    \|x\|_{\widetilde B^\pm}\ge
        \left(\sum_i x_i^2\tau_i^2(\widetilde y_i^\pm)^2\right)^{1/2}
\]
和向量三角不等式得到。下三角先对两端向量
\((\|Dx\|_{B_0^\pm},(\sqrt2\tau_i R_i^\pm x_i)_i)\) 使用逆三角不等式。再对第一分量用连续方向速度条件和积分柯西不等式，因 \(|R_i^+-R_i^-|\le v_i d\)，得
\[
 \left(\|x\|_{\widetilde B^+}-\|x\|_{\widetilde B^-}\right)^2
       \le\sum_i x_i^2\big[D_i^2 v_i^2 d^2\operatorname{avg}u_i^2
                                        +2\tau_i^2 v_i^2 d^2\big].
\]
由于 \(v_i\le2\tau_i\)，各系数除以 \(4\tau_i^2\) 后至多为
\[
 \begin{aligned}
 D_i^2 d^2\operatorname{avg}u_i^2+v_i^2/2
 &\le D_i^2 m_i^2+v_i^2(5/4+1/(36\sigma w^2))\\
 &\le (1-2\tau_i^2)(D_i^2 m_i^2+\epsilon_i^2)
      \le q_i^2/(4\tau_i^2).
 \end{aligned}
\]
第一步使用 \(v_i m_i/(3w)\le\sigma m_i^2+v_i^2/(36\sigma w^2)\) 及 \(d^2(1+\sigma)\le1\)。第二步用 \(2\tau_i^2\le v_i^2,\ D_i^2m_i^2+\epsilon_i^2\le1\)。末步用 \(R_i\) 关于 \(u_i\) 的凸性。故每个网格段都能由一次精确查询实现。

由[定量逼近第 7 节](capacity-continuum-approx.md)的两段反射，先用 \(2M\) 次使均值成为 \(D_i b_0\)，其中 \(b_0\) 为共同初态，再一次加入正交分量，得到式 (3) 的起点。随后走 \(\lceil(T+w)/d\rceil\) 步，末点严格对角。终点若第 \(i\) 列原平方长度至多为 \(l/n_i\)，则新平方长度至多为
\[
                         (l+4)/n_i                                  \tag{4}
\]
因为 \(2\tau_i^2\le4/n_i\)。这条附加信息对短块合并至关重要。

## 3. 固定任意块数的上界

取 \(T=V\)，\(K=1\) 时直接成立。其余情形取
\[
 \begin{aligned}
      w&=\max\{1,\sqrt K,(KT)^{1/5}\},\qquad
      \sigma=\min\{1/4,w/T\},\\
      H&=\sqrt{4+1/(\sigma w^2)},\quad
      M_*=\lceil2H\sqrt K\rceil,\qquad L=4M_*^2 .
 \end{aligned}
\]
若 \(T=0\) 取 \(\sigma=1/4\)。因 \(K H^2\le4K+4K/w^2+KT/w^3\le9w^2\)，有 \(M_*\le7w\)，\(L\le196w^2\)。同时
\[
                  \frac{T+w}{1-\sigma}\le T+\frac83 w .
\]
把所有长度小于 \(L\) 的块收集成一组，总长 \(s\)。下面的操作均只依赖预先给定的块长。

**没有短块。** 第 2 节直接给出 \(Q\le T+2M_*+2+8w/3\)。

**存在短块且 \(s<L\)。** 先在这组至多 \(L\) 个地址上做空或单标记精确地址定位。由[定位与核查](capacity-unequal-locate.md)的上界，至多 \((\pi/4)\sqrt L+2\) 次即可，包括一个地址的情况。若找到就结束。否则删去这组，对原连续路径取剩余列的主子矩阵，速度条件仍可行，时间仍为 \(T\)。各剩余块都满足第 2 节的门槛，因为 \(k\le K\)。若没有剩余地址，第一段就完成了任务。

**存在短块且 \(s\ge L\)。** 取[合并路径](capacity-continuum-lower.md)第 3 节的构造，保留这一组为单独一列。该列在原连续终点的平方长度至多 \(L/s\)。所有列长均满足 \(n_i\ge L\)，故第 2 节以相同的 \(T,w,\sigma\) 给出精确报粗块的算法。由式 (4)，在最终测量之前，该组的平方均值长度至多为 \(\min(1,(L+4)/s)\)。沿该列原有方向把均值减至零，再添加一个正交方向，即可恢复全部地址。由合并路径第 3 节，附加次数至多 \((\pi/4)\sqrt{L+4}+3\)。其他列始终闲置，所有输入共用一次最终测量。

三种情形给出 \(Q\le T+O(w)\)，隐含常数独立于分拆。例如由上面各式可取 \(Q\le T+40w\)。这完成式 (1) 第一行。

## 4. 块数不设上限

现取
\[
       w=N^{1/4},\qquad T=V\le(\pi/4)\sqrt N,\qquad
       \sigma=\min\{1/4,w/T\},\qquad L=\lceil 400\sqrt N\rceil .
\]
若 \(T=0\) 仍取 \(\sigma=1/4\)。按上节处理所有长度小于 \(L\) 的块。第 2 节实际调用时，\(k\le N/L+1\)，而
\(H^2=4+1/(\sigma w^2)\le8\)。
故 \(M=\lceil 2H\sqrt k\rceil\le7N^{1/4}\)，从而 \(4M^2\le L\)。
这里用 \(\sqrt{k}\le\sqrt{1+1/400}\,N^{1/4}\)。同样得到 \(Q\le V+O(N^{1/4})\)。

**反向比较。** 从任意 \(Q\) 次真实算法出发。若有短块，把它们全部合为一组，哪怕总长小于 \(L\) 也保留这一列。余下形成的粗分拆至多有 \(N/L+1\) 块。末端合并列的平方长度至多为 \(\min(1,L/s)\)。按[连续下界](capacity-continuum-lower.md)第 2 节，用时增加至多 \((\pi/4)\sqrt{N/L+1}\) 而得到粗分拆的连续路径。末端各列的缩放因子至多为一，合并列长度上界仍成立。再用该文第 3 节复原细分，时间至多增加 \((\pi/4)\sqrt L\)。若没有短块，直接用原来的列，不需要最后的附加时间。因此
\[
         V\le Q+\frac{\pi}4\left(\sqrt{N/L+1}+\sqrt L\right).
\]
这证明了第二行。整个判据不依赖有几种不同的块长。

## 5. 比例固定和比例变化

对实际比例 \(p_i=n_i/N\)，齐次性给 \(V(n)=\sqrt N V(p)\)。于是
\[
      \frac{Q(n)}{\sqrt N}= V(p)+O(N^{-1/4})
\]
一致成立。若 \(K\) 固定，用第一行可将右侧余项改为 \(O_K(N^{-2/5})\)，包括比例接近零时。若进一步 \(p\to p^0\) 且每个极限占比为正，则
\[
 Q(n)=\sqrt N V(p^0)+O_{K,p^0}
          \big(N^{1/10}+\sqrt N\,\|p-p^0\|_\infty\big).
\]
最后一式用时间缩放比较 \(p,p^0\)。一般而言，归一化后趋于零的误差并不直接判定两个相邻整数。式 (1) 的用途是给出首项和一致速率。
