# 临界比例的任意阶展开和首次严格改善的轮数

2026 年 12 月 30 日 UTC。RuoyuLiu，对应[首轮研究计划](plan-capacity-onset.md)第 3 项。本地理论稿，待独立复核。

## 1. 抵消前几阶以后，首轮怎样移动

沿用[全轮判据](capacity-onset-global.md)的模型。共 \(K\) 个等长块，唯一标记，只报块号。每轮至多用 \(m\) 个并行位查询，每块有 \(n\) 个地址。允许辅助空间、任意轮间控制及闲置。写
\[
 t=1/K,\quad h=\sqrt t,\quad \rho=m/n=1+f,\quad
 \beta=2\arcsin(h\sqrt\rho),\quad J=N+1 .
\]
集中分配 \(E=(1,f)\)，最接近平分的分配为 \(F_z=(\rho/2+\sqrt z,\rho/2-\sqrt z)\)。偶数 \(m\) 或连续模型取 \(z=0\)，奇数 \(m\) 取 \(z=1/(4n^2)\)。记至多 \(J\) 轮的最优最坏输入成功率为 \(P_J\)，只准集中和闲置时记为 \(P_J^E\)。固定同一个 \(K,f,z\) 考察全部轮数，定义
\[
 J_{\rm first}=\min\{J:P_J>P_J^E\},\qquad \min\varnothing=+\infty .
\]

取[纯集中临界点](capacity-critical-pure.md)的零端根 \(f_J^0\) 和极限 \(f_\infty\)，并令
\[
 \begin{gathered}
 \rho_\infty=1+f_\infty,\qquad
 (1-2f_\infty-f_\infty^2)(1+\alpha^2)=2(1+f_\infty^2)\alpha,\quad 0<\alpha<1,\\
 \lambda=\alpha^2,\qquad b=1/\lambda,\qquad d_N=\lambda^N,\qquad
 f_\infty-f_J^0\sim c_*d_N .
 \end{gathered}
\]
用 \(F_J(t,z)\) 表示全轮判据第 6 节的临界 \(f\)，下标 \(J\) 指轮数。下文只对 \(F_J(t,0)\) 作展开。以 \(A,C\) 表示[切换定理](capacity-transition-law.md)第 2 节的两个正斜率绝对值，记 \(r=C/A\)。据[首项常数](capacity-transition-constant.md)，
\[
 f_\infty\simeq0.09236508544,\quad b\simeq4.00143,\quad
 c_*\simeq0.15957053693,\quad r\simeq0.00679488093 .
\]

**定理一。** 逐阶定义
\[
 c_j=\lim_{J\to\infty} c_{j,J},\qquad
 c_{j,J}=\frac1{j!}\partial_t^jF_J(0,0),\qquad
 T_p(t)=f_\infty+\sum_{j=1}^{p}c_jt^j .
\]
每个固定正整数 \(j\) 的极限存在，且对任意 \(0<\epsilon<1\)，
\[
       |c_{j,J}-c_j|=O_{j,\epsilon}(d_N^{\,1-\epsilon}) .             \tag{1}
\]
其中 \(c_1=s_\infty\simeq0.95511283850\)，见[一阶位移](capacity-critical-uniform.md)。本章不用也不主张无穷级数收敛。

固定正整数 \(p\)。令 \(K\to\infty\)，取任意合法序列满足
\[
 f=T_p(t)-\omega t^p+o(t^p),\qquad z=\zeta t^p+o(t^p),\qquad
 \zeta\ge0,\qquad \eta=\omega-r\zeta .
\]
当 \(\eta>0\) 时，
\[
 \boxed{\quad
 J_{\rm first}=2+\left\lfloor
           \log_b\!\left(\frac{c_*K^p}{\eta}\right)+o(1)
                       \right\rfloor .\quad}                           \tag{2}
\]
当 \(\eta<0\) 时，充分大 \(K\) 上每个轮数都满足 \(P_J=P_J^E\)。若 \(z=o(t^p)\)，只需看 \(\omega\) 的符号。若 \(\eta=0\)，给出的阶数还不能决定首轮。式 (2) 的 \(o(1)\) 在取整符号内，贴近整数时须用未截断的判据。

例如 \(z=o(1/K)\) 时，取 \(f=f_\infty+o(1/K)\) 得 \(\eta=c_1>0\)，首轮为 \(\log_b K+O(1)\)。再将 \(f\) 调整到 \(T_2(t)-t^2+o(t^2)\)，若 \(z=o(t^2)\)，首轮变为 \(2\log_b K+O(1)\)。第 5 节给出真实整数配置，也处理比任何固定幂都小的差别。

## 2. 相邻根的一致估计和单边插值

记 \(g_J(t,f,z)\) 为全轮判据第 2 节的纯集中解上归一化末步势差，符号取近平分减集中，再除以 4。固定
\(\mathcal F=[0.09230,0.09242]\)。对 \(J\ge13\)，当
\[
                      J\beta<\pi/2-0.8h                             \tag{3}
\]
时，\(g_J\) 的任意指定有限阶偏导一致有界，且 \(\partial_f g_J<-0.49\)。全轮判据式 (6) 说明，较长链也满足 (3) 时，对任意仍在 \(\mathcal F\) 的 \(f'=f+O(t)\)，
\[
 g_{J+1}(t,f,0)-g_J(t,f,0)
   =[1+O(Jt)]\,[g_{J+1}(0,f',0)-g_J(0,f',0)] .                      \tag{4}
\]
方括号内的势差为正。这是对极小差的相对估计。

取固定的小常数 \(\kappa>0\)，使 \(0\le t\le\kappa/(J+1)^2\) 时，较长链在整个 \(\mathcal F\) 上都满足 (3)。由全轮判据第 6 节，两根 \(F_J(t,0),F_{J+1}(t,0)\) 都在区间内部，任意指定阶的导数一致有界。对于给定最高阶，可只讨论充分大 \(J\)。记
\[
 U_J(t)=F_{J+1}(t,0)-F_J(t,0),\quad
 B_J(t)=\int_0^1-\partial_f g_{J+1}
   \big(t,F_J(t,0)+sU_J(t),0\big)\,\mathrm ds .
\]
则 \(B_J(t)>0.49,\ B_J(t)=B_J(0)+O(t)\)，并有
\[
 B_J(t)U_J(t)=g_{J+1}(t,F_J(t,0),0)-g_J(t,F_J(t,0),0).
\]
式 (4) 可取 \(f'=f_J^0\)，因为 \(F_J(t,0)=f_J^0+O(t)\)。所以
\[
 U_J(t)=[1+O(Jt)]U_J(0),\qquad
 U_J(0)=[c_*(1-\lambda)+o(1)]d_N.                                   \tag{5}
\]
特别地，\(|U_J|\le C_0d_N\) 在整个短区间上一致成立。

固定 \(j\ge1\)，取整数 \(k>j\)。用 \(0,1,\ldots,k-1\) 处的插值多项式在零处取 \(j\) 阶导数，得到权重 \(w_\ell\)，满足
\[
 \sum_{\ell=0}^{k-1}w_\ell\ell^a=j!\,\mathbf 1_{\{a=j\}},
                \qquad 0\le a<k .
\]
取步长 \(s=d_N^{1/k}\)。对充分大 \(N\)，有 \((k-1)s<\kappa/(J+1)^2\)。由 \(U_J^{(k)}\) 的共同上界和带余项的泰勒公式，
\[
 U_J^{(j)}(0)
    =s^{-j}\sum_{\ell=0}^{k-1}w_\ell U_J(\ell s)+O_{k,j}(s^{k-j})
    =O_{k,j}(d_N^{1-j/k}).
\]
选 \(k\) 使 \(j/k<\epsilon\)。对相邻差求和，几何级数即给出 (1)。特别地，由式 (5) 的差商直接还有
\(|c_{1,J}-c_1|=O(Jd_N)\)。这里每次只取固定阶数，完全允许高阶导数的界随阶数快速增长。

## 3. 在饱和前选一个共同的参照轮数

令
\[
 L=\frac{\pi}{4\sqrt{\rho_\infty}},\qquad
 J_\circ=\lfloor L\sqrt K\rfloor-1,\qquad
 N_\circ=J_\circ-1,\qquad d_\circ=\lambda^{N_\circ}.
\]
此处 \(d_\circ=o(t^a)\) 对每个固定 \(a>0\) 成立。对任意 \(f=f_\infty+O(t)\)，有
\[
 \begin{aligned}
 J_\circ\beta&\le\pi/2-2\sqrt{\rho_\infty}h+O(t),\\
 (J_\circ+2)\beta&\ge\pi/2-O(t).
 \end{aligned}
\]
由[反向读出](capacity-terminal-reverse.md)式 (2)，
\(\arcsin\sqrt{P_J}\le\arcsin h+J\beta<\pi/2\) 对全部 \(J\le J_\circ\) 成立。由[饱和拼接](capacity-transition-cap.md)定理二，\(J\ge J_\circ+2\) 时 \(P_J^E=1\)。这里没有预先决定 \(J_\circ+1\) 时是否饱和。

**参照根。** 令 \(R_K\) 为 \(g_{J_\circ}(t,R_K,0)=0\) 的局部根。具体地，在 \(0\le s\le t\) 上保持 \(J_\circ\) 不变，对任意固定 \(M\)，区间 \(|f-f_\infty|\le Mt\) 都满足相应的角度界 (3)。在 \(s=0\) 时根为 \(f_{J_\circ}^0=f_\infty+O(d_\circ)\)。因 \(|\partial_t g|\) 有共同上界且 \(-\partial_f g>0.49\)，先取充分大的固定 \(M\)，再取充分大 \(K\)，即可保证两端在所有 \(s\in[0,t]\) 上严格异号。故此段上有唯一根 \(R_K(s)\)，\(R_K=R_K(t)\)，所有指定有限阶导数一致有界。零端导数与第 2 节的 \(F_{J_\circ}\) 完全一致。沿此段用泰勒公式和 (1)，得到每一固定阶的展开
\[
 R_K=f_{J_\circ}^0+\sum_{j=1}^p c_{j,J_\circ}t^j+O_p(t^{p+1})
     =T_p(t)+O_p(t^{p+1}).                                           \tag{6}
\]
这样即使靠近饱和，也只在满足 (3) 的窄区间内使用根。

**任意允许长度的势差。** 设 \(J\to\infty,\ K\to\infty,\ f=f_\infty+O(t),\ z=o(1)\)，且实际 \(J,f\) 满足 (3)。则
\[
 \boxed{\quad
 g_J(t,f,z)=A\,[R_K-f-c_*(d_N-d_\circ)]-Cz
          +o\!\left(|R_K-f|+d_N+d_\circ+z\right).
 \quad}                                                               \tag{7}
\]
这也覆盖了 \(J=J_\circ+1\) 且只对部分 \(f\) 满足 (3) 的情形。

为证 (7)，先取 \(z=0\)。在第 \(J_\circ\) 轮的根和给定 \(f\) 之间积分，得到
\[
              g_{J_\circ}(t,f,0)=(A+o(1))(R_K-f).
\]
所用斜率极限来自切换定理第 3 节。归一化在零端平局处不改变一阶导数，二阶偏导一致有界，故从 \((0,f_{J_\circ}^0,0)\) 移到积分段只带来 \(o(1)\) 的斜率误差。零端同理有
\[
          g_J(0,f_\infty,0)=-(A+o(1))(f_\infty-f_J^0)
                           =-Ac_*d_N+o(d_N).
\]
在 \(J,J_\circ\) 之间对式 (4) 求和，始终使用实际的 \(f\)，只在零端取 \(f'=f_\infty\)。两端都满足 (3)，所以中间长度也满足。各零端差严格同号，故
\[
 \begin{aligned}
 g_J(t,f,0)-g_{J_\circ}(t,f,0)
  &=[1+O(h)]\,[g_J(0,f_\infty,0)-g_{J_\circ}(0,f_\infty,0)]\\
  &=-Ac_*(d_N-d_\circ)+o(d_N+d_\circ).
 \end{aligned}
\]
第一行使用 \(\max(J,J_\circ)t=O(h)\)，倒序求和也成立。若 \(J=J_\circ\)，两差均为零。最后保持 \(t,f,J\) 不变，沿 \(z\) 积分，用 \(\partial_z g_J=-C+o(1)\) 得 (7)。这里可先从 \(t\) 回到零，再在零端移动 \(f\) 来核对导数极限，不要求在有限 \(t\) 下把 \(J\) 的比例改成 \(R_K\)。

## 4. 首轮的严格取整规则

先证一个包含式 (2) 的结论。令 \(\delta=\delta_K>0\) 满足
\[
 \delta=O(t),\quad d_\circ=o(\delta),\qquad
 f=R_K-\omega\delta+o(\delta),\quad z=\zeta\delta+o(\delta).
\]
仍记 \(\eta=\omega-r\zeta\)。沿任何满足 (3) 且 \(J\to\infty\) 的序列，由 (7) 得
\[
            g_J=A(\eta\delta-c_*d_N)+o(\delta+d_N).                 \tag{8}
\]
对每个固定 \(J\ge13\)，\(g_J\to g_J(0,f_\infty,0)<0\)，因为 \(f_J^0<f_\infty\)。第十三轮因而无改善，且 \(P_{13}^E<1\)。全轮判据定理一说明更早各轮也没有改善。若 \(\eta<0\)，式 (8) 使增长长度下的符号亦严格为负。不满足 (3) 的长度已有 \(P_J^E=1\)，故所有轮数都由集中和闲置达到最优。

若 \(\eta>0\)，在 \(J=J_\circ\) 时 \(g_J>0\) 且 \(P_J^E<1\)。所以 \(J_{\rm first}\) 存在，至多为 \(J_\circ\)，且趋于无穷。记
\[
             n_*=J_{\rm first}-1,\qquad x=\log_b(c_*/(\eta\delta)).
\]
在首轮和它的前一轮，全轮判据式 (4) 分别要求严格正和非正。由 (8)，
\[
              \lambda^{n_*}\le\frac{\eta\delta}{c_*}(1+o(1)),
 \qquad       \lambda^{n_*-1}\ge\frac{\eta\delta}{c_*}(1-o(1)).
\]
例如第一式可把 (8) 的误差先界为 \(\varepsilon_K(\delta+d_N)\)，再移项除以 \(Ac_*-\varepsilon_K>0\)。故 \(x\) 到半开区间 \([n_*-1,n_*)\) 的距离为 \(o(1)\)。允许向区间内部再移动趋零的正量，就有
\[
       J_{\rm first}=2+\left\lfloor
                        \log_b\!\left(\frac{c_*}{\eta\delta}\right)
                                +o(1)\right\rfloor .                   \tag{9}
\]
若恰好平局，该轮仍不满足严格改善。式 (9) 与这个规则相容，但无法靠被省略的误差判定贴近整数的一侧。

由 (6)，取 \(\delta=t^p\) 即证定理一。更一般地，任意固定实数 \(q\ge1\) 可取 \(\delta=t^q\)，将 \(T_p\) 换成 \(T_{\lfloor q\rfloor}\) 即得首轮 \(q\log_b K+O(1)\) 的正侧规律。若 \(0<q<1\)，用 \(T_0=f_\infty\)，同一结论仍成立。此时直接在实际 \(f\) 下用 \(g_J(t,f,z)=g_J(0,f,z)+O(t)\)，再在零端从 \((f_J^0,0)\) 积分两项偏导，即得 (8)，因为 \(t=o(t^q)\)。正侧可取 \(J=1+\lceil(q+1)\log_b K\rceil\) 作为已有严格改善的轮数，此时角度上界趋零，之后的取整证明相同。

## 5. 真实查询数和全部幂次都看不见的差别

**每阶都能在整数配置上实现。** 对定理一中的任意 \(p\) 和 \(\omega\ne0\)，可取
\[
 n=K^p\lceil\log K\rceil,\qquad
 |m-n(1+R_K-\omega t^p)|\le1
\]
并预先指定 \(m\) 为奇数或偶数。每个实数到指定奇偶性的最近整数距离至多为一，故 \(f=R_K-\omega t^p+o(t^p)\)，且 \(z=o(t^p)\)。若只希望解一条较短的有限方程，可在此构造中把 \(R_K\) 换成 \(F_{J'}(t,0)\)，其中
\[
                   J'=1+\lceil(p+1)\log_4 K\rceil .
\]
确实，\(J'=O_p(\log K)\)，且 \(\lambda<1/4\) 保证 \(d_{J'-1}\le t^{p+1}\)。由第 2 节的一致导数界、式 (1) 和泰勒公式，\(F_{J'}(t,0)=T_p(t)+o(t^p)\)。此构造只需把有限根定位到 \(o(t^p)\)，无需预先求出各个极限系数的高精度数值。

**在饱和前任意缓慢退开。** 取 \(\ell_K\to\infty,\ \ell_K=o(\sqrt K)\)，令
\[
           \delta=b^{-L\sqrt K+\ell_K},\qquad
           f=R_K-\delta+o(\delta),\qquad z=o(\delta).
\]
此时 \(d_\circ=o(\delta)\)，由 (9) 得
\[
                 J_{\rm first}=L\sqrt K-\ell_K+O(1).
\]
取 \(n=\lceil K/\delta\rceil\) 并按指定奇偶性舍入 \(m\) 即可。由于 \(\delta\) 小于每个固定的 \(K^{-p}\)，上述 \(f\) 在任何固定阶都与 \(R_K\) 有相同的幂展开。

**同一块长，相差一次并行查询。** 可以把差别压到两个相邻的整数预算。对每个充分大的 \(K\)，可选
\[
 n\in\{\lceil 2/d_\circ\rceil,\ldots,\lceil 2/d_\circ\rceil+11\},
      \qquad m=\lfloor n(1+R_K)\rfloor
\]
使预算 \(m,m+1\) 的比例参数 \(f_-=m/n-1,\ f_+=(m+1)/n-1\) 在每个固定阶都满足 \(f_\pm=T_p(t)+O_p(t^{p+1})\)，而且
\[
 \boxed{\qquad
 J_{\rm first}(f_-)=\lfloor L\sqrt K\rfloor-1,\qquad
 J_{\rm first}(f_+)=+\infty .
 \qquad}                                                             \tag{10}
\]
这里两个预算各自使用其真实的奇偶偏移。比较的是同一预算下集中与不受限策略的优劣，并未说增加预算会使最优成功率下降。

令 \(n_0=\lceil2/d_\circ\rceil\)，\(x\) 为 \(n_0(1+R_K)\) 的小数部分。取 \([x,x+1)\) 中小数部分为 \(0.45\) 的数 \(y\)，取
\(j=\lceil(y-x)/R_K\rceil,\ n=n_0+j\)。因 \(0.09230<R_K<0.09242\)，有 \(0\le j\le11\)，且 \(x+jR_K\) 的小数部分落在 \([0.45,0.55]\)。于是 \(nd_\circ=2+o(1)\)，
\[
   0.22<\frac{R_K-f_-}{d_\circ}<0.28,\qquad
   0.22<\frac{f_+-R_K}{d_\circ}<0.28,\qquad z_\pm=O(d_\circ^2).
\]
对 \(f_-\)，式 (7) 在 \(J_\circ\) 给出正号。在 \(J_\circ-1\) 时，除以 \(A d_\circ\) 后至多为 \(0.28-c_*(b-1)+o(1)<0\)。两轮都未饱和，故由全轮判据定理一得到前半式。对 \(f_+\)，式 (7) 给出
\[
 g_J\le-A[(0.22-c_*)d_\circ+c_*d_N]+o(d_N+d_\circ).
\]
因 \(0<c_*<0.22\)，对所有增长且满足 (3) 的长度均为负。固定长度及饱和端如第 4 节处理，即得后半式。这里的决定性尺度是 \(\lambda^{\lfloor L\sqrt K\rfloor-2}\)，定阶泰勒多项式看不到这一差别。

对较小的预算 \(m\)，严格改善的轮数可以恰好只有一个，也可以恰好有两个。两类情形各有无穷多个块数。令 \(k\to\infty\) 取正整数，选
\[
 K=\left\lceil\left(\frac{k+a}{L}\right)^2\right\rceil,\qquad
                 a\in\{0,3/4\}.
\]
则 \(L\sqrt K=k+a+O(h)\) 且不小于 \(k+a\)，故 \(J_\circ=k-1\)，并有
\(k\beta=\pi/2-2a\sqrt{\rho_\infty}h+O(t)\)。当 \(a=0\)，饱和拼接保证 \(P_k^E=1\)，只有第 \(k-1\) 轮严格改善。当 \(a=3/4\)，由 \(\arcsin h+k\beta<\pi/2\) 知 \(P_k<1\)，而 \(P_{k+1}^E=1\)，所以严格改善的轮数恰为 \(k-1,k\)。

**同时放大与事先指定奇偶性。** 式 (10) 的两个首轮次序对全部同比放大配置分别保持。将 \(n,m\) 换成 \(qn,qm\)，或将 \(n,m+1\) 换成 \(qn,q(m+1)\)，比例不动，两个均分偏移仍一致满足 \(z_\pm=O(d_\circ^2)\)，证明中全部严格余量保留。

还可预先指定原预算 \(m\) 的奇偶性 \(p\in\{0,1\}\)，此时把允许的块长改成 \(n_0+2j,\ 0\le j\le11\)。从 \(n_0(1+R_K)\) 模二的余数起，每次加 \(2R_K\in(0.1846,0.18484)\)。在模二的圆周上选择遇到 \(p+0.4\) 后的第一个点，若起点恰好相等则选起点。因为 \(11(0.1846)>2\)，且每一步小于 \(0.2\)，必能使 \(n(1+R_K)\) 模二落入 \([p+0.4,p+0.6]\)。于是 \(m\) 的奇偶性如指定，两偏差除以 \(d_\circ\) 均在 \((0.19,0.31)\) 内。由 \(c_*<0.19\) 以及 \(0.31<c_*(b-1)\)，上述全部正负号仍然严格。
