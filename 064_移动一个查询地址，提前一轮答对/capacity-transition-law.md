# 多一轮后，最后需要混合的块数为何约为原来的四倍

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[两参数研究计划](plan-capacity-transition.md)。本地研究稿，尚待独立复核。

## 1. 先看可在整数查询上检验的结论

共 \(K\) 个块，每块 \(n\) 个地址，唯一标记。每轮至多 \(m\) 个并行标准位查询，允许辅助空间、闲置和任意轮间控制。只报标记所在块。设 \(P\) 为至多 \(J\) 轮的最优最坏输入成功率。用 \(P^E\) 表示每轮仅准闲置或采用集中分配 \(E\) 的受限最优值。写
\[
 \begin{gathered}
 N=J-1,\qquad t=1/K,\qquad \rho=m/n=1+f,\\
 E=(1,f),\qquad F_z=(\rho/2+\sqrt z,\rho/2-\sqrt z).
 \end{gathered}
\]
分配坐标是各块内的被查比例。\(F_z\) 是最接近均分的两块分配，故 \(m\) 为奇数时 \(z=1/(4n^2)\)，为偶数时 \(z=0\)。在允许实比例的连续问题中也取 \(z=0\)。

沿用[纯集中解](capacity-critical-pure.md)定理二、三的临界比例 \(1+f_\infty\) 和常数 \(c_*>0\)。定义
\[
 \begin{aligned}
 \alpha+\alpha^{-1}&=\frac{2(1+f_\infty^2)}{1-2f_\infty-f_\infty^2},
                  &0&<\alpha<1,\\
 \lambda&=\alpha^2,\qquad d_N=\lambda^N,
                  & f_\infty-f^0_J&\sim c_*d_N .
 \end{aligned}
\]
这里 \(f^0_J\) 是 \(J\) 轮的零端临界值。在这些定义下，\(f_\infty\) 约为 \(0.09236508544\)，\(\lambda\) 约为 \(0.2499106497451\)。记 \(s_\infty\) 为[逆块数一阶位移](capacity-critical-uniform.md)式 (2) 的极限，约为 \(0.95511283850\)。

**定理一。** 取任意随 \(J\to\infty\) 变化的合法配置，使
\[
               f=f_\infty+o(d_N),\qquad z=o(d_N).
\]
对每个充分大的 \(J\)，存在最后一个满足 \(P>P^E\) 的整数块数 \(K_*(J)\)，且
\[
 \boxed{\qquad K_*(J)\sim\frac{s_\infty}{c_*}\lambda^{-(J-1)},\qquad
          \frac{K_*(J+1)}{K_*(J)}\longrightarrow\frac1\lambda .\qquad}       \tag{1}
\]
此处 \(1/\lambda\) 在 \(4.00142\) 与 \(4.00144\) 之间。对任意固定 \(0<b<s_\infty/c_*\)，从 \(\lceil b/d_N\rceil\) 到 \(K_*(J)\) 连续每个块数都有 \(P>P^E\)。所有更大块数均有 \(P=P^E\)。定理没有分类更小的块数，也不能只凭等价式确定末位整数。

例如固定整数规则
\[
       n=5^N,\qquad m=2\left\lfloor (1+f_\infty)n/2\right\rfloor+1 .
\]
由于 \(1/5<\lambda\)，即使每次都取奇数查询，上述两项小量要求也成立。把同一 \(m,n\) 同比乘以任意正整数仍然成立。连续问题可直接固定 \(f=f_\infty\)。构造不需要假定 \(f_\infty\) 是无理数。

## 2. 三个因素同时改变时的分界

取 \(|f-f_\infty|,t,z=O(d_N)\)，分别以
\[
        x_N=(f-f_\infty)/d_N,\qquad y_N=t/d_N,\qquad w_N=z/d_N
\]
表示有界的三个数。下文的误差对每一个固定有界范围一致。连续的 \(t,f,z\) 可用于延拓方程。凡涉及真实成功率时，\(K=1/t\) 是整数，\(f,z\) 取真实网格或连续问题参数。

令 \(G=(V_{J,F_z}-V_{J,E})/4\) 为[有限位移](capacity-critical-shift.md)第 3 节定义的末步势差，已代入按固定权重 \(1-\tau,\tau\) 得到的整条驻点解。令 \(G^0=G|_{\tau=0}\)。下标表示计入解移动后的偏导。定义
\[
 (A,B,C,D)=\lim_{J\to\infty}(-G_f,G_t,-G_z,-G_\tau)
                       \big|_{t=z=\tau=0,\ f=f_J^0}.
\]
四个极限都严格为正。记 \(r=C/A,\ s_\infty=B/A\)，再令
\[
       H_N=s_\infty y_N-c_*-x_N-rw_N,\qquad a_+=\max(a,0).
\]

**定理二。** 有唯一的局部分界 \(f_J(t,z)\)，严格随 \(t\) 增加、随 \(z\) 减少，满足
\[
 \begin{aligned}
    f_J(t,z)&=f_\infty-c_*d_N+s_\infty t-r z+o(d_N),\\
    P>P^E&\ \Longleftrightarrow\ f<f_J(t,z).
 \end{aligned}                                                        \tag{2}
\]
前 \(N\) 步用集中分配即可。末步只需集中和近平分，权重按反向链的归一化约定计量，实际分支概率还要乘质量因子。若 \(f\ge f_J(t,z)\)，全程集中最优。若 \(f<f_J(t,z)\)，有唯一的小正平局权重 \(\tau_*\)。无增益一侧令 \(\tau_*=0\)。记 \(M=\sqrt{KP},\ M_E=\sqrt{KP^E}\)。两侧共同满足
\[
 \begin{aligned}
       \tau_*/d_N &=\frac A D (H_N)_+ +o(1),\\
       (M-M_E)/d_N^2 &=\frac{A^2}{2D}(H_N)_+^2+o(1),\\
 \frac{P-P^E}{tJd_N^2}
       &=\frac{2\sqrt{1+f_\infty}\,A^2}{D}(H_N)_+^2+o(1).
 \end{aligned}                                                        \tag{3}
\]
特别地，在 \(y_N,H_N\) 都有严格正下界时，增益为 \(\Theta((\log K)/K^3)\)。若 \(H_N\to0\)，(3) 只能给出更小量级。此时要判定策略仍须用未截断的势差。

## 3. 证明切换曲面的展开

取 \(t=z=\tau=0,\ f=f_J^0\) 为第 \(J\) 个基点。用下标 \(J\) 记上节四个量在基点处的值。

**四个极限。** 在零端，驻点方程等于[极限混合分配](capacity-critical-mix.md)式 (4) 连同其已消去的前缀。由该稿式 (6)、(7) 及第 5 节的收敛性，\(A_J,D_J\) 收敛，极限分别在 \([0.5,1.1]\) 和 \([3,3.8]\)。纯解不含 \(z\)，故由该稿式 (8)、(9) 在平局处求导，\(C_J\) 收敛，极限在 \([0.0049,0.0055]\)。由[一阶位移](capacity-critical-uniform.md)式 (2) 及第 6 节，\(B_J/A_J\) 收敛到 \(s_\infty>0\)。该文按边界重新归一化，势差乘以 \(\sqrt{\Gamma_J}\)。在基点势差为零且 \(\Gamma_J=1\)，故所有一阶偏导均未改变。

由[增长长度下的稳定性](capacity-transition-stability.md)，在 \(t,z,|f-f_J^0|,|\tau|=O(d_N)\) 上，
\[
 \begin{aligned}
 G&=B_Jt-A_J(f-f_J^0)-C_Jz-D_J\tau+O(J^4 d_N^2),\\
 (G_t,G_f,G_z,G_\tau)&=(B,-A,-C,-D)+o(1).
 \end{aligned}                                                        \tag{4}
\]
由于 \(J^4d_N\to0\)，第一式最后一项为 \(o(d_N)\)。将 \(t,z\) 限制在任意给定的有界倍数内，在 \(f=f_J^0\pm R d_N\) 取充分大的固定 \(R\)，\(G^0\) 两端严格异号。由第二行，根唯一并有 (2) 第一行及所述单调性。

若 \(G^0>0\)，增大 \(\tau\) 至充分大的固定倍数乘 \(d_N\)，势差变负，故有唯一正根。若 \(G^0\le0\)，取零权重。两种情况都由 (4) 得 \(\tau_*=(G^0)_+/(D+o(1))\)。再用 \(G^0=A d_N H_N+o(d_N)\) 即得 (3) 第一行。

## 4. 从驻点到最优策略

**前缀。** 由稳定性定理和[零端匹配界](capacity-critical-mix.md)式 (11)，\(0\le u_i\le0.56v_i,\ 0<v_i<0.233,\ Z_i>1.019\) 对前 \(N\) 步成立。又 \(g_i>0,\ g_i=O(J)\)，故 \(tv_i g_i<1,\ 4t<f\)。[变比例单步比较](capacity-band-step.md)定理 1 的第二行保证每步均仅集中分配最大。

**末步。** \(g=1/v\)。将[极限混合分配](capacity-critical-mix.md)式 (5) 的末步盒各向外扩展 \(10^{-4}\)，取 \(0.09230\le f\le0.09242\)。由稳定性，全部末步都在其中。以 \(a=Z+v-u,\ w=4uv/(Za)\) 记，代入端点有
\[
      0<u<v,\quad w<0.36,\quad wZ/(v-u)<1.32,\qquad
      1-0.36\rho^2/4-1.32 f>0.
\]
另有 \((Z-u)(1-t)>2t\rho a\) 对充分小的 \(t\) 一致成立。按[单步二次式](capacity-analytic-quadratic.md)式 (3)，补足预算、合并最小两项严格改善。该证明中用到的 \(2\rho/3<1\) 也成立。只剩下满预算的两项，其积 \(p\) 落在 \([f,\rho^2/4-z]\)。

在[短链比较](capacity-analytic-short.md)式 (3) 中，\(V(p)-V(f)\) 通分后的分子是二次式，二次项系数为 \(16uv\eta\)。在 \(t=0\) 有
\[
      \eta=2(v-u)-4uv\Phi(E),\quad
      \Phi(E)=1/Z+\frac{f[Z+f(v-u)]}{Za-4uv f(1-f)}<1.06 .
\]
因为 \(2(v-u)>0.56\) 且 \(4uv(1.06)<0.50\)，充分小的 \(t\) 仍有 \(\eta>0\)。在选定的权重处，左端差为零，右端差非正，内部均严格落后。纯集中受限问题中 \(E\) 胜过闲置，由 \(\Phi(E)>0\) 及紧性即得。

故按[取等链定理](capacity-analytic-chain.md)，所选权重和纯解分别给出原问题与受限问题最优值。两种成功率均为 \(O(tJ^2)<1\)。在连续辅助变量 \(z\) 上，若网格并不存在，可只取 \(E,F_z\) 和闲置作辅助问题，以上两种取等结论仍成立。

**成功率差。** 沿固定权重的驻点，令 \(\mathcal L_t=\sum_i Z_i+v_J+g_0/4\)，有 \(\mathrm d\mathcal L_t/\mathrm d\tau=\Gamma_JG\)。稳定性定理给出 \(\Gamma_J=1+o(1)\)。两端由取等链可识别为 \(M_E,M\)，中间点只用来求积分。在 \(G^0>0\) 时，
\[
 M-M_E=\int_0^{\tau_*}\Gamma_JG\,\mathrm d\tau
       =\left(\frac D2+o(1)\right)\tau_*^2>0 .
\]
最后一式用 \(G(\tau_*)=0\) 及 (4) 的一致斜率。否则 \(M=M_E\)。这证明 (2) 第二行和 (3) 第二行。由 \(v_i=O(\alpha^{N-i})\) 及基点处归一化方程的光滑性，基点上
\(\sum_{i=1}^N |Z_i-\sqrt{1+f_J^0}|=O(1)\)。在考察范围中各坐标又只变化 \(o(1)\)。由取等公式
\[
           (M+M_E)/J\ \longrightarrow\ 4\sqrt{1+f_\infty}.
\]
代入 \(P-P^E=t(M-M_E)(M+M_E)\) 得 (3) 末行，定理二得证。

## 5. 怎样取整才得到最后一个块数

在定理一假设下，取 \(0<b<s_\infty/c_*\)。由 (2)，函数 \(f_J(t,z)-f\) 在 \(t=0\) 为负，在 \(t=d_N/b\) 为正，并在两者之间严格增加。因此存在唯一零点 \(T_J\)，且
\[
   T_J/d_N\to c_*/s_\infty,\qquad
   K_*(J)=\lceil 1/T_J\rceil-1 .
\]
严格改善要求 \(1/K>T_J\)，所以即使倒数恰为整数也必须扣去一。所覆盖的 \(K\) 已经包括所有更大整数，且从 \(\lceil b/d_N\rceil\) 到 \(K_*(J)\) 非空。代入 \(d_N=\lambda^{J-1}\) 得 (1)。
