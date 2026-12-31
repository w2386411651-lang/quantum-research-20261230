# 判空和报块之间的临界曲线

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[初始计划](plan-unequal-groups.md)及[临界过渡计划](plan-unequal-groups-crossover.md)。本地研究稿，待独立复核。

## 1. 块数怎样影响最后一次查询

\(S=Kn\) 个地址分为 \(K\ge2\) 个等长块，输入可能全空，或恰有一个标记。要求零错误地报告空或标记所在块。使用标准位查询，允许任意辅助系统、闲置、相干控制和中途测量，按最坏查询次数计。将最少次数记为 \(Q\)。置
\[
 h=S^{-1/2},\quad p=\pi/2,\quad \beta=2\arcsin h,\quad
 T=\lceil p/\beta\rceil,\quad \delta=T\beta-p,\quad \kappa=(K-1)h .
\]
只判空恰需 \(T\) 次。先按唯一标记的承诺查出地址再核验一次，至多用 \(T+1\) 次，故 \(Q\in\{T,T+1\}\)。证明见[空输入定位](capacity-unequal-locate.md)第 2 节。这里研究哪种情形会发生。

**定理。** 定义
\[
 \begin{aligned}
 f(a)&=5/2-4a+3a^2/2,\qquad
 F(\kappa)=\min_{0\le a\le1}\left\{\frac{\pi a^2}{4}+\kappa f(a)\right\}\\
 &=\begin{cases}
 5\kappa/2-8\kappa^2/(p+3\kappa),&0<\kappa\le p,\\
 \pi/4,&\kappa\ge p .
 \end{cases}
 \end{aligned}                                                        \tag{1}
\]
存在绝对常数 \(C,S_0>0\)，当 \(S\ge S_0\) 时，
\[
 \boxed{\quad
 \begin{aligned}
 S\delta&<(1-C\sqrt h)F(\kappa) &&\Longrightarrow Q=T+1,\\
 S\delta&>(1+Ch)F(\kappa) &&\Longrightarrow Q=T .
 \end{aligned}\quad}                                                   \tag{2}
\]
上下界对所有整块长一致。在此精度下，块数远小于 \(\sqrt S\) 时，分界为 \((5/2)(K-1)S^{-3/2}\) 的角度余量。块数与 \(\sqrt S\) 同阶时要看整条曲线。达到 \((K-1)/\sqrt S\ge\pi/2\) 时，首项与精确定位地址的 \(\pi/(4S)\) 相同。两条界之间仍有窄带。[进一步的下界](capacity-groups-refine.md)把第一行误差也缩至 \(O(h)\)，并完整核验接近一亿地址的例子。一般情形仍有未判定的窄带。

假如输入承诺全局恰有一个标记，另有大小为 \(A\ge S\) 的大块，则空输出可解释为大块。式 (2) 第二行仍给出原问题的最优次数，因为合并所有小块后区分两侧也要 \(T\) 次，见[两侧下界](capacity-unequal-threshold.md)。第一行的下界限于从不查大块的算法。

## 2. 只需控制两个长度和一个平面

式 (2) 第一行见[必要角度余量](capacity-groups-lower.md)。下文证明第二行。设 \(n\ge2\)，令
\[
 d=\sqrt{K-1}\,h,\qquad c=\sqrt{1-K/S},\qquad g=\sqrt{1-h^2}.
\]
标签空间的全体均匀、块间零和、各块内零和三层正交，投影记为 \(P_0,P_1,P_2\)。对每个地址 \(j\) 写
\[
 |j\rangle=h e+d\,s_j+c\,t_j,\qquad
 e=S^{-1/2}\sum_j|j\rangle,\quad s_j=P_1|j\rangle/d,\quad t_j=P_2|j\rangle/c .
\]
三方向都是单位向量。把第一层扩大到二维，空态为 \(N=(1,0)\)，设各标记态为
\[
                  b+q\,s_j+z\,t_j,\qquad b=(x,y),\quad q,z\ge0 .
\]
标记态规范化为 \(\|b\|^2+q^2+z^2=1\)，初值为 \(b=N,\ q=z=0\)。对不同块中的 \(j,l\)，有 \(s_j\cdot s_l=-1/(K-1),\ t_j\cdot t_l=0\)。所以空态与任一标记态的内积是 \(x\)，不同块标记态间内积是 \(\|b\|^2-q^2/(K-1)\)。

每步取平面单位方向 \(u\) 和实参数 \(-1\le\xi\le1\)。把 \(u\) 与其垂直方向映到 \(e|-\rangle,e|+\rangle\)，把块间层配上 \(\xi|-\rangle+\sqrt{1-\xi^2}|+\rangle\)，块内层配上 \(|-\rangle\)。响应位使用变号和不变两个本征方向。一次查询后
\[
 \begin{aligned}
 R&=h\, u\cdot b+d\xi q+c z,\qquad b'=b-2hR u,\\
 q'&=\sqrt{(\xi q-2dR)^2+(1-\xi^2)q^2},\qquad z'=|z-2cR|.
 \end{aligned}                                                        \tag{3}
\]
每一差异层的响应系数在所有地址共用，故可用已知等距映射把系数压回非负长度。均匀方向按原映射的逆变换收回，空态不动。这些操作均无须知道标记。

**精确收尾。** 只要在 \(T\) 步后有
\[
                 x<0,\qquad G=(K-1)(\|b\|^2-x)-q^2>0,                 \tag{4}
\]
即可完成任务。用正交分支相干地混入全闲置算法，原算法平方权重取 \(1/(1-x)\)。空与任一标记的内积变成零，跨块内积变为 \(G/((K-1)(1-x))>0\)。再混入 \(T\) 步判空且均值为零的算法，其跨块内积为 \(-1/(S-1)\)，见[空输入定位](capacity-unequal-locate.md)第 3 节。两种内积按平方权重线性变化，故可精确消到零。最后对两两正交的答案空间作投影测量。两个混合步骤都可用同样的 \(T\) 个查询槽。

## 3. 沿着转动的方向搜索

先去掉两类已经能定位到地址的情形。第 \(T\) 档的上端点为 \(U_T=\csc^2(\pi/(4T))\)，由[空输入定位](capacity-unequal-locate.md)定理二，该档地址定位的实数门槛为 \(H_T=U_T-1+O(T^{-2})\)。函数
\(2T\arcsin(1/\sqrt S)-p\)
关于 \(S\) 严格递减。由中值定理，在 \(H_T\) 处其值为 \(\pi/(4U_T)+O(U_T^{-2})\)。故若 \(Q_0(S)>T\)，则 \(S\delta\le\pi/4+O(h^2)\)。于是 \(S\delta\ge1\) 时可直接定位。若 \(\kappa\ge p\)，则式 (2) 第二行的假设也保证可定位。余下仅须处理
\[
                      h\le\kappa\le p,\qquad 0\le\delta\le h^2 .
\]
此时 \(d^2=\kappa h=O(h)\)，充分大时 \(n\ge2\)。先对任意 \(0\le\eta\le2\) 取
\[
 \omega=\eta h^2,\qquad
 u_i=(\cos((2i-1)\omega),\,\sin((2i-1)\omega)),\qquad 1\le i\le T.
\]
取所有 \(\xi=1\) 作基准。此时两个差异层始终按 \(d:c\) 分配。记 \(\gamma=2\arccos(g\cos\omega),\ \rho=g\sin\omega/\sin(\gamma/2)\)。将平面坐标写为复数，[空输入定位](capacity-unequal-locate.md)第 3 节式 (9) 给出
\[
 \begin{aligned}
 x_i+\mathrm i y_i&=\exp(2\mathrm i i\omega)
        \big[\cos(i\gamma)-\mathrm i\rho\sin(i\gamma)\big],\\
 (q_i,z_i)&=\frac{(d,c)}g\,\frac{h\sin(i\gamma)}{\sin(\gamma/2)} .
 \end{aligned}                                                        \tag{5}
\]
这里 \(\mathrm i\) 为虚数单位，\(i\) 是步数。式 (5) 中的长度非负，因为 \(T\gamma<\pi\)。也可将式 (5) 直接代入式 (3) 检查。

由 \(\sin^2(\gamma/2)=h^2+g^2\sin^2\omega\) 及 \(T=(p+\delta)/\beta\)，一致有
\[
 \begin{aligned}
 \gamma&=\beta+\eta^2h^3+O(h^5),&
 T\gamma&=p+\delta+\pi\eta^2h^2/4+O(h^4),\\
 \rho&=\eta h+O(h^3),&2T\omega&=p\eta h+O(h^3).
 \end{aligned}
\]
因此基准终点为
\[
 x_T^{(0)}=-\delta+\pi\eta^2h^2/4+O(h^4),\qquad
 y_T^{(0)}=-\eta h+O(h^3).                                           \tag{6}
\]
两步之前有 \(b_{T-2}=O(h),\ q_{T-2}/d=1+O(h^2),\ z_{T-2}=c+O(h^2)\)。

## 4. 只改倒数第二步

任选 \(0\le a\le1\)，把倒数第二步的参数改为
\[
                    \xi=\frac{5-(2-a)^2}{4}\in[1/4,1] .
\]
末步仍用一。为清楚起见，令 \(m=2-a\)，用撇号表示倒数第二步后的量。式 (3) 依次给出
\[
 \begin{aligned}
 R&=1-(1-\xi)d^2+O(h^2),\qquad
 (q'/d)^2=5-4\xi+O(h)=m^2+O(h),\\
 q'/d&=m+O(h),\qquad z'=1-m^2d^2/2+O(h^2),\\
 R'&=1-\tfrac12(m-1)^2d^2+O(h^2),\qquad
 q_T/d=|q'/d-2R'|=a+O(h).
 \end{aligned}                                                        \tag{7}
\]
第二行用 \(m\ge1,\ \|b'\|=O(h)\) 和总平方长度为一。第三行用 \(c=1-d^2/2+O(h^2)\)。绝对值为 1-Lipschitz，所以即使 \(a\) 趋于零也不必除以 \(a\)。

基准的两次 \(R\) 都为 \(1+O(h^2)\)，两步方向的第一坐标都是 \(1+O(h^2)\)，第二坐标均为 \(O(h)\)。故改动后第一坐标增加
\(hd^2[2(1-\xi)+(1-a)^2]+O(h^3)\)。
为了覆盖最小的 \(\kappa=h\)，还须把余项再缩小一阶。

直接与同一 \(\eta\) 的基准作差。倒数第二步两次计算共用输入，故
\[
 R-R^{(0)}=-(1-\xi)d^2(1+O(h^2)),\qquad
             b'-b'^{(0)}=O(hd^2).
\]
由式 (7) 和 \(q'^{(0)}/d=1+O(h^2)\) 有
\[
  (q')^2-(q'^{(0)})^2=(m^2-1)d^2+O(hd^2).
\]
将归一化等式作差，再除以 \(z'+z'^{(0)}=2+O(h)\)，得到
\[
 \begin{aligned}
 z'-z'^{(0)}&=-\tfrac12(m^2-1)d^2+O(hd^2),\\
 R'-R'^{(0)}&=\big[(m-1)-(m^2-1)/2\big]d^2+O(hd^2).
 \end{aligned}
\]
这就将两步相减后的余项控制为 \(O(h^2d^2)\)。结合式 (6) 及 \(d^2\ge h^2\)，
\[
 \begin{aligned}
 x_T&=-\delta+h^2\big[\pi\eta^2/4+\kappa f(a)+O(h\kappa)\big],\\
 y_T&=-\eta h+O(h^3),\qquad q_T/d=a+O(h).
 \end{aligned}                                                        \tag{8}
\]
以上所有常数都能对 \(a\in[0,1],\ \eta\in[0,2]\) 一致选取。

取 \(a=4\kappa/(p+3\kappa)\)，即式 (1) 对应的极小点。令 \(\eta=a+Mh\)，其中 \(M\) 是比式 (8) 末项隐含常数大至少二的绝对常数。充分大时 \(\eta\le2\)，且
\[
             \|b_T\|/h\ge |y_T|/h>q_T/d .
\]
又 \(a=O(\kappa),\ h\le\kappa\)，所以 \(\eta^2-a^2=O(h\kappa)\)。由 \(F(\kappa)\ge\kappa/2\) 和式 (2) 第二行假设，取 \(C\) 充分大即可使 \(x_T<0\)。这严格满足式 (4)。由精确收尾的构造，\(Q=T\)。定理得证。

这里的小量估计只用于证明存在满足严格不等式的控制参数。误差没有带入最终测量。对于 \(K\) 固定的情形，[另一种两步构造](capacity-groups-irregular.md)还可以直接处理不等长分块，其有限充分条件只用到最短块长。
