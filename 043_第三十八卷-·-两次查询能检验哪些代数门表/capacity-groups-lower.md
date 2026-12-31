# 全空或报块的必要角度余量

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[等长小块计划](plan-unequal-groups.md)及[临界过渡计划](plan-unequal-groups-crossover.md)。本地理论稿，待独立复核。

## 1. 固定块数下的系数与增长块数下的下界

有 \(S=Kn\) 个地址，分成 \(K\ge2\) 个等长块。输入可以全空或恰有一个标记，必须保证正确地报告全空或标记所在块。每次一个标准位查询，允许辅助系统、相干闲置、中途测量与任意已知控制。若将本题嵌入一个大块和 \(K\) 个小块的问题，以下下界用于**从不查询大块**的模型。

记
\[
 h=S^{-1/2},\quad k=K-1,\quad p=\pi/2,\quad
 \beta=2\arcsin h,\quad T=\lceil p/\beta\rceil,\quad L=T\beta,\quad
 \Delta=L-p,\quad \kappa=kh .
\]
由[空输入定位](capacity-unequal-locate.md)的判空下界与多一次核验算法，最少查询次数属于 \(\{T,T+1\}\)。

**定理。** 若 \(T\) 次可行，则随 \(S\to\infty\)，一致有
\[
 \boxed{\quad \Delta\ge h^2 F(\kappa)\big(1-O(\sqrt h)\big),\quad
 F(\kappa)=
 \begin{cases}
 \dfrac52\kappa-\dfrac{8\kappa^2}{p+3\kappa},&0<\kappa\le p,\\[4pt]
 \pi/4,&\kappa\ge p .
 \end{cases} \quad}                                                  \tag{1}
\]
误差常数与 \(K,n\) 无关。特别是 \(K=o(\sqrt S)\) 时，
\[
              \Delta\ge \big(\tfrac52-o(1)\big)(K-1)h^3 .
\]
固定 \(K\) 时同样适用。若 \(K\) 至少与 \(\sqrt S\) 同阶，必要余量为 \(\Omega(h^2)\)。本稿证明必要条件，未单独证明式 (1) 的每个系数均可达到。

证明分开计算两部分代价。标记输入的平均态若要在终点保留大小为 \(hx\) 的分量，角度至少要多用约 \((\pi/4)h^2x^2\)。另一方面，为把不同输出正交化，末端的块间层长度只能是 \(\sqrt{k}hx\)。若 \(0\le x\le1\)，靠近末次查询的几步还需要支付约 \(kh^3(5/2-4x+3x^2/2)\)。关键在于这两项可以相加。第 6 节另给出 17 个有限规模的严格判定。

## 2. 均值运动与每步剩下的平方范数

将测量纯化并给提前停止的路径补闲置。在随空输入演化的参考系中，已知控制化为各次查询的共轭，空输入的工作态始终是固定单位向量 \(N\)。有标记 \(x\) 时的工作态记为 \(\psi_x\)。复空间用实内积，内积符号均取实部。引入标签空间，置
\[
  X=S^{-1/2}\sum_x |x\rangle\psi_x,\qquad
  g=S^{-1/2}\sum_x |x\rangle,\qquad b=S^{-1}\sum_x\psi_x.
\]
标签的均匀投影将 \(X\) 送到 \(g\otimes b\)。记 \(C\) 为标签空间中块内常数且全体零和的投影，默认在工作空间上张量恒等。令 \(X_j,b_j\) 为第 \(j\) 次查询结束时的值。零错误要求不同输出对应的工作态两两正交。因此
\[
    \langle N,b_T\rangle=0,\qquad \|CX_T\|^2=k\|b_T\|^2.              \tag{2}
\]
第二式因为各块内的工作态之和彼此正交，故块内常数投影的总质量为
\((Sn)^{-1}\sum_D\|\sum_{x\in D}\psi_x\|^2=K\|b_T\|^2\)。

**单次查询的精确分解。** 按工作空间的正交扇区分解查询。负号响应且查询地址为 \(x\) 的扇区对标签施加 \(D_x=I-2|x\rangle\langle x|\)，其余为闲置。写
\[
 d=\sqrt{k}\,h,\quad a=\sqrt{1-h^2},\quad \eta=d/a,\quad
 z_x=(D_x g-g\cos\beta)/\sin\beta .
\]
这里 \(\|z_x\|=1,\ z_x\perp g,\ \|C z_x\|=\eta\)。最后一式来自 \(\|C|x\rangle\|^2=1/n-1/S\)。设 \(Z\) 是把每个非闲置扇区的工作向量 \(v_x\) 送到 \(z_x\otimes v_x\) 的等距映射。不同扇区的工作空间彼此正交，因而 \(J=CZ/\eta\) 也是等距映射。

每一步开始时，唯一分解
\[
     X=g\otimes (u+u_0)+Zv+w ,
\]
其中 \(u,v\) 在非闲置扇区，\(u_0\) 在闲置扇区，\(w\) 正交于均匀空间和 \(Z\) 的像。每个 \(D_x\) 在 \((g,z_x)\) 平面上将两行系数按矩阵
\(\left(\begin{smallmatrix}\cos\beta&\sin\beta\\\sin\beta&-\cos\beta\end{smallmatrix}\right)\)
变换，并固定该平面的正交补。故 \(w\) 不动。给每轮长度 \(\beta\)，以轮内时间 \(\tau\in[0,\beta]\) 插值均值
\[
         b(t)=u_0+u\cos\tau+v\sin\tau,\qquad t=(j-1)\beta+\tau .
\]
这使 \(b(j\beta)=b_j\)，并有精确关系
\[
       1-\|b(t)\|^2-\|\dot b(t)\|^2=\|w\|^2=:R_j\ge0 .                \tag{3}
\]
首步从 \(g\otimes N\) 起步，故 \(R_1=0\)。不同轮内的 \(Z,J,u,v,w\) 可以不同，只有均值和块间长度需要接合。

**均值的积分下界。** 令 \(B(t)=b(t)-N\cos t\)。由式 (3) 展开平方，
\[
 \left(\frac{\langle N,B\rangle}{\sin t}\right)'
      =\frac{\|\dot B\|^2+\|B\|^2+R_j}{2\sin^2t}.
\]
首步 \(v=0\)，故 \(B(t)=O(t^2)\)。取 \(D(t)=\sin t-t\cos t>0\) 于 \(0<t<\pi\)。因 \((D'/\sin^2t)'=D/\sin^2t\)，积分
\(\|\dot B-BD'/D\|^2/\sin^2t\ge0\)
并分部积分，得到
\[
 \int_0^L\frac{\|\dot B\|^2+\|B\|^2}{2\sin^2 t}\,dt
      \ge C_L\|B(L)\|^2,\qquad C_L=\frac{L}{2\sin L\,D(L)}.
\]
零端的边界项为 \(O(t)\)。这里及下文只考虑 \(S\ge3\)，从而 \(p\le L<\pi\)。用式 (2)，
\[
 \boxed{\quad
  -\cot L\ge C_L(\|b_T\|^2+\cos^2 L)
       +\sum_{j=2}^T\frac{\cot((j-1)\beta)-\cot(j\beta)}2 R_j .
 \quad}                                                              \tag{4}
\]
这一步已经为均值的终点付出代价，后续只使用 \(R_j\) 所对应的项，不重复扣除同一部分角度。

## 3. 相邻两次边界的块间长度

由终点向前编号，定义
\[
 q_i=\|C X_{T-i}\|/d\quad(0\le i\le T),\qquad q_0=\|b_T\|/h.
\]
对第 \(j=T-i+1\) 次查询，证明
\[
 \begin{aligned}
  q_i+q_{i-1}&\ge l_i=
       \frac{\sin(i\beta-\Delta)-\sin((i-1)\beta)}h ,\\
  \frac{q_i^2+q_{i-1}^2}2&\le 1+\frac{1-d^2}{d^2}R_j .                \tag{5}
 \end{aligned}
\]
这两个不等式同时约束长度的和与平方和。第一行接近终点时右边接近二。若一个长度很小，另一个就会接近二或更大，第二行迫使 \(R_j\) 增加。

取插值中点的非闲置均值和导数
\[
 V=a u+h v,\qquad U=-h u+a v .
\]
由反射矩阵直接算得
\[
 \begin{aligned}
 b_j-b_{j-1}&=2h U,\\
 C X_{j-1}&=Cw+\eta h JV+d JU,\qquad
 C X_j=Cw+\eta h JV-d JU .                                          \tag{6}
 \end{aligned}
\]
所以 \(q_i+q_{i-1}\ge2\|U\|\)。再令 \(\theta(t)=\arccos\langle N,b(t)\rangle\)。式 (3) 保证其为 1-Lipschitz 函数，因为
\(|\langle N,\dot b\rangle|\le\sqrt{1-\langle N,b\rangle^2}\)，在端点处可先将余弦值乘 \(1-\varepsilon\) 再取极限。由 \(\theta(0)=0,\ \theta(L)=p\)，
\[
  \langle N,b_{j-1}\rangle\ge\sin(i\beta-\Delta),\qquad
  \langle N,b_j\rangle\le\sin((i-1)\beta).
\]
与式 (6) 合用即为式 (5) 第一行。

第二行的关键是 \(Cw\) 与 \(JV\) 不能任意重合。置 \(y=J^*Cw\)。因 \(Z^* w=0,\ Z^* Cw=\eta y\)，而 \((I-C)Z\) 的算子范数为 \(\sqrt{1-\eta^2}\)，得
\[
       \|Cw\|^2+\frac{\eta^2}{1-\eta^2}\|y\|^2\le R_j
       \qquad(\eta<1).                                               \tag{7}
\]
若 \(\eta=1\)，则 \(y=0\)，只用 \(\|Cw\|^2\le R_j\)。

将式 (6) 的两个平方相加并除以二。利用
\(\|U\|^2+\|V\|^2=1-R_j-\|u_0\|^2\)，得到
\[
 \begin{aligned}
 d^2\frac{q_i^2+q_{i-1}^2}{2}
  &=d^2\|U\|^2+\|Cw+\eta h JV\|^2\\
  &\le d^2(1-R_j)+\|Cw\|^2+
       2h\eta\langle y,V\rangle-(d^2-h^2\eta^2)\|V\|^2\\
  &\le d^2(1-R_j)+\|Cw\|^2+\frac{h^2}{1-2h^2}\|y\|^2\\
  &\le d^2(1-R_j)+R_j .
 \end{aligned}
\]
第三行使用 \(S>2\) 和配方。最后一行由式 (7) 和
\(\eta^2/(1-\eta^2)=k h^2/(1-(k+1)h^2)\ge h^2/(1-2h^2)\)
得出，\(\eta=1\) 时按上述说明处理。这证明式 (5)。

## 4. 末段代价的系数 \(5/2\)

以下误差对 \(2\le K\le S\) 一致。若 \(\Delta\ge h^2\)，式 (1) 已成立，故只看 \(\Delta<h^2\)。记
\[
 r=\lfloor h^{-1/2}\rfloor,\qquad
 w_j=\frac{(r-j)(r-j+1)}{r(r+1)}\quad(0\le j\le r),\qquad
 v_{2j+1}=v_{2j+2}=w_j\quad(0\le j<r).
\]
充分大时 \(2r<T\)。各 \(v_i\) 都在 \([0,1]\) 内。从式 (5) 第一行，对 \(i\le2r\) 有
\(l_i=2-O(h)\)。
确实，差分对应的角度区间长度为 \(\beta-\Delta\)，除以 \(h\) 后为 \(2+O(h)\)，而 \(\cos(2r\beta)=1-O(h)\)。

先假设 \(0\le x:=q_0\le1\)。记
\[
          P_r=\sum_{i=1}^{2r}v_i\left(\frac{q_{i-1}^2+q_i^2}{2}-1\right).
\]
把平方项依次两两配对。首对
\(q_0^2/2+q_1^2\)
至少为 \(x^2/2+(2-x)^2-O(h)\)。对 \(1\le j\le r\)，第 \(j\) 对为
\[
 a_j q_{2j}^2+b_j q_{2j+1}^2,\qquad
 a_j=(w_{j-1}+w_j)/2,\quad b_j=w_j .
\]
末对 \(b_r=0\)。对于其余各对，由平方配方和式 (5) 得
\[
  a_j q_{2j}^2+b_j q_{2j+1}^2
       \ge \frac{a_jb_j}{a_j+b_j}\,l_{2j+1}^2
       \ge a_j+b_j-\frac{(a_j-b_j)^2}{a_j+b_j}-O(h) .
\]
末对也满足最后一个下界。由于
\[
 \frac{(a_j-b_j)^2}{a_j+b_j}
   =\frac{r-j+1}{r(r+1)(2(r-j)+1)}\le\frac1{r(r+1)},\qquad
 \sum_{j=1}^r(a_j+b_j)=2\sum_{j=1}^{r-1} w_j+\frac12 ,
\]
扣掉 \(2\sum_{j=0}^{r-1}w_j\) 后得到
\[
           P_r\ge f(x)-O(\sqrt h),\qquad
           f(x)=\frac52-4x+\frac32x^2 .                              \tag{8}
\]
这里误差来自 \(O(rh+1/r)\)。系数 \(5/2\) 中的 \(1/2\) 需要控制向前延伸的多步，只看最后两次不能直接得到这一项。

## 5. 两部分相加

每个非首步的余量 \(R_j\) 在式 (4) 中的系数至少是 \(\beta/2\)，因为 \(-(\cot t)'=\csc^2 t\ge1\)。将式 (5) 第二行乘以权重 \(v_i\)，再利用 \(R_j\ge0\)，得到
\[
 \sum_{j=2}^T \frac{\cot((j-1)\beta)-\cot(j\beta)}2 R_j
    \ \ge\ \frac{\beta d^2}{2(1-d^2)}\max(0,P_r) .
\]
右侧的系数至少是 \(kh^3\)。置 \(\kappa_0=\min(\kappa,p)\)，把 \(x\) 取为 \(\min(1,q_0)\)。若 \(q_0>1\)，直接用 \(R_j\ge0\) 和 \(f(1)=0\)。因此所有情形均有
\[
  \frac{\tan\Delta}{h^2}\ge C_L x^2+
                    \kappa_0\big(f(x)-O(\sqrt h)\big).
\]
使用 \(C_L=\pi/4+O(h^2)\)、\(\tan\Delta=\Delta+O(h^6)\) 及 \(\kappa_0\ge h\)，误差合计为 \(O(\kappa_0\sqrt h)\)。对 \(0\le x\le1\) 极小化 \((\pi/4)x^2+\kappa_0 f(x)\)，极小点为
\[
                     x_*=\frac{4\kappa_0}{p+3\kappa_0}.
\]
相应极小值为式 (1) 的 \(F(\kappa)\)。又 \(F(\kappa)\ge\kappa_0/2\)，故可将误差写成相对误差，定理得证。

## 6. 不用渐近常数的有限判据

取任意正整数 \(r\) 使 \(2r<T\)，沿用第 4 节的 \(v_i\)。为保留式 (4) 的实际权重，定义
\[
 \begin{aligned}
 B_0&=\frac{\beta d^2}{2(1-d^2)},\qquad t_i=(T-i)\beta,\\
 V_i&=v_i\frac{\cot t_i-\cot(t_i+\beta)}{\beta}
                     \quad(1\le i\le2r),\qquad V_0=V_{2r+1}=0,\\
 A_i&=(V_i+V_{i+1})/2+\mathbf 1_{i=0}\,C_L h^2/B_0
                     \quad(0\le i\le2r).
 \end{aligned}
\]
将式 (4) 中每个保留项的系数乘 \(v_i\)，利用式 (5) 第二行，再按 \(q_0,q_1\) 和 \(q_2,q_3\) 等依次配对。每对都用式 (5) 第一行，略去非负的最后一个 \(A_{2r}q_{2r}^2\)。得到 \(T\) 次可行的必要条件
\[
   \frac{-\cot L-C_L\cos^2 L}{B_0}
      \ \ge\
   -\sum_{i=1}^{2r}V_i+
   \sum_{j=0}^{r-1}\frac{A_{2j}A_{2j+1}}{A_{2j}+A_{2j+1}}\,l_{2j+1}^2 .
                                                                    \tag{9}
\]
这里各 \(l_i>0\)，因为 \(\Delta<\beta\) 且 \(i\beta-\Delta\le\pi/2\)。

[区间程序](verify_groups_lower.py)对以下 17 组参数逐项验证式 (9) 右侧大于左侧至少 \(0.03\)。所以每组的精确最少查询次数均为 \(T+1\)。表中每个三元组依次为块长 \(n\)、判空次数 \(T\) 和权重参数 \(r\)。

| \(K\) | \((n,T,r)\) |
|---:|---|
| 2 | (13,4,1)，(52,8,1)，(159,14,2)，(1430,42,4)，(3531,66,5) |
| 3 | (106,14,2)，(394,27,3)，(822,39,4)，(2354,66,5) |
| 4 | (26,8,1)，(715,42,4)，(2341,76,6)，(2403,77,6) |
| 8 | (13,8,1)，(137,26,3)，(2452,110,7)，(2774,117,7) |

这些例子是挑出的严格排除例，未推断其他参数均可行。程序使用 Python 3.11 及以上版本与 python-flint 0.9.0，用 192 位二进制精度的 Arb 作向外包围，保留断言运行。

~~~text
python -B verify_groups_lower.py
~~~
