# 从十分之一到根号二减一，任意长度的极限链只需集中分配

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[比例区间研究计划](plan-capacity-band.md)第 2 项。仅供本地研究，待独立同行复核。

## 1. 结论

唯一标记，等长分块，每轮并行查询数与块长的比为 \(\rho=1+f\)。连续模型允许实比例分配。整数网格每块 \(n\) 个位置，要求 \(nf\) 为整数。忽略排列和补零。记 \(U_J\) 为[极限末段问题](capacity-terminal.md)的自由起点最优增益，\(B_\infty=\lim_{J\to\infty}U_J\)。本章用 \(B_\infty\) 区别于下文的偏导 \(B\)。

**定理。** 对整个区间
\[
                 \frac1{10}\le f\le\sqrt2-1
\]
及任何整数 \(J\ge2\)，只用集中分配 \(E=(1,f)\) 就能精确达到 \(U_J\)，即查满一块、在另一块查询比例 \(f\)。取等链各步的单步对偶均以 \(E\) 为唯一最大分配。因此所有可行网格的 \(U_J\) 和 \(B_\infty\) 都与连续模型相等。一轮的结论也由[自由末轮定理](capacity-terminal-one.md)及其取等构造直接给出。

这是极限问题的取等结论。第 2 至 5 节给出可供有限模型使用的统一余量。在任意闭子区间 \([0.1,b],\ b<\sqrt2-1\) 上所有需要的严格余量都可取一致。右端点有一个零势导数退化，未由本章推出跨过该点的有限块数结论。左端点 \(0.1\) 为证书的取值，未断言是分配改变的精确边界。

## 2. 集中步骤的归一化和导数

沿用[归一化递推](capacity-terminal-recurrence.md)，每步给定势 \(v,u\)，其中 \(u_j=v_{j-1},\ v_0=0\)。令
\[
 \begin{aligned}
 c&=f(1-f),\qquad d=1-2f,\qquad
 D_0=Z(Z+v-u)-4cuv,\qquad T_0=Z+f(v-u),\\
 X&=Z^{-2}+f[T_0^2+c(v+u)^2]/D_0^2,\\
 R&=c(Z+2fv)^2/D_0^2,\qquad Q=c(Z-2fu)^2/D_0^2 .
 \end{aligned}                                                       \tag{1}
\]
以 \(X=1\) 消去 \(Z\) 后写 \(Z(v,u),R(v,u),Q(v,u)\)。下列是前缀的三角形及末步的大矩形。
\[
 \begin{aligned}
 \mathcal T&=\{0\le v\le0.225,\quad 0\le u\le v/2\},\\
 \mathcal D&=\{0.509\le v\le0.525,\quad 0\le u\le0.225\}.
 \end{aligned}
\]
在两个区域均有 \(1.02<Z<1.25\) 的唯一解。事实上，可把 \(\mathcal T\) 扩到 \(0\le u\le0.1125\)，把 \(f\) 的上界扩到 \(0.415\) 后检验。由[极限递推第 2 节](capacity-terminal-recurrence.md)的求导式及[比例变化公式](capacity-parity-open.md)第 4 节，在这两个矩形内 \(X_Z<0,\ X_v<0,\ X_u>0,\ X_f>0\)。各式分母正，\(Z-4fu>0,\ Z+3f(v-u)>0\) 保证其中的减项不改符号。故只需在每个矩形的最小 \(X\) 参数处检验 \(X(1.02)>1\)，最大 \(X\) 参数处检验 \(X(1.25)<1\)。[有理程序](verify_band_pure.py)直接验算。这给出 \(Z_v<0,\ Z_u>0,\ Z_f>0\)。

以下把 \(Z\) 对 \(u,v\) 的变化包括在偏导中。置
\[
             B=-R_v=Q_u,\quad P=R_u,\quad M=-Q_v,\qquad
             L(x)=0.0835-0.19x .
\]
**导数界。** 在 \(\mathcal T\) 上有
\[
 \begin{aligned}
 0\le B<0.14,\qquad &P>0,\quad M>0,\\
 M-B/2>L(v)>0,\qquad &P+L(u)>\max\{0.14,2B\}.
 \end{aligned}                                                       \tag{2}
\]
\(B=0\) 只可能发生在 \(f=\sqrt2-1,\ v=u=0\)。在 \(\mathcal D\) 上有
\[
                    B,P,M>0,\qquad PM>B^2 .                          \tag{3}
\]
第 6 节给出精确系数证书。

## 3. 前缀匹配不依赖链长

令 \(g_1(x)=0\)。给定 \(g_i\)，用
\[
       R(x,y)=Q(y,g_i(y)),\qquad y=g_{i+1}(x)                         \tag{4}
\]
定义下一层，所有函数的定义域都是 \([0,0.225]\)。则
\[
       g_i(0)=0,\qquad 0\le g_i'<1/2,\qquad
       0\le g_i(x)\le x/2 .
\]
当 \(x>0,\ i\ge2\) 时 \(g_i(x)>0\)。

**证明。** 若 \(g_i\) 满足上述条件，把 (4) 的左减右记为 \(F\)。有 \(F(x,0)<0\) 对 \(x>0\) 成立，因为 \(R(0,0)=Q(0,0)\)，且 \(R_x(x,0)=-B(x,0)<0\)。由 (2)，
\[
 \partial_y F=P(x,y)+M(y,g_i(y))-B(y,g_i(y))g_i'(y)
                       >\max\{0.14,2B(x,y)\}.
\]
在 \(y=x/2\) 上，沿该边的导数为 \(-B(x,x/2)+\partial_y F/2>0\)。因 \(F(0,0)=0\)，故对 \(x>0\) 该边的函数值为正，根唯一。隐导得 \(g_{i+1}'=B(x,y)/\partial_yF\)，归纳成立。

若把前一级函数 \(g_i\) 改为另一个满足相同斜率条件的函数，根的最大变化不超过两函数最大距离乘 \(\max_{\mathcal T} B/\min\partial_y F\)。由 (2) 紧集上的严格余量，该因子可一致取为某个小于一的数。记
\[
              Q_N(u)=Q(u,g_N(u)),\qquad Q_N'(u)<-L(u)<0 .            \tag{5}
\]
若末步给定 \(v_N=u\)，前 \(N\) 步用 \(v_{i-1}=g_i(v_i)\) 依次回代，即得所需的相邻质量匹配。

## 4. 只用二维矩形选末步

令 \(N=J-1\)，末步势为 \((V,U)=(v_J,v_N)\)。需满足
\[
    R(V,U)-Q_N(U)=0,\qquad Q(V,U)-1+\frac1{4V^2}=0 .                 \tag{6}
\]
对 \(0.1\le f\le0.415\) 的每一段 \([f_0,f_1]\)，置
\[
 \begin{aligned}
 a&=f_0-0.1,\qquad b=f_1-0.1,\qquad V_0=0.509,\\
 U_*&=0.2231-0.90a+0.9a^2,\\
 V_*&=\min\{0.525,\ 0.51315+0.088b-0.1b^2\}.
 \end{aligned}
\]
程序从整个区间开始，检验失败就等分。最终保留 356 个闭区间，最大二分深度为 13。各段均有 \(0<U_*<0.225,\ V_0<V_*\)，与下一节的分配比较条件同时成立。下列四个量在相应整段上均大于 \(10^{-7}\)。
\[
 \begin{aligned}
 &Q(V_0,0)-1+1/(4V_0^2), &\qquad&1-1/(4V_*^2)-Q(V_*,U_*),\\
 &R(V_*,U_*)-Q(U_*,U_*/2),&&Q(0,0)-R(V_0,0).
 \end{aligned}                                                       \tag{7}
\]
检验时把 \(f\) 取整个闭区间，用 \(Z_f>0\) 及两端的有理二分包住 \(Z\)，再用 (1) 作向外舍入区间运算。以下使用 (7) 时仍限于本章定理的 \(f\) 范围。

取矩形 \([V_0,V_*]\times[0,U_*]\)。由 (3)、(5)、(7) 和 \(0\le g_N(U)\le U/2\)，(6) 第一式在 \(U=0\) 时严格负，在 \(U=U_*\) 时严格正，且对 \(U\) 严格递增。对每个 \(V\) 唯一得到 \(U=U(V)\)，导数为
\[
                         U'(V)=\frac{B(V,U)}{P(V,U)-Q_N'(U)} .
\]
第二式在两条 \(V\) 边分别严格正、严格负，沿第一式的根对 \(V\) 的导数为
\[
             -M+\frac{B^2}{P-Q_N'}-\frac1{2V^3}<-\frac1{2V^3}.
\]
因此矩形内解存在且唯一。四条边的符号余量、两步消元时的导数下界都与 \(N\) 无关。由均值定理，若矩形内两式残量的绝对值都不超过 \(\varepsilon\)，其到精确解的距离为 \(O(\varepsilon)\)，常数同样与 \(N\) 无关。

此处 \(V>1/2,\ U>0\)。由前缀回代，所有 \(v_i\) 对 \(i\ge1\) 都严格正。若所有步骤的 \(E\) 均最大化单步对偶，由[平方余量公式](capacity-terminal-pair.md)及末端相消，即得到
\[
      U_J=V+\frac1{4V}+
               \sum_{j=1}^J [Z_j+\Phi_j(E)-2\sqrt\rho] .
\]
这同时构造了上界取等向量。以下证明所需的最大性。

## 5. 全域比较的三个无量纲条件

置
\[
 \begin{aligned}
 H&=\rho/2,\qquad \lambda=\frac{v-u}{Z+v-u},\qquad
 w=\frac{4uv}{Z(Z+v-u)},\qquad r=w/\lambda ,\\
 D(X)&=1-wX(1-X),\qquad F(X)=\frac{X-\lambda X(1-X)}{D(X)} .
 \end{aligned}
\]
此处 \(X\) 表示单块查询比例。\(F\) 除以 \(Z\) 即为[单步对偶](capacity-terminal-shape.md)中的 \(\phi\)，\(\Phi\) 为其在各块的和。以下只要求 \(0<\lambda<1,\ w\ge0\) 及
\[
 \begin{aligned}
 w&<0.36,\qquad r\rho<2(1-w/4),\\
        &1-r(H+f)-wfH(1-r)>0 .
 \end{aligned}                                                       \tag{8}
\]

**证明充分性。** 因
\[
       D(X)^2F'(X)=1-\lambda+2\lambda X-wX^2>0
\]
在两端为正且右侧为凹函数，故用满预算严格较优。固定两项 \(X+Y=C\le\rho\)，令 \(p=XY\)。以 \(D(X)D(Y)\) 通分，分子和分母都是 \(p\) 的至多二次式，二次系数分别为 \(2\lambda w,w^2\)。设最小积和最大积两个端点中较大的函数值为 \(M_0\)，则 \(M_0\le \rho/(1-w/4)\)。分子减去 \(M_0\) 倍分母的二次系数为 \(w(2\lambda-wM_0)>0\) 当 \(w>0\) 成立，故内部严格较差。\(w=0\) 时两项之和关于积严格递减。

若至少三项为正，最小两项之和 \(C\le 2\rho/3<1\)。令 \(G(X)=F(X)/X\)，其在零处作连续延拓。直接相减得
\[
 G(X)-G(Y)=\frac{(X-Y)\lambda}{D(X)D(Y)}
                  [1+(r-w)(1-X-Y)-wXY] .
\]
在 \(X=C,Y=C/2\) 处，因 \(r\ge w,\ r<2/\rho\)，方括号至少为 \(1-2f/\rho-0.36(2\rho/3)^2/2>0\)。故 \(F(C)>2F(C/2)\)，合并最小两项严格改进。只剩两个正项时，比较集中与连续平分两端，有
\[
 F(1)+F(f)-2F(H)=
 \frac{(1-f)^2\lambda}{2D(f)D(H)}
                  [1-r(H+f)-wfH(1-r)] .
\]
由 (8) 为正。故 \(E\) 是唯一连续最大分配，在每个合法网格上也唯一。单步上界对项数一致，传到极限问题的闭包仍成立。

**检验 (8)。** 前缀 \(v>0\) 时有 \(r\le4(0.225)/1.02<0.883,\ w\le2(0.225)^2/1.02^2<0.1\)。代入上端点即得 (8)。末步在第 4 节各个矩形上检验。把 \(U\) 的区间在 \(0.20\) 处分成至多两段，记其中一段为 \([l,h]\)。利用 \(Z\) 的单调性，
\[
 \begin{aligned}
 r&\le \frac{4V_0 h}{Z(V_*,l;f_0)(V_0-h)},\qquad
           Z_-=Z(V_*,0;f_0),\\
 \frac{4V_0 l}{1.25(1.25+V_0-l)} &\le w\le
            \frac{4V_* U_*}{Z_-(Z_-+V_*-U_*)}.
 \end{aligned}
\]
(8) 末行的左侧对 \(r,f\) 都递减，代入两者上界后按 \(1-r\) 的符号决定取 \(w\) 的哪一端。检验代码与 (7) 共用同一组二分区间。证毕。

**用于有限模型。** 固定[有限步极小参数](capacity-joint-comparison.md)为集中分配的 \(c_E\)，把 \(\lambda\) 换成
\[
 \lambda(c_E)=\frac{v-u c_E^2-uv(1-c_E)^2/Z}{(Z+v-u)c_E}.
\]
若 \(c_E>0,\ 0<\lambda(c_E)<1\) 且 \(r=w/\lambda(c_E)\) 满足 (8)，同一比较在 \(c_E\) 处成立，因此 \(E\) 也最大化有限步极小值。在 \(c_E\to1\) 的邻域，严格余量对前缀和末步都保留。即使 \(v\to0\)，因 \(u/v\le1/2\)，仍有 \(\lambda(c_E)/\lambda(1)\to1\) 一致成立。接近饱和时另有下述判据。

**小势与大角度。** 令 \(t=1/K,\ g>0,\ G=tZg,\ W_1=v/Z,\ U_1=u/Z\)。若沿参数列有
\[
  t\to0,\qquad U_1+W_1(1+G)\to0,\qquad
                  u/v\le (0.5+o(1))(1+G)^2 ,
\]
则无论 \(G\) 有多大，最后仍由 \(E\) 严格取胜。确实，由[极小参数公式](capacity-analytic-quadratic.md)式 (4) 用满预算取 \(E\)，各 \(b_i=O(tU_1)\)，于是 \(c_E(1+G)=1+O(t)\)。故
\[
 \begin{aligned}
 \gamma&=1-(u/v)c_E^2-U_1(1-c_E)^2\ge0.5-o(1),\\
 \lambda(c_E)&=\frac{W_1\gamma}{(1+W_1-U_1)c_E}=o(1),\qquad
 r=\frac{4U_1 c_E}{\gamma}=o(1).
 \end{aligned}
\]
因 \(\lambda(c_E)>0\) 且 \(w=o(1)\)，(8) 成立。这也覆盖 \(u=0\) 且 \(G\to\infty\) 的首步。

## 6. 无浮点判断的导数证书

为复核 (2)、(3)，令 \(x=v/Z,\ y=u/Z\)，与第 5 节的单块比例无关。置
\[
 \begin{aligned}
 A&=1+x-y-4cxy,\qquad t=1+f(x-y),\qquad W=c(x+y)^2,\qquad H=t^2+W,\\
 a&=1+2fx,\qquad b=1-2fy,\qquad T=A^3+f[tH+W(2+x-y)],\\
 e&=1+4fx+2fx(x+dy),\qquad q=1-4fy+2fy(y+dx).
 \end{aligned}
\]
由 (1) 及[消元后的导数](capacity-terminal-recurrence.md)式 (6)，
\[
 \begin{aligned}
 Z^2&=1+fH/A^2,\qquad D=A^3T,\qquad
       (B,P,M)=\frac{(\widehat B,\widehat P,\widehat M)}{Z^3D},\\
 \widehat B&=2cab(dT-ceq),\\
 \widehat P&=2ca^2[(1+4cx)T-ce^2],\\
 \widehat M&=2cb^2[(1-4cy)T-cq^2] .
 \end{aligned}
\]
末步在 \(0.4\le x\le0.525,\ 0\le y\le0.225,\ 0.1\le f\le0.415\) 上验证 \(\widehat B,\widehat P,\widehat M,\widehat P\widehat M-\widehat B^2\) 均正。

前缀设 \(y=xr_0,\ 0\le r_0\le1/2,\ 0\le x\le0.225\)。因
\[
 A^2-H=(1-f)[2(x-y)+(x-y)^2]
                 -4cxy[3+2(x-y)]+16c^2x^2y^2\ge0 ,
\]
最后一步只须 \(2fx(3+2x)<1\)，故 \(Z\le1+f/2\)。置 \(J_0=2A^2+3fH,\ J_1=(2+f)^3\)，则 \(J_0/(2A^2)\le Z^3\le J_1/8\)。

在 \(0.1\le f\le0.4\) 上直接核验 \(\widehat B>0\)。在 \(0.4\le f\le0.415\) 上核验
\[
        \frac{\widehat B-2f(1-f)(1-2f-f^2)}x>0
\]
作为约去 \(x\) 后的多项式恒正。因 \(1-2f-f^2\ge0\) 对定理中的 \(f\) 成立，故 \(B\) 的符号及唯一退化点如所述。在前缀的整个扩展区间 \(0.1\le f\le0.415\) 上，除 \(\widehat P,\widehat M\) 外还验以下多项式严格正。
\[
 \begin{aligned}
 &14D J_0-200 A^2\widehat B,\\
 &4000 A^2(\widehat P-2\widehat B)+D J_0[167-190y(2+f)],\\
 &16000\widehat P-D J_1[113+190y(2+f)],\\
 &8000(2\widehat M-\widehat B)-D J_1(167-380x).
 \end{aligned}
\]
分别利用 \(u=Zy\le(1+f/2)y,\ v=Zx\ge x\) 及 \(Z^3\) 上下界，即推出 (2)。

**系数方法。** 每个变量在闭区间 \([l,h]\) 上，令该变量次数为 \(n\)，代入 \((l+hs)/(1+s)\) 后乘 \((1+s)^n\) 和端点公共分母的 \(n\) 次幂。逐个变量变换，要求从常数至各坐标最高次的所有系数严格为正。这也覆盖端点，因上端点可取对应变量最高次系数。程序验 12 个多项式的 15291 个整数系数，未用抽样代替区间。

在研究包所在目录用 Python 3.9 或更新版本的标准库运行，保留断言。

~~~text
python -B verify_band_pure.py
~~~

程序导入同目录的 [整数区间](verify_wide.py)、[有理端点](verify_terminal_pair.py)和[清分母符号](verify_parity_open.py)，仅用这些通用函数，不依赖原有比例的预设区间。
