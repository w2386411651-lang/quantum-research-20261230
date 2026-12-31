# 跨越两处末段分界时的集中分配证书

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[比例研究计划](plan-capacity-band.md)第 2 项。仅供本地研究，待独立复核。

## 1. 参数和结论

令 \(\rho=1+f,\ 0.40\le f\le0.44\)，单步集中分配为 \(E=(1,f)\)。沿用[纯集中分配证书](capacity-band-pure.md)式 (1)，对给定 \(v,u\) 用 \(X=1\) 消去 \(Z\)，令
\[
                 B=-R_v=Q_u,\qquad P=R_u,\qquad M=-Q_v .
\]
本章没有假定 \(B\) 固定符号。记前缀、末步和一个共同矩形为
\[
 \begin{aligned}
 \mathcal T&=\{0\le v\le0.225,\quad 0\le u\le v/2\},\\
 \mathcal D&=\{0.509\le V\le0.525,\quad 0\le U\le0.1\},\\
 \mathcal C&=\{0\le v\le0.525,\quad 0\le u\le0.1125\}.
 \end{aligned}
\]
在 \(\mathcal D\) 中 \(V,U\) 分别取代 \(v,u\)。此处末步的第二个坐标上界取 \(0.1\)，比前缀的 \(v\) 上界小。两种区域均包含在 \(\mathcal C\) 中。

**结论。** 在 \(\mathcal C\) 上有一致严格界
\[
  1.12<Z<1.25,\qquad |B|<0.03,\qquad P>0.15,\qquad M>0.07 .            \tag{1}
\]
因而可取常数 \(L(x)=0.05\)，有
\[
      M-|B|/2>L(v)>0,\qquad P+L(u)>0.20>2|B|,\qquad PM>B^2 .
\]
在 \(\mathcal D\) 的三条边上有
\[
 \begin{aligned}
 R(V,0.1)-Q(0.1,c)&>0.0047&& (0\le c\le0.05),\\
 Q(0.509,U)-1+1/(4\cdot0.509^2)&>0.039,\\
 Q(0.525,U)-1+1/(4\cdot0.525^2)&<-0.001 .
 \end{aligned}                                                       \tag{2}
\]
未对第四条边 \(U=0\) 上的 \(R(V,0)-Q(0,0)\) 作符号假设。在全部 \(0\le v\le0.525\) 上，
\[
                     0.075<R(v,0)<0.20 .                            \tag{3}
\]
尤其是在 \(u=0\) 时，若需要把不低于最快集中步的占比接回最快步，尚有充分的上侧空间。第 4 节证明在 \(\mathcal T\) 和 \(\mathcal D\) 的 \(v>0\) 部分，\(E\) 都是单步严格最优分配，及其在有限步参数下的保持条件。

本区间跨过[末段分类](capacity-terminal-one.md)式 (2) 的 \(\eta_1=\sqrt2-1\) 和 \(\xi_1\)。确实 \(A_1(f)=2f-1+f^2\) 在两个端点分别负、正，将 \(g_1\) 中 \(4A_1(f)\sqrt{1+f^2}\) 换为 \(4A_1(f)\) 后，两个端点仍分别负、正。故原 \(g_1\) 也有这两个严格符号。

## 2. 四个多项式的导数检验

由[纯集中分配证书第 2 节](capacity-band-pure.md)的导数公式，在 \(\mathcal C\) 上，取 \(1.12\le Z\le1.25\)，有 \(X_Z,X_v<0,\ X_u,X_f>0\)。其中 \(Z-4fu>0,\ Z+3f(v-u)>0\)，且 \(1-2f>0\)，保证同一计算适用。在 \((v,u,f)=(0.525,0,0.40)\) 处有 \(X(1.12)>1\)，在 \((0,0.1125,0.44)\) 处有 \(X(1.25)<1\)，见[精确核验](verify_band_bridge_box.py)。这是相应的最小和最大 \(X\) 参数。因而有唯一正根分支满足所列范围，且 \(Z_f>0\)。

为方便单独核查，重列[纯集中分配证书第 6 节](capacity-band-pure.md)的多项式。置
\[
 \begin{aligned}
 x&=v/Z,\qquad y=u/Z,\qquad c_0=f(1-f),\qquad d=1-2f,\\
 A&=1+x-y-4c_0xy,\qquad t_0=1+f(x-y),\qquad W=c_0(x+y)^2,\\
 a&=1+2fx,\qquad b=1-2fy,\qquad
 T=A^3+f[t_0(t_0^2+W)+W(2+x-y)],\\
 e&=1+4fx+2fx(x+dy),\qquad q=1-4fy+2fy(y+dx).
 \end{aligned}
\]
由 \(X=1\) 的隐导计算，
\[
 \begin{aligned}
 \mathcal D_0&=A^3 T,\qquad (B,P,M)=
         \frac{(\widehat B,\widehat P,\widehat M)}{Z^3\mathcal D_0},\\
 \widehat B&=2c_0ab(dT-c_0eq),\\
 \widehat P&=2c_0a^2[(1+4c_0x)T-c_0e^2],\\
 \widehat M&=2c_0b^2[(1-4c_0y)T-c_0q^2].
 \end{aligned}
\]
在闭盒 \([0,0.47]\times[0,0.101]\times[0.40,0.44]\) 上检验
\[
 \begin{aligned}
 3\cdot112^3\mathcal D_0\ \pm\ 100^4\widehat B &>0,\\
 64\cdot100\widehat P-15\cdot125\mathcal D_0 &>0,\\
 64\cdot100\widehat M-7\cdot125\mathcal D_0 &>0 .
 \end{aligned}
\]
该盒覆盖 \((x,y,f)\) 的全部范围。用 \(1.12<Z<1.25\) 即得 (1)。对每个坐标区间 \([l,h]\) 作 \((l+hs)/(1+s)\) 代换，乘以该坐标次数对应的 \((1+s)\) 幂和常数分母，逐坐标处理。四个多项式变换后各有 637 个严格正的整数系数，合计 2548 个。上端点由最高次系数覆盖，下端点由常数项覆盖。

## 3. 末步边界和零势拼接

因为 \(R(0,0)=Q(0,0)\)，沿 \(\mathcal C\) 内的水平或竖直线段积分，用 (1) 得
\[
 R(V,0.1)-Q(0.1,c)>
 -0.03\cdot0.525+0.15\cdot0.1+0.07\cdot0.1-0.03\cdot0.05
                     =0.00475 .
\]
再由 \(Q_u=B\) 知 \(|Q(V,U)-Q(V,0)|\le0.003\)。零势时
\[
 Q(v,0)=\frac{f(1-f)}{(Z+v)^2},\qquad
 R(v,0)=\frac{f(1-f)}{Z^2}
                   \left(\frac{Z+2fv}{Z+v}\right)^2 .
\]
故 \(Q(0.509,U)\ge0.24/(1.25+0.509)^2-0.003\)，足以推出 (2) 第二行。对 \(V=0.525,\ U=0\)，用下表逐段处理。

| \(f\) 的区间 | \(Z\) 的严格下界 |
|:--|---:|
| 0.40 至 0.41 | 1.127 |
| 0.41 至 0.42 | 1.131 |
| 0.42 至 0.43 | 1.135 |
| 0.43 至 0.44 | 1.140 |

表值由每段左端点的有理检验和 \(Z_f>0\) 得到。将 \(f(1-f)\) 取每段右端点，\(Z\) 取表值，得到 \(Q(0.525,0)\) 的上界，再加 \(0.003\) 即可验证 (2) 末行。对 (3)，用 \(2f<1\) 即有
\[
   \frac{0.24}{(1.25+0.525)^2}<R(v,0)<\frac{0.25}{1.12^2}.
\]

**最快分配能覆盖的上端。** 当每块 \(n\) 个位置且 \(nf\) 为整数时，上述区间中 \(n\ge5\)，这可检查前四个分母。设 \(\epsilon\) 是将 \(n\rho\) 个位置尽量均分给两个块时，每个块的查询比例对 \(\rho/2\) 的偏移绝对值，则 \(\epsilon\le1/(2n)\)，连续模型取零。由[最快步的占比公式](capacity-terminal-reverse.md)，真实模型在 \(K>2\rho\) 时的均分占比满足
\[
 \frac{\rho-\rho^2/2-2\epsilon^2}{\rho(1-\rho/K)}
 \ \ge\ 1-\frac{1.44}2-\frac1{2\cdot25\cdot1.4}>0.265 .
\]
所以只要占比不低于集中最快步的占比且不超过 \(0.26\)，均可用这两种最快分配的加权直和实现。这里的占比是去掉均匀层后块内质量所占的比例。式 (3) 控制极限上侧，未断言所有零势输出都满足下侧条件。

## 4. 有限步的全域比较

取 \(Z>u\ge0,\ v>0\)，令
\[
   \alpha=v/Z,\qquad b_0=u/v,\qquad
   w=\frac{4uv}{Z(Z+v-u)},\qquad H=\frac{1+f}2 .
\]
把[有限单步二次式](capacity-analytic-quadratic.md)的极小参数固定在 \(E\) 的极小点 \(c_E\)。令
\[
 \lambda=\frac{v-u c_E^2-uv(1-c_E)^2/Z}{(Z+v-u)c_E},\qquad r=w/\lambda .
\]
极限问题直接取 \(c_E=1\)。

**充分条件。** 若 \(0.99\le c_E\le1\) 且下列任一项成立，\(E\) 在连续分配和每张合法网格中均严格胜出，忽略排列和补零。
\[
 \begin{array}{lll}
   \alpha\le0.202,& b_0\le0.501&\text{（前缀）},\\
   \alpha\le0.47,& b_0\le0.20&\text{（末步）}.
 \end{array}
\]
由 (1)，这些范围留有严格余量，分别覆盖 \(\mathcal T\) 中 \(v>0\) 的部分与 \(\mathcal D\)。即使 \(v\) 趋于零，所用的无量纲范围也不缩小。

**证明。** 作为 \(c_E\) 的函数，\(\lambda\) 的导数为
\[
     -\frac{v(1-u/Z)/c_E^2+u(1+v/Z)}{Z+v-u}<0 .
\]
因此 \(0<\lambda(1)\le\lambda\le\alpha/[(1+\alpha)c_E]<1\)。上界直接用 \(c_E^2+\alpha(1-c_E)^2\ge\alpha/(1+\alpha)\)。由此
\[
     w=\frac{4b_0\alpha^2}{1+(1-b_0)\alpha}<0.14,\qquad
     0\le r\le\frac{4b_0\alpha}{1-b_0}<0.82 .
\]
两式代入每行上端点即可。故有
\[
       2(1-w/4)-r\rho>0.74,\qquad
       1-r(H+f)-wfH(1-r)>0.04 .
\]
后一式左侧在给定范围内对 \(r,w,f\) 都递减。这正是[集中判据](capacity-band-pure.md)式 (8) 所需的三条不等式。其证明在当前 \(f\) 区间仍然成立，因为 \(2\rho/3<1\) 且
\[
            1-2f/\rho-w(2\rho/3)^2/2>0.32 .
\]
因此固定 \(c_E\) 时严格补满预算、合并最小两正项、再比较两项积的两端可得 \(E\) 唯一最优。其他分配再对自身参数取极小只会降低其值。这里的严格余量用于归一化不等式，并未声称 \(E\) 与任意逼近它的连续分配间有统一正间隔。

**允许 \(c_E\) 趋零的情形。** 记 \(t=1/K,\ G=tZg,\ A=1+G,\ U_1=u/Z,\ W_1=v/Z\)。若
\[
      0<t\le0.01,\quad U_1\le0.025,\quad W_1 A\le0.025,\quad
                      u/v\le0.56 A^2 ,
\]
则同样有严格最大性。此时不要求 \(u/v<1\)。由[有限单步二次式](capacity-analytic-quadratic.md)式 (4)，\(E\) 只有一块不完全查询，因而该式中的 \(\sum_i b_i\le tU_1/(1-U_1)<0.03t\)。代入得
\[
               1\ge A c_E\ge\frac{1-3t}{1+0.03t}>0.96 .
\]
上界还可由该式的分子不超过 \(1-2t\rho+0.03t<1\) 得到。于是
\[
 \begin{aligned}
 \gamma&=1-(u/v)c_E^2-U_1(1-c_E)^2>0.4,\\
 \lambda&=\frac{W_1\gamma}{(1+W_1-U_1)c_E}\in(0,1),\qquad
 r=\frac{4U_1 c_E}{\gamma}<0.82,\qquad w<0.14 .
 \end{aligned}
\]
故可直接应用上面的证明。

## 5. 复算

在研究包所在目录使用 Python 3.9 或更新版本的标准库，保留断言。

~~~text
python -B verify_band_bridge_box.py
~~~

[本章核验程序](verify_band_bridge_box.py)导入[前章模块](verify_band_pure.py)的通用多项式运算和有理根区间函数，检验整个连续区间。程序仅核验本章所用界，不代替完整的有限链存在性和拼接论证。
