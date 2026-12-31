# 大块可查时的统一充分条件

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[研究计划](plan-unequal-access.md)、[两侧旋转](capacity-unequal-threshold.md)及[等分小侧的末两步](capacity-groups-crossover.md)。本地理论稿，待独立复核。

## 1. 报块的临界曲线

有一个长为 \(A\) 的大块和 \(K\ge2\) 个各长为 \(n\ge1\) 的小块，\(S=Kn\le A\)。承诺全局恰有一个标记，要求零错误地报出所在块。每轮用一次标准位查询，允许辅助系统、相干闲置和任意已知控制。记最少次数为 \(Q_*\)，并记
\[
 h=S^{-1/2},\quad p=\pi/2,\quad \beta=2\arcsin h,\quad
 T=\lceil p/\beta\rceil,\quad L=T\beta=p+\Delta,\quad
 \lambda=\frac{\arcsin(1/\sqrt A)}{\arcsin h},\quad
 \kappa=(K-1)h .
\]
合并全部小块后分清两侧的精确代价为 \(T\)。按标记在小侧的承诺定位，再核查一次候选地址，给出 \(Q_*\le T+1\)。这两个界见[两侧旋转](capacity-unequal-threshold.md)第 4 节。

令
\[
 \begin{aligned}
 E=E(\lambda)&=\frac{\pi(1-\lambda^2)}8+
                      \frac{1+\lambda^2}{8\lambda}\sin(\pi\lambda),\\
 f(x)&=5/2-4x+3x^2/2,\\
 \mathcal F(\lambda,\kappa)
    &=\min_{0\le x\le1}\{Ex^2+\kappa f(x)\}
      =\begin{cases}
      5\kappa/2-8\kappa^2/(2E+3\kappa),&\kappa\le2E,\\
      E,&\kappa\ge2E .
      \end{cases}
 \end{aligned}                                                        \tag{1}
\]
取极小点 \(x=\min(1,4\kappa/(2E+3\kappa))\)。两段在 \(\kappa=2E\) 一致。取 \(\lambda=0\) 的连续延拓即为大块禁查时的曲线，\(E(0)=\pi/4\)。

**定理。** 有绝对常数 \(C,S_0>0\)，当 \(S\ge S_0\) 时，
\[
       S\Delta>(1+Ch)\mathcal F(\lambda,\kappa)
               \quad\Longrightarrow\quad Q_*=T .                    \tag{2}
\]
若 \(\kappa\ge2E\)，条件可放宽为 \(S\Delta>(1+Ch^2)E\)，此时甚至可在同样次数下指出小侧的具体地址或报告大块。对于 \(A=S\)，所有 \(S\ge2\) 都有 \(Q_*=T\)，包括 \(\Delta=0\)。

常数对 \(A/S\) 一致。特别是 \(\lambda\to1\) 时，\(E\) 可能小到与 \(h^2\) 同阶。此时在绝对误差中丢失的精度，会直接影响能否区分整数。以下把相应余项中的 \(1-\lambda\) 提取出来。

## 2. 两个内积和精确收尾

记大、小侧各标记输入态的均值为 \(a,b\)，二者在同一个实平面内。大侧的地址差异方向是一组正则单纯形。小侧采用[等分构造](capacity-groups-crossover.md)第 2 节的块间、块内两个正交层，长度分别为 \(q,z\)，其中 \(q^2+z^2+\|b\|^2=1\)。各差异空间彼此正交且与均值平面正交。不同输出的输入态之间只有两种内积，分别为
\[
                 B=a\cdot b,\qquad D=\|b\|^2-q^2/(K-1).
\]
前者对应一大一小，后者对应不同小块。若暂时只用小侧的一组完整单纯形，不分块，则不同小地址的内积为 \(D=(S\|b\|^2-1)/(S-1)\)。

只需达到 \(B\le0,\ D-B\ge0\)。相干混入全闲置方案，原方案平方权重取 \(\alpha=1/(1-B)\)，两内积变成 \(0,\alpha(D-B)\)。另取一套只查小侧的 \(T\) 次判空方案，终点小侧均值为零，各小侧输入态为正则单纯形，故两内积为 \(0,-1/(S-1)\)，构造见[两侧旋转](capacity-unequal-threshold.md)第 4 节。再相干混入此方案，保留前一方案的平方权重
\[
                       \frac{1}{1+(S-1)\alpha(D-B)} .
\]
两内积同时精确为零。于是可以投影到互相正交的答案空间。各分支的查询可以放在相同的 \(T\) 个槽中。

若 \(\Delta>2h^2\)，仅查小侧，沿初始方向满角旋转 \(T\) 次。写 \(s=\sin\Delta\)，得 \(B=-s,\ D=(Ss^2-1)/(S-1)\)，且
\(D-B=(1+s)(Ss-1)/(S-1)>0\)，因为 \(s\ge2\Delta/\pi>1/S\)。以后只需考虑 \(0\le\Delta\le2h^2\)。

## 3. 提取随两侧长度差而消失的余项

先在小侧使用完整单纯形。把初始均值都置为 \(e=(1,0)\)，两侧单纯形的有符号系数 \(w,\zeta\) 初值均为零。写
\[
 F_\lambda(t)=\frac{\sin(\lambda p)}{\lambda}
      -(1-\lambda^2)\frac{\sin(\lambda(p-t))}{\lambda},
 \qquad \theta_i=\varepsilon F_\lambda((i-1/2)\beta).
\]
在 \(\lambda=0\) 处 \(F_0(t)=t\)。每轮取正交方向
\(u=(\cos\theta_i,\sin\theta_i)\)，\(v=(-\sin\theta_i,\cos\theta_i)\)，将
\((u\cdot b,\zeta)\) 旋转 \(\beta\)，将 \((v\cdot a,w)\) 旋转 \(\lambda\beta\)，其余均值分量不动。旋转矩阵第一行为 \((\cos\phi,-\sin\phi)\)。可将 \(u,v\) 分别映到小、大侧均匀查询方向，两个地址差异空间配上相应的相位响应方向，查询后翻转差异空间再撤销换基，具体见[两侧旋转](capacity-unequal-threshold.md)式 (11)。

参数 \(|\varepsilon|\le2h\) 时，基准方案的终点满足
\[
 \begin{aligned}
 b_y^{(0)}&=-\varepsilon+O\big(|\varepsilon|(\Delta+\beta^2+\varepsilon^2)\big),\\
 B^{(0)}&=-\sin\Delta+
       \varepsilon^2 E(\lambda)\big(1+O(\Delta+\beta^2+\varepsilon^2)\big).
 \end{aligned}                                                        \tag{3}
\]
第一式及第二式的二次主项在[两侧旋转](capacity-unequal-threshold.md)第 5 节已证。这里加强第二式的余项。

把 \(\beta,T,\varepsilon\) 固定，将 \(\lambda\) 视作独立实参数。先用连续方向 \(\theta(t)=\varepsilon F_\lambda(t)\) 的方程
\[
 b'=-\zeta u,\quad\zeta'=u\cdot b,\qquad
 a'=-\lambda w v,\quad w'=\lambda v\cdot a .
\]
在 \(0\le t\le\pi,\ |\varepsilon|\le1,\ 0\le\lambda\le1\) 上，系数与所需的所有固定阶偏导一致有界，可用
\(\sin(\lambda y)/\lambda=\int_0^y\cos(\lambda s)\,ds\) 消除表面奇点。将状态及其所有 \(\partial_\varepsilon^j\partial_\lambda^k\) 导数，\(0\le j\le4,\ 0\le k\le1\)，组成新的线性方程。每步冻结中点系数后，扩大的方程同样精确给出离散旋转及其各阶导数，因为参数微分与固定时刻取值可交换。若扩大后的系数矩阵为 \(M(t)\)，从 \(t\) 到 \(t+\beta\) 的连续转移和冻结中点的指数都等于
\[
 I+\beta M(t)+\beta^2(M'(t)+M(t)^2)/2+O(\beta^3).
\]
每步范数至多 \(\exp(C_1\beta)\)，所以全程的状态及上述导数有一致界，且连续与离散的对应差均为 \(O(\beta^2)\)。点乘的同阶导数也满足这些界。

令 \(c(\lambda)\) 为 \(B^{(0)}\) 在 \(\varepsilon=0\) 的二次项系数。连续解在 \(p\) 处的相应系数为 \(E(\lambda)\)。把连续终点改到 \(L\)，再换成离散旋转，由上述导数界得到
\[
                 |(c-E)'(\lambda)|=O(\Delta+\beta^2).
\]
在 \(\lambda=1\) 时，\(F_1\equiv1\)，两方向恒定，两边转角相等。此时
\[
 b^{(0)}=\cos L\,(e\cdot u)u+(e\cdot v)v,\qquad
 a=(e\cdot u)u+\cos L\,(e\cdot v)v .
\]
故 \(B^{(0)}=\cos L\) 对每个 \(\varepsilon\) 都成立，从而 \(c(1)=E(1)=0\)，且 \(\partial_\varepsilon^4 B^{(0)}\) 在此端点恒为零。对 \(\lambda\) 用中值定理得到
\[
 |c-E|=O((1-\lambda)(\Delta+\beta^2)),\qquad
 |\partial_\varepsilon^4 B^{(0)}|=O(1-\lambda).
\]
点乘关于 \(\varepsilon\) 为偶函数，常数项是 \(\cos L\)。结合 \(E(\lambda)\ge\pi(1-\lambda)/8\)，Taylor 展开即得式 (3)。

这也直接解决 \(A=S\) 的任意有限情形。取 \(\varepsilon=\arcsin h\)，有 \(\|b^{(0)}\|^2\ge h^2\) 和 \(B^{(0)}=\cos L\le0\)。第 2 节即给出完整的小侧地址定位。

在一般 \(\lambda\) 下选 \(\varepsilon=h(1+C_2h^2)\)。由式 (3)，先取充分大的绝对常数 \(C_2\)，再令 \(h\) 充分小，就有 \(|b_y^{(0)}|\ge h\)。又因 \(\sin\Delta=\Delta(1+O(h^4))\)，当 \(S\Delta>(1+Ch^2)E\) 时，取充分大的绝对常数 \(C\) 保证 \(B^{(0)}<0\)。这完成了 \(\kappa\ge2E\) 的证明。

## 4. 用小侧块内的自由度降低所需角度

余下 \(h\le\kappa\le2E\le\pi/2\)，最后一项利用 \(\sin(\pi\lambda)\le\pi\lambda\)。此时充分大的 \(S\) 保证 \(n\ge2\)。置
\[
 d=\sqrt{K-1}\,h,\quad c=\sqrt{1-K/S},\quad g=\sqrt{1-h^2},
 \qquad d^2=\kappa h .
\]
取任意 \(0\le x\le1,\ 0\le\eta\le2\)，令 \(\varepsilon=h\eta\)。前 \(T-2\) 步按第 3 节执行，此时小侧完整单纯形可以按块间和块内两层展开，系数为 \((q,z)=(d,c)\zeta/g\)。这是因为每个地址向量在均匀、块间、块内三层的长度为 \(h,d,c\)，去掉均匀分量再除以 \(g\) 即得到完整单纯形。

最后两步保留相同的 \(u,v\)，大侧照常转动。小侧分别取 \(\xi=[5-(2-x)^2]/4\) 和 \(\xi=1\)，作更新
\[
 \begin{aligned}
 R&=h\,u\cdot b+d\xi q+cz,\qquad b'=b-2hR u,\\
 q'&=\sqrt{(\xi q-2dR)^2+(1-\xi^2)q^2},\qquad z'=|z-2cR|.
 \end{aligned}                                                        \tag{4}
\]
将小侧块间层的响应位设为 \(\xi|-\rangle+\sqrt{1-\xi^2}|+\rangle\)，其余小侧层配 \(|-\rangle\)。查询后，每层在两个响应方向上的系数对全部标记地址相同，可用已知控制重新压成一个非负长度。小侧标记时，大侧查询扇区不变。大侧标记时，未变化的小侧均匀分量与这些差异层正交。因此该操作与大侧的转动可在同一次查询中并行于正交扇区。取 \(\xi=1\) 时，在末段 \(\zeta\) 保持正值，式 (4) 与基准完全一致。

以下给出对所有参数一致的估计。用上标 \(0\) 表示基准。由第 3 节旋转的参数导数界与奇偶性，在 \(T-2,T-1,T\) 三个时刻有
\[
 b^{(0)}=O(h),\qquad \zeta^{(0)}=1+O(h^2),\qquad
 a=(1+O(h^2),O(h)),\qquad u=(1+O(h^2),O(h)).
\]
这里 \(\varepsilon=0\) 时第 \(i\) 个边界为 \(b^{(0)}=e\cos(i\beta)\)、\(\zeta^{(0)}=\sin(i\beta)\)。两次基准的 \(R^{(0)}\) 均为 \(1+O(h^2)\)。

记 \(m=2-x\)。倒数第二步共用输入，故
\[
 R-R^{(0)}=-(1-\xi)d^2(1+O(h^2)),\qquad b'-b'^{(0)}=O(hd^2).
\]
由 \(q/d=1+O(h^2)\) 与 \(R=1+O(h)\)，得 \((q'/d)^2=5-4\xi+O(h)=m^2+O(h)\)，从而 \(q'/d=m+O(h)\)。两方案的总平方长度均为一，且 \(z'+z'^{(0)}=2+O(h)\)，所以
\[
 z'-z'^{(0)}=-\tfrac12(m^2-1)d^2+O(hd^2).
\]
把这两个差代入最后一步，有
\[
 R'-R'^{(0)}
     =\big[(m-1)-(m^2-1)/2\big]d^2+O(hd^2)
     =-\tfrac12(1-x)^2d^2+O(hd^2),\qquad
 q_T/d=|q'/d-2R'|=x+O(h).
\]
最后一步的绝对值估计对 \(x\) 接近零也成立。由于两步的 \(a_T\cdot u=1+O(h^2)\)，点乘增量为
\[
 B-B^{(0)}=hd^2[2(1-\xi)+(1-x)^2]+O(h^2d^2)
           =hd^2f(x)+O(h^2d^2).
\]
结合式 (3)、\(h\le\kappa\) 与 \(\Delta\le2h^2\)，得到
\[
 \begin{aligned}
 B&=-\Delta+h^2\big[E\eta^2+\kappa f(x)+O(h\kappa)\big],\\
 b_{T,y}&=-h\eta+O(h^3),\qquad q_T/d=x+O(h).
 \end{aligned}                                                        \tag{5}
\]
第二行中的 \(b_{T,y}\) 使用了两次均值改变量的第二坐标均为 \(O(h^2d^2)\)。

现在选 \(x=4\kappa/(2E+3\kappa)\) 并取 \(\eta=x+Mh\)。选充分大的绝对常数 \(M\)，再取充分小的 \(h\)，既能保证 \(\eta\le2\)，又有 \(|b_{T,y}|/h>q_T/d\)，故 \(D>0\)。同时 \(Ex\le2\kappa\)，所以
\[
                    E(\eta^2-x^2)=O(h\kappa) .
\]
式 (1) 给出 \(\mathcal F(\lambda,\kappa)\ge\kappa/2\)。于是式 (2) 的假设保证式 (5) 中 \(B<0\)。由第 2 节精确收尾，定理得证。

## 5. 同一对旋转参数验证 143 种等分

取
\[
 S=98\,301\,600,\qquad A=147\,452\,400=3S/2,\qquad T=7787 .
\]
对所有整除 \(S\) 且 \(2\le K\le3700\) 的 143 个块数，采用同一对参数。令
\[
 \kappa_* =3699h,\qquad x_*=\frac{4\kappa_*}{2E+3\kappa_*},\qquad
 \varepsilon=h(x_*+2h),\qquad
 \xi=\frac{5-(2-x_*)^2}{4}.
\]
只需要计算一次完整单纯形前缀和大侧轨迹。将小侧在 \(T-2\) 时刻的 \(\zeta\) 按每个 \(K\) 分解，逐一应用式 (4) 即可。[区间核验](verify_access_upper.py)使用 224 位 Arb 实球运算，对每个 \(K\) 严格得到
\[
                 -B>5.89\times10^{-12},\qquad D>3.62\times10^{-12}.
\]
两个最小值都在 \(K=3700,\ n=26568\) 处。故这些等分都恰需 \(7787\) 次。

其中 \(1332\le K\le3700\) 的 39 个例子还具有两个严格比较。第一，若禁止查询大块，由[等分下界](capacity-groups-refine.md)知恰需 \(7788\) 次。第二，即使允许查询大块，若要求小侧报出具体地址，由[两侧旋转](capacity-unequal-threshold.md)式 (2) 及区间核验
\[
                       E-S(\Delta+E\Delta^2)>0.0077
\]
也恰需 \(7788\) 次。省去的一次查询同时利用了大块可查和只需报告小块这两个条件。这里逐个核验了列出的约数，不使用关于一般等分数目的单调性假设。

复核运行 Python 3.11 以上和 python-flint 0.9.0，保留断言。

~~~text
python -B verify_access_upper.py
~~~
