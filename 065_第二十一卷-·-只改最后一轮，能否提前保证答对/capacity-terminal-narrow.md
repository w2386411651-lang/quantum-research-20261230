# 每轮至多查一块时，末段能多转多少角度

2026 年 12 月 29 日。RuoyuLiu，依据[末段研究计划](plan-capacity-terminal.md)。本地理论研究稿，待独立复核。

## 1. 结果与整数轮数

沿用[有限并行模型](complete.md)。唯一标记，\(K\) 个等长块，每块有 \(n\) 个地址，每轮可并行使用至多 \(m\) 个标准位查询。目标是报告标记所在块，最坏输入成功率至少为固定的 \(A\in(0,1]\)。允许辅助空间、相干闲置及任意轮间控制。记 \(P_T\) 为最多 \(T\) 轮时的最优成功率，\(T_*\) 为最少达标轮数。令
\[
 \rho=m/n\in(0,1],\qquad
 h=1/\sqrt K,\quad \beta=2\arcsin\sqrt{\rho/K},\quad
 \lambda=\arcsin\sqrt A,\qquad t=(\lambda-T\beta)/h .
\]
固定 \(\rho\) 令 \(K\to\infty\)。允许 \((n,m)\) 取同一比例的任意整数放大倍数，甚至随 \(K\) 改变。用 \(n=\infty\) 记允许实数分配的[连续模型](wide-limit.md)。

**定理 1。** 第 2、4 节给出显式常数 \(B=B(n,m)\)、\(D=D(n,m)\)，连续模型对应 \(B(\infty,\rho),D=0\)。对任意固定有界的 \(t\) 范围，有
\[
 \arcsin\sqrt{P_T}
   =\min\left\{\frac\pi2,\ T\beta+hB+h^2D\cot\lambda+O(h^3)\right\}.
 \tag{1}
\]
余项对同一 \(\rho\) 的放大倍数一致。总有 \(\sqrt\rho\le B\le1\)。若 \(m\ge2\) 或 \(\rho=1\)，则 \(D=0\)。若 \(m=1<n\)，则 \(D\ge0\)，其值由第 4 节的有限个候选确定。要求零错误时 \(\cot\lambda=0\)。

特别地，给定任意 \(\varepsilon>0\)，充分大的 \(K\) 下，\(t\le B-\varepsilon\) 可达标，\(t\ge B+\varepsilon\) 不可达标。更精细地，置
\[
    S=\frac{\lambda-hB-h^2D\cot\lambda}{\beta}.
\]
存在只依赖 \(\rho,A\) 的常数 \(C\)，使得
\[
 \boxed{\quad \lceil S-Ch^2\rceil\le T_*\le\lceil S+Ch^2\rceil.\quad} \tag{2}
\]
因此以 \(q=2\sqrt\rho\) 记每轮全局角速度的首项系数，最少轮数的实阈值为
\[
 \frac{\lambda\sqrt K}{q}-\frac{B}{q}
        -h\left(\frac{\lambda\sqrt\rho}{12}+
                    \frac{D\cot\lambda}{q}\right)+O(h^2).
 \tag{3}
\]
这里实阈值的含义是 (2) 中的上取整夹逼。舍去余项后直接上取整可能在整数边界出错。第 3 节对多槽给出无需余项的精确角度，第 4 节给出单槽的精确判定途径。

证明中只需研究有界 \(t\)。[全局角界](capacity-many.md)给出 \(T_*\beta\ge\lambda-\arcsin h\)，全局集中查询在 \(G=\lceil(\pi/2-\beta/2)/\beta\rceil\) 轮已能保证答对，且在 \(T<G\) 的读出角至少为 \(T\beta+\beta/2\)，见第 3 节。故 \(T_*\) 与 \(\lambda/\beta\) 相差有界。由 (1) 在这个邻域逐侧比较即可得 (2)。式 (3) 使用 \(\beta=q h(1+\rho h^2/6+O(h^4))\)。增益 \(B\) 的上下界也由 (1) 在任一固定未饱和目标附近与上述全局角界、集中查询比较得到，因为 \(B\) 与目标无关。

## 2. 多槽时的显式增益

整块情形 \(\rho=1\) 时取 \(B=1\)。此时全局搜索就是块搜索，有限读出角为 \(\min\{\pi/2,T\beta+\arcsin h\}\)。以下设 \(0<\rho<1,\ m\ge2\)，也允许连续模型。写
\[
 \begin{gathered}
 \delta=2\arcsin\sqrt\rho,\qquad
 \ell=\left\lfloor\frac{\arccos(\sqrt{1-\rho}/2)}{\delta}+\frac12\right\rfloor,\qquad
 \phi=\ell\delta,\\
 b=2\sin\phi,\qquad c=|1-2\cos\phi|,\qquad z=\sqrt{\rho/(1-\rho)},\\
 w=1/n,\quad U=q\sqrt w,\quad R=q\sqrt{1-w}.
 \end{gathered}
\]
连续模型取 \(w=0\)。这里 \(0<\phi<\pi\)，故 \(b>0\)。定义
\[
 \boxed{\quad B=\min_{0\le s\le z}
 \left[\sqrt{(b-s)^2+c^2}+\sqrt{(R+s)^2+U^2}\right]-q(\ell+1).\quad} \tag{4}
\]
两个平方根的和是折线两段的长度。极小参数可直接写成
\[
 s_*=\max\left\{0,\ \min\left\{z,\frac{bU-cR}{U+c}\right\}\right\}.
 \tag{5}
\]
若 \(U=c=0\)，取 \(s_*=0\)。对 \(c,U>0\) 求导即可得 (5)，零坐标由连续性或单侧导数处理。在两个端点之间取极小值时，两段同向，和等于 \(\sqrt{(b+R)^2+(c+U)^2}\)。

**分母效应。** 令 \(w_*=c^2/(b^2+c^2)\)。若 \(w\le w_*\)，则 \(s_*=0\)，
\[
                       B=\sqrt{5-4\cos\phi}-q\ell .
 \tag{6}
\]
这就是连续模型的增益。若 \(w>w_*\)，则 \(s_*>0\)，增益严格较小，且在这段内随 \(w\) 严格递减。原因是 (4) 中的第二个平方根可写成
\[
                    \sqrt{q^2+2q s\sqrt{1-w}+s^2},
\]
对固定 \(s>0\) 随 \(w\) 严格递减。故只要 \(c\ne0\)，足够大的整数放大倍数在常数项上已经与连续模型相同。若 \(c=0\)，每次严格放大都能改善多槽增益，第 5 节给出具体例子。

## 3. 从精确公式到统一误差界

这里先讨论 \(m\ge2,\ 0<\rho<1\)。标记
\[
 \begin{gathered}
 k=K-1,\quad a=\sqrt{1-h^2},\quad
 \ell_K=\text{距 }\frac{\arccos\!\left(\frac{K-2}{2k}\sqrt{1-\rho}\right)}{\delta}
             \text{ 最近的整数，等距时取较小者}.
 \end{gathered}
\]
分式从上方向极限收敛。因此充分大时 \(\ell_K=\ell\)，即使极限恰在半整数处也应按第 2 节向上选取。以下取这样的 \(K\)，并写
\[
 \begin{gathered}
 A_0=1-2(1-\cos\phi)h^2,\qquad B_0=hb,\qquad
 C_0=(K-2-2k\cos\phi)/K,\quad c_K=|C_0|/a,\quad c_0=h c_K,\\
 j=m\bmod K,\qquad H_-=\frac{j(K-j)}{m(Kn-m)},\qquad
 H_*=\frac{c_K^2}{c_K^2+b^2},\\
 p=1-2\rho h^2,\qquad u=\sqrt{(1-p^2)H_-},\quad
 r=\sqrt{(1-p^2)(1-H_-)},\quad U_K=u/h,\quad R_K=r/h .
 \end{gathered}
\]
\(A_0\) 为系数，\(A\) 始终表示目标成功率。连续模型可取 \(H_-=0\)。

**有限增益。** 若 \(H_-\le H_*\)，令
\[
                   h\widehat B=\arccos(a A_0)-\ell\beta .
 \tag{7}
\]
否则取
\[
 \begin{gathered}
 M=\frac1{zh},\quad S_0=1+M^2,\quad
 F_0=MA_0+B_0,\quad G_0=MB_0-A_0,\qquad Q_0=\sqrt{G_0^2+S_0 c_0^2},\\
 J_0=Mp-r,\qquad P_0=p+Mr,\qquad D_0=\sqrt{P_0^2+S_0 u^2},\\
 d_0=\begin{cases}
 A_0p-c_0u-B_0r, &G_0u\le c_0P_0,\\
 (F_0J_0-Q_0D_0)/S_0,& G_0u>c_0P_0 ,
 \end{cases}\\
                  h\widehat B=\arccos(a d_0)-(\ell+1)\beta .
 \end{gathered} \tag{8}
\]
由[比例条件成立的公式](para-curve.md)和[其余情形的完整解](complete.md)，在 \(\ell<T<G\) 时，最优读出角为
\(\min\{\pi/2,T\beta+h\widehat B\}\)。

取集中分配全局转动，未截断的读出余弦为
\[
              \frac{a}{\cos(\beta/2)}\cos(T\beta+\beta/2).
\]
在 \(T<G\) 时它不超过 \(\cos(T\beta+\beta/2)\)。对 \(T=\ell+1\) 尤其如此，此时全局角上界还远未饱和，故 \(h\widehat B\ge\beta/2\)。这样 \(T\ge G\) 时上述读出角也给出正确的饱和值。对固定 \(A>0\)，充分大时 \(T_*\ge\ell+1\)，故有精确公式
\[
                  T_*=\left\lceil\frac{\lambda-h\widehat B}{\beta}\right\rceil .
 \tag{9}
\]
对有理目标，[有限程序](full_curve.py)通过符号比较处理根式，避免直接对近似角度取整。

连续模型中，若 \(\rho\) 有理，在同一比例的整数放大中可令 \(K\mid m\)，于是 \(H_-=0\)，由[连续极限](wide-limit.md)得 (7)。对一般实数 \(\rho\in(0,1)\)，固定充分大的 \(K\)，定义 \(\ell_K\) 的分式在该点严格避开半整数。用上下两侧的有理比例夹逼，按预算单调性与右端读出角的连续性，仍得 (7) 的读出角。这里先比较读出角，再对固定目标求轮数。

**三条分支的展开。** 有 \(c_K=c+O(h^2)\)，\(U_K^2+R_K^2=q^2(1-\rho h^2)\)。由 \(a^2(A_0^2+h^2 b^2+h^2c_K^2)=1\)，式 (7) 中 \(\arccos(aA_0)/h=\sqrt{b^2+c_K^2}+O(h^2)\)。在 (8) 第一支，
\[
 \frac{\arccos(a d_0)}h
     =\sqrt{(b+R_K)^2+(c_K+U_K)^2}+O(h^2).
\]
这是将 \(1-a d_0\) 展开到 \(h^2\) 并利用 \(b>0\) 得到。第二支由 \(a^2(F_0^2+Q_0^2)=S_0,\ J_0^2+D_0^2=S_0\) 及 \(F_0,J_0>0\)，有
\[
 \begin{aligned}
 \frac{\arccos(a d_0)}h
 &=\frac{\arcsin(a Q_0/\sqrt{S_0})+\arcsin(D_0/\sqrt{S_0})}{h}\\
 &=\sqrt{(b-A_0z)^2+c_K^2}+\sqrt{(R_K+p z)^2+U_K^2}+O(h^2).
 \end{aligned}
\]
替换 \(A_0,p\) 为 1 的误差为 \(O(h^2)\)，即使某一向量趋向零，也可直接用范数的三角不等式。

为处理接近切换点的网格，把 (4) 暂用 \(c_K,U_K,R_K\) 代替 \(c,U,R\)。式 (7) 的条件正是 \(bU_K\le c_KR_K\)，对应极小参数为零。其余情形中，(8) 第一支条件恰为
\[
 \frac{bU_K-c_KR_K}{U_K+c_K}
             \le z\,\frac{A_0 U_K+p c_K}{U_K+c_K}.
\]
右侧距 \(z\) 不超过 \(O(h^2)\)，与 \(U_K+c_K\) 多小无关。上面的三条展开因而正是这个暂时替换后的最小值加 \(O(h^2)\)。上端点移动 \(O(h^2)\) 最多改变两倍该距离的目标值。

最后，统一有 \(H_-=1/n+O_\rho(h^2)\)。在 \(m<K\) 时直接用 \(H_-=(K-m)/(n(K-\rho))\)，在 \(m\ge K\) 时 \(H_-\) 和 \(1/n\) 均为 \(O_\rho(h^2)\)。把 \(U_K,R_K\) 的共同尺度从 \(q\sqrt{1-\rho h^2}\) 换成 \(q\) 只需 \(O(h^2)\) 误差。把 \(H_-\) 换成 \(w\) 时，按第 2 节的第二个平方根整体估计。因为 \(0\le H_-,w\le\rho<1\)，该式对比例变量的一阶导数有界。这样即使 \(w\to0\) 也没有平方根引起的精度损失。由 \(\beta/h=q+O(h^2)\)，得到
\[
                \boxed{\qquad \widehat B=B+O_\rho(h^2).\qquad} \tag{10}
\]

## 4. 单槽的另一个常数项及下一阶

当 \(m=1<n\)，只能有 \(\rho=1/n\le1/2\)。在这个分母上，首轮的分散分配自由度消失，(4) 对单槽一般不成立。以下用[单槽精确解第 1 节](exact.md)的全局、过渡、块内三段结构。

写 \(\sigma=\sqrt\rho,\ \eta=\sqrt{1-\rho},\ z=\sigma/\eta\)。枚举
\[
 0\le j\le\left\lfloor\frac{\pi}{3\delta}\right\rfloor,\qquad
 b_j=2\sin(j\delta),\qquad c_j=2\cos(j\delta)-1\ge0 .
\]
对 \(1-4\rho\le x\le1\)，令 \(y=\sqrt{1-\eta^2 x^2}\)，取
\[
 \begin{gathered}
 L_j(x)=\sigma(1+x)+c_j y+b_j\eta x,\qquad
 x_j=\max\left\{1-4\rho,\ 
       \min\left\{1,\frac{b_j+z}{\eta\sqrt{(b_j+z)^2+c_j^2}}\right\}\right\},\\
 B_j=L_j(x_j)-2\sigma(j+1),\qquad
                       \boxed{\quad B=\max_j B_j .\quad} \tag{11}
 \end{gathered}
\]
这仅需有限个常数。\(x_j\) 由对 \(L_j\) 求极大值得到。次项为
\[
 D_j=\begin{cases}
 (b_j\sigma-c_j\eta)^2/2,&x_j=1,\\
 (b_{j+1}\sigma-c_{j+1}\eta)^2/2,&x_j=1-4\rho,\\
 \rho^2/[2(1-\rho)],&1-4\rho<x_j<1,
 \end{cases}\qquad
                 D=\max_{j:B_j=B}D_j . \tag{12}
\]
这里在第二支也按同一三角表达式定义 \(b_{j+1},c_{j+1}\)，允许 \(c_{j+1}<0\)。

**证明。** 对 \(T<G,\ t\) 有界，前稿保证存在最优方案，在 \(T-j-1\) 个全局步骤后作一次带参数 \(-1\le\kappa\le1\) 的过渡，再做 \(j\) 个块内步骤。纯全局接块内的情形可用 \(\kappa=1\) 表示最后一次全局步骤。前稿中 \(j\delta<\arccos((K-2)/(2K-2))\)，右端从上方趋向 \(\pi/3\)，故在充分大的 \(K\) 上，所有候选都落在 (11) 的有限范围内。

反过来，对该范围内任意 \(j,\kappa\)，过渡反射与块内旋转都能直接作为可行构造。置
\[
 \begin{gathered}
 \alpha=(T-j-1)\beta,\quad p=\cos\alpha,\qquad
 s_0=\frac{\sin\alpha}{\sqrt{Kn-1}},\qquad M=\sqrt{K(n-1)},\\
 g=\frac{2[p+(M^2+(K-1)\kappa)s_0]}{Kn},\\
 P=p-g,\qquad Y=\sqrt{s_0^2+g^2-2\kappa s_0g},\qquad R=M(g-s_0).
 \end{gathered}
\]
允许 \(R\) 以带符号坐标进入旋转。第一坐标 \(P\) 在 \(\kappa=1\) 时最小，仍有 \(P\ge\cos((T-j)\beta)>0\)。最终两个读出坐标之和保持 \(P+Y>0\)。因此按前稿的读出规则，下式为正时至少能实现其反余弦给出的角度，非正时可保证答对。
\[
 V_j(\kappa)=a\left[
      (1-2(1-\cos(j\delta))h^2)P+
      (1-2h^2-2(1-h^2)\cos(j\delta))Y
               -h b_j R\right].
\]
由于最优方案也在这组候选中，截断至 \(\pi/2\) 后的最大读出角就是实际最优值。

换元 \(x=1-2\rho(1-\kappa)\)。由 \(y\ge\sigma>0,\ \sin\alpha\to\sin\lambda>0\) 一致展开得到
\[
 \begin{aligned}
 g &=h\sigma(1+x)\sin\alpha+2\rho h^2\cos\alpha+O(h^3),\\
 Y &=h y\sin\alpha+
       h^2\frac{2\rho\sigma(1+x-\kappa)}y\cos\alpha+O(h^3),\\
 R &=\eta x\sin\alpha+2\sigma\eta h\cos\alpha+O(h^2).
 \end{aligned}
\]
从而
\[
 \begin{aligned}
 V_j(\kappa)
    &=\cos\alpha-h L_j(x)\sin\alpha-h^2 C_j(x)\cos\alpha+O(h^3),\\
 C_j(x)&=2\rho+2(1-\cos(j\delta))+\frac12+
       c_j\frac{2\rho\sigma(1+x-\kappa)}{y}+2b_j\sigma\eta .
 \end{aligned}
\]
先取反余弦，再用 \(\cot\alpha=\cot\lambda+O(h)\)，得到
\[
 \arccos V_j(\kappa)=T\beta+h[L_j(x)-2\sigma(j+1)]
        +h^2[C_j(x)-L_j(x)^2/2]\cot\lambda+O(h^3). \tag{13}
\]

当 \(c_j>0\)，有 \(L_j''(x)=-c_j\eta^2/y^3\le-c_j\eta^2<0\)。所以把 \(x_j\) 改为相距 \(d\) 的任意点，第一项损失至少为常数乘 \(h d^2\)，第二项至多增加常数乘 \(h^2d\)，合计最多改善 \(O(h^3)\)。若 \(c_j=0\)，则第一项斜率严格为正，同样成立。故 (13) 可在 \(x_j\) 处读取到二阶。两端点分别是全局一步与块内一步，对应剩下 \(j\) 或 \(j+1\) 个块内步骤的纯方案。由纯方案的末差公式得 (12) 前两项，也可直接代入。内点用
\[
 y=\frac{c_j}{\sqrt{(b_j+z)^2+c_j^2}},\qquad
 \eta x_j=\frac{b_j+z}{\sqrt{(b_j+z)^2+c_j^2}},
 \qquad b_j^2+c_j^2=5-4\cos(j\delta)
\]
化简 \(C_j(x_j)-L_j(x_j)^2/2\)，得到 (12) 的第三项。最后对有限个 \(j\) 求最大，因 \(\cot\lambda\ge0\)，得到 (1)。

若 \(T\ge G\) 且 \(t\) 有界，在极限中只需处理 \(\lambda=\pi/2\)。由 (11) 取 \(j=0,x=1\) 可得 \(B\ge\sigma\)。因 \(T\beta\ge\pi/2-\beta/2\) 且 \(\beta/2=h\sigma+O(h^3)\)，(1) 仍然成立。在整数边界处可用[单槽程序](exact.py)直接调用有理和根式比较，或用[统一曲线程序](full_curve.py)求出最少轮数。

## 5. 比例相同的网格可以相差一轮

取 \(\rho=1/4\)。由 (11)、(12)，\(n=4,m=1\) 时
\[
                  B=2/\sqrt3-1/2,\qquad D=1/24 .
\]
若 \(n=4m\ge8\)，则 \(\ell=1,\ b=\sqrt3,\ c=0,\ q=1,\ z=1/\sqrt3\)。由 (4) 得
\[
            \boxed{\qquad B(n,m)=
      \frac{2+\sqrt{4+2\sqrt3\sqrt{1-1/n}}}{\sqrt3}-2 .\qquad} \tag{14}
\]
它严格递增到 \(\sqrt3-1\)。例如 \(B(8,2)\) 在 \(0.7082309\) 与 \(0.7082310\) 之间，\(B(12,3)\) 在 \(0.7163903\) 与 \(0.7163904\) 之间。

下表列出有限程序的精确最少轮数。每一行只改变块长与槽数的共同尺度。

| 块数 \(K\) | 目标 \(A\) | 较小 \((n,m)\) | 较大 \((n,m)\) | 较小网格所需轮数 | 较大网格所需轮数 |
|---:|---:|---:|---:|---:|---:|
| 9 | 1 | \(4,1\) | \(8,2\) | 5 | 4 |
| 142 | 1 | \(8,2\) | \(12,3\) | 19 | 18 |
| 142 | 1 | \(8,2\) | \(16,4\) | 19 | 18 |
| 358 | 1 | \(12,3\) | \(16,4\) | 30 | 29 |
| 22 | \(1/2\) | \(4,1\) | \(8,2\) | 4 | 3 |
| 53 | \(1/2\) | \(8,2\) | \(12,3\) | 6 | 5 |
| 430 | \(3/4\) | \(8,2\) | \(12,3\) | 22 | 21 |

**定理 2。** 任取同一 \(\rho\) 的两组固定网格，增益为 \(B_1\le B_2\)，最少轮数分别为 \(T_1,T_2\)。设
\[
                (B_2-B_1)/q=d+\xi,\qquad d\in\mathbb Z,\quad0\le\xi<1 .
\]
在 \(2\le K\le X\) 中，\(T_1-T_2=d\) 的次数为 \((1-\xi)X+O(\sqrt X)\)，取 \(d+1\) 的次数为 \(\xi X+O(\sqrt X)\)。其余差值合计至多 \(O(\sqrt X)\) 次。

证明只需 (3)。写 \(a_1=\lambda/q>0,\ u=a_1\sqrt K-B_2/q\)。两个轮数分别是 \(u+d+\xi+O(K^{-1/2})\) 和 \(u+O(K^{-1/2})\) 上取整。对每个整数 \(j\)，在 \(j\le u<j+1\) 的区间内，只有距两条取整边界 \(O(1/j)\) 以内的点可能受误差影响。因 \(K=((u+B_2/q)/a_1)^2\)，这样的整数 \(K\) 每段只有 \(O(1)\) 个。其余点上，取差 \(d+1\) 的部分对应 \(\{u\}>1-\xi\)。每段内任何固定长度为 \(r\) 的子区间，按 \(K\) 计数都占整段的 \(r\) 倍加 \(O(1)\)，直接将两端平方相减即可。共有 \(O(\sqrt X)\) 段，最后一个不完整区间至多贡献 \(O(\sqrt X)\) 个整数，结论成立。

由此，对任意固定目标 \(A\in(0,1]\)，比较 \((8,2)\) 与 \((12,3)\)，后者少用一轮的自然密度在 \(0.008159\) 与 \(0.008160\) 之间。因常数差严格介于零和一之间，由 (2) 还知充分大时只可能相差零轮或一轮。这个差别在槽数与块长始终保持相同比例时仍然出现。

## 6. 可复核范围

运行 [verify_terminal_narrow.py](verify_terminal_narrow.py)，需要同目录的[精确有限曲线](full_curve.py)及其本地依赖，保留 Python 断言。七组有限轮数比较和 (14) 的示例区间均通过有理数或向外取整的平方根核验。另有 288 个收敛样本覆盖单槽、多槽比例成立、完整旋转和部分旋转。样本在精确门槛的前一轮检查角度展开，使用浮点数，作用是排查公式和符号错误。(1) 的统一余项及定理 2 的计数由上文证明给出。
