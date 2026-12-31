# 最大块不超过总长的 \(1/k\) 时，何时达到等分的连续最优值

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[角度计划](plan-unequal-angle.md)、[多块补充计划](plan-unequal-angle-many.md)及[投影比较](capacity-access-transfer.md)。本地理论研究稿，待独立复核。

## 1. 等号只能怎样出现

在总长 \(N=\sum_i n_i\) 的分拆中，记 \(p_i=n_i/N>0\)，块数为 \(m\)。考虑恰有一个标记、每轮一次标准位查询、必须准确报告所在块的部分搜索。记[连续最优时间](capacity-continuum-lower.md)为 \(V(n)\)，它满足 \(V(n)=\sqrt N\,V(p)\)。对整数分拆，\(V(n)\) 也是将各长度同时放大 \(L\) 倍时最少查询次数除以 \(\sqrt L\) 的极限。以下的 \(V_k\) 表示总长为一的 \(k\) 等分的连续值。

**定理一。** 设整数 \(k\ge3\)。若每个 \(p_i\le1/k\)，则
\[
 \boxed{\quad V(p)\ \ge\ V_k,\qquad
        V(p)=V_k\ \Longleftrightarrow\
             m=k,\quad p_1=\cdots=p_k=1/k .\quad}                   \tag{1}
\]
因此哪怕有 \(k-1\) 个块恰好达到 \(1/k\)，只把最后一块拆成两个正长度的块，也必然严格增加首项。这与 \(k=2\) 的行为不同。此时只要有一个块恰好占一半，即使另一半任意细分仍有 \(V(p)=V_2\)，严格不过半时才有正间隙，见[两半的严格下界](capacity-three-major.md)及[跨半数的有限比较](capacity-three-half.md)。

为给出可计算的界，对实数 \(R\ge2\) 定义
\[
 \mathcal V(R)=\frac\pi4
   -\frac12\arcsin\sqrt{\frac{3R-4}{R(R-1)}}
   +\frac{1}{2\sqrt R}\arccos\frac{R-2}{2(R-1)} .                  \tag{2}
\]
它严格递增，整数点上 \(\mathcal V(k)=V_k\)。等分首项的公式是已知结果，见[第三十卷文献对照](capacity-three-references.md)中 Moenius 定理 3.1 及 Senge 的等价写法。本文直接从连续矩阵条件推出式 (2)，以便保留取等的必要条件。

**定理二。** 若整数 \(k\ge2\) 且 \(p_*=\max_i p_i<1/k\)，令
\[
 \delta=\frac{k}{\binom m2}
             \min\left\{1,\left(\frac{1-kp_*}{kp_*}\right)^2\right\},
 \qquad R_0=1+\frac{k-1}{1-\delta}.
\]
则 \(0<\delta<1\)，并有
\[
             V(p)\ \ge\ \mathcal V(R_0)>\mathcal V(k).              \tag{3}
\]
若存在正整数 \(n_i\) 代表这些比例，用[虚拟等分问题](capacity-access-transfer.md)的记号还有有限步结论 \(Q(n)\ge D(R_0)\)。这不要求 \(k\mid N\)。严格的连续间隙不表示每个具体整数总长都要多查一次。

先证明共同的曲线下界，再处理等号和显式间隙。

## 2. 保留两个长度和没有用掉的质量

记 \(e=(\sqrt{p_i})_{i=1}^m,\ P_0=ee^\top\)。给定任意实数 \(R\ge2\)，假定已有实对称矩阵 \(H\) 满足
\[
          P_0\preceq H\preceq I,\qquad H_{ii}=Rp_i.                 \tag{4}
\]
特别有 \(He=e\)。置 \(F=H-P_0\)，此时 \(Fe=0,\ F_{ii}=(R-1)p_i\)。对于整数 \(R=k\) 及 \(p_*\le1/k\)，[投影构造第 5 节](capacity-access-transfer.md)的块指标矩阵 \(J\) 即可作为 \(H\)，构造也在第 5 节重述。暂不要求 \(F\) 是投影。

由[连续矩阵条件式 (1)](capacity-continuum-lower.md)，取总长为一的可行曲线 \(B(t)\)，初值全一，末值对角。几乎处处由正半定分块矩阵可取两组实向量 \(b_i,v_i\)，满足
\[
 B_{ij}=\langle b_i,b_j\rangle,\quad
 \dot B_{ij}=\langle b_i,v_j\rangle+\langle v_i,b_j\rangle,\quad
 \langle v_i,v_j\rangle=\mathbf1_{i=j}\frac4{p_i}(1-B_{ii}).
\]
这里可以令速度向量具有完整的指定 Gram 矩阵，即使实际导数很小。只在每个给定时刻分解 Gram，无需这些向量随时间可微。令矩阵 \(W,Y\) 的第 \(i\) 列分别为 \(\sqrt{p_i}b_i,\sqrt{p_i}v_i\)。以 \(\|\cdot\|_{\rm F}\) 记矩阵各分量平方和的平方根，定义
\[
 \begin{split}
  x&=\|We\|,\qquad y=\frac{\|W\sqrt F\|_{\rm F}}{\sqrt{R-1}},\\
  D&=\|W\|_{\rm F}^2=\sum_i p_iB_{ii},\qquad U=1-D,\\
  D-x^2-(R-1)y^2&=\|W\sqrt{I-H}\|_{\rm F}^2\ge0 .                  \tag{5}
 \end{split}
\]
这些量只由 \(B\) 决定。在起点 \(x=1,y=0\)。终点 \(W^\top W\) 对角，利用 \(F_{ii}=(R-1)p_i\) 得 \(y=x\)。又
\[
 \|Ye\|^2=4U,\qquad \|Y\sqrt F\|_{\rm F}^2=4(R-1)U,
\]
因为 \(Y^\top Y=4\operatorname{diag}(1-B_{ii})\)。对 \(x^2\) 及 \((R-1)y^2\) 求导，得到各自向量与相应速度向量内积的两倍。于是
\[
       |\dot x|,\ |\dot y|\ \le\ 2\sqrt U
                     \ \le\ 2\sqrt{1-x^2-(R-1)y^2}.               \tag{6}
\]
严格地说，先对 \(\sqrt{x^2+\epsilon},\sqrt{y^2+\epsilon}\) 使用柯西不等式、积分，再令 \(\epsilon\downarrow0\) 得两个长度均绝对连续且满足式 (6)。

## 3. 两个长度的最短时间及取等路径

沿曲线记
\[
 s(t)=\int_0^t 2\sqrt{U(r)}\,dr,\qquad L=s(T).
\]
由式 (6)，两长度的变化都不超过 \(s\) 的增量，故 \(L\ge1/2\)。若 \(L\ge1\)，由 \(x\ge1-s\) 在 \(s\le1\) 上积分得
\[
 T\ge\int_0^1\frac{ds}{2\sqrt{1-(1-s)^2}}=\frac\pi4 .
\]
这严格大于后面得到的最小值。若 \(1/2\le L<1\)，令 \(c=1-L\)。由末端 \(y(T)=x(T)\ge c\)，全程有
\[
       x(t)\ge1-s(t),\qquad y(t)\ge(s(t)-1+2c)_+.
\]
特别地，\(0<c\le\min(1/2,1/\sqrt R)\)。用式 (5) 控制 \(U\)，再以 \(s\) 积分，得到
\[
 \begin{split}
 T&\ge f_R(c)\\
 &:=\frac12\arccos(2c)
       +\int_0^c\frac{dy}
       {2\sqrt{1-(2c-y)^2-(R-1)y^2}}.                              \tag{7}
 \end{split}
\]
换元只需 \(s\) 绝对连续且非降。右端根号内在相应开区间严格为正，两端即使为零也是可积的平方根奇点。可先截断被积函数再取单调极限。式 (7) 也定义 \(f_R(0)=\pi/4\)。

**等分时可以取到。** 在 \(R=k\) 个等长块上取单位正则单纯形 \(u_i\)，异址内积为 \(-1/(k-1)\)，再取正交于它们的单位向量 \(u_0\)。沿折线
\[
       x=1-s,\qquad y=(s-1+2c)_+,\qquad 0\le s\le1-c,
\]
按 \(\dot s=2\sqrt{1-x^2-(k-1)y^2}\) 前进，即取式 (7) 的累计积分作时间并求逆。用
\[
                       b_i=xu_0+\sqrt{k-1}\,y u_i
\]
的 Gram 作 \(B\)。终点异址内积 \(x^2-y^2=0\)。对任意实系数 \(a_i\)，
\[
 \left\|\sum_i a_i\dot b_i\right\|^2
  =\dot x^2\left(\sum_i a_i\right)^2+
      \dot y^2\left(k\sum_i a_i^2-\left(\sum_i a_i\right)^2\right)
  \le4k\left(1-x^2-(k-1)y^2\right)\sum_i a_i^2 .
\]
这正是可行的速度 Gram 上界，补正交分量即可达到指定速度矩阵。故 \(V_k=\min_c f_k(c)\)。

**显式极小值。** 置 \(A=R-4(R-1)c^2>0\)。将积分的二次式配方得
\[
 f_R(c)=\frac12\arccos(2c)+
 \frac1{2\sqrt R}
  \left(\arcsin\frac{(R-2)c}{\sqrt A}
            +\arcsin\frac{2c}{\sqrt A}\right).
\]
在区间内部
\[
 f'_R(c)=\frac1A
       \left[\frac{R-2}{2\sqrt{1-Rc^2}}
                     -(R-1)\sqrt{1-4c^2}\right].
\]
若 \(R=2\)，最小点为 \(c=1/2\)。若 \(R>2\)，方括号从负值严格增加至正值，唯一零点为
\[
                c_R=\frac12\sqrt{\frac{3R-4}{R(R-1)}}.
\]
它严格小于 \(1/2\) 和 \(1/\sqrt R\)。在该点，两反正弦角之和的余弦为
\[
 \frac{R\sqrt{(1-Rc_R^2)(1-4c_R^2)}-2(R-2)c_R^2}{A}
                              =\frac{R-2}{2(R-1)}.
\]
两角之和落在 \([0,\pi]\)，所以最小值是式 (2)，\(R=2\) 直接代入亦同。它严格小于 \(f_R(0)=\pi/4\)。若 \(R_2>R_1\ge2\)，把 \(c_{R_2}>0\) 代入式 (7)，在正长度积分区间内增大 \(R\) 严格增大被积函数。故
\(\mathcal V(R_2)=f_{R_2}(c_{R_2})>f_{R_1}(c_{R_2})\ge\mathcal V(R_1)\)。

**取等的必要条件。** 若 \(R>2,\ T=\mathcal V(R)\)，必有 \(L=1-c_R\)。对 \(s\in[0,L]\) 记
\[
  U_*(s)=1-(1-s)^2-(R-1)(s-1+2c_R)_+^2 .
\]
它在 \(0<s\le L\) 严格为正。由 \(0\le U(t)\le U_*(s(t))\) 及
\[
 T=f_R(c_R)=\int_{\{s(t)>0\}}\frac{\sqrt{U(t)}}{\sqrt{U_*(s(t))}}\,dt
\]
可知没有正时长停在起点，而且 \(U(t)=U_*(s(t))\) 几乎处处成立。由连续性，全程
\[
        x=1-s,\quad y=(s-1+2c_R)_+,\quad
                         D=x^2+(R-1)y^2.                           \tag{8}
\]
特别在末段 \(y>0\) 时，\(d=x+y=2c_R<1\) 且 \(U>0\)，几乎处处有
\(\dot x=-2\sqrt U,\ \dot y=2\sqrt U\)。这个严格的 \(d<1\) 是下一节区分两个块和更多块的关键。

## 4. 为什么只拆最后一个块也不能取等

事实上，任意 \(R>2\) 只要存在式 (4) 的 \(H\)，就有 \(V(p)\ge\mathcal V(R)\)，而等号强制所有 \(p_i=1/R\)。下界已证。若等号成立，取一条最短路径，其存在性见[连续最优值第 1 节](capacity-continuum-lower.md)。由式 (8) 和终点对角性，
\[
   0=\|W(T)\sqrt{I-H}\|_{\rm F}^2
       =\sum_i p_i(1-Rp_i)B_{ii}(T).                               \tag{9}
\]
所有项非负，故每个 \(p_i<1/R\) 的块都满足 \(B_{ii}(T)=0\)。

对 \(p_i=1/R\) 的块，单凭式 (9) 得不到要求。我们证明它在末段始终满足
\[
                         B_{ii}=D .                                \tag{10}
\]
固定一个末段中式 (6) 允许求导并满足上述取等条件的时刻。记 \(u=We/x\)，为单位向量。由两次柯西不等式同时取等，
\[
          Ye=-2\sqrt U\,u,\qquad
          Y\sqrt F=\frac{2\sqrt U}{y}\,W\sqrt F.                   \tag{11}
\]
设 \(e_i\) 为第 \(i\) 个坐标轴。由 \(I-H\succeq0,\ H_{ii}=1\) 可知 \(He_i=e_i\)。因此 \(e_i-\sqrt{p_i}e\) 是 \(F\) 及其平方根的特征值一向量。将式 (11) 作用在此向量上并除以 \(\sqrt{p_i}\)，得
\[
          b_i=d u+\frac{y}{2\sqrt U}v_i,\qquad d=x+y .
\]
又 \(Ye=\sum_j p_jv_j\)，各 \(v_j\) 两两正交，所以
\[
     \langle u,v_i\rangle=-\frac{2(1-B_{ii})}{\sqrt U},
     \qquad \|v_i\|^2=4R(1-B_{ii}).
\]
代入 \(b_i\) 的范数公式，
\[
 B_{ii}=d^2+(Ry^2-2dy)\frac{1-B_{ii}}{U}
       =d^2+(D-d^2)\frac{1-B_{ii}}{1-D}.
\]
整理为 \((1-d^2)(B_{ii}-D)=0\)。因 \(d<1\)，得到式 (10)，再由连续性延伸到终点。

最后 \(D(T)=R c_R^2>0\)。结合式 (9)、(10)，有
\[
          D(T)=\sum_i p_i B_{ii}(T)
                    =D(T)\sum_{\{i:p_i=1/R\}}p_i.
\]
这迫使每个块都恰好占 \(1/R\)，当然也迫使 \(R\) 为整数。反过来，等分可以按第 3 节取得最小值。不等长的等号排除由此完成。\(R=2\) 时 \(d=1\)，恰是上述推理不再强制式 (10) 的地方。

## 5. 构造比较矩阵并给出严格的数值余量

取 \(w_i=kp_i\)，此时 \(0<w_i\le1,\ \sum_iw_i=k\)。按[前卷的投影构造](capacity-access-transfer.md)，存在实正交投影 \(P\) 的对角元为 \(w_i\)。具体做法是选两个非整数项，若和为 \(s\)，暂以 \((s,0)\) 或 \((1,s-1)\) 替换，使两项都在 \([0,1]\) 内。递归减少非整数项，最终用对角投影。逆向恢复时，暂换后有一项对角为零或一，该行投影的所有非对角元都为零。因此只需一次平面旋转将两个对角元分配回原值。

令
\[
                      J_{ij}=\frac{P_{ij}^2}{\sqrt{w_iw_j}}.
\]
这是张量向量 \((Pe_i)\otimes(Pe_i)/\sqrt{w_i}\) 的 Gram，故半正定。由投影恒等式 \(Je=e\)，且 \(J\) 与非负、行和为一的矩阵 \((P_{ij}^2/w_i)\) 相似，故全部特征值不超过一。又 \(J_{ii}=kp_i\)，于是 \(H=J\) 满足式 (4) 中的 \(R=k\)。第 4 节现在给出定理一。

**所有块都严格较小时。** 每一对 \(i,j\) 都可以指定为递归中的第一对。最后一步恢复这两个对角元时，二阶主子阵的行列式不变，故
\[
 P_{ij}^2=w_iw_j-\max(0,w_i+w_j-1)
         =\min\{w_iw_j,(1-w_i)(1-w_j)\}.
\]
分别按所有 \(\binom m2\) 对作一次构造，将得到的 \(J\) 取等权平均，记为 \(\bar J\)。每个非对角位置都有一份指定这一对的贡献，其他贡献都非负。因此对 \(i\ne j\)，
\[
 \bar J_{ij}\ge\frac{\sqrt{w_iw_j}}{\binom m2}
  \min\left\{1,\frac{(1-w_i)(1-w_j)}{w_iw_j}\right\}
                  \ge\delta\sqrt{p_i p_j}.
\]
其中 \(\delta\) 就是定理二的常数。因 \(m\ge k+1,\ k\ge2\)，有 \(0<\delta<1\)。对角上同样有 \(\bar J_{ii}\ge\delta p_i\)。故
\[
                  H_*=\frac{\bar J-\delta P_0}{1-\delta}
\]
逐项非负，\(H_*e=e\)。在 \(e^\perp\) 上由 \(\bar J\) 的正半定性得 \(H_*\succeq0\)，再如前用非负矩阵的行和控制得 \(H_*\preceq I\)。对角元为
\((k-\delta)p_i/(1-\delta)=R_0p_i\)，所以满足式 (4)。应用式 (2)、(7) 及严格单调性，得到式 (3)。

若要得到有限步界，把 \(H_*\) 放在各块单位均匀向量所成的正交基上，并在其余方向置零。同块内每个元素均为 \(R_0p_i/n_i=R_0/N\)。[虚拟等分第 4 节](capacity-access-transfer.md)的条件于是全部满足，得 \(Q(n)\ge D(R_0)\)。定理二得证。

## 6. 不取极限的整数次数界

对任意满足式 (4) 的实数 \(R\ge2\)，若各块长度为正整数，则有
\[
 \boxed{\quad Q(n)\ge D(R)\ \ge\
    \left\lceil\frac{\sqrt R\,\mathcal V(R)}{\arcsin\sqrt{R/N}}\right\rceil .
       \quad}                                                       \tag{12}
\]
整数等分的右端已有 Senge 的有限界，见[第三十卷文献对照第 4 节](capacity-three-references.md)。这里允许非整数的 \(R\)，直接从虚拟等分的反射计算单步时间。

第一步是上节末尾的矩阵提升。由式 (4)，\(R=\operatorname{tr}H\le m\le N\)。令 \(\theta=2\arcsin\sqrt{R/N}\)。在[虚拟等分第 2 节](capacity-access-transfer.md)中，记录三列的长度，前两列分别记为 \(x,\sqrt{R-1}\,y\)，第三列的平方长度为 \(1-x^2-(R-1)y^2\)。将每个活跃坐标的前两列分量沿
\[
                     d=(1,\sqrt{R-1})/\sqrt R
\]
分解，记平行分量为 \(a\)，第三列分量为 \(z\)。一次查询沿
\((\sin(\theta/2)d,\cos(\theta/2))\) 反射，所以前两列中垂直于 \(d\) 的分量不变，平行分量变为 \(a\cos\theta-z\sin\theta\)。

用 \(a\cos\lambda-z\sin\lambda,\ 0\le\lambda\le\theta\) 插值，闲置坐标不动。将所有活跃坐标的平行分量导数平方相加，不超过 \(1-x^2-(R-1)y^2\)，因为每个坐标的插值及其导数的平方和恒为 \(|a|^2+|z|^2\)。这里的 \(x,y\) 取当前插值长度，复坐标按模平方计算。按 \(t=\lambda/(2\sqrt R)\) 计时，两长度的导数绝对值都不超过 \(2\sqrt{1-x^2-(R-1)y^2}\)。前两列长度在每一步的两端连续衔接，第三列只用到平方长度，无需衔接其符号。若 \(R=N\)，第三列本来消失，只需在插值中令 \(z=0\)，仍得同一结论。

初点和终点仍满足 \(x=1,y=0\) 和 \(x=y\)。按第 3 节积分，其中 \(U=1-x^2-(R-1)y^2\)，总时间至少为 \(\mathcal V(R)\)。每一步耗时 \(\theta/(2\sqrt R)\)，故得式 (12)。即使 \(\mathcal V(R)\) 严格递增，式 (12) 的右端也另含一个随 \(R\) 变化的因子。比较不同可用参数时可分别计算，再取最强下界。
