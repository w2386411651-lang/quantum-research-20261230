# 从半正定曲线到精确单槽查询的定量逼近

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[宏观块计划](plan-unequal-continuum.md)和[单步矩阵三角计划](plan-unequal-continuum-triangle.md)。本地理论稿，待独立复核。

## 1. 有限界

数据库有 \(N=\sum_{i=1}^K n_i\) 个地址，分成 \(K\ge2\) 个非空块。全局恰有一个标记，须保证报告正确的块。允许任意工作空间、相干控制、闲置和中途测量。最坏情形所需的最少标准位查询次数记为 \(Q\)，每次一个查询槽。置
\[
 h=N^{-1/2},\quad p_i=n_i/N,\quad c_i=2/\sqrt{p_i},\quad
 \beta_i=2\arcsin(1/\sqrt{n_i}),\quad
 \tau_i=\tan(\beta_i/2)=1/\sqrt{n_i-1}.
\]
以下有限上界设 \(n_{\min}=\min_i n_i\ge1024\)。记
\[
 c=\max_i c_i,\qquad \mu=ch=2/\sqrt{n_{\min}},\qquad
 \eta=\mu^{4/5},\qquad w=\eta/c,\qquad d=(1-\eta)h .
\]
此时 \(\eta<1/8\)，\(\mu^2=\eta^{5/2}\)，\(h\le w\)。

**连续问题。** \(B\) 为绝对连续的实对称 \(K\) 阶矩阵函数，\(X\) 为可测实矩阵函数，区间为 \([0,T]\)。起点 \(B(0)=\mathbf1\mathbf1^*\)，终点 \(B(T)\) 为对角矩阵。几乎处处要求
\[
 B'=X+X^*,\qquad
 \begin{pmatrix} B&X\\X^*&D\end{pmatrix}\succeq0,\qquad
 D=\operatorname{diag}\big(c_i^2(1-B_{ii})\big).
                                                                    \tag{1}
\]
复数版本取实部即归入本式。记可行时长的下确界为 \(V(p)\)。

**定理。** 对任意可行时长 \(T\)，都有
\[
 \boxed{\quad
 Q\le 1+\sum_{i=1}^K\left\lceil\frac{\arcsin\eta}{\beta_i}\right\rceil
             +\left\lceil\frac{T+w}{d}\right\rceil .
 \quad}                                                             \tag{2}
\]
这是从曲线沿时间网格构造的精确算法。各网格点的均值 Gram 矩阵会略作修改，最后一个矩阵严格对角。允许原曲线处处奇异，允许均值长度触及零或一，无须假设最优曲线光滑或存在。

特别地，令 \(\Lambda=\max_i\beta_i/(c_i h)\)，则
\[
 \boxed{\quad
 \frac{V(p)}{\Lambda}\le hQ\le
 \frac{V(p)+w}{1-\eta}
    +\frac{\arcsin\eta}{2}\sum_i\sqrt{p_i}+(K+2)h .
 \quad}                                                             \tag{3}
\]
固定 \(K\) 且 \(p_i\) 一致远离零时，得到
\[
              Q=\sqrt N\, V(p)+O(N^{1/10}).                         \tag{4}
\]
式 (4) 取实际占比 \(p_i=n_i/N\)。若仅知道比例趋于正向量 \(p^0\)，用 \(V(p^0)\) 代换的额外误差见第 6 节。

证明中有三处关键处理。首先只提升每个小区间的两个端点，不要求从秩一初态解出非奇异的全程坐标。然后对平方剩余量作短区间平均，其梯形误差中的一次项与剩余量的平方根成正比。最后用同一个可准备的对角修正，保证每一轮都满足完整的联合 Gram 条件。

## 2. 一步的充分条件

每个块的标记输入态取工作均值 \(b_i\)，记 \(B=(\langle b_i,b_j\rangle)\)，\(y_i=\sqrt{1-B_{ii}}\)。可保持块内置换对称的输入态 Gram。具体地，块内各态写成 \(b_i\) 加上长度为 \(y_i\) 的正则单纯形顶点向量，顶点和为零，单纯形空间与全部均值及其他块的单纯形空间正交。这样的完整 Gram 仅由 \(B\) 决定。具有相同 Gram 的两族状态可由输入无关的等距变换连接，增加工作维数后可扩成酉变换。

设 \(e_i\) 是工作空间中可任选的两两正交单位方向。一次查询可同时实现
\[
 b_i^{+}=b_i+\big[(\cos\beta_i-1)\langle e_i,b_i\rangle
                                +\sin\beta_i\,x_i\big]e_i,\qquad
                        |x_i|\le y_i.                              \tag{5}
\]
也可只对部分块使用式 (5)，其余块的均值不变。为核对实现，把 \(e_i\) 映到第 \(i\) 块地址的均匀查询方向，响应位置于负号态。各均值的其余正交方向放进闲置空间。块 \(i\) 的第 \(a\) 个标记态在该块查询空间中另放分量
\[
             -x_i\,
       \frac{|a\rangle-e_i/\sqrt{n_i}}{\sqrt{1-1/n_i}},
\]
这里 \(e_i\) 已表示均匀查询方向。剩下的单纯形分量长 \(\sqrt{y_i^2-x_i^2}\)，也可放在独立闲置空间。未激活的块把单纯形全部闲置。标记恰在 \(a\) 时，查询仅反射 \(|a\rangle\) 分量。反射后的均匀分量给出式 (5)，其余块内零和方向仍是同一单纯形的标量倍数。未标记块的查询方向不变，完整 Gram 仍具所需形式。

给定两个候选均值 Gram 矩阵 \(B^-,B^+\)，令 \(y_i^\pm=\sqrt{1-B^\pm_{ii}}\)，取
\[
 q_i=\tau_i(y_i^-+y_i^+)>0,\qquad D_q=\operatorname{diag}(q_i^2).
\]
如果存在 \(Z\) 使
\[
 \begin{pmatrix}
     (B^-+B^+)/2-D_q/4&Z\\ Z^*&D_q
 \end{pmatrix}\succeq0,\qquad Z+Z^*=B^+-B^- ,                        \tag{6}
\]
则一步可行。事实上将该矩阵写成两组列向量 \(U,F\) 的 Gram，\(U\mp F/2\) 分别具有所需的两端 Gram，差向量 \(F_i=q_i e_i\) 两两正交。初始均值在 \(e_i\) 上的投影为
\[
       \frac{(y_i^-)^2-(y_i^+)^2-q_i^2}{2q_i}.
\]
代入式 (5) 取 \(x_i=y_i^-\)，用 \(q_i=\tau_i(y_i^-+y_i^+)\) 得到的增量恰为 \(q_i e_i\)。所以只须对每一对相邻的 Gram 找到式 (6) 的证书，可以每轮重新选择坐标。

## 3. 连续曲线的两点提升

由式 (1)，\(B\succeq0\) 且 \(0\le B_{ii}\le1\)。正半定性给出 \(|X_{ij}|\le c_j\)。令 \(y_i=\sqrt{1-B_{ii}}\)。由于 \(|(y_i^2)'|\le2c_i y_i\)，每个 \(y_i\) 的 Lipschitz 常数至多 \(c_i\)。可先对 \(\sqrt{y_i^2+\varepsilon}\) 求导，再一致取极限。

**两点引理。** 任一长为 \(d\) 的区间 \([t,t+d]\) 上，存在两个矩阵 \(V_-,V_+\)，其列 Gram 分别为 \(B(t),B(t+d)\)，且
\[
        Y=V_+-V_-,\qquad
        Y^*Y\preceq d\int_t^{t+d}D(s)\,ds .                         \tag{7}
\]
为避免起点和中途的秩退化，令 \(B_\varepsilon=B+\varepsilon I\)。在区间内解线性方程
\[
   V_\varepsilon'=V_\varepsilon B_\varepsilon^{-1}X,\qquad
   V_\varepsilon(t)=B_\varepsilon(t)^{1/2}.
\]
系数有界可测。由 \(V_\varepsilon^*V_\varepsilon\) 与 \(B_\varepsilon\) 满足相同的线性矩阵方程及初值，二者恒等。式 (1) 的 Schur 补给出
\[
          (V_\varepsilon')^* V_\varepsilon'
                       =X^* B_\varepsilon^{-1} X\preceq D .
\]
对任意列组合的增量使用积分柯西不等式，两端矩阵取共同收敛子列即可得到式 (7)。这里无需求逆原来可能奇异的 \(B\)。

## 4. 平滑与区间平均

在 \([0,T]\) 外按两端常值延拓 \(B\)，取 \(X=0\)。把 \(B,X\) 都换成长为 \(w\) 的向后平均
\[
       \widehat B(t)=\frac1w\int_{t-w}^t B(s)\,ds,\qquad
       \widehat X(t)=\frac1w\int_{t-w}^t X(s)\,ds .
\]
因为式 (1) 是仿射矩阵不等式，平均后仍满足该式，时间零处仍为全一矩阵，时间 \(T+w\) 及以后仍为原来的对角终点。写
\[
       f_i(t)=1-\widehat B_{ii}(t)=\frac1w\int_{t-w}^t y_i(s)^2\,ds,
       \qquad u_i(t)=\sqrt{f_i(t)}.
\]
由第 3 节的结论，\(u_i\) 的 Lipschitz 常数也是至多 \(c_i\)。在任一网格段 \([t,t+d]\)，记 \(u_i^-=u_i(t),\ u_i^+=u_i(t+d)\)，\(m_i=(u_i^-+u_i^+)/2\)。有
\[
 \boxed{\quad
 \frac1d\int_t^{t+d} f_i(s)\,ds
       \le m_i^2+\frac{\mu^2}{3\eta}m_i+\frac34\mu^2 .
 \quad}                                                             \tag{8}
\]
证明如下。\(f_i'\) 为 Lipschitz 函数，且几乎处处
\[
 |f_i''(s)|
 \le \frac{2c_i}{w}\big(y_i(s)+y_i(s-w)\big)
 \le \frac{4c_i}{w}\big(u_i(s)+c_i w\big).
\]
最后一步利用窗口中 \(y_i\) 的最小值不超过均方根。网格段内 \(u_i(s)\le m_i+c_i d/2\)，且 \(d\le w\)，所以
\[
 \|f_i''\|_\infty\le 4c_i m_i/w+6c_i^2
\]
在该段成立。区间平均与两端算术平均之差的绝对值至多 \(d^2\|f_i''\|_\infty/12\)，由两次分部积分得到，核为 \((s-t)(t+d-s)/(2d)\)。两端 \(f_i\) 的算术平均为 \(m_i^2+(u_i^+-u_i^-)^2/4\)。用 \(c_i d\le\mu,\ c_i d^2/w\le\mu^2/\eta\) 即得式 (8)。

## 5. 对角修正及每步的证书

令 \(a=1-\eta^2\)，并定义
\[
 R_i(t)=\sqrt{\eta^2+a u_i(t)^2},\qquad
 \widetilde B(t)=a\widehat B(t)+
                \operatorname{diag}\big(2\tau_i^2 R_i(t)^2\big).
                                                                    \tag{9}
\]
因为 \(2\tau_i^2\le 2/(n_{\min}-1)\le\eta\)，\(\widetilde B\) 半正定且其对角元小于一。新剩余量为 \(\widetilde y_i=\sqrt{1-2\tau_i^2}\,R_i\)，处处为正。

在 \([t,t+d]\) 对平均后的曲线使用式 (7)，记
\[
 \begin{aligned}
 W&=(V_-+V_+)/2,\qquad Y=V_+-V_-,\qquad R_i^-=R_i(t),\quad R_i^+=R_i(t+d),\\
 q_i&=\tau_i\sqrt{1-2\tau_i^2}(R_i^-+R_i^+),\qquad
 D_q=\operatorname{diag}(q_i^2).
 \end{aligned}
\]
先证明
\[
           D_q-aY^*Y\succeq
                  \operatorname{diag}\big(4\tau_i^2(R_i^+-R_i^-)^2\big).
                                                                    \tag{10}
\]
函数 \(u\mapsto\sqrt{\eta^2+a u^2}\) 凸且 Lipschitz 常数至多一，所以
\[
  (R_i^-+R_i^+)^2/4\ge \eta^2+a m_i^2,\qquad
  |R_i^+-R_i^-|\le c_i d\le\mu .
\]
又 \(c_i d\le2(1-\eta)\tau_i\)。由式 (7)、(8)，只需验证下列标量不等式，它已除以 \(4\tau_i^2\)，
\[
  a(1-\eta)^2\left(m_i^2+\frac{\mu^2}{3\eta}m_i+\frac34\mu^2\right)
                +\mu^2
       \le (1-2\tau_i^2)(\eta^2+a m_i^2).
\]
事实上 \(\mu^2=\eta^{5/2}\)，故
\[
 \frac{\mu^2}{3\eta}m_i
           =\frac{\eta^{3/2}}3m_i\le\frac\eta2 m_i^2+\frac{\eta^2}{18}.
\]
用 \((1-\eta)^2(1+\eta/2)\le1-\eta\) 和
\(1/18+(7/4)\sqrt\eta<1-\eta\)（\(0<\eta<1/8\)），以及 \(2\tau_i^2\le\eta\)，得式 (10)。

现在取 \(B^-=\widetilde B(t),\ B^+=\widetilde B(t+d)\)，令
\[
        Z=aW^*Y+
          \operatorname{diag}\big(\tau_i^2[(R_i^+)^2-(R_i^-)^2]\big).
\]
直接展开有 \(Z+Z^*=B^+-B^-\)。从式 (6) 的矩阵减去半正定矩阵 \(a[W,Y]^*[W,Y]\)，左上块为
\[
 \frac a4 Y^*Y+\operatorname{diag}
          \left(\tau_i^2[(R_i^-)^2+(R_i^+)^2]-q_i^2/4\right)
 \succeq \operatorname{diag}
          \left(\frac{\tau_i^2}2[(R_i^-)^2+(R_i^+)^2]\right),
\]
因为 \((R_i^-+R_i^+)^2\le2[(R_i^-)^2+(R_i^+)^2]\)。右下块由式 (10) 控制。余下交叉块为对角矩阵，对角元平方至多
\[
  \tau_i^4(R_i^+-R_i^-)^2\,2[(R_i^-)^2+(R_i^+)^2] .
\]
这恰为两个对角下界的对应乘积。逐个 \(2\times2\) 矩阵判定半正定即可证明式 (6)。因此在修正后的目标序列中，每一段都可由一次查询精确连接。

**准备起点。** 初始均值全为同一单位向量 \(e\)。对每块分别沿 \(e\) 方向用式 (5)，将均值从 \(e\) 减至 \(\sqrt a\,e\)，其他块保持不变。记 \(\theta=\arcsin\eta\)，有 \(\beta_i\le\theta\)，因为 \(\sin\beta_i\le c_i h\le\mu\le\eta\) 且 \(\beta_i\le\pi/2\)。每次取 \(x_i=-y_i\) 可将均值系数从 \(\cos\phi\) 变为 \(\cos(\phi+\beta_i)\)。最后一步若只需转一部分角度，系数可取遍 \([\cos(\phi+\beta_i),\cos(\phi-\beta_i)]\)，此时 \(\phi\ge\beta_i\)，故包含所需值。若第一步就到达目标，则直接取满角。该过程共用 \(\sum_i\lceil\theta/\beta_i\rceil\) 次。

此时各块剩余长度均为 \(\eta\)。再用一次查询，取与 \(e\) 正交且相互正交的 \(K\) 个新方向，给第 \(i\) 个均值添加长度 \(\sqrt2\tau_i\eta\) 的分量。式 (5) 允许这样做，因为
\(\sin\beta_i=2\tau_i/(1+\tau_i^2)\ge\sqrt2\tau_i\)。所得 Gram 正是式 (9) 的 \(\widetilde B(0)\)。

从这个起点起走 \(\lceil(T+w)/d\rceil\) 步，末点 \(\widehat B\) 已等于原曲线的对角终点，式 (9) 的修正也严格对角。由第 2 节保持的块内单纯形结构，异块的任何两个输入态都正交，可无误报块。式 (2) 得证。

## 6. 反向比较与占比变化

为完整起见，式 (3) 的下界也可直接得到。任意算法纯化并补足闲置，在无标记参考演化的随动坐标中，取每个块各标记输入的算术平均 \(b_i\)。在第 \(i\) 块的标记位置上加入均匀标签并按 \(1/\sqrt{n_i}\) 归一，标签零和部分的平方长度为 \(1-\|b_i\|^2\)。在某次查询中，令 \(P_i\) 为查询第 \(i\) 块且响应为负号的工作扇区投影。各 \(P_i\) 两两正交。在此扇区的每个具体查询地址上，均匀标签经一次反射与原向量的夹角都是 \(\beta_i\)。由[两侧插值的分解](capacity-unequal-threshold.md)，该步存在 \(P_i v_i=v_i\) 且 \(\|v_i\|^2\le1-\|b_i\|^2\)，使下式给出步前到步后的连续均值，
\[
 b_i(s)=(I-P_i)b_i+\cos(\beta_i s)P_i b_i+\sin(\beta_i s)v_i,
                  \qquad 0\le s\le1 .
\]
这里 \(v_i\) 直接收集标签在反射平面中正交于均匀方向的分量。两项旋转保持平方和，故
\(\|\partial_s b_i(s)\|^2\le\beta_i^2(1-\|b_i(s)\|^2)\)。各导数属于两两正交扇区。把这一段用时定为 \(\Lambda h\)，令 \(B=b^*b,\ X=b^*\dot b\)，其中 \(b\) 的列为各均值。联合 Gram 下方的导数 Gram 已为对角阵，逐项增大到式 (1) 的 \(D\) 即得可行性。初态和精确报块的末态满足式 (1) 的边界条件。因此 \(V(p)\le Q\Lambda h\)。

式 (2) 用 \(\lceil x\rceil\le x+1,\ \beta_i\ge c_i h\)，再对可行 \(T\) 取下确界，给出式 (3) 的上界。连续问题总有
\[
        V(p)\le\frac\pi4\sum_i\sqrt{p_i}.
\]
事实上可让每个均值依次沿同一个固定单位向量由系数一降至零，第 \(i\) 段系数为 \(\cos(c_i t)\)，其他均值保持不变，这给出满足式 (1) 的曲线。因 \(\Lambda=1+O(1/n_{\min})\)，在固定 \(K\)、占比有正下界时式 (3) 得 \(hQ=V(p)+O(h^{4/5})\)，即式 (4)。

最后，对两个严格正的占比向量 \(p,q\)，时间伸缩给出
\[
        V(q)\ \le\ \max_i\sqrt{q_i/p_i}\ V(p).
\]
将式 (1) 中时间拉长这一倍，交叉块除以该倍数，下方块先除以其平方再增大到新占比对应的对角矩阵即可。互换 \(p,q\) 可得反向比较。因此对 \(p\to p^0>0\) 在固定 \(K\) 下有
\[
 Q=\sqrt N\,V(p^0)+O_{p^0}
       \left(N^{1/10}+\sqrt N\,\|p-p^0\|_\infty\right).
\]
仅有比例收敛而没有收敛速率时，仍可断言 \(Q/\sqrt N\to V(p^0)\)。

## 7. 两段同时旋转的起点准备

下面给出块数也增长时的改进。先独立证明一个起点构造。设 \(0<\varepsilon_i<1\)，希望从公共单位向量 \(e\) 将各均值同时变成 \(a_i e\)，其中 \(a_i=\sqrt{1-\varepsilon_i^2}\)。令
\[
 M=\left\lceil\sqrt{\sum_i n_i\varepsilon_i^2}\right\rceil,\qquad
 n_{\min}\ge4M^2 .
\]
**仅需 \(2M\) 次即可精确实现。** 这里两段各自只有一个查询槽。

记 \(\theta_i=M\beta_i,\ t_i=1-\cos\theta_i\)。由 \(\beta_i\le\pi/\sqrt{n_i}\)，有 \(0<\theta_i\le\pi/2\)。取
\[
       \omega_i=\frac{1-a_i}{2t_i},\qquad \delta_i=\sqrt{\omega_i}\,t_i.
\]
在 \(0\le\theta\le\pi/2\) 有 \(1-\cos\theta\ge4\theta^2/\pi^2\)，这是 \(\sin(\theta/2)\) 在 \([0,\pi/4]\) 上的弦下界。因此
\[
 \sum_i\omega_i\le
      \frac{\pi^2}{32M^2}\sum_i n_i\varepsilon_i^2\le\pi^2/32<1 .
\]
可选两两正交的单位方向 \(e_i\) 使 \(\langle e_i,e\rangle=\sqrt{\omega_i}\)。

连续 \(M\) 次使用式 (5) 的同一组方向，可以把 \(\beta_i\) 换成 \(M\beta_i\)，且启动时任意 \(|x_i|\le y_i\) 仍可用。事实上将投影系数 \(s_i\) 和选出的单纯形系数 \(x_i\) 作平面旋转
\[
     (s_i,x_i)\longmapsto
     (s_i\cos\beta_i+x_i\sin\beta_i,-s_i\sin\beta_i+x_i\cos\beta_i).
\]
每轮更新后 \(y_i^2-x_i^2\) 恒定非负，因此下一轮总能选择更新后的 \(x_i\)。

首段取 \(x_i=0\)，沿 \(e_i\) 旋转 \(M\) 次。此时
\[
             b_i=e-\delta_i e_i,\qquad y_i=\sqrt{\omega_i}\sin\theta_i .
\]
第二段的查询方向取 \(f_i=e_i-2\sqrt{\omega_i}\,e\)。这是将所有 \(e_i\) 关于同一个超平面反射，故仍是正交单位组。所需位移恰好等于 \(\delta_i f_i\)，因为
\[
                b_i+\delta_i f_i=(1-2\sqrt{\omega_i}\delta_i)e=a_i e .
\]
初始投影为 \(\langle f_i,b_i\rangle=-\sqrt{\omega_i}-\delta_i(1-2\omega_i)\)。故只须在第二段开始时选择
\[
              x_i=-\frac{t_i\delta_i(1-2\omega_i)}{\sin\theta_i}.
\]
由 \(t_i^2\le\sin^2\theta_i\) 和 \(|1-2\omega_i|\le1\) 有 \(|x_i|\le y_i\)。代入角度 \(\theta_i\) 的式 (5) 即准确实现所需位移。两段之后所有均值共线，不留下额外的秩一误差。

## 8. 非统一缩放的有限版本

以下 \(w_0\ge1\) 用查询次数作单位，另取 \(0<\sigma\le1/4\)，置
\[
 H=\sqrt{4+\frac1{\sigma w_0^2}},\quad
 \mu_i=c_i h,\quad \varepsilon_i=H\mu_i,\quad
 M=\lceil 2H\sqrt K\rceil .
\]
若 \(n_{\min}\ge4M^2\)，则 \(\varepsilon_i<1\)，且任意可行时长 \(T\) 给出
\[
 \boxed{\qquad
           Q\le 2M+1+
              \left\lceil\frac{T/h+w_0}{1-\sigma}\right\rceil .
 \qquad}                                                            \tag{11}
\]
此处沿用第 4、5 节的构造，把窗口长换成 \(w_0h\)，网格步长换成 \((1-\sigma)h\)。记
\[
 A_0=\operatorname{diag}(a_i),\qquad
 a_i=\sqrt{1-\varepsilon_i^2},\quad
 R_i=\sqrt{\varepsilon_i^2+a_i^2u_i^2},\quad
 \widetilde B=A_0\widehat B A_0+\operatorname{diag}(2\tau_i^2 R_i^2).
\]
第 7 节给出所需的共线初态，再一次按第 5 节末尾添加独立正交分量 \(\sqrt2\tau_i\varepsilon_i\)，得到 \(\widetilde B(0)\)。

式 (8) 的右端变为 \(m_i^2+\mu_i m_i/(3w_0)+3\mu_i^2/4\)。式 (10) 中 \(aY^*Y\) 换为 \(A_0Y^*Y A_0\)，所需标量界变为
\[
 a_i^2(1-\sigma)^2
       \left(m_i^2+\frac{\mu_i m_i}{3w_0}+\frac34\mu_i^2\right)+\mu_i^2
       \le (1-2\tau_i^2)(\varepsilon_i^2+a_i^2m_i^2).
\]
用 \(\mu_i m_i/(3w_0)\le\sigma m_i^2+\mu_i^2/(36\sigma w_0^2)\) 及 \((1-\sigma)^2(1+\sigma)\le1\)，左端至多
\(a_i^2m_i^2+(7/4+1/(36\sigma w_0^2))\mu_i^2\)。由 \(2\tau_i^2\le\mu_i^2\) 和 \(\varepsilon_i^2+a_i^2m_i^2\le1\)，右端至少为
\(a_i^2m_i^2+(3+1/(\sigma w_0^2))\mu_i^2\)。因此式 (10) 仍成立。取 \(Z\) 时把 \(aW^*Y\) 换成 \(A_0W^*Y A_0\)，从式 (6) 减去 \([WA_0,YA_0]^*[WA_0,YA_0]\)，其余逐项判定完全相同。式 (11) 得证。

例如写 \(U=T/h\ge1\)。取
\(w_0=(KU)^{1/5},\ \sigma=\min(1/4,w_0/U)\)，
则 \(M=O(\sqrt K+(KU)^{1/5})\)。只要满足本节的最短块条件，式 (11) 给出
\[
              Q\le U+O\big(\sqrt K+(KU)^{1/5}\big).
\]
特别地，若 \(K\le C\sqrt N,\ n_{\min}\ge C'\sqrt N,\ U=O(\sqrt N)\)，取 \(w_0=N^{1/4}\)、\(\sigma=N^{-1/2}\)，则 \(H=\sqrt5\)。当 \(C'>80 C\) 且 \(N\) 充分大，最短块条件自动成立，附加查询次数为 \(O(N^{1/4})\)。这里没有把未满足最短块条件的分拆直接纳入式 (11)。
