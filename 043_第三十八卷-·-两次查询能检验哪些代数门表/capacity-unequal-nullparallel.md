# 空输入或单标记的并行定位判据

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[并行定位计划](plan-unequal-nullparallel.md)。本地理论稿，待独立复核。

## 1. 全部正整数参数

\(S\) 个地址上可能全空，也可能恰有一个标记。要求精确报告空，或报出标记的具体地址。每轮至多 \(m\) 个并行标准位查询。记最小轮数为 \(Q_m(S)\)，允许任意工作空间和轮间控制。若以一个禁止查询的大块表示空输入，这恰是[临界系数](capacity-unequal-threshold.md)模型的受限情形。

**定理。** 当 \(S<2m\) 时 \(Q_m(S)=1\)，当 \(S=2m\) 时 \(Q_m(S)=2\)。其余情形令
\[
   h=S^{-1/2},\qquad H=\sqrt{m/S},\qquad
   \beta=2\arcsin H,\qquad T=\lceil\pi/(2\beta)\rceil .
\]
若 \(2m<S\le3m\)，则 \(Q_m(S)=T=2\)。若 \(S>3m\)，在 \(0<d_*<\pi/(4T)\) 内唯一求解
\[
      \sqrt{\frac{(S-m)(S-1)}m}\,\sin d_*=\cos(2Td_*).
\]
定义 \(\gamma(d)=2\arccos(\sqrt{1-H^2}\cos d)\)。则
\[
 \boxed{\quad Q_m(S)=
 \begin{cases}
 T,&\cos(T\gamma(d_*))+h\sin(2Td_*)\le0,\\
 T+1,&\cos(T\gamma(d_*))+h\sin(2Td_*)>0 .
 \end{cases}\quad}                                                  \tag{1}
\]
这里的两种比例不能互换。每步最高转速取决于 \(H\)，最终态的正交性要求均值长度恰为 \(h\)。

## 2. 一轮和高并行比例的端点

一轮时按查询扇区的初始平方权重取随机变号集合，记其大小为 \(D\le m\)。每个地址在该集合中的符号为正负一。要让空输入和各个单标记输入的态两两正交，等价于各符号均值为零且不同符号的乘积均值为零。必要条件为
\[
             \mathbb E D=S/2,\qquad \mathbb E D^2=S(S+1)/4 .
\]
反过来，只需先选 \(D\)，再在该大小的所有子集上均匀叠加，由对称性即可达到要求。这里的分布用相干权重实现。

由 \(D^2\le mD\) 必须 \(m\ge(S+1)/2\)。若 \(S=2k+1\)，以概率 \(S/(S+1)\) 取 \(D=k+1\)，否则取零。若 \(S=2k\)，以概率 \(1/2\) 取 \(k\)，以概率 \(k/(2(k+1))\) 取 \(k+1\)，其余取零。两者均满足矩条件。当 \(S=2m\) 时两轮查完即可。

若 \(S>2m\)，[均值角度界](capacity-unequal-threshold.md)已证明至少需 \(T\) 轮，且 \(T+1\) 轮足够。在 \(2m<S\le3m\) 时，\(T=2\)，并且
\[
             -\cos(2\beta)=1-2(1-2m/S)^2\ge7/9>h .
\]
按临界系数第 5 节的混合方法，满角查询、零均值方案和全闲置就能达到所需正交性。

## 3. 允许所有并行策略的下界

以下 \(S>3m\)。沿用[单槽判据](capacity-unequal-locate.md)的均值 \(u_i\)、空输入方向 \(N\)、垂直方向 \(Y\) 和 \(w_i=N\cos(2id)+Y\sin(2id)\)。在当前的扇区中若有 \(j\le m\) 个地址变号，令自伴算子 \(C\) 在该扇区取值 \(1-2j/S\)。于是
\[
          u_{i+1}=C u_i+\sqrt{I-C^2}\,v,\qquad \|u_i\|^2+\|v\|^2\le1 .
\]
这是临界系数第 2 节的均值分解。由于 \(0\le I-C\le 2H^2 I\)，用和向量与差向量极化得到
\[
       w_i\cdot Cw_{i+1}\ge \cos(2d)-2H^2\cos^2d=\cos\gamma(d).
\]
因此任意正数 \(a,b\) 均满足
\[
 a w_i\cdot u_i-b w_{i+1}\cdot u_{i+1}\le
                  \sqrt{a^2+b^2-2ab\cos\gamma(d)} .
\]
直接将均值分解代入，对 \(u_i,v\) 作一次柯西估计即可。首步 \(u_0=N\)，故 \(w_1\cdot u_1\ge\cos\gamma\)。与单槽判据式 (5)、(6) 相同的权重 \(1/\sin(i\gamma)\) 给出 \(w_T\cdot u_T\ge\cos(T\gamma)\)。

在 \(0\le d\le\pi/(4T)\) 内，\(T\gamma<\pi\) 由单槽判据第 2 节的估计得出，那里只需把角度定义中的 \(h\) 替为 \(H<1/\sqrt3\)。若定位成功，必有 \(N\perp u_T,\ \|u_T\|=h\)。取 \(Y=-u_T/h\)，即得式 (1) 取第一行的必要性。

## 4. 构造与等号

在 \(S\) 个地址上均匀叠加全部 \(m\) 元子集，查询该分支。用[两平面实现](capacity-unequal-threshold.md)式 (11) 的小侧旋转，另一个方向闲置。每个查询方向仍取角 \((2i+1)d\)，其中 \(i=0,\ldots,T-1\)。从而单槽公式 (8)、(9) 继续成立，其中
\[
   \mu=\gamma/2,\qquad z=\sqrt{1-H^2}\sin d/\sin\mu,\qquad
   s=H/\sin\mu,\qquad \tau=2Td,\qquad \theta=T\gamma(d).
\]
均值沿空输入的分量为
\(p(d)=\cos\tau\cos\theta+z\sin\tau\sin\theta\)。
由定义 \(z/s=\cos\tau/\sqrt{S-1}\) 在 \(d_*\) 处成立，故
\(z=\cos\tau/\sqrt{S-\sin^2\tau}\)。因此 \(p(d_*)\le0\) 与式 (1) 第一行等价。

又 \(p(\pi/(4T))>0\)。取 \(d_1\ge d_*\) 使 \(p(d_1)=0\)，此时
\[
 \frac{\|u_T\|}{s\sin\theta}
   =\frac{z}{s\cos\tau}
   =\sqrt{\frac{S-m}{m}}\frac{\sin d_1}{\cos(2Td_1)}
   \ge\frac1{\sqrt{S-1}} .
\]
分母 \(s\sin\theta\) 是单纯形分量的长度。因此 \(\|u_T\|^2\ge 1/S\)。与 \(T\) 轮零均值判空构造相干混合，即得精确定位。上述推导允许等号。判定时可令 \(X=\sin d_*\)，将 \(\cos(2Td_*)\) 写为切比雪夫多项式，平方后保留指定区间与正号约束。又 \(\cos\gamma=2(1-H^2)(1-X^2)-1\)，故等号可由实代数数的符号判定处理。

## 5. 有限交叉复核

[核验程序](verify_unequal_nullparallel.py)逐一覆盖 \(1\le S\le10000\)。下表中额外一轮指相对仅判空的最小轮数，含 \(S=2m\)。

| \(m\) | 地址规模个数 | 须额外一轮 |
|---:|---:|---:|
| 1 | 10000 | 78 |
| 2 | 10000 | 55 |
| 3 | 10000 | 45 |
| 8 | 10000 | 27 |

在这个范围内，每个例外都恰在其轮数档最大的整数上。另把[离散下界](capacity-unequal-dual.md)的二百组 \((m,S)\) 全部代入式 (1)，每组都需要 \(T+1\) 轮。故对每个 \(S\le A\le A_0\)，即使小侧必须精确定位，允许查询大块也可严格省一轮。若 \(A>A_0\)，这二百组的对应问题则都无法省去最后一轮。

~~~text
python -B verify_unequal_nullparallel.py
~~~
