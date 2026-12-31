# 两个均值矩阵之间的一步精确判据

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[单步三角计划](plan-unequal-continuum-triangle.md)。本地研究稿，待独立复核。

## 1. 对角差矩阵

数据库内恰有一个标记，分成 \(K\) 个非空块，允许全部单槽标准位查询。要求最坏情形零错误报块。设第 \(i\) 块长 \(n_i\ge2\)，记
\[
       \beta_i=2\arcsin(1/\sqrt{n_i}),\qquad
       \tau_i=\tan(\beta_i/2)=1/\sqrt{n_i-1}.
\]
一个边界状态只需记实对称矩阵 \(B\succeq0,\ B_{ii}\le1\)，即各块内标记输入态均值列 \(b_i\) 的 Gram 矩阵。其余部分的长度是 \(y_i=\sqrt{1-B_{ii}}\)。起点是全一矩阵，终点要求 \(B\) 对角。纯化、取复向量的实化以及各块内置换对称化均不增加查询数，详见[有限约化](capacity-continuum-finite.md)。实化指把复向量的实虚部并排，使实内积等于原内积的实部。

**定理一。** 两个这样的矩阵 \(B,\widehat B\) 可以在一次查询中衔接，当且仅当存在非负数 \(q_i\)，令 \(D=\operatorname{diag}(q_i^2)\)，满足
\[
 \begin{gathered}
       \tau_i|y_i-\widehat y_i|\le q_i\le\tau_i(y_i+\widehat y_i)
                             \qquad(1\le i\le K),\\
       |\|x\|_B-\|x\|_{\widehat B}|\le\|x\|_D
                  \le\|x\|_B+\|x\|_{\widehat B}\quad(x\in\mathbb R^K).
 \end{gathered}                                                       \tag{1}
\]
记号 \(\|x\|_H=\sqrt{x^*Hx}\) 允许半范数。这里没有要求两端矩阵可逆。若只想令部分列闲置，可以令相应的 \(q_i=0\)。

**证明。** 在全空输入的随动坐标中，\(d_i=b_i-\widehat b_i\) 落在变号地址属于第 \(i\) 块的工作扇区，所以这些差向量两两正交。记 \(q_i=\|d_i\|\)。由[矩阵三角引理](capacity-arbitrary-joint.md)第 4 节，有指定 Gram 的两列组且差的 Gram 为 \(D\)，充要条件正是第二行。

余下只需确定每块用一次查询的能力。在第 \(i\) 个变号扇区上，把块均值的投影 \(P_i b_i\) 和该块的一个零和分量 \(v_i\) 写成一对，\(\|v_i\|\le y_i\)。反射并对零和项调号后相当于旋转 \(\beta_i\)。选取零和轴符号使
\[
           d_i=(1-\cos\beta_i)P_i b_i+\sin\beta_i\,v_i .
\]
反之，只要这个式子可行，余下的零和部分可闲置。为固定差向量，投影到它张成的一条轴能使所需 \(\|v_i\|\) 最小。若 \(q_i>0\)，由
\[
             2 d_i^* b_i=q_i^2+B_{ii}-\widehat B_{ii}
                            =q_i^2+\widehat y_i^2-y_i^2
\]
知必要且充分条件为
\[
              \left|(q_i/\tau_i)^2+y_i^2-\widehat y_i^2\right|
                                      \le 2(q_i/\tau_i)y_i .
\]
这恰是 \(q_i/\tau_i,y_i,\widehat y_i\) 三长度的三角不等式。若 \(q_i=0\)，则两列相同，第一行成立，实际可取闲置。各块所选轴互相正交，所有操作能在同一次查询中完成。证毕。

单点块没有零和方向。若允许它出现，该列两端对角元都必须为一，第一行只对其他列检查。单点块上只要差非零，便有 \(2d_i^* b_i=q_i^2\)，沿差向量作变号即可。因此这种改法同样充要。

## 2. 连续速度的两种检验

取任意正数 \(v_i\)，考虑绝对连续矩阵曲线 \(B(t)\succeq0,\ B_{ii}\le1\)，置
\[
             H(t)=\operatorname{diag}\big(v_i^2(1-B_{ii}(t))\big).
\]
下面两种速度约束等价，
\[
 \begin{aligned}
 &\left|\|x\|_{B(t)}-\|x\|_{B(s)}\right|
                   \le\int_s^t\|x\|_{H(r)}\,dr
                 \quad(0\le s\le t,\ \text{所有 }x),\\
 &B'=X+X^*,\qquad
       \begin{pmatrix} B&X\\X^*&H\end{pmatrix}\succeq0
                       \quad\text{几乎处处可取 }X .                 \tag{2}
 \end{aligned}
\]
由第一行对平方作差，在 \(B\) 可导处得到
\[
                     |x^*B'x|\le 2\|x\|_B\|x\|_H .
\]
[矩阵三角引理](capacity-arbitrary-joint.md)取三阵 \(B,H,B+H-B'\) 即得第二行，第三阵半正定也由该不等式保证。反向用联合 Gram 的柯西不等式即可得到同一逐方向界。对 \(\sqrt{x^*Bx+\epsilon}\) 积分，再令 \(\epsilon\downarrow0\)，得到第一行。此表述按每个可导时刻取存在量，无需连续选取因子。

代入单个坐标可得 \(y_i(t)=\sqrt{1-B_{ii}(t)}\) 为 \(v_i\)-Lipschitz 函数。确实 \(|B_{ii}'|\le2v_i\sqrt{B_{ii}}\,y_i\)，先对 \(\sqrt{1-B_{ii}+\epsilon}\) 积分即可。再对 \(\arccos\sqrt{B_{ii}}\) 作同类估计，变化速度也不超过 \(v_i\)。端点可把 \(B_{ii}\) 先替换为 \(\epsilon+(1-2\epsilon)B_{ii}\) 再令 \(\epsilon\) 趋零。这些界在均值为零或没有零和分量时仍适用。

由式 (2) 可知，同速度下可行曲线的凸组合仍可行。也允许对平移的曲线作平均。确实，将逐方向导数界积分，对右端使用柯西不等式，利用 \(H\) 是 \(B\) 的仿射函数，便得到平均曲线的同一不等式。对时间平移的积分，可先在端点外常值延拓，再用导数有界和 Fubini 定理。

需要可测的 \(X\) 时，可在每个时刻取 Frobenius 范数最小的可行矩阵。为直接说明可测性，先固定一个含所有可行矩阵的紧立方体，元素界可取 \(\max_i v_i\)。在其中令 \(R(X)\) 为等式 \(X+X^*=B'\) 的残差范数与联合矩阵最小特征值负部之和。它对 \(X\) 连续且凸，对时间可测。对每个正整数 \(j\)，目标 \(\|X\|_F^2+jR(X)\) 严格凸，极小点唯一，可用立方体上越来越细的有限网格取第一个最小点再令网格宽趋零，故极小点可测。在可行的时刻令 \(j\to\infty\)，由紧性与最小范数解唯一性，极小点收敛到该解。其余零测集上取零即可。
