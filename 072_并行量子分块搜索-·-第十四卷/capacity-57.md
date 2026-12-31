# 五十七块两轮零错误门槛的混合解

2026 年 12 月 29 日。RuoyuLiu，依据[两轮研究计划](plan-capacity-two.md)。本地理论研究稿，待独立复核。

## 1. 结论

将地址等分成 \(K=57\) 个块，其中恰有一个标记，允许两轮并行位查询，要求一定报告正确的块。沿用[连续分配模型](wide-limit.md)，每个变号扇区在各块选中的比例可取实数，总和不超过 \(\rho\)。记最小可行预算比例为 \(c\)。

**定理。** 连续门槛为
\[
 \boxed{\quad c=7.059761590669170093914945576201198000365028955326211012067971\ldots .\quad}
\]
精确定义为第 2 节隔离方程的 \(7+f\)。设 \(q=c/8\)，定义
\[
 E=(\underbrace{1,\ldots,1}_{7},f,0,\ldots,0),\qquad
 F=(\underbrace{q,\ldots,q}_{8},0,\ldots,0).
\]
临界点的首轮只用 \(E\)，第二轮必须同时使用 \(E,F\)。这里同类分配合并其所有置换，并保留正交标签。第二轮中 \(F\) 扇区的总质量恰为
\[
             \theta=0.0001259309562252357939697714422997111407872314276\ldots .
\]
尽管此质量仅约 \(0.0126\%\)，删去这一类会失去临界点的零错误性质。

因此，若有限块长 \(n\) 满足 \(nc\) 为整数，要在恰好 \(nc\) 个槽内达到零错误，当且仅当 \(8\mid nc\)。这条条件推论不预设存在这样的 \(n\)。对非整数 \(nc\)，靠近门槛时的定量网格估计见[网格势界](capacity-57-grid.md)。

## 2. 第二轮的两个核向量

用 \(\Pi_0,\Pi_1,\Pi_2\) 表示全体均匀、块间零和及块内零和三个投影，\(e\) 为全体均匀单位向量。令 \(T_\alpha\) 为分配 \(\alpha=(\alpha_i)\) 的反射。取
\[
 Z>\mu>0,\quad \nu>0,\qquad
 \mathcal D=\nu\Pi_0+\mu\Pi_2-(Z+1)I,\qquad
 \mathcal D'=K\Pi_0+\Pi_2-I .
\]
横线表示对 \(K\) 个块取算术平均。沿用[全域压缩引理](capacity-108.md)中的符号，定义
\[
 \begin{gathered}
 D=Z+1-\mu,\quad a=(Z-\mu)(Z+1),\quad
 t_i=1-2\alpha_i,\quad d_i=1-t_i^2,\quad \Delta_i=a+\mu t_i^2,\\
 F_0=\overline{(Z-\mu+t_i^2)/\Delta_i},\quad
 G=\overline{(Z+1-\mu t_i^2)/\Delta_i},\quad H=\overline{Dt_i/\Delta_i},\\
 \gamma=\frac{H}{G+1/K},\qquad \Phi(\alpha)=F_0-\gamma H.
 \end{gathered}
\]
由秩一矩阵检验，
\[
 T_\alpha\mathcal D'T_\alpha-\mathcal D\succeq0
        \quad\Longleftrightarrow\quad \nu\Phi(\alpha)\le1 . \tag{1}
\]
确实，左端矩阵为 \(M_\alpha-\nu ee^\top\)，其中
\[
 M_\alpha=ZI-\mu\Pi_2+T_\alpha\Pi_2T_\alpha+K T_\alpha ee^\top T_\alpha
\]
正定，且 \(\Phi(\alpha)=\langle e,M_\alpha^{-1}e\rangle\)。取等时核为一维，方向为 \(M_\alpha^{-1}e\)。在各块的均匀及有效块内坐标下，此向量的两坐标同乘 \(\sqrt K\) 后为 \(x_i,\sqrt{d_i}\,y_i\)，其中
\[
 x_i=\frac{Z-\mu+t_i^2-\gamma t_iD}{\Delta_i},\qquad
 y_i=\frac{t_i-\gamma(Z+1)}{\Delta_i}.
\]
这可将反射的二阶矩阵直接代入 \(M_\alpha z=e\) 检验。置
\[
 z_i=t_i x_i+d_i y_i,\qquad N=\overline{x_i^2+d_i y_i^2},
\]
并定义四个归一化质量
\[
 X=\frac{\bar x^2}{N},\qquad R=\frac{\overline{d_i y_i^2}}{N},
 \qquad S=\frac{\bar z^2}{N},\qquad
 Y=\frac{\overline{z_i^2}-\bar z^2}{N}.
\]
于是核向量归一化后，输入三层质量为 \((X,1-X-R,R)\)，输出为 \((S,Y,1-S-Y)\)。

令 \(c=7+f,\ p=1-2c/K,\ r=4f(1-f)/K\)。对任一上述质量记
\(\widetilde X=(1-\theta)X_E+\theta X_F\)，其余同理。求五个未知数 \(Z,\mu,\nu,f,\theta\) 使
\[
 \boxed{\begin{aligned}
  1-\nu\Phi(E)&=1-\nu\Phi(F)=0,\\
  \widetilde X&=p^2,\qquad \widetilde R=r,\qquad
  \widetilde Y=(K-1)\widetilde S .
 \end{aligned}} \tag{2}
\]
限定在[核验程序](verify_capacity_57.py)给出的闭盒内。其中心按上述顺序为整数表 `CENTER` 各项除以 \(10^{100}\)，每个坐标半径为 \(10^{-95}\)。下表为截断值。

| 量 | 数值 |
|---|---:|
| \(Z\) | \(7.51990530146902970613989460825616\ldots\) |
| \(\mu\) | \(1.27783955276242911929671577410010\ldots\) |
| \(\nu\) | \(15.04555962395705675925366859287528\ldots\) |
| \(\gamma_E\) | \(0.66421582388028296340952935629630\ldots\) |
| \(\gamma_F\) | \(0.65685497178235513444840101712759\ldots\) |
| \(R_E\) | \(0.00393072604366556261742570281549\ldots\) |
| \(r\) | \(0.00394316792630601093905572047835\ldots\) |
| \(R_F\) | \(0.10272996503455511476452013377637\ldots\) |

## 3. 可行性、全域势界与必需的混合

首轮用 \(E\) 后得到质量 \((p^2,1-p^2-r,r)\)。第二轮分别取两个归一化核向量，按权重 \(1-\theta,\theta\) 作直和。式 (2) 的中间两项保证第二轮输入三层质量与首轮输出相同，故可以用已知等距映射接合。末项为零错误读出条件。由于两个向量都在 (1) 的取等核中，首轮后势等于末轮后势，因而有精确等式
\[
                  \nu p^2+\mu r-Z-1=0 . \tag{3}
\]
这里的零来自 (2)，无需从接近零的小数推断。

接着检验 (1) 对所有合法分配成立。[压缩引理第 3 节](capacity-108.md)的假设在本例取 \(L=7,\rho=c\) 时成立，导数余量 \(\eta>0.03\)。因此 \(\Phi\) 的任何最大值点只能是 \(E\) 或
\[
 U_j=(\underbrace{c/j,\ldots,c/j}_{j},0,\ldots,0),
                   \qquad 8\le j\le57 .
\]
其中 \(U_8=F\)。余下 49 个值逐项检验有
\[
 1-\nu\Phi(U_j)>0.0018\quad(9\le j\le57).
\]
最小者在 \(j=9\)，为 \(0.00187183855050055646\ldots\)。这给出 (1)，且等号扇区仅为 \(E,F\) 的置换。

对首轮任一分配，设其总和为 \(s\le c\)。由 \(\nu p-\mu>10\)，其输出势满足
\[
 \begin{aligned}
 \nu(1-2s/K)^2+\frac{4\mu}{K}\sum_i\alpha_i(1-\alpha_i)-Z-1
 &\ge \nu p^2+\mu r-Z-1+\frac{4}{K}(\nu p-\mu)(c-s)\\
 &=\frac{4}{K}(\nu p-\mu)(c-s).
 \end{aligned}
\]
这是因为增加任一坐标的导数至多为 \(-4(\nu p-\mu)/K\)，总和为 \(c\) 时集中分配唯一最大化平方和，忽略置换。若预算低于 \(c\)，则首轮后势严格为正。由 (1) 第二轮后势仍严格为正，不能零错误。因此 (2) 确实给出门槛。

临界点的零错误算法必须使所有正质量项逐一取等。第一轮必须用 \(E\)，第二轮只能使用上述两类核向量。由
\[
                 R_E<r<R_F,\qquad
                 \theta=\frac{r-R_E}{R_F-R_E}
\]
知两类都必需，权重唯一。此论证也适用于有限网格。若 \(nc\) 为整数，\(E\) 已在网格上，而 \(F\) 在网格上恰好还要求 \(8\mid nc\)，得到第 1 节的推论。

## 4. 严格复算

在本目录运行 `python -B verify_capacity_57.py`，使用 Python 标准库及相邻的[区间运算](verify_wide.py)、[压缩引理核验](verify_capacity_108.py)等文件，须保持断言开启。所有判定采用有理数或端点分母为 \(10^{110}\) 的向外舍入区间。

具体地，把 (2) 的五个残差写成 \(H_0\)。在隔离盒 \(\mathcal X\) 上用自动微分包住 Jacobian，取其区间中点矩阵的逆并向外舍入，以区间中的一个常矩阵 \(N_0\) 为预条件矩阵。对中心 \(u\)、半径 \(b=10^{-95}\)，逐行验证
\[
 \|N_0H_0(u)\|_\infty<b/100,\qquad
 \sup_{x\in\mathcal X}\|I-N_0H_0'(x)\|_\infty<1/100 .
\]
因此 \(x\mapsto x-N_0H_0(x)\) 是闭盒内的压缩自映射，第二式还保证 \(N_0\) 可逆，故存在唯一根。再用整盒分别检查正性、质量次序、压缩引理条件以及所有未选扇区的严格余量。本文仅主张该盒内的根唯一，全局门槛由第 3 节的势界确定。
