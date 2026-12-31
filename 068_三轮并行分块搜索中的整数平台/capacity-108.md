# 两轮零错误搜索中 79 块与 108 块的全局最优性证明

2026 年 12 月 29 日。RuoyuLiu，依据[两轮研究计划](plan-capacity-two.md)。本地研究稿，待独立复核。

## 1. 结论

采用[连续模型](wide-limit.md)。唯一标记，任务是识别标记所在的等长块。每轮并行调用标准位查询，允许相干闲置，共两轮。用 \(\rho\) 表示每轮槽数与块长之比。连续模型允许每块被变号的比例为任意实数，要求各块比例之和不超过 \(\rho\)。

**定理。** 达到最坏输入成功率一的临界比例 \(c\) 如下。小数均为截断值，精确定义见第 4 节的隔离方程。

| 块数 \(K\) | \(c\) | 取等分配中的整块数 \(L\) |
|---:|---:|---:|
| 79 | \(10.0433466050920744574153507763301363221156\ldots\) | 10 |
| 108 | \(14.0228843515569736459820338572098755455683\ldots\) | 14 |

两轮均用集中分配 \(E=(1,\ldots,1,c-L,0,\ldots,0)\) 即可达到临界点。两轮最优方案在该点使用的每个正权重扇区，其分配都只能是 \(E\) 的置换。任意有限块长 \(n\) 因此至少需要 \(\lceil nc\rceil\) 个槽。非整数 \(nc\) 时上取整后的构造另见[统一核验](verify_capacity_two.py)，本章仅用临界点的等式与全域势界。

这两组参数有同一困难。把集中分配对应的辅助参数固定，再改成 \(L+1\) 块均分，目标函数反而变大。第 3 节分析重新极小化辅助参数后的函数，保留由此产生的二阶修正。第 5 节给出反向变化的数值和证书。

## 2. 势与待证明的最大值

沿用[十一块稿第 2 节](capacity-eleven.md)的三层投影 \(\Pi_0,\Pi_1,\Pi_2\)，依次对应全体均匀、块间零和与块内零和。设 \(e\) 为全体均匀单位向量。对末态各层质量 \(u\)，零错误读出要求
\[
            (K-1)u_0-u_1=K u_0+u_2-1=0 .
\]
通过块置换和块内置换平均，此条件也充分。记任意分配为 \(\alpha=(\alpha_i)_{1\le i\le K}\)，对应反射为 \(T_\alpha\)。以横线表示在全部 \(K\) 个块上取算术平均。取 \(Z>\mu>0,\ \nu>0\)，记
\[
 \mathcal D=\nu\Pi_0+\mu\Pi_2-(Z+1)I,\qquad
 \mathcal D'=K\Pi_0+\Pi_2-I.
\]
对第二轮，在每个扇区需检验
\[
 \mathcal Q_\alpha=T_\alpha\mathcal D'T_\alpha-\mathcal D
  =ZI-\mu\Pi_2+T_\alpha\Pi_2T_\alpha+K T_\alpha\Pi_0T_\alpha-\nu\Pi_0
       \succeq0 . \tag{1}
\]
在减去 \(\nu\Pi_0\) 前其余各项的和正定。令
\[
 \begin{gathered}
 a=(Z-\mu)(Z+1),\qquad D=Z+1-\mu,\qquad
 t_i=1-2\alpha_i,\qquad \Delta_i=a+\mu t_i^2,\\
 F=\overline{(Z-\mu+t_i^2)/\Delta_i},\qquad
 G=\overline{(Z+1-\mu t_i^2)/\Delta_i},\qquad
 H=\overline{D t_i/\Delta_i},\\
 \gamma=H/(G+1/K),\qquad
 \Phi(\alpha)= F-\gamma H .
 \end{gathered}
\]
由[秩一检验](wide-roots.md)，(1) 等价于 \(\nu\Phi(\alpha)\le1\)。等号对应一维核，严格不等式对应正定。分解查询扇区并逐扇区求和，故此检验也覆盖相干混合的分配。

给定 \(L<\rho<L+1\)，写 \(f=\rho-L,\ p=1-2\rho/K\)。若 \(\nu p>\mu\)，首轮分配总和为 \(s\le\rho\) 时，首轮后势为
\[
 \nu(1-2s/K)^2+\frac{4\mu}K\sum_i\alpha_i(1-\alpha_i)-Z-1
 \ \ge\
 \nu p^2+\frac{4\mu}K f(1-f)-Z-1
             +\frac4K(\nu p-\mu)(\rho-s). \tag{2}
\]
这是因为按任一坐标增加时，导数不超过 \(-4(\nu p-\mu)/K\)。补到满额后，最大化平方和的分配恰是集中分配及其置换。只要第 4 节给出的集中分配在两侧取等且末态满足零错误，(2) 中的常数项就为零。由此可排除更小的预算。关键是检验 (1) 对全部分配成立。

## 3. 从任意分配缩减到有限个候选

**引理。** 设 \(1\le L=\lfloor\rho\rfloor<K\)，\(\rho\) 非整数，\(Z>\mu>0,\ a>6\mu\)。下面给出一组可直接检验的充分条件。定义
\[
 \begin{gathered}
 B_0=\frac{4\mu\rho}{Ka},\qquad
 l=\frac{p-B_0}{1+Z/K+(Z+1)B_0},\qquad h=\frac{p+B_0}{1+Z/K},\\
 Q(g)=Z-\mu-\mu(Z+1)g^2,\qquad q=\max(|Q(l)|,|Q(h)|),\\
 m=\frac{96D\mu}{(a+\mu)^4}\,[l(a^2-6a\mu)-2qa],\qquad
 M=\frac{96D\mu}{a^4}\,[h(a^2+\mu^2)+2qa],\\
 C=\frac{8\mu}{a^3}\,[3Da+h(a+Z+1)a].
 \end{gathered}
\]
这里 \(m\) 仅表示导数界。若
\[
 \begin{gathered}
 0<l<h<1,\qquad l(a-\mu)>\max(|Q(l)|,|Q(1)|),\\
 \eta:=\frac m2-\frac M{2L}-\frac{2C^2}{1+K/Z}>0, \tag{3}
 \end{gathered}
\]
则 \(\Phi\) 在 \(\sum_i\alpha_i\le\rho\) 上的任一最大值点，忽略置换后，必为 \(E\) 或
\[
       U_j=(\underbrace{\rho/j,\ldots,\rho/j}_{j},0,\ldots,0),
               \qquad L+1\le j\le K .
\]

**证明。** 以后每处偏导均按比例 \(x\) 求，令 \(t=1-2x,\ \Delta=a+\mu t^2\)。定义
\[
 h_g(x)=\frac{Z-\mu+t^2-2gDt+g^2(Z+1-\mu t^2)}{\Delta},
 \qquad
 C_g(x)=\frac{Dt-g(Z+1-\mu t^2)}{\Delta}.
\]
则
\[
   \Phi(\alpha)=\min_g\left[\frac1K\sum_i h_g(\alpha_i)+\frac{g^2}K\right],
       \qquad g_{\min}=\gamma.
\]
辅助参数的极小值唯一，且光滑依赖于分配。令
\[
 B=\mu\overline{(1-t_i^2)/\Delta_i},\qquad
 B_1=\mu\overline{t_i(1-t_i^2)/\Delta_i}.
\]
有 \(|B_1|\le B\le B_0\)，因为 \(1-t_i^2\le4\alpha_i\)。由 \(ZG=1+(Z+1)B,\ ZH=1-2s/K+B_1\)，得
\[
 \gamma=\frac{1-2s/K+B_1}{1+Z/K+(Z+1)B},\qquad l\le\gamma<1 .
\]
在 \(s=\rho\) 时还可用 \(\gamma\le h\)。一阶偏导满足
\[
 K\partial_{\alpha_i}\Phi=h'_\gamma(\alpha_i),\qquad
 h'_g(x)=\frac{4D}{\Delta^2}
                 \bigl[g(a-\mu t^2)-Q(g)t\bigr].
\]
由 (3) 和 \(Q\) 的单调性知该偏导严格为正。因此极大值点用满预算。

对固定 \(g\in[l,h]\)，直接求导得
\[
\begin{aligned}
 -h'''_g(x)&=\frac{96D\mu}{\Delta^4}
     [g(a^2-6a\mu t^2+\mu^2 t^4)-2Q(g)t(a-\mu t^2)],\\
 C''_g(x)&=\frac{8\mu}{\Delta^3}
     [-Dt(3a-\mu t^2)+g(a+Z+1)(a-3\mu t^2)] .
\end{aligned}
\]
故 \(0<m\le-h'''_g\le M,\ |C''_g|\le C\)。对实际函数 \(\Phi\)，沿任一方向 \(v\) 的二阶导为
\[
 K\partial_v^2\Phi=
 \sum_i h''_\gamma(\alpha_i)v_i^2
 -\frac{2}{K(G+1/K)}
       \left(\sum_i C'_\gamma(\alpha_i)v_i\right)^2. \tag{4}
\]
事实上 \(\partial_g h_g=-2C_g\)，极小化前的函数关于 \(g\) 的二阶导为 \(2(G+1/K)\)，对极小点条件求导即得 (4)。

在最大值点，所有内点坐标必须有相同的 \(h'_\gamma\)，因为可在任意两个之间双向转移。由于 \(h'_\gamma\) 严格凹，内点坐标至多有两个不同值。若某个内点值 \(x\) 有 \(h''_\gamma(x)>0\)，则该值不能重复。否则在两个相等坐标上取方向 \((1,-1)\)，(4) 的第二项消失，第一项为正，与极大性矛盾。

若存在值为一的坐标，则从该坐标向任一内点 \(y\) 转移可得 \(h'_\gamma(y)\le h'_\gamma(1)\)。严格凹性给出 \(h''_\gamma(y)>0\)。两个不同内点不可能同时满足这个条件且有相同的一阶偏导，因为 \(h''_\gamma\) 严格递减。故只有一个内点，分配为 \(E\)。

若无整块，假设有两个不同内点 \(x<y\)。设 \(\delta=y-x\)，利用 \(h'_\gamma(x)=h'_\gamma(y)\) 和 \(-h'''_\gamma\) 的上下界，对 \(h''_\gamma\) 在该区间积分，得到
\[
             h''_\gamma(x)\ge m\delta/2,\qquad
             h''_\gamma(y)\ge-M\delta/2 .
\]
于是 \(x\) 只出现一次，\(y\) 的重数 \(r\) 至少为 \(L\)。沿 \(x\) 坐标增加一份、每个 \(y\) 坐标各减 \(1/r\) 份的方向，用 \(|C'_\gamma(x)-C'_\gamma(y)|\le C\delta\)、\(G\ge1/Z\) 代入 (4) 得
\[
 K\partial_v^2\Phi\ \ge\
 \delta\left(\frac m2-\frac M{2r}\right)
       -\frac{2C^2\delta^2}{1+K/Z}\ \ge\ \eta\delta>0 .
\]
这又与极大性矛盾。余下分配只有一种正坐标值，必为 \(U_j\)。证毕。

## 4. 连续根、可行轨道与取等势

以下给出与[两轮核验](verify_capacity_two.py)的活跃分支相同的二元方程。令
\[
\begin{gathered}
 V=1-p^2,\qquad v=\sqrt V,\qquad R=\frac{4f(1-f)}{KV},\qquad
 G_0=1-R,\qquad J_0=1-2f-pR,\\
 d_0=G_0-\sqrt{G_0^2-R(G_0^2-J_0^2)y^2},\qquad
 x=(d_0+J_0 y)/G_0,\qquad b=1-d_0,\\
 P=p^2-V b,\qquad o=p(1+b)+J_0x-G_0 y .
\end{gathered}
\]
取正平方根，以 \((\rho,y)\) 为未知数，求解
\[
         K P^2+VRo^2-1=0,\qquad
         o(b-Rx+pR y)-yK P=0 . \tag{5}
\]
每一行的隔离盒是以表中点为中心、两坐标半径均为 \(10^{-8}\) 的闭正方形。

| \(K\) | \(\rho_0\) | \(y_0\) |
|---:|---:|---:|
| 79 | 10.0433466051 | 0.1651132824 |
| 108 | 14.0228843516 | 0.1413878096 |

第 5 节证明每盒有唯一根。取该根，令
\[
       c=\rho,\qquad Z=o/y,\qquad \mu=Zx,\qquad
       \nu=\frac{Zp+pKP+VRo}{p} . \tag{6}
\]
为说明 (5) 如何保证可行，取 \(T=T_E\) 并写 \(Te=pe+v\beta\)。则 \(\beta\) 是与 \(e\) 垂直的单位向量，\(T\beta=ve-p\beta\)。取唯一部分变号块的块内方向 \(d\) 使 \(\Pi_2\beta=\sqrt R\,d\)。如[集中分配的四个坐标](capacity-eventual.md)所示，设 \(w=d-\sqrt R\,\beta,\ w'=Tw\)，这两个向量正交于 \(e,\beta\)，并有
\[
        \|w\|^2=\|w'\|^2=G_0,\qquad \langle w,w'\rangle=-J_0 .
\]
第一轮取 \(e\) 经 \(T\) 反射。第二轮前用向量
\[
                 z=p e-v b\,\beta-v\sqrt R(xw+yw') .
\]
由 \(b^2+R[G_0(x^2+y^2)-2J_0xy]=1\) 及 \(b+G_0x-J_0y=1\)，有
\[
        \|z\|=1,\quad \langle e,z\rangle=p,\quad
        \Pi_2 z=-v\sqrt R\,d .
\]
这里第一个恒等式由 \(2G_0d_0-d_0^2=R(G_0^2-J_0^2)y^2\) 得到。故第二轮前的三层质量恰能与首轮输出拼接。反射后 \(\langle e,Tz\rangle=P,\ \Pi_2Tz=v\sqrt R\,o d\)。由 (5) 第一式，末态满足零错误读出条件。

代入 (1)，有
\[
 \mathcal Q_E z=Zz+v\sqrt R\,o T d+\mu v\sqrt R\,d+KP Te-\nu p e=0 .
\]
沿 \(w,w'\) 的系数由 \(\mu=Zx,\ o=Zy\) 消去。沿 \(e\) 的系数由 (6) 消去，沿 \(\beta\) 的系数由 (5) 第二式消去。因此 \(\nu\Phi(E)=1\) 严格成立，且 (2) 的常数项为零。第 5 节对所有 \(U_j\) 得到 \(\nu\Phi(U_j)<1\)，故 (1) 成立且仅 \(E\) 的置换能够取等。这与 (2) 一同证明定理。

## 5. 可复核数值

在本目录运行 `python -B verify_capacity_108.py`，依赖同目录的[区间算术](verify_wide.py)和[两轮方程](verify_capacity_two.py)，仅需 Python 标准库并保持断言开启。

记 (5) 左边组成的向量为 \(F_0\)。对中心 \(u\)、半径 \(r\) 的盒 \(\mathcal B\)，取矩阵 \(N\) 近似 \(F_0'(u)^{-1}\)。程序用向外舍入的有理区间和自动微分验证
\[
    \|N F_0(u)\|_\infty<r/100,\qquad
    \sup_{\mathcal B}\|I-N F_0'\|_\infty<1/100 .
\]
矩阵范数取最大行绝对和。于是 \(u'\mapsto u'-NF_0(u')\) 是盒内自映射和压缩映射，且 \(N\) 可逆。这证明存在唯一根。在上述外盒内，用四次更新选出中心，再以 \(10^{-80}\) 为半径独立重做压缩检验，验证小盒包含于外盒。后续全用小盒做区间运算。以下是部分截断值。

| \(K\) | \(Z\) | \(\mu\) | \(\nu\) | (3) 的 \(\eta\) |
|---:|---:|---:|---:|---:|
| 79 | 8.8694206221 | 1.3387608184 | 17.7417041050 | 0.0314526317 |
| 108 | 10.3836189156 | 1.4015167474 | 20.7682867434 | 0.0257385680 |

两例都通过 (3) 及 \(\nu p>\mu\)，且 \(\eta>1/40\)。分别检查 69 和 94 个均分分配。两例最接近 \(E\) 的均为 \(U=U_{L+1}\)。设
\[
 \Delta_*=\Phi(E)-\Phi(U),\qquad
 \Delta_{\rm fix}=\Phi(U)+(G(U)+1/K)(\gamma(U)-\gamma(E))^2-\Phi(E).
\]

| \(K\) | \(10^6\Delta_*\) | \(10^6\Delta_{\rm fix}\) |
|---:|---:|---:|
| 79 | 0.48731674653533 | 2.71865620735959 |
| 108 | 0.47867805490158 | 0.81881284862975 |

程序严格核验每个 \(j\) 都满足 \(\Phi(E)-\Phi(U_j)>4.7\times10^{-7}\)。同时 \(\Delta_{\rm fix}>0\) 说明若把 \(g\) 固定在 \(\gamma(E)\)，其辅助目标在 \(U\) 会超过 \(E\)。重新求出各分配的极小参数后，这两个块数都无需混合末轮扇区。
