# 不依赖临界轨道坐标间距的有限块长槽数界

2026 年 12 月 29 日。RuoyuLiu，依据[槽数研究计划第 3 项](plan-wide-capacity.md)及[一般目标计划](plan-capacity-all.md)。本地研究稿，待独立复核。

## 1. 所有块长的显式界

沿用[槽数门槛稿](capacity-threshold.md)的等长分块、唯一标记、标准并行位查询模型。\(K\ge2\) 个块，每块 \(n\ge1\) 个地址，最坏分支至多 \(T\ge1\) 轮，目标最坏输入成功率 \(1/K<A\le1\)。所需的每轮最少槽数记为 \(M_A(n)\)。连续分配问题首次达到目标的比例为 \(c=c_A(K,T)\in(0,K/2)\)。写 \(k=K-1\)。若 \(c\) 为整数，已有 \(M_A(n)=cn\)。以下取
\[
 \xi=c-\lfloor c\rfloor\in(0,1),\qquad
 C=2+\frac{3K}{2\xi(1-\xi)} .
\]

**定理 1。** 当 \(A=1,\ T\ge2,\ c>1\) 时，令 \(U=K\sqrt{Kk}(T-1)\)。每一个正整数 \(n\) 都满足
\[
 \boxed{\quad
 \lceil cn\rceil\le M_1(n)\le
      \left\lceil cn+U\min\left(1,\frac{C}{2n}\right)\right\rceil .
 \quad} \tag{1}
\]
特别地，任意块长所需额外槽数至多 \(\lceil U\rceil\)，这个常数连 \(c\) 的小数部分也不需要。当 \(n\ge UC/2\) 时，至多再加一个槽。若 \(\lceil cn\rceil-cn\ge UC/(2n)\)，只取上整就足够。

**定理 2。** 对一般参数，置
\[
 \sigma=
 \begin{cases}
 1,& T\ge2,\ c\ge1,\\
 \min(1,c^2)/K,&\text{其余情形},
 \end{cases}
 \qquad
 D_A=
 \begin{cases}
 \max\{2K,\ K(T-1)/(2(1-A))\},&A<1,\\
 \max\{2K,\ K\sqrt{Kk}(T-1)/(2\sigma)\},&A=1 .
 \end{cases}
\]
每个正整数 \(n\) 都满足
\[
 \boxed{\quad
 \lceil cn\rceil\le M_A(n)\le
 \min\left\{\lfloor Kn/2\rfloor,\
       \left\lceil cn+D_A\min(2,C/n)\right\rceil\right\}.
 \quad} \tag{2}
\]
当 \(n\ge D_A C\)，只需比较 \(\lceil cn\rceil\) 和 \(\lceil cn\rceil+1\)。给定代数目标时，所用常数可由临界比例本身算出，无须提取临界轨道的任一内点分配。界中的常数偏大，尤其在 \(c\) 接近整数时。它们用于保证有限规模的充分条件。

证明分成两部分。首轮后用一个额外分支提供严格余量。余下每轮只针对给定的理想输入向量，构造可在网格实现的近似变换。近端点处改用反射对角元的平方保持期望，配合块内坐标的重标度。通过调整连续分配，使所有内点块共享一个导数，便可把每轮误差从 \(2/n\) 降到 \(C/n^2\)。

## 2. 给定查询前后块均匀坐标，先极小化所需能量

沿用[连续极限稿第 2、3 节](wide-limit.md)的三层质量表示。每轮是若干实向量和反射的正交直和。相邻轮只需三层平方长度相同。写 \(\Pi_0,\Pi_1,\Pi_2\) 为全体均匀方向、块间零和、块内零和三层的投影。单项的每块有一对实坐标，第一项为块均匀方向，第二项为块内零和方向。反射前后写成
\[
 \binom{a'_i}{b'_i}=
 \begin{pmatrix}t_i&s_i\\s_i&-t_i\end{pmatrix}
 \binom{a_i}{b_i},\qquad
 t_i=1-2f_i,\quad s_i=\sqrt{1-t_i^2},\qquad
 0\le f_i\le1,\quad\sum_i f_i\le c .
\]
另有一个前后均属第三层的闲置坐标。将混合权重的平方根吸收到向量中，记单项输入及输出共有的平方长度为 \(E\)。

固定此项的所有 \(a_i,a'_i\)。在一块分配为 \(f\) 时，所需的最小平方长度为
\[
 e_i(f)=\frac{(a_i+a'_i)^2}{4(1-f)}
       +\frac{(a_i-a'_i)^2}{4f}.
 \tag{3}
\]
分母为零时，分子为零的一项按零计，分子非零按正无穷计。内点处把 \(b_i=(a'_i-t_i a_i)/s_i\) 代入 \(a_i^2+b_i^2\) 即得 (3)。端点处可取 \(b_i=b'_i=0\)。

在上述预算内最小化 \(\sum_i e_i(f_i)\)。因下半连续和紧性，极小点存在，极小值不超过原来的 \(E\)。剩余平方长度全放到闲置坐标。这样保持了所有块均匀坐标及总平方长度，故前后三层质量完全不变。对各项各轮分别做此替换后，重新选取保持三层的相邻轮正交映射即可。此举只需用于第二轮及后续各轮。

内点块直接求导得
\[
            e'_i(f_i)=4 b_i b'_i/s_i^2 .
\]
单个内点坐标可向下改变，两个内点可等量反向改变，预算未满时还可向上改变。因此每项有一个 \(\gamma\ge0\)，使
\[
              b_i b'_i=-\gamma s_i^2\quad(0<f_i<1).
 \tag{4}
\]
没有内点时取 \(\gamma=0\)。若 \(\gamma>0\)，则总量必为 \(c\)，故
\[
 \sum_i s_i^2=4\Big(c-\sum_i f_i^2\Big)\ge4\xi(1-\xi).
\]
这是因为固定总量时，把内点两两向端点移动以增加平方和，最后至多剩一个内点。令 \(B'\) 为这一项输出第三层的总长度，包含闲置坐标。由柯西不等式得到
\[
  4\xi(1-\xi)\gamma\le\sum_i |b_i b'_i|
                    \le \sqrt E\,B'. \tag{5}
\]
当 \(\gamma=0\) 时 (5) 也成立。该估计将在 \(B'\) 很小时控制误差。

## 3. 逐块取整与总槽数

设 \(n\ge8,\ h=1/n\)。对每个已经在网格上的 \(f_i\) 保持原样。其余情形暂略下标，令 \(l<t<u\) 为 \(t=1-2f\) 的两个相邻可用网格端点，\(u-l=2h\)。取 \(\widehat t\in\{l,u\}\)，并写 \(\widehat s=\sqrt{1-\widehat t^2}\)。

**中间情形。** 若 \(l<1/2,\ u>-1/2\)，按 \(\mathbb E\widehat t=t\) 选概率。于是 \(\operatorname{Var}(\widehat t)\le h^2\)。整个区间在 \([-3/4,3/4]\) 内，函数 \(s(t)=\sqrt{1-t^2}\) 的二阶导数绝对值至多 \(64/(7\sqrt7)<4\)。故
\[
                     |\mathbb E\widehat s-s|\le2h^2 .
 \tag{6}
\]

**近端点情形。** 若 \(l\ge1/2\) 或 \(u\le-1/2\)，按
\(\mathbb E\widehat t^2=t^2\) 选概率。两端同号且平方不同，这给出合法概率。此时 \(\mathbb E\widehat s^2=s^2\)。记
\[
 \delta=t-\mathbb E\widehat t=\frac{(t-l)(u-t)}{l+u},
 \qquad \bar t=\frac{\mathbb E(\widehat t\widehat s^2)}{s^2}.
\]
有 \(|\delta|\le h^2\)。因为 \(\bar t\) 是端点的加权平均，且 \(\widehat t^2=(l+u)\widehat t-lu\)，所以
\[
 |t-\bar t|\le2h,\qquad
 (t-\bar t)s^2=\delta s^2+(l+u)\operatorname{Var}(\widehat t),\qquad
 |t-\bar t|s^2\le3h^2 .
 \tag{7}
\]

**合并各块。** 对每项，预期总计数满足
\[
   \sum_i\mathbb E\left[\frac{n(1-\widehat t_i)}2\right]
       \le cn+\frac K{2n}.
\]
存在保持各块上述边际概率的联合分布，使每次总计数都不超过
\[
                        \left\lceil cn+\frac K{2n}\right\rceil . \tag{8}
\]
确实，先取各计数的期望，加一项空位使总和等于它的上整。每次将两个非整数坐标等量反向移动，沿两方向走到首先碰到相邻整数的位置，按与反向步长成比例的概率选择方向。各坐标条件期望不变，每次至少固定一个整数，最后总和为整数排除只剩一个非整数。去掉空位即可。每个计数只在初始期望的上下整中取值，其边际概率由期望唯一决定。

## 4. 一步近似和保留的分支

以下在三层表示上工作。记单项的原反射为 \(\mathcal R\)，理想输入为 \(w\)，\(\|w\|^2=E\)。将第 3 节联合分布的每种结果放进一份正交空间，各结果的真实网格反射直和记为 \(\widehat{\mathcal R}\)。若结果的概率为 \(\omega\)，定义输入等距映射 \(J\)，在该份空间中把每个 \(a_i\) 和闲置坐标乘以 \(\sqrt\omega\)，中间情形或未变动的 \(b_i\) 也乘以 \(\sqrt\omega\)。近端点的 \(b_i\) 则乘以
\[
                         \sqrt\omega\,\widehat s_i/s_i .
\]
因为这些坐标原来均有 \(s_i>0\)，且 \(\mathbb E\widehat s_i^2=s_i^2\)，这个映射等距。所有块均匀坐标使用同一组 \(\sqrt\omega\)，故 \(J\) 保持三层。空块和满块中形式上的额外第三层方向只贡献前后相同的第三层质量，可由第三层闲置项实现。

可先用 \(J^\top\) 投回原空间。中间块的压缩矩阵为反射矩阵的期望，由 (6) 可知算子范数误差至多 \(2h^2\)。近端点块的压缩矩阵为
\[
       \begin{pmatrix} t_i-\delta_i&s_i\\s_i&-\bar t_i\end{pmatrix}.
\]
其算子范数误差至多 \(2h\)。因此先有不使用 (5) 的界
\[
             \|(J^\top\widehat{\mathcal R}J-\mathcal R)w\|
                          \le2h\sqrt E . \tag{9}
\]

**改进第三层的投影。** 可以保留前两层的输出映射，在第三层另外选择一个等距嵌入 \(J'\) 的第三层部分。记原输出为 \(v=\mathcal Rw\)，临时向量为 \(\tilde v\)。它从 \(v\) 出发，只把近端点块的 \(b'_i\) 改成 \(b'_i+(t_i-\bar t_i)b_i\)。由 (6)、(7) 可知
\[
          \|J^\top\widehat{\mathcal R}Jw-\tilde v\|\le2h^2\sqrt E .
\]
记 \(\tilde B=\|\Pi_2\tilde v\|\)。由 (4)、(7)，
\[
 (B')^2-\tilde B^2
 \le 2\sum_{\text{近端点}}|b_i b'_i|\,|t_i-\bar t_i|
 \le 6K\gamma h^2 .
\]
若 \(B'>0\)，除以 \(B'+\tilde B\) 并用 (5)。若 \(B'=0\)，没有正的长度损失。两种情形均有
\[
           [B'-\tilde B]_+\le
             \frac{3K}{2\xi(1-\xi)}h^2\sqrt E ,
             \qquad [x]_+=\max(0,x).
 \tag{10}
\]

具体地，固定 \(J'=J\) 在前两层上的限制。令
\(L'=\|\Pi_2\widehat{\mathcal R}Jw\|\)。在第三层选 \(J'\) 使
\((J')^\top\widehat{\mathcal R}Jw\) 的第三层分量与原目标第三层同向，长度为 \(\min(B',L')\)。若目标为零就令该投影为零。增加一份零输入的直和空间即可容纳未投出的余量。此选择只针对固定的理想向量作一次，得到的 \(J'\) 对任意实际输入均保持分层等距。因为 \(L'\ge\|\Pi_2J^\top\widehat{\mathcal R}Jw\|\)，改选投影不会增大 (9) 的误差。另由
\[
 [B'-L']_+\le [B'-\tilde B]_+
                    +\|\Pi_2(J^\top\widehat{\mathcal R}Jw-\tilde v)\|
\]
及前两层的误差，按欧氏范数的三角不等式合并。具体地，若前两层误差为 \(a\)，临时第三层误差为 \(b\)，式 (10) 右侧为 \(D\)，则总误差至多 \(\sqrt{a^2+(b+D)^2}\le\sqrt{a^2+b^2}+D\)。这样 \(2h^2\sqrt E\) 只计一次，得到
\[
 \|\big((J')^\top\widehat{\mathcal R}J-\mathcal R\big)w\|
     \le \varepsilon_n\sqrt E,\qquad
 \varepsilon_n=\min(2/n,C/n^2).
 \tag{11}
\]

**拼接含义。** 对任意实际输入，先用 \(J\) 保持各层长度，再做真实的一轮分配。把输出分解到 \(J'\) 的像及其正交补上。这两个分支的三层质量逐层相加就是原输出质量，因为 \(J'\) 保持三层。对各分支分别作置换平均后，Gram 的相加与等距拼接保证这一步可行。保留分支的向量由收缩算子 \((J')^\top\widehat{\mathcal R}J\) 描述，正交补上的分支此后闲置。这些矩阵用于表示质量约束，不要求物理查询能对输入标签作任意线性变换。

## 5. 余下各轮的总误差

首轮之后保留原临界轨道的质量。对第二轮至末轮的每个直和项作第 2 至 4 节的处理。各项误差平方相加，每轮在理想输入上的误差至多 \(\varepsilon_n\)。用原先保持三层的正交映射连接保留分支。因为每个压缩算子范数至多一，实际保留向量与理想向量的距离每轮至多增加 \(\varepsilon_n\)。记终点理想单位向量为 \(w_T\)，保留分支的次归一化向量为 \(v_T\)。则
\[
                 \|v_T-w_T\|\le e_n=(T-1)\varepsilon_n . \tag{12}
\]
这里首轮后的理想质量如何获得，见第 6 节。所有分支的末态质量之和记为 \(z\)，总质量为一。若 \(T=1\)，直接取 \(e_n=0\)。

**保证正确。** 记 \(B=\Pi_0-\Pi_1/k,\ G=I-B\succeq0\)。临界轨道满足 \(\langle w_T,Bw_T\rangle=0\)，且 \(\|G w_T\|^2\le K/k\)。后一点由 \(\|\Pi_0 w_T\|^2=\|\Pi_1 w_T\|^2/k\le1/K\) 得到。由于正交补分支对 \(G\) 的贡献非负，
\[
 s(z)=z_0-z_1/k
 \le 1-\langle v_T,Gv_T\rangle
 \le 2\sqrt{K/k}\ e_n .
 \tag{13}
\]
最后一步使用 \(G\) 的二次项非负。

**一般目标。** 在理想终点选定[连续极限稿式 (11)](wide-limit.md)中使成功率取等的投影 \(\mathcal Q\)。按该式的读出公式，保留分支单独贡献至少
\[
                \|\mathcal Qv_T\|^2\ge A-2e_n .
\]
完整质量的读出贡献不低于各分支贡献之和，因为可以保留正交标签。因此当 \(A<1\) 时
\[
       \frac{k}{K}\big(\sqrt{z_0}-\sqrt{z_1/k}\big)^2
                         \le 1-A+2e_n . \tag{14}
\]

## 6. 首轮把临界质量与额外分支一起实现

设 \(M\) 为准备使用的整数预算，\(cn<M<Kn/2\)，记
\[
 d=M-cn,\qquad p_c=1-2c/K,\qquad p_M=1-2M/(Kn).
\]
令 \(x=(X,1-X-R,R)\) 是连续临界轨道的首轮质量。必有 \(X\ge p_c^2\)。置 \(\lambda=p_M^2/X\in(0,1)\)。若 \(d\ge K/(2n)\)，则
\[
 \frac{1-\lambda}{\lambda}\ge \frac{4d}{Knp_c}\ge\frac{4d}{Kn},
 \qquad 1-\lambda\ge\frac{2d}{Knp_c}\ge\frac1{n^2}.
 \tag{15}
\]
这里对 \(u=2d/(Knp_c)\in(0,1)\) 使用 \(\lambda\le(1-u)^2\)、\((1-u)^{-2}\ge1+2u\)。

有一个有限满槽首轮可实现质量
\[
            \lambda x+(1-\lambda)(0,1-v,v),\qquad 0\le v\le1 .
 \tag{16}
\]
额外分支可以在剩余轮次内保持第一层为零，最终第二层质量至少为 \(\sigma\)。下面分别证明。

令 \(\rho=M/n,\ a=\lfloor\rho\rfloor,\ h_0=\rho-a,\ r^2=4h_0(1-h_0)/K\)。满槽首轮第三层区间为 \([r^2,R_{\max}]\)。均衡分配的整数误差给出
\[
 R_{\max}=1-p_M^2-\frac{4j(K-j)}{K^2 n^2}
                \ge1-p_M^2-\frac1{n^2},\qquad j=M\bmod K .
\]
因此由 (15) 有 \(\lambda R\le\lambda-p_M^2\le R_{\max}\)。另一方面，[门槛稿式 (5)](capacity-threshold.md) 是所有连续分配的支撑不等式，故
\[
 X+\frac{p_M}{1-h_0}R\ge p_M^2+\frac{p_M}{1-h_0}r^2 .
\]
取 \(Y=\max(r^2,\lambda R)\)。满槽可实现 \(Y\)，且
\[
 v=\frac{Y-\lambda R}{1-\lambda}
 \le r^2+p_M(1-h_0)
 =(1-h_0)(1-2a/K+2h_0/K)=:\Gamma(\rho) .
\]
当 \(a=0\)，有 \(1-\Gamma(\rho)=\rho(1-2/K+2\rho/K)\ge2c^2/K\)。当 \(a\ge1\)，有
\[
 1-\Gamma(\rho)=2a/K+h_0(1-2(a+1)/K)+2h_0^2/K\ge1/K ,
\]
因为 \(2a\le K-1\)。故保持额外分支闲置即可保证其第二层质量至少为 \(\min(1,c^2)/K\)。

当 \(T\ge2,c\ge1\) 时，还可用[满槽构造第 3 节](wide-first.md)在一轮内转到纯第二层。当 \(h_0=0\)，有 \(Y=\lambda R\)，故 \(v=0\)。当 \(h_0>0\)，有 \(h_0\ge1/n\) 且 \(a\ge1\)，故
\[
        \Gamma(\rho)\le 1-h_0\le1-1/n
        \le1-(n\bmod2)/n^2 .
\]
同一构造仍适用。该额外分支只在第二轮使用至多 \(n\le M\) 个槽，随后闲置。

实际网格上的首轮实现 (16) 的混合质量。理想质量 \(x\) 只需作为其中一条归一化支路出现。由置换平均后的 Gram 等式，首轮质量相等即允许按 (16) 等距拆分，主分支以权重 \(\lambda\) 接上第 5 节的轨道。设混合后的末态为 \(z'\)。由额外分支的第一层质量为零、最终第二层质量至少 \(\sigma\)，有
\[
 \begin{aligned}
 s(z')&\le\lambda s(z)-(1-\lambda)\sigma/k,\\
 [g(z')]_+&\le\sqrt\lambda\,[g(z)]_+,\qquad
 g(z)=\sqrt{z_0}-\sqrt{z_1/k}.
 \end{aligned} \tag{17}
\]
若 \(s(z')\le0\)，可再与全程闲置混合到保证正确。

## 7. 合并常数与边界

首先，\(\lfloor Kn/2\rfloor\) 个槽总能在一轮内保证正确。取集中分配，有 \(p_M^2\le1/(Kn)^2,\ r^2\le1/K\)，故 \(Kp_M^2+r^2\le1\)，即 \(s\le0\)。与闲置混合即可。若 \(n<8\)，有 \(D_A\min(2,C/n)=2D_A\ge4K>Kn/2\)，所以 (2) 直接成立。

以下设 \(n\ge8\)。取 \(M=\lceil cn+D_A\min(2,C/n)\rceil\)，若它已不小于 \(\lfloor Kn/2\rfloor\)，仍使用上段结论。否则
\[
          d\ge D_A\min(2,C/n)=D_A n\varepsilon_n\ge K/(2n).
\]
这同时覆盖 (8) 与 (15)。若 \(A=1\)，则
\[
 \frac{1-\lambda}{\lambda}\frac{\sigma}{k}
 \ \ge\ \frac{4D_A\sigma}{Kk}\varepsilon_n
 \ \ge\ 2\sqrt{K/k}(T-1)\varepsilon_n.
\]
代入 (13)、(17) 即可保证正确。若 \(A<1\)，则
\[
 (1-A)\frac{1-\lambda}{\lambda}
          \ge 2(T-1)\varepsilon_n .
\]
代入 (14)、(17) 得 \(k[g(z')]_+^2/K\le1-A\)。这就证明 (2) 的上界，下界来自网格包含于连续域。

最后，当 \(T\ge2\) 时，由[全局段的可达角](para-global.md)，
\[
             c\le K\sin^2(\pi/(4T))\le K\sin^2(\pi/8).
\]
令均匀层长度达到零，再与闲置混合即可。若 \(c>1\)，必有 \(K\ge7\)。此时 \(A=1\) 给出 \(\sigma=1,\ D_A=U/2\)，故定理 1 随定理 2 成立。

本证明没有使用临界向量各分量的正下界。额外槽数趋于零的量是上整符号内的实数修正项，整数差 \(M_A(n)-\lceil cn\rceil\) 仍可能为一。
