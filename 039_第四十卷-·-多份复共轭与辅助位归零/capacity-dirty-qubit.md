# 允许辅助态携带未知门信息时，基础四门恰需五次调用

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[四次研究计划](plan-unequal-dirty-qubit.md)，接续[五次清洁下界](capacity-synthesis-five.md)。本地理论稿，待独立复核。

## 1. 结论

未知门 \(U\) 是任意单比特酉门。每次调用原样正向作用在一个单比特上，不给受控版本，不给逆门。先允许任意有限个初始化为零的工作位，固定顺序的酉电路。现在只要求数据位精确恢复，允许输出辅助态依赖于未知门，即

\[
        |0\cdots0\rangle|\psi\rangle
             \longmapsto |g(U)\rangle\,U^\dagger|\psi\rangle,
             \qquad \|g(U)\|=1 .
\]

整体相位吸收到辅助态内。不允许辅助态依赖数据输入。若仅要求数据通道为逆门，则由每个纯态输出为纯态，再对两基态之和应用线性性，自动得到这种形式。

**定理。** 使用 \(X,\mathrm{CX},\mathrm{CCX},H\otimes H\) 四种固定门时，上述任务的最少调用次数为 **五次**。允许有限次计算基测量和依记录作经典控制，计最坏分支的调用数，答案仍为五次，允许记录的分布依赖 \(U\)。与[七次清洁反演](capacity-synthesis-seven.md)相比，允许最终保留辅助态节约两次。这里的五次上界给出有限维精确 Gram 证书和到局域门的综合依据，没有优化线路宽度或门数。

更一般地，基础四门外可用任意有限个已知酉门，令 \(D=\mathbb Z[1/2]\)，令 \(A\) 为从 \(D\) 加入每个已知门内部成对条目乘积的实部 \(\operatorname{Re}(u_i\overline{u_j})\) 所生成的环。在[辅助门分类稿](capacity-synthesis-class.md)的模型中，有

| 允许的工作空间输出 | \(1/3\in A\) | \(1/3\notin A\) |
|---|---:|---:|
| 可依赖未知门 | 4 | 5 |
| 纯酉电路，全部归零 | 5 | 7 |

第二行由前稿给出。本章证明第一行。直接关于四种基础门的结果不依赖一般已知门的算术分类。

**已有结论。** 不限制已知门时，四次确定性反演见 [Yoshida、Soeda 与 Murao](https://arxiv.org/pdf/2209.02907#page=4)，其具体方案用一次额外调用消去辅助态。[R. Chen 等预印本第 3.2–3.3 节](https://arxiv.org/pdf/2612.44117#page=12)用两阶矩约束研究达到 \(d^2\) 下界的线路，在四次单比特情形把末端表示限制到形状 \((3,2)\)。下文直接用单比特求导及圆上的 Fourier 展开证明所需的线性结论。为得到四门下界，只在前两次调用保留算术限制。补出的第五次调用前后所加的固定操作无须能用四门实现。

## 2. 四次反演的最终辅助态必在线性空间中

下界只看 \(U\in\mathrm{SU}(2)\)。把数据输入的两列组成矩阵，每个辅助坐标 \(\nu\) 对应一个两阶切片。记 \(F(U)\) 为最终矩阵，\(A_j(U)\) 为第 \(j\) 次调用前的矩阵。可用固定交换把每次查询端口放在同一位。此节内积逐点计算，**不对 \(U\) 积分**，

\[
       \langle M,N\rangle=\tfrac12\sum_\nu
                           \operatorname{tr}(M_\nu^\dagger N_\nu).
\]
每个等距的两列范数为一。取三种 Pauli 矩阵 \(\sigma_1,\sigma_2,\sigma_3\)，定义
\[
 D_a f(U)=\frac1{\mathrm i}\left.\frac{d}{dt}
                   f(e^{\mathrm it\sigma_a}U)\right|_{t=0},\qquad
 \mathcal K F=\sum_{a=1}^3(D_a F)\sigma_a .
\]
右乘发生在数据输入列，故 \(\mathcal K\) 与所有固定的输出侧等距交换。对一次调用 \(M\mapsto UM\)，由
\(\sum_a \sigma_a N\sigma_a=2\operatorname{tr}(N)I-N\) 得
\[
 \mathcal K(UM)_\nu
     =U(\mathcal K M)_\nu+2\operatorname{tr}(UM_\nu)I-UM_\nu.          \tag{1}
\]
因此每次调用使 \(\langle M,\mathcal K M\rangle\) 增加
\(\sum_\nu|\operatorname{tr}(UM_\nu)|^2-1\)。初值为零。末态切片为 \(F_\nu=g_\nu(U)U^\dagger\)，故
\[
   ((\mathcal K+3)F)_\nu=\sum_a(D_a g_\nu)U^\dagger\sigma_a,\qquad
   \langle F,\mathcal K F\rangle=-3 .
\]
相加得到任意 \(q\) 次反演的逐点等式
\[
            \sum_{j=1}^q\sum_\nu|\operatorname{tr}(U A_{j,\nu})|^2
                  = q-3.                                           \tag{2}
\]

对均匀的 \(U\in\mathrm{SU}(2)\)，第一项 \(j=1\) 的平均恰为一。因为 \(A_1\) 为固定等距且
\(\mathbb E\,\overline U_{ab}U_{cd}=\mathbf1_{a=c}\mathbf1_{b=d}/2\)，可直接用两复坐标的三维单位球面分布积分。由此 \(q\ge4\)，零次调用也显然不可能。若 \(q=4\)，连续性与非负性迫使 \(j\ge2\) 的所有迹处处为零，且第一项处处为一。

由式 (1)，第一次调用后 \(\mathcal K(UA_1)\) 的范数平方为
\(1+2\sum_\nu|\operatorname{tr}(UA_{1,\nu})|^2=3\)。后面每次因迹为零，
\[
   (\mathcal K+j-1)(UA_j)=U(\mathcal K+j-2)A_j\qquad(j=2,3,4).
\]
由固定等距交换性及 \(\{U^\dagger\sigma_a\}_a\) 在半迹内积下正交归一，得
\[
                     \sum_a\|D_a g(U)\|^2
                        =\|(\mathcal K+3)F(U)\|^2=3.                 \tag{3}
\]

为看清等号的含义，取任意单位向量 \(n\in\mathbb R^3\)，令 \(\sigma_n=\sum n_a\sigma_a\)，相应方向导数为 \(D_n\)。对每个 \(U\)，
\(g(e^{\mathrm it\sigma_n}U)\) 是有限 Fourier 和，因为
\(g_\nu(U)=\operatorname{tr}(F_\nu(U)U)/2\)。四次调用下 \(F(-U)=F(U)\)，所以 \(g(-U)=-g(U)\)，圆上只有奇频。由各频率的正交性，圆上导数的平均模平方至少是函数的平均模平方一。再对 \(U\) 积分，左乘保持球面均匀分布，得 \(\mathbb E\|D_n g\|^2\ge1\)。把 \(n\) 补成正交基，式 (3) 对这组方向也成立。三项积分之和为三，所以每个方向都取等。对每个固定的 \(n\)，各圆的超额是连续非负函数，故每条圆都取等，只有频率 \(1,-1\)。

特别地，经过 \(I\) 的圆上
\[
               g(\cos t\, I+\mathrm i\sin t\,\sigma_n)
                  =(\cos t)g(I)+(\mathrm i\sin t)D_n g(I).
\]
右侧关于四个实坐标 \((\cos t,n\sin t)\) 线性。这些坐标到两阶矩阵条目的换元可逆地复化，故有固定复矩阵 \(C\) 使
\[
                              g(U)=C\,\operatorname{vec}U
                              \quad (U\in\mathrm{SU}(2)).          \tag{4}
\]
这个结论没有假定辅助态处于某个特定的双比特空间，也没有假定每个四次方案都能原样追加一步清空。

## 3. 只在起始两次保持坐标限制就能排除四次

设固定酉的坐标均在共轭封闭且含 \(D\) 的子环 \(S\subset\mathbb C\)。令 \(P_a\) 依次为 \(I,X,Z,XZ\)。用两次双 Hadamard 产生十六种等幅分支 \(a,b\)。在每个分支把四次调用都替换成 \(P_a U P_b\)，数据输入前加 \(P_a\)，末端加 \(P_b\)。全是已知实符号置换的相干控制，原未知门仍只调用四次。

为核对相位，选 \(\gamma_a P_a\in\mathrm{SU}(2)\)，其中 \(\gamma_a\in\{1,\mathrm i\}\)。对 \(U\in\mathrm{SU}(2)\)，把分支内变量看成 \(V=\gamma_a\gamma_b P_a U P_b\) 不改变输出，因为四次调用给出的相位为 \((\gamma_a\gamma_b)^4=1\)。式 (4) 给 \(g(V)=\gamma_a\gamma_b C\operatorname{vec}(P_a U P_b)\)，而
\(P_b V^\dagger P_a=\overline{\gamma_a\gamma_b}U^\dagger\)，恰好抵消。于是新的辅助态为
\[
        \widetilde C\operatorname{vec}U=
          \tfrac14\sum_{a,b}|a,b\rangle C(P_b^\top\otimes P_a)
                                                   \operatorname{vec}U .
\]
这里按列堆叠。两边分别用 \(\frac14\sum_a P_a^\top M P_a=\operatorname{tr}(M)I/2\)，得
\(\widetilde C^\dagger\widetilde C=\operatorname{tr}(C^\dagger C)I_4/4=I_4/2\)，最后一步来自单位范数及 \(\|\operatorname{vec}U\|^2=2\)。

因此可用某个与 \(U\) 无关的酉，把该辅助态转成 \(\operatorname{vec}(\operatorname{adj}U)/\sqrt2\) 并将其余位置清空。这是因为两种线性映射的列 Gram 均为 \(I_4/2\)，普通正交补延拓即可。第五次对恰当的一位调用 \(U\)，将其变成 \(\operatorname{vec}I/\sqrt2\)，再取固定酉归零。**这一步允许任意复酉。**

所得五次电路在 \(\mathrm{SU}(2)\) 上相位恰为一，前两次调用连同到第三次前的固定操作仍在 \(S\) 中。[五次清洁下界第 6 节式 (13)](capacity-synthesis-five.md)在使用坐标环之前已证明，正向两次前缀 \(A_*(U)\) 满足
\[
  A_{*,\nu}(U)=\tfrac23\big[(\det U)M_\nu-
               (\operatorname{adj}U)(\operatorname{adj}M_\nu)(\operatorname{adj}U)\big],
       \qquad \sum_{\nu,i,j}|(M_\nu)_{ij}|^2=\tfrac32 .
\]
此处用 \(A_*\) 表示完整的正向前缀。式子对全部复二阶矩阵成立。取四个矩阵单位，就知道 \(M_\nu\) 各条目都在 \(3S\) 内，从而 \(3/2\in9S\)，即 \(1/3\in S\)。因此 \(S=D\) 不可能只用四次。这个论证完全不要求第五次前后的已知酉在 \(S\) 中。

若有测量且最多四次，把所有结果相干记录，所有丢弃位保留。已知操作按历史作块对角控制，仍在 \(S\) 中。停机较早的支路在余下时隙对新零位调用未知门，保留全部结果。用固定受控交换将各分支端口对齐即可。最终数据通道仍为纯酉，辅助态因而仍可写成上述 \(g(U)\)，包括概率依赖 \(U\) 的记录。故同一矛盾适用。

## 4. 五次上界的有限证书怎样解释成电路

以下给出一组有理 Gram 矩阵，附录用纯 Python 整数与分数核验。这里需要同时解决 Gram 条件与坐标行生成的 \(D\) 模，不能只由 Gram 相等断言可综合。

记 \(\mathcal P_t\) 为两阶矩阵四个条目的 \(t\) 次齐次多项式，系数在 \(D\)。用单项式作基，设
\[
 \begin{split}
   \mathcal Y_t &= \mathcal P_t^{1\times2},\\
   \mathcal Z_t &= \mathcal P_t^{2\times2}\qquad(0\le t\le3),\\
   \mathcal Z_4 &=\{F\in\mathcal P_4^{2\times2}:
                            y^\top F(xy^\top)x\equiv0\}.
 \end{split}                                                     \tag{5}
\]
前五个矩阵 \(G_t,\ 0\le t\le4\) 视作展开后的矩阵多项式切片的 Gram。若
\(G_t=\sum_\nu \operatorname{coeff}(F_\nu)^\top\operatorname{coeff}(F_\nu)\)，定义
\[
 \mathcal L_t(Q;X,Y)=\sum_\nu F_\nu(X)^\top Q F_\nu(Y) .
\]
这里 \(X,Y\) 是独立形式矩阵，\(Q\) 为任意两阶矩阵。定义按 \(G_t\) 条目线性延拓即可，不需要先找到分解。形式转置只比较实系数，取物理内积时代 \(X=\overline U,\ Y=U\)。最后一项 \(G_5\) 的坐标为标量四次式，若分解为 \(\{g_\nu\}\)，则写 \(K(X,Y)=\sum_\nu g_\nu(X)g_\nu(Y)\)。置 \(W=X^\top Y\)，需要
\[
 \begin{split}
  \mathcal L_0(I)&=I,\\
  \mathcal L_t(W)&=\mathcal L_{t+1}(I)\qquad(0\le t<4),\\
  \mathcal L_4(W)&=K(X,Y)(\operatorname{adj}X)^\top
                                      \operatorname{adj}Y .
 \end{split}                                                      \tag{6}
\]
这些是系数恒等式。每次调用前的切片为 \(F_\nu(U)\)，调用后为 \(U F_\nu(U)\)，因此式 (6) 给出了各段固定操作两侧完整系数列的 Gram 相等。结尾形式为 \(g_\nu(U)\operatorname{adj}U\)，在酉矩阵上得到逆门，\(\det U\) 并入辅助态。归一性也直接由式 (6) 得到。

附录逐一核对 \(G_t\) 为实对称半正定、所有条目在 \(D\)、秩分别为
\[
                       4,\quad16,\quad40,\quad80,\quad104,\quad35 .
\]
前四个和最后一个满秩。\(G_4\) 的每一行都在式 (5) 的核中。限制 \(F\mapsto y^\top F(xy^\top)x\) 满射到两组变量各五次的双齐次式，因为给定单项式可以先抽出一项 \(y_qx_i\)，再把其余四个 \(x\) 与四个 \(y\) 配成矩阵条目。故核的有理维数为 \(4\binom73-6^2=104\)。由[行模分解判据](capacity-witness-candidates.md)，可对每个 \(G_t\) 取二进有理坐标因子，使因子行恰生成整个饱和模，分别为式 (5) 的各 \(\mathcal Z_t\) 及 \(\mathcal P_4\)。具体地，取饱和模行基 \(P\)，它在 \(D\) 上有右逆 \(J\)。所以限制 Gram \(J^\top G_t J\) 的条目仍在 \(D\)，并且正定，满足该判据。

下面逐处比较物理坐标行模。一个切片贡献两行，门前两行从 \(F\) 取，门后从 \(UF\) 取。对 \(0\le t\le3\)，所有门前行生成 \(\mathcal Y_t\)，门后行生成 \(\mathcal Y_{t+1}\)。后一个结论只需给目标单项式选出一个矩阵条目 \(U_{a b}\)，将余项放入 \(F\) 第 \(b\) 行的相应列，即可从 \(UF\) 的第 \(a\) 行得到。初始两列的坐标行模正好是 \(\mathcal Y_0\)。

在 \(t=4\)，\(\mathcal Z_4\) 包含所有 \((\operatorname{adj}U)P(U)\) 和 \(P(U)\operatorname{adj}U\)，其中 \(P\) 为任意三次矩阵多项式。第一类的行生成全部 \(\mathcal Y_4\)，因为经典伴随条目遍历带符号的四个变量。门后行模恰为
\[
                         \mathcal Y_4\,\operatorname{adj}U .         \tag{7}
\]
包含这一模可用第二类，因 \(UP(U)\) 的行生成全部 \(\mathcal Y_4\)。反向包含是因为式 (5) 使 \(UF(U)U\) 在秩一上恒零，各条目均可在 \(D\) 上除以 \(\det U\) 而无余项。直接用 \(U_{00}U_{11}\mapsto U_{01}U_{10}\) 消元，余下的同次单项式在 \(U=xy^\top\) 代入后互异，因为行列次数给定时，最小的对角配对数是唯一的。写 \(UF(U)U=(\det U)P_4(U)\)，右乘经典伴随即可得到 \(UF(U)=P_4(U)\operatorname{adj}U\)。式 (7) 同样是最终标量因子乘经典伴随的坐标行模。

所以每处已知操作的两侧既有相同 Gram，又有相同行模。由[同时转换定理](capacity-alignment-module.md)，统一补零后每处都可用基础四门实现。坐标列以单项式和数据输入为下标，仅用于系数核验，实际电路不需要知道未知矩阵的条目。每个切片的两行放在同一端口位的两个位置，调用一次 \(U\) 就同时左乘全部切片。没有调用受控未知门。

## 5. 一般辅助门及四次上界

按[辅助门分类稿第 2 节](capacity-synthesis-class.md)，逐个把 \(m\) 阶已知门 \(V\) 换成 \(V/\rho\)，其中 \(\rho^m=\det V\)。取这些新矩阵的条目、复共轭及 \(D\) 所生成的环 \(S\)，有
\(S\cap\mathbb Q=A\cap\mathbb Q\)。逐条经典记录重定相位不影响最终数据通道，若提供的已知门本身有受控版本则作为完整原语分别处理。因此第 3 节的四次必要条件是 \(1/3\in A\)。

若 \(1/3\in A\)，使用[分类稿第 3 节](capacity-synthesis-class.md)的九等分构造，在第五次之前提前读出数据。沿用[七次电路](capacity-synthesis-seven.md)的记号 \(U_j=P_j U P_j^\top,\ A_0=\operatorname{adj}U,\ \delta=\det U\)。第一次调用产生四种伴随各一条 \(1/2\)。随后两次调用取三组 \(a=1/2,b=1/6\)，每组得到目标型一条 \(1/2\) 和其余三型各一条 \(1/6\)。将每条目标九等分后，第二轮有九组 \(a=b=1/6\)。做完这轮的第一次调用，共四次。每组位置 \(j\) 的数据矩阵恰为
\[
                          \frac{\delta}{6}\, U_j A_0 .
\]
令 \(U=\sum_k u_k P_k\)，则 \(\sum_k|u_k|^2=1\)。因 \(P_jP_kP_j^\top\) 只是给 \(P_k\) 乘一个二比特 Walsh 符号，在组内做双 Hadamard 并按需交换两位，得到 \((\delta/3)u_k P_k A_0\)。按 \(k\) 条件作用 \(P_k^\top\)，数据即为所需逆门，另有共同相位 \(\delta^2\)。九个组的均匀叠加和四个系数 \(u_k\) 可以保留。九等分操作来自辅助门库的有理综合，不需要未知门。式 (2) 已排除三次或更少，结合第 4 节得表中第一行。

## 6. 五次证书的构造和复算

下面完整给出式 (6) 的一份精确证书。采用两组有理矩阵 \(B_t,N_t\) 的仿射组合
\[
       G_t=\frac{1040625 B_t+7951 N_t}{1048576}.
\]
\(B_t\) 取对称张量分块，其公共分母的奇数部分是 \(9375\)，故第一个分子取 \(111\times9375\)。附录中的 P 函数是对具有指定行、列中一的个数的乘积单项式求和，再乘适当行列式。vec 加入一个输入列与查询行，分别用两种对称组合。spec 是逐层完整的整数参数。它们只用于短写矩阵条目，正确性不依赖猜测这些参数的最优性，也不需要引用表示分解定理。

\(N_t\) 给出一组不要求正性的二进有理线性解。记 \(T=\operatorname{tr}W/2,\ d=\det W,\ H=(\operatorname{adj}X)^\top\operatorname{adj}Y\)，\(Q'=Q-(\operatorname{tr}Q)I/2\)。对应的 \(\mathcal L_t(Q)\) 依次为
\[
 \begin{array}{ll}
 0&(\operatorname{tr}Q)I/2,\\
 1&(\operatorname{tr}Q)TI/2-YQ'X^\top+\operatorname{tr}(WQ')I/2,\\
 2&\operatorname{tr}((\operatorname{adj}W)Q)H/2,\\
 3&(\operatorname{tr}Q)dH/2,\\
 4&d\operatorname{tr}((\operatorname{adj}W)Q)H/2 .
 \end{array}
\]
最后 \(K=d^2\)。例如 \(H=2TI-YX^\top\)，用两阶 Cayley–Hamilton 恒等式即得第一层代 \(Q=W\) 等于 \(TH\)。附录直接检查组合后的 \(G_t\)，不假定任一分项能独立综合为线路。

表中“阶数”为包括零行的矩阵阶数。“分母”是该矩阵全部条目的最小公分母。

| \(t\) | 阶数 | 秩 | 非零条目 | 分母 |
|---:|---:|---:|---:|---:|
| 0 | 4 | 4 | 4 | 2 |
| 1 | 16 | 16 | 36 | 4,194,304 |
| 2 | 40 | 40 | 136 | 8,388,608 |
| 3 | 80 | 80 | 360 | 16,777,216 |
| 4 | 140 | 104 | 776 | 8,388,608 |
| 5 | 35 | 35 | 57 | 8,388,608 |

**复算方法。** 下方完整代码可直接交给 Python 3.9 或以上版本，使用标准库，保留断言。矩阵元 \(U_{ij}\) 编码为 \(2i+j\)，单项式用排好序的编号元组表示。各行依次输出层号、秩、非零数和分母。exact 先统一清分母，再做对称消元。严格正主元给出正比例的 Schur 补，零主元只在对应剩余行全零时略过，负主元判失败。support 检查全部行是否满足式 (5)，sides 和 goal 逐项比较式 (6)。程序没有数值容差，也没有使用优化器。此项复算验证的是有限证书，未展开最终综合电路或进行量子硬件实测。

~~~python
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from math import comb as C, lcm
from functools import lru_cache
I = range(2)
def key(*args):return tuple(sorted(x for g in args for x in g))
def delta(P):
    z=defaultdict(int)
    for m,c in P.items():
        z[key(m,(0,3))]+=c
        z[key(m,(1,2))]-=c
    return {m:a for m,a in z.items() if a}
@lru_cache(None)
def P(t,j,a,b):
    z=defaultdict(int)
    for r in product(I,repeat=j):
        if sum(r)!=a: continue
        for s in product(I,repeat=j):
            if sum(s)==b:z[tuple(sorted(2*x+y for x,y in zip(r,s)))]+=1
    for _ in range((t-j)//2):z=delta(z)
    return z
def vec(t,j,l,k,m,n):
    V={}
    for q,i in product(I,repeat=2):
        a=m+(l<j)-i; b=n+(k<j)-q
        x=1 if j<l else (j-m if i else -m-1)
        y=1 if j<k else (j-n if q else -n-1)
        for z,c in P(t,j,a,b).items():V[q,i,z]=c*x*y
    return V
def plus(G,v,w,c):
    for a,r in v.items():
        for b,s in w.items():G[a,b]+=r*s*c

def gram(t,blocks):
    G=defaultdict(Q)
    def add(l,k,j,y,w):
        for m,n in product(range(l+1),range(k+1)):
            v1=vec(t,j,l,k,m,n);v2=vec(t,y,l,k,m,n)
            plus(G,v1,v2,w/(10000*(l+1)*(k+1)*C(l,m)*C(k,n)))
            if j!=y:plus(G,v2,v1,w/(10000*(l+1)*(k+1)*C(l,m)*C(k,n)))
    for l,k,j,a in blocks[0]:
        assert abs(l-j)==abs(k-j)==1 and j%2==t%2 and j<=t and a>0
        add(l,k,j,j,Q(2*(j+1)*a,(j*(j+1))**((l<j)+(k<j))))
    for l,a,b,h in blocks[1]:
        p=l*(l+2);d=(l+1)**2*h-p*a-b
        assert d*d<4*p*a*b
        add(l,l,l-1,l-1,Q(2*l*a))
        add(l,l,l+1,l+1,Q(2*b,(l+1)**2*(l+2)))
        add(l,l,l-1,l+1,Q(d,(l+1)*(l+2)))
    return {a:c for a,c in G.items() if c}

spec=[
    ([(1,1,0,10000)],[]),
    ([(0,0,1,100),(0,2,1,2400),(2,0,1,7410),(2,2,1,90)],[]),
    ([(1,3,2,300),(3,1,2,48),(3,3,2,32)],[(1,7510,2110,2820)]),
    ([(0,0,1,50),(0,2,1,6750),(2,0,1,2668),(2,4,3,272),(4,2,3,5),(4,4,3,25)],[(2,200,30,170)]),
    ([(1,3,2,500),(3,1,2,100),(3,5,4,180),(5,3,4,24)],[(1,2718,6310,186),(3,75,93,96)])]

def garbage():
    G=defaultdict(Q)
    for j,p in [(0,8842),(2,858),(4,300)]:
        for m,n in product(range(j+1),repeat=2):
            v=P(4,j,m,n)
            plus(G,v,v,Q(p,10000*(j+1)*C(j,m)*C(j,n)))
    return {a:c for a,c in G.items() if c}

def sides(G):
    L=defaultdict(Q);R=defaultdict(Q)
    for ((q,i,a),(r,j,b)),v in G.items():
        if q==r:L[(i,a),(j,b)]+=v
        for h in I:
            R[(i,key(a,(2*h+q,))),(j,key(b,(2*h+r,)))]+=v
    return L,R

def goal(G):
    H=defaultdict(Q)
    for ((a,b),v) in G.items():
        for h,i,j in product(I,repeat=3):
            H[(i,key(a,(3-2*i-h,))),(j,key(b,(3-2*j-h,)))]+=(-1)**(i+j)*v
    return H
def eq(L,R):
    z={k:L.get(k,0)-R.get(k,0) for k in set(L)|set(R)}
    err=[(k,e) for k,e in z.items() if e]
    assert not err

def signed():
    W={(a,b):[ ((2*h+a,), (2*h+b,), Q(1)) for h in I] for a,b in product(I,repeat=2)}
    T=[(p,q,c/2) for i in I for p,q,c in W[i,i]]
    H={(i,j):[((3-2*i-h,), (3-2*j-h,),Q((-1)**(i+j))) for h in I] for i,j in product(I,repeat=2)}
    def lift(S):return [(key(p,a),key(q,b),u*x*y)for p,q,u in S for a,x in P(2,0,0,0).items() for b,y in P(2,0,0,0).items()]
    D=[defaultdict(Q) for _ in range(6)]
    for a,b,i,j in product(I,repeat=4):
        def inc(t,S,z):
            for p,q,c in S:D[t][(a,i,p),(b,j,q)] += c*z
        inc(0,[((),(),Q(1))],Q((a==b)*(i==j),2))
        # Coefficient of the matrix unit E_ab after removal of half the trace.
        for d,e in product(I,repeat=2):
            x=Q((d==a)*(e==b))-Q((a==b)*(d==e),2)
            inc(1,[((2*j+e,), (2*i+d,), Q(1))],-x)
            inc(1,W[e,d],x*Q(i==j,2))
        inc(1,T,Q((a==b)*(i==j),2))
        S=[(key(p,r),key(q,s),v*u*Q((-1)**(a+b),2)) for p,q,v in W[1-a,1-b] for r,s,u in H[i,j]]
        inc(2,S,1);inc(4,lift(S),1)
        inc(3,lift(H[i,j]),Q(a==b,2))
    plus(D[5],P(4,0,0,0),P(4,0,0,0),Q(1))
    return D

def mix(g,s,b=20):
    a=9375*((2**b)//9375)
    z={}
    for k in set(g)|set(s):
        v=a*g.get(k,0)+(2**b-a)*s.get(k,0)
        if v:z[k]=Q(v,2**b)
    return z

def exact(g):
    # Fraction-free symmetric elimination, dropping only zero residual rows.
    ids=sorted({x for pair in g for x in pair})
    den=lcm(*(x.denominator for x in g.values()))
    assert den&(den-1)==0
    A=[[int(g.get((i,j),0)*den) for j in ids] for i in ids]
    assert A==list(map(list,zip(*A)))
    n=len(A);d=1;rk=0
    for j in range(n):
        if not A[j][j]:
            assert not any(A[j][i] for i in range(j,n))
            continue
        z=A[j][j]
        if z<0:return -1
        for r in range(j+1,n):
            for c in range(j+1,n):
                q=z*A[r][c]-A[r][j]*A[j][c]
                assert q%d==0
                A[r][c]=q//d
        d=z;rk+=1
    return rk

def support(g):
    sums=defaultdict(Q)
    for (row,(q,i,m)),c in g.items():
        a=i+sum(u//2 for u in m)
        b=q+sum(u%2 for u in m)
        sums[row,a,b]+=c
    assert not any(sums.values())

if not __debug__: raise RuntimeError("assertions required")
G=[gram(t,x) for t,x in enumerate(spec)]+[garbage()]
S=signed()
p={((i,()),(i,())):Q(1) for i in I}
for t,(g,s) in enumerate(zip(G,S)):
    z=mix(g,s)
    for pair,x in z.items():
        assert type(x) is Q
        for label in pair:
            if t<5:
                q,i,m=label
                assert q in I and i in I
            else:m=label
            assert len(m)==min(t,4) and m==tuple(sorted(m))
            assert all(u in range(4) for u in m)
    if t<5:
        l,r=sides(z)
        eq(l,p)
        p=r
        if t==4:support(z)
    else:eq(goal(z),p)
    rank=exact(z)
    assert rank==[4,16,40,80,104,35][t]
    den=lcm(*(v.denominator for v in z.values()))
    assert den<=(1<<24)
    print(t,rank,len(z),den)
~~~
