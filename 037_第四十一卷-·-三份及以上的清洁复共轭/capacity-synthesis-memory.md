# 辅助态可以留下时，未知酉门精确复共轭恰需多少次查询

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[研究计划](plan-unequal-synthesis-memory.md)。本地理论稿，待独立复核。

## 1. 留下两份与数据分离的态

设 \(d=2^h,\ h\ge1\)，未知酉门 \(U\) 只允许正向调用。其余操作仅用 \(X,\mathrm{CX},\mathrm{CCX},H\otimes H\)，从零辅助位出发。记
\[
    \lvert\Omega_U\rangle=d^{-1/2}\sum_{r,c=1}^{d} U_{rc}\lvert r,c\rangle .
\]
**定理。** 若 \(d\ge4\)，允许末端留下任意环境态时，精确复共轭信道恰需 \(d+1\) 次正向调用。下界容许有限测量、丢弃寄存器和有限经典控制，按最坏调用次数计算，不允许后选择。上界有固定酉电路使用 \(d+1\) 次正向调用，精确实现
\[
 \lvert0\rangle_{\rm aux}\lvert\psi\rangle
      \longmapsto
 \lvert0\rangle_{\rm work}
 \lvert\Omega_U\rangle^{\otimes2}
          (\det U)\overline U\lvert\psi\rangle .                   \tag{1}
\]
任何参考系统与数据的纠缠仍受同一个数据酉门作用。丢弃两份 \(\lvert\Omega_U\rangle\) 即得到逐项复共轭的精确信道。这里并未把它们清零，不能直接当作[清洁反演方案](capacity-synthesis-amplify.md)中所需的子程序。

例如未知两比特门只用五次调用便可按式 (1) 共轭。[清洁次数定理](capacity-synthesis-minors.md)在只用四门时给出清洁最优值七次，并且即使允许丢弃工作位也排除了三次。本章还排除四次。一般维数只需同一份四阶的有限域秩证书，证明见第 5 至 8 节。单比特例外，此时一次即够，由 \(XZ\) 共轭即可。

## 2. 交错的参考张量

沿用[两组反对称张量第 2、3、6 节](capacity-synthesis-determinant.md)的多项式拼接法。写 \(D=\mathbb Z[1/2]\)，\(m=d-1\)。令
\[
 E e_j=(-1)^j w_{[d]\setminus\{j\}},\qquad
         B=\sum_{c\in[d]}\lvert c,c\rangle,\qquad
 W=E\otimes B\otimes B.
\]
这里 \(e_j\) 是第 \(j\) 个坐标列，\(w_A\) 是用 \(A\) 中所有指标构造的未归一化交错张量。共有 \(m+2\) 个可查询位置，取交错张量的全部位置与两份 \(B\) 各自的第一位置。其余两个位置只记录列。令
\[
 V(X)_{ij}=(-1)^{i+j}\Delta_{[d]\setminus\{i\},[d]\setminus\{j\}}(X),
 \qquad B_X=\sum_{r,c}X_{rc}\lvert r,c\rangle.
\]
当所有位置都已作用 \(X\) 后，参考矩阵变成
\(EV(X)\otimes B_X\otimes B_X\)。初始 \(W^\top W=c_0 I_d\)，其中 \(c_0=m!d^2\)。

列出任意已查位置集合、下个可查询位置及其余所有坐标的三元组。每个三元组给出一组查询前行 \(f_b(X)\) 和查询后行 \(g_a(X)=\sum_b X_{ab}f_b(X)\)，从相应参考矩阵取坐标即可。选两组三元组的线性组合 \(L,R\)，以同一查询坐标配对，产生一次核转移
\[
 \sum_b f^L_b(X)^\top f^R_b(Y)
            \quad\longmapsto\quad
 \sum_a g^L_a(X)^\top g^R_a(Y).                                   \tag{2}
\]
允许在每层把若干这种转移作 \(D\) 线性组合，暂不要求左右相同。目标是把各层的核精确相接，首尾核为
\[
       I_d,\qquad
       V(X)^\top V(Y)\,\frac{T(X,Y)^2}{d^2},
                 \qquad T(X,Y)=\sum_{r,c} X_{rc}Y_{rc}.           \tag{3}
\]
末端核就是式 (1) 输出坐标多项式的 Gram 核。

给出这样的 \(D\) 解就足够。具体地，按所有位置次序平均并除以 \(c_0\)，和[前述拼接法式 (3)](capacity-synthesis-determinant.md)一样给出实正定解。把另求得的 \(D\) 解对称化，沿齐次系统的整数基逼近实正定解，得到对称正定的 \(D\) 解。通过指定满行模的分解和态族对齐，逐层拼出物理电路。中间相邻两层枚举相同的坐标行。端点处，初始参考张量枚举全部带符号的输入坐标行，末端枚举全部 \(V(X)\) 行乘 \(X_{rc}X_{r'c'}\)，允许重复和翻号。实际末态多出共同因子 \(1/d\)，它在 \(D\) 中可逆，故首尾行模也完全符合要求。这里需要两份 Bell 态的**联合**归一化因子 \(1/d\)，不必单独使用 \(1/\sqrt d\)。

## 3. 隔离一条交错行中的给定数据指标

取升序列表 \(C\) 和行表 \(I\)，\(|C|=|I|+1\)。定义多项式行
\[
    P_{I,C}(X)=\sum_{j\in C}(-1)^{\operatorname{pos}_C(j)}
                          \Delta_{I,C\setminus\{j\}}(X)e_j^\top .
\]
这是交错张量已经查了 \(|I|\) 个位置时的行，尚未查询的位置按 \(C\) 的补集选定。具体地，把已查位置排在前面，输出取 \(I\)，未查位置取升序补集。将这个补集移到最前面时只差一个共同符号，缺失的 \(j\) 在其余列表中的相对位置给出所示符号。共同翻号可并入线性组合。记 \(E_j=e_j e_j^\top\)。

关键是，若还可用一份额外的 \(B\)，则查询总数保持 \(|I|\) 不变时，**单独的 \(P_{I,C}E_j\) 也属于可用行生成的 \(D\) 模**。当 \(I\) 为空时，行里只有一项。否则按第 \(j\) 列展开其余各项，
\[
 P_{I,C}(I_d-E_j)=
       \sum_{r\in I} \epsilon_r X_{rj}
                 P_{I\setminus\{r\},C\setminus\{j\}},\qquad
 \epsilon_r=(-1)^{\operatorname{pos}_I(r)+\operatorname{pos}_C(j)-1}.
                                                                    \tag{4}
\]
对任意外部指标 \(k\ne j\)，该列在子式中排第
\(\operatorname{pos}_C(j)-\mathbf1_{k<j}\) 位，而 \(k\) 在删去 \(j\) 后的列表中排第
\(\operatorname{pos}_C(k)-\mathbf1_{j<k}\) 位。这给出与 \(k\) 无关的符号。右边每一项从交错张量少查一次，把这一次改查额外的 \(B\)，取其输出坐标 \(r\) 和记录坐标 \(j\)。从原行减去式 (4) 即证。

## 4. 前 \(d-1\) 次与最后两次

记
\[
  H_s(C)=\sum_{|J|=s} P_{J,C}(X)^\top P_{J,C}(Y),
                      \qquad |C|=s+1 .
\]
这里行集合按升序枚举。特别地 \(H_m([d])=V(X)^\top V(Y)\)，且 \(H_0(\{j\})=E_j\)。

固定 \(j\in C\)，选任意 \(b\in C\setminus\{j\}\)。第 \(s\) 层能够实现如下转移，
\[
              E_j H_{s-1}(C\setminus\{b\})
                         \quad\longmapsto\quad E_j H_s(C).          \tag{5}
\]
证明时逐个取大小为 \(s-1\) 的行集 \(I\)。在式 (2) 的右边查交错张量的第 \(s\) 个位置，前 \(s-1\) 个输出固定为 \(I\)，其余未查位置取 \(C\) 的补集。于是
\[
 g^R_a(Y)=P_{(I,a),C}(Y),\qquad
 f^R_u(Y)=\varepsilon_u P_{I,C\setminus\{u\}}(Y)
       \quad (u\in C),\qquad
 \varepsilon_u=(-1)^{s+\operatorname{pos}_C(u)-1}.
\]
其余 \(f^R_u\) 为零。这由最后一行展开，与式 (4) 的符号核对相同。

左边取
\[
  f^L_u(X)=\mathbf1_{u=b}\,\varepsilon_b
                            P_{I,C\setminus\{b\}}(X)E_j .
\]
此时**第一份** \(B\) 是当前查询位置，未动的列记录固定为 \(b\)，所以查询指标必须是 \(b\)。用第 3 节的办法借**第二份** \(B\) 实现外部指标 \(j\) 的隔离。因已查总位置数始终为 \(s-1\)，这些都是本层可用三元组。

查询前按 \(u\) 配对再对 \(I\) 求和，正好得到式 (5) 左端。查询后左行变成
\(\varepsilon_b X_{ab} P_{I,C\setminus\{b\}}(X)E_j\)。
在右行里，\(a\in I\) 时重复行给零。其余按 \(J=I\cup\{a\}\) 分组，右行恢复升序的符号为 \((-1)^{s-\operatorname{pos}_J(a)}\)。将此符号乘入左行，沿固定列 \(b\) 展开便精确得到 \(P_{J,C}(X)E_j\)。这里 \(j\ne b\)，所以所需子式确实含列 \(b\)。这证明式 (5)。

从 \(C=[d]\) 逆推，每次删去一个不同于 \(j\) 的指标，直到只剩 \(j\)。对 \(j\) 求和，前 \(m\) 次的核就从 \(I_d\) 接到 \(H_m([d])\)。后两次依次查两份 \(B\)，每次让当前核乘 \(T(X,Y)/d\)。具体地，左右都固定交错输出行相同，两个当前记录坐标相同，将所有选项对角求和，权重为 \(1/d\)。查询前的记录坐标有 \(d\) 种，调用后得到 \(\sum_{r,c}X_{rc}Y_{rc}/d\)。第二步把先前查过的坐标也在两侧相同地枚举，权重改为 \(1/d^2\)。因此末端满足式 (3)。结合第 2 节，式 (1) 得证。

## 5. 少一次调用只需检查四阶矩阵

设 \(d\ge4\) 且存在至多 \(d\) 次调用的精确方案。记录每条测量历史和每个最终非数据坐标作为单独的环境指标，采用未归一化振幅。沿用[最少清洁次数第 2 节](capacity-synthesis-minors.md)的多项式论证。每个输出历史都是目标酉矩阵的标量倍，因而对独立变量 \(d\) 阶矩阵 \(Z\)，每条非零历史的数据矩阵都是
\[
      F_\lambda(Z)=\chi_\lambda(Z)\operatorname{cof}(Z),
             \qquad \operatorname{cof}(Z)=\det(Z)Z^{-\top}.
\]
其中 \(\chi_\lambda\) 是次数至多一的多项式。具体地，\(F_\lambda(Z) Z^\top=s_\lambda(Z)I\)，\(\det Z\) 整除 \(s_\lambda\)，后者次数不超过 \(d+1\)。行列式对任意单项式序的首项系数为 \(\pm1\)，所以商 \(\chi_\lambda\) 仍有 \(D\) 系数。

只取 \(Z=X\oplus I_{d-4}\)，其中 \(X\) 是四阶矩阵，数据输入也只用前四个坐标。为避免与上文混淆，本节起 \(X,Y\) 都是四阶变量。简记 \(Q(X)=\operatorname{cof}(X)\)。剩余输出数据行恒零。每条历史的前四行构成
\[
                \left(c_\lambda+\sum_{a,b} c_{\lambda,ab} X_{ab}\right)Q(X).
                                                                    \tag{6}
\]
对电路内部，每次未知门现在仅由若干四阶 \(X\) 块和闲置的恒等块组成。保留完整历史后，固定操作都是 \(D\) 上的等距，允许不同历史路由到不同寄存器。早停历史可以原样留在闲置块。以下甚至不限制这种操作共有几层，只用式 (6) 的次数限制。

把系数模 3，合法因为 \(2\) 在 \(\mathbb F_3\) 中可逆。始终在**形式多项式环**中计算，不能把变量只代入有限域中的数值。每个前缀态坐标行都分解为各次齐次分量。末端最高四次，前缀也没有高于四次的分量。从末端倒推，固定等距有常数左逆，闲置块保持次数，活跃块左乘 \(X\) 使次数加一，且在形式多项式上是单射，因为行列式不为零多项式。这并不要求一个历史只经过四个物理查询位置。

## 6. 把任意宽度的电路压缩成有限线性问题

为便于与核验程序逐项核对，本节指标改用 \(0,1,2,3\)。一个带输入标签的单项式用
\[
                 z=(j,L),\qquad L=((a_1,b_1),\ldots,(a_t,b_t))
\]
表示第 \(j\) 个输入分量上的 \(\prod_i X_{a_i b_i}\)。指标对按字典序排列，重复保留。其分组由两个多重集确定，第一个收集各 \(a_i\)，第二个收集各 \(b_i\) 并加入外部指标 \(j\)。给任意两坐标行 \(v,w\)，记 \([v,w]\) 为下列双线性配对。

* 对两个单项式 \(z,z'\)，若分组不同，配对为零。若分组相同，配对为以无序对 \(\{z,z'\}\) 标号的一个独立基向量，允许 \(z=z'\)。
* 对一般行按系数作双线性延拓。对行组取逐行配对之和。记 \([v]=[v,v]\)。

这正是在独立变量的 Gram 核上保留相同分组，再把互为转置的系数相加，主对角只保留一次。固定等距保持这种配对总和。

**允许的行空间。** 从四次开始倒推。记 \(R_4\) 为所有 \(X_{ab}Q(X)\) 行的张成。对 \(t=4,3,2,1\) 依次执行下列步骤。

1. 枚举次数 \(t-1\) 的四行组 \(f=(f_b)_b\)，要求四条输出
\[
                       g_a=\sum_b X_{ab} f_b
\]
都属于 \(R_t\)。这是线性子空间，记为 \(W_t\)。计算时按多重集 \(I,C\) 分块。\(I\) 是输入单项式的行指标多重集，大小 \(t-1\)。\(C\) 由列指标加上外部 \(j\) 和当前查询指标 \(b\) 得到，大小 \(t+1\)。
2. \(R_{t-1}\) 由所有这些 \(f_b\) 张成。当 \(t-1=3\) 时还要加入 \(Q(X)\) 的所有行，覆盖式 (6) 中的常数项。

该递推只放宽电路约束。对每次物理调用倒看，闲置时同次的行保持不变，活跃时次数降一并满足上述线性条件，固定操作的左逆只作线性组合。因此每一层的各次行均属于指定的 \(R_t\)。分块计算也无损失，初始 \(X_{ab}Q\) 和补入的 \(Q\) 各行都有确定分组。对固定 \(a\)，查询把块 \((I,C)\) 变成 \((I+\{a\},C)\)，不同块不会混合。这说明各 \(W_t,R_{t-1}\) 都能按所列分组生成。

**所有可能的配对变化。** 对同一块 \(W_t\) 的任意两个基向量 \(f,f'\)，把
\[
                      [f,f']-[g,g']                            \tag{7}
\]
加入一个公共线性空间 \(H\)。任意电路一次查询的配对变化都属于 \(H\)。事实上每个活跃四行组按上述块和次数拆开时，查询前对固定 \(b\) 的分组为 \((I,C\setminus\{b\})\)，查询后对固定 \(a\) 的分组为 \((I+\{a\},C)\)。两边均无跨块贡献。闲置行的配对变化为零。

将全电路的变化求和，只剩首尾。初始值为 \([I_4]\)。由式 (6)，终值属于
\[
              \operatorname{span}\big\{[Q],\, [X_{ab}Q]:0\le a,b<4\big\}.
\]
这是因为固定某个输出数据行后，不同 \((a,b)\) 和常数项的分组彼此不同。即使完全放开这些终值的系数，方案存在也要求
\[
                 [I_4]\ \in\ H+
             \operatorname{span}\big\{[Q],\, [X_{ab}Q]\big\}.      \tag{8}
\]

## 7. 模 3 证书与结论

下节的独立程序逐个单项式建立式 (8)。有限域消元的结果为

| \(t\) | \(\dim R_t\) | \(\dim W_t\) | 式 (7) 本层生成元数 | 从 1 至 \(t\) 的累计秩 |
|---|---:|---:|---:|---:|
| 1 | 64 | 16 | 22 | 22 |
| 2 | 344 | 176 | 384 | 370 |
| 3 | 364 | 336 | 834 | 1026 |
| 4 | 64 | 112 | 208 | 1150 |

\(R_0\) 的维数为四。把 17 个终值向量加入 \(H\) 后秩为 **1160**，再加入 \([I_4]\) 后秩为 **1161**。故式 (8) 不成立，排除至多 \(d\) 次调用。这个证书也排除只留下一份 Bell 输出的路径，无须预设环境的大小或形状。结合第 4 节上界，定理得证。

**固定门扩充。** 同样的下界适用于[最少清洁次数第 5 节](capacity-synthesis-minors.md)中 \(1/3\notin A\) 的固定门表。按该节归一化以后，取包含所有条目和共轭的整扩张 \(R\)。若 \(1/3\in R\)，其首一方程会推出 \(1/3\in A\)，故 \(3R\) 是真理想。模掉包含它的极大理想，得到特征三的域。复数情形的 Gram 配对先在左侧取系数共轭，再约化。原多项式和取过系数共轭的多项式各自满足同一套支撑限制，因而约化后左、右都在同一 \(W_t\) 中，无须假定复共轭会在商域上诱导映射。式 (7) 已允许任意两基向量配对。特征三域扩张不改变这些矩阵的秩，故仍有相同矛盾。这里未处理能提供 \(1/3\) 却缺别的小奇素数时的最优非清洁次数。

## 8. 完整核验程序

以下为独立的 Python 3 标准库程序。所有矩阵均用稀疏字典表示。消元时以最大编号为主元，主元为二就将该行乘二。求 \(W_t\) 时，每个输入坐标在四条输出行上分别模 \(R_t\) 取余，把同时为零的线性组合收集为核基。程序中的记录向量 h 追踪这些组合。计算式 (7) 时只用基向量的无序对。最后输出加入初值前后的秩与是否出现新主元。

```python
from itertools import combinations_with_replacement as rep, permutations,product
D=tuple(range(4))
def put(r,z,x):
    y=(r.get(z,0)+x)%3
    if y:r[z]=y
    else:r.pop(z,None)
def reduce_vec(r,M,h=None,pivot=False):
    out={}
    while r:
        z=max(r)
        if z not in M:
            if pivot:return r
            out[z]=r.pop(z)
            continue
        a=r[z]
        v,k=M[z]
        for i,x in v.items():put(r,i,-a*x)
        if h is not None:
            for i,x in k.items():put(h,i,-a*x)
    return out
def add(M,r,h=None):
    out=reduce_vec(r,M,h,True)
    if not out:return False
    z=max(out)
    if out[z]==2:
        for i in out:out[i]=3-out[i]
        if h is not None:
            for i in h:h[i]=3-h[i]
    M[z]=out,h
    return True
def mul(z,a,b):
    j,L=z
    return j,tuple(sorted(L+((a,b),)))
def cofactor(i):
    L=[a for a in D if a!=i]
    out={}
    for B in permutations(D):
        j=B[0]
        inv=sum(a>b for k,a in enumerate(B) for b in B[k+1:])
        out[(j,tuple(zip(L,B[1:])) )]=(-1)**(inv+i)%3
    return out
def post(f):
    q=[{} for a in D]
    for (b,z),x in f.items():
        for a in D:put(q[a],mul(z,a,b),x)
    return q
def pre(f):
    q=[{} for b in D]
    for (b,z),x in f.items():q[b][z]=x
    return q
H={}
blocks={}
idmap={}
def gram(out,r,s,v):
    for f,g in zip(r,s):
        for i,x in f.items():
            for j,y in g.items():
                z=(i,j) if i<=j else (j,i)
                put(out,idmap.setdefault(z,len(idmap)),v*x*y)
def kernel(R,I,C):
    P={}
    V=[]
    for b in sorted(set(C)):
        J=list(C)
        J.remove(b)
        for j in sorted(set(J)):
            L=J.copy()
            L.remove(j)
            for S in sorted(set(tuple(sorted(zip(I,B))) for B in permutations(L))):
                z=(j,S)
                col={}
                for a in D:
                    r=reduce_vec({mul(z,a,b):1},R)
                    for i,x in r.items():col[a,i]=x
                h={(b,z):1}
                if not add(P,col,h):V.append(h)
    return V
R={}
E=[cofactor(i) for i in D]
terminal=[E]
for a,b in product(D,D):
    T=[{mul(z,a,b):x for z,x in e.items()} for e in E]
    terminal.append(T)
    for g in T:add(R,g.copy())
for t in (4,3,2,1):
    if t==3:
        for e in E:add(R,e.copy())
    R0={}
    n=0
    blocks[t]=[]
    for I,C in product(rep(D,t-1),rep(D,t+1)):
        W=kernel(R,I,C)
        n+=len(W)
        FG=[(pre(w),post(w)) for w in W]
        for f,g in FG:
            for v in f:add(R0,v.copy())
        if W:blocks[t].append(FG)
    print(t,len(R),n,len(R0),flush=True)
    R=R0
assert len(R)==4
for t in (1,2,3,4):
    nv=0
    for FG in blocks[t]:
        for k,(f,g) in enumerate(FG):
            for x,y in FG[:k+1]:
                row={}
                gram(row,f,x,1)
                gram(row,g,y,-1)
                add(H,row)
                nv+=1
    print(t,nv,len(H),len(idmap),flush=True)
for a in terminal:
    row={}
    gram(row,a,a,1)
    add(H,row)
basis=[{(j,()):1} for j in D]
row={}
gram(row,basis,basis,1)
before=len(H)
changed=add(H,row)
print(before,changed,len(H))
if (before,changed,len(H))!=(1160,True,1161):
    raise ArithmeticError('unexpected rank')
```
