# 从二维控制到精确位查询：两阶段的舍入误差与最后一次读出

2026 年 12 月 29 日。RuoyuLiu，仅供本地研究，待独立复核。沿用 [Senge 预印本第 2、5、8 节](https://hexagonmath.org/pdf/2612.04929v1)的三分量坐标和时间单位。全局后接局部的思路源于 Grover、Radhakrishnan 和 Korepin 的分块搜索，相关序列与成功率分析见 [Jiang 等人](https://arxiv.org/abs/2603.01462)。本文独立核对下面给出的具体末次读出、舍入界和相干调节。只证可达性，不以这类序列的最优性为前提。

## 1. 可达上界

设 \(K\ge2\) 是块数，\(b\) 是每块大小，\(N=Kb\)，唯一标记地址为 \(x\)，所在块为 \(k=k(x)\)。计费以叠加地址上的位查询为准，不计任意精确的输入无关操作。令
\[
 \beta=\arcsin(1/\sqrt b),\qquad \delta=2\beta,\qquad
 \omega=\arcsin(1/\sqrt N).
\]
在 [Senge 的时间尺度](https://hexagonmath.org/pdf/2612.04929v1)上，一次查询对应 \(\beta/\sqrt K\)。下文改用 \(t=2\sqrt K\,\tau\)，每次查询的时间为 \(\delta\)。对目标成功率 \(1/K\le P\le1\)，置
\[
 a=\sqrt{(K-1)/K},\qquad c=(K-2)/K,\qquad
 u=\sqrt{1-P},\quad u_c=c/a,\quad
 \phi_c=\arccos\frac{c}{1+c}.
\]
定义两阶段候选时间
\[
 t(P)=
 \begin{cases}
 \displaystyle \arccos\frac{u/a-c}{1-c},&u\ge u_c,\\[4pt]
 \displaystyle \phi_c+\sqrt K(\arcsin u_c-\arcsin u),&u<u_c .
 \end{cases} \tag{1}
\]
在 \(u=u_c\) 时两式都是 \(\phi_c\)。记 \(t_*=t(1)\)，\(Q(P)\) 为达到逐输入成功率至少 \(P\) 的最小最坏路径预算。

**定理。** 对 \(b\ge16K^2\)，有
\[
 \boxed{\quad Q(P)\le
 \begin{cases}
 \lceil t(P)/\delta\rceil,&u\ge u_c,\\
 \lceil t(P)/\delta+4K/\sqrt b\rceil,&u<u_c .
 \end{cases}\quad} \tag{2}
\]
因此后一种情形相对于 \(\lceil t(P)/\delta\rceil\) 最多多一次查询。对固定 \(K\)，额外加在取整内部的量趋于零，界对 \(P\) 一致。\(K=2\) 时 \(u_c=0\)，全程都属于第一种情形。\(P=1/K\) 时零次查询已经足够。式 (2) 包括 \(P=1\)，其证明没有舍弃小概率的错误。

记 \(\mathcal P(t)\) 为 (1) 的反函数，在 \(t\ge t_*\) 续为 \(1\)。对所有整数预算 \(T\ge0\)，同一规模条件下可以做到
\[
 P_{\rm alg}(T)\ge\mathcal P(T\delta)-16/b. \tag{3}
\]
当 \(T\delta\le\phi_c\) 时可精确达到右边去掉误差项后的值。式 (2)、(3) 都是单侧结论。若另有一般算法的下界 \(Q(P)\ge\lceil t(P)/\delta\rceil\)，则两者结合把预算限制在至多两个相邻整数上。

## 2. 三个已知子空间与可用的旋转

记 \(|U\rangle\) 为全部地址的均匀态，\(|U_k\rangle\) 为第 \(k\) 块的均匀态。令
\[
 |V_k\rangle=\frac{|U_k\rangle-|U\rangle/\sqrt K}{a},
 \qquad
 |W_x\rangle=\frac{|x\rangle-|U_k\rangle/\sqrt b}{\sqrt{1-1/b}}.
\]
三个正交子空间分别是全局常数、块内常数且全局均值为零、每个块内均值为零的地址向量空间。其投影记为 \(\Pi_1,\Pi_2,\Pi_3\)，可直接由分块规则确定。它们作用在算法的地址寄存器上。下面只处理 \(b\ge2\)，故三个向量定义良好。

使用有符号实坐标
\[
 |\psi_x\rangle=p|U\rangle-\sqrt{K-1}\,s|V_k\rangle+r|W_x\rangle,
 \qquad p^2+(K-1)s^2+r^2=1. \tag{4}
\]
它们的绝对值等于 Senge 的三个非负坐标，因为以上三族向量作为输入 \(x\) 的函数也分别属于对应的三个正交分量。调节任一分量的相位只需旋转已知子空间，不用知道 \(x,k\)。在读出前翻转第二分量的符号，再测地址的块名。任一错误块的均匀态振幅都是 \((p-s)/\sqrt K\)，其块内零均值分量为零。因此逐输入成功率恰为
\[
 1-a^2(p-s)^2 . \tag{5}
\]
这里特别使用了末尾的输入无关符号变换。

将位查询的响应比特置于 \(|-\rangle\)，一次调用就给出标记反射 \(O_x=I-2|x\rangle\langle x|\)。响应比特置于 \(|+\rangle\) 时可以闲置。写
\[
 D_{\rm g}=2\Pi_1-I,\qquad D_{\rm l}=2(\Pi_1+\Pi_2)-I.
\]
从 \(|U\rangle\) 开始做 \(m\) 次 \(D_{\rm g}O_x\)，在 \(|U\rangle\) 和归一化的 \(|x\rangle-|U\rangle/\sqrt N\) 张成的平面内，转角为 \(\theta=2m\omega\)。再翻转第二分量的符号，得到 (4)，其参数是
\[
 p=\cos\theta,\qquad s=\frac{\sin\theta}{\sqrt{N-1}},\qquad
 r=\sqrt{\frac{N-K}{N-1}}\,\sin\theta. \tag{6}
\]
特别地，全局段的 \(s\) 在有限规模一般非零，不能直接代入连续路径上的 \(s=0\)。

局部操作 \(D_{\rm l}O_x\) 将
\[
 h=\frac{p-(K-1)s}{\sqrt K},\qquad r
\]
按通常的实旋转矩阵旋转 \(\delta\)。这是因为标记向量在 \((|U_k\rangle,|W_x\rangle)\) 中的坐标是 \((\sin\beta,\cos\beta)\)，其他块的均匀态不受影响。做 \(n\) 次，写 \(\phi=n\delta,\ h'=h\cos\phi-r\sin\phi\)，则
\[
 p'=p+(h'-h)/\sqrt K,\qquad
 s'=s-(h'-h)/\sqrt K,\qquad r'=h\sin\phi+r\cos\phi. \tag{7}
\]
因此 \(p'+s'=p+s\)。定义
\[
 A(\phi)=c+(1-c)\cos\phi,\quad B(\phi)=2\sin\phi/\sqrt K,\quad
 C(\phi)=c-(1+c)\cos\phi .
\]
有精确的差值
\[
 d_{\rm alg}:=p'-s'=A(\phi)\cos\theta-B(\phi)r+C(\phi)s . \tag{8}
\]
值得注意的是 \(C(\phi_c)=0\)，所以式 (6) 中 \(s\) 的一阶影响在该角度恰好消失。

## 3. 越过目标线后的精确调节

若 \(d_{\rm alg}\le0\) 且 \(p'+s'\ge0\)，则 \(s'^2\ge p'^2\)。这时可以不增加查询地达到成功率一。取
\[
 \lambda=\frac1{1+s'^2-p'^2}\in(0,1].
\]
从初态就以两个正交标签、振幅 \(\sqrt\lambda,\sqrt{1-\lambda}\) 同时运行原轨迹和全程闲置的均匀态。将同一个查询寄存器的响应比特按标签置为相应本征态，两个分支在每个时刻共用一次位查询。末态的三个子空间对应的标签向量分别正比于
\[
 (\sqrt\lambda\,p',\sqrt{1-\lambda}),\qquad
 (\sqrt\lambda\,s',0),\qquad
 (\sqrt\lambda\,r',0).
\]
每个子空间中标签方向只依赖已知参数。在三个子空间内分别把标签向量酉变换到同一个固定标签上，选择非负系数，仍按式 (4) 约定第二项符号。所得
\[
 p_{\rm new}^2=\lambda p'^2+1-\lambda
 =\lambda s'^2=s_{\rm new}^2 .
\]
由 (5) 精确成功。全程未测量标签，若提前测量就无法得到这个结论。

因此只要 \(p'+s'\ge0\)，可保证
\[
 P_{\rm alg}\ \ge\ 1-a^2[d_{\rm alg}]_+^2 . \tag{9}
\]
这个步骤也处理 \(K=2\) 时局部操作越过 \(\pi/2\) 的取整情形。

## 4. 两阶段的整数舍入只损失二阶精度

先计算理想差值。定义 \(t=2\sqrt K\,\tau\) 下的
\[
 D(t)=
 \begin{cases}
 A(t),&0\le t\le\phi_c,\\
 A(\phi_c)\cos\Theta-B(\phi_c)\sin\Theta,&
 t\ge\phi_c,\qquad \Theta=(t-\phi_c)/\sqrt K .
 \end{cases} \tag{10}
\]
因 \(a A(\phi_c)=u_c\) 且 \(a B(\phi_c)=\sqrt{1-u_c^2}\)，第二行等于 \(\sin(\arcsin u_c-\Theta)/a\)。所以 \(D(t(P))=u/a\)，而 \(\mathcal P(t)=1-a^2[D(t)]_+^2\) 在 \([0,t_*+2\delta]\) 上成立。这里只将 (10) 稍微延长到目标以外。

若 \(t=T\delta\le\phi_c\)，选 \(n=T,m=0\)，由 (8) 直接得到 (10) 第一行。对第一种目标 \(u\ge u_c\)，可直接选 \(T=\lceil t(P)/\delta\rceil\)，全程局部。即使 \(T\delta>\phi_c\)，也有 \(T\delta\le\phi_c+\delta<\pi\)，故 \(A(T\delta)\le A(t(P))\)。用 (9) 即得 (2) 第一行。

现在设 \(\phi_c\le t=T\delta\le t_*+2\delta\)，取
\[
 n=\left\lfloor\phi_c/\delta+1/2\right\rfloor,\qquad m=T-n .
\]
有 \(m\ge0,\ |\phi-\phi_c|\le\beta\)。在 \(b\ge16K^2\) 时 \(b\ge64\)，
\[
 \beta\le 1/\sqrt{b-1}\le 1.01/\sqrt b,\qquad
 0\le 1-\sqrt K\,\omega/\beta\le1-\sqrt{1-1/b}\le1/b .
\]
第二个不等式组用到 \(\arcsin\) 的凸性、\(\arcsin v\ge v\) 及 \(\arcsin v\le v/\sqrt{1-v^2}\)。写 \(\theta_0=(t-\phi)/\sqrt K\)，则
\[
 0\le\theta=\theta_0\sqrt K\,\omega/\beta\le\theta_0
 \le \arcsin u_c+5\beta/\sqrt K<\pi/2 .
\]
最后一步因为 \(\sqrt K\arccos u_c\ge\sqrt{K(1-u_c^2)}=\sqrt{(3K-4)/(K-1)}\ge\sqrt2>5\beta\)。因此 (9) 的符号前提成立。

记 \(g(\theta,\phi)=A(\phi)\cos\theta-B(\phi)\sin\theta\)。先固定连续总时间，直接求导可得
\[
 \frac{d}{d\phi}g\big((t-\phi)/\sqrt K,\phi\big)
   =C(\phi)\sin\big((t-\phi)/\sqrt K\big)/\sqrt K .
\]
因为 \(|C'|\le2,\ C(\phi_c)=0\)，把局部角舍入至 \(\phi\) 并把其余时间全部分给全局段，差值误差至多 \(\beta^2/\sqrt K\)。把全局角 \(\theta_0\) 换成实际角 \(\theta\)，误差至多 \(\sqrt2\,\pi/(2b)\)。这里用到 \(|\partial_\theta g|\le\sqrt{A^2+B^2}\le\sqrt{K/(K-1)}\le\sqrt2\)，中间的不等式也可由
\[
 A(\phi)^2+B(\phi)^2+\frac{C(\phi)^2}{K-1}=\frac K{K-1}
\]
直接核对。

最后用 (6)、(8) 检查另外两项。因
\[
 \left(1-\sqrt{\frac{N-K}{N-1}}\right)\le\frac{K-1}{N-1}\le1/b,
 \qquad |C(\phi)|\le2\beta ,
\]
有
\[
 \begin{aligned}
 |d_{\rm alg}-D(t)|
 &\le\frac{\beta^2}{\sqrt K}
   +\frac{\sqrt2\,\pi}{2b}+\frac{2}{\sqrt K\,b}
   +\frac{2\beta}{\sqrt{N-1}}\\
 &<\frac8b . \tag{11}
 \end{aligned}
\]
这同时控制了角度取整、真实查询的角速度与连续速度之差、全局段未清空的第二分量以及第三分量的缩短。单独把两段查询数分别向下取整通常只给出 \(O(b^{-1/2})\) 的差值误差。

在 \([\phi_c,t_*+2\delta]\) 上，
\[
 -D'(t)=\frac{\cos(\arcsin u_c-(t-\phi_c)/\sqrt K)}{\sqrt{K-1}}\ge\frac1K .
\]
事实上角度在 \([-2\delta/\sqrt K,\arcsin u_c]\) 内，正端余弦为 \(\sqrt{1-u_c^2}\ge\sqrt{K-1}/K\)，负端余弦大于 \(1/2\)。对第二种目标取
\[
 T=\left\lceil t(P)/\delta+4K/\sqrt b\right\rceil .
\]
由 \(4K/\sqrt b\le1\) 及 \(\delta\ge2/\sqrt b\)，实际时间在 \(t(P)+8K/b\) 和 \(t(P)+2\delta\) 之间。因此 \(D(T\delta)\le u/a-8/b\)。由 (11)、(9) 即得 (2) 第二行，包括 \(u=0\)。

为证 (3)，对 \(T\delta\le t_*+2\delta\) 使用刚才的构造。两种正部差值乘 \(a\) 均在 \([0,1]\) 内，故 (11) 给出的成功率损失至多 \(16/b\)。当 \(T\delta>t_*+2\delta\) 时已经可以按 (2) 精确成功，剩余预算闲置。定理得证。若以 \(2T/\sqrt b\) 代替 \(T\delta\) 为预算坐标，因前者不大于后者而 \(\mathcal P\) 非减，同一个下界仍然成立。

## 5. 任意短旋转的精确实现

式 (2) 不需要额外调角调用。若要独立实现两阶段中某一段的非整数角度，还有以下只用位查询的通法。在全局平面取 \(D=D_{\rm g}\)，在局部平面取 \(D=D_{\rm l}\)。用 \(\lambda_0=\omega\) 或 \(\beta\) 表示标记向量在相应二维基中的角度，使其为 \((\sin\lambda_0,\cos\lambda_0)\)，而 \(D\) 为 \(\operatorname{diag}(1,-1)\)。

以两次位查询将标记位算入响应寄存器、施加相位并反算，得到
\[
 O_\chi=I+(e^{i\chi}-1)|x\rangle\langle x|.
\]
在相应二维平面内，\(O_\chi\) 的非对角元模为 \(\sin(2\lambda_0)|\sin(\chi/2)|\)。故 \(O_\chi^\dagger D O_\chi\) 左上角为
\[
 1-2\sin^2(2\lambda_0)\sin^2(\chi/2).
\]
对任意要求的短转角 \(0\le v\le2\lambda_0\)，在 \(b\ge2\) 时 \(\lambda_0\le\pi/4\)。可令 \(\sin(\chi/2)=\sin(v/2)/\sin(2\lambda_0)\)，使该项为 \(\cos v\)。该矩阵是迹为零的厄米反射，非对角元模为 \(\sin v\)。在 \(D\) 的负本征空间上作已知相位共轭，可将非对角元调成同号实数，再乘一次免费的 \(D\) 就得到要求方向的实旋转。局部情形中其他块的均匀态始终不变。全局段只需从均匀态开始使用这个平面。

因此任一给定的理想全局角 \(\theta\ge0\) 和局部角 \(\phi\ge0\) 都可用
\[
 \left\lfloor\theta/(2\omega)\right\rfloor+
 \left\lfloor\phi/\delta\right\rfloor+8
\]
次以内的真实位查询实现，末态由 (6) 至 (8) 精确给出。这个实现对固定步数界较宽，优点是角度本身无需舍入。

## 6. 一般二维控制的直接离散逼近

本节不假定两阶段结构。对 Senge 的绝对连续路径，取缩放时钟 \(t=2\sqrt K\,\tau\)，写 \(X=(p,\sqrt{K-1}s,r)^\top\)。若 \(p,s,r\ge0\)，单位球约束成立，且 \(|dp/dt|,|ds/dt|\le r/\sqrt K\)，则存在取值在 \([-1,1]\) 的可测函数 \(v_1,v_2\)，使
\[
 X'=A(v_1,v_2)X,\qquad
 A(v_1,v_2)=
 \begin{pmatrix}
 0&0&v_1/\sqrt K\\
 0&0&a v_2\\
 -v_1/\sqrt K&-a v_2&0
 \end{pmatrix}.
\]
在 \(r>0\) 上由前两行确定控制量，第三行由单位球求导得到。在 \(r=0\) 集合上三个分量的导数几乎处处为零，可取零控制。每个矩阵的算子范数不超过一。

取任意起点为 \((1,0,0)\) 的这种路径，给定长度 \(t_0\)，延长常值到 \(t_1=\lceil t_0/\delta\rceil\delta\)。在每个长度 \(\delta\) 的格上只用两种符号。令
\[
 n_i(j)=\left\lfloor\frac1{2\delta}\int_0^{j\delta}(1+v_i(t))\,dt+\frac12\right\rfloor,\qquad
 \widetilde v_i(j)=2[n_i(j)-n_i(j-1)]-1.
\]
相邻整数差为零或一。按 (7)，一次局部调用实现的矩阵正是 \(\exp(\delta A(-1,1))\)。在调用前后对第一、二子空间分别作符号共轭即可独立调两种符号，故 \(\exp(\delta A(\widetilde v_1,\widetilde v_2))\) 只需一次位查询。

记 \(\widetilde X\) 为格内按相应常系数延拓的实路径，\(M(t)=\int_0^t(\widetilde A-A)\)。在格点上，两项控制积分误差分别不超过 \(\delta\)，由矩阵形式知 \(\|M\|\le\delta\)。格内有 \(\|M\|\le3\delta\)。写 \(\widetilde U(t,s)\) 为 \(\widetilde A\) 的正交演化矩阵。由变参数公式和分部积分，
\[
 \begin{aligned}
 \|\widetilde X(t_1)-X(t_0)\|
 &=\left\|\int_0^{t_1}\widetilde U(t_1,t) M'(t) X(t)\,dt\right\|\\
 &\le \delta+6t_1\delta . \tag{12}
 \end{aligned}
\]
最后一步用 \(\|\partial_t\widetilde U(t_1,t)\|,\|X'(t)\|\le1\)。这是有符号坐标的误差界，坐标取绝对值后也成立。由 (5) 和 \(a(p-s)\) 作为 \(X\) 的单位线性泛函，成功率误差至多为 \(2(1+6t_1)\delta\)。

这个通法在固定尺度下误差为 \(O_K(b^{-1/2})\)，适用于任意可测控制。第 4 节的 \(O(b^{-1})\) 成功率误差和至多一次额外查询则用到了两阶段候选的特殊消去关系。没有把任意连续路径的精确末态都视为可在相同离散预算内制备。
