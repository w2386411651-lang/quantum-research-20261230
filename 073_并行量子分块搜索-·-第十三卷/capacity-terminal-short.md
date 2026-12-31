# 单槽的反比误差和唯一例外

2026 年 12 月 29 日。RuoyuLiu，依据[固定短轮数对照计划](plan-capacity-terminal-reverse.md)。本地理论稿，待独立复核。

## 1. 同一个最优常数的两边

固定每块 \(n\ge2\) 个地址，每轮只用一个标准位查询，即 \(m=1,\rho=1/n\)。以 \(U_J,C_J,B\) 表示[末轮增益问题](capacity-terminal.md)中任意起点上界、最快前缀可接的下界及其共同极限。令 \(D\) 为[窄槽精确展开](capacity-terminal-narrow.md)式 (12) 的二阶系数。置
\[
         \sigma=\sqrt\rho,\qquad \eta=\sqrt{1-\rho},\qquad
         \delta=2\arcsin\sigma,\qquad
         M=1+\left\lfloor\frac{\pi}{3\delta}\right\rfloor .
\]

**定理。** 对每个这样的块长，
\[
       \boxed{\quad C_M=B,\qquad
       U_J=B+\frac{D}{2\sigma J}+O_n(J^{-2}).\quad} \tag{1}
\]
除 \(n=8\) 外，均有 \(D>0\)，所以每个有限 \(J\) 都有 \(U_J>B\)。若 \(n=8\)，则 \(D=0,\ U_1=C_1=B=1/\sqrt2\)。与此对照，固定 \(0<\rho<1\)，若有至少两个槽或使用连续模型，则取[窄槽稿](capacity-terminal-narrow.md)式 (4) 中的 \(\ell\)，已有
\[
                       C_{\ell+1}=U_{\ell+1}=B . \tag{2}
\]

因此“存在一条只需改变最后有限步的最优方案”和“只看最后有限步就能给出紧上界”是两个不同的问题。这里两种说法都指极限问题中的增益，\(J\) 是先让 \(K\) 趋于无穷后保留的步数。

## 2. 固定步数时的极限表达式

先设 \(m=1\)。沿用窄槽稿第 4 节的 \(x,\kappa,y,b_j,c_j,L_j,C_j(x),B_j,D_j\)。本章为避免与下界 \(C_J\) 混淆，把该稿的 \(C_j(x)\) 写成 \(F_j(x)\)。取整数 \(J\ge M\)，枚举 \(0\le j<M\)，以及
\[
 x=1-2\rho(1-\kappa),\quad -1\le\kappa\le1,\qquad
 y=\sqrt{1-\eta^2x^2},\quad r=2\sigma(J-j-1).
\]
记
\[
 \begin{aligned}
   g_0&=2\rho+\sigma(1+x)r,\\
   Y_0&=\sqrt{y^2 r^2+4\rho\sigma(1+x-\kappa)r+4\rho^2},\\
   W_j(r,x)&=r^2+2g_0+4(1-\cos(j\delta))+1
                         +2c_j Y_0+2b_j\eta(xr+2\sigma).
 \end{aligned}
\]
则
\[
      U_J=\sqrt{\max_{j,x}W_j(r,x)}-2\sigma J . \tag{3}
\]

**证明。** 对固定 \(J\) 令 \(K\) 增大，\(h=1/\sqrt K\)。所需的最优候选块内步数满足
\[
             j\delta<\arccos((K-2)/(2K-2)).
\]
右端从上方趋于 \(\pi/3\)，因此最终存在所列范围内的最优候选，见[有限单槽定理](exact.md)。反向每个所列候选都有 \(J-j-1\ge0\)，可直接实现。

将该候选代回窄槽稿式 (13) 之前的**精确**过渡和带符号读出式。与固定目标附近展开不同，这时过渡前的角度为 \(hr+O_{n,J}(h^3)\)。因此
\[
   g/h^2\to g_0,\quad Y/h^2\to Y_0,\quad
   R/h\to\eta(xr+2\sigma),\quad
   (1-P)/h^2\to r^2/2+g_0 .
\]
第二个极限用 \(Y_0^2=(\sigma r)^2+g_0^2-2\kappa\sigma r g_0\)。这些极限对 \(x\) 一致，平方根在有界非负区间上一致连续。故相应的读出余弦 \(V_j\) 满足 \(K(1-V_j^2)\to W_j(r,x)\)。固定轮数尚未饱和，读出余弦趋于一。先取最大值，再用[短轮数反向定理](capacity-terminal-reverse.md)式 (3)，得到本章式 (3)。

式 (3) 无须数值极大化。若 \(r=0\)，任意 \(x\) 等价。若 \(r>0\)，有
\[
 \begin{gathered}
  x_0=\frac{\sigma(2\rho-1)}{\eta^2r},\quad
  H=r^2+2\sigma r+\frac{\rho}{1-\rho},\qquad
  Y_0^2=H-\eta^2r^2(x-x_0)^2,\\
  A_j=\sigma+b_j\eta,\qquad
  x_{\rm opt}=\max\left(1-4\rho,\
    \min\left(1,\ x_0+
     \frac{A_j\sqrt H}{\eta r\sqrt{A_j^2+c_j^2\eta^2}}\right)\right).
 \end{gathered}
\]
事实上，要优化的部分只有 \(2A_jrx+2c_jY_0\)。先用平面向量的 Cauchy 不等式在整个上半椭圆求最大值，再用凹性限制到所需区间，即得上式。

## 3. 反比项及其严格正性

令 \(J\to\infty\)。因 \(y\ge\sigma>0\)，对所有候选一致有
\[
 \begin{aligned}
       Y_0&=yr+\frac{2\rho\sigma(1+x-\kappa)}y+O_n(1/r),\\
       W_j&=r^2+2L_j(x)r+2F_j(x)+O_n(1/r),\\
       \sqrt{W_j}&=r+L_j(x)
          +\frac{F_j(x)-L_j(x)^2/2}{r}+O_n(1/r^2).
 \end{aligned}
\]
把 \(1/r\) 换成 \(1/(2\sigma J)\) 的代价至多 \(O_n(1/J^2)\)。若 \(c_j>0\)，\(L_j\) 强凹，最大点为 \(x_j\)，离开 \(x_j\) 距离 \(d\) 后损失至少 \(c_j\eta^2d^2/2\)，含端点。因为 \(F_j(x)-L_j(x)^2/2\) 的一阶导数有界，允许改变 \(x\) 至多能再增加 \(O_n(1/J^2)\)。若 \(c_j=0\)，\(L_j\) 是严格递增的一次式，同一结论仍成立。故由窄槽稿式 (11)、(12)，该 \(j\) 给出的结果为
\[
        B_j+\frac{D_j}{2\sigma J}+O_n(J^{-2}).
\]
只有有限个 \(j\)。先取 \(B_j\) 的最大值，再在平局者中取 \(D_j\) 的最大值，即得 (1) 第二项。

**何时可以为零。** 若 \(D=0\)，必有一个最优候选落在端点，因为内点给出的 \(\rho^2/(2(1-\rho))>0\)。由端点公式，存在非负整数 \(k\) 满足
\[
  2\sin(k\delta)\sigma=(2\cos(k\delta)-1)\eta,\qquad
  \frac{2\cos((k+1/2)\delta)}{\cos(\delta/2)}=1 .
\]
第二个等式说明 \(k\ne0\)。令 \(x=2\cos\delta=2-4/n\)，
\[
       P_0=1,\qquad P_1=x-1,\qquad
       P_{k+1}=xP_k-P_{k-1}.
\]
由余弦加法公式，\(P_k(x)=\cos((k+1/2)\delta)/\cos(\delta/2)\)。它是首一整系数多项式，因此 \(2P_k(x)=1\) 的既约有理根分母只能是 2。由 \(n/\gcd(n,4)=2\) 得 \(n=8\)。

若 \(n=8\)，[自由末轮判据](capacity-terminal-one.md)给出 \(U_1=C_1=1/\sqrt2\)。由 (1) 的展开反推 \(D=0\)。对其余块长，\(D>0\)，充分大的每个 \(J\) 都有 \(U_J>B\)，再由单调性知一切有限 \(J\) 均有严格不等式。

## 4. 低端的取等与多槽对照

为证 \(C_M=B\)，任选固定 \(0<\lambda<\pi/2\)，取 \(T\) 为 \(\lambda/\beta\) 的最近整数。由单槽精确结构，存在最优算法在最后 \(M\) 步前只作全局最快查询。前缀的角度为 \((T-M)\beta\)，其非均匀部分的块内占比趋于 \(1-1/n\)，即单槽的唯一最快比例。按末轮增益稿第 7 节的上界证明，只取这最后 \(M\) 步。极限链可以从最快比例出发，因而
\[
               \arcsin\sqrt{P_T}\le T\beta+hC_M+o(h).
\]
这里不饱和，余弦展开中 \(\sin\lambda>0\)。窄槽稿式 (1) 给出左边为 \(T\beta+hB+O(h^2)\)，结合 \(C_M\le B\) 即得结论。

对于多槽或连续模型，窄槽稿第 3 节的有限增益式适用于任一固定 \(J\ge\ell+1\)，因为充分大时 \(J<G\)。对这样的固定步数，\(\arcsin\sqrt{P_J}=J\beta+hB+O_\rho(h^3)\)。因此反向定理给出 \(U_J=B\)，特别有 \(U_{\ell+1}=U_{\ell+2}\)。从达到 \(U_{\ell+2}\) 的链中删去第一步，得分不能增加，迫使第一步零代价。故其输出在最快比例区间内，余下的链实现 \(C_{\ell+1}=U_{\ell+1}\)，证得 (2)。

这说明单槽与多槽的高估量存在质的不同。若块长与槽数都扩大，原来只有一槽的模型也会进入多槽情形。比较时必须保留网格分母。

## 5. 交叉核验

[核验程序](verify_terminal_short.py)使用 80 位十进制算术，在 \(2\le n\le129\) 上分别取九个步数，检查 1152 个值的单调关系、第一步公式及 \(n=8\) 的恒等值。另对每个 \(n\) 取 \(J=10^{18}\)，把 \(4\sigma J(U_J-U_{2J})\) 与窄槽稿中独立的 \(D\) 公式比较，差值均小于 \(10^{-12}\)。这是检验代数推导的数值对照。式 (1) 的余项、严格性和单槽唯一例外由上述解析证明保证。
