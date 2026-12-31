# 真实单步对偶只须比较两种分配

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[固定轮数的研究计划](plan-capacity-analytic.md)第 1 项。仅供本地研究，尚待独立复核。

## 1. 单步判据

考虑 \(K\) 个等长块、每块 \(n=12q\) 个位置、每轮至多 \(m=13q\) 个并行标准位查询的分块搜索，\(q\) 为任意正整数。沿用[有限对偶](capacity-parity-finite.md)第 2 节，记
\[
    \rho=13/12,\quad f=1/12,\quad t=1/K,\qquad
    a=Z+v-u,\quad d=(v-u)/Z,\quad w=4uv/(Za),\quad k=w/d .
\]
每个扇区选分配 \(x=(x_1,\ldots,x_K)\)，其中 \(0\le x_i\le1,\ \sum x_i\le\rho\)，网格上要求 \(nx_i\) 为整数。也允许连续分配 \(q=\infty\)。以下一切分配均忽略排列和补零。置
\[
 \begin{aligned}
  \Delta(x)&=Za-4uvx(1-x),\\
  C_c&=uc^2-v+(1-c)^2uv/Z,\\
  \phi_c(x)&=\frac{x[ca+(1-x)C_c]}{\Delta(x)},\\
  L(c;x)&=gc^2+\frac{K(1-c)^2}{Z}+4\sum_i\phi_c(x_i),\\
  V(x)&=\min_{c\in\mathbb R} L(c;x).
 \end{aligned}                                                       \tag{1}
\]
这里 \(\phi_c\) 的自变量是单块比例，\(L,V\) 的自变量是整组分配。\(g>0\) 是该步输入的对偶参数。给定它与 \(Z,u,v\)，要求下一参数 \(g'\) 对每种分配都使单步矩阵不等式成立。由有限对偶式 (2)，最小可用值正是 \(\max_x V(x)\)。扇区直和上的不等式等价于各扇区的不等式同时成立，每个扇区可以有自己的极小点。

**定理。** 设
\[
 \begin{gathered}
   1\le Z\le1.10,\quad 0<v\le0.55,\quad 0\le u\le0.60v,\\
   w\le0.36,\qquad k\le1.30,\qquad K\ge10^6(1+g).
 \end{gathered}                                                       \tag{2}
\]
记
\[
 E=(1,f),\qquad F_s=(\rho/2+s,\rho/2-s),\qquad
 s=\begin{cases}1/(24q),&q\ \text{为奇数},\\0,&q\ \text{为偶数或 }\infty.\end{cases}
\]
则有精确有限公式
\[
 \boxed{\qquad \max_x V(x)=\max\{V(E),V(F_s)\} .\qquad}                  \tag{3}
\]
任何最大分配必为这两者之一。若 \(k\le1.06\)，或在同一组 \(Z,u,v\) 上有
\(\sum_{E}\phi_1-\sum_{F_0}\phi_1\ge0.001\)，则唯一最大分配为 \(E\)。两端同值时，它们恰是所有最大分配。还有以下偏导下界，求导时固定对偶参数，只改变分配。
\[
 V(E)=V(F_s)\quad\Longrightarrow\quad
       -\left.\partial_z V(F_{\sqrt z})\right|_{z=s^2}>0.000013 .        \tag{4}
\]
此导数对 \(z=0\) 也有定义。式 (4) 采用 (1) 的整体尺度，含因子 4。

式 (2) 的块数条件是便于复核的充分界，未作最小化。所有结论对分母和有效块数一致。第 5 节说明为何这些条件覆盖第十一卷中每个固定长度的极限最优解附近。

## 2. 先对每个扇区精确极小化

记
\[
 \begin{aligned}
  \phi(x)&=\phi_1(x)=\frac{x[Z+(v-u)x]}{\Delta(x)},\\
  \psi(x)&=\frac{x[a+2u(1-x)]}{\Delta(x)},\qquad
  \omega(x)=\frac{u(1+v/Z)x(1-x)}{\Delta(x)},\\
  \Phi&=\sum_i\phi(x_i),\qquad Y=\sum_i\psi(x_i),\qquad W=\sum_i\omega(x_i).
 \end{aligned}
\]
直接展开 \(\phi_c=\phi+(c-1)\psi+(c-1)^2\omega\)。式 (1) 中 \(L\) 关于 \(c\) 的二阶导数为 \(2(g+K/Z+4W)>0\)。因此
\[
 \begin{aligned}
 c_x&=1-\frac{tZ(g+2Y)}{1+tZ(g+4W)},\\
 V(x)&=g+4\Phi-\frac{tZ(g+2Y)^2}{1+tZ(g+4W)} .                         \tag{5}
 \end{aligned}
\]
特别地，参数趋于固定值且 \(t\to0\) 时，式 (5) 光滑延拓到 \(c_x=1,\ V(x)=g+4\Phi\)。对 \(E,F_s\) 的各项，这一延拓关于 \(t,Z,u,v,g\) 及 \(z=s^2\) 实解析，因为两块相加后是对称有理函数且分母一致远离零。与分配无关的值 \(g\) 在两候选相减时消去。

以下控制所有极小点。设 \(D(x)=1-wx(1-x)\ge0.91\)，因 \(\Delta=ZaD,\ u\le0.33\)，有
\[
    Y\le\frac{\rho(1+0.66)}{0.91}<2,\qquad
    W\le\frac{\rho\cdot0.33\cdot1.55}{0.91}<1 .
\]
结合 (2)、(5)，得到
\[
       0\le1-c_x\le 1.10(g+4)/K<5\cdot10^{-6}.                         \tag{6}
\]
固定任意 \(c\) 满足 \(0\le1-c\le5\cdot10^{-6}\)，写
\[
 \ell_c=ca+C_c,\qquad
 \lambda_c=\ell_c/(Za),\qquad d_c=-C_c/\ell_c,\qquad
 k_c=w/d_c,\qquad
 \phi_c(x)=\lambda_c\,\frac{x(1+d_cx)}{D(x)} .
\]
有
\[
 \begin{gathered}
   0\le -C_c-(v-u)
       =(1-c)u[1+c-(1-c)v/Z]\le2(1-c)u,\\
   0\le Z-\ell_c\le(1-c)(Z+v+u)<0.00002.
 \end{gathered}
\]
由 \(u/(v-u)\le1.5,\ a\le1.65\) 可得
\[
 \lambda_c>0.60,\qquad d\le d_c\le1.0001d<0.551,\qquad k_c\le k.        \tag{7}
\]
尤其当前缀某些 \(v\) 很小时，仍有相对控制 \(d_c/d\le1.0001\)。

## 3. 用满预算，只留两正项

若分配从 \(x\) 改成 \(y\)，恒有
\[
             V(y)-V(x)\ge L(c_y;y)-L(c_y;x).                         \tag{8}
\]
这里在新分配的极小点作比较。凡是在 (6) 的整个范围内对固定 \(c\) 严格改善的操作，都会严格改善 \(V\)。

对固定 \(c\)，归一化单项 \(D(x)^2(\phi_c/\lambda_c)'(x)=1+2d_cx-w(1+d_c)x^2>0\)，这是 (2)、(7) 的直接推论。故最大分配用满 \(\rho\)，在网格上有余量时至少能加一格。若有三项或更多正项，取最小两项 \(x,y\)，则 \(b=x+y\le2\rho/3=13/18\)。置 \(G(X)=(1+d_cX)/D(X)\)，有
\[
  G(X)-G(Y)=
    \frac{(X-Y)d_c[1+k_c(1-X-Y)-wXY]}{D(X)D(Y)} .
\]
取 \((X,Y)=(b,x)\) 或 \((b,y)\)，方括号至少为
\(1-1.30\cdot4/9-0.36(13/18)^2>1/5\)。于是
\[
          \phi_c(b)-\phi_c(x)-\phi_c(y)\ge (2/5)\lambda_c d_c xy>0 .
\]
由 (8)，合并两项严格改进，即使 \(xy\) 任意小也成立。由 \(\rho>1\)，最大分配恰有两个正项。

**固定 \(c\) 的两端判据。** 从现在起 \(x+y=\rho,\ p=xy,\ f\le p\le\rho^2/4<0.30\)。两项和除以 \(\lambda_c\) 后是
\[
 \begin{aligned}
  M_b(p)&=\mathcal N_b(p)/\mathcal D(p),\qquad b=d_c,\\
  \mathcal N_b(p)&=\rho+b\rho^2+[-2b+w(\rho(1-b)-2)]p+2bw p^2,\\
  \mathcal D(p)&=D(x)D(y)=1-w\rho(1-\rho)+w[w(1-\rho)-2]p+w^2p^2 .
 \end{aligned}                                                       \tag{9}
\]
对任一 \(p\)，写 \(M=M_{d_c}(p)\)，有
\[
       k_c M\le \rho(k_c+w)/0.91\le83/42<1.98 .                        \tag{10}
\]
取区间端点的较大值 \(M_*\)。若 \(w>0\)，则 \(\mathcal N_{d_c}-M_*\mathcal D\) 严格凸，因二次系数为 \(w(2d_c-wM_*)>0\)。两端非正，内部严格为负。若 \(w=0\)，则 (9) 是严格递减的一次式。

若 \(k\le1.06\)，同[分配比较第 3 节](capacity-terminal-shape.md)一样，比较 \(E,F_0\)，写 \(H=\rho/2\)，得到
\[
 \frac{\sum_E\phi_c-\sum_{F_0}\phi_c}{\lambda_c}
  \ \ge\ \frac{(1-H)d_c}{D(H)}
       \left[1-(k_c+w)H-\frac{f(1+k_c)}{0.91}\right]>0 .
\]
末括号至少为 \(1-1.42H-2.06f/0.91>0.04\)。若 \(\sum_E\phi_1-\sum_{F_0}\phi_1\ge0.001\)，则由 (6) 和 \(Y<2,\ W<1\)，每个分配的 \(\sum\phi_c\) 较 \(\sum\phi_1\) 变化不足 \(0.00002\)，同样得到严格比较。因此在这两种情形，取 \(c=c_E\) 已使 \(E\) 严格优于一切其他分配，(8) 证明 \(E\) 是唯一最大者。

一般情形中，固定 \(c\) 的两端判据尚不足以证明 (3)。使 \(E\) 与 \(F_s\) 分别极小化的两个 \(c\) 可能不同。

## 4. 极小化后在新坐标中严格凸

只须考虑 \(k>1.06\)。此时 \(w>0\)，且
\[
        k^2/w=\frac{4uvZ}{a(v-u)^2}\le15,\qquad
        d=w/k>0.07,\quad w>0.07 .                                   \tag{11}
\]
以下把两正项对应的 \(L,V,c_x\) 分别写为 \(L(c,p),V(p),c(p)\)，沿用式 (9) 中的积变量。整个连续区间都可以代入，取最大时再限制到真实网格。因分母不为零，端点导数按解析延拓理解。

在 \(c=c(p)\) 处，\(L_c=0\)。隐式求导给出
\[
         V'=L_p,\qquad V''=L_{pp}-\frac{L_{pc}^2}{L_{cc}} .            \tag{12}
\]
最后一项正是各分配分别极小化造成的曲率损失。式 (9) 在固定 \(c\) 下满足
\[
 \begin{aligned}
  L_{pp}+2\frac{\mathcal D'}{\mathcal D}L_p
     &=\frac{4\lambda_c}{\mathcal D}
          \big(\mathcal N_{d_c}''-M_{d_c}\mathcal D''\big)\\
     &=\frac{8\lambda_c w}{\mathcal D}(2d_c-wM_{d_c})
        >8\cdot0.60\cdot0.07^2\cdot0.02 .
 \end{aligned}                                                       \tag{13}
\]
这里用 (7)、(10)、(11) 和 \(\mathcal D\le1\)，没有把 \(c\) 的偏导混入左侧。

**控制交叉项。** 令
\[
     A_c=2uc+2(c-1)uv/Z,\qquad
     \tilde b=-\frac{A_c}{a+A_c},\qquad
     \tilde\lambda=\frac{a+A_c}{Za}.
\]
此处 \(\tilde b,\tilde\lambda\) 是 \(\partial_c\phi_c\) 的归一化参数。由 \(0\le A_c\le2u\le0.66\)，得 \(-0.4\le \tilde b\le0,\ 0<\tilde\lambda\le1.66\)。直接求导有
\[
     \partial_c\phi_c(x)=\tilde\lambda\frac{x(1+\tilde b x)}{D(x)},\qquad
     L_{pc}=4\tilde\lambda \frac{\mathcal N_{\tilde b}'-M_{\tilde b}\mathcal D'}{\mathcal D} .
\]
式 (9) 给出
\[
 0\le M_{\tilde b}\le\rho/0.91<1.20,\qquad
 |\mathcal N_{\tilde b}'|\le0.8+0.36+4\cdot0.4\cdot0.36\cdot0.3<1.34,
 \qquad |\mathcal D'|\le0.36(2+0.36f)<0.74 .
\]
因 \(\mathcal D\ge0.91^2\)，得
\[
        |L_{pc}|\le\frac{4\cdot1.66(1.34+1.20\cdot0.74)}{0.91^2}
                        <18 .
\]
由 \(L_{cc}\ge2K/Z\) 和 (12)、(13)，得到
\[
 \begin{aligned}
 V''+2\frac{\mathcal D'}{\mathcal D}V'
 &>8\cdot0.60\cdot0.07^2\cdot0.02
       -\frac{18^2\cdot1.10}{2\cdot10^6}>0.00029 .
 \end{aligned}
\]

**换元。** 定义
\[
      y(p)=\int_f^p\frac{dr}{\mathcal D(r)^2},\qquad
      \mathcal V(y(p))=V(p).
\]
于是
\[
        (\mathcal D^2 V')'>0.00029\cdot0.91^4>0.00019,\qquad
        \mathcal V''(y)=\mathcal D^2(\mathcal D^2 V')'
                         >0.00019\cdot0.91^4>0.00013 .                 \tag{14}
\]
这是真实扇区先极小化后的统一严格凸性。当前网格上最小和最大可行积分别为 \(f\) 和 \(p_s=\rho^2/4-s^2\)，对应 \(E,F_s\)。每个内部点的值都严格低于端点连线。即使可行积不连续，结论也成立。更明确地，因 \(dy/dp\ge1\)，
\[
      \max\{V(f),V(p_s)\}-V(p)
        \ge\frac{0.00013}{2}(p-f)(p_s-p),
                         \qquad f\le p\le p_s .
\]
结合第 3 节即得 (3)。

若两端同值，由 (14) 积分有
\[
   V'(p_s)\ge\mathcal V'(y(p_s))
       >\frac{0.00013}{2}y(p_s)
       \ge\frac{0.00013}{2}\left(\frac7{24}-f\right)>0.000013 .
\]
因 \(p_s=\rho^2/4-z\)，这就是 (4)。同理 \(V'(f)<-0.000013\)。这些是固定对偶参数下的斜率，参数随网格变化时还须另外使用驻点或匹配条件。

## 5. 与固定轮数极限解的衔接

以下核对[第十一卷短链定理](capacity-parity-small.md)的参数。沿用该定理从前缀到末步的编号。用于反向读出时顺序反转，传入 \(g\) 的大小需逐步核对。

* 前缀使用 \(1.02\le Z\le1.06,\ 0<v\le0.232,\ 0\le u\le0.56v\)。在这组范围内 \(w<0.12,\ k<1.06\)。例如 \(k\) 的上界为 \(4\cdot0.56\cdot0.232/[0.44(1.02+0.44\cdot0.232)]<1.06\)。因此 \(E\) 仍为唯一最大分配。
* \(J=2,3\) 时，末步的两个解盒满足 (2) 的形状条件，且 \(\sum_E\phi_1-\sum_{F_0}\phi_1\) 分别严格大于 \(0.029,\ 0.002\)。所以末步也只能用 \(E\)。
* \(J\ge4\) 时，末步各解盒满足 \(0<u<0.232,\ 0.50<v<0.52,\ 1.02<Z<1.04,\ w<0.36,\ k<1.30\)。各末步解盒中的 \(w,k\) 和 \(J=2,3\) 时的端点差均已由[短链程序](verify_parity_small.py)作整盒核验。对这些末步，(3) 允许只解两个候选的平局方程。平局成立后，任何第三类分配都严格落后。
* 若也考虑 \(J=1\)，可取 \(u=0,\ S=1+f^2,\ W_0=f(1-f)\)，令
\[
     v^2=\frac14+\frac{W_0}{(1+2\sqrt S)^2},\qquad Z=2v\sqrt S .
\]
  事实上 \(\Phi(E)=S/Z+W_0/(Z+v)\)，故这对参数满足 \(-\partial_Z\Phi(E)=1,\ -\partial_v\Phi(E)=1-1/(4v^2)\)。有 \(1<Z<1.10,\ 0<v<0.55,\ w=k=0\)，同样适用 \(E\) 的严格判据。

对固定 \(J\)，这些极限解随 \(s\in[0,1/24]\) 连续，取值集紧。所有有关 \(Z,u,v,w,k\) 的上、下界均有严格余量，唯有 \(u=0\) 的约束按 \(u\ge0\) 取相对邻域。对前缀，固定 \(J\) 时各 \(v>0\)，因此可取一个不随网格变化的共同邻域。只要初始 \(g\) 正且有界，按 (5) 更新的各步也有共同上界。具体地，\(\Phi\le\rho/0.91<1.20\)，取 \(c=1\) 知 \(0<g'\le g+4.8\)。正性也可直接从有限对偶的正定逆矩阵得到。于是若初始 \(g\le G_0\)，取
\[
                     K\ge 10^6(1+G_0+4.8J)
\]
就足以在这一区域内使用单步定理。这里的界只负责每步分配最大值。有限 \(K\) 的各层匹配方程是否已有该邻域内的解、以及何时能取到整条链的上界，是另外的证明任务。

## 6. 复核

在本目录运行 [verify_analytic_shape.py](verify_analytic_shape.py)，仅需 Python 标准库和启用断言。

~~~text
python -B verify_analytic_shape.py
~~~

程序以有理数核验上述数值余量，直接按每块二阶矩阵求逆并核对 (5)。另对五组参数及 \(n=12,24\) 枚举全部满预算整数分拆，共 12670 项，覆盖两种不同的获胜分配。这部分仅排查符号、归一化和候选分支错误。任意网格与连续模型的结论来自前文的全域证明。
