# 缩小临界误差与九千八百万地址的完整判定

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[同规模分界计划](plan-unequal-groups-refine.md)。本地研究稿，待独立复核。

## 1. 加强的下界

沿用[必要角度余量](capacity-groups-lower.md)的所有记号。\(S=Kn\)，全空或单标记，单槽零错误报块。记 \(h=S^{-1/2},\ \kappa=(K-1)h,\ d^2=\kappa h,\ a=\sqrt{1-h^2}\)。
本章把该文式 (1) 的相对误差从 \(O(\sqrt h)\) 压到 \(O(h)\)，与[临界曲线](capacity-groups-crossover.md)的充分条件同阶。

**定理。** 若用判空所需的 \(T\) 步就能完成任务，则存在绝对常数 \(C_*>0\)，充分大时一致有
\[
               S\Delta\ge(1-C_*h) F(\kappa).                         \tag{1}
\]
另有不依赖渐近常数的有限检验。应用于 \(S=98\,301\,600\) 时，在 \(K\ge2\) 的所有 359 种等分中，\(K\le1312\) 的 104 种都恰需 7787 次，其余 255 种都恰需 7788 次。此处只按块数区分等分，同一块数下的地址置换视为相同。

## 2. 用每轮的中点消掉均值的自然变化

记 \(p=\pi/2,\ \beta=2\arcsin h,\ L=T\beta,\ \Delta=L-p\)。有限检验假设
\[
  0\le\Delta<\beta/2,\qquad 1\le r,\quad 2r<T .
\]
因此每一轮中点都在 \((0,p)\) 内。由终点向前编号，令
\[
 t_i=L-(i-1/2)\beta,\quad s_i=\sin t_i,\quad
 \ell=h/a,\quad \lambda_i=\ell\cot t_i,\quad j=T-i+1 .
\]
在第 \(j\) 轮的中点，令 \(P\) 是本轮工作空间中非闲置部分的投影，\(V=P b(t_i),\ U=\dot b(t_i)\)。由前文式 (3) 及角度速度界，\(\langle N,b(t_i)\rangle\ge\cos t_i>0\)，故
\[
 \|U\|\le s_i,\qquad
 e_i=s_i+\langle N,U\rangle\ge0,\qquad
 \sum_{i=1}^T e_i=\frac{\sin\Delta}{2h} .
\]
最后一步由 \(2hU=b_j-b_{j-1}\) 以及 \(2hs_i=\cos((j-1)\beta)-\cos(j\beta)\) 望远镜求和得到。因此每一对相邻长度满足
\[
           q_i+q_{i-1}\ge2\|U\|\ge2|s_i-e_i| .                       \tag{2}
\]
所有 \(e_i\) 共同分担同一个总量。

依前文式 (6)，相邻两端的块间向量除以 \(d\) 后，分别等于
\(Cw/d+\ell JV+JU\) 和 \(Cw/d+\ell JV-JU\)。将平方按相反的权重相加，精确得到
\[
 \begin{aligned}
 M_i&=\tfrac12(1+\lambda_i)q_i^2+\tfrac12(1-\lambda_i)q_{i-1}^2\\
    &=(1-\lambda_i^2)\|U\|^2+
       \|Cw/d+\ell J(V+\cot t_i\, U)\|^2 . 
 \end{aligned}                                                        \tag{3}
\]
这里只保留 \(1\le i\le2r\)，于是 \(0\le\lambda_i<1\)。

对 \(B(t)=b(t)-N\cos t\)，有
\(V+\cot t_i\,U=P B(t_i)+\cot t_i\,P\dot B(t_i)\)。
由于 \(P b\) 在轮内是正弦与余弦的线性组合，\(\|PB\|^2+\|P\dot B\|^2\) 在该轮恒定。用前文式 (4) 之前的积分恒等式，
\[
 \sum_{i=1}^{2r}\|V+\cot t_i\, U\|^2
 \le\frac{1}{\beta s_{2r}^2}
      \int_0^L(\|B\|^2+\|\dot B\|^2)\,dt
 \le\frac{2\tan\Delta}{\beta s_{2r}^2}.
\]
各轮的 \(P\) 无须相同。取任一 \(0<d_0^2\le d^2\)，定义
\[
 E=\frac{\tan\Delta-C_L\cos^2 L}{h d_0^2},\qquad
 Z=\frac{C_L h}{d_0^2},\qquad
 H=\frac{\ell}{s_{2r}}\sqrt{\frac{2\tan\Delta}{\beta}},\qquad
 C_L=\frac{L}{2\sin L\,(\sin L-L\cos L)}.
\]
由前文式 (4) 及其中非首轮系数至少为 \(h\)，有
\[
          \sum_{i=1}^{2r}R_{T-i+1}/d^2\le E-Zq_0^2 .
\]
这同时给出 \(E\ge0\)。对任何 \(v_i\in[0,1]\)，由式 (3) 及直和空间的三角不等式，
\[
 Z q_0^2+\sum_{i=1}^{2r}v_i\big[M_i-(1-\lambda_i^2)s_i^2\big]
 \le Z q_0^2+\big(\sqrt{E-Zq_0^2}+H\big)^2
 \le E+2H\sqrt E+H^2 .                                                \tag{4}
\]

## 3. 有限下界与 359 种等分

取
\[
 w_j=\frac{(r-j)(r-j+1)}{r(r+1)},\quad
 v_{2j+1}=v_{2j+2}=w_j\quad(0\le j<r),\qquad w_r=0.
\]
收集式 (4) 左侧的平方项。令 \(\alpha_i\) 为 \(\sum v_i M_i\) 中 \(q_i^2\) 的系数，即
\[
 \alpha_i=\tfrac12 v_i(1+\lambda_i)+
                 \tfrac12 v_{i+1}(1-\lambda_{i+1})\quad(0\le i\le 2r)
\]
其中缺项取零。再令 \(A_0=\alpha_0+Z,\ A_i=\alpha_i\ (i\ge1)\)。取
\[
       P_j=\frac{4 A_{2j} A_{2j+1}}{A_{2j}+A_{2j+1}}
        \quad(0\le j<r) .
\]
因为 \(\lambda_i\) 递增，\(\alpha_{2j+1}=w_j(1+(\lambda_{2j+1}-\lambda_{2j+2})/2)\le1\)，故 \(P_j\le4\)。按式 (2) 及加权柯西不等式，
\[
 A_{2j}q_{2j}^2+A_{2j+1}q_{2j+1}^2
   \ge P_j(s_{2j+1}-e_{2j+1})^2
   \ge P_j s_{2j+1}^2-8e_{2j+1}.
\]
丢掉最后的非负项 \(A_{2r}q_{2r}^2\)，得 \(T\) 轮可行的必要条件
\[
 \boxed{\quad
 \sum_{j=0}^{r-1}P_j s_{2j+1}^2-\sum_{i=1}^{2r}v_i(1-\lambda_i^2)s_i^2
    \le E+2H\sqrt E+H^2+\frac{4\sin\Delta}{h} .
 \quad}                                                              \tag{5}
\]

**应用。** \(S=98\,301\,600\) 时，\(T=7787,\ S\Delta\) 约为 0.262267。取 \(r=1000,\ d_0^2=1331/S\)。[下界核验](verify_groups_large_lower.py)用 192 位 Arb 实球运算证明，式 (5) 左侧大于 1.95533，右侧小于 1.95376。这一个矛盾同时覆盖所有 \(K\ge1332\) 的等分，因为它们都满足 \(d^2\ge d_0^2\)。

对于较小的块数，[构造核验](verify_groups_large_upper.py)逐一检查全部 104 个可用约数。取[临界曲线](capacity-groups-crossover.md)中
\(\eta=a_*=4\kappa/(p+3\kappa),\ \omega=a_*/S\)。
先用该章式 (5) 算到倒数第二次查询前，再用式 (3) 两次，仅倒数第二步取 \(\xi=(5-(2-a_*)^2)/4\)。这里可直接令 \(\eta=a_*\)，因为这个有限检验只需要式 (4) 的两个不等式。逐一计算得到 \(-x_T>2.838\times10^{-11}\) 和 \(G>2.665\times10^{-9}\)。这给出全部较小块数的零错误算法。

| 地址总数 | 块数 \(K\) | 块长 \(n\) | 只判空 | 既判空又报块 |
|---:|---:|---:|---:|---:|
| 98301600 | 1312 | 74925 | 7787 | 7787 |
| 98301600 | 1332 | 73800 | 7787 | 7788 |

两行之间没有其他整除 \(S\) 的块数。上述完整分类无需假定一般问题对块数单调。

## 4. 为什么误差缩小为 \(O(h)\)

令 \(\kappa_0=\min(\kappa,p),\ d_0^2=\kappa_0 h\)。若 \(S\Delta\ge F(\kappa)\) 则已足够，所以只需考虑
\(\Delta\le h^2 F(\kappa)=O(\kappa_0 h^2)\)。
取 \(r=\lfloor 1/(8h)\rfloor\)。充分大时 \(2r<T,\ t_{2r}\) 有正的绝对下界，所有 \(\lambda_i=O(h)\)。式 (5) 右侧为
\[
              S\Delta/\kappa_0+O(h) ,
\]
因为 \(E\le \tan\Delta/(\kappa_0 h^2)=O(1)\)，且
\(H=O(h^{3/2})\)。这里说右侧的展开也用了 \(C_L\cos^2 L/(\kappa_0 h^2)=O(h^2)\)。

估计左侧时不能把每个 \(s_i\) 都换成一。改用正弦基准
\[
                  u_i=\sin(L-i\beta)/a,\qquad 0\le i\le2r .
\]
有 \(u_{i-1}=(1+\lambda_i)s_i,\ u_i=(1-\lambda_i)s_i\)，从而
\[
    \sum_{i=1}^{2r}v_i(1-\lambda_i^2)s_i^2
           =\sum_{i=0}^{2r}\alpha_i u_i^2 .
\]
对 \(1\le j<r\)，令 \(m=2j\)。第 \(j\) 对相对于这个基准的差精确等于
\[
 P_j s_{m+1}^2-\alpha_m u_m^2-\alpha_{m+1}u_{m+1}^2
   =-\frac{(\alpha_m u_m-\alpha_{m+1}u_{m+1})^2}
            {\alpha_m+\alpha_{m+1}} .
\]
这些平方损失总和为 \(O(h)\)。事实上 \(\alpha_m\) 与 \(w_{j-1}\) 同阶，\(\alpha_{m+1}\le w_j\)，且 \(|u_m-u_{m+1}|=O(h)\)，
\[
 |\alpha_m-\alpha_{m+1}|=O\big(w_{j-1}-w_j+h w_{j-1}\big),\qquad
 \frac{(w_{j-1}-w_j)^2}{w_{j-1}}\le\frac4{r(r+1)} .
\]
逐项估计之和为 \(O(1/r+rh^2)=O(h)\)。末个未配对项为 \(O(1/r^2)\)。

首对满足 \(\alpha_0=1/2+O(h^2),\ \alpha_1=1+O(h^2)\)，且 \(u_0,u_1,s_1\) 都是 \(1+O(h^2)\)。这里 \(u_0\) 只指基准数列首项。由 \(Z=C_L/\kappa_0=\pi/(4\kappa_0)+O(h^2)\) 及 \(4xy/(x+y)\) 对正参数的偏导至多为四，首对的差为
\[
 \begin{aligned}
 P_0s_1^2-\alpha_0 u_0^2-\alpha_1u_1^2
 &=\frac{4(1/2+\pi/(4\kappa_0))}{3/2+\pi/(4\kappa_0)}-\frac32+O(h^2)\\
 &=F(\kappa)/\kappa_0+O(h^2).
 \end{aligned}
\]
这是把 \(\kappa_0\) 截在 \(p\) 的原因。结合式 (5) 得 \(S\Delta\ge F(\kappa)-O(\kappa_0 h)\)。再用 \(F(\kappa)\ge\kappa_0/2\) 即得式 (1)。
