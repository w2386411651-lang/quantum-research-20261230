# 跨块并行最多节省一轮

2026 年 12 月 29 日。RuoyuLiu，依据[有限差距计划](plan-para-one.md)。本地研究稿。

## 1. 任意精度的轮数夹界

在[并行曲线稿](para-curve.md)的查询模型中取 \(K\ge3,\ 1\le m\le n\)。记 \(P_T^{\rm all}\) 为全部并行扇区的最优成功率，\(P_T^{\rm one}\) 为每个变号集合限于同一块时的最优成功率。令 \(U_T\) 为曲线稿给出的上界，已知精确值处仍按该稿公式定义，\(m=n\) 时用[整块公式](para-global.md)。

**定理。** 对每个整数 \(T\ge0\)，
\[
 \boxed{\qquad
 P_T^{\rm one}\ \le\ P_T^{\rm all}\ \le\ U_T\ \le\ P_{T+1}^{\rm one}.
 \qquad} \tag{1}
\]
因此对任意目标成功率 \(P\in[0,1]\)，设 \(Q_{\rm low}=\min\{T:U_T\ge P\}\)，则最少轮数满足
\[
 Q_{\rm low}\le Q_{\rm all}\le Q_{\rm one}\le Q_{\rm low}+1 . \tag{2}
\]
当 \(m\mid n\) 时，\(Q_{\rm one}\) 等于最佳固定分组算法的轮数。非整除时仍可由[单块扇区稿](para-single.md)的有理块长精确计算。式 (2) 适用于曲线稿比例条件失败的区域。[两轮稿](para-example.md)和[有限比较](para-phase.md)给出严格节省一轮的实例，故常数一不能统一减小。

## 2. 只须比较一个全局前缀和一个局部后缀

前两个不等式已知。证明最后一个不等式。若 \(m=n\)，单块扇区足够。下设 \(m<n\)，沿用曲线稿中的 \(K,k,\rho,L,\ell,\theta,\delta,G,A_0,B_0,C_0,W,H_+,a\)。在 \(T\le\ell\) 的早段，单块扇区可以实现 \(U_T\)。当 \(T+1\ge G\)，全局集中搜索可在 \(G\) 轮准确读出，亦满足要求。只须考虑
\[
 \ell<T,\qquad T+1<G,\qquad t=T-\ell,\quad d=2\theta,\quad \alpha=td.
\]
特别地 \(G\ge4\)，所以 \(\theta<\pi/14\)，\(L>19\)，其中用了 \(\sin\theta<\theta\) 与 \(\pi<22/7\)。此时 \(0<\alpha<\alpha+d<\pi/2\)。目标上界为
\[
 U_T=1-a^2[v]_+^2,\qquad v=A_0\cos\alpha-W\sin\alpha.
\]

## 3. 查询占比较大时用全局集中搜索

若 \(\rho\ge3/16\)，则 \(\ell=1\)。事实上 \(\ell\ge2\) 要求
\(\cos(3\delta/2)>\cos\phi_c\cos(\delta/2)\)，即
\(1-4\rho>(K-2)/(2k)\)，从而 \(\rho<K/(8k)\le3/16\)。

此时 \(A_0=1-4/L>0\)，记 \(\chi=\arccos(a A_0)\)。由 \(L>19,\ 1/K=1/(\rho L)\)，有
\[
 \begin{aligned}
 \cos(5\theta)
 &=\cos\theta\,(1-12/L+16/L^2)
 \le 1-10/L,\\
 a A_0&\ge(1-1/K)(1-4/L)
 \ge 1-(4+16/3)/L>1-10/L .
 \end{aligned}
\]
故 \(\chi<5\theta\)。因为 \(T+1=t+2<G\)，有
\(\alpha+5\theta=(2(T+1)+1)\theta<\pi/2\)。
取 \(T+1\) 轮全局集中搜索，其末端差为
\(\cos(\alpha+5\theta)/\cos\theta\)。又 \(a\le\cos\theta\)，故成功率至少为
\[
 1-\cos^2(\alpha+5\theta)\ge
 1-\cos^2(\alpha+\chi)=U_T .
\]
这解释了为何在槽数接近块长时可以省去局部后缀。

## 4. 查询占比较小时保留局部旋转

当 \(\rho<3/16\)，用 \(t+1\) 轮全局集中搜索，再做 \(\ell\) 轮局部集中搜索。全局段后的比例为 \(H_+=k/(L-1)\)，取第二层振幅的符号使其与 \(C_0\) 异号，零时任选。此时末端有符号差为
\[
 v'=A_0\cos(\alpha+d)-
 \left(|C_0|\sqrt{H_+/k}+B_0\sqrt{1-H_+}\right)\sin(\alpha+d).
\]
括号中系数至少为 \(W\sqrt{1-H_+}\)。事实上令
\(\lambda=\arcsin\sqrt{H_*},\ \mu=\arcsin\sqrt{H_+}\)，
由 \(H_*\le H_+\) 知 \(0\le\lambda\le\mu\le\pi/2\)。该系数等于 \(W\cos(\mu-\lambda)\ge W\cos\mu\)。因为全局段终点 \(p>|s|\)，局部段保持 \(p+s>0\)，必要时可相干混入闲置。确切地，若 \(v'\le0\)，则 \(p_f^2\le s_f^2\)。若 \(v'>0\)，即使有振幅为负，仍有 \(\big||p_f|-|s_f|\big|\le|p_f-s_f|=v'\)。所以只要证明 \(v'\le v\) 即可。由
\(\cos\alpha-\cos(\alpha+d)\ge \sin\alpha\sin d\)
与 \(\sin(\alpha+d)\ge\sin\alpha\)，只须证明
\[
 A_0\sin d\ge W(1-\sqrt{1-H_+}) .\tag{3}
\]

按局部轮数规则，\(\ell\delta\) 小于
\(\arccos(\cos\phi_c\cos(\delta/2))+\delta/2<\pi\)，故
\[
 \cos(\ell\delta)>\cos\phi_c(1-\rho)-\sqrt\rho
 \ge (1-\rho)/4-\sqrt\rho>-1/4 .
\]
从而 \(A_0>1-5/(2K)\)，并有
\[
 \sin d=2\sqrt{\rho/K}\sqrt{1-1/L}>\frac{19}{10}\sqrt{\rho/K},\qquad
 1-\sqrt{1-H_+}\le\frac{8}{15}H_+,\qquad
 H_+=\frac{k\rho}{K-\rho}\le\rho .
\]
第二式因 \(H_+<3/16\) 可得。

若 \(K\ge4\)，则 \(A_0>3/8\)，且
\[
 W^2=1+1/k-A_0^2<1/k+5/K<7/K .
\]
两边同时除以 \(\sqrt{\rho/K}\)，式 (3) 左边大于 \(57/80\)，右边小于
\((8/15)\sqrt{7\cdot3/16}<57/80\)。

若 \(K=3\)，则 \(\rho<3/19<4/25\)，上述余弦下界改进为 \(\cos(\ell\delta)>-1/5\)。于是 \(A_0>1/5,\ W\le\sqrt{3/2}\)，且 \(H_+\le(5/7)\rho\)。两边除以 \(\sqrt\rho\)，左边大于 \(19/(50\sqrt3)\)，右边小于
\((8/15)(5/7)(2/5)\sqrt{3/2}<19/(50\sqrt3)\)。这就证明了 (3)，从而 (1)、(2) 全部成立。

## 5. 两个后果

若 \(Q_{\rm low}\) 处是严格上界且该上界恰等于目标，则 \(Q_{\rm all}=Q_{\rm one}=Q_{\rm low}+1\)。若 \(Q_{\rm one}=Q_{\rm low}\)，则即使未解出实际最优成功率也已确定最少轮数。剩下需要辨别的只有相邻两个整数。

特别地，[放大规律稿](para-scale.md)中涉及周期二与四的目标，在每一个正整数倍数上都满足该稿的周期公式。整除时 \(Q_{\rm all}=T_0\)，不整除时由严格性和 (2) 得 \(Q_{\rm all}=T_0+1\)。该结论无须忽略前几个倍数。
