# 不等长小块的逐块下界

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[逐块过渡计划](plan-unequal-arbitrary-transition.md)，接续[共同下界](capacity-arbitrary-lower.md)。本地理论稿，待独立复核。

## 1. 适用从单点到大块的任意混合

小侧 \(S\) 个地址按任意方式分为 \(K\ge2\) 个非空块，第 \(i\) 块长为 \(n_i\)，\(p_i=n_i/S\)。每步一次标准位查询，保证正确，按最坏查询次数计。允许任意辅助系统、相干闲置、中途测量和轮间控制。考虑两种任务。

- 输入可全空或恰有一个标记，报告空或标记所在块。置 \(\lambda=0\)。
- 另有一个可以查询的大块，长为 \(A\ge S\)，全局恰有一个标记，报告所在块。置 \(\lambda=\arcsin(1/\sqrt A)/\arcsin(1/\sqrt S)\)。

两者都令
\[
 \begin{aligned}
 h&=S^{-1/2},\quad p=\pi/2,\quad \beta=2\arcsin h,\quad
 T=\lceil p/\beta\rceil,\quad L=T\beta=p+\Delta,\\
 E&=\frac{\pi(1-\lambda^2)}8+
                   \frac{1+\lambda^2}{8\lambda}\sin(\pi\lambda),
                 \qquad E(0)=\pi/4 .
 \end{aligned}
\]
最少次数属于 \(\{T,T+1\}\)，见[共同下界第 1 节](capacity-arbitrary-lower.md)。置
\[
 \begin{aligned}
 f(x)&=5/2-4x+3x^2/2,\qquad
 B(e,y)=\min_{0\le x\le1}\{ex^2+y f(x)\}\\
 &=\begin{cases}
    5y/2-8y^2/(2e+3y), &0<y\le 2e,\\
    e, &y\ge 2e,\ y>0 .
   \end{cases}
 \end{aligned}
\]
这里 \(e\ge0,\ y>0\)。由 \(\sin(\pi\lambda)\le\pi\lambda\) 有 \(0\le E\le\pi/4\)。定义
\[
 F=\sum_i B(Ep_i,h(1-p_i)),\qquad F_0=\sum_i B(Ep_i,h) .
\]

**定理。** 若 \(T\) 步可行，则在充分大的 \(S\) 上一致满足
\[
 \boxed{\quad S\Delta\ \ge\ F_0-O(\sqrt{Eh}) .\quad}                  \tag{1}
\]
当 \(E>0\)，还有保留 \(1-p_i\) 的相对误差版
\[
 \boxed{\quad S\Delta\ \ge\ \big(1-O(\sqrt{h/E})\big) F .\quad}        \tag{2}
\]
所有常数均为绝对常数。两个结论都是必要条件。没有要求最短块远离单点，也没有要求各块长度同阶。式 (2) 在 \(E\) 很小时可能没有判别力。

当各块等长时，\(F=B(E,(K-1)h)\)，与[可查大块的等分下界](capacity-access-lower.md)首项相同。若 \(n_i\) 与 \(\sqrt S\) 同阶，式 (1) 的主项可直接计算为
\[
             F_0=h\sum_i B(E n_i/\sqrt S,1).
\]
长度分布由此逐块进入判据。若 \(E\) 远离零且最短块远大于 \(\sqrt S\)，则 \(F=(5/2-o(1))(K-1)h\)，也恢复共同下界的首项。

以下证明式 (2)。由于 \(0\le f\le5/2\) 于 \([0,1]\)，
\[
                 0\le F_0-F\le(5/2)h\sum_i p_i=(5/2)h .
\]
又 \(F_0\le E\)，所以 \(E\ge h\) 时式 (2) 推出式 (1)。当 \(0\le E<h\)，式 (1) 由 \(F_0\le E\le\sqrt{Eh}\) 直接得到，式 (2) 在 \(E>0\) 时可取误差常数至少一。因此下文只需看
\[
                       h\le E\le\pi/4,\qquad D:=S\Delta<F\le E .     \tag{3}
\]

## 2. 均值代价和逐块终点

用[共同下界第 2 节](capacity-arbitrary-lower.md)的随动坐标和插值。令 \(b(t)\) 为小侧工作态均值，\(R_j=1-\|b(t)\|^2-\|\dot b(t)\|^2\ge0\) 为第 \(j\) 轮内恒定的剩余量。该文式 (3)、(4) 只使用两侧输出的正交性、均值运动和单槽查询给出的速度正交性。令 \(h_*=(\beta-\Delta)/2\)，可直接得到
\[
 \|b(p)\|\le\sqrt{\Delta/E}\le h,\qquad
 h_*\sum_j R_j+E\|b(L)\|^2
       \le\Delta+E\Delta(2\sqrt{\Delta/E}+\Delta).
\]
由式 (3)，充分大时 \(\Delta<\beta/2,\ h_*/h=1+O(h)\)。置 \(U=\|b(L)\|^2/h^2\)，则
\[
                     EU+\sum_j R_j/h\le (1+O(h))D .                \tag{4}
\]

用 \(e_0\) 表示标签空间所有地址的均匀单位向量，\(e_i\) 为第 \(i\) 块的均匀单位向量。定义
\[
 z_i=e_i-\sqrt{p_i}e_0,\qquad
 C=\sum_i z_i z_i^*,\qquad
 d_i^2=h^2(1-p_i).
\]
\(C\) 是块内常数且全体零和的正交投影。这些 \(z_i\) 一般不正交。求和恒等式来自 \(e_0=\sum_i\sqrt{p_i}e_i\)，故 \(C=\sum_i e_i e_i^*-e_0e_0^*\)。对第 \(j\) 步后的小侧标签态
\(\Psi_j=h\sum_x|x\rangle\otimes\psi_x\)，由终点倒数，记
\[
                  q_{i,l}=\|z_i^*\Psi_{T-l}\|/d_i .
\]
所有标签算子都默认在工作空间张量恒等。

令 \(a_i\) 为末态小侧第 \(i\) 块工作态均值的长度乘 \(\sqrt{n_i}\)。不同小块的答案空间正交，故 \(e_i^*\Psi_T\) 彼此正交，长度为 \(h a_i\)。又 \(b(L)=\sum_i\sqrt{p_i}\,e_i^*\Psi_T\)，所以
\[
 U=\sum_i p_i a_i^2,\qquad
 q_{i,0}^2=\frac{(1-2p_i)a_i^2+p_i U}{1-p_i}
           =a_i^2+\frac{p_i}{1-p_i}(U-a_i^2).                      \tag{5}
\]
当 \(p_i\) 接近一时，直接乘 \(Ep_i\) 可能把第二项放得太大。为此，定义终点系数与末段系数
\[
 \begin{aligned}
 y_i&=h(1-p_i),\qquad
 g_i=\min\{Ep_i,\sqrt{Eh}(1-p_i)\},\\
 b_i&=\min\{y_i,2Ep_i\}=\min\{y_i,2g_i\},\qquad
 \omega_i=b_i/y_i .
 \end{aligned}                                                       \tag{6}
\]
两个最小值相等是因为 \(E\ge h\)。由式 (5)，
\[
       \sum_i g_i q_{i,0}^2\le EU+\sqrt{Eh}\,U
                                     =(1+\sqrt{h/E})EU .           \tag{7}
\]
其中 \(b_i\) 是标量权重，与均值函数 \(b(t)\) 分开。

令 \(\Phi(z)=4(1/2+z)/(3/2+z)-3/2=5/2-4/(3/2+z)\)。直接极小化得
\[
 B(g_i,y_i)=b_i\Phi(g_i/b_i),\qquad
 \tfrac12 b_i\le B(g_i,y_i)\le B(Ep_i,y_i)\le\tfrac52 b_i .
\]
若 \(g_i<Ep_i\)，则 \(b_i=y_i,\ g_i/b_i=\sqrt{E/h}\)。此时 \(B(Ep_i,y_i)-B(g_i,y_i)\le4b_i\sqrt{h/E}\)。记 \(Z=\sum_i b_i\)，从而
\[
              Z/2\le F\le 5Z/2,\qquad
              \sum_i b_i\Phi(g_i/b_i)\ge F-4Z\sqrt{h/E}.            \tag{8}
\]
另有 \(F\ge Eh^2/2\)。因为至少一个 \(p_i\le1/2\)，对它有 \(p_i\ge h^2,\ y_i\ge h/2\)，故充分大时 \(b_i\ge Eh^2\)。这个粗下界将用于只有一个极大块和极少小块的情形。

## 3. 把单步反射分到各小块

在任一步，工作空间中令小侧地址 \(x\) 变号的投影记作 \(P_x\)，各投影两两正交。置
\[
 Jv=\sum_x |x\rangle\otimes P_xv,\qquad
 M=\sum_x |x\rangle\langle x|\otimes P_x,\qquad
 Y=(I-M)\Psi ,
\]
其中 \(\Psi\) 是本步输入，输出为 \(\Psi'=Y-M\Psi\)。若本步为倒数第 \(l\) 轮，记此 \(Y\) 为 \(Y_l\)，即本步序号 \(j=T-l+1\)。

在标签上令 \(W_i\) 为对角元 \(|z_i(x)|\) 的对角算子。每个标记输入态的范数为一，故 \(\|W_i\Psi\|^2=h^2\|z_i\|^2=d_i^2\)。由于 \(M\Psi\) 在不同标签上的工作分量正交，且 \(M\) 与 \(W_i\) 交换，
\[
             \|z_i^* M\Psi\|^2=\|W_i M\Psi\|^2=d_i^2-\|W_iY\|^2 .
\]
取步前、步后两向量之差，并用平行四边形恒等式，逐块得到
\[
 \begin{aligned}
   (q_{i,l}+q_{i,l-1})^2/4&\ge 1-\|W_iY_l\|^2/d_i^2,\\
   (q_{i,l}^2+q_{i,l-1}^2)/2-1
        &=\big(\|z_i^*Y_l\|^2-\|W_iY_l\|^2\big)/d_i^2 .
 \end{aligned}                                                       \tag{9}
\]

下面只需要末 \(2r\) 步，\(r=\lfloor h^{-1/2}\rfloor\)。充分大时 \(2r<T\)。由[共同下界第 3 节](capacity-arbitrary-lower.md)的单步分解，
\[
 Y_l=(I-M)(e_0\otimes\widetilde b_l)+w_l,\qquad
 \|w_l\|^2=R_{T-l+1},\qquad
 \|\widetilde b_l\|\le\frac{\|b(t_l)\|}{\sqrt{1-h^2}},\quad
 t_l=L-(l-1/2)\beta .
\]
这里的 \(P_x,J,M\) 随步改变。该分解只用到小侧均匀标签及其在本轮的反射方向，与如何分块无关。具体地，令 \(P=\sum_xP_x\)，将本步初始态分成均匀层、映射 \(v\mapsto(h e_0\otimes v-Jv)/\sqrt{1-h^2}\) 的像和正交余量 \(w_l\)，其中 \(Pv=v\)。中点插值给出 \(\widetilde b_l=(I-P)b(t_l)+P b(t_l)/\sqrt{1-h^2}\)，正交余量满足 \(Mw_l=0\)。又因 \(\|\dot b\|\le1,\ \|b(p)\|\le h,\ t_l<p\)，
\[
 J_0:=\sum_{l=1}^{2r}\|\widetilde b_l\|^2
 \le \frac{1}{1-h^2}\sum_{l=1}^{2r}\big(h+(l-1/2)\beta\big)^2
                         =O(\sqrt h).                              \tag{10}
\]

## 4. 逐块配对

设
\[
 u_j=\frac{(r-j)(r-j+1)}{r(r+1)},\qquad
 v_{2j+1}=v_{2j+2}=u_j\quad(0\le j<r),\qquad u_r=0 .
\]
对块 \(i\)，把 \(q_{i,l}\) 简写为 \(q_l\)。考虑
\[
 \mathcal P_i=(g_i/b_i)q_0^2+
                    \sum_{l=1}^{2r}v_l\left(\frac{q_l^2+q_{l-1}^2}{2}-1\right).
\]
沿用[共同下界第 4 节](capacity-arbitrary-lower.md)的配对。首对 \(q_0^2,q_1^2\) 的系数为 \(A_0=1/2+g_i/b_i,\ B_0=1\)。其后 \(q_{2j}^2,q_{2j+1}^2\) 的系数为
\(A_j=(u_{j-1}+u_j)/2,\ B_j=u_j\)，末对 \(B_r=0\)。
每个 \(j<r\) 用加权柯西不等式和式 (9) 第一行，
\[
 A_jq_{2j}^2+B_jq_{2j+1}^2
 \ge\frac{4A_j B_j}{A_j+B_j}\left(1-\frac{\|W_iY_{2j+1}\|^2}{d_i^2}\right).
\]
前因子至多为四。对于 \(1\le j\le r\)，它比系数和少
\[
          (A_j-B_j)^2/(A_j+B_j)\le 1/[r(r+1)] .
\]
末对的前因子为零，只用其非负性。扣除常数项后得到
\[
 \Phi(g_i/b_i)\le \mathcal P_i+\frac1{r+1}
                   +4\sum_{l=1}^{2r}\|W_iY_l\|^2/d_i^2 .
\]
再用式 (9) 第二行，舍去其中的负项，乘 \(b_i\) 并对所有块求和。因 \(b_i/d_i^2=\omega_i/h\) 且 \(0\le v_l\le1\)，
\[
 \begin{aligned}
 \sum_i b_i\Phi(g_i/b_i)&\le\sum_i g_i q_{i,0}^2+Z/(r+1)+L_1+4L_2,\\
 L_1&=\frac1h\sum_{l=1}^{2r}\sum_i\omega_i\|z_i^*Y_l\|^2,\qquad
 L_2=\frac1h\sum_{l=1}^{2r}\sum_i\omega_i\|W_iY_l\|^2 .
 \end{aligned}                                                       \tag{11}
\]

## 5. 所有块共用同一份剩余量

令 \(\Lambda^2=\sum_i\omega_i W_i^2\)，取非负平方根。若地址 \(x\) 属于块 \(j\)，则
\[
  (\Lambda^2)_{xx}
    =h^2\left(\omega_j\frac{(1-p_j)^2}{p_j}
                         +\sum_{i\ne j}\omega_i p_i\right).
\]
这由 \(z_i=e_i-\sqrt{p_i}e_0\) 逐项得到。利用
\(\omega_j\le 2E p_j/[h(1-p_j)]\)，有
\[
                 \|\Lambda\|^2\le h^2+2Eh,\qquad
                 \|\Lambda e_0\|^2=h Z .                            \tag{12}
\]
极短的块在这里自动获得较小的权重。因 \(\Lambda\) 与各步 \(M\) 交换，式 (10)、(12)、(4) 给出
\[
 L_2\le 2 Z J_0+\frac{2\|\Lambda\|^2}h\sum_j R_j
                                      =O(\sqrt h\, F).               \tag{13}
\]

**保留 \(L_1\) 中剩余量的系数一。** 由 \(z_i^* e_0=0\)，
\[
                  z_i^*Y_l=z_i^* w_l-h z_i^*J\widetilde b_l .
\]
因 \(\sum_i z_i z_i^*=C\)，有 \(\sum_i\|z_i^*w_l\|^2\le\|w_l\|^2\)。对任意块指标集 \(I\)，记 \(\Lambda_I^2=\sum_{i\in I}\omega_i W_i^2\)。不同 \(P_x\) 的像正交，故第二部分的加权平方和满足
\[
 \mathcal B_I:=\frac1h\sum_{l=1}^{2r}\sum_{i\in I}
           \omega_i\|h z_i^*J\widetilde b_l\|^2
   =h\sum_{l=1}^{2r}\|\Lambda_I J\widetilde b_l\|^2
   \le h\|\Lambda_I\|^2 J_0 .
\]
由式 (12)、\(E\ge h\) 及 \(F\ge Eh^2/2\)，有 \(\mathcal B_I=O(\sqrt h\,F)\)。

对 \(I_-=\{i:\omega_i<1/2\}\)，用
\(\omega_i\|u-v\|^2\le\|u\|^2+2\omega_i\|v\|^2\)。
对其余 \(I_+\)，需要更细一点的估计以控制交叉项。由 \(i\in I_+\) 可知 \(p_i\ge h(1-p_i)/(4E)\)。因此式 (12) 前的逐地址表达给出
\[
 \|\Lambda_{I_+}\|^2\le h^2+4E Z,\qquad
 \mathcal B_{I_+}\le (h^3+4EhZ)J_0=O((h/E) F).
\]
确实，所属块项至多为 \(4Eh\omega_i(1-p_i)=4E b_i\)，其他项至多为 \(h^2\)。最后一步用 \(h^3\le 2(h/E)F,\ Z\le 2F,\ E\le1\) 及 \(J_0=O(1)\)。

将两组相加，在 \(I_+\) 的交叉项中用柯西不等式，得到
\[
 \begin{aligned}
 L_1
 &\le\sum_j R_j/h+2\mathcal B_{I_-}+\mathcal B_{I_+}
                +2\sqrt{\mathcal B_{I_+}\sum_j R_j/h}\\
 &\le\sum_j R_j/h+O(\sqrt{h/E}\,F).
 \end{aligned}                                                       \tag{14}
\]
这里的 \(\sum R_j/h\) 只计算一次，未因块数增加而放大。

最后，将式 (7)、(13)、(14) 代回式 (11)，再用式 (4)、(8) 和 \(1/(r+1)\le\sqrt h\)，得
\[
 F\le EU+\sum_j R_j/h+O(\sqrt{h/E}\,F)
   \le D+O(\sqrt{h/E}\,F).
\]
这证明式 (2)，从而式 (1) 也成立。
