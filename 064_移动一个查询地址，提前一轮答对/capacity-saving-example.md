# 只在最后一步增加一种查询分配，可以把保证正确的轮数从八降到七

2026 年 12 月 30 日 UTC。RuoyuLiu，对应[节省轮数计划](plan-capacity-saving.md)第 3 项。本地理论稿，待独立复核。

## 1. 五个有限例子

共有 \(K\) 个等长块，每块 \(n\) 个地址，唯一标记，只报标记所在块。每轮至多用 \(m\) 个标准并行位查询，允许辅助空间、相干控制和闲置。取
\[
  t=1/K,\quad h=\sqrt t,\quad \rho=m/n=1+f,\qquad
  E=(1,f),\qquad F_z=(\rho/2+\sqrt z,\rho/2-\sqrt z),\qquad
  z=\frac{m\bmod 2}{4n^2}.
\]
坐标表示在各块内查询的比例，允许置换及补零。集中分配 \(E\) 查满一块，在第二块用完余额。\(F_z\) 把预算尽量平分给两块。\(P_J\) 为至多 \(J\) 轮的最优最坏输入成功率，\(P_J^E\) 只准集中和闲置。写 \(T,T_E\) 为两种限制下保证正确的最少轮数。

**定理。** 下表所有配置均满足 \(0.09230<f<0.09242\) 和
\[
 \boxed{\quad P_{J-1}<1,\qquad P_J^E<1=P_J,\qquad
 P_{J+1}^E=1,\qquad T=J,\quad T_E=J+1.\quad}                         \tag{1}
\]
只在正向最后一步允许 \(E,F_z\) 两种非空分配，已经可以达到 \(P_J=1\)。此前仅需 \(E\) 与闲置。表中的下界和宽度表示集中策略的最小失败概率严格落在由二者给出的开区间内。

| \(K\) | \(n\) | \(m\) | \(J\) | \(T_E\) | \(1-P_J^E\) 的下界 | 宽度 |
|---:|---:|---:|---:|---:|---:|---:|
| 99 | 3434 | 3751 | 7 | 8 | \(3.9778700536\cdot10^{-16}\) | \(10^{-26}\) |
| 99 | 3499 | 3822 | 7 | 8 | \(5.5049087475\cdot10^{-15}\) | \(10^{-25}\) |
| 894 | 6332 | 6917 | 22 | 23 | \(1.7677099313\cdot10^{-18}\) | \(10^{-28}\) |
| 1336 | 26843 | 29321 | 27 | 28 | \(2.0834520819\cdot10^{-20}\) | \(10^{-30}\) |
| 1336 | 38033 | 41544 | 27 | 28 | \(6.8950680096\cdot10^{-19}\) | \(10^{-29}\) |

每一行都允许同时把 \(n,m\) 乘以任意正整数 \(q\)，式 (1) 和表中失败概率的包围不变。原来的两个分配可将各块内的查询数乘以 \(q\) 后继续使用，未要求它们在细化网格上仍是最接近平分的选择。受限模型的三层矩阵只读取比例，因而不变。

这是对理想查询模型**零错误要求**的结论。若允许的错误概率超过表中的差别，不能从这里推出仍省一轮。也未计入辅助量子门、容错和读出代价。未声称表内参数是所有可能例子中最小的。

## 2. 先固定需要区分的轮数

沿用[三层反向读出定理](capacity-terminal-reverse.md)。设 \(e\) 为全体均匀向量，\(P=ee^\top\)，\(B\) 为块内零和投影，余下为块间层。各步对查询扇区作正交反射，允许直和。相邻边界只需这三层总长度分别一致。在反向顺序中，从均匀长度 \(p\) 与块内长度 \(r\) 满足 \(Kp^2+r^2=1\) 的读出曲线出发，\(J\) 步后最大的均匀长度为 \(\sqrt{P_J}\)。对任一固定的允许分配集合，同一内积逆序证明仍适用。

取
\[
 \beta=2\arcsin(h\sqrt\rho),\quad A=\cos\beta,\quad S=\sin\beta,\quad
 d^2=\frac{f(1-f)}{\rho(1-\rho t)},\qquad d>0.
\]
五组均直接核验了
\[
     \arcsin h+(J-1)\beta<\pi/2,\qquad (J+1)\beta>\pi/2.
\]
第一式由反向单步角度界给出 \(P_{J-1}<1\)。第二式保证 \(P_{J+1}^E=1\)。具体地，取 \(p=h\sqrt{(1-d^2)/(1-td^2)}=\sin\theta\)，\(r=d\sqrt{1-p^2}\)，满足读出等式。从这里反向执行集中步骤，每次把角度增加 \(\beta\)，保持块内占非均匀层的长度比 \(d\)。这是下节式 (2) 中取方向 \(a\) 的直接结果。执行 \(\lceil(\pi/2-\theta)/\beta\rceil-1\) 步后，余角 \(\gamma\in(0,\beta]\)。正向第一步以平方权重 \(\sin^2\gamma/S^2\) 使用 \(E\)，其余闲置，恰好接到该边界。所需总步数至多为 \(J+1\)。

剩下只需证明同一 \(J\) 下的两条严格不同的结论。对集中策略给出覆盖全部相干控制的上界。对允许额外分配的策略，给出能与均匀初态**精确拼接**的链。两侧都不需要知道任何渐近定理中的起始块数。

## 3. 有限维的匹配方程

设 \(N=J-1\)，按正向编号。反向执行第 \(i\) 步时由边界 \(i\) 走到 \(i-1\)。边界的均匀长度记为 \(p_i\)，非均匀长度为 \(C_i=\sqrt{1-p_i^2}\)，块内长度为 \(C_iR_i\)。

**末步。** 取 \(Z>u>0,\ v>0,\ g=1/v\)。按[有限反向链](capacity-analytic-chain.md)式 (1)、(3)、(6)，对于分配 \(x\)，以 \(D_x\) 表示反射，置
\[
 \begin{aligned}
 M_x&=Z I-uB+vD_xBD_x,\\
 V_x&=\min_c\{g c^2+K\langle e-cD_xe,M_x^{-1}(e-cD_xe)\rangle\},\\
 Y_x&=(2h)^{-1} M_x^{-1}(e-c_xD_xe),\\
 X_x&=\|Y_x\|^2,\qquad R_x^{\rm out}=\|BY_x\|^2,\qquad
 Q_x=\|BD_xY_x\|^2 ,
 \end{aligned}
\]
其中 \(c_x\) 为极小点。集中链只用 \(E\)，另一条链按 \(1-\tau,\tau\) 加权 \(E,F_z\)。用横线记加权和。要求
\[
  \overline X=1,\qquad \overline Q+\overline{c^2}/(4v^2)=1,\qquad
  \overline{R^{\rm out}}=C_N^2R_N^2,\qquad
  p_N=hV_E/2 .
\]
混合链另要求 \(V_{F_z}=V_E,\ 0<\tau<1\)。反向输出是 \(Y_x\) 乘权重平方根后的直和，输入是相应的 \(D_xY_x\) 直和。因
\(\langle e,Y_x\rangle=hV_x/2,\ \langle e,D_xY_x\rangle=hc_xg/2\)，前两式分别保证单位长度和读出等式，后两式保证输出层长度。这里的 \(\tau\) 用于配方，实际输出扇区的质量为权重乘 \(X_x\)。

**集中步骤。** 为区分方向和分配，把[局部方程](capacity-joint-local.md)中的 \(F\) 方向写为 \(a\)。置 \(D=D_E,\ a=(De-Ae)/S\)，令 \(b\) 为满足 \(Ba=db\) 的块内单位方向，\(b_\perp=b-da\)，
\[
 k=1-d^2,\qquad \lambda=\frac{1-2f-Ad^2}{k}.
\]
由反射分块矩阵直接有
\[
 \begin{aligned}
 De&=Ae+Sa,\qquad Da=Se-Aa,\qquad
 b_\perp,Db_\perp\perp e,a,\\
 \|b_\perp\|^2&=k,\qquad
 \langle b_\perp,Db_\perp\rangle=-k\lambda .                         \tag{2}
 \end{aligned}
\]
在这四维空间中 \(B=bb^\top\)。这些等式在当前实际 \(f\) 上成立，因为部分查询的块内方向满足 \(\langle b,Db\rangle=-(1-2f)\)。

每个集中步骤取两个未知量 \(x_i,\xi_i\)，置 \(\xi_0=0\)。依次对 \(i=N,\ldots,1\) 计算
\[
 \ell_i=Sp_i/C_i,\qquad y_i=Ax_i-\ell_i,\qquad
 \begin{pmatrix}
 1-Ad\xi_i& d\xi_{i-1}\\ -d\xi_i&1+Ad\xi_{i-1}
 \end{pmatrix}
 \binom{L_i}{H_i}=\binom{y_i}{x_i}.
\]
接着置
\[
 \begin{aligned}
 \mu_i&=L_i\xi_i,\qquad \nu_i=H_i\xi_{i-1},\\
 T_i&=k(\mu_i^2+\nu_i^2-2\lambda\mu_i\nu_i),\\
 R_i&=dx_i-k(\mu_i-\lambda\nu_i),\qquad
 \Delta_i=\sqrt{y_i^2+T_i}.
 \end{aligned}
\]
要求以下等式，其中 \(\Delta_1\) 不进入求根过程，
\[
 \begin{aligned}
 x_i^2+T_i&=1 &&(1\le i\le N),\\
 \Delta_i R_{i-1}&=d y_i+k(\nu_i-\lambda\mu_i) &&(2\le i\le N),\\
 \xi_N&=\frac{u C_NR_N}{\sqrt{\rho(1-\rho t)}}.                      \tag{3}
 \end{aligned}
\]
在 \(i\ge2\) 时，用 \(p_{i-1}=Ap_i+SC_i x_i,\ C_{i-1}=C_i\Delta_i\) 向前递推。式 (3) 中的匹配式可在算出下一步 \(R_{i-1}\) 后核验。总计 \(2N+3\) 个未知量与同样多的等式。混合时各增加一个。

式 (3) 的几何意义很直接。反向输入取
\[
       W_i=p_i e+C_i w_i,\qquad
       w_i=x_i a-\mu_i b_\perp-\nu_i Db_\perp .
\]
由 (2)，\(w_i\) 为单位向量并满足 \(\langle b,w_i\rangle=R_i\)。输出 \(D W_i\) 的均匀长度是 \(p_{i-1}\)，非均匀长度是 \(C_i\Delta_i\)，有符号块内分量为 \(-C_i[d y_i+k(\nu_i-\lambda\mu_i)]\)。故相邻三层长度匹配。第一步无须规定输出的块内方向。最后一式和两个辅助参数 \(L_i,H_i\) 用于下面恢复上界。

## 4. 集中和闲置已经取到它们的最优值，但仍有错误

先取集中链。对所有 \(i\) 核验 \(L_i,H_i,x_i,y_i>0\)，\(0<R_i<1\)。给边界 \(i\) 赋加权算子
\(s_iP+v_i B\)。从读出端取
\[
 s_J=Kv,\qquad v_J=v,\qquad s_N=K/V_E,\qquad v_N=u,\qquad Z_J=Z.
\]
最后一步有
\[
 D(s_N P+v_N B)D\preceq Z_J I+s_J P+v_J B
\]
且在该步输入向量取等。这是[秩一对偶判据](capacity-parity-finite.md)式 (1)、(2) 在 \(x=E\) 的应用。程序另验 \(Z_J+s_J>s_N\)，以及 \(Z_J>v_N\)，故把 \(D\) 换成闲置也成立。

在集中前缀中，令 \(p_0=Ap_1+SC_1x_1\)，从 \(i=N\) 倒推至 1，
\[
 \begin{aligned}
 Z_i&=\ell_i s_i/L_i,\qquad s_{i-1}=H_i p_i s_i/(L_i p_{i-1}),\\
 v_i&=Z_i\mu_i/R_i,\qquad
 v_{i-1}=Z_i\nu_i/(\Delta_iR_{i-1})\quad(i\ge2),\qquad v_0=0 .
 \end{aligned}                                                       \tag{4}
\]
两次算到同一 \(v_i\) 时值一致，因为
\(v_i=S s_i p_i\xi_i/(C_iR_i)\)，右端在 \(i=N\) 由 (3) 恰好等于 \(u\)。由 \(L_i,H_i\) 的二元方程与 \(w_i\) 的定义，
\[
  (Z_i I+s_iP+v_iB)W_i=D(s_{i-1}P+v_{i-1}B)D W_i.                   \tag{5}
\]
具体地，在 \(e,a\) 的正交补上，(5) 是
\(w_i-x_i a=-\mu_i b_\perp-\nu_i Db_\perp\)。沿 \(a\) 投影及先乘 \(D\) 再沿 \(a\) 投影，分别给出 \(x_i=H_i+Ad\nu_i-d\mu_i\) 和 \(y_i=L_i-Ad\mu_i+d\nu_i\)。由 \(S>0\) 这两个投影也确定均匀分量。

程序核验 \(d y_i+k(\nu_i-\lambda\mu_i)>\nu_i>0\) 对 \(i\ge2\) 成立，故 \(Z_i>v_{i-1}\)。将 (5) 两侧的算子相减，得到正定矩阵 \(Z_i I+s_iP+v_iB-v_{i-1}DBD\) 减去秩一项 \(s_{i-1}DPD\)。因差矩阵已有非零核，必半正定。程序还核验 \((\ell_i+L_i)p_{i-1}>H_i p_i\)，正是 \(Z_i+s_i>s_{i-1}\)，故闲置亦满足矩阵上界。

各步上界对块号与地址置换同时成立，直和后仍然成立。相邻边界只读取三层质量，累加后内部项全部抵消。读出端的加权质量为 \(v_J\)，故
\[
        s_0P_J^E\le v_J+\sum_{i=1}^J Z_i.
\]
由上面的取等链和反向读出定理，
\[
 P_J^E=p_0^2=\frac{v_J+\sum_i Z_i}{s_0},\qquad
                 1-P_J^E=C_1^2(y_1^2+T_1)>0.                         \tag{6}
\]

**再做一次直接上界核验。** 程序另取每个 \(Z_i,v_i\) 包围的二进制中点作为一组固定正数，记为 \(\widetilde Z_i,\widetilde v_i\)。令 \(\widetilde v_0=0\)，从 \(g_J=1/\widetilde v_J\) 开始，以这些固定数独立重算
\[
 g_{i-1}=V_{i,E}(g_i)>
             \frac{g_i}{1+t\widetilde Z_i g_i}=V_{i,\varnothing}(g_i).
\]
检验各步 \(\widetilde Z_i>\widetilde v_{i-1}\) 及
\[
    P_J^E\le t g_0\left(\widetilde v_J+\sum_i\widetilde Z_i\right)<1 .
\]
只用这些测试系数就能严格下界失败概率。该下界高于表中下端，(6) 的构造失败概率低于表中上端。两种核验都不要求将接近一的浮点数直接判成一。

## 5. 在第二步内转动方向，首步只须集中和闲置

现在用混合链。它的 \(L_1<0\)，只执行反向第 \(J,J-1,\ldots,2\) 步。此时 \(C_1<S,\ R_1>d\)。仅把 \(E\) 和闲置相干混合，首步能产生的长度比恰为 \(d\)。为使首步能接上链，在反向第二步内改变方向，保留边界 2 的全部层长度。下面直接核验有限参数，包含 \(K=99\)，未使用[饱和拼接定理](capacity-transition-cap.md)中 \(K\ge1000\) 的充分条件。

本节省略下标 2。置
\[
 \sigma=\sqrt{k(1-\lambda^2)},\qquad
 q=\frac{Db_\perp+\lambda b_\perp}{\sigma},\qquad
 \eta=\sqrt{1-R^2},\qquad n_0=(w-Rb)/\eta .
\]
此处 \(q\) 是单位方向。它垂直于 \(e,a,b\)，且 \(\langle Db_\perp,q\rangle=\sigma\)。令
\[
 \xi=\langle q,n_0\rangle=-\nu\sigma/\eta,\qquad
 q_0=(q-\xi n_0)/\sqrt{1-\xi^2}.
\]
有 \(|\xi|<1\)。取有理参数的转动
\[
      w(s)=R b+\eta\,
        \frac{(1-s^2)n_0+2s q_0}{1+s^2},\qquad s\ge0 .
\]
因 \(n_0,q_0\) 正交归一且均垂直于 \(e,b\)，\(w(s)\) 为单位向量，保持块内投影 \(Rb\)，并有 \(\|w(s)-w(0)\|\le2s\)。于是 \(pe+Cw(s)\) 的三层长度不变。写
\[
 \begin{aligned}
 X(s)&=\langle a,w(s)\rangle,\qquad Y(s)=\langle Db_\perp,w(s)\rangle,\\
 D_*(s)&=\sqrt{(AX(s)-\ell)^2+1-X(s)^2},\\
 H_*(s)&=d(AX(s)-\ell)-Y(s)-dD_*(s).
 \end{aligned}
\]
反射后非均匀长度为 \(C D_*(s)\)，有符号块内分量为
\(-C[d(AX(s)-\ell)-Y(s)]\)。因此 \(H_*(s)=0\) 就给出所需长度比 \(d\)。

程序取 \((S-C_1)/(4C)\) 包围的二进制中点为 \(s_b\)，直接检查
\[
  0<s_b<10^{-6},\quad x>2s_b,\quad
  0<C_1-2Cs_b<C_1+2Cs_b<S,\qquad
  H_*(0)>0>H_*(s_b).                                                 \tag{7}
\]
核验末项只用两个内积。设 \(g_s=(1-s^2-2s\xi/\sqrt{1-\xi^2})/(1+s^2)\)，\(q_s=2s\eta/[(1+s^2)\sqrt{1-\xi^2}]\)，则
\[
 X(s)=dR+g_s(x-dR),\quad
 Y(s)=-Rk\lambda+g_s[k\lambda(\mu+R)-k\nu]+q_s\sigma .
\]
由连续性存在精确零点 \(s_*\in(0,s_b)\)。沿整段反射输出的均匀长度为正，非均匀长度变化至多 \(2Cs_b\)。所以 \(\widetilde C_1=C D_*(s_*)\) 严格介于 \(0,S\) 之间。

从均匀初态正向执行首步，以平方权重 \(\widetilde C_1^2/S^2\) 使用 \(E\)，其余闲置，保持相干。得到的三层长度为
\[
 \left(\sqrt{1-\widetilde C_1^2},\
          \widetilde C_1\sqrt{1-d^2},\ d\widetilde C_1\right).
\]
恰好等于修改后反向第二步的输出。三层等距拼接后，正向执行剩余反射就到达读出曲线。因此 \(P_J=1\)，只有最后一步需要加入 \(F_z\)。结合第 2、4 节即证 (1)。

## 6. 可复核的数值证明

[核验程序](verify_saving_example.py)使用 Python 3.11 或更新版本和 python-flint 0.9.0。仅调用同目录的[有限链程序](verify_analytic_short.py)提供的末步有理式及一阶自动微分。保持断言运行以下命令。

~~~text
python -B verify_saving_example.py
~~~

程序使用 320 位二进制精度的向外舍入球算术。每组参数独立求集中与混合两条链。对第 3 节方程，记未知向量为 \(U\)，残量为 \(\mathcal H(U)\)。Newton 迭代只建议二进制中心 \(U_c\)。取约 \(10^{-45}\) 的向外取整半径 \(r\)，\(M\) 为中心雅可比逆的中点矩阵。核验行列式与每行的严格不等式
\[
 \det M\ne0,\qquad
 |(M\mathcal H(U_c))_i|
 +r\sum_j |(I-M\mathcal H'(U_c+[-r,r]^{\dim U}))_{ij}|<r.
\]
这证明预条件迭代是压缩自映射，盒内有真实根。各分母、根式和上文所需严格符号在向外包围上检验。首步没有除以可能过零的 \(\Delta_1\)。

例如 \(K=99,\ n=3434,\ m=3751\) 时，集中链的 \(L_1\) 约为 \(9.55\cdot10^{-8}\)，混合链的 \(L_1\) 约为 \(-4.28\cdot10^{-6}\)。式 (7) 两端的函数值约为 \(3.16\cdot10^{-9}\) 和 \(-5.87\cdot10^{-7}\)。因此正确性为一来自有严格余量的存在性证明，未把有限精度的近似算法宣称成零错误算法。
