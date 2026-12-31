# 保留取等分配时，怎样判定新扇区能否严格提高成功率

2026 年 12 月 30 日 UTC。RuoyuLiu，依据[短链追加计划](plan-capacity-analytic-short.md)。仅供本地研究，待独立复核。

## 1. 严格改进引理

沿用[有限链取等判据](capacity-analytic-chain.md)的反向顺序 \(j=J,\ldots,1\)，固定块数 \(K\) 和轮数 \(J\)，每块至少两个地址。三层投影依次为 \(\Pi_0=P,\ \Pi_1=I-P-B,\ \Pi_2=B\)。记
\[
     m_i(z)=\|\Pi_i z\|^2,\qquad m(z)=(m_0(z),m_1(z),m_2(z)).
\]
设旧问题已有一条达到对偶上界的反向链，反向第 \(j\) 步输入为单位向量 \(z_j\)，输出为 \(D_jz_j\)。这里 \(D_j\) 可以是多个扇区的直和。置 \(r_j=m(z_j)\)，则 \(m(D_jz_j)=r_{j-1}\)。反向起点满足 \(Kr_{J,0}+r_{J,2}=1\)，旧最优成功率为 \(P_{\rm old}=r_{0,0}\)。

**引理。** 设新问题保留旧链实际使用的全部分配。若在某一步 \(b\) 新问题允许一个分配 \(x\)，在旧对偶参数下满足
\[
                    V_{bx}(g_b)>g_{b-1},                               \tag{1}
\]
且 \(r_b\) 的三个分量均正，若 \(b>1\) 还要求 \(r_{b-1}\) 的三个分量均正，则 \(P_{\rm new}>P_{\rm old}\)。特别地，若每步反向输入都有三层正质量，新问题严格改进的充要条件就是至少有一步存在 (1)。

在三轮、四轮的反向第一步 \(b=J\)，只需检查 \(J,J-1\) 两个输入处的正性。按取等判据式 (4)、(5) 可直接用
\[
 r_{j,0}=\Gamma_{j+1}g_j^2/(4K),\qquad
 r_{j,2}=\Gamma_j\overline Q_j,\qquad
 r_{j,1}=1-r_{j,0}-r_{j,2}.
\]
正性针对直和后的总质量，无须每个扇区分别满足。

## 2. 旧余量的二阶界

记 \(H_j=(K/g_j)P+v_j B\)，其中 \(v_0=0,\ g_J=1/v_J\)。反向输入坐标中的余矩阵为
\[
      S_{jx}=Z_jI+H_j-D_xH_{j-1}D_x .
\]
在旧链的直和上记作 \(S_j\)。旧的单步上界和全链取等给出
\[
     0\preceq S_j\preceq \Omega_j I,\qquad
     S_j z_j=0,\qquad
     \Omega_j=Z_j+\max(K/g_j,v_j).
\]
对任意保持原起点质量、逐层匹配的修改链，记各步余量为 \(s_j\)，即输入在相应余矩阵上的二次型，末端均匀质量为 \(p\)。沿链相加，利用每步总质量为一，有
\[
 \sum_j s_j=\sum_j Z_j+v_J-(K/g_0)p=(K/g_0)(P_{\rm old}-p).           \tag{2}
\]
此恒等式允许新余量为负。若所有新增分配都满足 \(V_{jx}(g_j)\le g_{j-1}\)，[秩一判据](capacity-parity-finite.md)保证各余矩阵半正定，原上界对全部读出起点仍有效。旧链可行，故新旧值相等。

现在设 (1) 成立。令 \(e\) 为该扇区的全体均匀单位向量，
\[
 T=Z_bI-v_{b-1}B+D_x H_bD_x,\qquad
 y=T^{-1}e,\qquad z_*=D_xy/\|y\|.
\]
有 \(T\succeq (Z_b-v_{b-1})I\succ0\) 且 \(K\langle e,T^{-1}e\rangle=V_{bx}(g_b)\)。故新单位输入方向的负余量为
\[
 d=-\langle z_*,S_{bx}z_*\rangle
   =\frac{\langle y,Ty\rangle}{\|y\|^2}
           \left(\frac{V_{bx}(g_b)}{g_{b-1}}-1\right)>0 .              \tag{3}
\]
特别地，\(d\ge (Z_b-v_{b-1})(V_{bx}(g_b)/g_{b-1}-1)\)。置 \(\alpha=m(z_*),\ \beta=m(D_xz_*)\)，取 \(\delta\) 为引理要求为正的三个或六个质量的最小值。

**插入新扇区。** 保持 \(j>b\) 的步骤不动。取 \(0<\epsilon\le\delta/2\)，将第 \(b\) 步输入换成
\[
        z_b'\oplus\sqrt\epsilon\,z_*,
    \qquad z_b'=\sum_{i=0}^2
             \sqrt{1-\epsilon\alpha_i/r_{b,i}}\,\Pi_i z_b .
\]
三层总质量仍逐项等于 \(r_b\)，所以从读出曲线起步时也合法。这里 \(\epsilon\) 是新增质量。旧部分满足
\[
 \|z_b'-z_b\|^2
 =\sum_i(\sqrt{r_{b,i}-\epsilon\alpha_i}-\sqrt{r_{b,i}})^2
 \le \epsilon^2/\delta.
\]
由 \(S_bz_b=0\) 和扇区直和性，得到
\[
          -\epsilon d\le s_b\le-\epsilon d+\Omega_b\epsilon^2/\delta .
\]

**继续拼接。** 用 \(\sqrt r\) 表示逐项开方。反射正交且每层取长度不会增大距离，因而
\[
        \|\sqrt{m(Dz)}-\sqrt{m(Dz')}\|_2\le\|z-z'\|.
\]
若 \(b>1\)，新输出质量为 \(r'_{b-1}=m(D_bz_b')+\epsilon\beta\)。插入中间量 \(\sqrt{r_{b-1}+\epsilon\beta}\)，用 \(a\mapsto\sqrt{a^2+c}\) 在 \(a,c\ge0\) 时关于 \(a\) 的 Lipschitz 常数至多为一，可得
\[
 \|\sqrt{r'_{b-1}}-\sqrt{r_{b-1}}\|_2
 \le\|z_b'-z_b\|+\frac{\epsilon\|\beta\|_2}{2\sqrt\delta}
 \le\frac{3\epsilon}{2\sqrt\delta}.
\]
此后对每个 \(j<b\)，按新收到的三层质量 \(r_j'\) 调整旧输入的各层长度，保持层内方向。旧长度为零时任选该层单位方向。新输入与旧输入的距离恰为 \(\|\sqrt{r'_j}-\sqrt{r_j}\|_2\)，故上述距离界一路保持。每步严格匹配收到的质量，且旧余量至多为 \(9\Omega_j\epsilon^2/(4\delta)\)。此处不要求各扇区的质量各自匹配，见[反向读出定理](capacity-terminal-reverse.md)第 1 节。

代回 (2)，得到可直接使用的下界
\[
 \begin{aligned}
 C&=\frac{\Omega_b+(9/4)\sum_{j<b}\Omega_j}{\delta},\\
 P_{\rm new}-P_{\rm old}
 &\ge p-P_{\rm old}\ge\frac{g_0}{K}(\epsilon d-C\epsilon^2).
 \end{aligned}
\]
取 \(\epsilon=\min(\delta/2,d/(2C))\) 即严格为正，证毕。全过程没有要求新问题也存在一组邻近的取等参数。

## 3. 网格细分

当 \(n,m\) 同乘正整数时，可把每个地址等距复制到对应的新地址组，原分配在每组内作同样的查询选择，反射及三层质量都保持。更一般地，即使新旧网格不嵌套，只要旧取等链用到的每组分配比例仍合法，也可移植。确实，每个取等扇区的向量在各块的被查、未查两组上分别为常数，因为它来自式 (3) 中的 \(T^{-1}e\) 方向，而这些分组常数向量构成 \(T\) 的不变子空间。用两组的归一化指标向量作基，略去空组，各反射和投影的矩阵只依赖块数与比例。连续分配模型也保留这些方向。

例如在 \(\rho=13/12\) 的两正项比较中，若反向第一步有两个相邻积 \(p_-<p_+\) 同取旧上界，且[二次式判据](capacity-analytic-quadratic.md)式 (8) 的 \(C_2(p_-)<0\)，则
\[
 V_{J}(p)-g_{J-1}
        =\frac{4C_2(p_-)(p-p_-)(p-p_+)}{V_D(p)}>0
                \qquad(p_-<p<p_+).
\]
任一整数倍细分，倍数至少为二，均会在两者之间插入新积。因为在较小的一项从 \(1/12\) 增至 \(\rho/2\) 时，两项积严格递增。核对引理所需的正质量后即可断定成功率严格提高。若比较的是不嵌套的两个网格，须先检查旧链所用分配能否全部移植。
