# 两组宽槽参数的最不利分配只需两个块

2026 年 12 月 29 日。RuoyuLiu，依据[等比例放大计划](plan-wide-scale.md)。本地研究稿，尚未同行评议。

## 1. 分配压缩引理

沿用[有限实例证书第 3 节](wide-roots.md)的对偶检验，将其中的 \(z\) 写成 \(Z\)。取
\[
 (K,\rho)\in\{(12,11/10),(11,14/13)\},\qquad
 \frac{16}5\le Z\le\frac{17}5,\quad
 \frac{28}{25}\le\mu\le\frac{117}{100},\quad
 \frac{49}5\le\kappa\le11 .
\]
在实际问题中 \(\rho=m/n\)，第 \(i\) 块内变号的地址数除以块长 \(n\) 记为 \(x_i\)。暂时允许这些分数连续变化，令
\[
 0\le x_i\le1,\qquad \sum_{i=1}^{K}x_i\le\rho,\qquad
 t_i=1-2x_i,\quad d_i=1-t_i^2,\quad
 \Delta_i=Z(Z+1-\mu)-\mu d_i .
\]
定义
\[
 (F,G,H)=\frac1K\sum_{i=1}^K\frac{1}{\Delta_i}
 \bigl(Z+1-\mu-d_i,\ Z+1-\mu+\mu d_i,\ t_i(Z+1-\mu)\bigr),
 \qquad
 \Phi=F-\frac{H^2}{G+1/\kappa}.
\]
给定 \(\nu>0\)，最小化对偶余量 \(1-\nu\Phi\) 等同于最大化 \(\Phi\)。

**引理。** 每个最大化 \(\Phi\) 的分配都满足 \(\sum_i x_i=\rho\)，而且恰有两个 \(x_i\) 非零。结论同时适用于连续分配和任一网格 \(x_i\in\{0,1/n,\dots,1\}\)，其中 \(n\) 为正整数且 \(n\rho\) 是整数。特别地，覆盖两组基础参数的任意正整数倍放大。计数可按大小排序，故只需检查
\[
 \bigl(x,\rho-x,0,\dots,0\bigr),\qquad
 \rho-1\le x\le\rho/2
\]
中允许的 \(x\)。本节不确定这个区间内的最优分点。

## 2. 全域的导数与满槽性

置
\[
 a=(Z-\mu)(Z+1),\qquad L=Z+1-\mu,\qquad
 \gamma=\frac{H}{G+1/\kappa}.
\]
于是 \(\Delta_i=a+\mu t_i^2\)，有
\(a\ge4263/500>3\mu,\ a-\mu>7,\ L>0\)。
为控制 \(\gamma\)，写
\[
 p=1-\frac2K\sum_i x_i,\quad
 B=\frac{\mu}{K}\sum_i\frac{d_i}{\Delta_i},\quad
 C=\frac{\mu}{K}\sum_i\frac{t_i d_i}{\Delta_i}.
\]
逐项通分得到 \(ZG=1+(Z+1)B,\ ZH=p+C\)。因为 \(0\le d_i\le4x_i\)，
\[
 |C|\le B\le\frac{4\mu\rho}{Ka}<\frac3{50},
 \qquad p\ge1-2\rho/K\ge4/5 .
\]
由此有
\[
 \gamma=\frac{p+C}{1+Z/\kappa+(Z+1)B}
 \ \ge\
 \frac{4/5-3/50}{1+(17/5)/(49/5)+(22/5)(3/50)}
 =\frac{9065}{19734}>\frac25 .
\]
用 \(C\le B\) 并分别比较分子分母的常数项和 \(B\) 项，
\[
 \gamma\le\max\left\{\frac{p}{1+Z/\kappa},\frac1{Z+1}\right\}
 \le\frac{55}{71}<\frac45 .
\]
若总量用满，则 \(p=1-2\rho/K\le49/60\)，上式给出更强的
\[
 \gamma\le\frac{539}{852}<\frac{16}{25} .\tag{1}
\]

对辅助变量 \(g\) 和 \(t=1-2x\)，写
\[
 f_g(x)=
 \frac{Z-\mu+t^2-2gLt+g^2(Z+1-\mu t^2)}{a+\mu t^2}.
\]
有
\[
 \Phi=\min_{g\in\mathbb R}
 \left(\frac1K\sum_i f_g(x_i)+\frac{g^2}{\kappa}\right).
\]
右端是严格凸二次函数在 \(g=\gamma\) 处的值。由于此处对 \(g\) 的偏导为零，沿任何可微分配曲线求导时，只需在当前点暂固定 \(\gamma\)，得到
\[
 \frac{\partial\Phi}{\partial x_i}=\frac1K f'_\gamma(x_i),\qquad
 f'_g(x)=4L\,\frac{g(a-\mu t^2)-Q_g t}{(a+\mu t^2)^2},
 \qquad Q_g=Z-\mu-\mu(Z+1)g^2 .\tag{2}
\]
在 \(2/5\le g\le4/5\) 内，
\[
 -\frac{23}{10}
 <\frac{16}5-\frac{117}{100}
 -\frac{117}{100}\frac{22}5\left(\frac45\right)^2
 \le Q_g\le \frac{17}5-\frac{28}{25}<\frac{23}{10}.
\]
所以 \(g(a-\mu t^2)>(2/5)7>|Q_g|\)。所有坐标的偏导均严格为正。若总量未满，总可增加某个小于一的坐标。在网格上可增加一个单位 \(1/n\)，因为 \(n\rho\) 是整数。沿这条线段积分 (2) 便知目标严格增大。因此最大值只在满槽时取得。

## 3. 满槽时合并任意一对总量不超过一的正坐标

在 (1) 下，\(Q_\gamma\) 关于 \(Z\) 的系数 \(1-\mu\gamma^2\) 为正，且关于 \(\mu,\gamma\) 递减。保留两处 \(Z\) 是同一变量这一点，得到
\[
 Q_\gamma\ge
 \frac{16}5-\frac{117}{100}
 -\frac{117}{100}\frac{21}5\left(\frac{16}{25}\right)^2
 =\frac{5383}{312500}>0 .\tag{3}
\]
考虑
\[
 A(v)=\frac{a-\mu v}{(a+\mu v)^2},\qquad
 B_1(t)=\frac{t}{(a+\mu t^2)^2}.
\]
直接求导有
\[
 A'(v)=-\frac{\mu(3a-\mu v)}{(a+\mu v)^3}<0\quad(0\le v\le1),
 \qquad B_1'(t)=\frac{a-3\mu t^2}{(a+\mu t^2)^3}>0
 \quad(-1\le t\le1).
\]
若 \(0\le x<y\le1,\ x+y\le1\)，则 \(t_x=1-2x>t_y=1-2y\)，且 \(t_x+t_y\ge0\)，故 \(t_x^2\ge t_y^2\)。结合 (2)、(3)，
\[
 f'_\gamma(y)-f'_\gamma(x)=4L\left[
 \gamma\bigl(A(t_y^2)-A(t_x^2)\bigr)
 +Q_\gamma\bigl(B_1(t_x)-B_1(t_y)\bigr)\right]>0 .
\]
即使 \(x+y=1\) 使第一项为零，第二项仍严格为正。

取任意两个正坐标 \(x\le y\) 且 \(x+y\le1\)，沿
\((x-\lambda,y+\lambda)\)，\(0\le\lambda\le x\)，把小者合入大者。总量不变，因此 (1)、(3) 在整条路径上有效。每个内点的导数等于上述严格正的导数差除以 \(K\)，其中 \(\gamma\) 随当前分配重算。即使最初 \(x=y\)，积分后仍严格改进。网格情形只比较两个网格端点，连续路径用于证明端点间的大小关系。

若有 \(l\ge3\) 个非空块，将最小两个正坐标相加，其和不超过 \(2\rho/l\le 11/15<1\)。合并便严格改进，故最大值至多用两个非空块。因 \(\rho>1\) 且总量用满，又至少要用两个。连续域紧，网格有限，最大值均存在，证毕。

[常数核验程序](verify_wide_pair.py)用 Python 标准库的精确分数复核上述区间端点与符号界。在同目录运行 `python verify_wide_pair.py`。对所有分配的导数与合并论证均为解析证明，无需枚举网格。
