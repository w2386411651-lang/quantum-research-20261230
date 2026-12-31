# Arbitrarily long plateaus in three-round parallel quantum partial search

Research note, 30 December 2026 UTC. Initiated by RuoyuLiu. This local draft awaits independent scrutiny. No claim of publication priority or hardware advantage is made.

## The effect

There is one marked address among \(K\) blocks of \(bq\) addresses. An algorithm makes at most \(aq\) parallel standard bit queries in each of three rounds, with ancillas and unrestricted inter-round controls. It reports only the block. Let \(P_q\) be the optimal worst-case success probability, and \(P_\infty\) the continuous allocation bound. Scaling \(q\) changes both the address space and the query budget.

For any positive integers \(L,H\), infinitely many reduced ratios \(a/b\) with odd \(a\) exhibit the following order over at least \(H\) consecutive integer block counts. Write \(s=2L-1\). For each such count separately,
\[
\begin{gathered}
P_q=P_1\quad(q\text{ odd},\ 1\le q\le s),\\
P_1<P_{s+2}<P_{s+4}<\cdots<P_\infty=P_2=P_4=\cdots<1,
\qquad \lim_{q\to\infty}P_q=P_\infty.
\end{gathered}
\]
At \(a/b=27/25\) and \(K=3002\), the first three odd multipliers tie. For \(K=3003\), all multipliers tie. The [larger construction](capacity-critical-unbounded.md) attains a plateau of one million odd multipliers for 29,445,415 consecutive block counts. Some strict probability gaps there are smaller than \(10^{-140}\).

## Proof outline

1. **Optimality and switching.** The [finite certificate](capacity-critical-shift.md) compares a concentrated allocation with the most even split on the feasible grid. Set \(f=a/b-1\), \(t=1/K\), and \(z_q=1/(4b^2q^2)\) for odd \(q\), zero for even \(q\). Near the three-round boundary the optimal value strictly exceeds the concentrated optimum exactly when \(f<F(t,z_q)\). On this side it decreases strictly with \(z\). The verified local bounds are \(0.4<F_t<2\) and \(0.005<-F_z<0.01\).
2. **A usable irrational boundary.** The [elimination](capacity-critical-degree.md) shows that \(\xi=1+F(0,0)\) has degree 96 over the rationals. From each sufficiently late upper continued-fraction convergent \(p/d\) and its predecessor \(p'/d'\), take \((a,b)=(kp-p',kd-d')\), choosing \(k=2\) for odd \(p'\) and \(3\) otherwise. Then \(a\) is odd, the pair is coprime, and \(1<b^2(a/b-\xi)<12\).
3. **Counting integer block counts.** Define \(D(z)\) by \(F(1/D(z),z)=f\). Here \(D\asymp b^2\) and \(-D'\asymp b^4\). The exact plateau occupies \([D(z_s),D(z_{s+2}))\), of width \(\Theta(b^2/s^3)\). Allowing a longer plateau gives \([D(z_s),D(0))\), of width \(\Theta(b^2/s^2)\). Both widths diverge with \(b\) for fixed \(s\).

## Sharp exponents

Fix \(0\le\nu<1\) and require the same ratio in \([1.079,1.100]\) and a strict even-multiplier advantage for every block count from \(K\) through \(K+\lceil K^\nu\rceil\). Over integer starts \(\sqrt X\le K\le X\), the greatest guaranteed initial plateau length is \(X^{(1-\nu)/2+o(1)}\). Requiring the plateau to end at the same multiplier everywhere gives \(X^{(1-\nu)/3+o(1)}\). The [proof](capacity-critical-scale.md) uses [localization](capacity-critical-wide.md) and [Roth's theorem](https://doi.org/10.1112/S0025579300000644). These exponents give neither leading constants nor an effective onset.

For related work on partial search with global and local Grover operators, see [Jiang, Wang, Zhang and Korepin](https://arxiv.org/abs/2603.01462). Their bounds within the GRK family address a different optimization. The present claim depends on the unrestricted oracle certificates in the accompanying volumes. See the [full Chinese text](critical.pdf) and [reproduction guide](README.md). Numerical checks alone do not establish the analytic steps.
