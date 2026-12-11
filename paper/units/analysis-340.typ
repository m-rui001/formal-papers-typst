== 一元多项式的根定位、零点分布与插值界

本节汇集由系数直接控制零点位置的判据。先记 $p(X) = sum_(k=0)^n a_k X^k$。

#definition[系数比界与根界半径][设 $n >= 1$。称 $alpha_n(p) = min_(0 <= k < n) frac(a_k, a_(k+1))$ 与 $beta_n(p) = max_(0 <= k < n) frac(a_k, a_(k+1))$ 分别为 $p$ 的下、上比界。对赋范除环 $K$ 上的非零多项式，Fujiwara 半径 $B_"Fuj"(p)$ 由各系数绝对值与首项系数绝对值之比的 $n$ 次根给出，Kojima 半径 $B_"Koj"(p)$ 由相邻系数绝对值之比给出；零次多项式的两个半径均约定为 $0$。]

#theorem[Eneström–Kakeya 圆环与 Fujiwara–Kojima 根界][若 $a_k > 0$ 对 $0 <= k <= n$ 成立，则 $p$ 的每个复根 $z$ 满足 $alpha_n(p) <= norm(z) <= beta_n(p)$。对 $K$ 上任意非零多项式，每个根 $z in K$ 满足 $norm(z) <= B_"Fuj"(p)$；若 $a_k != 0$ 对 $1 <= k <= n$ 成立，则还有 $B_"Fuj"(p) <= B_"Koj"(p)$ 及 $norm(z) <= B_"Koj"(p)$。]

#proof[比较 $p(z)$ 与 $z p(z)$ 各项的模长即得比界圆环；Fujiwara 界来自按 $n$ 次根配对估计各项，Kojima 界是同一估计改用相邻系数之比。]

系数非负且单调不减时，上述圆环退化为单位圆盘。Rouché 定理给出另一类计数：若 $k <= n$，$r > 0$，且 $sum_(j != k) norm(a_j) r^j < norm(a_k) r^k$，则 $p$ 在开圆盘 $norm(z) < r$ 中恰有 $k$ 个根，按重数计；若 $r_1 < r_2$ 在同一指标 $k$ 处都满足这一优势不等式，则闭圆环 $r_1 <= norm(z) <= r_2$ 中没有零点。整系数方面，Perron 判据指出：首一且 $p(0) != 0$ 的整系数多项式，若 $norm(a_(n-1)) > 1 + sum_(j=0)^(n-2) norm(a_j)$，则在整系数多项式环中不可约，因而在有理数域上也不可约。

正根的位置可由系数的变号控制。称 $p$ 在次数 $k$ 处有一次变号，如果次数小于 $k$ 的系数全为非正且至少有一个为负，而次数不小于 $k$ 的系数全为非负且至少有一个为正。

#theorem[单变号多项式的正根][若 $p$ 在 $k$ 处有一次变号，则函数 $x mapsto p(x) / x^k$ 在 $(0, infinity)$ 上严格递增，故 $p$ 在 $(0, infinity)$ 上有唯一根 $r$，并且 $p(x) < 0$ 对 $0 < x < r$ 成立，$p(x) > 0$ 对 $x > r$ 成立。]

#proof[把 $p(x) / x^k$ 写成低次负项与高次正项之和，前者在 $(0, infinity)$ 上递减而后者递增，且两者不同时为常数。]

由此可得根的分离：若 $p$、$q$ 各有一次变号，且 $s > 0$ 满足 $p(s) > 0 > q(s)$，则 $p(x) <= 0$ 蕴涵 $q(x) < 0$。将 $X$ 换成 $X + 1$，同一论证给出 $(1, infinity)$ 上的唯一性与分离；这一平移可由整系数表上的 Horner 迭代计算，相应的变号条件与非负系数条件都有可判定的布尔检验。

系数长度的估计来自 Lagrange 插值，记 $norm(p)_1 = sum_k norm(a_k)$。

#theorem[Sherstov 一致网格系数长度界][设 $n >= 1$，$p$ 的次数不超过 $n$，且在 $n + 1$ 个等距节点 $j / n$（$0 <= j <= n$）上有 $norm(p(j / n)) <= M$，则 $norm(p)_1 <= (4 e)^n M$，且每个系数满足 $norm(a_k) <= (4 e)^n M$。]

#proof[节点分离积等于 $j! (n - j)! / n^n$，由此估计各 Lagrange 基多项式的系数长度并求和；更精细的估计可再省去因子 $2$。]

在整段 $[0, 1]$ 上有界的多项式满足同样形状的界，经仿射拉回 $X mapsto a + (b - a) X$ 即得任意紧区间 $[a, b]$ 上的版本。

另一类节点是移位的 $n$ 次单位根 $Omega_(n, epsilon) = lr(\{ omega in bb(C) | omega^n = epsilon \})$。当 $epsilon != 0$ 时它恰有 $n$ 个元素，并满足正交关系：$sum_(omega^n = epsilon) omega^m$ 在 $n divides m$ 时等于 $n epsilon^(m / n)$，否则为 $0$。根积恒等式 $product_(xi != omega) (omega - xi) = n epsilon / omega$ 则给出 Lagrange 基多项式的显式分解 $(X - omega) L_omega(X) = frac(omega, n epsilon) (X^n - epsilon)$。当 $norm(epsilon) = norm(z) = 1$ 时，Newman 恒等式给出 $sum_omega norm(L_omega(z))^2$ 的精确值；该恒等式对单位根的一般子集不成立，$lr(\{1, i\})$ 便是反例。作为推论，由这些节点上的点值表示的线性泛函，其单位圆对偶范数有精确上界，并在次数 $d >= 2 n - 1$ 时可达。

零点分布用计数测度描述。对 $N$ 次复多项式 $P$，令 $nu_P = frac(1, N) sum_zeta delta_zeta$，其中 $zeta$ 遍历 $P$ 的根并按重数计；再令 $L(P) = norm(P)_1 / sqrt(norm(a_0) norm(a_N))$，当 $a_0 != 0$ 且 $N >= 1$ 时有 $L(P) >= 2$。

#theorem[Rosenbloom–Jensen 径向界][设 $P(0) != 0$，$N >= 1$，$0 < rho <= 1$，并记 $R(1, rho) = lr(\{ z | 1 - rho < norm(z) < 1 + rho \})$。则 $1 - nu_P(R(1, rho)) <= frac(2 "log" L(P), "log"(1 + rho) N)$；把分母换成 $rho N$ 时，常数 $3$ 仍然成立。]

#proof[由 Jensen 公式把圆环内的零点数与 "log" L(P) 联系起来，再对圆环的内外半径分别估计。]

分母中常数 $1$ 的非正式说法不成立，$P = X - 2$、$rho = 1$ 即为反例。角方向上，若 $P$ 的根在每个扇形中的比例与均匀分布之差由 $C sqrt("log" L(P) / N)$ 控制，则对任意有界 Lipschitz 函数，积分 $integral f dif nu_P$ 与单位圆均匀测度下的积分之差也受同型估计控制。分圆序列 $X^(m+1) - 1$ 在单位圆附近均匀聚集，而 $X - 2$ 不是。

自反演多项式的情形由系数对称性控制。设 $p$ 非零，其共轭倒置多项式等于 $omega p$，其中 $norm(omega) = 1$，并记 $cal(S)_p(c, d) = sum_(j=0)^n norm(c a_j - d^(n - j) a_n)$。

#theorem[Schinzel–Lakatos 单位圆判据][若存在 $norm(d) = 1$ 使 $cal(S)_p(c, d) <= norm(a_n)$，则 $p$ 的全部复根都在单位圆上；若不等式严格，则这些根都是单根。对实系数自倒数多项式，条件 $sum_(i=0)^n norm(a_i - a_n) <= norm(a_n)$ 给出同样结论。]

#proof[把 $p$ 与其共轭倒置多项式的适当倍数相减，用 $cal(S)_p$ 控制差值在单位圆上的模，再由根关于 $z mapsto 1 / overline(z)$ 的对称性排除圆内与圆外的根；严格不等式使判别式不退化。]

对称系数列若全变差 $sum_(j=1)^m norm(a_j - a_(j-1)) < 2 a_0$，则相应多项式的单位圆根都是单根；$(X + 1)^2$ 说明 Lakatos 条件中的严格不等号不可减弱。

最后考虑多项式递推。设 $P_n$ 是 $k$ 阶多项式递推给出的复系数多项式序列，$k >= 2$。Beraha–Kahane–Weiss 定理断言，在特征多项式的占优性条件下，$P_n$ 的零点集随 $n$ 趋于无穷收敛到由特征值模的比较所确定的极限集；证明先在无零圆盘上建立 Montel 型包络，再作全局化。实系数方面，首一实多项式的 Schur–Cohn Hermite 矩阵正定当且仅当它的全部根位于开单位圆盘内，同一矩阵还满足与伴随矩阵的 Stein–Lyapunov 恒等式及 Bezoutian 恒等式。
