== 形式幂级数与 q-级数恒等式

设 $R$ 为交换环。本节的恒等式都在形式幂级数环 $R[[X]]$ 中陈述，其拓扑取逐系数收敛拓扑。记 $(a; q)_m = product_(k=0)^(m-1) (1 - a q^k)$，并以 $(a; q)_infinity$ 表示相应的无穷乘积。对正整数 $s$，几何级数 $sum_(k >= 0) X^(s k)$ 是 $1 - X^s$ 的逆，其系数全为非负；两个系数非负的级数之积仍逐系数非负，当其中一个的常数项为正时，严格正性也得以保持。这些初等事实是下文一切正性与同余论证的共同基础。

#definition[限制分拆生成级数][设 $P$ 是正整数上的性质，$p_P (n)$ 为 $n$ 的分拆中每个部分 $m$ 都满足 $P(m)$ 的分拆个数。称 $F_P (X) = sum_(n >= 0) p_P (n) X^n$ 为 $P$-限制分拆的生成级数。]

欧拉乘积原理在这里的形式是：$F_P (X)$ 与无穷乘积 $product_(m >= 1, thin P(m)) (1 - X^m)$ 互为逆元，只需对有限截断逐系数比较即可。对互不相容的两个性质，带符号的互异分拆级数分解为乘积；若 $P$ 蕴含 $Q$，则在 $F_Q$ 中约去 $P$ 对应的因子，恰得其余部分的限制分拆级数。

#lemma[Frobenius 正性][若 $P$ 在两个互素的正整数 $x, y$ 上成立，则对一切满足 $x y < n + x + y$ 的 $n$ 有 $p_P (n) > 0$。]

#proof[由 Sylvester–Frobenius 硬币定理，$n$ 可写成 $a x + b y$，再结合 $F_P$ 的系数非负性即得。]

欧拉五边形级数 $E(X) = sum_(k in bb(Z)) (-1)^k X^(k (3k-1)/2) = (X; X)_infinity$ 是单位元，其逆即全体分拆的生成级数。以 Jacobi 三重积为桥梁，可得 Ramanujan 的 theta 级数的乘积表示，例如 $phi(X) = sum_(k in bb(Z)) X^(k^2) = (-X; X^2)_infinity^2 (X^2; X^2)_infinity$、$psi(X) = sum_(k >= 0) X^(k(k+1)/2) = (-X; X)_infinity (X^2; X^2)_infinity$，以及 Gauss 恒等式 $(X; X)_infinity psi(X) = (X^2; X^2)_infinity^2$。

#theorem[五重积恒等式][设 $R$ 为 Hausdorff 拓扑交换环，$z$ 为 $R$ 的可逆元，$q in R[[X]]$ 的常数项为零。则双边级数 $sum_(k in bb(Z)) (z^(3k) - z^(-3k-1)) q^(k(3k+1)/2)$ 等于五个无穷 $q$-Pochhammer 乘积之积。取 $q = X$ 并在 $z = 1$ 处作微分，得到 Euler 五次幂恒等式 $ (X; X)_infinity^5 = (X^2; X^2)_infinity^2 sum_(k in bb(Z)) (1 - 6k) X^(k(3k-1)/2) $。]

#proof[先把 $z$ 看成形式变量，在有限截断的 Laurent 多项式环中逐系数比较，再取极限；微分特例则比较 $z = 1 + epsilon$ 的一阶项。]

#theorem[Rogers–Ramanujan 恒等式][在任意 Hausdorff 拓扑交换环 $R$ 上有
$ sum_(n >= 0) frac(X^(n^2), (X; X)_n) = frac(1, (X; X^5)_infinity (X^4; X^5)_infinity) $
与
$ sum_(n >= 0) frac(X^(n(n+1)), (X; X)_n) = frac(1, (X^2; X^5)_infinity (X^3; X^5)_infinity) $。]

#proof[将欧拉乘积按模 5 的剩余类分解，再用两个模 5 的 Jacobi 三重积分子恒等式把出现的双边级数化为乘积。]

这两个恒等式有组合解释：若把既无重复部分又无相邻部分的分拆称为间隔二分拆，则减去奇阶梯 $(2k-1, 2k-3, dots, 1)$ 给出它与“部分数不超过 $k$ 的分拆”之间的双射，再经 Young 图共轭即得 MacMahon 的组合形式，从而第一恒等式表明 $n$ 的间隔二分拆数等于部分模 5 余 1 或 4 的分拆数。

现在固定部分集 ${1, 4, 5}$。记 $a(t)$ 为 $t$ 的这种分拆的个数，则 $a(t) = sum_(j=0)^(floor(t/5)) (floor((t - 5j)/4) + 1)$，并且存在周期为 20 的整数列 $delta$ 使 $40 a(t) = (t+5)^2 + delta(t mod 20)$；其生成级数是 $frac(1, (1-X)(1-X^4)(1-X^5))$。

#theorem[(1,4,5) 五边形尾商的正性][设 $g_k = k(3k+1)/2$，$T_k (X) = (-1)^k (E(X) - sum_(r=1-k)^k (-1)^r X^(r(3r-1)/2))$，并令 $B_k (X) = frac(T_k (X), (1-X)(1-X^4)(1-X^5))$。则对每个 $k >= 1$ 与每个 $n >= 0$，$B_k$ 的 $X^n$ 系数非负；且当 $0 <= t < 2k+1$ 时该系数等于 $a(t)$。]

#proof[尾部递推 $T_k + T_(k+1) = X^(g_k) - X^(g_k+2k+1)$ 给出开头一段系数；随后把 $40 a(t)$ 的精确拟多项式公式代入，并按剩余类逐一验证余项非负。]

#corollary[分拆同余][对一切 $n$ 有 $p(5n+4) equiv 0 mod 5$ 与 $p(7n+5) equiv 0 mod 7$；对三着色分拆函数 $p_(-3)$ 有 $p_(-3)(25n+22) equiv 0 mod 5$，以及 $p_(-3)(49n+7m+1) equiv 0 mod 7$，其中 $m in {2, 4, 5, 6}$。]

#proof[模 5 的情形由欧拉乘积的五剖分（经 Rogers–Ramanujan 连分式的五次展开）得到；其余情形在有限素域上对 $E(X)$ 的适当次幂作模素数剖分，再还原到整数系数。]

在解析一侧，$q in (0, 1)$ 时二次型矩阵正定的 Nahm 型级数 $sum_(n in bb(N)^k) q^(frac(1, 2) n^T A n + n^T B + C) / product_i (q^(J_i); q^(J_i))_(n_i)$ 绝对收敛且恒正，而正定性的假设不可去除。完备赋范域上还有 Bailey–Daum 求和、Ramanujan 的一般 theta 函数 $f(a, b)$ 及其乘法公式、Slater 的模 16 型恒等式，以及 Macdonald 的 $A_2^((1))$ theta 恒等式；形式幂级数一侧则有由四元数范数三元化得到的 $phi(X)^4$ 的四次分解恒等式。
