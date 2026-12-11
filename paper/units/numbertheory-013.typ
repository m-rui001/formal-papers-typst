== 迭代单位群、有序分解与 Mertens 猜想的否证

设 $n$ 为正模数，$phi$ 为 Euler 函数。模 $n$ 的单位 $g$ 称为原根单位，如果它生成的循环子群是整个单位群；这等价于 $g$ 的乘法阶等于 $phi(n)$，因而单位群循环当且仅当原根单位存在。固定原根单位 $g$ 后，离散对数
$ "log"_g : (bb(Z) / n bb(Z))^times -> bb(Z) / phi(n) bb(Z) $
是群同构，它把原根单位恰好映成 $bb(Z) / phi(n) bb(Z)$ 的单位，并满足换底公式 $"log"_g x = "log"_g a * "log"_a x$。

#definition[第二单位与第三单位][
  设 $g_1$ 是模 $n$ 的原根单位。第二单位是全体原根单位所成的集合，其乘法由 $x * y = x^("log"_(g_1) y)$ 给出。若 $g_2$ 是模 $phi(n)$ 的原根单位，则第二单位中那些离散对数仍为模 $phi(n)$ 的原根单位的元素构成第三单位，其乘法由迭代的离散对数给出。
]

#theorem[迭代单位群的结构][
  第二单位群同构于 $(bb(Z) / phi(n) bb(Z))^times$，阶为 $phi(phi(n))$，单位元是 $g_1$；第三单位群同构于 $(bb(Z) / phi(phi(n)) bb(Z))^times$，阶为 $phi(phi(phi(n)))$，单位元是 $g_1$ 的 $g_2$ 次幂。二者循环当且仅当相应的剩余类单位群循环。
]
#proof[离散对数把第二、第三单位分别送到模 $phi(n)$ 与模 $phi(phi(n))$ 的单位群，并保持乘法；各项断言由这一同构及其迭代直接得到。]

特别地，对每个 $alpha > 0$，模 $3^alpha$ 的单位群以及模 $phi(phi(3^alpha))$ 的单位群都是循环群。

记 $f(n)$ 为 $n$ 的有序分解数，$rho$ 为方程 $zeta(rho) = 2$ 在 $rho > 1$ 中的唯一实解。函数 $s |-> zeta(s)$ 在 $(1, infinity)$ 上严格递减，故唯一性由两端的极限行为给出。

#theorem[Kalmár 渐近公式][
  对每个 $n$ 有 $f(n) <= n^rho$；当 $s$ 的实部大于 $rho$ 时，
  $ sum_(n >= 1) f(n) n^(-s) = 1 / (2 - zeta(s)) $，
  并且 $ sum_(n <= x) f(n) = C x^rho (1 + o(1))$，其中 $C = -1 / (rho zeta'(rho)) > 0$。此外 $121 / 70 < rho < 102 / 59$，且 $1.81655 <= -zeta'(rho) <= 1.81897$。
]
#proof[由有序分解的递推关系可得 Dirichlet 级数的恒等式，并由同一递推归纳出点态界；再对 $1 / (2 - zeta(s))$ 在唯一奇点 $rho$ 处作 Tauber 型分析，即得渐近式。]

设 $M(x) = sum_(n <= x) mu(n)$，$q(x) = M(x) / sqrt(x)$。Mertens 猜想断言对一切 $x > 1$ 有 $abs(M(x)) < sqrt(x)$，等价于 $abs(q(x)) < 1$。若某点满足 $1 + alpha <= abs(q(x))$，则平移之后偏离仍然保持：例如当 $n <= alpha sqrt(x)$ 时有 $1 < x - n$ 且 $1 <= abs(q(x - n))$，向前的类似结论及其定量强化一并成立。解析方面，若 $M(x) = O(x^theta)$，则 $zeta(s)$ 在实部大于 $theta$ 的半平面内除 $s = 1$ 外没有零点；特别地，Mertens 猜想推出 Riemann 假设，并推出所有非平凡零点都是单零点。

反例的存在性来自零点的振荡和。设 $rho$ 为上半平面的非平凡零点，其虚部为 $gamma$，记 $alpha = norm(rho zeta'(rho))^(-1)$、$psi = "arg"(rho zeta'(rho))$，并令
$ h_(T, k)(y) = 2 sum_(0 < gamma < T) alpha e^(-k gamma^2) cos(gamma y - psi). $
Pintz 的有效判据指出：若 $y in lr([e^7, e^50000])$ 且以 $T = 14000$、$k = 3 / (2 dot 10^6)$ 得到的和满足 $abs(h_P(y)) > 1 + e^(-40)$，则最小反例 $frak(x)$ 满足 $frak(x) < e^(y + sqrt(y))$；Saouter 与 te Riele 的改进把范围缩小到 $lr([e^7, e^100])$。

#theorem[Mertens 猜想不成立][
  Mertens 猜想为假。若 $frak(x)$ 为最小反例，则它在某个无平方因子整数 $N > 2500$ 处取得，且 $N < M(N)^2$。此外，对每个 $X$ 都存在 $x >= X$ 使 $q(x) >= 1.826054$，也存在 $x >= X$ 使 $q(x) <= -1.837625$。
]
#proof[在上述 $y$ 的区间内，高斯阻尼和的绝对值可验证超过 $1 + e^(-40)$，于是有效判据给出反例；Hurst 的渐近振荡界则由零点纵坐标的丢番图逼近与 Kronecker 定理得到。]

Minkowski 数定义为 $M(m) = product_(p <= m + 1) p^(e_p(m))$，其中
$ e_p(m) = sum_(i >= 0) floor(m / ((p - 1) p^i)) = floor(m / (p - 1)) + v_p(floor(m / (p - 1))!). $
因此 $M$ 关于 $m$ 单调且超乘法，素数 $p$ 整除 $M(m)$ 当且仅当 $p <= m + 1$；同一条 Legendre 估计 $v_p(N!) <= floor((N - 1) / (p - 1))$ 还给出花环积的阶乘整除性 $k! (d!)^k divides (k d)!$。集合上的最大公因数与最小公倍数同样由各素数的赋值逐个确定。

#definition[友好数与孤立数][
  记 $I(n) = sigma(n) / n$ 为充裕指标。两个不同的正整数 $m, n$ 称为友好对，若 $I(m) = I(n)$，这等价于 $sigma(m) n = sigma(n) m$；有伙伴的数称为友好数，没有伙伴的正整数称为孤立数。
]

友好关系是对称的，$0$ 与 $1$ 都不友好，而 $1$ 以及所有素数幂都是孤立数；更一般地，$"gcd"(n, sigma(n)) = 1$ 蕴含 $n$ 孤立。$(6, 28)$ 是一对友好数，公共充裕指标为 $2$。对 $n >= 2$ 有严格的 Euler 乘积上界 $I(n) < product_(p divides n) p / (p - 1)$。

最后考虑奇完全数。第三分圆多项式 $Phi_3(x) = x^2 + x + 1$ 恒为正且为奇数，$3 divides Phi_3(x)$ 当且仅当 $x equiv 1 mod 3$，而它的每个不等于 $3$ 的素因子 $q$ 都满足 $q equiv 1 mod 3$，故当 $x > 1$ 时 $Phi_3(x)$ 不是 $3$ 的幂。记 $T(x)$ 为 $Phi_3(x)$ 的不等于 $3$ 的素因子集合，定义迭代集合 $S_0(p) = lr(\{ p \})$ 与
$ S_(n+1)(p) = S_n(p) union union.big_(x in S_n(p)) T(x) $；
称素数 $p > 7$ 为好素数，若某个 $S_n(p)$ 中含有模 $7$ 余 $2$ 或 $4$ 的素数。Gallardo 与 Rahavandrainy 的猜想断言所有大于 $7$ 的素数都是好素数。

对素数 $p$ 与奇素数 $q$，记 $d$ 为 $p$ 模 $q$ 的乘法阶，$a_q(p) = v_q(p^d - 1)$。若 $p equiv 1 mod q$，则 $v_q(sigma(p^c)) = v_q(c + 1)$；否则 $q divides sigma(p^c)$ 当且仅当 $d divides c + 1$，而 $q^b parallel sigma(p^c)$ 的精确除尽判别由 $d divides c + 1$ 以及 $b$ 与 $a_q(p)$ 的大小关系给出。

#theorem[一致指数的素因子个数界][
  设 $n$ 为奇完全数，其 Euler 素因子之外的每个素因子都以同一偶指数 $2 beta$ 出现，且 $beta >= 2$，则 $n$ 至多有 $4 beta^2 + 2 beta + 3$ 个不同素因子。
]
#proof[若素数 $q equiv 1 mod p$，则对每个 $e$ 有 $sigma(q^(p^e - 1)) equiv p^e mod p^(e+1)$，由此可排除 $2 beta + 1 = p^e$ 的情形；把它与 $sigma$ 的素因子分解及 Euler 素因子的特殊指数相结合，即得所述计数界。]
