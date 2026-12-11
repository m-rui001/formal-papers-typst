== 广义调和数与 Euler 和

#definition[广义调和数与奇调和数][设 $p in bb(N)$，$s in bb(R)$。称
  $ H_(p,s) = sum_(k=1)^p k^(-s) $
为广义调和数，称
$ h_(p,s) = sum_(k=1)^p (2k - 1)^(-s) $
为奇广义调和数。当 $s = 1$ 时前者即经典调和数 $H_p$；当 $s = -q$（$q in bb(N)$）时它给出幂和，例如 $H_(p,-1) = p(p+1)/2$。另记斜调和数 $tilde(H)_p = sum_(k=1)^p (-1)^(k-1)/k$。]

有限和的分解是后面所有恒等式的来源。对有限指标集上的任意族 $v_i$，
$ (sum_i v_i)^2 = sum_i v_i^2 + sum_i sum_(j != i) v_i v_j = sum_i v_i^2 + 2 sum_(j < i) v_i v_j $，
三次幂的类似分解则含对角立方项、两倍交叉项与互异三元组项。取 $v_k = k^(-s)$ 即得
$ H_(p,s)^2 = H_(p,2s) + 2 sum_(1 <= j < k <= p) (k j)^(-s) $，
而奇偶拆分给出 $H_(2p,s) = h_(p,s) + 2^(-s) H_(p,s)$。又有 $tilde(H)_(2n) = H_(2n) - H_n$ 且 $tilde(H)_n -> log 2$。

#lemma[对数比较][对任意 $x > 0$ 有 $1/(x+1) < log(x+1) - log x$。于是对 $2 <= A <= B$，
  $ log((B+1)/A) < sum_(n=A)^B 1/n < log(B/(A-1)) $。
特别地 $H_N <= 1 + log N$，且 $N >= 2$ 时严格不等号成立。]

#proof[将 $1/x$ 在相邻整数区间上的积分与端点值比较并逐项相加，区间和便望远镜相消；平移中点界与纯有理界等变体由同一比较得到。]

#theorem[调和数的 Euler–Maclaurin 展开][设 $c_0 = gamma$，$c_1 = 1/2$，$c_r = -B_r / r$（$r >= 2$），其中 $gamma$ 为 Euler–Mascheroni 常数，$B_r$ 为 Bernoulli 数。则对任意 $m >= 1$ 与 $N >= 1$ 有精确余项恒等式
  $ H_N - log N - sum_(r=0)^m c_r N^(-r) = integral_N^infinity tilde(B)_m(x) / x^(m+1) dif x $，
其中 $tilde(B)_m$ 为周期 Bernoulli 核。特别地
$ abs(H_N - log N - gamma - 1/(2N)) <= 1/(6 N^2) $；
对每个 $M$ 有 $H_N - log N - sum_(r=0)^M c_r N^(-r) = O(N^(-(M+1)))$，而由于 $c_(2q+1) = 0$，偶数阶截断的误差改善为 $O(N^(-(2q+2)))$。]

#proof[对 $1/x$ 反复使用带周期 Bernoulli 核的 Euler–Maclaurin 求和公式，余项恰为所给积分；再由 $tilde(B)_m(x)/x^(m+1)$ 在 $(N, infinity)$ 上的可积性及其积分估计得到显式界。二阶倒数和 $sum_(k=1)^N k^(-2)$ 的同型恒等式与界由同一论证给出。]

#corollary[广义 Euler–Mascheroni 常数][对 $alpha > 0$，偏差序列 $E_alpha(n) = H_(n,alpha) - integral_1^n x^(-alpha) dif x$ 单调不增并收敛，记其极限为 $gamma_alpha$；且 $E_alpha(n) - gamma_alpha <= n^(-alpha)$。有 $gamma_1 = gamma$，而当 $alpha > 1$ 时 $gamma_alpha = zeta(alpha) - 1/(alpha - 1)$。]

有限和分解的收敛性论证常借助双变量的 Hurwitz–Euler 双重级数
$W_(x,y)(a,b) = sum_(j,r >= 0) 1/(x_j^a (x_j + y_r)^b)$。在非负项的情形，行可和蕴含外层可和且求和次序可交换，Cauchy 平移重排则把严格三角部分改写为对角部分；取 $x_j = j+1$、$y_r = r+1$ 时有 $W(a,b) = S_(a,b) - zeta(a+b)$，这正是 Euler 和与 zeta 值之间的桥梁。奇 zeta 尾 $R_s(N) = sum_(k=N)^infinity (2k+1)^(-s)$ 则由望远镜比较给出两侧有理界 $1/(2(s-1)(2N+1)^(s-1)) <= R_s(N) <= 1/(2(s-1)(2N-1)^(s-1))$，高阶中点界为其精细化。

同一比较方法也适用于对数加权：$u_N = sum_(b=1)^N (log b)/b - (log N)^2/2$ 在 $N >= 3$ 时严格递减，其极限即第一 Stieltjes 常数，且偏差不超过 $(log N)/N$。将 $H_p$ 解析延拓为 $H_x = psi(x+1) + gamma$ 后，可得 Gauss 部分分式级数与半整数取值 $H_(n-1/2) = 2 h_(n,1) - 2 log 2$。

#theorem[线性 Euler 和][设 $S_(n,m) = sum_(k=0)^infinity H_(k+1,n)/(k+1)^m$。该级数收敛当且仅当 $n >= 1$ 且 $m >= 2$，此时它等于多重 zeta 值 $zeta^*(m,n)$；当 $n, m >= 2$ 时有反射公式
  $ S_(n,m) + S_(m,n) = zeta(n) zeta(m) + zeta(n+m) $。
Euler 公式给出 $S_(1,2q) = (q+1) zeta(2q+1) - sum_(k=1)^(q-1) zeta(2k) zeta(2q+1-2k)$；更一般地，只要 $p + q$ 为奇数，$S_(p,q)$ 就是 $zeta(p+q)$ 与偶数权 zeta 值之积的有理线性组合。]

#proof[收敛性由 $H_(k,n) = O(log k)$（$n=1$）或 $H_(k,n) = O(1)$（$n >= 2$）与 $p$ 级数的比较得到；反射公式是双重求和的乘积分解在无穷级数上的极限。Euler 公式与奇数权情形则由双重级数的部分分式展开及奇偶过滤导出，例如 $S_(1,2) = 2 zeta(3)$、$S_(2,2) = 7/4 zeta(4)$。]

二次型 $Q_(p,q) = sum_(k=0)^infinity H_(k+1,p)^2/(k+1)^q$ 的收敛阈值同为 $p >= 1$、$q >= 2$，Au-Yeung 的求值为 $Q_(1,2) = 17/4 zeta(4)$；奇调和二次和则有 $Q^("odd")_(1,4) = 315/32 zeta(6) - 49/8 zeta(3)^2$。二层奇调和和 $T^1_(1,2m)$、$O_(1,2m)$、$M_(1,2m)$ 有含 $lambda(s) = (1 - 2^(-s)) zeta(s)$ 与 $log 2$ 的闭式，交错和满足 $A_(p,q) = (1 - 2^(-(p+q-1))) S_(p,q) - 2^(-(q-1)) T^1_(p,q)$。

#remark[zeta 子代数][记 $cal(Z) = bb(Q)[zeta(2), zeta(3), dots]$。所有奇数权线性 Euler 和及 $Q^("odd")_(1,2m)$ 属于 $cal(Z)$，而 $O_(1,2m)$ 与 $M_(1,2m)$ 属于 $bb(Q)[log 2, zeta(2), zeta(3), dots]$。由于 $cal(Z)$ 可数，它是 $bb(R)$ 的真子代数。]

在函数一侧，经典调和数有 Euler 积分表示 $H_n = integral_0^1 (1 - x^n)/(1-x) dif x$。以负分数幂节点 $-k^(1/m)$ 的标准 Weierstrass 初等因子作乘积，可得整函数 $tilde(f)_m$，其零点恰为 $lr(\{ -k^(1/m) | k >= 1 \})$；以 $-1$ 的 $m_1$ 次复根代入，即得有理指数 Dirichlet 乘积按根分解的表达式。

平行的 $q$-模拟同样成立：$cal(H)_n(q) = sum_(k=1)^n 1/[k]_q$ 在 $q = 1$ 时回到 $H_n$，并满足 $cal(H)_n(q) - q cal(H)_n(q^(-1)) = n(1-q)$；带参数的和 $cal(H)_(n,q)(x) = sum_(i=1)^n q^i/(1 - x q^i)$、几何插值节点上的倒数和与移位 $q$-Pochhammer 恒等式都是上述分解的 $q$-形变，其乘积多项式的对数导数则给出相应的部分分式展开。
