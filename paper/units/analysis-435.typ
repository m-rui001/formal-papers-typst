== Jacobi 算子的谱结构与变分原理

设 $cal(H) = ell^2(bb(Z); bb(C))$，双边移位 $S$ 由 $(S psi)_n = psi_(n+1)$ 给出。对实序列 $a, b : bb(Z) -> bb(R)$，形式 Jacobi 差分式为
$ (tau_(a,b) u)_n = a_n u_(n+1) + b_n u_n + a_(n-1) u_(n-1) $；
$ell^2(bb(N); bb(C))$ 到 $cal(H)$ 的零延拓等距嵌入记为 $iota_(>=0)$，其伴随 $Pi_(>=0)$ 是到半直线的正交限制。

#definition[Jacobi 算子与传递矩阵][
设 $a, b in ell^infinity(bb(Z); bb(R))$。有界 Jacobi 算子 $J_(a,b) in cal(B)(cal(H))$ 是 $tau_(a,b)$ 在 $cal(H)$ 上诱导的有界算子；$a_n equiv 1$ 时，$H_V = J_(a, V)$ 称为势 $V$ 的离散 Schrödinger 算子。半直线 Jacobi 算子定义为压缩 $J_(a,b)^+ = Pi_(>=0) J_(a,b) iota_(>=0)$。若对一切 $n$ 有 $a_n != 0$，则一步传递矩阵
$ M_n(z) = mat(delim: "(", (z - b_n) / a_n, -1 / a_n; a_n, 0) $
的行列式为 $1$；记 $M^((N))(z) = M_(N-1)(z) ... M_0(z)$，$M^((0))(z) = I_2$。
]

#theorem[有界 Jacobi 算子的谱性质][
设 $a, b in ell^infinity(bb(Z); bb(R))$。则 $J_(a,b)$ 在 $cal(H)$ 上自伴，其谱非空且含于区间
$ lr(( - norm(b)_infinity - 2 norm(a)_infinity, norm(b)_infinity + 2 norm(a)_infinity )) $，
并且 $max(norm(a)_infinity, norm(b)_infinity) <= norm(J_(a,b)) <= norm(b)_infinity + 2 norm(a)_infinity$。若对一切 $n$ 有 $a_n != 0$，则每个特征空间 $ker(J_(a,b) - E I)$ 至多一维，且由 $delta_0, delta_1$ 在 $J_(a,b)$ 的多项式作用下生成的子空间在 $cal(H)$ 中稠密。
]

#proof[
算子可分解为对角算子与移位及其伴随的组合，由此得到自伴性与范数上界。点谱的单纯性来自二阶递推：形式解由初值 $u_0, u_1$ 唯一决定；多项式循环性则由递推把支撑逐位推向两侧得到。
]

二阶差分方程的渐近行为由 $2 times 2$ 辛矩阵控制。辛传递矩阵 $T(t) = mat(delim: "(", 0, -1; 1, t)$ 属于 $"SL"(2, bb(R))$，其中元素按迹的绝对值分为椭圆型（小于 $2$）、双曲型（大于 $2$，共轭于 $op("diag")(alpha, alpha^(-1))$，$abs(alpha) > 1$）与抛物型（等于 $2$，除去 $plus.minus I_2$）。设 $q : bb(Z) -> bb(R)$ 为实势，差分方程 $g(i+1) + g(i-1) + q(i) g(i) = 0$ 的状态向量 $u_g(i) = (g(i-1), g(i))^top$ 满足 $u_g(i+1) = -T(q(i)) u_g(i)$；以 $m$ 为基点的 $n$ 步单值矩阵 $M_n(q, m) = T(q(m+n-1)) ... T(q(m))$ 的行列式为 $1$。

#theorem[周期势的 Floquet–Bloch 色散关系][
设 $q : bb(Z) -> bb(R)$ 是 $n$ 周期势，$n > 0$。存在非零解满足 $g(i+1) + g(i-1) + q(i) g(i) = 0$ 与 $g(i+n) = e^(i n k) g(i)$，当且仅当 $e^(i n k)$ 是 $(-1)^n M_n(q, m)$ 的特征值。特别地，存在某个实拟动量的 Bloch 模当且仅当 $abs(op("tr") M_n(q, m)) <= 2$；若 $abs(op("tr") M_n(q, m)) > 2$，则该方程的每个实有界解都恒为零。
]

#proof[
状态向量的一步递推迭代 $n$ 步并利用周期性，即把拟周期条件化为带符号单值矩阵的特征值条件。迹的绝对值超过 $2$ 时单值矩阵为双曲型，其特征值的绝对值不等于 $1$，于是任何非零解在某一方向指数增长。
]

对 $tau_(a,b) u = z u$ 的两个形式解 $u, w$，Wronskian $W_a(u, w)_n = a_n (u_n w_(n+1) - u_(n+1) w_n)$ 与 $n$ 无关。

设 $a, b : bb(N) -> bb(R)$，$tau_(a,b)^+$ 在 $n = 0$ 处取 Dirichlet 边界条件。离散 Green 恒等式给出
$ sum_(k=0)^N (f_k (tau_(a,b)^+ g)_k - (tau_(a,b)^+ f)_k g_k) = W_a(f, g)_N $。
极小算子 $J_min(a, b)$ 定义在有限支撑序列上且对称，极大算子 $J_max(a, b)$ 满足 $J_min(a, b)^* = J_max(a, b)$。

#theorem[半直线的极限点判据][
设对一切 $n$ 有 $a_n > 0$。若存在 $lambda in bb(R)$ 与实的形式解 $v$ 满足 $tau_(a,b)^+ v = lambda v$ 而 $v in.not ell^2(bb(N); bb(C))$，则 $J_min(a, b)$ 本质自伴，其闭包等于 $J_max(a, b)$，从而 $J_max(a, b)$ 自伴；任何满足 $J_min(a, b) subset.eq S$ 的对称扩张 $S$ 的闭包仍等于 $J_max(a, b)$。
]

#proof[
由 Green 恒等式，边界项恰为 Wronskian，而非平方可和的实解排除了极大算子在非实点处的特征解，于是亏指数为 $(0, 0)$。
]

反之，若归一化的标准形式解在 $z = plus.minus i$ 处皆平方可和，则闭包的亏指数为 $(1, 1)$，极小算子不再本质自伴，其自伴扩张由圆周参数化；Berezanskii 增长判据（$a_n > 0$、$b$ 有界、$sum a_n^(-1) < infinity$ 且 $a_(n+2) a_n <= a_(n+1)^2$ 最终成立）给出充分条件，$a_n = 2^n$、$b = 0$ 即是这样的例子。

有限 Jacobi 矩阵 $Q_N(a, b)$ 是实对称三对角矩阵，其升序特征值满足 Cauchy 交错 $lambda_k(Q_(N+1)) <= lambda_k(Q_N) <= lambda_(k+1)(Q_(N+1))$，且在 $a_n != 0$ 时严格递增；边界秩一扰动与原矩阵的谱弱交错，扰动为正时严格交错。若 $abs(a_n) <= C$ 且 $b_n -> infinity$，则 $J_max(a, b)$ 有紧预解式，且有限截断的特征值单调下降收敛：$lambda_k(Q_N(a, b)) arrow.b lambda_k(J_max(a, b))$。对具有有序离散特征基的无界自伴算子，Ky Fan 型不等式 $sum_(j < k) lambda_j(A) <= sum_(j < k) q_A(phi_j)$ 对形式域中任意正交归一的 $phi_0, dots, phi_(k-1)$ 成立，其中 $q_A$ 为谱二次型。

设 $T$ 为无限维复 Hilbert 空间上的有界自伴算子。记 $E_min(T) = inf sigma_"ess"(T)$，$S_min(T) = inf_(norm(x) = 1) op("Re") chevron.l T x, x chevron.r$，并定义极小极大值
$ mu_n(T) = sup_(op("dim") L <= n) inf_(x in L^perp, norm(x) = 1) op("Re") chevron.l T x, x chevron.r $。

#theorem[本质谱之下的极小极大原理][
对每个 $n$ 有 $mu_n(T) <= E_min(T)$，且 $mu_n(T) -> E_min(T)$。并且恰有以下两种情形：若 $mu_n(T) < E_min(T)$，则它是严格位于 $E_min(T)$ 之下的离散特征值，并存在正交归一的特征向量 $e_0, dots, e_n$ 满足 $T e_i = mu_i(T) e_i$；若 $mu_n(T) = E_min(T)$，则 $E_min(T)$ 之下的离散特征值只有有限个，其总重数不超过 $n$。
]

#proof[
Weyl 判据表明，当 $a < E_min(T)$ 时谱子空间 $cal(H)_((-, a))$ 有限维，其维数等于 $a$ 之下各特征值重数之和；而 $mu_n(T) < a$ 当且仅当 $n$ 小于该维数，由此得到两种情形以及收敛性。
]

基态能量 $S_min(T)$ 等于谱的下确界，当它严格小于 $E_min(T)$ 时在单位球面上可达；谱隙为正时，约化预解式 $R$ 自伴非负且 $norm(R^(1/2)) <= Delta_0^(-1/2)$。对角元一致低于 $E_min(T)$ 且非对角元衰减的正交归一序列保证 $E_min(T)$ 之下有无穷多个离散特征值。

最后考虑赋范环中的广义 Drazin 逆。元素 $a$ 称为拟幂零的，若 $norm(a^n)^(1/n) -> 0$；在复 Banach 代数中这等价于其谱半径为零。

#theorem[广义 Drazin 逆的存在唯一性][
设 $A$ 为含单位的赋范环，$a in A$。若存在 $x in A$ 与 $a$ 交换，满足 $x a x = x$ 且 $a - a^2 x$ 拟幂零，则这样的 $x$ 唯一，记作 $a^d$，并称 $a$ 广义 Drazin 可逆。此时 $a^pi = 1 - a a^d$ 是与 $a$ 交换的幂等元，且 $a + a^pi$ 为单位；反之，若 $p = p^2$ 与 $a$ 交换、$a p$ 拟幂零且 $a + p$ 为单位，则 $a$ 广义 Drazin 可逆。又 $a b$ 广义 Drazin 可逆当且仅当 $b a$ 广义 Drazin 可逆，此时 $(b a)^d = b ((a b)^d)^2 a$。
]

#proof[
唯一性由双交换子定理得到：与 $a$ 交换的元素必与 $a^d$ 交换。Cline 公式则由直接验证得到。
]

对有界线性算子，这一条件等价于把空间分解为两个闭的不变子空间，使算子在一个上可逆、在另一个上拟幂零；此时 $0$ 不是谱的聚点。若 $a b = 0$ 且 $a, b$ 皆广义 Drazin 可逆，则 $a + b$ 亦然。
