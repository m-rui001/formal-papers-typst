== 正型算子的分数幂与正算子不等式

设 $E$ 为实 Banach 空间，$G in cal(L)(E)$ 为有界线性算子。

#definition[正型算子][若存在 $kappa > 0$，使每个 $s > 0$ 都使 $G + s I$ 有界可逆，且
$ norm((G + s I)^(-1)) <= kappa / s, $
则称 $G$ 为正型的，常数记为 $kappa$。]

记 $Q_s = (G + s I)^(-1)$。正型常数必为正，且该性质对常数单调；$Q_s$ 与 $G$ 及任意 $Q_t$ 交换，凡与 $G$ 交换的算子也与每个 $Q_s$ 交换。

#lemma[预解式恒等式][对 $s, t > 0$，
$ Q_s - Q_t = (t - s) Q_s Q_t. $
此外 $Q_s$ 关于 $s$ 在 $(0, infinity)$ 上依算子范数连续，$norm(Q_s G) <= min(kappa + 1, kappa norm(G) / s)$，且对 $u in overline(op("ran") G)$ 有 $s Q_s u -> 0$（$s -> 0^+$）。]

#proof[将 $Q_s$ 与 $Q_t$ 的定义式相减即得恒等式；其余估计由 $Q_s G = I - s Q_s$ 及正型条件推出。]

#definition[Balakrishnan 分数幂][对 $0 < p < 1$ 令
$ G^p = frac(op("sin")(pi p), pi) integral_0^infinity s^(p - 1) Q_s G dif s; $
一般地，写 $p = n + r$（$n in bb(N)$，$0 <= r < 1$）时令 $G^p = G^r G^n$，而 $p < 0$ 时令 $G^p = 0$。]

对 $0 < p < 1$ 有矩插值不等式 $norm(G^p u) <= 2(kappa + 1) norm(G u)^p norm(u)^(1 - p)$，特别地 $norm(G^p) <= 2(kappa + 1) norm(G)^p$。每个 $G^p$ 把 $E$ 映入 $overline(op("ran") G)$，并与一切和 $G$ 交换的算子交换。

#theorem[半群律与增长界][设 $G$ 为正型算子，常数 $kappa$。对任意 $p, q >= 0$ 有
$ G^p G^q = G^(p + q), $
且 $norm(G^p) <= 2(kappa + 1) op("exp")(p op("max")(0, op("log") norm(G)))$。分数幂关于指数在 $(0, 1]$ 上依算子范数连续，且指数趋于 $1$ 时依算子范数趋于 $G$。]

#proof[在 $(0, 1)$ 上将两个积分表示相乘，利用预解式恒等式与卷积公式化为单个积分；整数部分由归纳法并借助指数趋于 $1$ 时的连续性粘合。增长界是矩不等式的直接推论。]

更一般地，对 $0 < p < q$ 存在与 $u$ 无关的 $c > 0$ 使
$ norm(G^p u) <= c norm(G^q u)^(p / q) norm(u)^(1 - p / q). $
分数幂保持核，即 $op("ker") G^p = op("ker") G$（$p > 0$），且 $tau_1 <= tau_2$ 时 $op("ran") G^(tau_2) subset op("ran") G^(tau_1)$。强收敛 $G^p u -> u$（$p -> 0^+$）成立当且仅当 $u in overline(op("ran") G)$；故限制在 $overline(op("ran") G)$ 上，$(G^p)_(p >= 0)$ 构成 $C_0$-半群，其类型为 $op("max")(0, op("log") norm(G))$，界为 $2(kappa + 1)$。

算子对数定义在使差商 $p^(-1)(G^p u - u)$ 于 $p -> 0^+$ 时收敛的向量上，其极限记为 $(op("log") G) u$；它与上述限制半群的无穷小生成元一致，且定义域含于 $overline(op("ran") G)$。对 $p > 0$ 及 $u in op("ran") G^p$ 有 Nollau 表示
$ (op("log") G) u = integral_0^infinity frac(1, 1 + s) Q_s (G - I) u dif s. $

当 $G$ 单射时，$X^tau(G) = op("ran") G^tau$（$tau > 0$）配以范数 $norm(u)_(X^tau) = norm(w)$（其中 $u = G^tau w$）成为 Banach 空间，$tau = 0$ 时即为 $E$。对 $tau_1 <= tau_2$ 有连续嵌入 $X^(tau_2) arrow.r.hook X^(tau_1)$，其范数不超过 $norm(G^(tau_2 - tau_1))$，并有相应的尺度矩插值不等式。

若 $(R_beta)_(beta > 0)$ 是 $G$ 的线性正则化族，资格为 $p_0 > 0$，则残差 $S_beta = I - R_beta G$ 一致有界，在 $overline(op("ran") G)$ 上强收敛于 $0$，且对 $0 < p <= 1$ 有 $norm(R_beta G^p) <= C beta^(p - 1)$，在 $D(op("log") G)$ 上还有对数型改进。$m$ 步迭代 Lavrentiev 正则化 $R_beta^((m)) = beta^(-1) sum_(j = 1)^m beta^j (G + beta I)^(-j)$ 的残差恰为 $beta^m (G + beta I)^(-m)$，并满足 $norm(S_beta^((m)) G^p) <= 2(kappa + 1)^(m + 1) beta^p$（$0 <= p <= m$）。

#example[Volterra 积分算子][在 $E = L^infinity(0, 1)$ 上，
$ (G u)(x) = integral_0^x u(xi) dif xi $
是单射紧算子，正型常数为 $2$；其值域的闭包恰为 $C_0[0, 1]$，故值域不稠密。这说明上述理论无需值域稠密的假设。]

以下设 $cal(A)$ 为含单位元的 $C^*$-代数，$H$ 为 Hilbert 空间，以 $a >= 0$ 表示正元。正平方根保持序：$0 <= A <= B$ 蕴含 $A^(1/2) <= B^(1/2)$，并沿单调网强收敛；与 $T$ 交换的算子也与 $T^(1/2)$ 交换。若 $0 <= A <= B$，则 $op("ran") A^(1/2) subset op("ran") B^(1/2)$，支集投影亦随之有序。对 $0 <= R <= R_0$，存在唯一的 $0 <= T <= I$（定义在 $overline(op("ran") R_0^(1/2))$ 上）使 $R_0^(1/2) T R_0^(1/2) = R$。

$R_0$ 对闭子空间 $K$ 的短算子 $op("short")(R_0, K)$ 是满足 $0 <= R <= R_0$ 且 $op("ran") R subset K$ 的最大者，并有变分公式
$ chevron.l op("short")(R_0, K) x, x chevron.r = op("inf")_(y in K^perp) chevron.l R_0 (x + y), x + y chevron.r; $
若 $R_0$ 与 $K$ 上的正交投影 $P_K$ 交换，则 $op("short")(R_0, K) = R_0 P_K$。

#theorem[Cordes 不等式][设 $a, b$ 为 $cal(A)$ 的正元。若 $0 <= p <= 1$，则
$ norm(a^p b^p) <= norm(a b)^p. $
更一般地，$0 <= r <= s$ 且 $s > 0$ 时 $norm(a^r b^r) <= norm(a^s b^s)^(r / s)$。Hilbert 空间上的正算子同样适用。]

#proof[先证平方根情形，再用函数演算的算子单调性与范数的凸性推广到一般指数。]

二维空间上存在正算子 $A, B$ 使 $norm(A B)^2 < norm(A^2 B^2)$，故指数不可加大。Kittaneh 的差和不等式断言正元满足 $norm(S - T) <= norm(S + T)$，且
$ norm(A + B) <= frac(1, 2) lr(( norm(A) + norm(B) + sqrt((norm(A) - norm(B))^2 + 4 norm(A^(1/2) B^(1/2))^2) )). $

幂函数 $a^p$ 在正元锥上算子凸当 $1 <= p <= 2$，而 $p = 3$ 时不再是；对非负单调递增凸函数 $f$ 有 Aujla–Silva 不等式 $norm(f((1 - t) a + t b)) <= norm((1 - t) f(a) + t f(b))$。对共轭指数 $p, q$，
$ norm(a b) <= norm(frac(1, p) (a^* a)^(p / 2) + frac(1, q) (b b^*)^(q / 2)), $
其 $p = q = 2$ 的情形即 $norm(a b) <= frac(1, 2) norm(a^* a + b b^*)$。

Kubo–Ando 加权几何平均满足算子 Young 不等式
$ a^(1/2) (a^(-1/2) b a^(-1/2))^nu a^(1/2) <= (1 - nu) a + nu b quad (0 <= nu <= 1), $
当两算子的谱被正数分离时有 Furuichi 的 Kantorovich 型指数精细化及其变体。

若 $P$ 自伴、实谱含于凸集 $I$，$f$ 在 $I$ 上凸且在 $P$ 的谱上连续，则对单位向量 $x$ 有 $f(chevron.l P x, x chevron.r) <= chevron.l f(P) x, x chevron.r$；负指数的 Hölder–McCarthy 不等式为其特例。若 $psi$ 是 $[0, infinity)$ 上的非负超二次函数，对单位向量 $x$ 记 $c = chevron.l P x, x chevron.r$，则有带离差项的改进
$ psi(c) + chevron.l psi(abs(P - c)) x, x chevron.r <= chevron.l psi(P) x, x chevron.r, $
并由此得到数值半径的相应范数界；$t^r$（$r >= 2$）超二次，而平方根函数不是。
