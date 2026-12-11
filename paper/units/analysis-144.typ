== 权函数、相对分离集与几类函数空间

设 $E$ 为拓扑空间。称 $w : E -> bb(R)$ 为权函数，若它连续且处处严格正。若 $E$ 带加法，称 $w$ 次乘，若 $w(x + y) <= w(x) w(y)$；称 $w$ 对称，若 $w(-x) = w(x)$。对 $m, nu : E -> bb(R)$，若存在 $C > 0$ 使 $m(x + y) <= C m(x) nu(y)$，则称 $m$ 关于 $nu$ 适度。在 $bb(R)^d$ 上，称 $nu$ 平衡，若存在 $a, b > 0$，使对任意 $x$ 与 $y in lr([0, 1])^d$ 均有 $a nu(x) <= nu(x + y) <= b nu(x)$。

#definition[可容许权函数][
设 $E$ 为实赋范空间。称正函数 $nu : E -> bb(R)$ 满足 GRS 条件，若对每个 $z in E$ 有 $lim_(n -> infinity) nu(n z)^(1/n) = 1$。称 $nu$ 为 Gröchenig–Leinert 可容许的，若它满足 GRS 条件，且存在连续的分离半范数 $p$ 与连续函数 $rho$，使 $nu(x) = exp(rho(p(x)))$。
]

次乘、对称且严格正的权函数必满足 $w(x) >= 1$；次乘性本身表明 $w$ 关于自身适度，常数可取 $1$。在 $bb(R)^d$ 上，连续的正次乘权函数都是平衡的，证明用到凹函数的两条初等事实：非负凹函数单调不减，在 $0$ 处取零的凹函数次可加。标准例子是多项式权 $(1 + norm(x))^s$（$s >= 0$）与次指数权 $exp(alpha norm(x)^beta) (1 + norm(x))^s$（$0 <= alpha$，$0 < beta < 1$，$s >= 0$），二者在任意赋范空间上可容许；可容许权乘以多项式权仍可容许。每个可容许权自带典则递减逼近 $nu_n(x) = exp(rho(p(x) + n) - rho(n))$：它关于 $n$ 递减，在紧集上一致收敛于 $1$，且对每个 $epsilon > 0$，当 $n$ 充分大时 $nu_n(x) - 1 <= epsilon nu(x)$ 一致成立。

称 $X subset bb(R)^d$ 相对分离，若存在 $M$，使每个平移单位立方体 $x + lr([0, 1])^d$ 至多含 $X$ 的 $M$ 个点；这样的集合必可数。

#theorem[相对分离集的计数与离散核估计][
设 $X subset bb(R)^d$ 相对分离。则存在 $C > 0$，使对任意 $l$ 与 $R >= 0$，集合
$ X inter lr(\{ y | norm(y - l) <= R \}) $
至多含 $C (1 + R)^d$ 个点。若 $s > d$，则级数 $sum_(k in X) (1 + norm(x - k))^(-s)$ 对每个 $x$ 收敛，且存在 $C > 0$ 使
$ sum_(n in X) (1 + norm(k - n))^(-s) (1 + norm(l - n))^(-s) <= C (1 + norm(k - l))^(-s) $。
]

#proof[
用单位立方体覆盖闭球并逐块计数即得计数界。核估计中把求和按 $n$ 到 $k, l$ 的距离分层：每层点数由分离性控制，距离越大核越小，对角项与离对角项分别处理。
]

整数格点相对分离，而收敛序列 $lr(\{ 1 / (n + 1) | n in bb(N) \})$ 虽有界可数却不相对分离。

设 $M$ 为伪度量空间，$E$ 为半赋范交换群。全体 Lipschitz 映射构成半赋范交换群，范数为最优 Lipschitz 常数 $sup_(x != y) norm(f(x) - f(y)) / op("dist")(x, y)$；连续线性映射的这一常数等于其算子范数。要求 $f(0) = 0$ 的带基点子空间在 $E$ 完备时是 Banach 空间，并等距嵌入原空间。双 Lipschitz 等价对复合与取逆封闭，保持基点的版本同样如此。

#theorem[和范数 Lipschitz 空间][
设 $X$ 为伪度量空间，$E$ 为赋范交换群。有界 Lipschitz 映射 $F : X -> E$ 赋以范数
$ norm(F) = sup_(x in X) norm(F(x)) + sup_(x != y) norm(F(x) - F(y)) / op("dist")(x, y) $
后构成赋范交换群，$E$ 完备时它完备。若 $A$ 为赋范交换代数，则该空间是赋范代数，且 $norm(F G) <= norm(F) norm(G)$。
]

在非空紧度量空间上，保持单位元的复线性等距同构由满射度量等距诱导；连续复线性算子是 Hermitian 的当且仅当它是实数倍的恒等算子。两点空间上的例子表明，这两条刻画在和范数下与连续函数空间的情形确有差别。

设 $Phi : lr([0, infinity)) -> lr([0, infinity))$ 连续、凸，$Phi(0) = 0$ 且在正半轴上严格正，则称 $Phi$ 为 Orlicz 函数。此时 $Phi$ 严格递增并趋于无穷，对 $theta in lr([0, 1])$ 有 $Phi(theta t) <= theta Phi(t)$；其单调反函数满足 $Phi^(-1)(y) <= t$ 当且仅当 $y <= Phi(t)$。右导数处处存在；称 $Phi$ 为 N 函数，若 $Phi'_+(0) = 0$ 且 $Phi'_+(t) -> infinity$，这分别等价于 $Phi(t) / t -> 0$（$t -> 0^+$）与 $Phi(t) / t -> infinity$。其 Legendre–Fenchel 共轭 $Phi^*(s) = sup_(t >= 0) (s t - Phi(t))$ 仍为 N 函数，Young 不等式 $t s <= Phi(t) + Phi^*(s)$ 成立且上确界可达。典型的例子有 $t^alpha$（$alpha >= 1$）、$exp t - 1$ 与 $exp(t - t^(-1))$。

#definition[Musielak–Orlicz 序列空间][
设 $iota$ 为指标集，$bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$(Phi_m)_(m in iota)$ 为一族 Orlicz 函数，模为 $rho(p) = sum_(m in iota) Phi_m(norm(p_m))$。模序列类 $c_Phi$ 由使 $rho(p) < infinity$ 的序列组成；大空间 $ell_Phi$ 由存在 $r > 0$ 使 $rho(r^(-1) p) < infinity$ 的序列组成，并赋 Luxemburg 范数 $norm(p) = inf lr(\{ r > 0 | rho(r^(-1) p) <= 1 \})$；小空间 $h_Phi$ 是有限支撑序列在 $c_Phi$ 中生成的闭包。
]

#theorem[δ₂ 条件与三类空间的相等][
若存在 $eta, delta > 0$ 与非负可和序列 $(a_m)$，使只要 $Phi_m(t) <= delta$ 就有 $Phi_m(2 t) <= eta Phi_m(t) + a_m$，则 $h_Phi = c_Phi = ell_Phi$；反之三者相等也蕴含该条件。充分条件是一致全局 $Delta_2$ 条件，或原点处的一致 $Delta_2$ 条件再加上每个 $t > 0$ 处的余有限正下界。常值族的情形退化为经典结论：$h_Phi = ell_Phi$ 当且仅当 $Phi$ 在原点满足 $Delta_2$ 条件。
]

规范单位向量构成小空间的无条件 Schauder 基，坐标泛函连续，其范数由 $Phi_m^(-1)(1)$ 给出；对加权幂族有 $norm(p)^alpha = sum_m mu_m norm(p_m)^alpha$。

在 $d$ 维环面 $bb(T)^d = (bb(R) / bb(Z))^d$ 上配哈尔概率测度。记一维 de la Vallée Poussin 核为 $V_N$，八进带通核为 $psi_a = V_(8^(a+1) - 1) - V_(2 dot 8^a - 1)$，其 Fourier 系数支在 $lr([4 dot 8^a, 8^(a+1)))$ 内；多维核取逐坐标张量积 $psi_r(x) = product_i psi_(r_i)(x_i)$。对各向异性指标 $u$ 递归地按坐标取 $L^(u_i)$ 范数，得到混合 $L^u$ 范数，常指数时它与通常的 $L^p$ 范数一致。

#theorem[混合范数 Nikolskii 不等式][
设 $1 <= p <= q <= infinity$，$g(x) = sum_(abs(k) <= N) e_k(x) c_k$ 为取值于 Banach 空间的三角多项式，则
$ norm(g)_(L^q(bb(T))) <= 15 (N + 1)^(1/p - 1/q) norm(g)_(L^p(bb(T))) $。
在 $bb(T)^d$ 上对各向异性指标 $u <= v$，存在只依赖维数与指标的常数 $C$，使 $ norm(g)_(L^v) <= C product_i (N_i + 1)^(1/u_i - 1/v_i) norm(g)_(L^u) $。
]

#proof[
一维情形由卷积的 Young 不等式与 de la Vallée Poussin 核的一致 $L^r$ 界给出；多维情形对各频率块逐坐标递归地应用一维估计，并结合多元各向异性 Hölder 不等式。
]

作为推论，Temlyakov 的双曲二进块平方和聚合不等式成立：对 $1 < p < q < infinity$，存在 $C = C(d, p, q)$，使对任意有限族支撑在互不相交二进频率块上的三角多项式 $f_j$，
$ norm(lr((sum_j abs(f_j)^2)^(1/2)))_(L^q) <= C norm(lr((sum_j abs(f_j)^2)^(1/2)))_(L^p) $。
双曲交叉频率盒与八进双曲壳的基数有上界与精确公式，层数可按 $2^n ≳ m / (log m)^(d - 1)$ 选取；配套的还有混合 Sobolev 权的尾部估计、Rademacher 乘子界与 $d$ 重 Khintchine 下界，以及多元周期 Littlewood–Paley 的 $L^q$ 上界。支撑在有限频率集上的 $r$ 维系数子空间中，总有单位向量，其三角多项式的上确界范数至少为 $sqrt(r)$。
