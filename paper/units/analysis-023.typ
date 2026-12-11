== 复 Banach 空间上的全纯映射与算子理想

设 $E$、$F$ 为复赋范空间，$U subset E$ 为开集。称映射 $f : U -> F$ 在 $U$ 上全纯，若它处处复 Fréchet 可微，并记 $D^k f(z)$ 为 $k$ 阶 Fréchet 导数，$B_E$ 为 $E$ 的开单位球。

#definition[零点阶与 Taylor 齐次多项式][设 $f$ 在 $0$ 的邻域上全纯。称 $f$ 在 $0$ 处有 $k$ 阶零点，若 $D^j f(0) = 0$ 对一切 $j < k$ 成立而 $D^k f(0) != 0$。$k$ 次 Taylor 齐次多项式为
$ P_k f(z) = (k!)^{-1} D^k f(0)(z, dots, z) $，
它与连续线性映射的前复合、后复合相容，并等于切片 $t |-> f(t z)$ 在 $t = 0$ 处的一元 $k$ 阶导数除以 $k!$。]

#theorem[全纯蕴含解析][设 $E$ 为任意复赋范空间，$F$ 为复 Banach 空间，$f$ 在开集 $U subset E$ 上全纯。则 $f$ 在 $U$ 上处处解析，并且对每个 $n$（包括 $n = omega$）都是 $C^n$ 类的。特别地，在开单位球上有全局展开
$ f(z) = sum_(k=0)^infinity P_k f(z) quad (z in B_E) $。]
#proof[沿每条复直线切片应用一元 Cauchy 积分公式，得到各阶导数的积分表示与范数估计；切片导数与 Fréchet 导数相等，由此得到 $P_k f$ 的范数界，再由 $F$ 的完备性推出级数收敛。]

称 $mu : E -> F$ 为 Banach–Schwarz 映射，若它全纯地把 $B_E$ 映入 $B_F$ 并保持原点；此类映射对复合封闭。

#theorem[Banach–Schwarz–Pick 不等式][设 $f$ 全纯地把 $B_E$ 映入 $F$ 的闭单位球，记 $a = norm(f(0))$。则对每个 $z in B_E$，
$ norm(f(z)) <= frac(a + norm(z), 1 + a norm(z)) $，
且该界是尖锐的。若 $mu : E -> F$ 是取值于复 Banach 空间的 Banach–Schwarz 映射，并在 $0$ 处有 $k$ 阶零点，则
$ norm(mu(z)) <= norm(z)^k quad (z in B_E) $。]
#proof[固定 $z$ 与范数为 $1$ 的 $x^* in F^*$，对适当正规化的切片 $zeta |-> x^*(mu(zeta z))$ 应用经典 Schwarz–Pick 引理，再对 $x^*$ 取上确界；高阶情形先由零点阶消去低阶项。对一般界 $norm(f) <= M$ 的情形与一阶切片形式，论证相同。]

高阶估计在秩一映射 $z |-> (l(z))^(k-1) z$（$l in E^*$，$norm(l) <= 1$）处取到等号：这类映射是 Banach–Schwarz 映射，在原点恰有 $k$ 阶零点。圆盘情形的 Ruscheweyh 高阶 Schwarz–Pick 不等式及其沿切片的 Banach 空间版本同样成立。

#theorem[有界全纯函数的系数估计][设 $f(z) = sum_(n >= 0) a_n z^n$ 在单位圆盘上全纯且取值于闭单位圆盘。则 Wiener 的尖锐系数不等式为
$ abs(a_n) <= 1 - abs(f(0))^2 quad (n >= 1) $，
并且对每个 $0 <= r < 1$ 强级数 $sum_(n >= 0) abs(a_n) r^n$ 收敛。]
#proof[对有限 Toeplitz 截断应用伴随的 Parseval 型估计即得系数界；强级数的收敛由该界与几何级数比较得到。]

奇数指标系数与偶数指标系数之和还满足 Ponnusamy–Vijayakumar–Wirths 的尖锐不等式；对 $N >= 1$ 与 $0 <= r < 1$，Liu–Liu–Ponnusamy 的加权尾估计给出尾级数 $sum_(n >= 0) abs(a_(n+N)) r^(n+N)$ 连同按 $t = (N-1)/2$ 区分奇偶的修正项的上界。两种估计都是尖锐的，圆盘自同构 $z |-> (b + z)/(1 + b z)$（$0 <= b < 1$）在 $N = 1$ 时取等。

#definition[算子理想][复算子理想是指对每对复 Banach 空间 $E$、$F$ 指定的子空间 $cal(I)(E, F) subset cal(L)(E, F)$，它包含全部秩一算子，并对连续线性算子的左、右复合封闭。若每个分量在算子范数拓扑下闭，则称为闭理想；若对闭值域单射 $iota$ 由 $iota T in cal(I)$ 可推出 $T in cal(I)$，则称为单射理想；若对满射 $pi$ 由 $T pi in cal(I)$ 可推出 $T in cal(I)$，则称为满射理想。再赋以满足理想性质的范数即得赋范算子理想，各分量完备时称为 Banach 算子理想。]

闭理想配以算子范数是 Banach 算子理想；对偶理想仍由伴随算子定义，并保持闭性。经典例子是有限秩、逼近、紧、可分与弱紧算子构成的理想 $cal(F)$、$overline(cal(F))$、$cal(K)$、$cal(S)$、$cal(W)$。对集合 $s$，其复平衡凸包是 $bb(C)$-平衡包的实凸包；Krein 定理断言，复 Banach 空间中相对弱紧集的闭复平衡凸包仍相对弱紧，紧性、弱紧性与可分性亦可借包围 $T(B_E)$ 的集合判别。

集合 $s$ 称为 Rosenthal 集，若它有界且其中每个序列都有弱 Cauchy 子列。Rosenthal 的 $ell_1$ 二分法说，复赋范空间中的每个有界序列或者有弱 Cauchy 子列，或者有子列 $u_(phi(i))$ 与 $delta > 0$，使
$ delta sum_i abs(c_i) <= norm(sum_i c_i dot u_(phi(i))) $
对一切有限标量族成立。算子 $T$ 称为 Rosenthal 算子，若 $T(B_E)$ 是 Rosenthal 集；相应的理想 $cal(R)$ 在算子范数下闭，既是单射理想也是满射理想，并满足 $cal(W) subset cal(R)$。恒等算子在 $bb(C)$ 上属于 $cal(R)$，在 $ell_1$ 上不属于。

类似地，$s$ 为 Asplund 集，是指它有界且对每个可数子集 $D subset s$，$F^*$ 在 $D$ 上一致收敛的拓扑下可分。由 $T(B_E)$ 为 Asplund 集定义的 Asplund 算子构成 Banach 算子理想 $cal(A)$；闭复平衡凸包保持 Asplund 性，紧集与相对弱紧集都是 Asplund 集，并且当 $s$ 的闭复平衡凸包包围 $T(B_E)$ 时，$T$ 为 Asplund 算子当且仅当 $s$ 为 Asplund 集。

对 $1 <= p < infinity$，称 $T$ 为 $p$-核算子，若它可分解为 $T = A M_lambda B$，其中 $B : E -> ell_infinity$，$M_lambda : ell_infinity -> ell_p$ 是对角乘法算子，$A : ell_p -> F$；所有分解的范数乘积之下确界给出 $p$-核范数 $nu_p$。$p$-核算子都是紧算子，并随指数单调。对 $1 <= p <= infinity$，$T$ 为 $p$-积分算子，指 $kappa_F T$ 通过某个概率测度空间上的形式恒等 $L_infinity(mu) -> L_p(mu)$ 分解，其范数记为 $iota_p$。二者满足 $cal(N)_p subset cal(I)_p$ 与 $iota_p(T) <= nu_p(T)$；当 $F$ 有限维时两类算子重合且范数相等；一般地，$T$ 为 $p$-核算子当且仅当 $T = K S$，其中 $S$ 为 $p$-积分算子而 $K$ 为紧算子。

设 $U subset E$ 为开集，$v : U -> (0, infinity)$ 为连续严格正权。$cal(H)_v(U, F)$ 是满足 $norm(f)_v = sup_(x in U) v(x) norm(f(x)) < infinity$ 的全纯映射组成的 Banach 空间。点值泛函 $delta_x$ 的闭线性包是几何预对偶 $cal(G)_v(U)$，普适映射 $Delta_v(x) = delta_x$ 全纯，且 $cal(H)_v(U, bb(C))$ 与 $cal(G)_v(U)^*$ 等距同构。

#theorem[Mujica 线性化定理][设 $U subset E$ 为开集，$F$ 为复 Banach 空间。则
$ cal(H)^infinity(U, F) tilde.eq cal(L)(cal(G)^infinity(U), F) $
等距同构，其中 $cal(G)^infinity(U)$ 是点值泛函在 $cal(H)^infinity(U, bb(C))$ 中张成的闭线性包，线性化 $T_f$ 满足 $T_f(delta_x) = f(x)$。若 $U$ 非空，则 $cal(G)^infinity(U)$ 的闭单位球包含于 $g_U(U)$ 的闭复平衡凸包。]
#proof[在点值泛函的线性张成上由 $delta_x |-> f(x)$ 定义 $T_f$，由普适映射的全纯性与范数估计得到 $norm(T_f) = norm(f)_infinity$，再连续延拓到闭包并验证满射。]
