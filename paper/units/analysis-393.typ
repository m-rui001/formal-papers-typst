== 一阶 Sobolev 空间的对偶、偶实 Bessel 位势空间与微分形式

设 $E$ 为有限维实内积空间，$Omega subset.eq E$ 为开集，$mu$ 为 $E$ 上的 Haar 测度。对 $1 <= p < infinity$，以 $W^(1,p)(Omega, mu)$ 记 $L^p(Omega, mu)$ 中具有 $L^p$ 弱梯度的函数所成的空间，以 $W_0^(1,p)(Omega, mu)$ 记其中由 $C_c^infinity(Omega)$ 生成的闭子空间。把函数与其弱梯度并成一个取值于 $bb(R) times E$ 的 $1$-jet，得到线性等距嵌入 $J_p : W^(1,p)(Omega, mu) arrow.r.hook L^p(Omega, mu; bb(R) times E)$，其中 $bb(R) times E$ 取欧氏范数；限制在 $W_0^(1,p)$ 上的弱梯度投影是连续线性的。

#definition[散度型配对][
设 $q$ 为 $p$ 的共轭指数，$f_0 in L^q(Omega, mu)$，$F in L^q(Omega, mu; E)$。定义
$ cal(P)_(p,q)(f_0, F)(v) = integral_Omega f_0 v dif mu - integral_Omega lr(chevron.l F, nabla v chevron.r) dif mu $。
它把 $(f_0, F)$ 映为 $W_0^(1,p)(Omega, mu)$ 上的连续线性泛函，并满足
$ norm(cal(P)_(p,q)(f_0, F)) <= norm((f_0, F))_(L^q(Omega, mu; bb(R) times E)) $。
]

#theorem[一致凸性、自反性与可分性][
当 $1 < p < infinity$ 时，$W^(1,p)(Omega, mu)$ 与齐次梯度空间 $D_0^(1,p)(Omega, nu)$ 一致凸，因而自反；范数有界集弱紧，范数有界序列有弱收敛子列。当 $1 <= p < infinity$ 时两者均可分。
]
#proof[这些空间等距嵌入一致凸的 Bochner–Lebesgue 空间，或成为其闭子空间，故继承一致凸性；Milman–Pettis 定理给出自反性，可分性则由可分的 $L^p$ 空间得到。]

#theorem[散度表示定理][
设 $1 < p < infinity$，$Omega$ 为任意开集。则每个 $T in (W_0^(1,p)(Omega, mu))^*$ 都可写成 $T = cal(P)_(p,q)(f_0, F)$，其中 $(f_0, F) in L^q(Omega, mu) times L^q(Omega, mu; E)$，且 $norm(T)$ 等于 $(f_0, F)$ 在 $L^q(Omega, mu; bb(R) times E)$ 中的范数。若 $mu(Omega) < infinity$，则 $p = 1$、$q = infinity$ 时同样成立。
]
#proof[沿 $1$-jet 等距嵌入作保范的 Hahn–Banach 延拓，再用有限维 Hilbert 纤维上 Bochner $L^p$ 空间的对偶性。]

若 $W_0^(1,p)(Omega, mu)$ 满足 Poincaré 不等式 $norm(v)_(L^p) <= P norm(nabla v)_(L^p)$，则表示中可取 $f_0 = 0$；当 $Omega subset.eq bb(R)^(d+1)$ 含于板状区域时亦然。表示并不唯一：对 $psi in C_c^infinity(Omega)$ 与 $e in E$，对 $(partial_e psi, psi e)$ 属于 $cal(P)_(p,q)$ 的核。

#corollary[Helmholtz 与 Dirichlet 表示][
在 $H_0^1(Omega, mu) = W_0^(1,2)(Omega, mu)$ 上，双线性型
$ lr(chevron.l cal(L)_1 u, v chevron.r) = integral_Omega u v dif mu + integral_Omega lr(chevron.l nabla u, nabla v chevron.r) dif mu $
给出等距同构 $cal(L)_1 : H_0^1(Omega, mu) arrow.l.r.double (H_0^1(Omega, mu))^*$，代表 $-Delta + 1$。若 $Omega subset.eq bb(R)^(d+1)$ 含于板状区域 $lr(\{ x | a <= x_i <= b \})$，则由强制性
$ (1 + op("max")(b - a, 0)^2)^(-1) norm(u)_(H^1(Omega))^2 <= integral_Omega norm(nabla u)^2 dif x $
与 Lax–Milgram 定理，得到 Dirichlet Laplace 算子的连续线性同构 $cal(L)_0 : H_0^1(Omega) arrow.l.r.double (H_0^1(Omega))^*$。
]

以 $H^s(bb(R))$ 记实直线上的 Bessel 位势空间，加权 Fourier 变换给出复线性等距 $H^s(bb(R)) arrow.l.r.double L^2(bb(R); bb(C))$。加权 Fourier 变换几乎处处为实值且为偶函数的分布构成实闭子空间 $H_e^s(bb(R))$，称为偶实 Bessel 位势空间。由 $xi mapsto (op("Re") hat(u)(xi) + op("Re") hat(u)(-xi)) / 2$ 给出的正交投影 $P_e : H^s(bb(R)) -> H_e^s(bb(R))$ 的算子范数恰为 $1$。当 $s >= 0$ 时，$u in H^s(bb(R))$ 属于 $H_e^s(bb(R))$ 当且仅当它的 $L^2$ 代表几乎处处为实值偶函数。偶实 Schwartz 函数在 $H_e^s(bb(R))$ 中稠密，且对 $s_1 <= s_2$，嵌入 $H_e^(s_2)(bb(R)) arrow.r.hook H_e^(s_1)(bb(R))$ 的值域稠密。当 $s > 1/2$ 时，$H_e^s(bb(R))$ 连续嵌入 $C_0(bb(R), bb(R))$，其连续代表为偶函数并在无穷远处消失；当 $s > 1/2 + k$ 时该代表属于 $C^k$。

空间伸缩 $S_epsilon : phi(x) mapsto phi(epsilon x)$（$epsilon != 0$）给出 $H_e^s(bb(R))$ 的拓扑线性自同构。若符号 $m$ 为偶实函数且 $(1 + xi^2)^(-r/2) m(xi) in L^infinity(bb(R))$，则 Fourier 乘子 $m(D) : H_e^s(bb(R)) -> H_e^(s-r)(bb(R))$ 连续，范数不超过 $norm((1 + xi^2)^(-r/2) m(xi))_(L^infinity)$，且乘子的复合对应符号相乘。取符号 $(1 + 4 pi^2 xi^2)^(r/2)$，得到 Bessel 位势同构 $J^r : H_e^s(bb(R)) arrow.l.r.double H_e^(s-r)(bb(R))$，满足 $J^2 = 1 - partial_x^2$。又若 $r < s$，则乘以偶实 Schwartz 函数后再作包含 $H_e^s(bb(R)) arrow.r.hook H_e^r(bb(R))$ 是紧算子。在条件 $r <= a$、$r <= b$、$0 <= a + b$ 与 $1/2 < a + b - r$ 下，存在连续双线性乘积 $H_e^a(bb(R)) times H_e^b(bb(R)) -> H_e^r(bb(R))$，在偶实 Schwartz 函数上与逐点乘积一致，并满足相应的范数估计；它与伸缩及降低目标正则性相容。特别地，$s > 1/2$ 时 $H_e^s(bb(R))$ 成为交换 Banach 代数，其到 $C_0(bb(R), bb(R))$ 的嵌入保持乘法。

#theorem[KdV 孤波线性化算子的可逆性][
设 $q(x) = op("sech")^2 (x/2)$，$sigma_gamma = (3 / (2 gamma)) q$（$gamma != 0$），则 $sigma_gamma - sigma_gamma'' = gamma sigma_gamma^2$。对每个实数 $s$，$H_e^s(bb(R))$ 上的算子 $cal(L)_s = "id" - 3 J^(-2)(q dot.c)$ 是 Fredholm 算子，指标为 $0$ 且为单射，因而是拓扑线性自同构。
]
#proof[乘以 $3q$ 是从 $H_e^s(bb(R))$ 到 $H_e^(s-2)(bb(R))$ 的紧算子，故 $cal(L)_s$ 为 Fredholm 算子；配合指标为零与单射性即得可逆性。]

限制到偶函数是本质的：在整个 $H^s(bb(R))$ 上，奇函数 $-q'$ 属于相应线性化算子的核，故该算子不是单射。

设 $E$ 为 $n$ 维实内积空间。$k$-形式 $alpha$ 的逐点 Gram 范数在标准正交基下等于 $sqrt(sum_s alpha(b_(s_1), dots, b_(s_k))^2)$，求和取遍严格递增的 $k$-元组。内乘 $iota_u$ 是由内积泛函生成的 Koszul 微分，并满足正交分解恒等式 $norm(iota_u x)^2 + norm(u and x)^2 = norm(u)^2 norm(x)^2$，特别地 $norm(iota_u x) <= norm(u) norm(x)$。对开集 $U$，以 $L^p(U; and^k E)$ 记 $p$-可积的 $k$-形式；若 $omega$ 与 $eta$ 局部可积且与光滑紧支形式的配对恒等式成立，则称 $d omega = eta$ 在分布意义下成立。由此定义图范数 $norm(omega)_(W^(d,p)) = norm(omega)_(L^p) + norm(d omega)_(L^p)$ 以及闭形式与恰当形式构成的子空间；恰当形式必闭，且 $d(d theta) = 0$。借助 Borel 标准正交标架，这一理论搬到定向 Riemann 流形上。取径向光滑函数 $rho$，支于闭单位球且积分为 $1$，令 $rho_epsilon(x) = epsilon^(-n) rho(x / epsilon)$，并记 $J_epsilon omega$ 为 $omega$ 与 $rho_epsilon$ 的卷积。则 $J_epsilon omega$ 光滑，且与分布外微分交换：$d(J_epsilon omega) = J_epsilon(d omega)$；卷积在 $L^p$ 上收缩并在 $p < infinity$ 时逼近原函数，且保持 Lipschitz 常数。弱奇异核 $norm(x)^(1-n)$ 在球上可积，并满足 $integral_(norm(x) < r) norm(x)^(1-n) dif x = r dot.c 2 pi^(n/2) / Gamma(n/2)$。

最后，设 $H$ 为 Hilbert 空间，$(a, b)$ 为有界开区间。$v in L^2((a, b); H)$ 属于 $H^(1/2)(a, b; H)$ 是指 Slobodeckij 能量
$ E_(a,b)(v) = integral_a^b integral_a^b norm(v(t) - v(s))^2 / (t - s)^2 dif s dif t $
有限；左端 Hardy 能量为 $integral_a^b norm(v(t))^2 / (t - a) dif t$，两者之和给出 $H_(0,)^(1/2)(a, b; H)$ 的能量，右端版本由时间反演 $t mapsto a + b - t$ 得到。

#theorem[零延拓的精确恒等式][
设 $a < b$，$v$ 在 $(a, b)$ 上强可测，$E_a^- v$ 为 $v$ 在 $a$ 左侧取零的延拓。则
$ E_(-infinity, b)(E_a^- v) = E_(a, b)(v) + 2 integral_a^b norm(v(t))^2 / (t - a) dif t $，
即半直线上的 Slobodeckij 能量恰为区间上的 Slobodeckij 能量与两倍左端 Hardy 能量之和。
]
