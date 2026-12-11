== 热半群乘子与高斯热核的估计

设 $(Y, rho, mu)$ 为度量测度空间，$B(x, r)$ 为以 $x$ 为心、$r$ 为半径的开球。齐次型空间上的热半群乘子理论所需的体积假设如下。

#definition[体积条件][
称 $mu$ 满足指标为 $(d, C_d)$ 的多项式体积倍增条件 (D)，若 $d > 0$、$C_d > 0$，且对任意 $x in Y$、$r > 0$ 与 $gamma >= 1$ 有
$ mu(B(x, gamma r)) <= C_d gamma^d mu(B(x, r)). $
若对每个球还有 $0 < mu(B(x, r)) < infinity$，则称球体积正有限。条件 (Y) 是指：对每个 $x in Y$，$r |-> mu(B(x, r))$ 是从 $(0, infinity)$ 到 $(0, infinity)$ 的双射。多项式倍增与闭球倍增条件可以互相转换；结合正有限球体积即得到闭球倍增的度量测度空间。
]

在 $L^2(mu)$ 上，热半群由 $bb(R)$ 上的投影值测度 $E$ 生成。称 $E$ 非负，若 $E((-infinity, 0)) = 0$。对 $op("Re") z >= 0$，符号 $lambda |-> op("exp")(-z lambda)$（在负半轴取零）是有界 Borel 可测函数，其谱积分定义热半群 $op("exp")(-z A)$，符号 $lambda |-> -lambda op("exp")(-z_0 lambda)$ 给出相应的导数。集中在一点 $a in bb(R)$ 的 Dirac 投影值测度是最基本的例子。欧氏直线上的标准高斯热核为 $(4 pi t)^(-1/2) op("exp")(-(x - y)^2 / (4 t))$。

#definition[高斯热核][
设 $P = (P_t)_(t > 0)$ 为实值核族。称 $P$ 满足上高斯界 (UG)，若存在 $C_2, c_2 > 0$，使对一切 $t > 0$ 与 $x, y in Y$ 有
$ abs(P_t(x, y)) <= C_2 mu(B(y, sqrt(t)))^(-1) op("exp")(- rho(x, y)^2 / (c_2 t)). $
下高斯界 (LG) 是将右端换成左端、要求 $P_t(x, y)$ 不小于它的同一形式的不等式。称 $P$ 满足 Chapman–Kolmogorov 恒等式，若对 $s, t > 0$ 有
$ P_(s + t)(x, y) = integral P_s(x, w) P_t(w, y) dif mu(w) $
对 $mu$-几乎处处的 $x$ 成立；逐点版本要求它对每个 $x, y$ 成立。核 $P$ 的正则化定义为
$ tilde(P)_t(x, y) = integral P_(t / 2)(x, w) P_(t / 2)(w, y) dif mu(w). $
]

记热核质量为 $m_t(x) = integral P_t(x, y) dif mu(y)$。在 (D) 与 (UG) 下，$m_t(x)$ 关于 $t$ 与 $x$ 一致有界；在 (LG) 与对称性下，它有一致正下界，并且 $m_t$ 关于 $x$ 可测。仅假设几乎处处的 Chapman–Kolmogorov 恒等式时，Fubini 论证给出逐点的传播恒等式：对有界可测函数 $v$、$s, t > 0$ 与每个 $x in Y$，
$ integral P_s(x, w) (integral P_t(w, y) v(y) dif mu(y)) dif mu(w) = integral P_(s + t)(x, y) v(y) dif mu(y). $
取 $v = 1$ 得到质量的逐点半群传播，并推出 $tilde(P)$ 逐点满足半群律、与 $P$ 几乎处处相等，且满足高斯常数为 $4 c_2$ 的上高斯界。

#theorem[热极大算子][
设 $mu$ 满足 (D)，$P$ 满足 (UG)，并令
$ cal(M)_P f (x) = op("sup")_(t > 0) abs(integral P_t(x, y) f(y) dif mu(y)). $
则存在只依赖 $d, C_d, C_2, c_2$ 的 $C > 0$，使 $cal(M)_P f (x) <= C cal(M) f (x)$ 逐点成立，$cal(M)$ 为中心 Hardy–Littlewood 极大函数。特别地，$cal(M)_P$ 在 $L^infinity$ 上有界，满足弱型 $(1, 1)$ 估计，并在 $1 < p <= infinity$ 时满足强型 $(p, p)$ 估计。
]
#proof[由 (UG)，对 $y$ 的积分按 $rho(x, y)$ 的二进环分解，每一环用倍增性估计后被中心极大函数控制，再对 $t$ 取上确界；强型估计由 $L^infinity$ 界、弱型 $(1, 1)$ 与插值得到。]

在算子层面，对称性与几乎处处的恒等式保证 $P_t f$ 逐点等于以 $tilde(P)_t$ 为核的积分，因而两个核给出同一个极大算子。若 $P$ 是 Markov 核，则 $tilde(P)$ 逐点仍是 Markov 核，$t |-> P_t f (x)$ 在 $(0, infinity)$ 上右连续，且对 $L^1$ 函数逐点成立半群律。

#theorem[多尺度振荡收缩][
设 $P$ 对称、联合可测，满足 (D)、(UG)、(LG) 与正有限球体积条件。则存在 $L >= 4$ 与 $rho in (0, 1)$，只依赖结构常数，使由 $P$ 传播的一对热解 $f, g$ 的比值在尺度 $L r$ 上的振荡不超过其在尺度 $r$ 上振荡的 $rho$ 倍，只要该比值被两个正数 $a_1 <= a_2$ 界住。由此存在 $gamma > 0$ 与 $C_0 > 0$，使振荡以 $C_0 (r / R)^gamma$ 衰减。
]
#proof[用上下高斯界比较不同尺度上热核的质量（Dobrushin 技巧），对比值作归纳即得二进尺度上的收缩；连续尺度的衰减由二进结论按标准方式内插得到。]

#theorem[有界正调和权][
在 (D)、(UG)、(LG)、对称性、联合可测性、几乎处处的 Chapman–Kolmogorov 恒等式与正有限球体积条件下，存在可测函数 $omega : Y -> bb(R)$ 及常数 $0 < c <= C$，使 $c <= omega (x) <= C$ 且
$ integral P_t(x, y) omega (y) dif mu(y) = omega (x) $
对一切 $t > 0$ 与 $x in Y$ 成立。这样的 $omega$ 在相差一个正数因子的意义下唯一；若两个这样的函数在某一点取值相同，则它们处处相等。此外，对任意有界可测的 $P$-调和函数 $v$，比值 $v / omega$ 是常数。
]
#proof[质量比 $t |-> m_t(x) / m_t(x_0)$ 当 $t -> infinity$ 时是 Cauchy 列，其极限给出满足 $omega(x_0) = 1$ 的调和权，无需可分性或紧性；唯一性与刚性由一致正下界与调和性推出。]

令 $dif tilde(mu) = omega^2 dif mu$，并定义 $hat(P)_t(x, y) = P_t(x, y) / (omega (x) omega (y))$，则得到 Doob 变换下的 Markov 核。在这些假设下，正则化核满足加权 Hölder 正则性：存在只依赖结构常数的 $gamma in (0, 1)$ 与 $C > 0$，使当 $rho(y, z) <= sqrt(t)$ 时，$y |-> tilde(P)_t(x, y) / omega (y)$ 是 $gamma$-Hölder 的，其 Hölder 常数由 $C$ 统一控制。对 $P$ 本身，相应的逐点结论需要逐点 Chapman–Kolmogorov 恒等式，否则只有几乎处处的版本与 $L^1$ 型 Hölder 估计；欧氏直线上在原点处作单点扰动的热核说明这一点。

#theorem[大极大算子与 Whitney 分解][
设 $mu$ 满足 (D) 与正有限球体积条件。对 $0 < alpha <= 1$，归一化 $alpha$-Hölder 检验函数是支集在 $B(z, r)$ 内、以 $mu(B(z, r))^(-1)$ 为界并满足相应 Hölder 条件的连续函数。定义非中心大极大函数
$ cal(G)_alpha g (x) = op("sup")_(x in B(z, r)) op("sup")_phi abs(integral phi (y) g(y) dif mu(y)), $
其中上确界取遍含 $x$ 的球与所有归一化检验函数 $phi$。则 $cal(G)_alpha g$ 的严格超水平集是开集，因而它是 Borel 可测的；并且对 Borel 正则空间上的 $g in L^1(mu)$，有 $abs(g(x)) <= C cal(G)_alpha g (x)$ 对 $mu$-几乎处处的 $x$ 成立，常数 $C$ 只依赖 $d$ 与 $C_d$。此外，任意非空真开集 $Omega$ 都有 Whitney 覆盖以及从属于它的 Lipschitz 单位分解，其膨胀球的重叠数一致有界。
]
#proof[检验函数的连续性给出超水平集的开性；可数极大分离网与指数大于 $d$ 的二进环尾积分估计结合几乎处处的 Lebesgue 点性质给出所述控制，Whitney 覆盖则由分离网按到边界的距离分层得到。]

对嵌套开集 $Omega' subset.eq Omega$，相交的膨胀球满足 $r'_j <= 2 r_i$ 且小者含于 $B(z_i, 15 r_i)$，乘积 $phi'_j phi_i$ 有统一的 Lipschitz 估计，而每个 $j$ 至多与 $ceil(C_d 76^d)$ 个 $i$ 相交。支集在球内的 Lipschitz 函数经重整化即给出归一化检验函数。
