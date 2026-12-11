== 频率投影、多线性权与单侧极大算子

设 $E = bb(R)^d$。对 $a in E$ 与 $r > 0$，记 $Q(a,r) = lr(\{ xi in E | forall i, abs(xi_i - a_i) <= r \})$，其示性函数给出 $L^2(E)$ 上的尖锐频率投影。取与 $Q(a,r)$ 相适应的 Schwartz 型光滑凸起函数，经可逆仿射拉回 $xi |-> A_i xi + b_i$ 得到光滑乘子族。若这些乘子的支集具有一致有界重叠，则它们满足向量值估计，其 $L^infinity$ 端点亦成立。

#theorem[向量值立方体频率投影][设 $2 <= p < infinity$，$r > 0$，$Q_1, dots, Q_N$ 为内部两两不交的等边长闭立方体，$P_i$ 为相应的尖锐频率投影。则存在只依赖 $d$ 与 $p$ 的常数 $C$，使得对一切 $f in L^p(E)$ 有 $ norm(lr(( sum_(i=1)^N norm(P_i f)_p^p )^(1/p)))_p <= C norm(f)_p $。]

#proof[在 $p = 2$ 时由 Plancherel 定理得到正交性，在 $p = infinity$ 时由 Young 卷积不等式得到一致界，再经 Riesz–Thorin 插值推广到 $2 <= p < infinity$；单个立方体的界与中心和边长无关，故常数对 $r$ 与 $N$ 一致。]

设 $2 <= k <= d$。向量组 $v_0, dots, v_(k-1)$ 的 Gram 行列式的平方根称为它的 $k$ 维体积。若 $k$ 个单位向量的 $k$ 维体积不小于 $sigma > 0$，则存在可逆线性映射把它们分别送到标准基向量。于是轴对齐情形由 $k$-线性 Loomis–Whitney 不等式给出。

#theorem[$sigma$-横截 $k$-线性 Kakeya 不等式][设 $S >= 1$，$cal(T)$ 为半径 $S$ 的球内的一族单位半径管，若其中任意 $k$ 条管的方向所张成的 $k$ 维体积不小于 $sigma$，则存在只依赖 $d$ 与 $k$ 的 $kappa > 0$，使该管族的 $k$ 重线性重叠量被 $C sigma^(-kappa) S^(epsilon.alt)$ 控制。对半径 $r$ 的管，在半径 $r S$ 的球内经缩放得到同样的结论。]

#proof[先由线性映射延拓引理化归到方向接近坐标轴的情形，再用轴对齐的 Loomis–Whitney 不等式处理，最后按 $L$-立方体尺度归纳；每一步只损失多项式因子 $sigma^(-kappa)$。]

对 $a in E$ 与 $h > 0$，记后向单侧立方体 $Q^-(a,h) = product_j [a_j - h, a_j]$ 与前向单侧立方体 $Q^+(a,h) = product_j [a_j, a_j + h]$。二者紧且 Borel 可测，体积为 $h^d$，并关于边长单调。前向单侧极大算子为 $ M^+ f(x) = sup_(h > 0) h^(-d) integral_(Q^+(x,h)) norm(f(y)) dif y $，其尺度截断版本只对 $h <= R$ 取上确界；该算子具有正齐次性、次可加性与平移协变性，并可只在有理尺度上取上确界。给定 $1 < p$ 与权 $w, v$，令 $sigma = v^(-1/(p-1))$，单侧双权特征量为
$ [w, v]^+ = sup_(a in E, h > 0) frac(integral_(Q^-(a,h)) w(y) dif y thin lr(( integral_(Q^+(a,h)) sigma(y) dif y )^(p-1)), h^(d p)) $。
$M^+$ 从加权 $L^p(v)$ 到弱 $L^p(w)$ 的弱型算子范数由相应范数比刻画。在格点 $bb(Z)^d$ 上以盒 $product_j [n_j, n_j + r - 1]$ 取代立方体，得到离散算子与离散特征量；柱面张量延拓保持连续情形的特征量不变，并把无界性从低维传递到高维。

#theorem[离散双权条件的必要性][设 $1 < p$，$w, v$ 为 $bb(Z)^d$ 上的权且处处 $0 < v(n) < infinity$。若离散单侧极大算子从 $L^p(v)$ 到弱 $L^p(w)$ 的算子范数不超过 $C$，则 $[w, v]^+ <= 2^(d p) C^p$。当 $d = 1$ 时可改进为 $(2C)^p$，而因子 $2^p$ 在每个 $d >= 2$ 中都不能保持。]

#proof[把弱型估计用于有限支撑的检验函数，再对锚点与尺度取上确界；高维反例表明一维的改进依赖于单个坐标的序结构。]

圆周上的逐点主值 Hilbert 变换定义为 $ H f(u) = lim_(eta -> 0^+) frac(1, 2 pi) integral_(eta < abs(t) < pi) f(u + t) op("cot")(t/2) dif t $。该主值若存在则唯一，对线性组合与 $2 pi$-周期延拓相容，并把偶函数变为奇函数；在 $f$ 可微的每一点主值都存在。借助核 $frac(1,2) op("cot")(z/2) - 1/z$ 的光滑性及其 Mittag–Leffler 部分分式展开，周期主值可分解为实直线上的 Cauchy 主值与一个 $C^infinity$ 修正项。实直线上，对 $0 < nu < 1$ 有主值 $integral_0^infinity frac(t^(nu-1), t-1) dif t = - pi op("cot")(pi nu)$，故 $abs(y)^(nu-1)$ 的 Hilbert 变换为 $-pi op("cot")(pi nu / 2) abs(u)^(nu-1) op("sgn")(u)$，奇核 $abs(y)^(nu-1) op("sgn")(y)$ 的变换为 $pi op("tan")(pi nu / 2) abs(u)^(nu-1)$。保奇偶的 $2 pi$-周期延拓把这些核搬到圆周上：存在 $C^infinity((-pi, pi))$ 中的奇函数 $R_nu$，使周期主值等于 $-op("cot")(pi nu / 2) abs(u)^(nu-1) op("sgn")(u) + R_nu(u)$；对 $abs(y)^(alpha-1) op("sgn")(y)$（$0 < alpha < 3$，$alpha != 1$）有类似的偶余项分解，其首项为 $op("tan")(pi alpha / 2) abs(u)^(alpha-1)$，符号函数与绝对值函数给出 $alpha = 1$ 的对数情形。周期 Dirichlet–Neumann 算子为 $K_infinity f = -H(f')$，它在 Fourier 模上作用为乘子 $abs(n)$，例如 $K_infinity (cos(n dot.c))(theta) = n cos(n theta)$。称 $R$ 在原点具有锥法向阶 $alpha$，若它在某个去心邻域上属于 $C^2$，且 $R(u) = o(abs(u)^alpha)$，$R'(u) = o(abs(u)^(alpha-1))$，$R''(u) = o(abs(u)^(alpha-2))$；此类条件对线性组合、取负、反射以及乘以 $abs(u)^beta$ 封闭。

#theorem[锥法向余项的渐近][设 $R$ 为 $2 pi$-周期函数，其导数在 $(-pi, pi)$ 上可积，并在原点具有锥法向阶 $alpha$。若 $1 < alpha < 3$，则 $K_infinity R$ 在原点及某个去心邻域上存在，且 $K_infinity R(u) - K_infinity R(0) = o(abs(u)^(alpha-1))$；若 $0 < alpha < 1$，则 $K_infinity R(u) = o(abs(u)^(alpha-1))$；临界指数 $alpha = 1$ 有相应的对数型估计。]

#proof[把 $K_infinity R$ 写成截断主值积分，用对称二阶差分消去奇性，再以锥法向条件控制被积函数；偶余项情形由 $K_infinity R(-u) = K_infinity R(u)$ 化简。]

#definition[多线性 Muckenhoupt 权][设 $m >= 1$，指数组满足 $0 < q_j < p_j$ 且 $r = lr(( sum_j p_j^(-1) )^(-1)) < r_"max"$。令 $theta = lr(( sum_j q_j^(-1) - r_"max"^(-1) )^(-1))$，$alpha_0 = theta (r^(-1) - r_"max"^(-1))$，$alpha_j = theta (q_j^(-1) - p_j^(-1))$。对权向量 $w = (w_1, dots, w_m)$，诱导权为 $v = lr(( product_j w_j^(1/p_j) )^r)$，对偶权为 $sigma_0 = v^(r_"max" / (r_"max" - r))$ 与 $sigma_j = w_j^(-q_j/(p_j - q_j))$。在伪度量测度空间 $(X, mu)$ 上，多线性特征量定义为 $ [w] = sup_(x, rho > 0) op("avg")_(B(x,rho)) sigma_0^(1/r - 1/r_"max") product_j op("avg")_(B(x,rho)) sigma_j^(1/q_j - 1/p_j) $；若各 $w_j$ 几乎处处正且有限、特征量有限，则称 $w$ 属于多线性 Muckenhoupt 类。]

对偶权满足逐点恒等式 $sigma_0^(alpha_0) product_j sigma_j^(alpha_j) = 1$，且分别属于标量权类 $A_(1/alpha_0)(mu)$ 与 $A_(1/alpha_j)(mu)$；正的有限常值权向量恒属于该类。

#theorem[多线性外推与稀疏控制][若 $p_j <= p'_j$ 且带单调界 $Phi$ 的加权多线性估计对指数组 $(p', q, r_"max")$ 成立，则它对 $(p, q, r_"max")$ 成立，并具有显式的单调界 $Psi$。在实直线上，对 $eta$-稀疏的有界区间族 $cal(S)$ 与相应的 $q$-稀疏形式，若 $w$ 属于多线性 Muckenhoupt 类，则对 $1 < r < q'$ 有加权稀疏形式估计，并由对偶推出 $norm(F)_(L^r(v)) <= C product_j norm(f_j)_(L^(p_j)(w_j))$；结论可延拓到 $r <= 1$ 的准 Banach 范围，取单位权即得无权结论。]

#proof[外推逐坐标提升指数并用权类的单调性控制特征量；稀疏估计中用广义 Hölder 不等式与权条件控制每个区间上的平均，再由稀疏子集的互斥性求和。]
