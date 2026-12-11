== 积分方程的算子理论

设 $(X, mu)$、$(Y, nu)$ 为 $s$-有限测度空间，标量域为 $bb(R)$ 或 $bb(C)$。对平方可积核 $K in L^2(X times.o Y, mu times.o nu)$，令 $cal(T)_K : L^2(Y, nu) -> L^2(X, mu)$ 由 $ (cal(T)_K u)(x) = integral_Y K(x, y) u(y) dif nu(y) $ 给出。由 Cauchy–Schwarz 不等式，纤维积分几乎处处存在且 $norm(cal(T)_K) <= norm(K)_(L^2)$。定义伴随核 $K^dagger (y, x) = overline(K(x, y))$ 与复合核 $ (K_1 diamond K_2)(x, z) = integral_Y K_1(x, y) K_2(y, z) dif nu(y) $，则 $cal(T)_(K_1 diamond K_2) = cal(T)_(K_1) compose cal(T)_(K_2)$，$cal(T)_K^* = cal(T)_(K^dagger)$，核复合满足次乘性并对伴随呈反同态。

#theorem[Hilbert–Schmidt 范数与紧性][若 $L^2(Y, nu)$ 可分，则对任一 Hilbert 基 $b$ 有 $E_b (cal(T)_K) = norm(K)_(L^2)^2$，从而 $norm(cal(T)_K)_(upright("HS")) = norm(K)_(L^2)$；特别地 $cal(T)_K$ 是紧算子。]

#proof[对基向量展开并用 Parseval 恒等式，再由 Tonelli 定理交换积分与求和；有限 Hilbert–Schmidt 能量蕴含紧性。]

当 $abs(z) norm(K)_(L^2) < 1$ 时，预解核 $R_(K, z) = sum_(n = 0)^infinity z^n K^(diamond (n + 1))$ 在 $L^2(X times.o X)$ 中收敛，并满足 $R_(K, z) - K = z (K diamond R_(K, z))$ 及其右乘形式；此时 $u - z cal(T)_K u = f$ 的唯一解为 $u = f + z cal(T)_(R_(K, z)) f$。

核 $K(x, y) = sum_(i in iota) overline(psi_i (y)) phi_i (x)$ 只含有限项时，算子 $u mapsto sum_(i in iota) lr(chevron.l psi_i, u chevron.r) phi_i$ 的值域含于 $lr(\{phi_i\})$ 的线性张成，故为有限秩紧算子，其伴随由互换两族向量得到。记 $A_(i j) = lr(chevron.l psi_i, phi_j chevron.r)$。

#theorem[退化核的代数化][方程 $ (I - z cal(T)_K) u = f $ 可解，当且仅当有限方程组 $ (1 - z A) c = (lr(chevron.l psi_i, f chevron.r))_(i in iota) $ 可解，其解由 $u = f + z sum_i c_i phi_i$ 给出。齐次方程的解空间与矩阵 $1 - z A$ 的核线性同构，因而有限维，且与伴随方程的解空间维数相等；$I - z cal(T)_K$ 可逆当且仅当 $op("det")(1 - z A) != 0$。]

#proof[把解写成 $f$ 与 $phi_i$ 的线性组合之和，取关于 $psi_i$ 的矩即得有限方程组；反之由矩的相容性验证重构的向量满足原方程。]

在一般 Banach 空间 $E$ 上，若 $T$ 紧且 $I - T$ 为单射，则 Fredholm 择一性断言 $I - T$ 可逆。Brakhage–Atkinson 扰动定理指出，若 $R (I - X) = I$ 且 $norm(R) norm((X - X_n) X_n) < 1$，则 $I - X_n$ 可逆，并给出其逆的范数界与后验误差估计 $norm(u - w) <= norm((I - X_n)^(-1)) norm((X - X_n) u)$；阈值的严格性由 $C([0, 1])$ 上的秩一算子见证。若 $K_n P = K_n$，则 Nyström 方程与投影配置方程的解集由 $w mapsto P w$ 与 $v mapsto g + K_n v$ 互相对应；当 $K_n$ 只依赖节点值时，配置方程化为矩阵方程 $ (1 - A) c = (g(t_i))_i $。

核 $K$ 称为 $[a, b]$ 上的前向 Volterra 核，若几乎处处 $p < omega$ 时 $K(p, omega) = 0$。前向核对复合与迭代封闭，伴随核则把前向核变为后向核。

#theorem[Tricomi 拟幂零性][对前向 $L^2$ Volterra 核 $K$ 与任意 $n in bb(N)$，有 $norm(cal(T)_K^(n + 2)) <= norm(K)_(L^2)^(n + 2) / sqrt(n!)$。因此 $cal(T)_K$ 拟幂零，谱为 $lr(\{0\})$，对任意 $z$ 算子 $I - z cal(T)_K$ 可逆，第二类方程 $cal(T)_K f + f = g$ 的唯一解为交错 Neumann 级数 $f = sum_(m = 0)^infinity (-1)^m cal(T)_K^m g$。]

#proof[对迭代核在三角域上逐次积分，得到阶乘型的界；由此级数对一切 $z$ 收敛。]

经典 Volterra 算子 $V$ 是以 $lr(\{y <= x\})$ 的指示函数为核的 $L^2([0, 1])$ 积分算子，$norm(V) = 2 / pi$，$V$ 不正规而 $V + V^*$ 为常数核算子；其迭代核为 $frac((x - y)^n, n!) lr(\{y <= x\})$，故 $norm(V^n) <= 1 / n!$。在 $C([a, b])$ 上，弱奇异算子 $ (T phi)(t) = g(t) integral_a^t (t - s)^(-alpha) phi(s) dif s $（$0 <= alpha < 1$）由 Arzelà–Ascoli 定理为紧算子，有限个之和亦然；由子区间上的压缩论证，齐次方程只有零解，故由 Fredholm 择一性，非齐次方程对每个连续右端唯一可解。

半直线上的因果卷积 $ (f * g)(x) = integral_0^x f(y) g(x - y) dif y $ 满足交换律与结合律，并在 $L^1([0, infinity))$ 上有 $norm(f * g)_1 <= norm(f)_1 norm(g)_1$。若 $integral_0^infinity phi < 1$，则 Neumann 级数 $psi = sum_(n = 0)^infinity phi^{*(n + 1)}$ 属于 $L^1([0, infinity))$，满足 $psi = phi + psi * phi$，且在非负可积解中唯一；临界情形 $phi(x) = e^(-x)$ 则无这样的解。对局部有界非负可测的 $g, f$，$u = g + g * psi_f$ 是更新方程 $u = g + u * f$ 的唯一局部有界解。交错级数 $rho_f = sum_(n = 0)^infinity (-1)^n f^{*(n + 1)}$ 给出反卷积 $rho_f + rho_f * f = f$；若 $f$ 非负可积且 $rho_f$ 几乎处处非负，则 $rho_f$ 严格次临界，而 $f$ 恰为 $rho_f$ 的预解核。

函数与符号测度的因果卷积保持右连续性，并满足 Stieltjes 分部积分公式 $ (K * dif eta)(t) - K(0)(eta(t) - eta(0)) = (eta * dif K)(t) - eta(0)(K(t) - K(0)) $；符号测度卷积构成交换结合代数，全变差次乘。有限区间上的加权范数 $norm(f)_(beta, T) = sup_(t in [0, T]) e^(-beta t) abs(f(t))$ 满足 $norm(f * mu)_(beta, T) <= norm(f)_(beta, T) integral_([0, T]) e^(-beta s) dif abs(mu)(s)$，右端在 $abs(mu)(lr(\{0\})) = 0$ 时随 $beta -> infinity$ 趋于零，由此得到右连续轨道上的压缩不动点与符号测度预解式的存在唯一性。

核 $k$ 称为在 $[0, T]$ 上正型，若对 $[0, T]$ 上连续的 $psi$ 有 $0 <= integral_0^T psi(t) integral_0^t k(t - s) psi(s) dif s dif t$。正型核的锥对加法与非负数乘封闭，帐篷核 $k_a (t) = max(a - abs(t), 0)$、非负常数核、衰减指数核及其非负线性组合均为正型；Halanay 判据断言，若 $k$ 在 $(0, infinity)$ 上二阶连续可微且 $k >= 0$、$k' <= 0$、$k'' >= 0$，则 $k$ 正型，而负常数核不是。

最后，平移不变的上限 Volterra 变换 $u(x) mapsto u(x) - integral_x^s K(x - sigma) u(sigma) dif sigma - K(x - s) theta$ 与核为 $k$ 的变换互逆，当且仅当 $K - k = K * k$。线性核 $K(z) = overline(K) z$ 的逆核为 $k(z) = sqrt(overline(K)) sin(sqrt(overline(K)) z)$，由此得到 $C([0, s]) times bb(R)$ 上的线性同构及耦合 $H^1$ 能量的一致界。
