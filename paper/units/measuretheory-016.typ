== 积分不等式、集值积分与子列收敛

设 $(Omega, mu)$ 为测度空间。对共轭指数 $1 < p, q < infinity$，$1/p + 1/q = 1$，实值 Hölder 不等式为
$ integral abs(f g) dif mu <= (integral abs(f)^p dif mu)^(1/p) (integral abs(g)^q dif mu)^(1/q) $。
记 $u = abs(f)^(p/2) / norm(f)_p^(p/2)$，$v = abs(g)^(q/2) / norm(g)_q^(q/2)$，则 Hölder 比值与归一化密度之间的 $L^2$ 距离有双侧定量控制。

#theorem[Hölder 不等式的等号与稳定性][设 $f in L^p(mu)$，$g in L^q(mu)$，且二者范数均为正。Hölder 不等式取等号，当且仅当存在不同时为零的常数 $A, B$，使 $A abs(f)^p = B abs(g)^q$ 几乎处处成立。又存在只依赖 $p, q$ 的常数 $0 < c <= C$，使
$ c integral (u - v)^2 dif mu <= 1 - integral abs(f g) dif mu / (norm(f)_p norm(g)_q) <= C integral (u - v)^2 dif mu $，
并且
$ integral abs( abs(f)^p / norm(f)_p^p - abs(g)^q / norm(g)_q^q ) dif mu <= 2 sqrt(max(p, q) (1 - integral abs(f g) dif mu / (norm(f)_p norm(g)_q))) $。]

#proof[把 Hölder 不等式写成 $L^2$ 中的 Cauchy–Schwarz 不等式，再对标量 Young 不等式的余项作双侧估计
$ min(alpha, 1 - alpha) (s - t)^2 <= alpha s^2 + (1 - alpha) t^2 - s^(2 alpha) t^(2(1 - alpha)) <= max(alpha, 1 - alpha) (s - t)^2 $，
逐点积分即得。]

指数为负时不等式反向。函数 $t mapsto t^(-gamma)$ 在 $(0, infinity)$ 上凸，由此得到负指数的 Minkowski 型不等式。

#theorem[反向 Minkowski 不等式][设 $gamma > 0$，$f, g$ 为非负可测函数，则
$ (integral f^(-gamma) dif mu)^(-1/gamma) + (integral g^(-gamma) dif mu)^(-1/gamma) <= (integral (f + g)^(-gamma) dif mu)^(-1/gamma) $。
当 $g = c f$（$c > 0$）时等号成立；Bochner 积分与有限和的形式相同。]

对 $(0, kappa]$ 上非负单调递减的 $h$，Hardy 平均算子定义为 $H h (t) = t^(-1) integral_0^t h(s) dif s$。单调性给出 $h(t) <= H h (t)$，而 $H h$ 仍单调递减。

#theorem[Hardy 平均不等式][设 $1 < p$，$0 < kappa$，$h$ 在 $(0, kappa]$ 上非负、单调递减且 $h in L^p((0, kappa])$。则 $H h in L^p((0, kappa])$，且
$ integral_0^kappa (H h)^p dif t <= (p / (p - 1))^p integral_0^kappa h(t)^p dif t $，
若 $h$ 不几乎处处为常数则严格不等。Melas 的 $(p, beta)$ 精细化在幂函数 $t mapsto c t^(-1 + 1/epsilon)$、$beta = epsilon - 1$ 时取等。]

#proof[由 $H h$ 的单调性作层蛋糕分解，并在超水平集上作停时估计；幂函数是 $H$ 的特征函数，从而给出等号情形。]

集值映射的积分把函数积分推广为集合。逐点包含保持可积选择，Aumann 积分对集合包含单调，并满足 Minkowski 型超可加性与非零数乘的齐次性。

#definition[Aumann 积分][设 $E$ 为实赋范空间，$F : Omega -> cal(P)(E)$ 为集值映射。Bochner 可积函数 $f : Omega -> E$ 称为 $F$ 的可积选择，若对每个 $omega$ 有 $f(omega) in F(omega)$。所有可积选择的积分所成的集合称为 $F$ 的 Aumann 积分，记作 $integral_Omega F dif mu$。]

#theorem[Aumann 积分的凸性与紧性][设 $E$ 为有限维实赋范空间。若几乎处处 $F(omega)$ 为凸集，则 $integral_Omega F dif mu$ 为凸集。若 $(Omega, mu)$ 为有限测度空间，$F$ 取紧值、可测且可积有界，则 Aumann 积分非空且紧；若测度无原子，则它进一步是凸集，并且等于各纤维取凸包后所得集值映射的 Aumann 积分。]

#proof[紧性来自可积有界集值映射的可测选择表示与 $L^1$ 中的一致可积性；凸性则归结为有限维空间上的 Lyapunov 分割定理。]

在 $[0, 1]$ 上取 Lebesgue 测度，有 $integral_0^1 lr(\{ 0, 1 \}) dif t = [0, 1]$；而对 Dirac 测度 $delta_0$，
$ integral lr(\{ 0, 1 \}) dif delta_0 = lr(\{ 0, 1 \}) $ 不是凸集，说明无原子条件不可省。

#theorem[Komlós 子列定理][设 $(Omega, mu)$ 为有限测度空间，$(f_n)$ 为 $L^1(mu)$ 有界的可积函数列。则存在严格递增的子列指标 $phi$ 与可积函数 $f$，使算术平均 $n^(-1) sum_(k <= n) f_(phi(k))$ 几乎处处收敛于 $f$；对任何进一步的子列同样成立。]

#proof[先作对称截断使各层属于 $L^2$，用有限可测划分的递增滤子逼近并作对角抽取，再结合 Doob 的 $L^2$ 极大不等式与 Kronecker 引理。$L^2$ 有界列的情形直接来自 Hilbert 空间中范数有界列的弱收敛子列。]

球面上的积分常通过正交切片化为一维积分。设 $n >= 2$，$x$ 为单位向量，则内积 $y mapsto lr(chevron.l x, y chevron.r)$ 把球面测度推前为 $[-1, 1]$ 上密度正比于 $(1 - t^2)^((n - 3)/2)$ 的测度，因而对 Borel 可测的 $phi$ 有
$ integral_(S^(n - 1)) phi(lr(chevron.l x, y chevron.r)) dif sigma(y) = abs(S^(n - 2)) integral_(-1)^1 phi(t) (1 - t^2)^((n - 3)/2) dif t $，
且两端可积性等价；角向积分经代换 $t = sin phi$ 归结为 Euler 的 Beta–Gamma 恒等式
$ integral_0^1 t^(a - 1) (1 - t)^(b - 1) dif t = Gamma(a) Gamma(b) / Gamma(a + b) $，其中 $a, b > 0$。

同一加权思想也支配奇异积分的估计。设 $E$ 为 $N$ 维实赋范空间，$nu$ 为 Haar 测度，$0 <= mu < N$。在 $E times E$ 上以 $norm(x - y)^(-mu)$ 加权得到乘积 Hilbert 空间 $L^2_mu(E times E)$，乘以 $norm(x - y)^(-mu/2)$ 给出它与 $L^2(nu times nu)$ 的线性等距同构。于是对 $rho in L^2_mu(E times E)$ 与 $psi, phi in L^(4N/(2N - mu))(nu)$，双线性交换配对
$ integral.double rho(x, y) psi(x) phi(y) norm(x - y)^(-mu) dif nu(x) dif nu(y) $
恰为 $rho$ 与秩一核 $psi times.o phi$ 的 Hilbert 内积，从而被
$ norm(rho)_(L^2_mu) norm(psi times.o phi)_(L^2_mu) <= C norm(rho)_(L^2_mu) norm(psi)_(L^(4N/(2N - mu))) norm(phi)_(L^(4N/(2N - mu))) $
控制；$mu = 0$ 时常数可取为一。整格 $bb(Z)^N$ 上以欧氏距离为核的离散和满足同样的 Hardy–Littlewood–Sobolev 型不等式。

在 $L^1$ 收敛问题上，Vitali 定理表明：有限测度空间上一致可积且几乎处处收敛的函数列必在 $L^1$ 中收敛，而正部的一致可积性可由指数矩 $integral exp(max(f_i, 0)) dif mu$ 的一致有界保证。反向地，在半直线 $[a, infinity)$ 上单调递减且广义积分收敛的函数 $f$ 必满足 $lim_(x -> infinity) x f(x) = 0$。重排方面，把集合 $Omega$ 换成同体积的中心球不增大加权 $L^2$ 泛函 $phi(Omega) = integral_Omega g(x)^2 dif x$（$g$ 为正齐次径向权），严格不等在两者相差正测度时成立。

其他表示与收敛问题也遵循同一思路：局部紧 Hausdorff 空间上，适应子空间 $E subset C(X, bb(R))$ 上的正线性泛函必由正则 Borel 测度表示；有界区间上核 $1/(x-a)$ 的 Cauchy 主值，在 $(f(x) - f(a))/(x-a)$ 可积时存在，并可写成 $f(a) log((B - a)/(a - A))$ 与一个 Lebesgue 积分之和；一维绝对连续性则由连续性、有界变差与 Luzin 条件 $(N)$ 共同刻画。
