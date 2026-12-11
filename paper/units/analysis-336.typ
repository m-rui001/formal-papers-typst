== 平面各向同性弹性：散射理论的分析基础

设 $M_2(bb(C))$ 为 $2 times 2$ 复矩阵所成的空间。对 $G in M_2(bb(C))$，记对称部分 $op("sym")(G) = frac(1, 2)(G + G^T)$、无迹部分 $op("dev")(G) = G - frac(1, 2) op("tr")(G) I_2$、Frobenius Hermitian 内积 $chevron.l A, B chevron.r_F = sum_(i, j) overline(A_(i j)) B_(i j)$ 及其平方范数。对位移场 $u : bb(R)^2 -> bb(C)^2$，记梯度矩阵 $(D u)_(i j) = partial_j u_i$、线性化应变 $epsilon(u) = op("sym")(D u)$、散度 $op("div")(u)$、标量旋度 $op("curl")_2 (u) = partial_0 u_1 - partial_1 u_0$、逐分量 Laplacian $Delta u$，以及旋转梯度 $nabla^perp psi = (partial_1 psi, - partial_0 psi)$。

#definition[本构算子、应变能与弹性算子][
设 $lambda, mu in bb(R)$。平面各向同性 Hooke 本构算子为
$ cal(C)_(lambda, mu)(E) = lambda op("tr")(E) I_2 + 2 mu op("sym")(E) $，
面积压缩模量与纵波模量分别为 $kappa_2 = lambda + mu$、$M_p = lambda + 2 mu$。应变能密度为
$ W_(lambda, mu)(E) = op("Re") chevron.l op("sym")(E), cal(C)_(lambda, mu)(op("sym")(E)) chevron.r_F $。
Cauchy 应力为 $sigma_(lambda, mu)(u) = cal(C)_(lambda, mu)(D u)$，余法向面力为 $T_(lambda, mu)(u, nu) = sigma_(lambda, mu)(u) nu$。Lamé–Navier 算子与时谐 Kupradze–Navier 算子分别为
$ cal(L)_(lambda, mu)(u) = mu Delta u + (lambda + mu) nabla op("div")(u), quad cal(K)_(lambda, mu, rho, omega)(u) = cal(L)_(lambda, mu)(u) + rho omega^2 u $。
]

对 $C^2$ 位移场，应力的逐行散度恒等于 $cal(L)_(lambda, mu)(u)$，而 Hodge–Laplace 恒等式 $Delta v = nabla op("div")(v) - nabla^perp op("curl")_2 (v)$ 给出另一种分解。称参数满足能量强制性条件，若 $mu > 0$ 且 $lambda + mu > 0$；称满足强椭圆条件，若 $mu > 0$ 且 $lambda + 2 mu > 0$。

#theorem[应变能的强制性与柔度反演][
$W_(lambda, mu)(E) > 0$ 对一切满足 $op("sym")(E) != 0$ 的 $E$ 成立，当且仅当 $mu > 0$ 且 $lambda + mu > 0$。本构算子在对称矩阵上的限制为双射，当且仅当 $mu != 0$ 且 $lambda + mu != 0$；此时其逆为柔度张量
$ cal(S)_(lambda, mu)(Sigma) = frac(1, 2 mu) Sigma - frac(lambda, 4 mu (lambda + mu)) op("tr")(Sigma) I_2 $。
]
#proof[
在球形部分与无迹部分的正交分解下，$W_(lambda, mu)$ 化为迹的模平方与无迹部分平方范数的线性组合，系数分别为 $lambda + mu$ 与 $2 mu$，正定性即两者为正。柔度公式由在对称矩阵上直接求解得到。
]

对 $xi in bb(R)^2$，算子 $- cal(L)_(lambda, mu)$ 的 Kelvin–Christoffel 主象征为 $A_(lambda, mu)(xi) = mu norm(xi)^2 I_2 + (lambda + mu) xi xi^T$。它以 $xi$ 与 $xi^perp = (- xi_1, xi_0)$ 为特征向量，特征值分别为 $(lambda + 2 mu) norm(xi)^2$ 与 $mu norm(xi)^2$，迹为 $(lambda + 3 mu) norm(xi)^2$，行列式为 $mu (lambda + 2 mu) norm(xi)^4$，并有显式的逆。

#theorem[主象征与 Legendre–Hadamard 强椭圆性][
对任意 $xi in bb(R)^2$ 与 $eta in bb(C)^2$，
$ op("Re") chevron.l eta, A_(lambda, mu)(xi) eta chevron.r = mu norm(xi)^2 norm(eta)^2 + (lambda + mu) norm(xi_0 eta_0 + xi_1 eta_1)^2 $，
故该实部夹在 $mu norm(xi)^2 norm(eta)^2$ 与 $(lambda + 2 mu) norm(xi)^2 norm(eta)^2$ 之间。它对一切 $xi != 0$、$eta != 0$ 为正，当且仅当 $mu > 0$ 且 $lambda + 2 mu > 0$；主象征对一切 $xi != 0$ 可逆，当且仅当 $mu (lambda + 2 mu) != 0$。
]
#proof[
将 $eta$ 沿纵向 $xi$ 与横向 $xi^perp$ 分解即得二次型公式与两侧的尖锐界，正性条件即两个特征值同时为正。
]

取压缩波与剪切波的波数 $k_p = omega sqrt(frac(rho, lambda + 2 mu))$、$k_s = omega sqrt(frac(rho, mu))$，并记势合成 $U(phi, psi) = nabla phi + nabla^perp psi$。在强椭圆条件下，$k_p < k_s$ 等价于能量强制性条件。

#theorem[Helmholtz–Lamé–Clebsch 分解][
设参数满足强椭圆条件且 $rho >= 0$。若 $phi, psi$ 在开集 $Omega$ 上为 $C^3$ 函数，则
$ cal(K)_(lambda, mu, rho, omega)(U(phi, psi)) = (lambda + 2 mu) nabla (Delta phi + k_p^2 phi) + mu nabla^perp (Delta psi + k_s^2 psi) $。
特别地，两个标量 Helmholtz 方程 $Delta phi + k_p^2 phi = 0$、$Delta psi + k_s^2 psi = 0$ 的解给出 Kupradze–Navier 方程的解；反之，该方程的任一 $C^n$（$n >= 2$）解可唯一地表为 $u = U(phi_u, psi_u)$，其中 $phi_u = - k_p^(-2) op("div")(u)$，$psi_u = k_s^(-2) op("curl")_2 (u)$。
]
#proof[
Hodge–Laplace 恒等式把 $cal(L)_(lambda, mu)$ 化为 $nabla op("div")$ 与 $nabla^perp op("curl")_2$ 的组合，代入后两个势各自满足 Helmholtz 方程；逆向构造与唯一性由 $phi_u$、$psi_u$ 的表达式直接得到。
]

特别地，沿单位方向 $d$ 的纵波 $u^p (x; d) = e^{i k_p chevron.l d, x chevron.r} d$ 与剪切波 $u^s (x; d) = e^{i k_s chevron.l d, x chevron.r} d^perp$ 都是 Kupradze–Navier 方程的解。柱面波则由整数阶 Bessel 函数给出：$J_n$、Neumann 函数 $Y_n$ 以及 Hankel 函数 $H_n^{(1)} = J_n + i Y_n$、$H_n^{(2)} = J_n - i Y_n$ 在正半轴上光滑，满足 Bessel 方程 $r^2 y'' + r y' + (k^2 r^2 - n^2) y = 0$ 及相邻阶的递推与求导公式。Lommel Wronskian 恒等式 $J_n Y_n' - J_n' Y_n = frac(2, pi x)$ 蕴含 $H_n^{(1)}$ 在正半轴上处处不为零；$Y_0$ 在原点的对数渐近与 $Y_m$（$m >= 1$）的极点渐近刻画了这些波在源点处的行为。若径向轮廓满足标度后的 Bessel 方程，则柱面多极势 $Z(norm(x)) e^{i n theta(x)}$ 在原点之外满足 Helmholtz 方程。

#lemma[Bessel 方程的 Rellich 唯一性与散射唯一性][
设 $k > 0$。若 $y$ 是 Bessel 方程在半直线 $(R_0, infinity)$ 上的 $C^2$ 解，且 $sqrt(r) norm(y(r)) -> 0$（或相应的径向能量积分趋于零），则 $y = 0$；若 $y$ 定义在 $(0, infinity)$ 上，径向通量 $r op("Im")(overline(y) y')$ 在原点趋于零而 $sqrt(r) norm(y' - i k y) -> 0$，则同样有 $y = 0$。若 $v$ 在外域上为 $Delta v + k^2 v = 0$ 的 $C^2$ 解且 $sqrt(norm(x)) norm(v(x)) -> 0$，则 $v = 0$；特别地，满足 Sommerfeld 辐射条件的整解恒为零。
]
#proof[
径向通量沿 Bessel 方程的解为常数，两个极限条件迫使它为零，Liouville 变换后的 Lyapunov 单调性随即给出 $y = 0$。二维情形化为极坐标下的角向 Fourier 模态，每个模态满足 Bessel 方程，而模态全为零蕴含原场为零。
]

Helmholtz 方程的弱解还享有内部实解析性：若 $u$ 在开集上局部可积，并对一切测试函数满足 $integral (Delta phi + c phi) u = 0$，则 $u$ 有实解析代表，并在预连通开集上具有唯一延拓性质；若 $u$ 连续、$Delta u = h$ 弱成立且 $h$ 调和，则 $u$ 仍为实解析函数。

沿单位圆方向 $d(theta) = (cos theta, sin theta)$ 叠加平面波，得到标量 Herglotz 波 $v(x) = integral_0^(2 pi) e^{i k chevron.l d(theta), x chevron.r} g(theta) dif theta$ 与弹性 Herglotz 波
$ u_g (x) = e^{- i pi / 4} integral_0^(2 pi) lr(( sqrt(frac(k_p, omega)) g_p (theta) u^p (x; d(theta)) + sqrt(frac(k_s, omega)) g_s (theta) u^s (x; d(theta)) )) dif theta $。
密度可积时，这些波是整的实解析函数，并分别满足 Helmholtz 方程与 Kupradze–Navier 方程。

#theorem[Herglotz 波的单射性][
设 $k != 0$，$g in L^1 (0, 2 pi)$。标量 Herglotz 波在某个非空开球上为零，当且仅当 $g = 0$ 几乎处处。弹性情形中，设参数满足强椭圆条件、$rho >= 0$ 且 $omega > 0$；若 $u_g$ 在某个非空开球上为零，则 $g_p = g_s = 0$ 几乎处处。因此把平方可积密度对映为整位移场的 Herglotz 算子在 $rho > 0$、$omega > 0$ 时为单射。
]
#proof[
整解析性允许逐项求导并展开为角向 Fourier 系数，于是密度唯一性化为正区间上 Fourier 系数的唯一性。弹性情形先由散度与旋度分别取出 $g_p$、$g_s$ 的标量 Herglotz 波，再应用标量结论。
]

最后，二维出射 Helmholtz 基本解 $gamma_k (x, y) = frac(i, 4) H_0^{(1)} (k norm(x - y))$ 与 Kupradze 基本位移张量
$ E(x, y) = frac(1, mu) gamma_(k_s) (x, y) I_2 + frac(1, rho omega^2) nabla_x nabla_x lr(( gamma_(k_s) (x, y) - gamma_(k_p) (x, y) )) $
给出时谐 Navier 系统的基本解：当 $x != y$ 时，$z mapsto E(z, y)$ 逐元光滑且关于两个变量对称，其每一列在 $x$ 处满足 Kupradze–Navier 方程，列散度为 $sum_i partial_(x_i) E_(i j) (x, y) = frac(1, lambda + 2 mu) partial_(x_j) gamma_(k_p) (x, y)$。为处理边界积分，引入斜对称矩阵 $A = mat(delim: "(", 0, -1; 1, 0)$ 与 Günter 算子 $(M(partial, nu) u)_i = sum_j (nu_j partial_i u_j - nu_i partial_j u_j)$；它等于 $A frac(d u, d s)$，并把面力分解为 $T_(lambda, mu)(u, nu) = (lambda + mu) op("div")(u) nu + mu partial_nu u + mu M(partial, nu) u$。梯度与 Hessian 的换位子 $partial_nu nabla R - M(partial, nu) nabla R = (Delta R) nu$ 以及闭曲线上的周期性分部积分，使基本张量在 $x$ 与 $y$ 两个变量处的面力都化为 Günter 形式。
