== 海森堡群上的热核与热半群

设 $n >= 1$，记 $n$ 维实海森堡群为 $bold(H)_n$。在平衡辛坐标 $(x, y, tau) in bb(R)^n times bb(R)^n times bb(R)$ 中，群乘法在中心坐标 $tau$ 上带有由辛形式给出的二次项；$n >= 1$ 时群非交换，$n = 0$ 时退化为交换群。各向异性膨胀 $delta_r (x, y, tau) = (r x, r y, r^2 tau)$ 对每个 $r > 0$ 都是群自同构。Korányi–Cygan 齐次规范
$ abs(eta) = lr(((norm(x)^2 + norm(y)^2)^2 + tau^2)^(1/4)) $
满足三角不等式，并由 $d(eta, zeta) = abs(zeta^(-1) eta)$ 给出左不变度量；左平移是等距，膨胀按 $abs(r)$ 伸缩距离。群拓扑与坐标 Euclid 拓扑一致，Haar 测度即坐标 Lebesgue 测度，齐次维数为 $Q = 2n + 2$，闭球体积满足 $op("vol")(overline(B)(eta, r)) = omega_n r^(2n+2)$，其中 $omega_n$ 为单位球体积，故 Haar 测度是上 Ahlfors $Q$-正则的。

记 $X_j, Y_j$ 为左不变水平向量场，$partial_tau$ 为中心方向导数。次拉普拉斯算子为 $Delta_(bold(H)) f = sum_(j=1)^n lr((X_j^2 f + Y_j^2 f))$。对二阶连续可微函数有交换关系 $lr([X_j, Y_k]) f = 4 delta_(j k) partial_tau f$；在坐标下它是水平 Laplace 项 $sum_j (partial_(x_j)^2 + partial_(y_j)^2)$、项 $4(norm(x)^2 + norm(y)^2) partial_tau^2$ 与一阶交叉项之和。算子按二阶齐次：$Delta_(bold(H))(f compose delta_r) = r^2 (Delta_(bold(H)) f) compose delta_r$，并在局部极小点处取值非负。

#definition[Gaveau–Hulanicki 热核][设 $t > 0$，$eta = (x, y, tau)$。令
  $ h_t(eta) = frac(1, 2 (4 pi t)^(n+1)) op("Re") integral_(-infinity)^(infinity) exp(frac(i s tau, 4 t)) lr((frac(s, sinh s)))^n exp(- frac(s cosh s, sinh s) frac(norm(x)^2 + norm(y)^2, 4 t)) dif s $，
  其中两个双曲因子在 $s = 0$ 处按连续延拓取 $1$；$t <= 0$ 时令 $h_t = 0$。
]

这是 $2n$ 维 Mehler 核的中心 Fourier 积分。双曲因子在无穷远处指数衰减，其各阶多项式矩可积，故可在积分号下任意次求导。

#theorem[热核的基本性质][对 $n >= 1$ 与 $t > 0$，$(t, eta) mapsto h_t(eta)$ 在 $(0, infinity) times bold(H)_n$ 上联合光滑，
  $ partial_t h_t = Delta_(bold(H)) h_t $，$ integral_(bold(H)_n) h_t(eta) dif eta = 1 $，$h_t >= 0$，且
  $ integral_(bold(H)_n) h_s(zeta) h_t(zeta^(-1) eta) dif zeta = h_(s+t)(eta) $。
  此外存在常数 $0 < c <= C$，使
  $ c t^(-(n+1)) exp(- frac(C abs(eta)^2, t)) <= h_t(eta) <= C t^(-(n+1)) exp(- frac(c abs(eta)^2, t)) $，
  特别地 $h_t$ 在 $(0, infinity) times bold(H)_n$ 上处处严格为正。
]

#proof[上界由中心 Fourier 积分的衰减估计得到，并给出以 $Q = 2n + 2$ 为齐次维数的高斯核上界。下界则先把任意群元素写成 $5m$ 个 Korányi 规范均不超过 $abs(eta) / m$ 的水平交换子词的乘积，再利用非负性与半群卷积沿球链反复迭代，取 $m$ 与 $abs(eta)^2 / t$ 同阶即可。热方程与单位质量来自积分号下求导以及 Mehler 核的归一化。]

同一论证还给出抛物极小值原理：在 $(0, T] times bold(H)_n$ 上解热方程、在 $[0, T] times bold(H)_n$ 上连续且初值非负的函数，在全空间上保持非负。上述高斯估计可抽象为如下命题。设 $(X, d, mu)$ 是上 Ahlfors $Q$-正则的度量测度空间，$K$ 是满足高斯上界且 $L^1$ 质量有界的可测核。则当 $kappa > Q$ 时
$ integral_X K(t, x, y) (1 + d(x_0, y)^2)^(-kappa / 2) dif mu(y) <= C (1 + t + d(x_0, x)^2)^(-Q / 2) $；
$kappa = Q$ 时右端多出一个对数因子，$0 < kappa < Q$ 时改用齐次权 $d(x_0, y)^(-kappa)$ 并得到 $C (t + d(x_0, x)^2)^(-kappa / 2)$。三种情形都来自对二进环壳的逐层积分。

#proposition[Korányi 极坐标与球体积][去掉单位元后有同胚 $bold(H)_n without \{1\} tilde.eq bold(S)_n times (0, infinity)$，$eta mapsto (delta_(abs(eta)^(-1)) eta, abs(eta))$，它把 Haar 测度变为乘积测度 $sigma_n times r^(2n+1) dif r$。单位球面测度的总质量为 $(2n+2) omega_n$，而 $n >= 1$ 时
  $ omega_n = frac(pi^(n + 1/2) Gamma(n / 2), (n+1) Gamma(n) Gamma((n+1) / 2)) $。
]

极坐标分解给出混合径向–角向空间 $L^p_r L_theta^(bar(p))(bold(H)_n)$：先对球面方向取 $L^(bar(p))(sigma_n)$ 范数，再对半径按测度 $r^(2n+1) dif r$ 取 $L^p$ 范数。当 $p, bar(p) >= 1$ 时它是线性空间，范数在膨胀下按 $Q$ 齐次伸缩，球面平均是压缩算子，由此得到各向异性 Hölder 配对不等式与局部球可积性。对 $0 < p < infinity$ 与 $0 < bar(p)_1 < bar(p)_2 < infinity$，$n >= 1$ 时 $L^p_r L_theta^(bar(p)_2)$ 真包含于 $L^p_r L_theta^(bar(p)_1)$；$n = 0$ 时球面测度是原子的，任意两个非零角向指数给出同一空间。

#theorem[热半群的有界性][对 $f in L^p(bold(H)_n)$，$1 <= p <= infinity$，右卷积算子
  $ e^(t Delta_(bold(H))) f (eta) = integral_(bold(H)_n) f(eta zeta^(-1)) h_t(zeta) dif zeta $
  保持 $L^p$ 且为压缩，并满足半群律、保序性与保常数性。若 $1 <= p <= q <= infinity$，则存在常数 $C$ 与 $alpha > 0$，使 $norm(e^(t Delta_(bold(H))) f)_q <= C t^(-alpha) norm(f)_p$。当 $p < infinity$ 时轨道在 $L^p$ 中强连续；$t > 0$ 时 $e^(t Delta_(bold(H))) f$ 属于 $C_0(bold(H)_n)$，并在 $C_0$ 上关于 $t$ 强连续。
]

#proof[非负性与单位 $L^1$ 质量给出 $L^p$ 压缩与半群律；$L^p$–$L^q$ 估计由高斯上界与 Hölder 不等式得到；强连续性先用紧支撑逼近，再利用 $C_0$ 上的一致消失性与单位时刻热核的 Schwartz 速降。]

非线性方程的适定性可归结为带权空间中的压缩映射原理。

#lemma[带权闭球上的压缩映射][设 $w$ 处处严格为正，$E$ 为满足 $sup_x w(x) abs(f(x)) < infinity$ 的可测函数所成的带权空间。设 $Phi : E -> E$ 满足
  $ norm(Phi u) <= A + B norm(u)^p $，$ norm(Phi u - Phi v) <= p B norm(u - v) lr((norm(u)^(p-1) + norm(v)^(p-1)))$，$p > 1$。
  则当 $A + B R^p <= R$ 且 $p B (2R)^(p-1) < 1$ 时，$Phi$ 在半径 $R$ 的闭球上恰有一个不动点。
]

#proof[两条不等式由 $x mapsto x^p$ 在非负半轴上的中值估计给出，于是闭球被映入自身且 $Phi$ 在其上为压缩。]

据此，超临界情形中当小数据参数 $epsilon$ 充分小时可取与 $epsilon$ 无关的半径；次临界情形中，当 $theta in [0, 1)$ 时局部解的寿命为 $T <= C epsilon^(-(p-1) / (1-theta))$；临界情形中寿命为 $T <= C exp(C epsilon^(-(p-1)))$。同一框架还给出无需可测性的 Volterra 唯一性：若 $delta$ 在每个 $[0, T)$ 上有界，且对 $delta$ 在 $(0, t)$ 上的每个连续控制函数 $g$ 都有 $delta(t) <= K integral_0^t g(s) dif s$，则 $delta$ 在 $[0, T)$ 上恒为零。
