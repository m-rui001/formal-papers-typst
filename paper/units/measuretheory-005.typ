== 重排、弱收敛与条件期望

设 $(alpha, mu)$ 为测度空间，$f : alpha -> overline(bb(R))_(>= 0)$ 为非负扩充实值函数。

#definition[递减重排与等测][$f$ 的递减重排是 $(0, infinity)$ 上的函数 $f^*$，由
  $ c < f^*(s) <=> s < mu lr(\{ x | c < f(x) \}) $
  唯一确定。定义在 $(beta, nu)$ 上的非负函数 $g$ 与 $f$ 等测，是指对每个阈值 $c$ 都有
  $ mu lr(\{ x | c < f(x) \}) = nu lr(\{ y | c < g(y) \}) $。]

等测是等价关系，并在几乎处处相等、乘以常数、取正幂与截断减法下封闭；等测函数具有相同的递减重排、本质上确界与 $L^p$ 半范数。在有限测度空间上，递增重排由 $f_*(s) = f^*(mu(alpha) - s)$ 给出，它在 $(0, mu(alpha))$ 上与 $f$ 等测，因而对任意可测的 $Phi$ 保持下积分。

#theorem[重排不等式与 Lorentz 空间的赋范性][对任意测度 $mu$ 与 $mu$-几乎处处可测的 $f, g : alpha -> overline(bb(R))_(>= 0)$，
  $ integral^(-)_alpha f(x) g(x) dif mu <= integral^(-)_0^infinity f^*(s) g^*(s) dif s $。
  记 $norm(f)_(L^{p,q})$ 为由 $norm(f)^*$ 定义的 Lorentz 泛函，$norm(f)_(L^{p,q})^("**")$ 为以极大重排代替递减重排所得的 Calderón 泛函。若 $(p_1, p_2)$ 与 $(q_1, q_2)$ 是 $[1, infinity]$ 中的共轭指数对，则对几乎处处强可测的 $f, g$ 有
  $ integral^(-)_alpha norm(f(x)) norm(g(x)) dif mu <= norm(f)_(L^{p_1, q_1}) norm(g)_(L^{p_2, q_2}) $。
  又当 $1 <= q <= infinity$ 时 Calderón 泛函次可加；当 $1 < p <= infinity$ 时存在只依赖 $p$ 的常数 $C_p$ 使
  $ norm(f)_(L^{p,q}) <= norm(f)_(L^{p,q})^("**") <= C_p norm(f)_(L^{p,q}) $。]

#proof[把各积分写成超水平集测度的重积分，再逐层比较被积函数；后两式由重排的单调性及对数 Haar 测度的伸缩不变性得到。]

Lorentz 泛函可由剖面 $R$ 直接定义：在 $q = infinity$ 时取 $op("sup")_(s > 0) s^(1/p) R(s)$，在 $0 < q < infinity$ 时取 $lr(( integral_0^infinity (s^(1/p) R(s))^q dif s / s ))^(1/q)$，而在 $p = 0$ 或 $q = 0$ 时取 $0$。这里的积分针对对数 Haar 测度 $dif s / s$，它在 $0$ 附近发散，并在伸缩 $s mapsto c s$（$c > 0$）下不变；相应的 $L^r$ 范数满足常数为 $2^(max(1/r - 1, 0))$ 的 Minkowski 型不等式。泛函关于 $R$ 单调且正齐次。重排不等式一般严格：在两点计数测度空间上取互不相交的示性函数，左端为 $0$ 而右端为 $1$。

设 $(E, d)$ 为扩张伪度量空间。对 $f, g : alpha -> E$，Ky Fan 距离定义为
$ d_"KF"(f, g) = op("inf") lr(\{ epsilon | mu lr(\{ x | epsilon < d(f(x), g(x)) \}) <= epsilon \}) $。
它满足三角不等式，$d_"KF"(f, g) <= c$ 当且仅当 $mu lr(\{ x | c < d(f(x), g(x)) \}) <= c$，而 $d_"KF"(f, g) = 0$ 当且仅当 $f = g$ 几乎处处。

#theorem[依测度收敛的度量化][在任意测度空间上，$f_i$ 依 $mu$-测度收敛于 $g$ 当且仅当 $d_"KF"(f_i, g) -> 0$。若 $E$ 完备，则 Ky Fan 距离下的 Cauchy 列有极限，并可取几乎处处强可测的极限；在有限测度空间上，对几乎处处相等的函数取商即得完备度量空间，其拓扑正是依测度收敛的拓扑。]

例如 $f_n = bb(1)_([n, infinity))$ 在 $bb(R)$ 上处处趋于 $0$，但 $d_"KF"(f_n, 0) = 1$，说明测度的有限性不可省；反之 $[0, 1]$ 上的二进打字机序列依测度收敛于 $0$，却在每一点发散。

对 $mu$-几乎处处可测的扩充实值函数构成的非空族 $cal(U)$，其本质下确界 $Y$ 是指：$Y$ 几乎处处可测，对每个 $U in cal(U)$ 有 $Y <= U$ 几乎处处，且任何满足这两条性质的 $Z$ 都满足 $Z <= Y$ 几乎处处。在 $sigma$-有限测度空间上本质下确界存在且几乎处处唯一，并可由族中一列 $U_n$ 的逐点下确界实现；若族对两两取小封闭，还可取 $U_n$ 单调不增。本质上确界由取负得到。逐点确界则未必可测：在 $[0, 1]$ 上由所有单点尖峰组成的不可数族，其逐点上确界为 $1$，而本质上确界几乎处处等于 $0$。

设 $(Omega, m_0, mu)$ 为有限测度空间，$E$ 为实 Banach 空间。对 $1 <= p < infinity$ 与子 $sigma$-代数 $m$，Bochner 空间 $L^p(mu; E)$ 上的条件期望是值域为 $m$-可测子空间的压缩线性投影，并满足塔性质；若 $m_n$ 为递增的子 $sigma$-代数，则 $mu[f | m_n]$ 在 $L^p$ 中收敛到关于 $m_n$ 所生成的 $sigma$-代数的条件期望。实值情形下，Ando 定理断言：$1 < p < infinity$ 且 $p != 2$ 时，有限测度空间上每个固定常数函数 $1$ 的压缩线性投影都是某子 $sigma$-代数的条件期望；$p = 2$ 时有正交投影反例。若 $P$ 与 $id - P$ 都是压缩投影，则 $2P - id$ 是自逆线性等距，反之亦然。

#theorem[Bochner 空间中的 Dunford 弱紧性][设 $(Omega, Sigma, mu)$ 为有限测度空间，$E$ 为自反实 Banach 空间。$L^1(mu; E)$ 的子集 $K$ 的弱闭包紧，当且仅当 $K$ 依范数有界且一致可积。]

#proof[必要性由弱紧集的有界性及可积函数族的绝对连续性得到；充分性则对一致可积列作对角抽取，得到依测度收敛的截断列，再由 $L^1$–$L^infinity$ 对偶与自反性识别其弱极限。]

自反性不可省：单点 Dirac 空间上 $ell^1(bb(N))$ 的标准基有界且一致可积，其弱闭包却不紧。特别地，$L^1(mu)$ 具有 Dunford–Pettis 性质，即弱紧算子把弱收敛列映为范数收敛列；其二次对偶可分解为可数可加部分与纯有限可加部分。

#theorem[Brezis–Lieb 定理][设 $0 < p < infinity$，$f_i, g in L^p(mu)$，且 $f_i -> g$ 几乎处处。若 $norm(f_i)_p$ 最终有界，则
  $ integral_Omega abs(norm(f_i(x))^p - norm(f_i(x) - g(x))^p - norm(g(x))^p) dif mu -> 0 $，
  从而 $integral_Omega norm(f_i(x))^p dif mu - integral_Omega norm(f_i(x) - g(x))^p dif mu -> integral_Omega norm(g(x))^p dif mu$。]

#proof[由一致幂余项估计 $abs(norm(a + b)^p - norm(a)^p) <= epsilon norm(a)^p + C norm(b)^p$、几乎处处收敛与积分的绝对连续性，应用控制收敛定理。]

由此得到 Riesz–Scheffé 判据：几乎处处收敛且 $norm(f_i)_p -> norm(g)_p$ 时 $norm(f_i - g)_p -> 0$；依测度收敛的版本同样成立。$p = infinity$ 时结论失效：$f_n = bb(1)_([0, 1]) + bb(1)_([n + 2, n + 3])$ 处处收敛于 $bb(1)_([0, 1])$，而 $L^infinity$ 误差恒为 $1$。
