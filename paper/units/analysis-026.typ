== 投影常数、Szlenk 指数与 Rademacher 混沌

设 $bb(K)$ 为实数域或复数域，以下所论的赋范空间均指 $bb(K)$-赋范空间。对子空间 $M subset X$，$X$ 到 $M$ 的投影是指在 $M$ 上恒等的连续线性算子。

#definition[投影常数][
$M$ 在 $X$ 中的相对投影常数是所有投影的算子范数的下确界
$ lambda(M, X) = inf lr(\{ norm(P) : P : X -> M " 为投影" \}) in [0, infinity] $。
赋范空间 $E$ 的绝对投影常数是它在一切线性等距嵌入下的相对投影常数的上确界
$ lambda(E) = sup_(j : E arrow.r.hook X) lambda(j(E), X) $。
]

零空间的这两种常数均为 $0$，非平凡情形的常数至少为 $1$。绝对投影常数在线性等距同构下不变，在拓扑线性同构下满足 Banach–Mazur 型估计。$ell_1^3$ 中二维零和超平面的相对投影常数至少为 $4/3$，说明常数 $1$ 并非普遍成立。

#theorem[投影常数的界][
设 $bb(K) in lr(\{ bb(R), bb(C) \})$。若 $M$ 是 $X$ 的有限维子空间，则
$ lambda(M, X) <= sqrt(op("dim") M) $，从而有限维赋范空间 $E$ 满足 $lambda(E) <= sqrt(op("dim") E) < infinity$。
对任意非空指标集 $alpha$，$ell_infinity(alpha)$ 具有度量延拓性质：子空间上的连续线性算子到 $ell_infinity(alpha)$ 的延拓可以不增大范数。因此 $lambda(ell_infinity(alpha)) = 1$。
]

#proof[
有限维界由体积估计给出；$ell_infinity$ 的延拓性质由逐坐标延拓得到，于是投影常数恰为 $1$。
]

在紧 Hausdorff 空间 $K$ 上，连续函数空间 $C(K)$ 的有限维子空间的绝对投影常数等于其相对投影常数。设紧群 $G$ 连续作用于 $K$，$mu$ 为 $K$ 上的 Borel 概率测度，$m$ 为 $G$ 上归一化的 Haar 测度；若对每个 $y in K$ 与 $f in C(K)$ 有
$ integral f dif mu = integral_G f(g dot y) dif m(g) $，
则称 $(K, mu, G, m)$ 为 Rudin 三元组。此时 $mu$ 的拓扑支集为整个 $K$；对有限维 $G$-不变子空间 $S$，$L^2(mu)$-正交投影 $pi_S$ 与群作用交换，并由再生核 $k_S$ 表示。

#theorem[Rudin 极小投影定理][
设 $S$ 是 Rudin 三元组上的有限维 $G$-不变子空间。若 $S$ 可及，即 $pi_S$ 是 $S$ 上唯一与群作用交换的投影，则
$ lambda(S) = norm(pi_S) = integral norm(k_S(x, y)) dif mu(y) $，
且右端与基点 $x$ 的选取无关。
]

#proof[
对任意投影作 Haar 平均，得到与群作用交换且范数不增的投影；可及性保证这样的投影只能是 $pi_S$。
]

对 $X$ 的弱\*对偶中的集合 $A$ 与 $epsilon > 0$，一步弱\* Szlenk 导数由
$ A_epsilon = lr(\{ w in A : "对每个弱\*邻域" V "存在" u, v in V inter A, epsilon < norm(u - v) \}) $
给出。在极限序数处取交即得超限迭代，迭代首次成为空集的序数是局部 Szlenk 指数，而 $X$ 的 Szlenk 指数 $op("Sz")(X)$ 是弱\*闭单位球上各尺度局部指数的上确界。弱 Szlenk 指数以同样方式在弱拓扑下定义。

#theorem[Szlenk 指数与弱\*凸性][
有限维赋范空间的 Szlenk 指数至多为 $1$，同构的赋范空间 Szlenk 指数相同。若 $X$ 可分且 $op("Sz")(X) < infinity$，则 $X^*$ 依范数可分。若 $X^*$ 具有弱\*渐近一致凸性（等价地，具有弱\*一致 Kadec–Klee 性质），则 $op("Sz")(X) <= omega$；反之，实 Banach 空间满足 $op("Sz")(X) <= omega$ 当且仅当它同构于某个对偶具有弱\*渐近一致凸性的空间。
]

#proof[
导数的闭性、单调性以及迭代对序数的反单调性给出指数的基本性质；重赋范部分在对偶的 Kadec–Klee 性质与 Szlenk 导数的估计之间互相转化。
]

自反性是三空间性质：闭子空间 $S$ 与商空间 $E / S$ 均自反，当且仅当 $E$ 自反；闭性不可省去，$ell^2$ 中存在稠密非闭子空间，使空间本身与相应的商都自反。弱 Szlenk 指数有限的赋范空间具有点连续性质；自反空间是弱紧生成的，而弱紧生成性对闭子空间的商封闭。

设 $iota_1, dots, iota_k$ 为有限指标集，$a$ 为实系数张量，$epsilon_1, dots, epsilon_k$ 为相互独立的符号族。解耦的 $k$ 次 Rademacher 混沌是
$ X_a = sum_alpha a_alpha product_(m=1)^k epsilon_(m, alpha_m) $。

#theorem[Rademacher 混沌的超可压缩性][
对任意次数 $k$ 与实张量 $a$，
$ bb(E) X_a^2 = sum_alpha a_alpha^2 $，且
$ bb(E) X_a^4 <= 3^k (sum_alpha a_alpha^2)^2 $。
若 $0 < c_0$ 且 $c_0^2 <= sum_alpha a_alpha^2$，则对 $theta in [0, 1)$ 有
$ bb(P)(theta c_0 < abs(X_a)) >= (1 - theta^2)^2 / 3^k $。
]

#proof[
对次数归纳并分离一个坐标，把混沌写成低次混沌的线性组合以得到超可压缩性，再代入有限期望情形下的 Paley–Zygmund 不等式。
]

对有限权和，贪心符号选择给出绝对值不超过最大权的符号组合；在权平方和介于 $1/2$ 与 $1$ 之间且单项权充分小时，还有一致的小球下界。

对有限族 $y$ 与 $p > 0$，Steinhaus $p$-阶矩是单位圆周乘积上的积分
$ cal(S)_p(y) = ( integral_(bb(T)^iota) norm(sum_i z_i y_i)^p dif z )^(1/p) $。
它对指数单调；标量情形的二阶矩恰为 $ell^2$ 范数，一阶矩可由 Bessel 函数表示为
$ integral_0^infinity (1 - product_i "J"_0(abs(a_i) t)) / t^2 dif t $。

#theorem[Sawa 的 Steinhaus–Khintchine 不等式][
对任意有限复数族 $a$，
$ (sqrt(pi) / 2) norm(a)_2 <= cal(S)_1(a) <= norm(a)_2 $，
且常数 $sqrt(pi) / 2$ 最优：$ lim_(n -> infinity) bb(E) abs(n^(-1/2) sum_(j=1)^n z_j) = sqrt(pi) / 2 $，其中 $z_j$ 独立且均匀分布于单位圆周。
]

#proof[
下界由 Bessel 积分公式与交错级数估计得到，上界由二阶矩的 Parseval 等式与矩的单调性得到，最优性则由坐标趋于均匀时的渐近计算给出。
]

型与余型方面，$ell^r$（$1 <= r <= 2$）具有型 $r$ 且常数为 $1$，$2 <= r < infinity$ 时具有余型 $r$，而 $ell_infinity$ 没有有限余型；具有型 $p$ 的空间，其对偶具有共轭指数的余型。Maurey–Pisier 型嵌入随之成立：$1 < p < 2$ 而 $X$ 不具有型 $p$ 时，$ell_p^N$ 可有限表示于 $X$；$X$ 没有有限余型时，$ell_infinity^N$ 可有限表示于 $X$。余型 $q$ 还推出恒等算子是 $(q, 1)$-求和的，而 $ell_p$ 到 $ell_infinity$ 的有限分解给出相反的下界。

其余结果包括：球面上 Lipschitz 函数的 Milman 集中定理；Mazur 扰动引理及其在有限维分解提取中的应用；$c_0$ 与 $ell_p$（$1 <= p < infinity$）的局部极小性；以及可策略复现的无条件收缩基具有因子分解性质。
