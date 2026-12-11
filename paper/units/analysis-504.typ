== 有限阶整函数、Bohr 半径与 $overline(partial)$-Neumann 算子的紧性

设 $d >= 1$。在 $bb(C)^d$ 上记欧氏范数 $|z| = sqrt(sum_j abs(z_j)^2)$，对整函数 $f : bb(C)^d -> bb(C)$ 记球面最大模 $M(f, r) = op("sup")_(abs(z) = r) abs(f(z))$。

#definition[增长阶][
  整函数 $f$ 的增长阶定义为
  $ rho(f) = op("limsup")_(r -> infinity) max(0, (log log max(1, M(f, r))) / log r). $
  若存在 $rho >= 0$ 使 $rho(f) <= rho$，则称 $f$ 为有限阶整函数。
]

增长阶恒非负，且 $rho(f) <= rho$ 等价于：对每个 $epsilon > 0$ 存在 $r_epsilon > 0$，使 $r >= r_epsilon$ 时 $M(f, r) <= exp(r^(rho + epsilon))$。一维时这与经典的阶定义一致。多元多项式的阶为 $0$；两个连续函数之积的阶不超过它们的公共上界，取负不改变阶。

记 $f_m$ 为 $f$ 在原点的 $m$ 次齐次 Taylor 多项式，求和取遍总次数为 $m$ 的多重指标 $alpha$：
$ f_m(z) = sum_alpha c_alpha(f) z^alpha. $
整函数按次数分组的全局展开 $f = sum_(m >= 0) f_m$ 无条件收敛且唯一，并且对单位球面上的 $theta$ 与 $r > 0$ 有 $abs(f_m(theta)) <= M(f, r) / r^m$。因此，$rho(f) <= rho$ 也可由 $f_m$ 在单位球面上的最大模随 $m$ 的指数衰减来刻画。

更一般地，设 $E$ 为复赋范空间。若对每个 $A' > A$ 都有 $f(z) = O(exp(norm(z)^(A')))$（当 $norm(z) -> infinity$），则称 $f$ 的阶不超过 $A$；这样的 $A$ 存在时称 $f$ 有限阶。该性质对常数函数、和、仿射代换、沿复仿射直线的限制以及坐标方向的偏导数封闭。在真赋范空间上，有限阶等价于存在 $A > 0$ 与 $C > 0$ 使 $norm(f(z)) <= C exp(norm(z)^A)$。

#theorem[零自由有限阶整函数的 Hadamard 分解][
  设 $f : bb(C)^d -> bb(C)$ 为无零点的有限阶整函数，则存在多元多项式 $P$ 使 $f(z) = exp(P(z))$。若整函数 $f$、$g$ 满足 $f(z) g(z) = 1$ 且 $f$ 有限阶，则 $f(z) = exp(P(z))$，$g(z) = exp(-P(z))$。
]
#proof[
  有限维复赋范空间上的无零点整函数有整体全纯对数 $G$。沿每条复仿射直线限制后，一维的 Hadamard 分解表明该限制是多项式，其次数由增长阶一致控制，故 $G$ 本身为多项式。
]

#proposition[指数多项式和的线性无关性][
  设指标集有限，$P_i$、$Q_i$ 为 $bb(C)^d$ 上的多项式，且当 $i != j$ 时 $P_i - P_j$ 非常数。若对一切 $z$ 有 $sum_i Q_i(z) exp(P_i(z)) = 0$，则每个 $Q_i = 0$。
]
#proof[
  先按 $P_i - P_j$ 为常数的关系分组，再沿一般位置的复直线限制并应用一维的 Borel 线性无关性；指数差为常数的各项合并后逐组处理。
]

同一论证给出差分与偏微分刚性。若 $c != 0$ 且 $P(z + m c) - P(z) = eta$，则 $P(z) = sum_j a_j z_j + Phi(z)$，其中 $Phi$ 是 $c$-周期多项式；若 $P(z + m c) + P(z) = eta$，则 $P$ 为常数。在二元情形，若 $k >= 1$ 且 $z_0$ 方向的 $k$ 阶偏导数满足 $(partial / partial z_0)^k exp(P) = C exp(P)$，则 $P(z) = a_0 z_0 + Q(z_1)$ 且 $a_0^k = C$。例：$exp(exp(z_0))$ 不是有限阶的，说明有限阶对一般复合不封闭；坐标函数 $z_1$ 有限阶但有零点，故分解定理中的无零点假设不可去。

设 $C_d = 1 / sqrt((d - 1)!)$。Bargmann–Fischer 估计断言，$m$ 次齐次多项式 $P$ 的 Fischer 范数满足 $norm(P)_F <= C_d sqrt((m + d - 1)!) M(P, 1)$；结合上面的阶刻画，对阶不超过 $rho$ 的整函数得到 $norm(f_m)_F$ 的 Stirling 型衰减界。常系数多项式微分算子 $Q(D) = sum_alpha c_alpha partial^alpha$ 保持整函数并与线性运算交换，它在齐次 Taylor 分量上的作用由 $partial^alpha f$ 的 Taylor 系数公式给出，乘以多项式时的卷积公式也成立。

下面转向 Bohr 半径。设 $Omega subset bb(C)^n$ 为开集。归一化 Carathéodory 类 $cal(B)(Omega)$ 由在 $Omega$ 上全纯、实部为正且 $f(0) = 1$ 的函数组成；其中等于多项式的函数构成 $cal(P)(Omega)$，形如 $1 + P_m$（$P_m$ 为 $m$ 次齐次）的函数构成 $cal(P)^m(Omega)$。这些类对保持原点的全纯拉回与实凸组合封闭。Minkowski 球 $B_(ell_q^n) = lr(\{ z : (sum_j abs(z_j)^q)^(1/q) < 1 \})$ 在 $1 <= q$ 时是开、完备的 Reinhardt 集并且对数凸，$q$ 增大时集合扩大，$q = infinity$ 时即单位多圆盘。

对 $p > 0$，把 $f$ 的 Taylor 系数按齐次次数分组并取 $p$ 次幂求和，得到 $p$ 幂 Bohr 和；$H^n_p(Omega)$ 是使所有 $f in cal(B)(Omega)$ 在 $rho Omega$ 上该和不超过 $1$ 的最大 $rho$。经典 Bohr 半径 $K^n(Omega)$、算术半径 $A_p(Omega)$ 与 Reinhardt 缩放泛函 $S(Omega_1, Omega_2) = inf lr(\{ t > 0 : Omega_1 subset t Omega_2 \})$ 满足 $S(B_(ell_q^n), B_(ell_1^n)) = n^(1 - 1/q)$、$S(B_(ell_infinity^n), B_(ell_1^n)) = n$ 以及 $A_p(t Omega) = t A_p(Omega)$。

#lemma[Carathéodory 切片估计][
  设 $Omega$ 为开完备 Reinhardt 集，$f in cal(B)(Omega)$，$m >= 1$，则对一切 $z in Omega$ 有 $abs(f_m(z)) < 2$，从而 $1 + f_m / 2 in cal(P)^m(Omega)$。若半径为 $R_j$ 的闭多圆盘包含于 $Omega$，则还有
  $ sum_(sum_j alpha_j = m) abs(c_alpha(f))^2 product_j R_j^(2 alpha_j) <= 4. $
]
#proof[
  沿 $z$ 方向的复直线作切片并应用一维的 Carathéodory 系数估计；Parseval 界则由在闭多圆盘上对第 $m$ 次齐次分量积分得到。
]

#theorem[幂次 Bohr 半径的精确值][
  对 $n >= 1$、$1 <= q <= infinity$ 与 $p >= 2$，
  $ H^n_p(B_(ell_q^n)) = ((2^p - 1) / (2^(p + 1) - 1))^(1 / p). $
  一维时，对一切 $p > 0$ 与 $q >= 1$ 同样成立；特别地 $K^1(bb(D)) = 1 / 3$。
]
#proof[
  上界由齐次 Carathéodory 函数给出，下界由切片估计与 Parseval 界对按次数分组的展开求和得到。
]

最后考虑 $overline(partial)$-Neumann 算子。设 $Omega subset bb(C)^n$ 为有界伪凸域，边界 $C^infinity$ 光滑。Diederich–Fornaess 定理保证 $Omega$ 上存在有界的 $C^2$ 多重次调和穷竭函数。若边界满足 Catlin–Sibony 性质 $(P_q)$（$1 <= q <= n$），则可构造取值于 $[0, B]$ 的全局 $C^2$ 权函数，其常数 $B$ 与辅助参数无关，而复合 Levi 曲率在 $(0, q + 1)$ 形式上由最小的 $q + 1$ 个特征值之和控制，并在紧集之外满足所需的正性条件。配合这类权，有两区域的加权 $L^2$ 可解性：给定紧集 $K subset Omega$ 与曲率在 $K$ 外充分正的权，$overline(partial)$-闭形式可在 $K$ 附近与整体分别求解，所得误差由紧集吸收。另一方面，光滑截断的 $(0, k + 1)$ 形式在弱 $overline(partial)$ 与平权 $overline(partial)^*$ 图域中有一致的 $L^2$ 平移模估计，从而控制磨光逼近的误差；内部 Rellich 紧性则说明，图范数有界的光滑截断形式族在 $Omega$ 内部全有界。

#theorem[Catlin–Fu–Straube 紧性定理][
  设 $Omega subset bb(C)^n$ 为有界伪凸域，边界 $C^infinity$ 光滑并满足 Catlin 性质 $(P_q)$，$1 <= q <= n$。则 $overline(partial)$-Neumann 算子 $N_q$ 是紧算子。
]
#proof[
  由性质 $(P_q)$ 构造有界 $C^2$ 权，加权可解性给出解的局部估计，误差由紧集控制；再由内部 Rellich 紧性与平移模的一致估计推出解算子把图范数有界集映为全有界集。
]
