== 局部理论：Rademacher 平均、几乎欧氏截面与投影常数

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$E$、$X$ 为 $bb(K)$ 上的赋范空间，$E^*$ 为连续线性对偶。对 $E$ 中的有限族 $y = (y_i)_(i in ι)$，记 $epsilon = (epsilon_i)_(i in ι)$ 为独立等概率取 $plus.minus 1$ 的随机符号，其上的平均记作 $bb(E)_epsilon$。

#definition[Rademacher 矩、型与余类型][
  对 $p > 0$，称
  $ R_p (y) = lr(( bb(E)_epsilon norm(sum_(i in ι) epsilon_i y_i)^p ))^(1/p) $
  为 $y$ 的 Rademacher $p$ 次矩。若存在常数 $C$ 使
  $ R_2 (y) <= C lr(( sum_(i in ι) norm(y_i)^p ))^(1/p) $
  对一切有限族成立，则称 $E$ 具有型 $p$；若
  $ lr(( sum_(i in ι) norm(y_i)^q ))^(1/q) <= C R_2 (y) $，
  则称 $E$ 具有余类型 $q$。型指标 $p(E)$ 是 $E$ 具有型的全体 $p in [1, 2]$ 的上确界，余类型指标 $q(E)$ 是 $E$ 具有余类型的全体 $q in [2, infinity]$ 的下确界。
]

#lemma[Khintchine–Kahane 不等式][
  设 $E$ 为实半赋范空间，$y$ 为 $E$ 中的有限族，$p >= 1$。则
  $ min(1, 1/sqrt(3)) R_2 (y) <= R_p (y) <= sqrt(2 ceil(p/2) - 1) R_2 (y) $。
  当 $p = 1$ 时下界中的常数可换成最优的 $1/sqrt(2)$；对 $0 < p <= 1$ 有相应的 Latała–Oleszkiewicz 精确形式。
]

#proof[
  由两点 Bonami–Gross 超压缩不等式先得到偶数阶矩的估计 $R_(2m) (y) <= sqrt(2m - 1) R_2 (y)$，再由矩关于 $1/p$ 的对数凸性插值到一般的 $p$。下界取自 $L^1$ 与 $L^2$ 矩的比较，常数 $1/sqrt(2)$ 由二元族 $(1, 1)$ 达到。
]

标量情形有更精细的刻画。König–Schütt–Tomczak-Jaegermann 的精确 $L^1$ Khintchine 不等式断言，对满足 $sum_i a_i^2 = 1$ 的有限实族 $a$ 有
$ abs(R_1 (a) - sqrt(2/pi)) <= (1 - sqrt(2/pi)) max_i abs(a_i) $，
且标准基向量取等号；其证明把差 $R_1 (a) - sqrt(2/pi)$ 写成 Fourier–余弦积分
$ (2/pi) integral_0^infinity (exp(-t^2/2) - product_i cos(a_i t)) / t^2 dif t $
再作小频率比较与尾部估计。Hitczenko 不等式则用偶对 $(ell_1, ell_2)$ 的 $K$-泛函
$ K(a, t) = inf_(a = a' + a'') (norm(a')_1 + t norm(a'')_2) $
给出与维数无关的双向估计 $ c K(a, sqrt(p)) <= R_p (a) <= C K(a, sqrt(p)) $。

#definition[有限表示与 Banach–Mazur 距离][
  设 $C > 1$。若对 $E$ 的每个有限维子空间 $M$ 与每个 $delta > 0$，存在 $F$ 的有限维子空间 $N$ 及线性同构 $T : M -> N$ 使 $norm(T) norm(T^(-1)) < C + delta$，则称 $E$ 可 $C$-粗有限表示于 $F$；若对每个 $C > 1$ 都成立，则称 $E$ 有限表示于 $F$。两个同构赋范空间的 Banach–Mazur 距离定义为
  $ d_"BM" (E, F) = inf norm(T) norm(T^(-1)) $，
  其中下确界取遍一切线性同构 $T : E -> F$。
]

#theorem[Dvoretzky 定理][
  设 $X$ 为无限维赋范空间，$k in bb(N)$，$epsilon > 0$。则存在线性嵌入 $T : bb(K)^k -> X$，把欧氏空间 $bb(K)^k$ 以 $1 plus.minus epsilon$ 的畸变映入 $X$。定量形式给出只依赖于 $k$ 与 $epsilon$ 的维数阈值：维数不小于该阈值的有限维赋范空间都含有这样的 $k$ 维子空间。
]

#proof[
  取单位球内的极大体积椭球，由 Dvoretzky–Rogers 接触引理得到几乎标准正交的接触向量。再对高斯随机算子应用 Lipschitz 函数的浓度不等式，得到一个 $k$ 维子空间，其上的范数与欧氏范数相差不超过 $epsilon$。无限维情形由有限维情形取极限得到，此时实与复两种情形都成立。
]

#theorem[Maurey–Pisier 定理][
  设 $X$ 为无限维赋范空间。则 $ell_(p(X))$ 与 $ell_(q(X))$ 都有限表示于 $X$；等价地，对每个 $n$ 与 $epsilon > 0$，$ell_(p(X))^n$ 与 $ell_(q(X))^n$ 都能以 $1 plus.minus epsilon$ 的畸变嵌入 $X$。
]

#proof[
  先由 Krivine 定理取出某个有限表示于 $X$ 的 $ell_p$，并取一个无条件、满足幂律 $nu(1_S) = abs(S)^(1/p)$ 的 spreading 范数，即在有限支撑序列上只依赖系数且对支撑的保序重排不变的范数。用有限乘积上的 Efron–Stein 集中不等式把它对称化，再用两块与三块的格点逼近把幂律延拓到一般系数。型与余类型条件限制了幂指数的取值范围，两个指标因此都被这样的幂律范数实现。
]

#corollary[型与余类型的二分法][
  赋范空间 $X$ 具有非平凡型（某个 $p > 1$）当且仅当 $ell_1$ 不有限表示于 $X$；具有有限余类型当且仅当 $ell_infinity$ 不有限表示于 $X$。并且 $p(X)$ 是使 $ell_p$ 有限表示于 $X$ 的 $p in [1, 2]$ 中的最小值。
]

指标的计算是精确的：当 $1 <= r <= 2$ 时 $p(ell_r) = r$，当 $2 <= r < infinity$ 时 $q(ell_r) = r$，而 $q(ell_infinity) = infinity$。型 $p$ 的空间的对偶具有余类型 $p$ 的共轭指数，内积空间则同时具有型 $2$ 与余类型 $2$。

Banach–Mazur 距离在对偶下满足 $d_"BM" (E^*, F^*) <= d_"BM" (E, F)$，而对自反空间、特别地对有限维空间等号成立。有限维 $ell_p$ 空间之间有幂律上界
$ d_"BM" (ell_p^n, ell_q^n) <= n^(abs(1/p - 1/q)) $，
并且 $d_"BM" (ell_infinity^2, ell_2^2) = sqrt(2)$。复数情形中，离散 Fourier 矩阵是 Hadamard 矩阵，由此得到 $1 <= q <= 2 <= p <= infinity$ 时的上界 $n^(max(1/2 - 1/p, 1/q - 1/2))$；该上界是否取等仍是猜想。

与投影有关的量由 Auerbach 基控制。有限维赋范空间总存在 Auerbach 基，即单位向量 $x_i$ 与单位范数泛函 $f_i$ 满足 $f_i (x_j) = delta_(i j)$；此时每个坐标的绝对值不超过 $norm(v)$，而 $norm(v)$ 不超过坐标绝对值之和，且每个有限维子空间 $M$ 上存在范数不超过 $op("dim") M$ 的线性投影。Chalmers–Lewicki 定理断言二维实赋范空间的绝对投影常数不超过 $4/3$，$ell_1^3$ 的零和超平面达到 $4/3$；一般 $r$ 维情形的最大相对投影常数不超过 $frac(r + sqrt(r + 2), 1 + sqrt(r + 2))$。

渐近凸性用局部模量描述。令
$ delta_X (t) = inf_(norm(x) = 1) sup_Y inf_(norm(y) = 1, y in Y) (norm(x + t y) - 1) $，
其中 $Y$ 取遍闭的有限余维子空间；$X$ 渐近一致凸当且仅当对每个 $t > 0$ 有 $delta_X (t) > 0$，且恒有 $delta_X (t) <= t$。对偶的弱星版本有幂型 $p$ 的变体：$ell_2$ 满足幂型 $2$，而 $ell_1$ 不满足，$ell_infinity$ 中的单位向量 $e_0^* plus.minus e_n^*$ 给出了反例。与之相关，Josefson–Nissenzweig 定理断言无限维 Banach 空间的对偶中含有弱星收敛于 $0$ 的单位范数泛函序列，而有限维空间不可能有此序列。

最后，实赋范空间中的 Hilbert 椭球是某个实 Hilbert 空间的闭球在连续线性算子下的像，它弱紧、有界且凸；$ell_1$ 中存在趋于 $0$ 的单射零序列不被任何 Hilbert 椭球包含。混合范数 Minkowski 不等式与 Blei 不等式则给出多线性 Bohnenblust–Hille 不等式：$k$-线性型的系数满足 $ell_(2k/(k+1))$ 范数不超过 $(sqrt(3))^(k-1)$ 乘以其在符号向量上的上确界。
