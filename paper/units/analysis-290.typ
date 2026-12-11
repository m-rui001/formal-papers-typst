== 群上的 D-序列、弱 Schatten 类与迹公式

设 $G$ 为可测群，$mu$ 为其上的测度。

#definition[D-序列与 D'-序列][
$G$ 上的一个 D-序列是单调递减的可测集列 $(U_k)_(k in bb(N))$，其中每个 $U_k$ 具有正且有限的测度，并且存在与 $k$ 无关的常数 $C > 0$ 使
$ mu(U_k U_k^(-1)) <= C mu(U_k) . $
若 $G$ 还是拓扑群，且 $U_k$ 最终落入单位元的任何邻域之内，则称该序列为 D'-序列。
]

两个 D-序列（相应地，两个 D'-序列）在乘积群 $G times H$ 上关于乘积测度仍给出 D-序列（相应地 D'-序列），且开性与对称性在取乘积时保持。固定一个 D-序列 $U$，对取值于赋范空间的函数 $f$ 定义其极大函数
$ M_U f(x) = sup_(k in bb(N)) frac(1, mu(x U_k)) integral_(x U_k) norm(f(y)) dif mu(y) , $
其值取在 $[0, infinity]$ 中。

#theorem[D-序列的极大不等式][
设 $G$ 上的乘法映射联合可测，$mu$ 左不变且 $sigma$-有限。若 $norm(f)$ 可测，则 $M_U f$ 可测，并且对每个 $t > 0$，
$ t mu(lr(\{ x in G | t < M_U f(x) \})) <= C integral_G norm(f(y)) dif mu(y) . $
当 $1 < p < infinity$ 时还有强型估计 $norm(M_U f)_(L^p) <= C_p norm(f)_(L^p)$。
]
#proof[
对超水平集施行 Vitali 型覆盖：从该集合中选出可数个点，使相应的平移 $y U_(k(y))$ 两两不交，而它们的加倍平移覆盖整个超水平集。代入加倍条件并对被选中的集合求和即得弱型估计；$L^infinity$ 端点显然，再由 Marcinkiewicz 插值得到强型结论。
]

现在设 $U$ 为 D'-序列，$f : G -> E$ 取值于实赋范空间。称 $x in G$ 为 $f$ 的 D'-正则点，如果平移平均
$ frac(1, mu(x U_k)) integral_(x U_k) f(y) dif mu(y) $
在 $k -> infinity$ 时收敛。$f$ 沿 $U$ 的光滑化在正则点处取上述极限，在其余点处取零。正则性与光滑化都只依赖于 $f$ 的几乎处处等价类；对 Borel 可测函数，正则点集是 Borel 集，而强可测函数的光滑化本身是 Borel 可测的。

#theorem[D'-序列的 Lebesgue 微分定理][
设 $f : G -> E$ 局部可积。则对 $mu$-几乎处处的 $x in G$，
$ lim_(k -> infinity) frac(1, mu(x U_k)) integral_(x U_k) norm(f(y) - f(x)) dif mu(y) = 0 , $
从而几乎处处的点都是 D'-正则点，且 $f$ 与其光滑化几乎处处相等。
]

转向算子理想。设 $E, F$ 为 Hilbert 空间，$T : E -> F$ 为连续线性算子，$a_n(T)$ 为其第 $n$ 个奇异值。

#definition[弱 Schatten 类][
对 $p > 0$ 令
$ norm(T)_(p, infinity) = sup_(n >= 0) (n+1)^(1/p) a_n(T) , $
并以 $cal(S)_(p, infinity)$ 表示使该量有限的算子全体，其可分子空间记为 $cal(S)^0_(p, infinity)$。相应的上、下渐近泛函为
$ Lambda_p(T) = limsup_(n -> infinity) (n+1)^(1/p) a_n(T) , quad lambda_p(T) = liminf_(n -> infinity) (n+1)^(1/p) a_n(T) . $
]
以 $N(t; T)$ 记 $T$ 的奇异值中不小于 $t$ 的个数，则有计数函数刻画
$ norm(T)_(p, infinity) = sup_(t > 0) t N(t; T)^(1/p) , quad Lambda_p(T) = limsup_(t -> 0^+) t N(t; T)^(1/p) , $
而 $Lambda_p(T)^p$ 正是 Birman–Solomyak 意义下的渐近泛函。Gram 恒等式
$ norm(T^* T)_(p/2, infinity) = norm(T)_(p, infinity)^2 , quad Lambda_(p/2)(T^* T) = Lambda_p(T)^2 $
说明这些量对取 Gram 算子是相容的。

在完备 Hilbert 空间上，每个迹类算子都是 Hilbert–Schmidt 算子。若 $A_n$ 强收敛于 $B$，则对每个 Hilbert–Schmidt 算子 $T$，
$ norm((A_n - B) T)_(op("HS")) -> 0 , $
而对迹类的 $T$，相应地有迹范数收敛与 $op("tr")(A_n T) -> op("tr")(B T)$。在 $L^2(mu)$ 上，$L^infinity$ 符号给出的乘法算子在符号有界且几乎处处收敛时强连续；左乘核 $rho(x) K(x,y)$ 的 $L^2$ 范数不超过 $norm(rho)_infinity norm(K)$，秩一核 $u(x) overline(v(y))$ 的 $L^2$ 范数恰为 $norm(u) norm(v)$，其 Hilbert–Schmidt 积分算子就是秩一算子。若 $mu$ 为 $sigma$-有限测度，则 $L^2(mu)$ 上的每个迹类算子都由唯一的 $L^2(mu times mu)$ 核表示，并具有在 $L^2$ 中无条件收敛的 Schmidt 展开 $K = sum_i sigma_i u_i(x) overline(e_i(y))$，其中 $(sigma_i)$ 非负可和。

#theorem[Brislawn 迹公式][
设 $G$ 为局部紧、第二可数的拓扑群，$mu$ 为其上局部有限的左不变测度，$U$ 为 $G$ 上的 D'-序列。设 $T$ 为 $L^2(mu)$ 上的迹类算子，$K$ 为其唯一的 $L^2(mu times mu)$ 核，$tilde(K)$ 为 $K$ 沿 $U$ 的自乘积序列的光滑化。则 $K$ 的乘积极大函数在对角线上几乎处处有限，几乎处处的对角点都是 $K$ 的正则点，对角函数 $x |-> tilde(K)(x,x)$ 可积，且
$ integral_G norm(tilde(K)(x,x)) dif mu(x) <= norm(T)_1 , quad op("tr")(T) = integral_G tilde(K)(x,x) dif mu(x) . $
对任意 $rho in L^infinity(mu)$，还有
$ op("tr")(M_rho T) = integral_G rho(x) tilde(K)(x,x) dif mu(x) . $
]
#proof[
将 $K$ 写成 Schmidt 展开并对展开式逐项取乘积平移平均；乘积 D-序列的极大函数控制逐项求和，使极限与求和可以交换。对角光滑化的可积性由极大不等式给出，迹的等式则由强收敛下迹的连续性取极限得到。乘子情形归结为光滑化与连续 $L^infinity$ 左乘法在极大函数有限之点处的交换。
]

#corollary[连续核的情形][
若核 $K$ 与某个连续函数 $k_0 : G times G -> bb(C)$ 几乎处处相等，则 $tilde(K) = k_0$ 处处成立，此时
$ op("tr")(T) = integral_G k_0(x,x) dif mu(x) , quad op("tr")(M_rho T) = integral_G rho(x) k_0(x,x) dif mu(x) , $
并且 $integral_G norm(k_0(x,x)) dif mu(x) <= norm(T)_1$。
]
