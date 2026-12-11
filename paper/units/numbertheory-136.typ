== 黎曼–西格尔相位、近似函数方程与 Nyman–Beurling 判别

设 $theta(t) = op("Im") log Gamma(frac(1, 4) + frac(i t, 2)) - frac(t, 2) log pi$ 为黎曼–西格尔相位，$Z(t) = e^(i theta(t)) zeta(frac(1, 2) + i t)$ 为 Hardy 的 $Z$-函数。记函数方程的对称乘子
$ chi(s) = 2^s pi^(s - 1) sin(frac(pi s, 2)) Gamma(1 - s) $，
则 $zeta(s) = chi(s) zeta(1 - s)$，在临界线上有 $chi(frac(1, 2) + i t) = e^(-2 i theta(t))$，且 $chi'(frac(1, 2) + i t) = -2 theta'(t) chi(frac(1, 2) + i t)$。

#lemma[相位的导数及其渐近展开][
相位 $theta$ 在 $bb(R)$ 上光滑，其导数连续，并且
$ theta'(t) = frac(1, 2) op("Re") psi(frac(1, 4) + frac(i t, 2)) - frac(1, 2) log pi $，
其中 $psi$ 为双伽马函数。对每个 $r >= 0$，当 $t -> infinity$ 时
$ theta'(t) = frac(1, 2) log frac(t, 2 pi) + sum_(j=1)^r c_j t^(-2 j) + O(t^(-(2 r + 1))) $，
其中 $c_j = frac((1 - 2^(1 - 2 j)) (-1)^j B_(2 j), 4 j)$ 恒为负。又存在常数 $C$，使在带域 $frac(1, 4) <= op("Re") s <= frac(3, 4)$、$op("Im") s >= 4$ 上有
$ norm(chi(s)) <= C (op("Im") s)^(frac(1, 2) - op("Re") s) $。
]
#proof[把双伽马函数的任意阶 Euler–Maclaurin 展开限制到虚轴，再用反射公式与倍元公式改写成 $psi(1/4 + i t/2)$ 的实部，逐项比较即得；乘子的界是 Stirling 公式的推论。]

临界带内的估计由 van der Corput 型振荡积分界驱动：若权函数 $g$ 的绝对值不超过 $M$、全变差不超过 $V$，则当一阶导数单调且绝对值不小于 $lambda$ 时，积分被 $(M + V)/lambda$ 控制，当二阶导数绝对值不小于 $m$ 时被 $(M + V)/sqrt(m)$ 控制。将它们与二阶 Euler–Maclaurin 表示及 Fourier 正弦积分展开结合，得到

#theorem[未光滑的近似函数方程][
余项
$ R_N(s) = zeta(s) - sum_(n=1)^N n^(-s) - chi(s) sum_(n=1)^N n^(-(1 - s)) $
在临界带 $0 < op("Re") s < 1$ 内全纯。存在绝对常数 $C$、$T_0$，使当 $frac(1, 4) <= op("Re") s <= frac(3, 4)$、$t = op("Im") s >= T_0$ 且 $abs(N - sqrt(t / (2 pi))) <= frac(3, 2)$ 时，$norm(R_N(s))$ 与 $norm(R_N'(frac(1, 2) + i t))$ 都有 $t$ 的负幂次界。
]
#proof[把余项写成周期 Bernoulli 函数给出的积分并用函数方程对偶，再以两类 van der Corput 估计控制振荡积分；导数的界由 Cauchy 积分公式在半径为常数的圆上得到。]

沿临界线求导即得 Moser 的导数近似：对 $T >= T_0$ 与 $t in [T, T + sqrt(T)]$，记 $P = sqrt(T/(2 pi))$，则 $Z'(t)$ 等于以 $n^(-1/2)$ 与相位导数加权的正弦和这一主项，加上 $op("Re") R_N'(frac(1, 2) + i t)$ 型的余项。主项中的加权 Dirichlet 多项式服从 $O(T^(1/6) log^2 T)$ 型估计，其来源是相位改写 $n^(-i t) = e^(-frac(i t, 2 pi) log n)$ 与二进指数和的 $(1/6, 2/3)$ 型 van der Corput 界。

现在转向 Hardy 空间一侧。设 $H^2(bb(D))$ 为单位圆盘上的 Hardy 空间，$e_n(z) = z^n$ 为其标准正交基。幂膨胀 $T_n f(z) = f(z^n)$ 是等距算子；Noor 的加权复合算子 $W_n$ 由半共轭关系 $T_n (I - S) = (I - S) W_n$ 刻画，其中 $S$ 为移位算子。向量 $1 - z$ 在半群 ${W_n}$ 下完备，而对任何非零 $f$，$W_1 f, dots, W_N f$ 线性无关。

#definition[Noor 的对数函数与子空间][
对 $k >= 1$，
$ h_k(z) = frac(1, 1 - z) log frac(1 - z^k, k (1 - z)) $
属于 $H^2(bb(D))$，其第 $n$ 个 Taylor 系数为 $H_n - H_(floor(n/k)) - log k$，其中 $H_n$ 为调和数。记 $cal(N)$ 为 $lr(\{ h_k : k >= 2 \})$ 的线性张成，$overline(cal(N))$ 为其闭包。
]

在临界线上 Mellin 测度就是 Lebesgue 测度，因此 $H^2(bb(D))$ 等距地实现为 $L^2((0, infinity))$ 中由 Haar 阶梯函数张成的闭子空间：$e_n$ 对应区间 $(0, 1/n]$ 上乘以 $n^(1/2)$ 的特征函数，而 $h_k$ 对应阶梯函数
$ rho_k(x) = floor(x^(-1)) - k floor((k x)^(-1)) $。
它的 Mellin 变换在整个右半平面收敛，且当 $op("Re") s > 0$、$s != 1$ 时
$ cal(M) rho_k (s) = frac(1 - k^(1 - s), s) zeta(s) $。
对 $op("Re") s > frac(1, 2)$、$s != 1$ 记 $g_s in H^2(bb(D))$ 为相应的检验向量，则有配对恒等式
$ chevron.l g_s, h_k chevron.r = -frac(1 - k^(1 - s), 1 - s) zeta(s) $。

#theorem[Báez-Duarte–Bagchi–Noor 完备性定理][
黎曼猜想成立，当且仅当 $overline(cal(N)) = H^2(bb(D))$；也当且仅当 $overline(cal(N))$ 中存在非零的 $cal(W)$-循环向量。
]
#proof[若 $zeta(s) = 0$，配对恒等式表明 $g_s$ 与所有 $h_k$ 正交，稠密性便迫使 $g_s = 0$，矛盾，故稠密性推出临界带右半无零点。反向由 Mellin 实现与阶梯函数族在 $L^2$ 中的逼近性质给出；循环向量与稠密性的等价则来自半群的乘性结构。]

另一方面，对每个 $q >= 2$，$lr(\{ h_(q^(m + 1)) : m >= 0 \})$ 的闭线性张成是 $H^2(bb(D))$ 的真子空间，二进情形 $q = 2$ 尤为如此。

最后设
$ E(t) = integral_0^t abs(zeta(frac(1, 2) + i u))^2 dif u - M(t) $
为临界线二次矩的余项，并定义复 Laplace 变换
$ cal(L)(delta, alpha) = integral_0^infinity E(t) e^(-(delta + i alpha) t) dif t $，其中 $delta > 0$。

#proposition[余项的 Laplace 能量估计][
对每个 $delta > 0$，函数 $E(t)^2 e^(-2 delta t)$ 在 $(0, infinity)$ 上可积，且对任意 $a <= b$ 有
$ integral_a^b norm(cal(L)(delta, alpha))^2 e^(-alpha^2) dif alpha <= 2 pi integral_0^infinity E(t)^2 e^(-2 delta t) dif t $。
若进一步 $E(T) = o(T^(1/4))$，则当 $delta -> 0^+$ 时右端为 $o(delta^(-3/2))$，并且
$ integral_(sqrt(delta))^((3/2) sqrt(delta)) norm(cal(L)(delta, alpha))^2 dif alpha = o(delta^(-3/2)) $。
]

借助参数 $w(z) = 2 pi i (e^(-i z) - 1)$，$cal(L)$ 在 $z = delta + i alpha$ 处的值可与 $Gamma(s) zeta(s)^2 e^(-s log w(z))$ 沿 $op("Re") s = -frac(1, 2)$ 的竖直 Mellin 积分相比，误差为 $O(log(1/delta))$，对 $0 < delta < frac(1, 16)$、$delta <= alpha <= frac(1, 2)$ 一致。该竖直积分又由函数方程与 Gamma 函数的 Mellin 反演化成 Voronoi 型指数级数
$ i frac(4 pi^2, w) sum_(m, n >= 1) e^(-4 pi^2 m n / w) $，
误差为 $O(norm(w)^(1/2))$；由此存在常数 $c > 0$ 与 $delta_0 > 0$，使当 $delta < delta_0$ 且 $sqrt(delta) <= alpha <= frac(3, 2) sqrt(delta)$ 时，该竖直积分的模不小于 $c delta^(-1/2)$。
