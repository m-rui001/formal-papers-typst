== 修正 Bessel 函数

第一类修正 Bessel 函数由超几何级数给出：对 $nu in bb(C)$ 与 $z in bb(C)$，$I_nu(z)$ 等于 $(z/2)^nu$ 乘以参数为 $nu+1$ 的零阶正则化超几何函数在 $(z/2)^2$ 处的值。整数阶时 $I_n$ 是整函数，满足 $I_n(-z) = (-1)^n I_n(z)$ 与 $I_(-n)(z) = I_n(z)$，并有 $I_n(z) = (-i)^n J_n(i z)$；一般阶时它在去掉负实轴的裂缝平面上全纯，沿正实轴与实函数 $I_nu(x)$ 一致。整数阶实函数在 $bb(R)$ 上光滑。第二类修正 Bessel 函数又称 Macdonald 函数，由 Schläfli 双曲积分给出。

#definition[Macdonald 函数][
对 $nu, x in bb(R)$，令
$ K_nu(x) = integral_0^infinity e^(-x cosh t) cosh(nu t) dif t . $
]

#theorem[可积域与基本性质][
对每个 $nu in bb(R)$，上述积分的被积函数在 $(0, infinity)$ 上可积当且仅当 $x > 0$。此时 $K_nu(x) > 0$ 且 $K_(-nu)(x) = K_nu(x)$；对 $0 < x <= y$ 有 $K_nu(y) <= K_nu(x)$，对 $0 <= mu <= nu$ 有 $K_mu(x) <= K_nu(x)$。此外 $K_nu$ 在 $(0, infinity)$ 上光滑且完全单调。
]
#proof[
$x > 0$ 时被积函数受 $e^(-x cosh t)$ 的双指数衰减控制，而 $x <= 0$ 时它在 $(0, infinity)$ 上不趋于零。其余断言由积分号下的比较得到，完全单调性则来自 Basset–Macdonald 表示中指数核的各阶导数符号。
]

两类函数都满足修正 Bessel 微分方程
$ z^2 y''(z) + z y'(z) - (z^2 + nu^2) y(z) = 0 , $
并由相邻阶递推相联系：
$ 2 nu I_nu(z) = z (I_(nu-1)(z) - I_(nu+1)(z)) , quad K_(nu+1)(x) - K_(nu-1)(x) = (2 nu)/x K_nu(x) . $
相应地 $I_nu'(z) = (I_(nu-1)(z) + I_(nu+1)(z))/2$，$K_nu'(x) = -(K_(nu-1)(x) + K_(nu+1)(x))/2$。实阶、实自变量时二者由 Macdonald 联络公式
$ 2 sin(pi nu) K_nu(x) = pi (I_(-nu)(x) - I_nu(x)) $
相联系，其 Wronskian 为 $I_nu(x) K_nu'(x) - I_nu'(x) K_nu(x) = -1/x$；由此可得严格的 Turán 型不等式 $K_nu(x)^2 < K_(nu-1)(x) K_(nu+1)(x)$。整数阶时 $I_n$ 由 Laurent 生成级数刻画：对 $t != 0$，
$ sum_(n in bb(Z)) I_n(z) t^n = exp(z (t + t^(-1))/2) . $

#theorem[积分表示][
设 $-1/2 < nu$。对任意 $z in bb(C)$ 有 Poisson 表示
$ I_nu(z) = (z/2)^nu / (Gamma(nu + 1/2) sqrt(pi)) integral_(-1)^1 e^(z s) (1 - s^2)^(nu - 1/2) dif s ; $
对 $x > 0$ 有 Basset–Macdonald 表示
$ K_nu(x) = 1/2 integral_0^infinity u^(nu - 1) e^(-(x/2)(u + u^(-1))) dif u ; $
整数阶时还有 Parseval 表示
$ I_n(z) = 1/pi integral_0^pi e^(z cos theta) cos(n theta) dif theta . $
]

#theorem[渐近与估计][
对任意 $nu in bb(R)$，当 $x -> infinity$ 时
$ K_nu(x) tilde.eq sqrt(pi/(2x)) e^(-x) , quad I_nu(x) tilde.eq e^x / sqrt(2 pi x) ; $
对 $nu > 0$ 有 $x^nu K_nu(x) -> 2^(nu-1) Gamma(nu)$ 当 $x -> 0^+$；固定 $z > 0$ 时
$ K_nu(z) tilde.eq sqrt(pi/(2 nu)) (e z/(2 nu))^(-nu) , quad nu -> infinity . $
对 $|nu| < s$ 有 Mellin 变换
$ integral_0^infinity x^(s-1) K_nu(x) dif x = 2^(s-2) Gamma((s - nu)/2) Gamma((s + nu)/2) . $
更精确地，对每个实阶存在常数 $C > 0$，使 $x >= 1$ 时
$ abs(K_nu(x) - sqrt(pi/(2x)) e^(-x) (1 + (4 nu^2 - 1)/(8x))) <= C x^(-5/2) e^(-x) , $
且对数导数满足 $abs(K_nu'(x)/K_nu(x) + 1 + 1/(2x)) <= C/x^2$。
]
#proof[
各式的首项分别由 Laplace 方法、Schläfli 积分的端点展开与 Stirling 公式给出；Mellin 变换由 Basset–Macdonald 表示逐项积分得到。
]

此外有对阶一致的估计：当 $x >= 1$ 时 $e^(-x-1)/sqrt(x) <= K_nu(x)$ 且 $1/K_nu(x) <= e sqrt(x) e^x$；对任意 $x > 0$ 有 $K_nu(x) <= sqrt(2 pi / x) e^(-x + nu^2/(2x))$。$I_nu$ 的大阶渐近由 Debye 指数 $eta(z) = sqrt(1 + z^2) + log(z/(1 + sqrt(1 + z^2)))$ 控制：在正紧区间上一致地 $|log I_nu(nu z) - nu eta(z)| = O(log nu)$。

#proposition[修正 Bessel 比值][
设 $-1/2 <= nu$，令 $A_nu(kappa) = I_(nu+1)(kappa)/I_nu(kappa)$，并令 $A_nu(0) = 0$。则 $A_nu$ 是 $bb(R)$ 上严格递增的实解析函数，值域为 $(-1, 1)$，且在 $kappa != 0$ 处满足 Riccati 方程
$ A_nu'(kappa) = 1 - (2 nu + 1)/kappa A_nu(kappa) - A_nu(kappa)^2 . $
]
#proof[
把微分方程与相邻阶递推代入商的求导公式即可；严格单调性与值域由 Poisson 表示给出的 $|A_nu| < 1$、$A_nu' > 0$ 及 $kappa -> infinity$ 时的极限 $1$ 得到。
]

对 $nu >= 0$ 与 $x > 0$，比值满足根式下界 $x/((nu + 1) + sqrt((nu + 1)^2 + x^2)) < A_nu(x)$，而去奇异化的商 $A_nu(x)/x$ 在 $(0, infinity)$ 上严格递减。于是 $A_nu$ 把 $bb(R)$ 双射到 $(-1, 1)$，其反函数仍实解析且在原点处的导数为 $2(nu+1)$；基准情形为 $A_(-1/2)(kappa) = tanh kappa$。

对 $x > 0$ 有半整数闭式 $K_(1/2)(x) = sqrt(pi/(2x)) e^(-x)$、$I_(-1/2)(x) = sqrt(2/(pi x)) cosh x$ 与 $I_(3/2)(x) = sqrt(2/(pi x))(cosh x - (sinh x)/x)$。

阶导数可由 Schläfli 积分关于参数求导得到：$(partial K_nu(x))/(partial nu) = integral_0^infinity e^(-x cosh t) t sinh(nu t) dif t$，在 $nu = 1/2$ 处其值由指数积分 $E_1(2x)$ 表出。复阶、复自变量的理论同样成立：$K_nu$ 在右半平面全纯，并对 $op("Re") w > 0$ 有 $(2 pi r w)^(1/2) e^(-r w) I_nu(r w) -> 1$ 当 $r -> infinity$；在裂缝平面上 $K_nu$ 由弯曲轮廓的 Schläfli 积分延拓，满足 Schwarz 反射，整数阶时其单值化分支沿 $w arrow.r w + m pi i$ 的变化由 $I_n(e^w)$ 的项给出。纯虚阶的 $K_(i r)$ 由 Schläfli 余弦积分定义，满足 $K_(i r)(y) = K_0(y)$ 于 $r = 0$、关于 $r$ 为偶函数，且
$ abs(K_(i r)(y)) <= K_0(y) <= sqrt(pi/(2y)) e^(-y) ; $
它满足方程 $y^2 K_(i r)''(y) + y K_(i r)'(y) - (y^2 - r^2) K_(i r)(y) = 0$，因而 $sqrt(y) K_(i r)(c y)$ 是双曲 Laplace 算子的特征模，特征值为 $-(r^2 + 1/4)$。其小参数展开的主项由 $Gamma(1 + i r)$ 的相位决定，余项为 $O(y^2)$。

#remark[复平面上的进一步性质][
对实阶 $nu$，$K_nu$ 在右半平面上无零点，并在开第一象限内满足 Pick 正性 $op("Im")(w K_nu(w)/K_(nu+1)(w)) > 0$；同一区域内有 Hankel 联络 $K_nu(w) = -(pi i)/2 e^(-i pi nu/2) H_nu^((2))(-i w)$。实阶 $nu$ 与 $op("Re") z > 0$ 时 Lommel 交叉乘积恒等式 $I_nu(z) K_(nu+1)(z) + I_(nu+1)(z) K_nu(z) = 1/z$ 仍然成立。
]

应用方面，Yukawa 核的 Fourier 余弦变换由 $K_0$、$K_1$ 给出，例如
$ integral_0^infinity e^(-alpha sqrt(p^2 + beta^2))/sqrt(p^2 + beta^2) cos(gamma p) dif p = K_0(beta sqrt(alpha^2 + gamma^2)) ; $
有限区间上的核 $I_0(K sqrt(a^2 - u^2))$ 的 Fourier 变换有闭式 $2 sinh(a R)/R$，其中 $R^2 = K^2 - theta^2$；比值 $K_nu(sqrt(x))/(sqrt(x) K_(nu+1)(sqrt(x)))$ 是 Stieltjes 函数，其谱密度由 $J_(nu+1)$ 与 $Y_(nu+1)$ 的平方和给出；一维电报方程的基本解由 $I_0$ 与 $I_1$ 构成，并在抛物缩放下收敛到高斯热核。
