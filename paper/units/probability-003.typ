== 赋范空间上的正则变化与二元分数阶布朗运动

记正部幂函数 $u_+^beta$ 在 $u > 0$ 时等于 $u^beta$，在 $u <= 0$ 时等于 $0$。对 $0 < H < 1$，令
$ K_t^+(x) = (t - x)_+^(H - 1/2) - (-x)_+^(H - 1/2) $
并称之为因果移动平均核；因果核与其时间反转核 $K_t^-$ 之差称为良平衡核。两者分别乘以归一化常数
$ c_H = sqrt(Gamma(2 H + 1) sin(pi H)) / Gamma(H + 1/2) $
以及由 Euler 反射公式确定的对应常数，即得尺度为 $sigma$ 的分数阶布朗运动核；这两个常数在 $0 < H < 1$ 时均为正。

#lemma[分数阶积分][
  对 $beta > -1$ 与实部为正的复数 $z$，有 $ integral_0^infinity u^beta e^(- z u) dif u = Gamma(beta + 1) z^(-(beta + 1)) $。对 $0 < p < 2$ 与 $x >= 0$，
  $ integral_0^infinity (1 - cos(x y)) y^(-p-1) dif y = x^p pi / (2 Gamma(p + 1) sin(pi p / 2)) $，
  而对 $a > 0$ 有 $ integral_0^infinity (sin(a y) - a sin y) / y^2 dif y = - a log a $。在 $p = 1$ 时三重差分的相应积分为
  $ integral_0^infinity (sin((t - s) y) - sin(t y) + sin(s y)) / y^2 dif y = -(t - s) log abs(t - s) + t log abs(t) - s log abs(s) $。
]

对每个 $t$，因果核与良平衡核都属于 $L^2(bb(R))$。以 $e^(-epsilon u) u_+^beta$ 取代 $u_+^beta$ 得到的阻尼核在 $epsilon -> 0^+$ 时按 $L^2$ 范数收敛于原核，故可在 $L^1 inter L^2$ 中取 Fourier 变换再取极限；Plancherel 定理于是把时域内积改写为 $(0, infinity)$ 上的调和型谱积分。

取两个独立的预布朗运动，把 $phi in L^2(bb(R))$ 分成正、负半轴两部分，可定义双侧 Wiener 积分 $I(phi)$。它是到 $L^2(P)$ 的线性等距，均值为零，协方差为 $L^2(bb(R))$ 内积。

#definition[移动平均二元分数阶布朗运动][
  设 $0 < H_1, H_2 < 1$，$sigma_1, sigma_2 > 0$，$rho in bb(R)$。在两个独立的双侧 Wiener 概率空间的乘积上令
  $ Z_1(t) = I_1(K_(sigma_1, H_1, t)), quad Z_2(t) = rho I_2(K_(sigma_2, H_2, t)) $，
  其中核取因果型或良平衡型。过程 $(Z_1(t), Z_2(t))_(t in bb(R))$ 称为移动平均二元分数阶布朗运动，其差分 $b(n) = Z(n + 1) - Z(n)$ 称为离散时间二元分数阶 Gauss 噪声。
]

#theorem[协方差结构][
  上述过程的各时刻边缘均值为零，分量自协方差即通常的分数阶布朗运动协方差。互协方差具有显式闭式：它等于 $sigma_1 sigma_2 / 2$ 乘以若干项 $w(u) abs(u)^(H_1 + H_2)$ 的组合，权函数 $w$ 由对称互相关系数 $rho_(12)$ 与时间反转不对称系数 $eta_(12)$ 构成；当 $H_1 + H_2 = 1$ 时权函数含对数因子 $log abs(u)$，其余情形由幂函数因子代替。离散噪声的互协方差满足滞后反射对称，即把 $h$ 换成 $-h$ 相当于交换 $(H_1, sigma_1)$ 与 $(H_2, sigma_2)$。当 $h -> infinity$ 时
  $ op("Cov")(b_1(n + h), b_2(n)) = C h^(H_1 + H_2 - 2) + o(h^(H_1 + H_2 - 2)) $，
  其中常数 $C$ 有显式表达，此结论对 $H_1 + H_2 = 1$ 同样成立。
]

#proof[
  协方差由 Wiener 积分的等距性化为核的 $L^2$ 内积，再用 Plancherel 等价写成谱积分；分数阶积分公式给出各项的精确值，对数情形来自三重差分积分在 $p = 1$ 处的取值。滞后反射对称是核的变量替换，大滞后渐近由权函数的幂律展开得到。
]

#theorem[谱表示][
  对 $H_1, H_2 in (0, 1)$，存在 $(-pi, pi]$ 上可积的互谱密度 $f$，使 $f$ 的第 $h$ 个 Fourier 矩等于滞后 $h$ 的互协方差。谱密度由 $2 pi bb(Z)$ 周期化级数乘以因子 $abs(1 - e^(- i mu))^2$ 给出。当 $H_1 + H_2 < 1$ 时互协方差在 $bb(Z)$ 上可和，此时谱密度在 $mu in.not 2 pi bb(Z)$ 处逐点等于其 Fourier 级数；当 $mu -> 0$ 时，谱密度及其对角情形 $H_1 = H_2 = H$ 均呈幂律渐近。
]

#proof[
  周期化级数对每个频率绝对收敛，乘以差分因子后给出可积函数；Fourier 矩与互协方差的一致性由核的 Fourier 变换逐项积分得到，可和情形再用 Fourier 级数反演。
]

以下设 $E$ 为实赋范空间。称测度 $mu$ 在零之外有限，如果 $mu({0}) = 0$ 且对每个 $r > 0$ 有 $mu(lr(\{ x | norm(x) >= r \})) < infinity$；称 $mu$ 在零之外具有指标 $alpha$ 的齐次性，如果对 $t > 0$ 与不含零的可测集 $A$ 有 $mu(t A) = t^(-alpha) mu(A)$。这样的测度是 $sigma$ 有限的，且至多可数个以零为心的球面具有正测度。

#definition[$M_0$ 收敛][
  设 $mu_i$ 为 $E$ 上的测度族，$l$ 为指标集上的滤子。称 $mu_i$ 沿 $l$ 在 $M_0$ 中收敛到 $mu$，如果 $mu$ 在零之外有限，$mu_i$ 最终在零之外有限，并且对每个在零的某邻域上为零的有界连续函数 $f$，有 $ integral f dif mu_i -> integral f dif mu $。
]

#theorem[$M_0$ 收敛的刻画][
  设 $E$ 的开集可测且 $l$ 可数生成。则 $mu_i$ 在 $M_0$ 中收敛到 $mu$，当且仅当 $mu$ 与最终的 $mu_i$ 在零之外有限，且对每个远离零、边界为 $mu$ 零测的可测集 $A$ 有 $mu_i(A) -> mu(A)$。此外，若 $f$ 有界可测、在 $norm(x) < r$ 上为零并在 $mu$ 几乎处处连续，则 $ integral f dif mu_i -> integral f dif mu $。
]

#proof[
  正向由边界零测集逼近得到；反向用紧支撑截断函数在可数生成的滤子下逼近指示函数。
]

设 $X$ 为取值于 $E$ 的随机元，$alpha > 0$，$b_n -> infinity$。称 $X$ 沿 $b$ 正则变化，如果随机元 $b_n^(-1) X$ 的分布限制在 $E without {0}$ 上所得的测度族（可再乘以常数）在 $M_0$ 中收敛到某个非零、在零之外有限且齐次指标为 $alpha$ 的测度 $mu$。

#theorem[极坐标表示][
  设 $E$ 可分。齐次测度 $mu$ 可分解为尺度因子 $c$、单位球面 $S$ 上的概率测度 $Gamma$ 与尾部指数为 $alpha$ 的 Pareto 测度的乘积，即对 $t > 0$ 与球面 Borel 集 $B$ 有
  $ mu(lr(\{ x | norm(x) > t, x / norm(x) in B \})) = c t^(-alpha) Gamma(B) $。
  反之，沿 $b$ 的正则变化等价于相应的极坐标测度弱收敛，即 $P(norm(X) / b_n > t, X / norm(X) in B) -> c t^(-alpha) Gamma(B)$。
]

#proof[
  把 $mu$ 限制在 $norm(x) > 1$ 上并投影到球面，归一化后得到 $Gamma$；径向部分由齐次性唯一确定为 Pareto 测度，反向命题由 $M_0$ 收敛在球面与径向坐标上的分解得到。
]

Pareto 测度在 $(0, infinity]$ 上由密度 $alpha r^(-alpha-1)$ 给出，它局部有限且单点质量为零；$(0, infinity]$ 上的淡收敛可由所有上闭射线 $[r, infinity]$ 上的测度收敛来刻画。随机局部有限测度依概率淡收敛到确定性极限，等价于对每个紧支撑连续函数的积分依测度收敛。二阶矩泛函在有界区间上关于淡收敛连续，在无界区间上则不然。

#example[无穷维现象][
  在 $ell^2$ 中，$delta_(e_0 + e_(n+1)/(n+1))$ 在 $M_0$ 中收敛到 $delta_(e_0)$，而标准正交基上的 Dirac 测度虽然都在零之外有限，却不收敛到任何 Borel 测度。
]
