== 渐近分析的基本工具

在渐近估计中最常用的比较是相对误差。设 $alpha$ 为集合，$l$ 为其上的滤子，$f, g : alpha -> bb(R)$，$epsilon >= 0$。称 $f$ 沿 $l$ 与 $g$ 相对 $epsilon$-渐近接近，若 $g$ 最终非零且 $ op("limsup")_l abs(f(x)/g(x) - 1) <= epsilon $；取 $epsilon = 0$ 即得通常的渐近等价。该关系在分部求和下保持：若 $f$ 与 $g$ 相对 $epsilon$-渐近接近，则它们的加权和仍相对 $epsilon$-渐近接近，这给出 Cesàro–Stolz 型判别法的定量版本。作为直接应用，$alpha >= 0$ 时 $sum_(k=0)^(n-1) k^alpha tilde.eq n^(alpha+1)/(alpha+1)$，调和和 $sum_(k=1)^(n-1) 1/k tilde.eq log n$；若 $x(k)$ 最终夹在 $(1 - epsilon) a_"lo"(k)$ 与 $(1 + epsilon) a_"hi"(k)$ 之间，而 $a_"lo", a_"hi" tilde.eq r/k$，则 $sum_(k<n) x(k) tilde.eq r log n$，对数尺度的子列转移与连续时间更新过程的内插有相应的变体。

#definition[缓变与正则变化][
  设 $L, f : bb(R) -> bb(R)$。称 $L$ 在 $+infinity$ 处缓变，若 $L$ 最终为正且对每个 $c > 0$ 有 $L(c x)/L(x) -> 1$。称 $f$ 在 $+infinity$ 处以指数 $rho$ 正则变化，若 $f$ 最终为正且对每个 $c > 0$ 有 $f(c x)/f(x) -> c^rho$。在 $0^+$ 处把 $x -> +infinity$ 换成 $u -> 0^+$ 即得相应概念。
]

$f$ 以指数 $rho$ 正则变化当且仅当 $x^(-rho) f(x)$ 缓变，且指数由 $f$ 唯一确定。二阶情形设辅助函数 $A$ 最终非零且 $abs(A)$ 以指数 $tau != 0$ 正则变化；称 $f$ 具有一阶指数 $gamma$、二阶指数 $tau$、辅助函数 $A$ 的二阶正则变化，若 $f$ 最终为正，且对每个 $x > 0$，比值 $(f(x t)/f(t) - x^gamma)/A(t)$ 在 $t -> +infinity$ 时有有限极限。

#theorem[Karamata 一致收敛定理与 Potter 界][
  设 $L$ 为 Borel 可测的缓变函数，$0 < a <= b$，则当 $x -> +infinity$ 时 $L(c x)/L(x) -> 1$ 关于 $c in [a, b]$ 一致成立。对 Borel 可测、以指数 $rho$ 正则变化的 $f$ 及任意 $delta > 0$，存在 $A > 0$ 与 $T > 0$，使当 $x, y >= T$ 时
  $ f(y)/f(x) <= A (y/x)^rho max((y/x)^delta, (y/x)^(-delta)) $。
  特别地，$x^epsilon L(x) -> +infinity$ 对每个 $epsilon > 0$ 成立。
]

#proof[在紧区间上取有限覆盖并利用可测性排除病态情形即得一致收敛；Potter 界由单位步长与分数步长的次可加增长界拼出。指数函数不满足任何指数的 Potter 界。]

若二阶指数 $tau < 0$ 且 $A$ Borel 可测，则 $f$ 本身以指数 $gamma$ 正则变化，$A(t) -> 0$，$A(x t)/A(t) -> x^tau$，并存在 $c > 0$ 使 $(f(t)/(c t^gamma) - 1)/A(t) -> 1/tau$；反之，幂律余项展开与正则辅助函数也推出二阶正则变化。序列情形通过逐段常值延拓与连续情形互相转化：$u_n$ 以指数 $rho$ 正则变化当且仅当 $x |-> u_(floor(x))$ 是同指数的正则变化函数。Bojanic–Seneta 定理给出 $u_(n+1)/u_n -> 1$，并且 $u$ 正则变化当且仅当它渐近等价于满足 $n(1 - v_(n-1)/v_n) -> rho$ 的正序列 $v$。当 $rho > -1$ 时有离散 Karamata 定理 $sum_(k=1)^n u_k tilde.eq n u_n/(rho+1)$，部分和序列以指数 $rho+1$ 正则变化。有限滞后次指数权是指在 $[0, infinity)$ 上连续、严格为正且对每个 $theta > 0$ 满足 $gamma(t - theta)/gamma(t) -> 1$ 的函数；其对数提升 $t |-> gamma(log t)$ 缓变，滞后比在紧区间上一致收敛，且对 $alpha > 0$ 有 $integral_0^t e^(-alpha(t-s)) gamma(s) dif s tilde.eq gamma(t)/alpha$。此类权对倒数、和、逐点最大、滑动平均与尾积分封闭。

#theorem[幂和与双曲十字][
  对 $alpha > -1$ 存在 $C > 0$，使 $sum_(k=a)^b k^alpha <= C b^(alpha+1)$ 对一切 $1 <= a <= b$ 成立；对 $alpha = -1$ 有 $sum_(k=a)^b k^(-1) <= 1 + log(b/a)$；对 $alpha < -1$ 有 $sum_(k >= A) k^alpha <= C A^(alpha+1)$（$A >= 1$）。半整数平移的和式满足同样的界。二维双曲十字格点集
  $ cal(H)(r_1, r_2, n, gamma) = lr(\{ (p_1, p_2) in bb(N)^2 | r_1 <= p_1 <= n, r_2 <= p_2 <= n, p_1 p_2^gamma <= n \}) $
  在 $gamma > 1$ 时满足 $abs(cal(H)(r_1, r_2, n, gamma)) <= C n$，在 $gamma = 1$ 时满足 $abs(cal(H)(r_1, r_2, n, 1)) <= C n log n$；其平移加权双重和依外层指数的临界情形分别由 $C n^2$、$C n^2 log n$ 与 $C n^(2+c)$ 控制。有限和与无条件无穷和的离散 Hölder 不等式（含 $s = 1$ 的端点）均成立。
]

#proof[对 $k^alpha$ 作积分比较并在端点处截断；双曲十字按 $p_2$ 分层，层内用一维幂和界，临界指数处单独处理对数因子。]

#theorem[Euler–Maclaurin 展开][
  设 $phi in C^1([0, 1])$，$beta in [0, 1]$，则
  $ sum_(k=0)^(n-1) phi((k + beta)/n) = n integral_0^1 phi(x) dif x + B_1(beta)(phi(1) - phi(0)) + o(1) $；
  对仿射函数等式精确成立，$phi(x) = x^2$ 时余项恰为 $B_2(beta)/n$。对 $zeta$ 函数，任意 $r >= 1$、$s != 1$ 且 $op("Re")(s) > 1 - 2r$，有
  $ zeta(s) = sum_(n=1)^(N-1) n^(-s) + N^(1-s)/(s - 1) + frac(1, 2) N^(-s) + sum_(k=1)^r frac(B_(2k), (2k)!) (s)_(2k-1) N^(-s-2k+1) + R_r(s, N) $，
  其中 $(s)_(2k-1)$ 为上升阶乘，余项有显式界。扇形情形：若 $f$ 在 $lr(\{0\}) union Sigma_theta$ 的开邻域上全纯，且直至 $N + 1$ 阶导数满足二次衰减，则对任意实平移 $a$，$sum_(m=0)^infinity f(z(m + a))$ 在 $z -> 0$、$z in Sigma_(pi/2 - delta)$ 时有任意阶 Euler–Maclaurin 渐近展开。
]

#proof[在每个小区间上对周期 Bernoulli 函数分部求和，余项由 Bernoulli 数的界与导数的衰减控制；扇形情形先用射线旋转的 Cauchy 恒等式把积分移到正实轴。]

作为例子，$sum_(m=0)^infinity e^(-(m+1) z) = z^(-1) - 1/2 + z/12 + O(z^2)$。仅假定 $phi$ 连续时结论不成立：对每个平移都存在连续函数使其移位 Riemann 和的余项不收敛。

#theorem[扇形上的 Watson 引理与渐近展开的求导][
  设 $theta in (0, pi/2)$，$f in L^1((0, infinity), bb(C))$，且当 $x -> 0^+$ 时 $f(x) - sum_(j<n) xi(j) x^j/j! = O(x^n)$，则
  $ integral_0^infinity e^(-z x) f(x) dif x = sum_(j<n) xi(j) z^(-j-1) + O(z^(-n-1)) $
  在闭扇形 $overline(Sigma)_theta$ 上关于 $z -> infinity$ 一致成立。此外，若全纯函数在开扇形 $Sigma(theta_0, delta; R_0)$ 上有 $N$ 阶 Poincaré 展开，则其导数在每个正常闭子扇形上具有逐项求导后的展开。
]

#proof[对单项式用 $integral_0^infinity x^j e^(-z x) dif x = j!/z^(j+1)$，再把余项按 $x <= 1$ 与 $x > 1$ 拆分；闭扇形上的实部下界 $norm(z) cos theta <= op("Re")(z)$ 给出指数衰减。求导情形使用与半径成比例的 Cauchy 估计。]

扇形角不能放宽到 $pi/2$：示性函数 $bold(1)_((0, 1])$ 满足上述条件，但其 Laplace 余项在虚轴上不满足相应的界。子扇形的收缩也不可省：$z^(-1) e^(-z^2)$ 在 $Sigma_(pi/4)$ 上的导数没有一阶 Poincaré 展开。

#theorem[二维最速下降与一维驻相][
  设 $mat(delim: "(", a, b; b, c)$ 的实部正定，则
  $ integral_(bb(R)^2) e^(-(a u^2 + 2 b u v + c v^2)/2) dif u dif v = frac(2 pi, sqrt(a c - b^2)) $，
  平方根取实部为正的分支。在非退化复极大点处，相位值 $phi_0$ 与负 Hessian 矩阵给出的主项为 $frac(2 pi, lambda) (a c - b^2)^(-1/2) e^(lambda phi_0)$，整体积分与之的相对误差为 $O(lambda^(-1))$。一维情形，若 $phi'$ 在 $[a, b]$ 上不为零，则对 $integral_a^b g(x) e^(i Lambda phi(x)) dif x$ 作两次分部求和后余项为 $O(Lambda^(-2))$；若 $0$ 是非退化临界点，用 Morse 坐标把相位化为 $kappa w^2/2$ 后归结为 Fresnel 积分。
]

#proof[用 Schur 补把二次型化为平方和，并沿一维 Cauchy 轮廓平移完成积分；奇对称项在中心球上积分为零，于是二阶 Taylor 余项给出 $O(lambda^(-1))$。一维情形用积分型 Taylor 余项定义 Morse 坐标，再与 Fresnel 积分及其边界分部求和项比较。]
