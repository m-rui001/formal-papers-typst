== Hölder 空间与 Hölder 正则性

设 $X$ 为度量空间，$Y$ 为实赋范空间。对 $0 <= alpha <= 1$，记 $C_b^(0,alpha)(X, Y)$ 为 $X$ 上取值于 $Y$ 的有界 $alpha$-Hölder 连续映射全体。

#definition[有界 Hölder 空间][
$C_b^(0,alpha)(X, Y)$ 中的元素 $f$ 满足 $norm(f(x) - f(y)) <= lr([f])_alpha d(x, y)^alpha$，其范数取为 $norm(f)_infinity + lr([f])_alpha$。
]

这类空间对双 Lipschitz 复合、值域上的连续线性映射以及二元乘积具有函子性：度量空间之间的双 Lipschitz 等价诱导连续线性等价，等距则诱导线性等距；值域的线性等距同样诱导线性等距；到乘积空间 $Y_1 times Y_2$ 的逐点配对与坐标投影互为逆。零阶 jet 空间与 $C_b^(0,alpha)$ 线性等距，一阶与二阶 jet 空间分别与极大范数型的 $C^(1,alpha)$、$C^(2,alpha)$ 线性等价。指数降低 $beta <= alpha$ 给出连续线性嵌入 $C_b^(0,alpha)(X, Y) -> C_b^(0,beta)(X, Y)$，当 $beta < alpha$ 时其像落入小 Hölder 子空间 $h^(0,beta)$，该子空间闭且在非平凡赋范空间上为真子空间。闭区间 $[a, b]$ 上的 $C^(k,kappa)([a, b]; F)$，在 $kappa > 0$ 且 $F$ 完备固有时有界集于 $C^k([a, b]; F)$ 中相对紧，而 $kappa = 0$ 时单位球的像不紧。

#definition[各向异性 Hölder–Nikol'skii 类][
设 $bold(beta) = (beta_1, dots, beta_m) in (0, infinity)^m$，$L > 0$。称 $g : bb(R)^m -> bb(R)$ 属于 $bb(H)_m(bold(beta), L)$，若沿每个坐标方向 $e_k$ 的纯偏导数 $D_k^l g$ 对 $l < beta_k$ 存在，且余下的分数阶差商满足 $abs(D_k^(floor(beta_k)) g(z + t e_k) - D_k^(floor(beta_k)) g(z)) <= L abs(t)^(beta_k - floor(beta_k))$，其中 $floor(beta_k)$ 为严格小于 $beta_k$ 的最大整数。
]

各向异性类对坐标置换封闭，并在各向异性伸缩与平移下保持；由光滑紧支函数的张量积可在 $bb(H)_m(bold(beta), 1)$ 中构造非平凡元素。当 $0 < beta <= 1$ 时，$bb(H)_m(beta, L)$ 中函数满足 $abs(g(z + u) - g(z)) <= m^(1 - beta/2) L norm(u)^beta$，故与正交矩阵复合只把常数放大为 $m^(1 - beta/2) L$。函数 $g(x_0, x_1) = min(abs(x_0)^(1/2), 1) sin(x_1)$ 属于 $bb(H)_2((1/2, 2), 2)$，却不属于任何各向同性类 $bb(H)_2(2, L)$，说明两种光滑性互不包含。

#theorem[Krylov 梯度插值不等式][
设 $E$ 为实赋范空间，$u : E -> bb(R)$ 为处处非负的 $C^2$ 函数，且二阶导数满足 $norm(D^2 u(y)) <= M$。则对每个 $x in E$ 有 $norm(D u(x))^2 <= 2 u(x) M$，从而 $sqrt(u)$ 是常数为 $sqrt(M/2)$ 的 Lipschitz 映射。
]

#proof[
把 $u$ 限制在过 $x$ 的直线上，对辅助函数 $t |-> u(x + t v) - t norm(D u(x)) + (M/2) t^2$ 使用极值原理即得梯度估计；再对两点连线上的差值应用同一估计便得平方根的 Lipschitz 界。常数由 $u(t) = t^2$ 取到，故不可改进。
]

借助集合振荡 $omega(f, J) = op("diam") f(J)$ 与去心局部振荡，可定义逐点局部 Hölder 指数 $alpha_f(x) = liminf_(eta -> 0) log omega_eta(f, x) slash log eta$；该指数在区间上处处等于 $gamma in [0, 1]$ 时称 $f$ 为单分形函数。强一致振荡，即每个二进子区间上的平均振荡与尺度呈双侧幂律，蕴含 $beta$-Hölder 连续性；常值函数、非常值仿射函数与根式奇性 $x |-> (x - a)^alpha$ 分别给出指数为 $infinity$、$1$ 与 $alpha$ 的基准例子，Lipschitz 函数则不可能强一致振荡。

#theorem[精确 Hölder 函数与处处不可微性][
若 $0 < alpha < 1$，则存在有界、偶且以 $2$ 为周期的函数 $f : bb(R) -> bb(R)$，它整体上恰为 $C^(0,alpha)$：存在 $C > 0$ 使 $abs(f(x) - f(y)) <= C abs(x - y)^alpha$，而对每个 $y$ 与每个 $beta > alpha$，差商 $abs(f(x) - f(y)) slash abs(x - y)^beta$ 在 $x -> y$ 时的上极限为 $+infinity$。此外，当 $0 < 1/b < a < 1$ 时，非齐次 Weierstrass 级数在每个紧区间上是指数 $-log a slash log b$ 的强一致振荡函数，因而处处不可微。
]

前者由锯齿函数 $phi(x) = d(x, 2 bb(Z))$ 的疏项级数 $sum_(k >= 0) b^(-k alpha) phi(b^k x)$ 给出：该级数一致收敛，在二进步长上满足与 $b^(-alpha m)$ 同阶的下界，故 $beta$-差商无界。Weierstrass 级数的双侧振荡界则由光滑四次核与振荡余弦积分的衰减估计逐尺度提取得到，常数只依赖于 $(a, b)$ 而与相位序列无关。

周期情形中，$T$-周期有界 Hölder 映射构成 $C_b^(0,beta)(bb(R), E)$ 的闭子空间 $C_T^(0,beta)$，并有同时要求函数与导数属于该空间的 $C_T^(1,beta)$；相位平移、逐点双线性配对、复化以及到圆周 $bb(R) slash T bb(Z)$ 的下降都是连续线性算子。对 $2 pi$-周期函数，Bochner Fourier 系数是连续线性泛函，满足相位平移等变性与指数模式的正交性，Fourier 系数全为零则函数为零，导数的系数则满足分部积分公式。

#theorem[Privalov 定理][
设 $0 < beta < 1$。周期 Hilbert 变换 $H u(theta) = frac(1, 2 pi) integral_(-pi)^pi (u(theta - t) - u(theta)) cot(t slash 2) dif t$ 给出有界线性算子 $C_(2 pi)^(0,beta) -> C_(2 pi)^(0,beta)$，其 Fourier 乘子为 $-op("sgn")(k) i$，并满足 $H(H u) = -(u - overline(u))$，其中 $overline(u)$ 为 $u$ 的平均值；特别地在零均值函数上 $H^2 = -1$。
]

设 $U subset E$ 为开集，$alpha <= 1$。$C^(1,alpha)(overline(U); F)$ 是闭包上取值场与梯度场这两个 Hölder 场之积的闭子空间，带有取值与梯度投影、逐点求值、常数嵌入、对开子集的收缩以及逐点双线性复合等连续线性算子；其中在 $U$ 内部调和的函数又构成闭子空间。在 $bb(R)^n$ 的有界 $C^(1,alpha)$ 域 $Omega$ 上，$C^(1,alpha)(partial Omega)$ 由值与切向梯度场刻画，切向梯度与外法向正交，而外法向本身在 $partial Omega$ 上是 $alpha$-Hölder 的。

#proposition[迹、法向导数与区域变换][
对有界 $C^(1,alpha)$ 域 $Omega$，迹算子 $C^(1,alpha)(overline(Omega)) -> C^(1,alpha)(partial Omega)$ 与外法向导数 $nu_Omega dot nabla u$ 都是连续线性的；边界积分给出连续线性泛函，其核是闭子空间 $C_0^(1,alpha)(partial Omega)$。正伸缩 $r Omega$（$r > 0$）与上述各空间之间诱导连续线性等价，并与迹算子交换；当 $overline(Omega_i) subset Omega_o$ 时，穿孔区域 $Omega_o without overline(Omega_i)$ 的边界空间连续线性等价于两个边界空间的乘积。
]
