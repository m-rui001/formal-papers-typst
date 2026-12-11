== 非线性抛物方程的正则性与延拓

设 $E$ 为有限维欧氏空间，$K_t$ 为其上的热核。对 $lambda > 0$ 与方向 $v, w in E$，因果热预解核在 $t > 0$ 时等于 $e^(- lambda t) K_t(x)$，在 $t <= 0$ 时为零；它的空间梯度核与二阶核由 $D K_t(x) v$ 与 $D^2 K_t(x)(v, w)$ 乘以同一时间因子得到，时间截断核则把条件 $t > 0$ 换成 $t > epsilon$。这些核都可测，并且它们及其梯度核、二阶核满足显式的 $L^1$ 界，常数只依赖于 $lambda$、$epsilon$ 与空间维数。

#definition[抛物度量与抛物柱体][
在时空 $bb(R)^n times bb(R)$ 上取抛物距离
$ d_P ((x, t), (y, s)) = op("max") (norm(x - y)_infinity, sqrt(abs(t - s) / 2)) $，
并以它定义抛物 $alpha$-Hölder 连续性。级为 $k$、指标为 $(m, j)$ 的抛物二进箱是
$ product_i [m_i 2^k, (m_i + 1) 2^k) times [j 4^k, (j + 1) 4^k) $。
向后抛物柱体为 $B(0, r) times [- r^2, 0]$，其半空间版本再与 $lr(\{ x | x_(n-1) >= 0 \})$ 相交。
]

以二进箱为基本单元可作抛物 Calderón–Zygmund 分解：在高度 $h$ 处取所有使 $f$ 的平均值超过 $h$ 的极大二进箱，在每个箱上以 $f$ 减去箱内平均值作为坏部，其余部分为好处。分解给出弱型 $(1, 1)$ 估计，并由此得到 $1 < p < infinity$ 时的强型 $(p, p)$ 估计。记上述二阶核为 $K_(v, w, lambda)$，则它关于 $lambda$ 一致地满足抛物 Hörmander 条件，并在远离原点处有逐点衰减界。

#theorem[热预解二阶乘子的 $L^p$ 估计][
设 $1 < p < infinity$。以 $K_(v, w, lambda)$ 为核的卷积算子，即 $partial_v partial_w (partial_t + lambda - Delta)^(-1)$，在 $L^p (bb(R)^N times bb(R))$ 上有界，其算子范数关于 $lambda > 0$ 一致有界。零阶与一阶空间导数分别给出 $lambda^(-1)$ 与 $lambda^(-1/2)$ 尺度的界。
]
#proof[
把算子表示为时空 $L^2$ Fourier 乘子，再用时间反射下的伴随对偶性化归到上述二阶核；一致的 Hörmander 条件与抛物 Calderón–Zygmund 分解给出弱型 $(1, 1)$ 估计，插值与对偶即得所需结论。
]

线性理论从常系数情形出发。半空间上先对常系数矩阵作对称化与保持边界的线性剪切使其块对角化，再用奇延拓把半空间估计化为整空间估计；变系数情形借助半空间边界校正函数与 Seeley 延拓算子把边界数据化为零边值。Seeley 延拓算子由 Lagrange 插值构造的矩序列给出，它把紧支光滑函数光滑地延拓过边界，并保持上半空间上的值不变。

#theorem[线性抛物 Schauder 估计][
设 $a^(i j)$ 一致抛物，$a^(i j)$、$b^i$、$c$ 与 $f$ 均属于抛物 $C^(0, alpha)$。若 $u$ 是
$ partial_t u - sum_(i, j) a^(i j) partial_i partial_j u - sum_i b^i partial_i u - c u = f $
在 $Q_(3/4)$ 内的光滑解，则 $u$ 在 $Q_(1/2)$ 上的抛物 $C^(2, alpha)$ 范数由 $u$ 在 $Q_(3/4)$ 上的 $C^0$ 范数与 $norm(f)_(C^(0, alpha))$ 控制。相应的半空间版本对在 $lr(\{ x_(n-1) = 0 \})$ 上为零的解成立，一般半径由抛物伸缩与平移得到。
]
#proof[
常系数块对角算子的奇延拓给出半空间估计，再由冻结系数、边界校正与 Seeley 延拓过渡到变系数情形；内部估计先在单位柱体上建立，然后缩放。
]

几何准备包含三部分。光滑有界区域的每个边界点都有内切球与局部 Fermi 法向图卡，可把区域局部展平为上半空间；整体上存在有限 Fermi 图册，其法向不变的单位分解在闭包上逐点求和为一。

#lemma[高斯障碍与正向正性传播][
设算子 $L_A = partial_t - sum_(i, j) a^(i j) partial_i partial_j - sum_i b^i partial_i$ 一致抛物，常数为 $(lambda, Lambda)$。取 $beta = 1 / (4 lambda)$ 与 $alpha = n Lambda / (2 lambda)$，则
$ g(x, t) = (t - t_s)^(- alpha) e^(- beta norm(x - c)^2 / (t - t_s)) $
在 $t > t_s$ 上满足 $L_A g <= 0$。若 $u$ 在 $B(c, R) times [t_1, t_2]$ 上非负、$L_A u >= - f_0$，且在 $t = t_1$ 时 $u >= s_0$，则 $u$ 在 $B(c, R / 2) times [t_1, t_2]$ 上有由 $s_0$ 与 $f_0$ 给出的正下界。
]
#proof[
直接计算 $L_A g$ 并用一致抛物性估计二次型。反复沿连接两球心的线段应用半径扩张步，即得正性沿凸区域内的线段传播。
]

边界正则性的另一条线索是 Krylov 边界 Harnack 不等式：在平坦半柱体上，对在 $y_n = 0$ 处为零的解作抛物伸缩并迭代，可得法向斜率 $q$ 是 Hölder 连续的，且 $abs(u(y, s) - q(z_0) y_n) <= C_1 d_P((y, s), z_0)^(beta_1) y_n$。无界柱体上的弱比较原理与带权 $C^0$ 估计给出柱状区域线性初边值问题的唯一性。

在光滑有界连通区域上，Neumann Laplace 算子有 $L^2$ 谱分解，相应的热核 $p(t, x, y) = sum_i e^(- lambda_i t) phi_i(x) phi_i(y)$ 对 $t > 0$ 关于 $(t, x, y)$ 光滑，并满足热方程、齐次 Neumann 边值、质量守恒与 Chapman–Kolmogorov 恒等式。

拟线性部分把上述线性工具组织成高阶 bootstrap。抛物 Hölder 代数对四则运算封闭，复合函数 $Phi(x, u, D u)$ 的各阶导数有统一估计；相容性条件给出在 $t = 0$ 处与初值相容的形式时间 Taylor 多项式及其光滑延拓。半空间上的 bootstrap 对法向导数个数作内层归纳，利用切向与时间导数在边界上为零这一事实。

#theorem[整体正则性与最大延拓][
设 $Q subset bb(R)^n$ 为光滑有界区域，$u$ 是拟线性抛物方程
$ partial_t u = sum_(i, j) a_(i j)(x, u, D u) D^2_(i j) u + b(x, u, D u) $
在 $overline(Q) times [0, T_max)$ 上满足相容初边值条件的光滑解。则存在只依赖于 $n$、抛物常数与系数界的 $beta in (0, 1)$，使 $u$ 的抛物 $C^(2, beta)$ 范数与任意阶空间导数的界在 $overline(Q) times [0, T]$ 上关于 $T < T_max$ 一致。若这些先验界在每个有限时域上都成立，则解可延拓到 $overline(Q) times [0, infinity)$。对 Hessian 凸的方程、标量迹方程以及时间线性的 Dirichlet 数据有相应的变体。
]
#proof[
在边界附近用局部展平图卡、Seeley 延拓与半空间 bootstrap 得到边界带状邻域上的一致估计，在内部用正时间处的抛物 Schauder 估计与各阶导数估计；由紧性与有限覆盖把局部估计拼成闭包上的整体估计。最大延拓则由短时存在性与上述先验界的延拓判据得到。
]
