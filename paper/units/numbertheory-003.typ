== 阿代尔环上的测度与基本域

设 $K$ 为数域，$cal(O)_K$ 为其整数环，$r_1$、$r_2$ 分别为实位点与复位点的个数。记阿代尔环 $bb(A)_K = K_infinity times bb(A)_K^f$，其中 $K_infinity$ 典范同胚于 Minkowski 混合空间 $bb(R)^(r_1) times bb(C)^(r_2)$。取 $cal(O)_K$ 的任意一组 $bb(Z)$-基 $b = (a_i)_(i in iota)$，它在混合空间中诱导一组 $bb(R)$-基，其 $bb(Z)$-张成恰为整数格点。

#definition[阿代尔基本域][
半开阿基米德基本平行多面体 $D_(K,infinity)(b) subset K_infinity$ 由在该基下坐标全部满足 $0 <= t < 1$ 的元素组成。阿代尔基本域是
$ D_K(b) = D_(K,infinity)(b) times hat(cal(O))_K, $
其中 $hat(cal(O))_K$ 是由处处整数的有限阿代尔构成的紧开子环。
]

把坐标条件换成 $0 <= t <= 1$ 得到闭包，换成 $0 < t < 1$ 得到内部；$D_K(b)$ 相对紧、有非空内部且 Borel 可测。由于 $K$ 在 $bb(A)_K$ 中离散，任意两个紧子集只与有限多个 $K$-平移相交。

#theorem[加法平移的基本域][
每个 $a in bb(A)_K$ 有唯一的 $xi in K$ 使 $a - xi in D_K(b)$，从而
$ bb(A)_K = union.big_(xi in K) (xi + D_K(b)) $
是不交并，$bb(A)_K / K$ 与 $D_K(b)$ 之间有典范双射。$D_K(b)$ 及其闭包都是 $K$ 的加法基本域，其边界是 Haar 零测集，且 $D_K(b)$ 的 Haar 测度与基 $b$ 的选取无关。
]
#proof[阿基米德分量按基展开后取坐标的整数部分，有限分量用 $K$ 中元素化入 $hat(cal(O))_K$；半开约定保证唯一性，其余断言由此与离散性推出。]

对 $K = bb(Q)$ 与标准基 $lr(\{1\})$，$D_(bb(Q))$ 的阿基米德部分是单位半开区间，有限部分是 $hat(bb(Z))$。

局部加法玉川测度 $nu_v$ 在实位点处为 Lebesgue 测度，在复位点处为 $2 dif x dif y$，在有限位点处为局部判别式因子
$ d_v = abs(op("disc")(cal(O)_(K_v) / bb(Z)_p))_p^(1/2) $
乘以使 $cal(O)_v$ 测度为 $1$ 的 Haar 测度；这些因子满足 $product_v d_v = abs(d_K)^(-1/2)$。乘性玉川测度由 $abs(x)_v^(-1) dif nu_v(x)$ 给出，在有限位点处有 $mu_v = frac(N(v), N(v) - 1) abs(x)_v^(-1) dif nu_v(x)$，故 $mu_v (cal(O)_v^times) = 1$。

#theorem[限制乘积 Haar 测度][
设 $(G_v)$ 为局部紧群族，$K_v subset G_v$ 为紧开子群，$mu_v$ 为 $G_v$ 上的 Haar 测度。则关于 $(K_v)$ 的限制乘积上存在唯一的 Haar 测度，使紧开子群 $product_v K_v$ 的测度为有限乘积 $product_v^f mu_v (K_v)$；若集合族 $(E_v)$ 在有限集 $S$ 之外与 $K_v$ 重合，则盒 $product_v E_v$ 的测度等于 $S$ 上各 $mu_v (E_v)$ 之积乘以其余的 $mu_v (K_v)$。
]
#proof[在有限集上取乘积测度并对 $S$ 取归纳极限；唯一性来自 Haar 测度在紧开子群上由其测度决定。]

数域的有限位点集可数，故有限伊代尔群、伊代尔群与范数一类群都第二可数，主伊代尔子群离散且可数。

#theorem[伊代尔群上的玉川测度][
令 $bb(I)_K$ 为伊代尔群，$mu = product.co_v mu_v$ 为局部乘性玉川测度的限制乘积。则 $K^times$ 在 $bb(I)_K$ 上的作用有可测基本域 $cal(F)_K$，使得对任意 $0 < a < b$，
$ mu (cal(F)_K inter lr(\{ x | a < norm(x) <= b \})) = V_K (log b - log a), $
其中 $V_K = frac(2^(r_1) (2 pi)^(r_2) h_K R_K, abs(d_K)^(1/2) w_K)$，$h_K$、$R_K$、$w_K$ 分别为类数、调整子与单位根个数。
]
#proof[阿基米德部分取单位群的基本域，有限部分取整单位，再按类群平移成不交并；体积由阿基米德部分的极坐标公式与有限部分的盒分解合并得到。]

在类群 $C_K = bb(I)_K / K^times$ 上，玉川测度由范数一子群 $C_K^1$ 上归一化的 Haar 测度与 $bb(R)_(>0)$ 上的 $dif t / t$ 拼成，沿短正合列 $1 -> C_K^1 -> C_K -> bb(R)_(>0) -> 1$ 有相应的积分分解；这一归一化唯一确定了 $bb(I)_K$ 上的全局玉川测度，并使其等于局部测度的限制乘积。

Hewitt–Ross 的 D-序列是拓扑群中递减的集合列 $(U_k)$，满足 $mu (U_(k+1)) >= C^(-1) mu (U_k)$ 且 $U_k U_k subset U_(k-1)$；若各 $U_k$ 可测且最终落入单位元的每个邻域，则称为 $D'$-序列。沿 $(U_k)$ 可定义测度与函数的两类极大函数，分别取上确界与上极限。二阶可数的局部紧 Hausdorff 群是 Polish 空间，其 Borel 集之积是解析集，于是这两类极大函数在 $sigma$-有限测度与可测集合列下都可测。

#definition[阿代尔曲线][
域 $K$ 上的阿代尔曲线由可测空间 $Omega$、其上的测度与一族实值绝对值 $abs(x)_omega$（$x in K$）组成，要求对每个 $x in K^times$，函数 $omega mapsto log abs(x)_omega$ 可测可积。对数高度为 $h(x) = integral_Omega log abs(x)_omega dif omega$，乘性高度为 $H(x) = exp(h(x))$。若对所有 $x in K^times$ 都有 $integral_Omega log abs(x)_omega dif omega = 0$，则称曲线是正常的。
]

Ostrowski 嵌入说明阿基米德绝对值形如 $abs(x) = norm(iota(x))^c$，其中 $0 < c <= 1$，并满足幂三角不等式；由此得到统一的差界 $abs(x - y)_omega <= 2^(c_omega) max(abs(x)_omega, abs(y)_omega)$。

#theorem[积分型 Liouville 不等式][
设 $X$ 为正常的阿代尔曲线，$alpha != beta$，$U subset Omega$ 可测，则
$ -h(2) - h(alpha) - h(beta) <= integral_U log abs(alpha - beta)_omega dif omega. $
若 $X$ 还满足 $h(2) <= log 2$，则右端的下界可换为 $-log 2 - h(alpha) - h(beta)$。
]
#proof[在 $U$ 上使用统一差界，在 $U$ 外用乘积公式抵消 $log abs(alpha - beta)_omega$ 的积分。]

数域连同其全体位点、以局部重数与局部次数之比为权重给出正常的阿代尔曲线，其对数高度即经典的绝对对数高度，并满足 Northcott 性质；$bb(Q)$ 上的有理函数域给出另一类例子，其中所有位点非阿基米德而常数的高度为零。把 $bb(Q)$ 的 $2$-进位点权重由 $1$ 改为 $10$ 所得的曲线仍满足 Northcott 性质，却不再正常。

对 $(n+1) times N$ 逼近矩阵 $(alpha, beta)$，可定义各列的高度尺度 $rho_j$ 与 $rho'_j$、相邻列之间的 h-间隙条件，以及按行分片的列控制条件。Dolce–Zucconi 的阿代尔 Dyson 逼近定理即在这一框架下陈述，并给出一致的单集合形式。
