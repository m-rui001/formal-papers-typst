== 球面弦距、Rogers 对数与配置 Beta 积分

把复平面用球极投影补成黎曼球面 $hat(bb(C)) = bb(C) union \{infinity\}$，并把 $z in bb(C)$ 的球极逆像记作 $hat(z)$，它是单位球面 $S^2 subset bb(R)^3$ 上的点。

#definition[弦距、球面测度与根距][
弦距 $d(z, w) = frac(1, 2) norm(hat(z) - hat(w))$ 取值于 $[0, 1]$。球面面积测度是平面勒贝格测度关于密度 $z mapsto (1 + norm(z)^2)^(-2)$ 的加权。实轴上到根集 $\{0, 1\}$ 的距离记作 $rho(x) = min(abs(x), abs(1 - x))$，两点距离为 $abs(x - y)$。
]

球面测度满足两类径向估计：以原点为中心、半径 $r$ 的小圆盘上，以 $norm(z)^gamma$ 为权的径向积分在 $gamma > -2$ 时有界；在 $norm(z) >= r$ 的外部环域上，相应积分在 $gamma < -2$ 时有界。在 $(0, 1)$ 上以 $rho$ 为根距时，同样的两类估计分别要求 $gamma > -1$ 与 $gamma < -1$。连同乘积测度的积分恒等式，它们构成下文聚类估计的输入。

Rogers 对数由二对数函数加上一个对数修正项得到。

#theorem[Rogers 对数的积分表示与反射公式][
对 $x in [0, 1]$，令
$ cal(L)(x) = op("Li")_2(x) + frac(1, 2) log x log(1 - x) . $
则
$ cal(L)(x) = -frac(1, 2) integral_0^x lr(( frac(log(1 - t), t) + frac(log t, 1 - t) )) dif t , $
并且 $cal(L)(x) + cal(L)(1 - x) = pi^2 / 6$。函数 $cal(L)$ 在 $[0, 1]$ 上连续且严格递增，在 $(0, 1]$ 上为正，在 $[0, 1)$ 上满足 $cal(L)(x) < pi^2 / 6$。
]

#proof[二对数函数的 Euler 积分给出第一项，对 $log x log(1 - x)$ 分部积分得到第二项，两项合并即得所述积分表示；反射公式由被积函数在变换 $t mapsto 1 - t$ 下的对称性得到。在 $(0, 1)$ 上求导得 $cal(L)'(x) = -frac(1, 2) lr(( frac(log(1 - x), x) + frac(log x, 1 - x) )) > 0$，端点值由连续性确定。]

Abel 五项关系断言，对 $x, y in (0, 1)$，
$ cal(L)(x) + cal(L)(y) = cal(L)(x y) + cal(L)(frac(x(1 - y), 1 - x y)) + cal(L)(frac(y(1 - x), 1 - x y)) . $
它给出 $cal(L)(1 / 2) = pi^2 / 12$ 与黄金比取值 $cal(L)(phi^(-2)) = pi^2 / 15$，以及 $0 < cal(L)(phi^(-2)) < cal(L)(1 / 2) < cal(L)(phi^(-1)) < cal(L)(1)$。级数方面有 Richmond–Szekeres 恒等式 $sum_(n=0)^infinity cal(L)(1 / (n + 2)^2) = pi^2 / 6$，以及带两个整数参数与两个 $(0, 1)$ 内参数的 Hoorfar–Qi 伸缩级数恒等式。

#lemma[Hepp 扇区聚类可积性][
设 $(X, mu)$ 为 $sigma$-有限测度空间，$rho : X -> bb(R)$ 与 $delta : X times X -> bb(R)$ 分别为根距与对称的两点距离，并满足上述两类环域估计。则当 $-1 / n < theta$ 且每个 $alpha_i + (n - 1) theta > 0$ 时，核
$ product_(i=0)^(n-1) rho(x_i)^(alpha_i) product_(i < j) delta(x_i, x_j)^(2 theta) $
在 $X^n$ 上可积。
]

#proof[取边权按非增序排列的最小生成树，并令瓶颈边指标为使两个顶点在后缀子图中仍连通的最小指标；剥去一个非根叶子，把该边的权转移给相邻指标，可以保持严格上尾和估计。逐层剥叶后只剩根距的环域估计。若 $mu$ 非原子且对角线可测，则各非对角坐标超平面的测度为零。]

这个引理作用于绝对 Dotsenko–Fateev 核 $product_i norm(z_i)^(2 sigma - 2) norm(1 - z_i)^(2 tau - 2) product_(i < j) norm(z_i - z_j)^(4 theta)$：在 Forrester–Warnaar 收敛条件下它在 $bb(C)^n$ 上可积，并且在收敛区域内的紧参数盒上有一致可积控制。实 Selberg 核 $product_i abs(x_i)^(sigma - 1) abs(1 - x_i)^(tau - 1) product_(i < j) abs(x_i - x_j)^(2 theta)$ 在 $(0, 1)^n$ 上有同样的结论。球面版本把三个极点 $0, 1, infinity$ 的指数记作 $alpha_0, alpha_1, alpha_2$，以弦距代替欧氏距离，在 $alpha_0, alpha_1, alpha_2 > 0$ 与上述耦合条件下于 $bb(C)^n$ 上可积。

#proposition[Neretin 插值映射的雅可比][
给定互异结点 $z_0, dots, z_(m-1)$，主坐标为
$ x_alpha = -frac(product_(p=0)^m (u_p - z_alpha), product_(beta != alpha) (z_beta - z_alpha)), quad y = sum_(p=0)^m u_p - sum_(beta=0)^(m-1) z_beta . $
其雅可比行列式等于 $(-1)^(m(m-1)/2)$ 乘以 $product_(p < q)(u_p - u_q) / product_(alpha < beta)(z_beta - z_alpha)$；对偶坐标 $w_p = frac(product_alpha (z_alpha - u_p), product_(q != p)(u_q - u_p))$ 的雅可比行列式是它的倒数再乘以符号 $(-1)^(m(m+1)/2)$。复 Fréchet 导数由相应矩阵给出，实雅可比的绝对值为 $norm(op("det"))^2$。
]

#proof[把 $product_p (X - u_p)$ 按结点作部分分式展开即可读出坐标与雅可比矩阵的各行，行列式由 Vandermonde 乘积的比较得到。实部 Weyl 腔两两不交且其并的补集为零测集，故在腔上作变量替换得到 $(m + 1)!$ 倍的积分公式。]

#theorem[单纯形 Beta 积分的 Gamma 商][
设 $a_0, dots, a_n in bb(C)$ 且 $op("Re")(a_j) > 0$。则
$ integral_((0, infinity)^n) frac(product_(i=0)^(n-1) t_i^(a_i - 1), lr((1 + sum_(i=0)^(n-1) t_i)^(sum_(j=0)^n a_j))) dif t = frac(product_(j=0)^n op("Gamma")(a_j), op("Gamma")(sum_(j=0)^n a_j)) . $
]

#proof[关键是正象限上的可积性；实参数与复参数两种定义通过取实部相容，$n = 1$ 时即 Euler 第二 Beta 积分 $integral_0^infinity t^(a-1) (1 + t)^(-(a + b)) dif t = op("Gamma")(a) op("Gamma")(b) / op("Gamma")(a + b)$。]

最后考虑一维配置。设 $z_0 < dots < z_(n-1)$，取定射线幂在正负半轴上的分支常数，令 $Phi(t) = product_(k=0)^(n-1) (t - z_k)^(alpha_k)$，并定义腔 Beta 积分 $B_(j, r) = alpha_r integral_(z_j)^(z_(j+1)) frac(Phi(t), t - z_r) dif t$。条件 $op("Re")(alpha_k) > -1$ 保证 $Phi$ 在每个闭腔上可积；当 $r = j$ 或 $r = j + 1$ 时端点处出现奇性，正则化值 $B^("reg")_(j, r)$ 由解析延拓给出，并满足 Stokes 行和恒等式 $sum_(r=0)^(n-1) B^("reg")_(j, r) = 0$。实指数情形取 $Phi_(bb(R))(t) = product_k abs(t - z_k)^(a_k)$，$a_k > 1$ 时它连续可微，且实积分与正则化值一致。

#theorem[Varchenko 配置 Beta 积分行列式][
设 $n >= 2$，$z_0 < dots < z_(n-1)$，$op("Re")(alpha_k) > -1$，分支常数任意。则 $(n - 1) times (n - 1)$ 矩阵 $(B^("reg")_(j, r))$ 的行列式可显式写成成对差幂乘积与 Gamma 商及分支常数因子的乘积。取列 $r = 1, dots, n - 1$ 的子式与取列 $r = 0, dots, n - 2$ 的子式相差因子 $(-1)^(n - 1)$。
]

#proof[实指数 $a_k > 2$ 时，腔 Beta 积分关于每个 $z_i$ 满足一维 Knizhnik–Zamolodchikov 方程：非对角情形直接在积分号下求导，对角情形对行和恒等式求导，于是行列式与成对乘积 $product_(j != l) abs(z_j - z_l)^(a_l)$ 之比与配置无关，可把配置送到极限情形算出。复指数情形以 $n = 2$ 的 Beta–Gamma 显式计算为基例，并把分支常数从行列式中整体提出。]

两个反例说明条件不可放宽：$z = (0, 2, 1)$、$alpha = (0, 0, 0)$ 的非单调配置使结论失效，而 $z = (0, 1)$、$alpha = (-1 / 2, -1 / 2)$ 时未正则化的被积函数在端点处不可积。
