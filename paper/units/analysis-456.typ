== 变指数 Lebesgue 空间与极大算子

设 $(alpha, mu)$ 为测度空间，$E$ 为赋范空间。指数 $p : alpha -> bb(R)$ 称为在 $(alpha, mu)$ 上有界，若它几乎处处可测，且存在 $1 <= p_min <= p_max < infinity$ 使 $p(x) in [p_min, p_max]$ 几乎处处成立；在非零测度空间上，$p$ 的本性下确界与本性上确界是这类界中最优的一对。若 $p_min > 1$，则逐点共轭指数 $p'(x) = p(x) / (p(x) - 1)$ 仍是有界指数，其本性下确界等于 $p_max / (p_max - 1)$；当 $p_max < q$ 时，混合指数 $p(x) q / (q - p(x))$ 也如此。

#definition[变指数 Lebesgue 空间][
对 $u : alpha -> E$ 定义模
$ rho_(p(dot.c))(u) = integral norm(u(x))^(p(x)) dif mu(x) $
与 Luxemburg 半范数
$ norm(u)_(L^(p(dot.c))) = inf lr(\{ r > 0 | rho_(p(dot.c))(u / r) <= 1 \}) . $
若 $u$ 几乎处处强可测且 $norm(u)_(L^(p(dot.c))) < infinity$，则称 $u in L^(p(dot.c))(mu; E)$；这时模 $rho_(p(dot.c))(u)$ 有限，等价地，函数 $norm(u(x))^(p(x))$ 可积。
]

模与范数的精确比较来自经典的 Young 不等式及其带参数的变形
$ Phi Psi^(p-1) <= frac(Phi^p, p epsilon^(p-1)) + frac(p - 1, p) epsilon Psi^p , $
其中等号当且仅当 $Phi = epsilon Psi$。若 $norm(u)_(L^(p(dot.c))) <= 1$，则
$ norm(u)_(L^(p(dot.c)))^(p_max) <= rho_(p(dot.c))(u) <= norm(u)_(L^(p(dot.c)))^(p_min) , $
而 $norm(u)_(L^(p(dot.c))) >= 1$ 时上下界互换；特别地，范数小于、等于、大于 $1$ 分别等价于模小于、等于、大于 $1$，且模收敛等价于范数收敛。

#theorem[Banach 空间结构][
设 $p$ 为有界指数，$E$ 为 Banach 空间。则 $L^(p(dot.c))(mu; E)$ 在 Luxemburg 范数下是完备的赋范空间；若 $E$ 是赋范域上的向量空间，则它也是赋范向量空间。常指数 $p equiv c >= 1$ 时，其范数与通常的 $L^c$ 范数一致。
]
#proof[三角不等式来自模的凸性，而凸性由逐点 Young 不等式积分得到。完备性按 Riesz–Fischer 方式证明：从 Cauchy 列中取出快速收敛的子列，使差分之和的模有限，由单调收敛定理得到几乎处处极限，再用模与范数的比较验证范数收敛。]

#proposition[广义 Hölder 不等式][
设 $p$ 为有界指数且 $p_min > 1$，$u in L^(p(dot.c))(mu)$，$v in L^(p'(dot.c))(mu)$。则 $u v$ 可积，且
$ integral norm(u(x) v(x)) dif mu(x) <= (1 + 1 / p_min - 1 / p_max) norm(u)_(L^(p(dot.c))) norm(v)_(L^(p'(dot.c))) . $
若 $p_max < q$，则 $L^(p(dot.c))$ 与 $L^(q)$ 中函数的乘积属于 $L^(tilde(p)(dot.c))$，其范数被两个因子的范数之积的常数倍控制。
]
#proof[逐点应用 Young 不等式并积分，再按两个因子的范数是否不超过 $1$ 分情形，使用范数不超过 $1$ 当且仅当模不超过 $1$ 这一刻画。]

在 $bb(R)^n$ 上，轴平行闭立方体 $Q$ 由中心与正边长决定，其 Lebesgue 测度等于边长的 $n$ 次方。记 $q_-(E) = inf_(x in E) q(x)$，$q_- = q_-(bb(R)^n)$。

#definition[指数类与极大算子][
设 $q$ 为 $bb(R)^n$ 上的 Borel 可测函数。若 $q_- > 0$ 且 $q$ 有上界，则称 $q in cal(P)_0(bb(R)^n)$；若此外 $q_- >= 1$，则记 $q in cal(P)(bb(R)^n)$。对非负函数 $g$ 定义非中心 Hardy–Littlewood 极大算子
$ M g(x) = sup_(x in Q) frac(1, abs(Q)) integral_Q g(y) dif y . $
若存在常数 $C > 0$ 使 $norm(M g)_(L^(q(dot.c))) <= C norm(g)_(L^(q(dot.c)))$ 对所有 $g in L^(q(dot.c))(bb(R)^n)$ 成立，则称 $q in cal(B)(bb(R)^n)$。
]

称 $p$ 在 $bb(R)^n$ 上全局对数 Hölder 连续，若存在 $C > 0$ 使 $abs(p(x) - p(y)) <= C / (- log norm(x - y))$ 对 $0 < norm(x - y) <= 1 / 2$ 成立，并且存在 $p_infinity$ 使 $abs(p(x) - p_infinity) <= C / log(e + norm(x))$ 对一切 $x$ 成立；后一条件等价于 Nekvinda 的两点衰减条件。此类指数连续，且对逐点共轭、混合指数、除以正数与倒数平移封闭。

#theorem[极大算子的有界性][
设 $p in cal(P)(bb(R)^n)$ 全局对数 Hölder 连续。则 $p in cal(B)(bb(R)^n)$，即 $M$ 在 $L^(p(dot.c))(bb(R)^n)$ 上有界；$M$ 在 $L^(p'(dot.c))(bb(R)^n)$ 上同样有界。
]
#proof[对数 Hölder 条件把 $p(x)$ 与 $p(y)$ 的差用 $(e + norm(y))^(-N)$ 形式的因子控制，于是常指数的强 $L^s$ 极大不等式（$1 < s < infinity$）与弱 $(1, 1)$ 型不等式可经指数的幂次伸缩与共轭运算拼接起来，得到所需的估计。]

端点是尖锐的：常指数 $c > 1$ 在任意维数下都属于 $cal(B)(bb(R)^n)$，而常指数 $1$ 不属于 $cal(B)$；径向指数 $p(x) = 2 + norm(x)$ 无上界，其共轭指数的下确界退化为 $1$。对测度有限的可测集 $S$，若 $a <= p(x) <= b$ 在 $S$ 上成立，则示性函数 $chi_S$ 的范数夹在 $min(mu(S)^(1/a), mu(S)^(1/b))$ 与 $max(mu(S)^(1/a), mu(S)^(1/b))$ 之间。

在区域 $E subset bb(R)^n$ 上，指数可取值于 $[0, infinity]$，共轭由 $q' = (1 - q^(-1))^(-1)$ 给出；模在指数有限的部分取积分，在指数为 $infinity$ 的部分取本性上确界。所得模是凸的并满足 Fatou 引理，Luxemburg 范数满足三角不等式与忠实性，范数不超过 $1$ 当且仅当模不超过 $1$；相应地有 Hölder 不等式
$ integral_E abs(f(x) g(x)) dif x <= 4 norm(f)_(L^(p(dot.c))(E)) norm(g)_(L^(p'(dot.c))(E)) . $
当 $1 < p_-(E) <= p_+(E) < infinity$ 时，$abs(f)^(p(dot.c) - 1)$ 属于 $L^(p'(dot.c))(E)$ 当且仅当 $f$ 属于 $L^(p(dot.c))(E)$，并且控制收敛定理对模与范数同时成立。

#corollary[一致凸性与自反性][
设 $1 < p_-(E) <= p_+(E) < infinity$。则 $L^(p(dot.c))(E)$ 是一致凸的自反 Banach 空间；配对 $g |-> (f |-> integral_E f(x) g(x) dif x)$ 给出 $L^(p'(dot.c))(E)$ 到 $L^(p(dot.c))(E)$ 的连续对偶中的线性算子，其算子范数不超过 $4 norm(g)$。
]
#proof[一致凸性由逐点 Clarkson 不等式的积分形式得到，自反性随后由一致凸性推出。]

最后，设 $Omega subset bb(R)^n$ 为有限测度的开集，$p in cal(P)(bb(R)^n)$。变指数 Sobolev 空间 $W^(1,p(dot.c))(Omega)$ 由 $W^(1,1)(Omega)$ 中函数值与弱梯度都属于 $L^(p(dot.c))(Omega)$ 的元素组成，$W_0^(1,p(dot.c))(Omega)$ 是光滑紧支函数像的闭包；当 $p_- >= 2$ 时，二者分别连续嵌入 $H^1(Omega)$ 与 $H_0^1(Omega)$。此外，$p(dot.c)$-Laplace 通量 $J_(p(x))(f(x))$ 随 $f in L^(p(dot.c))(Omega)$ 而属于 $L^(p'(dot.c))(Omega)$，相应的模能量 $integral_Omega norm(nu(x))^(p(x)) / p(x) dif x$ 是凸的，其 Gâteaux 导数由该通量给出。
