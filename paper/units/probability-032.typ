== 矩阵加权 Poincaré 不等式与离散对数 Sobolev 集中

矩阵值权给出向量值函数的积分结构。设 $Omega subset.eq bb(R)^n$ 为开集，$M : bb(R)^n -> bb(R)^(d times d)$ 为连续可积的矩阵值权，并在 $Omega$ 上逐点正定。

#definition[矩阵加权均值与方差][
设 $Z = integral_Omega M(g) dif g$ 为矩阵总质量。对 $f : bb(R)^n -> bb(R)^d$，定义
$ bar(f)_M = Z^(-1) integral_Omega M(g) f(g) dif g, quad op("Var")_M (f) = integral_Omega lr(chevron.l f(g) - bar(f)_M, M(g) (f(g) - bar(f)_M) chevron.r) dif g. $
当 $Omega$ 非空时 $Z$ 正定，故均值有定义；方差恒非负，并满足分解 $op("Var")_M (f) = integral_Omega lr(chevron.l f(g), M(g) f(g) chevron.r) dif g - lr(chevron.l bar(f)_M, Z bar(f)_M chevron.r)$。
]

曲率条件由矩阵值 Bakry–Émery 张量给出：其 $(i, j)$ 块为 $cal(R)_(i j) = (partial_i M) M^(-1) (partial_j M) - partial_i partial_j M$，这些块拼成一个 $(n d) times (n d)$ 矩阵 $cal(R)$，与之比较的是分块度量 $cal(G)(g) = I_n times.o M(g)$。

#theorem[矩阵加权 Poincaré 不等式][
设 $M$ 光滑、逐点正定且可积，并存在 $kappa > 0$ 使 $kappa cal(G)(g) <= cal(R)(g)$ 对一切 $g in bb(R)^n$ 成立。则对每个光滑紧支的 $f : bb(R)^n -> bb(R)^d$，
$ op("Var")_M (f) <= frac(1, kappa) sum_(i=1)^n integral_(bb(R)^n) lr(chevron.l partial_i f(g), M(g) partial_i f(g) chevron.r) dif g. $
]
#proof[
在球 $B(0, 3R)$ 上对弱解 $- sum_i partial_i (M partial_i u) = M h$ 建立带光滑截断的四项 Bochner–Bakry–Émery 恒等式，曲率下界使其中的 Hessian 项非负，得到全局曲率不等式。再对移位预解式 $(-L + epsilon I) u_epsilon = f - bar(f)_M$ 令 $epsilon -> 0$，并用光滑紧支逼近把结论从测试函数推广到 $C^1$ 类。
]

一维标准高斯权与线性观测量满足全部假设；曲率下界则不能放大到超过其真实值，否则该不等式失效。

离散一侧的出发点是一个统一的差核。

#definition[p-对数 Sobolev 核][
对 $p in bb(R)$ 记 $p' = p/(p-1)$，并令
$ H_p (x) = cases((x - 1) log x & "若" p = 1, p p' (x^(1/p) - 1) (x^(1/p') - 1) & "否则") , $
其齐次化形式为 $K_p (a, b) = a H_p (b/a)$，$a, b > 0$。
]

当 $p in (0, 2]$ 时，$H_p$ 在 $(0, infinity)$ 上凸，在 $1$ 处取零且导数为零；$K_p$ 对两个变量对称、正齐次、非负，而 $p |-> K_p (a, b)$ 在 $(0, 2]$ 上递减。$p = 2$ 时 $H_2 (x) = 4 (sqrt(x) - 1)^2$，且对 $x >= 1$ 恒有 $(log x)^2 <= H_p (x)$。

设 $mu$ 为 $bb(N)$ 上处处正的概率测度，生灭生成元为 $L f (k) = D f (k) - (mu_(k-1)/mu_k) D f (k-1)$，其中 $D$ 为前向差分；其 Dirichlet 型满足分部积分 $cal(E)(f, g) = - integral f L g dif mu$。$p$-能量为 $cal(E)_p^("bd") (f) = sum_k K_p (f(k), f(k+1)) mu_k$，并有 $cal(E)(sqrt(f), sqrt(f)) = cal(E)_2^("bd") (f)/4$ 与 $cal(E)_1^("bd") (f) = cal(E)(f, log f)$。

#theorem[生灭链的 p-对数 Sobolev 不等式与尾部估计][
设 $mu$ 为 $bb(N)$ 上处处正的概率测度，$p in (0, 2]$，$C > 0$。若对所有正且有限跳跃的 $f$ 有
$ "Ent"_mu (f) <= frac(C, 4) cal(E)_p^("bd") (f), $
则 $mu$ 满足常数 $C$ 的 Poincaré 不等式；对 $0 <= q <= p$，$mu$ 也满足 $q$-对数 Sobolev 不等式，常数仍为 $C$。若 $p in (0, 1]$，则 $k |-> e^(lambda k)$ 对一切 $lambda > 0$ 可积，且存在 $c > 0$ 使当 $n$ 充分大时 $c p n log n <= log (1/mu([n, infinity)))$。
]
#proof[
先用非降主控 $g(n) = f(0) + sum_(k < n) max(D f (k), 0)$ 把测试函数化为单调函数，其 $p$-能量不超过原来的。再把尾部熵写成水平集上的积分，并以 $K_p$ 的逐步伸缩所构成的变分转移代价控制每一步，由此得到只须对单调函数验证的充分判据；指数可积性与尾部估计则由 Herbst 方法给出。
]

两点测度满足常数 $4$ 的 $p$-对数 Sobolev 不等式，而几何测度对任何 $p in (0, 2]$ 与任何常数都不满足，这说明 $p$-对数 Sobolev 不等式严格强于 Poincaré 不等式。

在乘积空间上，若有界非负可测函数 $Z$ 带有逐坐标的去一近似 $Z_i$，使 $0 <= Z - Z_i <= 1$ 且 $sum_i (Z - Z_i) <= a Z + b$，则称 $Z$ 为 $(a, b)$-自界的。

#theorem[自界函数的集中不等式][
设 $Z$ 是有限乘积概率空间上有界非负可测的 $(a, b)$-自界函数，其中 $a >= 1$，$b >= 0$。则对一切 $t >= 0$，
$ P lr(\{ Z <= bb(E) Z - t \}) <= exp lr((- t^2 / (2 (a bb(E) Z + b)))) . $
此外 $Z - bb(E) Z$ 具有次 gamma 矩母函数，因而上尾有 $exp(- c t^2 / (v + b t))$ 型的界，方差代理 $v$ 与 $a bb(E) Z + b$ 同阶。
]
#proof[
熵方法：对 $s |-> bb(E) e^(- s Z)$ 求导，用自界条件把熵项化为 $a$ 乘以 Bennett 余项，再由缩放指数主控 $a phi (s) + s <= (e^(a s) - 1)/a$ 闭合微分不等式；$a >= 1$ 是这一主控成立的充要条件。上尾则对正倾斜重复同一论证并优化参数。
]

二次型是自界与矩母函数方法的标准应用场景。

#theorem[有限样本 Hanson–Wright 不等式][
设随机向量 $X = (X_1, dots, X_n)$ 的坐标相互独立，且每个 $X_i$ 为尺度 $K$ 的次高斯变量，$A$ 为非零的 $n times n$ 实矩阵。则中心化二次型 $X^top A X - bb(E)(X^top A X)$ 具有次 gamma 矩母函数，并对 $t >= 0$ 满足双侧尾部界，其高斯型区域由 $K^4 norm(A)_F^2$ 决定，指数型区域由 $K^2 norm(A)_("op")$ 决定。若各坐标方差均为 $1$，则 $bb(E)(X^top A X) = op("tr") A$。
]
#proof[
把 $A$ 分为对角部分与非对角部分。对角部分直接展开矩母函数；非对角部分先用 Bourgain 解耦把坐标换成独立副本，再作高斯比较，最后合并两部分的次 gamma 参数。
]
