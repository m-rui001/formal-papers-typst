== 加权图上的拉普拉斯算子、临界性与热核

设 $X$ 为顶点集。函数 $b : X times X -> bb(R)$ 称为局部可和的图权，如果它非负、对称、在对角线上为零，并且对每个 $x$ 级数 $sum_y b(x, y)$ 收敛。记 $d_b(x) = sum_y b(x, y)$ ，称为加权度，并以 $x tilde.eq y$ 表示 $b(x, y) > 0$ 。这一框架不要求局部有限；局部有限的图权是每个顶点只有有限多个非零权的特例，此时可和性自动成立，而简单图的邻接示性函数给出支撑图恰为原图的图权。

#definition[形式算子与能量型][对 $f : X -> bb(R)$ ，若对每个 $x$ 有 $sum_y b(x, y) abs(f(y)) < infinity$ ，则称 $f$ 属于形式定义域 $F(X)$ ；一致有界函数与有限支撑函数 $C_c(X)$ 均属于其中。取势 $q : X -> bb(R)$ ，定义
$ (L_b f)(x) = sum_y b(x, y) (f(x) - f(y)) , quad (H_(b, q) f)(x) = (L_b f)(x) + q(x) f(x) $ 。
在 $C_c(X)$ 上，
$ h_(b, q)(phi, psi) = 1/2 sum_(x, y) b(x, y) (phi(x) - phi(y)) (psi(x) - psi(y)) + sum_x q(x) phi(x) psi(x) $
称为薛定谔能量型，其对角值记为 $h_(b, q)(phi)$ 。]

#lemma[格林公式][对任意 $phi, psi in C_c(X)$ ，有 $sum_x phi(x) (H_(b, q) psi)(x) = h_(b, q)(phi, psi)$ 。]

#proof[把两端都按边展开，利用 $b$ 的对称性将 $L_b psi$ 中的两项配对，势项逐点对应。]

#theorem[基态变换][设 $v in F(X)$ 处处为正，令 $b_v(x, y) = b(x, y) v(x) v(y)$ ，$q_v(x) = v(x) (H_(b, q) v)(x)$ 。则 $b_v$ 仍是局部可和的图权，其支撑图与 $b$ 相同，并且
$ h_(b, q)(v phi, v psi) = h_(b_v, q_v)(phi, psi) $ 。
若 $H_(b, q) v = f v$ ，则
$ h_(b, q)(phi, psi) = h_(b_v, 0)(phi / v, psi / v) + sum_x f(x) phi(x) psi(x) $ 。]

#proof[逐边代入 $b_v$ 与 $q_v$ 的定义即可；正性保证支撑图不变，而 $u / v$ 属于 $b_v$ 的形式定义域当且仅当 $u$ 属于 $b$ 的形式定义域。]

#definition[非负性、次临界性与临界性][型 $h_(b, q)$ 称为非负的，如果对每个 $phi in C_c(X)$ 有 $h_(b, q)(phi) >= 0$ 。若它非负且存在不恒为零的非负函数 $w$ ，使 $sum_x w(x) phi(x)^2 <= h_(b, q)(phi)$ 对所有 $phi in C_c(X)$ 成立，则称其为次临界的；非负而非次临界的型称为临界的。]

#theorem[临界型与 Agmon 基态][设 $(X, b)$ 为可数无限连通加权图，$h_(b, q)$ 临界。则存在 $v in F(X)$ ，使 $v > 0$ 且 $H_(b, q) v = 0$ ；这样的 $v$ 称为 Agmon 基态。反之，若非负型具有零序列，即 $0 <= e_n <= v$ 、$e_n -> v$ 逐点且 $h_(b, q)(e_n) -> 0$ ，则该型临界。]

#proof[取能量趋于零的有限支撑逼近列，用能量型的 Fatou 引理与格林公式得到 $H_(b, q) v = 0$ ，严格正性则由离散 Harnack 原理给出。]

#proposition[离散 Hopf–Rinow 定理][设 $G$ 为局部有限连通图，边权 $w$ 正且对称，$rho(u, v)$ 为连接 $u, v$ 的途径的权之和的下确界。则下列条件等价：$(X, rho)$ 为完备度量空间；每个闭球只含有限多个顶点；每条无重复顶点的射线的途径权之和发散。完备时，任意两点由一条权恰为 $rho(u, v)$ 的简单路径连接。]

在带正顶点测度 $m$ 的加权图上，每个有限子集 $U$ 给出 Dirichlet 算子 $H_U$ 与热核 $p_t^U$ ，它对称、非负、满足 Chapman–Kolmogorov 恒等式 $p_(s + t)^U(x, y) = sum_(z in U) m(z) p_s^U(x, z) p_t^U(z, y)$ ，并关于区域单调。对有限子集取上确界即得极小热核 $p_t(x, y)$ ，它满足同一半群恒等式与次 Markov 性质 $sum_z m(z) p_t(x, z) <= 1$ 。等号恒成立时称图随机完备；它等价于弱 Omori–Yau 极大值原理，而归一化度 $d_b(x) / m(x)$ 一致有界是随机完备的充分条件。

#corollary[非抛物性推出随机完备][若全局 Green 核 $G(x, y) = integral_0^infinity p_t(x, y) upright("d") t$ 对所有 $x, y$ 有限，则 $(X, b, m)$ 随机完备。]

覆盖与商图有相应的理论：若 $pi : tilde(V) -> V$ 满射，且存在正函数 $lambda$ 使 $sum_(x in pi^(-1)(\{u\})) tilde(w)(x, y) = lambda(pi(y)) w(u, pi(y))$ ，则称 $pi$ 为加权图的覆盖，此时 $d_(tilde(w))(x) = lambda(pi(x)) d_w(pi(x))$ 。在有限纤维且保持权的群作用下，轨道投影是到商图的覆盖；有限纤维覆盖给出归一化拉普拉斯谱的包含，强正则时取等号。

#remark[典型例子][半直线 $bb(N)$ 上的单位近邻权给出临界的纯拉普拉斯型，线性斜坡列 $e_n(k) = max(1 - k / (n + 1), 0)$ 的能量为 $1 / (n + 1)$ ；在原点加一个正的单点势后，所得型变为次临界。]
