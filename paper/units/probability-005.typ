== 分枝过程：树、级联与极限定理

设 $beta$ 为可数集，$beta^*$ 为有限词的集合。Ulam–Harris 树由配置 $omega : beta^* -> bb(N)$ 给出，$omega(u)$ 是顶点 $u$ 的后代数，$omega(u) = 0$ 时称 $u$ 为叶。记 $L_n(omega)$ 为第 $n$ 代存活词集，$Z_n(omega) = |L_n(omega)|$ 为第 $n$ 代种群大小，$B_R(omega) = union.big_(n <= R) L_n(omega)$ 为根周围半径 $R$ 的闭测地球。对 $v in beta^*$，子树平移 $theta_v omega$ 由 $theta_v omega(u) = omega(v u)$ 给出，其中 $v u$ 表示词的连接。若各顶点的标号独立地按概率测度 $pi$ 分布，则乘积测度在坐标映射下推前为 $pi$，在子树平移下不变，不同子树上的可测函数相互独立。

#theorem[König 引理与 Łukasiewicz 编码][ 树 $omega$ 含无穷存活射线，当且仅当每一代 $Z_n(omega) > 0$。有限有根有序树与 Łukasiewicz 路径一一对应：按字典序排列顶点，以 $k_u - 1$ 为步长作部分和，所得路径非负且终止于 $-1$。]
#proof[ 第一部分是 König 无穷引理。第二部分中，非负性来自每个真前缀的顶点数不少于其内部顶点数；逆向构造由 Kemperman 循环引理给出，即对步长均不小于 $-1$ 且总和为 $-1$ 的整数序列，恰有一个循环旋转满足上述条件。]

把配置在死顶点处归零即得局部有限平面树，按共同截断深度赋以超度量后它成为波兰空间。

在同一个乘积空间上取可测权重 $W_b : alpha -> bb(R)$，$b in beta$，定义沿长 $k$ 的词 $u$ 的级联权 $product_(r < k) W_(u_r)(omega(u_0, dots, u_(r-1)))$，并令第 $k$ 层总质量 $M_k$ 为对所有长 $k$ 的词求和。记 $m = sum_b integral W_b dif pi$，$rho = sum_b integral W_b^2 dif pi$。则 $bb(E)[M_k] = m^k$，且当 $m = 1$ 时

$ bb(E)[M_k^2] = 1 + (sum_(j < k) rho^j) integral (sum_b W_b - 1)^2 dif pi . $

#theorem[乘法级联的收敛][ 设 $W_b >= 0$，$m = 1$ 且 $rho < 1$。则 $M_k$ 几乎必然收敛到 $M_infinity$，极限属于 $L^2$ 且 $bb(E)[M_infinity] = 1$，并满足平滑方程 $M_infinity(omega) = sum_b W_b(omega(emptyset)) M_infinity(theta_[b] omega)$。若 $|beta| >= 2$ 且每个 $W_b$ 几乎必然为正，则 $M_infinity > 0$ 几乎必然。]
#proof[ 二阶矩公式给出 $L^2$ 增量的几何衰减，故可在平移不变的全测度事件上逐层取极限；根与各子树的独立性给出平滑方程，$L^2$ 收敛给出期望守恒。]

离散时间 Galton–Watson 过程由 $bb(N)$ 上的后代分布 $mu$ 决定。复合随机和 $cal(C)(nu, mu) = integral mu^{*m} dif nu(m)$ 满足结合律，其生成函数为 $G_nu$ 与 $G_mu$ 的复合；从 $i$ 个祖先出发的 $n$ 步转移测度 $P_n(mu, i)$ 满足分枝性质与 Chapman–Kolmogorov 方程，生成函数为 $G_mu^((n))(s)^i$，一阶矩为 $i m(mu)^n$，这里 $G_mu^((n))$ 是 $G_mu$ 的 $n$ 次迭代，$m(mu) = integral k dif mu(k)$。分枝机制 $Psi_mu(u) = 1 - u - G_mu(1 - u)$ 的最小零点即灭绝概率 $q = sup_n G_mu^((n))(0)$；当 $q < 1$ 时，Harris–Sevastyanov 变换给出均值为 $G_mu'(q)$ 的次临界分布，灭绝概率的收敛速度由 $G_mu'(q)$ 的幂次控制。有限树的 Galton–Watson 树权之和恰为 $q$。

#theorem[临界二分与 Kesten–Stigum 定理][ 设 $mu$ 的均值有限。若 $m(mu) < 1$，或 $m(mu) = 1$ 且 $mu({1}) < 1$，则 $q = 1$；若 $m(mu) > 1$，则 $q < 1$。再设函数 $k log k$ 关于 $mu$ 可积，则归一化鞅 $W_n = Z_n / m(mu)^n$ 在 $L^1$ 中收敛到 $W_infinity$，$bb(E)[W_infinity] = 1$，且 $bb(P)(W_infinity = 0) = q$。]
#proof[ 灭绝概率的刻画由 $G_mu$ 的单调性与不动点给出。二阶矩有限时 $W_n$ 在 $L^2$ 中收敛；一般情形对后代分布作截断，并用 $k log k$ 的可积性控制截断误差。]

多类型情形考虑有限类型集 $iota$ 上的随机替换过程：类型 $i$ 的个体抽取后代向量，一步转移核由卷积幂给出，后代均值矩阵 $M_(i j)$ 决定一阶矩的传播。记 $M$ 的正右特征向量为 $r$，相应特征值为 $rho$。

#theorem[多类型 Kesten–Stigum 定理][ 设 $M$ 为本原矩阵，$r > 0$，$M r = rho r$，$rho > 1$，且后代分布满足 $L log L$ 条件。则 $W_t = chevron.l alpha_t, r chevron.r / rho^t$ 几乎必然收敛到 $W_infinity$，在存活事件上 $W_infinity > 0$，且 $alpha_t / rho^t$ 收敛到 $W_infinity$ 与 $M$ 的左特征向量的乘积。若 $rho < 1$，则过程在有限随机时刻灭绝。]

从单个类型 $i$ 出发的总后代数，其多元生成函数满足 Good 隐函数方程；对独立的 Poisson 后代，几乎必然灭绝当且仅当 $M$ 的 Perron 根不超过 $1$。

连续时间部分先取二元出生–死亡树：每个顶点独立地带有持留时间、分裂指示与突变数，出生率 $b > 0$，死亡率 $d >= 0$。根与两棵子树在该树测度下具有乘积分布。中性位点频率谱可积，并可表为出生时间的积分。

#theorem[连续时间分枝的矩与 Kolmogorov 方程][ 对二元出生–死亡树，种群大小几乎必然有限，$bb(E)[Z(t)] = e^((b - d) t)$，生成函数 $bb(E)[s^(Z(t))]$ 是二元 Riccati 方程的闭式解。更一般地，设 $P_(i j)(t)$ 为由强度序列 $(a_j)$ 生成的连续时间 Markov 分枝半群，$f(z) = sum_j a_j z^j$，$F(t; z) = sum_j P_(1 j)(t) z^j$，则 $partial_t F(t; z) = f(F(t; z))$，且当 $|z| < 1$ 时 $f(F(t; z)) = f(z) partial_z F(t; z)$。]
#proof[ 第一部分由沿存活词的出生时间分解与子树独立性得到。Kolmogorov 方程由 $t = 0^+$ 处差商按 $ell^1$ 范数收敛到强度序列，再对半群复合恒等式求导得到。]

临界时一阶矩守恒，存活概率趋于 $0$；条件于长期存活的 $Q$-过程以 $cal(Q)_(i j)(t) = (j/i) P_(i j)(t)$ 为转移律，其不变测度由 $s / f(s)$ 的系数给出。重尾临界强度可取 $f(s) = a_0 (1 - s)^(1 + nu)$，且满足 $0 < a_0 < -a_1 = sum_(j != 1) a_j < infinity$ 与 $sum_j j a_j = 0$ 的强度序列都生成一个分枝半群。

Bellman–Harris 过程给每个顶点独立的寿命，出生时间沿祖先链累加，$t$ 时刻的存活顶点满足 $B_u <= t < D_u$。若后代均值 $m$ 有限且 $m mu({0}) < 1$，则过程几乎必然不爆破。

#theorem[Bellman–Harris 更新方程][ 平均种群满足 $M(t) = mu((t, infinity)) + m integral_0^t M(t - x) dif mu(x)$，生成函数满足 $F_t(s) = s mu((t, infinity)) + integral_0^t G_nu(F_(t - x)(s)) dif mu(x)$；在 $m mu({0}) < 1$ 时，两者的局部有界可测解唯一。]

寿命取单位分布时，上述理论在整数时刻恢复离散时间的迭代；取速率为 $r$ 的指数分布时，$M(t) = e^((m - 1) r t)$，且 $partial_t F_t(s) = r (G_nu(F_t(s)) - F_t(s))$。

在亚临界二元 Galton–Watson 树上以概率 $beta$ 标记叶。记 $K$ 为被标记叶数，$L_*$ 为均匀选取的被标记叶，$x = sqrt(1 - 4 p (1 - p)(1 - beta))$。则 $bb(P)(K = 0) = (1 - x) / (2 p)$，$bb(E)[K] = beta (1 - p) / (1 - 2 p)$，被标记叶深度总和的期望为 $2 p beta (1 - p) / (1 - 2 p)^2$；给定 $K = k >= 1$，均匀选取被标记叶与均匀选取叶同分布。
