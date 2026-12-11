== 生成函数与泛型链

设 $P in bb(R)[X]$ 且 $P(1) > 0$。定义多项式均值 $mu(P) = P'(1) / P(1)$ 与多项式方差 $sigma^2(P) = P''(1) / P(1) + mu(P) - mu(P)^2$。二者对乘法可加，即 $mu(P Q) = mu(P) + mu(Q)$、$sigma^2(P Q) = sigma^2(P) + sigma^2(Q)$，且 $mu$ 对非零数乘不变。对 $p in bb(R)$ 记 Bernoulli 因子 $F_p (X) = (1-p) + p X$；有限族 $(p_i)_(i in iota)$ 的 Poisson–binomial 律的概率生成函数正是 $product_(i in iota) F_(p_i)$ 的取值。

#theorem[Harper 分解][设 $P$ 在实数上完全分裂、系数非负且 $P(1) > 0$，其根按重数记为 $r_1, dots, r_m$。令 $p_i = (1 - r_i)^(-1)$，则 $P = P(1) product_(i=1)^m ((1-p_i) + p_i X)$，且 $mu(P) = sum_(i=1)^m p_i$；当 $P(1) = 1$ 时，$P$ 就是相应 Poisson–binomial 律的生成多项式。]

#proof[把 $P$ 写成 $c product_i (X - r_i)$ 并除以 $P(1) = c product_i (1 - r_i)$，每个因子化为 $(X - r_i)/(1 - r_i) = (1-p_i) + p_i X$；非负系数保证 $p_i$ 落在单位区间，均值公式由可加性给出。]

#theorem[Darroch 众数不等式][设 $0 <= p_i <= 1$，$m$ 为相应 Poisson–binomial 律的离散众数，即对一切 $k in bb(N)$ 有 $nu(lr(\{k\})) <= nu(lr(\{m\}))$。则 $abs(m - sum_(i in iota) p_i) < 1$。特别地，若均值 $sum_i p_i$ 为整数 $K$，则众数唯一且等于 $K$；二项分布是各参数相等的特例。]

#proof[先用互补对称性 $p_i mapsto 1 - p_i$ 以及剔除 $p_i in lr(\{0,1\})$ 的确定性试验，约化到 $0 < p_i < 1$；此时相邻项递推给出单点质量的对数凹性，与单侧上界 $m < sum_i p_i + 1$ 合并即得结论。]

对整数值随机变量 $X : Omega -> bb(Z)$，定义 Laurent 概率生成函数 $L_X (u) = integral_Omega u^(X(omega)) dif P$。它在 $u != 0$ 时把独立和与卷积变成乘法；取 $u = e^t$ 恢复矩母函数；若 $omega mapsto v^(X(omega))$ 在 $1$ 附近可积，则 $L_X$ 在 $1$ 处可微，导数为 $bb(E)[X]$。有限测度由其复值生成函数在单位圆上的取值唯一确定，也由实值函数在 $1$ 附近的芽确定。例如 Skellam 律的生成函数为 $exp(r_1 (u-1) + r_2 (u^(-1) - 1))$，故独立 Skellam 变量相加即速率相加。有限坐标集上，整数值随机向量 $X$ 的多元生成函数为 $integral_Omega product_(i in iota) u_i^(X_i (omega)) dif P$：在 $S$ 外令 $u_i = 1$ 得限制向量的生成函数，坐标独立时它分解为各坐标因子之积，沿 $u_i = w^(c_i)$ 求值恢复整数线性组合的一元生成函数，单位环面上的复值函数唯一确定有限测度。对取值于 $bb(N)^iota$ 的概率质量函数，多元生成函数 $G(x) = sum_(k in bb(N)^iota) p(k) product_i x_i^(k_i)$ 在 $abs(x_i) <= 1$ 时满足同样的边缘化与独立分解，其形式偏导级数给出坐标一阶矩。若有限测度的总质量最终有界，且其多元生成积分在 $(0, delta)^iota$ 上收敛，则相应概率测度沿任意滤子弱收敛，有下界的整数值格点亦然。

设实形式幂级数 $f = sum_n a_n X^n$ 在半径 $R > 0$ 的开圆盘内收敛，$a_n >= 0$，$a_0 > 0$，且某个正指标系数严格为正。对 $t in [0, R)$，指数倾斜给出 $bb(N)$ 上的质量 $a_n t^n / f(t)$。令 $phi(s) = log f(e^s)$，则 $phi'$ 与 $phi''$ 分别为倾斜分布的均值与方差，故均值严格递增，$t > 0$ 时方差严格为正。复值生成函数在闭单位圆盘上以总质量为界，并在开圆盘内严格收缩，只要正整数处有正质量；指数尾条件保证它在半径 $e^(beta^(-1))$ 的开圆盘上解析。单位立方体 $[0,1]^iota$ 上单调自映射的迭代收敛到最小不动点，它位于每个预不动点之下。

现在转向泛型链。设 $T$ 带距离或伪 $K$-拟度量 $d$。有限子集序列 $(S_n)$ 称为可容许的，若 $S_0$ 为单点、$S_n subset S_(n+1)$ 且 $abs(S_n) <= 2^(2^n)$。

#definition[泛型链泛函][对 $p > 0$，$gamma_p (T, d) = op("inf")_((S_n) "可容许") op("sup")_(t in T) sum_(n >= 0) 2^(n/p) op("inf")_(s in S_n) d(t, s)$。等价地可用嵌套分割序列定义 $gamma_alpha$，子集形式被分割形式控制，至多相差因子 $1 + 2^(1/p)$。]

该泛函对子集单调、对 Lipschitz 映射收缩、对距离正数倍齐次，并对距离之和次可加；有限集有 $gamma_1 (T,d) <= 4 D log abs(T)$，$D$ 为距离上界。

#theorem[Dudley 熵界][在伪 $K$-拟度量空间中，记 $N_0 = 1$、$N_(h+1) = 2^(2^(h+1))$，以 $e_n (T,d)$ 记内部覆盖熵数，则 $gamma_2 (T,d) <= (2 + 2 sqrt(2)) K sum_(h >= 0) 2^(h/2) e_(N_h) (T,d)$。一般 $gamma_alpha$ 也有二进熵界与连续 Dudley 积分界，反向不等式不成立。]

#proof[由各尺度的外部覆盖构造 Voronoi 细化的嵌套分割序列，使其第 $h+1$ 层胞腔的直径由 $e_(N_h)$ 控制，再逐项求和。]

高斯一侧的基本工具是 Cameron–Martin 平移恒等式，它给出对称可测集 $K$ 的位移下界 $gamma(y + K) >= e^(-norm(y)^2/2) gamma(K)$；对偶 Sudakov 界断言单位欧氏球中关于半范数 $p$ 的 $2 epsilon$-分离集满足 $abs(F) <= 2 exp(2 (bb(E)[p(g)] / epsilon)^2)$；Borell–TIS 给出有限高斯上确界的集中；Sudakov 下界为 $w(A) >= a sqrt(log abs(A)) / 200$，$a$ 为两两欧氏距离的下界。

#theorem[主化测度定理][设 $T subset bb(R)^d$ 有界，$d_mu (x,y) = sqrt(sum_i mu_i (x_i - y_i)^2)$，$g$ 为各坐标独立、方差为 $mu_i$ 的高斯向量。则存在绝对常数 $c_1, c_2 > 0$ 使 $c_1 gamma_2 (T, d_mu) <= bb(E)[op("sup")_(t in T) lr(chevron.l g, t chevron.r)] <= c_2 gamma_2 (T, d_mu)$，且 $gamma_2$ 在取凸包下不变。]

#proof[下界由对偶 Sudakov 装填界与增长条件构造的可容许分割序列得到，上界是泛型链上确界不等式用于标准高斯过程的结果；有限集情形用抽象分割定理，一般有界集另行过渡。]

#theorem[两距离 Bernstein 链式不等式][设 $(X_t)_(t in T)$ 为有限非空指标集上的过程，$d_1, d_2$ 为伪度量，并且只要 $r d_1 (s,t) <= u$ 与 $r d_2 (s,t)^2 <= u^2$ 成立，就有 $P(u <= abs(X_s - X_t)) <= 2 e^(-r)$。则对一切 $u > 0$，
$ P(128 (u^2 gamma_1 (T, d_1) + u gamma_2 (T, d_2)) < op("sup")_(s,t in T) abs(X_s - X_t)) <= 128 e^(-u^2) $，
且 $bb(E)[op("sup")_(s,t in T) abs(X_s - X_t)] <= 256 (gamma_1 (T, d_1) + gamma_2 (T, d_2))$。纯亚高斯增量尾对应 $d_1 = 0$。]

#proof[沿可容许序列把增量分解为链式和，逐层用 Bernstein 尾界并对各层的选择作并界，再对参数积分得到期望界。]

对有界矩阵集 $cal(A)$ 与标准高斯向量 $xi$，令 $Z = op("sup")_(A in cal(A)) abs(norm(A xi)_2^2 - norm(A)_F^2)$。有限矩阵集上有 $L^p$ 界 $(bb(E)[Z^p])^(1/p) <= 21000 E + 64 sqrt(p) V + 256 p U$，$p >= 1$，其中 $E, V, U$ 由算子范数距离与 Frobenius 范数距离的链式泛函及算子半径给出；由此得到尾界 $P(Z >= 252000 E + t) <= 2 exp(- op("min")(t^2 / V^2, t / U) / 5000000)$，实与真复情形均成立。若有界集 $T$ 满足逐点非负性 $op("sup")_(t in T) lr(chevron.l t, g chevron.r) >= 0$ 且其高斯期望严格为正，则 $T$ 可被至多 $L$ 个闭半空间覆盖，$L$ 为绝对常数，两个假设都不可去。均匀 $p$-凸性给出欧氏球上的 $ell_2$ 熵链式界，增长泛函方法把 $gamma_2$ 的上界归结为分离集族的增长条件。
