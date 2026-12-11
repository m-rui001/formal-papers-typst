== 最优传输的锥构造与经验 1-Wasserstein 收敛速率

设 $(X, d_X)$ 为伪度量空间。函数 $Omega : bb(R) -> [0, 1]$ 称为锥衰减核，若它在 $(-infinity, 0]$ 上恒等于 $1$，在 $(0, infinity)$ 上严格小于 $1$，并满足次乘法性 $Omega(u + v) >= Omega(u) Omega(v)$。次乘法性蕴含 $Omega$ 单调不增，故 $Omega$ Borel 可测，且 $Omega(z) = 1$ 当且仅当 $z <= 0$；对任意 $c > 0$，$z |-> Omega(z / c)$ 仍是锥衰减核。截断余弦核 $Omega_"HK"(z) = cos(min(max(z, 0), pi / 2))$ 与高斯核 $Omega_"GH"(z) = exp(-max(z, 0)^2)$ 是两个典型例子。

#definition[广义度量锥][给定尺度参数 $delta > 0$ 与锥衰减核 $Omega$，$X$ 上的广义度量锥由顶点 $o$ 与射线点 $[x, r]$（$x in X$，$r > 0$）组成，其距离由
$ d([x, r], [y, s]) = 2 delta sqrt(r^2 + s^2 - 2 r s Omega(d_X(x, y) / (2 delta))) $
与 $d(o, [x, r]) = 2 delta r$ 给出。]

若这一距离在 $X$ 为度量空间时满足三角不等式，则称 $(delta, Omega)$ 为度量锥核。锥距离满足径向伸缩恒等式、同纤维恒等式 $d([x, r], [x, s]) = 2 delta abs(r - s)$ 以及下界 $2 delta abs(r - s) <= d([x, r], [y, s])$。截断余弦核与高斯核对每个 $delta > 0$ 都给出度量锥核。

#theorem[锥空间与异质半耦合][若 $X$ 完备可分且 $Omega$ 在 $[0, infinity)$ 上连续，则广义度量锥是 Polish 空间，径向坐标、方向坐标（在顶点之外）与映射 $(x, r) |-> [x, r]$ 均连续。$X times Y$ 上的测度对 $(gamma_0, gamma_1)$ 称为从 $mu$ 到 $nu$ 的半耦合，若 $gamma_0$ 的第一边缘为 $mu$、$gamma_1$ 的第二边缘为 $nu$；空间非空且 $nu$ 有限时它存在。两个半耦合沿三空间上的粘合可复合成新的半耦合，右空间为标准 Borel 空间时粘合存在；在紧度量 Borel 空间上，异质半耦合构成弱紧集。]

其度量工具是加权 Hellinger 亲和
$ H_Phi (mu, nu) = integral Phi(z) sqrt(frac(dif mu, dif (mu + nu))(z)) sqrt(frac(dif nu, dif (mu + nu))(z)) dif (mu + nu)(z), $
它与控制测度的选取无关，关于两个测度对称，并满足 $H_1 (mu, nu) <= sqrt(mu(Z) nu(Z))$，等号当且仅当 $nu(Z) mu = mu(Z) nu$。乘积空间上的张量 Hellinger 亲和在权函数分离变量时分解为边缘亲和之积，且关于测度单调、关于权有限可加。

以下设 $hat(mu)_omega = K^(-1) sum_(k < K) delta_(omega_k)$ 为独立样本 $omega in X^K$ 的经验测度。Hoeffding 不等式给出可测集上经验频率偏差的指数衰减界，对两两不交的可测集族则有控制 $ell_1$ 偏差的 Bernstein 型集中不等式。若 $integral exp(norm(x)^a) dif mu(x) <= A$ 且 $a > 1$，则由 $norm(x) <= exp(norm(x)^a)$ 知 $mu$ 的一阶矩有限，且尾部一阶矩、经验截断尾部偏差与经验平均范数的大偏差均受指数型上界控制。

以 $D_R$ 记 $bb(R)^p$ 中的 $infinity$-范数闭球。把 $[-R, R]$ 逐层二等分，得到 $D_R$ 的嵌套剖分：第 $L$ 层有 $2^(p L)$ 个二进小立方体，每个点与其中心的距离不超过 $R / 2^L$，第 $L + 1$ 层的小立方体含于其父立方体。再令 $B_0 = D_1$，$B_n = D_(2^n) without D_(2^(n-1))$，则 $B_0, dots, B_N$ 覆盖 $D_(2^N)$，且伸缩指数矩条件给出 $mu(B_n) <= A exp(-(2^(n-1))^a)$。

#lemma[多尺度望远镜界][设 $B subset.eq D_(2^n)$ 可测，$C_(m, u)$ 为 $B$ 在第 $m$ 层的二进小立方体。则对任意 Lipschitz 常数为 $1$ 且 $f(0) = 0$ 的 $f$ 与任意深度 $L$，
$ abs(integral_B f dif nu - integral_B f dif mu) <= sum_(m < L) (2^n / 2^(m + 1)) sum_u abs(nu(C_(m, u)) - mu(C_(m, u))) + 2^n (nu(B) + mu(B)). $]

在内壳层与中间外壳层上分别取定各层容差，使带权总和不超过 $epsilon$ 的固定份额，再用 Bernstein 集中估计每个小立方体上的频率偏差，即得壳层上的集中不等式。

#theorem[经验 1-Wasserstein 距离的集中][设 $E$ 为维数 $p != 2$ 的有限维实赋范空间，$mu$ 为 $E$ 上的 Borel 概率测度，$a > 1$，$A >= 1$，且 $integral_E exp(norm(x)^a) dif mu(x) <= A$。则存在只依赖于 $E$、$a$、$A$ 的常数 $c > 1$ 与 $q > 0$，使对任意样本量 $K$ 与 $epsilon > 0$，
$ mu^(times.o K) lr(\{ omega : W_1 (mu, hat(mu)_omega) > epsilon \}) <= cases(c exp(-q K epsilon^(max(p, 2))) & "若" epsilon <= 1, c exp(-q K epsilon^a) & "若" epsilon > 1). $]
#proof[先在 $infinity$-范数坐标下证明：伸缩指数矩条件把问题截断到有限个二进壳层，多尺度望远镜界把壳层上的 Kantorovich–Rubinstein 偏差化为各层小立方体上经验频率偏差的加权和，再对内壳层、中间外壳层与最外层分别用 Bernstein 集中与并集界，并把各层误差预算相加。一般范数的情形由 Auerbach 定理归结为此：$p$ 维实赋范空间与 $bb(R)^p$ 的 $infinity$-范数空间线性等价，可取坐标映射的 Lipschitz 常数为 $1$、其逆的 Lipschitz 常数为 $p$，沿此映射推前耦合即可。]

把上述尾界看作 $epsilon$ 的分段函数，它关于 $epsilon$ 与 $K$ 均单调不增。给定置信水平 $beta$，反解可得闭式半径
$ r_K = cases((log(c / beta) / (q K))^(1 / max(p, 2)) & "若" log(c / beta) / q <= K, (log(c / beta) / (q K))^(1 / a) & "否则"), $
使尾界在 $r_K$ 处的取值恰为 $beta$；只要 $log(c / beta_K) / K -> 0$，就有 $r_K -> 0$。常数 $c > 1$ 的要求不可去掉，对称两点分布给出反例。

#corollary[几乎必然收敛][在无限乘积空间 $X^bb(N)$ 上赋予乘积测度 $mu^(times.o bb(N))$。若 $mu$ 满足上述尾界且标定半径趋于 $0$，则由 Borel–Cantelli 引理，对几乎每个样本，经验测度最终落在半径 $r_K$ 的 $1$-Wasserstein 球内，因而 $W_1 (mu, hat(mu)_K) -> 0$ 几乎必然成立。]

欧氏空间上的速率由
$ rho_d (n) = cases(0 & "若" n = 0 "或" d = 0, n^(-1 / 2) & "若" d = 1, log(n + 2) / sqrt(n) & "若" d = 2, n^(-1 / d) & "若" d >= 3) $
给出，它趋于 $0$ 且满足 $n^(-1 / 2) <= rho_d (n)$。

#theorem[欧氏空间上的经验速率][设 $d >= 1$，$q > 2$，记 $M_q (mu)$ 为 $mu$ 的 $q$ 阶矩。存在只依赖于 $d$ 与 $q$ 的常数 $C > 0$，使对每个具有有限 $q$ 阶矩的 Borel 概率测度 $mu$，
$ bb(E) lr([ W_1 (mu, hat(mu)_n) ]) <= C (1 + sqrt(M_q (mu))) rho_d (n), $
并对 $epsilon > 0$ 有 $mu^(times.o n) lr(\{ omega : W_1 (mu, hat(mu)_omega) > epsilon \}) <= C (1 + sqrt(M_q (mu))) rho_d (n) / epsilon$。]
#proof[对二进壳层与二进小立方体使用二项分布的 $L^1$ 偏差估计与离散 Cauchy–Schwarz 不等式求和，再用 Markov 不等式得到尾界。]

这些速率是最优的：单位立方体 $[0, 1]^d$ 上的均匀测度给出确定性的 $n^(-1 / d)$ 下界，而对称两点测度 $(delta_0 + delta_(e_0)) / 2$ 以正概率给出 $1 / (4 sqrt(n))$ 的下界。
