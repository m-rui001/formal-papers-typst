== 相对熵的界、链式法则与信息投影

设 $(X, cal(A))$ 为可测空间，$mu$、$nu$ 为其上的有限测度，$D(mu parallel nu)$ 为 $mu$ 关于 $nu$ 的相对熵。记 $f = dif mu / dif nu$，$ell = op("log") f$。只要 $D(mu parallel nu) < infinity$，就有 $mu$ 关于 $nu$ 绝对连续且 $ell$ 关于 $mu$ 可积；而 $ell$ 的负部无条件可积，其积分不超过总变差范数的一半。对数似然比的一阶绝对矩满足
$ integral abs(ell) dif mu <= D(mu parallel nu) + sqrt(2 D(mu parallel nu)) $，
结合二次根包络 $x + sqrt(2x) <= 2 sqrt(2) x^(1/2)$（$x < 2$）与 $x + sqrt(2x) <= 2x$（$x >= 2$），可反解出 $D$ 的幂次下界。

#definition[散度与距离][
设 $mu$、$nu$ 为概率测度，$xi$ 为同时控制二者的 $sigma$-有限测度，$f = dif mu / dif xi$，$g = dif nu / dif xi$。定义总变差范数 $d_"TV"(mu, nu)$（即 $mu$ 与 $nu$ 在事件上差值上确界的两倍）、Hellinger 亲和度
$ rho(mu, nu) = integral_X sqrt(f g) dif xi $、
平方 Hellinger 距离 $H^2(mu, nu) = integral_X (sqrt(f) - sqrt(g))^2 dif xi$，
以及 Pearson 散度 $chi^2(mu parallel nu) = integral_X (f/g - 1)^2 dif nu$（当 $mu$ 关于 $nu$ 绝对连续时，否则取 $infinity$）。这些量均与控制测度 $xi$ 的选取无关。
]

#theorem[Pinsker 不等式与散度比较][
设 $mu$、$nu$ 为概率测度且 $D(mu parallel nu) < infinity$。则
$ d_"TV"(mu, nu) <= sqrt(2 D(mu parallel nu)) $，$ d_"TV"(mu, nu)^2 <= 4 (1 - op("exp")(- D(mu parallel nu))) $，
且对任意可测事件 $A$ 有 $abs(mu(A) - nu(A)) <= sqrt(D(mu parallel nu) / 2)$。此外
$ H^2(mu, nu) <= D(mu parallel nu) <= chi^2(mu parallel nu) $，
$ rho(mu, nu)^2 >= op("exp")(- D(mu parallel nu)) $，
并在 $chi^2(mu parallel nu) < infinity$ 时有 $D(mu parallel nu) <= op("log")(1 + chi^2(mu parallel nu))$。
]

#proof[
标量不等式 $3 (u - 1)^2 <= (2 u + 4) (u op("log") u + 1 - u)$ 对密度逐点积分，再配合 Cauchy–Schwarz 不等式即得 Pinsker 界；Bretagnolle–Huber 界由 Hellinger 亲和度与两点检验的 Le Cam 界导出；其余比较都是密度逐点不等式的积分，二元情形下这些界是精确的。
]

#theorem[链式法则、数据处理与收缩系数][
设 $cal(Z)$、$cal(Y)$ 为标准 Borel 空间，$mu$、$nu$ 为 $cal(Z)$ 上的有限测度，$T : cal(Z) -> cal(Y)$ 可测。则
$ D(mu parallel nu) = D(T_* mu parallel T_* nu) + integral_Y D(mu_y parallel nu_y) dif (T_* mu)(y) $，
其中 $mu_y$、$nu_y$ 为给定 $T = y$ 的正则条件分布；等号在第二项为零时成立，当且仅当两者的条件分布几乎处处相同。特别地，$H$ 步 Markov 路径测度间的相对熵等于初始分布的相对熵与各步转移核相对熵沿第一条链平均之和。若 $kappa : X arrow.r.squiggly Y$ 为 Markov 核，$eta_"KL"(kappa)$ 为其相对熵收缩系数，则对任意概率测度 $mu$、$nu$ 有
$ D(kappa mu parallel kappa nu) <= eta_"KL"(kappa) D(mu parallel nu) $，
其中 $kappa mu$ 为核作用于 $mu$ 所得的混合测度；交叉概率为 $delta$ 的二元对称信道，其后处理收缩系数恰为 $(1 - 2 delta)^2$。
]

#proof[
对图嵌入 $z |-> (T z, z)$ 使用相对熵在可测同构下的不变性，再沿条件分布作 Fubini 展开，Markov 路径情形对步数归纳即可。强数据处理不等式是收缩系数的定义，Doeblin 小化条件给出 $eta_"KL"(kappa) <= 1 - epsilon$ 的上界，二元对称信道的精确值由两点上的 Bernoulli 极值计算得到。
]

条件互信息 $I(X; Y | Z)$ 由正则条件分布定义为条件联合律与条件边缘乘积之间的相对熵。它满足链式法则 $I(X; (Y, Z)) = I(X; Z) + I(X; Y | Z)$，并在条件独立时为零；沿 Markov 链 $Y arrow.r.squiggly X arrow.r.squiggly T$ 的数据处理不等式 $I(T; Y) <= I(X; T)$ 由此推出。条件解耦不等式则通过中心化累积量生成函数及其逆 Fenchel 共轭得到。

#theorem[指数族的 Legendre 对偶与勾股恒等式][
设 $Q$ 为 $Omega$ 上的概率测度，$Phi : Omega -> E$ 可测，$E$ 为有限维实内积空间，并设 $omega |-> op("exp") lr(chevron.l eta, Phi(omega) chevron.r)$ 对每个 $eta in E$ 关于 $Q$ 可积。令
$ A(eta) = op("log") integral exp_lr(chevron.l eta, Phi(omega) chevron.r) dif Q(omega) $，
$P_eta$ 为按该指数权倾斜的测度，$mu(eta) = integral Phi dif P_eta$。若 $Phi$ 仿射极小，则 $A$ 在 $E$ 上全局实解析且严格凸，$mu$ 是 $E$ 到闭凸支撑内部的微分同胚，其逆亦实解析。若概率测度 $P$ 满足 $integral Phi dif P = mu(eta)$，则
$ D(P parallel Q) = D(P parallel P_eta) + D(P_eta parallel Q) $。
]

#proof[
配分函数的 Taylor 展开给出实解析性，Hölder 不等式给出凸性，协方差算子的正定性给出严格凸性与局部微分同胚，再由凸支撑相对内部上的满射性得到整体结论。勾股恒等式是 Bregman 恒等式 $D(P_(eta_1) parallel P_(eta_2)) = A(eta_2) - A(eta_1) - lr(chevron.l eta_2 - eta_1, mu(eta_1) chevron.r)$ 的积分形式。
]

#theorem[有界支撑信息投影的对偶表示][
设 $p$ 为支撑在 $[0, 1]$ 上的概率测度，$m$ 满足 $integral x dif p(x) < m < 1$。令 $K^+(p, m)$ 为所有支撑在 $[0, 1]$ 且均值不小于 $m$ 的概率测度 $q$ 上 $D(p parallel q)$ 的下确界。则
$ K^+(p, m) = op("sup")_(0 <= lambda < 1/(1 - m)) integral op("log")(1 + lambda (m - x)) dif p(x) $，
并且 $2 (m - integral x dif p(x))^2 <= K^+(p, m)$。均值约束取等号、均值落入给定集合、以及均值不超过 $m$ 的投影各有相应变体；反射 $x |-> 1 - x$ 把最后一种情形化为前一种。
]

#example[闭式与高斯信道][
对正参数向量 $a_1$、$a_2$，Dirichlet 分布间的相对熵为
$ op("log") frac(Gamma(sum_i a_1(i)), Gamma(sum_i a_2(i))) + sum_i op("log") frac(Gamma(a_2(i)), Gamma(a_1(i))) + sum_i (a_1(i) - a_2(i)) (psi(a_1(i)) - psi(sum_j a_1(j))) $，
其中 $psi$ 为 digamma 函数；Beta 分布的情形是 $op("log") compose beta$ 的 Bregman 散度，并在仿射推送下不变。非退化 Cauchy 分布间的相对熵有限且对称，一旦尺度退化为点质量则相对熵为无穷。对协方差分别为 $Sigma_X$、$Sigma_W$ 的加性高斯信道，
$ I(X; X + W) <= frac(1, 2) op("log") frac(op("det")(Sigma_X + Sigma_W), op("det") Sigma_W) $，
输入为高斯时取等；标量复高斯信道给出 $op("log")(1 + norm(a)^2 sigma_X^2 / sigma_N^2)$。
]
