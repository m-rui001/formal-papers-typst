== 复 Wishart 分布、相关指数分布族与能量距离

记 $p$ 为正整数。复多元 Gamma 函数定义为
$ Gamma_p(L) = pi^(p(p-1)/2) product_(i<p) Gamma(L-i) $。
Goodman 的复 Wishart 族是 $p times p$ Hermite 矩阵锥上的概率测度。

#definition[复 Wishart 密度][
设 $S$ 为 $p times p$ 正定 Hermite 矩阵，$L > p-1$。尺度为 $S$、自由度为 $L$ 的复 Wishart 分布在正定矩阵 $W$ 处的密度为
$ L^(p L) op("det")(W)^(L-p) / (op("det")(S)^L Gamma_p(L)) $，
在其余处为零。
]

在 $2 times 2$ 情形，Hermite 矩阵由对角元 $(a,b)$ 与非对角元 $z$ 参数化，其正定当且仅当 $a>0$、$b>0$ 且 $norm(z)^2 < a b$；取 $z = sqrt(sigma_11 sigma_22) rho_c$ 即得由信道相关系数参数化的协方差矩阵。该分布的矩阵期望恰为 $S$。对复随机变量 $X, Y$，信道相关系数定义为
$ rho_c(X,Y) = (integral X overline(Y) dif mu) / (sqrt(integral norm(X)^2 dif mu) sqrt(integral norm(Y)^2 dif mu)) $；
对中心化的两信道真复高斯向量，其值与协方差矩阵中的参数 $rho_c$ 一致。

设 $Y$ 为 $m times N$ 复随机矩阵，其列相互独立，各列为均值 $M_(dot k)$、公共协方差 $Sigma$ 的真复高斯向量。Gram 矩阵 $W = Y Y^*$ 恒为 Hermite 半正定；左乘 $A$ 使其变为 $A W A^*$，而以 $Sigma^(1/2)$ 的逆作白化则把其分布化为协方差为恒等阵的相应分布。

#theorem[Gram 矩阵的一阶矩][
若 $Sigma$ 半正定，则 $W = Y Y^*$ 的每个元素皆可积，且
$ bb(E)(W_(i j)) = N Sigma_(i j) + (M M^*)_(i j) $。
]

#proof[按列的独立性与真复高斯向量的二阶矩展开，再对矩阵元素逐项积分。]

当均值矩阵为秩一矩阵 $v u^*$ 时，非中心性迹可写成 $op("tr")(Sigma^(-1) M M^*) = (overline(u) dot u)(overline(v) dot Sigma^(-1) v)$。

设 $E$ 为赋范交换群，$mu, nu$ 为其上的测度。

#definition[能量得分与能量距离][
$mu$ 在 $y$ 处的能量得分为
$ S(mu, y) = integral norm(x-y) dif mu - (1/2) integral norm(x-x') dif(mu times mu) $；
平方能量距离为
$ D^2(mu,nu) = integral norm(x-y) dif(mu times nu) - (1/2) integral norm(x-x') dif(mu times mu) - (1/2) integral norm(y-y') dif(nu times nu) $。
]

二者满足 $D^2(mu,nu)$ 等于期望能量得分之差，因而构成恰当评分规则；$D^2$ 对两个测度对称，在平移下不变，在数乘下按绝对值齐次，并且对等距映射不变。对具有有限一阶矩的有限测度，距离函数可积，期望能量得分可写成对观测取期望。

#theorem[能量距离的判别性][
设 $E$ 为有限维实内积空间，$mu, nu$ 为具有有限一阶矩的概率测度。则 $D^2(mu,nu) >= 0$，且 $D^2(mu,nu) = 0$ 当且仅当 $mu = nu$；相应地，期望能量得分在 $nu$ 处取得唯一最小值。
]

#proof[把欧氏距离写成余弦差的积分并交换积分次序，得到由特征函数之差给出的非负表示，再用特征函数唯一确定测度。]

设 $c >= 0$、$w > 0$。条件 Bessel–指数密度在 $x >= 0$ 上为
$ (1/w) e^(-c t - x/w) "0F"_1(;1; c t x/w) $，
在负半轴上为零，其中 $op("0F")_1$ 为 Bessel 型超几何函数。它在 $c = 0$ 时退化为指数密度，关于 $x$ 的积分为 $1$，一阶矩为 $w(1+c t)$。Beaulieu–Hemachandra 的秩一混合族以边际尺度 $mu_k$ 与相关参数 $lambda_k$ 为参数，其密度为上述条件密度之积对单位速率指数潜变量的混合；相关 Rayleigh 律经坐标平方映射推前即得相关指数律。各坐标边际为指数分布，均值为 $mu_k$、方差为 $mu_k^2$，不同坐标的混合矩为 $mu_k mu_l (1+lambda_k^2 lambda_l^2)$，相应的相关系数严格小于 $1$，而平方坐标的相关系数为 $lambda_k^2 lambda_l^2$；零相关时分布分解为边际之积。

#theorem[相关指数和的分布][
设 $mu_k > 0$ 且 $abs(lambda_k) < 1$。记 $E$ 为对角元为 $1$、非对角元为 $abs(lambda_i) abs(lambda_j)$ 的相关矩阵，$F = op("diag")(mu)$，并令 $delta_1, dots, delta_M$ 为 $F E$ 的特征值。则坐标和 $sum_k X_k$ 与尺度为 $delta_k$ 的独立指数变量之和同分布，其分布函数有由这些特征值给出的闭式。
]

#proof[在条件混合表示中对潜变量积分，再对对称化的矩阵 $F^(1/2) E F^(1/2)$ 作谱分解。]

设 $iota$ 为有限状态集，$p$ 为次概率行向量，$P$ 为行次随机矩阵。离散相位型分布的质量序列为 $p_X(0) = 1 - sum_i p_i$，$p_X(n+1) = (p P^n) dot (bold(1) - P bold(1))$。当 $P$ 的 Perron 根小于 $1$ 时，它归一化为 $bb(N)$ 上的概率测度，生存概率为 $(p P^n) dot bold(1)$；把吸收态添入后所得 Markov 链的吸收时恰有此分布。矩阵二项级数给出
$ sum_k binom(k+m, m) P^k = (1-P)^(-(m+1)) $，
由此得到下降阶乘矩 $F_m = m! (p P^(m-1) (1-P)^(-m) dot bold(1))$，且各阶矩有限。

最后设 $iota$ 为有限非空指标集，$d$ 为其元素个数，$q>0$，$Sigma$ 正定。多元指数幂分布的密度为
$ q Gamma(d/2)/(2 Gamma(d/q)) 2^(-d/q) pi^(-d/2) op("det")(Sigma)^(-1/2) exp(-(1/2) chevron.l x-mu, Sigma^(-1)(x-mu) chevron.r^(q/2)) $。
它是概率测度当且仅当指标集非空、$q>0$ 且 $Sigma$ 正定；$q=2$ 时即为多元高斯分布。其标准形式经仿射映射 $z mapsto mu + Sigma^(1/2) z$ 推前得到一般形式，径向与方向独立，$norm(Z)^q$ 服从形状为 $d/q$、尺度为 $1/2$ 的 Gamma 分布。均值为 $mu$，协方差矩阵为 $s_(q,d) Sigma$，其中
$ s_(q,d) = 2^(2/q) Gamma((d+2)/q) / (d Gamma(d/q)) $。

#theorem[各向同性指数幂族的 Fisher–Rao 距离][
对以位置与尺度为参数的各向同性族，Fisher 信息在位置与尺度方向上分别为 $c_mu / sigma^2$ 与 $c_sigma / sigma^2$，其中 $c_sigma = q d$。相应的 Fisher–Rao 距离由 $c_mu, c_sigma$ 的闭式反双曲余弦给出；特别地，$q=2$ 时
$ sqrt(2 d) op("arcosh")(1 + (norm(mu_1-mu_0)^2 + 2 d abs(sigma_1-sigma_0)^2)/(4 d sigma_0 sigma_1)) $。
]

#proof[位置与尺度得分的协方差分别为 $c_mu sigma^(-2)$ 倍的内积与 $c_sigma sigma^(-2)$，故度量与上半空间的双曲度量成比例。]
