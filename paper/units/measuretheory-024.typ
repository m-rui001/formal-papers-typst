== 有限可加测度、测度代数与实值可测基数

设 $(X, Sigma)$ 为可测空间。$X$ 上的#emph[有界荷]是一个实值集函数 $mu$：它在空集与不可测集上取 $0$，对不交的可测集可加，并且取值有界。全体有界荷记作 $"ba"(X, Sigma)$。对 $mu in "ba"(X, Sigma)$ 与可测集 $A$，令
$ mu^+(A) = op("sup")_(B subset.eq A) mu(B) $，
其中 $B$ 取遍可测集；再令 $mu^- = (-mu)^+$、$abs(mu) = mu^+ + mu^-$。

#theorem[Jordan 分解][设 $mu in "ba"(X, Sigma)$。则 $mu = mu^+ - mu^-$，且 $abs(mu) = mu^+ + mu^-$。以 $abs(mu)(X)$ 为范数，$"ba"(X, Sigma)$ 是 Banach 空间；按逐点序它还是 Banach 格，格运算由 Bochner–Phillips 公式给出。]
#proof[正变差的可加性由取并与取交验证，分解式再逐点作用到可测集上；全变差范数的完备性与格结构是标准的。]

若对任意两两不交的可测集列 $(A_n)_(n in bb(N))$ 有 $mu(union.big_(n) A_n) = sum_(n) mu(A_n)$，则称 $mu$ 可数可加，其全体构成闭子空间 $"ca"(X, Sigma)$。若被 $mu^+$ 或 $mu^-$ 控制的非负可数可加荷只能是 $0$，则称 $mu$ 纯有限可加，其全体记作 $"pfa"(X, Sigma)$。

#theorem[Yosida–Hewitt 分解][每个有界荷唯一地写成 $mu = mu_"ca" + mu_"pfa"$，其中 $mu_"ca" in "ca"(X, Sigma)$，$mu_"pfa" in "pfa"(X, Sigma)$；并且 $norm(mu) = norm(mu_"ca") + norm(mu_"pfa")$。]
#proof[分别对正负部分取其可数可加部分并作差，即得分解；两个分量在全变差格中正交，由此得到范数的可加性。]

有限测度与可数可加荷互相对应，一般情形即符号测度。

记 $B(X, Sigma)$ 为 $X$ 上一致有界的可测实函数按上确界范数构成的 Banach 代数，简单函数在其中稠密。每个有界荷 $mu$ 先在简单函数上积分再连续延拓，得到 $B(X, Sigma)$ 上的连续线性泛函 $f mapsto integral f dif mu$。

#theorem[Dunford–Schwartz 对偶][映射 $mu mapsto (f mapsto integral f dif mu)$ 是 $"ba"(X, Sigma)$ 与 $B(X, Sigma)$ 的连续对偶之间的线性等距同构。]
#proof[反向构造把泛函在可测集的示性函数上的取值作为集函数，由示性函数的可加性与泛函的有界性即得范数相等。]

设 $P$ 为 $X$ 上的有限可加 Markov 核，即每点 $x$ 处给定一个非负次概率荷 $P_x$，且 $x mapsto P_x(E)$ 可测。它诱导 $B(X, Sigma)$ 上的算子 $T$，由 $(T f)(x) = integral f dif P_x$ 给出，以及对偶算子 $A = T^*$，满足 $integral T f dif mu = integral f dif (A mu)$。

#theorem[Šidák 不变荷存在定理][非空可测空间上的每个有限可加 Markov 核都存在不变的有限可加概率荷 $mu$，即 $mu >= 0$、$mu(X) = 1$ 且 $A mu = mu$。若核可数可加，则不变荷的两个 Yosida–Hewitt 分量各自不变。]
#proof[在范数有界的荷中取轨道平均的弱\* 聚点；弱\* 紧性保证聚点存在，取极限即得不变性。]

设 $mu$ 为有限测度。测度代数 $cal(A)(mu)$ 是可测集模零测集所成的 Boolean 代数，配备 Fréchet–Nikodym 距离 $d(a, b) = mu(a triangle b)$，并成为完备 Boolean 代数；取补、对称差平移、二元并以及赋值 $a mapsto mu(a)$ 都是 $1$-Lipschitz 的。在可数链条件下，任意子集的上确界可由它的某个可数子集达到。

#theorem[测度代数的可分性][设 $mu$ 为有限测度。则 $cal(A)(mu)$ 可分当且仅当 $L^p(mu)$ 对 $1 <= p < infinity$ 可分，也当且仅当存在可数生成的子 $sigma$-代数 $Sigma_0$，使每个可测集与某个 $Sigma_0$-可测集只差零测集。特别地，可数生成可测空间上的有限测度具有可分的测度代数。]
#proof[可分性用可数生成子代数逼近任意可测集来刻画，而有限测度下 $L^p$ 的可分性由简单函数逼近得到。]

保测 Boolean 同态自动是单射，保测自同构是上述距离的等距映射。在非空标准 Borel 概率空间上，几乎处处可逆的保测点变换模零测集所成的群与保测自同构群典范同构，可数生成可测空间上的保测自同构群在弱拓扑下是 Polish 群。

称基数 $kappa$ 为实值可测的，如果在离散可测空间 $(kappa, cal(P)(kappa))$ 上存在一个在每个单点处取零的概率测度。称集合 $X$ 是 Ulam 不可测的，如果 $X$ 上每个在单点处取零的有限测度恒为零；这等价于 $abs(X)$ 不是实值可测的。

#theorem[Ulam 定理][没有不超过 $aleph_1$ 的实值可测基数。若 $kappa$ 不是实值可测的，则其后继也不是；若奇异基数 $kappa > aleph_0$ 之下没有实值可测基数，则 $kappa$ 也不是。若实值可测基数存在，则其中最小者弱不可达。]
#proof[后继情形用 Ulam 矩阵把集合分成几乎不交的块，奇异情形对 $kappa$ 以下的基数逐个应用后继结论；最小者的弱不可达性则由这两种情形推出。]

因此在 Ulam 不可测的离散空间上，每个有限测度都集中在可数支撑上，并可写成正质量单点处的 Dirac 测度的加权和。连续统假设下 $bb(R)$ 是 Ulam 不可测的；而 $[0, 1]$ 的 Borel 结构上的 Lebesgue 测度表明，这些结论不能脱离离散性。

对 $0 < l < s < m$，有 $L^p$ 范数的对数凸性
$ norm(f)_(L^s)^s <= norm(f)_(L^l)^(l (m - s)/(m - l)) norm(f)_(L^m)^(m (s - l)/(m - l)) $，
$m = infinity$ 时相应地变为 $norm(f)_(L^s) <= norm(f)_(L^l)^(l / s) norm(f)_(L^infinity)^((s - l) / s)$。在赋 Haar 测度的有限维实赋范空间上，局部可积函数的开球精确代表几乎处处等于原函数，几乎每点都是 Lebesgue 点。在单位超立方体 $[0, 1]^d$ 上，若有限 Borel 测度对每个与立方体相交的非空开集都赋正质量，则内缩角盒的测度有一致的正下界，限制在立方体上的 Lebesgue 测度即是这样的测度。熵正则化 Wasserstein 重心问题中，可容许的对偶势族是满足加权和为零条件的连续势对，重心目标变换自动满足该条件。
