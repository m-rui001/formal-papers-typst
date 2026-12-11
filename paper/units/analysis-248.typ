== 张量范数、块稀疏逼近与直径二性质

设 $(alpha, mu)$ 为测度空间，$1 <= p < infinity$，$X$ 为 $bb(K)$-赋范空间。映射 $(f, x) |-> (s |-> f(s) x)$ 把 $L^p(mu) times X$ 双线性地送入 Bochner 空间 $L^p(mu; X)$，并满足乘积范数恒等式
$ norm(s |-> f(s) x) = norm(f) norm(x) $，
因而诱导线性单射 $L^p(mu) times.o X arrow.r.hook L^p(mu; X)$。

#definition[Bochner 张量范数][
代数张量积 $L^p(mu) times.o X$ 上由上述单射拉回 $L^p(mu; X)$ 的范数而得的范数记作 $Delta_p$，其完备化记作 $L^p(mu) times.o^(Delta_p) X$。
]

#theorem[乘积测度上的等距同构][
若 $mu$、$nu$ 为 $sigma$-有限测度且 $1 <= p < infinity$，则 $f times.o g |-> ((s, t) |-> f(s) g(t))$ 诱导线性等距同构
$ L^p(mu) times.o^(Delta_p) L^p(nu) tilde.eq L^p(mu times nu) $。
]
#proof[乘积映射关于 $Delta_p$ 等距，而示性函数的张量在其中稠密，故完备化后得到满射等距同构。]

设有限维欧氏空间按块分解为 $sum_(j in alpha) bb(K)^(iota_j)$，等宽块 $alpha times m$ 的情形与之线性等距。记 $x[j]$ 为第 $j$ 块，$norm(x)_(2,0)$ 为非零块的个数。

#definition[混合块范数][
对 $1 <= q < infinity$，令
$ norm(x)_(2,q) = lr(( sum_j norm(x[j])_2^q ))^(1/q) $，
而 $q = infinity$ 时取 $sup_j norm(x[j])_2$。
]

这些范数关于指数单调，$q >= 1$ 时为凸范数，并满足块 Hölder 不等式 $lr(chevron.l x, y chevron.r) <= norm(x)_(2,1) norm(y)_(2,infinity)$ 与支撑基数估计 $norm(x)_(2,1) <= norm(x)_(2,0)^(1 - 1/q) norm(x)_(2,q)$；当 $1 < q < infinity$ 时它们在非零点处 Fréchet 可微，并有显式梯度与支撑超平面不等式。由各块范数占比的熵定义的块 $q$-比稀疏度 $k_q(z)$ 具有尺度不变性，对 $z != 0$ 满足 $1 <= k_q(z) <= norm(z)_(2,0)$，关于 $q$ 单调递减，并在 $q -> 0^+$ 与 $q -> 1$ 时分别趋于 $norm(z)_(2,0)$ 与熵值 $k_1(z)$。

#theorem[块稀疏逼近与受限最小奇异值][
设 $A$ 为实矩阵，$1 < q$。存在 $beta_(q,s)(A) >= 0$，使对一切满足 $k_q(z) <= s$ 的非零 $z$ 有
$ beta_(q,s)(A) norm(z)_(2,q) <= norm(A z) $，
且当 $s >= 1$ 时该下确界可达。此外，在混合 $ell_1$ 范数下，$x$ 的最佳块 $k$-稀疏逼近 $u$ 可取为块截断：存在基数不超过 $k$ 的块集 $S$，使 $norm(x_(S^c))_(2,1) = norm(x - u)_(2,1)$。特别地，对 $A = mat(delim: "[", I_K, c bold(1)_K)$，当 $K c^2 = 1$ 且 $1 <= s <= K/9$ 时有 $beta_(q,s)(A) > 0$。
]
#proof[锥上的下界由稀疏度不等式直接给出；可达性由有限维紧性得到，截断刻画则由逐块比较得到。]

称赋范空间 $X$ 具有 Daugavet 性质，若每个秩至多一的连续线性算子 $T$ 满足 $norm("Id" + T) = 1 + norm(T)$。此时亦有 $norm("Id" - T) = 1 + norm(T)$ 与 $norm("Id") = 1$，且该性质在线性等距同构下保持。

#theorem[Daugavet 性质的几何刻画][
设 $X$ 为实或复赋范空间。$X$ 具有 Daugavet 性质，当且仅当 $X$ 非平凡，且对每个单位向量 $y$、单位泛函 $f$ 与 $epsilon > 0$，单位球中由 $f$ 截出的弱切片含有与 $y$ 距离至少 $2 - epsilon$ 的点。此时每个值域有限维的连续算子 $T$ 都满足 $norm("Id" + T) = 1 + norm(T)$；特别地，任何有限维赋范空间都不具有 Daugavet 性质。
]
#proof[切片条件对秩一算子展开即得 Daugavet 等式；对有限秩算子按其值域的有限维分解逐个切片逼近。]

紧 Hausdorff 空间 $K$ 上的 $C(K)$ 具有 Daugavet 性质当且仅当 $K$ 非空且无孤立点；非零有限无原子的标准 Borel 测度空间上的 $L^1(mu)$ 亦具有该性质。

对实赋范空间 $E$，以 $S(f, alpha) = lr(\{ x in E | norm(x) <= 1 and f(x) > 1 - alpha \})$ 记单位球的切片。局部、全局与强直径二性质分别要求每个切片、每个非空相对弱开子集、每个切片凸组合的直径均为 $2$；把结论加强为“存在距离恰为 $2$ 的两点”即得相应的可达变体。

#theorem[直径二性质与 Bourgain 引理][
在非平凡实赋范空间中，单位球的每个非空相对弱开子集都含有某个切片凸组合。由此，强直径二性质蕴含直径二性质与局部直径二性质，而 Daugavet 性质蕴含强直径二性质。几乎平方空间具有强直径二性质；$E$ 具有局部直径二性质当且仅当每个单位向量都是 $delta$ 点，具有 Daugavet 性质当且仅当每个单位向量都是 Daugavet 点。
]
#proof[Bourgain 引理由弱开集内对有限个泛函的逼近得到；其余蕴含关系由取特殊的切片凸组合及直径的定义推出。]

实直线既不具有局部直径二性质也不具有 Daugavet 性质，带上确界范数的 $bb(R) times bb(R)$ 亦然，而 $c_0$ 是几乎平方的。

有界自同态 $T$ 称为 demi Dunford–Pettis 算子，若对弱零序列 $(x_n)$，由 $x_n - T x_n -> 0$ 可推出 $norm(x_n) -> 0$；弱 demi Dunford–Pettis 算子则要求对弱零序列 $(x_n)$ 与对偶中的弱零序列 $(f_n)$，当 $x_n - T x_n -> 0$ 时有 $f_n(x_n) -> 0$。$E$ 具有 Dunford–Pettis 性质当且仅当恒等算子弱 demi Dunford–Pettis；该性质也等价于每个有界自同态都是弱 Dunford–Pettis 算子。在自反空间中两种 demi 概念重合；$-"Id"_E$ 总是 demi Dunford–Pettis 算子，而这些性质在同构共轭、加上 Dunford–Pettis 算子以及分块算子矩阵下封闭。Schur 性质即弱收敛序列必范数收敛，$ell^1$ 具有该性质，$ell^2$ 与 $c_0$ 则不具有。

最后考虑实双复数代数 $bb("BC")$。它在幂等元 $e_+$、$e_-$ 下分解为两个复坐标 $Z_+$、$Z_-$，非可逆元恰落在零锥 $bb(C) e_+ union bb(C) e_-$ 上。双曲模定义为
$ abs_k(Z) = norm(Z_+) e_+ + norm(Z_-) e_- $，
它取值于正双曲锥，满足代数恒等式与范数恒等式
$ Z overline(Z) = abs_k(Z)^2, quad norm(abs_k(Z)) = norm(Z) $，
其中 $overline(Z)$ 表示对 $j$ 取共轭；它还满足幂等平行四边形恒等式，并关于欧氏范数是 $1$-Lipschitz 的。以双曲值半范数为结构的双曲赋范 $bb("BC")$-模，其数乘满足 $norm(mu x) <= sqrt(2) norm(mu) norm(x)$ 且联合连续；模按幂等元分裂为两个复赋范空间 $e_+ X$ 与 $e_- X$ 的扭直和，$X$ 完备当且仅当两个因子都是复 Banach 空间；有界双复线性算子空间与两族复有界算子的扭直和等距同构，其算子范数关于复合次乘。
