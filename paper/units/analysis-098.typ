== 平坦 Schwartz 函数、径向分布与缓增分布空间的结构

设 $E$ 为有限维实赋范空间，$F$ 为完备局部凸空间。记 $cal(S)(E,F)$ 为 $E$ 上取值于 $F$ 的 Schwartz 函数空间，$cal(S)'(E,F)$ 为其上的缓增分布空间；对开集 $Omega subset E$，记 $cal(D)(Omega,F)$ 为测试函数空间，$cal(D)'(Omega,F)$ 为分布空间。

#definition[平坦 Schwartz 函数与平坦零化子][设 $A subset E$。在 $A$ 上平坦的 Schwartz 函数构成子空间
$ cal(S)_A (E,F) = lr(\{ f in cal(S)(E,F) | forall n in bb(N), forall x in A, D^n f(x) = 0 \}) , $
其中 $D^n f$ 是 $f$ 的 $n$ 阶 Fréchet 导数。$cal(S)'(E,F)$ 中零化 $cal(S)_A (E,F)$ 的分布也构成子空间，记作 $cal(S)'_A (E,F)$。]

平坦子空间关于消失集反向单调，对并集取下确界；由于各阶导数连续，在 $A$ 上平坦等价于在其闭包上平坦。它是 Schwartz 拓扑下的闭子空间，沿任意方向求导以及左乘任意函数都保持平坦性；在包含 $A$ 的开集上消失、或拓扑支集与 $A$ 不交的函数都在 $A$ 上平坦。反过来，每个平坦 Schwartz 函数都可由支集与 $A$ 不交的紧支光滑函数在 Schwartz 拓扑下逼近。平坦零化子关于 $A$ 单调，并对求导与乘法封闭；支集含于 $A$ 的缓增分布必属于 $cal(S)'_A (E,F)$。

以 $bb(R)^d$ 的坐标超平面 $H_j = lr(\{ x | x_j = 0 \})$ 的并 $H$ 为例，支集落在任一闭象限内的 Schwartz 函数在 $H$ 上平坦，而按符号截断给出直积分解
$ cal(S)_H (bb(R)^d, bb(C)) tilde.equiv product_(sigma in lr(\{0,1\})^d) cal(S)_sigma , $
其中 $cal(S)_sigma$ 是支集落在闭象限 $lr(\{ x | forall j, sigma_j x_j >= 0 \})$ 内的 Schwartz 函数构成的闭子空间。

#theorem[超平面支集的结构定理][设 $E = bb(R)^(d+1)$，$H_j = lr(\{ x | x_j = 0 \})$，$T in cal(S)'(E,bb(C))$。则 $T$ 零化所有在 $H_j$ 上平坦的 Schwartz 函数，当且仅当存在 $N in bb(N)$ 与 $d$ 维缓增分布 $T_0, dots, T_N$，使
$ T = sum_(k=0)^N delta_0^((k))(x_j) times.o T_k , $
其中 $delta_0^((k))$ 是 $bb(R)$ 上原点处的 $k$ 阶 Dirac 导数，$times.o$ 表示沿第 $j$ 个坐标与其余坐标的张量积；各 $T_k$ 由 $T$ 唯一确定。]

#proof[记 $J_j^k phi$ 为 $phi$ 沿第 $j$ 个坐标求 $k$ 阶导数后限制到 $H_j$ 上所得的截面。横截求导与零点处的截断 Taylor 基双正交，故 $delta_0^((k))(x_j) times.o T_k$ 作用于 $phi$ 等于 $(-1)^k T_k (J_j^k phi)$，有限和为零时各系数皆为零。又存在有限横截阶数 $N$，使 $T$ 在所有阶数不超过 $N$ 的横截截面全为零时取零值，按 $k <= N$ 展开即得结论。]

解析方法给出对应的围道平移：若 $f$ 在带形 $bb(R) times [0,eta]$ 上全纯并一致满足 $norm(f(t + i y)) <= C (1 + t^2)^(-1)$，则
$ integral_(-infinity)^infinity f(t) dif t = integral_(-infinity)^infinity f(t + i eta) dif t , $
同一等式对 $t mapsto f(t) e^(2 pi i x t)$ 成立，多维情形在各坐标上分别平移，衰减条件取乘积型界或多项式界。在 Fourier 变换下坐标偏导与坐标乘法互换，即 $cal(F)(partial_j T) = 2 pi i x_j cal(F)(T)$；由于坐标乘法在 Schwartz 空间上有连续线性右逆，坐标乘法与坐标偏导在缓增分布空间上均为满射。

#theorem[Hermite 展开与核性][$cal(S)(bb(R)^d,bb(C))$ 是 Fréchet 空间，也是核空间。存在由一维 Hermite 函数逐坐标相乘得到的多重指标族 $Psi_alpha$（$alpha in bb(N)^d$），使每个 $f$ 都等于其 Hermite 投影的无条件收敛级数
$ f = sum_alpha chevron.l f, Psi_alpha chevron.r Psi_alpha , $
且系数由 $f$ 的有限个 Schwartz 半范数一致控制，并随 $abs(alpha)$ 快速衰减。]

#theorem[径向投影与径向分布][设 $E$ 为非平凡的有限维实内积空间。对实值测试函数 $phi$，令
$ phi^o (r) = (sigma_(d-1))^(-1) integral_(S^(d-1)) phi(r w) dif sigma(w), quad tilde(phi)(x) = phi^o (norm(x)) . $
则 $phi mapsto tilde(phi)$ 是 $cal(D)(E,bb(R))$ 上的连续线性投影，其像恰为径向测试函数空间，并且保持积分、与伸缩交换。对分布 $T$，令 $tilde(T)(phi) = T(tilde(phi))$，则 $T$ 径向当且仅当 $tilde(T) = T$。]

#proof[球面平均给出偶的紧支光滑函数，故 $tilde(phi)$ 是测试函数；只依赖范数的函数在球面平均下不变，而正交不变性保证 $tilde(phi)$ 径向。分布一侧用光滑径向磨光逼近 $phi$，即得 $T(phi) = T(tilde(phi))$。]

径向测试函数还有光滑偶分解：$phi$ 径向当且仅当存在偶测试函数 $psi$ 使 $phi(x) = psi(norm(x))$。原点处的 Dirac 分布是径向的，而它沿任何非零方向的导数都不是。

测试函数空间具有相应的局部凸结构。固定紧集 $K$ 时，$cal(D)_K (E,bb(R))$ 是 Fréchet 空间且为核空间，并连续嵌入 $cal(S)(E,bb(R))$；$cal(D)(Omega,bb(R))$ 是核的、桶状的和有界型的，其有界集恰为某个 $cal(D)_K$ 中的有界集，闭有界集是紧集。强对偶 $cal(D)'(Omega,bb(R))$ 完备且为 Suslin 空间，可分 Schwartz Fréchet 空间的强对偶同样如此。

缓增分布空间在弱 \* 拓扑下是 Lusin 空间，赋予 Borel $sigma$-代数后是标准 Borel 空间，并与 $bb(N) -> bb(R)$ Borel 同构；维数为正时它不满足第一可数性。每个缓增分布由其 Hermite 系数序列 $alpha mapsto T(Psi_alpha)$ 完全决定，该序列具有多项式增长，而任何满足多项式增长界的序列都合成一个缓增分布。实一维情形有实 Hermite 展开，$cal(S)(bb(R),bb(R))$ 可分；连续对称非负的协方差算子可经 $L^2(bb(R))$ 的内积分解。

最后，Schwartz 空间对完备射影张量积封闭：
$ cal(S)(bb(R)^m,bb(C)) hat(times.o)_pi cal(S)(bb(R)^n,bb(C)) tilde.equiv cal(S)(bb(R)^(m+n),bb(C)) , $
纯张量 $f times.o g$ 映为逐点乘积 $(x,y) mapsto f(x) g(y)$；沿任一坐标分裂可得相应的张量分解，并由此定义缓增分布的坐标切片张量积。
