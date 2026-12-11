== 局部有限点配置、行列式点过程与 Hawkes–Oakes 簇

设 $S$ 为赋有有界结构的空间。称 $omega subset.eq S$ 局部有限，如果它与每个有界集 $Lambda$ 的交都有限；这一性质对有限并、删去任意点集、限制到子集以及窗口拼接都封闭。配置 $omega$ 的计数测度为 $mu_omega = sum_(x in omega) delta_x$，它在可测集 $A$ 上取 $omega inter A$ 的基数，非负函数关于它的积分化为对 $omega$ 的求和。点配置空间上的 σ-代数由有界可测窗口上的局部计数生成；在具有可测开集的伪度量空间中，它与由所有可测集上的计数生成的 σ-代数相同，也等于沿 $omega mapsto mu_omega$ 拉回的 Giry σ-代数。在适当的度量 Borel 空间上，局部有限、取整数值且单点质量不超过 $1$ 的测度与点配置一一对应。

设 $iota$ 为有限基集。对实对称矩阵 $K$ 与 $T subset.eq iota$，记 $K_T$ 为相应的主子阵。

#definition[有限行列式点过程][称 $iota$ 的子集上的概率测度 $mu$ 为以 $K$ 为边缘核的行列式点过程，如果 $K$ 与 $1 - K$ 均半正定，且对每个 $T subset.eq iota$ 有 $mu(lr(\{ S | T subset.eq S \})) = op("det") K_T$。]

若 $V$ 的列正交，则以 $V V^T$ 的 $|kappa|$ 阶主子式为权的投影行列式点过程是边缘核为 $V V^T$ 的行列式点过程；若 $L$ 半正定，则以 $op("det") L_S / op("det")(1 + L)$ 为权的 $L$-系综的边缘核为 $L (1 + L)^(-1)$。固定大小 $k$ 的行列式点过程是 $L$-系综在基数为 $k$ 的子集上的条件分布，而矩阵 $A$ 的体积抽样正是 $L = A^T A$ 的固定大小情形。

#theorem[包含边缘、唯一性与 Schur 补条件化][边缘核为 $K$ 的行列式点过程存在且唯一。若 $S_0 subset.eq iota$ 且 $op("det") K_(S_0) != 0$，则条件于 $lr(\{ S | S_0 subset.eq S \})$ 的分布等于边缘核为 Schur 补 $K / S_0 = K - K_(dot, S_0) K_(S_0, S_0)^(-1) K_(S_0, dot)$ 的行列式点过程。]

#proof[存在性由 Cauchy–Binet 恒等式给出的归一化与主子式分解得到，唯一性由有限测度在子集格上的向上 Möbius 反演得到。Schur 补情形利用不交并上主子式的分解，把条件分布仍写成行列式形式。]

设 $G$ 为可测加法群。测度的空间平移定义为沿 $y mapsto y - x$ 的推前，带标情形只平移空间坐标。随机测度 $N$ 称为平稳的，如果对每个 $x$ 都有 $omega mapsto "shift"_x (N omega)$ 与 $N$ 同分布。记 $lambda$ 为其强度测度。给定有界可测窗口 $B$ 与 Haar 测度 $mu_G$，Matthes–Mecke Palm 测度是把 $omega$ 映为“限制到 $B$ 后再对其中每个原子平移”的测度的推前，并按 $(mu_G B)^(-1)$ 归一化。

#theorem[平稳强度测度的 Haar 比例性与 Palm 公式][设 $G$ 为局部紧第二可数阿贝尔群，$N$ 为平稳随机测度。则 $lambda$ 等于 $mu_G$ 的常数倍，即比值 $lambda(B) / mu_G(B)$ 与非退化窗口 $B$ 的选取无关。进一步，Matthes–Mecke Palm 测度与窗口无关，记为 $Q$，且对非负可测 $f$ 有
$ E lr(( integral_G f(x, "shift"_x (N omega)) dif N(x) )) = integral_G integral f(x, N') dif Q(N') dif mu_G(x). $
特别地，强度为 $c dot.o mu_G$ 的 Poisson 随机测度的 Palm 测度等于在其配置上添加 $delta_0$ 所得的 Poisson 律。]

#proof[强度测度的平移不变性来自平稳性，比例性是局部紧群上平移不变测度的唯一性。窗口无关性由覆盖截断下的积分公式与平移不变性得到，Slivnyak 情形则由 Poisson 过程的独立分散性直接算出。]

现在取可测非负的 $phi$，子代到达强度为 $[0, infinity)$ 上以 $phi$ 为密度的测度。对每个 Ulam–Harris 字独立取一个以此为强度的 Poisson 过程，所得乘积律记为 $Q_phi$；节点的出生时刻由根的 $0$ 及父节点出生时刻加上第 $i$ 个子代到达时刻递归给出。

#definition[簇测度与积分簇激励][记 $N_omega$ 为簇树 $omega$ 中全部有限出生时刻构成的点测度，其总质量为簇大小。对 $A >= 0$ 定义积分簇激励
$ I_phi(A)(omega) = integral_0^A lr(( integral_0^(A - r) phi(y) dif y )) dif N_omega(r). $]

#theorem[次临界簇的矩与激励的 Laplace 变换][设 $m = integral_0^infinity phi(t) dif t < 1$。则在 $Q_phi$ 下簇大小几乎必然有限、属于 $L^3$，且均值为 $1 / (1 - m)$。记 $L_theta(A) = E_(Q_phi) lr([ exp(- theta I_phi(A)) ])$，则对 $theta >= 0$ 与 $A >= 0$ 有
$ L_theta(A) = exp lr(( - integral_0^A phi(y) (theta + 1 - L_theta(A - y)) dif y )), $
并且 $f_theta(t) = - log L_theta(T - t)$ 满足反向非线性 Volterra 方程
$ f_theta(t) = integral_t^T phi(s - t) (theta + 1 - exp(- f_theta(s))) dif s. $]

#proof[子树彼此独立同分布，且与根的子代过程独立，簇测度与激励都有一阶分支分解。矩由分支递推与 $m < 1$ 的可和性得到；Laplace 变换则对根的子代 Poisson 过程使用指数公式，并把每个子树平移到其出生时刻。]

最后设移民强度为 $mu$ 的移民-簇 Poisson 律为 $P_(mu, phi)$，其叠加点测度的积分强度为移民贡献与各簇激励之和。

#corollary[积分强度的高斯逼近][在次临界条件下，对任意 $mu in L^1((0, T])$，积分强度在 $P_(mu, phi)$ 下与某个正态变量的 $1$-Wasserstein 距离被一个由 $mu$、$phi$ 与 $T$ 显式给出的量控制；$mu$ 为常数时该界更为具体。借助 Laplace 变换在 $[0, infinity)$ 上对有限测度的唯一决定性以及二进网格上的鞅变换逼近，同一结论可转移到任意有序线性 Hawkes 过程的积分强度。]

#proof[积分强度的 Laplace 变换有闭式表达，二阶矩满足由 $phi$ 的预解式给出的 Volterra 方程，二者给出逼近所需的矩界；转移一步只需证明两种积分强度同分布。]
