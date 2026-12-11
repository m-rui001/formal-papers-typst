== 量子熵、量子通道与量子信息不等式

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$M_n(bb(K))$ 为 $n$ 阶矩阵代数，$A^*$ 表示共轭转置。密度矩阵、von Neumann 熵与相对熵是本节的基本对象。

#definition[密度矩阵与量子熵][矩阵 $rho in M_n(bb(K))$ 称为密度矩阵，若它半正定且 $op("tr") rho = 1$。其 von Neumann 熵定义为 $S(rho) = - op("tr")(rho log rho)$；对半正定的 $rho, sigma$，Umegaki 相对熵定义为 $D(rho parallel sigma) = op("tr")(rho (log rho - log sigma))$。]

密度矩阵的集合是凸的。熵在半正定锥上连续，在等距共轭与指标重排下不变，满足 $S(rho times.o sigma) = S(rho) + S(sigma)$，并在极大混合态处取得最大值 $log n$。对角矩阵的熵退化为 Shannon 熵，分块对角矩阵的熵等于各对角块熵之和。密度矩阵的纯度满足 $1/n <= op("tr")(rho^2) <= 1$，而秩一投影 $psi psi^*$（$psi$ 为单位向量）是幂等密度矩阵，其熵为零。

#definition[量子通道][线性映射 $Phi : M_n(bb(K)) -> M_m(bb(K))$ 称为完全正的，若对每个 $k$ 其分块放大 $upright("id")_k times.o Phi$ 把半正定矩阵映为半正定矩阵。完全正且保迹的映射称为量子通道。]

#theorem[Choi–Kraus 表示][映射 $Phi$ 完全正，当且仅当它的 Choi 矩阵半正定，当且仅当存在算子族 $(K_s)$ 使 $Phi(X) = sum_s K_s X K_s^*$；$Phi$ 是量子通道，当且仅当可如此表示且 $sum_s K_s^* K_s = 1$。每个量子通道都有等距膨胀 $Phi(X) = op("Tr")_2 (W X W^*)$，其中 $W^* W = 1$。]

#proof[Choi 矩阵是 $Phi$ 作用于最大纠缠投影所得的算子，其半正定性等价于各阶分块放大的正性；对它作谱分解即得 Kraus 算子，而保迹性恰为 $sum_s K_s^* K_s = 1$。]

Hilbert–Schmidt 伴随把保迹性与保单位元性互换，并在复数域上保持正性；于是正保单位元映射是算子范数压缩，正保迹映射是迹范数压缩，完全正保迹映射的钻石范数等于 $1$。对一般测量，Naimark 扩张把它提升为扩张空间上的尖锐观测，相应的母通道刻画了与该观测相容的全部量子通道。

#theorem[相对熵的数据处理不等式][设 $Phi$ 为量子通道，$rho, sigma$ 半正定，则 $D(Phi(rho) parallel Phi(sigma)) <= D(rho parallel sigma)$。]

#proof[关键在于相对熵的联合凸性；把它与 Kraus 表示以及添加辅助系统时相对熵的不变性相结合，即得结论。]

此不等式对任意正保迹映射同样成立。相对熵在等距共轭下不变，关于两个变元正齐次。由它可得熵的次可加性：二分密度矩阵的量子互信息 $I(A : B)_rho = S(rho_A) + S(rho_B) - S(rho)$ 非负，等号成立当且仅当 $rho = rho_A times.o rho_B$。对二分纯态，两个约化态的熵相等，互信息等于纠缠熵的两倍。

#theorem[Fuchs–van de Graaf 不等式][对密度矩阵 $rho, sigma$，记 $T(rho, sigma) = norm(rho - sigma)_1 / 2$ 与 $F(rho, sigma) = norm(rho^(1/2) sigma^(1/2))_1^2$，则
$ 1 - sqrt(F(rho, sigma)) <= T(rho, sigma) <= sqrt(1 - F(rho, sigma)) $。]

迹距离是迹范数诱导的度量，可由 Helstrom 投影变分刻画；根保真度满足 Uhlmann 酉变分公式与 Watrous 分块半正定规划，并关于两个变元联合凹。量子 Pinsker 不等式给出 $norm(rho - sigma)_2^2 / 2 <= D(rho parallel sigma)$，Powers–Størmer 不等式给出 $norm(rho^(1/2) - sigma^(1/2))_2^2 <= norm(rho - sigma)_1$，Audenaert–Fannes 不等式则给出熵差 $abs(S(rho) - S(sigma))$ 的显式上界，其主项为 $t log(n - 1)$，$t$ 为迹距离。

#theorem[Gibbs 变分原理][设 $H$ 为厄米矩阵，$epsilon > 0$，并令 $rho_epsilon = exp(- epsilon^(-1) H) / op("tr") exp(- epsilon^(-1) H)$，$F_epsilon = - epsilon log op("tr") exp(- epsilon^(-1) H)$。则对任意密度矩阵 $rho$，
$ F_epsilon <= op("tr")(H rho) - epsilon S(rho) $，
且等号成立当且仅当 $rho = rho_epsilon$。]

#proof[相对熵恒等式 $D(rho parallel rho_epsilon) = epsilon^(-1) (op("tr")(H rho) - epsilon S(rho) - F_epsilon)$ 把问题化为相对熵的非负性及其取等条件 $rho = rho_epsilon$。]

迹指数泛函 $op("tr") exp X$ 严格凸且关于 Loewner 序严格单调，由此得到 Golden–Thompson 不等式 $op("tr") exp(A + B) <= op("tr")(exp A exp B)$，不交换时为严格不等式。其余专题只需数语：Holevo 量等于经典-量子态的量子互信息，非负且在量子通道下不增；可获取信息不超过先验分布的熵；最大相对熵 $D_"max"(P parallel Q)$ 的原对偶半定规划强对偶；Kaniadakis 熵在参数趋于零时回到 von Neumann 熵；可分态的全纠缠分数不超过 $1/n$，超过此界即纠缠；量子比特的态由 Bloch 球参数化，纯态恰在球面上；秩亏态向满秩态混合时，熵呈现 $t log(1/t)$ 型奇性。
