== 谱变分原理、扰动稳定性与渐近分布

设 $H$ 为复 Hilbert 空间，$A$ 为其上的有界自伴算子。$A$ 的 Rayleigh 商定义为
$ R_A(x) = "Re" lr(chevron.l x, A x chevron.r) \/ norm(x)^2 $，其中 $x != 0$。对有限维 Hermite 矩阵，将特征值按非降次序排成 $ lambda_0 <= lambda_1 <= dots.h $，则最小与最大特征值分别由 Rayleigh 商的极小值与极大值给出，二者之差称为基本谱隙。

#theorem[有限维谱的变分与扰动界][设 $A$ 为 $n$ 阶 Hermite 矩阵。若 $U$ 为酉矩阵，则酉合同 $U^* A U$ 保持最小特征值、最大特征值与谱隙不变。又对任意向量 $x$ 有
$ lambda_0 norm(x)^2 <= "Re" lr(chevron.l x, A x chevron.r) <= lambda_(n-1) norm(x)^2 $，
并且对任意 Hermite 矩阵 $B$ 有 $ abs(lambda_0(A) - lambda_0(B)) <= norm(A - B) $ 与 $ abs("gap"(A) - "gap"(B)) <= 2 norm(A - B) $，其中 $norm( dot.op)$ 为 Euclid 算子范数。]

两侧变分界由 Courant–Fischer 极小极大刻画直接得到，扰动界则比较 $A$ 与 $B$ 的二次型并对两个端点各用一次。

#theorem[紧正算子的谱分解与 Weyl 扰动][设 $T$ 为实 Hilbert 空间上的紧正自伴算子。则存在严格正的特征值序列 $ lambda_0 >= lambda_1 >= dots.h -> 0 $ 与相应的正交规范特征向量族，使 $T$ 按此族展开；该特征值序列由 $T$ 唯一确定。若 $S$ 为另一紧正自伴算子，则对每个 $k$ 有
$ abs(lambda_k(T) - lambda_k(S)) <= norm(T - S) $。]

#proof[正特征空间由谱投影的有限秩逼近逐级取出，特征值由极小极大原理唯一确定；扰动界由两算子之差的二次型估计与同一极小极大刻画得到。]

谱的有限维逼近由 Rayleigh–Ritz 离散化给出。设 $M$ 为实 Hilbert 空间 $V$ 上的对称强制连续双线性型，$J : V -> X$ 为到另一 Hilbert 空间的紧算子。变分特征值由
$ lambda_k = inf_(dim E = k+1) sup_(u in E, J u != 0) M u u \/ norm(J u)^2 $
给出，它们构成非降并趋于无穷的序列，且相应变分特征函数构成 $X$ 中的正交规范基。限制到有限维子空间 $V_h$ 上即得 Ritz 特征对，它们满足离散广义特征值问题，并在适当基下等价于矩阵束方程 $G x = mu L x$。若已知 Ritz 投影的残差估计，则可得到 Liu 型特征值包含界；Temple 型下界则要求 Rayleigh 商严格位于某个谱隙之下。

#theorem[簇稳健的 Ritz 误差界][设 $a, b$ 为实向量空间上的对称双线性型，$V_h$ 为有限维子空间，$P$ 为关于 $a$ 正交的 Ritz 投影。若 $psi_0, dots.h, psi_j$ 为 $b$-正交规范的广义特征向量，其特征值满足 $0 < lambda_0 <= dots.h <= lambda_j$，则第 $j$ 个 Ritz 特征值与 $lambda_j$ 的相对误差由 Ritz 投影在 $psi_0, dots.h, psi_j$ 所张成空间上的偏差控制；若该偏差为零，则 Ritz 值恰为 $lambda_j$。]

#proof[把 $P psi_i$ 在 $V_h$ 中按 Ritz 特征基展开，比较 $a$ 与 $b$ 的二次型并利用 $a$-正交投影的能量压缩性，即得相对误差界；簇的情形不要求单个特征值分离。]

谱扰动的另一条主线是预解式。若 $z$ 属于 $A_0$ 的预解集且 $norm((z - A_0)^(-1)) <= M$，则当 $norm(A - A_0) M < 1$ 时，$z$ 仍属于 $A$ 的预解集，并有
$ norm((z - A)^(-1)) <= M \/ (1 - norm(A - A_0) M) $。因此依算子范数收敛的算子列在紧集上一致地保持预解式收敛，围道积分与 Riesz 投影随之连续，谱子空间按投影间隙收敛；有限维时特征值按代数重数收敛。光滑参数族则可由全纯预解式构造全纯谱投影，并给出分离特征值与不变子空间的全纯框架。谱互不相交的两个算子，其 Sylvester 算子 $X |-> D X - X A$ 可逆；当自伴算子的谱相距 $delta > 0$ 时，其逆的范数不超过 $pi \/ (2 delta)$。

正规算子的谱对 Hausdorff 距离是 Lipschitz 的：若 $A, B$ 正规，则
$ d_H (sigma(A), sigma(B)) <= norm(A - B) $。对于交换的算子组，联合近似点谱由单位向量列给出，联合谱在坐标重排与块变换下不变，并满足到低维坐标的投影性质；有限维交换族有公共单位特征向量，紧自伴交换族有公共特征基。

周期离散 Schrödinger 算子 $H_V = Delta + V$ 经 Bloch–Floquet 变换酉地化为环面上纤维矩阵的乘法算子，其谱是有限个闭带的并。反问题方面，谱源椭球上的连续模具有 Tautenhahn 型 Hölder 上界 $ r^(2\/(p+2)) delta^(p\/(p+2)) $，谱上取等；谱滤波正则化在噪声与偏差平衡下收敛。

#theorem[磁 Dirichlet 算子的变分谱与 Weyl 渐近][设 $Omega subset bb(R)^2$ 为非空有限测度开集，$B in bb(R)$ 为常磁场。磁 Dirichlet 形式由闭形式域上的能量 $ norm((-i nabla + A_B) u)^2$ 给出，其 Friedrichs 扩张自伴且非负；当 $abs(Omega) < infinity$ 时形式域到 $L^2(Omega)$ 的嵌入是紧的，故存在由 Courant–Fischer 极小极大给出的非降特征值序列 $lambda_1 <= lambda_2 <= dots.h -> infinity$。记 $N_<(lambda)$ 为严格计数函数，$R_gamma(lambda) = sum_k (lambda - lambda_k)_+^gamma$，则对任意 $eta > 0$ 有
$ N_<(lambda) >= (1 - eta) abs(Omega) \/ (4 pi) lambda $，
$ R_gamma(lambda) >= (1 - eta) abs(Omega) \/ (4 pi (1 + gamma)) lambda^(1 + gamma) $，
当 $lambda$ 充分大时成立。]

#proof[抗磁不等式与有限测度上的 Poincaré 不等式给出形式强制性和 Rellich 紧性，从而得到离散谱；下界由实 Sobolev 空间到磁形式域的嵌入、方块上的计数比较以及层蛋糕公式推出。]

这些变分特征值对区域扩大单调不增，并在磁规范平移与磁场反向 $B |-> -B$ 下不变。相应的 Riesz 均值有 Berezin–Li–Yau 型上界，其 Legendre 变换给出特征值和的下界与 $1\/2$-Pólya 型下界；不同阶 Riesz 均值之间满足 Aizenman–Lieb 单调关系。三维情形中，单自旋密度矩阵满足 Rumin 型 Lieb–Thirring 动能不等式，其常数显式为 $9\/35 (6 pi^2)^(2\/3)$，并配有浴盆不等式的定量稳定性版本。
