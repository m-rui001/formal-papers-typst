== 随机矩阵的精确系综结构与软边普适性

设 $(alpha, mu)$ 为测度空间，$K : alpha times alpha -> bb(R)$ 为可测核。核的复合由积分
$ (A * B)(x, y) = integral_z A(x, z) B(z, y) dif mu(z) $
给出；对每个 $k in bb(N)$，第 $k$ 项 Fredholm 积分项是
$ d_k(K) = integral det(K(x_i, x_j))_(i,j) dif mu^(times k)(x_1, dots, x_k) $ 。

#definition[Fredholm 行列式][
称级数
$ "det"(I - K) = sum_(k=0)^infinity ((-1)^k)/(k!) d_k(K) $
为核 $K$ 关于 $(alpha, mu)$ 的 Fredholm 行列式。对连续对称且指数衰减的核，$n$ 次迭代核 $K^(star n)$ 的对角积分给出 $op("tr")(K^n)$，并在谱半径内满足 Fredholm 指数迹恒等式；阶梯核的行列式可由分块矩阵行列式精确计算，二进区间上的核满足乘法性。
]

Hadamard 不等式是整个理论的收敛性基础。

#lemma[Hadamard 界与超指数可和][
若核 $K$ 的各行平方和被可积函数控制，则存在只依赖该控制的常数 $C$，使得
$ abs(d_k(K)) <= C^k k^(k/2) / k! $
特别地 Fredholm 级数绝对收敛；若把 $K$ 换成带权的因子分解形式，同一界对其变体仍然成立。
]

#proof[把行列式按行展开并对每一行应用 Hadamard 不等式，再对 $k$ 个变量作积分；$k!$ 的增长快于 $k^(k/2)$，故级数超指数可和。]

正交不变性与三对角化给出 GOE 的精确结构。记 $A_N = sqrt(N/2) "Re"(G)$，其中 $G$ 为标准复高斯系综；对任意正交矩阵 $Q$，$Q A_N Q^T$ 与 $A_N$ 同分布。

#theorem[Dumitriu–Edelman 三对角化与 GOE 联合特征值密度][
设 $a_i$ 独立且服从标准正态分布，$b_i$ 独立且服从尺度为 $1/sqrt(2)$、自由度为 $N-1-i$ 的卡方分布。则 $A_N$ 的有序特征值与对称三对角矩阵（对角元 $a_i$、次对角元 $b_i$）的有序特征值同分布；其联合密度在严格递减的 Weyl 室上为
$ (2^(N/2) product_(k=1)^N Gamma(k/2))^(-1) product_(i<j) abs(lambda_i - lambda_j) exp(-(sum_i lambda_i^2)/2) $ 。
]

#proof[用可测的 Householder 反射把矩阵逐步约化为三对角形，卡方范数的推前给出次对角元的分布；再作矩空间的变量替换，其 Jacobi 行列式为合流 Vandermonde 行列式与权乘积。]

复情形有更简洁的行列式结构。

#theorem[GUE 的精确联合特征值密度][
未缩放复 GUE 的有序特征值 $lambda_0 > dots > lambda_(N-1)$ 具有 Lebesgue 密度
$ ((sqrt(2 pi))^N product_(j<N) j!)^(-1) exp(-(sum_i lambda_i^2)/2) (product_(i<j) (lambda_i - lambda_j))^2 $ 。
经 $lambda |-> lambda/sqrt(2)$ 缩放后，该分布等于 $N!$ 乘以 Hermite 函数构成的行列式密度。
]

#proof[沿用三对角化与矩映射的 Jacobi 计算，并把 Vandermonde 平方写成 Hermite 行列式；置换不变性使有序室上的积分等于全空间积分除以 $N!$。]

普适性则来自 resolvent 的精确微分公式与逐坐标替换。沿 Hermitian 直线 $R(t) = (A + t B - z I)^(-1)$，在 $z$ 离开实轴时 $R$ 光滑且
$ (dif^k R)/(dif t^k) = (-1)^k k! R(t) (B R(t))^k $ ，
其算子范数仅由 $abs("Im" z)^(-1)$ 与 $norm(B)$ 控制；与多元 Lindeberg 替换相结合即得一般 $r$ 阶矩的 Green 函数比较，取 $r=4$ 给出四矩比较及其 Stieltjes 变换版本。

#theorem[实对称 Wigner 矩阵的软边普适性][
设 $H$ 为具有一致 $(4+epsilon)$ 阶矩的实对称渐近 Wigner 矩阵。经截断、与高斯可除系综的矩匹配、Green 函数四矩比较以及 Johansson–Airy  Fredholm 行列式逼近，最大特征值在适当仿射缩放后依分布收敛于 GOE Tracy–Widom 分布。
]

#proof[先在阈值 $N^(-phi)$ 处截断并控制均值偏移，再经 Lindeberg 逐坐标替换过渡到高斯可除系综，最后用有限网格上的 Airy 核 Fredholm 行列式逼近并取极限。]

#corollary[GOE 的边缘律与矩阵值 Fredholm 行列式][
对 GOE，最大特征值在适当缩放下依分布收敛于 $F_1$。在有限尺寸 $N = 2m$ 时，缺口概率等于一个 $2 times 2$ 矩阵值 Fredholm 行列式；相应秩一修正 Airy 核的行列式满足 Ferrari–Spohn 分解，即该行列式等于 $F_1(s)^2$。
]
