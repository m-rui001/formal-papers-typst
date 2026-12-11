== 随机矩阵的谱集中、极值特征值与算子范数

设 $I, J$ 为有限集，$Z : I -> J -> bb(R)$。对 $beta > 0$ 与 $g : J -> bb(R)$ 令
$ L_beta(g) = beta^(-1) log sum_(j in J) exp(beta g(j)) $，
对 $alpha > 0$ 与 $f : I -> bb(R)$ 令
$ S_alpha(f) = -alpha^(-1) log sum_(i in I) exp(-alpha f(i)) $。
二者分别从上方与下方光滑地逼近有限最大值与有限最小值，并各自带有归一化的指数权；嵌套量 $M_(alpha,beta)(Z)$ 先对每个 $i$ 取第 $i$ 行的 $L_beta$ 值，再对所得数值取 $S_alpha$，从而逼近鞍点值。

#theorem[光滑极小极大近似的误差界][
$ abs(M_(alpha,beta)(Z) - inf_(i in I) sup_(j in J) Z(i,j)) <= alpha^(-1) log abs(I) + beta^(-1) log abs(J) $。
]

#proof[把 $ max_j g(j) <= L_beta(g) <= max_j g(j) + beta^(-1) log abs(J) $ 及其对偶不等式逐层叠加即得。]

对 $M_(alpha,beta)$ 作指数倾斜后成立一个多元高斯分部积分恒等式，其中梯度与 Hessian 权由上述指数权代数地表示。

记 $F_n$ 为 $n$ 阶归一化 Wigner 矩阵的经验谱分布函数，$m_n(z)$ 为其 Stieltjes 变换，$eta$ 为 $z$ 的虚部。相互独立的上三角元按第 $k$ 行与第 $k$ 列切片分组后仍相互独立；改动一个切片只改变十字形位置的元素，而十字形矩阵的秩至多为 $2$。于是异质 McDiarmid 有界差分不等式及其方差形式给出如下结论。

#theorem[Wigner 谱测度的集中][无需任何矩或中心化假设，对 $epsilon >= 0$ 有
$ bb(P)(abs(F_n(t) - bb(E) F_n(t)) >= epsilon) <= 2 exp(-n epsilon^2 / 2) $；
当 $eta != 0$ 时 $ bb(E) norm(m_n(z) - bb(E) m_n(z))^2 <= 2 / (n eta^2) $，相应的双侧尾界为 $ 4 exp(-n eta^2 epsilon^2 / 4) $，且 $m_n(z) - bb(E) m_n(z) -> 0$ 几乎处处。
]

设 $W$ 为维数 $p$、自由度 $k+p$ 的标准实非奇异 Wishart 矩阵，特征值降序排列，最小、次小、最大者分别记作 $lambda_"min"(W)$、$lambda_2(W)$、$lambda_"max"(W)$。这些特征值在实对称矩阵空间上连续，并由 Rayleigh 商的下确界与上确界刻画；最小特征值的边缘分布与两个最小特征值的联合分布由单坐标 Householder–球极投影换元精确给出，其代数基础是 Schur 补的秩一更新公式。

#theorem[Wishart 逆矩与极值尾界][若 $k >= 1$，$p >= 2$，则
$ bb(E) op("tr")(W^(-1)) = k / (p - 1) $，$ bb(E) op("tr")(W^(-1))^(p/2) <= (3k / (p+1))^(p/2) $，从而 $ bb(P)(sqrt(op("tr")(W^(-1))) > t sqrt(3k/(p+1))) <= t^(-p) $；
又有 $ bb(E) lambda_"min"(W)^(-1) <= (17/20) e^2 (k+p) / p^2 $。
]

方阵情形（维数与自由度均为 $s >= 2$）的硬边估计为 $ bb(P)(lambda_2(W) <= r^2) <= s(s-1) r^4 / 12 $；最小特征值满足 $ bb(P)(lambda_"min"(W) <= x/s) <= e sqrt(x) $，并在 $0 < x <= 1$ 时有下界 $sqrt(x)/8$，最大特征值满足 $ bb(P)(lambda_"max"(W) >= 9s(1+t)) <= 2 exp(-s t) $，第 $j$ 小特征值低于 $alpha^2 (j+1)^2 / s$ 的概率至多为 $(e alpha)^(j+1)$；一维时这些界退化为卡方分布的相应结论。

#theorem[自适应正交查询分解][设 $G$ 为 $n$ 阶标准高斯矩阵，$W = G G^top$，$m <= n$，查询 $q_0, dots, q_(m-1)$ 按 $G$ 适应地选取并保持标准正交。记 $Q$ 为以查询为列的矩阵，$R = G Q$，$V$ 为 $Q$ 的 Householder 正交补标架，则 $W = R (Q^top R)^(-1) R^top + V hat(G) hat(G)^top V^top$，其中第一项是秩 $m$ 的 Schur 补更新，残差因子 $hat(G)$ 独立于查询过程且仍为标准高斯矩阵。
]

其证明逐次对 Schur 补作秩一更新，并用 Householder 正交补标架把残差块正交地分离出来。

算子范数方面，平方 Chevet 不等式给出 $ bb(E) norm(S G T)_2^2 <= (norm(S)_2 sqrt(op("tr")(T^top T)) + sqrt(op("tr")(S^top S)) norm(T)_2)^2 $。对独立中心化的 $psi_2$ 随机矩阵，体积 $1/4$-网与双线性网界给出非渐近的算子范数尾界；几乎处处有界于 $M$ 的变量满足 $norm(X)_(psi_2) <= M / sqrt(log 2)$，中心化 $psi_2$ 变量的矩母函数以 $8 norm(X)_(psi_2)^2$ 为方差代理。对称独立元模型还满足 $ bb(P)(abs(norm(M X)_2 - norm(M)_F) >= t) <= 2 exp(-t^2 / (2^21 B^4 norm(M)^2)) $。矩方法一侧，闭迹展开与高斯比较把结构化对称矩阵 $b dot.o g$ 的迹矩与标准高斯 Wigner 矩阵的迹矩相联系，并给出 $ bb(E) norm(b dot.o g) <= 9216 kappa (sigma + sigma_max sqrt(log abs(V))) $。

#theorem[稀疏对称 Bernoulli 矩阵的谱范数][设 $A$ 为 $n$ 阶对称随机矩阵，上三角元相互独立，$A_(i j)$ 服从参数 $P_(i j) <= d/n$ 的 Bernoulli 分布，且 $c_0 log n <= d$。则存在只依赖 $c_0$ 与 $r$ 的常数 $C$，使 $ bb(P)(norm(A - P) > C sqrt(d)) <= n^(-r) $。
]

其证明先用乘法 Chernoff 界控制行和与 Kahn–Szemerédi 型二分边偏差，再用 $1/4$-网离散化把重坐标对与轻坐标对的二次型分开估计。

最后，谱测度有两个结构来源。ReLU 网络的像落在有限个线性子空间的并中，各子空间维数不超过瓶颈宽度；因此测量数小于子空间维数时线性感知不可能，而当维数严格小于测量数时，高斯测量几乎必然在相差整体符号的意义下唯一确定有限个子空间上的相位恢复问题。另一方面，实对称矩阵上的 Lebesgue 测度经降序特征值映射推前，等于严格递减 Weyl 室上的 Lebesgue 测度乘以 Vandermonde 因子 $product_(i < j) abs(x_i - x_j)$ 与一个归一化常数；对正定锥上的正交合同不变函数积分即得 Weyl 积分公式，Wishart 矩阵的联合特征值测度是其特例，经验谱测度依概率弱收敛则由 Hoffman–Wielandt 型扰动界给出。
