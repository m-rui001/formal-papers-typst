== Wishart 矩阵的精确谱律与软边缘极限

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$beta$ 相应地取 $1$ 或 $2$。元素独立同分布的标准高斯矩阵测度在左乘正交（或酉）矩阵下不变，向量 Euclid 范数的推前测度是 $chi$ 分布。相配的 Householder 反射 $U(v)$ 把向量 $v$ 映为 $norm(v) e_0$，本身是正交（或酉）矩阵，且逐元素可测。对矩阵的行与列反复施行这一反射并逐次分离首行首列，即得到 Dumitriu–Edelman 双对角化。

#theorem[Dumitriu–Edelman 双对角化][
  设 $X$ 为 $(m+1) times (d+m+1)$ 矩阵，其各行向量的乘积分布酉不变，范数服从自由度为 $beta n$ 的 $chi$ 分布。则存在正交（或酉）矩阵 $U, V$，其中 $U$ 固定 $e_0$，把 $X$ 化为下双对角矩阵 $B(x,y)$；其对角元 $x_i$ 与次对角元 $y_j$ 相互独立，分别服从自由度为 $beta(d+m+1-i)$ 与 $beta(m-j)$ 的 $chi$ 分布。特别地，$X X^*$ 与 $B(x,y) B(x,y)^*$ 酉相似。
]
#proof[每一步只用一个 Householder 反射把首行（或首列）旋到坐标轴上；高斯测度的正交/酉不变性保证余下的子矩阵仍是独立高斯矩阵，于是可递归进行，最后由各步的独立性读出各 $chi$ 分布的自由度。]

双对角化把谱问题化为三对角 Gram 矩阵。记
$ L_k^((d))(x) = sum_(j=0)^k (-1)^j binom(k+d, k-j) x^j / j! $
为连带 Laguerre 多项式，并令
$ phi_k^((d))(x) = sqrt(k! / (k+d)!) x^(d/2) e^(-x/2) L_k^((d))(x) $。
函数族 $phi_k^((d))$ 在 $L^2(0,infinity)$ 中标准正交，Christoffel–Darboux 核
$ K_N^((d))(x,y) = sum_(k<N) phi_k^((d))(x) phi_k^((d))(y) $
满足代数恒等式及其积分表示；半移位函数 $psi_k^((d))(x) = x^(-1/2) phi_k^((d))(x)$ 满足 $x psi_k^((d))$ 的导数递推。

#theorem[Laguerre $beta$-系综的精确特征值律][
  对任意 $beta >= 1$，设 $(x,y)$ 服从上述独立 $chi$ 乘积测度。则 $B(x,y) B(x,y)^*$ 的降序特征值在正 Weyl 腔
  $ lr(\{ lambda in bb(R)^(m+1) | 0 < lambda_1 < dots < lambda_(m+1) \}) $
  上的联合密度正比于
  $ product_i lambda_i^(beta(d+1)/2 - 1) e^(-lambda_i/2) product_(i<j) abs(lambda_j - lambda_i)^beta $；
  对置换不变的被积函数，积分可对称化到整个正象限上，只差一个阶乘因子。
]
#proof[把 $(x,y)$ 依次映为 Gram 矩阵的对角元与次对角元，再由实对称矩阵的谱定理映为特征值与特征向量的首分量。两个映射的 Jacobian 由列成对出现的合流 Vandermonde 行列式给出，对特征向量部分积分后恰好留下 $abs(Delta)^beta$；谱矩映射在正象限上的像与特征值区域的像相同，故换元是双射。]

实与复的高斯 Wishart 矩阵最大特征值的分布函数由此写成上述权重在正象限上积分之比，$beta=1$ 与 $beta=2$ 分别给出 LOE 与 LUE 的精确分布。实对称情形还带有 Pfaffian 结构：偶数阶矩阵的 Pfaffian 满足合同律与 Cayley 恒等式 $op("Pf")(A)^2 = op("det")(A)$，并有 de Bruijn 型的积分恒等式。

极限一侧需要 Fredholm 行列式。对 $(s,infinity)$ 上的核 $K$，令
$ op("det")(I-K)_(L^2(s,infinity)) = sum_(k>=0) (-1)^k / k! integral_((s,infinity)^k) op("det")(K(x_i,x_j)) dif x_1 dots dif x_k $。
Hadamard 不等式给出各阶项的控制，于是在逐点收敛加一致行指数界 $abs(K_n(x,y)) <= A e^(-c x)$ 下，由控制收敛定理得到 Fredholm 行列式的连续性；分段常数核的 Fredholm 行列式恰为相应有限矩阵的 $op("det")(I-M)$。

#theorem[有限秩 Fredholm 恒等式][
  设 $K(x,y) = sum_(r<N) f_r(x) g_r(y)$，且每个乘积 $f_i g_j$ 在 $(s,infinity)$ 上可积。令 $G_(i j) = integral_s^infinity f_i(t) g_j(t) dif t$。则 $K$ 在 $(s,infinity)$ 上的 Fredholm 行列式等于 $op("det")(I-G)$。
]
#proof[Andréief 恒等式把第 $k$ 阶 Fredholm 项化为 Gram 矩阵 $G$ 的 $k$ 阶主子式之和，再按 $op("det")(I-M)$ 的主子式展开求和即得。]

软边缘由 Airy 函数控制。对任意 $c>0$，
$ "Ai"(x) = 1/(2 pi) integral_(-infinity)^infinity e^((c+i t)^3/3 - x(c+i t)) dif t $，
对其求导可得导数的同类表示。取 $c = sqrt(x)$ 得超指数衰减
$ abs("Ai"(x)) <= 1/(2 sqrt(pi) x^(1/4)) e^(-2/3 x^(3/2)) $（$x>0$）；Airy 核有半直线表示
$ K_"Ai"(x,y) = integral_0^infinity "Ai"(x+t) "Ai"(y+t) dif t $
以及全局指数界。

#theorem[Ferrari–Spohn 分解][
  设 $F_1$ 为 GOE 的 Tracy–Widom 分布函数。则对每个 $s in bb(R)$，
  $ op("det")(I - K_"Ai" - "Ai"(x)(1 - integral_y^infinity "Ai"(u) dif u))_(L^2(s,infinity)) = F_1(s)^2 $，
  并且 $F_1(s) >= 0$。
]
#proof[竖直直线围道积分给出 Airy 函数的指数衰减，据此 Airy 核的 Hankel 型二次型可由 $L^2$ 范数控制，从而得到 $F_1$ 的非负性；秩一扰动的 Fredholm 行列式按 Fredholm 展开逐阶计算，化为同一因子的平方。]

#theorem[LUE 软边缘极限][
  设 $N -> infinity$ 且 $N/(N+d) -> gamma > 0$。在软边缘中心
  $ mu_(N,d) = (sqrt(N+d) + sqrt(N))^2 $
  与尺度
  $ sigma_(N,d) = (sqrt(N+d) + sqrt(N))((N+d)^(-1/2) + N^(-1/2))^(1/3) $
  下，复高斯 Wishart 矩阵最大特征值的分布函数收敛，其极限为 Airy 核的 Fredholm 行列式。
]
#proof[有限 $N$ 时，最大特征值分布函数之比等于 Laguerre 核 $K_N^((d))$ 的 Fredholm 行列式。鞍点估计与圆周围道积分给出该核在软边缘尺度下的一致指数界与逐点 Airy 极限，再由 Fredholm 行列式的控制收敛定理取极限。]

#remark[带尖峰的样本协方差][
  设总体协方差为 $Sigma = I_p + V op("diag")(theta) V^*$，即单位体加有限秩扰动，样本协方差为 $Q = Sigma^(1/2) X X^* Sigma^(1/2)$。其排序后的最大特征值与相应的规范特征向量可按软边缘 Airy 尺度重标定；软边缘参数与 Marchenko–Pastur 上边缘及其尺度在 $p <= n$ 与 $n <= p$ 两种情形下均精确匹配。
]
