== 矩阵的谱分解、奇异值与变分原理

设 $bb(K)$ 为实数域或复数域，本节中的矩阵均为有限维矩阵。矩阵的谱结构既可由显式分解给出，也可由变分刻画与极限过程得到。

#definition[奇异值、谱半径与从属范数][
设 $A$ 为 $m times n$ 矩阵。其奇异值 $sigma_0(A) >= sigma_1(A) >= dots$ 按非增次序排列，即半正定矩阵 $A^H A$ 的特征值的平方根。给定 $bb(K)^n$ 上的向量范数 $v$，称
$ norm(A)_v = sup_(v(x) <= 1) v(A x) $
为从属于 $v$ 的矩阵范数。Hermite 矩阵的谱半径 $rho(A)$ 是其特征值模的最大值，并等于它的算子范数。
]

奇异值最有效的估计来自极小极大刻画，它把一个全局量化为在子空间上的取值。

#theorem[子空间上的奇异值上界与核正交强制性][
设 $T : E -> F$ 为有限维内积空间之间的线性映射。若在 $E$ 的一个维数至少为 $k$ 的子空间 $V$ 上有 $norm(T x) <= c norm(x)$，则对每个指标 $j >= dim E - k$ 都有 $sigma_j(T) <= c$。对偶地，若子空间 $S subset.eq ker T$ 的维数至少为 $r$ 且 $r + 1 <= dim E$，则对每个与 $S$ 正交的向量 $z$ 都有
$ sigma_(dim E - r - 1)(T) norm(z) <= norm(T z) $ .
]
#proof[
把 $V$ 代入奇异值的 Courant–Fischer 极小极大刻画即得第一部分。第二部分取 $S$ 与 $z$ 张成的 $(r + 1)$ 维子空间，在其上应用同一刻画；由对称性，其余变体（如标准正交族或矩阵形式）随之成立。
]

当特征值互异时，谱结构可完全显式地写出。

#theorem[Sylvester–Lagrange 谱分解][
设方阵 $A$ 的特征多项式分裂为互异的一次因子 $product_i (X - mu_i)$，并令
$ P_i = product_(j != i) frac(A - mu_j 1, mu_i - mu_j) $ .
则诸 $P_i$ 幂等、两两乘积为零且和为恒等矩阵，$A = sum_i mu_i P_i$；对任意多项式 $p$ 与标量 $t$ 还有
$ p(A) = sum_i p(mu_i) P_i, quad exp(t A) = sum_i exp(t mu_i) P_i $ .
]
#proof[
这是 Lagrange 插值公式在矩阵上的代入：节点互异保证分母非零，完备性来自对多项式 $1$ 与 $X$ 的插值恒等式，指数公式由幂级数逐项求和得到。
]

正定矩阵的谱分解在辛结构下有相应的版本：每个 $2n$ 阶实正定矩阵都辛合同于一个对角元成对出现的标准形，其正对角元由原矩阵唯一确定，并满足行列式与迹的相应恒等式。

模与实部的比较给出矩阵版三角不等式。

#theorem[极分解与 Thompson 三角不等式][
对任意方阵 $C$ 存在酉矩阵 $W$ 使 $W C = abs(C)$，其中 $abs(C) = (C^H C)^(1/2)$。并且对任意 $A, B$ 存在酉矩阵 $U, V$ 使
$ abs(A + B) <= U abs(A) U^H + V abs(B) V^H $ .
]
#proof[
关键是 Hermite 实部的 Loewner 控制：存在酉矩阵 $U$ 使 $(A + A^H)/2 <= U abs(A) U^H$。分别对 $A$ 与 $B$ 取出这样的酉矩阵，再用实部的可加性及模在酉共轭下的协变性即得结论。
]

迹范数与核范数满足同一类的对偶原理：Hermite 矩阵的核范数等于在对称压缩 $abs(Z) <= 1$ 上取 $op("tr")(Z X)$ 的最大值，而迹范数可由半正定分解的迹之和的最小值刻画。凸函数 $f$ 作用于 Hermite 矩阵后，$op("tr")(f(A))$ 关于 $A$ 在谱含于某个凸区间的 Hermite 矩阵上仍为凸，这是 Peierls 不等式的迹形式。

渐近行为同样由符号决定。

#theorem[Szegő 第一极限定理][
设 $f$ 为连续、$2 pi$-周期的正函数，$T_N(f)$ 为由 $f$ 的 Fourier 系数生成的 $N$ 阶 Toeplitz 矩阵。则
$ lim_(N -> infinity) frac(1, N) log det T_N(f) = frac(1, 2 pi) integral_(-pi)^pi log f(theta) dif theta $ .
]
#proof[
用三角多项式一致逼近 $f$，再对 $log det$ 使用 Loewner 单调性从上下两侧夹逼；二次型的积分表示保证两侧的极限均为符号的对数积分。
]

变分原理还直接给出优化问题的结构。迹比问题 $max_(V^top V = 1) op("tr")(V^top B V) \/ op("tr")(V^top W V)$ 在分母处处为正时，可化为辅助函数 $f(rho) = sum_(i = 0)^(k - 1) lambda_i(B - rho W)$ 的唯一零点；相应的迭代单调收敛到全局最优值，在谱间隙下最优子空间在右乘正交矩阵的意义下唯一。

双随机缩放、三对角矩阵的正定性判别与指数公式、分段常数 Floquet 传播子、Stroh 表面阻抗的 Riccati 方程以及 Grothendieck 型不等式，都以本节的谱分解与变分估计为基础。
