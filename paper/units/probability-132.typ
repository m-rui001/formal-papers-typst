== 随机矩阵的二次型、比较与谱渐近

随机矩阵理论中的大量结论归结为对二次型 $chevron.l X, A X chevron.r$ 的精细估计。设 $X_1, dots, X_n$ 是相互独立、中心化、二阶矩同为 $s$ 的随机变量，$B$ 为确定矩阵。把 $chevron.l X, B X chevron.r$ 拆成对角项与非对角项：若各坐标两两正交，则其期望恰为 $s op("tr")(B)$。若各坐标四阶可积且四阶矩有界，则中心化二次型属于 $L^2$，其均方偏差由 $norm(B)^2$ 控制，这给出复值 $L^2$ 型 Hanson–Wright 不等式及其 Frobenius 形式；实对称情形另有精确的四阶矩方差恒等式。若 $M$ 是与 $X$ 独立、几乎必然 Frobenius 有界的随机矩阵，同样的估计对 $chevron.l X, M X chevron.r - s op("tr")(M)$ 成立。取 $M$ 为厄米矩阵 $A$ 的预解式 $(A - z I)^(-1)$，其中 $z$ 的虚部非零，并用 Ward 恒等式把预解式的 Frobenius 范数平方表示为其对角元虚部之和，即得预解式二次型的集中不等式，其中对 $A$ 不需要任何矩或范数假设。

#lemma[二次型迹引理][设维数为 $N_n$ 的随机向量 $X^(n)$ 的坐标相互独立、中心化，且 $bb(E) norm(X_i^(n))^2 = N_n^(-1)$，八阶矩由 $M_8 N_n^(-4)$ 控制；又设 $A_n$ 与 $X^(n)$ 独立，其归一化 Frobenius 四阶矩可和。则 $chevron.l X^(n), A_n X^(n) chevron.r - N_n^(-1) op("tr")(A_n) -> 0$ 几乎必然。]

#proof[对随机矩阵的四阶矩 Hanson–Wright 不等式取四阶矩，再应用 Borel–Cantelli 引理。]

#definition[高斯正交系综][$n$ 阶实对称矩阵 $G$ 称为高斯正交系综矩阵，若其对角线上方的元素相互独立，对角元服从均值为 $0$、方差为 $2$ 的高斯分布，非对角元服从标准正态分布。等价地，$G$ 与 $frac(1, sqrt(2))(R + R^T)$ 同分布，其中 $R$ 的元素为相互独立的标准正态变量。]

#theorem[二次型的精确分布律][对任意 $x in bb(R)^n$，$chevron.l x, G x chevron.r$ 服从方差为 $2 norm(x)^4$ 的中心高斯分布；对任意确定性矩阵 $Q$ 与 $beta in bb(R)$，$chevron.l x, (Q + beta G) x chevron.r$ 服从均值为 $chevron.l x, Q x chevron.r$ 的高斯分布。若 $W$ 服从 Gram 型或非奇异 Wishart 分布，则 $chevron.l x, W x chevron.r$ 服从形状参数为 $p / 2$ 的 Gamma 分布。]

#proof[把二次型按 $G$ 的上三角元素展开为独立高斯变量的线性组合，再用独立高斯和的方差可加性；Wishart 情形把 $W$ 写成高斯矩阵的 Gram 矩阵并作正交对角化。]

高斯过程的比较是另一类基本工具。有限指标集上的 Slepian 引理及其平方正部形式，配合光滑化的对数指数和逼近，可以把极小极大问题化为二次型比较；这种逼近满足与真实极值相差 $alpha^(-1) log abs(I) + beta^(-1) log abs(J)$ 的定量夹逼。

#theorem[有限指标 Slepian 比较][设 $X$、$Y$ 是有限指标集 $I$ 上的中心化高斯过程，逐点方差相同，且对一切 $i != j$ 有 $"Cov"(X_i, X_j) <= "Cov"(Y_i, Y_j)$。则对任意 $t in bb(R)$ 有
$ P(sup_(i in I) X_i > t) <= P(sup_(i in I) Y_i > t) $，
并且 $bb(E)[(op("max")(sup_(i in I) X_i, 0))^2] <= bb(E)[(op("max")(sup_(i in I) Y_i, 0))^2]$。]

#proof[把两个高斯向量写成独立标准正态变量的线性组合，对协方差之差作插值并比较高斯密度；平方正部形式由尾概率不等式对 $t$ 积分得到。]

正交群的 Haar 积分由 Weingarten 演算给出。设 $cal(P)_(2k)$ 为 $2k$ 个点上的完美配对全体；对 $p in cal(P)_(2k)$ 与指标 $i$，令 $delta_p(i)$ 在 $p$ 的每一对点上取值相等时为 $1$、否则为 $0$。对两个配对 $p, q$，令 $ell(p, q)$ 为二者之并所成的交替圈数，并令 Gram 矩阵 $G(p, q) = d^(ell(p, q))$。

#theorem[正交 Haar 积分的 Weingarten 公式][对任意 $d, k$ 与指标 $i, j$，有
$ integral_(O(d)) product_(r=1)^(2k) R_(i_r j_r) dif R = sum_(p, q) delta_p(i) delta_q(j) W(p, q) $，
其中 $W$ 为 $G$ 的 Moore–Penrose 逆；奇数个矩阵元之积的 Haar 积分为零。当 $k <= d$ 时 $G$ 对称正定，$W$ 就是通常的逆矩阵，特别地两个矩阵元之积的积分等于 $d^(-1)$ 或 $0$。]

#proof[配对收缩恒等式给出 $G = Delta^T Delta$，其中 $Delta$ 是配对关联矩阵；$k <= d$ 时 $Delta$ 列满秩，故 $G$ 正定，代入收缩公式即得结论。]

在谱渐近方面，归一化 Wigner 矩阵的经验谱分布收敛于半圆律。证明的骨架是 Pastur 自洽方程的全局稳定性：半圆律的 Stieltjes 变换满足二次自洽方程，其残差由 Herglotz 型估计控制，再配合主元删除的预解式迹微扰界与四阶矩估计。

#theorem[Wigner 半圆律][设归一化 Wigner 矩阵的非对角元相互独立、中心化、方差为 $v$、四阶矩一致有界，对角元相互独立且二阶矩一致有界。则其经验谱分布几乎必然弱收敛于半圆律：对任意有界连续函数 $f$，
$ frac(1, n) sum_(i=1)^n f(lambda_i) -> integral f dif mu_"sc" $
几乎必然成立；其 Stieltjes 变换与半圆律 Stieltjes 变换之差在期望与均方意义下均为 $O((n+1)^(-1/2))$。]

#proof[由自洽方程的残差界与主元删除的迹微扰界作归纳，再用四阶矩估计与 Borel–Cantelli 引理提升为几乎必然收敛；高斯正交系综与高斯酉系综是它的特例。]

同一批方法还给出若干精确积分与集中不等式：有序单纯形上的 De Bruijn 恒等式把行列式积分表示为反对称迭代积分矩阵的 Pfaffian，结合 Laguerre 多项式的正交性可得有序室上 Vandermonde 指数积分的闭式与 Laguerre–Schur 型 Selberg 积分；对 Kronecker 结构的复高斯信道，正则化预解式给出唯一稳定的耦合正不动点，并由此得到对数行列式互信息的确定性等价、二阶涨落方差与中心极限定理；此外还有复矩阵高斯级数的 Tropp 尾部界、实矩阵 Rademacher 非交换 Khintchine 不等式，以及由涨落平均自举得到的最优局部半圆律。
