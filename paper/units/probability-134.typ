== 复反射、Haar 分解与酉 Weingarten 演算

设 $a in bb(C)^n$ 非零，$alpha in bb(C)$。沿 $a$ 的复反射是线性映射 $v mapsto v - (1 - alpha) frac(lr(chevron.l a, v chevron.r), lr(chevron.l a, a chevron.r)) a$，它在标准基下的矩阵为 $I - (1 - alpha) frac(a a^*, norm(a)^2)$；当 $abs(alpha) = 1$ 时该矩阵是酉矩阵。

#definition[复反射][酉矩阵 $R$ 称为复反射，如果 $R = I$，或者 $I - R$ 的秩等于 $1$。对 $bb(C)^n$ 中两个不同的单位向量 $e$ 与 $m$，存在唯一的复反射矩阵 $R$ 使 $R e = m$。]

对 $bb(C)^(n+1)$ 中末坐标不等于 $1$ 的单位向量 $x$，显式反射矩阵 $R_n(x)$ 把 $e_(n+1)$ 送到 $x$，而 $P_n(x) = I - R_n(x)$ 是秩一矩阵。映射 $x mapsto R_n(x)$ 在整个单位球面上可测，并在去掉末坐标等于 $1$ 的点后连续。块嵌入 $V mapsto "diag"(V, 1)$ 是 $U(n) arrow.r.hook U(n+1)$ 的群同态，其像恰由末列为 $e_(n+1)$ 的酉矩阵组成；Neretin 投影 $pi_n : U(n+1) -> U(n)$ 与取末列的球面投影一起给出可测双射

$ S^(2n+1) times U(n) arrow.l.r.double U(n+1), quad (x, V) mapsto R_n(x) "diag"(V, 1) $，

其逆把 $U$ 送到它的末列与 $pi_n(U)$。左乘 $W in U(n+1)$ 把 $x$ 变为 $W x$，差别仅在于右乘某个块嵌入的 $K in U(n)$。

#theorem[Haar 分解][在上述可测双射下，球面均匀测度 $sigma_(n+1)$ 与 $U(n)$ 上归一化 Haar 概率测度的乘积被推前为 $U(n+1)$ 上的归一化 Haar 概率测度。等价地，对 $U(n+1)$ 上可积的 $f$，

$ integral f(U) dif U = integral integral f(R_n(x) "diag"(V, 1)) dif V dif x $。]

迭代这一分解得到虚拟等距：取独立均匀的 $x_k in S^(2k+1)$（$0 <= k < n$），由递推构造的反射乘积 $tilde(R)_(n-1) dots.c tilde(R)_0$ 的分布恰为 $U(n)$ 上的 Haar 测度，且其后 $n - k$ 列只依赖于尾乘积。

球面测度本身具有丰富的不变性。把每个坐标拆成实部与虚部，$bb(C)^n$ 与 $bb(R)^(2n)$ 等距；单位球面上均匀点的各坐标模平方服从对称 Dirichlet 分布。均匀球面测度在逐坐标相位旋转与酉群作用下不变，单点集的测度为零。

#lemma[复球面的单项式矩][设 $n > 0$，$m, l$ 是取值于 $bb(N)$ 的指标函数，$u$ 服从 $bb(C)^n$ 单位球面上的均匀分布，则

$ bb(E) product_(i=1)^n u_i^(m_i) overline(u_i)^(l_i) = cases(product_i m_i! / n^(sum_i m_i) & "若" m = l, 0 & "否则") $。]

特别地，模平方矩为 $bb(E) product_i abs(u_i)^(2 m_i) = frac(product_i m_i!, n^(overline(sum_i m_i)))$，其中 $n^(overline(k)) = n (n+1) dots.c (n+k-1)$。

Weingarten 演算在对称群代数 $bb(C)[frak(S)_k]$ 中展开。其上的卷积为 $(f * g)(pi) = sum_sigma f(sigma) g(sigma^(-1) pi)$，单位元是恒等置换的 delta 函数；类函数与所有函数交换，Specht 特征标在卷积下满足正交关系。记 $f^mu$ 为分拆 $mu$ 的标准 Young 表个数，$chi^mu$ 为相应的不可约特征标，移位内容多项式定义为

$ C_mu(z) = product_((i, j) in mu) (z + j - i) $。

Weyl 维数公式给出 $C_mu(n) = k! dim S^mu(bb(C)^n) / f^mu$，且 $C_mu(n) = 0$ 当且仅当 $n$ 小于 $mu$ 的第一列长度；当 $k <= n$ 时它恒不为零。Gram 函数 $G_(k,z)(sigma) = z^(kappa(sigma))$（$kappa$ 为含不动点的轮换数）对任意 $z in bb(C)$ 有展开

$ G_(k,z) = frac(1, k!) sum_(mu tack.r k) f^mu C_mu(z) chi^mu $，

因而它在群代数中可逆当且仅当 $z$ 避开所有满足 $abs(j) < k$ 的整数。

#definition[代数 Weingarten 函数][对 $z in bb(C)$，令

$ "Wg"_(k,z)(sigma) = frac(1, k!) sum_(mu tack.r k) frac(f^mu chi^mu(sigma), C_mu(z)) $，

其中内容多项式为零的项取零。]

在非奇异参数下，$"Wg"_(k,z)$ 是 $G_(k,z)$ 的卷积逆；无条件地，它满足两个 Moore–Penrose 方程 $G * W * G = G$ 与 $W * G * W = W$，是类函数且对取逆不变，并在类函数中由这两个方程唯一确定。低阶取值为 $"Wg"_(1,z) = z^(-1)$（$z = 0$ 时取零）、$"Wg"_(2,z)(1) = 1/(z^2 - 1)$ 与 $"Wg"_(2,z)((0 1)) = -1/(z (z^2 - 1))$。

#theorem[酉 Weingarten 公式][设 $U$ 服从 $U(n)$ 上的 Haar 分布，$w$ 满足 $G_(k,n) * w * G_(k,n) = G_(k,n)$，则

$ bb(E) product_(r=1)^k U_(i_r j_r) overline(U_(i'_r j'_r)) = sum_(sigma, tau in frak(S)_k) w(sigma tau^(-1)) product_r delta_(i_r, i'_(sigma r)) delta_(j_r, j'_(tau r)) $。

取 $w = "Wg"_(k,n)$ 时该公式对一切 $n, k$ 无条件成立；当 $k <= n$ 时有 $"Wg"_(k,n)(pi) = bb(E) product_r U_(r r) overline(U_(r, pi r))$。若两个乘积的次数不同，则期望为零。]

经验谱分布的收敛用 Lévy 距离刻画。实概率测度的弱收敛等价于 Lévy 距离趋于零；该距离对弱拓扑联合连续且 Borel 可测，Hermite 随机矩阵逐元几乎处处可测蕴含其经验谱测度与相应 Lévy 距离的几乎处处可测性。于是依概率收敛、依测度收敛与 Lévy 距离趋于零彼此等价，并推出分布函数在每个连续点依测度收敛。

#theorem[Gram 矩阵的 Lévy 距离估计][对 $m times m$ Hermite 矩阵 $A, B$，其经验谱测度的 Lévy 距离的平方被两矩阵特征值之差的归一化 $ell^1$ 距离控制；对 $m times n$ 矩阵 $A, B$（$m$ 非空），$A A^*$ 与 $B B^*$ 的经验谱测度的 Lévy 距离的四次方被一个关于 $A - B$ 的显式四次量控制。]

将矩阵各列除以其欧氏范数即得列归一化。当各列非零时，它关于对角权的带权 Gram 迹恰等于权之和，一般情形下该迹的实部介于零与权之和之间。标准复高斯向量几乎必然非零，其方向在单位球面上均匀分布。

最后考虑实随机变量的反集中。取 $0 <= alpha <= 1/2$，三点分布为 $(1 - 2 alpha) delta_0 + alpha delta_1 + alpha delta_2$，它在有限指标集上的乘积测度使各坐标投影相互独立，且当 $a != b$ 时相应三点取值映射的点质量至多 $1 - alpha$。若 $mu$ 是 $bb(R)$ 上的 Borel 概率测度，其最大点质量不超过 $p_0 < 1$，则存在阈值 $s < t$，使 $mu$ 是某个乘积空间上三点分布与阈值示性函数之积的推前；由此，独立随机矩阵的奇异性问题可经 Fubini 化归为确定性三元组上的三点立方体测度。线性代数方面，每个子空间都有一组个数等于其维数的坐标主元，由此得到三点立方体落入余维数为 $r$ 的子空间的概率随 $r$ 衰减的界；耦合的混合行系综则给出 Odlyzko 稀疏正交界。Fourier 侧，余弦相位泛函 $f(theta) = sum_j (1 - cos theta_j)$ 的平方根次可加，连同多维 Wiener 盒极限与 Kolmogorov–Rogozin 相位次水平密度界，给出相对反集中不等式：核命中概率 $bb(P)(L(X) = 0)$ 被一维随机游走命中概率的幂控制。

#theorem[三点型矩阵的奇异性界][对任意 $alpha_0 in (0, 1/2)$，存在 $delta in (0, 1)$ 与 $n_0 >= 1$，使得对一切 $n >= n_0$ 以及所有步长严格为正的确定性矩阵，相应的 $n times n$ 三点型随机矩阵的奇异概率不超过 $delta^n$。]
