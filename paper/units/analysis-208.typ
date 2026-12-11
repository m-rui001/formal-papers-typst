== 矩阵扰动、谱变分原理与对数行列式

设 $bb(R)$ 或 $bb(C)$ 为标量域，矩阵均为有限阶。下文的范数除特别说明外指欧氏算子范数。

#theorem[Neumann 扰动准则][设 $u$ 是完备赋范环中的可逆元。若 $norm(u - b) < norm(u^(-1))^(-1)$，则 $b$ 可逆，且
$ norm(b^(-1)) <= lr(( norm(u^(-1))^(-1) - norm(u - b) ))^(-1). $]

#proof[写成 $b = u (1 - u^(-1) (u - b))$，用 Neumann 级数展开 $(1 - x)^(-1)$ 并估计几何级数的余项。界是严格的：取 $u = 1$、$b = 0$ 时距离恰好等于阈值，而零元不可逆。]

同一准则可搬到 Banach 空间上的连续线性映射，并特化到实矩阵：若 $op("det") A != 0$ 且 $norm(A - B) < norm(A^(-1))^(-1)$，则 $B$ 可逆、$norm(B^(-1))$ 满足同型上界，正行列式在小扰动下保持为正。矩阵的每个元素都被算子范数控制，Frobenius 范数与算子范数互相控制，行列式在有界闭球上 Lipschitz 连续；每个正行列式矩阵可分解为任意接近单位矩阵的正行列式矩阵之积。在 无穷范数 范数下，严格行对角占优矩阵满足 $norm(A^(-1)) <= delta^(-1)$，其中 $delta$ 为各行占优余量；对角占优的行随机矩阵满足 $norm(S^(-1)) <= frac(1 + epsilon, 1 - epsilon)$，条件数同界。线性方程组 $A x = b$ 的扰动给出后验误差界 $norm(hat(x) - x) <= norm(hat(A)^(-1)) (norm(hat(b) - b) + norm(hat(A) - A) norm(x))$。在一般 $ell_p$ 诱导范数下，若 $A = V op("diag")(d) V^(-1)$，则 $A + E$ 的每个特征值与某个 $d_i$ 的距离不超过 $kappa_p(V) norm(E)$。秩一扰动满足 $op("det")(1 + u v^T) = 1 + lr(chevron.l u, v chevron.r)$，并在 $1 + lr(chevron.l v, u chevron.r) != 0$ 时具有显式逆。

#theorem[Ky Fan 变分原理][设 $A$ 为 Hermite 矩阵，特征值按递增排列为 $lambda_1 <= dots <= lambda_n$。当 $q <= n$ 时，
$ sum_(i=1)^q lambda_i = inf_(v) sum_(r=1)^q frac(lr(chevron.l v_r, A v_r chevron.r), norm(v_r)^2), $
其中下确界取遍所有标准正交 $q$ 元组，并由前 $q$ 个特征向量取到。对偶地，$q$ 个最大特征值之和等于 $op("tr")(U^H A U)$ 在列正交矩阵 $U$ 上的最大值，等号成立当且仅当 $U$ 的列空间是 $A$ 不变的。]

#proof[下界由把 $v_r$ 按特征基展开并用排序特征值的部分和不等式得到；取前 $q$ 个特征向量即达到下界。最大原理由对 $-A$ 应用最小原理得到，等号刻画由 Rayleigh 商在不变子空间上的刚性得出。]

由此得到：Loewner 序单调（$A <= B$ 时逐个排序特征值不减）、最小特征值之和的超可加性与最大特征值之和的次可加性、平移与正数倍下的协变，以及算子范数下的 Lipschitz 界 $abs(S_q(B) - S_q(A)) <= q norm(B - A)$。残差型的 Krylov–Bogoliubov 界断言：存在特征值与给定实数 $mu_0$ 的距离不超过 $norm(A v - mu_0 v) slash norm(v)$；在子空间上若 $A - mu_0$ 一致远离零，则该邻域内的特征值个数受余维数控制。

#theorem[最小奇异值][对实矩阵 $M$，令 $sigma_("min") (M) = sqrt(lambda_("min") (M M^T))$（行指标集为空时取 $0$）。则对所有 $q$ 有
$ sigma_("min") (M) norm(q) <= norm(M^T q), $
且在单位向量上取等；反之，若该不等式对某个常数 $c$ 成立，则 $c <= sigma_("min") (M)$。]

#proof[把 $M M^T$ 的最小特征向量代入 Rayleigh 商即得等号情形，一般情形由谱分解展开；逆向由取到最小特征值的单位向量得到。]

于是 $sigma_("min") (M) > 0$ 当且仅当 $M$ 行满秩，并且有 Weyl 型扰动界 $abs(sigma_("min") (M + E) - sigma_("min") (M)) <= norm(E)$；满行秩时伪逆满足 $norm(M^+) <= sigma_("min") (M)^(-1)$，并有相应的 Lipschitz 界。增列不减最小奇异值。

#theorem[对数行列式的切线不等式][设 $A$、$B$ 为正定矩阵（实对称或复 Hermite）。则
$ log op("det") B <= log op("det") A + op("tr")(A^(-1) (B - A)), $
等号成立当且仅当 $A = B$。特别地，$log op("det") A$ 在正定锥上严格凹。]

#proof[用合同变换 $A^(-frac(1,2)) B A^(-frac(1,2))$ 化为单位矩阵处的情形，再对每个特征值使用 $log t <= t - 1$ 并求和；等号要求全部特征值为 $1$。]

在可逆点处 $log op("det")$ 的 Fréchet 导数为 由 $op("tr")(A^(-1) H)$ 给出。取扩张实值函数 $phi(A) = - log op("det") A$（正定锥外取 $+infinity$），则 $phi$ 下半连续，沿正定矩阵趋近非正定矩阵时发散到 $+infinity$，因而在与正定锥相交的紧集上取到正定最小点，在凸集上最小点唯一。一阶最优性刻画为：$A$ 在凸集 $K$ 上极小化 $phi$，当且仅当对一切 $B in K$ 有 $op("tr")(A^(-1)(B - A)) <= 0$。其 Legendre–Fenchel 共轭由 Fenchel–Young 不等式 $op("tr")(Z X) <= - log op("det") Z - log op("det")(-X) - n$ 给出，等号当且仅当 $Z = (-X)^(-1)$。Loewner 序下还有次可加性：若 $0 <= B <= A$，则 $log op("det")(1 + A) - log op("det")(1 + B)$ 介于 $0$ 与 $log op("det")(1 + A - B)$ 之间。Koteljanskii 不等式 $op("det") A[S union T] op("det") A[S inter T] <= op("det") A[S] op("det") A[T]$ 表明 $log op("det") A[S]$ 在正定矩阵上次模；对奇异半正定矩阵需取扩张实值版本，不定矩阵则给出反例。相应的 Bregman 散度非负且对第一变元凸，块对角投影满足勾股型恒等式。

#remark[][其余结果包括：Kronecker 偏迹收缩是 Frobenius 内积的伴随，$norm(A times.o B) = norm(A) norm(B)$，并由此得到最小二乘投影与梯度链式法则；任意矩阵可分解为列正交矩阵与上三角矩阵之积，并给出 Schur 补型行列式界；秩 $r$ 决定性流形的切空间投影 $P_c H + H P_r - P_c H P_r$ 是 Frobenius 正交投影，最佳秩 $r$ 逼近的 Frobenius 误差与谱误差分别由奇异值尾平方和与第 $r$ 个奇异值给出；Keldysh 定理给出全纯矩阵值函数在奇点处逆的主部与正则部分分解；Kadison–Singer 二分定理、矩阵对数优超与 Lieb 凹性、连续时间 Lyapunov 正性以及 Kac–Murdock–Szegő 矩阵的 Szegő 极限定理也各有完整刻画。]
