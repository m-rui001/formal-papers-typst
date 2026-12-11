== 加权 Hardy 空间与高阶加权 Dirichlet 空间

设 $beta.alt : bb(N) -> bb(R)$ 为正数列。若每项严格为正，且在扩充实数中 $1 <= op("liminf")_(n -> infinity) root(n, beta.alt_n)$，则称 $beta.alt$ 为一个圆盘权；等价地，存在 $r in [0, 1)$ 使 $r^n <= beta.alt_n$ 对充分大的 $n$ 成立。常数权 $1$、Bergman 权 $1/(n+1)$ 与 Dirichlet 权 $n+1$ 都是圆盘权，而 $2^(-n)$ 不是。

#definition[加权 Hardy 空间][设 $beta.alt$ 为圆盘权。$H^2(beta.alt)$ 是单位圆盘上形如 $f(z) = sum_(n=0)^infinity a_n z^n$ 的全纯函数所成的空间，其范数由 $norm(f)^2 = sum_(n=0)^infinity abs(a_n)^2 beta.alt_n$ 给出。]

系数映射 $f -> (a_n sqrt(beta.alt_n))_n$ 是到 $ell^2(bb(N), bb(C))$ 的线性等距同构，故 $e_n(z) = z^n / sqrt(beta.alt_n)$ 构成标准正交基。权的比较给出连续嵌入：若 $beta.alt^1_n <= C beta.alt^2_n$，则 $H^2(beta.alt^2)$ 连续嵌入 $H^2(beta.alt^1)$；两权互相控制时两空间同构；对本质递减的权，以尾部上确界包络替换 $beta.alt$ 不改变空间。圆盘内点 $z$ 处的再生核为 $K_z(w) = sum_(n=0)^infinity (overline(z) w)^n / beta.alt_n$，点值泛函与各阶导数泛函均连续。经典空间是其中的两个特例：$H^2(bb(D))$ 与 $H^2(1)$ 等距同构，Bergman 空间与 $H^2((n+1)^(-1))$ 等距同构。

#theorem[Schur 条件与乘子代数][设 $w$ 为圆盘权。若存在 $C > 0$ 使 $sum_(k=0)^n w_n / (w_k w_(n-k)) <= C$ 对所有 $n$ 成立，则 $H^2(w)$ 在逐点乘法下成为 Banach 代数，且 $norm(f g) <= sqrt(C) norm(f) norm(g)$；此时圆盘上的全纯函数 $f$ 诱导有界乘子算子，当且仅当 $f$ 属于有界全纯函数代数。]

权 $w_n = (n+1)^2$ 可取 $C = 8$，而常数权不满足任何这样的条件，这解释了 $H^2$ 不在逐点乘法下封闭。乘子算子的范数与 $norm(f)$ 等价，其伴随以再生核为特征向量。算子 $T$ 是 Hilbert–Schmidt 算子当且仅当 $sum_n norm(T e_n)^2 / w_n$ 收敛；对 $abs(a) < 1$，膨胀复合算子 $f mapsto (z mapsto f(a z))$ 是压缩且为 Hilbert–Schmidt 算子，其 Hilbert–Schmidt 范数的平方为 $(1 - abs(a)^2)^(-1)$。

若全纯自映射 $phi$ 的预复合保持 $H^2(beta.alt)$，闭图定理给出有界复合算子 $C_phi f (z) = f(phi(z))$。对常数权这正是 Littlewood 从属原理；对本质递减的权，任何固定原点的 $phi$ 都满足该条件，条件乘子 $f mapsto w(z) f(psi(z))$ 的保持性也由常数权提升而来。Schwarz 共轭 $f mapsto (z mapsto overline(f(overline(z))))$ 是共轭线性等距对合；若 $C_phi$ 与它对称，则 $phi(z) = phi'(0) z$。

#theorem[Kacnel'son 对角相似定理][设 $H$ 为复 Hilbert 空间，$(b_n)_(n >= 0)$ 为其可数 Hilbert 基，$M$ 为 $H$ 上的有界线性算子。设 $(gamma_n)$ 为正的单调不减数列，并满足有序消失条件：若 $gamma_m < gamma_n$，则 $lr(chevron.l b_m, M b_n chevron.r) = 0$。则存在唯一的有界算子 $Gamma^(-1) M Gamma$，其矩阵元为 $(gamma_n / gamma_m) lr(chevron.l b_m, M b_n chevron.r)$，并且 $norm(Gamma^(-1) M Gamma) <= norm(M)$。]

#proof[令 $U_t$ 为逐坐标乘以 $e^(i t rho_n)$ 的酉算子，把 $U_(-t) M U_t$ 对归一化 Lorentz 核 $(pi (1 + t^2))^(-1)$ 作 Bochner 积分。该核与 $e^(i x t)$ 配对得到 $e^(-abs(x))$，故平均后的算子在矩阵元上恰为 $Gamma^(-1) M Gamma$；积分平均不增范数，结论随之而来。]

条件不能减弱：以权 $gamma_n = n+1$ 相似前向移位，得到范数恰为 $1$ 的有界加权移位；若改用上三角的秩一算子，或把权换成非单调的或处处非零的负数列，则具有上述矩阵元的算子不再有界。

设 $mu$ 为单位圆周上的正 Borel 测度，$P_mu$ 为其 Poisson 积分，$m >= 1$。高阶加权 Dirichlet 积分为 $ D_(mu, m)(f) = frac(1, m! (m-1)!) integral_D abs(f^((m))(z))^2 P_mu(z) (1 - abs(z)^2)^(m-1) dif A(z) $，$m = 0$ 时取径向的 Hardy 型上确界。记 $sigma$ 为归一化弧长测度，圆周平均的 Parseval 恒等式给出 $D_(sigma, m)(f) = sum_(k >= m) binom(k, m) abs(a_k)^2$，特别地 $D_(sigma, m)(z^k) = binom(k, m)$，且有降阶不等式 $D_(sigma, m-1)(f) <= abs(a_(m-1))^2 + m D_(sigma, m)(f)$；对一般测度，单项式的积分等于 $mu$ 的总质量乘以同一二项式系数。

记 $cal(H)_(mu, m)$ 为使 $D_(mu, m)(f) < infinity$ 的全纯函数空间，其中前 $m$ 个 Taylor 系数为零者记为 $hat(cal(H))_(mu, m)$。半内积由 $m$ 阶导数的面积积分给出，它在 $hat(cal(H))_(mu, m)$ 上正定并使其成为 Hilbert 空间；$D_(mu, m)(f) = 0$ 当且仅当 $f$ 是次数不超过 $m-1$ 的多项式，故 $cal(H)_(mu, m)$ 线性同构于 $bb(C)^m$ 与 $hat(cal(H))_(mu, m)$ 的直和。当 $mu = sigma$ 时，归一化单项式 $binom(k+m, m)^(-1/2) z^(k+m)$ 构成标准正交系，移位 Taylor 部分和依范数收敛，单项式张成稠密子空间。点值与至多 $m$ 阶导数的点值泛函在圆盘的紧子集上一致有界。

对单位圆周上的 $zeta$ 与 $kappa > 0$，令 $Omega_zeta(kappa) = lr(\{ z | abs(z) < 1 and abs(z - zeta) < kappa sqrt(1 - abs(z)^2) \})$；这样的 oricyclic 逼近区域包含相应的 Stolz 区域。

#theorem[高阶局部 Douglas 公式][设 $m >= 1$，$zeta$ 在单位圆周上，$f$ 在单位圆盘上全纯。则 $D_(delta_zeta, m)(f) < infinity$ 当且仅当存在 $alpha in bb(C)$ 与全纯函数 $g$，使 $f(z) = alpha + (z - zeta) g(z)$ 且 $D_(sigma, m-1)(g) < infinity$。此时 $D_(delta_zeta, m)(f) = D_(sigma, m-1)(g)$，沿每个 $Omega_zeta(kappa)$ 有 $f(z) -> alpha$，且分解 $(alpha, g)$ 唯一。]

#proof[反向将分解代入 Parseval 公式并逐项比较 Taylor 系数。正向取 $alpha$ 为径向极限，令 $g(z) = (f(z) - alpha)/(z - zeta)$，利用系数递推 $b_k - zeta b_(k+1) = a_(k+1)$ 把两种积分化为同一级数；$g$ 属于 Hardy 型空间，故 $f$ 沿 oricyclic 区域趋于 $alpha$。]

作为推论，$f$ 的 Taylor 级数在 $zeta$ 处收敛到 $alpha$，当 $m >= 3$ 时该收敛是无条件的；有限个 Dirac 测度的正组合可逐点化为上述公式，其有限性等价于每个支点处的有限性。反例是 $(1 - z)^(-1)$，它在 $1$ 处的 Dirac 积分对每个 $m >= 1$ 都发散；而 $m = 1$ 时，即使 Dirac 积分有限，边界 Taylor 级数的无条件收敛仍可能失败。
