== 稳健 M 估计的可微性、Stein 恒等式与高维渐近

设 $rho : bb(R) -> bb(R)$ 为凸函数，$G in bb(R)^(n times p)$ 为设计矩阵，$epsilon in bb(R)^n$ 为噪声向量。经验 M 估计的目标函数为
$ L(h) = frac(1, n) sum_(i=1)^n rho lr((epsilon_i - (G h)_i)) $
其岭正则化形式为 $L_mu(h) = L(h) + frac(mu, 2) norm(h)^2$。当 $mu > 0$ 且 $rho$ 可微时，$L_mu$ 有唯一全局极小点 $h_mu(epsilon, G)$，其一阶最优性条件为 $G^top psi(epsilon - G h_mu) = n mu h_mu$，其中 $psi = rho'$ 逐坐标作用；无正则化时右端为零。

#lemma[余强制性][若 $psi$ 单调且为 $L$-Lipschitz，则对任意 $u, v in bb(R)^n$ 有 $norm(psi(u) - psi(v))^2 <= L chevron.l psi(u) - psi(v), u - v chevron.r$，其中 $psi$ 按坐标作用。]

#proof[把一维的 Baillon–Haddad 不等式逐坐标相加即可。]

上述不等式是稳定性的基础：若 $rho'$ 为 $1$-Lipschitz，则 $epsilon mapsto psi(epsilon - G h_mu)$ 是 $1$-Lipschitz 映射；结合极小点的唯一性，还得到 $norm(h_0 - h_mu)^2 <= norm(h_0)^2 - norm(h_mu)^2$，其中 $h_0$ 为无正则化极小点。逐坐标的标量近端算子 $op("prox")_(kappa rho)(x)$ 是 $u mapsto frac((x-u)^2, 2) + kappa rho(u)$ 的唯一极小点，由次梯度条件 $x - op("prox")_(kappa rho)(x) in kappa partial rho(op("prox")_(kappa rho)(x))$ 刻画，并且关于 $x$ 非扩张；当 $rho$ 为 $L$-Lipschitz 时其残差绝对值不超过 $kappa L$。对 $kappa abs(u)$，近端算子即软阈值，其残差为截断函数；单位尺度的 Huber 损失给出处处可微的得分 $psi(x) = min(1, max(-1, x))$，其导数为 $1$-Lipschitz 且满足 $psi(x)^2 + psi'(x) >= 1$（$abs(x) != 1$）。

设 $mu_phi$ 为密度 $x mapsto op("exp")(-phi(x))$（关于 Lebesgue 测度）的概率测度，$mu_phi^(times n)$ 为其乘积测度。当 $phi$ 二阶连续可微且 $phi''$ 有界时，边界项在无穷远处消失，从而成立一阶分部积分公式
$ integral phi'(x) g(x) dif mu_phi(x) = integral g'(x) dif mu_phi(x) $
对有界 $C^1$ 函数与有界 Lipschitz 函数均适用；取 $g = phi'$ 得 Fisher 信息恒等式 $integral (phi')^2 dif mu_phi = integral phi'' dif mu_phi$，并推出得分零均值。逐坐标叠加并再作一次分部积分，得到乘积测度下的二阶 Stein 恒等式：光滑有界向量场的情形给出 $E[(chevron.l z, f(z) chevron.r - op("div") f(z))^2] = E[norm(f(z))^2 + norm(J f(z))_F^2]$，有界 Lipschitz 向量场的情形给出相应的显式 $O(n)$ 矩界。标准高斯矩阵 $G$ 满足算子范数二阶矩界 $E[norm(G)_op^2] <= 1 + 2(n + p)$。

#theorem[M 估计量的几乎处处可微性][设 $mu > 0$，$rho$ 凸且可微，$rho'$ 有界并为 $1$-Lipschitz。则 $(epsilon, G) mapsto h_mu(epsilon, G)$ 在几乎处处的 $(epsilon, G)$ 处 Fréchet 可微；在这些点上，$rho'$ 在每个残差坐标处可微。记 $D = op("diag")(rho''(epsilon - G h_mu))$，$A_mu = (G^top D G + n mu I)^(-1)$，则对 $epsilon$ 的导数为 $A_mu G^top D$，对 $G$ 的第 $(i, j)$ 个元素的方向导数为 $rho'(r_i) A_mu e_j - rho''(r_i) (h_mu)_j A_mu G^top e_i$，其中 $r = epsilon - G h_mu$。]

#proof[残差映射 $epsilon mapsto epsilon - G h_mu$ 有全局 Lipschitz 的左逆，故把 $rho'$ 的不可微点拉回为零测集；Rademacher 定理给出可微性，隐函数定理与链式法则给出显式公式。]

得分残差映射的导数为 $V_mu = D - D G A_mu G^top D$。当 $0 <= d_i <= 1$ 且正则化参数为正时，$V_mu$ 对称半正定，$0 <= op("tr") V_mu <= n$ 且 $norm(V_mu)_op <= 1$；对应的投影型矩阵满足 $op("tr") H_mu >= n - p$，由此得到确定性的迹下界。

#theorem[高斯卡方矩不等式][设 $f : bb(R)^(n times p) -> bb(R)^n$ 局部 Lipschitz，$norm(f) <= 1$，且各偏导平方可积。则成立 $L^2$-梯度形式的高斯卡方矩不等式：对标准高斯矩阵 $G$，$p norm(f(G))^2$ 与 $sum_j (chevron.l f(G), G_(dot, j) chevron.r - partial_j f_j(G))$ 的中心化平方差的期望有显式上界。]

#proof[先用径向截断与磨光把 $f$ 化为有界 $C^2$ 向量场，在该情形下对每个列方向应用二阶 Stein 恒等式并求和，再用控制收敛取极限。]

该不等式对一对局部 Lipschitz 映射还有无尺度的比值形式，光滑情形与局部 Lipschitz 情形分别给出。

现转向比例渐近的非线性 M 估计系统。设 $Z$ 为标准正态变量，$W$ 为与 $Z$ 独立的噪声，分布为 $F$，$gamma in (0, 1)$ 为纵横比。称 $(alpha, kappa)$ 为系统的正解，若 $alpha, kappa > 0$ 且
$ alpha^2 gamma = E[(alpha Z + W - op("prox")_(kappa rho)(alpha Z + W))^2], quad alpha gamma = E[(alpha Z + W - op("prox")_(kappa rho)(alpha Z + W)) rho'(alpha Z + W)] $
（在不可微点以次梯度距离代替）。系统的解由凸凹鞍点势
$ Psi(alpha, beta) = E[M_rho(alpha Z + W; alpha / beta) - rho(W)] - frac(alpha beta gamma, 2) $
的驻点刻画，其中 $M_rho$ 为标量 Moreau 包络；$beta$ 的最优值 $beta^*(alpha) = sup lr(\{ beta > 0 : alpha^2 gamma <= R(alpha, beta) \})$ 存在、唯一、连续且不超过 $1 \/ sqrt(gamma)$，$R$ 为近端残差平方的期望。约化剖面 $g(alpha) = Psi(alpha, beta^*(alpha))$ 在 $(0, infinity)$ 上凸，并在非退化条件下于小 $alpha$ 处取负值。

#theorem[系统的存在唯一性与定位][对任意 $gamma in (0, 1)$，在仅要求 $rho$ 凸、$1$-Lipschitz 且在 $0$ 处唯一取极小的条件下，非线性 M 估计系统存在唯一正解 $(alpha, kappa)$；并且存在只依赖于 $gamma$ 的常数 $c in (0, 1)$，使解被绝对尾分位数给出的显式界定位。对可微、有界得分且噪声无原子的损失，经透视缩放 $rho_lambda(x) = lambda^2 rho(x / lambda)$ 后有 $O(lambda^2 + 1)$ 型的风险界。]

#proof[由 $g$ 的凸性、$beta^*$ 的严格单调性与边界极限，先得到解的存在；凸性中的二次缺陷给出唯一性；定位界由鞍点势的线性下界与分位数强制性推出。]

两个假设均不可去：若 $W = 0$ 几乎必然，则系统无正解；若 $gamma = 1$，即使噪声为非退化高斯，系统也无正解。

#corollary[凸高斯极小极大定理的 M 估计形式][设 $p_n \/ n -> gamma in (0, 1)$，$mu_n -> 0$，$sigma_n -> 0$，设计矩阵与噪声独立，噪声为 $epsilon_i = delta_i + sigma_n z_i$。则岭正则化经验 M 估计量的极小值与极小点按适当尺度收敛到非线性系统唯一正解所给出的量。]

#proof[以中心化经验损失构造凸凹的 Moreau–Gordon 辅助核，用 Sion 极小极大定理给出原始与对偶两侧的界，再对乘积测度应用弱大数定律与高斯比较不等式，最后用系统解的严格全局极小性把两侧夹紧。]

最后考虑压缩感知一侧的受限正交性。称矩阵 $A$ 满足阶 $(s, t)$、常数 $theta >= 0$ 的受限正交性，若对支集不相交的 $s$-稀疏向量 $u$ 与 $t$-稀疏向量 $v$ 有 $abs((chevron.l A u, A v chevron.r)) <= theta norm(u)_2 norm(v)_2$。该性质关于 $(s, t)$ 对称，并对阶数与常数单调；列正交矩阵以常数 $0$ 满足它。若 $A$ 满足阶 $s + t$、常数 $delta$ 的受限等距性质，则它满足同常数的 $(s, t)$ 受限正交性，此即 Candès–Tao 极化。矩阵的 $ell_1$-相干函数 $mu_1(k)$ 定义为对 $i$ 与不含 $i$ 的 $k$ 元集合 $S$ 取 $sum_(j in S) abs((chevron.l A_(dot, i), A_(dot, j) chevron.r))$ 的上确界，它非负，且 $mu_1(0) = 0$。
