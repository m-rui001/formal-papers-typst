== 对数 Sobolev 不等式与线性二次高斯控制

设 $(Omega, cal(F), P)$ 为概率空间。对几乎处处非负且 $g log g$ 可积的 $g$，记
$ "Ent"_P (g) = integral g log g dif P - (integral g dif P) log (integral g dif P) $.
它对几乎处处相等不变，在常数函数上为零，并关于非负数乘齐次；在乘积空间上满足次可加性
$ "Ent"_(mu times nu) (g) <= integral "Ent"_nu (g(x, dot.op)) dif mu + integral "Ent"_mu (g(dot.op, y)) dif nu $,
有限乘积情形由归纳得到。

#definition[对数 Sobolev 不等式][设 $E$ 为实赋范空间，$mu$ 为其上的概率测度。称 $mu$ 满足常数为 $C$ 的对数 Sobolev 不等式，若对每个光滑且处处为正的函数 $h$，
$ "Ent"_mu (h) <= (C / 2) integral norm(nabla h)^2 / h dif mu $.
所有有效非负常数的下确界称为 $mu$ 的最优对数 Sobolev 常数。]

泛函熵由一个逐点的 Bregman 缺陷控制，由此得到变分刻画与刚性。

#theorem[泛函熵的变分公式][令 $d_t (x) = x log x - x log t - x + t$。对概率测度 $mu$ 与上述 $g$，
$ "Ent"_mu (g) = inf_(t > 0) integral d_t (g) dif mu = integral d_(integral g dif mu) (g) dif mu $.
特别地 $0 <= "Ent"_mu (g)$，且等号成立当且仅当 $g$ 几乎处处等于其期望；当 $integral g dif mu = 1$ 时，$"Ent"_mu (g)$ 正是测度 $g dif mu$ 相对于 $mu$ 的相对熵。]
#proof[由逐点不等式 $d_t (x) >= 0$ 积分并取下确界，其中 $t = integral g dif mu$ 时取等；对偶地，$"Ent"_mu (g)$ 等于 $integral g u dif mu - (integral g dif mu) log integral exp(u) dif mu$ 关于有界可测 $u$ 的上确界。]

#theorem[高斯情形与张量化][设 $E$ 为有限维实内积空间，$gamma$ 为其上的标准高斯测度。则对光滑 $g$，
$ "Ent"_gamma (g^2) <= 2 integral norm(nabla g)^2 dif gamma $，
且常数 $1$ 最优；协方差为 $S$ 的多元高斯测度满足常数 $lambda_"max"(S)$。若可分 Hilbert 空间 $E_i$ 上的概率测度 $mu_i$ 都满足常数 $C$，则其有限 $ell^2$ 乘积测度也满足常数 $C$，且乘积的最优常数等于各因子最优常数的上确界。]
#proof[一维情形由旋转插值下泛函熵的精确耗散恒等式与 Fisher 信息界给出，再由梯度范数的勾股分解作有限维张量化；$g(x) = exp(x / 2)$ 给出取等。]

#theorem[其他模型与扰动][设 $E$ 为有限维实内积空间。若 $U$ 为 $lambda$-强凸势且 $lambda > 0$，则密度正比于 $exp(-U)$ 的 Gibbs 测度满足常数 $1 / lambda$；强凸性只在某个球外成立时，仍有某个有限常数。圆周 $bb(R) / T bb(Z)$ 上的归一化 Haar 概率测度满足
$ "Ent"(u^2) <= 10 T^2 integral (partial u)^2 $，
平坦环面与圆周的乘积上有相应的张量化形式。中心在原点、边长为 $2R$ 的半开立方体上的均匀测度满足常数 $2 R^2 / pi$，与维数无关；完全图 $K_q$（$q >= 3$）上的均匀测度满足最优常数 $(q - 2) / ((q - 1) log (q - 1))$；支撑在半径 $r$ 的闭球内的对数凹概率测度满足常数 $5 r^2$。若 $mu$ 满足常数 $C$ 的对数 Sobolev 不等式且势 $V$ 满足 $a <= V <= b$，则指数倾斜测度满足常数 $exp(b - a) C$。]

对数 Sobolev 不等式蕴含同常数的 Poincaré 不等式；而对标准高斯测度上的偶函数，Poincaré 常数可改进为 $1 / 2$。

#corollary[集中、运输熵与超压缩][若 $mu$ 满足常数 $C$ 的对数 Sobolev 不等式，则每个 $K$-Lipschitz 函数 $f$ 满足
$ integral exp(lambda (f - integral f dif mu)) dif mu <= exp(lambda^2 C K^2 / 2) $
与
$ mu (lr(\{ x | epsilon <= f(x) - integral f dif mu \})) <= exp(- epsilon^2 / (2 C K^2)) $；
对任意概率测度 $nu$ 有 $W_1 (nu, mu)^2 <= 2 C "KL"(nu, mu)$。沿高斯 Ornstein–Uhlenbeck 半群 $P_t$ 有 $norm(P_t f)_(L^q) <= norm(f)_(L^p)$，只要 $exp(2 t) >= (q - 1) / (p - 1)$。高斯情形下前两式的常数都是最优的。]
#proof[前两式由 Herbst 的微分不等式方法得到；运输熵不等式由 $T_1$ 的标准论证推出，超压缩则由 Gross 微分不等式与 Minkowski 张量化得到。]

#theorem[线性二次高斯控制与滤波][考虑离散时间系统 $x_(t+1) = A x_t + B u_t + xi_t$，$y_t = H x_t + omega_t$，过程噪声与观测噪声的协方差为 $Omega_xi$、$Omega_omega$。有限时域二次代价下的最优反馈由 Riccati 递推
$ P_t = Q + A^top P_(t+1) A - A^top P_(t+1) B (R + B^top P_(t+1) B)^(-1) B^top P_(t+1) A $
与增益 $L_t = (R + B^top P_(t+1) B)^(-1) B^top P_(t+1) A$ 给出，且每个 $P_t$ 对称半正定。一步预测误差协方差
$ cal(K)(P) = (A - K H) P (A - K H)^top + Omega_xi + K Omega_omega K^top $
在 Kalman 增益 $K^star = A P H^top (H P H^top + Omega_omega)^(-1)$ 处取得 Loewner 序下的最小值，并且它是唯一的迹极小元。]
#proof[分别由控制代价与预测误差协方差的配方恒等式得到；Loewner 最优性再用观测噪声的正定性与逆矩阵的反单调性。]

当噪声与状态或控制相乘时，控制 Hessian 增广为 $R + B^top Z^x B + sum_i C_i^top (Z^x + Z^e) C_i$，相应的代价与协方差递推仍保持对称半正定，并在乘性噪声消失时退化为通常的 LQR 与 Kalman 递推。时变情形下，一致完全可观测性与噪声协方差的一致有界保证误差协方差一致有界；若放弃观测矩阵的范数界，则有反例。连续时间部分，设 $W^k$ 为一族两两交叉正交的滤波布朗运动，仿射线性方程
$ dif X_t = (A(t) X_t + b_t) dif t + sum_k (C_k (t) X_t + sigma_(k,t)) dif W_t^k $
有整体强解：它由 Picard 迭代构造，迭代在每个紧区间上按运行上确界的 $L^2$ 范数收敛；解在不可区分意义下唯一，并满足 Grönwall 型稳定性界。其二阶矩矩阵 $U(t) = bb(E)[X_t X_t^top]$ 满足 Lyapunov–Itô 方程
$ U'(t) = A(t) U(t) + U(t) A(t)^top + sum_k C_k (t) U(t) C_k (t)^top $。
控制输入取自半直线上可预测过程构成的 $L^2$ 空间，该空间与逐步可测过程空间线性等距同构。
