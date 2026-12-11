== 多线性 Kakeya、抛物面解耦与动理学输运的稳定性

设 $E$ 为有限维实内积空间，$mu$ 为其上平移不变的 Haar 测度。本节先陈述多线性 Kakeya 不等式、抛物面解耦与 Vinogradov 均值定理，再转入动理学方程的输运、色散与稳定性理论，最后讨论双曲守恒律的熵与激波。

对 $d >= 2$，记方向为 $j$、基点为 $a$、斜率为 $v$、横截半径为 $r$ 的轴向 $ell^infinity$-管为
$T_j(a, v, r) = lr(\{ x in bb(R)^d | forall k != j, abs(x_k - a_k - (x_j - a_j) v_k) <= r \})$，
并记轴平行立方体 $Q(b, S) = product_k lr([b_k, b_k + S])$。欧氏管则是直线 $a + bb(R) v$ 的半径 $r$ 邻域。

#theorem[Loomis–Whitney 与多线性 Kakeya 不等式][若 $f_j$ 是 $bb(R)^d$ 上不依赖于第 $j$ 个坐标的函数，则
$ integral_(bb(R)^d) product_(j=1)^d abs(f_j)(x) dif x <= product_(j=1)^d norm(f_j)_(L^(d-1)) $，
且常数 $1$ 是最优的。若欧氏管 $T_1, dots, T_d$ 的方向满足 $abs(op("det")(v_1, dots, v_d)) >= nu$，且各管位于半径 $r S$ 的球内，则对任意 $epsilon > 0$ 有
$ integral_(bb(R)^d) product_(j=1)^d chi_(T_j)(x) dif x <= C_(d, nu, epsilon) S^epsilon product_(j=1)^d abs(T_j)^(1/d) $.]

#proof[轴向情形由 Loomis–Whitney 不等式与对维数的归纳得到。一般情形用 Guth 的尺度归纳：把球分割成小尺度球，对每个小球应用归纳假设，再用横截性控制不同方向的管之间的交叠。损失 $S^epsilon$ 来自归纳中每一步的固定倍增。]

抛物面一侧，把频率立方体 $[-1, 1]^m$ 按尺度 $N$ 切成 $N^m$ 个网格帽，并取每个帽上方厚度 $N^(-2)$ 的竖直邻域。抛物缩放
$(v', v_(m+1)) |-> (rho v', rho chevron.l c, v' chevron.r + rho^2 v_(m+1))$
的行列式为 $rho^(m+2)$，它把粗网格帽精确映到细网格帽，故解耦不等式在缩放下不变。光滑波包、加权格点平均与帽的有界重叠性给出尺度不变的估计。

#theorem[抛物面的 $ell^2(L^p)$ 解耦][设 $m >= 1$，$2 <= p <= 2(m+2)/m$，$N >= 1$。若 Schwartz 函数族 $(f_theta)$ 的傅里叶支集位于尺度 $N$ 的各个网格帽内，则对任意 $epsilon > 0$ 与半径 $N^2$ 的球 $B$，
$ norm(sum_theta f_theta)_(L^p(B)) <= C_(m, epsilon) N^epsilon (sum_theta norm(f_theta)_(L^p(w_B))^2)^(1/2) $，
其中 $w_B$ 为球上的多项式权；结论对任意孔径 $A >= 1$ 同样成立。]

#proof[证明是 Bourgain–Guth 的宽–窄归纳。窄项用板解耦：一维情形由计数得到，更高维经 Householder 旋转化归到低维抛物面；宽项用横截帽上的多线性解耦，并通过格点平均的六步过渡在尺度 $N_k = N^(2^k)$ 上反复平方。最后对维数归纳，并利用抛物缩放的不变性把结论搬到一般尺度与孔径。]

Vinogradov 均值问题计数 $J_(s, k)(N)$，即满足
$sum_i x_i^j = sum_i y_i^j$（$1 <= j <= k$）的 $bb(N)^s times bb(N)^s$ 中的解对数。它等于 $k$ 次 Weyl 指数和在单位立方体上的 $2s$ 次矩。

#theorem[Vinogradov 均值定理][对任意 $s >= 1$、$k >= 1$ 与 $epsilon > 0$，存在常数 $C > 0$ 使
$ J_(s, k)(N) <= C N^epsilon (N^s + N^(2s - k(k+1)/2)) $
对一切 $N >= 1$ 成立。]

#proof[证明把解数表为 $p$-进嵌套有效合同法给出的界，再与矩曲线的 $p$-进解耦对接。对角贡献 $N^s$ 与主弧贡献 $N^(2s - k(k+1)/2)$ 分别给出下界，说明两支都不可省。]

在相空间 $E times V$ 上，给定速度映射 $Phi : V -> E$，自由流为 $Xi_(Phi, t)(x, v) = (x + t Phi(v), v)$，输运拉回为 $(S_(Phi, t) f_0)(x, v) = f_0(x - t Phi(v), v)$。映射 $Xi_(Phi, t)$ 以 $Xi_(Phi, -t)$ 为逆；当 $Phi$ 连续时它是同胚，可测时它是保测双射。因此 $S_(Phi, t)$ 在乘积测度 $mu_E times mu_V$ 上是任意 $p in [0, infinity]$ 的等距算子，并保持非负泛函与值域范数空间上的 Casimir 积分。若 $y |-> f_0(y, v)$ 在 $x - t Phi(v)$ 处有 Fréchet 导数，则 $g(t, x, v) = (S_(Phi, t) f_0)(x, v)$ 满足
$partial_t g + chevron.l Phi(v), nabla_x g chevron.r = 0$。

色散性由速度映射的雅可比控制。

#definition[雅可比色散][设 $Phi : E -> E$ 在可测集 $U$ 上单射且可微。若对一切 $v in U$ 有 $abs(op("det") D Phi(v)) >= kappa$，则称 $Phi$ 在 $U$ 上是 $kappa$-雅可比色散的。]

恒等映射在任意可测集上是 $1$-雅可比色散的。由强单调性
$chevron.l Phi(v_1) - Phi(v_2), v_1 - v_2 chevron.r >= lambda norm(v_1 - v_2)^2$
可推出 $norm(Phi(v_1) - Phi(v_2)) >= lambda norm(v_1 - v_2)$，在开集上并给出导数二次型的强制性。相对论速度映射 $Phi_("rel")(v) = v / sqrt(1 + norm(v)^2)$ 是 $E$ 到开单位球的双射，其导数为
$D Phi_("rel")(v)[w] = w / sqrt(1 + norm(v)^2) - chevron.l v, w chevron.r v / (1 + norm(v)^2)^(3/2)$。
它在闭球 $overline(B)(0, R)$ 上是 $((1 + R^2)^(-3/2))^(op("dim") E)$-雅可比色散的，但在整个 $E$ 上因高动量饱和而不存在一致的 $kappa$；常值速度映射同样不色散。

周期 Vlasov–Poisson 理论在 $bb(T)^d times bb(R)^d$ 上展开。记 $tilde(g)(k, eta)$ 为空间-速度混合 Fourier 变换，并定义带 Gevrey 半径 $lambda$、Sobolev 权 $mu$ 与指数 $nu$ 的 Hilbert 范数。自由流满足
$tilde(S_0(t) g)(k, eta) = tilde(g)(k, eta + t k)$，
故其密度模为 $hat(rho)_0(t, k) = tilde(g)(k, t k)$。结合 $s > d/2$ 时的 Sobolev 嵌入 $H^s(bb(R)^d) arrow.r.hook L^infinity(bb(R)^d)$，即得密度模的拉伸指数衰减，即线性 Landau 阻尼。标准 Maxwell 分布 $cal(M)(v) = (2 pi)^(-d/2) e^(-norm(v)^2/2)$ 在任意维数满足 Penrose 线性稳定条件，裕度为 $1/2$；而 $bb(R)^2$ 上光滑的双流平衡在某非负实增长率处使色散符号为零，故线性不稳定。

现在设 $b$ 为 $W_("loc")^(1,1)$ 速度场，$u$ 为有界弱解，初值为 $u_0$。对 $u$ 作空间磨光后，所得函数关于时间绝对连续，其导数由 $-chevron.l b, nabla_x u_epsilon chevron.r + R_epsilon$ 给出，其中 $R_epsilon$ 是交换子误差。

#theorem[DiPerna–Lions 重整化与稳定性][对每个 $beta in C^1(bb(R))$，$beta compose u$ 是初值 $beta compose u_0$ 的弱解。若 $u_1, u_2$ 是同一速度场下的两个有界弱解，则对 $1 <= p <= infinity$ 与几乎处处的 $t$，
$ norm(u_1(t) - u_2(t))_(L^p) <= C_t norm(u_1(0) - u_2(0))_(L^p) $，
其中 $C_t$ 只依赖于散度 $op("div") b$ 的时间可积上界。]

#proof[磨光后的原函数表示把弱解化为常微分不等式，一维 $L^1$ Grönwall 不等式给出第一步的一致 $L^1$ 界。再取对数截断把大空间区域上的误差送为零，即得无权的 $L^p$ 与 $L^infinity$ 估计。]

最后考虑一维守恒律 $partial_t u + partial_x F(u) = 0$。严格双曲性要求 $"DF"(u)$ 的特征值两两不同，Lax 二分法要求每个特征族真正非线性或线性退化。分布全变差满足差商对偶
$op("TV")(v) = sup_(h > 0) h^(-1) norm(tau_h v - v)_(L^1)$。
对分段 $C^1$ 的激波曲线 $x = gamma(t)$，弱解条件等价于 Rankine–Hugoniot 条件
$F(u_+) - F(u_-) = dot(gamma)(t) (u_+ - u_-)$，
熵不等式则给出
$q(u_+) - q(u_-) <= dot(gamma)(t)(eta(u_+) - eta(u_-))$。
标量情形下，Oleinik 弦条件与 Kružkov 熵条件彼此等价。

#example[Burgers 激波、膨胀激波与稀疏波][对通量 $F(s) = s^2/2$，左状态 $u_- = 1$、右状态 $u_+ = 0$、速度 $sigma = 1/2$ 的压缩激波是弱解并满足 Kružkov 熵条件。左状态 $u_- = 0$、右状态 $u_+ = 1$ 的同速跳跃同样是弱解，却违反熵条件；而连续的稀疏波 $u(t, x) = max(0, min(1, x/t))$ 是熵解。]
