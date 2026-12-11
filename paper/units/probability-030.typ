== 离散 Hardy–Poincaré 不等式、Hanson–Wright 集中与重对数律

设 $mu$ 为 $bb(N)$ 上的概率测度，记前向差分 $D f(k) = f(k+1) - f(k)$。只有有限多个跳跃的函数在任意有限测度下都属于下述 Dirichlet 定义域，并在一切 $L^p(mu)$ 中。

#definition[生灭 Dirichlet 型与离散 Hardy 常数][
对 $bb(N)$ 上的有限测度 $mu$，令
$ cal(E)(f, g) = sum_(k=0)^infinity D f(k) D g(k) mu(\{k\}) , $
并以 $cal(H)$ 记满足 $f in L^2(mu)$ 且 $cal(E)(f, f) < infinity$ 的函数所成的定义域。若存在 $C >= 0$，使
$ integral (f(k) - f(0))^2 dif mu(k) <= C cal(E)(f, f) $
对一切 $f in cal(H)$ 成立，则称 $mu$ 满足常数为 $C$ 的离散 Hardy 不等式，其最优常数记为 $hat(C)_H$；以方差代替左端即得生灭 Poincaré 不等式及其最优常数 $hat(C)_P$。再定义离散 Muckenhoupt–Miclo 常数
$ C_mu = sup_(k >= 1) mu(lr(\{ l in bb(N) | l >= k \})) sum_(l=0)^(k-1) mu(\{l\})^(-1) . $
]

#theorem[Miclo 离散 Hardy 刻画][
设 $mu$ 为 $bb(N)$ 上每个原子皆为正的概率测度。则
$ C_mu <= hat(C)_H <= 4 C_mu , $
因而 $mu$ 满足某个有限常数的离散 Hardy 不等式，当且仅当 $C_mu < infinity$。
]
#proof[下界由把 Hardy 不等式作用于尾部截断的阶梯函数并展开尾质量得到；上界则对 $f(k) - f(0)$ 作分部求和，再用 Cauchy–Schwarz 不等式与 $C_mu$ 的定义逐段估计。]

结合比较式 $2 mu(\{0\}) hat(C)_H <= hat(C)_P <= 2 hat(C)_H$，可知离散 Hardy 不等式与生灭 Poincaré 不等式彼此等价。记尾质量 $T_k = mu(lr(\{ l in bb(N) | l >= k \}))$，则 $C_mu$ 有限时相邻尾比满足 $1 + C_mu^(-1) <= T_(k-1) / T_k$，且一阶矩满足 $integral k dif mu(k) <= 1 + C_mu$。参数为 $p$ 的几何分布满足 $C_mu <= (1-p)/p^2$；而原子为 $((k+1)(k+2))^(-1)$ 的重尾测度给出反例：$C_mu = hat(C)_H = infinity$，其一阶矩亦为无穷。

#theorem[Hanson–Wright 不等式][
设 $X_1, dots, X_n$ 为相互独立的 $K$-次高斯随机变量，$A$ 为 $n$ 阶实矩阵，$Q(X) = sum_i sum_j A_(i j) X_i X_j$。则对一切 $t >= 0$，
$ P(abs(Q(X) - bb(E) Q(X)) >= t) <= 2 exp( - c t^2 / (K^2 sum_i sum_j A_(i j)^2 + K norm(A) t) ) , $
其中 $norm(A)$ 为算子范数，$c > 0$ 为普适常数。
]
#proof[把二次型拆成对角部分与非对角部分：对角部分用平方变量的次 gamma 矩母函数界；非对角部分用 Bourgain 的随机指标集选择作解耦，把矩母函数化为乘积空间上的双线性型，再逐坐标求期望。]

高斯坐标与 Rademacher 坐标分别给出更好的常数。若仅假设指数 Orlicz 范数 $norm(Y)_(psi_2) <= b$，则 $Y$ 为 $2 b^2$-次高斯，并由此得到 Lamperski 型的单侧尾界。作为应用，Hutchinson 迹估计 $hat(tau)(omega) = sum_i sum_j A_(i j) X_i(omega) X_j(omega)$ 对独立、中心化且二阶矩为一的探测向量无偏。Rademacher 探测时，对称矩阵的方差恰为 $2 sum_(i != j) A_(i j)^2$；实高斯探测时方差为 $2 sum_i sum_j A_(i j)^2$，取 $m$ 个独立探测的平均使方差降为原来的 $1/m$，并由上述尾界给出以 Frobenius 范数、精度与置信度表示的样本复杂度。复 Hermitian 矩阵的情形化为其实部二次型。

球面平均矩母函数定义为 $Phi(lambda, x) = integral_S exp(lambda lr(chevron.l l, x chevron.r)) dif sigma(l)$，其中 $sigma$ 为单位球面上的均匀概率测度；对半正定矩阵 $M$ 再令 $Phi_M(lambda, x) = Phi(lambda, M^(1/2) x)$。由正交不变性，$Phi(lambda, x)$ 只依赖于 $lambda norm(x)$，故可写成 $d$ 维径向剖面 $phi_d(lambda norm(x))$。其幂级数核 $K_d(q) = sum_k c_(d k) q^k$ 的系数满足 $(2k+2)(2k+d) c_(d, k+1) = c_(d k)$，核本身满足 $4 q K_d''(q) + 2 d K_d'(q) = K_d(q)$，并有高斯上界 $K_d(q) <= exp(q/2)$。

#theorem[球面平均矩母函数的指数下界][
设 $d > 0$，$epsilon in (0, 1)$，$r >= 0$。则
$ (1 - epsilon^2)^(d/2) exp(epsilon r) <= phi_d(r) . $
对指标集非空、$M$ 半正定的情形，相应地有
$ (1 - epsilon^2)^(n/2) exp(epsilon abs(lambda) norm(M^(1/2) x)) <= Phi_M(lambda, x) , $
并且 $Phi_M(lambda, x)^k <= Phi_M(k lambda, x)$。
]
#proof[由矩系数递推导出径向常微分方程，再用比较论证得到指数下界；最后一个不等式是对球面测度逐点应用 Jensen 不等式。]

一维时 $phi_1(r) = cosh r$；$d = 0$ 时上述下界不成立，说明正维数假设必要。结合高斯上界与指数下界，可得随机向量加权范数的次高斯型集中不等式。

#theorem[Hartman–Wintner 重对数律][
设 $(X_i)_(i >= 1)$ 为相互独立同分布的实随机变量，$0 < sigma^2 = "Var"(X_1) < infinity$，$S_n = sum_(i=1)^n (X_i - bb(E) X_1)$。则几乎必然
$ limsup_(n -> infinity) S_n / sqrt(2 sigma^2 n log log n) = 1 , quad liminf_(n -> infinity) S_n / sqrt(2 sigma^2 n log log n) = -1 . $
]
#proof[先由截断与 Kolmogorov 极大不等式得到 $(1+epsilon)$ 的最终上界，再由独立增量与中心极限定理给出 $(1-epsilon)$ 的频繁振荡，两者合并即得。]

借助正交规范基与 Parseval 恒等式，对取值于有限维实内积空间的独立同分布序列可得范数型上界
$ limsup_(n -> infinity) norm(S_n) / sqrt(2 n log log n) <= sqrt(bb(E) norm(X_1 - bb(E) X_1)^2) $
几乎必然成立。Rademacher 无穷乘积给出非退化实例；参数为 $(1, 3/2)$ 的 Pareto 分布则说明去掉有限方差假设后结论失效。

#proposition[四次矩 Paley–Zygmund 窗口下界][
设概率空间上的 $Z$ 满足 $Z in L^4$，$bb(E) Z^2 = v_2 > 0$，$bb(E) Z^4 <= M_4$。则对任意 $theta in (0, 1)$、相对于 $sqrt(v_2)$ 充分小的 $a >= 0$ 以及任意 $b > 0$，事件 $lr(\{ omega | a < abs(Z(omega)) < b \})$ 的概率有只依赖于 $theta$、$v_2$、$M_4$ 的正下界。特别地，独立的单位方差次高斯变量之差满足这样的下界。
]

这是对截断变量应用 Paley–Zygmund 不等式、并用二阶与四阶矩控制截断误差所得；它说明独立次高斯变量之差不会过度集中在零附近。
