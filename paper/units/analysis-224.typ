== 球面调和函数与带核函数

设 $sigma$ 为非空有限集，$E$ 为以 $sigma$ 为指标的欧氏空间，$S$ 为其单位球面，$sigma_S$ 为球面的极坐标面积测度，$mu_S$ 为归一化的均匀概率测度。记 $r^2 = sum_(i in sigma) X_i^2$，$Delta$ 为多项式环上的形式拉普拉斯算子。

#definition[球面调和空间与带核函数][若 $d$ 次齐次多项式 $P$ 满足 $Delta P = 0$，则称 $P$ 为调和的；调和的 $d$ 次齐次多项式在 $S$ 上的限制构成 $d$ 次球面调和空间 $cal(Y)_d$。经连续函数到 $L^2(mu_S)$ 的嵌入，$cal(Y)_d$ 等距同构于 $L^2(mu_S)$ 的闭子空间。固定极点 $xi in S$，由 Riesz 表示定理存在唯一的函数 $eta mapsto Z_d(eta, xi)$，$Z_d(dot, xi) in cal(Y)_d$，使对一切 $Y in cal(Y)_d$ 有
$ integral_S Y(eta) Z_d(eta, xi) dif mu_S (eta) = Y(xi) . $
称 $Z_d$ 为 $d$ 次带核函数。]

#theorem[正交性与完备性][不同次数的球面调和空间在 $L^2(mu_S)$ 中两两正交；球面多项式在 $C(S)$ 中按一致收敛稠密，故 $union.big_(d >= 0) cal(Y)_d$ 在 $C(S)$ 中稠密，其在 $L^2(mu_S)$ 中的正交补为零。]

#proof[对次数分别为 $a$、$b$ 的齐次多项式 $P$、$Q$，极坐标—高斯恒等式给出 $integral_E P(x) Q(x) e^(- norm(x)^2) dif x = frac(1, 2) Gamma(frac(abs(sigma) + a + b, 2)) integral_S P Q dif mu_S$；取 $P$、$Q$ 为不同次数的调和多项式即得正交性。稠密性由 Stone–Weierstrass 定理与齐次多项式的调和分解得到。]

#theorem[带核函数的性质][对 $cal(Y)_d$ 的任一 $L^2(mu_S)$-标准正交基 $lr(\{ Y_j \})$，有加法定理
$ Z_d(eta, xi) = sum_j Y_j(eta) Y_j(xi) . $
此外 $Z_d$ 关于两个变量对称，在任意线性等距变换下不变，对角线上取常值 $op("dim") cal(Y)_d$，并满足最佳一致界 $abs(Z_d(eta, xi)) <= op("dim") cal(Y)_d$。零次时 $Z_0$ 为常值函数 $1$，一次时 $Z_1(eta, xi)$ 是内积 $lr(chevron.l eta, xi chevron.r)$ 的常数倍。]

#theorem[Funk–Hecke 公式][设 $n >= 2$，$l in bb(N)$，$K$ 为实函数且 $t mapsto K(t) (1 - t^2)^((n - 2) / 2)$ 在 $lr([ -1, 1 ])$ 上可积。则对任意 $Y in cal(Y)_l$ 与极点 $xi$，
$ integral_(S^n) K(lr(chevron.l xi, eta chevron.r)) Y(eta) dif sigma_S (eta) = lambda_(n, l)(K) Y(xi) , $
其中特征值由
$ lambda_(n, l)(K) = frac(omega_(n - 1), C_l^((n - 1) / 2)(1)) integral_(-1)^1 K(t) C_l^((n - 1) / 2)(t) (1 - t^2)^((n - 2) / 2) dif t $
给出，$C_l^((n - 1) / 2)$ 为 Gegenbauer 多项式，$omega_(n - 1)$ 为球面面积。]

#proof[把球面积分沿极轴化为 $lr([ -1, 1 ])$ 上带权 $(1 - t^2)^((n - 2) / 2)$ 的积分，再对核作 Gegenbauer 展开并使用带核函数的再生性质。]

#example[低维情形][三维球面上 $n$ 次调和多项式空间维数为 $2n + 1$，带核函数为 $Z_n(x, y) = (2n + 1) P_n(lr(chevron.l x, y chevron.r))$，其中 $P_n$ 为 Legendre 多项式；此时 Funk–Hecke 特征值化为 $lambda_n(f) = 2 pi integral_(-1)^1 P_n(t) f(t) dif t$，而弱奇异弦积分 $integral_(S^2) norm(x - y)^(-1) dif sigma_S (y)$ 恰为球面面积 $4 pi$。在平面单位圆上，调和空间维数在零次为 $1$、其余次数为 $2$，带核函数由第一类 Chebyshev 多项式给出，圆周上的 Funk–Hecke 特征值由 $integral_0^pi g(cos theta) T_j(cos theta) dif theta$ 的常数倍给出。]

#theorem[Schoenberg 定理][设 $n >= 2$，$K : S^(n - 1) times S^(n - 1) -> bb(R)$ 联合连续且正交不变。则 $K$ 半正定当且仅当存在非负数列 $lr((a_k))$，使
$ K(x, y) = sum_(k >= 0) a_k P_k^((n))(lr(chevron.l x, y chevron.r)) , $
其中 $P_k^((n))$ 是满足 $P_k^((n))(1) = 1$ 的归一化 Gegenbauer 多项式，级数在 $S^(n - 1) times S^(n - 1)$ 上一致收敛，并且 $sum_k a_k = K(x, x)$。]

#proof[正交不变性先给出单变量表示 $K(x, y) = phi(lr(chevron.l x, y chevron.r))$，其中 $phi$ 在 $lr([ -1, 1 ])$ 上连续；再把 $phi$ 按 Gegenbauer 多项式展开，并用正定核在球面调和分解下的系数刻画证明系数非负。]

#remark[相关的分析工具][本节其余结果概述如下。多指标偏导 $partial^alpha$ 与常系数算子 $P(partial) = sum_alpha P_alpha partial^alpha$ 给出带积分余项的多元 Taylor 公式及余项估计，并在多项式上与代数微分算子一致。Hobson 定理把 $P(partial) norm(x)^p$ 展开为 $P$ 的各阶迭代拉普拉斯的组合，由此得到 $lr((W r^(2m)))(partial)$ 零化 Riesz 核 $norm(x)^(2m - n)$。在平面上，多项式拉普拉斯在任意交换 $bb(Q)$-代数上具有显式组合右逆，它把齐次次数提高 $2$，故该算子满射，并给出 Poisson 方程的显式解。球面反射平均算子是对称子空间上的正交投影，该子空间的维数占比不超过 $(d - 1) / d$，其中 $d$ 为坐标个数。以调和投影定义的球面 Sobolev 空间满足尾估计 $norm(f - Pi_M f) <= (M + 1)^(-r) norm(f)_(H^r)$。此外还有归一化球面 Legendre 多项式的 Bernstein 型衰减不等式、球面上的 $L^p$ 型 Pawelke 不等式、正交群上的 Schur 正交性恒等式，以及同心球面层位势的模态分解。
]
