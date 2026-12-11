== 二元 copula：测度、逼近与不对称性

记 $I = lr([0, 1])$。#definition[二元 copula][函数 $C : I times I -> bb(R)$ 称为二元 copula，若 $C(u, 0) = C(0, v) = 0$，$C(u, 1) = u$，$C(1, v) = v$，且对任意 $a_1 <= a_2$、$b_1 <= b_2$ 有矩形体积
$ V_C lr([a_1, a_2] times [b_1, b_2]) = C(a_2, b_2) - C(a_2, b_1) - C(a_1, b_2) + C(a_1, b_1) >= 0. $]

二增性的验证可归结为局部条件。#theorem[二增性的判据][设 $C$ 在 $I^2$ 上联合连续。若对每个 $0 < epsilon < 1/2$，$V_C$ 在内部方块 $lr([epsilon, 1 - epsilon])^2$ 的每个子矩形上非负，则 $V_C$ 在 $I^2$ 上处处非负。矩形体积对有限网格具有可加性，故只需在边长小于 $delta$ 的子矩形上验证。若 $C$ 光滑且混合偏导 $frac(partial^2 C, partial a partial b) >= 0$，或更一般地 $a |-> C(a, b)$ 连续且 $partial_a C(a, b_1) <= partial_a C(a, b_2)$，则相应的二增性成立。]

每个 copula 带有规范概率测度。设 $lambda_I$ 为 $I$ 上的均匀概率测度，$K(u, dot)$ 是 $C$ 的正则条件分布核，即 $K(u, dot)$ 为 $I$ 上的分布函数、$u |-> K(u, v)$ 可测且 $integral_0^u K(x, v) dif x = C(u, v)$，令 $Q_u$ 为其广义逆。#theorem[规范测度][映射 $(u, t) |-> (u, Q_u(t))$ 把 $lambda_I times lambda_I$ 推前为 $bb(R)^2$ 上的概率测度 $mu_C$；其二元分布函数处处等于 $C$，其两个边缘均为 $lambda_I$，且 $C |-> mu_C$ 是单射。反之，分布函数等于 $C$ 的概率测度必为 $mu_C$。独立 copula 的规范测度是乘积测度，上 Fréchet 界 $M$ 的规范测度是对角映射的推前。]

对 $I$ 的有限分拆 $0 = u_0 <= u_1 <= dots <= u_n = 1$、置换 $pi in S_n$ 及定向 $omega_i in plus.minus 1$，$M$-洗牌是把正方形按水平分拆切成 $n$ 条、依 $pi$ 重排竖条并按 $omega$ 定向所得的 copula。在网格顶点处其值为满足 $i < p$ 且 $pi i < q$ 的各条长度之和，与定向无关；第 $(p, q)$ 个网格矩形上的体积当 $pi p = q$ 时等于该条长度，否则为 $0$。恒等置换与全正定向给出 $M$，反序置换与全负定向给出下界 $W$。洗牌类对转置、生存变换与两个反射封闭，相应操作只改变分拆、置换与定向。

双随机矩阵给出另一类显式 copula。若 $m times m$ 矩阵 $A$ 非负且各行各列之和为 $1 slash m$，则 $cal(C)_A (u, v) = sum_(i j) A_(i j) ell_(m, i)(u) ell_(m, j)(v)$ 是 copula，其中 $ell_(m, i)(u)$ 为第 $i$ 个网格单元被覆盖的比例。#theorem[棋盘逼近][对任意 copula $C$ 与 $m >= 1$，由 $C$ 在 $m$ 等分网格上的矩形体积构成的矩阵给出 copula $B_m (C)$，它在全部 $(m + 1)^2$ 个网格顶点上与 $C$ 相等，且对一切 $u, v in I$ 有 $abs(B_m (C)(u, v) - C(u, v)) <= 2 slash m$。因此 $B_m (C)$ 一致收敛于 $C$。]

高斯 copula 是另一个显式族：$rho in (-1, 1)$ 时由二元标准正态分布经 Sklar 定理得到，其密度满足 Sklar 分解式，$rho = 0$ 时退化为独立 copula，且参数由 copula 唯一确定。copula 上有八阶二面体群的作用，由两个反射、转置与生存变换生成，其中每个作用都是上确界范数等距，而 copula 全体在该范数下紧。

记 $hat(C)$ 为生存 copula。#theorem[不对称度量的极值][令 $mu_T (C) = sup_(u, v) abs(C(u, v) - C(v, u))$，$mu_R (C) = sup_(u, v) abs(C(u, v) - hat(C)(u, v))$。则对每个 $u, v in I$，
$ sup_C abs(C(u, v) - C(v, u)) = min(u, v, 1 - u, 1 - v, abs(u - v)), $
$ sup_C abs(C(u, v) - hat(C)(u, v)) = min(u, v, 1 - u, 1 - v, max(abs(u - v), abs(u + v - 1))). $
两者都是关于一致范数的 $2$-Lipschitz 泛函，其值域恰为 $lr([0, 1/3])$，且上界由序数和 $C_(1/3)$ 及其反射取到。]

对角截面 $delta_C (u) = C(u, u)$ 满足 $delta(0) = 0$、$delta(1) = 1$、$delta(u) <= u$、单调且 $delta(u_2) - delta(u_1) <= 2 (u_2 - u_1)$；反之满足这些条件的函数都是某个对称 copula 的对角线，$K_delta (u, v) = min(min(u, v), (delta(u) + delta(v)) / 2)$ 即为一例。尾依赖系数由 $C(u, u) / u$ 在 $0$ 处的极限定义：Clayton copula 的下尾依赖系数为 $2^(-1 slash theta)$，其生存 copula 则上尾依赖而下尾独立。序自同构 $psi$ 给出 $I$ 上的伪乘积 $a dot.o_psi b = psi(psi^(-1)(a) psi^(-1)(b))$ 与扭曲 $C_psi (u, v) = psi(C(psi^(-1)(u), psi^(-1)(v)))$，后者在二增时为 copula；幂律型与指数型的 $psi$ 分别决定尾依赖系数的幂律变换与湮灭。平面测度的 Kendall 分布函数在边缘无原子时只依赖于其 Sklar copula，并可由积分恢复 Kendall 的 $tau$。

对边缘任意的二元概率测度，Rüschendorf 的分布变换 $x, theta |-> pi((-infinity, x)) + theta pi(lr(\{x\}))$ 关于 $(x, theta)$ 可测且在 $pi times lambda_I$ 下均匀，由此得到一般 Sklar 定理：任何二元 Borel 概率测度都有 copula 表示，且这样的 copula 在边缘分布值域的闭包乘积上唯一；边缘无原子时即通常的 Sklar copula，而离散情形确有多个 copula。在 $bb(R)^2$ 上取欧氏二次 Wasserstein 距离，则其平方等于所有耦合的二次输运代价的下确界且可取到；反射与转置是等距，$M$ 与 $W$ 之间的平方距离为 $1/3$。边缘无原子的两个随机变量同单调当且仅当其 Sklar copula 为 $M$，反单调当且仅当为 $W$。

#theorem[Markov 乘积与 Fuglede 恒等式][定义 $(C * D)(u, v) = integral_0^1 partial_2 C(u, t) partial_1 D(t, v) dif t$。则 $M$ 是单位元、独立 copula 是零元，$W$ 的作用为反射，且 $(C * D)^top = D^top * C^top$。变换 $Psi(C) = C^top * C$ 总是对称 copula，满足 $u^2 <= Psi(C)(u, u)$，而 Fuglede 恒等式断言 Chatterjee 型的回归依赖系数等于 $Psi(C)$ 的 Spearman 脚规则。]
