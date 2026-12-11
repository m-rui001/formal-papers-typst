== 随机测度的淡收敛与几类典型过程

设 $X$ 为拓扑可测空间。局部有限测度是指在每个紧集上取有限值的测度，其全体记作 $cal(M)(X)$，点 $x$ 处的 Dirac 测度 $delta_x$ 是其中的元素。

#definition[淡拓扑][
$cal(M)(X)$ 上的淡拓扑是使所有映射 $mu mapsto integral_X f dif mu$（$f$ 取遍 $X$ 上紧支连续实值函数）都连续的最弱拓扑。因此 $mu_n$ 淡收敛于 $mu$ 当且仅当对每个紧支连续函数 $f$ 有 $integral f dif mu_n -> integral f dif mu$。
]

若 $X$ 是局部紧、第二可数、Hausdorff 的 Borel 空间，则淡拓扑可度量且第二可数，其 Borel $sigma$-代数与沿自然嵌入拉回的 Giry $sigma$-代数一致，因而随机测度的可测性可以用其底测度来刻画。固定紧支连续函数时，Laplace 型泛函 $mu mapsto op("exp")(- integral f dif mu)$ 淡连续。

#theorem[Laplace 泛函收敛定理][
设 $X$ 为局部紧、第二可数、Hausdorff 的 Borel 空间，$xi_n$ 与 $xi$ 为取值于 $cal(M)(X)$ 的随机测度。若对每个非负紧支连续函数 $f$ 都有
$ bb(E) op("exp")(- integral f dif xi_n) -> bb(E) op("exp")(- integral f dif xi) $，
则 $xi_n$ 的分布依淡拓扑弱收敛于 $xi$ 的分布。
]

#proof[取可数稠密的检验函数族，把 Laplace 泛函的收敛由稠密族推广到全部非负紧支连续函数，再利用 Laplace 泛函对分布的唯一性。]

相对紧性由紧穷竭给出：若 $(K_m)$ 是 $X$ 的紧穷竭，则集合 $lr(\{ mu | forall m, mu(K_m) <= M_m \})$ 的淡闭包紧；若非负的 $chi_m in C_c(X, bb(R))$ 在 $K_m$ 上恒为 $1$，则 $lr(\{ mu | forall m, integral chi_m dif mu <= B_m \})$ 本身淡紧。取整数值的局部有限测度构成淡闭子集，故局部有限计数测度的空间是 Polish 空间，并继承上述紧性、唯一性与收敛定理；平移、限制以及沿同胚的推前都保持其结构。

#definition[完全随机测度][
概率空间 $(Omega, P)$ 上的随机测度 $xi$ 称为完全随机的，若对任意两两不交的可测集族 $(A_i)$，随机变量族 $(xi(A_i))$ 相互独立。
]

这一条件等价于限制独立性，也等价于 Laplace 泛函在两两不交可测集上分解为乘积。完全随机性在可测推前、可测密度加权与可数独立叠加下保持。给定漂移测度 $mu_0$ 与 $X times bb(R)_(>=0)$ 上的 Poisson 强度 $nu$，由跳积分构造的测度
$ mu_0 + integral_(X times bb(R)_(>=0)) u delta_(x,u) dif N $
是完全随机测度，其 Laplace 泛函由 Lévy–Khintchine 公式给出。

#theorem[Gamma 过程的 Laplace 泛函][
设 $alpha, beta : X -> bb(R)$ 可测且处处为正，$mu$ 为 $sigma$-有限测度。强度为 $alpha(x) s^(-1) op("exp")(-beta(x) s) dif mu(x) dif s$ 的 Gamma 过程 $Phi$ 的 Laplace 泛函为
$ bb(E) op("exp")(- integral f dif Phi) = op("exp")(- integral_X integral_0^infinity (1 - op("exp")(- s f(x))) alpha(x) s^(-1) op("exp")(-beta(x) s) dif s dif mu(x)) $，
其均值测度为 $(alpha/beta) mu$；在常速率情形下，它在可测集 $A$ 上的取值服从 Gamma 分布。
]

#proof[对 $x$ 积分并应用 Frullani 恒等式 $integral_0^infinity (1 - op("exp")(-t s)) s^(-1) op("exp")(-beta s) dif s = op("log")(1 + t/beta)$，完全随机性则来自 Poisson 随机测度的跳积分构造。]

把 Lévy 密度换成 $c(x) u^(-1) (1-u)^(c(x)-1)$（$0 < u < 1$）便得到 beta 过程，在固定原子处再乘以 beta 分布的权重；负二项过程对应于 $r s^(-1) op("exp")(-s)$ 型强度与负二项原子权重。两者均由 Laplace 泛函唯一确定，且都是完全随机测度。

若强度本身随机，则得到有向 Cox 过程：在给定随机强度 $Lambda$ 的条件下，$N$ 是强度为 $Lambda$ 的 Poisson 随机测度。其无条件 Laplace 泛函为 $bb(E) op("exp")(- integral (1 - op("exp")(-f)) dif Lambda)$，空集概率为 $bb(E) op("exp")(-Lambda(A))$；当 $Lambda(A)$ 平方可积时，$"Var"(N(A)) = bb(E)[N(A)]$ 成立当且仅当 $Lambda(A)$ 几乎必然为常数。由参数随机元导向的 Poisson 过程是同一框架的推广，对联合可测检验函数与随机集合的空集概率公式同样成立。

#theorem[Dirichlet 过程的折棒表示][
设 $alpha$ 为有限非零测度，$(V_n)$ 相互独立且各自服从参数为 $1$ 与 $alpha(X)$ 的 Beta 分布，$(theta_n)$ 相互独立同分布于 $alpha(X)^(-1) alpha$，且两族独立。则
$ D = sum_(n >= 0) V_n product_(j < n) (1 - V_j) delta_(theta_n) $
是以 $alpha$ 为基测度的 Dirichlet 过程。
]

#proof[折棒权重的前 $N$ 项之和为 $1 - product_(j < N)(1 - V_j)$，独立的 Beta 比例使其几乎必然趋于 $0$，故总质量为 $1$；再由 Gamma–Beta–Dirichlet 折棒加法律归纳得到有限维 Dirichlet 分布。]

Dirichlet 过程在可测集 $B$ 上的取值服从 Beta 分布，均值测度为 $alpha(X)^(-1) alpha$，Campbell 公式给出积分与均值的交换；互补集上的两个取值并不独立，故非退化的 Dirichlet 过程不是完全随机测度。

#theorem[简单点过程的淡收敛判据][
设 $xi_n$ 为 $bb(R)^d$ 上几乎必然在半开盒上取整数值的随机局部有限测度，$Lambda$ 为弥散的局部有限测度。若在每个半开盒上 $bb(E)[xi_n(B)] -> Lambda(B)$，且在有限个半开盒的并上空集概率趋于 $op("exp")(-Lambda(B))$，则 $xi_n$ 依分布淡收敛于强度为 $Lambda$ 的 Poisson 随机测度。
]

#proof[用二进网格把紧支检验函数的积分逼近为有限个盒上的分段常数积分，由容斥原理把空集指示的乘积展开为联合下降阶乘矩，再用网格上的 Laplace 误差估计与 Laplace 泛函收敛定理。]
