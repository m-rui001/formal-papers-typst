== 一点紧化、环形耗尽与贴现 Feynman–Kac 势

设 $E$ 为局部紧、Hausdorff、第二可数的拓扑空间，记 $E^* = E union lr(\{ infinity \})$ 为其一点紧化。借助紧耗尽列可以证明 $E^*$ 是 Polish 空间，其 Borel 集构成标准 Borel 结构，因而在其上可以直接使用可分度量空间上的测度论与泛函分析工具。下面的构造给出把 $E$ 上的分析搬到 $E^*$ 上的标准方式。

#definition[紧支集函数的延拓与截断][
对 $f in C_c(E, bb(R))$，令
$ overline(f)(x) = cases(f(x) & "若" x in E, 0 & "若" x = infinity). $
则 $overline(f)$ 是 $E^*$ 上的连续函数，并在无穷远点取零。此外，映射
$ x |-> min(max(f(x), 0), 1) $
仍属于 $C_c(E, bb(R))$。
]
#proof[延拓的连续性归结为 $f$ 在紧支集之外恒为零，即 $f$ 沿补紧集趋于零；截断后的函数连续，其支集包含在原支集中。]

这两个构造彼此相容，并给出所需的唯一性：有限 Borel 测度由它在紧支集函数上诱导的 Laplace 变换唯一确定。

设 $V : bb(R) -> bb(R)$ 为正的非减体积函数，$a > 0$。第 $n$ 个二进时间步定义为
$ Delta t_n = frac((a 2^n)^2, op("max")(op("log") V(a 2^n), 1)). $
这一族时间步把半径的二进增长与体积的对数增长匹配起来，是环形耗尽构造的核心。

#theorem[环形耗尽与 Caccioppoli 估计][
设 $V$ 为正的非减体积函数。则由上述二进时间步得到 $E$ 的一个环形耗尽；在每个环上成立的椭圆 Caccioppoli 能量估计给出相应的 Green 函数与截断估计，而由这些估计导出的鞅不等式保证过程在有限时间内不爆破。
]
#proof[在每个环上对截断的 Green 函数作能量估计，用二进半径控制时间步长与能量项，再对所得上鞅应用极大值不等式。]

现在转向路径空间上的贴现势。设 $S$ 为拓扑 Borel 空间，$Omega = C(bb(R)_(>=0), S)$ 赋予连续路径的拓扑。路径平移 $theta_t omega (s) = omega(t+s)$ 构成实时间半流：$theta_(s+t) = theta_t compose theta_s$（$s,t >= 0$），且 $(t, omega) |-> theta_t omega$ 联合连续、联合 Borel 可测。设 $P = (P_x)_(x in S)$ 为 $Omega$ 上的一族 Markov 路径律，由时刻 $t$ 的坐标映射诱导转移核 $P_t$。给定初始测度 $m$，令
$ bb(P)_m = integral_S P_x dif m(x); $
当 $m$ 为概率测度时 $bb(P)_m$ 是概率测度，若 $m$ 对每个 $P_t$ 不变，则每个 $theta_t$ 保持 $bb(P)_m$。

#definition[贴现 Feynman–Kac 势与预解式][
设 $K, q : S -> bb(R)$。对 $0 <= t <= T$ 令
$ I_(K,q)(t,T)(omega) = integral_t^T q(omega_s) "exp"lr((- integral_t^s K(omega_tau) dif tau)) dif s, $
并定义无限时域势与状态空间预解式
$ U_(K,q)(omega) = integral_0^infinity q(omega_u) "exp"lr((- integral_0^u K(omega_tau) dif tau)) dif u, quad R_K q(x) = integral_Omega U_(K,q)(omega) dif P_x(omega). $
]

若 $0 < M <= K$ 且 $abs(q) <= L$，则有一致界 $abs(U_(K,q)(omega)) <= L / M$ 与 $abs(R_K q(x)) <= L / M$；$U_(K,q)$ 在 $Omega$ 上 Borel 可测，$R_K q$ 在 $S$ 上 Borel 可测，并且
$ integral_Omega U_(K,q)(omega) dif bb(P)_m(omega) = integral_S R_K q(x) dif m(x). $
平移分解给出截断估计
$ abs(U_(K,q)(theta_t omega) - I_(K,q)(t,T)(omega)) <= frac(L, M) "exp"(-M (T - t)), $
从而时间平均
$ A_T(omega) = frac(1, T) integral_0^T I_(K,q)(t,T)(omega) dif t $
与 $U_(K,q)$ 沿半流的 Birkhoff 平均之差不超过 $frac(L (1 - "exp"(-M T)), M^2 T)$。

#theorem[遍历 Feynman–Kac 时间平均][
设 $m$ 为概率测度，$bb(P)_m$ 对平移半流不变且遍历，并设 $0 < M <= K$、$abs(q) <= L$。则对 $bb(P)_m$ 几乎处处的路径 $omega$，
$ lim_(T -> infinity) A_T(omega) = integral_S R_K q(x) dif m(x). $
]
#proof[由截断估计，$A_T$ 与 $U_(K,q)$ 的 Birkhoff 平均之差趋于零；对 $U_(K,q)$ 应用遍历定理，再用上面的积分换位公式。]

特别地，若 $K$ 为常数 $K_0 > 0$ 且 $m$ 不变，则 $integral_S R_(K_0) q(x) dif m(x) = integral_S frac(q(x), K_0) dif m(x)$。若 $K$ 连续、$0 < M <= K$ 且 $q = c K$，则对每条路径有 $I_(K,q)(t,T)(omega) = c (1 - "exp"(- integral_t^T K(omega_tau) dif tau))$，从而 $U_(K,q)(omega) = c$、$R_K q(x) = c$，且 $A_T(omega) -> c$。

#theorem[严格指数凸性间隙][
设 $K : S -> bb(R)$ 连续，$0 < M <= K <= B$，$c > 0$，$m$ 为对每个 $P_t$ 不变的概率测度。若在正 $bb(P)_m$ 测度的路径集上 $K$ 沿轨道非常数，则由指数凸性得到的相应平均值不等式严格成立。
]
#proof[关键是二次下界：当 $B_0 <= z$、$B_0 <= w$ 时，
$ "exp" z - "exp" w - "exp" w (z - w) >= frac(1, 2) "exp"(B_0) (z - w)^2. $
把它代入路径积分中的指数因子，非退化性保证余项在正测度的路径集上严格为正，积分后即得严格间隙。]

#example[遍历性不可省][
在 $bb(R)$ 上取 $m_2 = frac(1, 2) delta_0 + frac(1, 2) delta_1$。相应的平稳路径测度不是遍历的，上述时间平均极限一般不再成立，说明遍历性假设是本质的。另一方面，对常值路径律，任意测度对所有 $P_t$ 都不变。
]
