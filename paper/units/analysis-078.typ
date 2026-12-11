== 可压缩 Euler 方程的熵结构、基本波与复 Hessian 几何

设 $U = (rho, m, E)$ 为 $bb(R) times bb(R)^d times bb(R)$ 中的守恒状态，$rho$ 为密度，$m$ 为动量，$E$ 为总能量。对多方指数 $gamma > 1$，压强为 $p(U) = (gamma - 1)(E - norm(m)^2/(2 rho))$，声速满足 $c^2 = gamma p/rho$。物理容许状态集 $cal(G)_d = lr(\{ U | rho > 0, E - norm(m)^2/(2 rho) > 0 \})$ 是凸集。

#definition[容许状态的几何刻画][
令 $xi(v) = (norm(v)^2/2, -v, 1)$。则 $U in cal(G)_d$ 当且仅当 $rho > 0$ 且对一切 $v in bb(R)^d$ 都有 $chevron.l U, xi(v) chevron.r > 0$；等价地，以 $rho I_d$ 为首块的镶边对称矩阵正定。
]

以参考状态定义无量纲熵 $s = log(p/p_0) - gamma log(rho/rho_0)$，Tadmor 数学熵为 $eta(U) = - rho s/(gamma - 1)$；它与 $-rho log(p/((gamma - 1) rho^gamma))$ 仅差一个仿射项。改变参考状态只使熵增减一个关于 $rho$ 的线性项。

#theorem[熵对与粘性耗散][
设 $gamma > 1$。数学熵在 $cal(G)_d$ 上严格凸，其梯度 $w(U) = D eta(U)$ 给出熵变量。取熵通量 $f_(eta, j) = eta u_j$，则 $D f_(eta, j)(U) = chevron.l w(U), D F_j(U) chevron.r$，且 $chevron.l w(U), F_j(U) chevron.r - f_(eta, j)(U) = m_j$。对牛顿应力与 Fourier 热流，粘性熵产生恒非负，相应的扩散矩阵对称半正定。
]
#proof[严格凸性由 Hessian 的正定性给出；相容性与势恒等式由 $p$ 的表达式逐项求导得到。粘性部分中应力与熵变量的收缩相消，只余应力与速度梯度的收缩及热流项，二者分别非负。]

#proposition[双曲性与 Rusanov 不变域][
若 $gamma > 1$ 且 $U in cal(G)_d$，则第 $j$ 个方向通量的 Jacobi 矩阵可实对角化，特征值为 $u_j - c, u_j, dots, u_j + c$，特征多项式的实根也恰为这三个速度。若左右状态均容许且波速 $c_R$ 不小于两者的 $|u_j| + c$，则 Rusanov 中间状态仍属于 $cal(G)_d$。
]
#proof[显式构造左右特征向量矩阵并验证相似对角化；不变域由波移状态的能量恒等式与配方法得到。]

在径向对称下，标量场 $x |-> f(norm(x))$ 与向量场 $x |-> u(norm(x)) omega(x)$（$omega(x) = norm(x)^(-1) x$）的导数可以显式写出，向量场的散度为 $u'(r) + (d - 1) u(r)/r$。当 $gamma != 0, 1$ 且 $rho, c != 0$ 时，以声速表述的径向非守恒方程组等价于质量、动量、能量三个守恒型径向方程。特征线上的密度幂律 $mu(t) = |t/t_0|^alpha$ 是方程 $mu'(t) = (alpha/t) mu(t)$ 在 $(-infinity, 0)$ 上满足 $mu(t_0) = 1$ 的唯一解，$alpha < 0$ 时在 $t -> 0^-$ 处发散。

自相似约化状态由 Rankine–Hugoniot 关系连接：$1 + V_1 = ((gamma - 1)(1 + V_0)^2 + 2 C_0^2)/((gamma + 1)(1 + V_0))$，$C_1^2 = C_0^2 + (gamma - 1)/2 ((1 + V_0)^2 - (1 + V_1)^2)$。从静止前状态 $(0, 0)$ 出发得到 Guderley 波后状态 $V_1 = -2/(gamma + 1)$、$C_1 = sqrt(2 gamma (gamma - 1))/(gamma + 1)$，它满足 1-激波的 Lax 熵条件。节点处线性化的特征斜率与特征指数由 Wronskian 与判别式表示，并满足主指数占优与斜率的严格排序。

等熵情形 $p = C rho^gamma$ 的机械总能 $Phi(rho, m) = norm(m)^2/(2 rho) + C rho^gamma/(gamma - 1)$ 在 $rho > 0$ 上严格凸；在真空边界处它沿射线退化，而保守变量下 $rho -> 0^+$ 时动能项发散。相应的 Dafermos 相对熵给出弱解的稳定性。

#corollary[相对熵与弱强唯一性][
设 $C > 0$，$gamma > 1$。若积分相对熵在 $[0, T]$ 上连续并满足积分形式的 Dafermos 相对熵不等式，则有 Grönwall 型稳定性估计；特别地，若两个解具有相同初值，则它们几乎处处相等。
]

一维正压守恒律中，1-波与 3-波的激波曲线由 Hugoniot 因子给出，稀疏波由积分 $integral_(rho_1)^(rho_2) sqrt(P'(s))/s dif s$ 给出。当 $rho P''(rho) + 2 P'(rho) > 0$ 时比容压强函数严格凸，于是激波满足严格的 Lax 熵不等式，且左右波曲线恰交于唯一的正密度。

#definition[S 形分数流][
归一化区间 $[0, 1]$ 上的分数流 $f$ 称为 S 形的，如果 $f(0) = 0$、$f(1) = 1$，$f$ 在 $(0, 1)$ 上二阶可微，且存在唯一的拐点 $s^*$，使 $f$ 在 $[0, s^*]$ 上严格凸、在 $[s^*, 1]$ 上严格凹。
]

S 形分数流严格递增且 $f'(s^*) > 1$，因而存在唯一的内部不动点与唯一的左单位斜率点。弦切方程 $f'(s) = (f(s) - Lambda)/(s - Lambda)$ 在 $Lambda < 0$ 或 $Lambda > 1$ 时于 $(0, 1)$ 内恰有两个解，分居 $s^*$ 两侧；在端点 $Lambda = 0$ 时只有唯一的 Welge 点 $s_2 f'(s_2) = f(s_2)$ 位于 $(s^*, 1)$，在 $Lambda = 1$ 时只有唯一解位于 $(0, s^*)$。对称三次流 $f(s) = 3 s^2 - 2 s^3$ 以 $s^* = 1/2$ 为拐点，二次 Brooks–Corey 流在两相黏度为正时也是 S 形的。

在测度值解方面，支撑半径一致有界的 Young 测度序列在开集上弱星序列预紧，Tartar 判据把一致有界函数列的 Young 测度极限刻画为满足相应条件的测度值函数。自相似剖面族若在塌缩区间上集中质量而在其外趋于两态阶梯函数，则按分布收敛到带 Dirac 权的阶梯函数，其带真空隙的变体与提升到时空区域的情形同样成立。跳跃连续通量的不连续点集可数，并可由连续单调的 1-Lipschitz 参数化补全其图像。平面上的定量 div–curl 不等式则给出 $L^(p')$ 与 $W^(-1, p)$ 之间的定量控制。

最后考虑复几何。设 $S_k(A)$ 为复矩阵特征多项式系数的实部给出的第 $k$ 个基本对称不变量；对 Hermite 矩阵，它是特征值的第 $k$ 个基本对称多项式。记 $cal(L)(phi, z)$ 为实函数 $phi$ 在 $z$ 处的 Levi 矩阵。

#theorem[Gårding 锥与实复 Hessian 比较][
闭 Gårding 锥由满足 $S_j(A) >= 0$（$1 <= j <= m$）的 Hermite 矩阵组成。若 $A$ 属于该锥而 $B$ 半正定，则 $A + B$ 也属于该锥，且 $S_j(A) <= S_j(A + B)$。在 Hermite 半正定锥上 $A |-> (op("det") A)^(1/n)$ 是凹函数，Minkowski 行列式不等式成立。若 $phi$ 在 $z$ 附近为 $C^2$ 凸函数，$H$ 为其实 Hessian 矩阵，则 $op("det") H <= (2^n S_n(cal(L)(phi, z)))^2$。
]
#proof[单调性由 $S_j$ 的特征值表示推出；Minkowski 不等式由凹性沿 $t |-> A + t B$ 积分得到。实复比较先对实对称矩阵验证分块行列式恒等式，再取特殊化。]

此外，一阶复 Hessian 算子等于实 Euclid Laplace 算子的四分之一；Hermite 正定矩阵属于开 Gårding 锥，正实数倍与酉共轭都保持闭锥。
