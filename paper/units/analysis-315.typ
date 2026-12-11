== 一维 Neumann 抛物方程与区间 Laplace 算子

设 $0 < L$，记 $I = [0, L]$。区间上的 Neumann 问题可由实直线上的偶周期延拓统一处理。

#definition[折叠、热半群与预解式][
设 $0 < L$。折叠映射 $p_L (x) = inf_(k in bb(Z)) abs(x - 2 L k)$ 把 $bb(R)$ 映到 $I$ 并逐点固定 $I$；对区间函数 $u_0$ 令 $tilde(u)_0 (x) = u_0 (p_L (x))$。取扩散系数 $d > 0$，齐次 Neumann 热半群定义为
$ S(t) u_0 (x) = integral_(-infinity)^infinity G_(d t) (x - y) tilde(u)_0 (y) dif y $，
其中 $G_tau$ 为一维高斯核。又设
$ K_L (x, s) = frac(cosh(min(x, s)) cosh(L - max(x, s)), sinh L) $，
并令 $R_L g (x) = integral_0^L K_L (x, s) g(s) dif s$。
]

#lemma[余弦 Parseval 恒等式与高阶模不等式][
设 $0 < L$。对 $h in L^2(I)$，记 $c_n = integral_0^L h(x) cos(n pi x / L) dif x$。则
$ sum_(n in bb(Z)) L^(-1) c_n^2 = integral_0^L h(x)^2 dif x $。
若 $v in C^2(I)$ 与前 $N+1$ 个余弦模 $cos(j pi x / L)$（$0 <= j <= N$）正交，则
$ integral_0^L v(x)^2 dif x <= (L / ((N+1) pi))^2 integral_0^L (v'(x))^2 dif x $。
]

#proof[把函数作偶延拓并在 $bb(R)$ 上展开为 $2L$-周期的 Fourier 级数，对函数本身及其导数分别应用 Parseval 恒等式；正交性消去低阶模后，剩下的最低频率为 $(N+1) pi / L$。]

折叠延拓保持连续性与取值范围，高斯势保持偶性、周期性并满足半群律。因此 $S(t)$ 在 $I times [0, infinity)$ 上连续、保持区间 $[m, M]$、满足 $S(t) S(s) = S(t+s)$，且当 $t > 0$ 时空间光滑，逐点满足 $partial_t u - d partial_(x x) u = 0$ 及两端处的 $partial_x u = 0$。预解式方面，$R_L g$ 属于 $C^2(I)$，满足 $-u'' + u = g$ 与 $u'(0) = u'(L) = 0$，相应的边值问题解唯一。$R_L$ 可延拓为 $C(I)$ 上范数恰为 $1$ 的连续线性算子，其像集相对紧，并且 $R_L cos(j pi x / L) = frac(1, 1 + (j pi / L)^2) cos(j pi x / L)$；去掉前 $N+1$ 个余弦模后，算子范数不超过 $L^2 / ((N+1) pi)$。

#theorem[一维 Neumann 抛物比较原理][
设 $a < b$，$alpha > 0$。设 $u, v$ 在 $[a, b] times [t_0, T]$ 上连续、在内部关于 $x$ 可微，并满足
$ u_t - alpha u_(x x) <= g(x, t, u) $，$ g(x, t, v) <= v_t - alpha v_(x x) $，
其中 $g(x, t, dot)$ 在所涉值域上单侧 Lipschitz。再设 $u(., t_0) <= v(., t_0)$，且边界上 $u_x (a, t) >= 0$，$u_x (b, t) <= 0$，$v_x (a, t) <= 0$，$v_x (b, t) >= 0$。则 $u <= v$ 处处成立。
]

#proof[在 $w = u - v$ 的正部上考察 $w_t - alpha w_(x x)$，由单侧 Lipschitz 条件与初边值符号得弱极大值原理；严格正性由对内部极大点的局部障碍函数论证得到。]

椭圆情形有对应的结论：若 $z >= 0$、$z'' - c z <= 0$（$0 <= c <= M$）并满足内向 Neumann 条件，则 $z$ 或恒为零或处处严格为正；抛物情形中，非负上解若在初始时刻不恒为零，则在 $t > t_0$ 时处处严格为正，常数上、下障碍则给出不变区间。边界条件不可去：$w(x, t) = x^2 + 2 t - 1$ 在 $[-1, 1]$ 上满足热方程且初值非正，却可取正值。

#theorem[区间 Laplace 算子的自伴性与谱分解][
设 $a < b$。在 $L^2(a, b; bb(C))$ 上以 $H^2(a, b) inter H_0^1(a, b)$ 为定义域定义 $A = -partial_(x x)$；在零均值闭子空间 $L^2_*(a, b)$ 上以 $lr(\{ v in H^2(a, b) | integral_a^b v = 0, v'(a) = v'(b) = 0 \})$ 为定义域定义 $A_* = -partial_(x x)$。则 $A$ 与 $A_*$ 均为非负自伴算子，定义域稠密，$0$ 属于其预解集，预解式为紧算子。令 $sigma_n = (n+1) pi / (b-a)$，$lambda_n = sigma_n^2$，则
$ e_n (x) = sqrt(2/(b-a)) sin(sigma_n (x-a)) $
构成 $L^2(a, b)$ 的标准正交 Hilbert 基且 $A e_n = lambda_n e_n$，零均值余弦模构成 $L^2_*(a, b)$ 的相应基。进而
$ (pi/(b-a))^2 norm(u)^2 <= "Re" chevron.l u, A u chevron.r $。
]

#proof[Green 函数给出 $A$ 与 $A_*$ 在 $0$ 处的满射性，结合对称性与非负性即得自伴性；三角模的正交完备性给出特征基与 Parseval 恒等式。]

谱分解还刻画了分数阶域：$"dom"(A^(1/2)) = H_0^1(a, b)$，且 $partial_x$ 是从该空间到 $L^2_*(a, b)$ 的等距同构，$norm(partial_x u) = norm(A^(1/2) u)$；对任意实数 $sigma$ 有 $chevron.l A_*^sigma v, partial_x u chevron.r = - chevron.l partial_x v, A^sigma u chevron.r$，并有分解 $A u = -partial_x^N (partial_x^D u)$。特别地得到尖锐的 Poincaré 不等式 $norm(u) <= frac(b-a, pi) norm(partial_x u)$。

#theorem[Neumann 梯度不等式][
设 $0 < L$，$d_1 > 0$，$f$ 在包含 $(m - delta, M + delta)$ 的区间上实解析并有实解析原函数 $F$。设 $w in C^2(I)$ 满足 $d_1 w'' + f(w) = 0$、$w'(0) = w'(L) = 0$ 且取值于 $[m, M]$。则存在 $w$ 的邻域、$theta in (0, 1)$ 与 $C > 0$，使邻域内满足齐次 Neumann 条件的 $v$ 均有
$ abs(E(v) - E(w))^(1-theta) <= C norm(E'(v)) $，
其中 $E(v) = integral_0^L (d_1 / 2 (v')^2 - F(v)) dif x$。
]

#proof[在 $w$ 处作实解析的 Lyapunov–Schmidt 约化，把能量分解为有限维核空间上的实解析函数与横截方向上的非退化二次型，再对有限维部分应用 Łojasiewicz 梯度不等式。指数不可任意小：$f(u) = -u^3$ 时任何 $theta < 3/4$ 都不成立。]

#corollary[渐近收敛到稳态][
设 $u$ 是 $u_t - d_1 u_(x x) = f(u) + g(x, t)$ 在 $I times [T_0, infinity)$ 上的有界经典解，满足齐次 Neumann 边界条件，$f$ 实解析，$g$ 指数衰减。则存在 $w in C^2(I)$ 满足 $d_1 w'' + f(w) = 0$ 及齐次 Neumann 条件，使 $E(w) = lim_(t -> infinity) E(u(t))$ 且 $u(t) -> w$ 于 $C^1(I)$。
]

#proof[能量恒等式给出能量的单调性与解轨道的有限弧长，$L^2$ 到 $C^1$ 的插值与 Arzelà–Ascoli 定理给出非空紧的 $omega$-极限集，其中含有达到极限能量的稳态；再由梯度不等式推出整条轨道收敛。]

对于两个分量的耦合反应扩散方程组，同样的方法给出全局经典解的存在唯一性、不变矩形 $[0, M_1] times [0, M_2]$ 以及各分量在正时刻的严格正性。线性非齐次 Neumann 热方程在 $W^(1,2)$ 中强适定，并具有精确的 $L^2$ 与 $H^1$ 能量恒等式及 $L^2(0, T; W^(2,2))$ 正则性；余弦模与正弦模分别给出 $W^(1,2)$ 与 $W_0^(1,2)$ 的正交基。

三维不可压流体的涡度计算与上述一维理论平行。若 $u in C^1(bb(R)^3, bb(R)^3)$，则 Lamb 向量恒等式为 $ (u dot nabla) u = frac(1, 2) nabla norm(u)^2 - u times (nabla times u) $；取旋度消去压力梯度即得涡度输运方程，在光滑性逐阶提高时可继续取旋度得到迭代旋度方程。剪切流 $u(x, t) = (0, f(x_0, t), 0)$ 在 $f$ 满足一维热方程时给出精确解，Couette 流表明此类解可具有非零涡度，而径向膨胀场 $x$ 的散度恒为 $3$，因而不是不可压解。

KdV 方程族可在任意带导子的交换 $bb(Q)$-代数上形式地构造。取 $L = D^2 + u$ 及其形式平方根 $P = L^(1/2)$，令 $B_n = 4^n (P^(2n+1))_+$，$w_n = 2 dot 4^n "Res"(P^(2n+1))$，流为 $F_(2n+1) = D w_n$。则 Lax 交换子方程为 $[B_n, L] = F_(2n+1)$，流满足 Lenard–Magri 递推 $F_(2n+3) = D^2 F_(2n+1) + 4 u F_(2n+1) + 2 (D u) w_n$，并有零曲率方程与流的相互交换性；在泛微分多项式实现中，密度 $rho = frac(1, 2) u_x^2 - u^3$ 沿每个流满足守恒律 $partial_(t_(2n+1)) rho = partial_x J_(2n+1)$。

一维双曲守恒律组 $partial_t u + partial_x f(u) = 0$ 的基础是 Jacobian 矩阵 $A(u) = D f(u)$：严格双曲性要求特征值严格递增并配以规范化的左、右特征向量，而真正非线性与线性退化分别由 $D lambda(u) r(u) != 0$ 与 $D lambda(u) r(u) = 0$ 刻画。沿 $u^-$ 与 $u^+$ 的线段取平均得 $bar(A)(u^+, u^-) = integral_0^1 A(theta u^+ + (1-theta) u^-) dif theta$，并有 $bar(A)(u^+ - u^-) = f(u^+) - f(u^-)$，故平均 Jacobian 形式的 Rankine–Hugoniot 条件 $bar(A)(u^+ - u^-) = s (u^+ - u^-)$ 与通量跳跃形式等价；在严格双曲且第 $k$ 族跳跃分量非零时，它又等价于谱形式 $s = lambda_k$ 且 $l_i dot (u^+ - u^-) = 0$（$i != k$）。Lax 熵条件为 $lambda_k(u^+, u^+) <= lambda_k(u^+, u^-) <= lambda_k(u^-, u^-)$。
