== 线性传播子、WKB 递推与安全屏障

设 $B$ 为实 Banach 代数，$p : bb(R) -> B$ 为连续路径。取路径 $p$ 的左时序 Dyson 级数在时刻 $t$ 的值，与路径 $-p$ 的时序 Dyson 级数在时刻 $s$ 的值相乘，所得元素记作 $U(t, s) in B$，称为 $p$ 从初始时刻 $s$ 到目标时刻 $t$ 的线性传播子。它满足 $U(t, t) = 1$、$U(t, u) U(u, s) = U(t, s)$ 与 $U(s, t) U(t, s) = 1$，并在 $bb(R) times bb(R)$ 上联合连续。固定 $s$ 时，$t |-> U(t, s)$ 满足 $dif/(dif t) U(t, s) = p(t) U(t, s)$；固定 $t$ 时，$s |-> U(t, s)$ 满足 $dif/(dif s) U(t, s) = -U(t, s) p(s)$。常值生成元 $a$ 给出 $U(t, s) = exp((t - s) a)$。

在实 Banach 空间 $X$ 上，若 $M : bb(R) -> cal(L)(X)$ 与 $f$ 连续，则齐次方程 $w' = M(t) w$ 的解满足 $w(t) = U(t, s) w(s)$，而非齐次初值问题 $w' = M(t) w + f(t)$、$w(t_0) = x_0$ 有唯一全局解

$ w(t) = U(t, t_0) x_0 + integral_(t_0)^t U(t, s) f(s) dif s . $

对两个标量函数 $u, v$，Wronskian $W(u, v) = u v' - u' v$ 在方程 $y'' = q y$ 的任意两个解上为常数；对 $(p y')' + r y' + q y = 0$ 的拟导数解有相应的加权 Abel 恒等式，自伴情形 $r = 0$ 时拟 Wronskian 恒定。

#theorem[Liouville–Abel–Jacobi 迹-行列式公式][设 $J subset.eq bb(R)$ 为区间，$A : bb(R) -> M_n(bb(R))$ 在 $J$ 上连续，$X$ 满足 $X' = A X$。则 $t |-> op("det") X(t)$ 在 $J$ 上可微，且

$ dif/(dif t) op("det") X(t) = op("tr")(A(t)) op("det") X(t) . $

特别地，$op("det") X$ 在 $J$ 上或者恒为零、或者恒不为零；$X(t)$ 的可逆性以及列向量的线性无关性也各自呈现同样的二分性。]

#proof[对行列式逐行求导并使用伴随矩阵恒等式，无需假设 $X(t)$ 可逆；所得一维线性方程给出结论。]

对连续矩阵路径还有 $op("det") U(t, s) = exp(integral_s^t op("tr")(A(tau)) dif tau) > 0$。

设 $F$ 为交换 $bb(K)$-代数，$D$ 为其 $bb(K)$-线性导子，势 $Q(planck) = sum_n Q_n planck^n$。设 $S(planck) = sum_n S_n planck^(n - 1)$，其中首项 $S_0 = s_0$ 给定且可逆。代入方程 $S^2 + D S = planck^(-2) Q$ 并比较 $planck$ 的各次幂，即得下述递推。

#theorem[形式 WKB Riccati 递推][序列 $S_n$ 满足 $S_0^2 = Q_0$ 以及

$ sum_(p + q = n + 1) S_p S_q + D S_n = Q_(n + 1) , $

后者对每个 $n$ 成立，且满足这些关系的序列唯一。记 $S^(+)$、$S^(-)$ 分别为以 $s_0$ 与 $-s_0$ 为首项的解，令 $S_"odd" = (S^(+) - S^(-)) / 2$、$S_"even" = (S^(+) + S^(-)) / 2$，则

$ 2 S_"odd" S_"even" + D S_"odd" = 0 , quad S_"odd"^2 + S_"even"^2 + D S_"even" = planck^(-2) Q . $]

当 $Q$ 只含 $planck$ 的偶次幂时，奇部与偶部分别只保留相应奇偶阶的系数。对波函数 $psi_(+)(x) = exp(phi(x) + A(x))$、$psi_(-)(x) = exp(phi(x) - A(x))$，其 Wronskian 等于 $-2 A'(x) exp(2 phi(x))$；若 $phi' = -s_"odd"' / (2 s_"odd")$，则 $exp(2 phi) s_"odd"$ 为常数。

设 $E$ 为实 Banach 空间，$F : bb(R) -> E -> E$，$x$ 为曲线，$rho > 0$。若 $F$ 在闭管 $lr(\{ (t, y) | t in [a, b] and norm(y - x(t)) <= rho \})$ 上联合 $C^1$，且空间导数关于 $y$ 为 $L$-Lipschitz，则称 $F$ 在 $x$ 附近管光滑。将 $F$ 沿径向收缩截断到闭管内，得到在整个空间上有定义且全局 Lipschitz 的向量场及其流 $Phi(t; t_0, xi)$。只要初值离 $x(t_0)$ 足够近，该流在整个区间上留在开管内，因而也就是原方程的解。

#theorem[管状流对初值的 Fréchet 可微性][设 $F$ 在 $x$ 附近管光滑，$0 < rho_1 < rho$，并设 $gamma_0(t) = Phi(t; t_0, xi_0)$ 在 $[a, b]$ 上始终留在半径 $rho_1$ 的开管内。则对每个 $t in [a, b]$，映射 $xi |-> Phi(t; t_0, xi)$ 在 $xi_0$ 处 Fréchet 可微，其导数为沿 $gamma_0$ 的变分方程 $V' = D_y F(t, gamma_0(t)) V$ 所生成的线性传播子；以该传播子作线性近似时，误差有关于 $norm(xi_1 - xi_0)^2$ 的二次界。]

#proof[把流写成截断场的积分方程，对初值线性化，并用空间导数的 Lipschitz 估计控制余项。]

相应地，若 $z' = A(t) z$ 而 $p' = -p A(t)$，则配对 $p(t)(z(t))$ 恒定；对偶轨迹由原传播子拉回得到，并满足后向伴随方程。

再设 $E$ 为实赋范空间。映射 $"wp" : E times E -> bb(R)$ 称为相容弱配对，如果它对第一变元次可加、对两个变元非负齐次、对同时变号不变，且 $"wp"(v, v) = norm(v)^2$；此时有 $abs("wp"(u, v)) <= norm(u) norm(v)$。若曲线 $z$ 在 $t$ 处可微、导数为 $v$，且 $s |-> norm(z(s))$ 也在 $t$ 处可微，则

$ norm(z(t)) (d/(dif t)) norm(z(t)) = "wp"(v, z(t)) . $

而 $"wp"_(+)(u, v) = norm(v) tau_(+)(v, u)$ 是相容弱配对，只要 $z$ 在 $t$ 处右可微，就有 $norm(z(t)) D^(+) norm(z)(t) <= "wp"_(+)(v, z(t))$。

连续、严格递增且在 $0$ 处取值为 $0$ 的函数 $alpha : bb(R) -> bb(R)$ 称为扩展 $cal(K)$ 类函数。给定控制仿射系统 $dot(x) = f(x) + g(x) u$、状态集 $X$、避开集 $A$、标量函数 $B$ 与输入约束集 $U_"set"$，安全集为 $lr(\{ x in X | B(x) <= 0 \})$，而 $x$ 处的容许控制集为

$ lr(\{ u in U_"set" | D B(x)(f(x) + g(x) u) <= -alpha(B(x)) \}) . $

#theorem[零化控制屏障函数的正向不变性][设 $alpha$ 为扩展 $cal(K)$ 类函数，$B$ 在 $X$ 上可微，且每个 $x in X$ 处的容许控制集非空。则安全集对 $dot(x) = f(x) + g(x) u$ 正向不变；任一在 $X$ 上选取容许控制的反馈 $pi$ 都使闭环系统从安全集出发的轨迹始终留在 $X without A$ 中。若控制空间为 Hilbert 空间、$U_"set"$ 闭凸，则对每个标称控制存在唯一的容许控制，使它到标称控制的距离最小；若标称控制本身容许，则它就是该解。]

沿轨迹对 $B$ 求导并应用比较函数不等式即得正向不变性；最小距离解的存在唯一性来自闭凸集上的投影。
