== 迹类算子的 Fredholm 行列式与自由边界问题

设 $H$ 为复 Hilbert 空间。记 $norm(A)_1$ 为算子 $A$ 的迹范数，$a_1(A) >= a_2(A) >= dots$ 为其奇异值。

#definition[Fredholm 行列式][设 $A$ 为 $H$ 上的迹类算子。取有限秩算子列 $(F_n)$ 使 $norm(A - F_n)_1 -> 0$，令 $W_n$ 为包含 $F_n$ 值域的有限维子空间，定义
$ op("det")(I + A) = lim_(n -> infinity) op("det")((I + F_n)|_(W_n)) $。
该极限存在，且与逼近列及 $W_n$ 的选取无关。]

这一构造不借助外幂。有限秩情形下它与有限维行列式一致；特别地，零算子的行列式为 $1$，秩一算子 $x times.o y$ 的行列式为 $1 + chevron.l y, x chevron.r$。

#theorem[解析与代数性质][对任意迹类算子 $A, B$，有
$ norm(op("det")(I + A)) <= exp(norm(A)_1) $
以及局部 Lipschitz 估计
$ norm(op("det")(I + A) - op("det")(I + B)) <= norm(A - B)_1 exp(max(norm(A)_1, norm(B)_1)) $，
并且
$ op("det")((I + A)(I + B)) = op("det")(I + A) op("det")(I + B) $。
此外，$I + A$ 可逆当且仅当 $op("det")(I + A) != 0$，而 $op("det")(I + A^dagger) = overline(op("det")(I + A))$；酉共轭不改变行列式。]

#proof[先在有限秩算子上验证乘法公式与 Hadamard 型估计，再用迹范数连续性取极限；可逆性判据由有限维压缩的极限得到。]

若 $(b_i)$ 为 $H$ 的 Hilbert 基，$P_S$ 为由 $\{ b_i : i in S \}$ 张成的子空间上的正交投影，则有限维行列式 $op("det")(I_S + P_S A P_S)$ 随 $S$ 增大收敛于 $op("det")(I + A)$；对角算子的情形化为无穷乘积 $product_i (1 + c_i)$。函数 $z |-> op("det")(I + z A)$ 是整函数，在 $z = 0$ 处的导数为 $op("tr")(A)$，并满足 Jacobi 变分公式。

#theorem[Carleman–Lidskii 估计][对迹类算子 $A$ 与 $z in bb(C)$，
$ norm(op("det")(I - z A)) <= product_(n=1)^infinity (1 + norm(z) a_n(A)) = exp(sum_(n=1)^infinity log(1 + norm(z) a_n(A))) $。
若 $I - z A$ 可逆，则 $norm((I - z A)^(-1)) norm(op("det")(I - z A))$ 亦受同一类指数型积分控制。]

#proof[由 $log(1 + r a_n) <= r a_n$ 得对数奇异值级数的可和性；倒数奇异值计数函数 $N(t)$ 在 $(0, r]$ 上满足 $t^(-1) N(t)$ 可积，分部积分即得所需界。]

Weyl 乘性不等式给出 $product_(i=1)^n norm(mu_i) <= product_(i=1)^n a_i(A)$，其中 $mu_i$ 为互异特征值；特别地，奇异值以 $n^(-1/alpha)$ 衰减时，特征值也以同阶衰减。若 $K$ 为正的迹类压缩，则 $op("det")(I - K)$ 为实数且 $0 <= op("det")(I - K) <= 1$，并对 Loewner 序反向单调。

以下转向自由边界问题。设 $Omega subset bb(R)^d$ 为开集，$F : bb(R)^d times bb(R) -> bb(R)$ 可测，且满足二次增长条件 $0 <= F(x, z) <= K(1 + z^2)$。

#definition[扰动 Dirichlet 能量][对 $u in W^(1,2)(Omega)$，令
$ cal(F)_delta (u, Omega) = integral_Omega lr(( norm(gradient u(x))^2 + delta F(x, u(x)) )) dif x $。
称 $u$ 为其极小元，若对每个 $v in W^(1,2)(Omega)$ 且 $v - u in W_0^(1,2)(Omega)$，都有 $cal(F)_delta (u, Omega) <= cal(F)_delta (v, Omega)$。]

二次增长保证被积函数可积；$delta = 0$ 时能量退化为梯度范数的平方。仿射重标度 $y |-> sigma (u(x_0 + r y) - p)$ 把子球上的极小元映为单位球上的极小元。

#theorem[Campanato 内部正则性][设 $d >= 1$，$0 < alpha < 1$，$K >= 1$。存在只依赖于 $d, alpha, K$ 的 $delta_0 in (0, 1)$ 与 $C > 0$，使当 $0 <= delta <= delta_0$ 时，$cal(F)_delta$ 在单位球上的任一极小元 $w$ 满足内部 Hölder 估计 $norm(w)_(C^(0,alpha)(B_(1/2))) <= C norm(w)_(L^2(B_1))$。]

#proof[一步衰减引理给出某个固定缩比 $rho in (0, 1/2)$ 上的振幅估计；在各尺度上迭代并求和，即得 Campanato 积分判据。]

当右端项 $f$ 有界且 $alpha$-Hölder 连续时，Poisson 方程 $-Delta u = f$ 在欧氏球上的弱解 $u in W^(1,2)$ 具有连续代表元，其梯度满足内部 $C^(1,alpha)$ 估计，且与弱梯度几乎处处一致；因此 $u in C^1$。例如 $w(y) = (rho^2 - norm(y - x_0)^2)/(2d)$ 给出显式解。

为处理边界，设 $Omega_0 subset bb(R)^n$（$n >= 2$）为光滑有界连通区域。每个这样的区域都是 $C^(2,alpha)$ 区域，并带有整体光滑定义函数 $psi$ 与外法向场 $-gradient psi$。在边界附近存在光滑管状邻域与微分同胚 $Theta(z, s) = z + s nu_0(z)$，其逆由最近点投影与带符号距离给出。取 $rho in C^(2,alpha)(partial Omega_0)$，当其内蕴 $C^1$ 范数小于由 $Omega_0$ 决定的正阈值时，法向图区域 $Omega(rho)$ 是有界 $C^(2,alpha)$ 区域，其边界为 $Gamma_rho = \{ z + rho(z) nu_0(z) \}$，且存在整体同胚把 $(Omega_0, partial Omega_0)$ 映到 $(Omega(rho), partial Omega(rho))$。阈值条件不可省去。

#theorem[归一化扭转问题与边界非退化性][设 $Omega$ 为有界 $C^(2,alpha)$ 区域，$0 < alpha < 1$。存在唯一的 $(u, lambda)$，使 $u in C^0(overline(Omega)) inter C^2(Omega)$，$-Delta u = lambda$，$u = 0$ 于 $partial Omega$ 上，且 $integral_Omega u dif x = 1$。此时 $lambda > 0$，$u > 0$ 于 $Omega$ 内，$gradient u$ 可连续延拓到 $overline(Omega)$，并在每个边界点 $z$ 满足 $chevron.l gradient u(z), nu(z) chevron.r < 0$。]

#proof[存在性来自变分极小化与 $C^(2,alpha)$ 区域的边界正则性，唯一性由能量的严格凸性得到；内部正性由极小原理推出，法向导数严格为负则是 Hopf 边界点引理在一致内球条件下的结论。]

#remark[准静态液滴流动][在法向图坐标下以 $rho(t)$ 描述边界，定义外法向速度 $V(z, t) = partial_t rho(t)(z) chevron.l nu_0(z), n_(rho(t))(z + rho(t)(z) nu_0(z)) chevron.r$。若速度律 $F$ 在 $(0, infinity)$ 上实解析且 $F' > 0$，并满足 $F''/F'$ 在 $0$ 处的增长条件，则从 $rho(0) = 0$ 出发存在 $[0, T]$ 上的古典解，其初速度为 $F(norm(gradient u_(Omega_0)(z)))$，且每个时刻的截面均为有界 $C^(2,alpha)$ 区域。]
