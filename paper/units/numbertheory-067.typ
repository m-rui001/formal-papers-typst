== L 函数的竖直增长与代数数的高度

设 $f$ 是定义在复平面某区域上的复值函数。它沿竖直线 $"Re" s = sigma$ 在无穷远处的增长速度，是控制解析函数及其导数的核心量。

#definition[林德勒夫增长指数][设 $f : bb(C) -> bb(C)$，$sigma in bb(R)$。若存在常数 $C > 0$ 与 $T_0 >= 1$，使当 $|t| >= T_0$ 时有 $norm(f(sigma + t i)) <= C |t|^k$，则称 $f$ 沿竖直线 $"Re" s = sigma$ 有至多 $k$ 阶的增长。定义
$ mu_f (sigma) = inf lr(\{ k >= 0 | f "沿该竖直线有至多" k "阶的增长" \}) . $]

半带上的 Phragmén–Lindelöf 原理是研究这一指数的主要工具：全纯函数在半带两条竖直边界上的增长阶可以线性插值到整个半带，下半带的情形由 Schwarz 反射得到。

#theorem[林德勒夫凸性定理][设 $f$ 在半平面 $lr(\{ z | a < "Re" z \})$ 内全纯，并且在每个紧竖直带上具有多项式增长。则 $mu_f$ 在 $(a, infinity)$ 上是凸函数且连续；对任意紧带 $[sigma_1, sigma_2] subset (a, infinity)$ 与 $epsilon > 0$，存在常数 $C$、$T_0$，使当 $sigma in [sigma_1, sigma_2]$ 且 $|t| >= T_0$ 时有
$ norm(f(sigma + t i)) <= C |t|^(mu_f(sigma) + epsilon) . $]
#proof[乘以适当的消去多项式去掉极点，在上下半带上分别应用 Phragmén–Lindelöf 原理，得到边界增长阶的线性插值；对插值不等式取下确界即得凸性，一致界由紧带上的紧性推出。]

柯西估计表明各阶导数不增加增长指数，即对每个 $k >= 0$ 有 $mu_(f^((k)))(sigma) <= mu_f(sigma)$。常值函数的指数恒为 $0$，单项式 $s^n$ 的指数恰为 $n$，而 $(s - 1)^(-1)$ 的指数为 $0$。

#theorem[Hecke L 函数的凸性界][设 $K$ 为数域，$chi$ 为酉 Hecke 特征（包括无限阶的 Grössencharakter）。则 $L(s, chi)$ 亚纯延拓到整个复平面，其林德勒夫指数 $mu_L$ 在 $bb(R)$ 上凸且连续；当 $sigma >= 1$ 时 $mu_L(sigma) = 0$，当 $sigma <= 0$ 时 $mu_L(sigma) <= [K : bb(Q)] (1/2 - sigma)$，而当 $0 <= sigma <= 1$ 时
$ mu_L(sigma) <= [K : bb(Q)] frac(1 - sigma, 2) . $
特别地，对任意 $epsilon > 0$ 存在常数 $C$ 与 $T_0$，使当 $0 <= sigma <= 1$、$|t| >= T_0$ 时有
$ norm(L(sigma + t i, chi)) <= C |t|^( [K : bb(Q)] frac(1 - sigma, 2) + epsilon ) . $]
#proof[右半平面的界来自 Dirichlet 级数的绝对收敛，左半平面的界由函数方程及 gamma 因子的 Stirling 型估计给出，再用 Phragmén–Lindelöf 原理在临界带内插值。]

同一论证适用于各阶导数，指数不变；射线类 L 函数、Dedekind zeta 函数与 Dirichlet L 函数都是其特例，临界线上得到 $1/4$ 次幂加 $epsilon$ 的界。与零自由区域有关的工具包括同心圆盘上的 Borel–Carathéodory 导数估计、由零自由上界推出的对数导数界，以及由此得到的 $1$ 线上模的多项式下界。

在算术一侧，函数域上的高度最为简单。设 $F / k$ 是单变量代数函数域，$P$ 为 $F$ 的一个位。规范绝对值 $abs(x)_P = exp(-deg(P) "ord"_P (x))$ 满足超度量三角不等式，非零常数在每个位处的取值均为 $1$，且对非零元只有有限多个位取值不为 $1$。乘积公式 $product_(P) abs(x)_P = 1$ 成立，由此得到 Weil 高度：非零元 $z$ 满足 $h(z) = deg((z)_infinity)$，超越元 $x$ 满足 $h(x) = [F : k(x)]$。函数域的 Kronecker 定理断言 $h(x) = 0$ 当且仅当 $x$ 在 $k$ 上代数；Northcott 性质成立当且仅当常数域 $k$ 有限。

数域情形的基本问题是 Lehmer 猜想：存在绝对常数 $C > 0$，使每个非零且不是单位根的代数数 $alpha$ 都满足 $C / deg(alpha) < h(alpha)$。已知的最有效的无条件结果如下。

#theorem[Voutier 的有效下界][设 $x$ 是特征零域中的代数数，次数 $d = [bb(Q)(x) : bb(Q)] >= 2$，且 $x$ 不是单位根。记 $M(x)$ 为其 Mahler 测度，则
$ log M(x) > frac(1, 4) lr(( frac(log log d, log d) )^3) , quad h(x) > frac(1, 4 d) lr(( frac(log log d, log d) )^3) . $]
#proof[首项系数至少为 $2$ 的情形与二次情形分别由首项系数和 Kronecker 定理处理，$d >= 3$ 的情形是 Voutier 对 Dobrowolski 界的精化。]

单位根的假设不可省略：五次本原单位根的 Mahler 测度为 $1$，却不满足上述下界。多项式的 Mahler 测度还控制根的分离程度：$n$ 次可分复多项式满足 $sqrt(3) norm("disc"(f)) / (n^((n+2)/2) M(f)^(n-1)) < "sep"(f) <= n^(1/(n-1)) M(f)^(2/n)$。此外，Lenstra 的间隙定理给出系数代数、指数差足够大的 Laurent 多项式在非单位根代数数处不为零的判别法；对满足系数同余条件的整系数多项式，也有无条件的 Mahler 测度下界。

#theorem[Silverman 的相对判别式不等式][设 $E / F$ 是数域的有限扩张，$alpha in E$ 满足 $F(alpha) = E$。则相对判别式理想满足
$ N(frak(d)_(E/F)) <= [E : F]^([E : bb(Q)]) H(alpha)^(2([E:F]-1)) , $
从而 $log N(frak(d)_(E/F)) / [E : bb(Q)] <= 2([E : F] - 1) h(alpha) + log [E : F]$。]
#proof[把 $alpha$ 的共轭根之差的乘积与理想范数比较，再用差积的 Hadamard 型估计控制各项。]

这一不等式反过来给出生成元高度的下界。例如取 $F = bb(Q)$，即得 $abs(Delta_E) <= (2 H(alpha)^2)^([E:bb(Q)]([E:bb(Q)]-1))$。

最后考虑高度的有限性。称代数扩张 $L / bb(Q)$ 具有 Northcott 性质，如果每个有界高度子集都是有限集；该性质对子集遗传，并在有限扩张下保持。

#proposition[Bombieri–Zannier 局部判别法][设 $L / bb(Q)$ 是伽罗瓦扩张，$S(L)$ 为使 $L$ 可嵌入 $bb(Q)_p$ 的某个有限扩张的素数 $p$ 的集合，$e_p$、$f_p$ 分别为局部闭包 $bb(Q)_p (iota(L))$ 相对于 $bb(Q)_p$ 的分歧指数与惯性次数。若级数 $sum_(p in S(L)) log p / (e_p (p^(f_p) + 1))$ 发散，则 $L$ 具有 Northcott 性质。]
#proof[若高度有界的元素有无穷多个，则有限素数集上的高度贡献有统一上界，迫使上述级数的部分和一致有界。]

该判别法在 $bb(Q)$ 上给出通常的 Northcott 定理，而代数闭包不具有这一性质。更一般地，若 $L$ 具有 Northcott 性质而 $F / L$ 代数，则对每个 $d$ 集合 $lr(\{ alpha in F | [L(alpha) : L] <= d \})$ 仍具有 Northcott 性质。
