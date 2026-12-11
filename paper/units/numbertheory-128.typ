== 黎曼 zeta 函数的矩与导数矩

设 $zeta$ 为黎曼 zeta 函数，$zeta'$ 为其导数，$rho = 1/2 + i gamma$ 遍历其非平凡零点。本节包含两条平行的路线：Soundararajan 与 Harper 在黎曼猜想下对临界线大值集测度及二进矩的上界，以及 Kirila 在黎曼猜想下对零点处导数离散矩的尖上界。

#definition[][大值集与平滑素数权]

对 $T > 0$ 与 $V > 0$，令
$ S(T,V) = lr(\{ t in [T, 2T] | abs(zeta(1/2 + i t)) >= op("exp") V \}) $
为临界线上的大值集；它是可测集，且随阈值 $V$ 增大而单调缩小。对 $x > 1$ 与 $1 <= p <= x$，Harper 平滑权定义为
$ w(x,p) = p^(-1/op("log") x) op("log")(x/p)/op("log") x $，
它满足 $0 <= w(x,p) <= 1$，并在 $p < x$ 时严格为正；Soundararajan 采用指数 $0.492/op("log") x$ 的变体。相应的素数 Dirichlet 多项式为
$ A(x,t) = sum_(p <= x) p^(-(1/2 + lambda/op("log") x + i t)) op("log")(x/p)/op("log") x $。

#lemma[][层蛋糕恒等式与高斯型积分估计]

设 $(X, mu)$ 为测度空间，$f$ 为其上的可测函数，$s$ 为有限测度的可测集。则对 $k > 0$，
$ integral_s op("exp")(2k f) dif mu = 2k integral_0^infinity op("exp")(2k V) mu(lr(\{ x in s : f(x) >= V \})) dif V $，
且右端的指数加权尾测度关于 $V$ 可积；又对 $a > 0$、$k >= 0$ 与任意 $c < d$，积分 $integral_c^d V op("exp")(2k V - a V^2) dif V$ 可由配方与高斯积分的显式值给出统一上界。

#proof[第一式由重积分交换次序得到；在 $[T,2T]$ 上取 $f = op("log") abs(zeta(1/2 + i t))$ 即得所需的分解。]

Harper 的二进分块还需要两条组合与解析输入。其一是素数倒数的区间估计：对 $2 <= y <= z$，
$ abs(sum_(y < p <= z) 1/p - op("log")(op("log") z / op("log") y)) <= 30/op("log") y $，
特别地在 $z <= y^20$ 时该和不超过 $10$。其二是余弦 Taylor 系数的对角估计：令
$ c_r(a,k) = sum_(u,v <= r,\ u - v = k) (a/2)^(u+v)/(u! v!) $，
则对 $0 <= a$ 有
$ sum_(k=-r)^r c_r(a,k) c_r(a,k+s) <= a^s/s! op("exp")(a^2) $；
把 $op("cos")(t op("log") p)$ 与 $op("cos")(2t op("log") p)$ 耦合之后，相应系数的平方和不超过 $op("exp")(a^2 + a^2 b + b^2)$。将这两者与 Dirichlet 多项式的均值定理结合，即得 $[T,2T]$ 上截断指数多项式
$ E_r(x) = sum_(k=0)^r x^k/k! $
乘以素数 Dirichlet 多项式的多块 $L^2$ 矩不等式；截断指数本身满足 $op("exp")(2x) <= (1 + 2 op("exp")(-r/2))^2 E_r(x)^2$（$abs(x) <= r/8$），而略去该修正因子时估计在 $r=1$、$x=1/8$ 处即已失效。

另一条输入来自围道方法。截断平滑 Perron 核
$ P(u,c,H) = 1/(2 pi) integral_(-H)^H u^(c + i y)/(c + i y)^2 dif y $
在 $u > 0$、$c > 0$、$H > 0$ 时满足 $abs(P(u,c,H) - max(0, op("log") u)) <= u^c/H$。把它代入矩形围道并从 $op("Re") z = 3$ 平移到 $op("Re") z = -(2M+1)$，越过负偶数处的单零点，即得 $-zeta'/zeta$ 的平滑 Perron 显式公式。在左半平面的竖直线与水平线段上，$zeta'/zeta$ 有统一的对数型上界 $O(op("log")(abs(op("Im") z) + 2M + 4))$，而在黎曼猜想下对 $op("Re") z >= 3/4$ 有 $abs(zeta'/zeta (z)) <= C op("log")(abs(op("Im") z) + 2)$。由此得到两个结论：黎曼猜想下素数平方尾和 $sum_(min(sqrt(x), op("log") T) < p <= sqrt(x)) p^(-(1 + 2 i t))$ 在 $2 <= x <= T^2$、$t in [T,2T]$ 上一致有界；以及对 $op("log") abs(zeta(1/2+i t))$ 的 Soundararajan–Harper 条件上界，其输入是 $lambda >= 0.492$ 时的不等式 $op("exp")(-lambda) - lambda - lambda^2/2 <= 0$ 与黎曼猜想下 $zeta$ 在 $op("Re") s > 1/2$（$s != 1$）处无零点。

最后，把 Stirling 上界 $n! <= e sqrt(n) (n/e)^n$ 与 $sum_(n <= N) 1/sqrt(n) <= 2 sqrt(N)$ 用于 $A(x,t)$ 的二进均值，得到其水平集的 Markov 尾界。

#theorem[][条件上尾测度界]

假设黎曼猜想成立。则存在绝对常数 $b_1, b_2, b_3 > 0$ 与 $T_0$，使得对 $T >= T_0$ 与 $V >= 3$，记 $L_2 = op("log") op("log") T$、$L_3 = op("log") L_2$，大值集 $S(T,V)$ 的测度在
$ 10 sqrt(L_2) <= V <= L_2 $、$ L_2 < V <= L_2 L_3 / 2 $、$ L_2 L_3 / 2 < V <= 2 op("log") T / L_2 $
三个区域上分别被只含 $b_1, b_2, b_3$ 与 $L_2, L_3$ 的显式指数型表达式控制。

#proof[在每个区域中取 $x = T^(c/V)$ 或 $x = T^(c/V^2)$ 型的截断参数，把大值集用 $op("Re") A(x,t)$ 的水平集覆盖，再对素数 Dirichlet 多项式应用 Stirling–Markov 估计与并集界。]

#theorem[][条件二进矩上界]

假设黎曼猜想成立。则对任意 $k >= 1$ 与 $s > 0$，存在常数 $D_3 > 0$ 与 $T_0$，使得对 $T >= T_0$，
$ integral_T^(2T) abs(zeta(1/2 + i t))^(2k) dif t <= D_3 T (op("log") T)^(k^2 + s) $。

#proof[由层蛋糕恒等式把矩分解为四个区域，逐区代入上尾测度界与高斯型积分估计。]

现在转向零点处的导数。记 $N(T)$ 为 $0 < gamma <= T$ 的零点个数（按重数计），并定义离散导数矩
$ M_k(T) = sum_(0 < gamma <= T) m(rho) abs(zeta'(rho))^(2k) $，
其中 $m(rho)$ 为零点重数；归一化形式为 $M_k(T)/N(T)$。Kirila 的分解取二进块指数
$ alpha_j(T) = 20^(j-1)/(op("log") op("log") T)^2 $
并以 $J = 1 + op("sup") lr(\{ j >= 1 | alpha_j(T) <= 10^(-M) \})$ 为截断指标；相应的对数平滑权与二进实 Dirichlet 多项式
$ P_(l,j)(t) = sum_(T^(alpha_(l-1)) < n <= T^(alpha_l)) w_j(n)/sqrt(n) n^(-i t) $
满足 $w_j(n) <= 1$，且当 $j <= J$ 时块长之和 $sum_(l=1)^j alpha_l(T) ceil(8 dot 10^(j-l)) <= 360 dot 10^(-M)$。分析输入还包括不同素因子个数的界
$ omega(n) <= op("log") n/op("log") op("log") n dot (1 + C/op("log") op("log") n) $、
对数 Dirichlet 级数的界 $sum_n (op("log") n)^i/n^sigma <= C/(sigma-1)^(i+1)$ 以及带权双线性 Dirichlet 多项式的均值定理。

#theorem[][Gonek–Landau 一致显式公式]

无条件地，对 $x > 1$ 与 $T >= 2$ 一致地有
$ sum_(0 < gamma <= T) x^rho = - T/(2 pi) Lambda(x) + O(x op("log")(2 x T) op("log") op("log")(3x) + op("log") x min(T, x/chevron.l x chevron.r) + op("log")(2T) min(T, 1/op("log") x)) $，
其中 $chevron.l x chevron.r$ 是 $x$ 到不等于 $x$ 的最近素数幂的距离；对互异自然数 $a$、$b$（$b >= 1$）有 $1/b <= chevron.l a/b chevron.r$。

#proof[把平滑 Perron 公式与 $zeta'/zeta$ 的 Hadamard 部分分式展开结合，并对 $x$ 靠近素数幂的情形单独处理。]

在黎曼猜想下，该公式给出二进零点指数和 $sum_(T < gamma <= 2T) (a/b)^(i gamma)$ 的一致界；对角情形 $a = b$ 时它精确等于 $N(2T) - N(T)$，而无条件地在 $a = b = 1$ 处该和的增长阶为 $T op("log") T/(2 pi)$，故 $O(T)$ 的界不成立。配合 Steinhaus 多面体上的 Parseval 恒等式（二元情形把 $L^2$ 范数平方化为互素对上的系数平方和，一元情形即正交性）与除数加权的 von Mangoldt 倒数估计，即得零点上的二元与一元离散 Dirichlet 多项式均值不等式。

#theorem[][Kirila 的离散导数矩上界]

假设黎曼猜想成立。则对每个实数 $k > 0$，归一化离散导数矩满足
$ M_k(T)/N(T) <= C (op("log") T)^(k(k+2)) $
（$T$ 充分大）；相应地有零点处 $abs(zeta'(rho))^2$ 的逐点条件上界，其中素数平方截断可取到 $op("log")(T/(2 pi))$，且未归一化的八次矩满足 $M_4(T) = O(T (op("log") T)^25)$。

#proof[以 Gonek–Landau 显式公式把 $zeta'(rho)$ 的平滑 Dirichlet 多项式逼近代入，再对二进块应用离散均值不等式与块长之和的界。]

指数 $k(k+2)$ 是尖锐的：在竖直线 $op("Re") s = 2$ 上，$abs(zeta'(2 + i n))^(2k)$ 的离散平均一致有界，不会以 $op("log") T$ 的幂次增长；而 $k = 0$ 时无条件地有 $M_0(T)/N(T) = 1$。
