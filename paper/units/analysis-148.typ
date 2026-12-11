== 高斯随机化算子、非交换 Khintchine 不等式与广义框架

设 $H$ 为复 Hilbert 空间，$X$ 为复赋范空间。取独立标准实 Gauss 变量 $g_(i,0), g_(i,1)$，令 $gamma_i = (g_(i,0) + i g_(i,1)) / sqrt(2)$。它们构成标准圆型复 Gauss 变量：$bb(E)(overline(gamma_j) gamma_k) = delta_(j k)$，四阶 Wick 公式给出 $bb(E)(overline(gamma_j) gamma_k overline(gamma_l) gamma_m) = delta_(j k) delta_(l m) + delta_(j m) delta_(k l)$。对有限族 $x = (x_i)_(i in iota)$，记 $ell^2(x) = (bb(E) norm(sum_i gamma_i x_i)^2)^(1/2)$。若每个连续线性泛函在 $x$ 上的系数平方和被 $y$ 的 $C^2$ 倍控制，则 $ell^2(x) <= C ell^2(y)$；又对每个整数 $m >= 1$，有 $ell^2(x) <= (bb(E) norm(sum_i gamma_i x_i)^(2m))^(1/(2m)) <= K_(2m) ell^2(x)$，其中 $K_(2m)$ 与 $X$ 和指标集无关。

#definition[高斯随机化算子][
对有界线性算子 $T : H -> X$，其 $gamma_infinity$-度量 $norm(T)_(gamma_infinity)$ 是 $T$ 作用于 $H$ 中有限标准正交族所得 Gauss 二阶矩的上确界。全体有限秩算子依此度量完备化所得的 Banach 空间记作 $gamma(H, X)$，其元素称为高斯随机化算子。
]

该度量对算子范数拓扑下半连续。$gamma(H, X)$ 对两侧复合封闭：若 $T in gamma(H, X)$，$A : H_0 -> H$ 与 $B : X -> Y$ 有界，则 $B compose T compose A in gamma(H_0, Y)$。秩一算子 $u mapsto lr(chevron.l h, u chevron.r) v$ 总是高斯随机化的，且 $sum_k (u mapsto lr(chevron.l e_k, u chevron.r) v_k)$ 的范数在 $(e_k)$ 标准正交时恰为 $(bb(E) norm(sum_k gamma_k v_k)^2)^(1/2)$。当目标空间为复 Hilbert 空间 $K$ 时，$gamma(H, K)$ 与 Hilbert–Schmidt 算子理想线性等距同构。

设 $1 <= p < infinity$，$S^p(K)$ 为 Schatten 类。对正交族 $(u_k)$、$(b_k)$ 与系数 $c_k$，算子 $sum_k c_k (u_k times.o b_k)$ 的 Schatten $a$-度量恰为 $(sum_k abs(c_k)^a)^(1/a)$，算子范数不超过 $max_k abs(c_k)$，而每个有限秩算子都具有这样的有限奇异值分解。若 $1/p + 1/q = 1$，则 $abs(op("tr")(A^dagger B)) <= norm(A)_(S^q) norm(B)_(S^p)$，且有限秩时等号可达。对有限族 $(x_i)$，令 $C(x) = (sum_i x_i^dagger x_i)^(1/2)$，$R(x) = (sum_i x_i x_i^dagger)^(1/2)$，分别称为列平方函数与行平方函数；四次能量由它们精确给出，例如 $norm(C(x))_(S^4)^4 = sum_i sum_j norm(x_i x_j^dagger)_(S^2)^2$。

#theorem[非交换 Khintchine 不等式][
设 $K$ 为复 Hilbert 空间，$2 <= p < infinity$，$(x_i)$ 为 $S^p(K)$ 中的有限族。则存在只依赖 $p$ 的常数 $K_p$ 使
$ max(norm(C(x))_(S^p), norm(R(x))_(S^p)) <= (bb(E) norm(sum_i gamma_i x_i)_(S^p)^p)^(1/p) <= K_p max(norm(C(x))_(S^p), norm(R(x))_(S^p)) $。
当 $p = 2m$ 为偶数时可取 $K_(2m) = sqrt(m)$。
]
#proof[
偶数指数的情形由圆型复 Gauss 的 Wick 公式与分部积分把矩展开为交替算子幂的迹，再用谱 Young 不等式逐项估计；$p = 4$ 时有精确恒等式 $bb(E) norm(sum_j gamma_j x_j)_(S^4)^4 = norm(C(x))_(S^4)^4 + norm(R(x))_(S^4)^4$。一般实指数借助 Balakrishnan 预解式积分表示把分数幂化为 $(A + s op("id"))^(-1)$ 的积分，结合预解式的 Gauss 分部积分恒等式与偶数情形归纳而得。有限维结论经谱分解与有限秩逼近过渡到一般的 $K$。
]

作为推论，若 $(h_i)$ 是 $L^2(mu)$ 中的标准正交族，$x_i in S^p(K)$，$G(xi) = sum_i h_i(xi) x_i$，则 $sum_i (h_i times.o x_i)$ 的高斯随机化范数与 $integral (G(xi)^dagger G(xi) dif mu)^(1/2)$ 的 $S^p$-范数相互控制。

现在设标量域为 $bb(R)$ 或 $bb(C)$，$H$ 与纤维 $K_i$ 均为 Hilbert 空间，$Lambda_i : H -> K_i$ 为有界线性算子。

#definition[广义框架][
称 $Lambda$ 是界 $(A, B)$ 的广义框架，若 $0 < A <= B$ 且对每个 $f in H$ 有
$ A norm(f)^2 <= sum_i norm(Lambda_i f)^2 <= B norm(f)^2 $。
仅上界成立时称为广义 Bessel 族，$A = B$ 时称为紧广义框架，$A = B = 1$ 时称为 Parseval 广义框架。若对任意有限集 $J$ 与 $g_i in K_i$ 有
$ A sum_(i in J) norm(g_i)^2 <= norm(sum_(i in J) Lambda_i^dagger g_i)^2 <= B sum_(i in J) norm(g_i)^2 $，
则称 $Lambda$ 为广义 Riesz 序列；若它还满足 $Lambda_i f = 0$ 对所有 $i$ 成立时必有 $f = 0$，则称广义 Riesz 基。
]

取每个纤维的 Hilbert 基 $(e_(i j))_j$，令 $f_(i j) = Lambda_i^dagger e_(i j)$。

#theorem[诱导向量族定理][
$Lambda$ 是界 $(A, B)$ 的广义框架，当且仅当 $(f_(i j))$ 是 $H$ 上界 $(A, B)$ 的框架。Bessel 族、紧框架、Parseval 框架、完备性、Riesz 序列、Riesz 基、正交基与双正交对等概念，在 $Lambda$ 与 $(f_(i j))$ 之间同样逐项对应。
]
#proof[
逐纤维应用 Parseval 恒等式，得到 $sum_j abs(lr(chevron.l f_(i j), f chevron.r))^2 = norm(Lambda_i f)^2$，于是各项界在双重求和下保持不变。
]

记 $cal(K)$ 为纤维的 Hilbert 直和。对广义 Bessel 族，分析算子 $T_Lambda f = (Lambda_i f)_i$ 与综合算子 $T_Lambda^dagger c = sum_i Lambda_i^dagger c_i$ 均有界，框架算子 $S_Lambda = T_Lambda^dagger T_Lambda$ 自伴正并满足 $A op("id") <= S_Lambda <= B op("id")$；反之，$Lambda$ 是广义框架当且仅当 $S_Lambda$ 可逆。典型对偶 $tilde(Lambda)_i = Lambda_i compose S_Lambda^(-1)$ 是界 $(B^(-1), A^(-1))$ 的广义框架，并给出重构 $f = sum_i Lambda_i^dagger tilde(Lambda)_i f$。综合算子的 Moore–Penrose 伪逆为 $T_Lambda compose S_Lambda^(-1)$。用到的算子工具包括正算子的广义 Cauchy–Schwarz 不等式、$ell^2(bb(N); E)$ 上的单侧移位（右移为等距，左移为其伴随），以及闭值域的紧算子必为有限秩这一事实。

#theorem[正交基参数化][
设 $Theta$ 为广义正交基。则 $Lambda$ 是广义 Bessel 族当且仅当存在有界算子 $V : H -> H$ 使 $Lambda_i = Theta_i compose V^dagger$ 对一切 $i$ 成立，此时 $V$ 唯一。进一步，$Lambda$ 是广义框架当且仅当 $V$ 满射；是 $A$-紧广义框架当且仅当 $V V^dagger = A op("id")$；是广义 Riesz 基当且仅当 $V$ 可逆；是广义正交基当且仅当 $V$ 为酉算子。
]
#proof[
$Theta$ 的分析算子与综合算子互为等距伴随，故 $V$ 由混合框架算子唯一确定；其余各条把相应的框架恒等式翻译为 $V$ 的算子性质。
]

若 $(Lambda, Gamma)$ 是对偶广义框架对，即二者均为广义框架且混合框架算子为恒等算子，则在每个纤维上取对偶框架对 $(u_i, v_i)$，并设其界关于 $i$ 一致有正上下界，级联族 $(Lambda_i^dagger u_(i j))$ 与 $(Gamma_i^dagger v_(i j))$ 仍构成 $H$ 上的对偶框架对；当各纤维框架为紧框架时，级联框架的典型对偶等于典型对偶的级联。纤维对偶族的一致上界不可省去：去掉后级联族甚至未必是 Bessel 族。

#lemma[Hilding 幂和不等式][
对 $x, y >= 0$ 与 $k >= 0$，有 $x^k + y^k <= c_k (x + y)^k$，其中 $k >= 1$ 时 $c_k = 1$，$0 <= k < 1$ 时 $c_k = 2^(1-k)$；该不等式对一切 $x, y > 0$ 成立当且仅当 $k >= 0$。
]

借此可得广义框架的扰动稳定性：若 $Lambda$ 是界 $(A, B)$ 的广义框架，而 $Theta$ 的有限部分和 $sum_(i in J) Theta_i^dagger Theta_i x$ 与 $sum_(i in J) Lambda_i^dagger Lambda_i x$ 相差被二者范数的适当小倍数控制，则 $Theta$ 仍为广义框架。
