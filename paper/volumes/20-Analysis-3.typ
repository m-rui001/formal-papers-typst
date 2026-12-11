#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（3/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（3/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 环面移位、Beurling 采样与三角级数的唯一性

设 $K$ 为复希尔伯特空间，$d$ 为正整数，记 $bb(T)^d = (bb(R)/bb(Z))^d$。对坐标 $i$ 与整数 $k$，坐标特征 $z_i^k$ 在 $L^2(bb(T)^d; K)$ 上诱导乘法算子 $U_i^k$，其中 $U_i$ 是第 $i$ 个坐标移位。这些算子都是线性等距的，两两交换且有界可逆。若 $(b_alpha)$ 为 $K$ 的一组希尔伯特基，则函数族 $e_n(z) b_alpha$（$n in bb(Z)^d$）是 $L^2(bb(T)^d; K)$ 的一组希尔伯特基，这里无需假设 $K$ 可分。支集落在可测集 $E$ 中的函数构成 $L^2(bb(T)^d)$ 的闭子空间，并且约化每个坐标移位。

#theorem[坐标移位的交换子与约化子空间][
设 $d$ 为正整数。$L^2(bb(T)^d)$ 上的有界算子与所有坐标移位 $U_i$ 交换，当且仅当它是某个本质有界符号 $a in L^infinity(bb(T)^d)$ 的乘法算子。闭子空间 $M$ 约化所有 $U_i$，当且仅当存在可测集 $E subset bb(T)^d$，使 $M$ 恰由支集落在 $E$ 中的函数组成；这样的 $E$ 在相差零测集的意义下唯一。
]
#proof[坐标特征族张成稠密子空间，故与所有 $U_i$ 交换的算子由一个可测符号的乘法给出，有界性即符号的本质有界性。约化子空间的情形把正交投影与各 $U_i$ 交换转化为投影是乘法算子，其符号只取 $0$ 与 $1$。]

对 $X subset bb(R)$ 与 $r > 0$，令 $n^(-)(X,r)$ 为区间 $[t, t+r]$ 中 $X$ 的点数的下确界，并令 $D^(-)(X)$ 为 $n^(-)(X,r)/r$ 当 $r -> infinity$ 时的下极限。一致离散的集合与任何有界闭区间只有有限个公共点。

#theorem[Fekete 收敛定理][
对任意 $X subset bb(R)$ 与 $r_1, r_2 > 0$ 有
$ n^(-)(X, r_1) + n^(-)(X, r_2) <= n^(-)(X, r_1 + r_2) $。
若 $X$ 一致离散，则极限 $lim_(r -> infinity) n^(-)(X,r)/r$ 存在且等于 $D^(-)(X)$。
]
#proof[把长为 $r_1+r_2$ 的区间分成相邻两段并对起点取下确界即得超可加性，再对超可加函数应用 Fekete 引理。]

下均匀密度在平移下不变，对正伸缩协变且单调，伸缩整数格 $b bb(Z)$ 的下均匀密度为 $b^(-1)$。

#definition[Paley–Wiener 空间与采样集][
设 $B in bb(R)$，$1 <= p <= infinity$。缓增分布 $f$ 属于 $op("PW")_B^p$，若存在 $F in L^p(bb(R))$，它在 $abs(xi) > B$ 处几乎处处为零，且对每个 Schwartz 函数 $phi$ 有
$ f(phi) = integral_(bb(R)) hat(phi)(xi) F(xi) dif xi $。
此时 $f$ 有唯一确定的整函数代表
$ tilde(f)(z) = integral_(-B)^B F(xi) e^(-2 pi i xi z) dif xi $，
它与 $p$ 及 $F$ 的选取无关。集合 $X subset bb(R)$ 称为 $op("PW")_B^1$ 的采样集，若存在 $K>0$，使对所有 $f in op("PW")_B^1$ 与 $t in bb(R)$ 有 $abs(tilde(f)(t)) <= K sup_(x in X) abs(tilde(f)(x))$；称为唯一集，若 $tilde(f)$ 在 $X$ 上恒为零即推出 $f = 0$。
]

空间 $op("PW")_B^p$ 随带宽增大而增大，且当 $1 <= p <= q$ 时有 $op("PW")_B^q subset op("PW")_B^p$；$B<0$ 时它只含零元。整代表满足指数型估计 $abs(tilde(f)(z)) <= C e^(2 pi B abs(op("Im") z))$，沿实轴在无穷远处趋于零，并由它在实轴上的取值唯一确定 $f$。空间 $op("PW")_B^1$ 对实平移、伸缩与逐点乘法封闭；采样集总是唯一集。

整函数方法给出显式元素。若整函数 $H$ 满足 $abs(H(z)) <= C e^(2 pi B abs(op("Im") z)) / (1 + abs(z)^2)$，则 $H$ 是 $op("PW")_B^1$ 中某个元素的整代表。若 $g in op("PW")_B^1$ 在实零点 $a$ 处消失，则 $g(z)/(z-a)$ 仍属于 $op("PW")_B^1$，由此可以把一个实零点换成任意另一个实点。

#theorem[Beurling 采样定理][
设 $X subset bb(R)$ 一致离散，$B>0$。则 $X$ 是 $op("PW")_B^1$ 的采样集，当且仅当 $2B < D^(-)(X)$。
]
#proof[充分性把采样不等式化为指数函数族在 $op("PW")_B^1$ 上的框架条件。必要性取逆否命题：若 $D^(-)(X) <= 2B$，反复二分并平移窗口可使密度严格下降，再以局部化的 sinc 乘积构造出在采样集之外取得任意大值的整代表。]

于是当 $0 < b < (2B)^(-1)$ 时，格 $b bb(Z)$ 是 $op("PW")_B^1$ 的采样集，而 $b >= (2B)^(-1)$ 时不是；超临界情形下它还是每个 $op("PW")_B^p$ 的唯一集。采样性质对带宽的增大是稳定的：若 $X$ 是 $op("PW")_B^1$ 的采样集，则存在 $epsilon > 0$，使它仍是 $op("PW")_(B+epsilon)^1$ 的采样集。

高维情形考虑 $bb(R)^d$ 中的一致离散集 $Lambda$。称 $Lambda$ 的覆盖半径至多为 $rho$，若每个点到 $Lambda$ 的距离都不超过 $rho$；可分度量空间中的一致离散集可数。对可测集 $E$ 与 $lambda in Lambda$，令 $e_lambda(x) = e^(2 pi i lambda dot x)$ 在 $E$ 上的限制为指数函数族。

#theorem[Beurling 多维指数框架定理][
设 $Lambda subset bb(R)^d$ 一致离散，覆盖半径 $rho < pi/2$。则对闭单位球内的任意可测集 $E$，指数函数族 $(e_lambda)_(lambda in Lambda)$ 构成 $L^2(E)$ 的希尔伯特框架，其框架界 $0 < A <= B$ 只依赖于 $d$、$rho$ 与 $Lambda$。
]
#proof[上界来自闭球上带限积分的 Plancherel 型估计与一致离散性。下界依赖 Szegő 的相位不等式：若 $g(t) = integral a(p) e^(i t s(p)) dif nu(p)$，其中 $abs(s(p)) <= sigma$，且 $abs(g(t)) <= M$ 处处成立，则 $g(0)$ 由 $g$ 的整体大小控制；结合覆盖半径 $rho$ 下的余弦采样估计与 $sigma rho < pi/2$ 即得框架下界。]

这些假设都是尖锐的。伸缩格 $(pi/(2 sqrt(d))) bb(Z)^d$ 一致离散且覆盖半径至多 $pi/4$，给出正例；在 $d=1$ 时，分别去掉覆盖半径条件、频率集合的限制或一致离散性，都有显式的 $Lambda$ 不生成闭单位球上平方可积函数空间的框架。
最后考虑实三角级数。设 $l>0$，$c_0, c_k, d_k in bb(R)$，第 $N$ 段部分和为
$ S_N(x) = c_0/2 + sum_(k=1)^N (c_k cos(k pi x/l) + d_k sin(k pi x/l)) $，
其系数可由 $[-l,l]$ 上的余弦、正弦积分取回。

#theorem[Cantor–Lebesgue 定理][
设 $l>0$，$u<v$。若对每个 $x in (u,v)$ 都有 $c_k cos(k pi x/l) + d_k sin(k pi x/l) -> 0$（$k -> infinity$），则 $c_k -> 0$ 且 $d_k -> 0$。特别地，若部分和 $S_N$ 在 $(u,v)$ 上逐点收敛，则同样结论成立。
]
#proof[把第 $k$ 项写成振幅 $sqrt(c_k^2 + d_k^2)$ 乘以某个相位的余弦。若振幅不趋于零，则沿子列用黎曼的形式二次积分把级数换成绝对可积的权函数，再用局部化引理把积分限制到区间内部，得到与逐点收敛相矛盾的积分估计。]

由 $c_k, d_k -> 0$ 可知，带权级数 $sum_(k>=1) (l/(k pi))^2 (c_k cos(k pi x/l) + d_k sin(k pi x/l))$ 一致收敛，它与 $c_0 x^2/4$ 一起给出黎曼的形式二次积分，其振荡部分连续并以 $2l$ 为周期。由此得到 Cantor 唯一性定理：逐点收敛到零的三角级数必为零级数。

== 圆周 Fourier 延拓、投影常数与连续小波

设 $bb(T) = bb(R) slash (2 pi bb(Z))$ 为赋弧长测度的圆周，$kappa(w) = (cos w, sin w)$ 为单位圆周的标准参数化。对 $f in L^2(bb(T))$，以 $hat(f)(k)$ 记其 Fourier 系数，以 $e_k(w) = e^(i k w)$ 记第 $k$ 个特征。

#definition[圆周 Fourier 延拓][
  对 $x in bb(R)^2$ 令
  $ cal(E) f (x) = integral_(bb(T)) f(w) e^(- i chevron.l x, kappa(w) chevron.r) dif w , $
  并称 $lr(\{ k in bb(Z) | hat(f)(k) != 0 \})$ 为 $f$ 的频谱。
]

Cauchy–Schwarz 不等式给出一致界 $norm(cal(E) f (x)) <= sqrt(2 pi) norm(f)_(L^2)$。单个模式可以精确求出：
$ cal(E) e_k (r cos phi, r sin phi) = 2 pi (-i)^k e^(i k phi) J_k(r) , $
其中 $J_k$ 为 $k$ 阶 Bessel 函数；又 $abs(J_k(r)) <= C / sqrt(r)$（$r >= 1$），故六次径向积分 $integral_0^infinity J_0(r)^6 r dif r$ 收敛且严格为正。若 $p = sum_(k in S) c_k e_k$ 为有限三角多项式，则 $integral_(bb(T)) norm(p)^2 = 2 pi sum_(k in S) norm(c_k)^2$，而 $norm(cal(E) p)_(L^6(bb(R)^2))^6$ 展开为按公共三重和分组的六重 Bessel 模式之和；特别地，常数函数满足
$ integral_(bb(R)^2) norm(cal(E) c (x))^6 dif x = (2 pi)^7 norm(c)^6 integral_0^infinity J_0(r)^6 r dif r . $
单位圆上的尖锐延拓猜想断言，对任意 $f in L^2(bb(T))$ 都有
$ integral_(bb(R)^2) norm(cal(E) f (x))^6 dif x <= (2 pi)^4 (integral_0^infinity J_0(r)^6 r dif r) (integral_(bb(T)) norm(f(w))^2 dif w) , $
且常数函数取等。借助对称 Fourier 部分和的 $L^2$ 收敛与 Fatou 引理，这一估计可由多项式情形定量地推广到一般函数：若支集含于某个有限集的多项式都满足可改进为减去谱亏损项 $delta sum_(k != 0) norm(c_k)^6$ 的版本，则同一版本对所有 $f in L^2(bb(T))$ 成立；当 $delta > 0$ 时，等号迫使全部非零 Fourier 系数消失，因而极值函数恰为常数。

设 $G$ 为紧交换拓扑群，$hat(G)$ 为其特征群。对有限集 $Lambda subset hat(G)$，以 $C_Lambda(G)$ 记由 $gamma in Lambda$ 张成的三角多项式子空间，以 $D_Lambda(x) = sum_(gamma in Lambda) gamma(x)$ 记 Dirichlet 核，以 $S_Lambda f = sum_(gamma in Lambda) hat(f)(gamma) gamma$ 记 Fourier 部分和算子。特征在 $C(G, bb(C))$ 中线性无关，故 $dim C_Lambda(G) = abs(Lambda)$；三角多项式在 $C(G, bb(C))$ 中一致稠密。

#theorem[Berman–Marcinkiewicz–Rudin 公式][
  记 $lambda_(bb(C))(C_Lambda(G))$ 为 $C_Lambda(G)$ 在 $C(G, bb(C))$ 中的投影常数，则
  $ lambda_(bb(C))(C_Lambda(G)) = norm(S_Lambda) = integral_G norm(D_Lambda(x)) dif mu_G (x) . $
  此外 $integral_G norm(D_Lambda)^2 dif mu_G = abs(Lambda)$，因而 $integral_G norm(D_Lambda) dif mu_G <= sqrt(abs(Lambda))$；$S_Lambda$ 也是与左平移表示交换的、值域为 $C_Lambda(G)$ 的唯一连续线性收缩。
]

#proof[
  由卷积公式 $(S_Lambda f)(x) = integral_G f(x y^(-1)) D_Lambda(y) dif mu_G(y)$，取符号适当的一致连续函数可得范数的下界，上界由三角不等式直接得到；唯一性则由特征的一维性与线性无关性推出。
]

投影常数在乘积群上具有乘法性：若 $E_i subset hat(G_i)$ 有限，$E = times.o.big_i E_i$ 为张量谱，则 $lambda_(bb(C))(C_E(product_i G_i)) = product_i lambda_(bb(C))(C_(E_i)(G_i))$；取循环特征的幂谱便得到相应的一维分解。

回到圆周。记单侧指数和 $P_N(x) = sum_(n=0)^(N-1) e^(i n x)$，则
$ norm(P_N(x))^2 = frac(lr((sin(N x / 2)))^2, lr((sin(x / 2)))^2) quad (x in.not 2 pi bb(Z)) , $
并且 $norm(P_N(x)) <= N$，当 $N >= 2$ 时等号成立当且仅当 $x in 2 pi bb(Z)$。

#proposition[主瓣上的增益亏损][
  令 $G_N(x) = norm(P_N(x))^2 / N$，$L_N(x) = N - G_N(x)$。则 $L_N$ 在主瓣 $lr([0, pi / N])$ 上单调，$N >= 2$ 时严格递增；对一切 $N > 0$ 与 $x in bb(R)$，
  $ 0 <= L_N(x) <= frac(N^3, 12) x^2 , quad abs(L_N(x) - frac(N^3, 12) x^2) <= frac(N, 12) x^2 + frac(N^5, 360) x^4 , $
  从而 $lim_(x -> 0) frac(L_N(x), x^2) = frac(N (N^2 - 1), 12)$。
]

在实直线上取酉 Fourier 变换 $hat(psi)(xi) = (2 pi)^(-1/2) integral_(bb(R)) psi(x) e^(- i xi x) dif x$，它在 $L^1(bb(R)) inter L^2(bb(R))$ 上满足 Plancherel 恒等式。对这样的 $psi$，定义可容许常数
$ C_psi = 2 pi integral_(bb(R)) frac(norm(hat(psi)(xi))^2, abs(xi)) dif xi in [0, infinity] , $
并称 $C_psi < infinity$ 的 $psi$ 为可容许小波。可容许性要求零均值：若 $psi in L^1(bb(R))$ 且 $C_psi < infinity$，则 $hat(psi)(0) = 0$，即 $integral_(bb(R)) psi(x) dif x = 0$；反之，均值非零时 $C_psi = infinity$。零均值并满足 Daubechies 的充分条件时可容许；奇 Haar 小波给出 $L^2$ 归一化的可容许小波，而 $(0, 1)$ 的特征函数表明可积且平方可积并不蕴含可容许。

对 $a > 0$、$b in bb(R)$，子小波为 $psi^(a, b)(x) = a^(-1/2) psi((x - b) / a)$，连续小波变换为 $(T_psi f)(a, b) = integral_(bb(R)) f(x) psi^(a, b)(x) dif x$，复值情形取共轭。子小波保持 $L^2$ 范数，故 Cauchy–Schwarz 不等式给出 $abs((T_psi f)(a, b)) <= norm(f)_2 norm(psi)_2$；在频域一侧，$(T_psi f)(a, b)$ 是 $sqrt(2 pi) sqrt(a) hat(f)(omega) overline(hat(psi)(a omega))$ 的逆 Fourier 变换。

#theorem[小波变换的极值性][
  设 $psi in L^1(bb(R)) inter L^2(bb(R))$ 且 $integral_(bb(R)) psi(x)^2 dif x = 1$，又 $c > 0$、$a_0 > 0$、$b_0 in bb(R)$。则
  $ (T_psi (c psi^(a_0, b_0)))(a, b) <= c , $
  且等号仅在 $(a, b) = (a_0, b_0)$ 处成立。
]

#proof[
  不等式由 Cauchy–Schwarz 不等式与子小波的 $L^2$ 范数不变性得到；等号要求两个 $L^2$ 函数成比例，再由平移与伸缩的唯一性确定参数。
]

设 $V$ 为有限维实内积空间。$L^1(V, bb(C))$ 关于卷积与对合 $f^star(v) = overline(f(-v))$ 构成交换非含幺 Banach 星代数，Young 不等式给出 $norm(a * b) <= norm(a) norm(b)$。Fourier 变换是到 $C_0(V, bb(C))$ 的压缩非含幺星代数同态且为单射，其值域 $W_0(V)$ 称为连续 Wiener 代数；当 $V$ 非平凡时，$W_0(V)$ 无单位元，在 $C_0(V, bb(C))$ 中不闭，且为真子代数。在单位化代数中，Gelfand 特征恰为把 $(c, a)$ 送到 $c$ 的无穷远特征与把 $(c, a)$ 送到 $c + hat(a)(xi)$ 的 Fourier 特征，而 $a$ 的谱为 $hat(a)(V) union \{0\}$。由此得到保持零点的 Wiener–Lévy 定理：若 $F$ 在该谱的邻域上全纯且 $F(0) = 0$，则复合函数仍属于 $W_0(V)$。

最后设 $E$ 为赋 Lebesgue 测度的有限维实内积空间。对方向 $y in E$，方向 Hilbert 变换 $H_y$ 是符号 $m_y^("dir")(xi) = - i op("sgn") chevron.l xi, y chevron.r$ 所对应的 $L^2(E)$ Fourier 乘子。以 $gamma_E$ 记标准高斯测度，高斯旋转恒等式给出
$ integral_E op("sgn") chevron.l v, y chevron.r y dif gamma_E (y) = sqrt(frac(2, pi)) frac(v, norm(v)) , $
其中 $v = 0$ 时两边均为零；因此 Riesz 符号可写成方向符号的高斯平均 $m_v(xi) = sqrt(frac(pi, 2)) integral_E chevron.l y, v chevron.r m_y^("dir")(xi) dif gamma_E (y)$。利用一维 Hilbert 变换的 $L^p$ 有界性、线性等距下的等变性以及沿 $E tilde.eq bb(R) times bb(R)^(n-1)$ 的正交切片，对每个 $1 < p < infinity$ 存在只依赖于 $p$ 的常数 $h_p$，使一切维数与一切方向 $y$ 都有
$ norm(H_y f)_(L^p(E)) <= h_p norm(f)_(L^p(E)) . $

== 离散谱集、指数基与算子值谱分解

设 $G$ 为交换群，记 $hat(G)_u$ 为 $G$ 上取值于单位圆的特征标所成的群。对有限集 $Omega subset G$ 与特征标 $chi$，归一化特征向量
$ e_(Omega, chi)(x) = abs(Omega)^(-1/2) chi(x) $
是 $ell^2(Omega)$ 中的单位向量，两个这样的向量之内积为
$ abs(Omega)^(-1) sum_(x in Omega) overline(chi_1(x)) chi_2(x) $。

#definition[离散谱对][设 $Omega subset G$ 有限非空，$Lambda subset hat(G)_u$ 有限。若 $lr({ e_(Omega, chi) | chi in Lambda })$ 是 $ell^2(Omega)$ 的标准正交基，则称 $(Omega, Lambda)$ 为离散谱对，并称 $Omega$ 为离散谱集。]

#theorem[谱对的刻画][设 $Omega subset G$ 有限非空，$Lambda subset hat(G)_u$ 有限。则 $(Omega, Lambda)$ 为离散谱对当且仅当 $abs(Lambda) = abs(Omega)$ 且
$ sum_(x in Omega) overline(chi_1(x)) chi_2(x) = abs(Omega) delta_(chi_1, chi_2) quad (chi_1, chi_2 in Lambda) $。
若 $iota$ 有限非空，$p : iota -> G$ 单射，$c : iota -> hat(G)_u$，则特征求值矩阵 $M_(j k) = c_j(p_k)$ 为复 Hadamard 矩阵当且仅当 $lr({p_k | k in iota})$ 与 $lr({c_j | j in iota})$ 构成离散谱对。]

#proof[第一部分是有限维空间中的正交性判别：个数等于维数的标准正交族必为基。第二部分把矩阵不同行的正交性翻译成特征标在 $p(iota)$ 上的正交关系。]

谱对在平移 $a + Omega$、特征标逐点乘以一个固定特征标、群同构搬运以及直和补零 $Omega times lr(\{0\})$ 之下保持不变；若 $Omega$ 含于子群 $H$，则把特征标限制到 $H$ 仍得到 $H$ 中的谱对。在有限环面 $(bb(Z)\/q bb(Z))^iota$ 上，$x |-> exp(2 pi i (xi dot x)/q)$ 给出全部特征标，因而全集与它们构成谱对。反之，若 $Omega$ 以平移铺满有限群 $G$，则 $abs(Omega)$ 整除 $abs(G)$。

转到欧氏空间。设 $Omega subset bb(R)^d$ 可测且测度有限。对 $xi in bb(R)^d$ 令 $e_xi(x) = exp(2 pi i chevron.l xi, x chevron.r)$，则 $norm(e_xi)^2 = abs(Omega)$，而两指数函数的内积为
$ integral_Omega exp(2 pi i chevron.l xi_2 - xi_1, x chevron.r) dif x $。

#definition[指数 Riesz 基][设 $Lambda subset bb(R)^d$。若存在 $0 < A <= B$，使对任意有限集 $Lambda_0 subset Lambda$ 与任意标量族 $(c_xi)$ 有
$ A sum_(xi in Lambda_0) abs(c_xi)^2 <= norm(sum_(xi in Lambda_0) c_xi e_xi)^2 <= B sum_(xi in Lambda_0) abs(c_xi)^2 $，
且 $lr({e_xi | xi in Lambda})$ 的闭线性张成等于 $L^2(Omega)$，则称该指数族为 $L^2(Omega)$ 的 $(A, B)$-Riesz 基。]

指数 Riesz 基的界在平移 $Omega$、给每个向量乘以单位模数复数时不变，在各向同性伸缩 $c Omega$ 与频率 $c^(-1) Lambda$ 下乘以 $abs(c)^d$。整数格 $bb(Z)^d$ 给出中心立方体与单位立方体上的标准正交基。

#theorem[域极限定理][设可测集 $D_n subset Omega$ 从内外两侧单调逼近可测集 $D subset Omega$，即 $D_n inter D arrow.t D$ 且 $D_n union D arrow.b D$ 几乎处处成立。设 $g_i in L^2(Omega)$，$I_n subset iota$ 为递增的指标集，且 $lr({g_i | i in I_n})$ 限制到 $L^2(D_n)$ 后是 $(alpha_0, beta_0)$-Riesz 基。则限制族 $lr({g_i |_D | i in union.big_n I_n})$ 是 $L^2(D)$ 的 $(alpha_0, beta_0)$-Riesz 基。]

#proof[限制算子 $L^2(Omega) -> L^2(D_n)$ 是压缩的，故上界直接取极限；下界由内逼近与范数的单调收敛得到，完备性由外逼近的稠密性得到。]

若指数族是 $L^2(Omega)$ 上的 Riesz 序列，则频率必一致分离，因而收敛的频率列不能生成 Riesz 序列。

再看距离集。称 $E subset bb(R)^d$ 有正上球密度，如果存在 $c > 0$，使任意大的球 $B(x, R)$ 满足 $c abs(B(x, R)) <= abs(E inter B(x, R))$；对点集相应地考虑计数密度。

#theorem[大距离定理][设 $d >= 2$。若可测集 $E subset bb(R)^d$ 有正上球密度，则存在 $R_0$，使每个 $t >= R_0$ 都能写成 $t = norm(x - y)$，$x, y in E$。若 $Lambda$ 有正上球计数密度且 $C$-一致离散，则对 $0 < epsilon <= C/2$，开加厚 $Lambda + B(0, epsilon)$ 实现所有充分大的距离。]

#proof[取含于大球内的有限测度子集 $S subset E$，指示函数的 Fourier 变换之模平方的自相关给出 $abs(S inter (y + S))$。若某距离 $t$ 未被实现，则该函数与球面测度的 Fourier 变换正交，这与尺度不变的低频能量下界矛盾；最后令 $S$ 增大逼近 $E$。]

加厚集的距离集恰为与原距离集相距小于 $2 epsilon$ 的非负实数。维数条件是尖锐的：一维时整数格的加厚虽有正上球密度，却漏掉全部半整数距离。

实 Fourier 级数方面，在 $[0, T]$ 上令 $omega_n = 2 pi n / T$，并以 $S_N[f]$ 记 $N$ 阶实三角部分和。若 $f$ 的导数可积且 $f(T) = f(0)$，则 $S_N[f'] = (S_N[f])'$；若 $f(T) != f(0)$，则 $S_N[f]$ 不可能在 $[0, T]$ 上一致收敛到 $f$，而在内点可微处仍逐点收敛。单位圆上的角向 $C^(kappa, alpha)$ 空间对逐点乘法构成 Banach 代数，对称 Laurent 截断与角向求导可交换。

最后考虑算子值符号。设 $H$ 为复 Hilbert 空间，$p(z) = sum_(k=-n)^n p_k z^k$ 为系数取自 $cal(B)(H)$ 的 Laurent 多项式，其 Toeplitz 算子 $T_p$ 是双向 Laurent 算子在 Hardy 子空间上的压缩。

#theorem[算子值 Fejér–Riesz 定理][若对单位圆上每个 $z$ 有 $p(z) >= 0$，则存在算子多项式 $q(z) = sum_(k=0)^n q_k z^k$，使 $p(z) = q(z)^dagger q(z)$，并且 $T_q^dagger T_q = T_p$。]

#proof[把符号嵌入双向移位的 Laurent 算子表示，正性经有限维算子块 UL Cholesky 分解化为 Gram 分解；解析符号的 Toeplitz 算子具有乘法性，由此得到分解并验证 $q$ 的外性。]

标量情形中，若进一步要求 $q$ 在开单位圆内无零点且 $q(0) > 0$，则分解唯一；此时 $T_q$ 的值域在 $ell^2(bb(N))$ 中稠密，而 $q(z) = z$ 说明无零点条件不可省。等距算子 $V$ 若满足 $inter.big_k op("Ran") V^k = lr(\{0\})$，则 $V$ 酉等价于 $ell^2(bb(N), cal(W))$ 上的单侧移位，其中 $cal(W) = (op("Ran") V)^perp$ 是游荡子空间。右半平面的 $H^1$ 函数可分解为两个 $H^2$ 函数之积，其边界迹落在支集在 $(0, infinity)$ 内的 Paley–Wiener 空间中。

== 截断双曲抛物面上的傅里叶延拓、解耦与幂等测度

设 $m >= 1$，环境维数 $d = m + 1$。对符号向量 $v in lr(\{-1, 1\})^m$，令 $Q_v (xi') = sum_(i=1)^m v_i xi'_i^2$，其抛物提升为 $Lambda_v (xi') = (xi', Q_v (xi'))$。以单位立方体为参数域，$cal(H)_v^m = lr(\{ Lambda_v (xi') | xi' in [0, 1]^m \})$ 称为截断双曲抛物面。其梯度为 $(2 v_i xi'_i)_i$，二阶导数为对角阵 $op("diag")(2 v_1, dots, 2 v_m)$，故高斯曲率在参数域上处处非零，而 $Q_v$ 的三阶导数为零。

#definition[各向异性邻域分割][对 $delta >= 0$，记 $cal(N)_delta (cal(H)_v^m)$ 为 $cal(H)_v^m$ 的闭 $delta$-邻域。给定 $alpha in [0, 1]^m$、$R >= 1$ 与整格点 $c in bb(Z)^m$，令
$ B_(alpha, R)(c) = product_(i=1)^m [c_i R^(-alpha_i), (c_i + 1) R^(-alpha_i)] $
并定义切片 $theta_(alpha, R)(c) = (B_(alpha, R)(c) times bb(R)) inter cal(N)_(R^(-1)) (cal(H)_v^m)$。所有非空切片构成有限族 $Gamma_alpha (R^(-1))$。]

#theorem[网格分割的覆盖与计数][非空切片之并恰为 $cal(N)_(R^(-1)) (cal(H)_v^m)$，不同切片的交为勒贝格零测集，且其基数不超过 $5^m product_(i=1)^m R^(alpha_i)$。此外，若 $xi$ 属于该邻域，则其水平坐标落在 $[-delta, 1 + delta]^m$ 内，而竖直偏差满足 $abs(xi_d - Q_v (xi')) <= (1 + 3 sqrt(m)) delta$。]

#proof[水平方向的格点计数与竖直方向的邻域比较给出覆盖与基数界；切片内部的边界只有零测集，故几乎处处互不相交。]

#definition[延拓算子][对可测集 $U subset bb(R)^m$ 与 $f in L^1 (U)$，定义
$ E_(U, v) f (x) = integral_U e^(2 pi i lr(chevron.l x, Lambda_v (xi') chevron.r)) f (xi') dif xi' . $
当 $U = [0, 1]^m$ 时简记为 $E_v$。]

双曲抛物面限制猜想断言：对每个 $p > 2 + 2/m$，存在常数 $C$ 使 $norm(E_v f)_(L^p (bb(R)^(m+1))) <= C norm(f)_(L^p ([0, 1]^m))$ 对一切符号向量 $v$ 成立。延拓算子在固定的时间切片上等于截断并调制后的轮廓函数的逆傅里叶变换，由此得到下面的端点结论与平面情形。

#proposition[端点与平面情形][对任意 $U$ 与 $v$，$E_(U, v)$ 是 $L^1 (U) arrow L^infinity (bb(R)^(m+1))$ 的有界算子，范数不超过 $1$；在单位立方体上 $E_v$ 对 $L^infinity$ 亦有界。反之，$(2, 2)$ 型估计对一切 $m$ 与 $v$ 均不成立。当 $m = 1$ 时，对每个 $p > 4$ 与任意符号 $v$，$E_v$ 满足 $L^p ([0, 1]) arrow L^p (bb(R)^2)$ 估计，范数不超过 $lr((2 (p - 2) / (p - 4)))^((p - 2) / (2 p))$，故一维限制猜想成立。]

#proof[端点界由积分的绝对值估计给出；$(2, 2)$ 的失败由时间切片上的普朗歇雷恒等式与常值轮廓不属于 $L^2$ 推出。平面情形先对正号抛物线建立带显式常数的估计，再利用符号取反的不变性。]

以 $alpha = (1/2, dots, 1/2)$ 分割 $R^(-1)$-邻域，得到尺度为 $R^(-1/2)$ 的抛物帽。

#theorem[解耦不等式][设 $1 <= m$，$2 <= p <= 2 + 4/m$，$epsilon > 0$，$R >= 1$。若 $F in L^2 (bb(R)^(m+1))$ 的傅里叶支集含于 $cal(N)_(R^(-1)) (cal(H)_v^m)$，并按上述分割写成 $F = sum_c F_c$，则存在仅依赖于 $m$、$p$、$epsilon$ 的常数 $C_epsilon$ 使
$ norm(F)_(L^p (bb(R)^(m+1))) <= C_epsilon R^epsilon lr(( sum_c norm(F_c)_(L^p (bb(R)^(m+1)))^p ))^(1/p) . $
]

#proof[将 $cal(N)_(R^(-1))$ 中的频率按抛物帽分组，利用单位立方体上的曲率非零与 $C^3$ 范数的一致界，通过局部化、切片延拓与有界重叠的频率重铺归纳得到临界范围。]

若改用 $alpha = (1, dots, 1)$，即尺度为 $R^(-1)$ 的小帽，则在限制猜想成立的假设下，对 $2 <= p <= 2 + 2/m$ 有相应的 $ell^p (L^p)$ 解耦不等式；结合平面限制定理，$m = 1$ 时该小帽解耦无条件成立。

在紧阿贝尔群 $G$ 上，积分给出正则复 Borel 测度与 $C(G, bb(C))$ 上有界线性泛函之间的等距同构。测度 $mu$ 的傅里叶–斯蒂尔杰斯变换定义为 $hat(mu)(gamma) = mu (overline(gamma))$；若其值恒属于 $lr(\{0, 1\})$，则称 $mu$ 为幂等测度。

#theorem[幂等测度定理][设 $G$ 为紧 Hausdorff 阿贝尔群，$mu$ 为其上的有限复 Radon 测度。若 $hat(mu)$ 取整数值，则 $mu$ 是有限个整数系数线性组合，其每一项是特征标调制下的闭子群归一化 Haar 测度。特别地，若 $mu$ 幂等，则 $lr(\{ gamma | hat(mu)(gamma) = 1 \})$ 属于余集环；反之，余集环中的任意子集均可由某个幂等测度如此实现。]

#proof[对全变差固定的泛函作弱\* 邻域内的刚性估计，在特征标调制的凸包中取范数极小元，再提取关于闭子群 Haar 测度的绝对连续部分；归纳即得整数值情形，幂等情形为其特例。]

#example[实直线的 Bohr 紧化][把离散实直线群紧化所得的群，其对偶群由求值特征标 $t |-> (chi |-> chi(t))$ 给出，实直线在其中的像稠密。函数 $F : bb(R) -> bb(C)$ 是某个范数不超过 $M$ 的测度的傅里叶–斯蒂尔杰斯变换，当且仅当对每个有限支撑的复数列 $a$ 都有
$ norm(sum_t a_t F(t)) <= M sup_(x in bb(R)) norm(sum_t a_t e^(2 pi i x t)) . $
由此，与余集环定理结合，可刻画实直线上可实现为幂等测度指示集的集合。]

== 非谐指数族、Dirichlet–Jordan 判别与 Bessel 型积分

对 $T>0$ 与 $mu in bb(R)$，记 $e_mu(t)=exp(-i mu t)$，并把它看作 $L^2([0,T],bb(C))$ 中的元素，其范数平方等于 $T$。若 $(mu_i)$ 是 $delta$-分离的，则任意有限和满足一致的合成估计：令 $L=2T+4pi/delta$，有
$ norm(sum_(i in F) c_i e_(mu_i))^2 <= (4 sqrt(2) L)/pi sum_(i in F) abs(c_i)^2. $
因此正的一致间距已保证指数族在每个有限区间上构成 Bessel 族。

#definition[频率间距][设 $(mu_i)_(i in I)$ 为实数族。其一致间距为 $gamma_0 = inf_(i != j) abs(mu_i - mu_j)$；其渐近间距为 $gamma = sup_S inf_(i,j in.not S, i != j) abs(mu_i - mu_j)$，其中 $S$ 取遍 $I$ 的有限子集。]

渐近间距不小于一致间距；两者在重新编号下不变，并沿单射指标映射反向单调。一致间距为正的族必为单射，而单射整数值族的一致间距与渐近间距均不小于 $1$。

#theorem[Ingham–Haraux 定理][设 $T>0$，实数族 $(mu_i)$ 的一致间距为正，且其渐近间距 $gamma$ 满足 $2pi<T gamma$。则 $(e_(mu_i))_(i in I)$ 是 $L^2([0,T],bb(C))$ 中的 Riesz 序列。特别地，条件 $2pi<T gamma_0$ 已足够。]

#proof[删去有限个频率后应用经典 Ingham 定理，再把被删去的频率逐个添回；关键步骤是证明新添的指数不属于已有族的闭线性张成，这由一致间距与一个定量的线性无关性引理给出。]

设 $H_(T,mu)$ 为指数族的闭线性张成。在上述条件下，$H_(T,mu)$ 中存在唯一的双正交族 $(q_i)$，满足 $chevron.l q_i, e_(mu_j) chevron.r = delta_(i j)$；它本身是 Riesz 序列，范数一致有界，并与 $(e_(mu_i))$ 一起构成 $H_(T,mu)$ 的 Riesz 基。条件是尖锐的：整数频率在 $T=pi<2pi$ 时甚至不是极小族，因为偶数频率已经张成稠密子空间；而取 $mu_0=1/2$、$mu_n=n$（$n != 0$）时，一致间距为 $1/2$、渐近间距为 $1$，在 $T=3pi$ 处经典条件失效，上述定理却仍然适用。

定量形式依赖帐篷核 $w(t)=max(1-abs(t),0)$，其 Fourier 变换为 $op("sinc")^2(pi eta)$。对 $delta$-分离的有限频率族，有
$ sum_(j,k in S) op("sinc")^2(pi(xi_j-xi_k)) <= 1+1/(3delta^2). $

#theorem[定量 Ingham 不等式][设 $delta>0$，$(xi_k)_(k in S)$ 为有限 $delta$-分离频率族，$(c_k)$ 为复系数。则对任意 $h in bb(R)$，
$ integral_h^(h+1) norm(sum_(k in S) c_k exp(2 pi i xi_k t))^2 dif t <= 2(1+1/(3delta^2)) sum_(k in S) abs(c_k)^2. $
若 $delta>1$，则反向不等式成立，其常数在 $1<delta<=2$ 时可取 $(pi^2/8)((delta^2-1)/delta^3)$，在 $delta>2$ 时可取 $pi^2/64$。]

#proof[上界由帐篷核的 Fourier 变换展开平方和得到；下界用 Ingham 的余弦窗 $u(eta)=cos(pi eta)$（支集为 $[-1/2,1/2]$）的 Fourier 变换 $W$ 构造变号检验函数 $psi_delta(t)=((delta/2)^2-t^2)abs(W(t))^2$，它在 $abs(zeta)>=1$ 处的 Fourier 变换为零，且全积分为 $(delta^2-1)/8$。]

当 $delta>=1$ 时，上界给出较简的常数 $2(delta+1)/delta$；负指数的相应版本同样成立。亚临界情形是尖锐的：对任意 $0<delta<1$ 与 $C>0$，存在有限 $delta$-分离频率族及非零系数，使任何形如 $C sum_k abs(c_k)^2$ 的一致下界都不成立。

下面转向 Fourier 级数的逐点收敛。设 $f$ 取值于完备赋范空间并在 $[a,b]$ 上有界变差，则 $f$ 在每点都有左右极限；右连续时累计变差在端点附近趋于零，而 $f$ 连续时累计变差在 $[a,b]$ 上连续，子区间上的变差关于区间位置一致地小。逐段 $C^1$、Lipschitz 条件，以及在一点两侧可微且导数有有限单侧极限，都保证有界变差。振荡积分的 Bonnet–Dirichlet 估计表明：若 $g$ 在 $[0,eta]$ 上有界变差，则 $integral_0^eta g(t) sin(omega t)/t dif t$ 被只依赖于 $abs(g(0))$ 与 $g$ 的全变差的常数控制，实值情形可取 $pi+4$。

#theorem[Dirichlet–Jordan 判别][设 $T>0$，$f$ 为周期 $T$ 的可积函数，$x_0 in bb(R)$。若 $f$ 在 $x_0$ 附近有界变差，则对称 Fourier 部分和 $S_N f(x_0)$ 收敛于 $(f(x_0+)+f(x_0-))/2$；若 $f$ 在 $x_0$ 处连续，则收敛于 $f(x_0)$。若 $f$ 连续且在一个周期上有界变差，则 $S_N f$ 一致收敛于 $f$。]

#proof[把部分和与目标值之差写成对称 Dirichlet 积分，余项由正则化的余割函数 $r_T(u)=1/(T sin(pi u/T))-1/(pi u)$（在 $0$ 处取 $0$，在 $[0,T/2]$ 上非负且不超过 $(pi^2/(12T^2))u$）控制，再用 Bonnet–Dirichlet 估计。]

在对称区间 $[-L,L]$ 上，系数为 $a_n=(1/L) integral_(-L)^L f(x)cos(n pi x/L) dif x$（正弦系数类似），部分和为 $S_(L,N)f=a_0/2+sum_(n=1)^N (a_n cos(n pi x/L)+b_n sin(n pi x/L))$。若 $f$ 在 $[-L,L]$ 上连续、有界变差且 $f(-L)=f(L)$，则一致收敛；若端点不等，则一致收敛不可能。典型例子是 $f(x)=x$：其 Fourier 级数在内点收敛于 $x$，在端点 $plus.minus L$ 收敛于跳跃中点 $0$；半周期阶梯函数的级数在跳跃点收敛于 $1/2$。

Kaiser–Bessel 窗给出另一类具有精确 Fourier 变换的紧支光滑权。记 $op("sincSq")(w)=sum_(m>=0)(-1)^m w^m/(2m+1)!$，则 $op("sincSq")(x^2)=op("sinc")(x)$，且 $op("sincSq")(-y^2)=sinh y/y$。

#proposition[Kaiser–Bessel 窗][设 $b>0$、$delta>0$，令 $k_(b,delta)(t)=b/(delta sinh b) I_0(b sqrt(1-(2t/delta-1)^2))$（在 $[0,delta]$ 之外取零）。则 $k_(b,delta)$ 在全直线上可积且积分为 $1$，并且
$ integral_(-infinity)^(infinity) k_(b,delta)(t) exp(i omega t) dif t = b/sinh b exp(i delta omega/2) op("sincSq")((delta omega/2)^2-b^2). $
取 $b=log(1/epsilon)$（$0<epsilon<1$）时，对 $theta>1$ 及满足 $2b/(delta sqrt(1-theta^(-2)))<=abs(omega)$ 的 $omega$，该积分的绝对值不超过 $4 log(1/epsilon) theta epsilon/((1-epsilon^2) delta abs(omega))$，且此界在适当参数下取等。]

#proof[先计算 $integral_(-1)^1 I_0(b sqrt(1-u^2)) exp(i z u) dif u = 2 op("sincSq")(z^2-b^2)$，再作平移与伸缩；高频界由 $op("sincSq")$ 的双曲下界与相应的渐近估计得到。]

由 $k_(b,delta)$ 积分得到的累积函数 $B(t)=integral_0^t k_(b,delta)(tau) dif tau$ 全局连续、单调不减，满足反射恒等式 $B(delta-t)=1-B(t)$，并在 $(0,delta)$ 内实解析。

最后是 Bessel 型函数的积分表示。记 $I_nu$、$J_nu$、$K_nu$ 分别为第一类修正、第一类与第二类修正 Bessel 函数。对 $-1<nu$、$x>=0$ 有 $abs(J_nu(x))<=I_nu(x)$。

#theorem[Gegenbauer–Sonine 积分表示][设 $0<x$，$-1<nu$，且 $nu+3/2<2op("Re")rho$。则
$ integral_0^(infinity) exp(-x cosh t) cosh((nu-rho+1)t) dif t = (2/x)^(rho-1) op("Gamma")(rho) integral_0^(infinity) y^(nu+1) J_nu(x y)(1+y^2)^(-rho) dif y. $
此外，对 $0<x$、$0<t$、$-1<nu$ 有 Weber 积分 $integral_0^(infinity) y^(nu+1) I_nu(x y) exp(-t y^2) dif y = x^nu/(2t)^(nu+1) exp(x^2/(4t))$。]

#proof[用 Schläfli 的 $u$-代换把双曲余弦积分化为带 $exp(-u-x^2/(4u))$ 的积分，再展开并代入 Weber 积分；可积性由 $abs(J_nu)<=I_nu$ 保证。]

Macdonald 函数的 Mellin 变换为 $integral_0^(infinity) K_(i tau)(x) x^(s-1) dif x = 2^(s-2) op("Gamma")((s+i tau)/2) op("Gamma")((s-i tau)/2)$（$op("Re")s>0$），带权版本为 $integral_0^(infinity) exp(-x) K_(i tau)(x) x^(s-1) dif x = 2^(-s) sqrt(pi) op("Gamma")(s+i tau) op("Gamma")(s-i tau)/op("Gamma")(s+1/2)$。由此得到 Ramanujan 积分：对 $op("Re")s>0$ 与 $abs(b)<pi$，
$ integral_0^(infinity) cosh(b tau) op("Gamma")(s+i tau) op("Gamma")(s-i tau) dif tau = (pi op("Gamma")(2s))/2^(2s) cos(b/2)^(-2s), $
其参数导数有相应的闭式；条件 $abs(b)<pi$ 是尖锐的，在 $s=1/2$、$b=pi$ 时被积函数恒等于 $pi$，不可积。

对任意复阶 $nu$ 与 $op("Re")z>0$，Macdonald 函数由 Schläfli 积分 $K_nu(z)=integral_0^(infinity) exp(-z cosh t) cosh(nu t) dif t$ 定义。它关于阶是整函数，关于 $z$ 在右半平面全纯，满足 $K_(-nu)=K_nu$、Schwarz 反射对称与递推 $K_(nu+1)(z)-K_(nu-1)(z)=(2nu/z)K_nu(z)$，并有连接公式 $2 sin(pi nu)K_nu(z)=pi(I_(-nu)(z)-I_nu(z))$。在纯虚阶情形，扇形围道平移给出 $abs(K_(i tau)(x))<=exp(-delta tau)K_0(x cos delta)$，$0<=delta<pi/2$。

加权上确界 $c_nu=sup_(x>=0) sqrt(x) abs(J_nu(x))$ 在 $nu>=-1/2$ 时有限，Szegő 定理给出 $abs(nu)<=1/2$ 时 $c_nu=sqrt(2/pi)$。记 Landau 常数 $b=2^(1/3) sup_t abs("Ai"(t))$（$b>0.67$）与首个负零点常数 $alpha=2^(-1/3) inf lr(\{ t>0 | "Ai"(-t)=0 \})$（$alpha>3/2$），则 Olenko 界为 $c_nu<=b(nu^(1/3)+alpha/nu^(1/3)+(3alpha^2)/(10nu))^(1/2)$（$nu>0$）。在 $nu=1$ 处这由 Nemes 的显式 Hankel 渐近展开得到：$J_nu(z)$ 等于截断的三角级数加上由 $K_nu$ 构成的积分余项，其系数为 $(-1)^n cos(pi nu)/(2^n n! pi) op("Gamma")(n+1/2+nu) op("Gamma")(n+1/2-nu)$，适用于 $abs(nu)<2N-1/2$。

== 格点上的 Fourier 分析、谱集与指数系

设 $E$ 为有限维实内积空间，$L subset E$ 为满格，$Omega subset E$ 为 $L$ 的一个加法基本域，$L^∨$ 为对偶格。对 $kappa in L^∨$ 记特征标 $e_kappa (x) = "exp"(2 pi upright("i") lr(chevron.l kappa, x chevron.r))$。基本域上的函数按其 $L$-周期延拓理解；周期平移保持 $L^p$ 范数与基本域上的积分不变，因而周期平移与周期差分在 Fourier 系数上分别乘以因子 $e_kappa (h)$ 与 $e_kappa (h) - 1$。

#definition[基本域上的 Fourier 系数][以基本域上的归一化概率测度 $mu_Omega$ 积分，$f$ 的 $kappa$-次 Fourier 系数为
$ hat(f)(kappa) = integral_Omega overline(e_kappa (x)) f(x) dif mu_Omega (x) . $]

#theorem[基本域上的 Plancherel 定理][特征标族 $lr(\{e_kappa\}_(kappa in L^∨))$ 是 $L^2(Omega, mu_Omega)$ 的标准正交基，且对任意 $f in L^2(Omega, mu_Omega)$ 有
$ norm(f)_2^2 = sum_(kappa in L^∨) abs(hat(f)(kappa))^2 . $
于是由有界符号 $sigma : L^∨ -> bb(C)$ 定义的 Fourier 乘子 $f mapsto (sigma(kappa) hat(f)(kappa))_(kappa in L^∨)$ 是 $L^2(Omega, mu_Omega)$ 上的有界算子，其范数不超过 $norm(sigma)_infinity$。]

#proof[正交性来自特征标在基本域上的正交关系；完备性先在标准格上由周期折叠与环面上的 Fourier 唯一性得到，再经线性变换搬到一般格。乘子则是标准正交基下的对角算子。]

标准格 $bb(Z)^d$ 自对偶且余体积为 $1$；对可逆矩阵 $A$，格 $A bb(Z)^d$ 的对偶格为 $(A^(-1))^top bb(Z)^d$，余体积为 $abs(op("det") A)$。沿各坐标方向以步长向量 $h$ 作迭代差分时，Fourier 系数精确地乘以 $product_j (e_(kappa_j h_j) - 1)$。

#theorem[基本域上的 Hausdorff–Young 不等式][设 $1 < p <= 2$，$q = p/(p - 1)$，$f in L^p(Omega, mu_Omega)$，则
$ lr((sum_(kappa in L^∨) abs(hat(f)(kappa))^q))^(1/q) <= norm(f)_p . $]

#proof[在 $p = 2$ 时这是 Plancherel 等距，在 $p = 1$ 时是系数的逐点界，两者之间作 Riesz–Thorin 插值。]

一维情形中，序列 $f : bb(Z) -> bb(C)$ 在平移格 $a + h bb(Z)$ 上的 Fourier 变换是三角级数 $F(t) = sum_(k in bb(Z)) f(k) "exp"(upright("i") t (a + k h))$。提出相位因子后可见其模与偏移 $a$ 无关；当 $h > 0$ 且 $f$ 绝对可和时，$F$ 在 $bb(R)$ 上连续，$F$ 及其模以 $2 pi / h$ 为周期，并且在区间 $lr([ -pi/h, pi/h ])$ 上成立 Plancherel 恒等式
$ (h/(2 pi)) integral_(-pi/h)^(pi/h) abs(F(t))^2 dif t = sum_(k in bb(Z)) abs(f(k))^2 , $
以及相应的 Hausdorff–Young 不等式。这些结论经由计数测度下 $ell^p(bb(Z))$ 与 $L^p$ 的等同，以及 $ell^2(bb(Z))$ 与圆周 $L^2$ 之间的酉等距得到。

#definition[指数正交基与谱集][设 $Omega subset bb(R)^d$ 可测且体积有限为正。频率集 $Lambda subset bb(R)^d$ 称为在 $Omega$ 上指数正交，若对任意不同的 $l_1, l_2 in Lambda$ 有 $integral_Omega "exp"(2 pi upright("i") lr(chevron.l l_1 - l_2, x chevron.r)) dif x = 0$；若这些指数函数还在 $L^2(Omega)$ 中张成稠密子空间，则称 $Lambda$ 为 $Omega$ 的谱。]

正交性等价于示性函数的 Fourier 变换在 $Lambda - Lambda$ 的非零元上取零值；正交族满足 Bessel 不等式，而完备性等价于 Bessel 不等式对一切 $L^2(Omega)$ 中的函数取等号。更精确地，$Lambda$ 是 $Omega$ 的谱当且仅当 $abs(hat(1_Omega))^2$ 沿 $-Lambda$ 的平移铺满 $bb(R)^d$，且此时 $Lambda$ 的一致渐近密度等于 $Omega$ 的体积。

#theorem[Fuglede 格点定理][设 $A$ 为可逆实矩阵。集合 $Omega$ 沿格 $A bb(Z)^d$ 的平移几乎处处铺满 $bb(R)^d$ 且覆盖重数为 $1$，当且仅当对偶格 $(A^(-1))^top bb(Z)^d$ 是 $L^2(Omega)$ 的指数正交基。]

#proof[先由周期折叠与环面上的 Fourier 唯一性证明 $bb(Z)^d$ 的情形，再利用铺砌、指数正交性与谱性在连续线性自同构下的不变性，其中频率集按伴随变换作用。]

以单位球为例，$hat(1_(B(0,1)))(xi) = norm(xi)^(-d/2) J_(d/2)(2 pi norm(xi))$（$xi != 0$，$d >= 2$），其零点集恰为半径 $r_(d,n) = j_(d/2,n)/(2 pi)$ 的同心球面，且 $r_(d,n)$ 与某个等差数列相差 $o(1)$，相邻零点半径之差趋于 $1/2$。因此单位球上指数正交的频率集中，任意两个不同频率的距离恰为某个 $r_(d,n)$，特别地该频率集一致离散。

#theorem[Luxemburg–Korevaar 距离下界][设 $a < b$，正数列 $Lambda$ 一致分离并满足 $sum_k Lambda_k^(-1) < infinity$。记 $e_(Lambda_n)(t) = "exp"(Lambda_n t)$，并令 $V_n$ 为 $lr(\{e_(Lambda_k)\}_(k != n))$ 在 $L^2((a,b))$ 中张成的闭子空间。则对任意 $epsilon > 0$，存在与 $n$ 无关的 $m > 0$，使得对一切 $v in V_n$ 有
$ m "exp"((b - epsilon) Lambda_n) <= norm(e_(Lambda_n) - v)_2 . $]

#proof[关键是零指数型乘积 $G_n (w) = product_(k != n) (1 - w^2/Lambda_k^2)$：它局部一致收敛为整函数，在其余模态处取零，而在被排除的模态处有独立于 $n$ 的指数型下界，由此得到与 $V_n$ 正交的检验函数并估计距离。]

由此可构造双正交对偶族 $r_n$，其范数随 $Lambda_n$ 指数衰减；一个函数属于指数系的闭张成空间，当且仅当它几乎处处等于半平面 $lr(\{ z in bb(C) | "Re" z < b \})$ 上收敛的 Dirichlet 级数 $sum_n c_n "exp"(Lambda_n z)$。与零点乘积平行的另一类构造是 $"sinc"$ 幂乘积：借助对数平方包络 $psi_t (y) = sum_k "log"(1 + t_k^2 y^2)$ 的二进估计，可以得到任意小指数型的整函数乘子，它在实轴上不小于 $1$ 且具有垂直方向的阻尼估计。多维环面 $T^d$ 上的矩形部分和由各坐标的 Dirichlet 核给出；经正交象限的 $4^d$ 盒分解，可以证明调和变差类中的函数按 Pringsheim 意义逐点收敛并在紧集上一致收敛。

== 周期 Sobolev 空间与 Nazarov–Jaming 不确定性原理

设 $d >= 1$，$L > 0$，记周期为 $L$ 的 $d$ 维环面为 $bb(T)^d_L = bb(R)^d slash (L bb(Z)^d)$，其上赋以伸缩后的 Haar 测度。对波矢 $k in bb(Z)^d$ 记 $xi_k = 2 pi k / L$，并以 $c_k(u)$、$s_k(u)$ 表示 $u in L^2(bb(T)^d_L)$ 的余弦系数与正弦系数。

#definition[周期 Sobolev 空间][对整数 $m >= 0$，$H^m_"per"(bb(T)^d_L)$ 是由满足
$ sum_(k in bb(Z)^d) (1 + norm(xi_k)^2)^m (c_k(u)^2 + s_k(u)^2) < infinity $
的 $u in L^2(bb(T)^d_L)$ 构成的空间，赋以由该级数给出的 Hilbert 范数。]

当 $m = 0$ 时由 Parseval 恒等式回到 $L^2$。若 $m_1 <= m_2$，则 $H^(m_2)_"per"$ 连续嵌入 $H^(m_1)_"per"$；有限频率的对称截断沿有限波矢集合的滤子收敛到恒等。把这一理论逐坐标搬到任意有限维实 Hilbert 空间 $E$ 上，即得向量值空间 $H^m_"per"(bb(T)^d_L; E)$，其梯度能量为各坐标能量之和。

#theorem[嵌入与紧性][若 $m_1 < m_2$，则嵌入 $H^(m_2)_"per" arrow.r.hook H^(m_1)_"per"$ 是紧算子。任一有界序列可取子列在 $H^(m_1)_"per"$ 中强收敛、在 $H^(m_2)_"per"$ 中弱收敛，且零均值条件在弱极限下保持。]

实值偶符号 $sigma$ 满足 $norm(sigma(k)) <= C (1 + norm(xi_k)^2)^s$ 时，定义连续算子 $H^(m + 2 s)_"per" -> H^m_"per"$，其作用是逐系数乘以 $sigma(k)$；偶符号与奇符号的复合按符号相乘，对称性、斜对称性与非负性均由符号的逐点性质给出。特别地，周期 Laplace 算子对应符号 $- norm(xi_k)^2$，坐标偏导数对应奇符号 $2 pi k_j / L$，而 $H^1$ 范数的平方等于 $L^2$ 范数平方与梯度能量之和。

#lemma[周期 Poincaré 不等式][对零均值的 $u in H^1_"per"(bb(T)^d_L)$，有
$ (2 pi / L)^2 norm(u)_(L^2)^2 <= integral_(bb(T)^d_L) norm(nabla u)^2 dif x. $]

椭圆符号在两侧均被 $(1 + norm(xi_k)^2)^s$ 控制时给出同构 $H^(m + 2 s)_"per" arrow.l.r.double H^m_"per"$，由此得到周期 Laplace 算子的椭圆正则性；零均值子空间上的相应结论只需在非零波矢处控制符号。格点级数 $sum_k (1 + norm(xi_k)^2)^(-s)$ 在 $2 s > d$ 时收敛，这给出如下的嵌入结论。

#proposition[Sobolev 嵌入][若 $2 m > d$，则 $H^m_"per"(bb(T)^d_L)$ 连续嵌入 $C^0(bb(T)^d_L) inter L^infinity$，并因此嵌入每个有限的 $L^p$ 空间。当 $d <= 3$ 时，$H^1_"per"$ 连续嵌入 $L^6$，并成立 Ladyzhenskaya 型估计
$ integral_(bb(T)^d_L) u^4 dif x <= C norm(u)_(L^2) norm(u)_(H^1)^3. $
对 $d <= 3$，$H^2_"per"$ 满足 Agmon 型的 $L^infinity$ 界；其连续代表在三维时为 $1/2$-Hölder 连续，在二维时为任意指数小于 $1$ 的 Hölder 连续。]

#example[单位圆周上的 Helmholtz 核][一维周期算子 $1 - partial_x^2$ 的 Green 核为
$ g(x) = cosh(tilde(x) - 1 slash 2) / (2 sinh(1 slash 2)), $
其中 $tilde(x) in [0, 1)$ 是 $x$ 模 $1$ 的代表元。核 $g$ 是周期的连续偶函数，积分为 $1$，其导数在整数点处有跃度 $-1$ 且绝对值不超过 $1 slash 2$。卷积算子 $f mapsto g * f$ 是 $1 - partial_x^2$ 在周期函数类中的逆：若 $f$ 连续且以 $1$ 为周期，则 $g * f$ 属于 $C^2$ 且满足 $u - u'' = f$；这样的周期古典解唯一。]

#definition[有界符号的 Hankel 算子][设 $E$ 是有限维实内积空间，$Omega subset E$。Paley–Wiener 空间 $"PW"(Omega)$ 是 $L^2(E)$ 中 Fourier 变换的支集含于 $Omega$ 的函数构成的闭子空间。对 $psi in L^infinity(E)$，定义
$ H_psi f = P_Omega (psi dot f(- dot)), $
其中 $P_Omega$ 是到 $"PW"(Omega)$ 的正交投影。]

#theorem[Hankel 算子的伴随][映射 $psi mapsto H_psi$ 是从 $L^infinity(E)$ 到 $"PW"(Omega)$ 上有界算子空间的连续线性映射，且
$ H_psi^* = H_(psi^*), quad psi^*(t) = overline(psi(-t)). $
若 $psi$ 可积且其 Fourier 变换亦可积，则 $H_psi$ 的作用可写成 Fourier 侧的核公式；每个这样的算子都由 $Omega$ 内部的两倍和上的某个分布表示，因而是抽象意义下的 Hankel 算子。]

#lemma[环面上的 Turán $L^2$ 引理][设 $P$ 是频率落在有限集 $S subset bb(Z)^d$ 中的三角多项式，$E subset [0, 1)^d$ 可测且测度为正。则 $integral_E norm(P)^2 dif x$ 被一个只依赖于 $norm(S)$ 与 $E$ 的测度的常数控制；当 $E$ 的测度不小于 $1 slash 2$ 时，该常数可取 $2^(16 norm(S))$。]

#proof[把 $P$ 周期化并用 Zak 变换化为晶格上的函数；在恒等矩阵附近宽度为 $delta = 1 / (8 d dot d!)$ 的盒子中选取剪切矩阵 $M$，其行列式介于 $1 slash 2$ 与 $2$ 之间，使加权格点重数不超过平均值，再结合 Turán 引理即得所需估计，其余情形由对称性得到。]

#theorem[Nazarov–Jaming 定量不确定性原理][设 $E$ 是非平凡的有限维实内积空间，$f in L^2(E)$。若 $cal(F) f$ 在有限测度的可测集 $B$ 外几乎处处为零，则对任意可测集 $A$，存在只依赖于维数的常数 $C > 0$ 使
$ integral_A norm(f)^2 dif x <= C exp(C dot m(A) m(B)) integral_(E without A) norm(f)^2 dif x, $
其中 $m$ 为 Lebesgue 测度。]

#proof[一维情形由 Mahler 导数不等式 $M(p') <= d dot M(p)$ 与环面上的 Turán 引理给出。高维情形把测度乘积分支与平均宽度分支结合起来：前者用周期化的 Zak 变换和格点重叠平均，后者用极坐标下沿各方向的线截面界；两种估计给出同一形式的不等式，交换 $f$ 与 $cal(F) f$ 即得双侧形式。]

== 乘积空间与周期带上的傅里叶分析、伪测度空间与量子调和分析

设 $S$ 为有限非空集。对实值函数 $g$ 定义均匀期望 $bb(E)[g] = op("card")(S)^(-1) sum_(x in S) g(x)$，并令 $lr(chevron.l f, g chevron.r) = bb(E)[f g]$，$op("Var")[g] = bb(E)[g^2] - bb(E)[g]^2$。该内积非退化。若 $m <= g <= M$，则 $op("Var")[g] <= frac((M - m)^2, 4)$，且界是最优的。有限非空集 $Omega$ 上的坐标正交归一傅里叶基，是 $Omega -> bb(R)$ 的一组正交归一基；它总存在，而当 $op("card")(Omega) >= 2$ 时并不唯一。取各因子 $Omega_i$ 的一组坐标基，则 $phi_alpha(x) = product_(i in iota) phi_(i, alpha_i)(x_i)$ 构成乘积空间上的正交归一基，频率多重指标 $alpha$ 取遍各因子指标集的乘积。

#theorem[乘积空间上的傅里叶展开][令 $hat(f)(alpha) = lr(chevron.l f, phi_alpha chevron.r)$。则逐点有
$ f(x) = sum_alpha hat(f)(alpha) phi_alpha(x) $，
并且
$ lr(chevron.l f, g chevron.r) = sum_alpha hat(f)(alpha) hat(g)(alpha) $，$ bb(E)[f^2] = sum_alpha hat(f)(alpha)^2 $，$ op("Var")[f] = sum_(alpha != 0) hat(f)(alpha)^2 $。]

#proof[乘积基的正交归一性由各因子的正交归一性与期望的乘法分解得到；其余恒等式由正交展开逐项计算，零频系数恰为均值。]

周期带 $bb(T)_(2 pi) times bb(R)$ 配以圆周上的归一化 Haar 测度与 Lebesgue 测度之积，其对偶 $bb(Z) times bb(R)$ 配计数测度与 Lebesgue 测度之积。对 $f in L^1$ 逐点定义
$ hat(f)(k, xi) = frac(1, 2 pi) integral_(bb(T)_(2 pi) times bb(R)) e^(- i k x) e^(- i xi y) f(x, y) dif x dif y $。
它一致有界且关于 $xi$ 连续，并可分解为：先对圆周变量取第 $k$ 个傅里叶系数，再对所得的 $bb(R)$ 上的函数作傅里叶变换。

#theorem[周期带上的 Plancherel 定理][上述变换唯一地延拓为酉同构
$ L^2(bb(T)_(2 pi) times bb(R)) tilde.eq L^2(bb(Z) times bb(R)) $。
对 $f, g in L^1 inter L^2$ 有
$ integral_(bb(Z) times bb(R)) hat(f)(k, xi) overline(hat(g)(k, xi)) dif k dif xi = integral_(bb(T)_(2 pi) times bb(R)) f(x, y) overline(g(x, y)) dif x dif y $。
若 $f in L^1 inter L^2$ 的变换处处为零，则 $f$ 几乎处处为零；$f$ 连续时则处处为零。]

#proof[第 $k$ 个谐波子空间与 $L^2(bb(R))$ 等距同构，各谐波子空间两两正交且其闭线性张成为全空间；在每个谐波上应用实直线上的 Plancherel 定理即得。]

各向异性 Sobolev 空间 $H^(r,s)$ 由权重 $lr(chevron.l k chevron.r)^r lr(chevron.l xi chevron.r)^s$ 定义，指标增大时收缩地嵌入。线性剪切流 $(x, y) arrow.r.bar (x + t y, y)$ 保持测度，其拉回在 $L^2$ 上为酉算子。$L^2$ 向量场按 Helmholtz 分解为梯度部分与无散部分的正交和，$(c - Delta)^(-1)$ 对 $c > 0$ 是有界乘子。

在环面 $bb(T)^d$ 上，$E$-值周期分布是光滑函数空间上的复线性泛函，关于某个有限阶导数范数连续；其傅里叶系数为 $hat(u)(k) = u(e_(-k))$。系数相同的分布必相同，而 $E$ 完备时任何缓增系数序列都可实现。

#definition[伪测度空间][对 $a in bb(R)$，令 $"PM"^a(bb(T)^d; E)$ 为使 $norm(k)^a norm(hat(u)(k))$ 关于 $k$ 有界的周期分布所成的 Banach 空间，其范数为该上确界与 $norm(hat(u)(0))$ 之和；$"PM"_0^a$ 是其中 $hat(u)(0) = 0$ 的闭子空间。若 $a <= b$，则 $"PM"_0^b$ 连续地嵌入 $"PM"_0^a$。]

#theorem[格点卷积衰减与伪测度乘积][存在绝对常数 $c$ 使对一切非零 $k in bb(Z)^3$，
$ sum_(j in bb(Z)^3 without lr(\{0, k\})) norm(j)^(-2) norm(k - j)^(-2) <= c norm(k)^(-1) $。
若 $a > 3/2$，则 $"PM"^a(bb(T)^3; E) subset.eq L^2(bb(T)^3)$；若 $f, g in "PM"_0^2(bb(T)^3; bb(C))$，则其 $L^2$ 乘积的零均值部分属于 $"PM"_0^1$，范数不超过 $c norm(f) norm(g)$。]

#proof[按立方球壳作二进分解，分别估计两个因子的量级；乘积估计则由卷积界逐模态求和得到。]

由此，$F, G in "PM"_0^2(bb(T)^3; bb(C)^3)$ 的对流项 $bb(P) op("div")(F times.o G)$ 可定义为周期分布。对轨道 $t arrow.r.bar u(t)$，时空伪测度空间 $cal(P)^b$ 要求各时刻均值为零且 $norm(k)^b norm(hat(u)(t)(k))$ 对 $(t, k)$ 一致有界，范数等于各切片范数的上确界；时间积分空间 $cal(Z)^c$ 要求非零模态的加权时间积分一致有界；交空间 $X_(b,c) = cal(P)^b inter cal(Z)^c$ 到两个因子的投影均为压缩。热半群轨道 $t arrow.r.bar e^(mu t Delta) v_0$（$mu > 0$，$v_0 in "PM"_0^b$）属于 $X_(b, b+2)$，在 $cal(P)^b$ 中的范数恰为 $norm(v_0)$，在 $X_(b, b+2)$ 中恰为 $(1 + mu^(-1)) norm(v_0)$。

#theorem[周期带解析性与指数衰减][设 $E$ 完备且 $R > 0$。周期分布 $u$ 满足：对每个 $0 < rho < R$ 存在 $C$ 使 $norm(hat(u)(k)) <= C e^(- rho norm(k))$（$k != 0$），当且仅当 $u$ 由某个在管状域 $cal(S)_R = lr(\{ z in bb(C)^d | norm(op("Im") z) < R \})$ 上全纯、$2 pi bb(Z)^d$-周期的函数限制到环面所得。]

#proof[充分性由系数级数的逐项估计得到，延拓函数的 Taylor 级数在以 $z_0$ 为心、半径 $R - norm(op("Im") z_0)$ 的球内收敛；必要性沿虚方向平移积分路径并应用 Cauchy 估计。]

该速率不能改进：取 $hat(u)(n e_0) = e^(- R n)$（$n >= 0$），则 $u$ 具有速率 $R$ 的指数衰减，却在任何 $R' > R$ 下不成立，其全纯延拓在边界点 $- i R e_0$ 附近无界，且不能越过 $partial cal(S)_R$ 延拓。一维时，$W^(s,2)(bb(T)) times W^(-s,2)(bb(T))$ 的对偶乘积在 $L^2 times L^2$ 上与逐点乘积一致；$H^p(bb(D))$（$0 < p <= 2$）的边界分布连续地嵌入 $W^(-(1/p - 1/2), 2)(bb(T))$。

设 $G$ 为局部紧 Hausdorff 交换群，$H$ 为复 Hilbert 空间。$G$ 在 $H$ 上的酉射影表示带圆值乘子 $m$，满足 $2$-上闭链恒等式；强连续性自动推出 $m$ 的联合连续性。交换子商 $sigma(x, y) = m(x, y) / m(y, x)$ 给出连续同态 $G -> hat(G)$，若它是拓扑同构，则称 $m$ 为 Heisenberg 乘子。拓扑不可约时，与所有 $U_x$ 交换的有界算子必为标量算子。若表示还平方可积，则存在唯一的 $d_U > 0$ 使
$ integral_G overline(lr(chevron.l U_x phi_1, psi_1 chevron.r)) lr(chevron.l U_x phi_2, psi_2 chevron.r) dif mu(x) = d_U^(-1) lr(chevron.l phi_2, phi_1 chevron.r) lr(chevron.l psi_1, psi_2 chevron.r) $。
把 $d_U mu$ 沿辛同构推前，即得 $hat(G)$ 上的 Haar 测度 $nu_U$，其下对偶矩阵系数满足常数为 $1$ 的同一关系。

#theorem[量子傅里叶变换与算子 Plancherel 定理][设 $U$ 强连续、拓扑不可约、平方可积，且 $m$ 为 Heisenberg 乘子。对迹类算子 $T$，$cal(F)_U(T)(xi) = op("tr")(T U_xi^*)$ 属于 $C_0(hat(G))$ 且 $norm(cal(F)_U(T))_(infinity) <= norm(T)_(S_1)$；该变换酉地延拓为 $S_2(H) tilde.eq L^2(hat(G), nu_U)$。若 $T in S_2(H)$ 的变换由 $f in L^1(hat(G), nu_U)$ 代表，则
$ T = integral_(hat(G)) f(xi) U_xi dif nu_U(xi) $。]

#proof[秩一算子的变换由 Moyal 正交关系给出酉性；迹类情形由秩一算子在迹范数下的逼近得到；重构公式由 $L^1$ 与 $L^2$ 两种反演的相容性得到。]

对 $f in L^1(hat(G), nu_U)$，反变换 $cal(F)_U^(-1)(f) = integral_(hat(G)) f(xi) U_xi dif nu_U(xi)$ 是紧算子，且 $L^1 -> cal(B)(H)$ 为单射压缩；对 $1 < p <= 2$ 与共轭指数 $q$，$cal(F)_U^(-1) : L^p(hat(G), nu_U) -> S_q(H)$ 是压缩。将 $m$ 沿辛同构转移到 $hat(G)$ 得到上闭链 $tilde(m)$，则 $cal(F)_U^(-1)(f *_((tilde(m))) g) = cal(F)_U^(-1)(f) cal(F)_U^(-1)(g)$。

Weyl 模型给出满足全部假设的例子：$bb(Z) times bb(T)$ 在 $ell^2(bb(Z))$ 上由 $(U_((n, z)) f)(k) = z^k f(k + n)$ 作用，是不可约平方可积表示，形式维数为 $1$；$(bb(Z)/3bb(Z))^2$ 在 $bb(C)^3$ 上的时钟-移位表示亦然。直和表示 $bb(C)^3 plus.o bb(C)^3$ 虽有 Heisenberg 乘子却可约，存在非零秩一算子其量子傅里叶变换恒为零。

== 正交级数、径向核与尖锐 Hausdorff–Young 不等式

设 $(D, mu)$ 为任意测度空间，$(psi_k)_(k in bb(N))$ 为 $L^2(D, mu)$ 中的标准正交序列，$(c_k)$ 为实或复系数，并记部分和 $S_N = sum_(k < N) c_k psi_k$。长度不超过 $2^K$ 的任一前缀 $[a, a+m)$ 在每个二进层级上至多含一个二进块，这一分解给出极大函数的控制。无限 Rademacher 符号立方体上的均匀乘积测度使各坐标符号成为标准正交系，其 $q$ 阶矩受 Khintchine 不等式控制，并且在 $L^1(Omega; L^q(nu))$ 与 $L^q(nu; ell^2)$ 之间有常数只依赖 $q$ 的平方函数等价。

#theorem[Rademacher–Menchov 极大不等式][对任意整数 $a, K$ 与 $N <= 2^K$，
$ integral_D op("sup")_(m <= N) abs(sum_(k=a)^(a+m-1) c_k psi_k (x))^2 dif mu(x) <= (K+1)^2 sum_(k=a)^(a+N-1) abs(c_k)^2 $，
其中 $K$ 可自动取为 $N$ 的二进深度。]
#proof[把每个前缀写成至多 $K+1$ 个二进块之和，对块数用 Cauchy–Schwarz 不等式，再逐块用正交性积分即得。]

#theorem[Rademacher–Menchov 几乎处处收敛定理][若 $sum_k op("log")(k+2)^2 abs(c_k)^2 < infinity$，则部分和 $S_N (x)$ 在 $mu$-几乎处处收敛，其极限与级数在 $L^2$ 中的和几乎处处相等。条件 $sum_k k abs(c_k)^2 < infinity$ 蕴含上述假设；而 $sum_k abs(c_k)^2 < infinity$ 已保证级数在 $L^2$ 中无条件收敛。]
#proof[用极大不等式估计二进尾块平方积分的可和性，由 Borel–Cantelli 引理得到几乎处处的 Cauchy 性；极限的识别由 $L^2$ 收敛子列的几乎处处收敛得到。]

下面转向径向核。半赋范加法交换群上的径向截断幂 $(1 - norm(xi))_(+)^ell$（$ell > 0$）连续、紧支且可积。奇数维 $bb(R)^(2m+1)$ 中的 Euclid 帽函数是半径 $1/2$ 的闭球示性函数的自相关，其径向切片为 $integral_(op("max")(0, r))^1 (1 - s^2)^m dif s$，归一化后在 $r = 0$ 取值 $1$、在 $r >= 1$ 处消失。Askey 的尺度混合表示把 $(1 - r)^(m+1)$ 写成上述切片经伸缩后的非负线性组合与连续积分的混合，其权是非负多项式，这正是正定性的来源。

#theorem[Askey 正定性定理][设 $d >= 1$，$ell >= d/2 + 1$ 为整数，则径向截断幂 $xi -> (1 - norm(xi))_(+)^ell$ 是 $bb(R)^d$ 上的正定函数。此时存在 $bb(R)^d$ 上连续、处处非负且属于 $L^1 inter L^2$ 的函数 $theta$，其 Fourier 变换处处等于该核。指数界是尖锐的：在 $d = 3$ 时径向帐篷函数（$ell = 1$）不是正定的，其逆 Fourier 变换在 $(5/4) e_0$ 处的实部严格为负。]
#proof[奇数维 $d = 2m+1$、$ell = m+1$ 的情形由尺度混合表示与非负权得到，一维基例是帐篷函数；一般维数与一般指数的结论由此推出，尖锐性由上述反例给出。]

Samarskii–Ionkin 谱问题考虑 $[0, 1]$ 上带非局部边界条件 $u(0) = beta u(1)$、$u'(0) = u'(1)$ 的算子 $-u''$，其中 $beta != -1$。记 $lambda_k = 2 k pi$，$p = (1 - beta)/(1 + beta)$，$q = beta/(1 + beta)$。其根函数系为 $X_0 (x) = p x + q$，$X_(2k+1)(x) = (p x + q) op("cos")(lambda_(k+1) x)$，$X_(2(k+1))(x) = op("sin")(lambda_(k+1) x)$；对偶系为 $Y_0 = 2$，$Y_(2k+1)(x) = 4 op("cos")(lambda_(k+1) x)$，$Y_(2(k+1))(x) = 4(1 - q - p x) op("sin")(lambda_(k+1) x)$。二者双正交，即 $integral_0^1 X_m Y_n dif x = delta_(m n)$，且对偶系在 $L^2(0, 1)$ 中完备：若 $v$ 的全部展开系数 $c_n (v) = integral_0^1 v Y_n dif x$ 消失，则 $v = 0$ 几乎处处。若 $v$ 具有 Sobolev 正则性，即 $v^((m-1))$ 在 $[0, 1]$ 上绝对连续且 $v^((m)) in L^2(0, 1)$，则系数满足 Bessel 型 $ell^2$ 衰减界；频率平方倒数之和可精确求出：$sum_k lambda_(k+1)^(-2) = 1/24$。

再考虑 $L^2(bb(T); K)$，其中 $K$ 为复 Hilbert 空间，$bb(T)$ 赋 Haar 测度。值域函数是取值于 $K$ 的闭子空间的映射 $J$；称其可测，若逐点正交投影的所有矩阵元 $t -> chevron.l P_(J(t)) x, y chevron.r$ 均可测。相应的 $M_J = lr(\{ f in L^2(bb(T); K) | f(t) in J(t) "a.e." \})$ 是闭子空间。算子值符号是映射 $F : bb(T) -> "End"(K)$，使 $t -> F(t) x$ 对每个 $x$ 可测且 $norm(F(t))$ 几乎处处有界，它给出有界乘法算子 $M_F f (t) = F(t) f(t)$，其范数等于 $norm(F(t))$ 的本质上界，并保持自伴性、正规性、投影性与等距性等逐点性质。

#theorem[Helson 投影公式与换位子定理][设 $K$ 可分。可测值域函数诱导的逐点投影乘法算子就是到 $M_J$ 的正交投影，即 $(P_(M_J) f)(t) = P_(J(t)) f(t)$ 几乎处处。有界算子 $W$ 与双侧移位 $U$ 交换当且仅当 $W = M_F$ 对某个算子值符号 $F$ 成立；闭子空间 $M$ 约化 $U$ 当且仅当 $M = M_J$ 对某个可测值域函数成立，且这样的 $J$ 在几乎处处相等的意义下唯一。]
#proof[对可数族 $A_i$ 的移位轨道所张成的闭包，取 $J(t)$ 为 $\{A_i (t)\}$ 的逐点闭包即得值域函数；算子情形由交换性与逐点逼近得到乘法表示，投影公式再由逐点计算给出。]

作为反例，经典 Hardy 子空间并不约化双侧移位，故不是值域函数子空间。

#theorem[Babenko–Beckner 尖锐 Hausdorff–Young 不等式][设 $1 <= p <= 2$，$p' = p/(p - 1)$，并令 $C_p = lr((p^(1/p) / (p')^(1/p')))^(1/2)$。对任意 $d$ 维实内积空间 $E$ 与 $f in L^p(E)$，
$ norm(cal(F) f)_(L^(p')(E)) <= C_p^d norm(f)_(L^p(E)) $。
常数是最佳的：$d$ 维标准 Gauss 函数 $x -> e^(- pi norm(x)^2)$ 被 Fourier 变换保持不变并取等号。]
#proof[一维情形由 Gauss 函数的超收缩性推出，高维情形由坐标分解得到，等号情形由上述极值函数给出。]

#corollary[四元数情形][对 $bb(R)^2$ 上取值于 Hamilton 四元数 $bb(H)$ 的函数，双侧四元数 Fourier 变换满足 $norm(cal(F)_(bb(H)) f)_(L^(p')) <= C_p^2 norm(f)_(L^p)$（$1 <= p <= 2$），且四元数 Gauss 函数取等号。]

== Sidon 系、余弦谱空间与谱测度

#definition[$(q, C)$-Sidon 系][
设 $(Omega, mu)$ 为测度空间，$iota$ 为指标集，$q > 0$，$C >= 0$。可测函数族 $gamma_i : Omega -> bb(C)$ 称为 $(q, C)$-Sidon 系，若对任意有限集 $s subset iota$ 与任意标量族 $(a_i)_(i in s)$ 都有
$ (sum_(i in s) abs(a_i)^q)^(1/q) <= C op("ess sup")_omega abs(sum_(i in s) a_i gamma_i (omega)) $。
若存在 $C > 0$ 使之成立，则称其为 $ell_q$-Sidon 系；$q = 1$ 时简称为 Sidon 系。
]

这一条件对指数单调：$0 < q_1 <= q_2$ 时，$(q_1, C)$-Sidon 系必为 $(q_2, C)$-Sidon 系。它对取子族后的重编号、保测映射下的拉回、逐项乘以模一标量以及在零测集上的修改都封闭。单个 Rademacher 符号给出 $(1, 1)$-Sidon 系，而线性相关的常值函数对不构成任何 $ell_q$-Sidon 系。

#theorem[Blei 的 Rademacher 混沌不等式][
设 $d >= 1$。在符号立方体 $lr(\{ -1, 1 \})^bb(N)$ 上赋予乘积 Rademacher 概率测度，则 $d$ 阶经典 Rademacher 混沌
$ gamma_k (omega) = product_(i=1)^d omega(k_i), quad k_1 < dots.h < k_d $
构成 $ell_(2d/(d+1))$-Sidon 系，常数可取为
$ 2 (d!)^((d-1)/(2d)) 3^((d-1)/2) frac(d^d, d!) $。
]
#proof[
先在有限维符号立方体上建立凸角极值原理：齐次 $d$ 次多线性多项式若在所有符号角点上有界，则在整个 $[-1, 1]^N$ 上有界。随后作对称极化，用 Bonami 的 $L^4$–$L^2$ 切片估计控制每一层切片，再以 $d+1$ 项算术–几何平均合并各层，最后把实系数情形拆成复系数情形并过渡到无穷乘积。
]

同一不等式经保测的 $p$ 进评估映射搬到 $[0, 1)$ 上的 Walsh–Rademacher 混沌。更一般地，$p$ 进 Vilenkin 群 $bb(N) -> bb(Z)/p bb(Z)$ 上的 Haar 概率测度是各坐标均匀分布的无穷乘积，其连续特征标恰为按 Paley 编号的 Vilenkin–Crestenson 特征标；Riesz–Rademacher 乘积测度由单坐标密度的部分乘积在弱 $*$ 拓扑下取极限得到，其系数可逐坐标显式算出。

在单位立方体上取未归一化的多维余弦模态 $Phi_k (x) = product_(i=1)^d cos(pi k_i x_i)$，$k in bb(N)^d$。它们在 $bb(R)^d$ 上光滑，逐坐标偶且以 $2$ 为周期，在边界上满足齐次 Neumann 条件，并满足
$ Delta Phi_k = - pi^2 (sum_(i=1)^d k_i^2) Phi_k $
以及积化和差公式 $Phi_j Phi_k = 2^(-d) sum_sigma Phi_(m(sigma))$，其中 $m(sigma)_i$ 按符号模式取 $j_i + k_i$ 或 $abs(j_i - k_i)$。乘以归一化因子 $2^(op("card") lr(\{ i : k_i != 0 \})/2)$ 后，它们构成 $L^2((0,1)^d)$ 的标准正交 Hilbert 基，其线性张成在 $C([0,1]^d)$ 中依一致范数稠密。

以 $w_s(k) = 1 + pi^s (sum_i k_i)^s$ 为权的加权 $ell^1$ 序列空间称为谱 Barron 空间 $cal(B)^s([0,1]^d)$。其元素由绝对收敛的余弦级数 $u(x) = sum_k c_k Phi_k(x)$ 给出，在 $(0,1)^d$ 上有精确的反演公式
$ c_k = 2^(op("card") lr(\{ i : k_i != 0 \})) integral_((0,1)^d) u(x) Phi_k(x) dif x $，
并且连续地嵌入 $C([0,1]^d)$ 与 $L^2((0,1)^d)$。当 $s >= 1$ 时它还连续嵌入一阶 Sobolev 空间 $W^(1,2)$，可逐项求导，负 Laplace 算子把 $cal(B)^(s+2)$ 连续地映到 $cal(B)^s$；当 $s >= 0$ 时逐点乘法使其成为代数，且对 $0 <= s <= t$ 有连续稠密嵌入 $cal(B)^t arrow.r.hook cal(B)^s$。

对 $bb(R)^d$ 上的有限 Borel 测度 $mu$ 记 $hat(mu)(xi) = integral e^(-2 pi i chevron.l xi, x chevron.r) dif mu(x)$。它是连续函数，把卷积化为逐点乘积，并且唯一确定测度。若 $mu$ 为概率测度，$Lambda subset bb(R)^d$ 可数，而指数函数族 $lr(\{ e_lambda : lambda in Lambda \})$ 在 $L^2(mu)$ 中标准正交且张成稠密子空间，则称 $(mu, Lambda)$ 为谱对，此时称 $mu$ 为谱测度。

#theorem[Jorgensen–Pedersen 判据][
概率测度 $mu$ 与子集 $Lambda$ 构成谱对，当且仅当对每个 $xi in bb(R)^d$ 都有
$ sum_(lambda in Lambda) abs(hat(mu)(xi + lambda))^2 = 1 $。
]

特别地，谱对中的指数函数族自动一致离散，因而可数；谱在平移下不变，Dirac 测度与任意单点集构成谱对，而两点集 $lr(\{0, e_0\})$ 上的均匀测度以 $lr(\{0, e_0/2\})$ 为谱。

与谱性对偶的是平移铺砌。正有限测度的 Borel 集 $Omega$ 称为平移瓦，若存在可数集 $T$ 使其平移几乎处处互不相交且覆盖全空间；称为谱集，若 $Omega$ 上归一化的 Lebesgue 测度是谱测度。Fuglede 猜想断言这两者等价；半开单位立方体及其平移由 $bb(Z)^d$ 铺砌并以 $bb(Z)^d$ 为谱，而每个正维数中都存在既非谱集也不铺砌的集合。谱对在乘积下封闭。以局部有限测度代替计数测度即得弱铺砌：若几乎处处有 $mu lr(\{ y : x - y in Omega \}) = bb(1)_(Omega^c)(x)$，则称 $Omega$ 弱铺砌其补；有界谱集必弱铺砌其补，且有界 Borel 集 $E times F$ 弱铺砌其补当且仅当两个因子各自如此。

谱性还有算子论刻画。在 $L^2(Omega)$ 上，方向动量算子 $frac(1, 2 pi i) frac(partial, partial x_j)$ 以光滑紧支函数为核定义稠定对称算子；称 $Omega$ 具有动量延拓性质，若这些算子可延拓为两两强交换的自伴算子族 $H_j$。这样的延拓唯一地生成 $bb(R)^d$ 的强连续酉表示，局部平移引理把它在 $Omega$ 内部与通常的平移等同起来。在连通开集上，每个联合特征空间由单个指数函数张成，故联合特征值谱一致离散、闭且可数。

#theorem[Fuglede–Jorgensen–Pedersen 对应][
设 $Omega subset bb(R)^d$ 为连通开集且 $0 < op("vol")(Omega) < infinity$。则 $Omega$ 具有动量延拓性质当且仅当 $Omega$ 是谱集；此时 $Omega$ 的 Lebesgue 谱与动量延拓的联合特征值谱一一对应。
]
#proof[
正向由给定的 Lebesgue 谱在 $L^2(Omega)$ 上对坐标乘法算子作酉共轭得到交换自伴延拓，唯一性由指数函数张成稠密子空间保证。反向在连通性下用局部 Bochner 谱测度与 Fourier 变换的唯一性，把联合特征空间分解为两两正交的一维指数子空间。
]

作为弱铺砌与鸽巢原理的推论，弱铺砌其补的紧凸体必为凸多面体，紧凸谱集是中心对称的凸多面体，且其每个面也中心对称。谱测度的另一类工具是 Slepian 集中核
$ (2 pi)^(-d) integral_K e^(i chevron.l k, x - x' chevron.r) dif k $，
它在有限体积区域上具有共轭对称性、对角迹公式与正交直和分解，并在一维区间、二维圆盘、三维球与长方体上可化为显式表达式。

== 球面 Fourier 变换、圆周求和与试验函数空间

设 $E$ 为 $d$ 维实内积空间，$S^(d-1)$ 为单位球面，$sigma_d$ 为其上的归一化均匀概率测度。球面测度的 Fourier 变换定义为
$ hat(sigma)_d (xi) = integral_(S^(d-1)) e^(-2 pi i lr(chevron.l xi, y chevron.r)) dif sigma_d (y) . $
它正交不变，因而只依赖于 $norm(xi)$；同时它关于 $xi$ 偶、实值且光滑，其 $k$ 阶导数有一致界 $(2 pi)^k$。把球面积分写成余弦积分并用球坐标计算，可得精确的 Bessel 表示。

#theorem[球面 Fourier 变换的 Bessel 表示][设 $d >= 2$，则对 $xi != 0$，
$ hat(sigma)_d (xi) = Gamma(d/2) (pi norm(xi))^(-(d-2)/2) J_((d-2)/2)(2 pi norm(xi)) . $
特别地，$hat(sigma)_2 (xi) = J_0 (2 pi norm(xi))$，而 $hat(sigma)_3 (xi) = frac(sin(2 pi norm(xi)), 2 pi norm(xi))$。存在常数 $C > 0$，使
$ norm(hat(sigma)_d (xi)) <= C (1 + norm(xi))^(-(d-1)/2) $
对一切 $xi$ 成立。]

#proof[径向性把积分化为一维的振荡积分，取球坐标后恰为半整数阶 Bessel 函数的积分表示；衰减率由 Bessel 函数的渐近估计给出。维数 $2$ 与 $3$ 的特例直接化简，其中三维公式在 $norm(xi) = 1/2$ 处取零，说明该变换变号且非常数。]

设 $T > 0$，圆周上赋 Haar 测度，$e_k (x) = e^(2 pi i k x/T)$，$hat(f)(k)$ 为 $f$ 的 Fourier 系数。对称部分和、Cesàro–Fejér 平均与 Abel–Poisson 平均分别为
$ S_N f = sum_(k=-N)^N hat(f)(k) e_k , quad sigma_N f = frac(1, N) sum_(m=0)^(N-1) S_m f , quad P_r f = sum_(k in bb(Z)) r^abs(k) hat(f)(k) e_k . $
相应的 Dirichlet 核、Fejér 核与 Poisson 核为 $D_N = sum_(abs(k) <= N) e_k$、$K_N = sum_(abs(k) < N) (1 - abs(k)/N) e_k$ 与 $P_r^T = sum_(k in bb(Z)) r^abs(k) e_k$。三者都是偶的连续函数，各有闭式的三角或有理表达式；$K_N$ 与 $P_r^T$ 非负，且 Haar 质量均为 $1$。

#theorem[Fejér 平均与 Abel–Poisson 平均的收敛][设 $E$ 为复 Banach 空间。对连续函数 $f$，$sigma_N f$ 与 $P_r f$ 都连续，且上确界范数不超过 $norm(f)$；当 $N -> infinity$ 时 $sigma_N f$ 一致收敛于 $f$，当 $r -> 1^-$ 时 $P_r f$ 一致收敛于 $f$。对 $1 <= p < infinity$，$L^p$ 范数下的压缩性与相应的收敛同样成立。]

#proof[三种平均分别等于与 $D_N$、$K_N$、$P_r^T$ 的卷积。核的非负性与单位质量给出压缩性，而 $K_N$ 与 $P_r^T$ 的质量向原点集中，故对连续函数给出一致逼近；$L^p$ 情形再由连续函数或三角多项式的稠密性得到。]

逐点收敛需要对函数作正则性假设。

#theorem[Dirichlet–Jordan 收敛定理][设 $f$ 为圆周上取值于复 Banach 空间的函数，其提升在 $[0, T]$ 上有界 Jordan 变差。则在每点 $x$ 处，对称部分和 $S_N f (x)$ 收敛于左右极限的算术平均；若 $f$ 在 $x$ 处连续，则收敛于 $f(x)$。若 $f$ 处处连续且有界变差，则 $S_N f$ 一致收敛于 $f$。]

#proof[用 Dirichlet 核的闭式把部分和写成卷积，再以第二中值定理控制正弦积分 $abs(integral_a^b frac(sin(omega t), t) dif t) <= 4$，并对有界变差函数作分部求和。一致情形是 Hardy 一致 Tauberian 定理的推论：由 Fejér 平均的一致收敛，加上系数条件 $norm(hat(f)(n)) <= C/abs(n)$，即可推出部分和的一致收敛，而有界变差保证这一系数条件。]

正交级数的收敛性则呈现出相反的一面。

#theorem[正交系的几乎处处发散][存在 $L^2(0, 1)$ 中的标准正交序列 $(psi_k)_(k >= 1)$、平方可和的 $(alpha_k)$ 以及单位向量 $w$，使 $lr(chevron.l w, psi_k chevron.r) = alpha_k$，而部分和 $sum_(k=1)^N alpha_k psi_k$ 在 $(0, 1]$ 上几乎处处无界。因此对每个非零的 $f in L^2(0, 1)$，存在标准正交系 $(phi_k)$，使 $f$ 关于它的 Fourier 部分和几乎处处无界。]

#proof[出发点是反对称的离散 Hilbert 矩阵 $H_(j l) = 1/(j-l)$（$j != l$），它满足双线性不等式 $abs(sum_(j, l) H_(j l) x_j y_l) <= pi norm(x)_2 norm(y)_2$；Halmos 正交膨胀保证范数不超过 $1/2$ 的反对称实矩阵总可作为某个 $2m$ 阶正交矩阵的左上 $m$ 阶块。把膨胀矩阵的各行逐段实现为 $L^2(0, 1)$ 中的阶梯函数，并选取二进区间上的振幅，即得几乎处处无界的部分和；把这一构造嵌入以 $f/norm(f)$ 为首元的标准正交系，便得到一般情形。]

反过来，Menshov–Rademacher 定理给出收敛的充分条件：若 $(phi_n)$ 是有限测度空间上 $L^2$ 中的标准正交序列，且 $sum_n c_n^2 (log n)^2 < infinity$，则正交级数 $sum_n c_n phi_n$ 几乎处处收敛。非周期情形也有对应的逼近理论。对 $g : bb(R) -> E$ 令
$ norm(g)_(S^1) = sup_(x in bb(R)) integral_x^(x+1) norm(g(t)) dif t , $
局部可积且可按此范数由有限三角多项式逼近的函数称为 Stepanoff 概周期函数；其 Bohr–Fourier 系数由双侧遍历平均的极限定义，频谱至多可数。

#theorem[Bochner–Fejér 逼近定理][每个 Stepanoff 概周期函数在 Stepanoff $S^1$ 范数下可由有限三角多项式逼近到任意精度。]

#proof[取由多维 Bochner–Fejér 核给出的遍历平均，其为有限三角多项式；核的正定性与质量集中保证这些平均在 $S^1$ 范数下收敛于原函数。]

最后考虑欧氏空间上的试验函数。设 $cal(S)(E; H)$ 为取值于复赋范空间 $H$ 的 Schwartz 函数空间。

#theorem[紧 Fourier 支集试验函数的稠密性][Fourier 变换具有紧支集的 Schwartz 函数构成 $cal(S)(E; H)$ 的稠密子空间；对 $1 <= p < infinity$，其 $L^p$ 类在 $L^p(E; H)$ 中稠密。若 $H$ 可分，则存在由这类函数组成的可数 $L^2$-稠密序列。进一步，以这类函数为空间截面、有限个开区间特征函数为时间截面的张量和，在混合范数空间 $L^(q, p)(E times (0, T); H)$ 中稠密。]

#proof[取非负偶的、Fourier 变换紧支集的磨光子，用 $L^1$ 归一化的伸缩 $chi_epsilon (x) = abs(epsilon^d)^(-1) chi(epsilon^(-1) x)$ 作逼近；Schwartz 空间中的稠密性由频率截断得到，$L^p$ 与混合范数的结论再由简单函数的逼近推出。]

逐片定义的 Bochner–Fourier 变换可以取到联合可测的代表，$L^1 + L^2$ 中的函数也有良好定义的逆变换；有限区间上的 Hardy 不等式
$ integral_0^(T') frac(1, t^2) lr(( integral_0^t h(s) dif s ))^2 dif t <= 4 integral_0^(T') h(t)^2 dif t $
以及 $L^1$ Volterra 方程的唯一性与常数变易公式，是把这些逼近用于演化方程的基础。

== 傅里叶不确定性原理与环面上的 Delsarte 极值问题

设 $E$ 为 $d$ 维实内积空间，赋以 Borel 测度，记 $cal(S)(E, bb(C))$ 为其上的复值 Schwartz 函数空间，$hat(f)$ 为 $f$ 的傅里叶变换。对单位向量 $e$ 与中心 $x_0, xi_0 in E$，沿 $e$ 的空间与频率二阶矩分别由 $chevron.l x - x_0, e chevron.r^2$ 与 $chevron.l xi - xi_0, e chevron.r^2$ 的积分给出。

#theorem[Heisenberg–Pauli–Weyl 不等式][对任意单位向量 $e in E$、任意 $x_0, xi_0 in E$ 与任意 $f in cal(S)(E, bb(C))$，
$ (integral_E chevron.l x - x_0, e chevron.r^2 norm(f(x))^2 dif x)(integral_E chevron.l xi - xi_0, e chevron.r^2 norm(hat(f)(xi))^2 dif xi) >= frac(1, 16 pi^2) (integral_E norm(f(x))^2 dif x)^2 $
各向同性形式以 $norm(x - x_0)^2$、$norm(xi - xi_0)^2$ 代替上述两个因子，右端为 $frac(d^2, 16 pi^2) (integral_E norm(f(x))^2 dif x)^2$。]

#proof[沿 $e$ 作分部积分并用 Cauchy–Schwarz 不等式，再利用方向导数的傅里叶变换等于 $2 pi i chevron.l xi, e chevron.r hat(f)(xi)$；各向同性形式对一组标准正交基求和即得。]

中心化高斯函数 $g_a(x) = e^(-a norm(x)^2)$（$a > 0$）使方向形式与各向同性形式同时取等。它的傅里叶变换为 $(pi / a)^(d / 2) e^(-(pi^2 / a) norm(xi)^2)$，$L^2$ 质量为 $(pi / (2a))^(d / 2)$，沿 $e$ 的空间与频率二阶矩分别为 $frac(1, 4a)(pi / (2a))^(d / 2)$ 与 $frac(a, 4 pi^2)(pi / (2a))^(d / 2)$，各向同性二阶矩分别为它们的 $d$ 倍。结论可从 Schwartz 空间延拓到平方可积函数：若 $f$ 与方向导数 $partial_e f$ 均平方可积，则
$ integral_E norm(partial_e f(x))^2 dif x = (2 pi)^2 integral_E chevron.l xi, e chevron.r^2 norm(hat(f)(xi))^2 dif xi $
对 $L^1 inter L^2$ 中的逐点傅里叶积分同样成立；二阶矩为无穷时，不等式在扩充实数中无条件成立。

#theorem[Hardy 不确定性原理][设 $a, b > 0$，$f : E -> bb(C)$ 几乎处处强可测，且几乎处处满足 $norm(f(x)) <= C_1 e^(-a norm(x)^2)$ 与 $norm(hat(f)(xi)) <= C_2 e^(-b norm(xi)^2)$。若 $a b > pi^2$，则 $f = 0$ 几乎处处；若 $a b = pi^2$，则 $f$ 是高斯函数的常数倍；而当 $a b < pi^2$ 时存在非零的连续函数同时满足这两个界。]

#proof[在高斯衰减下 $hat(f)$ 连续，故频率侧的几乎处处界自动成为逐点界；一维情形对复 Fourier–Laplace 变换用水平线 $lr({ z in bb(C) | "Im" z = c })$ 上的移位 Plancherel 恒等式，高维情形由一维结论与张量结构得到。]

一维结论在未归一化的变换 $F(z) = integral e^(i z x) f(x) dif x$ 下临界条件写作 $alpha beta = 1 / 4$。同一方法还给出 Pólya 判据：若 $f$ 连续、偶且可积，在 $(0, infinity)$ 上二阶连续可微并满足 $f' < 0$、$f'' > 0$ 与 $f'(x) -> 0$，则 $hat(f)$ 处处非负。

#theorem[Beckner 对数不确定性原理][对 $d = 1, 2$ 与任意 $f in cal(S)(bb(R)^d, bb(C))$，
$ lr(( "Re" psi(frac(d, 4)) - log pi )) integral norm(f(x))^2 dif x <= integral log norm(x) norm(f(x))^2 dif x + integral log norm(xi) norm(hat(f)(xi))^2 dif xi $
其中 $psi$ 为 digamma 函数；$psi(1 / 4) = -3 log 2 - pi / 2 - gamma$，$psi(1 / 2) = -2 log 2 - gamma$。]

#proof[将 $f$ 按奇偶性（一维）或按角向 Fourier 模（二维）分解，作对数坐标提升，再对每个分量应用一维 Mellin–Plancherel 恒等式与 $psi$ 的实部在右半平面上的单调性。]

二维自对偶高斯 $g(x) = e^(-pi norm(x)^2)$ 的对数矩之和等于 $(-gamma - log(2 pi)) integral norm(g(x))^2 dif x$，严格小于以 $psi(1) - log pi$ 代替 $psi(1 / 2) - log pi$ 所得的界。

与支集有关的结论有如下几种。若 $f in L^1 inter L^2$ 非零，在可测集 $A$ 外几乎处处为零而 $hat(f)$ 在可测集 $B$ 外几乎处处为零，则在 $A, B$ 测度有限时 $op("vol")(A) op("vol")(B) >= 1$；这是 Matolcsi–Szűcs 不等式的有限测度形式，其证明用到 $2N > d$ 时的乘性欧氏 Bernstein 积分准则及其 $L^p$ 范数形式。若 $f in L^1$ 有紧支集而 $hat(f)$ 在某个非空开集上为零，则 $f = 0$ 几乎处处；特别地，$f$ 与 $hat(f)$ 不能同时有紧支集。

离散情形取基数 $M >= 2$ 与数字字母表 $cal(A) subset lr({0, dots, M - 1})$。第 $k$ 层离散 Cantor 集 $C_k$ 由 $lr({0, dots, M^k - 1})$ 中 $M$ 进制展开的各位数字均属于 $cal(A)$ 的整数组成，其基数为 $|cal(A)|^k$，相应的 Cantor 维数为 $delta = log |cal(A)| / log M$。以 $P_k$ 记 $C_k$ 上的对角投影、$F_(M^k)$ 记 $M^k$ 阶酉离散傅里叶变换，并令 $r_k = norm(P_k F_(M^k) P_k)$。

#theorem[Dyatlov–Jin 离散 Cantor 分形不确定性原理][设 $M >= 3$ 且 $1 < |cal(A)| < M$。则存在 $beta > max lr({0, frac(1, 2) - delta})$ 与 $C > 0$，使对一切 $k$ 有 $r_k <= C (M^k)^(-beta)$。]

#proof[体积界 $r_k <= (M^k)^(-(1 / 2 - delta))$ 由 Hilbert–Schmidt 估计给出，而 $M >= 3$ 时在 $k = 2$ 处已有严格改进；结合 $r_(k_1 + k_2) <= r_(k_1) r_(k_2)$ 与 $r_k <= r_1^k$ 的迭代估计得到结论。]

上述限制 DFT 范数控制量子化开面包师映射 $B_(M L, chi) = F_(M L)^(-1) D$ 的谱，其中 $chi$ 为支集含于 $(0, 1)$ 的光滑截断函数，$D$ 为按字母表取块的分块对角矩阵。其核由迭代离散分部求和得到超多项式衰减，并局域化到顶层 Cantor 集的 $Delta$ 邻域；沿 $M$ 的幂次的极限谱半径因而严格小于 $1$，给出正的谱隙指数。

最后设 $bb(T) = (bb(R) / bb(Z))^iota$ 为紧加法环面。称连续函数在 $bb(T)$ 上 Fourier 正定，若它的全部 Fourier 系数都是非负实数；称有限 Borel 测度 Fourier 正定，若它的 Fourier–Stieltjes 系数都是非负实数。

#definition[Delsarte 常数][对 $bb(T)$ 的子集 $Omega$，原始容许集由在 $Omega$ 外非正、$phi(0) = 1$ 的连续 Fourier 正定函数 $phi$ 组成，其积分的上确界记为 $d(Omega)$；对偶容许集由满足 $nu(Omega without {0}) = 0$ 与 $nu({0}) = 1$ 的有限 Fourier 正定测度 $nu$ 组成，其总质量的上确界记为 $d^*(Omega)$。]

#theorem[Delsarte 强对偶][若 $Omega$ 是 $0$ 的开对称邻域，则 $d(Omega) d^*(Omega) = 1$。]

#proof[弱对偶 $d(Omega) d^*(Omega) <= 1$ 是 Fourier 正定函数与 Fourier 正定测度配对非负性的直接推论；反向不等式需要分离偶函数情形中的点 $-psi_0$，并对容许对象作逼近论证。]

连续的 Fourier 正定函数自动为偶函数，其 Fourier 级数绝对收敛并逐点反演，且满足 $integral phi <= phi(0)$。例如一维环面上开半圆弧 $lr({ x | "dist"(x, 0) < 1 / 2 })$ 的原始常数为 $1 / 2$，开四分之一弧的对偶常数为 $4$；开性不可省去，在 $Omega = {0}$ 时原始容许集为空而对偶质量无界，强对偶失效。

== Vilenkin 群上的调和分析、弱铺砌与加权矩估计

设 $m = (m_k)_(k in bb(N))$ 为满足 $m_k >= 2$ 的整数序列，称之为 Vilenkin 序列；其值域有界时记 $m_* = sup_k m_k$。令 $M_0 = 1$、$M_(k+1) = m_k M_k$，并把 $n in bb(N)$ 写成广义 $m$-进展开 $n = sum_(j >= 0) n_j M_j$，其中 $n_j$ 是 $floor(n / M_j)$ 除以 $m_j$ 的余数。

#definition[Vilenkin 群、柱集与特征][
群 $G_m = product_(k in bb(N)) bb(Z) / m_k bb(Z)$ 赋逐坐标加法与乘积拓扑，各坐标上的归一化计数测度之无穷乘积记为 $mu_m$。对 $x in G_m$ 与 $n in bb(N)$，令
$ I_n(x) = lr(\{ y in G_m | forall j < n, y_j = x_j \}) , quad I_n = I_n(0) . $
广义 Rademacher 函数为 $r_k(x) = exp(2 pi upright("i") x_k / m_k)$，Vilenkin 特征为 $psi_n(x) = product_(k < n) r_k(x)^(n_k)$，Dirichlet 核为 $D_n = sum_(k < n) psi_k$。对 $f in L^1(G_m, mu_m)$，记
$ hat(f)(k) = integral_(G_m) f(x) overline(psi_k(x)) dif mu_m(x) , quad S_n f = sum_(k < n) hat(f)(k) psi_k . $
]

柱集构成 $G_m$ 的零维拓扑基，并具有超度量性质：任意两个柱集或者相互包含，或者不交。又 $n < M_N$ 时 $psi_n$ 在每个 $I_N(z)$ 上为常数。

#theorem[柱集测度、Dirichlet 核与 Fourier 展开][
对任意 $x in G_m$ 与 $n in bb(N)$ 有 $mu_m(I_n(x)) = M_n^(-1)$，且
$ G_m without I_N = union.sq.big_(s < N) (I_s without I_(s+1)) . $
Dirichlet 核满足 $D_(M_n) = M_n bold(1)_(I_n)$，故 $S_n f = f * D_n$，并且
$ S_(M_n) f(x) = M_n integral_(I_n(x)) f(t) dif mu_m(t) , $
即 $S_(M_n) f$ 是关于由全体 $I_n(z)$ 生成的 $sigma$-代数的条件期望。特征系 $(psi_n)_(n in bb(N))$ 是 $L^2(G_m, mu_m)$ 的完备标准正交基，而每个连续幺模加法特征恰为某个 $psi_n$。特别地，
$ sum_(k=0)^infinity abs(hat(f)(k))^2 = integral_(G_m) abs(f(x))^2 dif mu_m(x) , quad f in L^2(G_m, mu_m) , $
且 $f in L^1(G_m, mu_m)$ 时 $hat(f)(n) -> 0$；若 $g$ 连续，则 $S_(M_N) g$ 一致收敛于 $g$。
]

#proof[柱集的测度由乘积测度的定义给出，壳层分解即柱集的嵌套性；恒等式 $D_(M_n) = M_n bold(1)_(I_n)$ 由有限群上特征的正交性推出，条件平均公式与卷积表示随即得出。完备性、Parseval 恒等式与 Fourier 系数的消失性则由标准的逼近论证得到。]

若 $x in I_ell without I_(ell+1)$，则 $abs(D_n(x)) <= sum_(j <= ell) n_j M_j$；当 $m$ 有界且 $n <= M_N$ 时，
$ integral_(G_m) abs(D_n(x)) dif mu_m(x) <= 1 + m_* N , $
即 Dirichlet 核的 $L^1$ 范数仅按对数阶增长。

适应于上述 $sigma$-代数滤子的可积函数列 $f = (f^((n)))$ 称为 Vilenkin 鞅，若 $n <= k$ 时 $E_n f^((k)) = f^((n))$。令 $f^* = sup_n abs(f^((n)))$，并对 $0 < p < infinity$ 定义 $norm(f)_(H_p(G_m)) = norm(f^*)_(L^p(G_m, mu_m))$。零均值简单 $p$-原子是支集含于某个 $I_N(z)$、在 $I_N(z)$ 上积分为零且 $norm(a)_(L^infinity) <= M_N^(1/p)$ 的 Borel 函数；简单 $p$-原子还包括模不超过 $1$ 的常数函数。

#theorem[Hardy 空间的原子分解][
设 $m$ 有界，$0 < p <= 1$。Vilenkin 鞅 $f$ 属于 $H_p(G_m)$，当且仅当存在简单 $p$-原子族 $(a_j)$ 与系数 $(lambda_j) in ell^p$，使
$ f^((n)) = sum_j lambda_j a_j^((n)) $
对每个 $n$ 一致收敛；此时 $norm(f)_(H_p)$ 与原子范数 $inf (sum_j abs(lambda_j)^p)^(1/p)$ 等价。若 $f^((0)) = 0$，则可只取零均值原子。
]

#proof[对极大函数的水平集 $lr(\{ x | f^*(x) > 2^j \})$ 取可预测的父区间停时并停住鞅，再把停止后的各层增量分解为支集含于父区间的原子；反向估计来自对每个原子的一致界 $norm(S_(M_n) a)_(L^infinity) <= M_n^(1/p)$。]

常值鞅 $1$ 不能由零均值原子的级数表示，故常数原子是必要的。作为推论，若次线性算子在简单原子上有 $L^infinity$ 界，且在原子支集之外有一致的 $L^p$ 界，则它从 $H_p(G_m)$ 到 $L^p(G_m, mu_m)$ 有界。

设 $G$ 为有限阿贝尔群，实值卷积为 $(f * g)(x) = sum_(y in G) f(x - y) g(y)$。有限子集 $A subset G$ 称为铺砌集，若存在 $B subset G$ 使每个 $g in G$ 唯一地写成 $a + b$；称为谱集，若存在基数等于 $abs(A)$ 的特征族两两正交。称 $A$ 弱 pd-铺砌 $G$，若存在 $h : G -> bb(R)$，使 $h >= 0$、$h(0) = 1$、$bold(1)_A * h = 1_G$，且 $hat(h)$ 处处取实非负值。若 $G$ 的每个弱 pd-铺砌集都是铺砌集，则称 $G$ 是 pd-平坦的。

在 $G = (bb(Z) / p bb(Z))^d$ 上，由 $t$ 与 $x$ 的点积给出的特征实现自对偶。对子空间 $W$ 有 $hat(bold(1)_W) = abs(W) bold(1)_(W^perp)$、$abs(W) abs(W^perp) = p^d$ 与 $(W^perp)^perp = W$。在指数为素数 $p$ 的有限阿贝尔群上，$hat(bold(1)_A)(gamma) = 0$ 蕴含 $p divides abs(A)$，且零点集在非零伸缩下不变。

#theorem[Ferguson–Sothanaphan 谱非铺砌集][
对任意奇素数 $p$ 与非平方元 $beta in bb(Z) / p bb(Z)$，集合
$ A = lr(\{ (0, x, 0, x^2) | x in bb(Z) / p bb(Z) \}) union lr(\{ (1, 0, y, beta y^2) | y in bb(Z) / p bb(Z) \}) $
是 $(bb(Z) / p bb(Z))^4$ 中的谱集，却不是铺砌集，因为 $2p divides.not p^4$。特别地，对每个奇素数 $p$，群 $(bb(Z) / p bb(Z))^4$ 不是 pd-平坦的。
]

正交性由取两条二次曲线参数化的频率集得到，其特征和的模平方的 Fourier 变换借助 $beta$ 为非平方元化简。

最后设 $E$ 为有限维实内积空间，$F$ 为复赋范空间。对 $gamma in bb(R)$，$L^(1,gamma)(E, F)$ 是使 $x |-> (1 + norm(x)^gamma) norm(f(x))$ 可积的函数空间，范数为 $norm(f)_(1,gamma) = integral_E (1 + norm(x)^gamma) norm(f(x)) dif x$。角频率 Fourier 变换定义为 $cal(F)_("ang") f(xi) = integral_E exp(- upright("i") lr(chevron.l x, xi chevron.r)) f(x) dif x$；它在 $L^1 inter L^2$ 上满足 Plancherel 恒等式，并延拓为 $L^2$ 上的算子。

#theorem[Fourier 变换的矩余项估计][
设 $gamma in [0, 1]$，$f in L^(1,gamma)(E, F)$，则对一切 $xi in E$ 有
$ norm(cal(F)_("ang") f(xi) - integral_E f(x) dif x) <= 2 norm(xi)^gamma norm(f)_(1,gamma) , $
且 $gamma = 1$ 时常数 $2$ 可改进为 $1$。若 $f$ 为实值且 $1 <= gamma <= 2$，记 $P = integral_E f$、$P_1 = integral_E f(x) x dif x$，则减去一阶矩项 $P - upright("i") lr(chevron.l xi, P_1 chevron.r)$ 后的余项由 $norm(xi)^2 norm(f)_(1,gamma)$ 的常数倍控制；$gamma = 2$ 时常数可取 $1/2$。
]

#proof[将 $exp(- upright("i") t) - 1$ 按 $abs(t)^gamma$ 估计并逐点积分；二阶情形先减去线性项，再对二阶余项作同样估计。]

若 $f$ 的总质量与各坐标一阶矩皆为零，则余项为 $norm(xi)^2$ 的常数倍。Gaussian 函数 $exp(- norm(x)^2)$ 属于所有 $L^(1,gamma)$（$gamma >= 0$）；而临界函数 $(1 + norm(x)^2)^(-n/2) (log(2 + norm(x)^2))^(-1)$ 在 $n >= 4$ 时属于 $L^2$ 却不属于 $L^1$，说明矩条件不可随意减弱。相应地，对 $0 <= p < 5$ 与 $t >= e$，振荡积分 $integral_0^infinity e^(-r^2) sin^2(t r^2) r^(-p) dif r$ 有仅依赖于 $p$ 的正下界；当 $p = 1$ 时
$ integral_0^infinity e^(-r^2) sin^2(t r^2) r^(-1) dif r >= (e^(-1) / 8) log t . $

== 分数阶微积分的算子、边值问题与方程理论

设 $E$ 为实赋范空间，$a in bb(R)$ 为锚点。分数阶导数大致分为两类：由差商极限给出的局部型算子，以及由带核积分给出的记忆型算子。

#definition[局部型分数阶导数][设 $alpha in bb(R)$，$f : bb(R) -> E$，$t in bb(R)$。若
$ lim_(epsilon -> 0) frac(f(t + epsilon t^(1 - alpha)) - f(t), epsilon) $
存在，则称此极限为 $f$ 在 $t$ 处的 $alpha$ 阶一致型导数，记作 $T^alpha f(t)$。更一般地，给定核 $F(t, alpha)$ 与 $H(epsilon, beta)$，以差商 $epsilon^(-1) (H(epsilon, beta) f(t + epsilon F(t, alpha)) - f(t))$ 代替上式，所得极限称为仿射增量导数。取 $F(t, alpha) = t^(1 - alpha)$ 回到一致型导数，取 $F = 1$ 回到经典导数。]

#theorem[正半轴上的等价与运算法则][设 $t > 0$。则 $f$ 在 $t$ 处有 $alpha$ 阶一致型导数 $d$，当且仅当 $f$ 在 $t$ 处有经典导数 $t^(alpha - 1) d$；特别地，$T^alpha f(t) = t^(1 - alpha) f'(t)$，一致型可微性与经典可微性在 $(0, infinity)$ 上重合。算子 $T^alpha$ 对线性组合是线性的，并满足 Leibniz 乘积法则、商法则与链式法则：若 $g$ 在 $t$ 处有 $alpha$ 阶一致型导数 $d_g$，$f$ 在 $g(t)$ 处有经典导数 $d_f$，则复合函数在 $t$ 处的 $alpha$ 阶一致型导数为 $d_g d_f$。]

#proof[令 $h = epsilon t^(1 - alpha)$，差商即化为经典差商，两种极限由此互相转化；各运算法则由经典法则复合因子 $t^(1 - alpha)$ 得到。]

在行波坐标 $xi(x, t) = x^beta / beta + omega t^alpha / alpha$ 下，局部型导数把偏微分算子化为常微分算子：$alpha$ 阶时间一致型导数作用于 $U(xi)$ 得 $omega U'(xi)$，逐次作用 $n$ 次得 $omega^n U^((n))(xi)$。Mingarelli 路径导数与 Katugampola 导数是正半轴上与一致型导数等价的变体，核加权导数在核非零处与经典导数等价，$n$ 阶后向差商则给出经典 $n$ 阶导数的逼近。

#definition[Caputo–Fabrizio 导数与 Losada–Nieto 积分][设 $0 < alpha < 1$，$M(alpha) != 0$，$u in C^1([a, b]; E)$。令
$ ({}^"CF" D_a^alpha u)(t) = frac(M(alpha), 1 - alpha) integral_a^t e^(-frac(alpha, 1 - alpha)(t - s)) u'(s) dif s , $
$ ({}^"CF" I_a^alpha g)(t) = frac(1 - alpha, M(alpha)) g(t) + frac(alpha, M(alpha)) integral_a^t g(s) dif s . $
前者称为左端 Caputo–Fabrizio 导数，后者称为 Losada–Nieto 积分。]

#theorem[Caputo–Fabrizio 微积分基本定理与方程等价][设 $0 < alpha < 1$，$M(alpha) != 0$，$a < b$，$u in C^1([a, b]; E)$。则
$ ({}^"CF" I_a^alpha ({}^"CF" D_a^alpha u))(t) = u(t) - u(a) . $
反之，若 $g in C^1([a, b]; E)$ 且 $g(a) = 0$，则 $v(t) = u_0 + ({}^"CF" I_a^alpha g)(t)$ 满足 ${}^"CF" D_a^alpha v = g$。此外，对在 $[a, b]$ 上连续、在 $(a, b)$ 上可微的 $g$，等式 ${}^"CF" D_a^alpha u = g$ 在 $[a, b]$ 上成立，当且仅当 $g(a) = 0$ 且 $g$ 满足一阶常微分方程 $g'(s) = frac(M(alpha), 1 - alpha) u'(s) - frac(alpha, 1 - alpha) g(s)$。]

#proof[分部积分把指数核积分化为 $u(t) - u(a)$ 型的表达式，代入即得两个方向的逆关系；方程等价性则由对该积分求导并解出 $u'$ 得到。]

高阶 Caputo–Fabrizio 导数由指数平滑算子作用于 $m$ 阶导数定义，在整数阶处退化为经典导数，并在阶数趋于 $1$ 时收敛到一阶导数。

#theorem[Dirichlet Green 核与 Lyapunov 不等式][设 $a < b$，$phi$ 在 $[0, b - a]$ 上单调且凹，$phi(0) = 0$，$phi(b - a) > 0$。核
$ G_phi(t, u) = cases(frac(phi(t - a) phi(b - u), phi(b - a)) - phi(t - u) & "若" u <= t, frac(phi(t - a) phi(b - u), phi(b - a)) & "否则") $
在 $[a, b]^2$ 上非负，且对每个 $u$ 有 $op("sup")_(t in [a, b]) G_phi(t, u) = G_phi(u, u)$，对角线上的最大值在 $(a + b) / 2$ 处取得；若 $phi$ 严格单调，则该最大值唯一。由这类核的积分表示可得严格 Lyapunov 型不等式。特别地，对两点 Dirichlet 边值问题的非平凡解，经典二阶情形满足 $4 / (b - a) < integral_a^b abs(q(u)) dif u$，Riemann–Liouville 情形满足 $Gamma(alpha) (4 / (b - a))^(alpha - 1) < integral_a^b abs(q(u)) dif u$，Caputo 情形满足 $frac(Gamma(alpha) alpha^alpha, ((alpha - 1)(b - a))^(alpha - 1)) < integral_a^b abs(q(u)) dif u$。]

非负性由凹性给出的割线不等式得到，极值位置由对角线上的差商比较确定；Lyapunov 不等式则由 Green 表示与核的上确界范数估计推出。Caputo–Fabrizio 的两点 Dirichlet 核是同一构造在 $1 < alpha <= 2$ 时的对应物，其对角线跃度为 $2 - alpha$，并在 $alpha = 2$ 时与幂函数轮廓的 Green 核重合。

#theorem[Caputo 方程的解、唯一性与稳定性][设 $0 < alpha < 1$，$E$ 为有限维实赋范空间，$f$ 在 $Omega subset E$ 上局部 Lipschitz。则自治初值问题
$ ({}^C D_(a^+)^alpha x)(t) = f(x(t)), quad x(a) = x_0 $
在紧区间上的 Caputo 解与 Volterra 积分方程 $x(t) = x_0 + (I_(a^+)^alpha f(x))(t)$ 的解重合，因而解唯一；在 $f$ 于闭球上有界且 Lipschitz 的条件下，局部解由压缩映射得到，并在先验范数界下延拓到 $[a, infinity)$。若 $f$ 在平衡点 $x_e$ 处可微，且 Jacobi 矩阵的特征值全部满足 $abs(op("arg") z) > frac(pi alpha, 2)$，则 $x_e$ 局部渐近稳定，线性化系统按代数速率衰减；若存在特征值落在 $abs(op("arg") z) < frac(pi alpha, 2)$ 内，则 $x_e$ 不稳定。]

#proof[解的等价性由绝对连续曲线上的右逆关系得到，唯一性来自弱奇异核的 Grönwall 估计；存在性用加权 Picard 迭代，稳定性与不稳定性分别由 Mittag-Leffler 函数的扇形衰减估计及其线性化反例给出。]

记忆型算子的其余部分构成同一图景的变体。Riemann–Liouville 积分在非奇异区段 $alpha + beta >= 1$ 上满足半群律，并与高阶 Caputo 导数互为右逆；当 $alpha < n$、$nu > n - 1$ 时有幂函数公式 ${}^C D_(a^+)^alpha (t - a)^nu = frac(Gamma(nu + 1), Gamma(nu + 1 - alpha)) (x - a)^(nu - alpha)$，次数低于 $n$ 的多项式被其零化。Mbodje 扩散表示把分数阶积分与指数缓变积分写成一族带权一阶常微分方程的输出，其预解式恒等式在割平面 $bb(C) without (-infinity, 0]$ 上全纯。Hadamard 导数经对数–指数变换化为 Riemann–Liouville 情形；Atangana–Baleanu 导数以非奇异 Mittag-Leffler 核为记忆核，满足分部积分、最大值原理与 Grönwall 型估计；单参数 Mittag-Leffler 函数在负半轴上具有有理界与二阶余项界。

== Bernstein 卷积、Marchaud–Caputo 导数与 Mittag-Leffler 演算

Bernstein 函数的 Lévy–Khintchine 表示把一个完全单调的指数与一个 Lévy 测度联系起来，由此可以把经典的分数阶导数纳入统一的卷积框架。

#definition[Stieltjes 尾核与 Bernstein 卷积导数][
设 $(a, b, nu)$ 为 Bernstein 三元组，其中 $nu$ 为 $bb(R)_(>= 0)$ 上的 Bernstein Lévy 测度。Stieltjes 尾核定义为 $nu_f(t) = a + nu(lr((t, infinity)))$。它在 $(0, infinity)$ 上有限、单调不增、几乎处处连续且局部可积，并满足
$ integral_0^T nu_f(t) dif t = a T + integral_([0, infinity)) op("min")(w, T) dif nu(w) $。
对 $u in C^1$，广义 Caputo–Bernstein 导数与 Riemann–Liouville 型导数分别定义为
$ cal(D)_t^f u(t) = b u'(t) + integral_0^t u'(t - s) nu_f(s) dif s $
与
$ bb(D)_t^f u(t) = b u'(t) + frac(upright("d"), upright("d") t) integral_0^t u(t - s) nu_f(s) dif s $。
]

尾核的单侧 Laplace 变换是精确的：
$ integral_0^infinity e^(- x s) nu_f(s) dif s = frac(a + integral_([0, infinity)) (1 - e^(- x w)) dif nu(w), x) $，
因而对 $x > 0$ 有 $x lr(( b + integral_0^infinity e^(- x s) nu_f(s) dif s )) = f(x)$。在尾核的每个连续点 $t in (0, T)$ 处，卷积积分可以对 $t$ 求导，从而得到边界缺陷公式
$ cal(D)_t^f u(t) = bb(D)_t^f u(t) - nu_f(t) u(0) $。
两种导数的单侧 Laplace 变换都有显式表达式；结合 Lerch 唯一性定理可知，非平凡三元组对应的线性 Caputo–Bernstein 方程在连续解类中解唯一。取 $f(x) = x^alpha$（$0 < alpha < 1$）时，相应的 $alpha$-稳定 Lévy 测度给出 $nu_f(s) = s^(- alpha) / Gamma(1 - alpha)$，此时两种广义导数分别退化为经典的 Caputo 导数与 Riemann–Liouville 导数。

#theorem[Marchaud–Caputo 导数的正则性][
设 $E$ 为实赋范空间，$mu < 1$。以 $a$ 为基点的 Marchaud–Caputo 导数定义为
$ D_a^mu f(t) = frac(1, Gamma(1 - mu)) lr(( (t - a)^(- mu) (f(t) - f(a)) + mu integral_a^t (t - s)^(- 1 - mu) (f(t) - f(s)) dif s )) $。
若 $f$ 在 $[a, t]$ 上为 $gamma$-Hölder 连续，$0 <= mu < gamma$，则
$ norm(D_a^mu f(t)) <= C (t - a)^(gamma - mu) lr((1 + frac(mu, gamma - mu))) $；
当 $0 < mu < gamma$ 时，$D_a^mu f$ 在 $(a, b)$ 内连续。
]
#proof[把 Hölder 估计代入被积函数，$(t - s)^(- 1 - mu)$ 在端点 $s = t$ 处的奇性由 $mu < gamma$ 控制，积分收敛并给出所述界；连续性由同一估计下的控制收敛得到。]

若 $f$ 在 $[a, t]$ 上连续、在 $(a, t)$ 上可微且 $s mapsto (t - s)^(- mu) f'(s)$ 可积，则 $D_a^mu f(t)$ 与经典 Caputo 导数相等；特别地在 $C^1([a, t])$ 上二者一致。对 Hölder 函数，由 Fubini 定理与微积分基本定理，$f - f(a)$ 的 Riemann–Liouville 导数也与 Caputo 导数一致。阶数的微扰满足定量估计：当 $mu_0 <= mu, hat(mu) <= mu_1 < gamma <= 1$ 且 $abs(hat(mu) - mu) op("log") T <= 1$ 时，$D_a^hat(mu) f - D_a^mu f$ 被 $abs(hat(mu) - mu) op("log") T$ 的常数倍控制。

在等距网格 $t_k = k Delta t$ 上对节点值作连续分段线性插值，网格点处的 Caputo 导数与 Marchaud–Caputo 导数都等于经典的 L1 差分格式
$ frac(1, Gamma(2 - alpha)) sum_(k = 0)^(N - 1) frac(v_(k + 1) - v_k, Delta t) lr(( (t_N - t_k)^(1 - alpha) - (t_N - t_(k + 1))^(1 - alpha) )) $；
对线性节点 $v_k = k Delta t$，该和式望远镜相消为 $(N Delta t)^(1 - alpha) / Gamma(2 - alpha)$。

Erdélyi–Kober 算子用缩放指数 $(p_1, p_2)$ 参数化二元的分数阶积分与导数。

#definition[二元 Erdélyi–Kober 算子][
对 $alpha > 0$、$tau in bb(R)$，令
$ I_(tau, alpha)^(p_1, p_2) omega (z_1, z_2) = frac(1, Gamma(alpha)) integral_1^infinity (theta - 1)^(alpha - 1) theta^(- (tau + alpha)) omega(z_1 theta^(p_1), z_2 theta^(p_2)) dif theta $，
并约定 $alpha = 0$ 时为恒等算子。Euler 缩放算子为 $L_c^(p_1, p_2) F = c F - p_1 z_1 partial_1 F - p_2 z_2 partial_2 F$；取 $n in bb(N)$ 且 $alpha <= n$，分数阶导数定义为
$ D_(n, tau, alpha)^(p_1, p_2) omega = product_(j = 0)^(n - 1) L_(tau + j)^(p_1, p_2) lr(( I_(tau + alpha, n - alpha)^(p_1, p_2) omega )) $。
]

这些算子关于参数 $c$ 两两交换，迭代 $n$ 次使正则性降低一阶。可积性在代换 $r = theta^(- 1)$ 下化为 $(0, 1)$ 上权函数 $(1 - r)^(alpha - 1) r^(tau - 1)$ 的可积性。对常数函数，可积性条件恰为 $tau > 0$，此时 $I_(tau, alpha) c = frac(Gamma(tau), Gamma(tau + alpha)) c$；对正象限上的单项式 $w_1^a w_2^b$，条件为 $sigma = tau - (a p_1 + b p_2) > 0$，积分与导数的值都由 $Gamma(sigma) / Gamma(sigma + alpha)$ 型的比值给出，并由此得到导数对积分的左逆。沿幂律相似曲线 $s mapsto (x s^(- p), y s^(- p))$，左 Riemann–Liouville 积分与二元 Erdélyi–Kober 积分精确对应：
$ I_(0^+)^mu (s mapsto omega(x s^(- p), y s^(- p))) (t) = t^mu I_(1, mu)^(p, p) omega (x t^(- p), y t^(- p)) $，
相应的导数归约由 Euler 缩放算子的链式法则给出。

Hadamard 积分与 Katugampola 积分是另一族以幂函数为核的积分算子。

#proposition[Katugampola 积分的有界性与极限][
设 $E$ 为实 Banach 空间，$alpha > 0$，$rho > 0$。左侧 Katugampola 积分与 Hadamard 积分分别为
$ cal(J)_(a)^(alpha, rho) f(x) = frac(rho^(1 - alpha), Gamma(alpha)) integral_a^x t^(rho - 1) (x^rho - t^rho)^(alpha - 1) f(t) dif t $，
$ cal(H)_(a)^alpha f(x) = frac(1, Gamma(alpha)) integral_a^x (op("log")(x / t))^(alpha - 1) f(t) / t dif t $。
以对数权测度 $dif t / t$ 定义的加权空间 $X_c^p(a, b)$ 满足 $f in X_(1 / p)^p(a, b) arrow.l.r.double f in L^p(a, b)$。当 $1 <= p$ 且 $c <= rho$（$a = 0$ 时要求 $c < rho$）时，$cal(J)_(a)^(alpha, rho)$ 是 $X_c^p(a, b)$ 上的有界算子；并且当 $rho -> 1$ 与 $rho -> 0^+$ 时，它分别逐点收敛到左 Riemann–Liouville 积分与 Hadamard 积分。右侧情形由对称性得到。
]

Mittag-Leffler 函数给出 Caputo 导数的特征函数，并由此解出常系数线性分数阶方程。以下记 $E_alpha$ 与 $E_(alpha, beta)$ 为单参数与双参数 Mittag-Leffler 函数。

#theorem[线性 Caputo Cauchy 问题][
设 $E$ 为实 Banach 空间，$0 < rho < 1$。初值问题
$ upright("C") D_(0^+)^rho y(t) + lambda y(t) = c, quad y(0) = y_0 $
的解为
$ y(t) = E_rho(- lambda t^rho) y_0 + t^rho E_(rho, rho + 1)(- lambda t^rho) c $。
在仅假设 $y$ 在 $[0, T]$ 上连续、在 $(0, T]$ 上可微并满足方程的条件下，该解唯一；$rho = 1$ 时它退化为经典一阶常系数方程的解。
]
#proof[由 Mittag-Leffler 级数的逐项求导与卷积的 Laplace 变换验证方程；唯一性由 Volterra 积分表示的右逆性质得到，初值条件不可去。]

事实上对 $0 < rho < 1$ 有 $upright("C") D_(0^+)^rho (s mapsto E_rho(w s^rho))(t) = w E_rho(w t^rho)$，更一般地对 $mu < 1$、$alpha > 0$ 有 $upright("C") D_(0^+)^mu (s mapsto E_alpha(A s^alpha))(t) = A t^(alpha - mu) E_(alpha, alpha + 1 - mu)(A t^alpha)$。在负实轴方向上有双边衰减估计：当 $0 < rho <= 1$ 时存在 $c, C > 0$ 使 $c / (1 + t) <= E_(rho, rho + 1)(- t) <= C / (1 + t)$，且 $abs(t E_(rho, rho)(- t)) <= C$。对强迫项 $eta$，非齐次解由卷积
$ cal(K)_(alpha, A) eta (t) = integral_0^t (t - s)^(alpha - 1) E_(alpha, alpha)(A (t - s)^alpha) eta(s) dif s $
给出，其 Marchaud–Caputo 导数满足 $D_(0^+)^alpha cal(K)_(alpha, A) eta = A cal(K)_(alpha, A) eta + eta$；在耗散情形 $A < 0$ 下，$cal(K)_(alpha, A)$ 把有界强迫映为有界函数，并保持 $gamma$-Hölder 正则性。

最后，分形曲线上的 $F^alpha$-演算给出另一种以分割质量取极限的分数阶结构。对平面自相似曲线 $u$，有限分割 $P$ 的 $alpha$-质量为 $sigma^alpha[u, P] = frac(1, Gamma(alpha + 1)) sum_i norm(u(t_(i + 1)) - u(t_i))^alpha$，粗粒化质量取网格不超过 $delta$ 的分割上的下确界，分形质量 $gamma^alpha$ 是 $delta -> 0^+$ 时的极限。临界 $gamma$-维数 $d$ 由“$alpha < d$ 时质量发散、$alpha > d$ 时质量为零”刻画；此时上下 $gamma$-维数相等，单位速率线段的临界维数为 $1$，而抽象的单调质量函数可以出现上下维数严格分离。

== 分数阶热演化与分数阶 p-拉普拉斯算子

设 $m in bb(N)$，$alpha > 0$，$t > 0$。分数阶热半群 $e^(-t (-Delta)^alpha)$ 在 $bb(R)^m$ 上的 Fourier 乘子 $xi mapsto e^(-t (2 pi norm(xi))^(2 alpha))$ 可积，其逆变换给出热核。

#definition[分数阶热核与 Fujita 指数][
  分数阶热核为
  $ G_alpha(t, x) = "Re" integral_(bb(R)^m) e^(2 pi i lr(chevron.l x, xi chevron.r)) e^(-t (2 pi norm(xi))^(2 alpha)) dif xi , $
  半群作用由空间卷积给出：$ (e^(-t (-Delta)^alpha) u)(x) = integral_(bb(R)^m) G_alpha(t, x - y) u(y) dif y $。
  半线性分数阶热方程的临界指数定义为 $ p_F(m, alpha) = 1 + frac(2 alpha, m) $。
]

#theorem[色散估计与 Fujita 二分][
  热核满足自相似律 $ G_alpha(t, x) = t^(-m / (2 alpha)) G_alpha(1, t^(-1 / (2 alpha)) x) $，关于 $x$ 为偶函数，且 $G_alpha(t, 0) > 0$。因此对可积的 $u$，
  $ abs((e^(-t (-Delta)^alpha) u)(x)) <= G_alpha(1, 0) t^(-m / (2 alpha)) integral_(bb(R)^m) abs(u(y)) dif y . $
  当 $alpha = 1$ 时热核退化为经典 Gauss 核。若 $p > p_F(m, alpha)$，则 $(1 + s)^(-(p - 1) m / (2 alpha))$ 在 $(0, infinity)$ 上可积，抽象空间上的小初值温和解整体存在；若 $1 < p < p_F(m, alpha)$，或在 $p = p_F(m, alpha)$ 时初值超过锐阈值，则相应的非负连续解不可能在整个区间上存在。
]
#proof[
  在 Fourier 积分中作代换 $xi mapsto t^(-1 / (2 alpha)) xi$ 即得自相似律与逐点界。Fujita 阈值的二分归结为幂函数在无穷远处的可积性；爆破部分把 Sugitani 型积分不等式迭代到与初值矛盾。
]

一维算子 $s - upright(d)^2 / upright(d) x^2$（$s > 0$）在全直线上的 Green 核为 $frac(e^(-sqrt(s) abs(x - y)), 2 sqrt(s))$，其总质量为 $s^(-1)$；周期、Dirichlet 与 Neumann 边界下的核同样有显式表达，质量分别等于、不超过、等于 $s^(-1)$。把该核代入 Kato–Balakrishnan 预解式积分并用 Fubini 定理，得到归一化常数 $c_(1, alpha) = frac(sin(pi alpha), pi) Gamma(2 alpha + 1)$ 与恒等式
$ frac(sin(pi alpha), pi) integral_0^infinity s^(alpha - 1) s K_s(z) dif s = c_(1, alpha) abs(z)^(-(1 + 2 alpha)) , $
其中 $K_s$ 为全直线 Green 核。在抽象 Banach 空间上，Kato 负幂 $frac(sin(pi alpha), pi) integral_0^infinity s^(-alpha) R(s) u dif s$ 与 Balakrishnan 正幂给出预解族的分数幂；$alpha = 1 / 2$ 时标量核积分化为 $(lambda + sqrt(kappa))^(-1)$，闭凸锥在 Kato 幂与相应预解式下保持不变。

#theorem[半拉普拉斯的求值与切片降维][
  记 $ cal(A) u(x) = integral_0^infinity frac(u(x + t) + u(x - t) - 2 u(x), t^2) dif t $。则 $cal(A) u = - pi (-Delta)^(1 / 2) u$，且对 $alpha > 0$ 及
  $ u(x) = "arctan"(x / alpha), quad v(x) = frac(alpha^2, alpha^2 + x^2) $
  有
  $ cal(A) u(x) = - frac(pi x, alpha^2 + x^2), quad cal(A) v(x) = frac(pi alpha (x^2 - alpha^2), (alpha^2 + x^2)^2) . $
  若把一维函数 $g$ 按 $x mapsto g(x_1)$ 延拓到 $bb(R)^2$，则二维半拉普拉斯算子在该切片上等于 $2 cal(A) g(x_1)$。
]
#proof[
  第一个等式由 Kato–Balakrishnan 公式在 $alpha = 1 / 2$ 时 $c_(1, 1 / 2) = pi^(-1)$ 得出；两处求值由直接积分得到；降维等式只需先对竖直纤维积分 $integral_(bb(R)) (a^2 + t^2)^(-3 / 2) dif t = 2 / a^2$。
]

半拉普拉斯热方程 $partial_t u + (-Delta)^(1 / 2) u = 0$ 在带状区域 $bb(R) times (0, T)$ 上有 Poisson–Radon 表示，即 Cauchy–Poisson 核 $K_t (x - y)$ 关于测度 $mu$ 的积分。只要 $(1 + y^2)^(-1)$ 关于 $mu$ 可积，该积分就是古典解；反之，若两个局部有限 Borel 测度的 Poisson–Radon 积分在带状区域上相同，则两测度相等。

设 $X$ 为实 Banach 空间，$S$ 为其上的强连续半群。半线性问题 $u' = A u + F(u)$、$u(0) = u_0$ 的温和解，是指在 $[0, T]$ 上连续并满足
$ u(t) = S(t) u_0 + integral_0^t S(t - s) F(u(s)) dif s $
的函数。

#theorem[温和解的适定性与爆破准则][
  若 $norm(S(t)) <= M e^(omega t)$（$M > 0$，$omega >= 0$）且 $F$ 局部 Lipschitz，则存在局部温和解，且在共同存在区间上唯一。
  若正函数 $I$ 满足 $I I'' - (1 + alpha_0) (I')^2 >= 0$ 且 $I'(0) > 0$，则 $T < I(0) / (alpha_0 I'(0))$；在 Hilbert 空间中，负能量 virial 条件同样排除整体解。
  对线性非自治的 Duhamel 方程，闭凸锥在演化下保持不变。
]
#proof[
  存在性用压缩映射原理作用在 Duhamel 算子上，唯一性由局部 Lipschitz 条件与 Grönwall 型估计得到。爆破部分先用 $I^(-alpha_0)$ 的凹性得到切线上界，再与 Kaplan 特征函数方法给出的一维超线性常微分不等式比较；锥不变性由闭凸锥对 Bochner 积分封闭得到。
]

右侧 Riemann–Liouville 积分 $I_(b^-)^alpha f(x) = integral_x^b frac((t - x)^(alpha - 1), Gamma(alpha)) f(t) dif t$ 通过时间反转与左侧积分相联系；右侧分数阶导数与 Caputo 导数分别定义为 $I_(b^-)^(1 - alpha) f$ 的负导数与 $-I_(b^-)^(1 - alpha) f'$。因果 Young 卷积不等式保证它在 $L^p(0, T; E)$ 上有界。

#proposition[右侧分数阶演算的半群律与对偶性][
  设 $0 < alpha < 1$。分数阶积分在 $C([a, b], E)$ 上满足半群律，在 $L^2(0, T; E)$ 上几乎处处满足半群律，并且是单射。若 $H$ 为实内积空间，则左右两侧的分数阶积分在 $L^2(0, T; H)$ 中互为伴随；对 $C^1([0, T], H)$ 中的函数，Caputo 导数满足分部积分公式。
]
#proof[
  半群律由卷积的结合律与 Beta–Gamma 恒等式得到，时间反转把右侧情形化为左侧情形；对偶性与分部积分公式是 Fubini 定理的直接推论。
]

设 $E$ 为 $n$ 维实内积空间，$1 < p < infinity$，$0 < s < 1$。分数阶 $(s, p)$ 差商为 $frac(u(x) - u(y), norm(x - y)^((n + p s) / p))$，其 $L^p(E times E)$ 范数就是 Gagliardo 半范数。逐点主值意义下的分数阶 $p$-拉普拉斯算子在局部 $C^(1,1)$ 且属于加权尾空间的函数上存在，并对等距变换不变、对常数恒为零；超平面反射给出移动平面法所需的核比较。$W^(s,p)(E)$ 的范数对平移连续，光滑紧支乘子与磨光保持 $W^(s,p)$；在有界光滑区域上，$C_c^infinity(Omega)$ 在 $W_0^(s,p)(Omega)$ 中稠密，且可同时保持 $L^infinity$ 界。

#theorem[分数阶 p-拉普拉斯方程的弱解与重整化解][
  设 $Omega subset E$ 有界。对 $f in L^infinity(Omega)$，存在 $W_0^(s,p)(Omega)$ 中的弱解；比较原理与几乎处处唯一性成立，且 $f >= 0$ 时 $u >= 0$。对称截断满足 $ lr([T_k u])_(W^(s,p)(E))^p <= k integral_Omega abs(f(x)) dif x $，弱解同时是相应能量的极小点。
  在有界光滑区域上，对 $0 <= f in L^1(Omega)$ 存在非负的重整化解，其各阶截断满足同一能量界。
]
#proof[
  存在性由 Gagliardo 范数的弱下半连续性与有界数据的逼近得到；比较原理取正部为检验函数并用逐点 Young 凸性不等式。重整化解由弱解的单调逼近序列取极限得到，截断能量界在这一极限下保持。
]

== 周期 Fourier 乘子与分数阶 Laplace 算子

记 $bb(T)$ 为 $bb(R)$ 对 $bb(Z)$ 的商群，赋以归一化的 Haar 概率测度。对实值函数 $f in L^2(bb(T))$，其复 Fourier 系数为
$ hat(f)(k) = integral_(bb(T)) e^(-2 pi i k x) f(x) dif x , quad k in bb(Z). $
对任意系数序列 $c : bb(Z) -> bb(C)$，记其对称部分和的实部为
$ S_N(c)(x) = op("Re") sum_(k=-N)^N c(k) e^(2 pi i k x). $
Fourier 乘子的基本问题是：给定符号 $m : bb(Z) -> bb(C)$，何时 $m(k) hat(f)(k)$ 仍是一组 Fourier 系数，从而给出 $bb(T)$ 上的一个实值函数，并在何种意义下它对 $f$ 可测地依赖。环面上的卷积与 Fourier 系数的逐项相乘相对应，这正是把谱侧的条件转化为函数侧结论的依据。

#definition[Fourier 乘子的定义域][设 $m : bb(Z) -> bb(C)$，$f in L^2(bb(T))$。若 $(m(k) hat(f)(k))_(k in bb(Z)) in ell^2(bb(Z))$，称 $f$ 属于 $m$ 的 $ell^2$ 域；若 $sum_(k in bb(Z)) norm(m(k) hat(f)(k)) < infinity$，称 $f$ 属于 $m$ 的 $ell^1$ 域。$ell^1$ 域包含于 $ell^2$ 域；在 $ell^1$ 域上，对称部分和绝对一致收敛，$T_m f$ 由逐点极限直接给出。]

为了在仅假定平方可和时仍得到确定的函数，需要一种不依赖任意选择的合成方式。对 $ell^2$ 序列 $c$，尾部能量
$ E_N(c) = sum_(abs(k) > N) norm(c(k))^2 in [0, infinity] $
随 $N$ 单调下降并趋于零，故自适应截断指标
$ N_j(c) = op("inf") lr(\{ N in bb(N) | E_N(c) <= 2^(-j) \}) $
对每个 $j$ 都有限，且当 $j -> infinity$ 时趋于无穷。实值 $L^2$ 合成定义为部分和沿该子列的上极限
$ L(c)(x) = op("limsup")_(j -> infinity) S_(N_j(c))(c)(x), $
其中上极限先在扩充实数中取，再截回实数。由于截断指标由 $c$ 唯一确定，$L$ 是 $c$ 的确定函数，而不涉及对收敛子列的任何选择；它也在 $L^2$ 意义下代表由 $c$ 决定的函数。于是，在 $m$ 的 $ell^2$ 域上令
$ T_m f = L(k |-> m(k) hat(f)(k)), $
在域外令 $T_m f = 0$，即得实值周期 Fourier 乘子。

#theorem[乘子的可测性][若符号 $m$ 与函数 $f$ 都随参数联合可测地变化，则上述逐片定义的 $T_m f$ 关于全部变量联合 Borel 可测。进一步，在乘积测度下，$T_m f$ 保持几乎处处强可测性。]

#proof[尾部能量关于 $c$ 可测，截断指标由可数次取下确界得到；部分和是有限和，上极限与截回实数都是可测运算，域外取零的延拓亦然。强可测性的保持则由乘积测度上的可测逼近给出。]

谱算子是取特殊符号的乘子。

#definition[分数阶 Laplace 算子与谱导数][对 $s in bb(R)$，周期分数阶 Laplace 算子 $Lambda_h^s$ 是符号 $m_s(k) = (2 pi abs(k))^s$ 的乘子；周期 Hilbert 变换 $cal(H)$ 是符号 $-i op("sgn")(k)$ 的乘子；谱意义下的水平导数 $partial_x$ 是符号 $2 pi i k$ 的乘子。三者都在各自的 $ell^2$ 域上按上述方式定义。]

分数阶符号与平方根 Laplace 算子相容：$m_s(k)$ 等于 $sqrt(-Delta)$ 的符号 $sqrt(lambda_k)$ 的 $s$ 次幂，其中 $lambda_k$ 为周期 Laplace 算子的特征值符号；而 $m_1(k)^2 = (2 pi abs(k))^2$ 恰为该 Laplace 符号的相反数。因此 $Lambda_h^1$ 是 $sqrt(-Delta)$ 在环面上的谱实现，$Lambda_h^2$ 是周期 Laplace 算子的相反数。实余弦模态
$ phi_n(x) = cos(2 pi n x), quad n in bb(Z), $
是检验这些算子的自然函数：$Lambda_h^s phi_n = (2 pi abs(n))^s phi_n$，而 $cal(H)$ 与 $partial_x$ 把 $phi_n$ 分别变为同频率的正弦模态 $op("sgn")(n) sin(2 pi n x)$ 与 $-2 pi n sin(2 pi n x)$。

#theorem[定义域的严格性][存在 $f in L^2(bb(T))$，使得 $f in.not cal(D)(Lambda_h^1)$，并且其 Fourier 系数序列不属于 $ell^1(bb(Z))$。]

#proof[取余弦模态的一个级数，使其系数平方可和，而绝对值之和与以 $(2 pi abs(n))^2$ 加权的平方和同时发散；前者表明 $f$ 不是绝对收敛的 Fourier 级数，后者表明加权系数不属于 $ell^2$。]

#remark[零延拓][乘子在定义域之外取零，因此对每个符号都是全 $L^2(bb(T))$ 上有定义的实值映射；逐片定义的联合可测性正是由这一延拓方式与定义域谓词本身的可测性共同保证的。]

== 分数阶 Sobolev 空间的解析结构

设 $E$ 为有限维实内积空间，维数 $N >= 1$，赋 Lebesgue 测度，并以 $cal(F)$ 记 Fourier 变换。反复使用的分析工具是广义离散 Hölder 不等式：若 $t_1, t_2 >= 0$ 且 $t_1 + t_2 >= 1$，则对非负可和族有
$ sum_k x_k^(t_1) y_k^(t_2) <= (sum_k x_k)^(t_1) (sum_k y_k)^(t_2) $，
指数条件是尖锐的；与二进层集分解及带权积分 Hölder 不等式相结合，它给出分数阶嵌入所需的层集求和界。

#definition[分数阶 Sobolev 空间][设 $s > 0$。$H^s(E)$ 是由满足
$ integral_E (1 + norm(xi)^2)^s abs(cal(F) u (xi))^2 dif xi < infinity $
的 $u in L^2(E)$ 组成的 Hilbert 空间，其齐次半范数记为
$ [u]_s^2 = integral_E (2 pi norm(xi))^(2 s) abs(cal(F) u (xi))^2 dif xi $。]

尺度单调性给出连续嵌入 $H^s(E) arrow.r.hook H^r(E)$（$r <= s$），空间反射 $x mapsto -x$ 是等距自同构。当 $N < 2s$ 时，$H^s(E)$ 连续嵌入 $C_0(E)$，每个元素有唯一的连续代表，逐点求值是连续线性泛函。

#theorem[临界嵌入与局部紧性][设 $0 < s$，$2s < N$，并记 $p_s = 2N / (N - 2s)$。则存在常数 $C > 0$，使
$ norm(u)_(p_s) <= C (norm(u)_2^2 + [u]_s^2)^(1/2) $
对所有 $u in H^s(E)$ 成立，其中 $norm(f)_q$ 表示 $L^q(E)$ 范数；若 $2 <= q < p_s$，则 $H^s(E)$ 中的弱收敛列在任意球上按 $L^q$ 范数强收敛。]

#theorem[Fourier–Gagliardo 等价与收缩性质][设 $0 < s < 1$。存在常数 $c_(N,s) > 0$，使
$ [u]_s^2 = c_(N,s) integral_E integral_E frac(abs(u(x) - u(y))^2, norm(x - y)^(N + 2s)) dif x dif y $。
此外，逐点取绝对值以及与满足 $Phi(0) = 0$ 的 $K$-Lipschitz 函数 $Phi$ 复合都保持 $H^s(E)$，并有 $[Phi(u)]_s^2 <= K^2 [u]_s^2$。]

#theorem[Caffarelli–Silvestre 扩张等距][设 $0 < s < 1$。对 $u in H^s(E)$，令 $cal(E)_s u$ 为上半空间上满足 $-op("div")(y^(1 - 2s) nabla w) = 0$ 且在边界上迹为 $u$ 的 $s$-调和扩张。则
$ integral_0^infinity y^(1 - 2s) integral_E abs(nabla cal(E)_s u (x, y))^2 dif x dif y = k_s [u]_s^2 $，
其中 $k_s = 2^(1 - 2s) Gamma(1 - s) / Gamma(s) > 0$；当 $s = 1/2$ 时 $k_s = 1$。]

分数阶 Laplace 算子在光滑测试函数上由对称二阶差商积分逐点定义，在支集之外化为非奇异外部核积分。对加权尾空间中的函数 $g$，分布配对 $lr(chevron.l (-Delta)^s g, phi chevron.r) = integral_E g(x) (-Delta)^s phi(x) dif x$ 绝对可积；若 $g$ 在开集 $V$ 上几乎处处为零，则 $(-Delta)^s g$ 在 $V$ 上分布为零当且仅当外部核积分 $integral_(V^c) g(z) norm(x - z)^(-(N + 2s)) dif z$ 在 $V$ 上恒为零。区域几何则由边界距离 $d_Omega(x) = op("dist")(x, Omega^c)$ 描述：它是 $1$-Lipschitz 的，在开集内严格为正，内球条件、外球条件与二次障碍函数 $q_(c,R)(x) = op("max")(0, R^2 - norm(x - c)^2)$ 给出边界附近的定量控制；开球满足一致内球条件，而平面单位正方形在角点处不满足内球条件。

#theorem[唯一延拓原理][设 $0 < s < 1$，$V subset E$ 为非空开集。若 $u$ 属于某个 Bessel 势空间 $H^(r,p)(E)$，且 $u$ 与 $(-Delta)^s u$ 在 $V$ 上作为分布同时为零，则 $u$ 在 $E$ 上为零。]

对开集 $Omega$，零外延空间 $tilde(H)^s(Omega)$ 定义为支集紧含于 $Omega$ 的光滑函数在 $H^s(E)$ 中的闭包；相应的商空间给出外部迹空间与区域空间 $H^s(Omega)$、$H_0^s(Omega)$，其对偶是负阶空间 $H^(-s)(Omega)$。在有界区域上，限制的分数阶 Dirichlet 型是强制的，因此存在 $L^2(Omega)$ 的正交特征基，特征值非减并趋于无穷；Galerkin 投影强收敛，并满足由特征值给出的定量余项估计。二阶情形中，$u$ 属于 $H^2(E)$ 当且仅当它有 $L^2$ 弱 Laplace，而位移预解式 $(-Delta + c)^(-1)$ 是连续单射，算子范数不超过 $c^(-1)$。分数阶对数 Laplace 算子的符号 $m_s(xi) = norm(xi)^(2s) op("ln")(norm(xi)^2)$ 有整体下界，球上的积分可精确求出，由此得到 Berezin–Li–Yau 型下界与 Dirichlet 特征值的 Rayleigh–Ritz 变分界。对光滑有界区域，由外部区域上的测量反演外 Dirichlet 问题具有定量的对数稳定性，且这种对数型估计是尖锐的。

#theorem[谐振势下的基态][设 $0 < s <= 1$，$q > 2$ 满足 $(N - 2s) q < 2N$，且 $lambda < lambda_(1,s)$，其中 $lambda_(1,s) > 0$ 是 $(-Delta)^s + norm(x)^2$ 的谱底。记 $K(u) = [u]_s^2$，$P(u) = integral_E norm(x)^2 abs(u(x))^2 dif x$，$M(u) = integral_E abs(u(x))^2 dif x$。则方程
$ (-Delta)^s u + norm(x)^2 u - lambda u = abs(u)^(q - 2) u $
在 $H^s(E) inter L^2(E, norm(x)^2 dif x)$ 中存在非负基态 $u$，它满足 Pohožaev 恒等式
$ (N - 2s) K(u) + (N + 2) P(u) - lambda N M(u) = frac(2N, q) integral_E abs(u)^q dif x $，
且其线性化算子的 Morse 指数为 $1$。]

每个弱解都属于 $L^infinity(E)$ 并有连续代表；强极大值原理断言非零的非负弱解几乎处处严格为正。当参数 $lambda$ 趋于 $lambda_(1,s)$ 时，基态的质量与能量范数趋于零；在由 $(s, lambda)$ 构成的紧参数盒上，基态分支连续且在非退化时是 $C^1$ 的。沿该分支，若质量平方的导数为负，则聚焦分数阶非线性 Schrödinger 方程的基态是轨道稳定的；若该导数为正，则在能量空间局部 Cauchy 适定性的假设下基态是轨道不稳定的。

== 分数阶 Sobolev 空间与分数阶 Laplace 算子

设 $E$ 为 $N$ 维实内积空间，赋以 Lebesgue 测度，以 $hat(f)$ 记 Fourier 变换。

#definition[光滑开集][开集 $U subset E$ 称为光滑开集，如果对每个边界点 $x_0 in partial U$ 都存在 $x_0$ 的开邻域 $V$ 与光滑函数 $phi$，使 $phi(x_0) = 0$、$nabla phi (x_0) != 0$，且 $V inter U = V inter lr(\{ x in E | phi(x) < 0 \})$。]

开球、闭球的外部、半空间，以及闭包不交的两个光滑开集之并都是光滑开集；反之，去掉一点的 $E$ 是开集却不是光滑开集，可见梯度非零这一条件不可省去。

#definition[实分数阶 Sobolev 空间][对 $s in bb(R)$，$H^s(E; bb(R))$ 是由实值 $L^2$ 函数 $v$ 组成的 Hilbert 空间，其复化属于复 Bessel 势空间 $H^(s,2)$；等价地，$xi mapsto (1 + norm(xi)^2)^(s/2) hat(v)(xi)$ 属于 $L^2$。当 $s >= 0$ 时，这又等价于 $xi mapsto (2 pi norm(xi))^s hat(v)(xi)$ 属于 $L^2$，并定义齐次半范数
$ [v]_(H^s)^2 = integral_E (2 pi norm(xi))^(2 s) abs(hat(v)(xi))^2 dif xi . $]

这一空间是完备的，并连续嵌入 $L^2$；每个非空开集上都支撑着非零的光滑紧支函数。$s > 0$ 时其中的弱收敛序列在任意球上按 $L^2$ 强收敛，并可取几乎处处逐点收敛的子列。对 $0 <= s <= 1$，$H^1(E)$ 等距同构于一阶空间并连续嵌入 $H^s(E)$，故可在 $H^1(E)$ 上定义混合型 Dirichlet 型
$ cal(B)_alpha (u,v) = lr(chevron.l nabla u, nabla v chevron.r) + alpha cal(B)_s (u,v) . $
记 $C_(s,t) = s^(-s) (1-s)^(s-1) t^(1-s)$。

#theorem[混合型插值不等式][设 $0 < s < 1$，$t > 0$。对任意 $u in H^1(E)$，
$ C_(s,t) [u]_(H^s)^2 <= norm(nabla u)_2^2 + t norm(u)_2^2 . $]
#proof[在频率空间中逐点比较权重 $(2 pi norm(xi))^(2 s)$ 与 $(2 pi norm(xi))^2 + t$，取二者之比关于频率的下确界，再积分。]

于是当 $alpha > -C_(s,t)$ 时，$cal(B)_alpha (u,u) + t norm(u)_2^2$ 以显式正常数控制 $H^1$ 范数；相应的能量泛函严格凸、弱下半连续且 Fréchet 可微，其导数为 $v mapsto cal(B)_alpha (u,v) + t lr(chevron.l u, v chevron.r)$。该型在正交变换下不变。

设 $0 < s < 1$。由 Bernstein 函数 $r mapsto r^s$ 生成的 $s$-稳定从属测度 $mu_(s,t)$ 是 $[0, infinity)$ 上的概率测度，其 Laplace 变换为 $exp(-t r^s)$，尾部满足 $mu_(s,t)(lr(\{ u | R < u \})) <= c t R^(-s)$。以它对热核 $p(u,x)$ 从属，得到分数阶热核
$ p_s(t,x) = integral_0^infinity p(u,x) dif mu_(s,t)(u), quad hat(p_s(t, dot))(xi) = exp(-t (2 pi norm(xi))^(2 s)) . $

#theorem[分数阶预解核][设 $0 < s < 1$，$eta > 0$，并令
$ G_(s,eta)(x) = integral_0^infinity e^(-eta t) p_s(t,x) dif t . $
则 $G_(s,eta)$ 非负、偶且在 $x != 0$ 处严格正，
$ hat(G_(s,eta))(xi) = ((2 pi norm(xi))^(2 s) + eta)^(-1), quad integral_E G_(s,eta)(x) dif x = eta^(-1) . $
此外存在 $K_1, K_2 > 0$，使 $G_(s,eta)(x) <= K_1 norm(x)^(-N-2 s)$ 处处成立，且当 $2 s < N$ 时 $G_(s,eta)(x) <= K_2 norm(x)^(2 s - N)$（$x != 0$）。]
#proof[由热核的对角估计与离对角多项式尾估计积分而得；局部奇性由 $t$ 趋于零时从属测度的负矩恒等式给出。]

卷积算子 $f mapsto G_(s,eta) * f$ 是 $L^p$ 上的有界算子（$1 <= p <= infinity$，界为 $eta^(-1)$），而 $u = G_(s,eta) * f$ 是弱问题 $cal(B)_s(u,v) + eta lr(chevron.l u, v chevron.r) = lr(chevron.l f, v chevron.r)$（$v in H^s$）的唯一解。由此得到 $L^p$ 弱下解的比较原理、紧支源项下解在无穷远处的 $O(norm(x)^(-N-2 s))$ 衰减，以及由 Young 卷积不等式给出的亚临界 $L^r$ 正则性、连续性与无穷远处消失。

截断与延拓是两种基本操作。对 $0 <= c$，$(u-c)_+$ 属于 $H^s$ 并压缩范数，且 $[(u-c)_+]_(H^s)^2 + [u-(u-c)_+]_(H^s)^2 <= [u]_(H^s)^2$。另一方面，对满足 $x mapsto g(x)/(1+norm(x)^(N+2 s)) in L^1$ 的函数 $g$，分数阶 Poisson 核 $P_y^s$ 的质量恒为 $1$，卷积 $P_y^s * g$ 在 $y -> 0^+$ 时按局部 $L^1$ 收敛到 $g$，且延拓恒为零时 $g$ 必几乎处处为零。

给定非负势 $V$ 与 $lambda > 0$，加权空间 $H^s_(V,lambda)$ 以 $cal(B)_s(u,v) + lambda integral_E V u v dif x$ 为内积；若 $V$ 的某个下水平集测度有限，则它完备，并连续嵌入 $H^s$ 与 $L^q$（$2 <= q <= 2N/(N-2s)$，$2 s < N$）。若更有 $V(x) -> infinity$，则这些嵌入对严格次临界的 $q$ 以及 $2 s >= N$ 时的一切有限 $q >= 2$ 是紧的。向量值空间 $H^s(E; bb(R)^m)$ 是 $m$ 个标量空间的 $l^2$ 直积，其零外子空间到 $L^2(Omega; bb(R)^m)$ 的嵌入与对偶嵌入构成 Gelfand 三元组；$Omega$ 有界时该嵌入对一切 $s > 0$ 紧，并有无条件 Poincaré 不等式 $norm(u)_2^2 <= C [u]_(H^s)^2$。谱分数阶 Laplace 算子由偶的径向 Fourier 乘子给出，并与分布意义下的分数阶 Laplace 算子相容；超临界时（$2 s > N$）$H^s$ 连续嵌入 $C_0(E)$，并对逐点乘法封闭而成为 Banach 代数。

#theorem[Hardy–Littlewood–Sobolev 不等式][设 $E$ 为 $N$ 维实赋范空间，$mu$ 为 Haar 测度，$0 < alpha < N$。则存在只依赖于 $mu$ 与 $alpha$ 的常数 $C > 0$，使对一切 $g,h in L^(2N/(N+alpha))(E; mu)$，
$ abs(integral_E integral_E frac(g(x) h(y), norm(x-y)^(N-alpha)) dif y dif x) <= C norm(g)_(2N/(N+alpha)) norm(h)_(2N/(N+alpha)) . $]

相应的 Choquard 二次型在该空间上光滑，其导数即上述双线性型。同一框架还给出 Nemytskii 估计：若 $abs(f(s)) <= C (abs(s)^(a-1) + abs(s)^(b-1))$（$a,b>1$），则原函数 $F$ 满足 $norm(F(u))_(L^r) <= C (norm(u)_(r a)^a + norm(u)_(r b)^b)$。

#theorem[唯一延拓原理][设 $0 < s < 1$，$g$ 满足上述加权可积条件并在非空开集 $V$ 上几乎处处为零，又 $(-Delta)^s g = 0$ 在 $V$ 上按分布意义成立，则 $g = 0$ 几乎处处。对 $L^p$ 函数与 $H^s$ 中的元素同样成立。]
#proof[经分数阶 Poisson 延拓把方程化归为局部椭圆方程，再应用后者的唯一延拓。]

最后考虑有界开集 $Omega$ 上的分数阶 Schrödinger 算子 $(-Delta)^s + q$，其中 $q$ 本性有界且非负。零迹子空间上相应双线性型是强制的，故对每个外部数据 $psi in H^s(E)$，存在唯一的 $v_psi$ 使 $v_psi - psi$ 在 $Omega$ 外为零且 $cal(B)_q (v_psi, w) = 0$ 对一切零迹的 $w$ 成立；由此得到对称半正定的 Dirichlet–Neumann 算子。若 $W subset (overline(Omega))^c$ 是非空开集，则 $v_psi$（$psi$ 支于 $W$）在 $Omega$ 上的限制在 $L^2(Omega)$ 中稠密；$W = emptyset$ 时该集合退化为零空间，说明非空性不可去。

== 弗雷德霍姆算子、Calkin 代数与本质谱

设 $E$、$F$ 为赋范空间。有界线性算子 $T : E -> F$ 称为弗雷德霍姆算子，如果它的核与余核都是有限维的并且值域是闭的；其指标是核的维数与余核的维数之差。紧算子在有界算子代数中构成双边理想，弗雷德霍姆性正是模去这一理想之后的可逆性。

#definition[Calkin 代数与本质范数][设 $E$ 为巴拿赫空间，记 $cal(K)(E)$ 为 $E$ 上紧算子构成的双边理想。商代数 $cal(C)(E) = cal(B)(E) / cal(K)(E)$ 称为 Calkin 代数。算子 $T$ 的本质范数是它到紧算子的距离
$ norm(T)_"ess" = op("inf")_(K in cal(K)(E)) norm(T - K) , $
它与 Calkin 代数上的商范数一致；在巴拿赫空间上，本质范数为零恰好刻画紧算子。]

#theorem[Atkinson 定理][巴拿赫空间 $E$ 上的有界线性算子 $T$ 是弗雷德霍姆算子，当且仅当它在 Calkin 代数中的像可逆。]

#proof[若 $T$ 是弗雷德霍姆算子，可在核与余核的有限维补空间上取逆，得到模紧算子的双侧逆；反之，双侧参数逆给出 $T$ 的正则化子，核与余核分别嵌入有限秩算子的值域与核的补空间。]

Calkin 代数中可逆元的指标是到整数群的同态，并且在可逆元群上局部常值。严格奇异算子是指在任何闭的无穷维子空间上都不是下有界的算子；这一性质对加法封闭、包含全体紧算子，并且在算子范数拓扑中闭。算子 $T : X -> Y$ 称为非本质的，如果对每个 $S : Y -> X$，算子 $I - S T$ 都是弗雷德霍姆算子。Pietsch–Mertins 的核与余核同构表明，$I - S T$ 与 $I - T S$ 指标相同且同时为弗雷德霍姆算子；因此弗雷德霍姆性与指标在非本质扰动下保持不变。Kato 定理断言，从巴拿赫空间出发的严格奇异算子都是非本质的。完全不可比蕴含本质不可比，本质不可比又蕴含射影不可比。

#theorem[解析弗雷德霍姆定理][设 $U subset.eq bb(C)$ 为开连通集，$z arrow.r T(z)$ 是取值于弗雷德霍姆算子的全纯映射。那么要么 $T(z)$ 在 $U$ 上处处不可逆，要么它的不可逆点集在 $U$ 中离散；在后一种情形，预解式 $z arrow.r T(z)^(-1)$ 在每个奇点处只有有限秩系数的洛朗极点。]

#proof[指标的局部常值性与非零指标障碍给出第一种情形。否则用分块 Schur 补把问题化为有限维矩阵，其行列式全纯且不恒为零，故零点孤立；极点的洛朗系数由伴随矩阵给出，因而是有限秩算子。]

#definition[本质谱、Weyl 谱与 Browder 谱][设 $T$ 是 $E$ 上的有界算子，$mu in bb(K)$。若 $T - mu I$ 不是弗雷德霍姆算子，称 $mu$ 属于本质谱；若它不是指标为零的弗雷德霍姆算子，称 $mu$ 属于 Weyl 谱；若它不是具有有限升降的弗雷德霍姆算子，称 $mu$ 属于 Browder 谱。]

三者满足 $sigma_"ess"(T) subset.eq sigma_W (T) subset.eq sigma_B (T) subset.eq sigma(T)$，而本质谱等同于 $T$ 在 Calkin 代数中的像的谱。交换的紧扰动不改变 Browder 谱。若 $T$ 是希尔伯特空间上的自伴算子，则本质谱与 Weyl 谱相同，谱中不属于本质谱的点恰为孤立的有限重特征值；正规算子的情形同样成立。对复巴拿赫空间上的算子，由 Nussbaum–Gelfand 公式，$norm(T^n)_"ess"^(1/n)$ 收敛于本质谱半径；本质谱半径严格小于 $1$ 的算子称为拟紧算子。

#theorem[外谱分裂][设 $T$ 是复巴拿赫空间 $E$ 上的有界算子，$r_"ess"(T)$ 为其本质谱半径，$rho > r_"ess"(T)$。则存在与 $T$ 交换的连续幂等投影 $P$，把 $E$ 分解为 $op("ker") P plus.o op("ran") P$，使得 $T$ 在 $op("ran") P$ 上的限制的谱是有限集 $sigma(T) inter lr(\{ z in bb(C) | rho < abs(z) \})$，而在 $op("ker") P$ 上 $T$ 的迭代比任何 $r > rho$ 的 $r^n$ 衰减得更快。]

#proof[半径之外 $T - mu I$ 是指标为零的弗雷德霍姆算子并且具有有限升降，因而其 Riesz 投影有限秩；把这些投影相加得到 $P$，余下的部分由 Gelfand 公式控制。]

B-Fredholm 算子要求存在 $n$，使 $T^n$ 的值域是闭的且 $T$ 在其上的限制是弗雷德霍姆算子；稳定迭代次数 $op("dis")(T)$ 是使 $op("ker") T inter op("ran") T^n$ 稳定的最小的 $n$。左、右 B-Fredholm 算子相应地由值域与核的互补条件刻画。

#theorem[B-Fredholm 算子的 Atkinson 型定理][巴拿赫空间 $X$ 上的有界算子 $T$ 是 B-Fredholm 算子，当且仅当它在商代数 $cal(B)(X) / cal(F)(X)$ 中的像 Drazin 可逆，其中 $cal(F)(X)$ 是有限秩算子理想；$T$ 是左或右 B-Fredholm 算子，当且仅当该像相应地左或右 Drazin 可逆。]

最后考虑由扰动类得到的群结构。巴拿赫空间 $E$ 上的扰动类是包含全体有限秩算子的双边理想 $P$，并且满足 $Phi(E) + P = Phi(E)$，其中 $Phi(E)$ 是弗雷德霍姆算子之集。相应的弗雷德霍姆群是 $cal(B)(E)$ 中形如 $I + K$、$K in P$ 的可逆算子之群，它经平移同胚于 $P$ 中的一个开集，因而是巴拿赫–李群。若 $E$ 带有由舒德尔基给出的旗，则有限维子群 $"GL"(n)$ 的并 $"GL"(infinity)$ 赋予诱导极限拓扑，广义 Palais–Švarc 引理断言包含映射 $"GL"(infinity) -> "GL"_P (E)$ 是同伦等价。块 Toeplitz 算子给出具体的指标计算：对圆周上处处可逆的连续矩阵值符号 $A$，相应的块 Toeplitz 算子 $T_A$ 是弗雷德霍姆算子，且 $op("ind") T_A = - op("wind")(op("det") A)$。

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

== Orlicz 函数、Baire 测度与求和矩阵

#definition[Orlicz $N$-函数][设 $phi : bb(R) -> bb(R)$ 连续、偶，在 $bb(R)$ 上凸，满足 $phi(0) = 0$，在 $(0, infinity)$ 上严格递增，并且 $lim_(x -> 0) phi(x) / x = 0$，$lim_(x -> infinity) phi(x) / x = infinity$。]

这类函数在原点处可微且导数为 $0$，处处非负，并且 $abs(x) <= abs(y)$ 蕴含 $phi(x) <= phi(y)$。其 Legendre–Fenchel 共轭由 $phi^*(y) = sup_(x in bb(R)) (x y - phi(x))$ 给出；超线性增长保证上确界有限，于是得到减法形式的 Fenchel–Young 不等式 $x y - phi(x) <= phi^*(y)$。共轭保持偶性并对函数的逐点序反转，伸缩公式 $(x mapsto a phi(b x))^*(y) = a phi^*(y / (a b))$ 对 $a > 0$、$b != 0$ 成立。若 $phi$ 偶且在 $0$ 处连续，则对 $a > 0$、$epsilon > 0$，估计 $phi^*(epsilon / a) <= B$ 等价于对所有 $lambda > 0$ 有 $lambda epsilon - phi(a lambda) <= B$；对 $N$-函数而言，偶性、连续性与有界性条件自动满足。

#theorem[Legendre–Fenchel 对偶][若 $phi$ 为 Orlicz $N$-函数，则 $phi^*$ 也是 Orlicz $N$-函数。]

#proof[偶性与凸性由共轭的一般性质得到，$phi^*(0) = 0$ 来自 $phi$ 的超线性增长；严格单调性与两个极限由 Fenchel–Young 不等式及其反向估计得到。]

若一个 $N$-函数在 $abs(x) <= x_0$ 上等于 $c x^2$（$c > 0$），则称其为二次 $N$-函数；此时共轭在 $abs(y) <= 2 c x_0$ 上等于 $y^2 / (4 c)$。标准的幂二次族为
$ phi_p(x) = cases(x^2 / 2 & "若" abs(x) <= 1, abs(x)^p / p - 1 / p + 1 / 2 & "否则")。 $
当 $1 < p$ 时 $phi_p$ 是二次 $N$-函数，$p = 2$ 时它就是 $x^2 / 2$；$p = 1$ 时得到 Huber 损失，此时 $phi_1(x) / x -> 1$，故不满足超线性条件。设 $1 < p$、$1 < q$ 且 $1/p + 1/q = 1$，则 $phi_p^* = phi_q$，其证明在二次核心之外归结为幂函数的共轭 $abs(x)^p / p mapsto abs(y)^q / q$，在核心之内由二次型直接计算；特别地 $phi_2$ 自对偶。作为应用，对 $K > 0$、$beta > 0$ 有 $integral_0^infinity e^(-K x^beta) dif x = (1/beta) K^(-1/beta) Gamma(1/beta)$，且级数 $sum_(n >= 1) e^(-K n^beta)$ 收敛，积分判别法同时给出其尾和的定量上界。

#definition[Baire $sigma$-代数][设 $X$ 为拓扑空间。使所有紧支撑连续实值函数都可测的最小 $sigma$-代数称为 $X$ 上的 Baire $sigma$-代数。]

Baire 可测集总是 Borel 可测的。若 $f$ 紧支撑连续且 $a > 0$，则 $f^(-1)(lr([a, infinity)))$ 是紧 $G_delta$ 集；反之在局部紧 Hausdorff 空间上，每个紧 $G_delta$ 集是某个取值于 $[0,1]$ 的紧支撑连续函数的水平集 $f^(-1)(\{1\})$。

#theorem[Baire $sigma$-代数的刻画][在局部紧 Hausdorff 空间上，由紧支撑连续实值函数生成的 $sigma$-代数等于由紧 $G_delta$ 集生成的 $sigma$-代数；特别地，每个紧 $G_delta$ 集都是 Baire 可测的。]

两个方向的包含关系分别由上述两类水平集表示给出。Lebesgue 可积函数在有限测度中按 vague 拓扑稠密：对 $bb(R)^n$ 上的每个有限 Borel 测度 $mu$，存在可积函数列 $(f_k)$，使对每个有界连续函数 $g$ 有 $integral g f_k dif x -> integral g dif mu$。Fubini–Tonelli 定理的假设不可削弱。在 $[0,1] times [0,1]$ 上，第一因子取 Lebesgue 测度，第二因子取计数测度，则存在与乘积测度在所有可测集上一致的 Borel 测度 $pi$，使对角线集的两个累次积分不相等：它在第二因子上的截面是单点，在第一因子上的截面测度为零。又取核 $f(m,n)$，当 $m = n$ 时为 $1$，当 $m = n+1$ 时为 $-1$，其余为 $0$，在 $bb(N) times bb(N)$ 上配计数测度，则每一片与外层被积函数都可积，两个累次积分存在但不相等，而 $abs(f)$ 的二重积分发散。在可数–余可数 $sigma$-代数与只取 $0$、$1$ 的测度下，以第一不可数序数为例可得乘积可测性失效的反例。

#definition[正则求和矩阵][设 $a_(i j) in bb(C)$。若对每个收敛序列 $s_j -> L$，级数 $sigma_i = sum_(j=0)^infinity a_(i j) s_j$ 对每个 $i$ 收敛且 $sigma_i -> L$，则称 $(a_(i j))$ 为正则求和矩阵。]

#theorem[Silverman–Toeplitz 定理][矩阵 $(a_(i j))$ 是正则求和矩阵，当且仅当每一列趋于 $0$、各行的 $ell^1$ 范数一致有界，并且行和趋于 $1$。]

#proof[必要性由对常值序列与特征序列的检验得到；充分性把 $s_j$ 写成 $L$ 与一个趋于零的余项之和，用行和条件处理主项，用行范数的一致界与列条件控制余项。]

算术平均矩阵 $a_(i j) = 1/(i+1)$（$j <= i$）把某个无界序列变为收敛于 $0$ 的序列，因而严格推广普通收敛；零矩阵则不是正则的。给定 $r_i in [0,1)$ 且 $r_i -> 1$，Abel 矩阵 $a_(i j) = (1 - r_i) r_i^j$ 是正则求和矩阵，并把无界交错序列 $(-1)^j (j+1)$ 变为收敛于 $0$ 的序列。

== 紧集上光滑映射空间与离散 Hardy 空间的原子分解

设 $E$、$F$ 为实赋范空间。把微分结构与一致范数结合起来的 $C^m$ 映射空间，既是连续一侧极大函数估计的框架，也是离散一侧 Whitney 覆盖与原子分解的出发点。

#definition[$C^m$ 映射空间][
设 $U subset.eq E$ 为子集，$m in bb(N)$。映射 $f : U -> F$ 称为 $U$ 上的 $C^m$ 映射，若它到 $E$ 的零延拓在 $U$ 上 $m$ 次连续 Fréchet 可微；记全体此类映射为 $C^m(U, F)$。当 $U$ 紧，且 $m = 0$ 或 $U$ 上唯一可微时，令
$ norm(f) = sum_(k=0)^m op("sup")_(u in U) norm(D^k f(u)) , $
其中 $D^k f(u)$ 是 $k$ 阶迭代 Fréchet 导数。则 $C^m(U, F)$ 关于逐点加法与数乘成为实赋范空间。
]

该空间对逐点加法与数乘封闭，各阶导数场 $u |-> D^k f(u)$ 在 $U$ 上连续；逐点求值与求导对 $f$ 和 $u$ 联合连续，且任一点处 $k <= m$ 阶导数的算子范数都不超过 $norm(f)$。若对每个 $k <= m$ 有 $norm(D^k f(u)) <= C_k$ 在 $U$ 上一致成立，则 $norm(f) <= sum_(k=0)^m C_k$。包含映射 $C^m(U, F) -> C(U, F)$ 以及 $m <= n$ 时的降阶映射 $C^n(U, F) -> C^m(U, F)$ 都是范数不超过 $1$ 的连续线性映射。在 $E = bb(R)^d$ 的情形，沿坐标词定义的多重指标偏导数与迭代导数一致，而总阶数不超过 $m$ 的多重指标恰有 $binom(m+d, d)$ 个。若 $F$ 完备、$U$ 紧凸，且 $m >= 1$ 时 $U$ 的内部非空，则 $C^m(U, F)$ 完备；$m = 0$ 时这归结为有界连续映射空间的完备性，$m >= 1$ 时由各阶导数场的一致收敛逐阶恢复极限的导数。

#theorem[Arzelà–Ascoli 型紧性][
设 $E$ 有限维，$F$ 为真赋范空间，$U$ 为紧凸集，且当 $m >= 1$ 时内部非空。$C^m(U, F)$ 中任一闭的、范数有界的子集，若其成员的 $m$ 阶导数在 $U$ 上具有一致的 Lipschitz 常数，则相对紧。特别地，
$ B_(R, L) = lr(\{ f in C^m(U, F) | norm(f) <= R, norm(D^m f(x) - D^m f(y)) <= L norm(x - y) \}) $
在 $C^m(U, F)$ 中闭且紧。
]
#proof[范数有界与 $m$ 阶导数的一致 Lipschitz 性给出直到 $m$ 阶导数的等度连续与一致有界性，再由紧集上的 Arzelà–Ascoli 定理及 $E$ 的有限维性得到相对紧性；闭性由范数与导数差的连续性直接得到。]

光滑性的提高并不带来紧性：在对称单位区间 $U = [-1, 1]$ 上，对任意 $R >= 3$，$C^(m+1)(U, bb(R))$ 中半径 $R$ 的闭球在 $C^m(U, bb(R))$ 中的像既不闭也不相对紧。另一方面，只要 $U$ 内部非空，多元单项式在 $C^m(U, bb(R))$ 中线性无关，因而球 $B_(R, L)$ 的线性张成是无限维的；这一结论对一般的非平凡赋范空间 $E$、$F$ 同样成立。

#definition[离散 Whitney 覆盖][
设 $n >= 1$，$Omega subset.eq bb(Z)^n$ 为有限集，$d$ 为矩阶。第 $s$ 层二进立方体的边长为 $L(s) = 4 (d + 1) 2^s$。取所有与 $Omega$ 相交的基尺度立方体，并向每个方向扩张一个单位立方体得到缓冲集；对缓冲集中的每个基立方体取其某个二进祖先，层数由它到 $Omega$ 外格点的距离确定，所得有限立方体族记为 $W(Omega)$，缓冲集之外的基尺度立方体记为 $W_("ext")(Omega)$。
]

每个 $Q in W(Omega)$ 在 $ell^infinity$ 距离不超过 $10 L(Q)$ 处有 $Omega$ 之外的格点；$W(Omega) union W_("ext")(Omega)$ 中立方体的闭盒覆盖 $bb(R)^n$；与 $Q$ 的 $3/2$ 倍膨胀相交的立方体组成有限的邻域集，且当 $Omega_1 subset.eq Omega_2$ 时相应立方体的层数至多相差 $1$。该覆盖配有全局光滑的单位分解：权函数 $eta_Q$ 由重标伸缩的紧支光滑函数经光滑求逆归一化得到，支集含于以 $c_Q$ 为中心、半径 $L(Q)$ 的对称立方体中，并满足与 $Omega$、$Q$ 无关的估计 $norm(D^k eta_Q) <= C(n, N) L(Q)^(-k)$。在每个 $Q in W(Omega)$ 上，格点函数 $h$ 可按权 $eta_Q$ 投影为次数不超过 $d$ 的多项式 $P_Q$，使 $h - P_Q eta_Q$ 的次数不超过 $d$ 的离散矩全部为零，且
$ abs(P_Q(j)) <= C(n, d) max_(abs(beta) <= d) abs(frac(1, abs(Q)) sum_(i in Q) h(i) e_beta^Q(i)) , $
其中 $e_beta^Q$ 是以 $c_Q$ 为中心、按 $L(Q)$ 重标的多项式。以 $eta_Q$ 加权的多项式矩则由离散大极大函数控制。

连续一侧的出发点是 Poisson 核 $P_t(x) = c_n t (t^2 + norm(x)^2)^(-(n+1)/2)$ 及其延拓 $(P_t F)(x) = integral_(bb(R)^n) P_t(x - y) F(y) dif y$。径向极大函数为 $P_* F(x) = op("sup")_(t > 0) abs((P_t F)(x))$，切向 Peetre 极大函数为 $U_lambda^(**) F(x) = op("sup")_(t > 0) op("sup")_(y) abs((P_t F)(y)) (1 + norm(x - y)/t)^lambda$，大极大函数 $cal(M)_N F$ 则对光滑、支集在单位球内且各阶导数不超过 $1$ 的检验函数取上确界。

#theorem[径向极大函数控制大极大函数][
设 $0 < p <= 1$，$lambda = n/p + 1$。对每个有界连续函数 $F : bb(R)^n -> bb(C)$，
$ integral_(bb(R)^n) (U_lambda^(**) F)^p dif x <= C(n, p) integral_(bb(R)^n) (P_* F)^p dif x , $
并且 $cal(M)_N F$ 逐点被 $U_lambda^(**) F$ 控制，因而也有 $integral_(bb(R)^n) (cal(M)_N F)^p dif x <= C integral_(bb(R)^n) (P_* F)^p dif x$。
]
#proof[取带消失矩的 Poisson 核组合 $Psi = sum_j c_j P_(a_j)$，其中 $a_j = 1 + j/(2L+1)$，$sum_j c_j = 1$，$sum_j c_j a_j^m = 0$ 对 $1 <= m <= 2L+1$ 成立；以 $Psi$ 及其半尺度之差作二进望远镜求和，把各尺度的增量归结为径向极大函数，再用 Peetre 极大函数控制检验函数在 $x$ 处的取值。]

回到格点。取频域支集在 $[-3/8, 3/8]$ 内的一维光滑截断函数，其逆 Fourier 变换的张量积给出 $bb(R)^n$ 上的带限 Schwartz 核 $K$。对格点函数 $b$，连续带限延拓为 $F(x) = sum_(j in bb(Z)^n) b(j) K(x - j)$，并且 $integral_(bb(R)^n) (P_* F)^p dif x <= C norm(b)_(H^p(bb(Z)^n))^p$。把 $b$ 分裂为低频卷积 $b_("low")(k) = sum_(j in bb(Z)^n) b(j) K(k - j)$ 与高频残差 $b_("high") = b - b_("low")$，上述连续极大函数不等式即转移为 $b_("low")$ 的离散大极大函数的 $ell^p$ 估计。

#theorem[离散 Calderón–Zygmund 原子分解][
设 $n >= 1$，$0 < p <= 1$，$N in bb(N)$。若格点函数 $f : bb(Z)^n -> bb(C)$ 的离散大极大函数 $cal(M)_N^d f$ 属于 $ell^p(bb(Z)^n)$，则存在离散 $(p, infinity, d_p)$ 原子 $a_r$ 与系数 $lambda_r$，使得 $f = sum_r lambda_r a_r$ 逐点收敛，且 $sum_r abs(lambda_r)^p$ 由 $norm(cal(M)_N^d f)_(ell^p)^p$ 控制。
]
#proof[在离散大极大函数的水平集上作 Whitney 覆盖，用单位分解与加权多项式投影把 $f$ 分解为局部多项式部分与消失矩部分；前者由大极大函数的加权矩估计控制，高频残差再按带限核的超多项式衰减与矩的消失展开为原子级数。]

== 权函数、相对分离集与几类函数空间

设 $E$ 为拓扑空间。称 $w : E -> bb(R)$ 为权函数，若它连续且处处严格正。若 $E$ 带加法，称 $w$ 次乘，若 $w(x + y) <= w(x) w(y)$；称 $w$ 对称，若 $w(-x) = w(x)$。对 $m, nu : E -> bb(R)$，若存在 $C > 0$ 使 $m(x + y) <= C m(x) nu(y)$，则称 $m$ 关于 $nu$ 适度。在 $bb(R)^d$ 上，称 $nu$ 平衡，若存在 $a, b > 0$，使对任意 $x$ 与 $y in lr([0, 1])^d$ 均有 $a nu(x) <= nu(x + y) <= b nu(x)$。

#definition[可容许权函数][
设 $E$ 为实赋范空间。称正函数 $nu : E -> bb(R)$ 满足 GRS 条件，若对每个 $z in E$ 有 $lim_(n -> infinity) nu(n z)^(1/n) = 1$。称 $nu$ 为 Gröchenig–Leinert 可容许的，若它满足 GRS 条件，且存在连续的分离半范数 $p$ 与连续函数 $rho$，使 $nu(x) = exp(rho(p(x)))$。
]

次乘、对称且严格正的权函数必满足 $w(x) >= 1$；次乘性本身表明 $w$ 关于自身适度，常数可取 $1$。在 $bb(R)^d$ 上，连续的正次乘权函数都是平衡的，证明用到凹函数的两条初等事实：非负凹函数单调不减，在 $0$ 处取零的凹函数次可加。标准例子是多项式权 $(1 + norm(x))^s$（$s >= 0$）与次指数权 $exp(alpha norm(x)^beta) (1 + norm(x))^s$（$0 <= alpha$，$0 < beta < 1$，$s >= 0$），二者在任意赋范空间上可容许；可容许权乘以多项式权仍可容许。每个可容许权自带典则递减逼近 $nu_n(x) = exp(rho(p(x) + n) - rho(n))$：它关于 $n$ 递减，在紧集上一致收敛于 $1$，且对每个 $epsilon > 0$，当 $n$ 充分大时 $nu_n(x) - 1 <= epsilon nu(x)$ 一致成立。

称 $X subset bb(R)^d$ 相对分离，若存在 $M$，使每个平移单位立方体 $x + lr([0, 1])^d$ 至多含 $X$ 的 $M$ 个点；这样的集合必可数。

#theorem[相对分离集的计数与离散核估计][
设 $X subset bb(R)^d$ 相对分离。则存在 $C > 0$，使对任意 $l$ 与 $R >= 0$，集合
$ X inter lr(\{ y | norm(y - l) <= R \}) $
至多含 $C (1 + R)^d$ 个点。若 $s > d$，则级数 $sum_(k in X) (1 + norm(x - k))^(-s)$ 对每个 $x$ 收敛，且存在 $C > 0$ 使
$ sum_(n in X) (1 + norm(k - n))^(-s) (1 + norm(l - n))^(-s) <= C (1 + norm(k - l))^(-s) $。
]

#proof[
用单位立方体覆盖闭球并逐块计数即得计数界。核估计中把求和按 $n$ 到 $k, l$ 的距离分层：每层点数由分离性控制，距离越大核越小，对角项与离对角项分别处理。
]

整数格点相对分离，而收敛序列 $lr(\{ 1 / (n + 1) | n in bb(N) \})$ 虽有界可数却不相对分离。

设 $M$ 为伪度量空间，$E$ 为半赋范交换群。全体 Lipschitz 映射构成半赋范交换群，范数为最优 Lipschitz 常数 $sup_(x != y) norm(f(x) - f(y)) / op("dist")(x, y)$；连续线性映射的这一常数等于其算子范数。要求 $f(0) = 0$ 的带基点子空间在 $E$ 完备时是 Banach 空间，并等距嵌入原空间。双 Lipschitz 等价对复合与取逆封闭，保持基点的版本同样如此。

#theorem[和范数 Lipschitz 空间][
设 $X$ 为伪度量空间，$E$ 为赋范交换群。有界 Lipschitz 映射 $F : X -> E$ 赋以范数
$ norm(F) = sup_(x in X) norm(F(x)) + sup_(x != y) norm(F(x) - F(y)) / op("dist")(x, y) $
后构成赋范交换群，$E$ 完备时它完备。若 $A$ 为赋范交换代数，则该空间是赋范代数，且 $norm(F G) <= norm(F) norm(G)$。
]

在非空紧度量空间上，保持单位元的复线性等距同构由满射度量等距诱导；连续复线性算子是 Hermitian 的当且仅当它是实数倍的恒等算子。两点空间上的例子表明，这两条刻画在和范数下与连续函数空间的情形确有差别。

设 $Phi : lr([0, infinity)) -> lr([0, infinity))$ 连续、凸，$Phi(0) = 0$ 且在正半轴上严格正，则称 $Phi$ 为 Orlicz 函数。此时 $Phi$ 严格递增并趋于无穷，对 $theta in lr([0, 1])$ 有 $Phi(theta t) <= theta Phi(t)$；其单调反函数满足 $Phi^(-1)(y) <= t$ 当且仅当 $y <= Phi(t)$。右导数处处存在；称 $Phi$ 为 N 函数，若 $Phi'_+(0) = 0$ 且 $Phi'_+(t) -> infinity$，这分别等价于 $Phi(t) / t -> 0$（$t -> 0^+$）与 $Phi(t) / t -> infinity$。其 Legendre–Fenchel 共轭 $Phi^*(s) = sup_(t >= 0) (s t - Phi(t))$ 仍为 N 函数，Young 不等式 $t s <= Phi(t) + Phi^*(s)$ 成立且上确界可达。典型的例子有 $t^alpha$（$alpha >= 1$）、$exp t - 1$ 与 $exp(t - t^(-1))$。

#definition[Musielak–Orlicz 序列空间][
设 $iota$ 为指标集，$bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$(Phi_m)_(m in iota)$ 为一族 Orlicz 函数，模为 $rho(p) = sum_(m in iota) Phi_m(norm(p_m))$。模序列类 $c_Phi$ 由使 $rho(p) < infinity$ 的序列组成；大空间 $ell_Phi$ 由存在 $r > 0$ 使 $rho(r^(-1) p) < infinity$ 的序列组成，并赋 Luxemburg 范数 $norm(p) = inf lr(\{ r > 0 | rho(r^(-1) p) <= 1 \})$；小空间 $h_Phi$ 是有限支撑序列在 $c_Phi$ 中生成的闭包。
]

#theorem[δ₂ 条件与三类空间的相等][
若存在 $eta, delta > 0$ 与非负可和序列 $(a_m)$，使只要 $Phi_m(t) <= delta$ 就有 $Phi_m(2 t) <= eta Phi_m(t) + a_m$，则 $h_Phi = c_Phi = ell_Phi$；反之三者相等也蕴含该条件。充分条件是一致全局 $Delta_2$ 条件，或原点处的一致 $Delta_2$ 条件再加上每个 $t > 0$ 处的余有限正下界。常值族的情形退化为经典结论：$h_Phi = ell_Phi$ 当且仅当 $Phi$ 在原点满足 $Delta_2$ 条件。
]

规范单位向量构成小空间的无条件 Schauder 基，坐标泛函连续，其范数由 $Phi_m^(-1)(1)$ 给出；对加权幂族有 $norm(p)^alpha = sum_m mu_m norm(p_m)^alpha$。

在 $d$ 维环面 $bb(T)^d = (bb(R) / bb(Z))^d$ 上配哈尔概率测度。记一维 de la Vallée Poussin 核为 $V_N$，八进带通核为 $psi_a = V_(8^(a+1) - 1) - V_(2 dot 8^a - 1)$，其 Fourier 系数支在 $lr([4 dot 8^a, 8^(a+1)))$ 内；多维核取逐坐标张量积 $psi_r(x) = product_i psi_(r_i)(x_i)$。对各向异性指标 $u$ 递归地按坐标取 $L^(u_i)$ 范数，得到混合 $L^u$ 范数，常指数时它与通常的 $L^p$ 范数一致。

#theorem[混合范数 Nikolskii 不等式][
设 $1 <= p <= q <= infinity$，$g(x) = sum_(abs(k) <= N) e_k(x) c_k$ 为取值于 Banach 空间的三角多项式，则
$ norm(g)_(L^q(bb(T))) <= 15 (N + 1)^(1/p - 1/q) norm(g)_(L^p(bb(T))) $。
在 $bb(T)^d$ 上对各向异性指标 $u <= v$，存在只依赖维数与指标的常数 $C$，使 $ norm(g)_(L^v) <= C product_i (N_i + 1)^(1/u_i - 1/v_i) norm(g)_(L^u) $。
]

#proof[
一维情形由卷积的 Young 不等式与 de la Vallée Poussin 核的一致 $L^r$ 界给出；多维情形对各频率块逐坐标递归地应用一维估计，并结合多元各向异性 Hölder 不等式。
]

作为推论，Temlyakov 的双曲二进块平方和聚合不等式成立：对 $1 < p < q < infinity$，存在 $C = C(d, p, q)$，使对任意有限族支撑在互不相交二进频率块上的三角多项式 $f_j$，
$ norm(lr((sum_j abs(f_j)^2)^(1/2)))_(L^q) <= C norm(lr((sum_j abs(f_j)^2)^(1/2)))_(L^p) $。
双曲交叉频率盒与八进双曲壳的基数有上界与精确公式，层数可按 $2^n ≳ m / (log m)^(d - 1)$ 选取；配套的还有混合 Sobolev 权的尾部估计、Rademacher 乘子界与 $d$ 重 Khintchine 下界，以及多元周期 Littlewood–Paley 的 $L^q$ 上界。支撑在有限频率集上的 $r$ 维系数子空间中，总有单位向量，其三角多项式的上确界范数至少为 $sqrt(r)$。

== 函数方程的基本理论

设 $X$ 与 $Y$ 为交换群。映射 $f : X -> Y$ 的 Cauchy 差为 $cal(C) f (x, y) = f (x + y) - f (x) - f (y)$。它恒为零当且仅当 $f$ 可加；每个 Cauchy 差都是对称的二闭上链，而在开正锥上每个对称二闭上链又都是某个函数的 Cauchy 差。可加映射是次数不超过 $1$ 的群多项式，平行四边形映射是次数不超过 $2$ 的群多项式；一般地，次数不超过 $2$ 的群多项式恰可分解为平行四边形项、可加项与常数之和。

#definition[二次方程与达朗贝尔方程][设 $X$ 为交换群。映射 $f : X -> Y$ 称为二次的，若对一切 $x, y in X$ 有 $f (x + y) + f (x - y) = 2 f (x) + 2 f (y)$。实函数 $H : bb(R) -> bb(R)$ 称为满足达朗贝尔方程，若对一切 $x, y in bb(R)$ 有 $H (x + y) + H (x - y) = 2 H (x) H (y)$。]

二次方程与它的三变量形式在特征零除环上的模中彼此等价。

#theorem[二次映射的表示与单项式的独立性][设 $Y$ 为特征零除环上的模。则 $f$ 为二次映射当且仅当它满足三变量二次方程，此时 $f$ 是某个对称双可加映射的对角线，$f$ 为偶函数且 $f (n x) = n^2 f (x)$。又若 $a_1, dots, a_n$ 是交换群 $G$ 上取值于特征零域 $bb(F)$ 的线性无关的可加函数，则由多重指标标号的单项式 $x |-> product_i a_i (x)^(alpha_i)$ 线性无关；等价地，在每一点取值都为零的多元多项式必为零多项式。]

两种方程的等价性由代换与二等分得到，对称双可加映射由极化构造；单项式的独立性则对多项式的次数作归纳。

复向量空间之间的映射称为圆齐次的，若对一切模为 $1$ 的 $mu in bb(C)$ 有 $f (mu x) = mu f (x)$。可加且圆齐次的映射必为复线性映射，不需要任何拓扑或范数假设；复共轭可加且实线性，却不是圆齐次的。

#theorem[实直线上连续解的分类][设 $H$ 连续且满足达朗贝尔方程。则 $H$ 或恒为零，或恒为 $1$，或存在 $k in bb(R)$ 使 $H (t) = op("cos") (k t)$，或为某个双曲余弦 $op("cosh") (c t)$，其中 $c > 0$；若 $H (0) = 1$ 且 $H'' (0) = 1$，则 $H = op("cosh")$。又若 $phi : bb(R) -> bb(C)$ 连续且满足 $phi (s + t) = phi (s) phi (t)$，则 $phi$ 或恒为零，或存在 $c in bb(C)$ 使 $phi (t) = op("exp") (c t)$；若 $phi$ 处处模不超过 $1$，则 $c$ 为纯虚数。]

#proof[方程本身迫使 $H (0)$ 取 $0$ 或 $1$，$H (0) = 0$ 时 $H$ 恒为零，$H (0) = 1$ 时 $H$ 为偶函数；连续性再把 $H$ 提升为二阶连续可微函数，由常微分方程解的唯一性得到分类。指数型方程先由积分平均证明可微性，再由 $phi' = phi' (0) phi$ 得出结论。]

几乎处处成立的方程同样只给出仿射解：若 $phi$ 几乎处处可测，且对乘积测度几乎处处的 $(x, y)$ 满足 $phi (x + y) = phi (x) + phi (y)$，则 $phi (x) = c x$ 几乎处处；若 $A (x) + B (y) = C (x + y)$ 对几乎处处成立且 $C$ 可测，则三者都是有共同斜率的仿射函数。乘法型与对数型的相应变体同样成立，可测性不可省去。

#theorem[Hyers–Ulam 稳定性][设 $S$ 为交换半群，$E$ 为实 Banach 空间。若 $f : S -> E$ 满足 $norm(f (x + y) - f (x) - f (y)) <= epsilon$，则存在唯一的可加映射 $A : S -> E$ 使 $norm(f (x) - A (x)) <= epsilon$。它由二进重标度序列的极限 $A (x) = lim_(n -> infinity) 2^(-n) f (d_n (x))$ 给出，其中 $d_n$ 为 $n$ 次倍加，误差以 $epsilon / 2^n$ 的速度几何收敛。乘法型与对数型方程有相应的结论。]

在一般的半群 $S$ 上，称 $chi : S -> bb(C)$ 为乘法特征，若 $chi (x y) = chi (x) chi (y)$；函数 $f$ 称为中心的，若 $f (x y) = f (y x)$，称为阿贝尔的，若它中心且 $f (x y z) = f (x z y)$。称 $(f, g)$ 满足正弦加法律，若 $f (x y) = f (x) g (y) + f (y) g (x)$。

#theorem[半群上的正弦加法律与达朗贝尔变体][非零乘法特征在整环上线性无关。任意半群上正弦加法律的非零解分成五族，由乘法特征、特征的正弦型映射以及零理想 $I_chi = lr(\{ x in S | chi (x) = 0 \})$ 上的分层延拓给出，且解的各分量都是阿贝尔函数。设 $sigma$ 为对合自同构，则满足 $f (x y) + f (sigma (y) x) = 2 f (x) f (y)$ 的非零、中心、$sigma$-偶解恰为 $frac(1, 2) (chi (x) + chi (sigma (x)))$。在拓扑半群上，解的连续性自动传递给各个特征与各层分量。]

#proof[线性无关性由对特征个数的归纳得到。分类则按 $chi$ 是否为零把 $S$ 分层，逐层化归为非零部分上的可加函数与素层上的乘子条件。]

#theorem[信息基本方程][设 $h : (0, 1) -> bb(R)$ 满足 $h (x) = h (1 - x)$ 以及 $h (x) + (1 - x) h (y / (1 - x)) = h (y) + (1 - y) h (x / (1 - y))$。若 $h$ 在每个闭子区间上可积，则存在 $c in bb(R)$ 使 $h (x) = c (x op("log") x + (1 - x) op("log") (1 - x))$；连续性或更弱的正则性假设给出同一结论。在开单位立方体上，带乘法权的信息基本方程的解按权为零、常一、投影或一般乘法函数四种情形完全分类。]

#proof[先由对称性把方程化为对数函数满足的加法关系，再用可积性或连续性排除病态的对数函数；高维情形先证明乘法权与对数映射的坐标分解。]

其余方程的结论同样明确。连续区间上的对合或为恒等映射，或严格递减且有唯一不动点。二进中点算子的核在基点可微时恰为仿射函数，其右逆由伸缩级数给出。满足 $f (x^n) = x^(n - m) g (x^m)$ 的两个可加映射都是有理数导子与线性映射之和。非负可加函数在非负半轴上必为线性函数，勾股型方程的解必为 $c r^2$。$p$-可加映射若在正测度的可测集上有上界，则自动连续，是坐标乘积的倍数。

== 函数空间

#definition[几乎自守与几乎周期函数][设 $E$ 为复 Banach 空间。连续函数 $f : bb(R) -> E$ 称为几乎自守的，若对每个实数列 $(s_n)$ 存在严格递增的子列 $(s_(phi(n)))$ 与函数 $tilde(f)$，使 $f(t + s_(phi(n))) -> tilde(f)(t)$ 且 $tilde(f)(t - s_(phi(n))) -> f(t)$ 对每个 $t in bb(R)$ 成立。若这两个极限在每个紧集上一致，则称 $f$ 为紧几乎自守的；若在整个 $bb(R)$ 上一致，则称 $f$ 为 Bochner 几乎周期的。整数序列的逐点版本与一致版本分别给出离散几乎自守序列与离散几乎周期序列。]

#theorem[几乎自守函数的性质][几乎自守函数的值域有界且相对紧；紧几乎自守函数恰为一致连续的几乎自守函数。几乎自守函数、Bochner 几乎周期函数及其离散版本对逐点加法、取负、数乘封闭，值域在赋范环中时还对逐点乘法封闭；这些类在有界连续函数空间中构成闭子空间，故当 $E$ 完备时为 Banach 空间。]

#proof[有界性由逐点极限与范数的下半连续性得到，相对紧性则由两向极限推出；紧几乎自守的刻画在于把逐点收敛加强为紧集上的一致收敛。]

设 $E$ 为有限维实内积空间并赋 Lebesgue 测度，$F$ 为复 Banach 空间。固定原点的光滑径向截断函数及其非齐次 Littlewood–Paley 分解，非齐次 Besov 空间 $B_(p,q)^s (E; F)$ 由加权二进块序列的 $ell^q(L^p)$ 范数定义。在区域对 $(D, D_1)$ 上，以差商 $norm(xi)^(-alpha) norm(Delta_xi g)_(L^q(D))$ 对容许平移步长取上确界，得到物理空间的差商 Besov 空间 $B_q^(alpha, infinity)(D; D_1; F)$，它同样是完备的。

#theorem[Besov 空间的基本性质][遗忘映射 $B_(p,q)^s(E; F) -> cal(S)'(E, F)$ 是单射连续线性映射；低通截断 $S_N u = sum_(k < N) Delta_k u$ 的范数关于 $N$ 一致有界，且当 $q < infinity$ 时 $S_N u -> u$，从而当 $p < infinity$ 且 $q < infinity$ 时 Schwartz 函数在 $B_(p,q)^s(E; F)$ 中稠密。Bessel 位势 $J^t$ 使光滑度平移：$J^t u in B_(p,q)^(s-t)$ 当且仅当 $u in B_(p,q)^s$；方向导数是 $B_(p,q)^s -> B_(p,q)^(s-1)$ 的连续线性算子，Laplacian 降低两阶。进一步，$u in B_(p,q)^(s+1)$ 当且仅当 $u in B_(p,q)^s$ 且对每个方向 $m in E$ 有 $partial_m u in B_(p,q)^s$，只需沿一组标准正交基验证，并有双向范数等价。若 $F$ 为复 Hilbert 空间，则 $B_(2,2)^s(E; F)$ 与 Bessel 位势空间 $H^s(E, F)$ 等距同构；临界嵌入 $B_(p,1)^(n(1/p - 1/r)) arrow.r.hook L^r$ 对 $1 <= p <= r <= infinity$ 成立且为单射。]

#proof[一致有界性与稠密性来自二进环上的 Bernstein 型估计，导数刻画则由 Bernstein 与逆 Bernstein 不等式得到；$p = q = 2$ 的情形是 Plancherel 定理的直接推论。]

设 $F$ 为实赋范空间。$C^k([a,b], F)$ 是闭区间上 $k$ 次连续可微函数的空间，范数取各阶区间导数一致范数之和。jet 映射 $u |-> (D^j u)_(0 <= j <= k)$ 是到乘积 $product_(j=0)^k C([a,b], F)$ 的线性等距嵌入，且像为闭集，故 $F$ 完备时该空间完备；限制到子区间是范数不增的连续线性映射。实值情形下该空间带逐点序成为序 Banach 空间，常数 $1$ 是序单位，而当 $k >= 1$ 时正锥不正规。周期 $C^1$ 空间 $C_T^1(bb(R), E)$ 赋范数 $norm(u) + norm(u')$，有类似的紧性判据：若 $E$ 完备且闭有界集紧，则有界且导数族等度连续的集合相对紧。

对实赋范空间 $E, F$ 上的映射 $f$，对称二阶差分 $Delta_h^2 f(x) = f(x+h) + f(x-h) - 2 f(x)$ 给出 Zygmund 类的定义：连续且满足 $norm(Delta_h^2 f(x)) <= M norm(h)$ 的映射构成齐次 Zygmund 类，再要求有界则得 Zygmund 类 $Lambda_*$。实直线上，小 Zygmund 类与强小 Zygmund 类重合，有界 Zygmund 函数满足 $abs(f(x+h) - f(x)) <= 4 abs(h) (1 + op("log")(1/abs(h))) (B + M)$，并属于每个指数 $alpha < 1$ 的 Hölder 类；任何 Lipschitz 映射属于齐次 Zygmund 类，欧氏空间上该类由球上的仿射逼近刻画。例如绝对值函数属于 $Lambda_*$ 而不属于小 Zygmund 类，恒等函数与正弦函数属于小 Zygmund 类，二次函数不属于 $Lambda_*$。

设 $E$ 为 $n$ 维实赋范空间并赋平移不变 Haar 测度 $mu$。对 $1 <= r < n$ 记临界指数 $r^* = n r / (n - r)$。

#theorem[全空间 Gagliardo–Nirenberg 插值不等式][设 $u : E -> F$ 为 $C^1$ 映射，$u in L^q(mu)$ 且 $D u in L^r(mu)$，其中 $0 < q <= p <= r^*$。则 $norm(u)_(L^p) <= C norm(D u)_(L^r)^theta norm(u)_(L^q)^(1 - theta)$，其中 $theta$ 由 $1/p = (1 - theta)/q + theta / r^*$ 确定。$r = 2$ 时该结论对一切维数 $n >= 1$ 成立。]

#proof[在 $r < n$ 的情形，用光滑径向截断把紧支情形的不等式推广到全空间，截断带来的误差由 $u in L^q$ 吸收；$n = 1$ 的情形由微积分基本定理与 Cauchy–Schwarz 不等式得到，$n = 2$ 的情形由 $L^1$ 型 Sobolev 嵌入作用于 $norm(u)$ 的幂并自举得到。]

齐次 $L^2$ Sobolev 空间 $dot(H)^s(E, F)$ 以频率权 $(2 pi norm(xi))^s$ 定义，它满足插值不等式 $norm(f)^2 <= norm(f)_(dot(H)^(-s)) norm(f)_(dot(H)^s)$，并在 $s >= 0$ 时与 $L^2$ 交 $H^s$ 等价。单位环面上，混合光滑度 Sobolev 空间 $H_"mix"^s(bb(T)^d)$ 以权 $product_i (1 + k_i^2)^s$ 定义，它与周期混合 Besov 空间 $S_(2,2)^s B$ 范数等价；当 $s > 1/2$ 时它连续嵌入 $C(bb(T)^d)$。其上的二阶差商有 $L^2$ 衰减估计，二进双曲块的 $L_q$ 范数由 $L_p$ 范数控制（$1 < p < q < infinity$），而嵌入算子的 Gelfand 数具有已知的渐近阶。

== Gabor 分析：时频移位、Zak 变换与框架判别

设 $g in L^2(bb(R), bb(C))$。平移与调制由 $(T_a g)(x) = g(x - a)$ 与 $(M_b g)(x) = e^(2 pi i b x) g(x)$ 给出；二者是酉算子，满足 Weyl 交换关系 $T_a M_b = e^(-2 pi i a b) M_b T_a$，并在傅里叶变换下互换为 $cal(F)(M_b T_a g) = e^(2 pi i a b) M_(-a) T_b cal(F) g$。在任意有限维实内积空间上以 $lr(chevron.l t, omega chevron.r)$ 代替乘积，同样的关系成立。

称可测函数 $g$ 属于 Wiener 移位空间 $W(L^infinity, ell^1)$，若存在可求和的非负序列 $(w_k)_(k in bb(Z))$，使在每个区间 $[k, k + 1]$ 上有 $norm(g(x)) <= w_k$。该空间含于 $L^1(bb(R)) inter L^2(bb(R))$，对加法、数乘、平移、调制、复共轭、反射与非零伸缩封闭；Schwartz 函数属于其连续部分 $W_0(bb(R))$，而 $cal(S)(bb(R)) subset W_0(bb(R)) subset C(bb(R)) inter L^1(bb(R)) inter L^2(bb(R))$ 中的两个包含均为严格包含。

#definition[Gabor 系统与框架][对 $alpha, beta > 0$，族 ${M_(beta m) T_(alpha k) g}_((k, m) in bb(Z) times bb(Z))$ 称为 $g$ 的 Gabor 系统。若存在 $0 < A <= B$，使对一切 $f in L^2(bb(R))$ 有
$ A norm(f)^2 <= sum_((k, m) in bb(Z) times bb(Z)) abs(lr(chevron.l M_(beta m) T_(alpha k) g, f chevron.r))^2 <= B norm(f)^2 , $
则称它是 $(A, B)$-框架。]

框架性对窗的非零数乘与反射不变，并满足伸缩归一化与傅里叶对偶：$cal(G)(g, alpha, beta) arrow.l.r.double cal(G)(g(dot.c slash beta), alpha beta, 1)$，以及在 $g in L^1(bb(R)) inter L^2(bb(R))$ 时 $cal(G)(g, alpha, beta) arrow.l.r.double cal(G)(cal(F) g, beta, alpha)$。

#lemma[Zak 变换][若 $g in W(L^infinity, ell^1)$，则级数 $(Z g)(t, x) = sum_(m in bb(Z)) g(t - m) e^(2 pi i m x)$ 处处收敛且联合连续，并满足 $(Z g)(t, x + 1) = (Z g)(t, x)$ 与 $(Z g)(t + 1, x) = e^(2 pi i x) (Z g)(t, x)$。它延拓为从 $L^2(bb(R))$ 到单位正方形上平方可积函数空间的酉算子，并把整数时频移位变为乘以 $e^(2 pi i (m t - k x))$。]

#theorem[密度定理][若 $g in L^2(bb(R))$ 的 Gabor 系统在格 $alpha bb(Z) times beta bb(Z)$ 上是框架，则 $alpha beta <= 1$。若 $abs(alpha beta) < 1$，则不存在正交的 Gabor 系统、Riesz 序列或双正交的 Bessel 窗对。]
#proof[将内积级数按周期 $1 slash beta$ 分片，在基本区间上用 Parseval 恒等式把纤维上的 $ell^2$ 范数化为 $L^2$ 范数，再与框架下界比较。]

在临界密度 $alpha beta = 1$ 下，框架条件化为 Zak 变换的逐点界：系统是 $(A, B)$-框架当且仅当几乎处处 $A <= abs((Z_alpha g)(t, omega))^2 <= B$；正交系统在临界密度自动是 Parseval 框架，且 $abs(Z g) = 1$ 几乎处处。由此得到 Balian–Low 定理：临界采样下生成框架的窗不属于 $W_0(bb(R))$，正交情形下其二阶矩不能同时有限。

Zak 变换的零点性质同样制约框架：若连续函数 $F$ 在平面上满足 $F(t, omega + 1) = F(t, omega)$ 与 $F(t + 1, omega) = e^(2 pi i omega) F(t, omega)$，则 $F$ 在基本正方形内必有零点；特别地，$W_0(bb(R))$ 中每个窗的 Zak 变换都有零点，而这一结论中的连续性不能去掉。对称的模糊度函数 $A(g, f)(x, omega) = e^(pi i x omega) V_g f(x, omega)$ 满足雷达峰值不等式 $abs(A(f, f)(x, omega)) <= A(f, f)(0, 0)$，并且由自模糊度函数可以唯一确定信号至多相差一个模为 $1$ 的整体相位。

#proposition[框架的充分判据][设 $h in W(L^infinity, ell^1)$，$a > 0$。若 Ron–Shen 预 Gram 矩阵 $(P_xi c)_j = sum_(k in bb(Z)) h(xi + a j - k) c_k$ 对一切 $c in ell^2(bb(Z))$ 满足一致下界 $C norm(c)^2 <= norm(P_xi c)^2$（$C > 0$），则 Gabor 系统在 $(a, 1)$ 处是框架；该下界可由对角占优的行选取验证，所需的 $ell^2$ 界由 Schur 判别法给出。另一类判据是 Walnut 对角占优：若相关级数 $G_k(x) = sum_(n in bb(Z)) h(x - n a) overline(h(x - n a - k slash b))$ 收敛，且对一切 $x$ 有 $sum_(k != 0) abs(G_k(x)) < G_0(x)$，则系统在 $(a, b)$ 处是框架。又若 $g$ 支撑在长度不超过 $1 slash beta$ 的区间内，且周期化平方模 $G(x) = sum_(n in bb(Z)) norm(g(x - n alpha))^2$ 几乎处处有正下界，则框架算子是乘以 $G slash beta$ 的逐点乘法，典范对偶窗为 $(beta slash G) g$。]

对偶窗可以整体刻画：若 $g$ 是框架窗而 $"gd"$ 是它的一个对偶窗，则全部对偶窗为 $h = "gd" + u - S_(g, u) "gd"$，其中 $u$ 遍历 Bessel 窗。短时傅里叶变换 $V_g f(x, omega) = lr(chevron.l M_omega T_x g, f chevron.r)$ 满足 Moyal 恒等式 $integral_(bb(R)^2) abs(V_g f)^2 = norm(f)^2 norm(g)^2$ 及其极化形式，并对 $2 <= p < infinity$ 满足 Lieb 不等式 $norm(V_g f)_(L^p) <= (2 slash p)^(1 slash p) norm(g)_2 norm(f)_2$；分数阶傅里叶变换把相平面的旋转与短时傅里叶变换的旋转等变性联系起来。非零窗在竖直线、共线点集或整数格点上的时频移位族线性无关，一般有限点集的情形则是 HRT 猜想。

#example[典型窗][区间 $[0, 1]$ 的特征函数在 $(1, 1)$ 生成 Parseval 框架且自对偶，在 $(2, 1)$ 与 $(3 slash 2, 1)$ 处不是框架；高斯窗 $phi(x) = 2^(1 slash 4) e^(-pi x^2)$ 属于 $W_0(bb(R))$ 且是傅里叶变换的不动点；阶数 $n >= 2$ 的基数 B 样条在 $a b$ 为有理数且 $b$ 的带符号小数部分充分小时不生成框架。]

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

== Gibbs 测度与梯度流的变分结构

设 $X$ 为可测空间，$nu$ 为其上的参考测度，$beta > 0$ 为逆温度，$H : X -> bb(R)$ 为可测的哈密顿量，并设 $exp(-beta H)$ 关于 $nu$ 可积。

#definition[Gibbs 测度与 Helmholtz 自由能][
配分函数为 $Z_nu(beta, H) = integral exp(-beta H(x)) dif nu(x)$，Helmholtz 自由能为 $F_nu(beta, H) = -frac(1, beta) log Z_nu(beta, H)$。相应的 Gibbs 测度 $mu_(nu, beta, H)$ 是 $nu$ 按权重 $exp(-beta H)$ 作的指数倾斜，其关于 $nu$ 的 Radon–Nikodym 导数几乎处处等于 $exp(-beta H(x) - log Z_nu(beta, H))$。对概率测度 $mu$，变分自由能定义为 $cal(F)_(nu, beta, H)(mu) = integral H dif mu + beta^(-1) "Ent"_nu(mu)$，其中 $"Ent"_nu(mu)$ 是 $mu$ 相对于 $nu$ 的相对熵。
]

指数倾斜具有可加性：对 $mu_(nu, beta, H_1)$ 再以 $H_2$ 倾斜，得到的就是 $mu_(nu, beta, H_1 + H_2)$，相应的配分函数按 $Z_nu(beta, H_1)$ 归一化。先倾斜再限制到可测事件上，与先把参考测度限制到该事件再倾斜所得的测度相同；把参考测度乘以有限正数则不改变 Gibbs 测度。

#theorem[Gibbs 变分原理][
设 $nu != 0$，且 $H$ 关于 $mu_(nu, beta, H)$ 可积。则对任意使 $H$ 可积的概率测度 $mu$，
$ cal(F)_(nu, beta, H)(mu) - F_nu(beta, H) = D_"KL"(mu parallel mu_(nu, beta, H)) >= 0. $
因此 $F_nu(beta, H)$ 是变分自由能在所有这类概率测度上的最小值，而 $mu$ 取得该最小值当且仅当 $mu = mu_(nu, beta, H)$。
]
#proof[
把 $mu$ 相对于 $nu$ 的密度分解为 Gibbs 密度与余因子，余因子给出相对熵，于是得到间隙恒等式；相对熵非负，且取零当且仅当两个测度相等。
]

#proposition[有限情形的对偶与零温极限][
设 $s$ 为非空有限集，$f$ 为 $s$ 上的实函数，记 $op("lse")_s (f) = log sum_(i in s) exp(f(i))$。则
$ op("lse")_s (f) = max_(p in Delta_s) lr(( sum_(i in s) p_i f_i - sum_(i in s) p_i log p_i )), $
其中 $Delta_s$ 是 $s$ 上概率权重向量的全体，最大值恰在 Boltzmann 权重 $p_i = exp(f(i)) slash sum_(j in s) exp(f(j))$ 处取得。取 $f = -beta H$ 即得有限自由能，它与基态能量之差被 $beta^(-1) log abs(s)$ 控制；当 $beta -> infinity$ 时它收敛到基态能量，Boltzmann 权重则集中在基态上，$beta -> 0$ 时回到均匀权重。
]
#proof[
对权重 $p$ 直接展开 $sum p_i (f_i - log p_i - op("lse")_s (f)) = - sum p_i log (p_i / exp(f_i - op("lse")_s (f)))$，由 Gibbs 不等式得结论。
]

#theorem[条件一致性、有效哈密顿量与可逆性][
设 $nu_X, nu_Y$ 分别为 $X, Y$ 上的 $s$-有限测度，$nu_X != 0$，$H : X times Y -> bb(R)$ 可测且 $exp(-beta H)$ 关于乘积参考测度 $nu_X times nu_Y$ 可积。令有效哈密顿量 $H_"eff" (y)$ 为 $x |-> H(x, y)$ 关于 $nu_X$ 的自由能。则联合 Gibbs 测度在 $Y$ 上的边缘正是以 $H_"eff"$ 为哈密顿量的 Gibbs 测度。以纤维 Gibbs 测度 $mu_(nu_X, beta, x |-> H(x, y))$ 重采样第一坐标的热浴核关于联合 Gibbs 测度满足细致平衡，因而保持它不变；反过来，$X times Y$ 上的测度在该热浴核下不变当且仅当它是联合 Gibbs 测度。
]

#theorem[热力学凸性与最大熵原理][
映射 $beta |-> log Z_nu(beta, H)$ 在指数可积区域内是凸的，并在该区域内部实解析；其一阶导数为 $-integral H dif mu_(nu, beta, H)$，二阶导数为 $H$ 在 $mu_(nu, beta, H)$ 下的方差。于是期望能量随逆温度升高而单调下降。若 $nu$ 为概率测度，则在能量取为 $integral H dif mu_(nu, beta, H)$ 的概率测度中，Gibbs 测度恰是相对熵最大的那个，而且只有它一个。
]
#proof[
一阶与二阶导数由被积函数对 $beta$ 求导得到，凸性来自 Hölder 不等式；最大熵的刻画则是把变分原理限制在给定能量的超平面上。
]

#theorem[EVI 梯度流的生成与正则性][
设 $X$ 为完备度量空间，$phi$ 为下半连续能量。设存在 $tau_* > 0$，使对每个 $0 < tau < tau_*$，惩罚泛函 $phi + frac(1, 2 tau) d(·, x)^2$ 沿测地线一致 $lambda$-凸，且其预解式非空。则隐式 Euler 链的分片常值插值在每个紧区间上一致收敛到唯一的 $"EVI"_lambda$ 轨道，其定义域为 $lr(\{ x | phi(x) != infinity \})$ 的闭包。沿该轨道，能量在 $t = 0$ 附近可积，$t |-> e^(lambda t) abs(partial phi)(u(t))$ 在 $(0, infinity)$ 上单调不增，且在每个正时刻右速度等于下降斜率。
]

在 Hilbert 空间上，这套度量理论有线性泛函的精确对应。对正常、下半连续、$lambda$-测地凸的能量 $phi$，$"EVI"_lambda$ 轨道恰好是几乎处处满足 $-u'(t) in partial_lambda phi(u(t))$ 的强次微分梯度轨道；其中速度由最小范数次梯度选出，能量满足耗散恒等式，初始点落在次微分定义域时轨道整体 Lipschitz。对 $lambda = 0$ 能量以 $O(1 slash t)$ 的速度下降并收敛到下确界，对 $lambda > 0$ 则存在唯一极小点且能量按 $e^(-2 lambda t)$ 指数衰减。与之相对，在 $lambda = 0$ 时由 $"EVI"_0$ 轨道存在性可沿测地线反推 $lambda$-凸性。

在完备度量空间上，若能量在某个临界水平附近满足度量 Kurdyka–Łojasiewicz 不等式，则由 Ekeland 变分原理得到全局误差界，沿极大斜率曲线的步长可由去奇异化函数控制，从而轨道长度有限并强收敛到极限点。在有限维实内积空间上，实解析势函数自动满足 Łojasiewicz 梯度不等式，于是带指数衰减外力的梯度系统也收敛到平衡点。在 Hilbert 空间上，能量列的 $Gamma$-收敛配合次梯度范数与下降斜率的下半连续性，保证相应梯度流在良好准备的初值下收敛。

#example[两点系统][
取两点均匀参考测度 $nu = frac(1, 2)(delta_(x_0) + delta_(x_1))$，并令 $H(x_0) = 0$，$H(x_1) = 1$。则期望能量为 $(1 + e^beta)^(-1)$，均匀先验与单点质量都不是该能量下的最大熵测度。
]

== 图 $C^*$-代数与贪心基

设 $E = (E^0, E^1, r, s)$ 为有向图，$r, s : E^1 -> E^0$ 分别给出边的值域顶点与源顶点。没有边以 $v$ 为值域时称 $v$ 为源点，每个顶点只接收有限多条边时称 $E$ 行有限。有限路径 $mu in E^*$ 是首尾相接的边列，$abs(mu)$ 为其边数；拼接满足左消去律，等长而有前缀关系的两条路径必相等，整数值边权可加地延拓到 $E^*$ 上。边界路径空间 $partial E^*$ 是以源点为源顶点的有限路径与单侧无穷路径的不交并，每个顶点都是某条边界路径的值域。

#definition[Cuntz–Krieger 族与泛图代数][设 $B$ 为复 $C^*$-代数。$B$ 中的 Cuntz–Krieger $E$-族由两两正交的自伴投影族 $(p_v)_(v in E^0)$ 与部分等距族 $(s_e)_(e in E^1)$ 组成，满足 $s_e^* s_e = p_(s(e))$、$p_(r(e)) s_e = s_e$，且每个非源顶点处的投影等于入边投影之和。对 $mu = e_1 dots e_n$ 置 $s_mu = s_(e_1) dots s_(e_n)$，则 $s_mu^* s_mu = p_(s(mu))$，路径范围投影 $s_mu s_mu^*$ 两两交换。图 $C^*$-代数 $C^*(E)$ 由泛 Cuntz–Krieger 族生成：$E$ 行有限时，$B$ 中的任何 Cuntz–Krieger 族都诱导唯一的 $*$-同态 $C^*(E) -> B$。]

由 $s_mu s_nu^*$（$s(mu) = s(nu)$）张成的复子空间在 $C^*(E)$ 中依范数稠密。$ell^2(partial E^*)$ 上的顶点投影与前移边算子构成 Cuntz–Krieger 族，故行有限图的顶点投影非零且范数为一。路径范围投影生成的闭子代数 $cal(D)(E)$ 交换，称为对角子代数。整数值边权给出带权圆周规范作用 $gamma_z^(E,f) (s_e) = z^(f(e)) s_e$，$f$ 恒为一时即标准规范作用。一般的连续圆周作用 $alpha$ 的圆周平均 $Phi_alpha (a) = integral_T alpha_z (a) dif z$ 是到不动点子代数上的压缩幂等映射。

#theorem[规范不变唯一性定理][设 $E$ 行有限，$gamma^E$ 为标准规范作用。若 $*$-同态 $pi : C^*(E) -> B$ 与 $gamma^E$ 及 $B$ 上某个连续圆周作用等变，且对每个顶点 $v$ 有 $pi(p_v) != 0$，则 $pi$ 等距；若 $pi$ 还是满射，则它是 $*$-同构。]

#proof[圆周平均把 $s_mu s_nu^*$ 映为自身（当 $abs(mu) = abs(nu)$）或零，故不动点子代数恰为等长路径张成式的范数闭包。逐层取无前缀的截断路径族，得到由正交矩阵单位组成的有限维块，逐块比较范数即得等距性。]

若 $E$ 的顶点与边均有限且路径长度有界，则 $C^*(E)$ 分解为以源点 $v$ 为指标的矩阵代数 $M_(abs(E^*_v))(bb(C))$ 的有限直积；单顶点无边图的代数同构于 $bb(C)$。

#proposition[乘子投影角与顶点子集投影][设 $C$ 为不必含单位的复 $C^*$-代数，$P in M(C)$ 为自伴投影。则 $P C P = lr(\{ c in C | P c P = c \})$ 是 $C$ 的遗传子代数；若 $P$ 生成整个 $C$，则 $P C P$ 与 $C$ 强 Morita 等价，且 $C$ 拓扑单当且仅当 $P C P$ 拓扑单。对行有限图与 $V subset E^0$，$P_V = sum_(v in V) p_v$ 是 $M(C^*(E))$ 中的投影，它压缩 $s_mu s_nu^*$ 的结果在 $r(mu), r(nu) in V$ 时为自身，否则为零；$P_V$ 与对角子代数及带权规范作用交换，且生成整个代数当且仅当所有顶点投影都属于它生成的理想。]

再转向拟范数空间中的贪心逼近。设 $X$ 为 $bb(R)$ 或 $bb(C)$ 上的拟范数空间，$b = (b_n, b_n^*)_(n in bb(N))$ 为半规范化的 Markushevich 基，即 $b_n^*(b_m) = delta_(n m)$，基向量范数有统一的正上下界，元素由其坐标唯一决定。对有限集 $A$ 记 $P_A x = sum_(n in A) b_n^*(x) b_n$，$S_m x = P_(lr([0, m))) x$，对模为一的符号族 $epsilon$ 记 $1_(epsilon A) = sum_(n in A) epsilon_n b_n$。

#definition[贪心集与逼近误差][对 $x in X$，有限集 $A$ 称为 $x$ 的贪心集，若对 $n in A$ 与 $k in.not A$ 有 $norm(b_k^*(x)) <= norm(b_n^*(x))$；任意基数的贪心集都存在。记 $sigma_m (x)$ 为 $m$ 项最佳逼近误差，$gamma_m (x)$ 为对基数为 $m$ 的贪心集取上确界的贪心误差，$beta_m (x) = norm(x - S_m x)$。若对所有 $m$ 与 $x$ 有 $gamma_m (x) <= C sigma_m (x)$，称 $b$ 是 $C$-贪心的；若 $gamma_m (x) <= C norm(x)$，称 $b$ 是 $C$-拟贪心的。]

上、下民主函数 $h_r (m)$、$h_l (m)$ 由基数为 $m$ 的符号指标和分别取上确界与下确界得到；$h_r (m) <= C h_l (m)$ 时称 $b$ 超民主，限制在整数区间两端的相应函数之比一致有界时称 $b$ 超保守。$K_s$-无条件基总是格无条件的，常数在实数域与复数域上分别为 $2 K_s$ 与 $4 K_s$。

#theorem[贪心型基的刻画][设 $b$ 为赋范空间中的半规范化 Markushevich 基。则 $b$ 贪心当且仅当它无条件且超民主；$b$ 几乎贪心当且仅当它拟贪心且对最大系数对称；对 Schauder 基，$b$ 半贪心当且仅当它拟贪心且超民主，$b$ 部分贪心当且仅当它拟贪心且超保守，$b$ 强部分贪心当且仅当它拟贪心且对最大系数部分对称。此外，拟贪心基的民主性与超民主性、保守性与超保守性分别等价，且拟贪心基的截断算子 $U(x, A)$ 与 $T(x, A) = U(x, A) + x - P_A x$ 在任意拟 Banach 空间中一致有界。]

#proof[各等价性都归结为比较贪心投影的误差与指标和的范数：民主性、保守性及其反向变体控制指标和，无条件性或对最大系数的对称性则允许把坐标换成任意符号。截断算子的一致有界性由 $p$-Banach 空间中截断常数的精确估计给出。]

#example[典型例子][$c_0(bb(N))$ 的标准单位向量基是 $1$-无条件、$1$-贪心、$1$-几乎贪心且 $1$-强部分贪心的。Schreier 空间的标准基是 $1$-无条件、$2$-超民主且几乎贪心的，但不是 $1$-民主的。]

在不假定坐标泛函分离点的双正交基框架中，部分贪心等价于投影拟贪心加保守性，反向部分贪心等价于投影拟贪心加反向保守性。Schreier 空间可实现为零实心序列空间：取 Schreier 集的特征函数为权族，范数为对权族取上确界的加权和。

== 拟双曲度量与 Gromov 双曲域

设 $X$ 为伪度量空间。固定基点 $w in X$，令
$ (x, y)_w = frac(1, 2) (d(w, x) + d(w, y) - d(x, y)) $。
若 $delta >= 0$ 且对一切 $x, y, z in X$ 都有
$ min((x, y)_w, (y, z)_w) - delta <= (x, z)_w $，
则称 $X$ 是 $delta$-双曲的；存在这样的 $delta$ 时，称 $X$ 为 Gromov 双曲空间。

#theorem[四点条件][
伪度量空间 $X$ 是 $delta$-双曲的，当且仅当 $delta >= 0$ 且对任意四点有
$ d(x_1, x_3) + d(x_2, x_4) <= max(d(x_1, x_2) + d(x_3, x_4), d(x_1, x_4) + d(x_2, x_3)) + 2 delta $。
此外，Gromov 乘积不等式只需在一个基点处成立，即可推出整个空间是 $delta$-双曲的。
]

映射 $f : X -> Y$ 称为 $(lambda, C)$-粗相似，是指 $lambda > 0$，$C >= 0$，且
$ abs(d_Y(f(x_1), f(x_2)) - lambda d_X(x_1, x_2)) <= C $。
粗相似可以复合，复合后的常数由两个常数相加相乘得到。若 $Y$ 是 $delta$-双曲的，则 $X$ 是 $((delta + 2C) / lambda)$-双曲的。等距、$C$-粗等距与子空间都是其特例。直径不超过 $D$ 的空间是 $D$-双曲的，超度量空间与实直线是 $0$-双曲的，欧氏平面则对任何常数都不是双曲的。

在测地空间中，双曲性可以用测地三角形的薄性来刻画。若三角形的每条边都含于另两条边的 $delta$-邻域，则称它是 Rips $delta$-瘦的；若它与一棵三叉树相距不超过 $delta$，则称它是三脚 $delta$-薄的。

#theorem[薄三角刻画][
测地空间是 Gromov 双曲的，当且仅当存在 $delta$ 使每个测地三角形是 Rips $delta$-瘦的，当且仅当存在 $delta$ 使每个测地三角形是三脚 $delta$-薄的。Gromov $delta$-双曲空间是三脚 $4 delta$-薄的，而三脚 $delta$-薄空间是 Rips $delta$-瘦的。
]
#proof[
把测地线段上各点到端点的距离与 Gromov 乘积比较，可由双曲性得到三脚薄性；反之，由三脚比较点把三角形压到树上，再读出乘积不等式。
]

#definition[边界距离、距离比与拟双曲度量][
设 $E$ 为实赋范空间，$s subset.neq E$ 为开集。点 $x in s$ 到补集的距离记为
$ delta_s(x) = op("inf")_(y in s^c) norm(x - y) $。
距离比度量为
$ j_s(x, y) = log(1 + frac(norm(x - y), min(delta_s(x), delta_s(y)))) $。
曲线 $gamma$ 的拟双曲长度为
$ k_s(gamma) = integral_a^b frac(norm(gamma'(t)), delta_s(gamma(t))) dif t $，
拟双曲距离 $k_s(x, y)$ 是连接 $x, y$ 的曲线的拟双曲长度的下确界。
]

#theorem[Gehring–Palka 下界与共形不变性][
函数 $delta_s$ 是 $1$-Lipschitz 的，$j_s$ 满足三角不等式。设 $s$ 开连通，则 $k_s$ 是 $s$ 上的度量，并且
$ j_s(x, y) <= k_s(x, y) $。
若 $f : s -> t$ 是实赋范空间之间的 $C^1$ 共形微分同胚，则 $k_t(f(x), f(y)) = k_s(x, y)$。
]
#proof[
沿曲线对 $log delta_s$ 求变差即得下界；共形映射把长度元与边界距离按同一比例伸缩，故拟双曲长度不变。
]

若域中任意两点都能用长度至多为 $A norm(x - y)$、且途中始终与边界保持相称距离的曲线连接，则称它为 $A$-一致域。沿这类曲线，拟双曲长度有上界，于是拟双曲距离与距离比度量互相控制。有界开一致域是 John 域，开球是 $1$-John 域；半直线是一致域却不是 John 域，无限带状域不是一致域。边界距离比在带基点的 Gromov–Hausdorff 意义下收敛时，相应的拟双曲域也收敛。

#theorem[双曲模型][
设 $E$ 为实内积空间。上半空间
$ bb(H)(E) = lr(\{ (x, t) in E times bb(R) | t > 0 \}) $
赋予双曲度量后是 $(log 8)$-双曲的；单位球 $B_E(0, 1)$ 是 $(frac(1, 2) log 8)$-双曲的。在 $bb(H)(E)$ 上，双曲度量与距离比度量相差不超过因子 $2$。
]

去掉一点后的空间 $X without lr(\{p\})$ 上的距离比度量是 $(log 3)$-双曲的。但上半平面 $bb(H)(bb(R))$ 上的距离比度量对任何 $delta$ 都不是 $delta$-双曲的，尽管它与双曲度量双 Lipschitz 等价；双点穿孔的欧氏平面同样不是双曲的。

#theorem[Martin–Osgood 共形定理][
设 $E$ 为维数至少为 $2$ 的有限维实内积空间，$Omega, Omega' subset.neq E$ 为开连通真子集，$f : Omega -> Omega'$ 是满射的拟双曲等距。则 $f$ 是 $C^3$ 的并且处处共形。
]
#proof[
拟双曲等距给出局部的双 Lipschitz 畸变估计，故 $f$ 局部 Lipschitz；又拟双曲距离在无穷小处由密度 $delta_Omega^(-1)$ 决定，由此推出 $f$ 是 $C^1$ 的且导数是相似线性映射，导数局部 Lipschitz；最后由共形映射的正则性提升得到 $C^3$。
]

平面情形下，这样的 $f$ 是全纯或反全纯的；维数至少为 $3$ 时，它是相似变换或反相似变换的限制。仿射相似与复反演 $z arrow.r z^(-1)$ 都保持拟双曲距离；去掉真性假设时结论不成立。

最后考虑平均域。设 $mu$ 为 $E$ 上的测度，$nu = w dif mu$，其中 $w$ 是 Muckenhoupt 权。若对每个局部可积函数 $u$，它与域平均之差的 $L^s$ 范数可以由各球上的平均控制，则称 $Omega$ 是 $L^s(nu)$-平均域。

#theorem[平均域的拟双曲刻画][
设 $Omega subset.neq E$ 为有界连通开域，$1 <= s$。则 $Omega$ 是 $L^s(nu)$-平均域，当且仅当对某个基点 $x_0 in Omega$，函数 $x arrow.r k_Omega(x, x_0)$ 的 $s$ 次幂在 $Omega$ 上关于 $nu$ 可积。
]

有界开凸域对所有 $s >= 1$ 都是平均域，开球是其特例；指数具有单调性，即 $L^s$ 平均域也是 $L^t$ 平均域，只要 $1 <= t <= s$；有限个相交的平均域之并若连通，仍是平均域。平面三次尖点域 $lr(\{ (x, y) | 0 < x < 1, abs(y) < x^3 \})$ 有界、开且连通，却不是 $L^2$ 平均域，说明凸性不可去。

== 分布次调和性、多调和函数与调和估计

设 $E$ 为有限维实内积空间，$F$ 为实赋范空间。称局部可积函数 $u : E -> bb(R)$ 在开集 $Omega$ 上分布次调和，若对每个非负的紧支光滑函数 $phi$ 都有 $integral_Omega u Delta phi dif mu >= 0$，其中 $mu$ 为 $E$ 上的加性 Haar 测度。

#theorem[次调和性的等价刻画][以下条件等价：(i) $u$ 在 $Omega$ 上分布次调和；(ii) $u in C^2(Omega)$ 且 $Delta u >= 0$；(iii) $Omega$ 凸、$u in C^2(Omega)$ 且 $u$ 在 $Omega$ 上凸，亦即对一切 $x in Omega$ 与 $v in E$ 有 $D^2 u(x, v, v) >= 0$。若 $u$ 连续，则还等价于 (iv) $u$ 是次调和函数，满足球面与球上的次平均值不等式；并且在每个相对紧开子集上，$u$ 可由光滑次调和函数列从上方逼近。]

#proof[在 $C^2$ 情形对 $integral u Delta phi$ 分部积分即可；一般情形用径向磨光子作上逼近。凸函数无须任何可微性假设即分布次调和，而函数弱调和当且仅当它与其负函数同时分布次调和。]

记 $Delta^{[m]}$ 为 $m$ 重迭代 Laplace 算子。称 $f$ 在点 $x$ 处 $m$-多调和，若它在 $x$ 处 $C^{2m}$ 且 $Delta^{[m]} f$ 在 $x$ 的某邻域上恒为零。多调和性对线性组合以及与连续线性映射的左复合封闭，并在平移、线性等距变换与非零伸缩下不变；$Delta^{[m]}$ 使正则性降低 $2m$ 阶。例如 $norm(x)^2$ 在 $bb(R)^2$ 上双调和但并不调和。

#theorem[径向反幂轮廓的迭代 Laplace 算子][设 $N$ 为 $E$ 的实维数，$b in bb(R)$。则 $y |-> (1 + norm(y)^2)^(-b)$ 光滑，且
$ (-Delta)^m (1 + norm(y)^2)^(-b) = sum_(k=0)^m 4^m binom(m, k) product_(i=0)^(m+k-1) (b + i) product_(i=k+1)^m (N/2 - b - i) (1 + norm(y)^2)^(-(b+m+k)) . $
当 $0 < b$ 且 $2b + 2m < N$ 时所有系数为正，故该 $m$ 重迭代负 Laplace 算子处处为正。]

#proof[对 $m$ 作归纳，每一步直接计算径向函数的 Laplace 算子并按 $1 + norm(y)^2$ 的幂次整理。]

Riesz 核的卷积具有一致的衰减。设 $0 < alpha < N$，$N - alpha < sigma$。则对任意 $lambda > 0$ 与 $x in E$，函数 $y |-> norm(x - y)^(-alpha) (lambda + norm(y)^2)^(-sigma/2)$ 可积且积分为正，在 $norm(x) <= 1$ 上一致有界；当 $sigma < N$、$1 <= lambda <= 2$ 且 $norm(x) >= 1$ 时，存在与 $lambda$、$x$ 无关的常数 $C$，使该积分不超过 $C (lambda + norm(x)^2)^(-(N - sigma)/2)$。阈值 $sigma = N$ 与 $sigma = N - alpha$ 都是不可积的临界情形。

调和 Schwarz 引理给出有界调和函数在球心处的最佳导数估计。设 $n >= 1$，$K_n = 2 omega_(n-1) / omega_n$，其中 $omega_n$ 为 $bb(R)^n$ 中单位球的体积；于是 $K_n = 2 Gamma(n/2 + 1) / (sqrt(pi) Gamma((n + 1)/2))$，$K_2 = 4/pi$ 且 $K_n >= 1$。

#theorem[多维调和 Schwarz 引理][设 $u : E -> F$ 在单位球上调和且 $norm(u) <= 1$。则 $norm(D u(0)) <= K_n$；当 $F = bb(R)$ 时，对每个 $v in E$ 有 $abs(D u(0)(v)) <= K_n norm(v)$，特别地 $norm(nabla u(0)) <= K_n$。]

#proof[把 $u$ 限制到过原点的二维圆盘上并应用经典 Schwarz 引理，再对方向取上确界。]

由平移与缩放，若 $u$ 在球 $B(x, R)$ 上调和且 $norm(u) <= M$，则 $norm(D u(x)) <= K_n M / R$；对边界非空的开集 $D$，有 $norm(D u(x)) <= K_n M / op("dist")(x, partial D)$。有界整调和映射的导数恒为零，其导数在远离边界时趋于零。

#theorem[Fefferman–Stein 次平均值不等式][设 $mu$ 为 $E$ 上的正交不变 Borel 测度，$u : E -> F$ 在球 $B(x_0, R)$ 的某邻域上调和，$0 < p < infinity$，且 $norm(u)^p$ 在该球上可积。则
$ frac(1, mu(B(x_0, R))) integral_(B(x_0, R)) norm(u)^p dif mu <= c(d, p) norm(u(x_0))^p , $
其中 $d$ 为 $E$ 的维数，$p >= 1$ 时 $c(d,p) = 1$，$p < 1$ 时 $c(d,p) = 2^(d/p + d)$。]

#proof[把正交不变测度按球面与半径分解，逐层应用调和函数的平均值性质；$p < 1$ 时改用初等不等式估计。]

该不等式对闭球同样成立，并可把球体积写成 $R^d mu(B(0,1))$ 得到显式的半径形式。缺少正交不变性时结论失效，偏离原点的点质量即是反例。径向加权的形式为 $integral_E w(norm(x)) u(x) dif mu = u(0) integral_E w(norm(x)) dif mu$。

单位球面反演 $iota(x) = norm(x)^(-2) x$ 给出 Kelvin 变换 $cal(K)[u](x) = norm(x)^(2-n) u(iota(x))$（$x != 0$），并约定 $cal(K)[u](0) = 0$。它在去心空间上是对合，关于 $u$ 线性，与连续线性映射的后复合及正交变换交换，并保持正则性。由共形 Laplace 恒等式，对每个 $x != 0$，$cal(K)[u]$ 在 $x$ 处调和当且仅当 $u$ 在 $iota(x)$ 处调和。因此整调和映射若满足 $norm(u(x)) = o(norm(x))$ 则为常数，增长不超过线性时为仿射，实值且下有界时亦为常数。

在伪度量测度空间 $(X, mu)$ 上，对几乎处处正且有限的权 $w$ 及 $1 < p < infinity$，令
$ [w]_(A_p(mu)) = sup_B (frac(1, mu(B)) integral_B w dif mu) (frac(1, mu(B)) integral_B w^(-1/(p-1)) dif mu)^(p-1) , $
上确界取遍测度有限且为正的开球 $B$；$A_1$ 特征则把第二个因子换成 $op("ess inf")_B w$ 的倒数。权属于 $A_p (mu)$ 指其特征有限。

#theorem[Muckenhoupt 权的结构][设 $1 < p <= q$，权几乎处处正且有限。则 $1 <= [w]_(A_p)$，$A_1 subset.eq A_p subset.eq A_q$，且 $[w]_(A_q) <= [w]_(A_p) <= [w]_(A_1)$。若 $p$、$q$ 共轭，则 $w in A_p$ 当且仅当 $w^(-1/(p-1)) in A_q$，且 $[w^(-1/(p-1))]_(A_q) = [w]_(A_p)^(1/(p-1))$。又若 $w_1$、$w_2$ 满足常数分别为 $K_1$、$K_2$ 的 $A_1$ 条件，则 $w_1 w_2^(1-p)$ 满足常数不超过 $K_1 K_2^(p-1)$ 的 $A_p$ 条件。]

#proof[各条均由特征的定义与球上的 Hölder 不等式得到；对偶性利用权与其共轭权的对称性，Jones 分解则对两个 $A_1$ 平均逐球相乘。]

在实直线上，幂权 $abs(x)^alpha$ 属于 $A_1$ 当且仅当 $-1 < alpha <= 0$，属于 $A_p$ 当且仅当 $-1 < alpha < p - 1$。

最后考虑二进立方体族 $Q_(k,m)$ 上的非负权序列 $lambda$，其 Carleson 常数定义为
$ norm(lambda)_(cal(C)) = sup_(k_0, m_0) frac(1, abs(Q_(k_0, m_0))) sum_(Q in cal(Q)(Q_(k_0, m_0))) lambda(Q) , $
其中 $cal(Q)(Q_0)$ 表示包含于 $Q_0$ 的二进立方体族；常数有限时称 $lambda$ 为二进 Carleson 序列。

#theorem[二进 Carleson 嵌入][设 $1 < p < infinity$，$f$ 为有限重乘积空间 $bb(R)^iota$ 上的函数且 $norm(f)$ 可测。则
$ sum_Q lambda(Q) (frac(1, abs(Q)) integral_Q norm(f) dif x)^p <= norm(lambda)_(cal(C)) (p/(p-1))^p integral norm(f)^p dif x , $
而二进极大算子满足最佳常数为 $(p/(p-1))^p$ 的强型 $(p,p)$ 估计；对 $p >= 1$ 相应的极大控制无须可测性与可积性假设。]

#proof[用 Calderón–Zygmund 超水平集分解把立方体分成互不相交的超水平层，再逐层应用装填条件与极大算子的强型估计。]

== 极大算子、Calderón–Zygmund 理论与傅里叶级数的收敛

设 $V$ 为非平凡的有限维实内积空间，$n$ 为其维数，$H$、$G$ 为 Hilbert 空间，函数空间均关于 Lebesgue 测度。记 $op("BMO")$ 为有界平均振动函数空间，其半范数是 $b$ 在各球上的平均值与 $b$ 的平均之差的平均积分的上确界。

#definition[标准 Calderón–Zygmund 核][
设 $K : V times V -> "Hom"(H, G)$。若存在常数 $C_0, C >= 0$ 与 $delta > 0$，使得当 $x != y$ 时
$ norm(K(x, y)) <= C_0 norm(x - y)^(-n) $，
且当 $2 norm(y - y') <= norm(x - y)$ 时
$ norm(K(x, y) - K(x, y')) <= C norm(y - y')^delta norm(x - y)^(-n - delta) $，
则称 $K$ 为标准 Calderón–Zygmund 核。
]

有界线性算子 $T : L^2(V; H) -> L^2(V; G)$ 称为 Calderón–Zygmund 算子，如果它与一个标准核相结合：凡是支集含于紧集内的 $f$，在紧集之外几乎处处成立 $T f(x) = integral K(x, y) f(y) dif y$，并且伴随算子也有同样的表示。

#theorem[非加权 Calderón–Zygmund 理论][
每个 Calderón–Zygmund 算子都是弱 $(1, 1)$ 型的；对每个 $1 < p < infinity$ 它是强 $(p, p)$ 型的，并唯一地延拓为 $L^p(V; H) -> L^p(V; G)$ 上的有界算子；此外 $T$ 把 $L^2 inter L^infinity$ 送入 $op("BMO")$，且 $norm(T f)_(op("BMO")) <= C norm(f)_infinity$。
]

#proof[对 $f$ 作 Calderón–Zygmund 分解，好部由 $L^2$ 有界性控制，坏部用核的尺寸与光滑性估计并作大小分解；$op("BMO")$ 的结论由对偶得到。]

权的理论以 Muckenhoupt 的 $A_2$ 条件为中心，记 $[w]_(A_2)$ 为权 $w$ 的特征量。二进结构来自 $3^n$ 个平移的二进立方体网格：边长小于 $2^k / 3$ 的闭盒必含于某个网格中第 $k$ 层的某个立方体，而每个立方体的五倍扩张又含于某一网格中第 $k + 4$ 层的立方体。对这些网格可以定义稀疏族与相应的稀疏平均算子。

#lemma[稀疏算子的 $A_2$ 估计][
设 $cal(S)$ 是某个平移二进网格中的可数稀疏族，$w$ 为二进 $A_2$ 权，其特征量不超过 $K_w$。则稀疏平均算子 $cal(A)_(cal(S))$ 满足
$ norm(cal(A)_(cal(S)) h)_(L^2(w)) <= C sqrt(K_w) norm(h)_(L^2(w)) $，
其中 $C$ 只依赖于稀疏常数。
]

#theorem[Hytönen 的尖锐 $A_2$ 定理][
对每个 Calderón–Zygmund 算子 $T$ 与每个 $A_2$ 权 $w$，有
$ norm(T f)_(L^2(w)) <= C [w]_(A_2) norm(f)_(L^2(w)) $。
]

#proof[在 $L^2$ 上把 $T$ 的截断用大极大截断算子逐点控制，由此得到稀疏分解；结合上一引理并在 $3^n$ 个网格上取平均，即得线性于 $[w]_(A_2)$ 的估计。]

由 Rubio de Francia 的外推定理，上述 $A_2$ 估计推出 $1 < p < infinity$ 时关于 $[w]_(A_p)$ 的加权估计。同一外推机制还给出 $L^p(ell^r)$（$1 < p, r < infinity$）上 Hardy–Littlewood 极大算子的 Fefferman–Stein 向量值不等式，中心与非中心两种算子都成立。

#theorem[David–Journé 的 $T(1)$ 定理][
设 $T$ 是从检验函数空间到分布空间的连续线性算子，在对角线之外与一个标准 Calderón–Zygmund 核相结合。若 $T(1)$ 与 $T^t(1)$ 都属于 $op("BMO")$，且 $T$ 满足弱有界性，则 $T$ 唯一地延拓为 $L^2(V; bb(C))$ 上的有界算子，并且该延拓是 Calderón–Zygmund 算子。
]

#proof[先对核作光滑截断以获得 $L^2$ 有界的逼近算子，再利用弱有界性与 $T(1)$、$T^t(1)$ 的 $op("BMO")$ 条件作抵消估计，最后取极限。]

周期情形中，设 $T > 0$，记 $S_N f$ 为 $f$ 在周期为 $T$ 的圆周上的对称傅里叶部分和，并令 $cal(C) f(x) = op("sup")_N abs(S_N f(x))$。

#theorem[Carleson–Hunt 定理][
对每个 $1 < p < infinity$，存在只依赖于 $p$ 的常数 $C$，使得对所有 $f in L^p$ 有 $norm(cal(C) f)_p <= C norm(f)_p$，从而 $S_N f$ 几乎处处收敛于 $f$。实直线上的对称截断逆傅里叶积分满足同样的 $L^2$ 极大不等式，其截断积分几乎处处收敛于 $L^2$ 意义下的逆傅里叶变换。
]

#proof[把部分和写成带截断核的算子，对水平集作停止时间分解，用 $L^2$ 正交性与核的光滑性估计各层的贡献；实直线情形经单位频率与角频率之间的变量代换归结为同一估计。]

端点不能改进：圆周上 Dirichlet 核的 $L^1$ 范数发散，故部分和在 $L^1$ 上不一致有界，存在 $L^1$ 函数其部分和几乎处处发散，也存在连续函数其极大算子在某点取无穷。周期 Riesz 投影与共轭函数算子在 $1 < p < infinity$ 时有界，因而傅里叶部分和在 $L^p$ 中依范数收敛。在多维环面上，Kolmogorov–Seliverstov–Plessner 极大不等式与 Kaczmarz–Kojima 定理表明：若 $f in L^2$ 的傅里叶系数满足 $sum_k abs(hat(f)(k))^2 product_(j) log(abs(k_j) + 2) < infinity$，则矩形部分和按 Pringsheim 意义几乎处处收敛。对以 $4$ 为底的 lacunary 余弦和 $S_N(t) = sum_(k=1)^N c_k cos(2 pi 4^k t)$，成立精确的 $L^2$ 恒等式、$L^4$ 上界与 $L^1$ 下界；无权情形还有 $norm(S_N)_(op("BMO")) <= 12 sqrt(N)$。

其余方向的结果如下。热半群：Schwartz 函数的热扩张满足热方程，并且对 $1 <= p <= infinity$ 是 $L^p$ 压缩；沿 Rademacher 游走离散化的反向热扩张构成鞅，其 $L^r$ 极限回到原函数，相应配对收敛到迭代方向 Riesz 变换的 $L^2$ 配对，而离散步的 Burkholder 型估计来自正则化 Burkholder 势的二阶 Taylor 估计。原子 Hardy 空间：由 $(1, q)$ 原子生成的 $cal(H)^1_(upright("at"))$ 嵌入 $L^1$、满足消失积分条件，并在与 $op("BMO")$ 的配对下构成对偶。Carleson 测度：若 $nu(T(c, r)) <= C mu(B(c, r))$ 对一切帐篷成立，则非切向极大函数的 $L^p$ 嵌入成立，常数只依赖倍增常数与张角。平面 Kakeya：$1 times delta$ 管满足 Córdoba 的 $L^2$ 极大不等式。此外还有卷积的消失于无穷、Poisson 核的 $L^p$ 逼近恒等式、离散群的 Zak 变换与 Plancherel 等距、积分正定函数与连续正定函数的局部对应、平坦与锥面的解耦不等式，以及由半群作用与 delta 序列族构造的 Boehmian 空间及其两种收敛。

== 欧氏空间上的权、球面平均与算子刚性

设 $E$ 为 $d$ 维实内积空间，$sigma$ 为单位球面 $S^(d-1)$ 上的归一化球面测度。光滑衰减的多项式权是局部化与求平均的基本工具。

#definition[多项式权][对 $r in bb(R)$、$R > 0$ 与 $x_0 in E$，$ w_(r, R, x_0)(x) = (1 + norm(x - x_0) / R)^(-r) $。]

当 $R > 0$ 时该权严格为正；若 $r >= 0$，则它不超过 $1$，关于 $r$ 单调不增而关于 $R$ 单调不减。它在两个空间变量之间对称，满足 $w_(r, R, x_0)^a = w_(r a, R, x_0)$；把半径由 $R_1$ 换成 $R_2 >= R_1$ 时，两权至多相差因子 $(R_2 / R_1)^r$。Peetre 型不等式给出乘法形式的控制，平移中心的变体同样成立。记 $m_(d, r) = integral_E (1 + norm(x))^(-r) dif x$。当 $d < r$ 时该积分收敛，缩放后的权亦可积，并有精确公式 $ integral_E w_(r, R, x_0)(x) dif x = R^d m_(d, r) $。映射 $ (x_0, x) |-> w_(r, R, x_0)(x) $ 亦联合连续。

#theorem[连续平均恒等式][设 $d < r$、$R > 0$，$g$ 为 $E$ 上的非负可测函数，则 $ integral_E integral_E g(x) w_(r, R, y)(x) dif x dif y = R^d m_(d, r) integral_E g(x) dif x $。]

#proof[由 Tonelli 定理交换积分次序，再用平移不变性与缩放公式即得。]

对实多元多项式 $Q$，记 $A(Q) = integral_(S^(d-1)) Q(eta) dif sigma$ 为其球面平均。球面平均是线性与齐次的；单位球面上单项式的矩有闭式表达，因而奇次齐次多项式的球面平均为零，乘以 $norm(x)^2$ 的幂不改变球面平均。对 $n$ 次齐次多项式，Pizzetti 恒等式断言 $A(Delta Q) = c_(n, d) A(Q)$，常数只依赖于 $n$ 与 $d$；嵌入高维空间时球面平均满足相应的缩放律。

#theorem[球面 Riesz 位势][设 $d >= 2$。对开单位球内的任意 $x$ 与任意 $lambda in bb(R)$，积分 $ integral_(S^(d-1)) norm(x - zeta)^(-2 lambda) dif sigma $ 收敛，并可由以 $norm(x)^2$ 为变量的高斯超几何函数精确表出。特别地，$lambda = 0$ 时其值为 $1$；$lambda = (d - 2) / 2$ 时由牛顿球壳定理它在开单位球内恒为 $1$；$lambda = d / 2$ 时有 $ (1 - norm(x)^2) integral_(S^(d-1)) norm(x - zeta)^(-d) dif sigma = 1 $。若 $0 <= q < p$，则存在 $C > 0$，使对任意单位向量 $v$ 与 $0 <= r < 1$，相应的加权球面积分被 $C (1 - r)^(-(p - q))$ 一致控制；在临界情形 $p = q = 0$，该积分随 $r -> 1$ 对数发散，故 $q < p$ 是尖锐的。]

其证明是把 $x$ 旋转到坐标轴上并按极角展开；边界增长由核在 $zeta = r v$ 处的局部估计给出，临界情形取小球冠上的下界。

坐标分块方面，$bb(R)^(k + l)$ 与 $bb(R)^k times bb(R)^l$ 之间有保持 Lebesgue 测度的线性等距同构。Schwartz 函数的水平切片仍是 Schwartz 函数，其 Fourier 变换由部分逆变换给出，柱状频率支集 $S times bb(R)^l$ 在各切片上限制为 $S$。借此，$bb(R)^k$ 上的 $ell^p(L^p)$ 解耦不等式可以同一常数提升到 $bb(R)^(k + l)$。

正交系方面，在 $(0, 1)$ 上取 Rademacher 函数 $r_i(t) = (-1)^(floor(2^i t))$，并按 $n$ 的二进制展开取相应 $r_(i+1)$ 之积，得 Walsh 函数 $w_n$。

二者均标准正交，这由二进区间的分解直接得到；但 Rademacher 系不完备，$w_3$ 位于其张成空间的正交补中，而 Walsh 系完备，故给出 $L^2(0, 1)$ 的一组希尔伯特基，并在指标映射 $0 |-> 0$、$k + 1 |-> 2^k$ 下包含 Rademacher 系。

其离散对应物是有限二进乘积空间上的 Rademacher 随机游走。各步符号的平方为 $1$，步向量的范数平方为 $d$，符号两两正交并与只依赖前面步骤的系数正交，故可预测加权的 Rademacher 和构成鞅；对 $p >= 2$，其 $L^p$ 矩有只依赖于 $p$、$d$ 的界。

在有限维环面 $bb(T)^iota$ 上，对整数盒 $a <= k <= b$ 令 $P_(a, b) f = sum_(a <= k <= b) hat(f)(k) e_k$。它连续且线性，重现盒内的三角多项式而消去盒外频率；在 $L^2$ 上为压缩，而对 $1 < p < infinity$ 存在与盒无关的常数 $C$，使 $ norm(P_(a, b) f)_(L^p) <= C norm(f)_(L^p) $。对称矩形部分和是其特例，故同样一致有界，且各阶趋于无穷时在 $L^p$ 中按 Pringsheim 意义收敛到 $f$；$p = 1$ 时无一致界。

对 $1 < p < infinity$、有限维实内积空间 $E$ 与复希尔伯特空间 $F$，方向 Riesz 变换由 $L^2 inter L^p$ 上的 $L^2$ 算子连续线性延拓到 $L^p(E, F)$，其范数由 $p^* = max(p, p / (p - 1))$ 控制。把各坐标方向的 Riesz 变换作张量积，得到向量值与矩阵值的 Riesz 张量算子以及相应的 Riesz 反射算子。

#theorem[矩阵 Riesz 张量算子的尖锐界][设 $d >= 2$、$1 < p < infinity$。矩阵 Riesz 张量算子在 $L^p(bb(R)^d, bb(R)^(d times d))$ 上满足 $ norm((cal(R) times.o cal(R))_(M_d))_(L^p -> L^p) <= p^* - 1 $，在 $L^2 inter L^p$ 上与 $L^2$ 的张量算子几乎处处一致，并具有 $L^p$–$L^(p')$ 的对偶对称性。]

对 $p >= 2$ 用向量值奇异积分的尖锐估计，其余指数由对偶性得到。同一伸缩机制还给出算子的刚性：设 $E$ 为非平凡有限维实赋范空间，$mu$ 为其上的加性 Haar 测度，若作用在伸缩封闭函数族上的非平凡算子与正伸缩交换，并满足 $L^p -> L^q$ 有界（$p, q >= 1$），则 $p = q$；这只需比较 Haar 测度下 $L^p$ 范数伸缩律两端的指数。主值 Calderón–Zygmund 奇异积分算子即属此列，其截断算子与主值算子均平移不变，并分别对正伸缩协变与不变。非平凡性假设不可去：核为零时算子为零，对任意 $p$、$q$ 均有界。

加权理论中，Rubio de Francia 迭代优超函数 $sum_(k >= 0) T^k h / (2 B)^k$ 逐点控制 $h$，其 $L^q$ 范数至多加倍，并在 $T$ 正齐次且可数次可加时满足本征型估计。在测度加倍的开可测伪度量空间上，Coifman–Rochberg 定理给出非中心极大函数的分数次幂仍属于 $A_1$；由两个 $A_1$ 权可合成 $A_p$ 权，而 Peter Jones 分解定理断言每个 $A_p$ 权都可写成 $w_0 w_1^(1 - p)$，其中 $w_0, w_1 in A_1$。例如 $abs(x)^(1 / 2)$ 属于 $A_2(bb(R))$ 而不属于 $A_1(bb(R))$，但仍具有这种分解。结合 Lerner 的稀疏控制与 Moen 的尖锐稀疏 $A_2$ 估计，得到 Hytönen 的尖锐 $A_2$ 定理：标准 Calderón–Zygmund 算子的加权 $L^p$ 范数由 $A_2$ 常数控制，$p = 2$ 时对 $[w]_(A_2)$ 线性依赖。

== Carleson–Hunt 定理与 Calderón–Zygmund 算子的加权推论

设 $I_(k,n) = [n 2^k, (n+1) 2^k)$ 为二进区间。一个相空间瓦片 $P$ 由三个整数 $(k,n,m)$ 标记，其空间区间为 $I_P = I_(k,n)$，频率区间 $omega_P$ 是同一尺度上的二进区间，并配有波包 $phi_P$：空间中心位于 $I_P$ 内，频率集中在 $omega_P$ 内，且对任意 $N$ 满足衰减 $(1 + abs(x - c_P) / 2^k)^(-N)$。波包系数 $chevron.l f, phi_P chevron.r$ 给出 $f$ 在该瓦片上的时频局部化。

#definition[树、能量、质量与模型算子][设 $cal(P)$ 为有限瓦片族，$N$ 为可测的频率选择函数。称 $cal(T) subset cal(P)$ 为一棵树，若存在顶瓦片 $P_top$，使每个 $P in cal(T)$ 的频率区间含于 $omega_(P_top)$ 且 $I_(P_top) subset I_P$；把 $omega_(P_top)$ 换成其右半区间即得 2-树。族 $cal(P)$ 的能量是 $cal(E)(cal(P), f) = sup_(cal(T)) lr(( sum_(Q in cal(T)) abs(lr(chevron.l f, phi_Q chevron.r))^2 )^(1/2))$，上确界取遍 $cal(P)$ 中的 2-树；其质量是 $cal(M)(cal(P)) = sup_(x in bb(R)) sum_(P in cal(P), x in I_P) abs(I_P) 1_(E(P))(x)$，其中 $E(P) = lr(\{ x : N(x) in omega_(P_2) \})$，另有以完整频率区间代替右半区间的变体。相应的模型算子为 $C_(N,cal(P)) f(x) = sum_(P in cal(P)) chevron.l f, phi_P chevron.r phi_P(x) 1_(E(P))(x)$，其双线性型为 $Lambda_(N,cal(P))(f,g) = integral g(x) overline(C_(N,cal(P)) f(x)) dif x$。]

#lemma[单树估计][若 $cal(T)$ 是顶尺度为 $k_top$ 的树，能量不超过 $E$，质量不超过 $mu$，则 $abs(Lambda_(N,cal(T))(f,g)) <= C_M E mu 2^(k_top)$，其中常数只依赖衰减阶 $M$。]

#proof[把 $bb(R)$ 按顶区间的五重二进邻域作 Whitney 型分解，在每个小块上用波包的 Bessel 正交性控制系数之和，外部区域则直接积分波包的空间衰减；1-树与 2-树两部分合并即得。]

两个贪心选择引理把这一估计用于一般瓦片族：给定阈值 $mu$，质量选择把有限瓦片族分解为两两不交的树与一个质量不超过 $mu$ 的余项；给定阈值 $E$，能量选择把它分解为能量不超过 $E$ 的余项与不交的树，且各树顶区间的长度之和不超过 $C E^(-2) norm(f)_(L^2)^2$。交替使用二者（森林剥离）表明任意瓦片族的质量有普适上界，并使位于例外集深处的树的贡献迅速衰减。所需能量由两条估计提供：若 $abs(f) <= C$，则任意瓦片族的能量不超过 $C_0 C$；若 $norm(f) <= 1_F$ 且某棵树含有一块空间区间不在 $lr(\{ M 1_F > lambda \})$ 内的瓦片，则该树的能量不超过 $C_1 lambda$。

#theorem[离散模型算子的限制弱型估计][设 $1 < p < infinity$，$p != 2$。对可测集 $F, G$，当 $abs(F) < abs(G)$ 时令 $G' = G without lr(\{ x : M(1_F)(x) > 8 abs(F) / abs(G) \})$，否则令 $G' = G$。则存在只依赖 $p$ 的常数 $C_p$，使 $abs(Lambda_(N,cal(P))(1_F, 1_(G'))) <= C_p norm(1_F)_(L^p) norm(1_(G'))_(L^(p'))$。]

#proof[由森林剥离结合上述两条能量估计，对例外的超水平集作归纳分解；$abs(F) >= abs(G)$ 的情形直接估计，其余情形由对称性得到。]

将这一估计对伸缩 $a in [1,2]$、空间平移、频率平移与尺度 $k in [-K,K]$ 取平均，得到平均核与尺度截断的连续 Carleson 算子，再令空间截断趋于无穷。由限制弱型估计与 Marcinkiewicz 插值，并利用极大算子关于频率参数的次可加性，得到强型结论。

#theorem[Carleson–Hunt 定理][对每个 $1 < p < infinity$，存在常数 $C_p$，使连续 Carleson 算子 $C_N$ 的极大算子满足 $norm(sup_(N) abs(C_N f))_(L^p(bb(R))) <= C_p norm(f)_(L^p(bb(R)))$。由周期化转移，圆周 $bb(T)$ 上 Fourier 部分和的极大算子在 $L^p(bb(T))$ 上同样有界。]

Calderón–Zygmund 理论给出如下推论。设 $V$ 为有限维实内积空间。每个 $(1,q)$-原子（$2 <= q <= infinity$）属于 $L^2$；任一 Calderón–Zygmund 算子把原子一致地映入 $L^1$，因而给出原子 Hardy 空间上的有界算子 $H_"at"^1(V) arrow.r L^1(V)$，Hilbert 变换是其中的特例。对 $1 < p < infinity$ 与 Muckenhoupt 权 $w in A_p(V)$，算子延拓为 $L^p(w)$ 上的有界实线性算子；对 Riesz 变换还有关于 $[w]_(A_2)$ 线性的 $L^2(w)$ 估计，以及 Coifman–Fefferman 的 $A_p$ 加权界及其变体。

#corollary[幂权与范数等价][对 $1 < p < infinity$ 及 $-1 < alpha < p - 1$，Hilbert 变换在 $L^p(bb(R), abs(x)^alpha dif x)$ 上有界；对 $w in A_p(bb(R))$，有 $norm(H f)_(L^p(w)) approx norm(f)_(L^p(w))$，这是 $H compose H = -"id"$ 的推论。又存在只依赖 $V$ 与 $p$ 的 $A > 0$ 与 $K$，使当 $b in "BMO"(V)$ 且 $norm(b)_("BMO") <= 1$ 时，$e^(A b)$ 是 $A_p$ 权，其 $A_p$ 常数不超过 $K$。]

#theorem[Coifman–Rochberg–Weiss 交换子定理][设 $T$ 为 $L^2(V; bb(C))$ 上的复线性 Calderón–Zygmund 算子。对每个 $1 < p < infinity$，存在常数 $C_p$，使对一切 $b in "BMO"(V; bb(C))$ 有 $norm(lr([ b, T ]) f)_(L^p) <= C_p norm(b)_("BMO") norm(f)_(L^p)$；Hilbert 变换的交换子满足同一估计。]

#proof[对指数共轭 $e^(z b) T e^(-z b)$ 使用 Cauchy 积分公式，并结合 John–Nirenberg 指数权与 Coifman–Fefferman 加权估计。]

== Clifford 分析、卷积型极大算子与 David–Journé 的 T(1) 定理

设 $bb(R)_n$ 为由 $e_1, dots.c, e_n$ 生成的实 Clifford 代数，满足 $e_i e_j + e_j e_i = -2 delta_(i j)$。向量 $x in bb(R)^n$ 自然嵌入为其一次向量部分，$bb(R)^(n+1)$ 中的点则嵌入为副向量 $x_0 + sum_(i=1)^n x_(i+1) e_i$。

#definition[Dirac 算子与单演函数][对 $f : bb(R)^n -> bb(R)_n$ 定义左 Euclid Dirac 算子
$ D f (x) = sum_(i=1)^n e_i partial_i f (x) $,
对 $f : bb(R)^(n+1) -> bb(R)_n$ 定义广义 Cauchy–Riemann 算子
$ overline(partial) f (x) = partial_0 f (x) + sum_(i=1)^n e_i partial_(i+1) f (x) $.
若 $f$ 在集合 $s$ 上连续可微且 $D f = 0$（相应地 $overline(partial) f = 0$）在 $s$ 上成立，则称 $f$ 在 $s$ 上左单演（相应地左广义单演）；右算子与两侧单演的定义类似。]

这些算子满足伸缩法则 $D_x (f(c x)) = c (D f)(c x)$ 及标量乘积的 Leibniz 法则，并且 $D(D f) = - sum_i partial_i partial_i f$，即 Dirac 算子的平方给出 Laplace 算子的负值；径向幂函数的 Dirac 导数为 $alpha norm(x)^(alpha - 2) x$，而 $norm(x)^alpha x$ 的 Dirac 导数为 $-(n + alpha) norm(x)^alpha$。

多 Cauchy 核 $E_(k, n)$ 由常数 $C_(k, n)$ 归一化，其中 $C_(0, n) = 0$，$C_(1, n) = 1$，其余各项按阶数的奇偶分别除以 $n - k$ 或 $k - 1$ 递推；$k = 0$ 时核恒为零，$k$ 为奇数时 $E_(k, n)(z) = (C_(k, n) / abs(S^(n-1))) norm(z)^(k - n - 1) z$，偶数阶情形为相应的标量型表达式。

#theorem[多 Cauchy 核的递推与多单演性][设 $n$ 为奇数或 $k < n$，且 $x != y$。则对 $m < k$ 有
$ D_x^m E_(k, n)(y - x) = E_(k - m, n)(y - x) $,
从而 $D_x^k E_(k, n)(y - x) = 0$；对变量 $y$ 作用右 Dirac 算子 $m$ 次则得到 $(-1)^m E_(k - m, n)(y - x)$，故右 $k$ 次作用亦为零。特别地，经典 Cauchy 核 $E_(1, n)(y - x)$ 在 $y != x$ 处左单演。]

#proof[递推关系由核的显式表达式与径向幂的 Dirac 导数公式直接算出，迭代即得各阶关系。]

在 Euclid 球 $B(x_0, R) subset bb(R)^n$（$n >= 1$）上，以 Lebesgue 测度为内部测度、以球面上归一化的 $(n - 1)$ 维 Hausdorff 测度为边界测度并配以单位外法向场，即得到一个 Gauss–Green 边界域。于是对 $F in C(bar(B), bb(R)^n) inter C^1(B, bb(R)^n)$ 且散度在 $B$ 上可积的向量场，有
$ integral_B "div" F dif x = integral_(partial B) chevron.l F, nu chevron.r dif sigma $.
同一框架还给出有界可测 Gauss–Green 域上的向量值 $C^1$ 散度定理与挖去小球后的散度定理；以零向量场代替单位法向场则不满足边界条件。

#lemma[Weyl 正则性][设 $f$ 在开集 $s subset bb(R)^(n+1)$ 上连续可微且左单演，则 $f$ 在 $s$ 的一个邻域上调和，因而在 $s$ 上光滑并实解析。]

#proof[由分解 $overline(partial)(D f) = sum_j partial_j partial_j f$，任一实线性分量 $L(f)$ 满足 $Delta L(f) = L(overline(partial)(D f)) = 0$；再对调和函数应用 Weyl 引理。]

关于权 $e^(-2 phi) dif x$，$D$ 的形式伴随为 $D_phi^* alpha = 2 (overline(D) phi) alpha - overline(D) alpha$，并满足指数共轭公式。分部积分给出 $integral e^(-2 phi) overline(alpha) D u dif x = integral e^(-2 phi) overline(D_phi^* alpha) u dif x$，其标量形式即加权的 Bochner–Kodaira 恒等式。

以下转向拟度量空间上的奇异积分。设 $(X, d, mu)$ 为加倍拟度量测度空间，即 $d(x, z) <= K (d(x, y) + d(y, z))$，拟度量球 $B(x, r) = lr(\{ y : d(x, y) < r \})$ 构成 $X$ 的拓扑基，且 $0 < mu(B(x, r)) < infinity$、$mu(B(x, 2 r)) <= C_d mu(B(x, r))$。非中心极大算子定义为
$ M f (x) = op("sup")_(x in B(y, r)) frac(1, mu(B(y, r))) integral_(B(y, r)) norm(f) dif mu $.

#theorem[加倍拟度量空间上的 Calderón–Zygmund 定理][设 $T$ 为取值于 Hilbert 空间的 $L^2$ 有界线性算子，它在支集之外由算子值核表示，且该核满足拟度量意义下的 Hörmander 条件。则 $T$ 具有弱型 $(1, 1)$ 估计，并对 $1 < p < infinity$ 具有强型 $(p, p)$ 估计，常数只依赖于 $K$、$C_d$ 与核的常数。]

#proof[先由二进 Vitali 覆盖定理得到 $M$ 的弱型 $(1, 1)$ 估计，再由核表示与 Hörmander 条件得到 $T$ 的弱型 $(1, 1)$ 估计；对 $1 < p < 2$ 用常数可显式写出的 Marcinkiewicz 插值，对 $p > 2$ 则用 Hilbert 空间伴随的对偶性。所得 $L^p$ 估计可唯一地延拓到 $L^p$ 上去。]

再设 $E$ 为有限维实赋范空间，$mu$ 为其上的加法 Haar 测度，$d = dim E$。对核 $phi$ 记 $phi_t (x) = t^(-d) phi(t^(-1) x)$，卷积型极大算子为
$ M_phi f (x) = op("sup")_(t > 0) integral_E norm(f(y)) phi_t (x - y) dif mu(y) $,
其符号型变体在积分号内不带绝对值。该算子对平移、正伸缩、反射以及（对径向核的）线性等距等变，下半连续且次可加。

#theorem[分层蛋糕控制与径向单调性][若 $phi >= 0$ 径向递减、可积且 $integral phi dif mu = 1$，则对一切 $f$ 有 $M_phi f (x) <= M f (x)$，其符号型变体对有界可测函数成立。若 $f >= 0$ 与 $phi$ 都径向递减，则 $M_phi f$ 也径向递减。]

#proof[将 $phi$ 按水平集分解为球指标的积分，再用球交体积 $mu(B(x, R) inter B(0, r))$ 关于 $norm(x)$ 的单调性交换积分次序。]

一维情形中，卷积型极大算子不增大有界变差函数的全变差，以及高维的相应估计，被表述为待证的变差猜想。

最后设 $V$ 为非平凡有限维实内积空间。取光滑、径向、非负且积分为 $1$ 的函数 $phi$，其支集含于半径 $1/2$ 的闭球；令 $psi(x) = 2^n phi(2 x) - phi(x)$，$g = psi * psi$，并由 $g$ 在尺度 $s in (1, infinity)$ 上的积分定义紧支光滑的再生核 $Theta$。

#theorem[David–Journé 的 T(1) 定理][设 $T$ 为 $V$ 上由标准光滑核给出的 Calderón–Zygmund 算子，它满足弱有界性，且 $T(1)$ 与其转置算子作用于 $1$ 的结果都属于 $"BMO"(V)$。则 $T$ 延拓为 $L^2(V; bb(C))$ 上的有界算子。]

#proof[对 $b in "BMO"(V)$ 构造连续小波旁积，其核为 $c_psi^(-1) integral_0^infinity integral_V psi_t (x - z) Q_t b (z) phi_t (z - y) dif z dif t / t$；由 Carleson 测度的嵌入定理得旁积的 $L^2$ 有界性，并证明它作用于 $1$ 得到 $b$、其转置作用于 $1$ 为零。减去旁积后归结为 $T_0 (1) = T_0^t (1) = 0$ 的情形，此时用光滑截断、截断的再生展开与双重 Schur 检验得到矩阵衰减，从而得到 $L^2$ 有界性；最后令尺度趋于无穷并作稠密延拓。]

== Dunkl 演算、Duren 型不等式与二进 Haar 分析

设 $d >= 1$，$Omega_d = lr(\{ x in bb(R)^d | forall i, x_i != 0 \})$ 为坐标超平面族的补集。记 $sigma_i$ 为反转第 $i$ 个坐标的正交变换，在光滑函数空间 $C^infinity(Omega_d, bb(C))$ 上取乘法算子 $X_i$（乘以 $x_i$）、$X_i^(-1)$、偏导算子 $partial_i$ 以及反射算子 $R_i f (x) = f(sigma_i x)$。

#definition[坐标反射 Dunkl 算子][给定重数参数 $mu in bb(R)^d$，定义 $D_i = partial_i + mu_i X_i^(-1) (1 - R_i)$，并令 $Delta_mu = sum_i D_i^2$，$E_mu = sum_i X_i D_i$，$S_mu = sum_i mu_i R_i$，$J_(i j) = - upright(i) (X_i D_j - X_j D_i)$。]

#theorem[Dunkl 算子的代数结构][Dunkl 算子两两交换，即 $[D_i, D_j] = 0$；它们与坐标乘法算子满足 $[D_i, X_j] = delta_(i j) (1 + 2 mu_i R_i)$，与径向幂满足 $[D_i, r^m] = m X_i r^(m - 2)$，并服从扭曲的 Leibniz 法则。若 $gamma_mu = sum_i mu_i$ 而 $E_0$ 为经典 Euler 算子，则 $E_mu = E_0 + gamma_mu - S_mu$，平方角动量有球面分解 $J^2 = - r^2 Delta_mu + E_mu^2 + E_mu lr((d - 2) + 2 S_mu)$，而 $J_(i j)$ 满足反射变形的 $frak(s o)(d)$ 交换关系。]

#proof[把 $D_i$ 拆成微分部分与差分部分，利用 $R_i X_i = - X_i R_i$ 逐项展开；二阶恒等式由这些交换关系求和得到。]

取反射不变的权 $w_mu (x) = product_i abs(x_i)^(2 mu_i)$，它在 $Omega_d$ 上光滑并满足 $partial_i w_mu = 2 mu_i x_i^(-1) w_mu$。在紧支撑光滑函数空间 $C_c^infinity(Omega_d, bb(C))$ 上定义带权内积 $lr(chevron.l g | f chevron.r)_mu = integral_(bb(R)^d) overline(g(x)) f(x) w_mu (x) dif x$；该空间在 $D_i$、$Delta_mu$、$S_mu$ 与 $J_(i j)$ 下不变。

#theorem[分部积分与 Dirichlet 型][对任意 $f, g in C_c^infinity(Omega_d, bb(C))$，有 $lr(chevron.l D_i g | f chevron.r)_mu = - lr(chevron.l g | D_i f chevron.r)_mu$，且 $Delta_mu$、$S_mu$、$J_(i j)$ 形式自伴。因此 $lr(chevron.l Delta_mu f | f chevron.r)_mu = - sum_i lr(chevron.l D_i f | D_i f chevron.r)_mu$；特别地，能量 $cal(E)_mu (f) = "Re" lr(chevron.l - Delta_mu f | f chevron.r)_mu$ 非负，当 $d >= 1$ 时它为零当且仅当 $f = 0$。]

#proof[权函数的对数导数恰好抵消经典分部积分中的附加项，差分部分则由 $sigma_i$ 的保测性给出。]

连续型 Duren 引理把带权内积分与无权尾部积分联系起来。设 $(E, cal(F), mu)$ 为 $sigma$-有限测度空间，$r : E -> [0, infinity)$ 为可测的径向函数。

#theorem[连续型 Duren 引理][设 $f >= 0$ 可测，$0 < a < b$。若存在 $X_0 > 0$ 与 $C > 0$，使对一切 $t >= X_0$ 有 $integral_(r(x) <= t) r(x)^b f(x) dif mu <= C t^(b - a)$，则对 $X >= X_0$ 函数 $f$ 在 $lr(\{ r > X \})$ 上可积，且 $integral_(r(x) > X) f(x) dif mu <= (b / (b - a)) C X^(a - b)$，常数 $b / (b - a)$ 是最佳的。反之，$L^1$ 函数的尾部若以 $C X^(a - b)$ 衰减，则带权内积分满足相应的显式上界，两种估计彼此等价。]

#proof[用 Tonelli 定理把带权内积分写成按 $r$ 分层的积分，逐层估计后求和；逆向同理。]

赋范空间上的径向情形与 $E = [0, infinity)$ 的一维情形是上述结论的特例。多维乘法型版本按坐标把区域分成内外两类，得到 $2^d$ 个象限分裂估计，它们在所有正阈值 $X in (0, infinity)^d$ 上彼此等价，常数可写成各坐标方向常数的乘积；阈值 $X_0 > 0$ 不可省略，这由 $bb(R)^2$ 上的反例说明。另有 $pi t$ 形式的 Jordan 不等式：对 $abs(t) <= 1 / 2$ 有 $2 abs(t) <= abs(sin(pi t)) <= pi abs(t)$，并由此得到 $norm(e^(2 pi upright(i) t) - 1) = 2 abs(sin(pi t))$。

再看单位立方体 $[0, 1)^d$ 上的二进结构。一维二进区间为 $I_(ell, a) = [a 2^(-ell), (a + 1) 2^(-ell))$，二进盒是各坐标二进区间的乘积，其总阶数为 $sum_i ell_i$。一维 Haar 小波 $h_(s, p)$ 在 $s = 0$ 时为 $bb(1)_([0, 1))$，在 $s >= 1$ 时为其所在二进区间左右两半的示性函数之差；张量 Haar 小波为 $H(x) = product_i h_(s_i, p_i) (x_i)$，相应系数为 $lr(chevron.l f, H chevron.r) = integral_(lr([0, 1)^d)) f(x) H(x) dif x$。

#theorem[二进盒的 Haar 展开][设二进盒 $B subset [0, 1)^d$ 的总阶数不超过 $h$。则 $bb(1)_B$ 等于总阶数不超过 $h$ 的张量 Haar 小波的有限线性组合，其系数绝对值之和等于 $1$，非常数部分的系数绝对值之和等于 $1 - abs(B)$，且每个系数的绝对值不超过 $1$。]

#proof[对一维区间按左右对半分割归纳，再取张量积；系数绝对值之和的等式来自每一步的尺度不变性。]

格点矩形可作二进分解：一维格点区间是不超过 $2 ell$ 个阶数不超过 $ell$ 的二进区间的不交并，$d$ 维格点矩形相应地分解为不超过 $(2 ell)^d$ 个二进盒；$d >= 2$ 时角矩形 $[0, 2^(-ell))^d$ 不含总阶数不超过 $ell$ 的二进盒，说明所得界不能改进。对任意轴平行矩形，取内逼近 $R^-$ 与外逼近 $R^+$，则 $R^- subset R subset R^+$ 且 $abs(R^+) - abs(R^-) <= 2 d 2^(-ell)$。按位异或对称 $T_(ell, m)$ 是 $[0, 1)^d$ 上保测的对合，它在同阶二进盒上传递作用，并把 Haar 小波变为带符号的置换。

记 $(t - c)_+^nu = max(t - c, 0)^nu$ 及分数阶积分 $I_(0^+)^nu f (t) = Gamma(nu + 1)^(-1) integral_0^t (t - s)^nu f(s) dif s$。对 $s = j + 1$，令 $u_k = (2p + k - 1) 2^(-(j + 1))$，$k = 1, 2, 3$，则各分段区域上的值统一为 $I_(0^+)^nu h_(j + 1, p) (t) = lr(((t - u_1)_+^nu - 2 (t - u_2)_+^nu + (t - u_3)_+^nu)) / Gamma(nu + 1)$。对 $nu > 0$ 它在 $[0, infinity)$ 上连续，对 $alpha > 1$ 可微且导数为 $I_(0^+)^(alpha - 1) h_(s, p)$，半群律 $I_(0^+)^mu I_(0^+)^nu = I_(0^+)^(mu + nu)$ 成立；一致估计为 $abs(I_(0^+)^gamma h_(j + 1, p) (t)) <= (2^(-(j + 1)))^gamma / Gamma(gamma + 1)$（$0 < gamma <= 1$），而当 $1 < alpha <= 2$ 时该函数非负且绝对值不超过 $2 (2^(-(j + 1)))^alpha / Gamma(alpha + 1)$。一维 Haar 部分和在二进区间 $I_(h, m)$ 上等于局部平均 $2^h integral_(I_(h, m)) g$；因此导数有界的函数被部分和以 $O(2^(-h))$ 的误差一致逼近，且对连续函数分数阶积分可逐项取极限。

最后设 $F$ 为特征不为 $2$ 的有限域，$P_4 = lr(\{ (xi, xi dot xi) : xi in F^3 \}) subset F^3 times F$。借助显式构造的三维零标架可得零坐标限制不等式：对满足 $norm(g) <= M bb(1)_G$ 的函数，右端由 $2 M abs(F)^(1 / 4) abs(G)^(1 / 2)$ 型的项与低阶项组成。

#theorem[四维抛物面的延拓估计][存在与域无关的常数 $C > 0$，使对任意特征不为 $2$ 的有限域 $F$ 与任意 $f in L^2(P_4, d sigma)$，有 $norm(sum_(xi in F^3) f(xi) e(xi dot x + (xi dot xi) t))_(L^3(F^3 times F)) <= C norm(f)_(L^2(P_4, d sigma))$。]

#proof[按二进水平集分解，在对偶指数 $3 / 2$ 处对每一层应用零坐标限制不等式与 Stein–Tomas 型估计，得到三区间尺度界，再用几何级数求和。]

== 序列空间、局部域上的调和分析与超群谱合成

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。对可数指标集，计数测度下的 $L^p$ 空间与序列空间 $ell^p$ 之间有典范的 $bb(K)$-线性等距同构，两侧互为按坐标取值。记 $P_N$ 为 $ell^p(bb(N)_+)$ 上保留前 $N$ 个坐标的截断算子，它的范数不超过 $1$，值域有限维，因而是紧算子。

#theorem[尾部小性判别][
设 $E$ 为赋范空间，$T : E -> ell^p(bb(N)_+)$ 有界线性，其中 $1 <= p < infinity$。则 $T$ 紧当且仅当 $norm(T - P_N T) -> 0$。
]
#proof[有限秩算子一致收敛的极限仍紧；反之，紧算子的像集相对紧，其坐标尾部在该像集上一致小。恒等算子不紧，说明判别非空。]

设 $G$ 为局部紧阿贝尔群，$hat(G)$ 为其 Pontryagin 对偶。称 $G$ 上的 Haar 测度 $mu_G$ 与 $hat(G)$ 上的测度 $nu$ 这一对具有 Plancherel 性质，如果存在等距同构 $cal(F) : L^2(G, mu_G) -> L^2(hat(G), nu)$，在紧支连续函数上由 Fourier 变换给出，并与逆变换 $phi mapsto (x mapsto integral chi, phi(chi) chi(x) dif nu(chi))$ 互逆。

#definition[局部紧超群][
设 $X$ 为局部紧 Hausdorff 空间。超群由对合 $x mapsto overline(x)$、单位元 $e$ 与一族概率测度 $delta_x ast delta_y$ 组成：卷积关于 $(x, y)$ 连续且结合，$delta_e$ 为单位元，卷积在对合下对称，且 $e in op("supp")(delta_x ast delta_y)$ 蕴含 $x = overline(y)$。卷积本身对称时称为交换超群。
]

平移算子 $tau_y h (x) = integral h(t) dif (delta_x ast delta_y)(t)$ 是 $C(X, bb(C))$ 上的连续线性算子（取紧开拓扑），关于 $(y, h)$ 联合连续；$tau_e$ 为恒等算子，交换超群上的平移算子两两交换。局部紧阿贝尔群是其特例，卷积为点测度 $delta_(x+y)$。

簇是 $C(X, bb(C))$ 中对所有平移不变的闭线性子空间；由 $h$ 生成的簇是所有含 $h$ 的簇的交，若它有限维，则恰由 $h$ 的全部平移张成。非零连续函数 $m$ 称为指数函数，如果 $integral m dif (delta_x ast delta_y) = m(x) m(y)$；由此可定义 $m$-正弦函数、指数多项式（生成的簇有限维）、指数单项式与矩序列。

#theorem[超群上的谱合成][
设 $X$ 为交换局部紧超群。则每个非零有限维簇都含有指数函数，且其每个元素都是簇中指数单项式的有限线性组合。若 $X$ 是由实多项式序列给出的多项式超群，则每个簇都可合成，即其中指数单项式的线性张成在簇中稠密。
]

多项式超群由次数为 $n$、$P_0 = 1$ 且在归一点取值为 $1$ 的多项式序列给出，其线性化系数决定 $bb(N)$ 上的卷积 $delta_m ast delta_n = sum_k c_(m n k) delta_k$，求和取遍 $abs(m - n) <= k <= m + n$。此时指数函数恰为 $n mapsto P_n(z)$，簇中的 $m$-正弦子空间至多一维，$P_n$ 在 $z$ 处的各阶导数给出任意阶的矩序列；第一类 Chebyshev 多项式是具体例子。在 Sturm–Liouville 超群上，指数函数的偶延拓满足 $w'' + (A'/A) w' = lambda w$，$m$-正弦函数满足 $w'' + (A'/A) w' - lambda w = 0$ 且在原点处导数为零，$m$-正弦子空间仍至多一维；取 $A equiv 1$ 得余弦超群。

设 $K$ 为非阿基米德局部域，$cal(O)_K$ 为其整数环，$q$ 为剩余域基数，$omega$ 为素元。加法特征 $chi$ 称为秩零的，如果在 $cal(O)_K$ 上恒为 $1$，而在某个 $abs(x_0)_K = q$ 处不为 $1$。这样的特征自动局部常值、连续、处处非零、取值于单位圆，满足 $chi(-x) = overline(chi(x))$，导子为零；每个局部域都存在秩零特征。

在 $K^n$ 上取超度量范数 $norm(x)_K = max_i abs(x_i)_K$ 与括号 $chevron.l x chevron.r_K = max(1, norm(x)_K)$。赋值球面 $S_K^n(k) = lr(\{x in K^n : norm(x)_K = q^(-k)\})$ 是两两不交的开集，铺满 $K^n without lr(\{0\})$。乘积 Haar 测度 $mu_(K^n)$ 由 $mu_(K^n)(cal(O)_K^n) = 1$ 唯一确定，且 $mu_(K^n)(S_K^n(k)) = (1 - q^(-n)) q^(-n k)$。

若 $L slash K$ 是 $n$ 次非分歧扩张，则它在代数闭包内唯一，且是 $X^(q^n) - X$ 的分裂域。剩余域的基可提升为 $cal(O)_L$ 的 $cal(O)_K$-基 $B$，给出坐标同构 $cal(U)_B : K^n -> L$，满足 $abs(cal(U)_B(x))_L = norm(x)_K^n$；它把整数格、格箱、球面分别映为 $cal(O)_L$、赋值球与赋值球面，并推送 Haar 测度。

#theorem[局部域上的 Fourier–Plancherel 同构][
设 $chi$ 为秩零加法特征，Fourier 变换由配对 $chevron.l x, y chevron.r = sum_i x_i y_i$ 定义。则它延拓为酉算子 $cal(F)_chi : L^2(K^n) -> L^2(K^n)$，在 Schwartz–Bruhat 函数上与逐点定义一致，并与 $L^1$ 意义下的变换相容；同时 $cal(F)_chi$ 把 $L^1(K^n)$ 压缩地映入 $C_0(K^n)$，而当 $u in L^2$ 且 $cal(F)_chi u in L^1$ 时有 $u = cal(F)_chi^(-1)(cal(F)_chi u)$ 几乎处处。
]
#proof[Schwartz–Bruhat 函数在 $L^2$ 中稠密，其上的反演与 Parseval 恒等式由 $cal(O)_K^n$ 的自对偶性及格箱的显式变换得到，故可等距延拓。$L^1$ 的压缩性与消失性来自被积函数的连续性与 $chi$ 的局部常值性。]

#theorem[非阿基米德反演的 Jacobi 公式][
在局部域 $L$ 上，对非负可测函数 $f$ 有 $integral_L f(y^(-1)) dif mu_L(y) = integral_L abs(z)_L^(-2) f(z) dif mu_L(z)$，对 Bochner 积分亦然。借助非分歧坐标定义 $cal(J)_B(x) = cal(U)_B^(-1)(cal(U)_B(x)^(-1))$，则 $cal(J)_B$ 是对合，满足 $norm(cal(J)_B(x))_K = norm(x)_K^(-1)$ 与
$ norm(cal(J)_B(x) - cal(J)_B(y))_K = norm(x - y)_K / (norm(x)_K norm(y)_K), $
并以 $norm(z)_K^(-2n)$ 为权变换 $mu_(K^n)$。
]
#proof[先在单位群上比较加法与乘法 Haar 测度，再按赋值球面分层求和；坐标情形由 $cal(U)_B$ 的测度推送与一维公式得到。]

最后设 $(X, d, mu)$ 为伪度量测度空间，$alpha in bb(R)$。中心分数次极大函数为
$ M_(mu, alpha) f(x) = sup_(r > 0) r^alpha mu(B(x, r))^(-1) integral_(B(x, r)) norm(f(y)) dif mu(y), $
非中心版本对所有含 $x$ 的球取上确界。二者单调、次可加、零次齐次；中心版本被非中心版本控制，在倍测度空间上反向控制，在有限维实赋范空间上被 Riesz 位势控制，可测性由下半连续性或可数半径约化得到。

#theorem[分数次极大算子的弱型与强型估计][
设 $E$ 为 $n$ 维实赋范空间，$mu$ 为加法 Haar 测度，$0 <= alpha < n$，$1 <= p$，$1/q = 1/p - alpha/n$。则存在只依赖 $mu$、$alpha$、$p$ 的常数 $C$，使
$ mu(lr(\{x in E : M_(mu, alpha) f(x) > lambda\})) <= C (norm(f)_(L^p) / lambda)^q, $
其中包含 $p = 1$ 的端点；若 $p > 1$，则非中心算子满足 $norm(M^u_(mu, alpha) f)_(L^q) <= C norm(f)_(L^p)$。此外 Riesz 位势满足弱型 $(1, n/(n-alpha))$ 端点估计。
]
#proof[由覆盖论证得到 $p = 1$ 的端点，再用 Hardy–Littlewood 极大算子的强型估计与分层方法推出一般情形；Riesz 位势的端点由 Hedberg 型不等式化归。]

== Morrey 空间与 Muckenhoupt 权

设 $(X,d)$ 为伪度量空间，$mu$ 为 $X$ 上的测度。固定 $p > 0$ 与 $lambda in bb(R)$，对函数 $f$ 令
$ P_(p,lambda)(f) = sup_(x in X) sup_(r > 0) r^(-lambda) integral_(B(x,r)) norm(f(y))^p dif mu(y), $
其中 $B(x,r)$ 为闭球。

#definition[Morrey 空间][若 $f$ 几乎处处强可测，且
$ norm(f)_(cal(M)^(p,lambda)(mu)) = P_(p,lambda)(f)^(1/p) < infinity, $
则称 $f$ 属于 Morrey 空间 $cal(M)^(p,lambda)(X;mu)$。当 $p >= 1$ 时，它是函数空间中的子模。]

幂泛函可由逐球上界刻画，把半范数取 $p$ 次幂即恢复 $P_(p,lambda)(f)$；Minkowski 不等式给出半范数的三角不等式。

#theorem[Morrey 半范数的性质][设 $E$ 为有限维实赋范空间，$mu$ 为其上的加法 Haar 测度。
（1）若 $X$ 非空且 $lambda = 0$，则 Morrey 半范数与 $L^p$ 半范数一致，从而 $cal(M)^(p,0)(X;mu) = L^p(mu)$。
（2）以开球代替闭球不增大 $P_(p,lambda)(f)$，而闭球情形的值至多为开球上确界的 $max(1, 2^lambda)$ 倍。
（3）在端点 $lambda = op("dim") E$ 处，Morrey 半范数等于球平均的上确界乘以单位球测度的 $p$ 次根；全空间上的 Campanato 半范数则被截断的 Morrey 泛函控制，常数只依赖于 $p$。
（4）若 $lambda > op("dim") E$，则 $cal(M)^(p,lambda)(E;mu)$ 中的函数几乎处处为零。]

下面转向权。记非中心极大函数为
$ M f(x) = sup_(B in cal(B)(x)) frac(1, mu(B)) integral_B norm(f(y)) dif mu(y), $
上确界取遍一切含 $x$ 的球。

#definition[Muckenhoupt 权类][设 $w$ 几乎处处可测且几乎处处满足 $0 < w < infinity$。若几乎处处有 $M w <= C w$，则称 $w in A_1(mu)$，并记最小的这种 $C$ 为 $[w]_(A_1)$。对 $1 < p < infinity$，令
$ [w]_(A_p) = sup_B (frac(1, mu(B)) integral_B w dif mu) (frac(1, mu(B)) integral_B w^(-frac(1, p-1)) dif mu)^(p-1), $
上确界取遍测度正且有限的球；此数有限时称 $w in A_p(mu)$。属于某个 $A_p(mu)$ 的权称为 $A_infinity(mu)$ 权。若存在 $C$ 使对每个球 $B$ 有
$ (frac(1, mu(B)) integral_B w^s dif mu)^(1/s) <= C frac(1, mu(B)) integral_B w dif mu, $
则称 $w in "RH"_s(mu)$。]

Fujii–Wilson 特征由局部商给出：$ [w]_(A_infinity^"FW") = sup_B frac(1, w(B)) integral_B M(w 1_B) dif mu $，其中 $w(B) = integral_B w dif mu$。

这些类对正数倍不变，正有限常数权属于其中每一个。指数单调性给出 $A_1 subset A_p subset A_q subset A_infinity$（$1 < p <= q$），且 $[w]_(A_p) <= [w]_(A_1)$；特征对指数反单调，并在共轭指数 $q = frac(p, p-1)$ 下对偶：若 $sigma = w^(-frac(1, p-1))$，则 $[w]_(A_p) = [sigma]_(A_q)$。Hruščev 常数满足 $[w]_(A_infinity^H) <= [w]_(A_p)$。逐点最小、最大、和、上下截断、对数凸插值与幂压缩都保持 $A_p$ 与 $A_infinity$，并有定量估计，例如
$ [min(w_1, w_2)]_(A_p) <= 2^(p-1) ([w_1]_(A_p) + [w_2]_(A_p)), quad [w_1^theta w_2^(1-theta)]_(A_p) <= [w_1]_(A_p)^theta [w_2]_(A_p)^(1-theta). $
若 $mu$ 的闭球倍增常数为 $D$，则 $w dif mu$ 亦为倍增测度，其常数形如 $[w]_(A_p) D^(3p)$。

#theorem[加权极大不等式][设 $1 < p < infinity$，$w in A_p(mu)$，$X$ 可分且开集可测，$mu$ 为闭球倍增测度，每个正半径开球的测度正且有限。则对 $t > 0$ 与可测函数 $f$，
$ t^p integral_(lr(\{ x | M f(x) > t \})) w dif mu <= C integral_X norm(f)^p w dif mu, $
$ integral_X (M f)^p w dif mu <= C integral_X norm(f)^p w dif mu, $
其中 $C$ 只依赖于 $p$、倍增常数与 $[w]_(A_p)$；中心极大函数有相应的变体。]

#proof[先用 Lerner 的逐点对偶极大控制把极大函数压到对偶权 $sigma$ 所生成的算子上，再对倍增测度 $w dif mu$ 作层状分解。]

#theorem[反向 Hölder 不等式与 $A_infinity$ 的刻画][在带加法 Haar 测度的有限维实赋范空间上：
（1）每个 $w in A_p(mu)$ 满足某个 $s > 1$ 的反向 Hölder 不等式，$A_1$ 与 $A_infinity$ 权亦然；
（2）$A_p(mu)$ 左开：存在 $1 < q < p$ 使 $w in A_q(mu)$，并且存在 $epsilon > 0$ 使 $w^(1+epsilon) in A_p(mu)$；
（3）$w in A_infinity(mu)$ 当且仅当 $w$ 局部可积且满足一致的子集比较，即存在 $C, delta > 0$，使对每个球 $B$ 与可测子集 $S subset B$ 有形如
$ frac(w(S), w(B)) <= C (frac(mu(S), mu(B)))^delta $
的估计；
（4）$w in A_infinity(mu)$ 当且仅当 $w dif mu$ 在球上有限且 $w in "RH"_s(mu)$ 对某个 $s > 1$ 成立。]

#proof[一般情形由 Gehring 引理得到；一维的定量版本借助二进 Calderón–Zygmund 分解与 $A_infinity$ 子集衰减，对 $A_p$ 界 $K$ 给出显式指数 $s = frac(log(1 + frac(1, 2^(p+1) K)), log 4)$ 与绝对常数 $4$。]

在 Fujii–Wilson 尺度上有更精细的定量理论：$bb(R)^n$ 上成立常数形如 $2 [w]_(A_infinity^"FW")$ 的平坦反向 Hölder 不等式，以及平坦倍增估计
$ w(B(c, 2r)) <= exp(n (4 [w]_(A_infinity^"FW"))^(1 + 2^(n+1) ([w]_(A_infinity^"FW") - 1))) w(B(c, r)). $
反过来，Hagelstein–Parissis 定量嵌入给出 $w in A_p$，其中 $p = exp(c_n [w]_(A_infinity^"FW"))$，且 $[w]_(A_p) <= exp(exp(c_n [w]_(A_infinity^"FW")))$，从而 Hruščev 常数被 Fujii–Wilson 常数双指数控制；$log w$ 的加权 BMO 振幅亦由对数 $A_infinity$ 常数控制。

#example[幂权的精确阈值][在 $bb(R)$ 上取 $w_gamma(x) = abs(x)^gamma$。则 $w_gamma in A_1$ 当且仅当 $-1 < gamma <= 0$；对 $1 < p < infinity$，$w_gamma in A_p$ 当且仅当 $-1 < gamma < p - 1$，而当 $gamma >= p - 1$ 时其 $A_p$ 特征为无穷。]

阈值是精确的：在 $(-1,1)$ 上，$abs(x)^(-1)$ 的任意正次幂都破坏反向 Hölder 不等式。

== 频率投影、多线性权与单侧极大算子

设 $E = bb(R)^d$。对 $a in E$ 与 $r > 0$，记 $Q(a,r) = lr(\{ xi in E | forall i, abs(xi_i - a_i) <= r \})$，其示性函数给出 $L^2(E)$ 上的尖锐频率投影。取与 $Q(a,r)$ 相适应的 Schwartz 型光滑凸起函数，经可逆仿射拉回 $xi |-> A_i xi + b_i$ 得到光滑乘子族。若这些乘子的支集具有一致有界重叠，则它们满足向量值估计，其 $L^infinity$ 端点亦成立。

#theorem[向量值立方体频率投影][设 $2 <= p < infinity$，$r > 0$，$Q_1, dots, Q_N$ 为内部两两不交的等边长闭立方体，$P_i$ 为相应的尖锐频率投影。则存在只依赖 $d$ 与 $p$ 的常数 $C$，使得对一切 $f in L^p(E)$ 有 $ norm(lr(( sum_(i=1)^N norm(P_i f)_p^p )^(1/p)))_p <= C norm(f)_p $。]

#proof[在 $p = 2$ 时由 Plancherel 定理得到正交性，在 $p = infinity$ 时由 Young 卷积不等式得到一致界，再经 Riesz–Thorin 插值推广到 $2 <= p < infinity$；单个立方体的界与中心和边长无关，故常数对 $r$ 与 $N$ 一致。]

设 $2 <= k <= d$。向量组 $v_0, dots, v_(k-1)$ 的 Gram 行列式的平方根称为它的 $k$ 维体积。若 $k$ 个单位向量的 $k$ 维体积不小于 $sigma > 0$，则存在可逆线性映射把它们分别送到标准基向量。于是轴对齐情形由 $k$-线性 Loomis–Whitney 不等式给出。

#theorem[$sigma$-横截 $k$-线性 Kakeya 不等式][设 $S >= 1$，$cal(T)$ 为半径 $S$ 的球内的一族单位半径管，若其中任意 $k$ 条管的方向所张成的 $k$ 维体积不小于 $sigma$，则存在只依赖 $d$ 与 $k$ 的 $kappa > 0$，使该管族的 $k$ 重线性重叠量被 $C sigma^(-kappa) S^(epsilon.alt)$ 控制。对半径 $r$ 的管，在半径 $r S$ 的球内经缩放得到同样的结论。]

#proof[先由线性映射延拓引理化归到方向接近坐标轴的情形，再用轴对齐的 Loomis–Whitney 不等式处理，最后按 $L$-立方体尺度归纳；每一步只损失多项式因子 $sigma^(-kappa)$。]

对 $a in E$ 与 $h > 0$，记后向单侧立方体 $Q^-(a,h) = product_j [a_j - h, a_j]$ 与前向单侧立方体 $Q^+(a,h) = product_j [a_j, a_j + h]$。二者紧且 Borel 可测，体积为 $h^d$，并关于边长单调。前向单侧极大算子为 $ M^+ f(x) = sup_(h > 0) h^(-d) integral_(Q^+(x,h)) norm(f(y)) dif y $，其尺度截断版本只对 $h <= R$ 取上确界；该算子具有正齐次性、次可加性与平移协变性，并可只在有理尺度上取上确界。给定 $1 < p$ 与权 $w, v$，令 $sigma = v^(-1/(p-1))$，单侧双权特征量为
$ [w, v]^+ = sup_(a in E, h > 0) frac(integral_(Q^-(a,h)) w(y) dif y thin lr(( integral_(Q^+(a,h)) sigma(y) dif y )^(p-1)), h^(d p)) $。
$M^+$ 从加权 $L^p(v)$ 到弱 $L^p(w)$ 的弱型算子范数由相应范数比刻画。在格点 $bb(Z)^d$ 上以盒 $product_j [n_j, n_j + r - 1]$ 取代立方体，得到离散算子与离散特征量；柱面张量延拓保持连续情形的特征量不变，并把无界性从低维传递到高维。

#theorem[离散双权条件的必要性][设 $1 < p$，$w, v$ 为 $bb(Z)^d$ 上的权且处处 $0 < v(n) < infinity$。若离散单侧极大算子从 $L^p(v)$ 到弱 $L^p(w)$ 的算子范数不超过 $C$，则 $[w, v]^+ <= 2^(d p) C^p$。当 $d = 1$ 时可改进为 $(2C)^p$，而因子 $2^p$ 在每个 $d >= 2$ 中都不能保持。]

#proof[把弱型估计用于有限支撑的检验函数，再对锚点与尺度取上确界；高维反例表明一维的改进依赖于单个坐标的序结构。]

圆周上的逐点主值 Hilbert 变换定义为 $ H f(u) = lim_(eta -> 0^+) frac(1, 2 pi) integral_(eta < abs(t) < pi) f(u + t) op("cot")(t/2) dif t $。该主值若存在则唯一，对线性组合与 $2 pi$-周期延拓相容，并把偶函数变为奇函数；在 $f$ 可微的每一点主值都存在。借助核 $frac(1,2) op("cot")(z/2) - 1/z$ 的光滑性及其 Mittag–Leffler 部分分式展开，周期主值可分解为实直线上的 Cauchy 主值与一个 $C^infinity$ 修正项。实直线上，对 $0 < nu < 1$ 有主值 $integral_0^infinity frac(t^(nu-1), t-1) dif t = - pi op("cot")(pi nu)$，故 $abs(y)^(nu-1)$ 的 Hilbert 变换为 $-pi op("cot")(pi nu / 2) abs(u)^(nu-1) op("sgn")(u)$，奇核 $abs(y)^(nu-1) op("sgn")(y)$ 的变换为 $pi op("tan")(pi nu / 2) abs(u)^(nu-1)$。保奇偶的 $2 pi$-周期延拓把这些核搬到圆周上：存在 $C^infinity((-pi, pi))$ 中的奇函数 $R_nu$，使周期主值等于 $-op("cot")(pi nu / 2) abs(u)^(nu-1) op("sgn")(u) + R_nu(u)$；对 $abs(y)^(alpha-1) op("sgn")(y)$（$0 < alpha < 3$，$alpha != 1$）有类似的偶余项分解，其首项为 $op("tan")(pi alpha / 2) abs(u)^(alpha-1)$，符号函数与绝对值函数给出 $alpha = 1$ 的对数情形。周期 Dirichlet–Neumann 算子为 $K_infinity f = -H(f')$，它在 Fourier 模上作用为乘子 $abs(n)$，例如 $K_infinity (cos(n dot.c))(theta) = n cos(n theta)$。称 $R$ 在原点具有锥法向阶 $alpha$，若它在某个去心邻域上属于 $C^2$，且 $R(u) = o(abs(u)^alpha)$，$R'(u) = o(abs(u)^(alpha-1))$，$R''(u) = o(abs(u)^(alpha-2))$；此类条件对线性组合、取负、反射以及乘以 $abs(u)^beta$ 封闭。

#theorem[锥法向余项的渐近][设 $R$ 为 $2 pi$-周期函数，其导数在 $(-pi, pi)$ 上可积，并在原点具有锥法向阶 $alpha$。若 $1 < alpha < 3$，则 $K_infinity R$ 在原点及某个去心邻域上存在，且 $K_infinity R(u) - K_infinity R(0) = o(abs(u)^(alpha-1))$；若 $0 < alpha < 1$，则 $K_infinity R(u) = o(abs(u)^(alpha-1))$；临界指数 $alpha = 1$ 有相应的对数型估计。]

#proof[把 $K_infinity R$ 写成截断主值积分，用对称二阶差分消去奇性，再以锥法向条件控制被积函数；偶余项情形由 $K_infinity R(-u) = K_infinity R(u)$ 化简。]

#definition[多线性 Muckenhoupt 权][设 $m >= 1$，指数组满足 $0 < q_j < p_j$ 且 $r = lr(( sum_j p_j^(-1) )^(-1)) < r_"max"$。令 $theta = lr(( sum_j q_j^(-1) - r_"max"^(-1) )^(-1))$，$alpha_0 = theta (r^(-1) - r_"max"^(-1))$，$alpha_j = theta (q_j^(-1) - p_j^(-1))$。对权向量 $w = (w_1, dots, w_m)$，诱导权为 $v = lr(( product_j w_j^(1/p_j) )^r)$，对偶权为 $sigma_0 = v^(r_"max" / (r_"max" - r))$ 与 $sigma_j = w_j^(-q_j/(p_j - q_j))$。在伪度量测度空间 $(X, mu)$ 上，多线性特征量定义为 $ [w] = sup_(x, rho > 0) op("avg")_(B(x,rho)) sigma_0^(1/r - 1/r_"max") product_j op("avg")_(B(x,rho)) sigma_j^(1/q_j - 1/p_j) $；若各 $w_j$ 几乎处处正且有限、特征量有限，则称 $w$ 属于多线性 Muckenhoupt 类。]

对偶权满足逐点恒等式 $sigma_0^(alpha_0) product_j sigma_j^(alpha_j) = 1$，且分别属于标量权类 $A_(1/alpha_0)(mu)$ 与 $A_(1/alpha_j)(mu)$；正的有限常值权向量恒属于该类。

#theorem[多线性外推与稀疏控制][若 $p_j <= p'_j$ 且带单调界 $Phi$ 的加权多线性估计对指数组 $(p', q, r_"max")$ 成立，则它对 $(p, q, r_"max")$ 成立，并具有显式的单调界 $Psi$。在实直线上，对 $eta$-稀疏的有界区间族 $cal(S)$ 与相应的 $q$-稀疏形式，若 $w$ 属于多线性 Muckenhoupt 类，则对 $1 < r < q'$ 有加权稀疏形式估计，并由对偶推出 $norm(F)_(L^r(v)) <= C product_j norm(f_j)_(L^(p_j)(w_j))$；结论可延拓到 $r <= 1$ 的准 Banach 范围，取单位权即得无权结论。]

#proof[外推逐坐标提升指数并用权类的单调性控制特征量；稀疏估计中用广义 Hölder 不等式与权条件控制每个区间上的平均，再由稀疏子集的互斥性求和。]

== 周期薛定谔演化、振荡积分与正定函数

设 $bb(T) = bb(R) without bb(Z)$，以 $e_n(x) = e^(2 pi i n x)$ 为傅里叶基，$H^s(bb(T))$ 为以 $(1 + abs(n))^s$ 为权的 Sobolev 空间。对有限集 $S subset bb(Z)$ 与复系数列 $a = (a_n)_(n in bb(Z))$，令
$ u_(a,S)(x,t) = sum_(n in S) a_n e^(2 pi i (n x + n^2 t)) . $

#definition[周期线性薛定谔演化与极大函数][
对每个 $t in bb(R)$，演化算子 $U(t)$ 是 $H^s(bb(T))$ 上的酉线性同构，它把第 $n$ 个傅里叶系数乘以 $e^(2 pi i n^2 t)$。对时间集 $I subset bb(R)$，定义极大函数
$ cal(M)_I(a,S)(x) = op("sup")_(t in I) abs(u_(a,S)(x,t)) . $
]

算子族满足群律 $U(t + t') = U(t) U(t')$、时间上的整数周期性以及保范性，并且在三角多项式上与逐点定义的演化一致。函数 $(x,t) mapsto u_(a,S)(x,t)$ 联合连续，且对每个 $t$ 有 Parseval 恒等式
$ integral_0^1 abs(u_(a,S)(x,t))^2 dif x = sum_(n in S) abs(a_n)^2 . $
极大函数关于 $x$ 连续，开区间与闭区间上的上确界相同，由时间的周期性还可把时间集换成整个 $bb(R)$。一般系数下的 $p$ 次极大估计是一个未决问题：其断言对 $1 <= p <= 4$ 成立，端点 $p = 4$ 蕴含全部情形，而 $p > 4$ 时常系数已经给出反例，单频数据则无条件成立。

#theorem[Moyua–Vega 局部 $L^4$ 极大估计][
存在绝对常数 $C > 0$，使得对任意 $N >= 1$、$t_0 in bb(R)$、$eta > 0$ 以及任意系数列 $a$，令 $S = lr(\{ n in bb(Z) | abs(n) <= N \})$，则
$ lr(( integral_0^1 cal(M)_((t_0, t_0 + eta))(a,S)(x)^4 dif x ))^(1/4) <= C (1 + "log" N)^(1/4) lr(( sum_(n in S) abs(a_n)^2 ))^(1/2) . $
]

#proof[
先证明二次 Dirichlet–Schrödinger 核 $K_N(z,s) = sum_(abs(n) <= N) e^(2 pi i (n z + n^2 s))$ 的短时振荡衰减：当 $0 < abs(z) <= 1/2$ 且 $abs(s) <= 1/(8N)$ 时，
$ abs(K_N(z,s)) <= 4 sqrt(1 + "log" N) sqrt(N) abs(z)^(-1/2) . $
把该估计在圆周上写成三分支的 Riesz 核控制，再沿可测停时线性化并作平方和论证，即得所述估计；把对数因子换成 $N^epsilon$ 的形式及其单侧频率、闭区间与 Haar 积分的变体同理。
]

#theorem[二次 Weyl 和的色散估计][
设 $1 <= q <= N$，$a in bb(Z)$，$gcd(abs(a), q) = 1$，并设 $abs(t - a/q) <= 1/(q N)$。则存在绝对常数 $C$（可取 $C = 524 sqrt(2)$），使得
$ abs(sum_(n=1)^N e^(2 pi i (n x + n^2 t))) <= C (1 + "log" N) lr(( N / sqrt(q) + sqrt(N "log" q) + sqrt(q "log" q) )) . $
]

#proof[
写 $t = a/q + beta$，按模 $q$ 作离散傅里叶分解，得到 $q$ 个内层二次指数和。内层和分别用 Weyl 平方技巧与 Kusmin–Landau 非平稳估计控制，再分块求和；块长之间的过渡由循环完备化不等式给出，其循环权满足 $sum_(h=1)^(M-1) min(h, M-h)^(-1) <= 2(1 + "log" M)$。
]

在分形测度方面，一维 Borel–Frostman 引理保证正 Hausdorff 测度的集合上存在有限 Borel 测度，其在任意区间上的质量受区间长度的 $gamma$ 次幂控制。借助 de la Vallée Poussin 核的二进壳层积分估计，频率局部化的极大函数可以无条件地转移到这样的测度上。若 $p = 4$ 的极大估计成立，则对 $0 < gamma <= 1$ 与 $s > 1/2 - gamma/4$ 存在常数 $K > 0$，使
$ norm(cal(M)(a))_(L^4(bb(T), mu_gamma)) <= K norm(a)_(H^s(bb(T))) . $

#theorem[Phong–Stein 振荡积分估计][
一维情形：设相位 $cal(S)$ 与振幅 $psi in C^2(bb(R)^2; bb(C))$ 满足 Phong–Stein 的混合二阶导数条件，且 $psi$ 支于乘积矩形 $J times I$、$abs(I) <= delta$。则算子
$ (cal(T)_lambda g)(x) = integral_(bb(R)) e^(i lambda cal(S)(x,t)) psi(x,t) g(t) dif t $
的 $L^2(bb(R)) arrow.r L^2(bb(R))$ 范数被一个显式常数控制，该常数只依赖于相位的次数上界、振幅的 $C^2$ 范数与 $delta$，而与尺度 $lambda$ 无关。二维复情形：设 $Phi in bb(C)[X]$ 全纯，$deg(Phi') = k >= 1$，$z_1, dots, z_k$ 为 $Phi'$ 的根，$psi$ 为 $bb(C) tilde.eq bb(R)^2$ 上紧支的 $C^2$ 函数，则相应的振荡积分的绝对值被一个只依赖于 $k$、根簇半径与截断尺度 $M$ 的显式常数控制。
]

#proof[
先建立高阶 van der Corput 引理，其常数为 $c_m = 2^(m+1) - 2$；一维估计由沿相位导数零点的分割与逐段分部积分得到。二维情形用全纯 Wirtinger 导数的分部积分、平面覆盖与极坐标尾部估计，把积分化为各根附近尺度 $M$ 的局部贡献。
]

最后设 $G$ 为局部紧交换群，$mu$ 为其正则 Haar 测度。称可测函数 $f : G arrow.r bb(C)$ 积分正定，若对任意紧支连续函数 $h$ 有
$ 0 <= integral integral f(y - x) h(x) overline(h(y)) dif mu(x) dif mu(y) . $
连续正定函数必积分正定；该性质对非负实数倍、加法（对本质有界函数）与 $L^2$ 弱极限封闭，并只依赖几乎处处代表。群卷积 $(f * g)(x) = integral f(y) g(x - y) dif mu(y)$ 在交换群上可交换，在 $L^2$ 上有 Cauchy–Schwarz 型一致界，且两个 $L^2$ 函数的卷积处处连续。子群上的正定函数作零延拓后仍正定；有限正测度集合的归一化示性函数自相关给出连续的积分正定函数。

#theorem[Raikov–Sasvári 定理][
设 $f_n$ 与 $f_0$ 是 $G$ 上属于 $L^2(mu)$ 的连续正定函数，且 $f_n$ 在 $L^2(mu)$ 中弱收敛于 $f_0$。则 $f_n$ 在 $G$ 的紧子集上一致收敛于 $f_0$。
]

#proof[
用平均 Krein 不等式控制差函数在对称邻域上的平均，再取 $L^2$ 有界的核作卷积。Hilbert 空间闭球的弱序列紧性给出子列极限，而卷积把弱收敛提升为紧集上的一致收敛；对整个序列重复此论证即可。
]

#corollary[积分正定函数的连续修正][
设 $G$ 为 $sigma$-紧的局部紧交换群，$f$ 为本质有界的可测积分正定函数。则存在连续正定函数 $f_0$，使 $f = f_0$ 几乎处处成立。
]

#proof[
在紧支连续测试函数空间上由积分正定性构造内积并完备化，得到一个连续正定代表，再用 Følner 盒逼近与 Bochner 积分的非负性确定其取值。
]

== 局部紧交换群上的调和分析与非阿基米德分数阶演算

设 $G$ 为 Hausdorff 局部紧交换群，$mu$ 为其正则 Haar 测度；全文不假设 $mu$ 为 sigma-有限，也不假设 $G$ 满足第二可数性。记 $hat(G)$ 为 $G$ 的 Pontryagin 对偶，即取值于单位圆群的连续特征所成的拓扑群。对偶配对 $(g, chi) |-> chi(g)$ 关于两个变量联合连续；连续同态诱导对偶上的反向同态，连续同构诱导对偶的连续同构，而求值给出自然同态 $G -> hat(hat(G))$。

#definition[卷积、对合与 Fourier 变换][
对可测函数 $f_1, f_2 : G -> bb(C)$，逐点卷积与对合分别定义为
$ (f_1 * f_2)(x) = integral_G f_1(g) f_2(g^(-1) x) dif mu(g), quad tilde(f)(x) = overline(f(x^(-1))) $.
对 $f in L^1(G, mu)$ 与 $chi in hat(G)$，Fourier 变换取正特征约定
$ hat(f)(chi) = integral_G f(g) chi(g) dif mu(g) $.
]

在交换群上卷积处处可交换；它保持紧支集，紧支集连续函数与连续函数的卷积仍连续，并在紧支集连续函数上满足结合律。Young 不等式给出 $norm(f_1 * f_2)_1 <= norm(f_1)_1 norm(f_2)_1$，两个可积函数的卷积几乎处处有定义且仍可积。两个平方可积函数的卷积是 $C_0(G)$ 中的元素，其自相关 $f * tilde(f)$ 正定，并在单位元处取值 $norm(f)_2^2$；紧支集连续函数之卷积在 $C_0(G)$ 中一致稠密。

#theorem[Weil 商积分公式][
设 $H$ 为 $G$ 的闭子群，$mu_H$ 为 $H$ 上的正则 Haar 测度。则存在 $G / H$ 上唯一的正则测度 $nu$，使得对每个 $f in C_c(G, bb(R))$ 都有
$ integral_(G / H) lr(( integral_H f(x h) dif mu_H(h) )) dif nu(x) = integral_G f(g) dif mu(g) $，
并且 $nu$ 是 $G / H$ 上的 Haar 测度。
]

沿陪集的平均把 $C_c(G)$ 满射到 $C_c(G / H)$，且非负函数可取非负原像；商测度由正线性泛函经 Riesz–Markov–Kakutani 表示定理构造，$mu$ 乘以正常数时 $nu$ 乘以同一常数。该公式可延拓到任意实 Banach 空间 $E$ 上的 $L^1(G, E)$，并给出零测集沿纤维的转移；在 $mu$ 为 sigma-有限时，还得到非负可测函数的 Tonelli 型公式及其可积性判别的逆命题。对偶零化子 $H^perp = lr(\{ chi in hat(G) | chi|_H = 1 \})$ 在 $hat(G)$ 中闭且局部紧，并有典范拓扑群同构 $hat(G / H) -> H^perp$，借此把 $hat(G / H)$ 上的测度拉回到 $H^perp$。

Fourier 变换连续且在无穷远处消失，这是 Riemann–Lebesgue 引理；调制对应平移，平移对应乘以特征，对合对应复共轭，而卷积变为逐点乘积。$C_c(G)$ 的 Fourier 像在 $C_0(hat(G))$ 中一致稠密，这是局部紧情形的 Stone–Weierstrass 定理；$hat(G)$ 中单位元的邻域所定的极集是紧的。

#theorem[Plancherel 定理][
存在 $hat(G)$ 上唯一的正则 Haar 测度 $hat(mu)$，使得对每个 $f in C_c(G, bb(C))$ 都有
$ integral_(hat(G)) abs(hat(f)(chi))^2 dif hat(mu)(chi) = integral_G abs(f(g))^2 dif mu(g) $。
Fourier 变换由此唯一地延拓为酉等价 $L^2(G, mu) -> L^2(hat(G), hat(mu))$，并保持 $L^2$ 内积。
]

#proof[
由 Bochner 表示定理，连续正定函数由对偶上唯一的有限内正则测度表示。对 $f$ 的自相关取其 Bochner 测度 $nu_f$，则 $nu_f = abs(hat(f))^2 hat(mu)$，再由 Riesz–Markov–Kakutani 定理得到 $hat(mu)$。稠密性由 Stone–Weierstrass 定理保证，等距延拓的满性由对偶的对称论证得到，唯一性则由 $C_c(G)$ 上恒等式对 Haar 测度的刻画推出。
]

#theorem[Fourier 反演][
设 $f in L^1(G, mu)$ 且 $hat(f) in L^1(hat(G), hat(mu))$。则 $f$ 几乎处处等于
$ x |-> integral_(hat(G)) hat(f)(chi) chi(x) dif hat(mu)(chi) $；
若 $f$ 还连续，则等式处处成立。特别地，Fourier 变换在 $L^1(G, mu)$ 上是单射。
]

#proof[
先对 $C_c(G)$ 中的卷积 $f * tilde(g)$ 证明反演公式，此时被积函数可积且变换可逐点计算；再由 $C_c(G)$ 在 $L^1$ 中的稠密性取极限，并利用 $L^2$ 上的酉延拓处理几乎处处的情形。
]

现在转向非阿基米德情形。设 $K$ 为非阿基米德局部域，$q$ 为其剩余域的基数。在 $K^n$ 上取上确界范数 $norm(x)_(K^n) = max_i abs(x_i)_K$ 与归一化乘积 Haar 测度 $mu_(K^n)$，闭球 $B_N(K^n) = lr(\{ x in K^n | norm(x)_(K^n) <= q^N \})$ 的体积恰为 $q^(n N)$，球面的体积为 $(1 - q^(-n)) q^(n N)$。对 $alpha > 0$，外幂核在球外可积且
$ integral_(norm(y)_(K^n) > q^N) norm(y)_(K^n)^(-(n + alpha)) dif mu_(K^n)(y) = frac(1 - q^(-n), q^alpha - 1) q^(-N alpha) $；
当 $alpha <= 0$ 时该核不可积。

#definition[Vladimirov-Taibleson 算子][
对 $alpha > 0$，令 $c_(n, alpha) = frac(q^alpha - 1, 1 - q^(-alpha - n))$，并定义
$ (D^(alpha, n) u)(x) = c_(n, alpha) integral_(K^n) frac(u(x) - u(y), norm(x - y)_(K^n)^(n + alpha)) dif mu_(K^n)(y) $.
]

取 $K$ 的秩零光滑酉加法特征 $chi$，它总存在，并在 $K^n$ 上定义 Fourier 变换
$ (cal(F) f)(xi) = integral_(K^n) chi(x dot xi) f(x) dif mu_(K^n)(x) $。

#theorem[乘子表示][
设 $alpha > 0$，$u$ 为 $K^n$ 上的 Bruhat-Schwartz 函数。则 $D^(alpha, n) u$ 局部常值且属于 $L^1(K^n)$，并且
$ cal(F)(D^(alpha, n) u)(xi) = norm(xi)_(K^n)^alpha (cal(F) u)(xi) $.
]

#proof[
关键在于精确求出核积分 $c_(n, alpha) integral_(K^n) (1 - chi(- y dot xi)) norm(y)_(K^n)^(-(n + alpha)) dif mu_(K^n)(y)$，它给出乘子 $norm(xi)_(K^n)^alpha$。局部常值性由核在球外的可积性与球上差核的对称抵消得到。
]

最后，设 $L / K$ 为次数 $n$ 的非分歧扩张，$B$ 为其整数环的一组 $K$-整数基。坐标同构 $Phi_B : K^n -> L$ 是保测的拓扑同构，满足 $abs(Phi_B(x))_L = norm(x)_(K^n)^n$；相应的常数满足 $c^((L))_(1, alpha / n) = c^((K))_(n, alpha)$，因而两个算子互相交织：$D_K^(alpha, n)(u compose Phi_B) = (D_L^(alpha / n, 1) u) compose Phi_B$。

== 幂等三角多项式的集中性与平面调和映射

设 $bb(T) = bb(R) / bb(Z)$ 为加法圆群，$e_n(x) = e^(2 pi i n x)$ 为其特征标，$hat(f)(n)$ 记可积函数 $f$ 的第 $n$ 个 Fourier 系数。称 $g$ 是 $f$ 的 Fourier 优函数，若二者都可积，且对每个 $n in bb(Z)$，$hat(g)(n)$ 为实数并满足 $norm(hat(f)(n)) <= hat(g)(n)$。这一关系对逐点共轭封闭；$f$ 是自身的优函数，当且仅当它可积且全部 Fourier 系数为非负实数。在连续函数类中优关系对乘积与正整数次幂封闭，在平方可积类中对乘积封闭。

#definition[幂等三角多项式与频率间隙][对有限集 $S subset bb(Z)$，令 $E_S(x) = sum_(n in S) e_n(x)$，称为频率集为 $S$ 的幂等三角多项式。若有限集 $H subset bb(N)$ 满足 $k, k' in H$ 且 $k < k'$ 时恒有 $k + N < k'$，则称 $H$ 的频率间隙严格大于 $N$。]

$E_S$ 的 Fourier 系数恰为 $S$ 的特征函数，故 $integral_(bb(T)) norm(E_S(x))^2 dif x = |S|$。间隙条件等价于对任意相异的 $k, k' in H$ 有 $N < norm(k - k')$；当 $N < nu$ 时，伸缩 $h |-> nu h$ 把任意有限集变为间隙严格大于 $N$ 的频率集。单侧 Taylor 幂等式 $T_H(x) = sum_(h in H) e_h(x)$ 具有同样的系数与 Parseval 恒等式。

#theorem[McGehee–Pigno–Smith 下界][设 $n_0 < ... < n_(N-1)$ 为严格递增的整数，$c_0, ..., c_(N-1) in bb(C)$，则
$ frac(1, 80) sum_(j=0)^(N-1) norm(c_j) / (j + 1) <= integral_(bb(T)) norm(sum_(j=0)^(N-1) c_j e_(n_j)(x)) dif x. $]

#proof[把指数和按频率次序分层，并配以只含有限个频率的辅助三角多项式作对偶配对；分部求和使第 $j$ 个系数以权重 $1/(j+1)$ 出现，其余项由频率的严格递增性控制。]

记 $H_(12) = lr(\{ h_1 + q h_2 | h_1 in H_1, h_2 in H_2 \})$。

#theorem[Taylor 间隙幂等式的乘积伸缩][设 $H_1, H_2 subset bb(N)$ 有限，$H_1$ 的元素均小于 $M$，$H_2$ 的频率间隙严格大于 $N$，且 $M <= q (N + 1)$。则 $T_(H_1)(x) T_(H_2)(q x) = T_(H_(12))(x)$，且 $|H_(12)| = |H_1| |H_2|$；若 $H_1$ 的间隙严格大于 $G$ 且 $M + G <= q (N + 1)$，则 $H_(12)$ 的间隙也严格大于 $G$。]

#proof[展开乘积得到频率集 $H_(12)$；间隙条件保证 $(h_1, h_2) |-> h_1 + q h_2$ 单射，故无频率抵消，基数与间隙的结论随之而来。]

转向平面调和映射。开圆盘上的复值调和映射可唯一写成 $f = h + overline(g)$，其中 $h, g$ 解析且 $g$ 在圆心取零。记 $partial_z f$ 与 $partial_(overline(z)) f$ 为 Wirtinger 导数，$J_f$ 为复 Jacobi 行列式。

#definition[伸长模量与保向性][称 $Lambda_f(z) = norm(partial_z f(z)) + norm(partial_(overline(z)) f(z))$ 为 $f$ 在 $z$ 处的最大方向伸长模量。称 $f$ 在 $U$ 上保向，若对每个 $z in U$ 有 $norm(partial_(overline(z)) f(z)) < norm(partial_z f(z))$。]

保向性等价于 $J_f(z) > 0$；在分解 $f = h + overline(g)$ 下等价于 $norm(g'(z)) < norm(h'(z))$。

#theorem[Lewy 定理与调和双射的光滑性][设 $f$ 在 $z_0$ 处调和，则 $f$ 在 $z_0$ 处局部单叶当且仅当 $J_f(z_0) != 0$。若调和映射把开集 $U$ 双射到开集 $V$，则 $J_f$ 在 $U$ 上处处非零，且 $f$ 与其逆都是光滑的。]

#proof[正向由反函数定理给出；反向即 Lewy 定理：$J_f$ 在一点为零时两个 Wirtinger 导数的模相等，映射沿某个方向局部退化。]

若在半径 $R$ 的圆盘上 $abs(norm(h'(0)) - norm(g'(0))) >= lambda$ 且 $norm(h''(z)) + norm(g''(z)) <= L$，则径向微积分基本定理给出弦距下界：当 $L s < lambda$ 时 $f$ 在半径 $s$ 的圆盘上单叶；当 $2 L s <= lambda$ 时更有 $(lambda / 2) norm(z_1 - z_2) <= norm(f(z_1) - f(z_2))$。

#theorem[Colonna 调和 Schwarz–Pick 不等式][设 $h, g$ 在单位圆盘上解析，且对 $norm(w) < 1$ 有 $norm(h(w) + overline(g(w))) <= C$，则对每个 $norm(z) < 1$，
$ (1 - norm(z)^2) (norm(h'(z)) + norm(g'(z))) <= 4 C / pi. $]

#proof[先对实部有界的全纯函数建立带状域的 Schwarz–Pick 不等式，再与圆盘自同构复合并取极限即得。]

同心圆盘的 Cauchy 二阶导估计与上述判据相结合，给出经典 Bloch 定理：单位圆盘上满足 $norm(f'(0)) >= 1$ 的全纯函数含有半径 $3/128$ 的单叶圆盘。Landau 定理给出精确半径：若 $f(0) = 0$、$f'(0) = 1$ 且 $norm(f(z)) < M$，则 $f$ 在半径 $r_0(M) = 1 / (M + sqrt(M^2 - 1))$ 的圆盘上单叶，其像包含半径 $M r_0(M)^2$ 的圆盘，极值函数为 $E_M(z) = M z (1 - M z) / (M - z)$。

其余方向的结果概括如下。Clunie–Sheil-Small 剪切定理把保向调和映射的单叶性与方向凸性化归为解析组合 $h + lambda g$（$norm(lambda) = 1$）的相应性质。保向调和映射的第二复膨胀系数 $omega_f = overline(partial_(overline(z)) f) / partial_z f$ 是全纯的，若 $partial_(overline(z)) f(0) = 0$，则 $norm(omega_f(z)) <= norm(z)$。Radó 覆盖定理断言开圆盘上的单叶调和映射必遗漏一个复值。以调和球面导数 $Lambda_f(z) / (1 + norm(f(z))^2)$ 的局部一致有界为判据，可得调和映射的 Montel 型选择定理与保向的 Hurwitz 定理。局部单叶调和映射的预 Schwarz 导数 $partial_z J_f / J_f$ 与 Schwarz 导数在非退化实线性后置复合下不变。稳定调和单叶映射满足系数界 $norm(a_n) + norm(b_n) <= n$ 与增长界 $norm(z) / (1 + norm(z))^2 <= norm(f(z)) <= norm(z) / (1 - norm(z))^2$。$K$-拟共形调和自映射的边界映射是双 Lipschitz 的，而 $(K, K')$-椭圆映射由 $norm(D f)^2 <= K J_f + K'$ 刻画。

== 海森堡群上的热核与热半群

设 $n >= 1$，记 $n$ 维实海森堡群为 $bold(H)_n$。在平衡辛坐标 $(x, y, tau) in bb(R)^n times bb(R)^n times bb(R)$ 中，群乘法在中心坐标 $tau$ 上带有由辛形式给出的二次项；$n >= 1$ 时群非交换，$n = 0$ 时退化为交换群。各向异性膨胀 $delta_r (x, y, tau) = (r x, r y, r^2 tau)$ 对每个 $r > 0$ 都是群自同构。Korányi–Cygan 齐次规范
$ abs(eta) = lr(((norm(x)^2 + norm(y)^2)^2 + tau^2)^(1/4)) $
满足三角不等式，并由 $d(eta, zeta) = abs(zeta^(-1) eta)$ 给出左不变度量；左平移是等距，膨胀按 $abs(r)$ 伸缩距离。群拓扑与坐标 Euclid 拓扑一致，Haar 测度即坐标 Lebesgue 测度，齐次维数为 $Q = 2n + 2$，闭球体积满足 $op("vol")(overline(B)(eta, r)) = omega_n r^(2n+2)$，其中 $omega_n$ 为单位球体积，故 Haar 测度是上 Ahlfors $Q$-正则的。

记 $X_j, Y_j$ 为左不变水平向量场，$partial_tau$ 为中心方向导数。次拉普拉斯算子为 $Delta_(bold(H)) f = sum_(j=1)^n lr((X_j^2 f + Y_j^2 f))$。对二阶连续可微函数有交换关系 $lr([X_j, Y_k]) f = 4 delta_(j k) partial_tau f$；在坐标下它是水平 Laplace 项 $sum_j (partial_(x_j)^2 + partial_(y_j)^2)$、项 $4(norm(x)^2 + norm(y)^2) partial_tau^2$ 与一阶交叉项之和。算子按二阶齐次：$Delta_(bold(H))(f compose delta_r) = r^2 (Delta_(bold(H)) f) compose delta_r$，并在局部极小点处取值非负。

#definition[Gaveau–Hulanicki 热核][设 $t > 0$，$eta = (x, y, tau)$。令
  $ h_t(eta) = frac(1, 2 (4 pi t)^(n+1)) op("Re") integral_(-infinity)^(infinity) exp(frac(i s tau, 4 t)) lr((frac(s, sinh s)))^n exp(- frac(s cosh s, sinh s) frac(norm(x)^2 + norm(y)^2, 4 t)) dif s $，
  其中两个双曲因子在 $s = 0$ 处按连续延拓取 $1$；$t <= 0$ 时令 $h_t = 0$。
]

这是 $2n$ 维 Mehler 核的中心 Fourier 积分。双曲因子在无穷远处指数衰减，其各阶多项式矩可积，故可在积分号下任意次求导。

#theorem[热核的基本性质][对 $n >= 1$ 与 $t > 0$，$(t, eta) mapsto h_t(eta)$ 在 $(0, infinity) times bold(H)_n$ 上联合光滑，
  $ partial_t h_t = Delta_(bold(H)) h_t $，$ integral_(bold(H)_n) h_t(eta) dif eta = 1 $，$h_t >= 0$，且
  $ integral_(bold(H)_n) h_s(zeta) h_t(zeta^(-1) eta) dif zeta = h_(s+t)(eta) $。
  此外存在常数 $0 < c <= C$，使
  $ c t^(-(n+1)) exp(- frac(C abs(eta)^2, t)) <= h_t(eta) <= C t^(-(n+1)) exp(- frac(c abs(eta)^2, t)) $，
  特别地 $h_t$ 在 $(0, infinity) times bold(H)_n$ 上处处严格为正。
]

#proof[上界由中心 Fourier 积分的衰减估计得到，并给出以 $Q = 2n + 2$ 为齐次维数的高斯核上界。下界则先把任意群元素写成 $5m$ 个 Korányi 规范均不超过 $abs(eta) / m$ 的水平交换子词的乘积，再利用非负性与半群卷积沿球链反复迭代，取 $m$ 与 $abs(eta)^2 / t$ 同阶即可。热方程与单位质量来自积分号下求导以及 Mehler 核的归一化。]

同一论证还给出抛物极小值原理：在 $(0, T] times bold(H)_n$ 上解热方程、在 $[0, T] times bold(H)_n$ 上连续且初值非负的函数，在全空间上保持非负。上述高斯估计可抽象为如下命题。设 $(X, d, mu)$ 是上 Ahlfors $Q$-正则的度量测度空间，$K$ 是满足高斯上界且 $L^1$ 质量有界的可测核。则当 $kappa > Q$ 时
$ integral_X K(t, x, y) (1 + d(x_0, y)^2)^(-kappa / 2) dif mu(y) <= C (1 + t + d(x_0, x)^2)^(-Q / 2) $；
$kappa = Q$ 时右端多出一个对数因子，$0 < kappa < Q$ 时改用齐次权 $d(x_0, y)^(-kappa)$ 并得到 $C (t + d(x_0, x)^2)^(-kappa / 2)$。三种情形都来自对二进环壳的逐层积分。

#proposition[Korányi 极坐标与球体积][去掉单位元后有同胚 $bold(H)_n without \{1\} tilde.eq bold(S)_n times (0, infinity)$，$eta mapsto (delta_(abs(eta)^(-1)) eta, abs(eta))$，它把 Haar 测度变为乘积测度 $sigma_n times r^(2n+1) dif r$。单位球面测度的总质量为 $(2n+2) omega_n$，而 $n >= 1$ 时
  $ omega_n = frac(pi^(n + 1/2) Gamma(n / 2), (n+1) Gamma(n) Gamma((n+1) / 2)) $。
]

极坐标分解给出混合径向–角向空间 $L^p_r L_theta^(bar(p))(bold(H)_n)$：先对球面方向取 $L^(bar(p))(sigma_n)$ 范数，再对半径按测度 $r^(2n+1) dif r$ 取 $L^p$ 范数。当 $p, bar(p) >= 1$ 时它是线性空间，范数在膨胀下按 $Q$ 齐次伸缩，球面平均是压缩算子，由此得到各向异性 Hölder 配对不等式与局部球可积性。对 $0 < p < infinity$ 与 $0 < bar(p)_1 < bar(p)_2 < infinity$，$n >= 1$ 时 $L^p_r L_theta^(bar(p)_2)$ 真包含于 $L^p_r L_theta^(bar(p)_1)$；$n = 0$ 时球面测度是原子的，任意两个非零角向指数给出同一空间。

#theorem[热半群的有界性][对 $f in L^p(bold(H)_n)$，$1 <= p <= infinity$，右卷积算子
  $ e^(t Delta_(bold(H))) f (eta) = integral_(bold(H)_n) f(eta zeta^(-1)) h_t(zeta) dif zeta $
  保持 $L^p$ 且为压缩，并满足半群律、保序性与保常数性。若 $1 <= p <= q <= infinity$，则存在常数 $C$ 与 $alpha > 0$，使 $norm(e^(t Delta_(bold(H))) f)_q <= C t^(-alpha) norm(f)_p$。当 $p < infinity$ 时轨道在 $L^p$ 中强连续；$t > 0$ 时 $e^(t Delta_(bold(H))) f$ 属于 $C_0(bold(H)_n)$，并在 $C_0$ 上关于 $t$ 强连续。
]

#proof[非负性与单位 $L^1$ 质量给出 $L^p$ 压缩与半群律；$L^p$–$L^q$ 估计由高斯上界与 Hölder 不等式得到；强连续性先用紧支撑逼近，再利用 $C_0$ 上的一致消失性与单位时刻热核的 Schwartz 速降。]

非线性方程的适定性可归结为带权空间中的压缩映射原理。

#lemma[带权闭球上的压缩映射][设 $w$ 处处严格为正，$E$ 为满足 $sup_x w(x) abs(f(x)) < infinity$ 的可测函数所成的带权空间。设 $Phi : E -> E$ 满足
  $ norm(Phi u) <= A + B norm(u)^p $，$ norm(Phi u - Phi v) <= p B norm(u - v) lr((norm(u)^(p-1) + norm(v)^(p-1)))$，$p > 1$。
  则当 $A + B R^p <= R$ 且 $p B (2R)^(p-1) < 1$ 时，$Phi$ 在半径 $R$ 的闭球上恰有一个不动点。
]

#proof[两条不等式由 $x mapsto x^p$ 在非负半轴上的中值估计给出，于是闭球被映入自身且 $Phi$ 在其上为压缩。]

据此，超临界情形中当小数据参数 $epsilon$ 充分小时可取与 $epsilon$ 无关的半径；次临界情形中，当 $theta in [0, 1)$ 时局部解的寿命为 $T <= C epsilon^(-(p-1) / (1-theta))$；临界情形中寿命为 $T <= C exp(C epsilon^(-(p-1)))$。同一框架还给出无需可测性的 Volterra 唯一性：若 $delta$ 在每个 $[0, T)$ 上有界，且对 $delta$ 在 $(0, t)$ 上的每个连续控制函数 $g$ 都有 $delta(t) <= K integral_0^t g(s) dif s$，则 $delta$ 在 $[0, T)$ 上恒为零。

== Herz 空间与高阶椭圆算子的 L^p 正则性

设 $E$ 为有限维实赋范空间，$A$ 为其上的线性自同构且 $abs(op("det") A) > 1$。取一个吸收、开、有界、对称且凸的集合 $B_0$，对每个整数 $k$ 令 $B_k = A^k (B_0)$，$R_k = B_k without B_(k-1)$。球族关于 $k$ 单调嵌套，其并为整个空间而交为 $lr(\{0\})$，壳的并为 $E without lr(\{0\})$；存在整数 $m$ 使 $B_k + B_k subset B_(k+m)$，且 Haar 测度满足 $mu(B_k) = abs(op("det") A)^k mu(B_0)$。对角膨胀 $A = op("diag")(lambda_1, dots, lambda_d)$（$abs(lambda_i) > 1$）是这类结构的典型例子，其行列式底数为 $product_i abs(lambda_i)$。

#definition[阶梯齐次拟范数][对 $x != 0$，令 $j(x)$ 为使 $x in R_(j(x)+1)$ 成立的唯一整数，并令 $rho_A (x) = abs(op("det") A)^(j(x))$；规定 $rho_A (0) = 0$。]

#lemma[拟范数的齐次性与拟三角不等式][记 $b = abs(op("det") A)$。则 $rho_A (A x) = b rho_A (x)$，且 $rho_A (x + y) <= b^m (rho_A (x) + rho_A (y))$；当 $x$ 与 $y$ 的尺度充分分离时，成立相应的反向拟三角下界。]

#proof[球族的嵌套性与倍增步长给出 $j(A x) = j(x) + 1$ 以及 $j(x + y) <= max(j(x), j(y)) + m$，两个方向的估计随即由壳的定义得到。]

在伪度量测度空间 $(E, mu)$ 上，以原点为中心的二进球 $B_k = B(0, 2^k)$ 与壳 $R_k$ 给出空间的尺度分解。

#definition[二进 Herz 拟范数][设 $alpha in bb(R)$，$p, q in lr([0, infinity])$。齐次 Herz 拟范数定义为
$ norm(f)_(dot("K")_p^(alpha, q)) = lr(( sum_(k in bb(Z)) 2^(k alpha q) norm(f)_(L^p (R_k))^q ))^(1/q) $
其中 $norm(f)_(L^p (R_k))$ 为 $f$ 限制在 $R_k$ 上的 $L^p$ 范数；$q = infinity$ 时改为对 $k$ 取上确界，$q = 0$ 时取 $0$。非齐次 Herz 拟范数以 $f$ 在 $B_0$ 上的 $L^p$ 范数加上对 $k >= 1$ 的同类加权序列范数。]

#theorem[Herz 空间的完备性与嵌入][设 $1 <= p, q <= infinity$，值域完备。齐次 Herz 空间在拟范数下完备：每个快速 Cauchy 列收敛于空间中的元素。指数与权重的单调性给出 $norm(f)_(q_2) <= norm(f)_(q_1)$（$q_1 <= q_2$）与 $norm(f)_(alpha_2) <= norm(f)_(alpha_1)$（$alpha_2 <= alpha_1$）。当 $alpha = 0$、$p = q$ 时非齐次 Herz 拟范数与 $L^p$ 范数重合；对 $alpha > 0$ 有 $K_p^(alpha, q) = dot("K")_p^(alpha, q) inter L^p$，并有幂权 $L^p$ 范数的上下界。]

这些空间的元素要求几乎处处强可测且拟范数有限；当 $p, q >= 1$ 时它们构成模，其上成立拟三角不等式与 Minkowski 不等式。同一框架还包含加权 Wiener 融合空间：对权 $w, v$、指数 $p, q$ 与尺度 $t$，先取以 $x$ 为中心、半径 $t$ 的球上的加权局部 $L^p$ 平均，再关于测度 $v dif mu$ 取 $L^q$ 范数。在球测度为常数的伪度量测度空间上，对共轭指数有加权 Hölder 不等式，而球示性函数的融合拟范数由其外侧扩大球上的 $L^q(v dif mu)$ 范数控制。

现在转向高阶椭圆方程。设 $Omega subset bb(R)^N$ 为开集，$mu$ 为 Haar 测度，$1 <= p <= infinity$。多重指标的坐标偏导数满足经典的 Leibniz 法则，并在试验函数上给出分部积分公式。实 Sobolev 空间 $W^(k, p)(Omega, mu)$ 经 Taylor 范数复化得到复 Sobolev 空间，其元素可典范地嵌入 $L^p$，并配有降阶投影与区域限制映射。零迹子空间 $W_0^(k, p)$ 由实部与虚部均落在实零边值子空间中的元素组成；高阶零 Dirichlet 迹要求降阶投影落在相应的零迹子空间中。局部类 $L^p_"loc"$、$W^(k, p)_"loc"$、$C^(k, gamma)_"loc"$ 要求在每个紧含于 $Omega$ 的开集上成立。多重指标弱导数 $D^alpha : W^(k, p) -> L^p$ 连续，并与光滑截断函数满足弱 Leibniz 公式。在有限测度开集上有 $W^(k, p) arrow.r.hook W^(k, q)$（$1 <= q <= p$）；球上的高阶 Gagliardo–Nirenberg–Sobolev 嵌入给出 $W^(k, p)(B) arrow.r.hook L^q(B)$，其中 $k p < N$ 且 $q <= N p / (N - k p)$；若 $N / (1 - gamma) < p$，则 $W^(k+1, p)_"loc" subset C^(k, gamma)_"loc"$。

#definition[高阶强椭圆算子][设 $a_alpha in L^infinity(Omega; bb(C))$，定义
$ L u = (-1)^m sum_(abs(alpha) <= 2 m) a_alpha D^alpha u : W^(2 m, p)(Omega; bb(C)) -> L^p(Omega; bb(C)) $
其主象征为 $P_(2 m)(x, xi) = sum_(abs(alpha) = 2 m) a_alpha (x) xi^alpha$。若存在 $lambda > 0$，使对一切 $x in Omega$ 与 $xi in bb(R)^N$ 有 $op("Re") P_(2 m)(x, xi) >= lambda norm(xi)^(2 m)$，则称 $L$ 在 $Omega$ 上一致强椭圆。]

#theorem[L^p Dirichlet 预解式与内部正则性][设 $N >= 1$，$m >= 1$，$1 < p < infinity$，$B = B(x_0, r) subset bb(R)^N$。若 $L$ 的系数属于 $L^infinity(B)$ 且 $L$ 在 $B$ 上一致强椭圆，则存在 $zeta_0 > 0$，使对一切 $zeta >= zeta_0$，算子 $L + zeta I$ 给出 $W^(2 m, p)(B) inter W_0^(m, p)(B)$ 与 $L^p(B)$ 之间的拓扑线性同构，并有先验估计 $norm(u)_(W^(2 m, p)(B)) <= C (norm(L u)_(L^p(B)) + norm(u)_(L^p(B)))$。另一方面，设 $G$ 为有界开集，$1 < p, q < infinity$；若 $u in L^q_"loc"(G)$ 在分布意义下满足 $L^* u = f in L^p_"loc"(G)$，则 $u in W^(2 m, p)_"loc"(G)$；等指数情形下 $u, f in L^r_"loc"(G)$ 蕴含 $u in W^(2 m, r)_"loc"(G)$。]

#proof[在光滑截断函数 $eta$ 下，$L(eta u) = eta L u$ 加上 $u$ 的低阶导数项；把系数在一点冻结并用小振荡扰动（Neumann 级数）即可把局部模型化为常系数情形。单位球上的内部坐标图与边界坐标图分别给出局部参数构造，再用有限的光滑单位分解把它们拼接成整体预解式。内部正则性由弱 Leibniz 分部积分、系数冻结与 Sobolev 空间的一阶提升逐步归纳得到。]

上述构造的常系数模型位于上半空间：符号多项式 $tau mapsto P_(2 m)(eta, tau) + mu^(2 m)$ 的根在闭单位半球上一致有界且远离实轴，因而上半平面恰有 $m$ 个根；由 Newton 恒等式与围道积分得到的首一谱因子在该半球的一个邻域上系数光滑，并与对偶多项式满足围道双正交关系。相应的 Poisson 核符号由围绕上半平面根的围道积分定义，满足常系数椭圆常微分方程、在 $t = 0$ 处取 Kronecker 边界值，并随 $t -> infinity$ 指数衰减。由它构造的 Poisson 边界校正子 $K_mu v$ 消去 $v$ 的低阶边界迹，而 Hardy–Hilbert 积分不等式与 Mihlin–Hörmander 乘子定理给出与 $mu$ 无关的估计 $mu^(2 m - abs(alpha)) norm(D^alpha K_mu v)_(L^p) <= C norm(v)_(W^(2 m, p))$，从而得到半空间 Dirichlet 预解式。

作为特例，取 $m = 1$ 且 $L = -Delta$，其主象征为 $norm(xi)^2$，椭圆常数为 $1$；在任意开集 $U$ 上有 $zeta norm(u)_(L^2(U)) <= norm((-Delta + zeta) u)_(L^2(U))$，且当 $zeta > 0$ 时 $-Delta + zeta$ 在 Dirichlet 区域上单射。强椭圆性条件不可减弱：在二维单位圆盘上取退化的 $L = -partial_(x_0)^2$，相应的内部正则性结论失效。

== Hölder 空间与 Hölder 正则性

设 $X$ 为度量空间，$Y$ 为实赋范空间。对 $0 <= alpha <= 1$，记 $C_b^(0,alpha)(X, Y)$ 为 $X$ 上取值于 $Y$ 的有界 $alpha$-Hölder 连续映射全体。

#definition[有界 Hölder 空间][
$C_b^(0,alpha)(X, Y)$ 中的元素 $f$ 满足 $norm(f(x) - f(y)) <= lr([f])_alpha d(x, y)^alpha$，其范数取为 $norm(f)_infinity + lr([f])_alpha$。
]

这类空间对双 Lipschitz 复合、值域上的连续线性映射以及二元乘积具有函子性：度量空间之间的双 Lipschitz 等价诱导连续线性等价，等距则诱导线性等距；值域的线性等距同样诱导线性等距；到乘积空间 $Y_1 times Y_2$ 的逐点配对与坐标投影互为逆。零阶 jet 空间与 $C_b^(0,alpha)$ 线性等距，一阶与二阶 jet 空间分别与极大范数型的 $C^(1,alpha)$、$C^(2,alpha)$ 线性等价。指数降低 $beta <= alpha$ 给出连续线性嵌入 $C_b^(0,alpha)(X, Y) -> C_b^(0,beta)(X, Y)$，当 $beta < alpha$ 时其像落入小 Hölder 子空间 $h^(0,beta)$，该子空间闭且在非平凡赋范空间上为真子空间。闭区间 $[a, b]$ 上的 $C^(k,kappa)([a, b]; F)$，在 $kappa > 0$ 且 $F$ 完备固有时有界集于 $C^k([a, b]; F)$ 中相对紧，而 $kappa = 0$ 时单位球的像不紧。

#definition[各向异性 Hölder–Nikol'skii 类][
设 $bold(beta) = (beta_1, dots, beta_m) in (0, infinity)^m$，$L > 0$。称 $g : bb(R)^m -> bb(R)$ 属于 $bb(H)_m(bold(beta), L)$，若沿每个坐标方向 $e_k$ 的纯偏导数 $D_k^l g$ 对 $l < beta_k$ 存在，且余下的分数阶差商满足 $abs(D_k^(floor(beta_k)) g(z + t e_k) - D_k^(floor(beta_k)) g(z)) <= L abs(t)^(beta_k - floor(beta_k))$，其中 $floor(beta_k)$ 为严格小于 $beta_k$ 的最大整数。
]

各向异性类对坐标置换封闭，并在各向异性伸缩与平移下保持；由光滑紧支函数的张量积可在 $bb(H)_m(bold(beta), 1)$ 中构造非平凡元素。当 $0 < beta <= 1$ 时，$bb(H)_m(beta, L)$ 中函数满足 $abs(g(z + u) - g(z)) <= m^(1 - beta/2) L norm(u)^beta$，故与正交矩阵复合只把常数放大为 $m^(1 - beta/2) L$。函数 $g(x_0, x_1) = min(abs(x_0)^(1/2), 1) sin(x_1)$ 属于 $bb(H)_2((1/2, 2), 2)$，却不属于任何各向同性类 $bb(H)_2(2, L)$，说明两种光滑性互不包含。

#theorem[Krylov 梯度插值不等式][
设 $E$ 为实赋范空间，$u : E -> bb(R)$ 为处处非负的 $C^2$ 函数，且二阶导数满足 $norm(D^2 u(y)) <= M$。则对每个 $x in E$ 有 $norm(D u(x))^2 <= 2 u(x) M$，从而 $sqrt(u)$ 是常数为 $sqrt(M/2)$ 的 Lipschitz 映射。
]

#proof[
把 $u$ 限制在过 $x$ 的直线上，对辅助函数 $t |-> u(x + t v) - t norm(D u(x)) + (M/2) t^2$ 使用极值原理即得梯度估计；再对两点连线上的差值应用同一估计便得平方根的 Lipschitz 界。常数由 $u(t) = t^2$ 取到，故不可改进。
]

借助集合振荡 $omega(f, J) = op("diam") f(J)$ 与去心局部振荡，可定义逐点局部 Hölder 指数 $alpha_f(x) = liminf_(eta -> 0) log omega_eta(f, x) slash log eta$；该指数在区间上处处等于 $gamma in [0, 1]$ 时称 $f$ 为单分形函数。强一致振荡，即每个二进子区间上的平均振荡与尺度呈双侧幂律，蕴含 $beta$-Hölder 连续性；常值函数、非常值仿射函数与根式奇性 $x |-> (x - a)^alpha$ 分别给出指数为 $infinity$、$1$ 与 $alpha$ 的基准例子，Lipschitz 函数则不可能强一致振荡。

#theorem[精确 Hölder 函数与处处不可微性][
若 $0 < alpha < 1$，则存在有界、偶且以 $2$ 为周期的函数 $f : bb(R) -> bb(R)$，它整体上恰为 $C^(0,alpha)$：存在 $C > 0$ 使 $abs(f(x) - f(y)) <= C abs(x - y)^alpha$，而对每个 $y$ 与每个 $beta > alpha$，差商 $abs(f(x) - f(y)) slash abs(x - y)^beta$ 在 $x -> y$ 时的上极限为 $+infinity$。此外，当 $0 < 1/b < a < 1$ 时，非齐次 Weierstrass 级数在每个紧区间上是指数 $-log a slash log b$ 的强一致振荡函数，因而处处不可微。
]

前者由锯齿函数 $phi(x) = d(x, 2 bb(Z))$ 的疏项级数 $sum_(k >= 0) b^(-k alpha) phi(b^k x)$ 给出：该级数一致收敛，在二进步长上满足与 $b^(-alpha m)$ 同阶的下界，故 $beta$-差商无界。Weierstrass 级数的双侧振荡界则由光滑四次核与振荡余弦积分的衰减估计逐尺度提取得到，常数只依赖于 $(a, b)$ 而与相位序列无关。

周期情形中，$T$-周期有界 Hölder 映射构成 $C_b^(0,beta)(bb(R), E)$ 的闭子空间 $C_T^(0,beta)$，并有同时要求函数与导数属于该空间的 $C_T^(1,beta)$；相位平移、逐点双线性配对、复化以及到圆周 $bb(R) slash T bb(Z)$ 的下降都是连续线性算子。对 $2 pi$-周期函数，Bochner Fourier 系数是连续线性泛函，满足相位平移等变性与指数模式的正交性，Fourier 系数全为零则函数为零，导数的系数则满足分部积分公式。

#theorem[Privalov 定理][
设 $0 < beta < 1$。周期 Hilbert 变换 $H u(theta) = frac(1, 2 pi) integral_(-pi)^pi (u(theta - t) - u(theta)) cot(t slash 2) dif t$ 给出有界线性算子 $C_(2 pi)^(0,beta) -> C_(2 pi)^(0,beta)$，其 Fourier 乘子为 $-op("sgn")(k) i$，并满足 $H(H u) = -(u - overline(u))$，其中 $overline(u)$ 为 $u$ 的平均值；特别地在零均值函数上 $H^2 = -1$。
]

设 $U subset E$ 为开集，$alpha <= 1$。$C^(1,alpha)(overline(U); F)$ 是闭包上取值场与梯度场这两个 Hölder 场之积的闭子空间，带有取值与梯度投影、逐点求值、常数嵌入、对开子集的收缩以及逐点双线性复合等连续线性算子；其中在 $U$ 内部调和的函数又构成闭子空间。在 $bb(R)^n$ 的有界 $C^(1,alpha)$ 域 $Omega$ 上，$C^(1,alpha)(partial Omega)$ 由值与切向梯度场刻画，切向梯度与外法向正交，而外法向本身在 $partial Omega$ 上是 $alpha$-Hölder 的。

#proposition[迹、法向导数与区域变换][
对有界 $C^(1,alpha)$ 域 $Omega$，迹算子 $C^(1,alpha)(overline(Omega)) -> C^(1,alpha)(partial Omega)$ 与外法向导数 $nu_Omega dot nabla u$ 都是连续线性的；边界积分给出连续线性泛函，其核是闭子空间 $C_0^(1,alpha)(partial Omega)$。正伸缩 $r Omega$（$r > 0$）与上述各空间之间诱导连续线性等价，并与迹算子交换；当 $overline(Omega_i) subset Omega_o$ 时，穿孔区域 $Omega_o without overline(Omega_i)$ 的边界空间连续线性等价于两个边界空间的乘积。
]

== Hölder 延拓域、空间填充曲线与平面双 Lipschitz 延拓

设 $X$ 为度量空间，距离记为 $d$。给定 $alpha in bb(R)$、$f : X -> bb(R)$ 与 $s subset X$，全局 $alpha$-Hölder 半范数是差商的上确界 $norm(f)_(alpha, s) = op("sup")_(x, y in s, x != y) abs(f(x) - f(y)) / d(x, y)^alpha$；差商有界时称 $f$ 在 $s$ 上全局 $alpha$-Hölder。局部半范数 $norm(f)_(upright("loc"), alpha, D)$ 只对满足 $d(x, y) < d(x, partial D) / 2$ 的点对取上确界。全局条件蕴含局部条件，且局部半范数不超过全局半范数；它又等价于存在常数 $C >= 0$，使 $abs(f(x) - f(y)) <= C d(x, y)^alpha$ 对一切点对成立。连续的有界变差曲线的弧长参数化 $tilde(gamma) : lr([0, L]) -> X$ 是 $1$-Lipschitz 的，两端是曲线的起止点，值域落在曲线的迹内。借此可定义密度沿曲线的积分 $integral_gamma rho dif s = integral_0^L rho(tilde(gamma)(s)) dif s$；它对曲线拼接可加，对时间反转不变。对连续正权 $w$，以该积分对连接曲线的下确界定义加权距离 $d_w(x, y)$，则当 $op("Lip") f <= C w$ 时有 $abs(f(x) - f(y)) <= C d_w(x, y)$；在赋范空间上，局部 Lipschitz 常数恰为 Fréchet 导数的算子范数。

#definition[$"Lip"_alpha$-延拓域][
设 $D subset X$ 开、连通且边界非空。若存在 $M > 0$，使每个在 $D$ 上局部 $alpha$-Hölder 的实值函数都在 $D$ 上全局 $alpha$-Hölder，且 $norm(f)_(alpha, D) <= M norm(f)_(upright("loc"), alpha, D)$，则称 $D$ 为 $"Lip"_alpha$-延拓域。若对任意 $x, y in D$ 存在包含于 $D$ 的可求长曲线 $gamma$ 连接二者，且以 $z mapsto d(z, partial D)$ 的幂为密度的弧长积分不超过 $C_D d(x, y)^alpha$，则称 $D$ 满足常数 $C_D$ 的 Gehring–Martio 曲线条件。
]

#theorem[Gehring–Martio 准则][
设 $E$ 为实赋范空间，$D subset E$ 开、连通且边界非空，$0 < alpha < 1$。则 $D$ 是 $"Lip"_alpha$-延拓域，当且仅当 $D$ 满足某个常数 $C_D >= 0$ 的 Gehring–Martio 曲线条件。
]
#proof[
从局部到整体时，把函数的差商沿连接两点的曲线分解为局部差商之和，再用边界距离控制曲线的弧长；反向则对局部 Hölder 函数逐点选取连接曲线，并用弧长参数化估计积分。赋范空间中开连通集内任意两点可由有界变差连续曲线连接，故两种条件都有意义。
]

作为推论，若 $E$ 有限维且 $D$ 满足上述曲线条件，则导数范数被 $C d(z, partial D)^(alpha - 1)$ 控制的函数在 $D$ 上全局 $alpha$-Hölder，其半范数由 $C$ 与 $C_D$ 控制；在 $"Lip"_alpha$-延拓域上结论同样成立。实直线上的正例是开半直线 $(0, infinity)$，它以常数 $1/alpha$ 满足曲线条件，因而是 $"Lip"_alpha$-延拓域。反例是不连通开集 $(0, 1) union (2, 3)$：在其上局部恒为零的指标函数 $bold(1)_((2, 3))$ 局部半范数为零而全局半范数为正，故该集合对任何指数都不是延拓域。

#lemma[Pasch–Hausdorff 包络][
设 $S subset X$ 非空，$f : X -> bb(R)$，$L >= 0$。下包络 $f_(L, S, 1)(x) = op("inf")_(y in S) (f(y) + L d(x, y))$ 是 $L$-Lipschitz 的，并且是 $f$ 的所有 $L$-Lipschitz 小函数中逐点最大的；与上包络取平均得到的 $f_(L, S)$ 是 $f$ 在 $S$ 上的一致最佳 $L$-Lipschitz 逼近，误差满足 $norm(f_(L, S) - f)_S = norm(f_(L, S, 2) - f_(L, S, 1))_S / 2$。
]

在实直线上，若 $S subset bb(R)$ 且 $f$ 单调有界，则包络可化为单侧变换 $g_(L, S, 1)(x) = op("inf")_(y in S, y <= x) (f(y) - L y)$，并有 $f_(L, S, 1)(x) = g_(L, S, 1)(x) + L x$，上下包络之差等于 $op("sup")_(y, z in S, y <= z) (f(z) - f(y) - L (z - y))$。一致范数与 Lipschitz 半范数对逐点取下确界封闭。

Hilbert 曲线的构造从二进制反射 Gray 码开始：$g(k)$ 由 $k$ 与 $floor(k / 2)$ 按位异或得到，其逆为前缀异或，相邻码字的 Hamming 距离恒为 $1$。对每个子立方体取入点 $e(q)$、出点 $f(q)$ 与内部走向 $delta(q)$，再用坐标的循环置换与二进位平移给出保持 Hamming 距离的子立方体标架。所得离散曲线把 $2^(d n)$ 个指标依次映到边长为 $2^n$ 的格点立方体，相邻像的 $ell^1$ 距离为 $1$；当 $m <= n$ 时，$m$ 级的每个二进子立方体恰是一段连续指标块的像。

#theorem[连续 Hilbert 曲线][
设 $s_(d, n)$ 是第 $n$ 级二进近似，它把参数映到相应子立方体的中心。则 $s_(d, n)$ 在 $bb(R)$ 上一致收敛到连续曲线 $s_d : bb(R) -> bb(R)^d$；$s_d$ 把 $lr([0, 1])$ 映满 $lr([0, 1])^d$，并把每个长度为 $2^(- d n)$ 的参数区间映满对应的闭二进子立方体。它在 $lr([0, 1])$ 上是 $1/d$-Hölder 的；$d = 1$ 时它是恒等映射，$d >= 2$ 时它在 $lr([0, 1])$ 上处处不可微。
]
#proof[
嵌套的二进子立方体给出逐级的直径估计，由此得到一致 Cauchy 性；Hölder 估计来自相邻子立方体的格点距离与参数区间长度之比。满射性则由离散曲线是双射及子立方体嵌套得到。
]

指数 $1/d$ 是最优的：当 $alpha > 1/d$ 时，不存在从 $lr([0, 1])$ 映满 $lr([0, 1])^d$ 的 $alpha$-Hölder 映射。

#theorem[平面上的双 Lipschitz 延拓][
设 $L >= 1$。单位圆周上对称 $L$-双 Lipschitz 的映射 $f : bb(R)^2 -> bb(R)^2$ 可延拓为闭单位圆盘上的对称 $L$-双 Lipschitz 映射；实直线上的对称 $L$-双 Lipschitz 映射可延拓为整个平面上的双 Lipschitz 映射。又存在普适常数 $C > 0$，使单位圆周上单射且 $L$-Lipschitz 的映射可延拓为闭单位圆盘上单射且 $C L$-Lipschitz 的映射。
]

证明的基例是等距延拓、各向异性线性映射以及竖直剪切 $(x_0, x_1) mapsto (x_0, x_1 + g(x_0))$，后者在 $g$ 为 $K$-Lipschitz 时给出双 Lipschitz 双射；一般情形借助圆盘上连续单射映射的 Jordan 域同胚与半平面反射得到。经平移与缩放可得任意圆周的情形，正方形边界与四边形的相应延拓、以及把平面双 Lipschitz 曲线拉直并保持其两侧连通分支的结论也随之推出。

#example[假设的必要性][
在单位圆周与原点的并集上，把原点映到 $(2, 0)$ 而其余点不动的映射保持距离关系，却不能延拓为闭单位圆盘上的双 Lipschitz 映射。常值零映射在单位圆周上是 $1$-Lipschitz 的，却不存在单射的 Lipschitz 延拓；因此普适延拓常数必须满足 $C >= 1$，而圆周上单射的 $L$-Lipschitz 映射必有 $L > 0$。
]

== 齐次群与双曲调和函数

本节分两部分：实内积空间单位球上的 Möbius 变换与双曲 Laplace 算子，以及齐次群上的伸缩结构、拟范数与卷积。

#definition[单位球的 Möbius 对合][
设 $E$ 为实内积空间，$B$ 为开单位球。对 $a, x in E$ 令
$ [a, x]^2 = 1 - 2 lr(chevron.l a, x chevron.r) + norm(a)^2 norm(x)^2 . $
当 $a in B$ 时，映射
$ phi_a(x) = [a, x]^{-2} lr((1 - 2 lr(chevron.l a, x chevron.r) + norm(x)^2) a - (1 - norm(a)^2) x) $
称为单位球的 Ahlfors–Stoll 变换。
]

平方括号关于 $a, x$ 对称，并可写成平方和 $[a, x]^2 = (1 - norm(a)^2)(1 - norm(x)^2) + norm(x - a)^2$；因此当 $a in B$、$x$ 属于闭单位球时它严格为正。

#lemma[Möbius 变换的基本性质][
设 $a in B$，$x, y$ 属于闭单位球。则 $phi_a$ 是对合，且
$ norm(phi_a(x) - phi_a(y))^2 = frac((1 - norm(a)^2)^2 norm(x - y)^2, [a, x]^2 [a, y]^2) , quad 1 - norm(phi_a(x))^2 = frac((1 - norm(a)^2)(1 - norm(x)^2), [a, x]^2) . $
进一步，$phi_a$ 的导数把内积按 $lr((frac(1 - norm(a)^2, [a, x]^2)))^2$ 伸缩，故 $phi_a$ 保角，并把 $B$ 与单位球面分别映为自身。两个这样的变换之积等于一个变换与一个线性等距的复合。
]

#proof[前两个等式由定义直接展开得到；对合性与保角性由它们推出，复合律则由保角性与球面的对称性得到。]

#theorem[双曲 Laplace 算子及其不变性][
设 $E$ 为 $n$ 维实内积空间，$F$ 为实赋范空间，$u : E -> F$ 在 $x$ 处二阶连续可微。定义
$ Delta_h u(x) = (1 - norm(x)^2)^2 Delta u(x) + 2 (n - 2)(1 - norm(x)^2) D u(x)(x) . $
若 $u$ 在 $B$ 上二阶连续可微且处处满足 $Delta_h u = 0$，则称 $u$ 在 $B$ 上双曲调和。对 $a, x in B$ 有
$ Delta_h u(a) = Delta(u compose phi_a)(0) , $
并且把 $u$ 换成 $x arrow.r.bar u(phi_a(x))$ 之后，$Delta_h$ 在 $x$ 处的值等于 $Delta_h u(phi_a(x))$。因此双曲调和性在 Möbius 变换与线性等距下保持。当 $n = 2$ 时一阶项消失，双曲调和与经典调和重合。
]

#proof[在原点处展开二阶导数，利用 $phi_a$ 在原点的导数为 $-(1 - norm(a)^2)$ 的倍数以及保角伸缩公式，即得原点的等式；一般情形再复合一个变换化归到原点。]

#definition[双曲 Poisson 核与 Poisson 积分][
在 $n$ 维欧氏空间中，对 $x in B$ 与单位球面 $S$ 上的点 $zeta$ 令
$ P_h(x, zeta) = lr((frac(1 - norm(x)^2, norm(x - zeta)^2)))^(n-1) . $
对球面上关于归一化球面测度 $sigma$ 可积的函数 $f$，定义
$ P_h[f](x) = integral_S P_h(x, zeta) f(zeta) dif sigma(zeta) . $
]

#theorem[Poisson 表示与 Dirichlet 问题][
设 $n >= 2$。对每个 $zeta in S$，函数 $x arrow.r.bar P_h(x, zeta)$ 在 $B$ 上双曲调和，核的总质量为一，且对 $a, x in B$ 成立
$ P_h(phi_a(x), phi_a(zeta)) P_h(a, zeta) = P_h(x, zeta) . $
对连续的 $f$，$P_h[f]$ 在闭球上连续、在 $B$ 上双曲调和并以 $f$ 为边值；反之，闭球上连续且在 $B$ 上双曲调和的函数必为其自身边值的 Poisson 积分。
]

#proof[调和性由核的 Möbius 变换公式与 $Delta_h$ 的 Möbius 不变性推出；边值收敛来自核的质量归一化以及球面测度在边界变换下的 Radon–Nikodym 公式，唯一性则是同心子球上弱极值原理的推论。]

#proposition[梯度估计][
若 $abs(f) <= M$ 几乎处处，则对每个 $x in B$ 有
$ norm(nabla P_h[f](x)) <= frac(2 (n - 1) M, 1 - norm(x)^2) . $
]

#proof[把 $P_h[f]$ 拉回到原点并使用原点处的梯度公式 $nabla P_h[f](0) = 2 (n - 1) integral_S f(zeta) zeta dif sigma(zeta)$，再对边界函数取 $L^infinity$ 界。]

#definition[齐次群与齐次拟范数][
设 $G$ 为局部紧拓扑群，并经坐标同胚与 $bb(R)^n$ 认同。若存在正权 $d_1, dots, d_n$，使伸缩 $delta_r(x)_i = r^(d_i) x_i$（$r > 0$）为群自同构，则称 $G$ 为齐次群，数 $Q = sum_(i=1)^n d_i$ 称为齐次维数。连续函数 $N : G -> [0, infinity)$ 若满足 $N(x^{-1}) = N(x)$、$N(delta_r x) = r N(x)$ 且仅在单位元处取零，则称为齐次拟范数。群乘法在坐标下光滑时，称 $G$ 为光滑齐次群。
]

#theorem[拟球体积与极坐标分解][
设 $mu$ 为 $G$ 上双不变的 Haar 测度，$B_N(x, r) = lr(\{ y in G | N(x^{-1} y) < r \})$。则任意两个齐次拟范数彼此双向等价，闭拟球紧，且
$ mu(B_N(x, r)) = r^Q mu(B_N(1, 1)) , quad mu(B_N(x, 2 r)) = 2^Q mu(B_N(x, r)) . $
存在单位拟球面 $frak(S)_N$ 上的有限测度 $sigma_N$，使对每个非负可测函数 $f$ 有
$ integral_G f(x) dif mu(x) = integral_0^infinity r^(Q-1) integral_(frak(S)_N) f(delta_r omega) dif sigma_N(omega) dif r , $
并且每个拟球面都是零测集。
]

#proof[体积公式是伸缩下 Haar 测度按 $r^Q$ 缩放与拟范数齐次性的直接推论；极坐标公式则由映射 $(r, omega) arrow.r.bar delta_r omega$ 是去掉单位元的群与 $(0, infinity) times frak(S)_N$ 之间的同胚得到。]

#proposition[卷积与 Rockland 谱演算][
对 $G$ 上有限复 Borel 测度 $tau$，左卷积 $tau * f$ 是 $L^p(G)$（$1 <= p <= infinity$）上的有界算子；$L^1$ 核的卷积满足结合律，其 $L^2$ 伴随由核 $K^*(x) = overline(K(x^{-1}))$ 给出。设 $cal(R)$ 是光滑齐次群上齐次次数 $nu > 0$ 的正 Rockland 算子，$Phi_j$ 为二进核 $Phi_j(x) = 2^(-j Q) Phi(delta_(2^(-j)) x)$。则二进部分和在 $L^2(G)$ 中收敛到原函数，并且在分数次幂界之下，二进平滑卷积算子具有随二进尺度按 $2^(-a abs(k))$ 衰减的 $L^2$ 范数估计。
]

欧氏空间取全部权为 $1$ 是光滑齐次群，其齐次维数等于维数；实 Heisenberg 群取权 $(1, 1, 2)$，齐次维数为 $4$，其 Korányi 范数与标准拟范数双向等价。

== 超椭圆曲线的周期矩阵与不可压 Navier–Stokes 弱解的正则性

设 $g >= 1$，$c in bb(C) without {0}$，分支点 $r_0, dots, r_(2g) in bb(C)$ 的模长严格递增。记 $f(x) = c product_(k=0)^(2g) (x - r_k)$，相应的超椭圆曲线由 $y^2 = f(x)$ 给出。取各分支点的辐角 $alpha_k$（若 $r_0 = 0$ 则令 $alpha_0 = alpha_1$），并在模长区间上分段线性插值，得到连续函数 $theta$，使 $theta(norm(r_k)) = alpha_k$。

#definition[螺旋割线与切割平面上的平方根][螺线极坐标映射定义为 $(rho, phi) mapsto rho op("exp")(i (theta(rho) + phi))$，它给出 $(0, infinity) times (0, 2 pi)$ 到割线平面 $bb(C) without Gamma_r$ 的双射，其中 $Gamma_r$ 是依次连接相邻分支点的螺线段与自 $r_(2g)$ 出发的外射线之并。记 $S_r$ 为全体偶数段 $lr([r_(2m), r_(2m+1)])$ 与该外射线的并。]

#theorem[割线平面上的全纯平方根][在 $bb(C) without S_r$ 上存在全纯函数 $sigma$，满足 $sigma(x)^2 = f(x)$ 与 $sigma(x) != 0$，其对数导数为 $frac(1, 2) sum_(k=0)^(2g) (x - r_k)^(-1) sigma(x)$。在每条割线的两侧，边界值满足 $sigma^- = - sigma^+$。]

#proof[把每条偶数段上的平方根因子写成 $(x - q) op("exp")(frac(1, 2) integral_0^1 frac(gamma'(t), x - gamma(t)) dif t)$，对 $x$ 求导即得两端点处的留数型差；外射线上的因子取定辐角分支。各因子相乘后平方恰为 $f$，符号跳变来自绕分支点一周时对数增量的半个周期。]

周期由这些边界值读出。令 $rho_m$ 为 $norm(r_(2m+1))$ 与 $norm(r_(2m+2))$ 的中点，定义 $A$ 周期 $A_(i m) = integral.cont_(norm(x) = rho_m) frac(x^i, sigma(x)) dif x$，其值与分离环域中所取圆的半径无关；$B$ 周期 $B_(i m)$ 为沿奇数段 $r_(2m+1) -> r_(2m+2)$ 的积分，被积函数在两端点处有可积的平方根倒数奇性。沿割线平面作围道变形，可将 $A$ 周期表示为偶数割线上积分的负的累积和。再在割线平面上令 $F_i(x) = - integral_(norm(x))^infinity frac(s^i, sigma(x(s))) x'(s) dif s$，其中积分沿螺线极坐标的径向射线进行，则 $F_i$ 全纯，导数为 $x^i / sigma(x)$，在无穷远处为 $O(norm(x)^(-1/2))$；它跨过第 $m$ 条奇数段的跳变等于 $A$ 周期，跨过偶数段的跳变等于指标不小于 $m$ 的 $B$ 周期之和。

#theorem[黎曼双线性关系][设 $G$ 为全纯微分 $omega_i = x^i dif x / y$（$0 <= i < g$）的 $L^2$ Gram 矩阵，则周期矩阵满足第一与第二黎曼双线性关系。特别地，$A$ 可逆，$tau = A^(-1) B$ 对称，$op("Im")(tau)$ 正定，并且 $G = A op("Im")(tau) A^H$。]

#proof[第一关系由 $F_i$ 的跳变关系与围道变形得到，第二关系把 $G$ 的积分表达式与 $F_i$ 沿各条割线的增量等同起来；$op("Im")(tau)$ 的正定性则由 $G$ 的正定性传递。]

Gram 矩阵 $G_(i j) = 2 integral_(bb(C)) frac(x^i overline(x^j), norm(f(x))) dif x$ 是 Hermite 正定的，相应的 Bergman 核密度为 $B_X(x) = frac(op("Re")(m(x)^H G^(-1) m(x)), norm(f(x)))$，在分支轨迹之外严格为正，并满足 Bergman–Siegel 恒等式 $B_X(x) = frac(Q(tau, A^(-1) m(x)), norm(f(x)))$；在局部分支坐标 $z = sqrt(x)$ 下，密度为 $4 norm(z)^2 B_X(z^2)$。当首项系数与分支点随参数 $w$ 全纯变化时，可在一处固定锚定分支，得到关于 $(w, x)$ 联合全纯的平方根，端点处的奇性用二次帽变换消去，于是 $A$、$B$ 与 $tau$ 都随 $w$ 全纯变化。

#theorem[Griffiths–Berndtsson 次调和性][沿任意全纯族 $y^2 = c(w) product_k (x - r_k(w))$，其中分支点两两不同且 $c$ 处处非零，函数 $log B_X$ 关于 $w$ 是多重次调和的。]

#proof[将 $B_X$ 写成 Siegel 二次型与 $norm(f)$ 之商，前者由周期矩阵的全纯变化给出次调和性，后者的对数是调和的。]

现在转向不可压 Navier–Stokes 方程。

#definition[弱解与抛物缩放][设初值 $u_0 in L^2(bb(R)^3)$ 且分布无散。称 $u$ 为 $bb(R)^3 times (0, T)$ 上的 Leray–Hopf 弱解，若它满足分布意义下的 $partial_t u - Delta u + (u dot nabla) u + nabla pi = 0$ 与 $op("div") u = 0$，并具有能量不等式；适定弱解还要求压力 $pi$ 局部属于 $L^(3/2)$。抛物缩放为 $u_lambda(x, t) = lambda u(lambda x, lambda^2 t)$ 与 $pi_lambda(x, t) = lambda^2 pi(lambda x, lambda^2 t)$，据此定义尺度不变的动能泛函 $A(u; z_0, r)$、$L^3$ 速度泛函 $C(u; z_0, r)$、$L^(3/2)$ 压力泛函 $D(pi; z_0, r)$ 与 Dirichlet 耗散泛函 $E(u; z_0, r)$。若在某顶闭抛物柱上各阶空间导数连续且关于时间可微，则称柱顶为正则点。]

#theorem[球上的尺度协变 Sobolev 嵌入][存在仅依赖维数的常数 $C > 0$，使对任意开球 $B = B(x_0, a) subset bb(R)^3$ 与每个坐标属于 $W^(1,2)(B)$ 的向量场 $w$，有 $norm(w)_(L^6(B)) <= C (a^(-1) norm(w)_(L^2(B)) + norm(nabla w)_(L^2(B)))$。特别地，$norm(w)^q$ 在 $B$ 上可积（$2 <= q <= 6$），并由 Hölder 不等式得到指数 $10/3$、$18/7$ 与 $4$ 的乘法插值界；全空间情形为 $L^3 inter H^1 arrow.r.hook L^4$。]

#proof[先对单位球应用 Sobolev 嵌入，再按 $x = a y$ 缩放即得尺度协变形式；其余情形是共轭指数下 Hölder 不等式与有限测度球上 $L^p arrow.r.hook L^1$ 估计的组合。]

#theorem[无散无旋场的 Liouville 定理][若 $w : bb(R)^3 -> bb(R)^3$ 在分布意义下既无散又无旋，并且存在 $M$ 使对每个单位球 $B$ 都有 $integral_B norm(w)^2 dif x <= M$，则 $w$ 几乎处处为零。]

#proof[对二阶连续可微向量场有逐点恒等式 $Delta F = nabla op("div") F - op("curl")(op("curl") F)$，故 $w$ 弱调和；再对逐层扩大的球应用弱调和函数的均值估计与局部 $L^2$ 一致界，即得 $w = 0$。径向场 $w(x) = x$ 说明无旋条件非空，而 Couette 剪切场具有非零涡度，因而不满足该条件。]

== 内类型、B-凸性与黎曼和极限集

设 $E$ 为实或复赋范空间。对有限族 $x_1, dots, x_n in E$，其最小符号和范数定义为
$ m(x) = min_(epsilon in lr(\{ -1, 1 \})^n) norm(sum_(i=1)^n epsilon_i x_i) $。
它总由某个符号选择取到，并且由下界刻画：$c <= m(x)$ 当且仅当对一切符号选择都有 $c <= norm(sum_i epsilon_i x_i)$。

#definition[内类型与 B-凸性][若存在 $C > 0$，使每个有限族都满足 $ m(x) <= C lr(( sum_(i=1)^n norm(x_i)^p )^(1/p)) $，则称 $E$ 具有常数 $C$ 的内类型 $p$；存在某个 $p > 1$ 时称为非平凡内类型。若 $ell^1(bb(N))$ 不能有限表示于 $E$，则称 $E$ 为 B-凸的。]

内类型关于指数单调：若 $0 < q <= p$，常数不变；它沿线性等距嵌入保持，并沿拓扑线性同构保持（常数乘以同构及其逆的范数）。每个赋范空间都有常数 1 的内类型 1，Rademacher 型 $p$ 蕴含同一常数的内类型 $p$，而内积空间具有常数 1 的内类型 2。

#theorem[Pisier 定理][实赋范空间 $E$ 是 B-凸的，当且仅当它具有非平凡内类型，也当且仅当它具有某个 $p in (1, 2]$ 的 Rademacher 型。]

#proof[型 $p$ 蕴含内类型 $p$；若 $E$ 具有内类型 $p > 1$，则 $ell^1_n$ 到 $E$ 的嵌入必承受随 $n$ 增长的畸变，从而 $ell^1$ 不能有限表示于 $E$。反向则在非 B-凸空间中归纳抽取有限余维子空间，使其包含与 $ell^1$ 块几乎等距同构的子空间。]

B-凸性也有直接的符号消去刻画：存在 $k >= 2$ 与 $epsilon > 0$，使闭单位球中任意 $k$ 个向量都能选出符号，使符号和的范数一致地小于 $k$。B-凸性与非平凡内类型在有限余维子空间上不变，其证明用到 Mazur 的 $epsilon$-正交性：给定有限维子空间 $Y$、子空间 $Z$ 与 $epsilon > 0$，存在有限余维的 $G subset Z$，使得对一切 $y in Y$、$z in G$ 有 $(1 - epsilon) norm(y) <= norm(y + z)$；当 $epsilon < 1$ 时这种关系定量拟对称，且 $G inter Y = emptyset$。

#theorem[Artstein–Kadets 凸化][若 $E$ 具有常数 $C$ 的 Rademacher 型 $p in (1, 2]$，则任意有界非空集合族 $A_1, dots, A_n$ 的 Minkowski 平均的半径随 $n$ 以由 $p$ 决定的幂次衰减；特别地，每个 B-凸实赋范空间都有这样的指数与常数。]

#proof[把 Minkowski 平均中的元素写成带符号的凸组合，型不等式给出对符号选择的控制，再对集合族取上确界。]

在 $ell^1(bb(N))$ 中取 $A_i = lr(\{ 0, e_i \})$，其 Minkowski 平均的半径不随 $n$ 衰减，故 B-凸性假设不可去。

#definition[黎曼和极限集][设 $f : [0, 1] -> E$。带标分割 $P$ 由分点 $0 = t_0 < t_1 < dots < t_n = 1$ 与标点 $xi_i in [t_i, t_(i+1)]$ 组成，其网格为 $max_i (t_(i+1) - t_i)$，黎曼和为 $S(f, P) = sum_(i=0)^(n-1) (t_(i+1) - t_i) f(xi_i)$。定义 $I(f)$ 为一切黎曼和序列 $S(f, P_k)$ 的极限所成的集合，其中网格趋于零。]

集合 $I(f)$ 总是闭的；若 $norm(f(t)) <= M$ 在 $[0, 1]$ 上成立，则 $I(f)$ 含于半径 $M$ 的闭球。

#theorem[Kadets 定理][设 $f$ 在 $[0, 1]$ 上有界并取值于实赋范空间 $E$。若 $E$ 具有非平凡内类型，或 $f$ 的像完全有界，则 $I(f)$ 是凸集；若 $E$ 是可分实 Banach 空间，则 $I(f)$ 非空，并且关于其中某点 $x_0 in I(f)$ 星形。]

#proof[可分情形中，沿稠密序列归纳构造可数可测分割的细化序列，取逐段常值可测逼近的逐点极限得到可积函数 $g$，其 Bochner 积分给出 $I(f)$ 中的点 $x_0$。对 $x in I(f)$，把 $f$ 与 $g$ 的取值按比例混合，并用在有限族上选取符号的内类型估计控制混合后的黎曼和误差，即得线段 $[x_0, x]$ 落在 $I(f)$ 中；完全有界的情形用有限 $epsilon$-网代替内类型。]

连续函数空间提供了度量逼近性质的典型例子。设 $K$ 为紧拓扑空间，不必分离。对有限集 $s subset K$ 与从属于它的连续单位分解 $lr((rho_k)_(k in s))$，算子 $T_s f = sum_(k in s) f(k) rho_k$ 是 $C(K)$ 上的压缩有限秩算子，其秩不超过 $abs(s)$；当 $s$ 在 $K$ 中越来越密时 $T_s f$ 一致收敛于 $f$，故 $C(K)$ 具有度量逼近性质，从而也具有有界逼近性质。另一方面，对偶闭单位球在弱星拓扑下紧，点值嵌入 $E arrow.r.hook C(B_(E^*))$ 是线性等距的，而 $C(B_(E^*))$ 具有度量逼近性质与 Grothendieck 逼近性质，因此每个赋范空间都等距嵌入一个具有度量逼近性质的 Banach 空间。

最后转向单位圆盘上的函数空间。记圆周积分平均为
$ M_p(r, f) = lr(( frac(1, 2 pi) integral_0^(2 pi) norm(f(r e^(i theta)))^p dif theta )^(1/p)) $；
若 $f$ 在单位圆盘 $bb(D)$ 上全纯且 $M_p(r, f)$ 对 $r in [0, 1)$ 有界，则记 $f in H^p$。若 $Theta$ 全纯、模不超过 1，且径向极限的模几乎处处为 1，则称 $Theta$ 为内函数。Blaschke 乘积由满足 $sum_k (1 - norm(z_k)) < infinity$ 的零点列 $lr((z_k)) subset bb(D)$ 给出，即 $B(z) = c product_k (norm(z_k))/z_k (z_k - z)/(1 - overline(z_k) z)$，其中 $abs(c) = 1$，而 $z_k = 0$ 时相应因子取为 $z$。Stolz 区域定义为 $Gamma_eta(e^(i theta)) = lr(\{ z in bb(D) | norm(z - e^(i theta)) <= eta (1 - norm(z)) \})$。

#theorem[假设的尖锐性][原子奇异内函数 $S(z) = exp((z + 1)/(z - 1))$ 是内函数，但不是 Blaschke 乘积，而当 $0 < p < 1/2$ 时 $S' in H^p$；故导数的 Hardy 正则性定理中的条件 $p > 1/2$ 不可放宽。又对任意避开原点的零点列、$eta <= 1$ 与 $p > 0$，Stolz 角零点积分 $integral_0^(2 pi) lr(( sum_(z_k in Gamma_eta(e^(i theta))) 1/(1 - norm(z_k)) )^(p)) dif theta$ 恒为零。此外存在圆盘上的全纯压缩函数 $g$，使 $g in B_(3/4)^(2, 2)$ 而 $g in.not B_(3/2)^(1, 1)$，说明 Besov 重标度中的内函数条件不可去掉。]

== 内积空间中的投影、算子分解与正则化

设 $H$ 为实或复 Hilbert 空间，$E$ 为有限维内积空间，$P_U$ 记子空间 $U$ 上的正交投影。对一列有界自同态 $(T_k)$，定义左累积乘积 $Q_0 = 1$ 与 $Q_(n+1) = T_n Q_n$；它们满足平移拼接律 $Q_(n+m) = Q_m (T_(n+k))_(k>=0) Q_n$。

#definition[旁压缩与松弛投影][连续线性自同态 $T$ 称为旁压缩，如果对每个 $x$ 有 $norm(T x) <= norm(x)$，并且 $norm(T x) = norm(x)$ 当且仅当 $T x = x$。对子空间 $U$ 与 $omega in (0, 2)$，称 $T_(U, omega) = (1 - omega) 1 + omega P_U$ 为 $U$ 上的松弛投影。]

旁压缩的不动点集是闭子空间；两个旁压缩的复合仍是旁压缩，其不动点子空间是二者不动点子空间之交。正交投影以及 $0 < omega < 2$ 时的松弛投影都是旁压缩，而对称算子若逐点固定子空间 $M$，则保持 $M^perp$ 不变。

#theorem[有限维 Amemiya–Ando 收敛定理][设 $(T_k)$ 是 $E$ 上的对称旁压缩序列，其值域有限，且每个 $T_k$ 都出现无穷多次。则 $Q_n$ 在算子范数下收敛于到公共不动点子空间 $inter.big_k op("Fix")(T_k)$ 上的正交投影。特别地，若 $(U_k)$ 是取值有限且每个子空间出现无穷多次的子空间序列，则乘积 $P_(U_(n-1)) dots P_(U_0)$ 在算子范数下收敛于 $P_(inter.big_k U_k)$。]

#proof[轨道范数 $norm(Q_n x)$ 单调下降，其极限只能在公共不动点上达到；有限维空间中算子范数收敛等价于在一组标准正交基上逐点收敛，故逐点极限可提升为算子范数极限。]

取两个子空间即得 von Neumann 交替投影定理：$(P_A P_B)^n x -> P_(A inter B) x$。若 $E$ 有限维且 $A inter B = {0}$，则 $norm(P_A P_B) < 1$，从而 $sum_(k=0)^infinity (P_A P_B)^k$ 无条件收敛于 $(1 - P_A P_B)^(-1)$，相应的交替正交补级数也在 $A$ 上无条件收敛。两个不交换的平面上的投影仍可收敛到一条直线上的秩一投影；但若去掉每个子空间出现无穷多次这一条件，或把旁压缩换成仅满足 $norm(T x) <= norm(x)$ 的对称算子，则结论不再成立。

#lemma[Douglas 分解][设 $A : E -> F$ 与 $B : E -> G$ 是完备 Hilbert 空间之间的有界算子，$c >= 0$。则以下条件等价：$norm(A x) <= c norm(B x)$ 对所有 $x$ 成立；$A^* A <= c^2 B^* B$；存在 $C : G -> F$ 使 $A = C B$ 且 $norm(C) <= c$。]

#proof[在 $op("ran") B$ 上按 $B x |-> A x$ 定义的映射是压缩的，延拓到其闭包并在 $(op("ran") B)^perp$ 上取零即得 $C$；反向蕴含由取范数直接得到。]

若只假定 $op("ran") A subset.eq op("ran") B$，右分解仍然存在，且取值于 $(op("ker") B)^perp$ 的那个分解逐点具有最小范数；值域包含关系也等价于 $norm(A^* z) <= c norm(B^* z)$ 对某个 $c$ 成立。

#corollary[块算子正性与 Schur 补][设 $mat(delim: "(", A, B^*; B, D)$ 是 $E_1 plus E_2$ 上的自伴块算子。若 $A$ 可逆，则它严格正定当且仅当 $A$ 与 Schur 补 $D - B A^(-1) B^*$ 严格正定。一般地，若 $0 <= A$ 且 $0 <= D$，则它半正定当且仅当对所有 $x, y$ 有 $norm(lr(chevron.l B x, y chevron.r))^2 <= op("Re") lr(chevron.l A x, x chevron.r) op("Re") lr(chevron.l D y, y chevron.r)$，也当且仅当 $B = sqrt(D) K sqrt(A)$ 且 $norm(K) <= 1$。]

#proposition[Morozov 偏差原则][对有界算子 $T : H -> K$、$lambda > 0$ 与 $y in K$，令 $R_lambda = (T^* T + lambda 1)^(-1) T^*$，并记残差范数 $r(lambda) = norm(T R_lambda y - y)$。则 $r$ 在 $(0, infinity)$ 上连续且单调不减，当 $lambda -> 0^+$ 时趋于 $norm(P_((op("ran") T)^perp) y)$。因此，只要 $norm(P_((op("ran") T)^perp) y) < r < norm(y)$，就存在唯一的 $lambda > 0$ 使 $r(lambda) = r$。]

#proof[残差可写成 $-lambda (T T^* + lambda 1)^(-1) y$，故其范数由预解式的单调性得到单调性；两端极限给出值域的连续性，严格单调当且仅当 $T^* y != 0$，于是由介值性得唯一解。]

其余结果沿同一思路展开：正交基之间的过渡矩阵是酉矩阵，两组基的互相干度给出展开支集的乘法与加法不确定性原理；Bessel 族的综合算子由有限和不等式刻画，紧自伴算子的有界谱函数演算在特征值上逐点作用；主角度的交错、Gårding 型变分理论与连续融合框架的可测性则分别给出子空间几何、变分问题与框架的相应版本。

== 内积空间中的框架、投影与算子不等式

设 $E$ 为 $bb(R)$ 或 $bb(C)$ 上的内积空间，$iota$ 为有限指标集。框架算子把一族向量与一个正算子联系起来，并由此给出规范对偶与规范 Parseval 框架。

#definition[框架、框架算子与规范对偶][
族 $Phi : iota -> E$ 称为具有界 $(A, B)$ 的框架，若 $0 < A <= B$ 且对一切 $x in E$ 有
$ A norm(x)^2 <= sum_(i in iota) abs(lr(chevron.l Phi_i, x chevron.r))^2 <= B norm(x)^2. $
其框架算子定义为 $S_Phi x = sum_(i in iota) lr(chevron.l Phi_i, x chevron.r) Phi_i$。当 $S_Phi$ 为恒等算子时称 $Phi$ 为 Parseval 框架，当它等于 $A$ 倍恒等算子时称为 $A$-紧框架。对任意框架，族 $S_Phi^(-1/2) Phi$ 仍是 Parseval 框架，称为规范 Parseval 框架；记 $tilde(Phi)_i = S_Phi^(-1) Phi_i$，则它给出对偶重构
$ sum_(i in iota) lr(chevron.l tilde(Phi)_i, x chevron.r) Phi_i = x. $
]

#theorem[最接近的 Parseval 框架][
在 $iota$ 指标族上赋予距离 $d(Phi, Psi) = sqrt(sum_(i in iota) norm(Phi_i - Psi_i)^2)$。设 $E$ 有限维，$lambda_1, dots, lambda_n$ 为 $S_Phi$ 的特征值，则
$ d(Phi, S_Phi^(-1/2) Phi)^2 = sum_(j=1)^n (sqrt(lambda_j) - 1)^2, $
并且对任意 Parseval 框架 $Psi$ 有 $d(Phi, Psi) >= d(Phi, S_Phi^(-1/2) Phi)$，等号成立当且仅当 $Psi = S_Phi^(-1/2) Phi$。
]
#proof[取 $S_Phi$ 的标准正交特征基，把平方距离按合成行分解为各行距离平方之和。每个合成行到单位球面的距离恰在单位化处唯一取到，逐行相加即得结论。]

#lemma[闭值域投影恒等式与 Gram 公式][
设 $A : H_1 -> H_2$ 为 Hilbert 空间之间的有界线性算子，$V$ 为 $H_1$ 的闭子空间，则 $pi_V A^* = pi_V A^* pi_(overline(A V))$。若 $v_1, dots, v_n$ 是实内积空间中线性无关的族，记 $G_(i j) = lr(chevron.l v_i, v_j chevron.r)$、$b_i = lr(chevron.l z, v_i chevron.r)$，并以 $P_V$ 记到 $op("span")(v_1, dots, v_n)$ 上的正交投影，则
$ P_V z = sum_(i=1)^n (G^(-1) b)_i v_i, quad norm(P_V z)^2 = b^top G^(-1) b, $
且由 $z$ 与 $v_1, dots, v_n$ 构成的加边 Gram 矩阵的行列式等于 $op("det")(G) norm(z - P_V z)^2$。
]

#theorem[算子幂不等式与数值半径][
设 $P$ 为完备 Hilbert 空间上的正算子，$x$ 为单位向量。若 $r >= 1$，则 $lr(chevron.l x, P x chevron.r)^r <= lr(chevron.l x, P^r x chevron.r)$；若 $0 < r <= 1$，则不等号反向。又设 $T$ 为有界线性算子，记 $abs(T) = sqrt(T^* T)$，则对 $0 <= t <= 1$ 有
$ abs(lr(chevron.l T x, y chevron.r)) <= norm(abs(T)^t x) norm(abs(T^*)^(1 - t) y), $
且数值半径满足 $w(T) <= frac(1, 2) norm(abs(T) + abs(T^*))$ 与 $w(T^n) <= w(T)^n$。
]
#proof[前两式由 $P$ 的谱分解与函数 $s -> s^r$ 的凸性或凹性得到。混合型不等式由 $abs(T)$ 的连续函数演算与极分解的交织关系导出；数值半径界取 $t = 1/2$ 并估计 $T$ 与 $T^*$ 的实部，幂不等式则由数值半径作为实部范数上确界的刻画与归纳论证得到。]

框架算法给出重构的构造性途径：若自伴算子 $S$ 的二次型夹在 $A norm(x)^2$ 与 $B norm(x)^2$ 之间，则迭代 $psi_(k+1) = psi_k + frac(2, A + B) S (phi - psi_k)$ 以速率 $frac(B - A, B + A)$ 几何收敛到 $phi$，且该步长最优。二次扰动保持框架性：若 $sum_i norm(v_i - w_i)^2 <= R < A$，则 $(w_i)$ 仍是框架，其界为 $((sqrt(A) - sqrt(R))^2, (sqrt(B) + sqrt(R))^2)$。

对有界算子 $K$，有限族 $F$ 是 $K$-框架当且仅当 $K$ 的值域含于 $F$ 的线性张成，也当且仅当存在 $K$-对偶；值域闭时，Parseval $K$-框架的全体 $K$-对偶由规范对偶加上满足 $sum_i lr(chevron.l F_i, x chevron.r) U_i = 0$ 的族 $U$ 给出。去掉有限性后，框架序列只在其闭线性张成上满足框架不等式，并由合成算子在分析算子核的正交补上的下界刻画；等范数 Parseval 框架的平方范数之和等于空间维数，Schur–Horn 型估计给出子族张成维数的下界。有限框架的 spark 给出稀疏唯一性：若 $2 k$ 小于 spark，则每个 $k$-稀疏解唯一。擦除算子 $T_G D_Lambda T_F^*$ 的谱半径在单点擦除时等于 $abs(lr(chevron.l F_i, G_i chevron.r))$，两点擦除时由相应二阶判别式给出。

其余结果涉及投影与空间结构的其他方面。Găvruță 的迭代算子 $(norm(Q)^2 + 1)^(-1) Q pi_V Q^*$ 是正压缩，其 Neumann 级数强收敛到 $pi_(Q V)$；子空间的余弦角满足 $R(V, W)^2 + S(V, W^perp)^2 = 1$，两个余弦角均为正时给出 $V$ 与 $W^perp$ 的代数直和分解；分裂算子恰好是具有有界群逆的算子。此外还有实内积空间的 $L^2$ 复化、Hilbert 张量积与张量幂、Hilbert 维数对正交分解的可加性、有限维 Riesz 系统的奇异系展开、精确系的双正交对偶与 Riesz 基的 Bari 刻画、复对称算子的 Garcia–Putinar 定理、各向同性锥与联合数值值域的道路连通性、Boolean 与代数全 Fock 空间上产生与湮灭算子的交织、字典的变差范数与匹配追踪的有限维指数衰减、Kirszbraun 的扩张定理、实 Hilbert 空间上近似等距的 Hyers–Ulam 稳定性、有限维 Tikhonov 正则化的闭式解，以及 Gazeau–Klauder 相干态的单位分解。

== 希尔伯特空间上有界算子的数值域、伪逆与正则化

设 $H$ 为内积空间，$T$ 为 $H$ 上的有界线性算子。二次型在单位球面上的取值是研究非自伴算子的基本工具。

#definition[数值域与数值半径][
$W(T) = lr(\{ lr(chevron.l x, T x chevron.r) | norm(x) = 1 \})$，$w(T) = op("sup") lr(\{ abs(z) | z in W(T) \})$。
]

数值域在酉共轭与取伴随下封闭：伴随的数值域是原数值域的共轭像，数值半径在两种运算下不变。实部与虚部算子 $frak(R) T$、$frak(I) T$ 的数值域是 $W(T)$ 在实轴与虚轴上的投影；沿等距嵌入作压缩不增大数值域与数值半径。在复空间上有 $w(T) <= norm(T) <= 2 w(T)$，$T$ 自伴当且仅当 $W(T)$ 只含实数，$T$ 正当且仅当 $W(T) subset.eq [0, infinity)$；谱含于数值域的闭包，谱半径不超过数值半径。秩一算子的数值半径由 Buzano 不等式给出为 $(norm(x) norm(y) + abs(lr(chevron.l y, x chevron.r))) / 2$。

#theorem[Toeplitz–Hausdorff 凸性定理][
数值域 $W(T)$ 是凸集。其支撑函数由 Lumer 公式给出：$op("sup") op("Re") W(T) = lim_(t -> infinity) (norm(t dot 1 + T) - t)$。
]

#theorem[幂零算子的数值半径][
若 $T^n = 0$ 且 $n >= 1$，则 $w(T) <= norm(T) cos(pi / (n + 1))$；当 $norm(T) <= 1$ 时还有 $norm(T + T^*) <= 2 cos(pi / (n + 1))$。$n$ 维后向移位算子在离散正弦模上达到等号。
]

设 $H_1$、$H_2$ 为完备希尔伯特空间，$A : H_1 -> H_2$ 的值域闭，并记 $P_M$ 为子空间 $M$ 上的正交投影。

#definition[Moore–Penrose 伪逆][
$A^+$ 是唯一满足 $A A^+ A = A$、$A^+ A A^+ = A^+$、$A A^+ = P_(op("ran") A)$、$A^+ A = P_((op("ker") A)^perp)$ 的有界算子。
]

伪逆的值域为 $(op("ker") A)^perp$，核为 $(op("ran") A)^perp$，并且 $(A^+)^+ = A$、$(A^*)^+ = (A^+)^*$。自伴闭值域算子的伪逆自伴，正算子的伪逆仍正且与正平方根交换；逆序律 $(S T)^+ = T^+ S^+$ 在适当的值域相容条件下成立。

#theorem[最小二乘解][
$x$ 极小化 $z |-> norm(A z - y)$ 当且仅当 $A x$ 是 $y$ 在 $op("ran") A$ 上的正交投影。$A^+ y$ 是范数最小的最小二乘解，解集为 $A^+ y + op("ker") A$。
]

在正算子的 Loewner 序下，求逆是反单调的，预解式随之反单调并满足 $R T R <= (4 lambda)^(-1) dot 1$，其中 $R = (T + lambda dot 1)^(-1)$，$lambda > 0$；迹类算子的迹关于该序单调。算子 Lyapunov 方程 $H Z + Z H = R$ 在 $H$ 自伴且一致正时有唯一解 $Z = integral_0^infinity e^(- t H) R e^(- t H) dif t$，它保持自伴性与正性。

#theorem[Landweber 迭代与 Morozov 停止规则][
设 $norm(A) <= 1$，$y = y_0 + A x_*$。迭代 $x_(k+1) = x_k + A^* (y - y_0 - A x_k)$ 的误差为 $x_k - x_* = (1 - A^* A)^k (x_0 - x_*) + sum_(j < k) (1 - A^* A)^j A^* (y - y_0 - A x_*)$，在精确数据下强收敛于 $x_* + P_(op("ker") A) (x_0 - x_*)$。对扰动数据取残差首次低于阈值 $tau$ 的最小指标停止；若 $x_0 - x_* = (A^* A)^mu omega$（$mu > 0$），则误差为 $O(delta^(2 mu / (2 mu + 1)))$。
]

对复希尔伯特空间上的有限算子族 $(A_j)$，列算子 $C_A x = (A_j x)_j$ 满足 $norm(C_A)^2 = norm(sum_j A_j^* A_j)$。联合数值域由单位向量给出的坐标 $lr(chevron.l x, A_j x chevron.r)$ 组成；联合极大数值域由使 $norm(C_A x_n)$ 趋于 $norm(C_A)$ 的单位向量列的极限点组成，它非空且紧，并在每个 $A_j$ 都紧时与范数可达联合数值域重合。范数的可加性同样有数值域刻画：$norm(A + B) = norm(A) + norm(B)$ 当且仅当 $norm(A) norm(B)$ 属于 $W(B^* A)$ 的闭包；复空间上 $A$ 是 normaloid 当且仅当存在 $c != 0$ 使 $norm(A + c dot 1) = norm(A) + abs(c)$。

范数可达集 $M(T) = lr(\{ x | norm(T x) = norm(T) norm(x) \})$ 借算子缺陷的 Cauchy–Schwarz 不等式可验证为闭线性子空间，其单位球面即范数可达集；只要该集合非空且不是一对对径点，它就是道路连通的。算子之间还有三种偏序。星序 $S <=_* T$ 等价于存在正交投影 $P$、$Q$ 使 $S = P T$ 且 $S^* = Q T^*$，也等价于 $S^* S = S^* T$ 与 $S S^* = T S^*$；星序蕴含减序，二者由值域的正交分解刻画，尖序则由值域与核的直和分解刻画。

法方程的共轭梯度法给出另一种求解方式：残差范数严格下降，法残差两两正交，有限维时至多 $dim H_1$ 步终止。其余方向沿用同一套工具：正算子的平方根给出 Cameron–Martin 子空间及其 Tikhonov 极小解；开球上保距映射的局部极化推出 $C^1$ 局部等距刚性；Lipschitz 曲线几乎处处强可微并满足 Bochner 微积分基本定理；半直线上取正值的算子值多项式可写成算子平方和。

== 算子值结构、谱扰动与子空间几何

设 $H$ 为 Hilbert 空间，记 $cal(B)(H)$ 为其有界线性算子代数。对 $B : E -> K$，

#definition[算子值域空间][$B$ 的像配上由核的正交补诱导的内积所成的线性空间；当 $E$ 完备时它是 Hilbert 空间，并与 $("ker" B)^perp$ 线性等距同构。]

取 $B = sqrt(A)$、$0 <= A <= 1$ 即得 de Branges–Rovnyak 空间。

#theorem[压缩嵌入的酉刻画][若 Hilbert 空间 $M$ 经 $iota : M -> K$ 压缩且单射地嵌入 $K$，则存在 $0 <= A <= 1$，使 $M$ 在 $K$ 上酉等价于 $sqrt(A)$ 的算子值域空间。]

#proof[由压缩嵌入构造相应的正压缩算子并取平方根，再比较两边诱导的内积。]

压缩算子 $A$ 的缺陷算子 $D_A = sqrt(1 - A^* A)$ 满足 $norm(D_A x)^2 + norm(A x)^2 = norm(x)^2$，块算子 $mat(delim: "(", A, D_(A^*); D_A, -A^*)$ 是酉的。

#theorem[块压缩的补全][设 $A : E_1 -> F_1$、$B : E_2 -> F_1$、$C : E_1 -> F_2$ 使首行与首列均为压缩，则存在 $D : E_2 -> F_2$ 使整个 $2 times 2$ 块算子为压缩。]

#proof[由首行与首列的压缩性构造缺失的块，并逐向量验证所得算子的压缩性。]

完备的正交子空间族给出 $H$ 与 $ell^2$ 直和的线性等距同构，有界算子在其中化为块算子；紧正规算子在核的正交补上按非零特征空间分解。有限指标张量积的内积由纯张量上的乘积公式确定，等距同构逐因子传递。外代数中的 $k$-向量若为外积的数倍则称为单的；单位单 $k$-向量构成定向 Grassmann 流形，它是紧的。

算子族 $L : Lambda -> cal(B)(H, Y)$ 称为范数相容的，若它分离 $H$ 的点；其算子再生核为 $L_alpha$ 的伴随。范数相容当且仅当再生核元素张成稠密，此时诱导的算子值核矩阵半正定。广义 Bessel 族的分析算子有界，综合算子为其伴随；界 $c^2$ 等价于有限和或单位球上的综合界。满足 Parseval 恒等式的过填充族给出等距的分析变换，其伴随是左逆，并对迹类算子给出迹公式。半框架理论给出上、下半框架、弱对偶对与 Riesz 基的算子刻画。Riesz–Fischer 族由 Gram 矩阵最小特征值的正下界刻画，等价于 Boas 矩条件。强 Markushevich 基即遗传完备族；特征向量完备的紧单射算子，其闭不变子空间由其中的特征向量稠密张成。

奇异系统给出伴随算子的 Schmidt 展开与残差的精确分解。

#theorem[Picard 判据][方程 $T x = y$ 可解，当且仅当 $y$ 属于 $("ker" T^*)^perp$ 且级数 $sum_i norm(chevron.l u_i thick y chevron.r)^2 / sigma_i^2$ 收敛；此时 $x = sum_i (chevron.l u_i thick y chevron.r / sigma_i) v_i$ 是最小范数解。]

#proof[把 $y$ 按左奇异向量展开，可解性化为系数的平方可和；最小范数性由正交性得到。]

谱滤波正则化算子的范数不超过滤波界，并在噪声水平趋于零时强收敛到真解。最小非零奇异值是核的正交补上单位向量处 $norm(A x)$ 的下确界；最小二乘解由残差与值域正交刻画，Moore–Penrose 伪逆给出最小范数解。Tikhonov 目标 $norm(T g - y)^2 + lambda norm(g)^2$ 的极小点唯一，为 $(T^* T + lambda)^(-1) T^* y$，其算子范数有与 $T$ 无关的界 $(2 sqrt(lambda))^(-1)$。外逆满足 $B A B = B$；伪逆是外逆。

#lemma[平方根的扰动界][若 $0 <= S$、$0 <= T$，则 $norm(sqrt(S) - sqrt(T)) <= 2 sqrt(norm(S - T))$；若另有 $a <= S$、$a <= T$ 且 $a > 0$，则 $norm(sqrt(S) - sqrt(T)) <= norm(S - T) / (2 sqrt(a))$。常数与维数无关。]

#proof[先对有正下界的情形用预解式恒等式与单调性估计，再令下界趋于零。]

正算子的分数幂在 $0 < r <= 1$ 时满足 Hölder 型界 $norm(A^r - B^r) <= C_r norm(A - B)^r$，$r >= 1$ 时有 Lipschitz 型界，而平方根在正锥上不是全局 Lipschitz 的。幂序方面，$p in [0, 1]$ 时 $A |-> A^p$ 算子单调且算子凹，$p in [1, 2]$ 时算子凸，$p in [-1, 0]$ 时在严格正元上反单调且凸；求逆在严格正元上反单调且凸。Anderson–Duffin 并行和 $A (A + B)^(-1) B$ 对严格正算子等于 $(A^(-1) + B^(-1))^(-1)$，故在两个变元上联合单调、联合凹，并满足调和–算术平均不等式。正压缩的幂强收敛到不动点子空间上的正交投影，正算子的递减列强收敛到其下界。谱尺度范数满足矩插值不等式，由此得到 Heinz–Kato 插值。有限维对称算子的升序特征值满足 Ky Fan 下迹不等式：$k$ 个最小特征值之和不超过任意 $k$ 个标准正交向量上的二次型之和。

闭子空间 $U$、$V$ 的投影间隙为 $norm(P_U - P_V)$，最大主角度为 $op("arcsin") norm(P_U - P_V)$。

#theorem[图子空间的切线公式][若 $X : U -> U^perp$ 为角算子，则 $U$ 与其图子空间的最大主角度的正切恰为 $norm(X)$。]

#proof[图子空间上的投影间隙由角算子的范数控制，代入正弦与正切的换算关系即得。]

可逆线性变换把最大主角度的正弦放大至多 $norm(T) norm(T^(-1))$ 倍。强化 Cauchy–Schwarz 常数在两子空间交为零且其一有限维时严格小于 $1$，并给出和向量的能量下界。不变缺陷为零当且仅当子空间不变，且关于子空间变量 Lipschitz 连续；Sylvester 分离度给出 Stewart–Riccati 下界。射影化上的量子角满足三角不等式并诱导商拓扑。$q$-数值域 $lr(\{ chevron.l y, T x chevron.r | norm(x) = norm(y) = 1, chevron.l y, x chevron.r = q \})$ 在 $q = 1$ 时回到经典数值域，其半径夹在 $abs(q) norm(T) / 2$ 与经典数值半径之间。复空间上的极大数值域是凸的，标量中心是极小化 $norm(T - z)$ 的唯一标量。半 Hilbert 理论中，正算子诱导半内积，$A$-伴随与 $A$-数值半径由能量空间上的诱导算子反映。Bochner 二阶矩算子是正算子，范数不超过两因子的 $L^2$ 范数之积。

== 内积空间上的算子结构与正则化

设 $H$ 为实或复内积空间，$cal(B)(H)$ 为其上的有界线性算子。实内积空间 $A$ 上的有界对称算子构成实向量空间；当 $A$ 有限维时，其上有 Frobenius 内积与 Loewner 偏序，而对称化 $T arrow.r.bar (T + T^*)/2$、合同变换 $M arrow.r.bar L^* M L$ 与迹泛函 $M arrow.r.bar lr(chevron.l M, 1 chevron.r)_F$ 都是连续线性的。

#definition[对称算子的 Frobenius 结构][对有限维实内积空间 $A$ 上的对称算子 $M, N$，令 $lr(chevron.l M, N chevron.r)_F = op("tr")(M N)$；沿任一标准正交基 $(e_i)$ 有 $lr(chevron.l M, N chevron.r)_F = sum_i lr(chevron.l M e_i, N e_i chevron.r)$。]

#theorem[Fejér 迹定理][若 $A$ 有限维，$M$ 与 $N$ 是半正定对称算子，则 $lr(chevron.l M, N chevron.r)_F >= 0$。]

#proof[在标准正交基下展开，并对半正定算子 $N$ 逐项应用 Cauchy–Schwarz 不等式。]

此非负性是尖锐的：在 $bb(R)^2$ 上存在半正定的 $M$ 与不定的 $N$ 使 $lr(chevron.l M, N chevron.r)_F < 0$。合同变换保持半正定性；若 $U subset op("ker") T$，则 $U$ 上的对称算子经正交投影嵌入后与 $T$ Frobenius 正交。

张量积与对称幂给出同一代数结构的完备化版本。若 $(e_i)$ 是 $E$ 的有限标准正交基，则 $E times.o F$ 线性等距同构于 $ell^2$ 直和 $plus.o.big_i F$，$x times.o y$ 映为 $(lr(chevron.l e_i, x chevron.r) y)_i$。因此一个因子有限维而另一个为 Hilbert 空间时，代数张量积完备；两个无限维 Hilbert 空间的代数张量积则不完备。有限维 $E$ 的 $k$ 次对称幂上有由纯对称张量的内积 $lr(chevron.l u, v chevron.r)^k$ 生成的 Hilbert 结构，其对称幂函子保持伴随与正性，并与算子模及实分数次幂可交换。

#theorem[球面矩恒等式][设 $sigma$ 为 $bb(C)^n$ 单位球面上的归一化旋转不变测度。对任意复矩阵 $A$ 与 $k in bb(N)$，
$ integral lr(chevron.l xi, A xi chevron.r)^k dif sigma(xi) = binom(n+k-1, k)^(-1) op("tr")(op("Sym")^k A) $，
并且 $1 <= p$ 时 $norm(op("Sym")^k A)_p <= norm(A)_1^k$。]

正则化的主线是 Tikhonov 泛函 $J_beta(u) = norm(L u - y)^2 + beta norm(u - F)^2$，其中 $L : H -> K$ 为实 Hilbert 空间之间的有界线性算子。

#theorem[Tikhonov 极小化][设 $beta > 0$。$J_beta$ 有唯一全局极小点 $u_beta$，它由变分方程 $lr(chevron.l L u_beta - y, L v chevron.r) + beta lr(chevron.l u_beta - F, v chevron.r) = 0$（对一切 $v in H$）刻画，等价于 $L^* L u_beta + beta u_beta = L^* y + beta F$，并满足超额恒等式 $J_beta(u) - J_beta(u_beta) = norm(L(u - u_beta))^2 + beta norm(u - u_beta)^2$。]

#proof[双线性型 $(u, v) arrow.r.bar lr(chevron.l L u, L v chevron.r) + beta lr(chevron.l u, v chevron.r)$ 是 $beta$-强制的，由 Lax–Milgram 定理得唯一解；将变分方程代入平方展开即得超额恒等式。]

由此得到关于数据与先验的 Lipschitz 稳定性：$norm(L(u_1 - u_2))^2 + beta norm(u_1 - u_2)^2 <= norm(y_1 - y_2)^2 + beta norm(F_1 - F_2)^2$；当 $L u_* = y$ 时还有 $norm(L(u_beta - u_*)) <= sqrt(beta) norm(u_* - F)$。算子层面，正则化算子 $R_lambda = (T^* T + lambda)^(-1) T^*$ 的偏差为 $lambda (T^* T + lambda)^(-1) x$：当 $lambda -> 0^+$ 时，$R_lambda(T x)$ 强收敛于 $x$ 在 $(op("ker") T)^perp$ 上的正交投影，$T$ 单射时即收敛于 $x$；带噪数据时总误差由偏差与 $delta / sqrt(lambda)$ 型噪声项组成，在 $lambda -> 0$ 且 $delta / sqrt(lambda) -> 0$ 时强收敛。

把二次罚项换成范数罚项 $alpha norm(D x)$，泛函 $1/2 norm(K x - y)^2 + alpha norm(D x)$ 在 $op("ker") K inter op("ker") D = bot$ 且 $alpha > 0$ 时有全局极小点，$K$ 单射时唯一；罚算子列 $D_k -> D_0$ 具有公共核且 $delta_k^2 / alpha_k -> 0$ 时，极小点列的每个收敛子列趋于 $D_0$-极小解。截断谱分解与加权伪逆是它的线性化对应：截断对角矩阵的伪逆满足四条 Penrose 方程，其系数向量在最小二乘解中使 $norm(L c)$ 最小；加权伪逆 $R_B^dagger = B^(-1/2)(R B^(-1/2))^dagger$ 是唯一满足 $R R_B^dagger = P_(op("ran") R)$、$R_B^dagger R R_B^dagger = R_B^dagger$ 且 $R_B^dagger R$ 关于 $B$-内积自伴的算子，并在解集上极小化 $B$-范数。

弱收敛有三种表现。映射 $g : Omega -> H$ 弱可积，是指每个配对 $omega arrow.r.bar lr(chevron.l g(omega), h chevron.r)$ 可积且其积分被 $C norm(h)$ 控制；此时存在唯一弱积分，使 $lr(chevron.l integral g dif mu, h chevron.r) = integral lr(chevron.l g(omega), h chevron.r) dif mu(omega)$，范数不超过 $C$，并与有界算子及 Bochner 积分相容。同一框架下，自伴算子 $S$ 若满足 $A norm(x)^2 <= op("Re") lr(chevron.l S x, x chevron.r) <= B norm(x)^2$（$0 < A <= B$），则可逆，其逆为正且 $norm(S^(-1)) <= A^(-1)$。

#theorem[弱贪心算法的收敛判据][设 $cal(D)$ 是 $H$ 中单位向量的稠密张成族，$(tau_k)$ 为非负弱化序列。若级数 $sum_k tau_k / (k+1)$ 发散，则弱贪心算法的残差对一切实现强收敛于零；对取值于 $[0,1]$ 的单调弱化序列，该条件也是必要的。]

#proof[充分性由残差范数的单调性与能量恒等式 $norm(f)^2 = sum_(k<m) abs(lr(chevron.l phi_k, r_k chevron.r))^2 + norm(r_m)^2$ 得到，必要性则由构造使残差不趋于零的字典与实现。]

若复 Hilbert 空间上 $L$ 的幂弱收敛于零而 $1 in op("spec") L$，则 $L$ 一致幂有界且谱含于闭单位圆盘，但单个弱轨道 $op("Re") lr(chevron.l L^j eta, eta chevron.r)$ 可以任意慢地衰减：对任意趋于零的正数列 $(a_j)$ 与 $delta > 0$，存在 $eta$ 使该弱轨道逐点超过 $a_j$，而 $norm(eta)$ 被 $(a_j)$ 上确界的平方根量级控制，该指数是尖锐的。

加权结构给出另一组不等式。设 $0 <= K$ 为 $H$ 上的正算子，$K$-变形内积 $lr(chevron.l xi, K eta chevron.r)$ 半正定并诱导半范数 $norm(xi)_K = sqrt(op("Re") lr(chevron.l xi, K xi chevron.r))$；称 $X'$ 为 $X$ 的 $K$-变形伴随，若 $lr(chevron.l X' xi, K eta chevron.r) = lr(chevron.l xi, K X eta chevron.r)$。

#theorem[Krein 不等式][若 $0 <= K$ 且 $X'$ 是 $X$ 的 $K$-变形伴随，则 $norm(X xi)_K <= sqrt(norm(X) norm(X')) norm(xi)_K$，相应的 $K$-变形算子半范数也不超过 $sqrt(norm(X) norm(X'))$。]

#proof[对半正定形式 $lr(chevron.l dot, K dot chevron.r)$ 应用 Cauchy–Schwarz 不等式，并代入变形伴随的定义。]

其余是几何与谱的构造：向量到子空间的主正弦为 $norm(x - P_Y x)/norm(x)$，在单调子空间列上满足 Eiermann–Ernst 递推与乘积公式；正权正交投影和的核是各子空间上确界的正交补；编织框架理论统一了 Hilbert 空间与 Krein 空间中的框架稳定性；Weyl 正则对易关系的酉表示表明，若某方向的 Weyl 算子有特征向量 Hilbert 基，则不共线的方向没有同时特征向量基；可数全序列的递减尾子空间 $H_n$ 满足 $dim(H_n inter H_(n+1)^perp) <= 1$，可交织出正交分解序列；正迹类算子的有效维数 $sum_j s_j / (s_j + lambda)$ 由其迹控制。

== 内积空间上的算子半径、本质数值域与外代数几何

设 $E$ 为内积空间，标量域取 $bb(R)$ 或 $bb(C)$。对有限指标集 $I$ 上的一族连续线性算子，同时考察两种整体量。

#definition[欧几里得算子半径与范数][若 $T_i : E -> E$，令
$ w_e(T) = sup_(norm(x) = 1) sqrt(sum_(i in I) abs(lr(chevron.l x, T_i x chevron.r))^2) $；
若 $T_i : E -> F$，令
$ norm(T)_e = sup_(sum_(i in I) abs(c_i)^2 <= 1) norm(sum_(i in I) c_i T_i) $。]

两个上确界都是有限的，并分别满足逐点二次估计与双线性估计
$ sqrt(sum_(i in I) abs(lr(chevron.l x, T_i x chevron.r))^2) <= w_e(T) norm(x)^2 $，$ sum_(i in I) abs(lr(chevron.l y, T_i x chevron.r))^2 <= norm(T)_e^2 norm(x)^2 norm(y)^2 $。

#theorem[单位球面表示][对 $T_i : E -> F$，有
$ norm(T)_e = sup_(norm(x) = norm(y) = 1) sqrt(sum_(i in I) abs(lr(chevron.l y, T_i x chevron.r))^2) $。]

#proof[固定 $x$，向量 $(lr(chevron.l y, T_i x chevron.r))_i$ 的欧几里得范数是 $y$ 的连续函数，其在单位球面上的最大值由柯西–施瓦茨不等式达到；再对 $x$ 取上确界，并用闭单位球中系数的凸组合逼近，即得等式。]

这两个量都绝对齐次且次可加，在重指标、等距共轭与酉共轭下不变，$norm(T)_e = 0$ 当且仅当每个 $T_i = 0$。坐标下界与 $ell^2$ 上界同时成立：
$ w(T_j) <= w_e(T) <= sqrt(sum_(i in I) w(T_i)^2) $，$ norm(T_j) <= norm(T)_e <= sqrt(sum_(i in I) norm(T_i)^2) $，并且 $w_e(T) <= norm(T)_e$。Popescu 的 $C^*$-界给出 $ norm(T)_e^2 <= norm(sum_(i in I) T_i^* T_i) $。在复数域上，$w_e(T, T^*) = sqrt(2) w(T)$，而 $w_e(op("Re") T, op("Im") T) = w(T)$。

设 $E$ 为完备复 Hilbert 空间，$T$ 为其上的有界算子。记 $op("Re") T = (T + T^*) / 2$、$op("Im") T = (T - T^*) / (2 i)$，并定义笛卡尔切片
$ A_theta(T) = cos theta op("Re") T + sin theta op("Im") T $。它是自伴算子，关于 $theta$ 连续且以 $2 pi$ 为周期，其范数以 $pi$ 为周期；取伴随使角度反号，酉共轭与压缩均与切片交换。

#theorem[数值半径的笛卡尔刻画][有
$ w(T) = sup_(theta in [0, 2 pi]) norm(A_theta(T)) $，且
$ w(T)^2 <= norm((op("Re") T)^2 + (op("Im") T)^2) $。]

#proof[把 $lr(chevron.l x, T x chevron.r)$ 写成模长与辐角，即知其模是某个方向切片在 $x$ 处的二次型；自伴算子的范数等于其数值半径，取上确界得等式。平方界由对实部与虚部应用柯西–施瓦茨不等式得到。]

对块算子 $mat(delim: "(", 0, T; S^*, 0)$，角度 $theta$ 处的切片范数等于 $frac(1, 2) norm(T + e^(2 i theta) S)$，故有 Hirzallah–Kittaneh–Shebrawi 恒等式
$ 2 w(mat(delim: "(", 0, T; S^*, 0)) = sup_(theta in bb(R)) norm(T + e^(i theta) S) $。正规算子满足 $w(T) = norm(T)$，平方为零的算子满足 $w(T) = norm(T) / 2$，非对角块算子的范数是两个块范数的最大值。自伴组合 $H + i K$ 的数值半径在交换 $H$、$K$ 或把 $i$ 换成 $-i$ 时不变。算子称为增生–耗散的，若其数值域落在闭第一象限，这等价于 $op("Re") T$ 与 $op("Im") T$ 在 Loewner 序下均非负。

#definition[本质数值域][设 $H$ 为复 Hilbert 空间，$T$ 为其上的有界算子。定义
$ W_e(T) = lr(\{ z in bb(C) | exists (u_n)_(n in bb(N)) "为标准正交序列", lim_(n -> infinity) lr(chevron.l u_n, T u_n chevron.r) = z \}) $。]

本质数值域含于数值域的闭包以及半径为 $norm(T)$ 的闭圆盘，并且是闭集；$H$ 无限维时它非空，有限维时为空集。它在数乘、平移、伴随与酉共轭下按相应方式变换，在紧扰动下不变，并以算子范数作 Hausdorff 距离的 Lipschitz 估计：$ d_H(W_e(A), W_e(B)) <= norm(A - B) $。

#theorem[本质数值域与本质谱][Fredholm 本质谱满足 $sigma_e(T) subset W_e(T)$。若 $T$ 自伴且 $H$ 无限维，则
$ W_e(T) = op("conv")(sigma_e(T)) = [m_e(T), M_e(T)] $。
若 $lambda$ 属于 $W_e(T)$ 的内部，则每个闭有限余维子空间 $M$ 中有单位向量 $x$ 使 $lr(chevron.l x, T x chevron.r) = lambda$，并且存在无穷维闭子空间 $K$，使 $P_K T P_K = lambda P_K$。]

#proof[包含关系由有限余维子空间中逼近本质谱点的正交序列给出。自伴情形的等式来自本质谱的凸包与端点 $m_e$、$M_e$ 的刻画。内点的精确实现则把有限余维刻画与逐次选取正交向量的过程结合起来。]

例如 $ell^2(bb(N))$ 上由 $D e_n = (-1)^n e_n$ 给出的自伴对角算子，其本质谱为 $lr(\{ -1, 1 \})$，而 $W_e(D) = [-1, 1]$。

设 $E$ 为内积空间，$Phi, Psi : I -> E$ 为有限族。称 $(Phi, Psi)$ 为对偶框架对，若对每个 $x$ 都有
$ sum_(i in I) lr(chevron.l Phi_i, x chevron.r) Psi_i = x $ 与 $ sum_(i in I) lr(chevron.l Psi_i, x chevron.r) Phi_i = x $。该关系对称，在重指标与等距同构下保持，Parseval 框架恰好是自对偶的。

#theorem[对偶框架的仿射参数化][设 $Phi$ 为有限框架，$tilde(Phi)$ 为其典范对偶。则 $Psi$ 与 $Phi$ 对偶，当且仅当 $Psi = tilde(Phi) + U$，其中 $U$ 满足
$ sum_(i in I) lr(chevron.l U_i, x chevron.r) Phi_i = 0 $ 对所有 $x$ 成立。特别地，单侧重构恒等式已足以保证两侧重构。]

对偶对的存在迫使 $E$ 有限维，且两族自动成为带显式界的框架；迹恒等式 $ sum_(i in I) lr(chevron.l Phi_i, Psi_i chevron.r) = "dim" E $ 成立。例如 $bb(R)^2$ 中的冗余框架 $(e_0, e_1, e_1)$ 有无穷多个对偶 $(e_0, t e_1, (1 - t) e_1)$，$t in bb(R)$。

设 $f : bb(N) -> M$ 为取值于幺半群的序列，降积 $f(i) f(i-1) dots f(j+1)$ 满足上链恒等式，且当各因子可逆时降积可逆。设 $M$ 为可逆算子，定义度量扭曲伴随 $ Lambda^(dagger_M) = M^(-1) Lambda^* M $，它满足复合规则并可由无除法的交织条件刻画。若 $M$ 严格正，则 $(x, y) mapsto lr(chevron.l x, M y chevron.r)$ 给出形变内积；此时 $B$ 可写成扭曲 Gram 分解 $B = Omega^(dagger_M) Omega$（$Omega$ 可逆），当且仅当 $B$ 是 $M$-自伴、可逆且 $M$-非负的，并且 $M B$ 严格正。

设 $E$ 为有限维复内积空间。$n$ 次外幂上有典范 Hermite 内积，使
$ lr(chevron.l v_1 and dots and v_n, w_1 and dots and w_n chevron.r) = op("det")(lr(chevron.l v_j, w_i chevron.r)) $。
正交归一基诱导出由 $n$ 元子集标号的外幂正交归一基，等距线性映射诱导的外幂保持内积与范数，分解向量由其与所有外积向量的内积唯一确定。由此得到 Hadamard 不等式 $ norm(v_1 and dots and v_n) <= product_i norm(v_i) $，而平行多面体的 $p$ 维 Hausdorff 测度等于其 Gram 行列式的平方根。

设 $U$ 有限维，$V$ 有正交投影。二者的不交因子是正弦嵌入 $x mapsto P_(V^perp) x$ 的几何 Jacobi 行列式，不交角为其反正弦。它不超过 $1$，为零当且仅当 $U$ 与 $V$ 有非零交，为 $1$ 当且仅当二者正交；它关于 $U$、$V$ 对称，并等于主夹角正弦之积。实外积满足
$ norm(u_0 and dots and u_(p-1) and v_0 and dots and v_(q-1)) = norm(u_0 and dots and u_(p-1)) norm(v_0 and dots and v_(q-1)) sin Upsilon(U, V) $，
其中 $U$、$V$ 分别为两族向量张成的子空间。把复空间视为实空间时，实化像的不交因子是原不交因子的平方，Gram 行列式变为复 Gram 行列式模长的平方。

== 数值半径正交、算子压缩与算子凸性

设 $H$ 为复 Hilbert 空间，$cal(B)(H)$ 为其上有界线性算子代数。算子 $T$ 的数值半径为 $w(T) = sup_(norm(x) = 1) abs(lr(chevron.l T x, x chevron.r))$。称 $A$ 与 $B$ 数值半径正交，若对一切标量 $c$ 都有 $w(A + c B) >= w(A)$；若对一切 $c$ 还有 $w(A + c B) = w(A) + abs(c) w(B)$，则称二者强数值半径正交。这两种关系对标量倍、伴随以及酉共轭均不变，并可定义在方阵上。

#theorem[自伴与正规情形][设 $A, B$ 为自伴算子，则 $A$ 与 $B$ 数值半径正交当且仅当它们在 Birkhoff--James 意义下正交，即对一切标量 $c$ 有 $norm(A + c B) >= norm(A)$。若 $A$ 为正规算子且 $w(A) = norm(A)$，则强数值半径正交蕴含强 Birkhoff--James 正交。]

#proof[自伴算子的数值半径等于其范数，故第一个断言由范数在实标量下的凸性得到；复标量可分解为实部与虚部并用数值半径的平移不变性处理。后一断言取达到范数的近似单位向量列即可。]

一般情形可用向量列刻画：$T$ 与 $A$ 数值半径正交，当且仅当对每个角度 $theta$ 存在单位向量列 $x_n$，使 $abs(lr(chevron.l T x_n, x_n chevron.r)) -> w(T)$ 且 $lr(chevron.l A x_n, x_n chevron.r) -> 0$。若还有 $norm(A^* x_n) -> 0$，则得到强数值半径正交；对非零正规算子，这一条件也是充分的。在二维矩阵情形，若 $T^2 != 0$，则强数值半径正交等价于存在达到数值半径的单位向量 $x$ 使 $A^* x = 0$；秩一幂零矩阵的情形则归结为两向量之间的内积比较。把数值半径正交关系限制到射影直线上，便得到数值半径正交图，酉共轭给出该图的自同构，矩阵与算子两种表述通过标准线性等价相互转移。

与正交性相对的一类问题是压缩。设 $V : X -> H$ 为等距线性映射，则 $V^* A V$ 称为 $A$ 到 $V(X)$ 的压缩。

#theorem[凸组合压缩与膨胀][设 $A_1, dots, A_n in cal(B)(H)$，且每个 $A_j$ 与 $A'_j$ 酉等价。若非负实数 $alpha_j$ 满足 $sum_j alpha_j = 1$，则凸组合 $sum_j alpha_j A'_j$ 酉等价于直和算子 $plus.o.big_j A_j$ 在某个闭子空间上的压缩。特别地，任意严格压缩算子都是某个无限重双边移位的等距压缩。]

#proof[对每个 $j$ 取实现酉等价的等距映射，把它们按权组合成直和空间中的等距映射，其值域的补空间给出所需闭子空间。严格压缩的情形由连续 Sz.-Nagy--Schäffer 构造得到。]

若算子 $A$ 的本质数值域包含半径为 $r$ 的开圆盘，则任何范数小于 $r$ 的可分 Hilbert 空间上的算子都是 $A$ 的等距压缩（Bourin 压缩定理），并且这种实现可在任意有限余维闭子空间内完成。把上述结论与酉算子的 Weyl--von Neumann 定理结合，可使任意酉算子或紧致的严格压缩族成为某个对角算子的等距压缩。

最后考虑函数演算。设 $J subset bb(R)$ 为凸集。称连续函数 $f$ 在 $J$ 上算子凸，若对任意自伴算子 $A, B$，其谱含于 $J$，以及 $v in [0, 1]$，有 $f(v A + (1 - v) B) <= v f(A) + (1 - v) f(B)$；类似地定义算子单调函数。

#theorem[算子 Jensen 不等式][设 $Phi : cal(B)(H) -> cal(B)(K)$ 为保单位元的正线性映射，$A$ 为自伴算子且谱含于凸集 $J$，$f$ 在 $J$ 上算子凸。则 $f(Phi(A)) <= Phi(f(A))$。若 $V$ 为等距映射，则相应地有 $f(V^* A V) <= V^* f(A) V$。]

#proof[等距情形是保单位的正线性映射 $X |-> V^* X V$ 的特例，而一般情形由算子凸函数的积分表示与正映射对谱区间及函数演算的保持性推出。]

算子凸函数在 $J$ 上连续，并且是通常意义下的凸函数；常数、恒等函数、平方函数以及正半轴上的倒数函数都是算子凸的，而 $x |-> x^3$ 虽在正半轴上凸且单调，却不是算子凸的。算子单调函数则必为标量单调函数，并在正半轴上为凹函数；$x |-> x^p$ 对 $p in [0, 1]$ 算子单调。若 $0 < t < 1$，$f > 0$ 且 $f^t$ 在区间 $[m, M]$ 上凸，则引入幂弦算子
$ W_(f, t)(A) = lr(( frac(M bb(1) - A, M - m) f(m)^t + frac(A - m bb(1), M - m) f(M)^t )^(1/t)) $
可得到介于 $f(A)$ 与割线 $a_f A + b_f bb(1)$ 之间的一串精细不等式。对幂函数 $x^r$，$r in (-infinity, 0) union (1, infinity)$，割线与幂函数之比在 $[m, M]$ 上的上确界恰为广义 Kantorovich 常数 $K(m, M, r)$，而差的上确界由加法常数 $C(m, M, r)$ 给出；由此得到 Furuta 型保序幂不等式 $A^r <= K(m, M, r) B^r$ 及其加法版本。

作为上述谱方法的来源，考虑有限样本的特征族 $phi_i in H$。其经验协方差算子 $C = frac(1, n) sum_i R_(phi_i)$（其中 $R_(phi_i)$ 为秩一算子 $x |-> lr(chevron.l x, phi_i chevron.r) phi_i$）自伴、正且秩不超过 $n$；在中心化条件 $sum_i phi_i = 0$ 下秩不超过 $n - 1$，非零特征向量均在特征族张成中。设 $K = (lr(chevron.l phi_i, phi_j chevron.r))$ 为 Gram 矩阵，$J$ 为各元均为 $1/n$ 的平均矩阵，则双中心化矩阵 $K - J K - K J + J K J$ 保持 Hermite 对称性与半正定性，其非零特征向量的坐标和为零。

#proposition[Gram 矩阵与协方差算子的谱对应][若 $K alpha = n lambda alpha$，则 $sum_i alpha_i phi_i$ 是 $C$ 的特征向量，特征值为 $lambda$；反之，$C$ 的非零特征值与 $K$ 的非零特征值经同一对应相互转换。]

#proof[由 $norm(sum_i beta_i phi_i)^2 = beta^T K beta$ 把算子特征方程化为 Gram 矩阵的二次型方程，再对 $K alpha = 0$ 的部分作直和分解。]

取双中心化 Gram 矩阵的正特征值及相应特征向量作适当归一化，即得 $H$ 中的一组标准正交族，这正是核主成分分析的特征函数；对标准正交族 $v_1, dots, v_N$，量 $norm(z)^2 - sum_j abs(lr(chevron.l z, v_j chevron.r))^2$ 等于 $z$ 到其张成子空间的正交投影残差的平方，故非负，且为零当且仅当 $z$ 属于该张成子空间。

== 算子范数等距、秩一酉生成元与可伸缩框架

设 $H$ 为复 Hilbert 空间，$cal(B)(H)$ 为其上有界算子代数，$T$ 的伴随记作 $T^*$。称 $u in cal(B)(H)$ 为极大部分等距，若 $u^* u = 1$ 或 $u u^* = 1$，即 $u$ 是等距算子或余等距算子。极大部分等距必为部分等距，即 $u u^* u = u$；其伴随仍是极大部分等距，范数不超过 $1$，非平凡空间上恰为 $1$。酉算子亦然。$ell^2(bb(N), bb(C))$ 上的单侧右移是非酉的极大部分等距，$bb(C)^2$ 上到第一坐标向量的秩一投影则不是极大部分等距。

#theorem[Halmos 问题 107 与 Russo–Dye 定理][$cal(B)(H)$ 的闭算子范数单位球的极点恰为极大部分等距；并且该闭单位球等于酉算子实凸包的算子范数闭包。]

#proof[把极点写成两个压缩算子的平均即见它是部分等距，再由极大性得 $u^* u = 1$ 或 $u u^* = 1$；反向可直接验证。Russo–Dye 部分先处理范数严格小于 $1$ 的算子，再取闭包。]

于是，把酉算子送入闭单位球的实线性连续映射是压缩；自身与逆都如此、或双向保持极大部分等距的实线性双连续双射是算子范数等距。

设 $E$ 为（不必完备的）复内积空间。算子 $T$ 称为反自伴的，若 $lr(chevron.l T x, y chevron.r) = - lr(chevron.l x, T y chevron.r)$ 对所有 $x, y in E$ 成立；反自伴算子构成实 Lie 子代数。对 $a, b in E$ 令
$ t(a, b) c = lr(chevron.l a, c chevron.r) b - lr(chevron.l b, c chevron.r) a $，
并记 $omega(a, b) = op("Im") lr(chevron.l b, a chevron.r)$，$H(a, b) = sqrt(norm(a)^2 norm(b)^2 - abs(lr(chevron.l a, b chevron.r))^2)$，$G(a, b) = sqrt(H(a, b)^2 + omega(a, b)^2)$。当且仅当 $a = 0$ 或 $b = k a$（$k in bb(R)$）时 $t(a, b) = 0$，两个基本生成元的换位子仍由同一公式给出。

#theorem[基本生成元的谱分解与指数公式][若 $H(a, b) != 0$，则 $t(a, b)$ 被三次多项式 $X (X^2 + 2 i omega X + H^2)$ 零化，其非零特征值为 $-i (G + omega)$ 与 $i (G - omega)$，相应的谱投影 $P_0, P_1, P_2$ 满足 $P_0 + P_1 + P_2 = 1$；若 $H(a, b) = 0$ 而 $t(a, b) != 0$，则零化多项式为 $X (X + 2 i omega)$。对每个实数 $s$，$exp(s t(a, b))$ 由这些谱投影写成闭式，当 $omega = 0$ 时化为 Rodrigues 旋转公式，并且总是保持内积。]

#proof[在 $a, b$ 张成的二维子空间上直接计算即得零化多项式与特征值，谱投影由 Lagrange 插值给出；指数的闭式由谱分解逐项取幂级数得到。]

因此在完备空间上 $exp(s t(a, b))$ 是酉算子。极小多项式也随之确定：$H(a, b) != 0$ 且 $a, b$ 张成全空间时为 $X^2 + 2 i omega X + H^2$，否则为三次多项式；共线而 $a$ 张成全空间时为 $X + 2 i omega$。有限维时，反自伴算子 Lie 代数借助标准正交基同构于反自伴矩阵 Lie 代数，并由 $n^2$ 个基本生成元生成。

在完备 Hilbert 空间上，对正算子 $A, B$ 可定义 Anderson–Duffin 平行和 $A : B$ 与加权算子几何平均 $A sharp_t B$（$t in [0, 1]$）。平行和由正则化算子的强算子极限给出，Vigier 单调收敛定理保证该极限存在；几何平均由可逆公式 $A^(1/2) (A^(-1/2) B A^(-1/2))^t A^(1/2)$ 经同一极限得到。它是正自伴算子，满足 $A sharp_0 B = A$、$A sharp_t A = A$、$A sharp_t B = B sharp_(1-t) A$，关于 $(A, B)$ 联合单调并保持公共下界；当 $0 < t < 1$ 时有积分表示
$ lr(chevron.l (A sharp_t B) x, x chevron.r) = frac(sin(pi t), pi) integral_0^infinity u^(t - 2) lr(chevron.l ((u A) : B) x, x chevron.r) dif u $，
在交换情形化为 $A^(1-t) B^t$。这些平均满足 Kubo–Ando 公理（保正、联合单调、正齐次、等距协变、幂等、直和相容、超可加与凹性），并可由 Ando 分块正性判据刻画。

有序超图由顶点集与若干有序超边组成；$m$-一致时每条超边是 $m$ 元组，其邻接张量在超边上取 $1$、其余取 $0$。给定模置换 $sigma$，记转置张量为 $T^sigma$。非负向量 $c$ 称为 $(T, sigma)$ 的 H 特征向量中心性向量，若它是 $T^sigma$ 在谱半径处的 H 特征向量。

#theorem[H 特征向量中心性的存在唯一性][设顶点集非空有限，$m >= 2$，$T$ 为非负 $m$ 阶张量，且 $T^sigma$ 的 Benson 有向图强连通。则存在唯一的单位球面 H 特征向量中心性向量，任意两个中心性向量互为正数倍，并且谱半径为正。]

强连通性可由 Benson 投影矩阵的正元素所诱导的有向图判断，并蕴含邻接张量的弱不可约性。三个顶点上的循环 $3$-一致超图强连通，其模反转张量的谱半径为 $1$，单位球面中心性向量为常向量 $3^(-1/3)$。

设 $Phi = (Phi_i)_(i in I)$ 为内积空间中的有限族。若存在非负实数 $c_i$ 使 $(c_i Phi_i)$ 成为 Parseval 框架，则称 $Phi$ 可伸缩；若可要求 $c_i > 0$，则称严格可伸缩。紧框架与 Parseval 框架都可伸缩；伸缩性对等距同构、指标重排、逐个非零重标及正交子空间的直和封闭。

#theorem[可伸缩框架的刻画][$Phi$ 可伸缩当且仅当恒等算子属于秩一算子 $x mapsto lr(chevron.l Phi_i, x chevron.r) Phi_i$ 所生成的非负实锥，严格可伸缩对应严格正的线性组合。在有限维情形，这又等价于存在非负权使对角缩放的 Gram 矩阵成为投影，也等价于把 $Phi$ 实现为某个正交投影值域中标准正交基的像。]

Farkas 型对偶给出另一种判据：$Phi$ 可伸缩当且仅当不存在对称算子 $Y$ 使每个 $op("Re") lr(chevron.l Phi_i, Y Phi_i chevron.r)$ 非负而 $op("tr") Y < 0$。二维实空间中，这等价于无论怎样选取符号 $epsilon_i$，都不能使全部 $epsilon_i Phi_i$ 落在同一开双锥内。极小可伸缩框架恰好是每个非负伸缩权都严格为正的框架，其伸缩权唯一；$n$ 维时其基数不超过 $n^2$，实情形不超过 $n(n+1)/2$，而 $bb(C)^2$ 中的四向量框架达到复界。伸缩权集凸闭，向量皆非零时伸缩集紧，到 $Phi$ 的框架距离在其中取到最小，最小者恰为规范 Parseval 框架。

== 算子–向量对应、约化密度矩阵与 Schmidt 分解

设 $H_1, K_1, H_2, K_2$ 为有限维复内积空间。四重张量积的中间两个因子可以典范地交换，得到线性等距同构
$ (H_1 times.o K_1) times.o (H_2 times.o K_2) tilde.eq (H_1 times.o H_2) times.o (K_1 times.o K_2) $
它把 $((h_1 times.o k_1) times.o (h_2 times.o k_2))$ 送到 $(h_1 times.o h_2) times.o (k_1 times.o k_2)$，并且对四个线性映射的四重张量积是自然的，对线性等距同构同样成立。取标准正交基后，$bb(C)^(d_1) times.o bb(C)^(d_2)$ 与 $bb(C)^(d_1 d_2)$ 之间有典范的线性等距同构，它把标准基向量的纯张量送到坐标单位向量。借助这一等同，双分量的向量可以写成矩阵，而矩阵又可以重新展开成标准基下的纯张量之和；下面反复使用的正是这一来回翻译。

#definition[算子–向量对应][
对 $d_A, d_B in bb(N)$，定义线性等距同构
$ Phi : op("Mat")_(d_A, d_B)(bb(C)) -> bb(C)^(d_A) times.o bb(C)^(d_B), quad Phi(M) = sum_i sum_j M_(i j) e_i times.o f_j $
其中 $lr((e_i))$ 与 $lr((f_j))$ 分别是两侧的标准正交基。
]

这一对应把矩阵的 Hilbert–Schmidt 内积变成张量积空间的内积，即
$ lr(chevron.l Phi(X), Phi(Y) chevron.r) = op("tr")(X^H Y) $
其逆把纯张量 $xi times.o eta$ 送到外积矩阵 $xi eta^T$，并满足交织关系
$ (X times.o Y) Phi(D) = Phi(X D Y^T) $
对单元素矩阵的取值公式以及连续线性映射的版本都是这些等式的直接改写。

$d$ 维最大纠缠态定义为
$ Omega_d = 1/sqrt(d) sum_i e_i times.o e_i in bb(C)^d times.o bb(C)^d $
当 $d > 0$ 时它是单位向量，且 $Phi^(-1)(Omega_d) = d^(-1/2) 1$；对任意矩阵 $X, Y$ 有
$ lr(chevron.l Omega_d, (X times.o Y) Omega_d chevron.r) = 1/d op("tr")(X Y^T) $

#definition[约化密度矩阵][
设 $psi in bb(C)^(d_A) times.o bb(C)^(d_B)$，并记 $D = Phi^(-1)(psi)$。定义 $psi$ 的左、右约化密度矩阵为
$ rho_A(psi) = D D^H, quad rho_B(psi) = D^T overline(D) $
其中上划线表示逐元素取复共轭。
]

两个约化密度矩阵都是半正定的，且 $op("tr")(rho_A(psi)) = norm(psi)^2$。它们刻画了只在一侧施加算子时的内积：
$ op("tr")(X_1^H X_2 rho_A(psi)) = lr(chevron.l (X_1 times.o 1) psi, (X_2 times.o 1) psi chevron.r) $
右约化密度矩阵满足关于 $Y_1, Y_2$ 的对称公式。特别地，$rho_A(Omega_d) = 1/d$。

取 $X_1 = X_2$ 即得二次型恒等式 $op("Re") op("tr")(X^H X rho_A(psi)) = norm((X times.o 1) psi)^2$，右约化密度矩阵同理。因此约化密度矩阵完整地记录了半范数 $X mapsto norm((X times.o 1) psi)$ 的取值，反之 Schmidt 分解中的正系数就是它的非零特征值的平方根。这两组事实分别是下面唯一性命题与满秩刻画的来源。

#theorem[Schmidt 分解][
设 $psi in bb(C)^(d_A) times.o bb(C)^(d_B)$。存在 $r <= op("min")(d_A, d_B)$、标准正交族 $xi_1, dots, xi_r in bb(C)^(d_A)$ 与 $eta_1, dots, eta_r in bb(C)^(d_B)$，以及严格正实数 $sigma_1, dots, sigma_r$，使得
$ psi = sum_(i=1)^r sigma_i xi_i times.o eta_i $
]
#proof[对矩阵 $D = Phi^(-1)(psi)$ 作奇异值分解，再把左右奇异向量分别看成 $bb(C)^(d_A)$ 与 $bb(C)^(d_B)$ 中的向量，即得所求分解。]

#proposition[Schmidt 系数的唯一性][
若 $psi$ 有两个这样的分解，则两组正系数作为多重集相同；特别地，项数 $r$ 只依赖于 $psi$，称为 $psi$ 的 Schmidt 秩。
]
#proof[正系数是 $D D^H$ 的正特征值的平方根，而 $D D^H$ 只依赖于 $psi$，故系数的多重集不变，两个分解之间至多相差指标的一个置换。]

称 $D = Phi^(-1)(psi)$ 的列空间为 $psi$ 的左 Schmidt 支集，右 Schmidt 支集由对称方式定义；零向量的支集是 $bot$。当 $d_A = d_B = d$ 时，称 $psi$ 具有满 Schmidt 秩，如果 $op("rank")(D) = d$。

向量 $v in bb(C)^(d_A)$ 属于左 Schmidt 支集，当且仅当存在 $w in bb(C)^(d_B)$ 使 $v = D w$；右支集有相应的刻画。若 $psi = sum_i sigma_i xi_i times.o eta_i$ 是 Schmidt 分解，则两个支集分别由 $xi_1, dots, xi_r$ 与 $eta_1, dots, eta_r$ 张成，而 $rho_A(psi)$ 与 $rho_B(psi)$ 的非零特征值都是 $sigma_1^2, dots, sigma_r^2$。

#theorem[满 Schmidt 秩的刻画][
设 $d_A = d_B = d$，$D = Phi^(-1)(psi)$。则 $psi$ 具有满 Schmidt 秩，当且仅当下列等价条件之一成立：$D$ 可逆；$rho_A(psi)$ 与 $rho_B(psi)$ 均可逆；两个状态半范数 $X mapsto norm((X times.o 1) psi)$ 与 $Y mapsto norm((1 times.o Y) psi)$ 都是定号的；左、右 Schmidt 支集均为全空间。
]
#proof[秩为 $d$ 等价于 $D$ 可逆，也等价于 $D D^H$ 与 $D^T overline(D)$ 可逆。半范数的定号性与支集等于全空间分别由这些矩阵的核为零推出。]

#example[最大纠缠态][
对每个 $d$ 维情形，$Omega_d$ 都具有满 Schmidt 秩。二维的最大纠缠态 $Omega_2$ 是纠缠的：它不等于任何形如 $xi times.o eta$ 的初等张量。
]

#proof[在 $Phi^(-1)(Omega_d) = d^(-1/2) 1$ 中单位矩阵的秩为 $d$，故 $Omega_d$ 具有满 Schmidt 秩，其 Schmidt 系数全为 $d^(-1/2)$。若 $Omega_2 = xi times.o eta$，则对应的矩阵 $d^(-1/2) 1$ 的秩为 $1$，与秩为 $2$ 矛盾。]

约化密度矩阵与 Schmidt 分解是同一组数据的两种呈现：前者给出 $X mapsto norm((X times.o 1) psi)$ 这一半范数的全部二次型取值，后者把这组取值拆成互相正交的项。满 Schmidt 秩正是这种拆分不出现零项、因而两侧支集都填满全空间的情形。

== 积分方程的算子理论

设 $(X, mu)$、$(Y, nu)$ 为 $s$-有限测度空间，标量域为 $bb(R)$ 或 $bb(C)$。对平方可积核 $K in L^2(X times.o Y, mu times.o nu)$，令 $cal(T)_K : L^2(Y, nu) -> L^2(X, mu)$ 由 $ (cal(T)_K u)(x) = integral_Y K(x, y) u(y) dif nu(y) $ 给出。由 Cauchy–Schwarz 不等式，纤维积分几乎处处存在且 $norm(cal(T)_K) <= norm(K)_(L^2)$。定义伴随核 $K^dagger (y, x) = overline(K(x, y))$ 与复合核 $ (K_1 diamond K_2)(x, z) = integral_Y K_1(x, y) K_2(y, z) dif nu(y) $，则 $cal(T)_(K_1 diamond K_2) = cal(T)_(K_1) compose cal(T)_(K_2)$，$cal(T)_K^* = cal(T)_(K^dagger)$，核复合满足次乘性并对伴随呈反同态。

#theorem[Hilbert–Schmidt 范数与紧性][若 $L^2(Y, nu)$ 可分，则对任一 Hilbert 基 $b$ 有 $E_b (cal(T)_K) = norm(K)_(L^2)^2$，从而 $norm(cal(T)_K)_(upright("HS")) = norm(K)_(L^2)$；特别地 $cal(T)_K$ 是紧算子。]

#proof[对基向量展开并用 Parseval 恒等式，再由 Tonelli 定理交换积分与求和；有限 Hilbert–Schmidt 能量蕴含紧性。]

当 $abs(z) norm(K)_(L^2) < 1$ 时，预解核 $R_(K, z) = sum_(n = 0)^infinity z^n K^(diamond (n + 1))$ 在 $L^2(X times.o X)$ 中收敛，并满足 $R_(K, z) - K = z (K diamond R_(K, z))$ 及其右乘形式；此时 $u - z cal(T)_K u = f$ 的唯一解为 $u = f + z cal(T)_(R_(K, z)) f$。

核 $K(x, y) = sum_(i in iota) overline(psi_i (y)) phi_i (x)$ 只含有限项时，算子 $u mapsto sum_(i in iota) lr(chevron.l psi_i, u chevron.r) phi_i$ 的值域含于 $lr(\{phi_i\})$ 的线性张成，故为有限秩紧算子，其伴随由互换两族向量得到。记 $A_(i j) = lr(chevron.l psi_i, phi_j chevron.r)$。

#theorem[退化核的代数化][方程 $ (I - z cal(T)_K) u = f $ 可解，当且仅当有限方程组 $ (1 - z A) c = (lr(chevron.l psi_i, f chevron.r))_(i in iota) $ 可解，其解由 $u = f + z sum_i c_i phi_i$ 给出。齐次方程的解空间与矩阵 $1 - z A$ 的核线性同构，因而有限维，且与伴随方程的解空间维数相等；$I - z cal(T)_K$ 可逆当且仅当 $op("det")(1 - z A) != 0$。]

#proof[把解写成 $f$ 与 $phi_i$ 的线性组合之和，取关于 $psi_i$ 的矩即得有限方程组；反之由矩的相容性验证重构的向量满足原方程。]

在一般 Banach 空间 $E$ 上，若 $T$ 紧且 $I - T$ 为单射，则 Fredholm 择一性断言 $I - T$ 可逆。Brakhage–Atkinson 扰动定理指出，若 $R (I - X) = I$ 且 $norm(R) norm((X - X_n) X_n) < 1$，则 $I - X_n$ 可逆，并给出其逆的范数界与后验误差估计 $norm(u - w) <= norm((I - X_n)^(-1)) norm((X - X_n) u)$；阈值的严格性由 $C([0, 1])$ 上的秩一算子见证。若 $K_n P = K_n$，则 Nyström 方程与投影配置方程的解集由 $w mapsto P w$ 与 $v mapsto g + K_n v$ 互相对应；当 $K_n$ 只依赖节点值时，配置方程化为矩阵方程 $ (1 - A) c = (g(t_i))_i $。

核 $K$ 称为 $[a, b]$ 上的前向 Volterra 核，若几乎处处 $p < omega$ 时 $K(p, omega) = 0$。前向核对复合与迭代封闭，伴随核则把前向核变为后向核。

#theorem[Tricomi 拟幂零性][对前向 $L^2$ Volterra 核 $K$ 与任意 $n in bb(N)$，有 $norm(cal(T)_K^(n + 2)) <= norm(K)_(L^2)^(n + 2) / sqrt(n!)$。因此 $cal(T)_K$ 拟幂零，谱为 $lr(\{0\})$，对任意 $z$ 算子 $I - z cal(T)_K$ 可逆，第二类方程 $cal(T)_K f + f = g$ 的唯一解为交错 Neumann 级数 $f = sum_(m = 0)^infinity (-1)^m cal(T)_K^m g$。]

#proof[对迭代核在三角域上逐次积分，得到阶乘型的界；由此级数对一切 $z$ 收敛。]

经典 Volterra 算子 $V$ 是以 $lr(\{y <= x\})$ 的指示函数为核的 $L^2([0, 1])$ 积分算子，$norm(V) = 2 / pi$，$V$ 不正规而 $V + V^*$ 为常数核算子；其迭代核为 $frac((x - y)^n, n!) lr(\{y <= x\})$，故 $norm(V^n) <= 1 / n!$。在 $C([a, b])$ 上，弱奇异算子 $ (T phi)(t) = g(t) integral_a^t (t - s)^(-alpha) phi(s) dif s $（$0 <= alpha < 1$）由 Arzelà–Ascoli 定理为紧算子，有限个之和亦然；由子区间上的压缩论证，齐次方程只有零解，故由 Fredholm 择一性，非齐次方程对每个连续右端唯一可解。

半直线上的因果卷积 $ (f * g)(x) = integral_0^x f(y) g(x - y) dif y $ 满足交换律与结合律，并在 $L^1([0, infinity))$ 上有 $norm(f * g)_1 <= norm(f)_1 norm(g)_1$。若 $integral_0^infinity phi < 1$，则 Neumann 级数 $psi = sum_(n = 0)^infinity phi^{*(n + 1)}$ 属于 $L^1([0, infinity))$，满足 $psi = phi + psi * phi$，且在非负可积解中唯一；临界情形 $phi(x) = e^(-x)$ 则无这样的解。对局部有界非负可测的 $g, f$，$u = g + g * psi_f$ 是更新方程 $u = g + u * f$ 的唯一局部有界解。交错级数 $rho_f = sum_(n = 0)^infinity (-1)^n f^{*(n + 1)}$ 给出反卷积 $rho_f + rho_f * f = f$；若 $f$ 非负可积且 $rho_f$ 几乎处处非负，则 $rho_f$ 严格次临界，而 $f$ 恰为 $rho_f$ 的预解核。

函数与符号测度的因果卷积保持右连续性，并满足 Stieltjes 分部积分公式 $ (K * dif eta)(t) - K(0)(eta(t) - eta(0)) = (eta * dif K)(t) - eta(0)(K(t) - K(0)) $；符号测度卷积构成交换结合代数，全变差次乘。有限区间上的加权范数 $norm(f)_(beta, T) = sup_(t in [0, T]) e^(-beta t) abs(f(t))$ 满足 $norm(f * mu)_(beta, T) <= norm(f)_(beta, T) integral_([0, T]) e^(-beta s) dif abs(mu)(s)$，右端在 $abs(mu)(lr(\{0\})) = 0$ 时随 $beta -> infinity$ 趋于零，由此得到右连续轨道上的压缩不动点与符号测度预解式的存在唯一性。

核 $k$ 称为在 $[0, T]$ 上正型，若对 $[0, T]$ 上连续的 $psi$ 有 $0 <= integral_0^T psi(t) integral_0^t k(t - s) psi(s) dif s dif t$。正型核的锥对加法与非负数乘封闭，帐篷核 $k_a (t) = max(a - abs(t), 0)$、非负常数核、衰减指数核及其非负线性组合均为正型；Halanay 判据断言，若 $k$ 在 $(0, infinity)$ 上二阶连续可微且 $k >= 0$、$k' <= 0$、$k'' >= 0$，则 $k$ 正型，而负常数核不是。

最后，平移不变的上限 Volterra 变换 $u(x) mapsto u(x) - integral_x^s K(x - sigma) u(sigma) dif sigma - K(x - s) theta$ 与核为 $k$ 的变换互逆，当且仅当 $K - k = K * k$。线性核 $K(z) = overline(K) z$ 的逆核为 $k(z) = sqrt(overline(K)) sin(sqrt(overline(K)) z)$，由此得到 $C([0, s]) times bb(R)$ 上的线性同构及耦合 $H^1$ 能量的一致界。
#context metadata(counter(page).get().first()) <pages>
