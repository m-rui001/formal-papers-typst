== 各向异性 Trudinger $G$-函数与 Orlicz–Sobolev 空间

设 $E$ 为实内积空间。本节的生成函数取如下形式。

#definition[Trudinger $G$-函数][
称 $phi : E -> bb(R) union {+infinity}$ 为扩值 Trudinger $G$-函数，若 $phi >= 0$，$phi(0) = 0$，$phi(-x) = phi(x)$，其上方图在 $E times bb(R)$ 中是凸集，当 $norm(x) -> infinity$ 时 $phi(x) -> +infinity$，并且 $phi$ 在以 $0$ 为心的某个闭球上有上界。处处取有限值的此类函数称为有限值 Trudinger $G$-函数，此时 $phi$ 在 $E$ 上凸且连续。其共轭（Legendre–Fenchel 互补函数）定义为
$ phi^star (y) = sup_(x in E) (lr(chevron.l x, y chevron.r) - phi(x)) $。
称 $phi$ 满足各向异性 $Delta_2$-条件，若存在 $C > 0$ 使 $phi(2x) <= C phi(x) + 1$ 对所有 $x in E$ 成立。
]

#lemma[基本性质][
设 $phi$ 为 Trudinger $G$-函数。则对 $a, b >= 0$ 有 $phi(a x) + phi(b x) <= phi((a + b) x)$；Fenchel–Young 不等式 $lr(chevron.l x, y chevron.r) <= phi(x) + phi^star(y)$ 成立；$y in partial phi(x)$ 当且仅当 $phi(x) + phi^star(y) = lr(chevron.l x, y chevron.r)$；存在 $C > 0$ 使 $C norm(x) <= phi(x) + 1$；若 $y in partial phi(x)$，则 $lr(chevron.l y, x chevron.r) <= phi(2x)$，而在可微情形有 $lr(chevron.l nabla phi(x), x chevron.r) >= 0$。
]

#proof[沿射线的超可加性是凸性与 $phi(0) = 0$ 的改写，Fenchel–Young 不等式与 Fenchel 等式由共轭的定义直接得到；强制性由 $phi$ 在原点附近有界与在无穷远发散推出；次梯度估计由 Fenchel 等式与沿射线的超可加性合并而得。]

#theorem[共轭的稳定性][
若 $E$ 完备且 $phi$ 为扩值 Trudinger $G$-函数，则 $(phi^star)^star = phi$，并且 $phi^star$ 仍是扩值 Trudinger $G$-函数。若 $E$ 有限维而 $phi$ 为有限值 $G$-函数，则 $phi^star$ 处处有限当且仅当 $phi$ 超线性，即 $norm(x) -> infinity$ 时 $phi(x) / norm(x) -> +infinity$；此时实值共轭仍为有限值 $G$-函数，实值双共轭公式成立。
]

#proof[双共轭公式即 Fenchel–Moreau 定理，其前提由强制性所保证的下半连续性给出；共轭的 $G$-函数性质由 Fenchel–Young 不等式与凸性逐条验证；有限维时的等价性是凸函数在无穷远处的增长与其共轭有限性之间的对偶。]

满足各向异性 $Delta_2$-条件的扩值 $G$-函数必处处有限，且该条件可以迭代：对任意 $c in bb(R)$ 存在 $K > 0$ 与 $M >= 0$ 使 $phi(c x) <= K phi(x) + M$。若有限值 $G$-函数 $phi$ 的扩值共轭满足 $Delta_2$-条件，则 $phi$ 超线性，实值共轭为有限值 $G$-函数并满足 $Delta_2$-条件。在有限维且 $phi$ 在 $0$ 之外严格为正时，各向异性 $Delta_2$-条件等价于经典的外 $Delta_2$-条件；这一附加假设不可省，$x |-> 100 (max(abs(x) - 1, 0))^2$ 满足外 $Delta_2$-条件却不满足各向异性 $Delta_2$-条件，因为它在 $[-1, 1]$ 上为零。径向例子来自 $N$-函数：若 $Phi$ 为 $bb(R)$ 上的 $N$-函数，则 $x |-> Phi(norm(x))$ 是有限值 Trudinger $G$-函数；特别地，$x |-> frac(1, 2) norm(x)^2$ 全局 Fréchet 可微，在共轭下自对偶，并以常数 $4$ 满足 $Delta_2$-条件。

#definition[各向异性 Orlicz 模与 Luxemburg 范数][
设 $(alpha, mu)$ 为测度空间，$u : alpha -> E$ 强可测。定义模 $rho_phi(u) = integral phi(u(x)) dif mu$ 与 Luxemburg 半范数
$ norm(u)_phi = inf lr(\{ r > 0 | rho_phi(u / r) <= 1 \}) $。
满足 $norm(u)_phi < infinity$ 的几乎处处等价类构成各向异性 Orlicz–Luxemburg 空间 $L^phi(alpha, mu; E)$。
]

#theorem[完备性与 Hölder 对偶][
$L^phi(alpha, mu; E)$ 在 $norm(dot)_phi$ 下是 Banach 空间，此结论不需要任何 $Delta_2$-条件。若 $phi^star$ 处处有限且其实值代表为有限值 $G$-函数，则对 $u in L^phi$ 与 $v in L^(phi^star)$，映射 $x |-> lr(chevron.l u(x), v(x) chevron.r)$ 可积，且
$ abs(integral lr(chevron.l u(x), v(x) chevron.r) dif mu) <= 2 norm(u)_phi norm(v)_(phi^star) $。
此外，$L^phi$ 中的元素在任何有限测度集上可积，其 $L^1$ 范数有只依赖于 $phi$ 的定量上界。
]

#proof[完备性由 Riesz–Fischer 型论证给出；Hölder 不等式由 Fenchel–Young 不等式与标准化估计 $rho_phi(u / norm(u)_phi) <= 1$ 积分得到；$L^1$ 嵌入则是强制性的直接后果。]

#theorem[Poincaré–Wirtinger 不等式][
设 $phi$ 为有限值 Trudinger $G$-函数，$T > 0$，$u$ 在 $[0, T]$ 上绝对连续且 $u' in L^phi((0, T); E)$。记 $overline(u) = frac(1, T) integral_0^T u(s) dif s$ 及 $tilde(u)(t) = u(t) - overline(u)$。则
$ integral_0^T phi(tilde(u)(t)) dif t <= integral_0^T phi(T u'(s)) dif s $；
并且存在只依赖于 $phi$ 的常数 $C_"PW" > 0$，使 $norm(tilde(u)(t)) <= C_"PW" max(T, 1) norm(u')_(phi, (0, T))$ 对所有 $t in [0, T]$ 成立。
]

#proof[把 $tilde(u)(t)$ 写成导数按非负核（总质量为 $1$）的加权平均，对凸函数应用 Jensen 不等式即得模不等式；一致 $L^infinity$ 估计由强制性与 $u'$ 的 Luxemburg 范数的定义推出。]

在有限维的 $E$ 上，连续且弱导数属于 $L^phi$ 的路径构成各向异性 Orlicz–Sobolev 空间 $W^(1, phi)([0, T], E)$，它是 Banach 空间并含有非零常值路径。周期条件 $u(0) = u(T)$ 给出闭子空间 $W_T^(1, phi)$；在零均值周期路径上，导数的 Luxemburg 范数与完整 Sobolev 范数等价。若 $phi$ 超线性，则范数有界的序列在 $[0, T]$ 上有一致收敛子列；当 $G$ 的共轭处处有限时，其实值共轭自动超线性，故这一紧性结论同样适用于共轭函数。

辛结构给出另一类例子。在 $E = bb(R)^(2n)$ 上令 $J(q, p) = (p, -q)$。若有限值 $G$-函数 $G$ 满足 $G^star(J u) = G(u)$，则称 $G$ 为辛的；若存在 $K > 0$ 与 $C >= 0$ 使 $G^star(J u) <= G(K u) + C$，则称 $G$ 为半辛的。辛 $G$-函数的共轭仍为辛 $G$-函数且处处有限。对正定矩阵 $A$，$G_A(x) = frac(1, 2) lr(chevron.l A x, x chevron.r)$ 是 $G$-函数且 $G_A^star = G_(A^(-1))$；它是辛的当且仅当 $A$ 属于辛群，特别地，$mat(delim: "(", C, 0; 0, C^(-1))$（$C$ 对称正定）给出辛 $G$-函数，可分离势 $(q, p) |-> phi(q) + phi^star(p)$ 在 $phi^star$ 处处有限时亦然。半辛条件严格弱于辛条件：$x |-> norm(x)^2$ 是半辛的却不是辛的。对半辛 $G$ 与 $T > 0$，$J$ 诱导连续嵌入 $L^G((0, T); bb(R)^(2n)) -> L^(G^star)((0, T); bb(R)^(2n))$，其算子范数不超过 $K (C T + 1)$；配合 $omega[u, v] = integral_0^T lr(chevron.l J v(t), u(t) chevron.r) dif t$，空间 $L^G$ 成为无限维辛 Banach 空间。对周期路径 $u$，二次型 $integral_0^T lr(chevron.l J u'(t), u(t) chevron.r) dif t$ 有只依赖于 $G$ 与 $T$ 的下界，其主导常数为 $frac(2 K, T)$。

最后考虑对偶。$L^phi$ 中有界可测元素的闭线性包记为 $E^phi$，其元素恰可用有界元素按范数逼近；在有限测度空间上，若 $phi$ 满足各向异性 $Delta_2$-条件，则 $E^phi$ 与整个 $L^phi$ 重合。若 $u$ 强可测且对所有 $psi in L^infinity(mu)$ 满足 $abs(integral lr(chevron.l u, psi chevron.r) dif mu) <= K norm(psi)_(L^phi)$，则 $u in L^(phi^star)$ 且 $norm(u)_(phi^star) <= K$。当 $E$ 有限维且 $T > 0$ 时，$E^phi(0, T)$ 可分；于是 $L^(phi^star)(0, T)$ 中任何有界列都有弱星收敛子列，其极限由对 $E^phi$ 上连续线性泛函的向量值测度 Radon–Nikodym 表示给出。周期 Sobolev 空间上的完整范数则等价于 $norm(overline(u)) + norm(u')_phi$。
