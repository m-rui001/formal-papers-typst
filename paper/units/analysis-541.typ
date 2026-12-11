== 约束预解式、度量投影与椭圆拟变分不等式的罚逼近

设 $X$ 为实 Hilbert 空间，内积记为 $lr(chevron.l x, y chevron.r)$，范数记为 $norm(x)$。设 $K subset X$ 非空、闭且凸，$psi : X -> bb(R)$ 为凸下半连续泛函。对 $z in X$，二次正则化泛函
$ v |-> frac(1, 2) norm(v - z)^2 + psi v $
在 $K$ 上有唯一极小点。

#definition[约束预解式与度量投影][
上述唯一极小点记作 $"prox"_(K, psi) z$，称为 $z$ 关于 $(K, psi)$ 的#emph[约束预解式]；它等同于把 $psi$ 与 $K$ 的示性函数相加后取通常的近端算子。取 $psi = 0$ 时，$"prox"_(K, 0) z$ 就是 $z$ 到 $K$ 的#emph[度量投影]，记作 $P_K z$。
]

#theorem[变分刻画与强非扩张性][
$w = "prox"_(K, psi) z$ 当且仅当 $w in K$ 且对所有 $v in K$ 有
$ lr(chevron.l z - w, v - w chevron.r) <= psi v - psi w. $
特别地，$w = P_K z$ 当且仅当 $w in K$ 且 $lr(chevron.l z - w, v - w chevron.r) <= 0$ 对所有 $v in K$ 成立。映射 $z |-> "prox"_(K, psi) z$ 与 $z |-> P_K z$ 都是强非扩张的，因而是全局 $1$-Lipschitz 的；$K$ 中每一点都是 $P_K$ 的不动点，映射 $z |-> z - P_K z$ 也是强非扩张的。
]

#proof[
变分刻画是把极小化问题的一阶条件限制在凸集 $K$ 上。把 $z_1, z_2$ 对应的两个不等式相加并利用 $psi$ 的凸性，得到
$ norm(w_1 - w_2)^2 <= lr(chevron.l w_1 - w_2, z_1 - z_2 chevron.r), $
再由 Cauchy–Schwarz 不等式得 $1$-Lipschitz 性；投影与投影补的情形分别是 $psi = 0$ 的特例与同一不等式的改写。
]

约束预解式的变分刻画把凸约束与单调算子纳入同一个不等式框架，由此得到变分不等式的两种解概念。

#definition[第二类变分不等式与拟变分不等式的解][
设 $A : X -> X$，$f in X$。称 $u in K$ 是第二类变分不等式的解，若对所有 $v in K$ 有
$ lr(chevron.l f, v - u chevron.r) <= lr(chevron.l A u, v - u chevron.r) + psi v - psi u. $
若把 $psi v$ 换成依赖状态 $u$ 的项 $j(u, v)$，即要求
$ lr(chevron.l f, v - u chevron.r) <= lr(chevron.l A u, v - u chevron.r) + j(u, v) - j(u, u), $
则称 $u$ 是椭圆拟变分不等式的解。当 $psi = 0$ 时，前者就是以 $x |-> A x - f$ 为算子的 Stampacchia 变分不等式；当 $j$ 与第一个变量无关时，后者回到前者。
]

对任意步长 $gamma > 0$，$u$ 是第二类变分不等式的解，当且仅当它是近端梯度映射 $v |-> "prox"_(K, gamma psi)(v - gamma (A v - f))$ 的不动点。

#theorem[Sofonea–Matei 存在唯一性定理][
设约束集 $K^* subset X$ 非空、闭且凸（一般情形中它随状态由 $j$ 决定），$A : X -> X$ 为 $m$-强单调且 $M$-Lipschitz 的算子，$0 < m <= M$。设 $j : X times X -> bb(R)$ 对每个 $eta$ 关于 $v$ 凸且下半连续，关于 $eta$ 连续，并存在常数 $alpha < m$ 使四点交叉差分满足
$ abs(j(eta, v) - j(eta, u) - j(eta', v) + j(eta', u)) <= alpha norm(eta - eta') norm(v - u). $
则对任意 $f in X$，存在唯一的 $u in K^*$ 使
$ lr(chevron.l f, v - u chevron.r) <= lr(chevron.l A u, v - u chevron.r) + j(u, v) - j(u, u), quad v in K^*. $
$j$ 与状态无关的特例给出第二类变分不等式的存在唯一性。
]

#proof[
把两个解的变分不等式相减，强单调性给出 $m norm(u_1 - u_2)^2$ 的下界，而四点交叉差分估计给出不超过 $alpha norm(u_1 - u_2)^2$ 的上界；$alpha < m$ 迫使 $u_1 = u_2$。存在性借助近端梯度不动点刻画与罚逼近的先验估计得到。
]

为去掉约束集 $K^* subset K$，引入外罚方法。称 $G : X -> X$ 是约束对 $(K, K^*)$ 的#emph[罚算子]，若 $G$ 单调、全局 Lipschitz，并与约束相容：对 $u in K$、$v in K^*$ 有 $lr(chevron.l G u, v - u chevron.r) <= 0$，且 $K^*$ 中的成员由这族不等式刻画。给定 $lambda > 0$，相应的罚化算子为 $A_lambda u = A u + frac(1, lambda) G u$。

#theorem[Sofonea–Tarzia 罚逼近定理][
在上述假设下，设 $K^* subset K$，$G$ 是 $(K, K^*)$ 的罚算子，$lambda_n > 0$ 且 $lambda_n -> 0$，$f_n -> f$ 于 $X$。则对每个 $n$，罚拟变分不等式
$ lr(chevron.l f_n, v - u_n chevron.r) <= lr(chevron.l A u_n + frac(1, lambda_n) G u_n, v - u_n chevron.r) + j(u_n, v) - j(u_n, u_n), quad v in K, $
有唯一解 $u_n in K$，并且 $u_n$ 在 $X$ 中强收敛到目标拟变分不等式的唯一解 $u^* in K^*$。
]

#proof[
罚化算子仍强单调且 Lipschitz，故唯一可解性沿用存在唯一性定理。相容性使罚项在 $K^*$ 上消失；结合 $lambda_n -> 0$ 时的先验估计可得 $(u_n)$ 有界且为 Cauchy 列，其极限满足目标不等式，再由唯一性识别为 $u^*$。条件 $f_n -> f$ 用于把罚不等式中的数据换成目标数据。
]

一个具体例子是双投影罚算子 $G x = 2x - P_K x - P_(K^*) x$：它全局 $2$-Lipschitz，在 $K$ 上化为 $x |-> x - P_(K^*) x$，从而满足罚算子的全部条件。

定理中的两个条件都是严格的。在 $lr([0, 1]) subset bb(R)$ 上取 $A$ 为恒等算子与 $j(eta, v) = - eta v$，此时 $m = M = alpha = 1$，其余假设成立，但解不唯一。另一方面，取 $K = K^* = bb(R)$、$A$ 为恒等算子、$j = 0$、$lambda_n = frac(1, n + 1)$、$f = 0$ 以及不收敛的右端项序列 $f_n$，罚问题的解不再收敛到目标解。

#example[平面 Coulomb 型摩擦基准][
取 $X = bb(R)^2$ 与摩擦泛函 $j(eta, v) = frac(1, 2) norm(eta) norm(v)$。以 $(3/5, 4/5)$ 为参考单位力时，单位闭圆盘 $lr(\{ v | norm(v) <= 1 \})$ 上的拟变分不等式有显式解 $(6/25, 8/25) = frac(2, 5)(3/5, 4/5)$，可直接验证。在嵌套圆盘 $lr(\{ v | norm(v) <= 1 \}) subset lr(\{ v | norm(v) <= 2 \})$ 上，双投影罚算子给出唯一可解性与罚解的强收敛。
]
