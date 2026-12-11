== 迭代循环圈积与对称群的 Sylow 子群

设群 $Q$ 作用于集合 $X$，$D$ 为群，并给定置换表示 $phi : D -> op("Perm")(Lambda)$。置换圈积 $D op("wr") Q$ 的元素是偶对 $(f, q)$，其中 $f : X -> D$ 而 $q in Q$，乘法由 $Q$ 在 $X$ 上的作用决定。它在 $X times Lambda$ 上有自然的非本原作用：$q$ 置换各个块 $lr(\{x\} times Lambda)$，而 $f(x)$ 经由 $phi$ 在第 $x$ 块内部作置换。若 $Q$ 在 $X$ 上忠实、$Lambda$ 非空且 $phi$ 单射，则该作用忠实，从而给出单同态 $D op("wr") Q arrow.r.hook op("Perm")(X times Lambda)$。取 $Q$ 为 $p$ 阶循环群并令其正则作用于 $bb(Z)/p bb(Z)$，反复作圈积便得到下面的对象。

#definition[迭代循环圈积][设 $p >= 1$。递归地令 $W_(p, 0) = 1$，$W_(p, r+1) = W_(p, r) op("wr") C_p$，其中 $C_p$ 正则作用于 $bb(Z)/p bb(Z)$。称 $W_(p, r)$ 为深度 $r$ 的迭代循环圈积。]

#theorem[阶与忠实置换表示][对任意 $p >= 1$ 与 $r in bb(N)$，有
$ abs(W_(p, r)) = p^(sum_(k < r) p^k) $
并且存在单同态
$ W_(p, r) arrow.r.hook op("Perm")("Fin"(p^r)) $。
当 $p >= 2$ 时，指数是几何级数：$(p - 1) sum_(k < r) p^k = p^r - 1$。]

#proof[单步圈积的阶为 $abs(D)^p p$，对 $r$ 归纳即得阶的公式。置换表示由单步的非本原作用与块基数的规范同构 $bb(Z)/p bb(Z) times "Fin"(p^r) tilde.eq "Fin"(p^(r+1))$ 逐层复合而成，忠实性则由上述单步忠实性逐层归纳得到。]

现在设 $ell$ 为素数，把 $d$ 写成 $ell$ 进制展开 $d = sum_r a_r ell^r$，其中 $0 <= a_r < ell$。对每个 $r$ 取 $a_r$ 个互不相交的块，每块含 $ell^r$ 个点，这些块恰好铺满 $d$ 个点。令
$ P_(ell, d) = product_r W_(ell, r)^(a_r) <= op("Perm")(d) $，
其中每个因子只在自己所属的块上作用，块之间互不干扰。

#theorem[对称群的 Sylow 子群][设 $ell$ 为素数，$d in bb(N)$。则 $P_(ell, d)$ 是 $op("Perm")(d)$ 的 Sylow $ell$-子群，其阶为
$ abs(P_(ell, d)) = ell^(v_ell(d!)) = ell^((d - sum_r a_r) / (ell - 1)) $。
特别地，当 $d = ell^r$ 时只有最高位数字非零，故 $P_(ell, ell^r)$ 就是 $W_(ell, r)$ 在 $op("Perm")(ell^r)$ 中的一个拷贝。]

#proof[由阶的公式，$abs(W_(ell, r)) = ell^((ell^r - 1) / (ell - 1))$，因而 $abs(P_(ell, d)) = ell^(sum_r a_r (ell^r - 1) / (ell - 1))$。Legendre 的数字和公式 $(ell - 1) v_ell(d!) = d - sum_r a_r$ 表明这正是 $ell$ 在 $d!$ 中的最高幂次，所以 $P_(ell, d)$ 是 Sylow 子群。]

Sylow 子群的指数只依赖于群的阶，这一点可以整理成与具体构造无关的表述。

#theorem[Sylow 指数的互素性][设 $G$ 为有限群，$abs(G) > 1$。对 $abs(G)$ 的每个素因子 $ell$ 任取 Sylow $ell$-子群 $P_ell$，则
$ [G : P_ell] = abs(G) / ell^(v_ell(abs(G))) $。
这些指数的最大公因子等于 $1$，因此存在整数 $b_ell$ 使
$ sum_ell b_ell [G : P_ell] = 1 $。]

#proof[指数公式直接由 Sylow 子群的阶得到。若某个素数 $q$ 整除所有指数，则取 $ell = q$，得到 $q$ 整除 $[G : P_q]$，与 $q$ 不整除 $abs(G) / q^(v_q(abs(G)))$ 矛盾。有限个最大公因子为 $1$ 的整数于是有整数线性组合等于 $1$。]

下中心列的深度由一个一般事实控制：若 $K subset.eq gamma_(m-1)(H)$，则对每个 $r$ 有 $gamma_r(K) subset.eq gamma_((r+1) m - 1)(H)$。对圈积而言，终止性来自 $p$-中心滤链：若 $D$ 带有长度 $c$ 的正规滤链 $F_0 = D supset.eq F_1 supset.eq ...$，满足 $lr([F_i, D]) subset.eq F_(i+1)$ 且 $F_i^p subset.eq F_(i+1)$，则 $D op("wr") C_p$ 带有长度 $p c$ 的同类滤链。非平凡性则由显式构造的迭代换位子序列给出：从基群第 $0$ 坐标的元素出发反复取换位子，若 $gamma_(c-1)(D) != 1$，则该序列在第 $p c - 1$ 步仍然非平凡，且它在第 $0$ 坐标上的取值遍历整个 $D$。

#theorem[Kaloujnine 幂零类定理][设 $p$ 为素数，$r >= 1$。则 $W_(p, r)$ 是幂零群，其幂零类恰为 $p^(r-1)$：下中心列的第 $p^(r-1)$ 项为 $1$，而第 $p^(r-1) - 1$ 项非平凡。]

#proof[对 $r$ 归纳。$W_(p, 1) tilde.eq C_p$ 的幂零类为 $1$。归纳步骤中，$p$-中心滤链给出 $W_(p, r+1)$ 的幂零类不超过 $p$ 倍于 $W_(p, r)$ 的幂零类，而非平凡性步骤给出同方向的下界，两相结合即得结论。]

#corollary[Sylow 子群的幂零类][设 $p$ 为素数，$r >= 1$，$alpha$ 为含 $p^r$ 个元素的有限集合。则 $op("Perm")(alpha)$ 的每个 Sylow $p$-子群都同构于 $W_(p, r)$，因而其幂零类为 $p^(r-1)$，下中心列在第 $p^(r-1)$ 项终止。]

#proof[上面构造的块乘积子群在 $d = p^r$ 时同构于 $W_(p, r)$，而同一素数的 Sylow 子群彼此共轭，故结论对任意 Sylow $p$-子群成立。]

例如 $p = 2$、$r = 2$ 时，$W_(2, 2)$ 是 $op("Perm")(4)$ 中的 8 阶二面体群，其幂零类为 $2$。深度 $r = 0$ 时 $W_(p, 0)$ 平凡，幂零类为 $0$，可见 $r >= 1$ 的假设不可省略。
