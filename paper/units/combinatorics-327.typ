== 加权超图的 Scythe 算法

设 $V$ 为有限顶点集，$cal(P)(V)$ 为其幂集。$V$ 上的一个#emph[加权超图]是函数 $w : cal(P)(V) -> bb(N)$；$w(e)$ 称为 $e$ 的权，$w(V) := sum_(e in cal(P)(V)) w(e)$ 称为总权。若 $w(e) > 0$ 时必有 $abs(e) = r$，则称 $w$ 是 $r$-一致的。对 $T subset.eq V$，$T$ 的#emph[加权余度]定义为 $d_w(T) := sum_(e supset.eq T) w(e)$。给定顶点集 $I$，若每个正权边都不包含于 $I$，则称 $w$ 在 $I$ 上强独立。

#definition[$(K, tau)$-有界性][
  设 $K, tau > 0$。称 $r$-一致的 $w$ 是 $(K, tau)$-有界的，若对每个 $1 <= ell <= r$ 与每个 $ell$-元集 $T$ 都有
  $ d_w(T) abs(V) <= K tau^(ell - 1) w(V) $。
]

对 $r$-一致的 $w$ 作双计数可得 $sum_(abs(T) = j) d_w(T) = binom(r, j) w(V)$，特别地 $sum_(v in V) d_w(\{v\}) = r w(V)$。因此只要总权为正，就有顶点 $v$ 满足 $r w(V) <= abs(V) d_w(\{v\})$；把含 $v$ 的边全部置零后，$v$ 的余度变为零，而正余度顶点的个数严格减少，这正是下面算法的终止机制。下文以 $w_0$ 表示初始权，并记 $m(ell) := op("max")_(abs(T) = ell) d_(w_0)(T)$。

算法同时维护一个 $r$-一致权 $w$、一个 $(r-1)$-一致权 $a$、一个被删顶点集 $W$ 与一个指纹集 $S subset.eq I$，并取定上限 $"cap"(j) = floor(alpha thin "wt"(j))$，其中 $"wt"(j) = K tau^j w_0(V) / abs(V)$。称 $T$ 对 $a$ 是#emph[饱和]的，若 $1 <= abs(T) <= r - 1$ 且 $d_a(T) >= "cap"(abs(T))$。每一步取使 $d_w(\{v\})$ 最大的顶点 $v$。若 $v in S$，则对每条含 $v$ 的边 $e$ 把权 $op("min")(w(e), rho(e without \{v\}))$ 加到 $a(e without \{v\})$ 上，其中 $rho(f)$ 是 $f$ 的非空子集上 $"cap"(abs(T)) - d_a(T)$ 的最小值；随后把 $w$ 中含 $v$ 的边以及含某个对 $a$ 饱和的集合的边全部置零，并把 $v$ 加入 $S$。若 $v in.not S$，则只把含 $v$ 的边置零并把 $v$ 加入 $W$。当 $w(V) <= e_T$ 或 $a(V) >= a_T$ 时停止。

#lemma[加载步的权转移][
  设 $r >= 2$，$v in I$，$w$ 是 $r$-一致的且在 $I$ 上强独立，$a$ 是 $(r-1)$-一致的、在 $I$ 上强独立，并对每个 $1 <= abs(T) <= r - 1$ 满足 $d_a(T) <= "cap"(abs(T))$。对一列两两不同的边依次加载后所得的 $a'$ 仍满足这些条件，且 $a <= a'$ 逐点成立，并且
  $ a'(V) - a(V) <= sum_(e in cal(E), v in e) w(e) <= (a'(V) - a(V)) + sum_(e in cal(E)^*) w(e) $，
  其中 $cal(E)$ 是所处理的边，$cal(E)^*$ 是其中满足 $e without \{v\}$ 含有对 $a'$ 饱和的子集的那些边。
]

#proof[每一步加到 $e without \{v\}$ 上的权不超过 $rho(e without \{v\})$，故各余度仍不超过 $"cap"$；新增的正权集只有 $e without \{v\}$，它若包含于 $I$，则 $e = \{v\} union (e without \{v\})$ 也包含于 $I$，与 $w$ 的强独立性矛盾。两端不等式则由所加的权不超过 $w(e)$，以及饱和集的余度不小于 $"cap"$ 得到。]

#lemma[运行不变量][
  设 $w <= w_0$ 逐点成立，$w$ 中每个正权边都不含对 $a$ 饱和的集合，$a$ 满足上一引理的假设，$W inter I = emptyset$。从 $(w, a, W)$ 运行任意步数，输出 $(w^*, a^*, W^*, S^*)$ 满足 $w^* <= w_0$、$a <= a^*$、$W subset.eq W^*$，$a^*$ 仍满足上一引理的结论，$W^* inter I = emptyset$，$S^* subset.eq I$；若 $a(V) < a_T$ 则 $a^*(V) <= a_T + m(1)$；并且
  $ abs(S^*) r (e_T + 1) <= abs(V) lr(( a^*(V) - a(V) + sum_(T in cal(N)) m(abs(T) + 1) )) $，
  $ sum_(e subset.eq V without W^*) (w(e) - w^*(e)) <= a^*(V) - a(V) + sum_(T in cal(N)) lr(( m(abs(T) + 1) + m(abs(T)) )) $，
  其中 $cal(N)$ 是从 $a$ 到 $a^*$ 的过程中新变成饱和的集合。
]

除这些不变量外，过程至多运行 $abs(V)$ 步即停止；余度为零的顶点不会进入 $S^*$，输出只依赖于 $S$ 中余度为正的顶点，并且以所得的 $S^*$ 重新运行得到同一输出。

#theorem[加权 Scythe 算法的单次运行二分][
  设 $r >= 2$，$K, tau > 0$，$w_0$ 是总权为正的 $(K, tau)$-有界 $r$-一致加权超图，且
  $ tau < 1 / (16 (1 + 2 K op("max")(1, K))) $。令 $B_0 = 1 + 2 K op("max")(1, K)$，$M_0 = 16 thin 2^r thin K thin B_0$。则存在映射 $S, W : cal(P)(V) -> cal(P)(V)$ 与 $a : cal(P)(V) -> (cal(P)(V) -> bb(N))$，使得对每个使 $w_0$ 强独立的 $I$，都有 $S(I) subset.eq I$，
  $ abs(S(I)) <= (4 B_0 / r) tau abs(V) $，$W(S(I)) inter I = emptyset$，$a(S(I))$ 在 $I$ 上强独立，并且以下二者之一成立：
  $ abs(V without W(S(I))) <= (1 - 1 / (4 K)) abs(V) $；
  或者 $a(S(I))$ 的总权为正，且是 $(M_0, tau)$-有界的 $(r-1)$-一致加权超图。
]

#proof[取 $alpha = 16 thin 2^r thin B_0$，$e_T = floor(w_0(V) / 2)$，$a_T = ceil(tau w_0(V))$，从零权 $a$ 与空的 $W$ 出发运行 $abs(V)$ 步，终止性由正余度顶点数的严格下降保证。对 $(r-1)$-一致的 $a$ 有 $sum_T d_a(T) = 2^(r - 1) a(V)$，故饱和集上的 $m$ 之和不超过 $a(V) / (8 B_0)$，从而 $a^*(V) <= B_0 tau w_0(V)$。代入不变量的后两条即得 $abs(S)$ 的界以及权损失不超过 $w_0(V) / 4$；若 $a^*$ 未达到阈值，则后者与 $w^*(V) <= e_T$ 一起迫使 $abs(W^*) >= abs(V) / (4 K)$，若已达到阈值，则由 $"cap"$ 的取法知 $a^*$ 是 $(M_0, tau)$-有界的。]

两种情形分别对应于容器构造中的两种结局：要么被删去的顶点足够多，使剩余顶点集只占原顶点集的一个固定比例；要么权被大量转移到低一阶的一致加权超图上，而后者本身仍满足同样形式的余度界。
