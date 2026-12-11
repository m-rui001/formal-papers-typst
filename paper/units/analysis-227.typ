== 巢代数、交换子空间格与幂零距离

设 $H$ 为完备的实或复 Hilbert 空间。$H$ 的闭线性子空间全体按包含关系构成完备格，其上确界为闭线性张成，下确界为交。记 $P^perp$ 为子空间 $P$ 的正交补，$E_P$ 为到 $P$ 的正交投影，则 $E_(P^perp) = 1 - E_P$，而 $P subset.eq Q$ 等价于 $E_P E_Q = E_P$。

#definition[子空间格、巢与巢代数][
  设 $cal(L)$ 为由 $H$ 的若干闭子空间组成的集合。若 $cal(L)$ 含有 $bot$ 与 $top$，对任意子集的上确界与下确界封闭，并且 $lr(\{ E_P | P in cal(L) \})$ 在强算子拓扑下为闭集，则称 $cal(L)$ 为 #emph[子空间格]；按包含关系全序的子空间格称为 #emph[巢]。对巢中元 $P$ 记 $P_- = sup lr(\{ Q in cal(L) | Q subset P, Q != P \})$，若恒有 $P_- = P$，则称该巢为 #emph[连续巢]。对任意闭子空间集合 $cal(L)$，令
  $ op("Alg") cal(L) = lr(\{ T in cal(B)(H) | forall P in cal(L), T(P) subset P \}) $
  并称之为 $cal(L)$ 的 #emph[巢代数]。
]

若 $cal(L) subset cal(L)'$，则 $op("Alg") cal(L)' subset op("Alg") cal(L)$。每个巢代数在算子范数下闭，在弱算子拓扑下闭，而且是自反的：若 $op("Lat") cal(S)$ 表示被算子族 $cal(S)$ 的每个成员保持不变的闭子空间所成的格，则 $op("Alg")(op("Lat")(op("Alg") cal(L))) = op("Alg") cal(L)$，并且 $cal(S) subset op("Alg") cal(L)$ 当且仅当 $cal(L) subset op("Lat") cal(S)$。当 $cal(L)$ 为巢时，每个 $E_P$ 本身属于 $op("Alg") cal(L)$，而取伴随把 $op("Alg") cal(L)$ 变为 $op("Alg") cal(L)^perp$，其中 $cal(L)^perp = lr(\{ P^perp | P in cal(L) \})$。这些结论在一般 Banach 空间上同样成立：巢代数对范数收敛封闭，且当 $norm(T) < abs(mu)$ 时，$mu - T$ 的预解式仍属于该代数。

#theorem[秩一算子的成员判据][
  设 $cal(L)$ 为 $H$ 上的巢，$x, y in H$，$x != 0$，并以 $x times.o y$ 表示算子 $z |-> lr(chevron.l z, y chevron.r) x$。则 $x times.o y in op("Alg") cal(L)$ 当且仅当存在 $P in cal(L)$，使 $x in P$ 且 $E_(P_-) y = 0$；等价地，$E_((P_x)_-) y = 0$，其中 $P_x = inf lr(\{ P in cal(L) | x in P \})$ 是 $x$ 的支撑子空间。若 $cal(L)$ 为连续巢，则条件化为 $P_x subset.eq hat(P)_y$，其中 $hat(P)_y = sup lr(\{ P in cal(L) | E_P y = 0 \})$；特别地，此时 $x times.o y in op("Alg") cal(L)$ 蕴含 $lr(chevron.l x, y chevron.r) = 0$。
]
#proof[秩一算子与投影相乘只在相应一侧压缩向量，即 $E_P (x times.o y) E_Q = (E_P x) times.o (E_Q y)$。把它与不变性的投影刻画 $E_(P^perp) T E_P = 0$ 合并，并注意 $P_-$ 与 $P$ 之间没有 $cal(L)$ 中的子空间，即得所述判据。]

#example[Volterra 巢][
  在 $H = L^2(bb(R))$ 上，对 $t in bb(R)$ 令 $V_t$ 为在 $(-infinity, t]$ 上几乎处处为零的函数所成的闭子空间。则 $cal(V) = lr(\{ bot, top \}) union lr(\{ V_t | t in bb(R) \})$ 是 $H$ 上的连续巢。
]
#proof[$E_(V_t)$ 是乘以区间 $(-infinity, t]$ 的示性函数，故该族全序，且对 $s < t$ 有 $sup_(s<t) V_s = V_t$、$inf_(s>t) V_s = V_t$，左右跳跃均为零。]

对巢 $cal(L)$ 的有限单调分割 $bot = P_0 subset.eq P_1 subset.eq ... subset.eq P_k = top$，记 $Delta_i = E_(P_i) - E_(P_(i-1))$，并令 $U(T) = sum_(i=1)^k E_(P_(i-1)) T Delta_i$、$D(T) = sum_(i=1)^k Delta_i T Delta_i$。任一算子可分解为 $T = U(T) + L(T) + D(T)$，其中 $U(T)$ 与 $L(T)^*$ 都属于 $op("Alg") cal(L)$，$D(T)$ 是块对角部分。

#theorem[连续巢的对角小步定理][
  设 $cal(L)$ 为 $H$ 上的连续巢，不要求 $H$ 可分。则对任意 $x, y in H$ 与 $epsilon > 0$，存在 $cal(L)$ 的有限分割，使其块对角部分满足 $norm(D(x times.o y)) < epsilon$。
]
#proof[由 $norm(D(x times.o y)) <= max_i norm(Delta_i x) norm(y)$，只需使每一步的 $norm(Delta_i x)$ 充分小；连续性 $P_- = P$ 保证在任一区间内还能插入新的分点，故有限次细分即可。]

若子空间格 $cal(L)$ 的投影两两交换，则称 $cal(L)$ 为 #emph[交换子空间格]；每个巢都是交换子空间格，正交对偶 $cal(L)^perp$ 仍属此类。有限集合生成的有限子格由其子集之交的上确界全体组成，它仍是有限交换子空间格；这些有限子格按包含关系构成有向族并穷尽 $cal(L)$，因而 $op("Alg") cal(L)$ 是相应巢代数的有向交。

#theorem[有限交换子空间格上的插值][
  设 $H$ 为复 Hilbert 空间，$cal(L)$ 为有限交换子空间格，向量 $x, y in H$。若 $y$ 属于 $op("Alg") cal(L) x$ 的闭包，则存在 $T in op("Alg") cal(L)$，使 $norm(T) <= 1$ 且 $T x = y$；对偶地，对 $op("Alg") cal(L)^perp$ 有相应的插值结论。
]
#proof[有限格生成的投影代数把 $H$ 分解为有限多个正交原子块，问题化为有限维情形；逐块选取部分等视并作修正，即可得到所需的压缩。]

最后考虑有限链。设 $bot = K_0 subset.eq K_1 subset.eq ... subset.eq K_n = top$ 为有限闭子空间链，记 $E_j = E_(K_j)$。对 $n > 0$ 与 $A in cal(B)(H)$，令 $d_n (A)$ 为 $A$ 到 $n$ 次幂零算子集合的算子范数距离。它非负、不超过 $norm(A)$，对 $A$ 是 $1$-Lipschitz 的，并具有正齐次性与酉不变性。

#theorem[Power–Arveson 距离公式][
  对 $n > 0$ 与 $A in cal(B)(H)$，
  $ d_n (A) = inf_K max_(0 <= j < n) norm((1 - E_j) A E_(j+1)) $
  其中下确界取遍 $H$ 上所有有限闭子空间链。
]
#proof[若每一步压缩均不超过 $c$，则向下的 Parrott 构造给出 $n$ 次幂零的 $N$ 使 $norm(A - N) <= c$，此为上界；反向不等式由任一 $n$ 次幂零算子在任意长度为 $n+1$ 的链上必有一步压缩为零得到。]
