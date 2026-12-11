== 枚举编码、扩张图码与折叠 Reed–Solomon 码

设 $A$ 为有限全序字母表，$A^n$ 为字母取自 $A$ 的定长 $n$ 的字的集合，其基数为 $|A|^n$，并且对取前缀、取尾、拼接与逐字母映射封闭。对字集 $S$ 与字 $p$，记 $N_S(p)$ 为 $S$ 中以 $p$ 为前缀的字的个数；它对 $S$ 单调，对 $p$ 的延长不增，并在 $S subset A^n$、$|p| < n$ 时满足分叉恒等式 $N_S(p) = sum_(a in A) N_S(p a)$。

#definition[Cover 枚举索引][
对 $S subset A^n$ 与 $x in A^n$，令
$ "idx"_S(x) = sum_(i < n) sum_(a in A, a < x_i) N_S(x_1 dots x_(i-1) a). $
]

#theorem[枚举编码的正确性][
对 $x in S$，"idx" 是字典序严格先于 $x$ 的码字个数；它在 $S$ 上严格保序且为单射，像恰为 $lr(\{0, dots, |S| - 1\})$。把 "idx" 写成 $ceil(op("log")_2 |S|)$ 位二进制串即得编码，按字母表次序逐坐标解码是它的逆，二者互为逆映射。
]

#proof[字典序严格先于 $x$ 的码字按第一个小于 $x_i$ 的字母分成不交的块，各块的大小正是求和式中的前缀计数。]

在常重特化中，二元字集 $W_(n, nu)$ 的基数为 $binom(n, nu)$，前缀计数为 $binom(n - |p|, nu - op("wt")(p))$（当 $op("wt")(p) <= nu$，否则为零），于是其 Cover 索引化为二项式之和。

设 $H$ 为 $bb(F)_2$ 上的 $C times V$ 校验矩阵。其 Tanner 图以变量点与校验点为两侧，$v$ 与 $c$ 相邻当且仅当 $H_(c v) != 0$。变量点度恒为 $d_V$、校验点度恒为 $d_C$ 时称 $H$ 双正则。若对每个满足 $|S| <= gamma_V |V|$ 的变量子集 $S$ 都有 $|Gamma(S)| >= (1 - delta_V) d_V |S|$，则称 $H$ 左扩张；对校验子集的对偶条件给出右扩张。没有校验点恰与 $S$ 中一个变量点相邻时，称 $S$ 为停止集。

#theorem[Sipser–Spielman 距离下界][
若 $H$ 左扩张且变量点度不超过 $d_V$，则码的最小距离有一个只依赖于 $gamma_V$、$delta_V$ 与 $d_V$ 的线性下界；双正则情形给出同类型的界。
]

#proof[非零码字的支撑是停止集。若停止集 $S$ 满足 $|S| <= gamma_V |V|$，则从 $S$ 发出的 $d_V |S|$ 条边落在至少 $(1 - delta_V) d_V |S|$ 个校验点上，当 $delta_V < 1/2$ 时平均度小于 $2$，于是某个校验点恰有一个邻点，矛盾。]

对 $gamma in F$ 与多项式组 $p_0, dots, p_(d-1)$，折叠 Wronskian 是 $d times d$ 矩阵 $lr(( p_s(gamma^r X) ))_(r, s)$ 的行列式，记作 $W_gamma(p)$；它按行列式的规律随列的变换变化，并在多项式组线性相关时恒为零。

#theorem[折叠 Wronskian 判别][
设 $p_0, dots, p_(d-1) in F[X]$ 的次数都小于 $K$。若 $t mapsto gamma^t$ 在 $lr(\{0, dots, K - 1\})$ 上单射，则 $W_gamma(p) != 0$ 当且仅当 $p_0, dots, p_(d-1)$ 在 $F$ 上线性无关。
]

#proof[$W_gamma(p)$ 的最高次项系数是各首项系数之积乘以 $s mapsto gamma^(op("deg") p_s)$ 的 Vandermonde 行列式；单射性使后者非零。]

单射条件不可省略：$gamma = 1$ 时 $1$ 与 $X$ 线性无关，而折叠 Wronskian 恒为零。设 $A_i$ 为分块求值矩阵 $lr(( h_s(gamma^(i m + j)) ))_(j < m, s < d)$。在 $1 <= d <= m$、$K <= m N$、$t mapsto gamma^t$ 在 $lr(\{0, dots, m N - 1\})$ 上单射且 $h_0, dots, h_(d-1)$ 线性无关、次数小于 $K$ 的假设下，子空间设计秩亏界给出
$ sum_(i < N) (d - op("rank") A_i) <= frac(d K, m - d + 1). $
这是因为 $W_gamma(h)$ 的次数小于 $d K$，而每个 $A_i$ 的秩亏都贡献若干个两两互异的一次因子 $X - gamma^(i m + j)$ 整除 $W_gamma(h)$。$m$-折叠 Reed–Solomon 码由次数小于 $K$ 的多项式在 $gamma^(i m + j)$ 处的求值按 $m$ 个一组分块得到，其线性代数列表译码以算子 $f mapsto sum_r A_r f(gamma^r X)$ 及消息空间中相对块距离小于 $eta$ 的开球为基础。

设 $omega$ 是 $c 2^mu$ 次本原单位根，$g != 0$。第 $i$ 层求值域是大小为 $c 2^i$ 的乘法陪集 $D_i = lr(\{ g^(2^(mu - i)) (omega^(2^(mu - i)))^j : j < c 2^i \})$，平方把第 $i + 1$ 层的前半部分映到第 $i$ 层。以逐位反转的消息多项式编码，各层码恰是 $D_i$ 上维数 $2^i$ 的 Reed–Solomon 码，非零码字的权至少为 $c 2^i - 2^i + 1$，相对距离为 $1 - 1/c$；当 $c >= 4$ 时满足 BaseFold 可靠性定理的 $3/4$ 距离假设。

对 $t times iota$ 矩阵 $V$，联合 $t$-支撑是存在某一行非零的列的集合，其基数是联合 $t$-权，两个矩阵的联合 $t$-距离是列向量不全相同的列数；联合 $t$-球的体积是字母表大小为 $abs(A)^t$ 的 Hamming 球体积。

#definition[$t$ 阶广义覆盖半径][
$ R_t(cal(C)) = op("min") lr(\{ r : union.big_(W in cal(C)^t) B_r^{(t)}(W) = A^(t times iota) \}), $
其中 $cal(C)^t$ 是各行都属于 $cal(C)$ 的矩阵的集合，$B_r^{(t)}$ 是联合 $t$-球。
]

#theorem[广义覆盖半径的结构与界][
$R_1(cal(C))$ 是通常的覆盖半径。$R_t$ 关于 $t$ 单调且次可加，关于码反单调，对直和可加，对 Plotkin 和次可加，并有 $R_t(cal(C)) <= t R_1(cal(C))$ 与 $R_t(cal(C)) <= |iota| - op("dim") cal(C)$。若 $H$ 是 $cal(C)$ 的满行秩校验矩阵，则 $R_t(cal(C))$ 是使每个 $t$ 元综合症组都落在 $H$ 的某 $r$ 列所张成的子空间中的最小 $r$。对 $t$ 次有限扩张 $E / F$，$R_t(cal(C))$ 等于标量扩张码 $cal(C)_E$ 的通常覆盖半径；球覆盖界为
$ |F|^(t (|iota| - op("dim") cal(C))) <= V_(abs(F)^t, |iota|, R_t(cal(C))). $
]

#proof[把 $t$ 个综合症同时覆盖，等价于在 $t$ 次扩张域上覆盖一个码字；次可加性来自对各行分别逼近。]

Plotkin 和 $cal(C)_1 ⊞ cal(C)_2 = lr(\{ (u, u + v) : u in cal(C)_1, v in cal(C)_2 \})$ 与 $cal(C)_1 times cal(C)_2$ 线性同构，维数相加，最小距离为 $op("min")(2 d(cal(C)_1), d(cal(C)_2))$，其欧氏对偶经带符号的块交换同构于 $cal(C)_2^perp ⊞ cal(C)_1^perp$。二元 Reed–Muller 码满足 $cal(R)_2(r, m + 1) = cal(R)_2(r, m) ⊞ cal(R)_2(r - 1, m)$，从而维数为 $sum_(i <= r) binom(m, i)$，最小距离为 $2^(m - r)$，对偶为 $cal(R)_2(m - r - 1, m)$。

对坐标集 $s subset iota$，环境支撑子码 $cal(C)(s)$ 由在 $s$ 之外全为零的码字组成，它与缩短码自然同构；Ravagnani 的支撑对偶公式给出 $op("dim") cal(C)(s) + |s^c| = op("dim") cal(C) + op("dim") (cal(C)^perp)(s^c)$。沿域扩张 $E / F$ 作标量扩张保持维数与最小距离，并与支撑子码可交换，$|cal(C)_E(s)| = |cal(C)(s)|^([E:F])$。记 $B_t(U) = sum_(|J| = t) (U^(op("dim") cal(C)(J)) - 1)$，以 $X^(|iota|) + sum_t B_t(U) (X - Y)^(|iota| - t) Y^t$ 定义 Jurrius–Pellikaan 扩展权枚举多项式 $W_cal(C)(X, Y, U)$。把 $U$ 特化为 $|E|$ 即得 $cal(C)_E$ 的齐次权枚举多项式；扩张权分布 $A_w^{(m)}$ 与扩张域的选取无关，并等于恰有 $w$ 个非零列的 $m times iota$ 行码字矩阵的个数。一阶广义 Reed–Muller 码 $cal(R)_q(1, m)$ 由 $F^m$ 上的仿射线性函数组成，维数为 $m + 1$，最小距离为 $(q - 1) q^(m - 1)$，其扩张权分布只在 $q^m - q^(m - t)$ 与 $q^m$ 处非零，由此得到其扩展权枚举多项式的显式表达式；二元情形 $cal(R)_2(1, 2)$ 是 $lr([4, 3, 2])_2$ 码，二次扩张上的权分布为 $(1, 0, 18, 24, 21)$。
