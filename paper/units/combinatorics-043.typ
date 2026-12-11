== 双重 Schubert 多项式、管道图与对偶等价

设 $R$ 为交换环。记 $S_infinity$ 为 $bb(N)_0$ 上只移动有限多个点的置换群，$S_n subset S_infinity$ 为固定所有 $i >= n$ 的元素构成的子群，$s_i$ 为交换 $i$ 与 $i+1$ 的相邻换位，$w_0(n)$ 为反转 $lr(\{0, dots, n\})$ 的最长元。对 $w in S_infinity$，其 Lehmer 码为 $frak(c)(w)_i = op("card") lr(\{ j > i | w(j) < w(i) \})$，Coxeter 长度 $ell(w)$ 是逆序对的个数。码给出 $S_infinity$ 与 $bb(N)_0$ 上有限支撑函数之间的双射。右弱序由 $ell(w) = ell(u) + ell(u^(-1) w)$ 定义，它等价于 $w$ 可由 $u$ 经一串长度递增的右乘 $s_i$ 得到，且每个主下集有限。若 $frak(c)(mu)$ 单调不增，则称 $mu$ 为支配置换，此时其码图是一个杨图。考虑双变量环 $R[x; y] = (R[y])[x]$，外变量为 $x_i$，系数变量为 $y_j$，并记交换 $x_i$ 与 $x_(i+1)$ 的相邻差商为 $partial^(s_i)$。

#definition[双重 Schubert 多项式][令 $Delta_n(x; y) = product_(i + j < n) (x_i - y_j)$。对 $u in S_(n+1)$，置 $frak(S)_u(x; y) = partial^(u^(-1) w_0(n)) Delta_n(x; y)$。该式与 $n$ 的选取无关，因而给出 $S_infinity$ 上定义良好的 $R[x; y]$ 中的多项式。]

#theorem[双重 Schubert 基][诸 $frak(S)_w(x; y)$ 在 $R[x; y]$ 中 $R[y]$-线性无关，并构成自由 $R[y]$-模基，故每个 $F in R[x; y]$ 有唯一的有限支撑展开。差商作用满足 $partial^w frak(S)_u = frak(S)_(u w^(-1))$，当 $ell(u w^(-1)) + ell(w) = ell(u)$，其余情形为 $0$。对角特殊化 $x_i arrow.r.bar y_i$ 把 $frak(S)_u$ 送到 $delta_(1, u)$；若 $D in R[x; y]$ 在对角特殊化下为零且所有相邻差商均为零，则 $D = 0$。]

以斜差商定义结构常数 $c_(u v)^w(y; z) = partial_u^w frak(S)_v(y; z)$，则 $frak(S)_u(x; y) frak(S)_v(x; z) = sum_w c_(u v)^w(y; z) frak(S)_w(x; y)$，且对固定的 $u, v$ 只有有限多个 $w$ 的系数非零。整数系数恒属于由 $y_i - z_j$ 生成的子半环这一断言，即双重 Schubert 正性猜想。按 Macdonald 的支配公式，若 $mu$ 支配，则 $frak(S)_mu(x; y) = product_((i, j) in Y(mu)) (x_i - y_j)$。

#definition[管道图][大小为 $n$ 的管道图是满足 $r + c + 1 < n$ 的格子 $(r, c)$ 组成的集合，视为平面接线图：导线自左侧进入、自上方离开，由此得到置换 $w(D) in S_n$。其权为单项式 $"wt"(D) = product_((r, c) in D) x_r$。若任意两根导线至多交叉一次，则称 $D$ 既约。]

既约管道图的交叉数等于 $ell(w(D))$，其读字（逐行自上而下、每行自右向左）是 $w(D)$ 的既约表达式。左对齐的管道图必既约，且其行权向量正是 $w(D)$ 的 Lehmer 码，所以每个 $w in S_n$ 有唯一的左对齐管道图。梯步保持导线置换与既约性，并在列和上严格递增；由梯步的连通性，每个既约管道图都可由这一典范管道图经过有限次梯步得到。

#theorem[Bergeron–Billey 公式][对任意 $w in S_n$，单变量 Schubert 多项式 $frak(S)_w(x) = frak(S)_w(x; 0)$ 满足 $frak(S)_w(x) = sum_(D in "RP"(n, w)) "wt"(D)$，求和遍历表示 $w$ 的全部既约管道图。特别地，其单项式系数均非负，$x^(frak(c)(w))$ 恰以系数 $1$ 出现，而 $frak(S)_w$ 为单项式当且仅当 $w$ 支配。]

#proof[在 $S_infinity$ 上取 Fomin–Stanley 的幂零 Coxeter 作用 $u_i$：当 $ell(w s_i) < ell(w)$ 时把 $F$ 送到 $F(w s_i)$，否则送到 $0$，并令 $h_i(t) = 1 + t u_i$。Yang–Baxter 关系 $h_(i+1)(x) h_i(x + y) h_(i+1)(y) = h_i(y) h_(i+1)(x + y) h_i(x)$ 及其行交换形式使逐行算子可以重排，作用在 $delta_1$ 上展开即得既约管道图的权之和。该和满足与 Schubert 多项式相同的差商递推，故由唯一性判据与之相等。]

初等轮换 $c_(p, k) = s_(k-p) dots.c s_(k-1)$ 的双重 Schubert 多项式就是阶乘初等对称多项式 $E_(p, k)(x; y)$。对 $0 <= p <= k$，它同时具有 Cauchy 卷积形式与 Molev–Sagan 的列和形式
$ E_(p, k)(x; y) = sum_(r = 0)^p e_r(x_0, dots, x_(k-1)) h_(p-r)(-y_0, dots, -y_(k-p)) = sum_a product_(r = 0)^(p-1) (x_(a(r) + r) - y_(a(r))), $
其中第二个求和遍历单调映射 $a : lr(\{0, dots, p-1\}) -> lr(\{0, dots, k-p\})$；两式由相同的差商递推与对角消失条件确定。代入任一基数不小于 $k$ 的指标集并作对角特殊化后，该式落在由 $y_(i+1) - y_i$ 生成的非负子半环中。

最后回到标准 Young 表。设 $T$ 为形状 $mu$ 的标准 Young 表，其下降集由满足 $k+1$ 所在行严格低于 $k$ 所在行的指标 $k$ 组成；下降集与 $n$ 的强合成一一对应，取补集则把合成上的支配序反向。Gessel 基本拟对称多项式 $Q_(D, n) = sum_f product_(k < n) x_(f(k))$，求和遍历在 $D$ 处严格递增的弱递增序列 $f$。Schur 多项式按标准 Young 表展开为 $s_lambda = sum_(T in "SYT"(lambda)) Q_("Des"(T), n)$，其系数是计数标准 Young 表的非负整数，因而给出 Schur 正性。

#theorem[Haiman 初等对偶等价对合][设 $d_i$（$1 <= i$ 且 $i + 1 < abs(mu)$）为通过自下而上、自左向右的读字作用在标准 Young 表上的初等对偶等价对合。则 $d_i$ 是对合；$T$ 被 $d_i$ 固定当且仅当 $i - 1$ 与 $i$ 的下降状态相同。若 $d_i$ 移动 $T$，则它同时翻转 $i - 1$ 与 $i$ 处的下降状态，并保持与 $i$ 距离至少为 $2$ 的各指标处的状态；当 $2 <= i$ 时，$i - 2$ 处的状态改变当且仅当 $d_i T = d_(i-1) T$。距离至少为 $3$ 的两个 $d_i$ 彼此交换，同一平直形状的任意两个标准 Young 表可由一串 $d_i$ 相连，其中最高颜色 $abs(mu) - 2$ 至多使用一次。]

#proof[由读字相容性，$d_i$ 是置换上对合在标准 Young 表上的拉回，故仍为对合。其余各条由 $d_i$ 只改动读字中三个相邻位置的值逐条验证，连通性则由向下归纳得到。]
