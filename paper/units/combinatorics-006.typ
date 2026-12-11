== Sidon 集、零和常数与密度方法

设 $G$ 为交换群。其子集 $S$ 称为加法 Sidon 集，若 $a + b = c + d$（$a, b, c, d in S$）只能在交换两个加数后成立；这等价于每个非零差至多一种表示，乘法情形把和与差换成乘积与商即可。记 $s_+(A)$、$s_*(A)$ 为有限集 $A$ 中加法、乘法 Sidon 子集的最大基数。

#theorem[Erdős–Turán 界][若 $A subset \{0, 1, dots, N-1\}$ 为加法 Sidon 集，则对任意 $m >= 1$ 有 $m |A|^2 <= (N+m-1)(|A|+m-1)$，从而 $|A| < sqrt(N) + N^(1/4) + 1$。]

#proof[把 $A$ 的每个元素与长度为 $m$ 的窗口相加，统计落在区间内的和并用 Sidon 性限制重复表示，再取 $m$ 接近 $sqrt(N)$。]

#theorem[Sidon 集的下界][对任意 $epsilon > 0$，当 $n$ 充分大时，$\{1, dots, n\}$ 中存在大小至少为 $(1/sqrt(2) - epsilon) sqrt(n)$ 的加法 Sidon 集；对每个 $n$ 也有 $s_+(\{1, dots, n\}) >= (1/6) sqrt(n)$。]

#proof[整数抛物线 $\{2 p x + (x^2 mod p) : 0 <= x < p\}$ 是含于 $\{0, dots, 2p^2-1\}$ 的 $p$ 元 Sidon 集，平移后落入 $\{1, dots, n\}$，结合素数定理取 $p approx sqrt(n/2)$；在 $bb(Z) slash p bb(Z)$ 的平面上同一构造给出 $p$ 元 Sidon 集。]

若严格递增序列 $a_0 < a_1 < dots$ 的值域是 Sidon 集，则正差 $a_i - a_j$（$j < i$）两两不同，故 $a_n >= 1 + n(n+1)/2$，而 Erdős–Turán 型不等式给出 $(r/(r+1))(n+1)(n-r) <= a_n$。于是倒数级数收敛，其上确界（异距常数）不超过 Levine 级数
$ sum_(n=0)^infinity 1/(1 + n(n+1)/2) = (2 pi)/sqrt(7) op("tanh")(sqrt(7) pi / 2) < 2.37366 $。

#theorem[Komlós–Sulyok–Szemerédi–Raz 定理][存在绝对常数 $c > 0$，使每个有限集 $A subset bb(R)$ 满足 $s_+(A) >= c sqrt(|A|)$，乘法版本对 $s_*$ 同样成立。指数 $1/2$ 不能改进：给定 $epsilon, C > 0$，存在非空有限集 $A$ 使 $s_+(A) < C |A|^(1/2+epsilon)$。]

#proof[先把 $bb(R)$ 的有限集经有理坐标与清分母 Freiman $2$-同构地拉回 $bb(N)$，再作仿射投影或抛物线提取；$s_+$ 在 Freiman $2$-同构下不变。]

Sidon 四元组超图以满足 $a + b = c + d$ 的四元集为边，限制到顶点集 $C$ 后最大 $2$-余度不超过 $3|C|$，且当 $|C| >= 4 sqrt(n)$ 时 $C$ 内至少有 $|C|^4/(1024 n)$ 条边。由此得到容器定理：Sidon 子集被一族数量与大小均受余度泛函控制的容器覆盖。

#theorem[Kohayakawa–Lee–Rödl 定理][设 $1/3 <= a <= 2/3$、$epsilon > 0$，且 $m_n / n^a -> 1$。则 $\{1, dots, n\}$ 的一致随机 $m_n$ 元子集 $B$ 中，$s_+(B)$ 落在 $n^a$ 的 $n^epsilon$ 邻域之外的比例趋于 $0$。]

#proof[下尾界用删除坏四元组的确定性计数与向下封闭族的切片单调性，上尾界则对容器族取并界。]

设 $G$ 为有限群，$S$ 为其上的多重集。若 $S$ 没有乘积为单位元的非空子多重集，称 $S$ 无积为一；若 $S$ 的乘积为单位元而其任何真非空子多重集都不如此，称 $S$ 为极小积一序列。记 $d(G)$、$D(G)$ 分别为无积一序列与极小积一序列的最大长度。

#theorem[Davenport 常数的基本估计][对任意有限群有 $d(G) + 1 <= D(G) <= |G|$ 与 $d(G) <= |G|-1$；若 $G$ 交换，则 $d(G) + 1 = D(G)$；若 $G$ 为 $n$ 阶循环群，则 $d(G) = n-1$，且达到此长度的无积一序列必为某个生成元的 $n-1$ 次重复。]

#proof[前缀乘积的鸽巢原理给出两个上界；交换情形中把极小积一序列接到无积一序列之后并作归纳，可使两个常数一致；循环群的极值唯一性由最大积一支撑引理得到。]

零和理论还可推广到交换半群：周期半群的每个元素生成一个含唯一幂等元 $e(x)$ 的循环子半群，且 $e(x+y) = e(x)+e(y)$；此时 Davenport 常数取 $bb(N) union \{infinity\}$ 中的值，它有限当且仅当各相对常数有统一上界。奇素数 $p$ 时平方剩余在单位群中指数为 $2$，$p >= 7$ 时任意三个单位陪集的和覆盖 $bb(Z) slash p^r bb(Z)$，二次剩余 Davenport 常数等于 $3$。

#theorem[Ruzsa 的和差过剩不等式][设 $U, V$ 为交换群中的有限子集，$sigma(s)$、$tau(d)$ 分别为 $s = u+v$、$d = v-u$ 的有序表示数。令 $E_+(U,V) = sum_(s in U+V)(sigma(s)-1)$，$E_-(U,V) = sum_(d in V-U)(tau(d)-1)$，则 $E_+ + |U+V| = |U||V|$，$E_- + |V-U| = |U||V|$，且 $E_-(U,V) <= |U| E_+(U,V)$。]

#proof[两个恒等式来自对表示纤维的计数；不等式对 $u in U$ 逐个平移，并比较差表示与和表示的过剩重数。]

与表示数相关的另一极值量是 Ruzsa 数 $R(G)$：最小的 $r$，使存在 $A subset G$，每个元素有至少一个、至多 $r$ 个有序表示。总有 $1 <= R(G) <= |G|$，且当 $m <= k^2$ 时 $R(bb(Z) slash m bb(Z)) <= 2k$，对素数 $p$ 有 $R(bb(Z) slash 2p^2 bb(Z)) <= 48$，分别使用欧几里得网格与 Jacobsthal 的相邻二次非剩余引理。群中子集的结构由 Lev 的矫正定理刻画：若 $|Z| <= log_2 q$，$q$ 为 $|G|$ 的最小素因子，则 $Z$ 与 $bb(Z)$ 的某个有限子集 Freiman $2$-同构；界是精确的，例如 $\{0,1,2,4\} subset bb(Z) slash 7 bb(Z)$ 不与任何整数集 Freiman $2$-同构，工具是行向量均为符号边向量的整数矩阵行列式绝对值不超过 $1$。亏格为一的线性方程 $sum_i a_i y_i = 0$ 也有相应的极值问题：Ruzsa 猜想 $[1,m]$ 中无非平凡解的最大子集大小至少为 $m^(1-epsilon)$，等差级数方程的情形无条件成立。

#theorem[Mann 定理与 Shnirel'man 基定理][对 $A, B subset bb(N)$，令 $A dot.o B = (A union \{0\}) + (B union \{0\})$，并记 $sigma$ 为 Shnirel'man 密度，则 $min(1, sigma(A)+sigma(B)) <= sigma(A dot.o B)$ 且 $sigma(A)+sigma(B)-sigma(A) sigma(B) <= sigma(A dot.o B)$。若 $sigma(A) > 0$，则存在 $h >= 1$ 使 $A$ 的 $h$ 重 $dot.o$-和等于 $bb(N)$。]

#proof[把密度写成对初始区间族的广义密度并对亏损归纳；迭代 $h$ 次得到 $1 - sigma(h A) <= (1-sigma(A))^h$，取极限即得基定理。]

其余方向的结果如下。Rankin 构造给出不含 $k$ 项算术级数的 $A subset \{1, dots, N\}$，其大小至少为 $N exp(-C (log N)^(1/ceil(log_2 k)))$，同一方法可避开次数有界的多项式级数；素数循环群中满足 $|H-H| <= K|H|$ 的稀疏集在适当的 Fourier 偏差与 $3k-4$ 条件下被少数算术级数覆盖。Bohr 集由频率集与逐频率弦宽给出，正则性要求对 $0 <= kappa <= 1/(100r)$ 有 $|B_(1+kappa)| <= (1+100 kappa r)|B|$ 及反向估计，$r$ 为频率数。张量方法中，半对角三阶张量的切片秩等于指标集的大小，由此得到 $bb(F)_p^n$ 中三色和自由族的大小不超过 $p^((1-c_p)n)$ 的常数倍，其中 $c_p = 1 - log alpha_p / log p$，$alpha_p = inf_(0 < x < 1) x^(-(p-1)/3) sum_(j=0)^(p-1) x^j$。能量方法给出 $E_times[A] <= (84/log 2) |A+A|^2 log(2|A|)$ 以及 Schoen 的尖锐 $K^4$ 型 Balog–Szemerédi–Gowers 定理。凸性方面，Shapley–Folkman 定理断言有限个凸包之和中的每个点都可写成各取一个凸组合之和。模 $q = p^k$ 的剩余类配对给出 $S_h(x) <= min(sum_r x_r, (p/(p-1)) nu(x))$ 与 $P_h(x) <= kappa_p (sum_r x_r)^2$。
