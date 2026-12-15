== 凸几何：照明、椭球与对偶

以下设 $E$ 为实赋范空间，并称具有非空内部的紧凸集为凸体。对 $x in partial K$ 与 $p in E$，若存在 $t>0$ 使
$ x + t(x - p) in op("int") K, $
则称 $p$ 从点光源照明 $x$。若 $P subset E without K$，且 $K$ 的每个边界点都被 $P$ 中某点照明，则称 $P$ 外照明 $K$；其最小基数记为点照明数 $N(K)$。另记 $C(K)$ 为用有限个内平移 $x_i + op("int") K$ 覆盖 $K$ 所需的最小个数。

#theorem[照明数与平移覆盖数][
设 $E$ 为非零实赋范空间，$K subset E$ 为凸体，$m in bb(N)$。则
$ N(K) <= m <=> C(K) <= m. $
因而 $N(K)$ 有限，且 $N(K) = C(K)$。
]

#proof[
关键是直线交会判据：$p in.not K$ 照明 $x in partial K$，当且仅当直线 $p x$ 在闭线段之外与 $op("int") K$ 相交。若 $K$ 被 $x_i + (1 - epsilon) K$ 覆盖，则由分离性可知，当 $R > 1 / epsilon$ 时，$R x_i in.not K$，且相应的 $R x_i$ 照明对应边界点；删去落入 $K$ 的点便得到外照明集，这给出覆盖数到照明数的定量桥梁。反向则由有限照明集沿边界作支撑方向的小扰动，并利用紧致性取得统一半径，从而化为内平移覆盖。
]

凸性也可由局部性质判定：若每点 $x in K$ 都有 $epsilon > 0$，使开球与 $K$ 的交为凸集，则称 $K$ 局部凸。

#theorem[Tietze 局部—整体凸性定理][
实赋范空间中每个闭、连通且局部凸的子集都是全局凸的。
]

#proof[
任取 $a,b in K$。由连通性可取由足够小的局部凸片段连成的有限链连接 $a$ 与 $b$。若凸集包含两线段 $[a,b]$ 与 $[b,c]$，则两段在 $b$ 附近的可缩性蕴含它也包含 $[a,c]$；逐次消去链的中间顶点，便得到 $[a,b] subset K$。故 $K$ 凸。
]

闭性或连通性均不可省略：实直线上的 $[0,1] union [2,3]$ 闭而局部凸，却不连通亦不凸；挖去原点的平面连通且局部凸，却既不闭也不凸。另一基本运算是闵可夫斯基减法
$ K minus.o L = \{ x | x + L subset K \}. $
它满足伽罗瓦伴随 $M subset K minus.o L <=> M + L subset K$；对非空紧凸 $K$ 与 $t in [0,1]$，有 $K minus.o t K = (1-t)K$。

#theorem[弦截积分][
设 $K$ 为有限维实内积空间中的非空紧凸集，$v != 0$，令 $u = norm(v)^(-1) v$。对 $z in op("span")(v)^perp$，记平行于 $u$ 的弦长为一维体积 $ell_z$。则
$ op("vol")(K minus.o s[-v,v]) = integral_(op("span")(v)^perp) max(ell_z - 2 s norm(v), 0) dif z. $
故 $s mapsto op("vol")(K minus.o s[-v,v])$ 在 $[0,infinity)$ 上非增且凸。
]

#proof[
用富比尼定理将 $K$ 分解为垂直于 $v$ 的平行弦。减去线段 $s[-v,v]$ 会把每条长为 $ell_z$ 的弦两端各截去 $s norm(v)$，长度不足者截为空集，于是被积函数为 $max(ell_z - 2s norm(v),0)$。该函数逐点关于 $s$ 非增且凸，积分保持这两个性质。
]

在完备实内积空间中，集合 $S$ 的单侧极定义为
$ S^circle.small = \{ y | forall x in S, thin lr(chevron.l x, y chevron.r) <= 1 \}. $

#theorem[单侧凸双极定理][
对 $E$ 中任意 $S$，
$ (S^circle.small)^circle.small = overline(op("conv")(lr(\{0\} union S))). $
因此，包含 $0$ 的闭凸集等于其双极。若 $K$ 为含 $0$ 于内部的凸体，则 $K^circle.small$ 仍是这样的凸体，极性反序且 $(K^circle.small)^circle.small = K$，并满足规范—支撑函数恒等式
$ gamma_(K^circle.small)(x) = H_K(x). $
对可正交投影的子空间 $H$，中心截面与正交投影互为极：$(K inter H)^circle.small_H = P_H(K^circle.small)$。
]

#proof[
双极包含由定义直接得到；反向包含由哈恩—巴拿赫分离定理推出。规范与支撑函数的等式来自极集定义中的逐点不等式。截面与投影的对偶则通过对 $H$ 中的线性泛函作正交延拓得到。
]

称单位球的仿射像为椭球。由最大体积原理可得 John 与 Löwner 椭球的唯一性。

#theorem[John 与 Löwner 椭球][
设 $E$ 为 $d$ 维实内积空间，$K subset E$ 为凸体。则 $K$ 有唯一的包含于 $K$ 的最大体积内接椭球 $J$，以及唯一的包含 $K$ 的最小体积外接椭球 $L$。存在仿射等价将 $J$ 化为闭单位球，并使
$ overline(B)(0,1) subset e(K) subset overline(B)(0,d), quad -(1/d) e(K) subset e(K). $
对偶地，将 $L$ 化为闭单位球后，有
$ overline(B)(0,d^(-1)) subset e(K) subset overline(B)(0,1). $
]

#proof[
经仿射规范化使单位球为最大内接椭球。最大性的一阶条件给出有限个接触点 $u_i$ 及正权 $lambda_i$，使 $sum_i lambda_i u_i = 0$ 且 $sum_i lambda_i u_i times.o u_i = "id"$。两边取迹即得外接半径不超过 $d$；对接触点作相应线性组合又给出 $-(1/d)K subset K$。取极体即得 Löwner 表述。
]

#corollary[Jung 外接球定理][
设 $A$ 为 $d$ 维实内积空间中的非空有界集，$R$ 为其外接半径，$D$ 为直径。则
$ 2(d+1) R^2 <= d D^2. $
等号成立当且仅当 $A$ 含有 $d+1$ 个两两距离为 $D$ 的点，它们构成正单纯形。
]

#proof[
唯一外接中心属于最远点接触集的凸包。由卡拉泰奥多里定理可化为至多 $d+1$ 个接触点，再对这些点比较外接半径与直径；等号迫使接触点两两达到直径并形成正单纯形。
]

例如，$n$ 维单位立方体的点照明数恰为 $2^n$。有限维组合几何中相应的计数结果由 Cover 定理给出：$bb{R}^n$ 中维数至多为 $d$ 的线性子空间最多交到
$ C(n,d) = 2 sum_(i=0)^(d-1) binom(n-1,i) quad (1 <= d <= n) $
个严格开象限。
