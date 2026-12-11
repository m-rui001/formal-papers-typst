== Askey–Wilson 多项式与二元正交多项式系

设 $K$ 为特征零的域，固定 $r in K$ 表示 $q^(1/2)$，即 $q = r^2$。记
$alpha(r) = (r + r^(-1)) / 2$，$gamma_k(r) = (r^k - r^(-k)) / (r - r^(-1))$，$delta_k(r) = (r^k + r^(-k)) / 2$，
并以 $x(z) = (z + z^(-1)) / 2$ 记 Joukowsky 坐标。

#definition[Askey–Wilson 差分算子与平均算子][
设 $r != 0$ 且 $r^2 != 1$。在 $K[X]$ 上以第一类与第二类 Chebyshev 多项式 $T_n$、$U_n$ 定义线性算子 $D_q$ 与 $S_q$：
$ D_q T_0 = 0, quad D_q T_(n+1) = gamma_(n+1)(r) U_n, quad S_q T_n = delta_n(r) T_n. $
在 Joukowsky 坐标下，
$ (S_q f)(x(z)) = (f(x(r z)) + f(x(r^(-1) z))) / 2, $
而 $D_q$ 是同两点的差商。又 $T_n(x(z)) = delta_n(z)$，且 $(z - z^(-1)) U_n(x(z)) = z^(n+1) - z^(-(n+1))$。
]

令 $U_1 = (alpha(r)^2 - 1) X$，$U_2 = (alpha(r)^2 - 1)(X^2 - 1)$。这两个算子满足乘法法则
$ D_q(f g) = D_q(f) S_q(g) + S_q(f) D_q(g), quad S_q(f g) = U_2 D_q(f) D_q(g) + S_q(f) S_q(g), $
以及二阶恒等式
$ S_q^2 f = alpha(r) U_2 D_q^2 f + U_1 S_q D_q f + f, quad D_q S_q f = alpha(r) S_q D_q f + U_1 D_q^2 f. $
若对一切 $m >= 1$ 有 $gamma_m(r) != 0$，则 $D_q$ 使非零多项式的次数严格下降，其核恰为常数多项式；而多项式由它在余有限多个 $z$ 处的 Laurent 取值唯一确定。参数函数 $alpha$、$gamma_k$、$delta_k$ 自身满足双曲恒等式 $delta_k^2 - (alpha^2 - 1) gamma_k^2 = 1$ 与加法公式 $gamma_(m+k) = gamma_m delta_k + delta_m gamma_k$。

#theorem[特征多项式与三项递推][
令 $phi_k(x; a, q) = product_(j=0)^(k-1) (1 - 2 a q^j x + a^2 q^(2j))$，并以它为基由终止的平衡超几何展开定义四参数 Askey–Wilson 多项式 $p_n(x; a, b, c, d | q)$ 及其首一归一化。每个五元组 $A = (A_0, A_1, A_2, A_3, A_4)$ 给出次数分别不超过 $2$ 与 $1$ 的多项式 $f_A$、$g_A$，从而定义 $L_A = f_A D_q^2 + g_A S_q D_q$。则
$ L_A p_n = mu_n(A) p_n, quad mu_n(A) = frac(4 q, (1 - q)^2) (1 - q^(-n)) (A_0 - A_4 q^(n-1)), $
且 $D_q$ 与 $L_A$ 满足一阶交织关系 $D_q L_A = q^(-1) L_(A^(1)) D_q + mu_1(A) D_q$，其中 $A^(1)$ 是把 $A_i$ 换成 $r^i A_i$ 的参数平移，迭代形式相同。在非共振条件 $q^m != 1$、$A_0 != A_4 q^m$ 下特征值两两不同，此时首一的 $n$ 次特征多项式存在且唯一，并满足系数显式的三项递推；算子还满足三次的 Askey–Wilson 关系。
]

#theorem[二阶特征刻画][
设 $K$ 代数闭，$P_n$ 是次数为 $n$ 的多项式族，并且是某个二阶算子 $f D_q^2 + g S_q D_q + h$ 的特征多项式，特征值两两不同。若相应的五元组不退化且非共振，则 $P_n$ 与某个五元组的首一特征多项式相差非零常数倍；该五元组或分解为四个根 $a, b, c, d$（此时得到四参数 Askey–Wilson 族），或退化为连续 $q$-Hermite 族。
]

在 $abs(a), abs(b), abs(c), abs(d) < 1$ 且 $0 < q < 1$ 时，由无穷 $q$-Pochhammer 乘积给出的三角权 $w(cos theta; a, b, c, d | q)$ 使 $p_n$ 两两正交，并可写出显式的平方范数公式。以势函数
$cal(A)(z) = frac((1 - a z)(1 - b z)(1 - c z)(1 - d z), (1 - z^2)(1 - q z^2))$
写出的二阶差分算子同样以 $p_n$ 为特征多项式，特征值为 $(q^(-n) - 1)(1 - a b c d q^(n-1))$；半步差分算子则把 $p_(n+1)$ 降次为参数平移后的 $p_n$。上述刻画包含 Chebyshev 的 $T_n$、$U_n$ 以及 Al–Salam–Chihara 等子族。

#definition[二元首一正交多项式系][
设 $Omega subset.eq bb(R) times bb(R)$ 可测，$W$ 非负且各阶矩有限，定义
$ chevron.l p, q chevron.r_W = integral_Omega p(z) q(z) W(z) dif z. $
一族多项式 $P_(n,k)$（$0 <= k <= n$）称为首一的，若 $P_(0,0) = 1$ 且 $P_(n+1,k) - x_0^(n+1-k) x_1^k$ 的总次数不超过 $n$；若 $m != n$ 时 $chevron.l P_(m,i), P_(n,j) chevron.r_W = 0$，则称它关于 $W$ 正交，并记 Gram 矩阵 $G_n = (chevron.l P_(n,i), P_(n,j) chevron.r_W)$。
]

#theorem[存在性、唯一性与三项递推][
每个二元权都存在首一正交多项式系，且在给定权下它连同 Gram 矩阵序列唯一。每个 $G_n$ 可逆，$P_(n,i)$ 与所有总次数小于 $n$ 的多项式正交，而次数不超过 $d$ 的多项式由 $P_(m,k)$（$m <= d$）线性张成。以 $L_(n,k)$ 记坐标平移矩阵，则
$ x_k P_n = L_(n,k) P_(n+1) + D_(n,k) P_n + C_(n,k) P_(n-1), $
其中 $D_(n,k) = chevron.l x_k P_n, P_n chevron.r G_n^(-1)$，$C_(n+1,k) = G_(n+1) L_(n,k)^T G_n^(-1)$；这些系数矩阵由递推唯一确定，且 $C_(n+1,k)$ 列满秩。
]

标准单项式族 $x_0^(n-k) x_1^k$ 本身是首一的，其成员总次数恰为 $n$ 且线性无关；单位正方形上的常值权是一个典型的二元权，而恒为零的权不是二元权。

若把权改为 $W^* = (a x + b y) W$，两个正交多项式系由短关系
$P_(n+1) = P^*_(n+1) + M_(n+1) P^*_n$ 与
$(a x + b y) P^*_n = (a L_(n,1) + b L_(n,2)) P_(n+1) + N_n P_n$
连接，其中 $M_(n+1) = G_(n+1)(a L_(n,1)^T + b L_(n,2)^T)(G^*_n)^(-1)$ 列满秩，$N_n = G^*_n G_n^(-1)$ 可逆。在关于两个坐标对称的区域上，奇函数在对称区域上的积分为零，而偶函数关于二次变换 $(x, y) -> (x^2, y^2)$ 的积分可折合到非负象限：对偶权 $W$ 有
$ integral_Omega f(x^2, y^2) W(x, y) dif x dif y = 4 integral_(Omega^*) f(q) W^((0,0))(q) dif q. $

#corollary[生成函数与反对角恒等式][
在任意交换环上，第一类 Chebyshev 多项式满足
$ (T_(r+1)(alpha) - beta T_r(alpha)) - (T_(r+1)(beta) - alpha T_r(beta)) = 2 (alpha - beta) sum_(n+p=r) T_n(alpha) T_p(beta). $
在复数情形，
$ sum_(n=0)^infinity T_n(alpha) w^n = frac(1 - alpha w, w^2 - 2 alpha w + 1) $
在两根 $alpha plus.minus i sqrt(1 - alpha^2)$ 的共同收敛圆盘内成立，二元乘积生成函数为相应的两个因子的乘积。
]
