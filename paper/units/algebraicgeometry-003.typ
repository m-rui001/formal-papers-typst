== 复环面、极化与线丛的 Picard 演算

复环面是阿贝尔簇的解析模型。设 $V$ 为有限维复赋范向量空间，$Lambda subset V$ 为满秩离散的 $bb(Z)$-子模。

#definition[复环面与同态][商群 $X = V / Lambda$ 称为复环面，其复维数记为 $dim X = dim_(bb(C)) V$，投射记为 $pi_X : V -> X$。两个复环面之间的同态是全纯群同态 $f : X -> Y$；这样的 $f$ 由满足 $A(Lambda_X) subset Lambda_Y$ 的复线性映射 $A : V_X -> V_Y$ 唯一决定。]

把 $f$ 送到 $A$ 的对应给出加法群同构
$ "Hom"(X, Y) tilde.eq lr(\{ A : V_X -> V_Y mid A(Lambda_X) subset Lambda_Y \}) $,
而 $A$ 在格子上的限制给出整表示 $"Hom"(X, Y) -> "Hom"_(bb(Z))(Lambda_X, Lambda_Y)$。由整表示将同态群嵌入两个秩分别为 $2 dim X$ 与 $2 dim Y$ 的自由模的直和，得到 Shimizu 的秩界
$ op("rank")_(bb(Z)) "Hom"(X, Y) <= 2 dim X dim Y, quad op("rank")_(bb(Z)) "End"(X) <= 2 (dim X)^2. $
满射且核有限的同态称为同源，其次数是核的阶，对偶同源由 $deg(f) A^(-1)$ 给出，同源性对直积与幂封闭。复子空间 $W subset V_X$ 在 $W inter Lambda_X$ 于实数上张成 $W$ 时定义复子环面 $W / (W inter Lambda_X)$，同态的核与像都是复子环面。没有非零真复子环面的正维复环面称为单的，此时有理自同态代数 $"End"_(bb(Q))(X)$ 是除环。维数为一的复环面是椭圆曲线，其自同态秩等于 $2$ 时称有复乘。

取复基与格子的整基后，每个复环面都有规范化周期矩阵 $tau in M_g(bb(C))$，即 $op("det")(op("Im") tau) != 0$，于是 $X tilde.eq bb(C)^g / (tau bb(Z)^g + bb(Z)^g)$，同态在周期坐标下由复矩阵与整矩阵的一组方程刻画。对偶环面由反线性对偶空间模去对偶格得到，其周期矩阵是 $tau$ 的转置。椭圆曲线有复乘当且仅当 $bb(Q)(tau)$ 是 $bb(Q)$ 的二次扩张。借助 Borevich–Shafarevich 关于二次扩张上满秩格的直和分解，可以确定取到 Shimizu 界的环面：正维复环面 $X$ 满足 $op("rank")_(bb(Z)) "End"(X) = 2 (dim X)^2$，当且仅当它与某个有复乘椭圆曲线的 $dim X$ 次幂同源，也当且仅当它同构于 $dim X$ 个两两同源的有复乘椭圆曲线之积；该性质在同源下不变。例如高斯椭圆曲线 $bb(C) / (bb(Z) i + bb(Z))$ 的平方有自同态秩 $8 = 2 dot 2^2$，而 $tau = root(3, 2) i$ 时相应平方的自同态秩只有 $4$。

#definition[Néron–Severi 群与极化][复向量空间上的 Hermite 形式是对第一变元复线性且满足 $H(w, v) = overline(H(v, w))$ 的映射。Appell–Humbert 群 $"NS"(X)$ 是满足 $op("Im") H(Lambda_X, Lambda_X) subset bb(Z)$ 的 Hermite 形式构成的 $bb(Z)$-模，其秩 $rho(X)$ 称为 Picard 数。$"NS"(X)$ 中的正定形式称为 $X$ 的极化，可极化的复环面即复阿贝尔簇。]

总有 $rho(X) <= (dim X)^2$，同源的复环面 Picard 数相同，取到上界者必可极化，椭圆曲线的 Picard 数为 $1$。极化在 $"End"_(bb(Q))(X)$ 上给出 Rosati 对合，并把有理 Néron–Severi 空间同构于对合对称的有理自同态，故 $rho(X)$ 等于对称有理自同态的维数，且
$ rho(X_1 times X_2) = rho(X_1) + rho(X_2) + op("rank")_(bb(Z)) "Hom"(X_1, X_2). $

#theorem[Poincaré 完全可约性][设 $X$ 可极化。对每个复子环面 $W$ 存在补子环面 $W'$，使加法同态 $W times W' -> X$ 是同源。特别地，$X$ 与有限直积 $product_(i) B_i^(k_i)$ 同源，其中各 $B_i$ 可极化且单，$k_i >= 1$。]

#proof[取极化 $H$，则 $W$ 的 $H$-正交补仍是复子环面且二者之积与 $X$ 同源，再对维数归纳，并用单因子的 Schur 引理。]

#theorem[幂的 Picard 数与 Hulek–Laface 界][设 $A$ 可极化，$k in bb(N)$，则
$ rho(A^k) = k rho(A) + binom(k, 2) op("rank")_(bb(Z)) "End"(A). $
若 $A$ 单，则 $op("rank")_(bb(Z)) "End"(A) <= 2 dim A$ 且 $2 rho(A) <= 3 dim A$，从而 $2 rho(A^k) <= dim A dot k (2k + 1)$。]

#proof[借助 Rosati 同构把 Néron–Severi 群化为对称自同态，再按直和分解计算同态群的秩；单性使自同态代数成为除环，对一个非零周期向量求值即得秩界。]

于是无复乘椭圆曲线的 $k$ 次幂有 Picard 数 $k(k+1)/2$，有复乘时则为 $k^2$；两两不同源的单因子直积的 Picard 数可加。

#definition[换位子与立方恒等式][设 $A$ 为域 $K$ 上的阿贝尔簇，$L in "Pic"(A)$。对同态 $f, g : B -> A$ 令 $Lambda_L(f, g) = (f + g)^* L times (f^* L)^(-1) times (g^* L)^(-1)$。若 $m_A^* L = p_1^* L times p_2^* L$，称 $L$ 本原；若 $[-1]_A^* L = L$，称 $L$ 对称。三重积上的泛三次缺陷为零时，称 $L$ 满足立方恒等式。]

#theorem[二次拉回公式][若 $L$ 满足立方恒等式，则对每个整数 $n$ 有
$ [n]_A^* L = L^(n(n+1)/2) times ([-1]_A^* L)^(n(n-1)/2). $
特别地，$L$ 对称时 $[n]_A^* L = L^(n^2)$。一般地，$L$ 的偶部 $L times [-1]_A^* L$ 仍满足立方恒等式，奇部 $L times ([-1]_A^* L)^(-1)$ 是本原的，而 $L^2$ 是二者之积。]

#proof[立方恒等式等价于换位子对两个变元都可乘；取 $[m]_A$ 与 $[n]_A$ 得 $Lambda_L([m]_A, [n]_A) = (L times [-1]_A^* L)^(m n)$，再对 $n$ 归纳并分离偶部与奇部。]

零截面的拉回总是平凡的，本原类满足 $[n]_A^* L = L^n$ 且是反对称的。丰沛线丛类的 Segre 盒积在仿射基上仍丰沛；阿贝尔簇的底层概形拟仿射当且仅当其维数为零，此时也恰是平凡类丰沛的情形。正维阿贝尔簇上的丰沛类非挠且不可能本原，而 Weierstrass 椭圆曲线上的 $cal(O)(1)$ 给出一个丰沛类。
