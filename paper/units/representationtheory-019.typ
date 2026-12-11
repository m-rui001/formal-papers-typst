== 表示环的 λ-结构、有序着色注入范畴与 "SU"(2) 的表示论

#definition[预 λ-环与 Adams 运算][
设 $R$ 为交换环，并带有一族运算 $lambda^n : R -> R$（$n in bb(N)$），使得全 λ-级数
$ lambda_t(x) = sum_(n=0)^infinity lambda^n(x) t^n in R[[t]] $
满足 $lambda^0(x) = 1$、$lambda^1(x) = x$，且 $x |-> lambda_t(x)$ 是加法群同态 $(R,+) -> R[[t]]^times$。置
$ tilde(lambda)_t(x) = sum_(n=0)^infinity (-1)^n lambda^n(x) t^n $，
并令
$ Psi_t(x) = -t frac(dif, dif t) tilde(lambda)_t(x) dot tilde(lambda)_t(x)^(-1) $。
$Psi_t(x)$ 的第 $n$ 个系数称为第 $n$ 个 Adams 运算，记作 $psi^n(x)$。
]

记 $c_k(x) = (-1)^k lambda^k(x)$。Newton 递推
$ sum_(j=0)^(r-1) c_(r-1-j)(x) psi^(j+1)(x) = -r c_r(x) quad (r >= 1) $
逐次确定各个 $psi^n$；特别地，若 $lambda^k(x) = 0$ 对一切 $k >= 2$ 成立，则 $psi^n(x) = x^n$。与所有 $lambda^n$ 交换的环同态也与所有 $psi^n$ 交换。若还有 $psi^n(1) = 1$、$psi^n(x y) = psi^n(x) psi^n(y)$ 与 $psi^m(psi^n(x)) = psi^(m n)(x)$，则称 $R$ 为 Adams λ-环，此时每个 $psi^n$（$n >= 1$）是环自同态。这两条性质相互独立：在 $bb(Z)$ 上取 $lambda_t(m) = (1 + t + t^2)^m$，则 $psi^2(1) = -1$。

设 $k$ 为域，$G$ 为群或幺半群，$R_k(G)$ 为有限维表示的 Grothendieck 环。

#theorem[表示环上的 Adams 特征公式][
外幂在 $R_k(G)$ 上给出唯一的预 λ-环结构 $lambda^n([V]) = [Lambda^n V]$，并满足 Whitney 和公式
$ [Lambda^n (V plus W)] = sum_(i+j=n) [Lambda^i V] [Lambda^j W] $。
对任意 $n >= 1$ 有 $ chi(psi^n(x))(g) = chi(x)(g^n) $。若 $G$ 有限且 $k$ 的特征为零，则 $R_k(G)$ 是 Adams λ-环，并且
$ psi^(|G|)(x) = epsilon(x) dot 1 $，$ psi^(|G|+1)(x) = x $，
其中 $epsilon : R_k(G) -> bb(Z)$ 是取维数的环同态。
]

增广理想 $I_k(G) = ker epsilon$ 是素理想，$R_k(G) slash I_k(G) tilde.eq bb(Z)$，且有加法分裂 $R_k(G) tilde.eq bb(Z) times I_k(G)$。对偶给出环自同构 $[V] |-> [V^∨]$，标量扩张给出环同态 $R_k(G) -> R_(k')(G)$，它在 $G$ 有限且 $k$ 特征为零时是单射。对有限群，特征配对满足 $chevron.l x dot z, y chevron.r = chevron.l x, y dot z^* chevron.r$ 与 Frobenius 互反律；在特征为零时配对非退化且各向同性，范数为 $1$ 的元素即简单表示的类。Artin 定理断言 $|G| dot x$ 属于循环子群诱导理想，而 Brauer 定理断言在特征为零的代数闭域上初等子群诱导理想就是整个环；$V_4$ 的例子说明前者中的系数不能改为 $1$。

#definition[$"FI"_(d,o)$ 范畴][
固定 $d >= 1$。骨架范畴 $"FI"_(d,o)$ 的对象为有限序数 $[n]$，态射 $[m] -> [n]$ 是单射，并把余集分成 $d$ 个颜色类，每个颜色类上带一个线性序。拓扑 $"FI"_(d,o)$-空间是它到拓扑空间的共变函子。
]

自同态 $"Hom"([n],[n])$ 与对称群 $frak(S)_n$ 自然同构；当 $m <= n$ 时，态射等同于一个置换与一个 $n - m$ 的弱 $d$-分拆，故
$ abs("Hom"([m],[n])) = n! binom(n-m+d-1, d-1) $，
而 $n < m$ 时态射集为空。每个态射唯一地分解为一个置换与若干标准一步插入的复合，单增态射给出轨道代表。

#theorem[自由模的秩与两步正合性][
设 $R$ 为交换环。可表自由 $"FI"_(d,o)$-模 $M(n)_m = R["Hom"([n],[m])]$ 的秩为
$ op("rank")_R M(n)_m = m! binom(m-n+d-1, d-1) quad (n <= m) $。
由 $"FB"$-模诱导的自由模函子是限制到置换的遗忘函子的左伴随。在自由模上，一步插入映射的核恰由两个位置、两种颜色的两步插入关系生成。
]

拓扑 $"FI"_(d,o)$-空间的奇异同调给出 $"FI"_(d,o)$-模。在 Noetherian 环上，有限表示的模的表示在如下意义下与选取无关：若 $W'$ 有限生成且自由模 $M(W') arrow.r.twohead U$ 逐次数满，则其核也有限生成。若插入映射在相应商上的核在所有充分大的次数上消失，则表示的核在有界次数内生成；反之，若这些核在任意大的次数上非零，则 $U$ 不可能是有限表示的。

设 $chi_d$ 为 $"SU"(2)$ 在 $"Sym"^d(bb(C)^2)$ 上的特征标。每个 $chi_d$ 取实值且自伴，并且 $chi_d(g) = U_d(tr(g)/2)$，其中 $U_d$ 是第二类 Chebyshev 多项式。族 $(chi_d)_(d in bb(N))$ 在连续函数空间中线性无关，多项式求值给出 $*$-子代数同构 $bb(C)[X] tilde.eq cal(R)_"cl"("SU"(2))$。

#theorem[Clebsch–Gordan 分解与选择定则][
对任意 $m, n in bb(N)$ 有
$ chi_m dot chi_n = sum_(k=0)^(min(m,n)) chi_(m+n-2k) $。
Haar 积分 $integral_("SU"(2)) chi_a chi_b overline(chi_c) dif mu$ 在 $(a,b,c)$ 满足三角不等式且 $a+b+c$ 为偶数时等于 $1$，否则等于 $0$；去掉共轭的对称形式同样成立。有限维连续表示由其特征标唯一确定。
]

$d$ 次对称幂的 Frobenius–Schur 指标是 $(-1)^d$；一般地，有限维连续不可约表示的指标为 $(-1)^(dim V - 1)$，故只有实型与辛型，没有复型。不变双线性型空间恒为一维，$d$ 偶时对称，$d$ 奇时交错。归一化矩阵系数给出 $L^2("SU"(2))$ 的 Peter–Weyl 基，而 $(chi_d)$ 是类函数空间的一组 Hilbert 基。迹映射把 Haar 测度变为半圆密度：
$ integral_("SU"(2)) F(Re tr g) dif mu(g) = frac(1, 2 pi) integral_(-2)^2 F(t) sqrt(4 - t^2) dif t $。
第二类 Chebyshev 多项式关于该密度正交归一。进一步有
$ (tr g)^n = sum_(k=0)^(floor(n/2)) b(n,k) chi_(n-2k)(g) $，
其中 $b(n,k) = binom(n,k) - binom(n,k-1)$ 是选票重数，这一分解在表示层面同样成立；偶数阶迹矩是 Catalan 数，奇数阶迹矩为零。

在复内积空间上，Hermitian $frak("sl")_2$ 表示的 Casimir 算子自伴且半正定，并与 $S_z$ 交换；联合特征空间两两正交且张成全空间，阶梯算子给出相邻扇区之间的归一化等距同构。双玻色子实现 $K_+ = a b^dagger$、$K_- = a^dagger b$、$K_3 = (1/2)(b^dagger b - a^dagger a)$ 满足 $[K_+, K_-] = 2 K_3$，其 Casimir 取值 $(n/2)(n/2+1)$，相应的自旋相干态均为单位向量。$"SU"(2)$ 的每个元素都可写成 $"ZXZ"$、$"XZX"$、$"ZYZ"$ 或 $"XYX"$ 型欧拉分解，四因子 $"XZXZ"$ 分解以及任意 $N >= 2$ 层交替 $"XZ"$ 乘积亦然。共轭作用给出二叶覆叠 $"SU"(2) -> "SO"(3)$，其核为 $plus.minus 1$；$"Sym"^d$ 的核在 $d$ 奇时平凡，在 $d$ 为正偶数时恰为该核，因而降到 $"SO"(3)$ 的 $2 ell + 1$ 维球表示不可约、互不同构，并穷尽 $"SO"(3)$ 的有限维连续不可约表示。有限子群按 Klein 的 ADE 分类，即循环群、二面体群以及四面体、八面体、二十面体群的二叶覆叠，其 McKay 箭图对应扩张 Dynkin 图 $tilde(A)_(q-1)$、$tilde(D)_(q+2)$、$tilde(E)_6$、$tilde(E)_7$ 与 $tilde(E)_8$。
