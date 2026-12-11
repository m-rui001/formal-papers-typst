== 旗流形、Schubert 演算与计数几何

设 $K$ 为除环，$V$ 为其上 $n$ 维左向量空间。$V$ 中的一条完全旗是子空间链
$F_0 subset.eq F_1 subset.eq dots.c subset.eq F_n$，满足 $F_0 = 0$、$F_n = V$ 且 $dim_K F_i = i$；只取定若干维数 $d_1 <= dots.c <= d_r$ 的子空间链称为部分旗。

#definition[旗流形][
记 $"Fl"_n(V)$ 为完全旗的集合，$"Fl"(d; V)$ 为维数型为 $d$ 的部分旗的集合。线性同构诱导旗集合之间的双射，单调的指标映射诱导遗忘映射 $"Fl"_n(V) -> "Fl"(d; V)$。标准基给出标准旗 $F^"std"$，它在 $"GL"_n(K)$ 中的稳定子恰为上三角 Borel 子群 $B_n(K)$，于是有等变双射 $"GL"_n(K) / B_n(K) tilde.eq "Fl"_n(K^n)$。当 $dim_K V = 2$ 时，取 $F_1$ 给出 $"Fl"_2(V) tilde.eq P(V)$。]

旗流形最基本的分层是 Bruhat 分解。

#theorem[Bruhat 分解与仿射铺砌][
设 $K$ 为域。对 $w in S_n$，令 $C_w$ 为 $B_n(K) w B_n(K)$ 在 $"Fl"_n(K^n)$ 中的像，则
$ "Fl"_n(K^n) = union.sq.big_(w in S_n) C_w $，
每个 $C_w$ 由 $w^(-1)$ 的逆序位置上的自由坐标参数化，因而同胚于 $K^(ell(w))$。在由 $"GL"_n(K)$ 上仿射 Zariski 拓扑余诱导的旗拓扑下，$C_w$ 局部闭，Schubert 簇 $X_w = union.big_(u <= w) C_u$ 闭，相交维数条件 $r <= dim_K (F_p inter W)$ 定义的轨迹也闭。以相反的标准旗 $E'$ 定义 $X^u = X_(w_0 u)(E')$，则 Richardson 簇 $X_w^u = X_w inter X^u$ 非空当且仅当 $w <= u$。相反 Borel 图卡 $M_w(x) = P_w L_w(x)$ 把坐标空间 $K^(cal(P)_w)$ 同胚地映到开图卡 $cal(N)_w$，故 Bruhat 分解给出一条仿射铺砌。]

对任意 Tits 系统 $(G, B, T, S)$ 与 $J subset S$，抛物 Schubert 胞腔 $C_w^(P_J)$ 是 $B w B$ 在 $G / P_J$ 中的像，两个胞腔相等当且仅当代表元相差 $W_J$ 中的元素，故 $G / P_J = union.sq.big_(w in W^J) C_w^(P_J)$。沿单反射词 $omega = (s_1, dots, s_m)$ 作秩一抛物子群的乘积，有 $P_(s_1) dots.c P_(s_m) B = union.big_(v) B v B$，其中 $v$ 遍历 $omega$ 的子词乘积；投影到 $G / P_J$ 即得 Bott–Samelson 胞腔的不交并。

在 Grassmann 簇上，Schubert 胞腔由 $k times m$ 矩形内的 Young 图 $lambda in cal(B)(k, m)$ 标记。$cal(B)(k,m)$ 与 $k$ 元子集之间有双射 $lambda |-> lr(\{ m + i - lambda_i : 0 <= i < k \})$，故其个数为 $binom(k+m, k)$；补形 $square_(k,m) / lambda$ 上恰有一个 Littlewood–Richardson 填表。给定 $V$ 的有序基 $b$，既约阶梯形坐标给出开胞腔 $Omega_lambda(b)$，它同胚于 $K^(k m - |lambda|)$，这些胞腔两两不交并覆盖 $k$ 维子空间的全体。带符号的 Plücker 变量 $p_sigma$ 在矩阵的子式上取到相应行列式，故所有二次 Plücker 多项式在子式上恒为零；在 $D_+(p_(J_0))$ 上，去齐次化的 Plücker 坐标环同构于自由多项式环。对子空间 $W subset K^n$，$dim W = r+1$，在 $W$ 上恒为零的 $d$ 次齐次型构成 $I_d(W)$，其维数恰为 $binom(n-1+d, d) - binom(d+r, r)$，与基的选取无关。

#theorem[Schubert 环][
设 $R$ 为交换环，$Lambda_k(R)$ 为 $k$ 个变量的对称多项式环。商环
$ cal(S)_(k,m)(R) = Lambda_k(R) / lr(chevron.l h_d : d > m chevron.r) $
是以 Schubert 类 $sigma_lambda$（$lambda in cal(B)(k,m)$）为自由基的 $R$-模，秩为 $binom(k+m,k)$，并有 Borel 表示。乘积由 Giambelli 公式
$ sigma_lambda = det(sigma_(lambda_i - i + j))_(0 <= i,j < k) $、
Pieri 规则与 Littlewood–Richardson 公式
$ sigma_lambda sigma_mu = sum_(nu in cal(B)(k,m)) abs("LR"(lambda, nu, mu)) sigma_nu $
给出；取 $square_(k,m)$ 的坐标作次数泛函，则 $op("deg")_(k,m)(sigma_lambda sigma_(mu^∨)) = delta_(lambda,mu)$。

等变情形中，双 Schubert 多项式由 $frak(S)_w(x; -t) = partial_(w^(-1) w_0) Delta_n$ 定义，它在环面不动点 $v$ 处的取值即等变类 $X_w^T$ 在 $v$ 处的取值。若 $w$ 不小于等于 $v$，则该取值为零；对角限制是 $w$ 的逆序集上相应权之差的乘积，因而非零。]

#theorem[计数公式][
$sigma_1$ 的 $k m$ 次幂在 Schubert 基下展开为 $sum_(nu in cal(B)(k,m), |nu| = k m) f^nu sigma_nu$，故 Plücker 度 $op("deg")_(k,m)(sigma_1^(k m))$ 等于矩形 $square_(k,m)$ 的标准 Young 填表数；特别地，$"Gr"(2, m+2)$ 的 Plücker 度是第 $m$ 个 Catalan 数。记 $gamma_(m,d)$ 为 $P^(m+1)$ 中 $d$ 次超曲面上直线族的类，则 $op("deg")_(2,m)(gamma_(m,d)) = 0$，除非 $2m = d+1$，并且 $op("deg")_(2,1)(gamma_(1,1)) = 1$、$op("deg")_(2,2)(gamma_(2,3)) = 27$、$op("deg")_(2,3)(gamma_(3,5)) = 2875$。在 $"Gr"(2, m+2)$ 上还有两行 Giambelli 公式 $sigma_(a,b) = sigma_a sigma_b - sigma_(a+1) sigma_(b-1)$、等式 $op("deg")_(2,m)(sigma_1^(2(m-r)) sigma_(1,1)^r) = C_(m-r)$，以及把 $sigma_1^(2k) sigma_2^(m-k)$ 的次数写成 Catalan 数交错二项式和的 Oliveira 公式。]

#theorem[Ax–Grothendieck 定理][
设 $R$ 为 Noetherian Jacobson 环，其极大理想均有有限剩余域，$X$ 为 $R$ 上有限型的概形。若 $R$-态射 $f : X -> X$ 在闭点上单射，则 $f$ 在全部点上满射，并在闭点上为双射。特别地，这对 $R = bb(Z)$ 成立。]

#remark[其他构造][
在 $P^(binom(n,2)-1)$ 中，秩不超过 $2r$ 的斜对称矩阵的退化轨迹余维数为 $binom(n-2r,2)$，其次数为
$ frac(product_(i=0)^(k-2) binom(n+i, k-1-i), product_(i=0)^(k-2) binom(2i+2, i+1)) $，
其中 $k = n-2r$；它也等于阶梯形 Young 图 $delta_(k-1)$ 的有界半标准填表数除以 $2^(binom(k,2))$。Hessenberg 簇 $"Hess"(A,h)$ 在旗 Zariski 拓扑下闭，并有 $U(n) / T^n$ 中的紧模型；对单射的实谱 $Lambda$，轨道空间 $"Hess"_h(Lambda) / T^n$ 与阶梯形矩阵空间 $M_h(Lambda) / T^n$ 同胚。在无限域上，$"GL"_n(K)$、上三角群与每个秩一极小抛物子群都是 Zariski 不可约的。稳定映射的预期虚拟维数为 $(1-g)(d-3) + c + n$，无标记情形对一切 $g$ 与次数恒为零当且仅当 $d = 3$ 且 $r = 0$；沿双图的两种粘合维数各亏缺 $d-1$，遗忘一个标记点则维数减 $1$。有理函数域有极化 $K(X) = K_+ plus.o K_-$，其中 $K_+$ 为 Laurent 多项式；$q |-> q^m$ 诱导形式幂级数与 Laurent 级数的自同构，主部消去恒等式的常数项为 $(m-1)/(2m)$ 及其变体。]
