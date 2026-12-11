== 非阿基米德局部域的分类与局部分析

设 $K$ 为非阿基米德局部域，记 $cal(O)_K$ 为其赋值环，$frak(m)_K$ 为极大理想，$kappa_K$ 为剩余域，$q = abs(kappa_K)$。剩余域是有限域，其特征 $p$ 为素数。比较 $K$ 的特征与 $p$ 得到二分：$K$ 的特征为 $0$（混合特征），或等于 $p$（等特征）。混合特征时，存在唯一的连续单射环同态 $bb(Z)_p -> cal(O)_K$，并唯一地扩张为闭嵌入 $bb(Q)_p -> K$。若 $f_K = [kappa_K : bb(F)_p]$，则 $p cal(O)_K = frak(m)_K^(v_K(p))$，且 $[K : bb(Q)_p] = v_K(p) f_K$。

#theorem[非阿基米德局部域的完全分类][
  每个非阿基米德局部域恰属于下列两类之一：混合特征时，它同构于 $bb(Q)_p$ 的一个有限扩张；等特征时，它同构于某个特征为 $p$ 的有限域 $k$ 上的形式 Laurent 级数域 $k((X))$。反之，$bb(Q)_p$ 的每个有限扩张与每个这样的 $k((X))$ 都自然带有非阿基米德局部域的结构。两类局部域之间不存在任何方向的环同态。
]

#proof[混合特征时，由 $bb(Z)_p$ 到 $cal(O)_K$ 的唯一环同态得到 $bb(Q)_p$ 的嵌入，再利用剩余域的有限性推出扩张有限；等特征时，Teichmüller 提升把 $kappa_K[[X]]$ 送到赋值环并过渡到分式域。]

固定一致化元 $omega in cal(O)_K$。对每个 $x in cal(O)_K$，$x$ 减去其剩余类的 Teichmüller 提升后可被 $omega$ 整除，商唯一；反复迭代得到余项与数字 $d_(omega, n)(x) in kappa_K$，并有截断恒等式
$ x = sum_(n < N) omega_K(d_(omega, n)(x)) omega^n + omega^N r_(omega, N)(x) $
令 $N -> infinity$ 得 $x = sum_(n=0)^infinity omega_K(d_(omega, n)(x)) omega^n$，该级数无条件收敛，且数字由 $x$ 唯一确定。因此 $cal(O)_K$ 与离散空间 $kappa_K$ 的可数乘积同胚；等特征时此同胚升级为保持赋值关系的拓扑域同构 $kappa_K((X)) tilde.eq K$。

素数阶分圆扩张给出混合特征的基本例子：移位分圆多项式 $"Phi"_p(X+1)$ 在 $bb(Q)_p$ 上是 Eisenstein 的，故 $bb(Q)_p(zeta_p)$ 全分歧，相对分歧指数为 $p - 1$，剩余次数为 $1$；$zeta_p - 1$ 是一致化元，并且存在满足 $pi^(p-1) = -p$ 的 Dwork 一致化元。此时 $cal(O)_K$ 的每个元素有唯一的 $pi$ 进数字展开 $sum_(n=0)^infinity a_n pi^n$，$a_n in bb(F)_p$；前 $N$ 位全为零当且仅当该元素属于 $frak(m)_K^N$。类似地，若素数 $ell$ 在 $K$ 中非零且 $K$ 含 $ell$ 次本原单位根，则素数次数 Kummer 扩张 $K(gamma^(1\/ell))$ 的分歧类型与判别式指数由 $v_K(ell)/(ell-1)$ 及单位模 $ell$ 次幂的最大逼近深度精确给出。

Krasner 有限性定理断言：若 $n >= 1$ 在 $K$ 中非零，则 $K$ 的可分闭包中次数为 $n$ 的中间域只有有限多个；这是因为生成元在足够深的赋值球内的扰动不改变所生成的扩张。特别地，当 $K$ 特征为零时，代数闭包中次数不超过给定上界的有限维中间域只有有限多个，任何次数有界的子集都包含在某个有限 Galois 扩张之中。等特征情形则相反：若 $p$ 整除 $n$，则次数为 $n$ 的中间域有无穷多个。有限中间域的整数环是紧集。

在主单位群 $U(K, 1)$ 上，对数级数处处收敛，给出连续的 $bb(Z)_p$ 线性群同态 $log : U(K, 1) -> K$；其核恰为 $p$ 幂次单位根所成的子群，故两个主单位的对数相等当且仅当其商为 $p$ 幂次单位根。当绝对分歧指数不超过 $p - 1$ 时，对数取值落入 $frak(m)_K$，且其像在 $frak(m)_K$ 中指数有限。

取满足 $mu_K(cal(O)_K) = 1$ 的加法 Haar 测度与满足 $mu_K^times(cal(O)_K^times) = 1$ 的乘法 Haar 测度。赋值球的体积为 $q^(-n)$，赋值球面的体积为 $(1 - q^(-1)) q^(-n)$。记 $zeta_K(s) = (1 - q^(-s))^(-1)$，则 Tate 的非分歧局部 zeta 积分为
$ integral_(u in cal(O)_K^bullet) abs(u)_K^s dif mu_K^times(u) = zeta_K(s), quad integral_(x in cal(O)_K without {0}) abs(x)_K^(s-1) dif mu_K(x) = (1 - q^(-1)) zeta_K(s) $
其中 $cal(O)_K^bullet$ 为 $K^times$ 中赋值非负的部分；两式在 $op("Re")(s) > 0$ 时成立，这正是可积的条件。

#theorem[局部 Fourier–Plancherel 对偶][
  设 $F$ 为非阿基米德局部域，$psi : F -> bb(C)^times$ 为光滑非平凡酉加法特征，$B$ 为 $F^d$ 上的非退化双线性型。存在唯一的一对互为对偶的 Haar 测度 $(mu, mu')$，使 Fourier 变换 $hat(f)(y) = integral_(F^d) f(x) psi(B(x, y)) dif mu(x)$ 是 Schwartz–Bruhat 空间 $C_c^infinity(F^d)$ 的自反等距同构，并延拓为 $L^2(F^d, mu)$ 与 $L^2(F^d, mu')$ 之间的等距同构；零积分的 Schwartz 子空间在 $L^2(F^d, mu)$ 中稠密。
]

#proof[先在紧开集的特征函数上验证对偶关系，再用局部常值函数逼近一般的 Schwartz–Bruhat 函数，等距延拓由完备性得到。]

在 $K^n$ 上，坐标球 $B_m(a) = a + (omega^m cal(O)_K)^n$ 既开又闭且紧，任意两个坐标球或互相包含或互不相交，并生成 Borel $sigma$ 代数。归一化的乘积 Haar 测度满足 $mu(B_m(a)) = q^(-m n)$，线性自同构 $L$ 把测度伸缩 $abs(op("det") L)_K$ 倍，而局部解析换元公式在 Jacobian 行列式非零的点的充分小坐标球上成立。每个紧 $p$ 进解析 $n$ 维流形都容许处处非零的解析 $n$ 形式，其总体积是 $q$ 进有理数，模 $q - 1$ 的剩余类与形式的选取无关，这就是 Serre 不变量。

#theorem[紧 $p$ 进解析流形的 Serre 分类][
  每个非空紧 $p$ 进解析 $n$ 维流形都解析同构于 $r$ 个单位多圆盘的无交并。对 $r, r' >= 1$ 与 $n >= 1$，$r$ 个单位多圆盘的无交并与 $r'$ 个单位多圆盘的无交并解析同构，当且仅当 $r$ 与 $r'$ 模 $q - 1$ 同余。
]

#proof[坐标球的有限分割满足块数模 $q - 1$ 同余于 $1$，故总体积的剩余类与分解无关，并给出必要条件；充分性由逐坐标按剩余类切分得到。]
