== 码的度量、界与典型码族

设 $F$ 为域，$iota$ 为有限坐标集，$n = |iota|$。字 $x in F^iota$ 的 Hamming 重量记作 $w_H(x)$，码 $C$ 的最小距离记作 $d(C)$。相对覆盖半径只要求某个目标子集里的字被 $C$ 逼近。

#definition[相对覆盖半径][
设 $C, S subset F^iota$。定义
$ rho(C, S) = op("sup")_(f in S) d_H(f, C), quad d_H(f, C) = op("inf")_(c in C) d_H(f, c). $
当 $S$ 非空时上确界由 $S$ 中某个字取到；$rho$ 对 $S$ 单调递增，对非空 $C$ 单调递减，且不超过 $n$。
]

矩阵码则以秩距离 $d_R(A,B) = op("rank")(A-B)$ 为度量，它满足三角不等式并在转置下不变。任意两个不同矩阵之差秩均为 $k$ 的集合称为常秩距离集；$n times n$ 矩阵中秩为 $n$ 的常秩距离集称为部分扩张集。有限域上，Delsarte 的界给出
$ |C| <= |F|^(M (N - d_R(C) + 1)), $
其中 $M$ 与 $N$ 分别为行数与列数中较大者与较小者；取等号的码称为最大秩距离码。

#theorem[奇偶校验列判据与 Singleton 界][
设 $C$ 为非零线性码，$H$ 为其奇偶校验矩阵，$d >= 1$。则 $d(C) >= d$ 当且仅当 $H$ 的任意少于 $d$ 列线性无关；特别地，$d(C) >= 3$ 当且仅当 $H$ 无零列且任意两列不成比例。此外
$ op("dim")_F C + d(C) <= n + 1. $
对有限字母表上的非线性码，有 $ |C| <= |alpha|^(n - d(C) + 1) $。
]

#proof[
非零码字的支撑对应的列线性相关，反之亦然，由此得到列判据；线性 Singleton 界则由“删去少于 $d(C)$ 个坐标后限制仍为单射”得到。
]

取等号的非零线性码称为最大距离可分码。它等价于每个 $k$ 元坐标集都是信息集，等价于缩短到任意 $n-k$ 个坐标得到零码，也等价于某个满行秩生成矩阵的任意 $k$ 列线性无关；一个码是 MDS 码当且仅当它的 Euclid 对偶是 MDS 码。

#definition[广义 Reed–Solomon 码][
设 $alpha : iota -> F$ 单射，$v_i in F$ 均非零，$1 <= k <= n$。令
$ "GRS"(alpha, v, k) = lr(\{ (v_i f(alpha_i))_(i in iota) | f in F[X], op("deg") f < k \}), $
其生成矩阵为加权 Vandermonde 矩阵 $(v_i alpha_i^r)$。
]

#theorem[GRS 码的参数与对偶][
$ op("dim")_F "GRS"(alpha, v, k) = k, quad d("GRS"(alpha, v, k)) = n - k + 1, $
故 GRS 码是 MDS 码。记重心权 $w_i = product_(j != i) (alpha_i - alpha_j)^(-1)$，则
$ "GRS"(alpha, v, k)^perp = "GRS"(alpha, (v_i^(-1) w_i)_i, n - k). $
]

#proof[
次数小于 $k$ 的非零多项式至多有 $k-1$ 个根，由此得到维数与最小距离；对偶公式来自重心权恒等式 $sum_i w_i alpha_i^r = 0$（$r < n-1$）。
]

设 $F$ 为 $q$ 元有限域。$m$ 元 $q$ 进 Reed–Muller 码 $cal(R)_q(nu, m)$ 由总次数不超过 $nu$ 的约化多项式在 $F^m$ 上求值得到；当 $nu < q$ 时求值是线性同构，维数为 $binom(m + nu, nu)$。

#theorem[Reed–Muller 码的最小距离][
写 $nu = t(q-1) + s$，$0 <= s < q-1$，$nu <= m(q-1)$，则
$ d(cal(R)_q(nu, m)) = cases(1 & "若" m <= t, (q - s) q^(m - t - 1) & "否则"). $
特别地，$nu < q$ 时 $d = (q - nu) q^(m-1)$，二元情形为 $2^(m-nu)$。
]

#proof[
下界来自非零约化多项式的零点个数上界，上界由显式的模型多项式达到。
]

逐坐标乘积的线性张成定义 Schur 乘积 $C * D$ 与 Schur 平方 $C^2$；对 GRS 码有 $"GRS"(alpha, v, k) * "GRS"(alpha, w, l) = "GRS"(alpha, v w, k + l - 1)$，而一般有 $op("dim")_F C^2 <= binom(k+1, 2)$。二维 Reed–Solomon 积码 $C_1 times.o C_2$ 的最小距离为 $d(C_1) d(C_2)$，因此少于 $d(C_1) d(C_2)$ 个擦除时仍可由存活坐标唯一恢复。

#theorem[量子 Singleton 界][
设 $Q$ 为纯 $lr([n, k, d])_q$ 量子码，$q > 1$，则 $k + 2(d-1) <= n$。取等号者称为纯量子 MDS 码；删去一个坐标的纯缩短把 $lr([n, k, d])_q$ 变为 $lr([n-1, k+1, d-1])_q$，因而纯量子 MDS 码可迭代缩短。
]

其余方向给出如下结果。可逆循环码恰由自倒数生成多项式生成；在 $n$ 与 $q$ 互素的有限域上，它与线性互补对偶码是同一类码。重复根循环码的最小距离为 $op("min")_(0 <= t < p^e) P_t d(overline(C)_t)$，其中 $P_t$ 是 $t$ 的 $p$ 进制数位各加一后的乘积。长 $n$ 的字删去一个符号所得不同字的数量等于其连续段数；按游程综合症模 $2n$ 分组得到能纠正一次 2-突发删除的码。二元自对偶码的最小距离不超过 Rains 阴影界 $4 floor(n/24) + 4$（$n equiv 22 mod 24$ 时再加 $2$）。对交叉概率 $p < 1/2$ 的二元对称信道，Elias 的随机线性编码定理给出速率大于 $1 - H_2(p) - epsilon$ 且译码错误概率随码长指数衰减的线性码；系统形式的线性编码还带有带查询界的松弛局部解码器。
