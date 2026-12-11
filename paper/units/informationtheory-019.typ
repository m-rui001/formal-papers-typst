== 拟扭码、秩调制与 Reed–Muller 码

设 $F$ 为域。对 $alpha in F$、精度 $k$ 与 $p in F[X]$，令 $v_(alpha,k)(p) = min(op("mult")_alpha(p), k)$，其中 $op("mult")_alpha(p)$ 是 $alpha$ 作为 $p$ 的根的重数，并约定 $v_(alpha,k)(0) = k$。于是 $v_(alpha,k)(p) = k$ 当且仅当 $(X - alpha)^k divides p$，乘法性 $v_(alpha,k)(p q) = min(v_(alpha,k)(p) + v_(alpha,k)(q), k)$ 与超度量不等式 $min(v_(alpha,k)(p), v_(alpha,k)(q)) <= v_(alpha,k)(p + q)$ 成立。该赋值在模 $(X - alpha)^k$ 的同余下不变，因而下降为商环 $F[X]/((X - alpha)^k)$ 上的函数；取各坐标的最小值即得向量赋值，其值为 $k$ 当且仅当向量为零。

形如 $product_j (X - alpha_j)^(e_j)$ 的分裂节式多项式首一，次数为 $sum_j e_j$；当各 $alpha_j$ 两两不同时，它的首一因子恰为 $product_j (X - alpha_j)^(d_j)$，其中 $d_j <= e_j$。由此，对首一分裂多项式 $Lambda$ 与满足 $f(0) = 1$ 的权重函数 $f$，首一因子上的除数和可分解为各根上的乘积：
$ sum_(eta divides Lambda) product_(a in "roots"(eta)) f(op("mult")_a(eta)) = product_(a in "roots"(Lambda)) lr((1 + sum_(k=1)^(op("mult")_a(Lambda)) f(k))) $。

#theorem[中国剩余分解][
  设 $R$ 为交换环，$f_1, dots, f_s in R[X]$ 两两互素且 $product_(i=1)^s f_i = P$。则
  $ R[X]/(P) tilde.equiv product_(i=1)^s R[X]/(f_i) $，
  且对每个 $R[X]/(P)$-子模 $M <= (R[X]/(P))^ell$，此同构把 $M$ 映为它在各因子上的分量之积。
]

在 $q$ 元有限域上，模 $(X - a)^k$ 的 $ell$ 元组中与模数互素者共 $(q^ell - 1) q^(ell(k-1))$ 个；对首一分裂的 $Lambda$ 及其首一因子 $eta$，模 $Lambda$ 的 $ell$ 元组中与 $Lambda$ 的最大公因子恰为 $eta$ 的个数由上述分解按因子相乘给出，$ell = 1$ 时即多项式欧拉函数。

#definition[拟扭码][
  设 $R$ 为交换环，$m, ell$ 为正整数，$a in R$，记 $R_a = R[X]/(X^m - a)$。长度 $m ell$ 的线性码称为 $(a, ell)$-拟扭码，若在同构 $R^(m ell) tilde.equiv (R_a)^ell$ 下它对应于某个 $R_a$-子模 $M <= (R_a)^ell$；$a = 1$ 时称为指标 $ell$ 的拟循环码。
]

反之，每个这样的子模都给出一个拟扭码，而 $(c, ell)$-拟扭码的欧氏对偶是 $(c^(-1), ell)$-拟扭码。当 $F$ 为域时，$X^m - a$ 在适当条件下无平方因子，因而分解为两两互素的不可约因子之积。

#theorem[拟扭码的分量分解与标准形][
  设 $F$ 为域，$X^m - a = product_(i=1)^s f_i$ 为两两互素的分解，$F_i = F[X]/(f_i)$。则每个 $(a, ell)$-拟扭码同构于其各分量码的乘积，且
  $ op("dim")_F C = sum_(i=1)^s op("dim")_(F_i) M_i $；
  两个拟扭码构成线性互补对，当且仅当每对分量构成线性互补对。指标为 $2$ 时，每个拟扭码可由上三角生成元 $(g_(11), g_(12))$ 与 $(0, g_(22))$ 给出，并且
  $ op("dim")_F C = 2m - op("deg") g_(11) - op("deg") g_(22) $。
]

对 $sigma, pi in frak(S)_n$，Kendall 距离 $d_tau(sigma, pi)$ 是 $pi sigma^(-1)$ 的逆序数。它右不变，等于把 $sigma$ 变为 $pi$ 所需相邻对换的最小数目，直径为 $binom(n, 2)$。逆序向量给出双射 $frak(S)_n tilde.equiv product_(i=1)^(n-1) lr(\{0, dots, i\})$，其 $ell_1$ 距离不超过 $d_tau$；Chadwick–Reed 映射把 $(frak(S)_n, d_tau)$ 等距嵌入长度为 $binom(n, 2)$ 的二元 Hamming 空间。

#theorem[Diaconis–Graham 夹逼][
  记 $D(sigma_1, sigma_2) = sum_i abs(sigma_1(i) - sigma_2(i))$ 为 Spearman 足距，$T(sigma_1, sigma_2) = n - c(sigma_2 sigma_1^(-1))$ 为反射距离，其中 $c$ 为循环分解的轨道数。则
  $ d_tau(sigma_1, sigma_2) + T(sigma_1, sigma_2) <= D(sigma_1, sigma_2) <= 2 d_tau(sigma_1, sigma_2) $。
]

记 $A(n, d)$ 为最小距离至少为 $d$ 的 Kendall 码的最大基数，$B_r$ 为半径 $r$ 的球。则球装界 $A(n, 2r + 1) <= frac(n!, abs(B_r))$ 与 Gilbert 界 $frac(n!, abs(B_(2r))) <= A(n, 2r + 1)$ 成立；又 $abs(B_1) = n$，故 $A(n, 3) <= (n - 1)!$。当 $d <= binom(n, 2)$ 时有 Singleton 型界 $A(n, d) <= floor(frac(3, 2) + sqrt(n(n - 1) - 2d + frac(1, 4)))!$，当 $2d > binom(n, 2)$ 时有 Plotkin 界 $A(n, d) <= frac(2d, 2d - binom(n, 2))$。逆序数的分布 $K_n(k)$ 满足 $sum_k K_n(k) z^k = product_(i=1)^n sum_(j=0)^(i-1) z^j$。

#definition[广义 Reed–Muller 码][
  设 $F$ 为 $q$ 元有限域。对每个坐标均小于 $q$ 的指数组 $i in bb(N)^n$，令 $x mapsto product_j x_j^(i_j)$ 为对应的单项式函数。阶为 $r in bb(Z)$ 的广义 Reed–Muller 码 $cal(R)_q(r, n)$ 是所有总次数不超过 $r$ 的既约单项式函数张成的 $F$-线性码。
]

#theorem[维数、对偶与最小距离][
  设 $F$ 为 $q$ 元有限域。则 $cal(R)_q(r, n)$ 的维数等于总次数不超过 $r$ 的 $q$-既约指数组的个数，其欧氏对偶为 $cal(R)_q(n(q - 1) - 1 - r, n)$。当 $r <= m(q - 1)$ 且 $m(q - 1) - r = Q(q - 1) + R$、$0 <= R < q - 1$ 时，$cal(R)_q(r, m)$ 的最小 Hamming 距离为 $(R + 1) q^Q$；在 $q = 2$ 的情形，维数为 $sum_(t=0)^r binom(m, t)$，最小距离为 $2^(m - r)$。
]

仿射群 $"AGL"(n, F)$ 通过坐标代换作用于函数空间，并保持每个 $cal(R)_q(r, n)$。在齐次商 $cal(R)_q(r, n) / cal(R)_q(r - 1, n)$ 上纯平移作用平凡，故该商只受线性部分作用；当 $r + r' = n(q - 1)$ 时，$r$ 阶与 $r'$ 阶齐次商之间的标准点积配对非退化。二元情形下，布尔函数属于 $cal(R)_2(r, n)$ 当且仅当其代数次数不超过 $r$；若 $t <= d$，则 $cal(R)_2(d, n)$ 的第 $r$ 个广义 Hamming 权为 $2^(n - t)$，其中 $r = sum_(k=0)^(d - t) binom(n - t, k)$。权重枚举子、陪集权重枚举子与 $r$ 阶非线性度给出覆盖半径的上界 $q^n - op("dim")_F cal(R)_q(r, n)$，而最小重量码字由超平面示性多项式刻画。

射影 Reed–Muller 码 $C_(n, k)^q$ 是 $n + 1$ 元 $k$ 次齐次多项式在射影空间 $bb(P)^n(F)$ 的标准代表上取值所成的码。当 $1 <= k < q$ 时其维数为 $binom(n + k, k)$，一般情形由容斥公式给出；当 $1 <= k <= n(q - 1)$ 且 $(q - 1) divides.not k$ 时，其欧氏对偶为 $C_(n, n(q - 1) - k)^q$。最小距离由 $k - 1$ 除以 $q - 1$ 的带余除法确定，例如 $bb(F)_3$ 上 $bb(P)^2$ 的各阶码维数为 $3, 6, 10, 12$，最小距离为 $9, 6, 3, 2$。一阶射影码与射影单纯形码单项式等价，射影一般线性群在点上 2-传递，并使其支撑构成 2-设计。
