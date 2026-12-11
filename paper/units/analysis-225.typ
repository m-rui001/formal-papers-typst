== 费希尔–邦比耶里内积、对偶多项式基与复球谐

设 $sigma$ 为有限指标集，$R$ 为交换环，$cal(A) = R[X_i | i in sigma]$。对多重指标 $alpha$ 记 $alpha! = product_i (alpha_i)!$。

#definition[费希尔–邦比耶里内积][
若 $p = sum_alpha c_alpha(p) X^alpha$，$q = sum_alpha c_alpha(q) X^alpha$，则
$ lr(chevron.l p, q chevron.r)_F = sum_alpha alpha! c_alpha(p) c_alpha(q) $。
在 $bb(C)$ 上改用半双线性形式 $lr(chevron.l p, q chevron.r)_F = sum_alpha alpha! overline(c_alpha(p)) c_alpha(q)$，并令 $norm(p)_F = sqrt(lr(chevron.l p, p chevron.r)_F)$。
]

单项式彼此正交，次数不同的齐次多项式正交；该形式正定，于是 $cal(A)$ 成为内积空间，柯西–施瓦茨不等式与三角不等式成立。常数系数微分算子给出代数同态 $p mapsto p(partial)$，它把 $X_i$ 送到 $partial_i$，把乘积送到算子复合，并以 $p(partial) q$ 的常数项等于 $lr(chevron.l p, q chevron.r)_F$。

#theorem[伴随性与调和分解][
$ lr(chevron.l X_i p, q chevron.r)_F = lr(chevron.l p, partial_i q chevron.r)_F $，$ lr(chevron.l norm(x)^2 p, q chevron.r)_F = lr(chevron.l p, Delta q chevron.r)_F $；
每个次数为 $e + 2$ 的齐次多项式唯一地写成 $p = h + norm(x)^2 q$，其中 $h$ 调和而 $q$ 的次数为 $e$，并且 $norm(p)_F^2 = norm(h)_F^2 + norm(norm(x)^2 q)_F^2$。
]

#proof[
伴随性由单项式正交性逐项比较系数得到；被 $norm(x)^2$ 整除的多项式与调和多项式正交，故分解正交，而维数计数给出存在性与唯一性。
]

核 $L_(y,d) = (d!)^(-1) (sum_i overline(y_i) X_i)^d$ 再生求值，即 $lr(chevron.l L_(y,d), p chevron.r)_F = p(y)$，并给出逐点估计 $abs(p(y)) <= norm(y)^d norm(p)_F / sqrt(d!)$。内积在正交线性变换下不变；取标准复高斯乘积测度 $gamma_sigma$，则 $lr(chevron.l p, q chevron.r)_F = integral overline(p(z)) q(z) dif gamma_sigma (z)$。

#theorem[邦比耶里乘积不等式][
若 $P$、$Q$ 分别为 $k$、$l$ 次齐次，则
$ norm(P)_F norm(Q)_F <= norm(P Q)_F <= sqrt(binom(k + l, k)) norm(P)_F norm(Q)_F $。
以 $(m!)^(-1/2) norm(P)_F$ 归一化后，上界成为次乘性。
]

把乘积的系数按偏导展开并利用单项式正交性即得两界，同一展开还给出魏克正规序恒等式。此外，$k$ 次齐次的 $P$ 与任意 $f$ 满足 $norm(P f)_F <= norm(f)_F (1 + deg f)^(k/2) sum_alpha abs(c_alpha(P)) sqrt(alpha!)$。

设 $W$ 为有限正交变换群，$epsilon$ 为其特征标。等型投影自伴，并在等变子空间上恒等。根的乘积 $cal(D) = product_alpha ell_alpha$ 整除每个关于这些反射变号的多项式，且商唯一。沿各根方向依次求代数反导数再做投影，得到 $cal(D)(partial)$ 在对称等变子空间上的右逆，同时也是除以 $cal(D)$ 的费希尔伴随，其结果与根的排列无关。

设 $iota$ 为有限非空指标集，$Delta^iota$ 为标准单纯形，$K$ 次齐次多项式以 $lr(chevron.l P, Q chevron.r)_Delta = integral_(Delta^iota) P(r) Q(r) dif r$ 构成实内积空间。记 $c_k = K! / product_i k_i!$ 及 $M_k = c_k x^k$。

#theorem[对偶多项式基][
矩阵 $G_(k,l) = product_i (k_i + l_i)!$ 对称正定，而
$ D_l = sum_k ((2K + abs(iota) - 1)! / c_l) (G^(-1))_(k,l) x^k $
满足 $integral_(Delta^iota) M_k D_l dif r = delta_(k,l)$，因而是唯一确定的。每个 $D_l$ 在单纯形上的积分为 $1$，且 $sum_l D_l$ 在 $sum_i r_i = 1$ 上恒等于 $((K + abs(iota) - 1)!) / K!$。
]

当 $abs(iota) = 2$ 时，$D_l$ 限制到线段上恰为对偶伯恩斯坦多项式。

把 $bb(C)^m$ 与 $bb(R)^(2m)$ 等距等同，在 $bb(C)[z_1, dots, z_m, w_1, dots, w_m]$ 中以 $B_(j,k)$ 记 $(j,k)$ 次双齐次子空间，其维数为 $binom(m + j - 1, j) binom(m + k - 1, k)$。令 $Delta_bb(C) = sum_r partial_(z_r) partial_(w_r)$，$rho = sum_r z_r w_r$，$H_(j,k)$ 为 $B_(j,k)$ 中的调和子空间。

#theorem[双分次费希尔分解][
当 $m >= 1$ 时 $B_(j+1,k+1) = H_(j+1,k+1) plus.o rho B_(j,k)$，故 $B_(j,k) = plus.o_(s <= min(j,k)) rho^s H_(j-s,k-s)$，从而 $H_(j,k)$ 的维数由二项式差给出闭式。
]

#proof[
关键恒等式是对 $B_(j,k)$ 中任意 $P$ 成立的 $Delta_bb(C)(rho P) = rho Delta_bb(C) P + (m + j + k) P$；由此对 $min(j,k)$ 归纳即得分解。
]

限制到球面 $S^(2m-1)$ 得复球谐子空间 $cal(H)_(j,k)$，不同双次数在球面 $L^2$ 中正交。取实部并限于 $j <= k$ 得实折叠子空间，其维数在 $j = k$ 时为 $dim_bb(C) H_(j,j)$，在 $j < k$ 时为其两倍；这些实子空间两两正交，其线性张成在 $L^2(S^(2m-1))$ 中完备，可取为一组正交希尔伯特基。酉群在球面上传递并保持均匀测度，其拉回保持各 $cal(H)_(j,k)$ 且与 $Delta_bb(C)$ 交换；全部双分次球谐的线性张成在 $C(S^(2n-1), bb(C))$ 中一致稠密。对 $n >= 2$，均匀球面平均 $eta mapsto f(lr(chevron.l xi, eta chevron.r)_bb(C))$ 可化为单位圆盘上以 $(1 - r^2)^(n-2)$ 为权的极坐标积分。

对全纯多项式 $h$ 记 $abs(h)^2 = h(z) overline(h(w))$。多项式 $P(z, w)$ 称为埃尔米特的，若交换 $z_r$ 与 $w_r$ 并取系数共轭后不变；这等价于 $P(z, overline(z))$ 恒为实数。其埃尔米特秩为全体切片 $P(z, overline(w))$（$w$ 视为参数）所张成的全纯多项式空间的维数。

#theorem[符号平方和分解][
每个埃尔米特多项式可写成 $P = sum_(i=1)^p abs(h_i)^2 - sum_(j=1)^q abs(g_j)^2$，其中 $h_i$、$g_j$ 线性无关且 $p + q$ 等于 $P$ 的埃尔米特秩。最小分解的 $p$、$q$ 唯一，但分解本身在不定酉群 $U(p,q)$ 的作用下不唯一；齐次情形可取各 $h_i$、$g_j$ 同次齐次。线性拉回不增秩，可逆拉回与埃尔米特齐次化保持秩。
]

平方和多项式是最小分解中 $q = 0$ 的特殊情形，此时秩等于任一平方和表示中生成元所张成空间的维数。埃本费尔特猜想断言：若 $A$ 为非零埃尔米特多项式且 $A rho$ 是平方和，则其埃尔米特秩受 $n$ 的三角数阈值控制，落入由满足 $k(k+1)/2 < n$ 的最大 $k$ 所确定的区间。$A = 1$ 给出秩 $n$；$n = 2$、$A = rho$ 给出秩 $3$，恰达上界。多项式 $abs(z_0)^2 - abs(z_1)^2$ 是埃尔米特的，却不是平方和。
