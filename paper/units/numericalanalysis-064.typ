== 线性多步法与 Parareal 时间并行迭代

#definition[线性多步格式与稳定性概念][
设 $k >= 1$，$alpha = (alpha_0, dots, alpha_k)$、$beta = (beta_0, dots, beta_k)$ 为实向量。称
$ sum_(j=0)^k alpha_j y(t + j h) = h sum_(j=0)^k beta_j y'(t + j h) $
为 $k$ 步线性多步格式，其生成多项式为 $rho(zeta) = sum_j alpha_j zeta^j$ 与 $sigma(zeta) = sum_j beta_j zeta^j$。若 $alpha_k = 1$ 则称规范化，若 $beta_k = 0$ 则称显式。定义截断缺陷
$ cal(L)_cal(M)(y,y';t,h) = sum_(j=0)^k (alpha_j y(t + j h) - h beta_j y'(t + j h)), $
并令 $C_0(cal(M)) = sum_j alpha_j$，而对 $q >= 1$，
$ C_q(cal(M)) = frac(1,(q+1)!) sum_(j=0)^k j^(q+1) alpha_j - frac(1,q!) sum_(j=0)^k j^q beta_j. $
若 $C_0 = C_1 = 0$ 则称相容；若 $C_q = 0$ 对所有 $0 <= q <= p$ 成立，则称至少 $p$ 阶相容。记 $C_rho$ 为相应的 Frobenius 伴随矩阵，若存在 $K >= 1$ 使 $norm(C_rho^n)_infinity <= K$ 对所有 $n$ 成立，则称格式零稳定。再令 $pi_(cal(M))(zeta;q) = rho(zeta) - q sigma(zeta)$；若 $alpha_k - q beta_k != 0$ 且 $pi_(cal(M))(zeta;q)$ 的全部复根满足 $|zeta| < 1$，则称 $q$ 属于绝对稳定区域 $cal(S)(cal(M))$。若开左半平面 $lr(\{ q in bb(C) | op("Re") q < 0 \})$ 含于其中，则称格式为多步 $A$ 稳定。
]

由 Taylor 展开直接得到 $C_0(cal(M)) = rho(1)$ 与 $C_1(cal(M)) = rho'(1) - sigma(1)$，故相容等价于 $rho(1) = 0$ 且 $rho'(1) = sigma(1)$。更一般地，至少 $p$ 阶相容当且仅当对每个次数不超过 $p$ 的实多项式 $P$ 都有 $cal(L)_cal(M)(P,P';0,1) = 0$；当 $y in C^(p+1)$ 时，积分余项还给出缺陷由 $h^(p+1)$ 与 $max norm(y^((p+1)))$ 控制的估计。

#theorem[零稳定性与多步收敛][
设 $k >= 1$ 且格式规范化。格式零稳定当且仅当 $rho$ 满足 Dahlquist 根条件：$rho$ 的全部复根位于闭单位圆盘内，且落在单位圆上的根都是单根。若 $f$ 为 $L$-Lipschitz，且 $|h| thin |beta_k| L < 1$，则隐式步存在唯一解；若 $norm(C_rho^n)_infinity <= K$ 且局部截断缺陷不超过 $C h^(p+1)$，则当 $K h |beta_k| L <= 1/2$ 时整体误差为 $O(h^p)$。在常系数复标量方程 $y' = mu$ 上，规范化格式收敛当且仅当它既零稳定又相容。
]

#proof[
关键是把多步递推写成伴随矩阵的迭代，并将局部缺陷求和后用离散 Grönwall 引理吸收来自隐式项的 Lipschitz 贡献。常系数标量方程的收敛性同样归结为伴随矩阵幂的一致有界性与生成多项式在原点的展开条件。
]

#proposition[Dahlquist $G$ 稳定性与稳定域][
在实内积空间上，对元组 $v = (v_0, dots, v_(k-1))$ 令
$ norm(v)_G^2 = sum_(i,j) G_(i j) chevron.l v_i, v_j chevron.r . $
若互素的实多项式 $alpha, mu$ 次数不超过 $k$、最大次数为 $k$，且在 $|zeta| > 1$ 上 $op("Re")(alpha(zeta)/mu(zeta)) > 0$，则 Dahlquist $G$ 稳定性定理断言存在实对称正定矩阵 $G$，使上述二次型给出格式的耗散稳定性估计；其正性可由 Fejér–Riesz 谱分解得到。另一方面，多步 $A$ 稳定等价于左半平面包含于绝对稳定区域；隐式梯形法的绝对稳定区域恰为开左半平面，而 Leap-Frog 方法的绝对稳定区域为空。若 $pi_(cal(M))(zeta;q)$ 在 $|zeta| >= 1$ 有根，则 $q$ 不在绝对稳定区域内；若 $q$ 属于其闭包且有这样的根，则 $q$ 位于稳定域边界。
]

Schur 多项式、满足 Dahlquist 根条件的多项式与 von Neumann 多项式之间形成严格包含链；对实二次多项式 $X^2 - 2 b X + c$，Schur 判据为 $|c| < 1$、$|b| < (1+c)/2$，闭圆盘情形只需将这些严格不等号改为非严格不等号。Adams 方法的 $rho_k(zeta) = zeta^k - zeta^(k - 1)$ 总满足根条件，零稳定性常数可取 $1$；显式 Adams–Bashforth 方法相容当且仅当导数权重之和为 $1$。反向差分公式中，$upright("BDF1")$、$upright("BDF2")$ 为 $A$ 稳定，$upright("BDF3")$ 非 $A$ 稳定，而 $upright("BDF7")$ 因相应多项式存在单位圆外根而零不稳定。

#proposition[变步长 BDF2 与离散正交卷积][
设步长 $tau_k > 0$，$r_k = tau_k / tau_(k-1)$（$k >= 2$）。变步长 $upright("BDF2")$ 的核满足
$ b_0^((n)) = frac(1 + 2 r_n, tau_n (1 + r_n)), quad b_1^((n)) = - frac(r_n^2, tau_n (1 + r_n)), $
其余核为零，并定义后向差分算子
$ D_2 w^n = sum_(k=1)^n b_(n - k)^((n)) (w^k - w^(k - 1)). $
令 $rho_k = r_k / (1 + 2 r_k)$，离散正交卷积核为
$ theta_j^((n)) = cases(tau_n (1 - rho_(n - j)) product_(i = n - j + 1)^n rho_i & "若" j < n, 0 & "若" j >= n). $
则左右正交关系成立：
$ sum_(m=k)^n theta_(n-m)^((n)) b_(m-k)^((m)) = sum_(m=k)^n b_(n-m)^((n)) theta_(m-k)^((m)) = delta_(n k), $
并且 $sum_(m=1)^n theta_(n-m)^((n)) D_2 w^m = w^n - w^(n - 1)$。这些核严格为正，行和为 $tau_n$；当各相邻步长比不超过 $4.8645$ 时，$upright("BDF2")$ 核矩阵与离散正交卷积核矩阵均半正定。另在最大步长 $tau_"max"$ 下，Peano 核截断误差满足 $|u'(t_n) - D_2 u^n| <= frac(1,3) tau_n tau_"max" M_3$。
]

对时间并行迭代，令非负参数 $a,b,gamma,delta$ 给出
$ e_(0,k) = 0, quad e_(n+1,0) = gamma + b e_(n,0), quad e_(n+1,k+1) = a e_(n,k) + b e_(n,k+1) + delta . $
该离散递推具有非负性与比较原理。其生成函数的关键恒等式是
$ (1 - x)^(-(k+1)) = sum_(j >= 0) binom(k + j, j) x^j, $
在 $b zeta < 1$ 及 $a zeta / (1 - b zeta) < 1$ 下，可得二项式型上界。

#theorem[Parareal 误差界与多级收敛][
设 $a,b,gamma,delta >= 0$，则由上述递推定义的误差由显式的二项式加缺陷上界控制。对两层 Parareal，若细求解器具有统一误差，则误差由细求解器缺陷、初值滚动误差及二项式迭代项共同估计；当细求解器为精确传播时，在固定时间区间上误差随迭代次数 $k$ 超线性下降，主阶由 $(a / Delta T)^k$ 刻画。对多级 Parareal，在每次加密因子 $N$、各层固定迭代次数且粗步长按 $Delta T_j = N^j Delta T_0$ 选取时，误差关于层数一致有界；若粗求解器本身精确，则在迭代次数不少于相应块长时有限步终止。
]

#proof[
关键是把误差递推按迭代次数求和，并用负二项级数展开生成函数；非负系数使逐项比较成为可能，从而得到二项式型误差界。对两层格式，固定时间区间上的块长有限，二项式系数与幂次比值的组合给出随 $k$ 的超线性衰减，而细求解器误差作为附加缺陷项出现。多级情形先逐层代入递推，再对各层的误差传播乘积使用几何级数估计，即得关于层数一致的界。
]
