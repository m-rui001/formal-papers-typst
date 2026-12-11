== 收缩磨光、二进平方函数与弹性张量

设 $E$ 为有限维实内积空间，$U subset E$ 为开集。若存在 $x_0 in E$ 与 $R > 0$，使得闭球 $overline(B)(x_0,R) subset U$，且对任意 $x in U$、$y in B(x_0,R)$ 与 $t in [0,1]$ 都有 $(1-t)x + t y in U$，则称 $U$ 关于球 $B(x_0,R)$ 星形。有界 Lipschitz 区域 $Omega$ 局部具有这一性质：在边界坐标图中，只要参数满足 $2 L b < a$，$Omega$ 与柱体的交就关于一个显式的内部球星形；由此得到 $overline(Omega)$ 的有限开覆盖以及从属于该覆盖的光滑单位分解。

#definition[收缩磨光算子][设 $rho$ 为支集在半径 $3/4$ 的闭球内的光滑径向概率核，$rho_delta (x) = delta^(-d) rho(delta^(-1)x)$。对 $0 < delta < R$ 令 $kappa_delta = 1 - delta/R$，并对支集在 $U$ 内的函数 $v$ 定义
$ S_delta v(x) = integral rho_delta (x - y) v(x_0 + kappa_delta^(-1)(y - x_0)) dif y. $
则 $S_delta v$ 是 $U$ 内的光滑试验函数。]

#theorem[收缩磨光的逼近与梯度估计][设 $U$ 关于 $B(x_0,R)$ 星形，$0 < delta < R$。若 $v in L^1(U)$，则 $integral_U norm(S_delta v - v) dif x -> 0$，并且 $S_delta v$ 在 $U$ 上依测度收敛于 $v$。若 $|v| <= M$ 几乎处处成立，则 $norm(S_delta v) <= M$ 且 $norm(nabla S_delta v) <= delta^(-1) M integral norm(nabla rho)$；若 $v$ 的零延拓是常数为 $C$ 的 $gamma$-Hölder 函数，则 $norm(nabla S_delta v) <= (delta^(gamma-1) / kappa_delta^gamma) C integral norm(nabla rho)$。对 $u in W_0^(1,p)(U)$ 恒有 $nabla(S_delta u) = kappa_delta^(-1) S_delta(nabla u)$。]
#proof[把 $U$ 以 $x_0$ 为中心按因子 $kappa_delta$ 收缩，所得集合仍留在 $U$ 内并留出宽度为 $r delta$ 的内部余量，再作通常的磨光逼近即可。梯度公式由变量替换与求导得到，Hölder 情形的界来自零延拓的 Hölder 估计。]

此外，对 $[0,infinity)$ 上凸且单调并满足 $Phi(0)=0$ 的 $Phi$，有逐点 Jensen 不等式 $Phi(norm(S_delta v(x))) <= S_delta(w)(x)$，其中 $w(z) = Phi(norm(v(z)))$。若 $u in W_0^(1,p)(Omega)$ 与一个在 $overline(Omega)$ 上连续的函数 $g$ 几乎处处相等，则 $g$ 在 $partial Omega$ 上为零。

二进立方体是形如 $Q_(k,m) = product_i [m_i 2^(-k), (m_i+1)2^(-k))$ 的半开立方体，其子立方体由上一层按各坐标二等分得到；一维情形即区间 $[a 2^(-ell), (a+1)2^(-ell))$，原点处的区间 $[0,2^(-k))$ 与壳层 $[2^(-k), 2^(-(k-1)))$ 是其中的基本例子。

#definition[二进鞅差与二进平方函数][设 $f$ 在每个二进立方体上可积。对二进立方体 $Q$，令 $Delta_Q f$ 为 $f$ 在 $Q$ 的各子立方体上的平均值与在 $Q$ 上的平均值之差。记 $cal(D)(Q_0)$ 为含于 $Q_0$ 的全体二进立方体，二进平方函数定义为
$ S_(Q_0) f(x) = lr(( sum_(Q in cal(D)(Q_0)) abs(Delta_Q f(x))^2 ))^(1/2). $
]

在弹性力学部分，$norm(dot)$ 表示 Frobenius 范数，$lr(chevron.l A, B chevron.r)$ 表示相应内积。三维与二维的 Voigt 表示分别给出对称矩阵与 $bb(R)^6$、$bb(R)^3$ 之间的线性同构，并保持内积；在平面情形，应力与工程应变的旋转矩阵由 Reuter 对角矩阵共轭，并互为转置取负。刚度与柔度矩阵在坐标架旋转下保持互逆，二维正交各向异性刚度对一切角度不变当且仅当两个主模量相等且 $2 c_33 = c_11 - c_12$；平面应力的各向同性刚度则对所有角度不变。

#definition[Walpole 投影与各向同性张量][设 $d >= 1$。对实方阵 $A$ 令 $"dev"(A) = A - d^(-1) op("tr")(A) 1$，并令 $cal(J)$ 为恒等矩阵与自身的张量积除以 $d$，$cal(K) = cal(I) - cal(J)$，其中 $cal(I)$ 为四阶对称恒等张量。则 $cal(J)$ 与 $cal(K)$ 分别把对称矩阵投到球形部分与偏量部分，且 $norm(A)^2 = d^(-1) op("tr")(A)^2 + norm("dev"(A))^2$。形如 $a cal(J) + b cal(K)$ 的四阶张量称为各向同性张量，取 $a = d kappa$、$b = 2 mu$ 即得各向同性线弹性刚度。]

设 $f$ 在正象限上置换等变。若对称矩阵 $U$ 谱分解为 $U = Q^top op("diag")(v) Q$，则 $Phi(U) = Q^top op("diag")(f(v)) Q$ 定义了正定对称矩阵锥上的各向同性张量函数，且由 $f$ 唯一确定。

#theorem[各向同性张量函数的单调性等价][设 $f$ 在正象限上置换等变，$Phi$ 为其诱导的张量函数。则 $Phi$ 在正定对称矩阵锥上关于 Frobenius 内积单调，当且仅当 $f$ 在正象限上关于欧氏内积单调。若 $Phi$ 在该锥上为 $C^1$，则相应的强单调性也彼此等价。]
#proof[正交共轭保持 Frobenius 内积，并在对角矩阵上化为欧氏内积；把两个正定矩阵同时对角化即可把矩阵不等式化为向量不等式，反向则取对角矩阵。强单调性的情形对导数作同样处理。]

若 $f$ 是正象限上某个 $C^2$ 势的梯度，则其 Jacobi 矩阵处处对称，且 $f$ 单调当且仅当这些 Jacobi 矩阵半正定。

各向同性弹性静力 Green 张量的 Fourier 符号 $hat(Gamma)_0(xi)$ 是零次齐次的偶函数，按 Walpole 投影分解为局部各向同性部分与非局部部分；它把 $xi$ 与自身的张量积映为其 $d lambda_J$ 倍，把横向剪切模态映为其 $(2 mu_0)^(-1)$ 倍，并在 $kappa_0, mu_0 > 0$ 时半正定。声张量 $Q(D,n)_(i k) = sum_(j,l) n_j D_(i j k l) n_l$ 满足 Legendre–Hadamard 恒等式 $v^top Q(D,n) v = lr(chevron.l v times n, D : (v times n) chevron.r)$。以 $J_2$ 偏量不变量定义的 von Mises 屈服函数给出关联塑性，其径向返回映射满足 Karush–Kuhn–Tucker 互补条件与耗散恒等式 $lr(chevron.l sigma, Delta epsilon^p chevron.r) = Delta gamma sigma_y$，相应的切线刚度无条件半正定。

#theorem[单块 Biot 变分问题的适定性][设 $U$、$Q$ 为完备实 Hilbert 空间，$m_U$、$a_E$、$m_P$、$a_D$ 为连续双线性形式，$b$ 为耦合形式，$rho, S_epsilon >= 0$，$tau > 0$。若 $a_E$ 与 $a_D$ 强制，$m_U$ 与 $m_P$ 半正定，则
$ A((u,p),(v,q)) = frac(rho, tau^2) m_U(u,v) + a_E(u,v) - alpha b(v,p) + alpha b(u,q) + S_epsilon m_P(p,q) + tau a_D(p,q) $
是强制形式，因而对每个连续线性泛函 $ell$ 存在唯一的 $x$ 满足 $A(x,y) = ell(y)$，并且 $norm(x) <= c^(-1) norm(ell)$，其中 $c$ 为强制常数。在不可渗透且不可压缩的极限 $S_epsilon = 0$、$a_D = 0$ 下，加入压力稳定项 $beta a_"stab"(p,q)$（$beta > 0$）可恢复强制性。]
#proof[反对称耦合项在对角线上相消，$A(x,x)$ 由质量、弹性与扩散三项控制；应用 Lax–Milgram 定理即得唯一可解性与稳定性估计。]

该单块形式与含二阶固体惯性、一阶流体储量的后向 Euler 时间步等价。
