== 离散谱集、指数基与算子值谱分解

设 $G$ 为交换群，记 $hat(G)_u$ 为 $G$ 上取值于单位圆的特征标所成的群。对有限集 $Omega subset G$ 与特征标 $chi$，归一化特征向量
$ e_(Omega, chi)(x) = abs(Omega)^(-1/2) chi(x) $
是 $ell^2(Omega)$ 中的单位向量，两个这样的向量之内积为
$ abs(Omega)^(-1) sum_(x in Omega) overline(chi_1(x)) chi_2(x) $。

#definition[离散谱对][设 $Omega subset G$ 有限非空，$Lambda subset hat(G)_u$ 有限。若 $lr({ e_(Omega, chi) | chi in Lambda })$ 是 $ell^2(Omega)$ 的标准正交基，则称 $(Omega, Lambda)$ 为离散谱对，并称 $Omega$ 为离散谱集。]

#theorem[谱对的刻画][设 $Omega subset G$ 有限非空，$Lambda subset hat(G)_u$ 有限。则 $(Omega, Lambda)$ 为离散谱对当且仅当 $abs(Lambda) = abs(Omega)$ 且
$ sum_(x in Omega) overline(chi_1(x)) chi_2(x) = abs(Omega) delta_(chi_1, chi_2) quad (chi_1, chi_2 in Lambda) $。
若 $iota$ 有限非空，$p : iota -> G$ 单射，$c : iota -> hat(G)_u$，则特征求值矩阵 $M_(j k) = c_j(p_k)$ 为复 Hadamard 矩阵当且仅当 $lr({p_k | k in iota})$ 与 $lr({c_j | j in iota})$ 构成离散谱对。]

#proof[第一部分是有限维空间中的正交性判别：个数等于维数的标准正交族必为基。第二部分把矩阵不同行的正交性翻译成特征标在 $p(iota)$ 上的正交关系。]

谱对在平移 $a + Omega$、特征标逐点乘以一个固定特征标、群同构搬运以及直和补零 $Omega times lr(\{0\})$ 之下保持不变；若 $Omega$ 含于子群 $H$，则把特征标限制到 $H$ 仍得到 $H$ 中的谱对。在有限环面 $(bb(Z)\/q bb(Z))^iota$ 上，$x |-> exp(2 pi i (xi dot x)/q)$ 给出全部特征标，因而全集与它们构成谱对。反之，若 $Omega$ 以平移铺满有限群 $G$，则 $abs(Omega)$ 整除 $abs(G)$。

转到欧氏空间。设 $Omega subset bb(R)^d$ 可测且测度有限。对 $xi in bb(R)^d$ 令 $e_xi(x) = exp(2 pi i chevron.l xi, x chevron.r)$，则 $norm(e_xi)^2 = abs(Omega)$，而两指数函数的内积为
$ integral_Omega exp(2 pi i chevron.l xi_2 - xi_1, x chevron.r) dif x $。

#definition[指数 Riesz 基][设 $Lambda subset bb(R)^d$。若存在 $0 < A <= B$，使对任意有限集 $Lambda_0 subset Lambda$ 与任意标量族 $(c_xi)$ 有
$ A sum_(xi in Lambda_0) abs(c_xi)^2 <= norm(sum_(xi in Lambda_0) c_xi e_xi)^2 <= B sum_(xi in Lambda_0) abs(c_xi)^2 $，
且 $lr({e_xi | xi in Lambda})$ 的闭线性张成等于 $L^2(Omega)$，则称该指数族为 $L^2(Omega)$ 的 $(A, B)$-Riesz 基。]

指数 Riesz 基的界在平移 $Omega$、给每个向量乘以单位模数复数时不变，在各向同性伸缩 $c Omega$ 与频率 $c^(-1) Lambda$ 下乘以 $abs(c)^d$。整数格 $bb(Z)^d$ 给出中心立方体与单位立方体上的标准正交基。

#theorem[域极限定理][设可测集 $D_n subset Omega$ 从内外两侧单调逼近可测集 $D subset Omega$，即 $D_n inter D arrow.t D$ 且 $D_n union D arrow.b D$ 几乎处处成立。设 $g_i in L^2(Omega)$，$I_n subset iota$ 为递增的指标集，且 $lr({g_i | i in I_n})$ 限制到 $L^2(D_n)$ 后是 $(alpha_0, beta_0)$-Riesz 基。则限制族 $lr({g_i |_D | i in union.big_n I_n})$ 是 $L^2(D)$ 的 $(alpha_0, beta_0)$-Riesz 基。]

#proof[限制算子 $L^2(Omega) -> L^2(D_n)$ 是压缩的，故上界直接取极限；下界由内逼近与范数的单调收敛得到，完备性由外逼近的稠密性得到。]

若指数族是 $L^2(Omega)$ 上的 Riesz 序列，则频率必一致分离，因而收敛的频率列不能生成 Riesz 序列。

再看距离集。称 $E subset bb(R)^d$ 有正上球密度，如果存在 $c > 0$，使任意大的球 $B(x, R)$ 满足 $c abs(B(x, R)) <= abs(E inter B(x, R))$；对点集相应地考虑计数密度。

#theorem[大距离定理][设 $d >= 2$。若可测集 $E subset bb(R)^d$ 有正上球密度，则存在 $R_0$，使每个 $t >= R_0$ 都能写成 $t = norm(x - y)$，$x, y in E$。若 $Lambda$ 有正上球计数密度且 $C$-一致离散，则对 $0 < epsilon <= C/2$，开加厚 $Lambda + B(0, epsilon)$ 实现所有充分大的距离。]

#proof[取含于大球内的有限测度子集 $S subset E$，指示函数的 Fourier 变换之模平方的自相关给出 $abs(S inter (y + S))$。若某距离 $t$ 未被实现，则该函数与球面测度的 Fourier 变换正交，这与尺度不变的低频能量下界矛盾；最后令 $S$ 增大逼近 $E$。]

加厚集的距离集恰为与原距离集相距小于 $2 epsilon$ 的非负实数。维数条件是尖锐的：一维时整数格的加厚虽有正上球密度，却漏掉全部半整数距离。

实 Fourier 级数方面，在 $[0, T]$ 上令 $omega_n = 2 pi n / T$，并以 $S_N[f]$ 记 $N$ 阶实三角部分和。若 $f$ 的导数可积且 $f(T) = f(0)$，则 $S_N[f'] = (S_N[f])'$；若 $f(T) != f(0)$，则 $S_N[f]$ 不可能在 $[0, T]$ 上一致收敛到 $f$，而在内点可微处仍逐点收敛。单位圆上的角向 $C^(kappa, alpha)$ 空间对逐点乘法构成 Banach 代数，对称 Laurent 截断与角向求导可交换。

最后考虑算子值符号。设 $H$ 为复 Hilbert 空间，$p(z) = sum_(k=-n)^n p_k z^k$ 为系数取自 $cal(B)(H)$ 的 Laurent 多项式，其 Toeplitz 算子 $T_p$ 是双向 Laurent 算子在 Hardy 子空间上的压缩。

#theorem[算子值 Fejér–Riesz 定理][若对单位圆上每个 $z$ 有 $p(z) >= 0$，则存在算子多项式 $q(z) = sum_(k=0)^n q_k z^k$，使 $p(z) = q(z)^dagger q(z)$，并且 $T_q^dagger T_q = T_p$。]

#proof[把符号嵌入双向移位的 Laurent 算子表示，正性经有限维算子块 UL Cholesky 分解化为 Gram 分解；解析符号的 Toeplitz 算子具有乘法性，由此得到分解并验证 $q$ 的外性。]

标量情形中，若进一步要求 $q$ 在开单位圆内无零点且 $q(0) > 0$，则分解唯一；此时 $T_q$ 的值域在 $ell^2(bb(N))$ 中稠密，而 $q(z) = z$ 说明无零点条件不可省。等距算子 $V$ 若满足 $inter.big_k op("Ran") V^k = lr(\{0\})$，则 $V$ 酉等价于 $ell^2(bb(N), cal(W))$ 上的单侧移位，其中 $cal(W) = (op("Ran") V)^perp$ 是游荡子空间。右半平面的 $H^1$ 函数可分解为两个 $H^2$ 函数之积，其边界迹落在支集在 $(0, infinity)$ 内的 Paley–Wiener 空间中。
