== 单位球上的加权 Bergman 理论、Békollé–Bonami 权类与双单叶函数

设 $X$ 为复赋范空间，$Y$ 为复 Banach 空间。称开集 $U subset X$ 上的映射 $F : U -> Y$ 为复解析的，若它在每一点复 Fréchet 可微。记 $P_s(F)(z) = frac(1, s!) D^s F(0)(z, dots, z)$ 为 $F$ 在原点的 $s$ 次齐次 Taylor 项，它对复数乘法的 $s$ 次齐次性是直接的。

#theorem[无限维解析性][设 $X$ 为复赋范空间，$Y$ 为复 Banach 空间，$U subset X$ 为开集。则 $U$ 到 $Y$ 的映射复解析当且仅当它处处复 Fréchet 可微，此时它各阶连续可微。若 $F$ 在半径 $R > 0$ 的开球上复 Fréchet 可微且 $norm(F) <= M$，则对球内每一点 $z$ 有
$ F(z) = sum_(s >= 0) P_s(F)(z), quad norm(P_s(F)(z)) <= M lr((frac(norm(z), R)))^s, $
且该级数在同心子球上一致收敛，余项由几何级数控制。]

#proof[在有限维切片上用多圆盘上的混合导数 Cauchy 估计与 Osgood 光滑性，再以范数逼近回到一般情形；齐次项的范数估计给出绝对收敛与同心子球上的一致收敛。]

特别地，若整映射 $F$ 全局有界，则对一切 $s >= 1$ 有 $P_s(F) = 0$，即 $F$ 为常值，这是 Liouville 定理的 Banach 空间形式。当 $dim X > 1$ 时，任一正次数的多重线性型都在单位球面上某点处沿对角线取零，因此正次数齐次项不可能处处非零。

记 $bb(B)^n$ 为 $bb(C)^n$ 中的开单位球，$tau(bb(B)^n) = lr(\{ r in bb(R)^n | r_j >= 0, norm(r) < 1 \})$ 为其 Reinhardt 基，$Delta_n = lr(\{ rho in (0, infinity)^n | sum_(j=1)^n rho_j < 1 \})$ 为标准开单纯形。

#proposition[单纯形上的 Dirichlet 积分与平方根换元][设 $beta_0 > 0$，$beta_j > 0$。则
$ integral_(Delta_n) (1 - sum_(j=1)^n rho_j)^(beta_0 - 1) product_(j=1)^n rho_j^(beta_j - 1) dif rho = frac(Gamma(beta_0) product_(j=1)^n Gamma(beta_j), Gamma(beta_0 + sum_(j=1)^n beta_j)), $
且 $rho |-> (sqrt(rho_1), dots, sqrt(rho_n))$ 给出 $Delta_n$ 与 $tau(bb(B)^n)$ 之间的换元。特别地，当 $nu > -1$ 时，$Delta_n$ 上任何有界可测函数都对权 $(1 - sum_j rho_j)^nu product_j rho_j^(p_j)$ 可积。]

#proof[对各坐标逐次作 Beta 积分并用 Fubini 定理即得积分公式；平方根换元由逐坐标变换的 Jacobi 行列式给出。]

对 $nu > -1$，令 $dif v_nu (z) = c_(n, nu) (1 - norm(z)^2)^nu dif cal(V)(z)$，其中 $c_(n, nu) = frac(Gamma(n + nu + 1), pi^n Gamma(nu + 1))$；这是 $bb(B)^n$ 上的概率测度，并在酉群作用下不变。坐标平方模映射 $z |-> (abs(z_1)^2, dots, abs(z_n)^2)$ 把球上的 Lebesgue 测度推为 $pi^n$ 倍的 $Delta_n$ 上的 Lebesgue 测度，于是径向积分化为单纯形上的积分。记 $cal(A)_(nu)^2(bb(B)^n)$ 为 $L^2(bb(B)^n, dif v_nu)$ 中具有全纯代表元的闭子空间，$bb(P)_nu$ 为到该子空间的正交投影；点值泛函在紧子集上一致有界，故该空间可分。

#theorem[单项式正交基与 Bergman–Toeplitz 算子][设 $nu > -1$。则
$ integral_(bb(B)^n) abs(z^alpha)^2 dif v_nu (z) = frac(alpha! Gamma(n + nu + 1), Gamma(n + abs(alpha) + nu + 1)), $
且规格化单项式 $e_alpha = omega_(nu, alpha) z^alpha$ 构成 $cal(A)_(nu)^2(bb(B)^n)$ 的完备标准正交基，并有 $chevron.l e_beta, u chevron.r = omega_(nu, beta)^(-1) frac(partial^beta u(0), beta!)$。对 $a in L^infinity(dif v_nu)$，压缩算子 $T_a = bb(P)_nu M_a$ 满足 $norm(T_a) <= norm(a)_(infinity)$ 与 $T_a^* = T_(bar(a))$，并在酉变换下协变；多环面不变的符号被同一组基对角化。]

#proof[由极坐标与单纯形换元，不同单项式正交且范数可精确计算；完备性来自全纯函数 Taylor 展开在同心球上的一致收敛；Toeplitz 算子的范数估计、伴随与协变性由正交投影和逐点乘法的有界性直接推出。]

转到单位圆盘 $bb(D)$。对单位圆周上规格化长度为 $ell$ 的弧 $I$，Carleson 方块 $S(I)$ 由 $1 - norm(z) <= ell$ 界定，其 $rho$-上半部 $T_rho(I)$ 再要求 $(1 - rho) ell < 1 - norm(z)$。给定旋转参数 $alpha$，$cal(D)(alpha)$ 的第 $n$ 代弧长为 $2^(-n)$、起点为 $alpha + k 2^(-n)$；相应的上半部唯一地铺满 $bb(D)$，并给出树状的双曲伪度量 $beta_(cal(D)(alpha))(z, zeta)$。通常的双曲距离被 $6 (1 + beta_(cal(D)(alpha)))$ 控制，反向的常数不存在：跨根射线的点对可使二进距离任意大而双曲距离保持有界。

#definition[Békollé–Bonami 权类][设 $Omega subset bb(D)$ 可测，$p > 1$，$w$ 在 $Omega$ 上几乎处处正且有限，并且 $integral_Omega w dif A < infinity$。称 $w in B_(p, Omega)$，若
$ op("sup")_(I) lr((frac(1, abs(S(I))) integral_(S(I) inter Omega) w dif A)) lr((frac(1, abs(S(I))) integral_(S(I) inter Omega) w^(-1/(p-1)) dif A))^(p-1) < infinity, $
上确界取遍所有 Carleson 方块；当 $p = 1$ 时，改要求受限极大算子 $M_Omega w$ 几乎处处被某个常数倍的 $w$ 控制。把 $I$ 限制为 $cal(D)(alpha)$ 中的方块，即得二进类 $B_(p, cal(D)(alpha), Omega)$。]

#theorem[极大算子刻画与 Bergman 投影的加权有界性][设 $1 < p$，$Omega subset bb(D)$ 可测，$w$ 可测且 $0 < integral_Omega w dif A < infinity$。则 $w in B_(p, cal(D)(alpha), Omega)$ 当且仅当二进受限极大算子 $M_(cal(D)(alpha), Omega)$ 在 $(Omega, w dif A)$ 上是弱型 $(p, p)$ 的；在整个圆盘上，这一条件又等价于 $L^p(w dif A)$ 上的强型有界性。又若 $w in B_2(bb(D))$，则解析 Bergman 投影与调和 Bergman 投影在 $L^2(bb(D), w dif A)$ 上有界。]

#proof[正向由方块上的测度比较与二进极大算子的弱型估计得到，反向由特征的定义直接读出；圆盘上的强型刻画使用两个加权二进极大算子的逐点控制。正 Bergman 核被三个平移网格 $alpha in {0, 1/3, 2/3}$ 上的 Carleson 平均算子之和控制，再作对偶即得投影的加权估计。]

常值权属于上述所有类；而临界径向权 $w(z) = 1 - norm(z)^2$ 不属于 $B_2(bb(D))$，此时解析 Bergman 投影在 $L^2(w dif A)$ 上无界。

最后考虑单位圆盘上的单叶函数。记 $cal(S)$ 为满足 $f(0) = 0$、$f'(0) = 1$ 的单叶全纯函数类，$Sigma$ 为其逆函数仍在 $bb(D)$ 上单叶的子类。对 $m >= 1$，$cal(A)^((m))$ 由 Taylor 系数仅在次数模 $m$ 余 1 处可能非零的规格化全纯函数组成，这等价于旋转等变性 $f(omega z) = omega f(z)$，其中 $omega = e^(2 pi i / m)$；令 $Sigma_m = cal(A)^((m)) inter Sigma$。

#proposition[m 重对称双单叶函数][设 $m >= 1$。若 $F in cal(S)$，则规格化的 $m$ 次根拉回 $h(z) = (F(z^m))^(1/m)$ 属于 $cal(A)^((m)) inter cal(S)$，且 $F in Sigma$ 当且仅当 $h in Sigma_m$；此时逆函数的系数满足 $b_(m+1) = -a_(m+1)$ 与 $b_(2m+1) = (m + 1) a_(m+1)^2 - a_(2m+1)$。对 $abs(c) <= 1$，$f_(m,c)(z) = z (1 - c z^m)^(-1/m)$ 与 $f_(m,-c)$ 互为双单叶逆对，故 $f_(m,c) in Sigma_m$；而 $m$ 重 Koebe 函数 $k_m(z) = z (1 - z^m)^(-2/m)$ 属于 $cal(A)^((m)) inter cal(S)$ 却不属于 $Sigma_m$。]

#proof[旋转等变性在根拉回下保持，而局部反演的旋转等变性给出逆函数仍具 $m$ 重对称性；系数关系由比较函数与其反演的幂级数得到；Koebe 函数的例外性由其显式表达式直接验证。]

$Sigma$ 中的典型例子有 $frac(z, 1 - c z)$（$abs(c) <= 1$）、$-log(1 - z)$ 与 $frac(1, 2) log frac(1 + z, 1 - z)$，它们的逆分别由 $frac(w, 1 + c w)$、$frac(e^w - 1, e^w)$ 与 $frac(e^(2w) - 1, e^(2w) + 1)$ 给出。对一般双单叶逆对有 $b_3 = 2 a_2^2 - a_3$，并且在 Koebe 圆盘 $abs(w) < 1/4$ 上恒有 $f(g(w)) = w$。
