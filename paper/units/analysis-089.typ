== 单位圆盘上的 Corona 定理、显式插值与传递自同构分类

设 $f : bb(C) -> bb(C)$ 实可微。其实线性导数在 $1$ 与 $i$ 处的取值决定两个复数
$partial_z f(z) = frac(D f(z)(1) - i D f(z)(i), 2)$ 与
$partial_(overline(z)) f(z) = frac(D f(z)(1) + i D f(z)(i), 2)$。
复 Jacobi 行列式为 $J_f(z) = norm(partial_z f(z))^2 - norm(partial_(overline(z)) f(z))^2$，
逐点 Beltrami 系数为 $mu_f(z) = partial_(overline(z)) f(z) slash partial_z f(z)$，分母为零时约定取 $0$。这些量只依赖于 $f$ 在该点的芽。实数 $k$ 称为可容许的 Beltrami 偏心率界，若 $0 <= k < 1$；相应的极大伸缩率为 $K(k) = frac(1 + k, 1 - k)$，其反函数为 $k(K) = frac(K - 1, K + 1)$。

#definition[规范化的仿射 Beltrami 映射][对 $c in bb(C)$，令 $f_c(z) = frac(z + c overline(z), 1 + c)$。若 $norm(c) < 1$，则 $f_c$ 是 $bb(C)$ 上的同胚。]

#proof[由 $norm(c) < 1$ 得 $1 + c != 0$，故 $f_c$ 是可逆的实线性映射，从而是同胚；它的 Beltrami 系数恒为 $c$。]

Wolff 的证明以势论估计为起点：以 $log frac(1, norm(z))$ 为权的 Green 恒等式把单位圆盘 $bb(D)$ 上函数的 Laplacian 与边界积分联系起来。若 $f$ 在半径大于 $1$ 的圆盘上全纯，且在闭单位圆盘上 $norm(f) <= 1$，则
$integral.double_(bb(D)) norm(f'(z))^2 (1 - norm(z)^2) dif A(z) <= pi$，
再由 Möbius 变换得到一般的 Carleson 测度嵌入，其常数是显式的普适常数。设全纯组 $f_1, dots, f_n$ 满足 $max_m norm(f_m(z)) >= delta > 0$，记 $S = sum_m norm(f_m)^2$，并令
$phi_j = frac(overline(f_j), S)$，$G_(j k) = phi_j partial_(overline(z)) phi_k$。
这一 Koszul 单位分解及其 $overline(partial)$ 数据满足一致的逐点界。

#theorem[单位圆盘上的 corona 定理][设 $f_1, dots, f_n$ 在 $bb(D)$ 上全纯，且对一切 $z in bb(D)$ 有 $max_j norm(f_j(z)) >= delta > 0$。则存在 $bb(D)$ 上的全纯函数 $g_1, dots, g_n$，使 $sum_(j=1)^n f_j g_j = 1$，且各 $norm(g_j)$ 被只依赖于 $n$ 与 $delta$ 的常数控制。]

#proof[先解方程 $partial_(overline(z)) a_(j k) = G_(j k)$，得到光滑解；再用 Hahn–Banach 延拓、$L^1$ 与 $L^infinity$ 的对偶以及 $H^2$ 校正把这些解改造成全纯解。所需的能量估计由 Carleson 嵌入给出。]

Peter Jones 给出了插值问题的显式构造。把 $bb(D)$ 中的点列按模长递增排序，模长相同者按指标排序。对一致分离序列 $lr((z_k))_(k in bb(N))$，令
$Phi_k(w) = sum_(k lt.eq j) frac(1 + overline(z_j) w, 1 - overline(z_j) w) (1 - norm(z_j))$
为尾部 Herglotz 和，$B_k$ 为去掉第 $k$ 个因子的 Blaschke 乘积，第 $k$ 个插值项由 $w_k$、$B_k$、核 $frac(1 - norm(z_k)^2, 1 - overline(z_k) zeta)$ 的平方以及一个相位指数因子组成。

#theorem[显式 Carleson 插值定理][设 $lr((z_k))_(k in bb(N))$ 是 $bb(D)$ 中分离常数为 $delta > 0$ 的一致分离序列。则对任意有界目标序列 $lr((w_k))$，存在 $bb(D)$ 上的有界全纯函数 $F$ 使 $F(z_k) = w_k$，且 $norm(F)_infinity$ 被只依赖 $delta$ 的常数与 $sup_k norm(w_k)$ 的乘积控制。有限集与任意集合的变体由同一构造给出。]

#proof[插值函数是上述各项的级数；逐项估计给出级数的收敛与范数界，在 $z_k$ 处其余各项由分离条件消失。]

圆盘上的双曲几何提供了除法工具。记伪双曲距离 $rho(z, w) = norm(frac(z - w, 1 - overline(w) z))$，则
$1 - rho(z, w)^2 = frac((1 - norm(z)^2)(1 - norm(w)^2), norm(1 - overline(w) z)^2)$。
对合 Möbius 自同构 $phi_a(z) = frac(a - z, 1 - overline(a) z)$ 保持 $bb(D)$ 与 $rho$，并满足 $phi_a(0) = a$、$phi_a(phi_a(z)) = z$。

#proposition[有限 Blaschke 除法界][设 $f$ 在 $bb(D)$ 上有界全纯，$norm(f) <= M$，且在有限集 $F subset bb(D)$ 的每点处为零。则对一切 $w in bb(D)$，
$norm(f(w)) <= M product_(a in F) rho(w, a)$。]

#proof[对单个零点 $a$ 作分解 $f = q (z - a)/(1 - overline(a) z)$ 且 $norm(q) <= M$，再对有限个零点归纳。若此外 $norm(f(w)) >= eta > 0$，取对数即得 $sum_(a in F) (1 - rho(w, a)^2) <= 2 log frac(M, eta)$。]

单值化理论给出传递自同构群的分类。上半平面的每个双全纯自同构都是唯一元素 $g in "PSL"_2(bb(R))$ 的 Möbius 作用。其中心化子具有刚性：若非平凡元 $h$ 同时与 $g_1$、$g_2$ 交换，则 $g_1$ 与 $g_2$ 交换；这归结为与非标量矩阵交换的两个 $2 times 2$ 实矩阵彼此交换，以及 $"SL"_2(bb(R))$ 中不存在两个反对易的矩阵。另一方面，不存在从上半平面到紧空间的商映射，其纤维恰为某个自由交换子群的轨道。

#theorem[传递自同构群的分类][设 $X$ 是紧、连通、Hausdorff、第二可数的 Riemann 曲面，其双全纯自同构群传递作用。则 $X$ 双全纯等价于黎曼球面或某个复环面。]

#proof[按单值化的三种类型分别讨论：椭圆型给出黎曼球面；抛物型给出复环面；双曲型则由上述中心化子刚性与上半平面自同构的刻画归结为自由交换子群的轨道商，而这种商不可能是紧空间。]

#remark[紧性与连通性不可省略][$bb(C)$ 与上半平面的自同构群都是传递的，但它们不紧；两个黎曼球面的不交并是紧曲面且自同构群传递，但不连通。]

最后，Stolz 角与 Frostman 平移给出逼近工具：对边界点 $zeta in partial bb(D)$ 与张角 $A >= 1$，Stolz 角 $Gamma_A(zeta)$ 中的点使分母 $norm(1 - overline(zeta) z)$ 有一致下界；对有界全纯函数作 Frostman 平移并取圆周平均，可得到有限 Blaschke 乘积的逐点逼近，再结合外函数约化，把 Treil 的稳定秩定理归约为有限 Blaschke 插值问题。
