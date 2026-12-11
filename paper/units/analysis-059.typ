== 双调和代数、Bilharz 稳定性与 Bloch–Carleson 插值

Sobrero 的双调和代数是交换复二次代数
$ B = bb(C)[e_2]/(e_2^2 - 2 i e_2 - 1) $，
其基为 $e_1 = 1$ 与 $e_2$。赋以坐标的 $ell^2$ 范数后，$B$ 与 $bb(C)^2$ 等距同构；但乘法只满足 $norm(a b) <= 3 norm(a) norm(b)$，而 $norm(e_2^2) = sqrt(5) > 1$，故 $B$ 不是赋范环。元素 $rho = e_1^2 + e_2^2$ 满足 $rho^2 = 0$ 与 $e_2 rho = i rho$。把 $e_2$ 用 $e_1, rho$ 表出，得到 $B$ 与对偶数代数 $bb(C)[epsilon]/(epsilon^2)$ 的同构；记 $a$ 在此同构下的两个坐标为 $sigma(a)$ 与 $tau(a)$。于是 $a$ 可逆当且仅当 $sigma(a) != 0$，而非零元 $a$ 是零因子当且仅当 $sigma(a) = 0$，即 $a in bb(C) rho without {0}$。

记 $iota : bb(C) -> B$ 为等距嵌入，它把 $x + i y$ 送到 $x e_1 + y e_2$，其像称为双调和平面。

#definition[单演函数][函数 $Phi : B -> B$ 在 $zeta$ 处有双调和导数 $Phi'$，如果差商 $(Phi(zeta + iota(w)) - Phi(zeta)) iota(w)^(-1)$ 当 $w -> 0$ 时趋于 $Phi'$。在集合上处处有双调和导数的函数称为该集合上的单演函数。]

设 $D subset bb(C)$ 为开集。$iota(D)$ 上的函数 $Phi$ 单演，当且仅当它的标量坐标 $phi_1(z) = sigma(Phi(iota(z)))$ 与修正的幂零坐标 $phi_2(z)$ 都是 $D$ 上的全纯函数；把差商按 $e_1, rho$ 展开即可看出，此时双调和导数由 $phi_1'$ 与 $phi_2'$ 显式给出。单演函数满足双调和的 Cauchy–Riemann 方程 $partial_y (Phi compose iota) = partial_x (Phi compose iota) e_2$，其导数仍单演，并且在连通开集上导数恒为零的单演函数必为常数。Cauchy 核 $zeta |-> (iota(w) - zeta)^(-1)$ 在 $iota(w)$ 之外单演，由此得到 Cauchy 型积分的单演性、单演原函数的存在性与 Cauchy 积分定理。记 $Delta$ 为平面 Laplace 算子。

#theorem[Sobrero 表示定理][设 $D$ 是开圆盘或单位圆盘的双全纯像，$u : D -> bb(R)$ 四阶连续可微且 $Delta^2 u = 0$。则存在 $iota(D)$ 上的单演函数 $Phi$，使 $u$ 是 $Phi compose iota$ 的任一预先指定的实分量；等价地，
$ u(z) = op("Re")(overline(z) g_1(z) + g_2(z)) $，
其中 $g_1, g_2$ 在 $D$ 上全纯。]

#proof[由 $Delta (Phi compose iota) = Phi'' rho$ 得 $Delta^2 (Phi compose iota) = 0$。反向先在 $D$ 上解出全纯对 $(g_1, g_2)$，再由单演函数的刻画拼出 $Phi$。]

复多项式 $p$ 称为左半平面稳定的，如果它非零且所有根满足 $op("Re") z < 0$；类似地，$f$ 称为单位圆盘稳定的，如果所有根满足 $norm(z) < 1$。若 $f(w) = sum_(k=0)^n a_k w^k$，令
$ T_n f (w) = sum_(k=0)^n a_k (w + 1)^k (w - 1)^(n - k) $。
则 $f$ 单位圆盘稳定当且仅当 $f(1) != 0$ 且 $T_n f$ 左半平面稳定。把 $(-i)^n p(i omega)$ 拆成实部与虚部，得到实多项式 $B, C$，使 $p(i omega) = i^n (B(omega) - i C(omega))$。由次数为 $n$ 的 $B$ 与次数不超过 $n-1$ 的 $C$ 的系数排出 $2n times 2n$ 矩阵：偶数行依次填入 $B$ 的系数，奇数行填入 $C$ 的系数；记其 $2k$ 阶顺序主子式为 $Delta_k$。

#theorem[Bilharz–Hurwitz 判据][设 $p$ 为 $n$ 次复多项式，首项系数为正实数。则 $p$ 左半平面稳定当且仅当 $Delta_k > 0$ 对 $1 <= k <= n$ 成立。结合上述 Cayley 变换，这给出单位圆盘稳定的行列式判据。]

证明的思路是：由虚轴上的恒等式，稳定性等价于 $B$ 关于 $C$ 的 Cauchy 指数等于 $n$；欧几里得约化把 $Delta_m (B, C)$ 写成 $b_n c_(n-1)$ 与低一阶的 $Delta_(m-1) (C, R)$ 之积，其中 $R$ 是 $B$ 除以 $C$ 的余式，逐步约化即把主子式的正性等同于 Cauchy 指数条件。

设 $bb(D)$ 为开单位圆盘，$rho(w, z) = abs((w - z)/(1 - overline(z) w))$ 为伪双曲距离。序列 $(z_n) subset bb(D)$ 称为 Carleson 序列，如果存在 $M$ 使对每个 $w in bb(D)$ 有 $sum_n (1 - rho(w, z_n)^2) <= M$。以 $mu = sum_n (1 - norm(z_n)^2) delta_(z_n)$ 记其加权计数测度，则这一条件等价于每个 Carleson 方块 $Q$ 满足 $mu(Q) <= C abs(Q)$，并推出 Poisson 积分的定量 $L^2$ 迹嵌入。序列称为弱分离的，如果 $inf_(m != n) rho(z_m, z_n) > 0$；称为一致 Blaschke 分离的，如果存在 $delta > 0$ 使 $product_(k != n) rho(z_k, z_n) >= delta$ 对所有 $n$ 成立。

#theorem[Carleson 插值定理][序列 $(z_n)$ 是 $H^infinity$ 插值序列，即每个有界序列都能被 $bb(D)$ 上的有界全纯函数在 $(z_n)$ 上插值，当且仅当它一致 Blaschke 分离，当且仅当它弱分离且为 Carleson 序列。]

#proof[必要性由限制算子与开映射定理给出；充分性由 Jones 的显式指数阻尼公式构造插值函数；弱分离与 Carleson 条件合成一致分离，则依赖 Carleson 方块的定量估计。]

若 $(1 - norm(z_(k+1)))/(1 - norm(z_k)) <= c < 1$，则 $(z_n)$ 一致分离；对严格递增的径向序列，反之亦然。调和径向序列 $r_k = 1 - 1/(k + 2)$ 不弱分离，说明这一条件不可减弱。一致分离性对单射重排、取子列、余有限尾、添入新点以及取幂都封闭。与之平行，加权取值算子把 $H^2(bb(D))$ 映入 $ell^2$ 并满射，当且仅当序列一致 Blaschke 分离，此时归一化 Szegő 核构成 Riesz 序列；对角算子轨道的框架刻画亦由同一判据给出。最后，Bloch 空间在半圆盘自同构下保半范数，并满足双曲 Lipschitz 估计 $norm(b(z) - b(w)) <= rho_"hyp"(z, w) norm(b)_"B"$；二进随机游走在 $1/2$ 处有任意大的跳跃，而 Kahane 的四进鞅相邻增量一致有界且具有有限的停止时增长，其二进 Herglotz 逼近的取值与导数在紧集上一致衰减。
