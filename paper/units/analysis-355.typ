== 定量可求长性与 Riesz 变换的平方函数估计

设 $X$ 为度量空间，$d$ 为非负整数，$cal(H)^d$ 为 $d$ 维 Hausdorff 测度，$B(x, r)$ 为开球。

#definition[Ahlfors–David 正则性与一致可求长性][设 $E subset.eq X$ 为闭集且 $cal(H)^d(E) != 0$。若存在 $C > 0$，使对任意 $x in E$ 及 $0 < r <= op("diam") E$ 都有 $ C^(-1) r^d <= cal(H)^d(E inter B(x, r)) <= C r^d $，则称 $E$ 为 $(d, C)$-Ahlfors–David 正则集。若再存在 $theta > 0$ 与 $M > 0$，使对每个这样的 $x, r$ 都有 $M$-Lipschitz 映射 $g : bb(R)^d -> X$ 满足 $ cal(H)^d(E inter B(x, r) inter g(bb(R)^d)) >= theta r^d $，则称 $E$ 为 $(d, C, theta, M)$-一致可求长集。]

欧氏空间中，$bb(R)^n times bb(R)$ 与 $bb(R)^(n+1)$ 之间的坐标拼接是线性等距同构，其逆为舍去末位坐标的投影。因此，若 $phi : bb(R)^n -> bb(R)$ 为 $M$-Lipschitz 函数，则 $u |-> (u, phi(u))$ 是 $sqrt(1 + M^2)$-Lipschitz 的。$cal(H)^d$ 对平移与伸缩的换元公式在所有维数下成立，单位球测度为正。把 $cal(H)^d$ 限制到正则集上得到局部有限的 Borel 测度，在适当度量 Borel 空间中它对有界集有限，且直径为正时必有 $C >= 1$。闭值域的等距嵌入保持正则性与一致可求长性及其参数。零维的情形是退化的：适当空间中的零维 Ahlfors–David 正则集是有限集，此时一致可求长性与正则性等价；在 $bb(R)^m$ 的最高维 $d = m$，二者同样等价。

#theorem[一致可求长性推出可数可求长性][可分度量 Borel 空间中的一致 $d$-可求长集必为可数 $d$-可求长集。特别地，若 $E subset.eq bb(R)^m$ 一致 $d$-可求长，则存在可数多个定义在 Borel 集上的双 Lipschitz 映射，其像之并覆盖 $E$，至多相差一个 $cal(H)^d$-零测集。]

#proof[由外 Hausdorff 零密度判据：在每个尺度上 Lipschitz 图像所覆盖的测度份额由 $theta$ 控制，零密度的补集于是分解为可求长部分与零测部分。]

#example[平行超平面与调和点列][在 $bb(R)^(n+1)$ 中令 $E_n = lr(\{ x : x_n = 0 \}) union lr(\{ x : x_n = 1 \})$。则 $E_n$ 是 $n$ 维 Ahlfors–David 正则且一致 $n$-可求长的，参数可显式取为 $(C_n, cal(H)^n(B(0, 1)), 1)$，其中 $C_n$ 由单位球的 $cal(H)^n$ 测度给出；$n = 0$ 时它是 $bb(R)$ 中的两点且直径为 $1$，$n >= 1$ 时直径为无穷。与之相对，$bb(R)^(m+1)$ 中的紧可数集 $lr(\{0\}) union lr(\{ (k+1)^(-1) e_0 : k in bb(N) \})$ 直径为 $1$，却对任何维数都不正则。]

再转向卷积核。$d$ 维向量 Riesz 核为 $K_d(x) = norm(x)^(-d-1) x$，其第 $j$ 个坐标分量为 $K_(d, j)(x) = norm(x)^(-d-1) x_j$。$bb(R)^(n+1) without {0}$ 上的 $C^k$ 奇 $-n$ 次正齐次核是承载下列估计的函数类：坐标 Riesz 核属于此类，径向核 $norm(x)^(-n)$ 因不满足奇性、线性坐标函数 $x_0$ 因不满足齐次性而不属于此类。

#proposition[奇齐次核的光滑性与尾部可积性][设 $K$ 为 $bb(R)^(n+1) without {0}$ 上的 $C^2$ 奇 $-n$ 次正齐次核。则存在常数 $C > 0$，使得当 $2 op("dist")(y, y') < op("dist")(x, y')$ 时有 $ abs(K(x - y) - K(x - y')) <= C op("dist")(y, y') op("dist")(x, y')^(-n-1) $；并且对任意满足 $n$ 次多项式球增长条件的 Borel 测度，核差在远离对角线处的 $L^1$ 尾部积分被只依赖于 $K$ 的常数一致控制。]

#proof[齐次性与二阶导在球面上的有界性给出中值型估计；再将积分区域按到集合的距离分层，用球增长条件控制每一层的测度。]

小波方面，存在 $bb(R)^(m+1)$ 上光滑、紧支撑且奇的核 $psi$，使 $psi(t e_0) >= t$ 对 $0 < t < 1$ 成立且其支撑含于闭球 $overline(B)(0, 2)$；其二进伸缩为 $psi_(d, k)(z) = 2^(-k d) psi(2^(-k) z)$。

立方体分解是正则集上的多尺度框架。Christ 立方体树给出尺度 $16^(-k)$ 的嵌套闭立方体；Hytönen–Kairema 的最近父点构造则在紧集上给出尺度 $10^(-k)$、有限分支且恰为 Borel 的立方体系统，并由此定义双侧平坦数 $b beta_infinity (E; x, r)$，即 $E$ 在 $overline(B)(x, r)$ 上被仿射 $n$-平面双侧逼近的归一化误差的下确界。用一族仿射 $n$-平面的并作双侧 $epsilon$-逼近记为 BAUP，用单个平面作双侧逼近记为 BWGL，多尺度的 Carleson 型 BWGL 条件蕴含 BAUP 条件。以 $2$ 为底的 David–Semmes 格点可由 Christ 树经四次停顿构造，对任意闭集存在；同一代相异立方体之交为 $mu$-零测集，各立方体的测度有双侧 Ahlfors–David 界。对具有 $n$ 维上增长条件的测度，还可选取半径在 $lr([frac(5, 8) ell, frac(7, 8) ell])$ 内的薄边界柱面。

#theorem[离集层势的平方函数界][设 $E subset.eq bb(R)^m$ 为 $n$ 维 Ahlfors–David 正则集，$x_0 in.not E$，$K$ 为 $C^2$ 奇 $-n$ 次齐次核。则层势 $cal(S)_(n, K, E) f(x) = integral_E K(x - y) f(y) dif cal(H)^n(y)$ 在 $x_0$ 处可微，且 $ D cal(S)_(n, K, E) f (x_0) = integral_E f(y) D K(x_0 - y) dif cal(H)^n(y) $。向量 Riesz 层势的离集梯度平方函数界成立，当且仅当对每个坐标 $j$，坐标 Riesz 核的相应界成立。]

#proof[在 $x_0 in.not E$ 处核及其导数有界并被可积函数控制，故可在积分号下求导；向量势与坐标势的平方函数只差有限个坐标分量。]

零维时结论退化：零维 Ahlfors–David 正则集满足 Littlewood–Paley 界，整个 $bb(R)^(m+1)$ 则不满足；余维为二时，$bb(R)^2$ 中的单点集不满足零维的离集平方函数界。对测度而言，截断 Riesz 变换 $T_(mu, epsilon)^n f(x) = integral_(epsilon < norm(x - y)) f(y) K_n(x - y) dif mu(y)$ 的 $L^2(mu)$ 有界性由常数 $C_R$ 定量刻画。Ahlfors–David 正则测度满足 $d <= m$，并具有全局球上增长条件，余维一时常数为 $8^(n+1) C$。

#theorem[帐篷平均的 Riesz 消去算子与小波平方和][设 $E subset.eq bb(R)^(n+1)$ 为 $(n, C)$-Ahlfors–David 正则集，$n >= 1$。则帐篷平均的 Riesz 消去算子关于限制在 $E$ 上的 $cal(H)^n$ 满足 $L^2$ 平方函数界。更一般地，在以 $2$ 为底的 David–Semmes 格点上，对零均值、球支撑、尺度归一的 Lipschitz 小波族，小波系数的平方和被 $f in L^2(mu)$ 的范数控制，常数由 $n$、上增长常数与 Lipschitz 常数显式给出。]

#proof[帐篷平均把问题化为相关核 $H_(j, k)(x_1, x_2) = integral_E L(x_1, y) L(x_2, y) dif cal(H)^n(y)$ 的估计，其中 $L$ 为消去核；相消与离对角 Lipschitz 衰减给出 Gram 矩阵的离对角衰减，再由 Schur 检验得到行和与列和的一致界。]

最后记下两类工具：$C^1$ 径向截断函数在 $overline(B)(0, R)$ 上为 $1$、在 $overline(B)(0, sqrt(2) R)$ 外为 $0$；牛顿核为 $Phi_n(z) = log norm(z)$（$n = 1$）与 $Phi_n(z) = -(n - 1)^(-1) norm(z)^(1 - n)$（$n >= 2$）。
