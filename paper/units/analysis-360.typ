== 再生核希尔伯特空间：表示、乘子与算子

设 $X$ 为集合，$V$ 为希尔伯特空间。取值于 $V$ 的再生核希尔伯特空间 $cal(H)$ 是点值映射连续的 $V$ 值函数希尔伯特空间，于是存在有界线性算子 $k_x : V -> cal(H)$ 使 $lr(chevron.l k_x v, f chevron.r) = f(x)(v)$，算子值核为 $K(x, y) = k_x^dagger k_y$。

#definition[正半定核算子值核与样本子空间][算子值核 $K : X times X -> op("Hom")(V, V)$ 称为正半定的，如果存在希尔伯特空间 $W$ 与有界线性算子族 $phi(x) : V -> W$ 使 $K(x, y) = phi(x)^dagger phi(y)$。给定有限样本 $x_1, dots, x_n$，样本子空间 $op("span") lr(\{ k_(x_i) v \})$ 有限维，其上的正交投影保持各样本点处的函数值。]

#theorem[向量值表示定理][设 $L$ 是 $V^n$ 上的连续损失泛函且有下界，$r : bb(R) -> bb(R)$ 连续、在 $[0, infinity)$ 上单调且趋于无穷。则极小化 $L(f(x_1), dots, f(x_n)) + r(norm(f)^2)$ 的每个元素都属于样本子空间。]

#proof[作关于样本子空间的正交分解。正交投影保持样本值，故损失项不变；由勾股定理范数不增，而惩罚项单调，故去掉垂直分量不会使目标函数增大。]

若实标量核二阶连续可微，则每个 $f in cal(H)$ 都 Fréchet 可微，且 $D f(y) v = lr(chevron.l partial_v k_y, f chevron.r)$，其中 $partial_v k_y$ 是差商 $t^(-1)(k_(y + t v) - k_y)$ 的范数极限。

标量核称为正半定的，如果它对称且一切有限 Gram 矩阵正半定。乘积核的 Gram 矩阵是因子 Gram 矩阵的 Kronecker 积，故正半定性与严格正定性对乘积封闭，逐项乘积由 Schur 乘积定理封闭。Gauss 核与逆多二次核正半定，Hardy 正指数多二次核则不是。

核联合连续且对角有界时，测度 $P$ 的核均值嵌入 $mu_P = integral_Z k(z, x) dif P(x)$ 满足 $lr(chevron.l k_y, mu_P chevron.r) = integral_Z k(y, x) dif P(x)$；两个均值嵌入的距离平方即最大均值偏差，可积密度的嵌入 Gram 矩阵正半定，正定当且仅当嵌入线性无关。

#theorem[压缩乘子的缺陷核刻画][设 $k, ell$ 为标量核，$cal(H)_k, cal(H)_ell$ 为相应的向量值再生核希尔伯特空间，$Phi(x) : E -> F$ 为有界线性算子，$c >= 0$。存在逐点实现乘以 $Phi$ 且范数不超过 $c$ 的乘子 $M : cal(H)_k -> cal(H)_ell$，当且仅当核算子值核 $c^2 ell(z, w) "id"_F - k(z, w) Phi(z) Phi(w)^dagger$ 正半定。]

#proof[充分性先在核截面的线性张成上定义算子，由正半定性得到范数界，再完备化延拓；必要性则由伴随在核向量上的作用给出。]

若逐点乘法把完备的 $cal(H)_k$ 映入完备的 $cal(H)_ell$，则由闭图定理有界。以处处非零的函数 $delta$ 同时重标 $k$ 与 $ell$ 不改变上述刻画与各范数界；在某点达到范数 $1$ 的压缩乘子必处处达到范数 $1$。在集合 $Y$ 上为零的函数构成闭子空间，其核仍正半定；单点情形给出 Schur 补 $k(w, v) - k(w, z_0) k(z_0, v) / k(z_0, z_0)$。

称 $(k, ell)$ 为完全 Pick 对，如果 $k, ell$ 正半定，且使有限块 Pick 矩阵正半定的每个矩阵值插值问题都有乘子解；$k$ 是完全 Pick 核是指 $(k, k)$ 为完全 Pick 对。Shimorin 的必要条件：若 $(k, ell)$ 是完全 Pick 对且 $k(x, x) != 0$，则存在正半定标量核 $g$ 使 $ell(z, w) = k(z, w) g(z, w)$。对角非零的完全 Pick 核可唯一分解为不可约块。

#theorem[广义 Leech 定理][设 $s$ 是对角非零的不可约完全 Pick 核，$A(x), B(x)$ 为取值于希尔伯特空间的有界线性算子族。若核算子值核 $s(z, w)(A(z) A(w)^dagger - B(z) B(w)^dagger)$ 正半定，则存在压缩乘子 $Phi$ 使 $A(x) = Phi(x) B(x)$。]

#proof[在核截面生成的希尔伯特空间上构造隐伏等距算子并扩张为压缩算子，限制到相应子空间即得所需乘子。]

单位圆盘上的 Szegő 核 $(1 - z overline(w))^(-1)$ 是不可约的完全 Pick 核，Bergman 核 $(1 - z overline(w))^(-2)$ 则不是。复单位球上的 Drury–Arveson 核同时是正规化完全 Nevanlinna–Pick 核与正规化 de Branges–Rovnyak 核。

设 $cal(H)$ 为标量再生核希尔伯特空间，$hat(k)_x = k_x / norm(k_x)$。$A$ 的 Berezin 符号是 $tilde(A)(x) = lr(chevron.l hat(k)_x, A hat(k)_x chevron.r)$，Berezin 数与 Berezin 范数分别为 $op("sup")_x norm(tilde(A)(x))$ 与 $op("sup")_x norm(A hat(k)_x)$；后者不超过算子范数且是忠实范数。

#theorem[解析空间上的 Berezin 唯一性][设 $U subset bb(C)$ 为开连通集，$cal(H)$ 是 $U$ 上完备的解析标量再生核希尔伯特空间。则对有界线性算子 $A$，$tilde(A) = 0$ 当且仅当 $A = 0$；等价地，其 Berezin 数为零当且仅当 $A = 0$。]

#proof[配对 $(z, w) mapsto lr(chevron.l k_z, A k_(overline(w)) chevron.r)$ 在 $U times overline(U)$ 上联合全纯，在对角线上恒为零，故恒为零；核向量张成稠密，于是 $A = 0$。离散的两点空间上存在 Berezin 符号为零的非零算子。]

对符号 $g : X -> bb(K)$，极大乘法算子 $M_g$ 的定义域由使 $g f$ 仍属于 $cal(H)$ 的 $f$ 组成，它是闭算子，稠定定义时其伴随以 $overline(g(x))$ 为特征值作用于 $k_x$。$phi : X -> X$ 诱导的极大复合算子同样闭，其伴随把 $k_x$ 推为 $k_(phi(x))$。对连续轨迹 $theta$，占用核 $integral_0^T k_(theta(t)) dif t$ 满足 $lr(chevron.l integral_0^T k_(theta(t)) dif t, f chevron.r) = integral_0^T f(theta(t)) dif t$。紧齐性空间上，群不变且 $L^2(mu)$ 中像仍闭的闭子空间成为再生核希尔伯特空间，其核满足 $K_(g x)(y) = K_x(g^(-1) y)$。

#theorem[平方根等距][设 $T$ 为紧的第二可数 Borel 空间，$mu$ 为有限测度，$cal(H)$ 的核 $K$ 联合连续。则包含映射 $J : cal(H) -> L^2(mu)$ 是 Hilbert–Schmidt 算子，积分算子 $L_K = J J^dagger$ 是自伴非负的迹类算子，迹为 $integral K(x, x) dif mu(x)$。若 $J$ 与 $L_K$ 都单射，则有线性等距同构 $L^2(mu) tilde.eq cal(H)$，把 $sqrt(L_K) g$ 映为 $J^dagger g$。]

#proof[伴随由 $(J^dagger g)(y) = integral K(y, x) g(x) dif mu(x)$ 给出，于是 $norm(sqrt(L_K) g) = norm(J^dagger g)$；单射性使 $J^dagger$ 的值域稠密，故该对应延拓为等距同构。]

Taylor–Sobolev 空间 $cal(W)_2^r[a, b]$ 是初始 Taylor 射流 $bb(R)^r$ 与 $r$ 阶弱导数的 $L^2((a, b))$ 的直和，再生核由截断 Peano 核给出，$cal(W)_2^1[0, 1]$ 的核为 $1 + op("min")(y, s)$，并给出平方根等距的实例；二元混合情形的再生核为乘积核。不定情形下，基本对称把再生核向量变为 $J k_x$，不相交的再生核希尔伯特空间对给出实现核之差的差空间。
