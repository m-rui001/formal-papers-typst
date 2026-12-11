== 绝对单调函数、伴随灵敏度与曲线坐标

#definition[绝对单调函数][设 $s subset.eq bb(R)$，$f : bb(R) -> bb(R)$。若对每个 $n in bb(N)$，$f$ 在 $s$ 内有 $n$ 阶导数 $f^((n))$，且 $f^((n))(x) >= 0$ 对一切 $x in s$ 成立，则称 $f$ 在 $s$ 上绝对单调。]

反射 $u |-> f(-u)$ 把 $s$ 上的绝对单调函数对应为 $-s$ 上的完全单调函数。开集上的刻画是：$f$ 在开集 $s$ 上绝对单调当且仅当 $f$ 在 $s$ 上属于 $C^infinity$ 且各阶导数非负。绝对单调性对限制到子集与求和封闭，在唯一可微集或开集上对乘积与自然数幂封闭；绝对单调函数非负，在凸集上单调不减，各阶导数仍绝对单调。例子有非负常数、指数函数与 $[0, infinity)$ 上非负系数的多项式；$x - x^2$ 说明条件不可减弱。

对 $R > 0$ 及 $(0, R)$ 上绝对单调的 $U$，令
$ a_n = frac(inf_(0 < x < R) U^((n))(x), n!) $
并称 $sum_(n >= 0) a_n X^n$ 为 $U$ 的典范原点级数。

#theorem[Bernstein 解析性定理][若 $U$ 在 $(0, R)$ 上绝对单调，则其典范原点级数的系数非负、收敛半径至少为 $R$，且对每个 $x in (0, R)$ 有
$ U(x) = sum_(n >= 0) a_n x^n . $
该级数在 $(-R, R)$ 上实解析，给出 $U$ 的典范实解析延拓。反之，系数非负且收敛半径至少为 $R$ 的幂级数，在 $[0, R)$ 的任意子集上取值绝对单调；表示 $U$ 的幂级数唯一。]

#proof[各阶导数在 $(0, R)$ 上单调不减，故下确界是 $0$ 右侧的极限且非负。对 $0 < x < r < R$，$n$ 阶 Taylor 余项不超过 $(x / r)^n U(r)$，令 $n -> infinity$ 即得级数表示。]

实区间上的 Vivanti–Pringsheim 延拓断言：非负系数幂级数若有正的收敛半径，并在 $0$ 的右邻域上与 $(0, S)$ 上的实解析函数一致，则其收敛半径至少为 $S$。

设 $F : bb(R)^N -> E$ 取值于实赋范空间。其第 $i$ 个坐标偏导数 $partial_i F(x)$ 是把第 $i$ 个坐标换成 $t$ 所得一元函数在 $x_i$ 处的导数。对 $C^1$ 映射有 $D F(x) v = sum_i v_i partial_i F(x)$；$C^2$ 时混合偏导可交换；开凸坐标盒上坐标偏导数全为零则函数为常数；矩阵值映射的逆满足 $partial_i (B^(-1))(x) = - B(x)^(-1) (partial_i B)(x) B(x)^(-1)$。

#theorem[矩形 Poincaré 引理][设 $U = product_i I_i$ 为 $bb(R)^N$ 中的开凸坐标盒，$x_0 in U$，$F = (F_1, dots, F_N)$ 为 $U$ 上取值于 $E$ 的闭 $C^1$ 1-形式，即 $partial_i F_j = partial_j F_i$。则对任意给定的 $c_0 in E$，存在 $U$ 上的 $C^2$ 势 $G$，使 $G(x_0) = c_0$ 且 $partial_i G = F_i$。可取
$ G(x) = c_0 + sum_(k=1)^N integral_(x_(0, k))^(x_k) F_k (gamma_k (t)) dif t , $
其中 $gamma_k (t)$ 是沿坐标轴逐段折向 $x$ 的路径。]

闭标量 1-形式 $a$ 另有乘法形式：存在严格正的 $C^2$ 函数 $h$ 使 $partial_i h = a_i h$。

设状态与控制变量分别取值于 $bb(R)^n$ 与 $bb(R)^m$，$g(x, u) = 0$ 为状态方程，$c(x, u)$ 为代价，$r$ 为向量值输出，$nabla_x$ 与 $nabla_u$ 表示按坐标取的梯度或 Jacobi 矩阵。

#theorem[伴随灵敏度公式][设 $g$ 在 $(x_0, u_0)$ 的邻域上属于 $C^n$（$n >= 1$），$g(x_0, u_0) = 0$ 且 $nabla_x g(x_0, u_0)$ 可逆。则存在 $u_0$ 的开邻域及其上的 $C^n$ 状态映射 $x = x(u)$，使 $g(x(u), u) = 0$；在 $nabla_x g$ 可逆的点处，
$ S = - (nabla_x g)^(-1) nabla_u g $
是 $x(u)$ 的 Jacobi 矩阵。记 $ell(x, u, lambda) = c(x, u) + g(x, u) dot lambda$，并由 $(nabla_x g)^top lambda = - nabla_x c$ 确定伴随乘子，则
$ nabla_u (c(x(u), u)) = nabla_u c + lambda^top nabla_u g , quad nabla_u (r(x(u), u)) = nabla_u r + (nabla_x r) S . $
若 $c, g$ 为 $C^2$，记 $H$ 为 $ell$ 的各 Hessian 块，则约化 Hessian 为
$ H_(u u) + H_(u x) S + S^top H_(x u) + S^top H_(x x) S . $
二阶伴随方程 $(nabla_x g)^top psi = - (H_(x u) w + H_(x x) z)$ 唯一可解，并由此给出约化 Hessian 与向量的乘积。]

#proof[隐函数定理给出状态分支；对 $g(x(u), u) = 0$ 求导得 $S$。一阶公式由 $ell$ 的驻点条件与链式法则得到；二阶公式对驻点方程再求一次导，并把 $nabla_u x = S$ 代入。]

前向切向方程 $(nabla_x g) z + (nabla_u g) w = 0$ 在 $nabla_x g$ 可逆时唯一可解，解为 $z = S w$。对任意余向量 $v$，只需解一次伴随方程 $(nabla_x g)^top xi = - (nabla_x r)^top v$，便有 $(nabla_u r(x(u), u))^top v = nabla_u (r dot v) + (nabla_u g)^top xi$。混合 Hessian 块由 Schwarz 定理对称；前向套反向的恒等式 $H_(x u) w = nabla_x (nabla_u phi (dot, u) dot w)$ 使人无需构造二阶张量。

设 $E, F$ 为实赋范空间，$Omega subset.eq E$。$Omega$ 上的 $C^m$ 映射可零延拓为 $E$ 上的映射；对 $k <= m$ 令 $p_k (f) = sup_(x in Omega) norm(D^k_Omega f(x))$，$C^k$ 范数取 $p_0, dots, p_k$ 的最大值。紧凸且内部非空的集合等于其内部的闭包。

#theorem[紧集上的 $C^m$ 映射与微分同胚群][设 $Omega$ 紧且唯一可微，$m >= 1$。则 $p_k$ 是半范数，其族生成 $C^m(Omega, F)$ 上的 Hausdorff 局部凸实向量空间拓扑，逐点求值与各 $p_k$ 均连续；若 $Omega$ 紧凸且内部非空，则每个 $f$ 在 $Omega$ 上 Lipschitz，最佳常数为 $p_1 (f)$。若 $E$ 为实 Banach 空间，则 $Omega$ 的 $C^m$ 自微分同胚在复合下构成拓扑群，逐点固定 $partial Omega$ 的自微分同胚构成拓扑子群。]

在 $Omega$ 的边界上逐点为零的 $C^m$ 映射构成闭子空间。若同胚 $e : Omega -> Omega$ 的零延拓在 $Omega$ 上为 $C^m$ 且导数处处可逆，则其逆映射的零延拓也是 $C^m$。

设 $Phi, Psi : bb(E)^D -> bb(E)^D$ 为局部互逆的坐标变换，$J_Phi$ 为 $Phi$ 的 Jacobi 矩阵，$J = op("det") J_Phi$。左逆关系给出 $J_Psi (Phi xi) J_Phi (xi) = 1$。对 $C^2$ 的 $Phi$，Jacobi 公式给出 $partial_j J = op("tr")(op("adj")(J_Phi) partial_j J_Phi)$。

#theorem[Piola 恒等式与标架恒等式][对 $C^2$ 的局部微分同胚 $(Phi, Psi)$，有
$ sum_(i=1)^D partial_i (J(y) partial_alpha Psi^i (Phi y)) = 0 . $
其伴随形式无需可逆性：$op("adj")(J_Phi)$ 的每一列都是无散向量场。记协变基 $u_a = partial_a Phi$，度量 $g_(a b) = lr(chevron.l u_a, u_b chevron.r)$，反变基 $u^a = sum_b g^(a b) u_b$，Christoffel 符号 $Gamma^k_(i j) = lr(chevron.l u^k, partial_i u_j chevron.r)$，则 $Gamma^k_(i j)$ 关于下指标对称并满足 Koszul 公式，且
$ frac(1, sqrt(g)) partial_i sqrt(g) = sum_j Gamma^j_(i j) , quad sum_i partial_i (sqrt(g) u^i) = 0 . $]

#proof[将 Jacobi 公式与混合二阶偏导的对称性代入展开式，或在坐标变换下对紧支撑函数分部积分，即可得到这两种形式。]

反变基的第 $m$ 个分量正是逆 Jacobi 矩阵的 $(a, m)$ 元。对向量场 $f$ 与扩散张量 $a$，令 $tilde(f)^i (xi) = sum_alpha f^alpha (Phi xi) partial_alpha Psi^i (Phi xi)$，$tilde(a)(xi) = J_Psi (Phi xi) a(Phi xi) J_Psi (Phi xi)^top$，$tilde(phi) = phi compose Phi$。则散度、一阶保守型输运与散度型二阶椭圆算子分别满足
$ J(xi) op("div") f (Phi xi) = sum_j partial_j (J tilde(f)_j)(xi) , $
$ J(xi) sum_alpha partial_alpha (c_alpha phi)(Phi xi) = sum_k partial_k (J tilde(c)_k tilde(phi))(xi) , $
$ J(xi) sum_k partial_k (sum_j a_(k j) partial_j u)(Phi xi) = sum_k partial_k (sum_j J tilde(a)_(k j) partial_j tilde(u))(xi) . $
反变拉回保持扩散张量的对称性与正定性。

#example[非线性剪切坐标][取 $Phi(x_0, x_1) = (2 x_0 + x_1^2, 3 x_1)$。它是 $C^2$ 微分同胚，度量行列式恒为 $36$，体积元为 $6$，而 $Gamma^0_(1 1) = 1 != 0$。沿线性剪切拉回单位扩散张量，得到正定矩阵并出现非零的非对角元 $-3 / 50$。]

单位超立方体上有显式的光滑与实解析坐标变换：由三角密度的分布函数给出的一维变换，以及由四条边映射诱导的二维插值映射。
