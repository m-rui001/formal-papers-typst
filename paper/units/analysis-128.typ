== 乘积空间与周期带上的傅里叶分析、伪测度空间与量子调和分析

设 $S$ 为有限非空集。对实值函数 $g$ 定义均匀期望 $bb(E)[g] = op("card")(S)^(-1) sum_(x in S) g(x)$，并令 $lr(chevron.l f, g chevron.r) = bb(E)[f g]$，$op("Var")[g] = bb(E)[g^2] - bb(E)[g]^2$。该内积非退化。若 $m <= g <= M$，则 $op("Var")[g] <= frac((M - m)^2, 4)$，且界是最优的。有限非空集 $Omega$ 上的坐标正交归一傅里叶基，是 $Omega -> bb(R)$ 的一组正交归一基；它总存在，而当 $op("card")(Omega) >= 2$ 时并不唯一。取各因子 $Omega_i$ 的一组坐标基，则 $phi_alpha(x) = product_(i in iota) phi_(i, alpha_i)(x_i)$ 构成乘积空间上的正交归一基，频率多重指标 $alpha$ 取遍各因子指标集的乘积。

#theorem[乘积空间上的傅里叶展开][令 $hat(f)(alpha) = lr(chevron.l f, phi_alpha chevron.r)$。则逐点有
$ f(x) = sum_alpha hat(f)(alpha) phi_alpha(x) $，
并且
$ lr(chevron.l f, g chevron.r) = sum_alpha hat(f)(alpha) hat(g)(alpha) $，$ bb(E)[f^2] = sum_alpha hat(f)(alpha)^2 $，$ op("Var")[f] = sum_(alpha != 0) hat(f)(alpha)^2 $。]

#proof[乘积基的正交归一性由各因子的正交归一性与期望的乘法分解得到；其余恒等式由正交展开逐项计算，零频系数恰为均值。]

周期带 $bb(T)_(2 pi) times bb(R)$ 配以圆周上的归一化 Haar 测度与 Lebesgue 测度之积，其对偶 $bb(Z) times bb(R)$ 配计数测度与 Lebesgue 测度之积。对 $f in L^1$ 逐点定义
$ hat(f)(k, xi) = frac(1, 2 pi) integral_(bb(T)_(2 pi) times bb(R)) e^(- i k x) e^(- i xi y) f(x, y) dif x dif y $。
它一致有界且关于 $xi$ 连续，并可分解为：先对圆周变量取第 $k$ 个傅里叶系数，再对所得的 $bb(R)$ 上的函数作傅里叶变换。

#theorem[周期带上的 Plancherel 定理][上述变换唯一地延拓为酉同构
$ L^2(bb(T)_(2 pi) times bb(R)) tilde.eq L^2(bb(Z) times bb(R)) $。
对 $f, g in L^1 inter L^2$ 有
$ integral_(bb(Z) times bb(R)) hat(f)(k, xi) overline(hat(g)(k, xi)) dif k dif xi = integral_(bb(T)_(2 pi) times bb(R)) f(x, y) overline(g(x, y)) dif x dif y $。
若 $f in L^1 inter L^2$ 的变换处处为零，则 $f$ 几乎处处为零；$f$ 连续时则处处为零。]

#proof[第 $k$ 个谐波子空间与 $L^2(bb(R))$ 等距同构，各谐波子空间两两正交且其闭线性张成为全空间；在每个谐波上应用实直线上的 Plancherel 定理即得。]

各向异性 Sobolev 空间 $H^(r,s)$ 由权重 $lr(chevron.l k chevron.r)^r lr(chevron.l xi chevron.r)^s$ 定义，指标增大时收缩地嵌入。线性剪切流 $(x, y) arrow.r.bar (x + t y, y)$ 保持测度，其拉回在 $L^2$ 上为酉算子。$L^2$ 向量场按 Helmholtz 分解为梯度部分与无散部分的正交和，$(c - Delta)^(-1)$ 对 $c > 0$ 是有界乘子。

在环面 $bb(T)^d$ 上，$E$-值周期分布是光滑函数空间上的复线性泛函，关于某个有限阶导数范数连续；其傅里叶系数为 $hat(u)(k) = u(e_(-k))$。系数相同的分布必相同，而 $E$ 完备时任何缓增系数序列都可实现。

#definition[伪测度空间][对 $a in bb(R)$，令 $"PM"^a(bb(T)^d; E)$ 为使 $norm(k)^a norm(hat(u)(k))$ 关于 $k$ 有界的周期分布所成的 Banach 空间，其范数为该上确界与 $norm(hat(u)(0))$ 之和；$"PM"_0^a$ 是其中 $hat(u)(0) = 0$ 的闭子空间。若 $a <= b$，则 $"PM"_0^b$ 连续地嵌入 $"PM"_0^a$。]

#theorem[格点卷积衰减与伪测度乘积][存在绝对常数 $c$ 使对一切非零 $k in bb(Z)^3$，
$ sum_(j in bb(Z)^3 without lr(\{0, k\})) norm(j)^(-2) norm(k - j)^(-2) <= c norm(k)^(-1) $。
若 $a > 3/2$，则 $"PM"^a(bb(T)^3; E) subset.eq L^2(bb(T)^3)$；若 $f, g in "PM"_0^2(bb(T)^3; bb(C))$，则其 $L^2$ 乘积的零均值部分属于 $"PM"_0^1$，范数不超过 $c norm(f) norm(g)$。]

#proof[按立方球壳作二进分解，分别估计两个因子的量级；乘积估计则由卷积界逐模态求和得到。]

由此，$F, G in "PM"_0^2(bb(T)^3; bb(C)^3)$ 的对流项 $bb(P) op("div")(F times.o G)$ 可定义为周期分布。对轨道 $t arrow.r.bar u(t)$，时空伪测度空间 $cal(P)^b$ 要求各时刻均值为零且 $norm(k)^b norm(hat(u)(t)(k))$ 对 $(t, k)$ 一致有界，范数等于各切片范数的上确界；时间积分空间 $cal(Z)^c$ 要求非零模态的加权时间积分一致有界；交空间 $X_(b,c) = cal(P)^b inter cal(Z)^c$ 到两个因子的投影均为压缩。热半群轨道 $t arrow.r.bar e^(mu t Delta) v_0$（$mu > 0$，$v_0 in "PM"_0^b$）属于 $X_(b, b+2)$，在 $cal(P)^b$ 中的范数恰为 $norm(v_0)$，在 $X_(b, b+2)$ 中恰为 $(1 + mu^(-1)) norm(v_0)$。

#theorem[周期带解析性与指数衰减][设 $E$ 完备且 $R > 0$。周期分布 $u$ 满足：对每个 $0 < rho < R$ 存在 $C$ 使 $norm(hat(u)(k)) <= C e^(- rho norm(k))$（$k != 0$），当且仅当 $u$ 由某个在管状域 $cal(S)_R = lr(\{ z in bb(C)^d | norm(op("Im") z) < R \})$ 上全纯、$2 pi bb(Z)^d$-周期的函数限制到环面所得。]

#proof[充分性由系数级数的逐项估计得到，延拓函数的 Taylor 级数在以 $z_0$ 为心、半径 $R - norm(op("Im") z_0)$ 的球内收敛；必要性沿虚方向平移积分路径并应用 Cauchy 估计。]

该速率不能改进：取 $hat(u)(n e_0) = e^(- R n)$（$n >= 0$），则 $u$ 具有速率 $R$ 的指数衰减，却在任何 $R' > R$ 下不成立，其全纯延拓在边界点 $- i R e_0$ 附近无界，且不能越过 $partial cal(S)_R$ 延拓。一维时，$W^(s,2)(bb(T)) times W^(-s,2)(bb(T))$ 的对偶乘积在 $L^2 times L^2$ 上与逐点乘积一致；$H^p(bb(D))$（$0 < p <= 2$）的边界分布连续地嵌入 $W^(-(1/p - 1/2), 2)(bb(T))$。

设 $G$ 为局部紧 Hausdorff 交换群，$H$ 为复 Hilbert 空间。$G$ 在 $H$ 上的酉射影表示带圆值乘子 $m$，满足 $2$-上闭链恒等式；强连续性自动推出 $m$ 的联合连续性。交换子商 $sigma(x, y) = m(x, y) / m(y, x)$ 给出连续同态 $G -> hat(G)$，若它是拓扑同构，则称 $m$ 为 Heisenberg 乘子。拓扑不可约时，与所有 $U_x$ 交换的有界算子必为标量算子。若表示还平方可积，则存在唯一的 $d_U > 0$ 使
$ integral_G overline(lr(chevron.l U_x phi_1, psi_1 chevron.r)) lr(chevron.l U_x phi_2, psi_2 chevron.r) dif mu(x) = d_U^(-1) lr(chevron.l phi_2, phi_1 chevron.r) lr(chevron.l psi_1, psi_2 chevron.r) $。
把 $d_U mu$ 沿辛同构推前，即得 $hat(G)$ 上的 Haar 测度 $nu_U$，其下对偶矩阵系数满足常数为 $1$ 的同一关系。

#theorem[量子傅里叶变换与算子 Plancherel 定理][设 $U$ 强连续、拓扑不可约、平方可积，且 $m$ 为 Heisenberg 乘子。对迹类算子 $T$，$cal(F)_U(T)(xi) = op("tr")(T U_xi^*)$ 属于 $C_0(hat(G))$ 且 $norm(cal(F)_U(T))_(infinity) <= norm(T)_(S_1)$；该变换酉地延拓为 $S_2(H) tilde.eq L^2(hat(G), nu_U)$。若 $T in S_2(H)$ 的变换由 $f in L^1(hat(G), nu_U)$ 代表，则
$ T = integral_(hat(G)) f(xi) U_xi dif nu_U(xi) $。]

#proof[秩一算子的变换由 Moyal 正交关系给出酉性；迹类情形由秩一算子在迹范数下的逼近得到；重构公式由 $L^1$ 与 $L^2$ 两种反演的相容性得到。]

对 $f in L^1(hat(G), nu_U)$，反变换 $cal(F)_U^(-1)(f) = integral_(hat(G)) f(xi) U_xi dif nu_U(xi)$ 是紧算子，且 $L^1 -> cal(B)(H)$ 为单射压缩；对 $1 < p <= 2$ 与共轭指数 $q$，$cal(F)_U^(-1) : L^p(hat(G), nu_U) -> S_q(H)$ 是压缩。将 $m$ 沿辛同构转移到 $hat(G)$ 得到上闭链 $tilde(m)$，则 $cal(F)_U^(-1)(f *_((tilde(m))) g) = cal(F)_U^(-1)(f) cal(F)_U^(-1)(g)$。

Weyl 模型给出满足全部假设的例子：$bb(Z) times bb(T)$ 在 $ell^2(bb(Z))$ 上由 $(U_((n, z)) f)(k) = z^k f(k + n)$ 作用，是不可约平方可积表示，形式维数为 $1$；$(bb(Z)/3bb(Z))^2$ 在 $bb(C)^3$ 上的时钟-移位表示亦然。直和表示 $bb(C)^3 plus.o bb(C)^3$ 虽有 Heisenberg 乘子却可约，存在非零秩一算子其量子傅里叶变换恒为零。
