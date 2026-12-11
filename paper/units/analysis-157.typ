== Dunkl 演算、Duren 型不等式与二进 Haar 分析

设 $d >= 1$，$Omega_d = lr(\{ x in bb(R)^d | forall i, x_i != 0 \})$ 为坐标超平面族的补集。记 $sigma_i$ 为反转第 $i$ 个坐标的正交变换，在光滑函数空间 $C^infinity(Omega_d, bb(C))$ 上取乘法算子 $X_i$（乘以 $x_i$）、$X_i^(-1)$、偏导算子 $partial_i$ 以及反射算子 $R_i f (x) = f(sigma_i x)$。

#definition[坐标反射 Dunkl 算子][给定重数参数 $mu in bb(R)^d$，定义 $D_i = partial_i + mu_i X_i^(-1) (1 - R_i)$，并令 $Delta_mu = sum_i D_i^2$，$E_mu = sum_i X_i D_i$，$S_mu = sum_i mu_i R_i$，$J_(i j) = - upright(i) (X_i D_j - X_j D_i)$。]

#theorem[Dunkl 算子的代数结构][Dunkl 算子两两交换，即 $[D_i, D_j] = 0$；它们与坐标乘法算子满足 $[D_i, X_j] = delta_(i j) (1 + 2 mu_i R_i)$，与径向幂满足 $[D_i, r^m] = m X_i r^(m - 2)$，并服从扭曲的 Leibniz 法则。若 $gamma_mu = sum_i mu_i$ 而 $E_0$ 为经典 Euler 算子，则 $E_mu = E_0 + gamma_mu - S_mu$，平方角动量有球面分解 $J^2 = - r^2 Delta_mu + E_mu^2 + E_mu lr((d - 2) + 2 S_mu)$，而 $J_(i j)$ 满足反射变形的 $frak(s o)(d)$ 交换关系。]

#proof[把 $D_i$ 拆成微分部分与差分部分，利用 $R_i X_i = - X_i R_i$ 逐项展开；二阶恒等式由这些交换关系求和得到。]

取反射不变的权 $w_mu (x) = product_i abs(x_i)^(2 mu_i)$，它在 $Omega_d$ 上光滑并满足 $partial_i w_mu = 2 mu_i x_i^(-1) w_mu$。在紧支撑光滑函数空间 $C_c^infinity(Omega_d, bb(C))$ 上定义带权内积 $lr(chevron.l g | f chevron.r)_mu = integral_(bb(R)^d) overline(g(x)) f(x) w_mu (x) dif x$；该空间在 $D_i$、$Delta_mu$、$S_mu$ 与 $J_(i j)$ 下不变。

#theorem[分部积分与 Dirichlet 型][对任意 $f, g in C_c^infinity(Omega_d, bb(C))$，有 $lr(chevron.l D_i g | f chevron.r)_mu = - lr(chevron.l g | D_i f chevron.r)_mu$，且 $Delta_mu$、$S_mu$、$J_(i j)$ 形式自伴。因此 $lr(chevron.l Delta_mu f | f chevron.r)_mu = - sum_i lr(chevron.l D_i f | D_i f chevron.r)_mu$；特别地，能量 $cal(E)_mu (f) = "Re" lr(chevron.l - Delta_mu f | f chevron.r)_mu$ 非负，当 $d >= 1$ 时它为零当且仅当 $f = 0$。]

#proof[权函数的对数导数恰好抵消经典分部积分中的附加项，差分部分则由 $sigma_i$ 的保测性给出。]

连续型 Duren 引理把带权内积分与无权尾部积分联系起来。设 $(E, cal(F), mu)$ 为 $sigma$-有限测度空间，$r : E -> [0, infinity)$ 为可测的径向函数。

#theorem[连续型 Duren 引理][设 $f >= 0$ 可测，$0 < a < b$。若存在 $X_0 > 0$ 与 $C > 0$，使对一切 $t >= X_0$ 有 $integral_(r(x) <= t) r(x)^b f(x) dif mu <= C t^(b - a)$，则对 $X >= X_0$ 函数 $f$ 在 $lr(\{ r > X \})$ 上可积，且 $integral_(r(x) > X) f(x) dif mu <= (b / (b - a)) C X^(a - b)$，常数 $b / (b - a)$ 是最佳的。反之，$L^1$ 函数的尾部若以 $C X^(a - b)$ 衰减，则带权内积分满足相应的显式上界，两种估计彼此等价。]

#proof[用 Tonelli 定理把带权内积分写成按 $r$ 分层的积分，逐层估计后求和；逆向同理。]

赋范空间上的径向情形与 $E = [0, infinity)$ 的一维情形是上述结论的特例。多维乘法型版本按坐标把区域分成内外两类，得到 $2^d$ 个象限分裂估计，它们在所有正阈值 $X in (0, infinity)^d$ 上彼此等价，常数可写成各坐标方向常数的乘积；阈值 $X_0 > 0$ 不可省略，这由 $bb(R)^2$ 上的反例说明。另有 $pi t$ 形式的 Jordan 不等式：对 $abs(t) <= 1 / 2$ 有 $2 abs(t) <= abs(sin(pi t)) <= pi abs(t)$，并由此得到 $norm(e^(2 pi upright(i) t) - 1) = 2 abs(sin(pi t))$。

再看单位立方体 $[0, 1)^d$ 上的二进结构。一维二进区间为 $I_(ell, a) = [a 2^(-ell), (a + 1) 2^(-ell))$，二进盒是各坐标二进区间的乘积，其总阶数为 $sum_i ell_i$。一维 Haar 小波 $h_(s, p)$ 在 $s = 0$ 时为 $bb(1)_([0, 1))$，在 $s >= 1$ 时为其所在二进区间左右两半的示性函数之差；张量 Haar 小波为 $H(x) = product_i h_(s_i, p_i) (x_i)$，相应系数为 $lr(chevron.l f, H chevron.r) = integral_(lr([0, 1)^d)) f(x) H(x) dif x$。

#theorem[二进盒的 Haar 展开][设二进盒 $B subset [0, 1)^d$ 的总阶数不超过 $h$。则 $bb(1)_B$ 等于总阶数不超过 $h$ 的张量 Haar 小波的有限线性组合，其系数绝对值之和等于 $1$，非常数部分的系数绝对值之和等于 $1 - abs(B)$，且每个系数的绝对值不超过 $1$。]

#proof[对一维区间按左右对半分割归纳，再取张量积；系数绝对值之和的等式来自每一步的尺度不变性。]

格点矩形可作二进分解：一维格点区间是不超过 $2 ell$ 个阶数不超过 $ell$ 的二进区间的不交并，$d$ 维格点矩形相应地分解为不超过 $(2 ell)^d$ 个二进盒；$d >= 2$ 时角矩形 $[0, 2^(-ell))^d$ 不含总阶数不超过 $ell$ 的二进盒，说明所得界不能改进。对任意轴平行矩形，取内逼近 $R^-$ 与外逼近 $R^+$，则 $R^- subset R subset R^+$ 且 $abs(R^+) - abs(R^-) <= 2 d 2^(-ell)$。按位异或对称 $T_(ell, m)$ 是 $[0, 1)^d$ 上保测的对合，它在同阶二进盒上传递作用，并把 Haar 小波变为带符号的置换。

记 $(t - c)_+^nu = max(t - c, 0)^nu$ 及分数阶积分 $I_(0^+)^nu f (t) = Gamma(nu + 1)^(-1) integral_0^t (t - s)^nu f(s) dif s$。对 $s = j + 1$，令 $u_k = (2p + k - 1) 2^(-(j + 1))$，$k = 1, 2, 3$，则各分段区域上的值统一为 $I_(0^+)^nu h_(j + 1, p) (t) = lr(((t - u_1)_+^nu - 2 (t - u_2)_+^nu + (t - u_3)_+^nu)) / Gamma(nu + 1)$。对 $nu > 0$ 它在 $[0, infinity)$ 上连续，对 $alpha > 1$ 可微且导数为 $I_(0^+)^(alpha - 1) h_(s, p)$，半群律 $I_(0^+)^mu I_(0^+)^nu = I_(0^+)^(mu + nu)$ 成立；一致估计为 $abs(I_(0^+)^gamma h_(j + 1, p) (t)) <= (2^(-(j + 1)))^gamma / Gamma(gamma + 1)$（$0 < gamma <= 1$），而当 $1 < alpha <= 2$ 时该函数非负且绝对值不超过 $2 (2^(-(j + 1)))^alpha / Gamma(alpha + 1)$。一维 Haar 部分和在二进区间 $I_(h, m)$ 上等于局部平均 $2^h integral_(I_(h, m)) g$；因此导数有界的函数被部分和以 $O(2^(-h))$ 的误差一致逼近，且对连续函数分数阶积分可逐项取极限。

最后设 $F$ 为特征不为 $2$ 的有限域，$P_4 = lr(\{ (xi, xi dot xi) : xi in F^3 \}) subset F^3 times F$。借助显式构造的三维零标架可得零坐标限制不等式：对满足 $norm(g) <= M bb(1)_G$ 的函数，右端由 $2 M abs(F)^(1 / 4) abs(G)^(1 / 2)$ 型的项与低阶项组成。

#theorem[四维抛物面的延拓估计][存在与域无关的常数 $C > 0$，使对任意特征不为 $2$ 的有限域 $F$ 与任意 $f in L^2(P_4, d sigma)$，有 $norm(sum_(xi in F^3) f(xi) e(xi dot x + (xi dot xi) t))_(L^3(F^3 times F)) <= C norm(f)_(L^2(P_4, d sigma))$。]

#proof[按二进水平集分解，在对偶指数 $3 / 2$ 处对每一层应用零坐标限制不等式与 Stein–Tomas 型估计，得到三区间尺度界，再用几何级数求和。]
