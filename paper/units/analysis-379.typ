== 环面紧化、球代数与单位球面上的复切几何

设 $N$ 为格，$V$ 为实向量空间。

#definition[管状指数映射与 Siegel 管状区域][设 $i : N arrow.r.hook V$ 为整格。管状指数映射 $tau : V times V -> bb(T)_N$ 把 $z = (x, y)$ 送到特征
$ tau(x, y)(m) = exp lr((2 pi upright("i") (chevron.l m, x chevron.r + upright("i") chevron.l m, y chevron.r))) $。
它是群同态，核为 $i(N) times lr(\{0\})$，从而把 $V times V$ 一致化为复环面。定义热带环面赋值 $v : bb(T)_N -> V$ 由
$ chevron.l m, v(t) chevron.r = - frac(log norm(t(m)), 2 pi) $，
并对 $S subset V$ 令 $cal(S)(S) = v^(-1)(S)$，称为 $S$ 上的 Siegel 管状区域。]

#theorem[Siegel 管状区域上的有界性][设 $sigma subset V$ 为尖锥，$y_0 in V$。整特征 $m in N$ 属于 $sigma$ 的对偶半群，当且仅当 $norm(t(m))$ 在 Siegel 管状区域 $cal(S)(y_0 + sigma)$ 上有上界。]

#proof[赋值把范数的对数化为线性函数，故范数有上界等价于 $chevron.l m, dot.op chevron.r$ 在平移尖锥上有下界，而这又等价于它在锥上非负。]

例如对二维整格与正象限锥，存在非零特征的范数在相应的 Siegel 管状区域上有界，故上述判据不是空泛的。

以下设 $E$ 为复赋范空间。

#definition[球代数、(Z)-集与 (PI)-集][球代数 $A(overline(B)_E(0, 1))$ 由在闭单位球上连续、在开单位球上全纯的函数组成。单位球面上的紧集 $K$ 称为 (Z)-集，若存在 $f in A(overline(B)_E(0, 1))$ 使其零点集恰为 $K$；称为 (PI)-集，若对 $K$ 上每个不恒为零的连续函数 $g$，存在 $f in A(overline(B)_E(0, 1))$ 满足 $f|_K = g$，且在闭单位球去掉 $K$ 上有 $norm(f(z)) < sup_(zeta in K) norm(g(zeta))$。]

#theorem[峰插值集的基本性质][每个 (PI)-集都是 (Z)-集；非空 (PI)-集有峰函数，它在 $K$ 上等于 $1$ 而在闭单位球的其余点上模严格小于 $1$；(PI)-集的紧子集仍是 (PI)-集；(Z)-集对有限并封闭。若单位球面紧，则球代数中在开球上无零点的函数，其边界零点集是 (Z)-集。]

#proof[取 $g equiv 1$ 的插值函数即得峰函数；遗传性由 Tietze 延拓与径向收缩得到；有限并取各零点函数的乘积。]

反之，非平凡复赋范空间的整个单位球面不是 (Z)-集；而复内积空间单位球面上的单点集是 (PI)-集。球面上的零点还具有几何刚性。

#theorem[边界零点处的复切性][设 $gamma : bb(R) -> E$ 在 $t_0$ 处实解析并在 $t_0$ 附近取值于单位球面，$f$ 在 $gamma(t_0)$ 处复解析、在开单位球上无零点且在 $gamma(t_0)$ 处取零。则 $gamma$ 在 $t_0$ 处复切，即 $chevron.l gamma(t_0), gamma'(t_0) chevron.r = 0$。对取值于单位球面的实解析映射有相应的逐点版本，多项式情形为其特例。]

#proof[把 $f$ 在该点的全纯展开限制到实解析参数化上，再利用球面约束的一阶信息，即可推出速度向量与该点复正交。]

#definition[复切曲线与复切映射][设 $E$ 为复内积空间。曲线 $gamma : bb(R) -> E$ 称为在 $I subset bb(R)$ 上复切，若对每个 $t in I$ 有 $chevron.l gamma(t), gamma'(t) chevron.r = 0$；映射 $Phi : F -> E$ 称为在 $Omega subset F$ 上复切，若对每个 $x in Omega$ 与每个方向 $h in F$ 有 $chevron.l Phi(x), D Phi(x)(h) chevron.r = 0$。]

#theorem[复切映射的维数界][设 $Omega subset bb(R)^m$ 为非空开集，$Phi : bb(R)^m -> bb(C)^n$ 为 $C^1$ 映射，在 $Omega$ 上复切且非奇异，并取值于单位球面。则 $m <= n - 1$。]

#proof[对任意 $u, v$，复内积 $chevron.l D Phi(x)u, D Phi(x)v chevron.r$ 的虚部为零，故切像为 $bb(C)^n$ 的全实子空间；它又与 $Phi(x)$ 复正交，而非奇异性保证其维数为 $m$。]

复切映射也可用曲线刻画：$C^1$ 映射在开集上复切，当且仅当它与每条取值于该开集的 $C^1$ 曲线的复合都是复切曲线；该性质在复线性等距下不变。

#example[][$bb(C)^2$ 的单位球面上，$t |-> (cos t, sin t)$ 是复切曲线，而 $t |-> (e^(upright("i") t), 0)$ 不是。]

#definition[各向异性距离与 Riesz 容量][在复内积空间上，各向异性距离定义为 $d(zeta, eta) = sqrt(norm(1 - (chevron.l zeta, eta chevron.r)))$。在 $bb(C)^n$ 中取核
$ k_(n, alpha)(t) = cases(t^(alpha - n) & "若" t > 0 and alpha < n, log(e / t) & "若" t > 0 and alpha >= n, infinity & "若" t <= 0) $，
对测度 $mu$ 定义能量 $I_(n, alpha)(mu) = integral.double k_(n, alpha)(norm(1 - (chevron.l zeta, eta chevron.r))) dif mu(zeta) dif mu(eta)$，并令 $"cap"_(n, alpha)(S)$ 为 $I_(n, alpha)(mu)^(-1)$ 的上确界，其中 $mu$ 取遍支集为 $S$ 的紧子集的概率测度。]

在单位球面上，$d$ 是真正的距离，它在复线性等距下不变，并满足 $norm(zeta - eta)^2 <= 2 norm(1 - (chevron.l zeta, eta chevron.r))$。

#theorem[Riesz 容量的正性判据][集合 $S$ 的 Riesz 容量严格为正，当且仅当存在支集在 $S$ 的紧子集上的概率测度具有有限能量；容量对集合单调，空集的容量为零。单位球面上点处的 Dirac 测度能量为无穷，故单点集容量为零；而当 $0 < alpha < 1$ 时，$bb(C)$ 中单位球面的容量严格为正。]

#proof[把 $(0, 1]$ 上的 Lebesgue 测度沿 $t |-> e^(upright("i") t)$ 推前到单位圆上，得到一个有限能量的概率测度。]

#definition[加权 Dirichlet 型空间][对多重指标 $k in bb(N)^n$ 令 $w_alpha(k) = (n + abs(k))^alpha frac((n - 1)! k!, (n - 1 + abs(k))!)$，其中 $abs(k) = sum_i k_i$，$k! = product_i k_i!$。加权 Dirichlet 型空间 $D_alpha(bb(B)_n)$ 是单位球 $bb(B)_n subset bb(C)^n$ 上满足 $sum_k w_alpha(k) abs(hat(f)(k))^2 < infinity$ 的全纯函数所成的 Hilbert 空间，其 Taylor 系数由 $hat(f)(k) = f_(ell^2)(k) / sqrt(w_alpha(k))$ 恢复。]

在该空间上进一步考虑坐标平移算子与多项式乘子算子的循环性，并利用再生核与边界测度得到相应的非循环判据。
