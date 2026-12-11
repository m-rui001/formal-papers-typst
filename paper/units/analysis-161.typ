== 周期薛定谔演化、振荡积分与正定函数

设 $bb(T) = bb(R) without bb(Z)$，以 $e_n(x) = e^(2 pi i n x)$ 为傅里叶基，$H^s(bb(T))$ 为以 $(1 + abs(n))^s$ 为权的 Sobolev 空间。对有限集 $S subset bb(Z)$ 与复系数列 $a = (a_n)_(n in bb(Z))$，令
$ u_(a,S)(x,t) = sum_(n in S) a_n e^(2 pi i (n x + n^2 t)) . $

#definition[周期线性薛定谔演化与极大函数][
对每个 $t in bb(R)$，演化算子 $U(t)$ 是 $H^s(bb(T))$ 上的酉线性同构，它把第 $n$ 个傅里叶系数乘以 $e^(2 pi i n^2 t)$。对时间集 $I subset bb(R)$，定义极大函数
$ cal(M)_I(a,S)(x) = op("sup")_(t in I) abs(u_(a,S)(x,t)) . $
]

算子族满足群律 $U(t + t') = U(t) U(t')$、时间上的整数周期性以及保范性，并且在三角多项式上与逐点定义的演化一致。函数 $(x,t) mapsto u_(a,S)(x,t)$ 联合连续，且对每个 $t$ 有 Parseval 恒等式
$ integral_0^1 abs(u_(a,S)(x,t))^2 dif x = sum_(n in S) abs(a_n)^2 . $
极大函数关于 $x$ 连续，开区间与闭区间上的上确界相同，由时间的周期性还可把时间集换成整个 $bb(R)$。一般系数下的 $p$ 次极大估计是一个未决问题：其断言对 $1 <= p <= 4$ 成立，端点 $p = 4$ 蕴含全部情形，而 $p > 4$ 时常系数已经给出反例，单频数据则无条件成立。

#theorem[Moyua–Vega 局部 $L^4$ 极大估计][
存在绝对常数 $C > 0$，使得对任意 $N >= 1$、$t_0 in bb(R)$、$eta > 0$ 以及任意系数列 $a$，令 $S = lr(\{ n in bb(Z) | abs(n) <= N \})$，则
$ lr(( integral_0^1 cal(M)_((t_0, t_0 + eta))(a,S)(x)^4 dif x ))^(1/4) <= C (1 + "log" N)^(1/4) lr(( sum_(n in S) abs(a_n)^2 ))^(1/2) . $
]

#proof[
先证明二次 Dirichlet–Schrödinger 核 $K_N(z,s) = sum_(abs(n) <= N) e^(2 pi i (n z + n^2 s))$ 的短时振荡衰减：当 $0 < abs(z) <= 1/2$ 且 $abs(s) <= 1/(8N)$ 时，
$ abs(K_N(z,s)) <= 4 sqrt(1 + "log" N) sqrt(N) abs(z)^(-1/2) . $
把该估计在圆周上写成三分支的 Riesz 核控制，再沿可测停时线性化并作平方和论证，即得所述估计；把对数因子换成 $N^epsilon$ 的形式及其单侧频率、闭区间与 Haar 积分的变体同理。
]

#theorem[二次 Weyl 和的色散估计][
设 $1 <= q <= N$，$a in bb(Z)$，$gcd(abs(a), q) = 1$，并设 $abs(t - a/q) <= 1/(q N)$。则存在绝对常数 $C$（可取 $C = 524 sqrt(2)$），使得
$ abs(sum_(n=1)^N e^(2 pi i (n x + n^2 t))) <= C (1 + "log" N) lr(( N / sqrt(q) + sqrt(N "log" q) + sqrt(q "log" q) )) . $
]

#proof[
写 $t = a/q + beta$，按模 $q$ 作离散傅里叶分解，得到 $q$ 个内层二次指数和。内层和分别用 Weyl 平方技巧与 Kusmin–Landau 非平稳估计控制，再分块求和；块长之间的过渡由循环完备化不等式给出，其循环权满足 $sum_(h=1)^(M-1) min(h, M-h)^(-1) <= 2(1 + "log" M)$。
]

在分形测度方面，一维 Borel–Frostman 引理保证正 Hausdorff 测度的集合上存在有限 Borel 测度，其在任意区间上的质量受区间长度的 $gamma$ 次幂控制。借助 de la Vallée Poussin 核的二进壳层积分估计，频率局部化的极大函数可以无条件地转移到这样的测度上。若 $p = 4$ 的极大估计成立，则对 $0 < gamma <= 1$ 与 $s > 1/2 - gamma/4$ 存在常数 $K > 0$，使
$ norm(cal(M)(a))_(L^4(bb(T), mu_gamma)) <= K norm(a)_(H^s(bb(T))) . $

#theorem[Phong–Stein 振荡积分估计][
一维情形：设相位 $cal(S)$ 与振幅 $psi in C^2(bb(R)^2; bb(C))$ 满足 Phong–Stein 的混合二阶导数条件，且 $psi$ 支于乘积矩形 $J times I$、$abs(I) <= delta$。则算子
$ (cal(T)_lambda g)(x) = integral_(bb(R)) e^(i lambda cal(S)(x,t)) psi(x,t) g(t) dif t $
的 $L^2(bb(R)) arrow.r L^2(bb(R))$ 范数被一个显式常数控制，该常数只依赖于相位的次数上界、振幅的 $C^2$ 范数与 $delta$，而与尺度 $lambda$ 无关。二维复情形：设 $Phi in bb(C)[X]$ 全纯，$deg(Phi') = k >= 1$，$z_1, dots, z_k$ 为 $Phi'$ 的根，$psi$ 为 $bb(C) tilde.eq bb(R)^2$ 上紧支的 $C^2$ 函数，则相应的振荡积分的绝对值被一个只依赖于 $k$、根簇半径与截断尺度 $M$ 的显式常数控制。
]

#proof[
先建立高阶 van der Corput 引理，其常数为 $c_m = 2^(m+1) - 2$；一维估计由沿相位导数零点的分割与逐段分部积分得到。二维情形用全纯 Wirtinger 导数的分部积分、平面覆盖与极坐标尾部估计，把积分化为各根附近尺度 $M$ 的局部贡献。
]

最后设 $G$ 为局部紧交换群，$mu$ 为其正则 Haar 测度。称可测函数 $f : G arrow.r bb(C)$ 积分正定，若对任意紧支连续函数 $h$ 有
$ 0 <= integral integral f(y - x) h(x) overline(h(y)) dif mu(x) dif mu(y) . $
连续正定函数必积分正定；该性质对非负实数倍、加法（对本质有界函数）与 $L^2$ 弱极限封闭，并只依赖几乎处处代表。群卷积 $(f * g)(x) = integral f(y) g(x - y) dif mu(y)$ 在交换群上可交换，在 $L^2$ 上有 Cauchy–Schwarz 型一致界，且两个 $L^2$ 函数的卷积处处连续。子群上的正定函数作零延拓后仍正定；有限正测度集合的归一化示性函数自相关给出连续的积分正定函数。

#theorem[Raikov–Sasvári 定理][
设 $f_n$ 与 $f_0$ 是 $G$ 上属于 $L^2(mu)$ 的连续正定函数，且 $f_n$ 在 $L^2(mu)$ 中弱收敛于 $f_0$。则 $f_n$ 在 $G$ 的紧子集上一致收敛于 $f_0$。
]

#proof[
用平均 Krein 不等式控制差函数在对称邻域上的平均，再取 $L^2$ 有界的核作卷积。Hilbert 空间闭球的弱序列紧性给出子列极限，而卷积把弱收敛提升为紧集上的一致收敛；对整个序列重复此论证即可。
]

#corollary[积分正定函数的连续修正][
设 $G$ 为 $sigma$-紧的局部紧交换群，$f$ 为本质有界的可测积分正定函数。则存在连续正定函数 $f_0$，使 $f = f_0$ 几乎处处成立。
]

#proof[
在紧支连续测试函数空间上由积分正定性构造内积并完备化，得到一个连续正定代表，再用 Følner 盒逼近与 Bochner 积分的非负性确定其取值。
]
