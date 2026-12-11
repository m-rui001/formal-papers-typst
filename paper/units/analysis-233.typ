== 连续性方程的 Friedrichs 交换子与超曲面的 $ell^p(L^p)$ 解耦

设 $b$ 是时空 $(0,T) times bb(R)^d$ 上的向量场，$D b$ 是它的空间弱导数，$u$ 是标量函数，$rho_epsilon$ 是标准磨光核，并记 $b_t(x) = b(t,x)$、$u_t(x) = u(t,x)$。

#definition[Friedrichs 交换子][
对 $epsilon > 0$ 与 $x in bb(R)^d$，令
$ R_epsilon(b, D b, u)(x) = integral_(bb(R)^d) u(y) lr(( chevron.l b(x) - b(y), nabla rho_epsilon(x - y) chevron.r + op("tr")(D b(x)) rho_epsilon(x - y) )) dif y. $
]

时空 Lebesgue 测度限制到柱集 $(0,T) times K$ 上时分解为时间与空间两个测度的乘积，因此时空上的弱导数恒等式可以切成空间切片上的恒等式。

#lemma[弱导数的空间切片][
若 $b$ 与 $D b$ 在 $(0,T) times bb(R)^d$ 上局部可积，且对所有光滑紧支的时空检验函数成立空间弱导数恒等式，则对几乎处处的 $t in (0,T)$，切片 $b_t$ 在 $bb(R)^d$ 上局部可积并以 $D b_t$ 为弱导数；局部 $L^p$ 可积性同样按时间切片几乎处处成立。
]

#proof[由乘积测度的分解与 Fubini 定理，把检验函数取成时间变量紧支的乘积形式，即得切片上的弱导数恒等式；可积性则由切片 $L^q$ 半范数的可测性及其积分的有限性得到。]

#theorem[Friedrichs 交换子的消失][
设 $b in L^1((0,T); W^(1,p)_("loc")(bb(R)^d))$，$u in L^infinity((0,T); L^(p'))$，其中 $1 <= p, p' <= infinity$ 且 $1/p + 1/p' = 1$。则对任意紧集 $K subset bb(R)^d$，当 $epsilon_n = (n+1)^(-1) -> 0$ 时，
$ norm(R_(epsilon_n)(b_t, D b_t, u_t))_(L^1(K)) -> 0, quad norm(R_(epsilon_n)(b_t, D b_t, u_t))_(L^1((0,T) times K)) -> 0. $
]

#proof[先对空间变量磨光，用 Minkowski 积分不等式得到与 $epsilon$ 无关的 $L^p(K)$ 差商界；再用光滑函数逼近 $b_t$ 并在 $L^1(K)$ 中取极限，对时空范数则对时间积分。]

重整化流量 $beta(u) b$ 与散度缺陷 $op("div") b (u beta'(u) - beta(u))$ 的局部可积性由同一套切片与磨光论证给出。

下面转向超曲面的 $ell^p(L^p)$ 解耦。设 $w_(N, y)$ 是以 $y$ 为中心的 $N$ 次多项式权，$N > d$。对有限族 Schwartz 函数成立加权 $L^p$ 局部化；当各函数的频率支集经 $R^(-1)$ 增厚后重叠至多 $B$ 次时，还成立加权 $L^2$ 正交性，两者的常数只依赖于 $d$ 与 $N$。

#theorem[加权 Bernstein 估计][
设 $N > d$，$p >= 2$。存在只依赖于 $d$、$p$ 与 $N$ 的常数 $C$，使得对任意 $r_0 > 0$、$R > 0$（满足 $r_0 R >= 1$）、中心 $xi_0$、$y$ 以及频率支集含于以 $xi_0$ 为心、半径 $r_0$ 的球内的有限族 Schwartz 函数 $(f_i)$，有
$ norm(sum_i f_i)_(L^p(w_(N,y))) <= C norm(sum_i f_i)_(L^2(w_(N,y))). $
]

#proof[把频率支集按 $R^(-1)$ 增厚分解，在每一片上用加权 $L^2$ 正交性，再对指数插值；权的多项式衰减使常数不依赖于两个半径之比。]

沿方向 $n$ 的各向异性管权
$ w_(rho,n)(y,z) = (1 + rho norm((z-y) - chevron.l ((z-y), n) chevron.r n) + rho^2 abs(chevron.l ((z-y), n) chevron.r))^(-N) $
满足 Peetre 型次乘性不等式，并给出管上的加权 $L^2$ 常值性估计，其常数只依赖于 $d$、$N$ 与给定的界。离散 Loomis–Whitney 不等式与 Guth 的尺度归纳则给出 $nu$-横截管族的 $epsilon$-损失多线性 Kakeya 不等式。

对分段 Fourier 乘子成立多片 Riesz–Thorin 插值定理，介于 $(2,2)$ 型与 $(p_1,p_1)$ 型估计之间。由此得到任意维数的平坦 $ell^p(L^p)$ 解耦，并可在 $p = 2$（重叠数为 $B$）与 $p = p_1$（解耦常数为 $D_1$）之间插值：若片数为 $n$，则
$ norm(sum_c f_c)_(L^p) <= C(d) B^(1/2) max(1, D_1) n^(1/2 - 1/p) (sum_c norm(f_c)_(L^p)^p)^(1/p). $

设
$ Phi_(m,s)(x) = frac(1,2) sum_(i < s) x_i^2 - frac(1,2) sum_(i >= s) x_i^2, $
$J_(m,s)$ 是对应的对角对合。图形在 $c$ 处的单位法向量为 $(1 + norm(c)^2)^(-1/2) (-J_(m,s) c, 1)$，以它为轴的抛物缩放把解耦不等式从局部方块搬到标准图形上。$[-2,2]^m$ 中边长 $r$ 的方块装填至多含 $(6/r)^m$ 个方块，其 $B$ 倍膨胀的方块在任一点的重叠至多 $ceil(B+1)^m$ 次；若 $delta <= rho^2$，则频率支集落在竖直厚度 $A delta$ 邻域内的片，其支集含于切向板 $(C rho)^m times C rho^2$ 中。

任何对称矩阵在算子范数与行列式下界的控制下可定量地谱对角化；若它与 $J_s$ 的双线性距离小于 $1/4$，则存在可逆线性映射 $T$ 使 $T^T H T = J_s$ 且 $norm(T), norm(T^(-1)) <= 2$。

主证明在临界指数 $p = 2(m+2)/m$ 处进行。频率方块按二进尺度分层，硬球多线性泛函由平移不变的球上 $L^2$ 平均定义，格点权 $(1 + norm(q))^(-r)$（$r > d$）的可和性把它化为有限和；单步球膨胀把泛函从尺度 $M$ 提升到 $M^2$，只付出 $M^epsilon$ 型的损失，终端 Hölder 估计与逐层望远镜给出任意小的负幂损失，且前置常数与尺度无关。窄的部分由低维归纳提供：法向量行列式恰等于 $m$ 维单纯形体积，贪心选取给出“横截单纯形或落入超平面邻域”的二分；后一种情形经仿射频率切片化为低维模型，再用一维平坦解耦。

#theorem[模型二次超曲面的解耦][
设 $m >= 1$，$s$ 为任意符号，$2 <= p <= 2(m+2)/m$。则对任意 $epsilon > 0$ 与 $A >= 1$，存在只依赖于 $m$、$p$、$epsilon$、$A$ 的常数 $C$，使得对任意 $delta in (0,1]$、$[-2,2]^m$ 中任意 $sqrt(delta)$-装填的方块族 $cal(S)$ 以及支集含于 $N_(A delta)^(Phi_(m,s))$ 的 Schwartz 函数族 $(f_c)_(c in cal(S))$，
$ norm(sum_(c in cal(S)) f_c)_(L^p(bb(R)^(m+1))) <= C delta^(-epsilon) (sum_(c in cal(S)) norm(f_c)_(L^p(bb(R)^(m+1)))^p)^(1/p). $
]

#proof[对维数 $m$ 归纳：在固定尺度上用宽窄归纳，广义部分由多线性 Kakeya 不等式与球膨胀望远镜控制，窄部分由低维的超平面解耦控制；再把整个 $sqrt(delta)$ 网格分解代入，并用解耦插值从临界指数推广到 $2 <= p <= 2(m+2)/m$。]

一般曲面的情形经谱约化归入上述模型。记 $N_(A delta)^phi$ 为图形上方的竖直厚度 $A delta$ 的邻域。

#theorem[非退化 $C^3$ 超曲面的解耦][
设 $m >= 1$，$phi$ 在 $[-1,1]^m$ 上属于 $C^3$ 且 $norm(phi)_(C^3) <= M$，并设对所有 $x in [-1,1]^m$ 有 $abs(op("det") D^2 phi(x)) >= K^(-1)$。则对任意 $epsilon > 0$、$2 <= p <= 2(m+2)/m$ 与 $A >= 1$，存在只依赖于这些参数的常数 $C$，使得对任意 $delta in (0,1]$、任意 $sqrt(delta)$-装填 $cal(S)$ 及支集含于 $N_(A delta)^phi$ 的 Schwartz 函数族，
$ norm(sum_(c in cal(S)) f_c)_(L^p(bb(R)^(m+1))) <= C delta^(-epsilon) (sum_(c in cal(S)) norm(f_c)_(L^p(bb(R)^(m+1)))^p)^(1/p). $
]

#proof[Hessian 的 Lipschitz 连续性与二阶 Taylor 余项估计把 $phi$ 在每个锚点处化为与模型二次相位双线性距离很小的二次型，谱对角化与抛物缩放给出三次缺陷任意小的归一化 $C^3$ 相位；Pramanik–Seeger 尺度归纳再把这一缺陷调到模型二次情形。]
