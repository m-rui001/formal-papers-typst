== 扩散过程：生成元、鞅问题与随机完备性

一维扩散的生成元通常写成方差形式。

#definition[扩散生成元与 carré du champ][
设 $b, a : bb(R) -> bb(R)$，$f$ 二阶可微，定义
$ L_(b,a) f (x) = b(x) f'(x) + frac(1,2) a(x) f''(x) $。
其 carré du champ 为 $ Gamma_L (f,g)(x) = frac(1,2) a(x) f'(x) g'(x) $，与漂移无关。若 $a = sigma^2$，则 Stratonovich 漂移与 Itô 漂移相差 $frac(1,2) sigma sigma'$，两种写法互相转化。
]

在有限坐标空间 $bb(R)^iota$ 上，生成元取
$ L f = sum_i b_i partial_i f + frac(1,2) sum_(i,j) A_(i j) partial_i partial_j f $
的形式，其 carré du champ 由 $A$ 的对称部分给出，并在 $A(x)$ 半正定时于对角线上非负。一般地，称 $L$ 为扩散算子，若对二阶可微的 $Phi$ 恒有
$ L(Phi(f)) = Phi'(f) L f + Phi''(f) Gamma_L(f,f) $；
上述两类生成元都满足这一链式法则，而三阶微分算子以及两点空间上的跳过程算子都不满足。

与之配套的是 Stroock–Varadhan 鞅问题：过程 $X$ 是算子对 $(L, cal(D))$ 的解，若对每个 $f in cal(D)$，补偿过程
$ M_t^f = f(X_t) - f(X_0) - integral_0^t L f (X_s) dif s $
是鞅。由此得到 Dynkin 公式的逐轨道、条件与期望三种形式，调和函数给出鞅而次调函数给出次鞅，以及平方补偿过程与 carré du champ 的二次变差公式；布朗运动与常系数扩散给出非平凡的解。

#theorem[加性噪声积分方程的适定性][
设 $b$ 为 $K$-Lipschitz 漂移，$w$ 为连续驱动轨道。方程
$ Y_t = y_0 + integral_0^t b(Y_s) dif s + (w_t - w_0) $
有唯一的整体连续解 $Phi(y_0, w)$，它由 Picard 迭代逐点取极限得到，并满足时间平移的余圈律
$ Phi(y_0, w)_(s+t) = Phi(Phi(y_0, w)_s, w_s') $，其中 $w_s'$ 是把 $u$ 映为 $w_(s+u)$ 的轨道；若驱动过程强适应且样本轨道处处连续，则解过程也强适应。两个解之差由驱动增量之差经 Grönwall 型估计控制，界只依赖于 Lipschitz 常数与时间区间长度。
]
#proof[Picard 迭代在 Bielecki 范数下是压缩映射，其逐点极限给出解；唯一性与稳定性由 Grönwall 不等式给出，余圈律与适应性则由解的唯一性推出。局部 Lipschitz 漂移的情形由对称截断的解粘合而成。]

#theorem[Fisher–Wright 扩散的矩与转移核][
设 $D >= 0$，生成元为 $L_D f(s) = D s (1 - s) f''(s)$，$s in [0,1]$。$n$ 次多项式矩 $m_n(t,s)$ 满足
$ frac(dif m_n (t,s), dif t) = D n (n-1) (m_(n-1)(t,s) - m_n(t,s)) quad (n >= 2) $，
且 $m_0 = 1$，$m_1 = s$，
$ m_2(t,s) = s - s(1-s) e^(-2 D t) $。
单项式矩唯一确定单位区间上的概率测度，由此得到转移核与 $C([0,1])$ 上的 Feller 压缩半群，多项式在其中构成算子核。相应的路径空间测度给出连续轨道过程，其增量满足
$ bb(E)[(X_t - X_s)^4] <= frac(3,4) D^2 (t - s)^2 $。
]
#proof[矩半群由有限状态 Kingman 纯死亡生成元的指数矩阵作用在单项式上得到，其生成元给出上述方程组；Moran 链的频率矩在种群规模趋于无穷时一致收敛到 $m_n$，再由矩的唯一性确定转移核。]

#proposition[Fokker–Planck 方程的势解][
设 $a$ 为漂移场，$B$ 为扩散矩阵场。概率流为
$ J_alpha(x) = a_alpha(x) F(x) - frac(1,2) sum_beta partial_beta (B_(alpha beta) F)(x) $，
定常 Fokker–Planck 算子满足 $ cal(L)^*_(a,B) F = - sum_alpha partial_alpha J_alpha $。若 $B(x)$ 可逆、$F(x) > 0$ 且 $F$ 满足势条件
$ partial_beta op("log") F(x) = (B(x)^(-1) (2 a(x) - op("div") B(x)))_beta $，
则 $J(x) = 0$，从而 $cal(L)^*_(a,B) F = 0$。特别地，对 $F = c e^(-phi)$，势条件化为 $-partial_beta phi = (B^(-1)(2 a - op("div") B))_beta$。
]

在欧氏空间上，分部积分与散度定理给出后向 Kolmogorov 算子
$ cal(L)_(F,sigma) u = chevron.l F, nabla u chevron.r + frac(sigma^2, 2) Delta u $
与 Fokker–Planck 算子
$ cal(L)^*_(F,sigma) p = - op("div")(p F) + frac(sigma^2,2) Delta p $
在 $L^2(bb(R)^d)$ 中的形式伴随性；对梯度漂移 $F = - nabla V$，Gibbs–Boltzmann 密度 $Z^(-1) e^(-2 V / sigma^2)$ 是平稳解。

Lamperti 变换 $Lambda(x) = integral_(x_0)^x sigma(u)^(-1) dif u$ 在 $sigma$ 一阶连续可微且处处为正时是整体二阶连续可微的；当它两端趋于无穷时给出 $bb(R)$ 的保序同构，其逆同样二阶连续可微。生成元通过约化漂移
$ tilde(b)(y) = b(Psi(y)) / sigma(Psi(y)) - frac(1,2) sigma'(Psi(y)) $
与单位波动率扩散的生成元互相交织，两个鞅问题彼此等价，几何布朗运动由此得到实现。

Ornstein–Uhlenbeck 算子（漂移 $-gamma(x - mu)$，方差 $sigma^2$）的迭代 carré du champ 满足
$ Gamma_2(f,f) = gamma Gamma(f,f) + frac(1,4) sigma^4 (f''(x))^2 >= gamma Gamma(f,f) $，
因而半群具有指数梯度收缩与局部 Poincaré 不等式；路径解
$ X_t = mu + e^(-gamma t) (x_0 - mu) + sigma (W_t - W_0) - gamma sigma integral_0^t e^(-gamma (t - s)) (W_s - W_0) dif s $
由连续驱动轨道唯一确定。

#theorem[一维边界的 Feller 分类][
设尺度导数 $s'$ 与速度密度 $m$ 在 $(a,r]$ 上连续且 $m > 0$。令
$ Sigma(a,r) = integral_a^r s'(y) lr(( integral_y^r m(z) dif z )) dif y $，
并以 $s'$ 与 $m$ 互换的方式定义对偶量 $N(a,r)$。则左端点 $a$ 恰属于四类之一：$Sigma < infinity$ 且 $N < infinity$（正则），$Sigma < infinity$ 且 $N = infinity$（出口），$Sigma = infinity$ 且 $N < infinity$（入口），$Sigma = infinity$ 且 $N = infinity$（自然）。边界可达当且仅当 $Sigma(a,r) < infinity$，即正则或出口。
]
#proof[四类由两个积分的有限性穷尽且互斥；对偶积分的有限性刻画能否从边界出发。]

对 $dif Y_t = c dif t + sqrt(2 a_0 Y_t) dif W_t$，有 $s'(y) = y^(-c / a_0)$：$c <= 0$ 时原点为出口，$0 < c < a_0$ 时为正则，$c >= a_0$ 时为入口，可达当且仅当 $c < a_0$；几何布朗运动在 $0$ 处为自然边界。更一般地，Feller 算子 $D_v D_u$ 由一对尺度与速度 Stieltjes 函数刻画，取 $u = id$、$v = 2 id$ 时即为 $frac(1,2) f''$；Feller 势满足 $D_v D_u Psi = 1$，并由可选停止给出出口概率的上界。

#theorem[体积增长的随机完备性判别][
设 $(M,g)$ 为连通、测地完备的光滑无边黎曼流形，$V(x,r)$ 为体积函数。若
$ integral_a^R frac(r, op("max")(op("log") V(x, r), 1)) dif r -> infinity quad (R -> infinity) $，
则 $M$ 随机完备。特别地，体积增长不超过 $C e^(c r^2)$ 的流形、紧流形以及欧氏空间都是随机完备的；而 $e^(c r^alpha)$（$alpha > 2$）的增长使上述积分有界。
]
#proof[在预紧区域上构造迭代的 Dirichlet 预解链，对预解余项作高斯加权 Caccioppoli 估计与二进能量衰减，再用停时 Dynkin 公式控制有限时间爆炸概率。]

余下的工具包括：强对数凹势给出的 Gibbs 测度及其梯度矩界，高斯磨光与 ULA、MALA 核的显式密度和细致平衡，流形上由紧支撑光滑函数完备化得到的 $H_0^1(Omega)$、预解型的强制性与弱解的内部光滑性，以及经 Nash 嵌入得到的黎曼布朗运动的外蕴 Itô 方程。边界层的对数坐标变换、停时超鞅的出口概率界与 Doeblin 小化给出的一致收缩，是这些分析中反复使用的辅助工具。
