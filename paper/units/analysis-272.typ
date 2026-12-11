== 周期 Hill 方程与加权半线性 Dirichlet 问题的谱

设 $q in L^1([0,1])$ 取实值，考察带谱参数的 Hill 方程
$ -y'' + q(x) y = lambda y, quad x in [0,1]. $
解按 Carathéodory 意义理解：$y$ 与 $y'$ 在 $[0,1]$ 上连续，并满足积分恒等式
$y(t) = y(0) + integral_0^t y'(s) dif s$ 与
$y'(t) = y'(0) + integral_0^t (q(s) - lambda) y(s) dif s$。
由 Grönwall 不等式，初值问题有唯一解，解空间是二维的。

#definition[基本解与判别式][
设 $theta$ 与 $phi$ 分别为满足初值 $(1,0)$ 与 $(0,1)$ 的实基本解，基本矩阵为
$ mat(delim: "(", theta, phi; theta', phi') $。
判别式定义为 $Delta(q,lambda) = theta(1) + phi'(1)$，即基本矩阵在 $x=1$ 处的迹。
]

#lemma[判别式与 Prüfer 相位][
Green 恒等式给出 $theta phi' - theta' phi = 1$。函数 $lambda |-> Delta(q,lambda)$ 连续可微，在 $|Delta| < 2$ 处有 $phi(1) Delta'(lambda) < 0$，且当 $lambda -> -infinity$ 时 $Delta(q,lambda) -> +infinity$。
若 $alpha = alpha(q,lambda,x)$ 是方程
$ alpha' = "cos"^2 alpha + (lambda - q) "sin"^2 alpha, quad alpha(0) = 0 $
的解，则有极坐标表示 $phi = rho "sin" alpha$，其中 $rho > 0$；对 $x > 0$，相位关于 $lambda$ 严格递增且连续，并在每个 $k pi$ 处向上穿过。
]

#theorem[Dirichlet 谱、谱带交错与高频渐近][
对每个 $k >= 0$，存在唯一的 $D_k$ 使 $alpha(q,D_k,1) = (k+1) pi$；它是 $[0,1]$ 上 Dirichlet 问题的第 $k$ 个特征值，$D_k$ 关于 $k$ 严格递增并趋于 $+infinity$。
若 $lambda_n$ 与 $mu_n$ 分别为由 $Delta = 2$ 与 $Delta = -2$ 排成的周期与反周期特征值，则
$ mu_(2m) <= D_(2m) <= mu_(2m+1) < lambda_(2m+1) <= lambda_(2m+2) < D_(2m+2). $
此外
$ D_k - (k+1)^2 pi^2 -> integral_0^1 q(t) dif t, $
且第 $n$ 个不稳定带的长度随 $n -> infinity$ 趋于 $0$。
]

#proof[
取 $lambda = s^2$，$s>0$，并引入修正相位 $beta$，它满足 $beta' = s - (q/s) sin^2 beta$、$beta(0)=0$。估计 $abs(beta(1) - s) <= s^(-1) integral_0^1 abs(q)$ 与 $abs(alpha - beta) < pi/2$ 把相位夹在 $s$ 的邻域内，于是每个水平 $(k+1) pi$ 恰被取到一次，并给出
$ ((k+1/2) pi)^2 <= D_k <= ((k+3/2) pi)^2. $
谱带的交错由判别式在稳定区间内的单调性读出；渐近式则来自判别式的二阶高频展开。
]

将 $Q$ 换成 $L$ 周期连续函数，周期算子 $L_Q = -upright("d")^2 / upright("d")x^2 + Q$ 定义在 $H^2_"per"([0,L])$ 上，它关于 $L^2$ 内积自伴，特征值 $lambda_n(Q)$ 按重数不减排列并趋于 $+infinity$，相应特征函数构成标准正交基。基态特征值是单重的，其特征函数在圆周上处处不为零；$f$ 属于 $L_Q$ 的值域当且仅当它与核中每个元素正交。

#theorem[Floquet 惯性定理][
设核中含有在 $[0,L)$ 内恰有两个单零点的周期解 $p$。若 $y$ 与 $p$ 线性无关，并令 $theta$ 由
$ y(x+L) = y(x) + theta p(x) $
确定，则 $theta > 0$ 时 Morse 指数为 $2$、零度为 $1$；$theta = 0$ 时零度为 $2$。常势 $Q = -1$、$L = 2 pi$、$p = "sin" x$ 时相应数据为 $(1,2)$。
Morse 指数与零度在势函数的平移下保持不变；若 $Q$ 处处严格为正，则二者同时为零。
]

#proof[
Wronskian 的守恒给出平移常数 $theta$，并刻画核的维数。Picone 恒等式与在零点处粘合的二次型把 $p$ 的两个零点区间上的能量化为零，由此得到二维非正子空间；Courant–Fischer 极小极大刻画给出反向的不等式。
]

#definition[加权半线性 Dirichlet 问题][
设 $p > 1$，$"Phi"_p(s) = abs(s)^(p-2) s$，$P$ 与 $q$ 在 $[a,b]$ 上连续且严格为正。考察
$ (P(t) "Phi"_p(v'(t)))' + lambda q(t) "Phi"_p(v(t)) = 0, quad v(a) = v(b) = 0. $
]

分部积分给出能量恒等式
$ integral_a^b P(t) abs(v'(t))^p dif t = lambda integral_a^b q(t) abs(v(t))^p dif t, $
故非平凡解对应的 $lambda$ 为正；又由准导数能量的 Grönwall 估计，解的零点都是单重的。常权情形由广义正弦函数给出全部解：它在 $k$ 阶模的内部零点恰为 $k-1$ 个。

#theorem[加权半线性 Dirichlet 谱与 Zhang 估计][
对每个 $k >= 1$ 存在唯一的特征值 $lambda_k$，其特征函数在 $(a,b)$ 内恰有 $k-1$ 个零点；$lambda_k$ 关于 $k$ 严格递增并趋于 $+infinity$，且每个非平凡 Dirichlet 解都落在唯一的节点模中。
常权时
$ lambda_k = lr((frac(k pi_(p)^"Z", b - a)))^p, quad pi_(p)^"Z" = (p-1)^(1/p) pi_(p), $
其中 $pi_(p)$ 是广义正弦函数的半周期；对 $P = 1$ 的一般正权 $q$ 有双侧估计
$ lr((frac(k pi_(p)^"Z", integral_a^b "max"(1, q(t)) dif t)))^p <= lambda_k <= lr((frac(k pi_(p)^"Z", integral_a^b "min"(1, q(t)) dif t)))^p. $
]

#proof[
写 $lambda = (p-1) alpha^p$，构造加权 $p$-Prüfer 相位 $psi_alpha$，它满足
$ psi_alpha' = alpha lr((P^(-1/(p-1)) abs("cos"_p psi_alpha)^p + q abs("sin"_p psi_alpha)^p)), quad psi_alpha(a) = 0, $
并令射击解为 $v = e "sin"_p psi_alpha / alpha$，其中 $e>0$ 为显式的振幅。终端相位关于 $alpha$ 严格递增且在 $alpha -> infinity$ 时无界，故每个水平 $k pi_(p)$ 恰被取到一次；零点计数由相位的严格单调性读出，双侧界由相位方程右端关于权函数的比较得到。
]
