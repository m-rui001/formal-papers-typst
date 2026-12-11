== 概率分布的构造、矩估计与集中不等式

设 $p,q>0$ 且 $a<b$，四参数 Beta 分布在 $(a,b)$ 上的密度为 $f_(p,q,a,b)(y)=(y-a)^(p-1)(b-y)^(q-1)/(B(p,q)(b-a)^(p+q-1))$。其核满足 Pearson 型方程 $((x-a)(b-x)g(x))'=((p b+q a)-(p+q)x)g(x)$，其解在相差常数倍的意义下唯一。取 $a=-1$、$b=1$、$p=(1+gamma)/L$、$q=(1-gamma)/L$（$L>0$，$abs(gamma)<1$），相应分布的均值为 $gamma$，二阶矩为 $(L+2gamma^2)/(2+L)$。

Beta 分布的分布函数是正则化不完全 Beta 函数，其分位数满足反射公式 $q_(a,b)(u)=1-q_(b,a)(1-u)$。当 $1<=a<b$ 时，众数 $(a-1)/(a+b-2)$ 严格小于中位数，中位数又严格小于均值 $a/(a+b)$；其余情形由对称性得到。

#lemma[二项分布的中位数][对任意 $n$ 与 $p in [0,1]$，二项分布 $"Bin"(n,p)$ 的下中位数等于 $floor(n p)$ 或 $ceil(n p)$；当 $n p$ 为整数 $m$ 时，中位数恰为 $m$。]

Beta 分布的集中性质由指数倾斜控制。当 $0<beta<=alpha$ 时，$"Beta"(alpha,beta)$ 经 $e^(u x)$（$u>=0$）倾斜后的方差不超过原方差，因而对 $t>=0$ 有单侧界 $bb(E)e^(t(X-alpha/(alpha+beta)))<=exp("Var"(X)t^2/2)$，另一侧由反射得到；两侧同时成立的界需要更精细的常数。记 $sigma(alpha,beta)=1/(4(alpha+beta+1))$。

#theorem[Beta 分布的最优次高斯界][对任意 $alpha,beta>0$，中心化变量 $X-alpha/(alpha+beta)$ 的矩母函数不超过 $exp(sigma(alpha,beta)t^2/2)$。对对称分布 $"Beta"(alpha,alpha)$，$sigma(alpha,alpha)$ 是最小的次高斯方差代理，故 $P(abs(X-1/2)>=t)<=2 exp(-2(2 alpha+1)t^2)$。]

#proof[对密度作分部积分，把矩母函数化为指数倾斜测度下的方差并控制之；对称情形下该常数恰等于方差，而任何次高斯方差代理都不小于方差。]

将 Beta 分布沿正态分位数映射推前得到 Beta-正态分布，$alpha=beta=1$ 时退化为正态分布。Bernstein–Beta 基密度 $(m+1)binom(m,j)t^j(1-t)^(m-j)$ 即 $"Beta"(j+1,m-j+1)$ 的密度，其生存函数等于二项尾概率；它们的凸组合给出密度与生存函数均被 $(m+1)/tau$ 控制的混合分布，并可由升阶算子表为任意更高次数的混合。有限维实内积空间 $E$ 的单位球面均匀分布是 $1/(op("dim")E)$-次高斯的，且该常数最优。

有偏 Rademacher 分布 $mu_p=((1-p)/2)delta_(-1)+((1+p)/2)delta_1$ 是概率测度当且仅当 $p in [-1,1]$，方差为 $1-p^2$。若 $g$ 服从方差 $v!=0$ 的正态分布，则 $op("sgn")(g-c)$ 服从 $mu_(op("erf")((mu-c)/sqrt(2v)))$。平移与取符号保持独立性，故两两独立的有偏 Rademacher 序列的经验均值几乎必然收敛于 $p$，相互独立的正态符号序列亦然。

二项分布的矩由大小偏倚恒等式 $bb(E)[K f(K)]=(n+1)p bb(E)[f(K'+1)]$ 递推，其中 $K tilde.eq "Bin"(n+1,p)$、$K' tilde.eq "Bin"(n,p)$；由此均值为 $n p$，方差为 $n p(1-p)$。Jensen 不等式给出 $(n p)^ell<=bb(E)[K^ell]$，Ahle 的上界为 $bb(E)[K^ell]<=(n p+ell/2)^ell$。同一恒等式把加权尾概率化为少一次试验的上尾概率，并给出乘法型 Chernoff 界 $P(K>(1+delta)n p)<=exp(-n p delta^2/3)$（$delta in [0,1]$）与 $P(K<(1-delta)n p)<=exp(-n p delta^2/2)$。

二元分布由独立约化构造。二元 Poisson 分布取三个独立 Poisson 变量 $W,U,V$ 并令 $(W+U,W+V)$，可容许参数满足 $lambda_(X Y)<=lambda_X$ 与 $lambda_(X Y)<=lambda_Y$；边缘为参数 $lambda_X$、$lambda_Y$ 的 Poisson 分布，协方差为 $lambda_(X Y)$。二元二项分布是四格多项分布按坐标求和的推前，参数满足 Fréchet–Hoeffding 条件，边缘为二项分布，协方差为 $N(p_(X Y)-p_X p_Y)$。两者都由特征函数唯一确定。以 $"Beta"(a,b)$ 变量为共同成功概率的两次条件独立抽样给出组内相关为 $1/(a+b+1)$ 的 Pólya 罐对。当 $N->infinity$ 且 $b_N/N->1/omega$ 时，Beta-二项分布依全变差收敛于负二项分布，再令 $omega->0^+$ 则收敛于 Poisson 分布。

Burr XII 分布在 $x>0$ 上的分布函数为 $1-(1+(x/s)^tau)^(-alpha)$，$alpha=1$ 时化为 log-logistic 分布，正数倍缩放把尺度 $s$ 乘以同一因子。有界 Pareto 分布在 $[l,r]$ 上的密度为 $alpha l^alpha x^(-(alpha+1))/(1-(l/r)^alpha)$。Birnbaum–Saunders 分布是标准正态变量在 $z|->beta(alpha z/2+sqrt((alpha z/2)^2+1))^2$ 下的像，中位数为 $beta$，均值为 $beta(1+alpha^2/2)$。标准 Cauchy 分布是 $(-pi/2,pi/2)$ 上均匀分布经 $tan$ 的像；若 $X,Y$ 独立且服从标准 Cauchy 分布，则 $(X+Y)/(1-X Y)$ 仍服从标准 Cauchy 分布并与 $Y$ 独立。

#theorem[二元高斯的象限概率与 Bussgang 协方差][设 $(X,Y)$ 服从标准二元高斯分布，相关系数为 $rho$，则 $P(X<=0,Y<=0)=1/4+arcsin(rho)/(2pi)$。对平方可积的 $h$，令 $alpha=bb(E)[X h(X)]$，则 $h(X)=alpha X+w$，其中 $bb(E)[w X]=0$ 且 $op("Cov")(h(X),Y)=alpha rho$。]

#proof[象限概率由符号乘积期望 $bb(E)[op("sgn")(X)op("sgn")(Y)]=(2/pi)arcsin(rho)$ 得到；Bussgang 部分用高斯分部积分 $alpha=bb(E)[h'(X)]$，再对条件于 $X$ 的 $Y$ 展开。]

正定协方差下，残差 $X_1-(K_(12)/K_(22))X_2$ 与 $X_2$ 独立。卡方分布的标准化变量 $(x-k)/sqrt(2k)$ 在 $k->infinity$ 时依分布收敛于标准正态分布，上尾满足 $P(chi^2_k>=(1+epsilon)k)<=exp(-k(epsilon-log(1+epsilon))/2)$，各阶标准化矩关于 $k$ 一致有界，且 $(bb(E)[chi_k])^2<=k-1/2+1/(7k)$。独立非中心卡方变量的正系数线性组合具有闭式 Laplace 变换。

#theorem[复高斯的 Wick 公式][对联合中心化的复高斯变量 $Z_1,Z_2,Z_3,Z_4$，有 $bb(E)[Z_1 Z_2 Z_3 Z_4]=bb(E)[Z_1 Z_2]bb(E)[Z_3 Z_4]+bb(E)[Z_1 Z_3]bb(E)[Z_2 Z_4]+bb(E)[Z_1 Z_4]bb(E)[Z_2 Z_3]$。特别地，$op("Cov")(abs(Z)^2,abs(W)^2)=abs(bb(E)[Z overline(W)])^2+abs(bb(E)[Z W])^2$。]

#proof[对联合复高斯的特征函数求四次导数，或将实高斯的四因子 Isserlis 公式复化；协方差公式是它取共轭后的特例。]

方差为 $v$ 的圆对称复高斯变量的实部与虚部独立，各服从方差 $v/2$ 的正态分布；$abs(z-m)^2$ 服从指数分布，$abs(z)$ 服从 Rayleigh 分布。独立真复高斯的卷积仍是真复高斯，均值与协方差相加；同一向量的两个线性像独立当且仅当交叉协方差为零。标准复高斯下二次型的 Laplace 变换为 $bb(E)e^(-c abs(lr(chevron.l v,x chevron.r))^2)=(1+c sum_k abs(v_k)^2)^(-1)$。

最后考虑对称 Bernoulli 卷积 $nu_c$，即独立公平符号的随机级数 $sum_(k=0)^infinity c^(k+1)epsilon_k$（$abs(c)<1$）的分布，其特征函数满足 $hat(nu)_c(t)=cos(t c)hat(nu)_c(t c)$，支集含于广义 Cantor 集 $K_c$；按下标集稀疏化时它分解为两个互补稀疏卷积的卷积。

#theorem[纯类型二分与黄金比例处的奇异性][对每个参数 $c$，$nu_c$ 或关于 Lebesgue 测度绝对连续，或与之相互奇异。$c=1/2$ 时它是 $[-1,1]$ 上的均匀分布，$c=1/3$ 时它是三分 Cantor 测度，$c=(sqrt(5)-1)/2$ 时它与 Lebesgue 测度相互奇异。]

#proof[纯类型性是独立随机级数的 Jessen–Wintner 定理的结论；$c<1/2$ 时 $K_c$ 的 Lebesgue 测度为零，黄金比例情形则由有界系数幂级数与稀疏化卷积的横截性估计得到。]
