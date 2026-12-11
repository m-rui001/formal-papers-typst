== 算术函数的卷积代数与渐近性质

#definition[算术函数与卷积][设 $R$ 为交换环。算术函数是满足 $f(0)=0$ 的函数 $f: bb(N) -> R$，其 Dirichlet 卷积为 $(f * g)(n) = sum_(d divides n) f(d) g(n/d)$。称 $f$ 为乘性的，若 $f(1)=1$ 且对互素的 $m,n$ 有 $f(m n)=f(m)f(n)$；去掉互素条件即得完全乘性函数。把乘法换成加法，即得加性函数与完全加性函数，后者只在非零自变量上要求等式，否则函数必恒为零。]

完全乘性函数等同于由 $bb(N)$ 到 $R$ 的保零幺半群同态，其值由素数决定；完全加性函数满足 $f(n) = sum_(p divides n) v_p(n) f(p)$，其中 $v_p(n)$ 是 $n$ 中素数 $p$ 的指数。恒等函数、$zeta$ 函数、Liouville 函数与各次幂函数都是完全乘性的，Möbius 函数则不是。乘性函数在卷积下构成单位群的子群，其逆仍为乘性函数；若 $f$ 完全乘性，其卷积逆是 $mu$ 与 $f$ 的逐点乘积。完全加性函数 $D$ 给出的逐点乘法是卷积代数上的导子，其形式对数导数把卷积乘积化为和；取 $D$ 为对数函数时，$zeta$ 的形式对数导数正是 von Mangoldt 函数。

#theorem[完全乘性的刻画][设 $f$ 为乘性算术函数。则下列条件等价：$f$ 完全乘性；对每个素数 $p$ 及 $k in bb(N)$ 有 $f(p^k)=f(p)^k$；逐点乘法 $g |-> f g$ 保持 Dirichlet 卷积；对每个素数 $p$，Bell 级数 $B_p(f)(X) = sum_(k>=0) f(p^k) X^k$ 满足 $(1-f(p)X) B_p(f)(X)=1$。]

#proof[素数幂上的等式由归纳得到。Bell 级数把卷积映为形式幂级数的乘法，故后两个条件都归结为 $f(p^k)$ 所满足的几何型递推。]

Cohen 的直接因子对推广了 Möbius 反演。称正整数集合对 $(P,Q)$ 为直接因子对，若二者对互素乘积及因子封闭，且每个正整数唯一地写成 $n=a b$，其中 $a in P$，$b in Q$。记 $1_P$ 为 $P$ 的示性函数，并令 $mu_P = 1_P * mu$。

#theorem[广义 Möbius 反演][对任意直接因子对 $(P,Q)$ 有 $mu_P * 1_Q = 1$。因此对交换环上的算术函数 $f,g$，有 $f = g * 1_Q$ 当且仅当 $g = f * mu_P$。]

#proof[由 $1_P * 1_Q = zeta$ 及 $zeta * mu = 1$ 得到正交关系，再对卷积等式作代数变形。]

除数函数 $tau(n)$ 的平均阶来自双曲方法。把格点 $x y <= t$ 按乘积分组，得到恒等式 $sum_(n<=t) tau(n) + floor(sqrt(t))^2 = 2 sum_(x<=floor(sqrt(t))) floor(t/x)$，再用调和数余项 $0 <= sum_(n<=N) 1/n - log N - gamma <= 1/N$ 估计误差。

#theorem[除数和的渐近][存在常数 $C>0$，使 $abs(sum_(n<=t) tau(n) - t log t - (2gamma-1)t) <= C sqrt(t)$，并且 $abs(sum_(n<=t) tau(n)/n - (log t)^2/2 - 2gamma log t) <= C$。同一方法适用于一般的卷积，并可推广到数域的理想算术函数；取有界权时可得 $sigma_1$ 的平均值 $pi^2 x^2/12$ 与 $phi$ 的平均值 $3 x^2/pi^2$，误差为 $O(x log x)$。]

#proof[在双曲线上把格点分成两块并交换求和次序，两块的主部分别给出两个对数项，余项由上述调和数估计控制。]

逐点估计给出另一幅图景：$Omega(n) <= log n / log 2$，而 $omega(n)$ 与 $log tau(n)$ 的正确阶都是 $log n / log log n$。称 $n$ 为高合数，若每个更小的正整数 $m$ 都满足 $tau(m)<tau(n)$。Wigert–Ramanujan 定理给出最大阶：对任意 $epsilon>0$，当 $n->infinity$ 时 $tau(n) <= 2^((1+epsilon) log n / log log n)$，且存在任意大的高合数 $h$ 使 $2^((1-epsilon) log h / log log h) <= tau(h)$。特别地 $log tau(n) = o(log n)$，从而 $tau(n) = n^(o(1))$。

Euler 函数及其推广共享乘性结构。Cai 的广义欧拉函数 $phi_e(n)$ 计数不超过 $floor(n/e)$ 且与 $n$ 互素的整数，满足 $phi_e(n) = sum_(d divides n) mu(n/d) floor(d/e)$，并在 $e=3,4,6$ 时有借助 Jacobi 符号的显式公式。Alder 函数 $A_2(n)$ 计数同时使 $r$ 与 $2r+1$ 与 $n$ 互素的剩余类，在素数幂上取值为 $2^(c-1)$（$p=2$）或 $(p-2)p^(c-1)$（$p$ 为奇素数）。Jordan 函数满足 $J_k * zeta = "pow"_k$，Dedekind 函数 $psi_k$ 与平方指示函数的卷积为 $sigma_k$，而 $J_k$ 与 $psi_k$ 的逐点乘积是 $J_(2k)$。Carmichael 函数 $lambda$ 是模 $n$ 的单位的公共指数，它在素数幂上的取值可显式写出，并满足 $lambda(lambda(n)) divides lambda(phi(n))$ 以及 $lambda(phi(n)) divides lambda(lambda(n)) phi(n)/lambda(n)$。迭代欧拉函数则逐次乘上素因子对应的 $1-1/p$，一旦超过 $1$ 便每步至少减半。

#theorem[Menon 恒等式及其推广][对正整数 $n$ 与交换环 $R$ 上的函数 $f$，有 $sum_(1<=a<=n, gcd(a,n)=1) f(gcd(a-1,n)) = sum_(d divides n) (phi(n)/phi(d)) (mu*f)(d)$。取 $f(d)=d$ 即得 $sum_(1<=a<=n, gcd(a,n)=1) gcd(a-1,n) = phi(n) tau(n)$。]

#proof[单位群按最大公因数作用在剩余类上，其轨道与 $n$ 的正因数一一对应；由轨道计数与 Burnside 引理得到各项的数目，再按 $d$ 分组求和。]

线性同余发生器 $x |-> a x + c$ 在模 $m$ 的剩余类上迭代。Hull–Dobell 定理断言它从每个种子出发都有满周期 $m$，当且仅当 $gcd(c,m)=1$，$a-1$ 被 $m$ 的每个素因子整除，且当 $4 divides m$ 时 $4 divides a-1$；此时一步迭代是双射，逆映射为 $y |-> a^(-1)(y-c)$。

概率方法给出更精细的分布。Erdős–Kac 定理断言，对任意实数 $t$，区间 $1<=n<=x$ 中满足 $omega(n)-log log x <= t sqrt(log log x)$ 的整数所占比例趋于标准正态分布函数 $Phi(t)$；同一方法还给出加权和 $sum_(p divides n, p>=3) log log p$ 以及 $omega(phi(n))$ 的高斯律，其中心与尺度分别为 $(log log x)^2/2$ 与 $(log log x)^(3/2)/sqrt(3)$。Littlewood 的振荡定理断言 Chebyshev 函数 $theta(x) = sum_(p<=x) log p$ 在两个方向上都以 $sqrt(x) log log log x$ 的量级偏离 $x$，而与素数定理等价的 $sum_(n<=N) mu(n)/n -> 0$ 则给出 Ramanujan 三角级数的收敛。

其余结构同样由乘法性刻画。固定长度的有序非平凡分解长度不超过 $Omega(n)$，达到该长度时恰为有序素数分解，其个数是素数指数的多项式系数。$k$-完全数满足 $sigma_1(n)=k n$；$k$-分层数允许把正因数分成 $k$ 个等和的块；实用数则要求其因数的子集和覆盖从 $0$ 到 $sigma_1(n)$ 的全部整数。$b$ 进制数字和在 $n<b$ 时等于 $n$，且 $n$ 与其数字和模 $b-1$ 同余。Euler 定理在模数无平方因子时无需互素假设：$m^(phi(n)+1) equiv m$ 模 $n$。Erdős 关于连续整数 $n-k$ 的素因子个数以及 $tau(n+k)$ 的一致上界的几个猜想，仍以未解决问题的形式给出。
