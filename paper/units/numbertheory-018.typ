== 伯努利多项式及其推广

设 $R$ 为交换的 $bb(Q)$-代数。伯努利多项式 $B_n(X) in R[X]$ 由形式指数生成级数
$ sum_(n=0)^infinity B_n(x) frac(X^n, n!) = frac(X e^(x X), e^X - 1) $ 唯一确定；取 $x=0$ 得到伯努利数 $B_n$。在有理系数多项式上，前向差分算子 $Delta P(X)=P(X+1)-P(X)$ 的离散反差分由
$ Sigma(X^n)=frac(1, n+1)(B_(n+1)(X)-B_(n+1)(0)) $ 线性延拓而得，并记 $Sigma^+=Sigma+"id"$。

#definition[高阶与多参数族][对整数阶 $m$，Nörlund 数由 $lr((frac(X, e^X-1)))^m=sum_(n=0)^infinity B_n^((m))X^n/n!$ 定义；对自然数阶，相应多项式为 $B_n^((alpha))(X)=sum_(k=0)^n binom(n,k) thin B_k^((alpha))X^(n-k)$。若 $omega$ 是有限指标集上的可逆参数族，Bernoulli–Barnes 多项式由 $e^(x X) product_i frac(X, e^(omega_i X)-1)=sum_n B_n(x divides omega)X^n/n!$ 定义。Apostol–Bernoulli、Apostol–Euler、Frobenius–Euler 及 Carlitz 退化多项式，分别以 $X/(lambda e^X-1)$、$2/(lambda e^X+1)$、$(1-u)/(e^X-u)$ 与退化指数 $e_lambda^x(X)$ 取代上述核。]

这些族都是 Appell 序列：$B_n(x+y)=sum_k binom(n,k) thin B_k(x)y^(n-k)$，且 $B_(n+1)'(x)=(n+1) thin B_n(x)$。高阶情形满足阶数加法卷积
$ B_n^((alpha+beta))(x+y)=sum_k binom(n,k) thin B_k^((alpha))(x) thin B_(n-k)^((beta))(y) $，以及反射关系 $B_n^((alpha))(alpha-x)=(-1)^n thin B_n^((alpha))(x)$。下降阶乘由高阶多项式给出：$X^(underline(k))=B_k^((k+1))(X+1)$。

#theorem[求和与卷积恒等式][对 $P in bb(Q)[X]$，有
$ sum_(m=0)^(n-1)P(m)=(Sigma P)(n), quad sum_(m=0)^n P(m)=(Sigma^+P)(n) $。
特别地，$sum_(r=0)^(d-1)(z+r)^p=frac(B_(p+1)(d+z)-B_(p+1)(z), p+1)$。Bernoulli 多项式的 Dilcher 卷积为
$ sum_(j=0)^n binom(n,j) thin B_j(v) thin B_(n-j)(w)=n(v+w-1) thin B_(n-1)(v+w)-(n-1) thin B_n(v+w) $；
Euler 多项式满足 $E_n(X+1)+E_n(X)=2X^n$，其卷积为
$ sum_(j=0)^n binom(n,j) thin E_j(v) thin E_(n-j)(w)=2(1-v-w) thin E_n(v+w)+2E_(n+1)(v+w) $。
Genocchi 数满足 $G_n=2(1-2^n) thin B_n$ 及 $G_n(X+1)+G_n(X)=2n thin X^(n-1)$；多伯努利数则由 Stirling 数展开，并在 $k=1$ 时回到经典情形。]

把 $B_n$ 作为权序列时，可在任意交换的 $bb(Q)$-代数上定义线性赋值泛函 $cal(L)_B(X^n)=B_n$。Gessel 位移公式表明，对 $f in R[X]$ 与 $d in bb(N)$，
$ cal(L)_B(f(z+d+X))=cal(L)_B(f(z+X))+sum_(r=0)^(d-1)f'(z+r) $。
以两个周期参数 $alpha,beta$ 作二重 Bernoulli 多项式，其生成核为
$ Phi(t;gamma divides alpha,beta)=t^2 e^(-gamma t)/((1-e^(-alpha t))(1-e^(-beta t))) $；它关于周期对称，在正周期下恒正，关于 $t$ 光滑，且 $t=0$ 处的 $n$ 阶导数为 $(-1)^n thin B_n^((2))(gamma divides alpha,beta)/(alpha beta)$。该族满足齐次性、Appell 导数关系与补反射；奇数阶在中点处消失。

在特征零域上，$q$-括号满足 $[x+y]_q=[x]_q+q^x[y]_q$，并由此构造加权 $q$-Bernstein 算子；它们在单位区间上非负，组成单位分解，并在 $q=1$ 或权为零时退化为经典 Bernstein 多项式。广义 $(h,q)$-Genocchi 数由相应的 umbral 递推唯一确定，在 $q=1$ 时回到经典 Genocchi 数。

伯努利核 $g(x,z)=z e^(x z)/(e^z-1)$ 在 $z=0$ 处取可去值 $1$，在 $|z|<2pi$ 内全纯，系数估计给出 $|B_k(y)/k!|<=4/(2pi)^k$（$0<=y<=1$）。Euler 核 $2e^(x z)/(e^z+1)$ 在 $|z|<pi$ 内全纯，两者在原点处的逐阶导数分别恢复相应多项式。Howard 超几何核 $e^(x z)/{}_1F_1(1;N+1;z)$ 在 $|z|<2pi$ 内无零点且全纯；Bernoulli–Barnes 核在每个 $norm(omega_i s)<2pi$ 的邻域内全纯。周期伯努利函数满足 Raabe 乘法公式，并由此给出单位区间上的 Euler–Maclaurin 公式及积分余项。

#theorem[Fourier 展开与解析特殊值][当 $k>=2$ 时，$L_k(x,c)=B_k({x})$（$c in bb(Z)$），而 $k=1$ 的对称部分和逐点收敛到中点正则化的周期伯努利函数。实双曲级数给出 $sum_n E_n x^n/n!=1/op("cosh")(x)$（$|x|<1$），以及 $-op("tanh")(x)$ 的重标度偶伯努利展开。负整数处的 zeta 值为 $zeta(-1-2m)=-B_(2m+2)/(2m+2)$。]

#theorem[整性与分子整除][每个 Genocchi 数都是整数，且 $n$ 的奇数部分整除 $G_n$；同时 $E_n(0)=G_(n+1)/(n+1)$ 的既约分母只含不超过 $v_2(n+1)$ 的二幂。若素数 $q$ 满足 $(q-1) divides.not 2k$，则 $q^(v_q(2k))$ 整除 $B_(2k)$ 既约分子的绝对值。特别地，$gcd(p-1, abs(op("num")(B_(p-1))))$ 中素数 $q$ 的指数，在 $(q-1) divides.not (p-1)$ 时等于 $v_q(p-1)$，否则为零。]

#proof[求和公式由 $Sigma$ 的定义对单项式逐项验证，再由线性性推出；卷积恒等式比较形式生成级数的系数。解析陈述由核在原点附近的幂级数展开与 Cauchy 估计得到，算术结论则把形式级数恒等式与既约分数的素数赋值比较。]

Changhee 多项式由生成关系 $(2+X)cal(C)(x,X)=2(1+X)^x$ 确定，并满足差分方程 $"Ch"_n(X+1)+"Ch"_n(X)=2X^(underline(n))$。它们与 Euler 多项式通过第一、第二类 Stirling 数互相展开；其复生成核 $2(1+z)^x/(2+z)$ 在单位圆盘内收敛于相应 Taylor 级数。把 $X$ 替换为 $log(1+X)$ 或 $e^X-1$，可在 Changhee 与 Euler 生成级数之间往返。

退化参数趋于零时，Carlitz 多项式连续地回到相应的经典多项式；Apostol、Frobenius–Euler 与多伯努利族在参数取经典值时亦分别退化为 Bernoulli、Euler 或其平移形式。二重 Bernoulli 核还具有紧区间上的 Taylor 余项估计与大参数指数上界；Fourier 核积分则给出 $(m+c)^(-s)$ 的表示及周期 Bernoulli 函数的均值消没。
