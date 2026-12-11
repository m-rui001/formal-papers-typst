== 高斯尾函数、Mills 比与高斯等周不等式

记标准正态密度为 $phi(x)=(2 pi)^(-1/2)e^(-x^2/2)$，分布函数为 $Phi$，标准高斯测度为 $gamma$。

#definition[高斯尾函数与 Mills 比][
标准高斯尾函数与 Mills 比分别定义为
$ Q(x)=(2 pi)^(-1/2) integral_x^infinity e^(-u^2/2) dif u, quad R(x)=Q(x)/phi(x). $
]

由积分表示可得 $Q(x)=1-Phi(x)=Phi(-x)$、$Q(-x)=1-Q(x)$ 与 $Q(0)=1/2$；$Q$ 处处可微，$Q'=-phi$，故严格递减且在 $+infinity$ 处趋于 $0$。Mills 比满足微分方程 $R'=x R-1$，因而严格递减，并且 $x R(x)->1$（$x->infinity$）。对 $log Q$ 求导并结合完全平方可知 $-1<(log Q)''(x)<0$，所以 $log Q$ 与 $log Phi$ 均严格凹。

#theorem[高斯尾的经典双侧界][
对一切实 $x$ 有
$ frac(2 phi(x), sqrt(x^2+4)+x)<Q(x), quad frac(x, x^2+1) phi(x)<Q(x), $
而对 $x>0$ 有 Gordon 界 $x Q(x)<phi(x)$ 与 Chernoff 界 $Q(x)<e^(-x^2/2)/2$。更精确地，对 $x>-1$ 有 Szarek–Werner 界
$ Q(x)<frac(4 phi(x), 3x+sqrt(x^2+8)), $
对 $x>=0$ 有 $Q(x)<=2 phi(x)/(x+sqrt(x^2+8/pi))$。此外，对一切 $x$ 有全局二次指数下界
$ frac(1,2)e^(-1/pi)e^(-x^2)<=Q(x). $
]

#proof[
将 $R$ 的微分方程沿 $[x,infinity)$ 积分并利用 $R$ 的单调性，即得 Gordon 上界与 Birnbaum、Gordon 的有理下界；Sampford 的二次不等式 $Q^2+x Q phi-phi^2>0$ 等价于 $(log Q)''>-1$，而 $log Q$ 的严格凹性由 $R$ 的单调性给出。Szarek–Werner 界与含 $8/pi$ 的界由同一微分方程的精细化比较得到，Chernoff 界与全局二次下界分别由 $Q(x)=P(Z>x)$ 的标准指数不等式与对数凹函数的切线估计得到；这些界在负半轴上均严格反向。
]

Craig 的三角积分表示给出另一条途径：对 $x>=0$，
$ Q(x)=frac(1,pi) integral_0^(pi/2) exp(-frac(x^2, 2 sin^2 theta)) dif theta, $
而 $x<0$ 时右端严格小于 $Q(x)$。将其代入指数分布的 Laplace 变换，得到 Rayleigh 型闭式：对 $r>0$、$c>=0$，
$ integral_0^infinity r e^(-r t) Q(sqrt(2 c t)) dif t = frac(1,2)(1-sqrt(frac(c, r+c))). $
同一方法给出两个尾函数乘积的精确双重积分，并由此得到加权和的线性组合公式；期望值随 $r$ 与 $c$ 严格递减。

在一维格点上，$x_0$ 处单峰的非负连续函数 $f$ 满足格点和与积分的双侧比较，误差不超过 $Delta f(x_0)$。把它用于高斯格点和并作坐标分解，得到 $d$ 维覆盖率上界 $Delta^d S(z)<=(1+sqrt(beta Delta^2/(2 pi)))^d$ 以及带内缩余量的下界。

#theorem[平方和的 Laurent–Massart 与 Ghosh 尾界][
设 $Z_1,dots,Z_d$ 独立同分布于标准正态分布，$x>=0$，则
$ P(sum_(i=1)^d Z_i^2>=d+2 sqrt(d x)+2x)<=e^(-x), quad P(sum_(i=1)^d Z_i^2<=d-2 sqrt(d x))<=e^(-x). $
对非负权的加权和有相应的上下尾界，其中偏差项由权平方和与最大权控制；对 $Psi(x)=x-1-log x$ 与 $x>=1$，还有
$ (chi_k^2)([k x,infinity))<=exp(-frac(k,2) Psi(x)). $
]

#proof[
由精确恒等式 $integral e^(t z^2) dif gamma(z)=1/sqrt(1-2t)$（$t<1/2$）出发，配合初等不等式 $-log(1-2t)/2-t<=t^2/(1-2t)$ 与 $t-t^2<=log(1+2t)/2$，再作 Chernoff 优化即可。
]

多元情形有三个支柱。其一是 Stein 恒等式：若 $X$ 为协方差 $S$ 半正定的中心化高斯向量，$f$ 为 $C^1$ 函数且导数可积，则 $E[X_i f(X)]=sum_k S_(i k) E[partial_k f(X)]$；由此经协方差插值得到 Slepian 型比较，并推出 Harper 的正态比较不等式。其二是光滑极大值：$F_tau(x)=tau^(-1) log sum_i exp(tau x_i)$ 与绝对值版本 $G_tau$ 以 $log abs(iota)/tau$ 的精度夹住极大值，$C^3$ 测试函数 $h_(tau,psi,z)$ 的各阶导数有显式 $ell^1$ 界；将其与高斯极大值的反集中不等式结合，可得协方差相差不超过 $Delta$、各方差有正下界 $c$ 的两个高斯分布下 $max_i abs(y_i)$ 的分布函数之差被一个只依赖 $c$ 的常数乘以 $Delta$ 与 $log abs(iota)$ 的显式函数控制。其三是 Savage 的多元 Mills 比。

#theorem[Savage 多元 Mills 比][
设 $iota$ 非空有限，$V$ 为对称正定协方差矩阵，$M=V^(-1)$，$a in bb(R)^iota$，$Delta_i=(M a)_i>0$。记 $F(a,V)=gamma(lr(\{x | forall i, x_i>a_i\}))$，$f_V$ 为相应密度，并令
$ cal(E)(a,M)=frac(1,2) sum_(i,j) frac(M_(i j)(1+delta_(i j)), Delta_i Delta_j). $
则
$ 1-cal(E)(a,M)<frac(F(a,V), f_V(a) product_i Delta_i^(-1))<1. $
]

#proof[
把上正象限概率写成平移后的积分表示 $F(a,V)=f_V(a) integral_(t>0) exp(-sum_i Delta_i t_i - t^T M t/2) dif t$，与 $product_i Delta_i^(-1)$ 比较并对指数项作一阶展开，二阶余项即 $cal(E)$。正漂移假设不可省略：一维 $a=-1$ 时上界右端为负。
]

关于高斯极大值，存在显式常数 $c_0>0$ 使 $c_0 sqrt(log abs(I))<=E[max_(i in I) g_i]$；更精确地，$(pi log 2)^(-1/2) sqrt(log abs(I))<=E[max_(i in I) g_i]<=sqrt(2 log abs(I))$，左端常数在 $abs(I)=2$ 时取等。Sudakov–Fernique 比较及其定量的协方差扰动界给出期望差的双侧估计，Vitale 指数不等式与 Borell–TIS 集中不等式则把次高斯尾部从有限指标集推广到几乎必然连续的高斯过程。

最后是等周理论。标准高斯等周轮廓函数定义为 $I(p)=phi(Phi^(-1)(p))$（$0<p<1$，其余处取 $0$）。它满足反射对称 $I(1-p)=I(p)$、微分恒等式 $I I''=-1$、全局凹性，以及
$ frac(1,2) m sqrt(log(1/m))<=I(p)<=2 sqrt(2) m sqrt(log(1/m)), quad m=min(p,1-p). $

#theorem[Borell–Sudakov–Tsirelson 高斯等周不等式][
设 $E$ 为有限维实内积空间，$K subset E$ 可测且 $0<gamma_E(K)<1$，$delta>=0$。记 $K_delta$ 为 $K$ 的闭 $delta$-邻域，则
$ gamma_E(K_delta)>=Phi(Phi^(-1)(gamma_E(K))+delta). $
特别地，若 $gamma_E(K)>=e^(-t^2)$，则 $gamma_E(K_(3t))>=1-e^(-t^2)$；等号由半空间取得。
]

#proof[
由轮廓函数的凹性与微分恒等式可得 Bobkov 两点不等式，并证明 $I$ 是满足该不等式的最大函数；将光滑化的 Bakry–Ledoux 泛函不等式先用于 $C^3$ 函数、再经距离函数的光滑逼近过渡到闭邻域，即得所求的轮廓不等式。
]

作为构造性偏差最小化的几何工具，还有 Šidák–Khatri 条带相关不等式：若 $K$ 为凸的原点对称集，则 $gamma_E(K inter lr(\{ abs(lr(chevron.l u, x chevron.r))<=lambda \}))>=gamma_E(K) gamma_1([-lambda,lambda])$；与之配套的结论包括多板多面体下界、$gamma_E(K)>=r$ 的对称凸体包含闭球 $overline(B)(0,r)$、子空间限制下测度的单调性以及单坐标缩放不等式。
