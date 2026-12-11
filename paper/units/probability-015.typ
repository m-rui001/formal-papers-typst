== Berry–Esseen 不等式与精确常数

设 $mu$ 为实直线上的概率测度，其分布函数记为 $F_mu(x) = mu((-infinity, x])$，特征函数记为 $phi_mu(t) = integral e^(i t x) dif mu(x)$，标准正态分布函数记为 $Phi$。对相互独立的实随机变量 $X_1, dots, X_n$，记 $mu_j = E[X_j]$，$sigma_j^2 = op("Var")(X_j)$，$B_n = sum_(j=1)^n sigma_j^2$，并设 $B_n > 0$；标准化和 $S_n = B_n^(-1/2) sum_(j=1)^n (X_j - mu_j)$ 是本节估计的对象。

#definition[Kolmogorov 距离][两个概率测度 $mu, nu$ 的 Kolmogorov 距离定义为 $d_K(mu, nu) = sup_(x in bb(R)) abs(F_mu(x) - F_nu(x))$。]

正态逼近的定量估计以特征函数在零点附近的展开为起点。若 $abs(x)^(n+1)$ 关于 $mu$ 可积，则 $phi_mu$ 在零点的 $n$ 阶 Taylor 多项式由各阶矩给出，余项不超过 $abs(t)^(n+1)/(n+1)!$ 乘以 $(n+1)$ 阶绝对矩；特征函数差的这一类估计也导出矩方法判据，即各阶矩收敛且偶数阶矩尾项消失时分布收敛。

#lemma[特征函数的三阶余项与模估计][设 $mu$ 为零均值、方差为 $sigma^2$ 的概率测度，且 $beta_3 = integral abs(x)^3 dif mu(x) < infinity$，则对每个 $t in bb(R)$ 有
$ norm(phi_mu(t) - (1 - sigma^2 t^2 / 2)) <= (1/6) beta_3 abs(t)^3 $
以及
$ norm(phi_mu(t)) <= exp(-sigma^2 t^2 / 2 + (2/3) beta_3 abs(t)^3). $
此外，对一切 $u in bb(R)$ 成立余弦上界 $cos u <= 1 - u^2 / 2 + c_* abs(u)^3$，其中 $c_* = 0.09917$。]

#proof[将 $e^(i t x)$ 展开到二阶并估计积分余项即得第一式。模的估计先作对称化，把模写成余弦的积分，再用 $cos u <= 1 - u^2/2 + abs(u)^3/6$ 逐次相乘；常数 $c_*$ 来自余弦的最优三次上界。]

#theorem[Berry–Esseen 不等式][设 $X_1, dots, X_n$ 相互独立、中心化且三阶绝对矩可积，则
$ d_K(cal(L)(S_n), cal(N)(0, 1)) <= 27 frac(sum_(j=1)^n E[abs(X_j - mu_j)^3], B_n^(3/2)). $
特别地，若各 $X_j$ 同分布且方差为 $sigma^2 > 0$，则右端等于 $27 beta_3 / (sigma^3 sqrt(n))$，其中 $beta_3 = E[abs(X_1 - mu_1)^3]$。]

#proof[由 Esseen 或 Prawitz 的平滑不等式，对带宽 $T > 0$，两个分布函数之差由 $integral_0^T norm(phi_(S_n)(t) - e^(-t^2/2)) / t dif t$ 与 $O(1/T)$ 阶的平滑误差控制。特征函数 $phi_(S_n)$ 是各因子特征函数之积，用加权的乘积望远镜不等式与上面的模估计，再取 $T$ 与 $B_n$ 同阶即可。]

把三阶矩换成分数阶矩，同样的方法给出 Katz–Petrov 不等式：若 $delta in (0, 1]$ 且各 $E[abs(X_j - mu_j)^(2+delta)]$ 有限，则
$ d_K(cal(L)(S_n), cal(N)(0, 1)) <= C frac(sum_(j=1)^n E[abs(X_j - mu_j)^(2+delta)], B_n^((2+delta)/2)), $
其中 $C$ 为显式常数；同分布时误差阶为 $n^(-delta/2)$，$delta = 1$ 即回到上面的经典情形。此时关键的解析输入是 $cos u <= 1 - u^2/2 + (1/2) abs(u)^(2+delta)$ 及其指数形式。存在重尾分布，其 $(2+delta)$ 阶矩有限而三阶矩无穷，说明这确是严格推广。

#proposition[Bikelis 非一致不等式][设各 $X_j$ 同分布，方差 $sigma^2 > 0$，且 $(2+delta)$ 阶绝对矩有限，其中 $delta in (0, 1]$，则对每个 $t in bb(R)$ 有
$ abs(P(S_n <= t) - Phi(t)) <= 10^6 frac(E[abs(X_1 - mu_1)^(2+delta)], sigma^(2+delta) n^(delta/2) (1 + abs(t))^(2+delta)). $]

#proof[对上尾作指数倾斜，用 Laplace 尾与分布函数的分部积分把尾概率改写为倾斜测度下的分布函数，再对倾斜后的和作一致的 Berry–Esseen 估计。]

若只假设二阶矩有限，则可在 $sigma sqrt(n)$ 的水平上截断：截断变量满足三阶矩条件，而高斯分布函数在伸缩与平移下满足 $abs(Phi(a x + b) - Phi(x)) <= 4 abs(a - 1) + abs(b)$（$a >= 1/2$），由此得到以截断三阶矩表示的 Osipov 不等式；存在二阶矩有限而三阶矩无穷的重尾例子落在其适用范围内。

#theorem[Shevtsova 精确常数][设各 $X_j$ 独立同分布、零均值、方差 $sigma^2 > 0$ 且三阶绝对矩有限，则
$ sup_(x in bb(R)) abs(P(S_n <= x) - Phi(x)) <= 0.4748 frac(beta_3, sigma^3 sqrt(n)). $]

#proof[按 $beta_3 / sqrt(n)$ 的大小分三个区域。大 Lyapunov 比的情形直接由 Cantelli 型的 Kolmogorov 界给出；渐近小比值的情形由特征函数展开的精细估计给出；中间区域则用定点区间算术与分支定界，对小样本量逐一验证，对大样本量在参数平面上作二叉剖分，并认证特征函数模的衰减界与平滑积分的上下界。]

#remark[][常数 $0.4748$ 的证明依赖余弦的三次上界、Rademacher 扰动界以及 Prawitz 核的极值性质；这些估计同时给出独立高斯和与 Rademacher 和等基本情形。]
