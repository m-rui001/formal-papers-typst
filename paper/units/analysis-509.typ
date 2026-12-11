== Fox $H$ 函数与 Fourier--Bessel 模态

Mellin--Barnes 积分把 Gamma 商、广义幂级数与 Sturm--Liouville 谱问题统一在同一表示之下。设 $p,q,m,l$ 为自然数，$a_i,b_j in bb(C)$，$alpha_i,beta_j>0$。

#definition[Fox $H$ 函数][Mellin--Barnes 核为
$ Theta(s) = frac(product_(j<m) Gamma(b_j - beta_j s) product_(i<l) Gamma(1 - a_i + alpha_i s), product_(j>=m) Gamma(1 - b_j + beta_j s) product_(i>=l) Gamma(a_i - alpha_i s)) . $
使 $Gamma(1-a_i+alpha_i s)$（$i<l$）的极点与 $Gamma(b_j-beta_j s)$（$j<m$）的极点分开的实数 $c$ 构成开区间 $cal(I)$。对 $c in cal(I)$ 与 $z != 0$，
$ H_(p,q)^(m,l)[z] = frac(1, 2 pi) integral_(-infinity)^(infinity) Theta(c + i t) z^(c + i t) dif t $
称为 Fox $H$ 函数；$alpha_i=beta_j=1$ 时即 Meijer $G$ 函数。角衰减指标 $omega = sum_(i<l) alpha_i - sum_(i>=l) alpha_i + sum_(j<m) beta_j - sum_(j>=m) beta_j$ 决定其扇形定义域。]

核 $Theta$ 在带 $lr(\{ s | op("Re") s in cal(I) \})$ 上全纯；当 $abs(op("arg") z) < pi omega / 2$ 时，在 $cal(I)$ 的任一紧子区间上被积函数及其任意阶 $t$-矩都有竖直方向上一致的指数衰减。紧带内的一致 Stirling 估计给出绝对收敛，Cauchy 定理遂允许在 $cal(I)$ 内水平移动轮廓；取 $cal(I)$ 的一个构造性中点即得不依赖任何选取的函数。

#theorem[轮廓无关性与变换律][设 $cal(I)$ 非空且 $omega>0$。轮廓积分与 $c in cal(I)$ 的选取无关，且在 $z>0$ 上有倒数对偶
$ H_(p,q)^(m,l)[z | (a_i,alpha_i),(b_j,beta_j)] = H_(q,p)^(l,m)[z^(-1) | (1-b_j,beta_j),(1-a_i,alpha_i)] . $
以 $k>0$ 伸缩全部权重并把 $z$ 换成 $z^k$，函数值相差因子 $k$；乘以 $z^sigma$ 等价于把参数平移为 $(a_i + sigma alpha_i, alpha_i)$ 与 $(b_j + sigma beta_j, beta_j)$。在上排右端添 $(1,r)$、在下排分子块添 $(j/r,1)_(1<=j<=r)$，可作 Gauss 乘法阶数约化，此时极分隔带变为 $cal(I) inter (-infinity, 1/r)$。基本闭式为 $H_(0,1)^(1,0)[z | -;(b_0,1)] = z^(b_0) e^(-z)$，特别地 $G_(0,1)^(1,0)(x | 0) = e^(-x)$，而对 $0<c<a$ 有 $gamma(a,x) = G_(1,2)^(1,1)(x | 1; a, 0)$；若轮廓越过 $s=0$ 处的极点落到 $c<0$，积分给出上不完全 Gamma 函数的相反数。参数成共轭对时，函数在正半轴上取实值。]

这些化归的来源是 Gauss 乘法公式
$ product_(j=0)^(r-1) Gamma(z + j/r)^(-1) = (2 pi)^(-(r-1)/2) r^(r z - 1/2) Gamma(r z)^(-1) . $
在微分算子一侧，Euler 算子 $theta = z dif/(dif z)$ 的多项式算子按下降阶乘基 $tilde(P)(X) = sum_(k=0)^n a_k product_(j<k)(X-j)$ 展开时，等于 $sum_(k=0)^n a_k z^k dif^k f/(dif z^k)$；若 $tilde(P)$ 分解为 $a_"top" product_(i<n)(X-s_i)$，则该算子正是移位 Euler 算子链的复合。左侧 Riemann--Liouville 分数阶积分与导数在正伸缩 $c$ 下分别按 $c^(-beta)$ 与 $c^alpha$ 缩放。

#definition[Fox--Wright 级数][对参数对 $(a_i,alpha_i)$、$(b_j,beta_j)$，
$ {}_p Psi_q[(a_i,alpha_i);(b_j,beta_j) | z] = sum_(n=0)^(infinity) frac(product_i Gamma(a_i + alpha_i n), product_j Gamma(b_j + beta_j n)) frac(z^n, n!) . $
记收敛指标 $Delta = sum_j beta_j - sum_i alpha_i$，临界半径 $rho = product_i abs(alpha_i)^(-alpha_i) product_j abs(beta_j)^(beta_j)$。]

#theorem[收敛性与算子移位][若 $alpha_i,beta_j>0$，则 $Delta>-1$ 时 Fox--Wright 级数在 $bb(C)$ 上处处绝对收敛并给出整函数，实参数情形在 $bb(R)$ 上实解析且可逐项求导；$Delta=-1$ 时级数在 $abs(z)<rho$ 内绝对收敛并全纯，阈值 $Delta>=-1$ 是精确的。经典约化为 ${}_1 Psi_1[(1,1);(beta,alpha) | z] = E_(alpha,beta)(z)$ 与 ${}_0 Psi_1[-;(beta,alpha) | z] = W_(alpha,beta)(z)$。另一方面，若 $c != 0$ 且 $abs(op("arg") c) < pi omega / 2$，则 $z mapsto H_(p+1,q)^(m,0)[c z^(-alpha_p)]$ 在 $(0,infinity)$ 上光滑并可在轮廓积分号下逐阶求导，Euler 算子只把某个分子参数减少相应权重；取 $a_p=1$ 时，Riemann--Liouville 分数阶积分与任意阶导数同样只作参数移位。Fox--Wright 级数有平行结论：$t^w {}_p Psi_q[c t^sigma]$ 光滑，Euler 算子把参数移为 $(a_i+alpha_i,alpha_i)$、$(b_j+beta_j,beta_j)$，而 $t^(b_0-1) {}_(p+1) Psi_(q+1)[c t^(beta_0)]$ 的分数阶导数仍是同型级数。]
#proof[求导只把被积函数乘以 $s$ 的幂或 $z$ 的幂，而 $z^(-alpha_p s)$ 的伸缩吸收这些因子；分数阶算子在 Mellin 变换下化为 Gamma 因子，故亦只改变参数。]

广义不完全 Gamma 函数 $Gamma(a,x;phi) = frac(e^x, Gamma(phi)) integral_x^infinity t^(a+phi-2) e^(-t) dif t$（$x>0$）在 $phi=1$ 时回到 $e^x integral_x^infinity t^(a-1) e^(-t) dif t$。在 Gamma 商核上附加指数截断因子可得两类广义不完全 Fox $H$ 函数，其竖直轮廓积分分别给出 $integral_A^B e^(-lambda_1/z - lambda_2 z) dif z$ 的 Mellin--Barnes 表示，以及独立移位指数随机变量乘积的分布函数。

设 $nu>=0$，$J_nu$ 为第一类 Bessel 函数。Lommel 恒等式给出
$ (a^2-b^2) integral_0^R r J_nu(a r) J_nu(b r) dif r = R (a J_(nu+1)(a R) J_nu(b R) - b J_nu(a R) J_(nu+1)(b R)) , $
以及对角情形 $integral_0^a x J_nu(x)^2 dif x = frac(1,2)(a^2 (frac(dif, dif a) J_nu(a))^2 + (a^2-nu^2) J_nu(a)^2)$。

#definition[Fourier--Bessel 与 Dini--Bessel 模态][记 $j_(nu,k+1)$ 为 $J_nu$ 的第 $k+1$ 个正零点，$mu_(nu,k)$ 为其导数零点的第 $k$ 个非负者（$nu=0,k=0$ 时取 $mu_(0,0)=0$，对应常数模态）。归一化模态及其包络为
$ phi_(nu,k)(r) = frac(J_nu(j_(nu,k+1) r), sqrt(frac(1,2) J_(nu+1)(j_(nu,k+1))^2)), quad psi_(nu,k)(r) = sqrt(r) phi_(nu,k)(r), $
Dini--Bessel 模态以 $mu_(nu,k)$ 代替 $j_(nu,k+1)$ 并配以相应的范数常数。]

#theorem[模态展开][对每个实阶 $nu>=0$，$lr(\{ phi_(nu,k) \})_(k in bb(N))$ 是 $L^2((0,1), r dif r)$ 的 Hilbert 基，$lr(\{ psi_(nu,k) \})_(k in bb(N))$ 是 $L^2((0,1), dif r)$ 的 Hilbert 基，实标量与复标量皆然，并成立相应的 Parseval 恒等式；Dini--Bessel 族同样如此，但 $nu=0$ 时的常数模态不可缺少，略去它则正交补非零。半整数阶 $nu=1/2$ 给出正弦基 $psi_(1/2,k)(r) = sqrt(2) sin((k+1) pi r)$。]
#proof[完备性来自 Green 算子。核 $K_(nu,gamma)(r,s)$（$gamma=0$ 为 Dirichlet 情形，$gamma=nu^(-1)$ 为 Neumann 情形）在 $[0,1]^2$ 上连续且对称，诱导 $L^2((0,1), dif r)$ 上单射的紧自伴算子。由 $r=0$ 处的一阶奇异 Wronskian 恒等式与反向唯一性，其每个非零特征向量恰为 $c sqrt(r) J_nu(a r)$ 且特征值为正；结合正交性与紧自伴算子的谱定理即得张成性。]

作为 Rayleigh 商展开的推论，有 $sum_(k=0)^infinity frac(1, j_(nu,k+1)^2) = frac(1, 4 (nu+1))$；当 $nu>0$ 时，以 $j_(nu,k)^prime$ 记导数零点，则 $sum_(k=0)^infinity frac(1, (j_(nu,k)^prime)^2 ((j_(nu,k)^prime)^2 - nu^2)) = frac(1, 4 nu^2 (nu+1))$，取 $nu=1/2$ 得 Basel 和的缩放形式 $sum_(k=0)^infinity frac(1, ((k+1) pi)^2) = frac(1,6)$。
