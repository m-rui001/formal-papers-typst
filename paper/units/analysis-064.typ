== 指数型整函数、Herglotz 变换与 Fuchsian 群

设 $f$ 为整函数，圆周最大模记作 $M(r) = max_(abs(z) = r) abs(f(z))$。其增长阶与指数型分别为
$ rho(f) = op("limsup")_(r -> infinity) frac(log log M(r), log r), quad tau(f) = op("limsup")_(r -> infinity) frac(log M(r), r), $
其中对数内的量均以 $1$ 截断。有限指数型等价于存在 $C, a > 0$ 使 $abs(f(z)) <= C e^(a abs(z))$；有限型蕴含 $rho(f) <= 1$，而 $rho(f) < 1$ 蕴含 $tau(f) = 0$。指数型在平移、反射与乘以非零常数下不变，对加法次可加，求导不使型增大。$z mapsto e^(zeta z)$ 的型为 $abs(zeta)$，$e^(z^2)$ 的阶为 $2$ 而型为无穷，多项式的型为 $0$。$f$ 的 Borel–Laplace 变换是
$ cal(B) f(zeta) = sum_(k = 0)^infinity frac(f^((k))(0), zeta^(k + 1)). $

#theorem[Cauchy–Borel 反演与 Whittaker 公式][设 $f$ 为整函数。当 $abs(zeta) > tau(f)$ 时上述级数绝对收敛且在闭圆盘外一致收敛，故 $cal(B) f$ 在该区域上全纯；对任意 $r > tau(f)$ 与 $z in bb(C)$，
$ f(z) = frac(1, 2 pi i) integral.cont_(abs(zeta) = r) e^(zeta z) cal(B) f(zeta) dif zeta. $
此外对任意中心 $z_0$ 有 $ tau(f) = op("limsup")_(n -> infinity) abs(f^((n))(z_0))^(1/n). $]

#definition[外 Herglotz 变换][设 $f$ 在单位圆上可积，记 $c_k(f)$ 为其第 $k$ 个 Fourier 系数。对 $abs(z) > 1$ 令
$ cal(H) f(z) = frac(1, 2 pi) integral_0^(2 pi) f(e^(i theta)) frac(z + e^(i theta), z - e^(i theta)) dif theta. $]

#theorem[Privalov 正则性与实部恢复][设 $f$ 为单位圆上 Hölder 指数为 $alpha in (0, 1)$ 的函数。则 $cal(H) f$ 在 $abs(z) > 1$ 上全纯，并有 Laurent 展开
$ cal(H) f(z) = c_0(f) + 2 sum_(k = 1)^infinity c_(-k)(f) z^(-k). $
它连同其边界积分值连续延拓到 $abs(z) >= 1$，延拓在圆周上仍为 $alpha$-Hölder 的，非切向逼近与上确界均受仅依赖于 $alpha$ 的常数控制；若 $f$ 取实值，则延拓在圆周上的实部恰为 $f$。]

#proof[全纯性由对参数求导得到，展开式由核的级数展开逐项积分得到；边界估计来自对奇异核的 Privalov 分解，实部恢复则因为核的实部正是 Poisson 核。]

切向求导与 $cal(H)$ 交换，各阶复导数连续延拓到闭圆盘外并满足一致的 $C^(kappa, alpha)$ 型估计；经 $z mapsto 1/z$ 可得单位圆盘内的对应变换及其边界正则性。单边 Dirichlet 核的 $L^1$ 范数为 $O(log (M + 2))$，由此得到 Laurent 多项式边界值的对数上界。

称复多项式 $P$ 为复 Hurwitz 稳定的，若 $P != 0$ 且其一切根的实部为负；实多项式与实矩阵的相应概念要求一切复根或特征值的实部为负，稳定的首一系数数组成开集。将 $P(i X)$ 唯一地写成 $F(X) - i G(X)$，其中 $F, G$ 为实多项式，并反复作 Euclid 约化 $(F, G) mapsto (G, -R)$，$R$ 为 $F$ 除以 $G$ 的余式。

#theorem[Frank 约化与 Routh–Hurwitz 判据][首一复多项式 $P$ 复 Hurwitz 稳定，当且仅当上述约化中出现的全部对角主元为正；不借助除法的行列式递推给出同样的主元。若 $p$ 为 $n$ 次首一实多项式，则 $p$ 稳定当且仅当其 Hurwitz 行列式 $Delta_1, dots, Delta_n$ 全为正。]

#proof[依据是 Hermite–Biehler 交错定理：稳定性等价于 $F$ 与 $G$ 的实根交错，也等价于 Wronskian 在实轴上严格为正；每步约化保持交错性并使次数降一，主元的正性逐次累积即为稳定性。实系数情形下主元与 Hurwitz 行列式满足降阶恒等式，由此得到后一断言。]

由此可得二、三、四次多项式的显式系数判据，实系数特例回到经典的 Routh–Hurwitz 条件。对复矩阵 $M$，稳定性等价于其特征多项式稳定，于是齐次方程 $x'(t) = M x(t)$ 的解指数衰减，仿射方程 $x'(t) = M x(t) + u$ 的解指数收敛到唯一的平衡点。

最后考虑上半平面 $cal(H)$ 上的 Fuchsian 群。其双全纯自同构恰为 $"PSL"(2, bb(R))$ 的 Möbius 作用；$bb(C)$ 上无不动点的单射全纯自映射是平移，故自由作用的两个双全纯自同构必交换。Schwarz–Pick 原理给出双曲距离、导数与双曲面积的不增性。映射 $z mapsto exp(-2 pi i log z / log a)$ 把扇形覆盖到圆环；若全纯自映射把伸缩 $z mapsto e^(pi / M) z$ 共轭为 $g$，则 $g$ 的平移长度不超过 $pi / M$，若这对一切 $M$ 成立，则 $g$ 的提升满足 $abs(op("tr") A) <= 2$。由 $mat(delim: "(", 1, 2; 0, 1)$ 与 $mat(delim: "(", 1, 0; 2, 1)$ 的射影像生成的 Sanov 子群自由生成秩二自由群，无挠、离散且余有限；更一般地，离散无挠子群中任意两个不交换元素自由生成秩二自由子群。

称子群 $Gamma$ 为初等的，若它在 $cal(H)$ 或理想边界上有有限轨道。离散群为初等的当且仅当它有有限指数的循环子群，无挠时即循环群本身。非初等子群恰含两个理想不动点集不相交的双曲元素，余有限 Fuchsian 群皆非初等。记 $cal(L)(Gamma)$ 为双曲元素平移长度所成的长度谱；平移长度由 $abs(op("tr") A) = 2 cosh(ell / 2)$ 决定，故 $e^(ell / 2)$ 在射影迹域上整。非初等子群的长度谱生成的加法子群在 $bb(R)$ 中稠密，因而长度谱不可能含于任何循环加法子群，初等双曲循环群给出反例。

#theorem[Mess 刚性定理][设 $Gamma$ 为非初等、凸紧且极限集为第二类的 Fuchsian 群，这里凸紧是指存在非空闭的测地凸不变集，其上的作用余紧。则保持 $Gamma$ 的双曲轴集合的子群 $"autAxes"(Gamma)$ 离散，且 $Gamma$ 在其中指数有限；任何两个轴集合相同的此类群彼此可公度。]

#proof[边界测地线局部有限且两两超平行，其公垂线足给出保轴群的离散轨道；再由凸紧性提供的紧集覆盖得到有限指数，最后由轴集合的相同推出两个群互相包含有限指数子群。]
