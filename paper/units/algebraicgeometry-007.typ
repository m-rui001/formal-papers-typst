== Bridgeland 稳定性条件与五次 Calabi–Yau 流形的镜像对称

中心荷取值于复平面，而半稳定相位须从圆周提升到实轴，因此保持定向的实线性自同构对稳定性条件的作用经过 $"GL"^+(2, bb(R))$ 的泛覆盖群。设 $g = (T_g, psi_g)$，其中 $T_g$ 是 $bb(C)$ 的实线性自同构，$psi_g : bb(R) -> bb(R)$ 严格递增且满足 $psi_g(phi + 1) = psi_g(phi) + 1$。旋转的提升把 $z$ 变为 $c e^(pi theta upright(i)) z$ 并把相位平移 $theta$；中心覆盖变换在相位上平移 $2k$；$B$ 场剪切提升保持全部整数相位不变。

#definition[覆盖群对切片与预稳定性条件的作用][对切片 $P$ 与相位 $phi$，令 $(g dot P)_phi = P_(psi_(g^(-1))(phi))$；对预稳定性条件 $sigma = (Z, P)$，令 $g dot sigma = (T_g compose Z, g dot P)$。右作用定义为 $sigma dot g = g^(-1) dot sigma$。]

每个元素给出圆周上一个保定向的一阶提升，由此得到泛覆盖群到提升群的同态，其核恰为正数倍伸缩。Poincaré 平移数 $tau(g)$ 是该群上的齐次拟同态，缺陷不超过 $1$：它在旋转上等于 $theta$，在中心覆盖变换上等于 $2k$，在剪切上等于 $0$，而两个共轭的剪切之积已使其偏离同态。

#theorem[最大 Harder–Narasimhan 相位的渐近增长][对切片 $P$ 与非零对象 $E$，沿左作用有 $lim_(n -> infinity) phi_("max")(g^n dot P, E) / n = tau(g)$，沿右作用则有 $lim_(n -> infinity) phi_("max")(sigma dot g^n, E) / n = -tau(g)$。]

#proof[把最大相位写成提升作用下的上确界，再用平移数的齐次性与 $n$ 步迭代的有界误差。]

GIT 半稳定性的线性代数基础是：$s$ 阶复合矩阵与 Plücker 向量满足 Cauchy–Binet 公式；有限有理点集的有理凸包中有到原点的唯一最近点，原点不在其中时可取整系数分离泛函；任意两个旗存在公共的适配基。配合赋值环上的 Cartan 分解，即得块状一般线性群的多项式表示的 Hilbert–Mumford 判别准则。局部形变理论中则用到形式幂级数环对 $t^(n+1)$ 的商所构成的 Artin 塔，以及正则序列的 Koszul 关系。

镜像对称一侧从单变量形式幂级数上的 Euler 对数导数 $theta(f) = X f'$ 开始。设 $a_n = frac((5n)!, (n!)^5)$，则 $a_n (n!)^5 = (5n)!$，并满足整数递推 $(n+1)^4 a_(n+1) = 5(5n+1)(5n+2)(5n+3)(5n+4) a_n$。基本全纯周期为 $phi.alt_0(X) = sum_(n >= 0) a_n X^n$，其常数项为 $1$。记 $Q(T) = 5(5T+1)(5T+2)(5T+3)(5T+4)$，四阶 Picard–Fuchs 算子为 $cal(L) = theta^4 - X Q(theta)$，它零化 $phi.alt_0$。

#theorem[全纯 Picard–Fuchs 解空间的一维性][设 $A$ 为交换 $bb(Q)$-代数。则 $cal(L) f = 0$ 当且仅当 $f = f(0) phi.alt_0$。]

#proof[比较 $X^n$ 的系数，得到由常数项唯一确定各系数的递推。]

对数周期的正则化尾部为 $g_1(X) = sum_(n >= 1) b_n X^n$，其中 $b_n = 5 a_n sum_(k = n+1)^(5n) 1/k$，它满足非齐次方程 $cal(L)(g_1) = -4 theta^3(phi.alt_0) + X Q'(theta)(phi.alt_0)$。令 $q(X) = X op("exp")(g_1 / phi.alt_0)$，则 $theta(q) = (1 + theta(g_1 / phi.alt_0)) q$，且 $q(X) = X + 770 X^2 + 1014275 X^3 + dots.h$。

B 模型 Yukawa 耦合为 $Y_B = 5 / ((1 - 3125 X) phi.alt_0^2 (1 + theta(g_1 / phi.alt_0))^3)$。代入 $q$ 的反演 $X = q - 770 q^2 + dots.h$ 并除以 $d^3$，得到五次三维流形的亏格零 Gromov–Witten 不变量 $N_d$；再作 Möbius 反演 $n_d = sum_(k divides d) frac(mu(k), k^3) N_(d/k)$，得到整数的曲线计数。

#theorem[五次三维流形上的直线与二次曲线][一般五次三维流形上直线的数目为 $n_1 = 2875$，二次曲线的数目为 $n_2 = 609250$。]

#proof[由镜像 Yukawa 耦合的前几项系数作 Möbius 反演。]

严格 Calabi–Yau 三维流形的 Hodge 菱形只依赖 $h^(1,1)$ 与 $h^(2,1)$，并满足共轭对称、Serre 对偶以及交换两个参数的镜像旋转；五次三维流形取参数 $(1, 101)$，其镜像取 $(101, 1)$。Wall 的交叉形式要求三线性形式全对称、$2 divides C(x,x,y) - C(x,y,y)$ 且 $12 divides 2 C(x,x,x) + c_2(x)$，于是除子类 $x$ 的有理数 $frac(2 C(x,x,x) + c_2(x), 12)$ 恰为整数；五次三维流形对应 $C(x,y,z) = 5 x y z$ 与 $c_2(x) = 50 x$。

凸几何方面，对实内积空间中的子集定义 Batyrev 单侧下极集 $P^circle = lr(\{ y | forall x in P, -1 <= lr(chevron.l x, y chevron.r) \})$。晶格多胞体 $P$ 称为自反的，若 $0$ 位于其内部且 $P^circle$ 仍是晶格多胞体。

#proposition[自反多胞体的对偶][自反多胞体的极集仍自反，且 $(P^circle)^circle = P$；其内部恰含一个晶格点，即原点。超立方体与交叉多胞体互为极集，射影 Fermat 单纯形与镜像单纯形亦然。]

#proof[前两条由 Hilbert 双极定理与闭凸集上的对合性得到；具体多胞体的极集计算归结为对顶点的检验。]

单值化方面，$op("sp")(4)$ 中的幂零元只有四类：零、秩 $1$ 与秩 $2$ 的平方零元，以及极大幺幂单值对数。后者的 Green–Griffiths–Kerr 标准形 $N(a,b,e,f)$ 给出以权重 $3$ 为中心的单值权重滤过，而保持该滤过的整系数辛矩阵唯一分解为分级符号矩阵与 $op("exp")(N(p,q,r,s))$ 之积。局部模型上，仿射 Fermat 五次超曲面 $1 + sum_(j=0)^3 Y_j^5 = 0$ 在 $5$ 为单位时是相对维数 $3$ 的光滑态射。
