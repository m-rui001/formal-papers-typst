== Sobolev 空间与 Hardy 型不等式

设权函数 $sigma : bb(R) -> bb(R)$ 在 $[0,1]$ 上连续、在 $(0,1]$ 上正且连续可微，并满足 $sigma(0) = 0$。其退化指数定义为 $ K_sigma = sup_(x in (0,1]) x abs(sigma'(x)) / sigma(x) $。

#definition[退化扩散权][称 $sigma$ 为 $(0,1)$ 上的退化权，若 $K_sigma < 2$。其中 $0 < K_sigma < 1$ 的情形称为弱退化，$1 <= K_sigma < 2$ 的情形称为强退化。]

#theorem[退化权的 Hardy 型可积性][若 $sigma$ 弱退化，则对一切 $x in [0,1]$ 有 $sigma(1) x^(K_sigma) <= sigma(x)$，因而 $1/sigma$ 在 $(0,1)$ 上可积。对任意退化权，$x/sigma(x)$ 在 $(0,1)$ 上可积，并且存在 $C > 0$ 与 $beta > 0$，使 $x integral_x^1 1/sigma(t) dif t <= C x^beta$ 对一切 $x in (0,1]$ 成立。]

#proof[由 $x abs(sigma'(x)) <= K_sigma sigma(x)$ 积分可得 $x |-> x^(K_sigma)/sigma(x)$ 的单调性与幂次下界；强退化时改用线性上界 $sigma(x) <= M x$。可积性则由与幂函数的比较得到。]

幂权 $sigma(x) = c x^alpha$（$c>0$）的退化指数恰为 $alpha$，故 $0<alpha<1$ 时弱退化、$1<=alpha<2$ 时强退化；$alpha=1$ 时 $1/sigma$ 不可积，说明弱退化中的条件不可放宽。对加权二阶空间 $H^2_sigma(0,1)$ 中的函数，一阶导数在 $(0,1]$ 上有局部绝对连续的连续代表元，右端点迹连续，且 $lim_(x -> 0^+) x (u'(x))^2 = 0$。

设 $a<b$，$f$ 在 $[a,b]$ 上绝对连续且导数平方可积。

#theorem[Dirichlet–Wirtinger 不等式][若 $f(a)=f(b)=0$，则
$ integral_a^b f(t)^2 dif t <= ((b-a)/pi)^2 integral_a^b f'(t)^2 dif t $
且常数最优，基模 $t |-> sin(pi (t-a)/(b-a))$ 使等号成立。]

若仅设 $abs(f(a)) <= M$、$abs(f(b)) <= M$，则有带端点项的修正 Poincaré 不等式，常数函数 $f equiv M$ 取等；完全去掉端点条件时，任何常数都不能控制 $integral f^2$。

半直线 $Omega = (0,infinity)$ 上，$H^1(Omega)$ 的元素有 $[0,infinity)$ 上的连续代表元，满足 $abs(u(b)-u(a)) <= sqrt(abs(b-a)) norm(nabla u)$，并在 $+infinity$ 处趋于零；逐点乘法使它成为 Banach 代数，且 $norm(u v) <= 2 norm(u) norm(v)$。对 $H^2(Omega)$ 中的函数成立分部积分与对称 Green 恒等式；算子 $I + dif/(dif t)$ 在 $H^1_0([0,infinity))$ 上是极大单调且满射的。

设 $E$ 为 $n$ 维实内积空间，$Omega subset E$ 为开集。

#definition[分数阶 Gagliardo–Sobolev 空间][对 $1<=p<infinity$ 与 $0<s<1$，$W^{s,p}(Omega)$ 是 $L^p(Omega)$ 中使
$ integral_Omega integral_Omega abs(u(x)-u(y))^p / norm(x-y)^(n+p s) dif x dif y < infinity $
的函数所成的空间，其范数由 $L^p$ 范数与该能量的 $1/p$ 次幂给出。$W_0^{s,p}(Omega)$ 由 $W^{s,p}(E)$ 中在 $Omega$ 外几乎处处为零的函数组成。]

#theorem[分数阶嵌入与紧性][若 $1<=p<infinity$、$0<s<1$，则 $W^{1,p}(E)$ 连续嵌入 $W^{s,p}(E)$，$W_0^{1,p}(Omega)$ 连续嵌入 $W_0^{s,p}(Omega)$。在有界 Lipschitz 区域上，当 $2s<n$ 时 $W^{s,2}(Omega)$ 连续嵌入 $L^(2n/(n-2s))(Omega)$，且对一切 $q < 2n/(n-2s)$ 该嵌入是紧的；在有界区域上，$W_0^{s,p}(Omega)$ 满足分数阶 Poincaré 不等式，并具有 Rellich–Kondrachov 紧性。]

#proof[把增量 $u(x+h)-u(x)$ 分解为经过半径为 $norm(h)$ 的球的平均，由 Gagliardo 能量得到 $integral abs(u(x+h)-u(x))^p dif x <= C norm(h)^(p s) lr([ u ])^p$。临界嵌入与紧性再由这一平移模估计、零延拓与对角抽取子列得到。]

向量场方面，设 $Omega subset bb(R)^d$ 为开集。$H("div"; Omega)$ 由满足如下条件的对 $(u,g) in L^2(Omega;bb(R)^d) times L^2(Omega)$ 组成：对一切 $phi in C_c^infinity(Omega)$ 有 $integral_Omega lr(chevron.l u, nabla phi chevron.r) dif x = - integral_Omega g phi dif x$；范数 $norm(u)^2+norm(g)^2$ 使之成为 Hilbert 空间。闭子空间 $H_0("div"; Omega)$ 由与一切 $v in W^{1,2}(Omega)$ 满足 $integral_Omega lr(chevron.l u, nabla v chevron.r) dif x + integral_Omega g v dif x = 0$ 的元素组成。在有界 Lipschitz 区域上成立带法向迹的 Sobolev Green 公式。弱散度几乎处处唯一，且当 $d>=1$、$Omega$ 非空有界时 $H_0("div"; Omega)$ 是 $H("div"; Omega)$ 的真子空间。

#theorem[$L^2$ 几何刚性][设 $n>=2$，$U subset bb(R)^n$ 为非空连通有界开 Lipschitz 区域。则存在 $C>0$，使对一切 $v in W^{1,2}(U;bb(R)^n)$ 存在 $R in "SO"(n)$ 满足
$ integral_U norm(nabla v(x) - R)^2 dif x <= C integral_U "dist"(nabla v(x), "SO"(n))^2 dif x $
常数 $C$ 对 $U$ 的平移与正相似变换不变；对有界开凸区域结论同样成立。]

#proof[先对仿射映射验证，再由连通区域上的刚性估计与尺度不变的覆盖论证过渡到一般 $W^{1,2}$ 映射。连通性不可去：两个不交球组成的不连通区域上不存在这样的常数。]

其余方向可概括如下。全空间 $H^1(E)$ 的 Fourier–Plancherel 理论给出 $integral norm(xi)^2 abs(hat(u)(xi))^2 dif xi = norm(nabla u)^2$ 及相应的 Parseval 恒等式；齐次二阶空间 $dot(H)^2(E)$ 在 $n>=5$ 时有临界 Sobolev 嵌入与带权 Rellich 不等式；在格点 $bb(Z)^3$ 上有离散的 Sobolev 与 Gagliardo–Nirenberg 不等式；De Giorgi 周长具有可数次可加性，并存在开稠密的球的可数并，其测度与周长有限而边界的测度无限；Helly–Aubin–Lions 型的 $L^2$ 紧性由紧算子的有限秩投影逼近与对角抽取得到；加权 Hardy 不等式则可由边界的 Hausdorff 含量判据推出。
