== 积分的换元、极限与不等式

设 $E$ 与 $F$ 为有限维实内积空间，$T : E -> F$ 为线性映射，$T^*$ 为其伴随。

#definition[法向 Gram 算子与法向 Jacobi 行列式][法向 Gram 算子指 $G_T := T T^*$，它是对称算子，二次型为 $norm(T^* y)^2$。法向 Jacobi 行列式定义为 $J_T := sqrt(op("det") G_T)$。$G_T$ 的核与 $T^*$ 的核相同，值域与 $T$ 的值域相同，因而 $J_T > 0$ 当且仅当 $T$ 为满射。在标准正交基下 $G_T$ 的矩阵为 $M M^"t"$，其中 $M$ 是 $T$ 的矩阵。]

#theorem[线性余面积公式][设 $T$ 为满射，$k$ 为其核的维数。对任意关于体积可积的函数 $f : E -> bb(R)$，有
$ integral_E f(x) dif x = J_T^(-1) integral_F (integral_(T^(-1)(y)) f dif cal(H)^k) dif y, $
其中纤维上的积分取 $k$ 维 Hausdorff 测度。]

#proof[把 $T$ 限制在核的正交补上，得到它与 $F$ 的线性同构；体积在该同构下的伸缩因子恰为 $J_T^(-1)$。沿核的方向作直和分解并应用 Fubini 定理即得结论；非负可测函数与有限体积集合的情形由单调逼近与截断得到。]

关于极限与积分的交换，最灵活的工具是夹逼型的 Fatou 引理。

#theorem[Pratt 夹逼收敛定理][设 $(X, mu)$ 为测度空间，$a_n, b_n$ 可积，$f_n$ 几乎处处强可测，且几乎处处有 $a_n <= f_n <= b_n$。若 $a_n -> a$、$b_n -> b$、$f_n -> f$ 几乎处处，且 $integral a_n dif mu -> integral a dif mu$、$integral b_n dif mu -> integral b dif mu$，则 $f$ 可积，并且 $integral norm(f_n - f) dif mu -> 0$。]

#proof[对非负差 $f_n - a_n$ 与 $b_n - f_n$ 分别应用 Fatou 引理，得到积分的上下界；两式相减即给出 $L^1$ 范数的收敛。]

负指数使积分不等式反向。

#theorem[负幂的 Minkowski 积分不等式][设 $(X, mu)$ 与 $(Y, nu)$ 为 $s$-有限测度空间，$p < 0$，$f : X times Y -> bb(R)_>=0$ 联合可测。则
$ integral_Y (integral_X f(x, y)^p dif mu)^(1/p) dif nu <= (integral_X (integral_Y f(x, y) dif nu)^p dif mu)^(1/p). $]

同样的方法给出反向 Hölder 不等式（指数 $alpha < 1$，$alpha != 0$，$1/alpha + 1/beta = 1$）及其在乘积测度上的迭代形式，以及幺模群上的反向 Young 卷积不等式。另一类不等式比较积分幂平均：若 $0 < m <= f <= M$ 几乎处处，则幂平均作为指数的函数单调，严格单调当且仅当 $f$ 不几乎处处为常数。区间积分的重排不等式断言，超水平集为区间的函数在等长区间中使积分最大。

球面上的积分可由余维一的切片化为一维积分。

#theorem[球面切片公式][对单位球面 $S^(n+1)$ 上关于球面测度 $sigma$ 可积的函数 $g$，有
$ integral_(S^(n+1)) g dif sigma = integral_(-pi/2)^(pi/2) (cos s)^n (integral_(S^n) g(eta, s) dif sigma) dif s, $
其中 $g(eta, s)$ 是赤道方向 $eta in S^n$ 与纬度 $s$ 拼成的点 $((cos s) eta, sin s)$ 上的取值。]

#proof[将 $bb(R)^(n+2)$ 分解为 $bb(R)^(n+1) times bb(R)$，以纬度与赤道方向参数化单位球面，角度变量的 Jacobi 因子为 $(cos s)^n$，再对乘积测度应用 Fubini 定理。]

该公式给出球面面积的递推与余弦幂的 Wallis 递推；复球面上的单项式积分有精确的 Beta 型公式，$S^3$ 上的 Wick 矩由配对数组计数。临界次数的齐次函数在球面上对线性伸缩与坐标置换不变。Euler 球坐标则给出 $bb(R)^d$ 上积分的换元公式。

#theorem[Riesz–Markov–Kakutani 表示定理][设 $X$ 为局部紧 Hausdorff 空间。$C_0(X, bb(R))$ 上的每个连续线性泛函 $phi$ 唯一地由一个正则符号 Borel 测度 $mu$ 表示，即 $phi(f) = integral_X f dif mu$，且 $mu$ 的全变差等于 $norm(phi)$。对复值函数与复测度同样成立。]

其余专题沿同一思路展开：弱可测函数在 Dunford 可积与几乎处处可分值时与 Bochner 积分相容；无原子测度上有限维向量值函数的积分之集是凸的；算子值函数对 $C^1$ 路径的 Riemann–Stieltjes 积分化为 Bochner 积分；正规积分子的上图对应可测，从而积分函数联合可测。周期化与 Fejér 平均、参数积分的高阶求导、移动边界的 Leibniz 法则以及正则化对数能量的正性与凸性，则分别给出周期问题、微分与积分交换以及位势论中的相应结论。
