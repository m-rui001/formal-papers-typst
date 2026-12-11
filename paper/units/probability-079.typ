== 高斯卷积、热半群与高斯比较不等式

设 $phi : bb(R) -> bb(R)$ 为连续函数。若存在 $c > 0$ 与 $q >= 0$，使 $abs(phi(x)) <= c (1 + abs(x)^q)$ 对一切 $x in bb(R)$ 成立，则称 $phi$ 具有多项式增长。常数函数、单项式与有界函数均具有多项式增长，该性质对逐点加法、数乘、取负及与仿射映射的复合封闭；指数函数则不然。多项式增长保证 $phi$ 沿任意仿射平移对标准高斯测度可积，这是一切积分表达式的前提。

#definition[高斯卷积][
设 $Z$ 服从标准正态分布，$gamma$ 为 $bb(R)$ 上的标准高斯测度。对具有多项式增长的连续函数 $phi$，定义其高斯卷积（即概率论意义下的热半群）为
$ u(m, P) = bb(E)[phi(m + sqrt(P) Z)] = integral phi(m + sqrt(P) z) dif gamma(z). $
]

#theorem[热半群与热方程][
设 $phi$ 连续且具有多项式增长。则 $u$ 在 $bb(R) times (0, infinity)$ 上连续，关于 $m$ 二阶可微，并对 $P > 0$ 满足
$ partial_P u(m, P) = (1/2) partial_(m m) u(m, P), quad partial_m u(m, P) = P^(-1/2) bb(E)[Z phi(m + sqrt(P) Z)]. $
对 $0 <= eta <= P$，先以方差 $P - eta$ 卷积再以方差 $eta$ 卷积，与直接以方差 $P$ 卷积所得相同。当 $P -> 0$ 时，$u(dot, P)$ 在任意紧集上一致收敛到 $phi$。
]
#proof[在高斯测度下对 $z$ 分部积分，并利用标准正态分布的特征函数与各阶矩的显式表达式，即可得到两个导数公式与半群性质；一致收敛由多项式增长给出的局部一致控制推出。]

这一半群的多项式部分是 Rosenbloom–Widder 热多项式
$ h_n(m, P) = sum_(k=0)^(floor(n/2)) binom(n, 2k) (2k-1)!! m^(n-2k) P^k = bb(E)[(m + sqrt(P) Z)^n]. $
它们满足 $h_0 = 1$、$h_3 = m^3 + 3 m P$、$h_4 = m^4 + 6 m^2 P + 3 P^2$，并构成热方程的阶梯：$partial_m h_(n+1) = (n+1) h_n$，且 $partial_P h_n = (1/2) partial_(m m) h_n$ 在整个 $bb(R)^2$ 上成立。任一多项式的高斯卷积恰为相应系数下的热多项式线性组合，而族 $lr(\{ h_n \})$ 线性无关；阻尼余弦模态 $exp(-a^2 P / 2) cos(a m)$（$a != 0$）是热方程的解，却不在任何有限个热多项式的线性张成之内。

#theorem[高斯光滑与 Stein 公式][
设 $E$ 为 $d$ 维实内积空间，$gamma_E$ 为其标准高斯测度，$f : E -> bb(R)$ 为多项式增长的 Lebesgue 可测函数。对 $sigma > 0$ 令
$ f_sigma(x) = integral_E f(x + sigma z) dif gamma_E(z). $
则 $f_sigma$ 属于 $C^2$ 类，且
$ nabla f_sigma(x) = sigma^(-1) integral_E f(x + sigma z) z dif gamma_E(z), quad Delta f_sigma(x) = sigma^(-2) integral_E f(x + sigma z) (norm(z)^2 - d) dif gamma_E(z). $
Hessian 算子有同型的公式，其核为二阶 Stein 算子 $S_2(z) v = chevron.l z, v chevron.r z - v$。以对称差分 $f(x + sigma z) + f(x - sigma z) - 2 f(x)$ 替换 $f(x + sigma z)$ 得到对偶变量形式，它在仿射函数上逐点为零。
]
#proof[在高斯测度下分部积分，把导数从 $f$ 转移到高斯密度上；$S_2$ 的期望为零与 $norm(z)^2 - d$ 的期望为零给出二阶公式，对偶变量形式则由 $z$ 与 $-z$ 的对称性得到。]

#theorem[Anderson 不等式][
设 $mu$ 为有限维实内积空间 $E$ 上的中心化高斯测度，$K subset E$ 为可测、凸且关于原点对称的集合。则对任意 $y in E$ 有 $mu(y + K) <= mu(K)$。更一般地，对任意可测、偶且拟凹的函数 $f : E -> lr([0, infinity])$ 有
$ integral_E f(x + y) dif mu(x) <= integral_E f(x) dif mu(x). $
]
#proof[标准高斯测度满足权为 $1/2$ 的 Prékopa–Leindler 不等式，线性像与取负不变的测度保持该性质；对示性函数与拟凹函数作层蛋糕表示即得所需结论。]

#theorem[Slepian 与 Gordon 比较不等式][
设 $X = (X_i)$ 与 $Y = (Y_i)$ 为有限指标集上的中心化联合高斯随机向量，协方差矩阵可以奇异，且对一切 $i$ 有 $bb(E)[X_i^2] = bb(E)[Y_i^2]$，对一切 $i != j$ 有 $bb(E)[X_i X_j] <= bb(E)[Y_i Y_j]$。则对任意阈值向量 $t$ 有
$ bb(P)(forall i, X_i <= t_i) <= bb(P)(forall i, Y_i <= t_i), $
上正象限的形式由取负得到。从而 $sup_i Y_i$ 在一阶随机序下被 $sup_i X_i$ 支配，$bb(E)[sup_i Y_i] <= bb(E)[sup_i X_i]$，并且对任意 $c >= 0$ 与单调不减函数 $psi$ 有相应的比较 $bb(E)[exp(c sup_i psi(Y_i))] <= bb(E)[exp(c sup_i psi(X_i))]$。
]
#proof[以三角插值沿协方差矩阵的线段比较两个高斯测度，插值导数由高斯分部积分给出，其符号由协方差序与各坐标函数的单调性决定；正交象限情形与极大值分布的情形由同一插值取极限得到。]

同一插值方法还给出对称矩形的 Šidák–Khatri 不等式，即联合概率不小于各坐标一维概率之积。以光滑化的极小极大事件示性函数代替正交象限，得 Gordon 的极小极大比较：双线性核 $chevron.l y, G x chevron.r + psi(x, y)$ 的极小极大值与可分离辅助核的相应值在尾概率与期望两种形式下可比；在紧凸集上该辅助问题与原问题由极小极大定理等同，从而得到凸高斯极小极大定理，而非凸情形在 $1 times 1$ 时已有反例。

#theorem[高斯相关不等式][
设 $mu$ 为有限维实内积空间 $E$ 上的中心化高斯测度，协方差可以退化，$K$ 与 $L$ 为可测、凸且关于原点对称的集合。则
$ mu(K) mu(L) <= mu(K inter L). $
对任意有限族 $lr(\{ K_i \})$ 同样有 $product_(i in s) mu(K_i) <= mu(inter.big_(i in s) K_i)$。
]
#proof[先对坐标矩形证明：按块分解协方差矩阵并沿一维参数插值，插值导数化为非负象限上有限测度的 Laplace 变换之差，由多变量 Laplace 变换的唯一性及半正定矩阵行列式的正性知其非负；再由有限维空间上的逼近把矩形情形推到一般对称凸集。]

Tehranchi 的加强形式断言 $mu(K) mu(L) <= mu(K + L) mu(K inter L)$，它在零维与一维无条件成立，并因 $mu(K + L) <= 1$ 而推出上述不等式，一般维数仍未解决。围绕正则单纯形相关矩阵（对角元为 $1$、非对角元为 $-1/(n-1)$，$n >= 2$ 时奇异）还有一组球冠覆盖与球面随机序猜想：球冠覆盖猜想与单纯形球面序猜想等价，并蕴含单侧高斯极大值猜想；在 $n = 2$ 与 $n = 3$ 时它们连同刚性形式均已无条件成立，非正则三角形则给出分布函数与均值的严格分离。
