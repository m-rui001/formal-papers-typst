== 阿代尔上的 Fourier 分析与特殊代数整数

设 $K$ 为数域，$cal(O)_K$ 为其整数环，$bb(A)_K$ 为其阿代尔环，后者同胚于无穷部分与有限部分之积 $K_infinity times bb(A)^f_K$。在每个有限位 $v$ 处取使 $cal(O)_v$ 测度为 $1$ 的加法 Haar 测度；在有限阿代尔上取使整阿代尔 $product_v cal(O)_v$ 测度为 $1$ 的测度并乘以 $abs(D_K)^(-1/2)$；在无穷部分取 $2^(r_2)$ 倍混合空间上的 Lebesgue 测度。三者合成整体加法 Tamagawa 测度 $mu_K$，使阿代尔模 $K$ 的基本域测度恰为 $1$。

#definition[标准特征与整体 Fourier 变换][设 $psi_K$ 是由 $bb(Q)$ 的标准加法特征经整体迹 $bb(A)_K -> bb(A)_bb(Q)$ 诱导的加法特征。对 $f : bb(A)_K -> bb(C)$ 定义 $ hat(f)(x) = integral f(y) psi_K(x y) dif mu_K(y) $。]

对按位可分解的函数，积分依无穷部分与有限部分分解，并带有常数 $2^(r_2) abs(D_K)^(-1/2)$；以伊代尔 $g$ 作乘法平移时，积分被 $norm(g)_K$ 除。有限阿代尔上的局部常值紧支函数是理想陪集示性函数的有限线性组合，其 Fourier 变换有显式闭式。整体 Schwartz–Bruhat 空间 $cal(S)(bb(A)_K)$ 是形如 $a |-> f_infinity(a_infinity) f_f(a_f)$ 的纯张量的复线性张成，其中 $f_infinity$ 为无穷混合空间上的 Schwartz 函数，$f_f$ 为有限阿代尔上的局部常值紧支函数；Fourier 变换保持它，并满足反演公式 $hat(hat(f))(x) = f(-x)$。

#theorem[阿代尔 Riemann–Roch][对 $f in cal(S)(bb(A)_K)$ 与伊代尔类 $c in C_K$，取 $c$ 的代表 $g$，令 $Phi_K(f)(c) = sum_(xi in K^times) f(xi g)$，则
$ Phi_K(f)(c) = norm(c)_K^(-1) Phi_K(hat(f))(c^(-1)) + norm(c)_K^(-1) hat(f)(0) - f(0) $。
若 $f(0) = hat(f)(0) = 0$，边界项消失；令 $g$ 遍历单位伊代尔并对 $K$ 求和，即得整体 Poisson 求和公式。]

#proof[对 $f$ 作 Fourier 变换后，利用乘法平移的换元公式把对 $K^times$ 的求和换成对偶的求和；$xi = 0$ 的一项给出两个边界项，其余各项按类的逆配对。]

#corollary[theta 函数的衰减][当 $norm(c)_K -> infinity$ 时，$Phi_K(f)(c)$ 被 $norm(c)_K^(-N)$ 控制，对任意 $N$ 成立；当 $norm(c)_K -> 0$ 时，$Phi_K(f)(c) - norm(c)_K^(-1) hat(f)(0) + f(0)$ 被 $norm(c)_K^N$ 控制。这些估计在有界张量族的凸平衡包上一致成立。]

连续单参数子群 $gamma : bb(R)_(>0) -> bb(I)_K$ 在每个有限位上恒为 $1$，故其轨迹落在无穷混合空间中并且光滑；它在 $1$ 处的导数是生成元，其带权迹 $c_gamma$ 满足 $norm(gamma(t))_K = t^(c_gamma)$。沿 $gamma$ 的方向导数 $partial_gamma$ 保持 $cal(S)(bb(A)_K)$，在 $0$ 处取零值，且 $hat(partial_gamma f)(0) = -c_gamma hat(f)(0)$；因此在 $0$ 处取零的函数、其 Fourier 变换在 $0$ 处取零的函数，以及二者之交，都被 $partial_gamma$ 保持。

代数整数方面，第一类 Dickson 多项式 $D_r(X,q)$ 由 $D_r(u+v,q) = u^r + v^r$（其中 $u v = q$）刻画，它是首一的 $r$ 次多项式，如 $D_2 = X^2 - 2q$、$D_3 = X^3 - 3q X$。设 $h in bb(Z)[X]$ 的形式次数为 $g$，其形式 Girard–Newton 幂和 $S_k(g,h)$ 在 $h$ 分裂时等于各根的 $k$ 次幂之和。配对 $T_r(q,g,h) = sum_k [X^k] D_r(X,q) S_k(g,h)$ 是形式 Frobenius 迹，$q^r + 1 - T_r$ 是形式点数，二者对多项式的乘积可加。

#definition[实 Weil 多项式与 Joukowsky 提升][首一的 $g$ 次整系数多项式 $h$ 称为实 $q$-Weil 多项式，若 $q > 0$ 且它的每个复根都是实数并落在 $[-2 sqrt(q), 2 sqrt(q)]$ 中。写 $h = sum_k h_k X^k$，定义 $Lambda_(q,g)(h) = sum_(k=0)^g h_k (X^2+q)^k X^(g-k)$。]

#theorem[Joukowsky–Weil 对应][$h$ 是亏格 $g$ 的实 $q$-Weil 多项式，当且仅当 $Lambda_(q,g)(h)$ 是亏格 $g$ 的 $q$-Weil 多项式，即首一、$2g$ 次、关于 $q$ 倒数对称，并且每个复根 $z$ 满足 $norm(z) = sqrt(q)$。此时下降算子唯一地还原 $h$。]

#proof[由恒等式 $Lambda_(q,g)(h)(z) = z^g h(z + q/z)$，实根 $x$ 与 $q/x$ 成对出现，故实根的重数为偶数；反之将复根按倒数配对即可读出 $h$。]

二次情形 $X^2 - a X + q$ 是 $q$-Weil 多项式当且仅当 $a^2 <= 4q$。亏格固定时 Newton 斜率多边形只有有限多个，亏格 $1$ 与 $2$ 的情形可完全分类。

Salem 数 $beta > 1$ 的其余共轭都在闭单位圆盘内且至少有一个在单位圆上。它是 Perron 数而不是 Pisot 数，次数至少为 $4$，并且是代数单位，其最小多项式自倒数。映射 $beta |-> beta + beta^(-1)$ 给出 Salem 数与实分裂的 Salem 迹多项式之间的对应。Kronecker 定理则断言：代数整数的全部共轭落在闭单位圆盘内，当且仅当它为零或为有限阶单位根。

对满足 $epsilon^2 = m epsilon - 1$（$m >= 3$）的二次 Pisot 单位，贪心 $epsilon$-展开的负指标数字流最终周期，周期 $P$ 使 $epsilon^P alpha - alpha$ 落在 $bb(Z)[epsilon]$ 中。全正多项式（首一、全实、根全为正）的根可由符号交错法分离，并可由 Sturm 序列可计算地判定；结合辅助函数 $x - sum_j c_j op("log") abs(P_j(x))$ 的下界，可得根的上界。
