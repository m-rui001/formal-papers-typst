== 测度的 Cauchy 变换、非阿基米德 Nevanlinna 理论与正规族

设 $mu$ 为 $bb(C)$ 上的有限 Borel 测度。Cauchy 变换把测度的各阶矩与支集的几何联系起来。

#definition[测度的 Cauchy 变换][设 $mu$ 为 $bb(C)$ 上的有限 Borel 测度，定义
$ C^mu(z) = integral frac(1, z - y) dif mu(y) . $
对有限符号测度 $s = s^+ - s^-$，由其 Jordan 分解定义 $C^s = C^(s^+) - C^(s^-)$。]

#theorem[Cauchy 变换的解析性][设 $mu$ 为 $bb(C)$ 上的有限测度。则 $C^mu$ 在支集的补集上全纯，且
$ (C^mu)'(z) = - integral frac(1, (z - y)^2) dif mu(y) . $
若 $mu$ 的支集含于半径 $r$ 的闭圆盘，则当 $norm(z) > r$ 时有洛朗（矩）展开
$ C^mu(z) = sum_(k >= 0) frac(m_k(mu), z^(k+1)), quad m_k(mu) = integral y^k dif mu(y) , $
并且 $z C^mu(z) -> mu(bb(C))$（$norm(z) -> infinity$）。若 $mu$ 非零且支集含于实凸紧集 $S$，则 $C^mu$ 在 $S$ 外没有零点。]

#proof[在远离支集的局部区域上，被积函数关于 $z$ 全纯且一致有界，故可在积分号下求导；把 $1/(z-y)$ 展开成几何级数并逐项积分即得矩展开，符号测度的情形由 Jordan 分解归结为正测度。]

若 $mu$ 是支集含于半径 $r$ 的闭圆盘的概率测度，则当 $2r < R <= norm(z)$ 时有
$ frac(1 - r/R, (1 + r/R)^2) <= norm(z C^mu(z)) <= frac(R, R - r), quad norm(z^2 (C^mu)'(z)) < 4 . $
对总质量为 $1$ 的符号测度，只要 $r$ 与其全变差质量之和严格小于 $norm(z)$，其 Cauchy 变换便不为零。

用于多项式，即得零点分布与对数导数之间的对应。

#theorem[零点计数测度与离散 Hopf 恒等式][设 $P in bb(C)[X]$ 的次数为 $n$，记 $chi(P) = sum_(P(w) = 0) delta_w$ 为按重数计的零点计数测度。则当 $P(z) != 0$ 时
$ C^(chi(P))(z) = frac(P'(z), P(z)) . $
令 $Q_(n,k) = frac((n-k)!, n!) P^((k))$，$sigma_(n,k) = frac(1, n) chi(Q_(n,k))$，$v_(n,k) = C^(sigma_(n,k))$。若 $z$ 落在 $P$ 的根的凸包之外且 $k < n$，则
$ v_(n,k+1)(z) - v_(n,k)(z) = frac(1, n) frac((v_(n,k))'(z), v_(n,k)(z)) . $]

#proof[第一个等式是 $P'/P$ 的部分分式展开。第二个等式由 $Q_(n,k)' = (n-k) Q_(n,k+1)$ 与第一个等式对 $z$ 求导后相减得到；根的凸包之外的限制保证所涉及的 Cauchy 变换均不为零。]

设 $K$ 为完备的超度量赋范域。

#definition[非阿基米德亚纯函数与 Gauss 范数][$K$ 上的整幂级数构成整环，其分式域称为 $K$ 上的非阿基米德亚纯函数域。对整幂级数 $h(z) = sum_n a_n z^n$ 及 $r > 0$，定义 Gauss 范数 $abs(h)_r = op("sup")_(n >= 0) norm(a_n) r^n$；若亚纯函数 $f = h/g$，则 $abs(f)_r = abs(h)_r / abs(g)_r$。]

每个亚纯函数在点 $z$ 处有取值于 $bb(Z)$ 的阶 $"ord"_z(f)$，并由此得到零点阶、极点阶以及计数函数 $n(r, 1/h)$、价函数 $N(r, f)$ 和它们的精简版本与截断版本，对给定的目标值 $a$ 还有 $N(r, 1/(f-a))$。若 $K$ 代数闭，则无零点的整幂级数必为非零常数，从而每个亚纯函数可写成两个无公共零点的整幂级数之商，且这种表示在乘以非零标量的意义下唯一。特征零时，$"ord"_z(f) != 0$ 蕴含 $"ord"_z(f') = "ord"_z(f) - 1$，导数为零当且仅当函数为常数，对数导数在零点和极点处恰有一阶极点。

#theorem[非阿基米德 Poisson-Jensen 公式与主定理][设 $K$ 为特征零的代数闭完备超度量赋范域，$f$ 为非零亚纯函数。则存在常数 $C_f$，使
$ log abs(f)_r = N(r, 1/f) - N(r, f) + C_f . $
令 $m(r, f) = log^+ abs(f)_r$，$T(r, f) = m(r, f) + N(r, f)$。则对任意常数 $c in K$，$f != c$，有
$ T(r, 1/(f-c)) - T(r, f) = O(1) quad (r -> infinity) . $
此外对任意 $k$，有 $abs(f^((k))/f)_r <= r^(-k)$，且当 $r >= 1$ 时 $m(r, f^((k))/f) = 0$。对有限个互异的射影常数目标，第二主定理给出 $T(r, f)$ 被各目标的精简计数函数之和控制，误差为 $o(T(r, f))$。]

#proof[整幂级数情形由 Gauss 范数的乘法性与零点分解得到，取互素整表示之商即得一般情形；第一主定理是直接推论，第二主定理归结为对数导数引理与各目标计数函数的逐点比较。]

在单位圆盘 $bb(D)$ 上，给定 $1 <= p < infinity$ 与 $alpha in bb(R)$，解析平均 Lipschitz 空间 $Lambda^p_alpha(bb(D))$ 由满足
$ op("sup")_(0 < r < 1) (1 - r)^(1 - alpha) M_p(r, f') < infinity $
的全纯函数组成，范数为 $abs(f(0))$ 与该上确界之和。当 $1 < s$ 时有连续嵌入 $Lambda^s_(1/s)(bb(D)) arrow.r.hook cal(B)(bb(D))$，且随 $s$ 增大这些空间连续嵌入；函数 $z mapsto log(1 - z)$ 属于 $Lambda^s_(1/s)(bb(D))$。另一方面，对 $1 < p < infinity$，对角莫比乌斯不变 Besov 空间 $B_p(bb(D))$ 由导数属于加权 Bergman 空间 $A^p_(p-2)$ 的全纯函数组成，映射 $f mapsto (f(0), f')$ 给出它与 $bb(C) times A^p_(p-2)$ 的线性等距同构，故 $B_p(bb(D))$ 是 Banach 空间，其上的点值泛函满足
$ abs(f(z)) <= lr(( 1 + (p - 1)^(1/p) (1 - norm(z)^2)^(-1) )) norm(f) . $
$B_2(bb(D))$ 与 Dirichlet 空间拓扑线性同构，而一般的 $B_p(bb(D))$ 连续嵌入 Bloch 空间。

最后考虑取值于黎曼球面的全纯映射族。球面弦距满足 $q(z, infinity) = 2 / sqrt(1 + norm(z)^2)$，不超过 $2$，且倒数映射是弦距等距。球面导数在有限值处为 $norm(f'(z)) / (1 + norm(f(z))^2)$，在极点处由倒数坐标定义，它在倒数下不变，并满足仿射伸缩律。弦距局部一致收敛的全纯映射列的极限仍全纯，相应的 Hurwitz 定理（对有限值、极点、遗漏值及零点重数）均成立。

#theorem[Marty 判别法][设 $D subset bb(C)$ 为开集，$cal(F)$ 为 $D$ 上取值于黎曼球面的全纯映射族。则 $cal(F)$ 在 $D$ 上正规，当且仅当对每个紧集 $K subset D$ 存在常数 $M$，使 $f^sharp(z) <= M$ 对一切 $f in cal(F)$ 与 $z in K$ 成立。]

#proof[充分性由弦距的线段积分估计得到局部等度连续性，再用球面的紧性抽取子列；必要性来自球面导数在弦距局部一致收敛下的收敛性。]

正规性是局部性质。若族在 $z_0$ 处不正规，Zalcman 引理给出 $f_n in cal(F)$、$z_n -> z_0$ 与正数 $rho_n -> 0$，使重整化族 $f_n(z_n + rho_n zeta)$ 在全平面上弦距局部一致收敛于非常数整函数。Royden 判别法则用球面导数关于函数值大小的单调控制推出正规性。更弱地，族称为拟正规的，若每个序列都有子列在去掉一个与紧集交为有限的集合后弦距局部一致收敛；使该例外集至多含 $q$ 个点的最小 $q$ 称为拟正规阶，零阶拟正规即正规，而次数不超过 $d$ 的多项式族在非空开集上的拟正规阶恰为 $d$。
