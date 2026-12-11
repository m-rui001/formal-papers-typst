== 乘法特征与 Möbius 函数的渐近分析

乘法特征既是有限群上的正交基，又是 L 级数的系数。本节先给出乘法特征的代数结构与正交关系，再转向 Möbius 函数的和式估计。

#definition[乘法特征][设 $M$ 为交换幺半群，$R$ 为带零元的交换幺半群。$M$ 上取值于 $R$ 的乘法特征是满足 $chi(1)=1$ 与 $chi(x y)=chi(x)chi(y)$ 的映射 $chi : M -> R$，并且当 $x$ 不是 $M$ 的单位时 $chi(x)=0$。全体乘法特征在逐点乘法下构成交换幺半群。]

特征沿反映单位的幺半群同态拉回，并沿乘法等价与有限直积协变地搬运：直积上的特征与各因子上特征的外部乘积一一对应，外部乘积的阶是各因子阶的最小公倍数。拉回要求同态反映单位，这一条件不可去除，整数环到有理数域的嵌入便是反例。满足 $chi(-1)=1$ 的特征称为偶特征，它们构成一个子群；在 $2 != 0$ 的整环上，若存在奇特征，则该子群在特征群中的指数为 $2$。

#theorem[Dedekind 线性无关性][设 $R$ 为整环，$M$ 为交换幺半群。不同的 $R$-值乘法特征 $chi_1, dots, chi_n$ 在函数空间 $M -> R$ 中线性无关；限制到单位群后仍线性无关。若 $M^times$ 有限，则 $M$ 上的 $R$-值乘法特征不超过 $op("card") M^times$ 个。]

#proof[设存在非平凡关系并取项数最少者，其系数均非零。取 $a$ 使 $chi_1(a) != chi_n(a)$，将关系在 $a x$ 处取值后减去原关系乘以 $chi_n(a)$，便得到不含 $chi_n$ 而 $chi_1$ 的系数仍非零的更短关系，矛盾。]

#theorem[列正交性][设 $M^times$ 有限，$R$ 为含有阶为 $M^times$ 的指数的单位根的交换环。则特征群与 $M^times$ 等势，并且对任意 $a,b in M$，
$ sum_chi chi(a) chi^(-1)(b) = cases(op("card") M^times & "若" a=b "是单位", 0 & "其余情形") . $]

由此得到乘法 Fourier 变换的卷积定理、反演公式与 Parseval 恒等式。单位群子群 $H$ 的零化子与商群 $M^times slash H$ 的特征群典范同构，相应的示性公式给出 $H$ 的指数；$n$-挠特征则给出 $n$ 次幂的示性函数。设 $chi$ 的阶为 $n$，$u$ 为单位且 $chi(u)$ 的阶为 $d_u$，则 Galois 迹有闭式
$ sum_(0 <= r < n, "gcd"(r,n)=1) chi^r(u) = mu(d_u) frac(phi(n), phi(d_u)) , $
且同轨道的两个 Galois 迹的二阶矩为 $phi(n) op("card") M^times$，异轨道时为零。

#theorem[Davenport–Hasse 关系][设 $E slash K$ 为有限域的有限扩张，$R$ 为整环，$chi$ 为 $K$ 上取值于 $R$ 的乘法特征，$psi$ 为加法特征，二者不同时平凡。记 $chi_E$、$psi_E$ 为分别与范数、迹复合所得的特征，$g$ 为 Gauss 和，则
$ g(chi_E, psi_E) = (-1)^([E:K]-1) g(chi, psi)^([E:K]) . $
对满足 $chi_1 chi_2 != 1$ 的乘法特征，Jacobi 和满足同样的关系。]

#proof[以 $chi$ 与 $psi$ 扭曲首一多项式，相应的形式级数在非平凡情形退化为一次式；把 Gauss 和的幂按 $E$ 中元素的最小多项式分组，并与不可约多项式的除子和比较，即得所需关系。]

多变量 Jacobi 和 $J(chi_1, dots, chi_m) = sum_(x_1+dots+x_m=1) product_(i=1)^m chi_i(x_i)$ 满足 Gauss–Jacobi 分解与递推；非平凡复特征满足 Weil 界 $abs(J) <= q^((m-1)/2)$，当 $product_i chi_i != 1$ 时取等号。由此，仿射对角超曲面的点数可展开为 Jacobi 和，并得到相应的 Hasse–Weil 界。

#theorem[Möbius 函数的渐近估计][记 $M(x) = sum_(n<=x) mu(n)$。存在 $C,c>0$，使对一切 $x>=3$ 有 $abs(M(x)) <= C x e^(-c sqrt("log" x))$。因此对每个实数 $A$ 存在 $C_A>0$ 使 $abs(M(x)) <= C_A x slash ("log" x)^A$，并且 $sum_(n=1)^infinity mu(n)/n = 0$，其部分和以任意多对数阶衰减。]

#proof[用截断 Perron 公式把 $M(x)$ 表示为 $1 slash zeta$ 的积分，在 de la Vallée Poussin 零点自由带上使用 $1 slash zeta$ 的对数增长界并将积分路径左移，即得指数型节省。]

同样方法给出 Siegel–Walfisz 型估计：对每个 $A>0$，当 $x>=3$、$q <= ("log" x)^A$ 且 $chi$ 为模 $q$ 的非主特征时，$abs(sum_(n<=x) mu(n)chi(n)) <= C x e^(-c sqrt("log" x))$；限制于与 $q$ 互素的整数或任意算术级数时结论相同，因而 $sum_("gcd"(n,q)=1) mu(n)/n = 0$。另一方面，Littlewood 的等价定理断言，黎曼猜想成立当且仅当对每个 $epsilon>0$ 有 $M(x) = O(x^(1/2+epsilon))$。Vaughan 恒等式把 $mu$ 分解为两个短区间和、一个第一类卷积与一个双线性项，其中第一类权被除数函数控制且支集有限，由此得到有理逼近附近的指数和估计与劣弧上的消去。

#theorem[Davenport 的一致估计][对每个实数 $A$ 存在 $C>0$，使对一切 $X>=3$ 与 $alpha in bb(R)$，
$ abs(sum_(n<=X) mu(n) e(n alpha)) <= C X slash ("log" X)^A , $
其中 $e(t)=e^(2 pi i t)$。又记 $tilde(B)_1$ 为第一周期 Bernoulli 函数，则级数 $sum_(k>=1) frac(mu(k), k) tilde(B)_1(k theta)$ 在 $bb(R)$ 上一致收敛于 $-frac("sin"(2 pi theta), pi)$。]

#proof[把 Vaughan 的双线性分解与 Siegel–Walfisz 型估计结合，并按 $alpha$ 的有理逼近区分优弧与劣弧。锯齿级数则用截断 Fourier 和的估计 $abs(tilde(B)_1(t)-S_M(t)) <= 1/(2 M norm(t))$ 与二进块估计拼接，得到一致的 Cauchy 收敛。]
