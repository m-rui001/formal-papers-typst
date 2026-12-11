== 自由卷积、布尔卷积与 q-高斯系综

设 $mu$ 为实直线上的 Borel 概率测度。它的 Cauchy 变换、倒数 Cauchy 变换与自能依次为 $ G_mu(z) = integral (z-x)^(-1) dif mu(x) $、$ F_mu(z) = G_mu(z)^(-1) $ 与 $ K_mu(z) = z - F_mu(z) $。对非零有限测度，$z in bb(C)^+$ 时 $op("Im") G_mu(z) < 0$；概率测度满足 Pick 不等式 $ op("Im") z <= op("Im") F_mu(z) $，等价地 $op("Im") K_mu(z) <= 0$。Cauchy 变换在仿射变换下协变，并满足反射对称 $G_mu(overline(z)) = overline(G_mu(z))$。

#theorem[][设 $F$ 在 $bb(C)^+$ 上全纯，对一切 $z in bb(C)^+$ 有 $op("Im") z <= op("Im") F(z)$，且当 $y -> +infinity$ 时 $F(i y)/(i y) -> 1$。则存在唯一的 Borel 概率测度 $mu$ 使 $F = F_mu$。]

#proof[条件把 $F$ 写成 Nevanlinna 表示，由表示的唯一性可读出测度；反向即 Pick 不等式与沿虚轴的渐近。]

两个概率测度的布尔卷积 $mu union.sq nu$ 由 $ F_(mu union.sq nu)(z) = F_mu(z) + F_nu(z) - z $ 唯一确定。它交换、结合，以 $delta_0$ 为单位元；$n$ 重幂满足 $mu^(union.sq (m+n)) = mu^(union.sq m) union.sq mu^(union.sq n)$，并对伸缩协变。

#theorem[Nevanlinna 表示][设 $F$ 为 $bb(C)^+$ 上虚部非负的全纯函数。则存在唯一的 $a in bb(R)$、$b >= 0$ 与 $bb(R)$ 上的有限 Borel 测度 $rho$，使 $ F(z) = a + b z + integral frac(1 + s z, s - z) dif rho(s) $，其中 $a = op("Re") F(i)$，且当 $y -> +infinity$ 时 $F(i y)/(i y) -> b$。]

特别地，概率测度 $nu$ 的 $F_nu$ 对应 $b = 1$ 与唯一的表示测度 $rho_nu$；$rho_nu = 0$ 当且仅当 $nu$ 为点质量，此时 $op("Im") F_nu(z) = op("Im") z$。任意有限 Borel 测度可分解为绝对连续部分、纯点部分与奇异连续部分之和；对几乎处处的 $x$，$ -op("Im") G_mu(x + i eta)/pi -> (dif mu)/(dif lambda)(x) $ 当 $eta -> 0^+$，而奇异部分支撑在虚部发散的点上。

固定 $alpha > 0$，考虑截断 Stolz 锥 $ Gamma_(alpha,beta) = lr(\{ z in bb(C) | beta < op("Im") z and abs(op("Re") z) < alpha op("Im") z \}) $。沿这样的锥有 $z G_nu(z) -> 1$ 与 $K_nu'(z) -> 0$；并且存在 $beta$ 使 $F_nu$ 在该锥上单叶，其右逆全纯。

#definition[Voiculescu 变换与自由 R-变换][$ phi_nu(z) = F_nu^(-1)(z) - z $，$ R_nu(z) = phi_nu(1/z) $。]

Voiculescu 变换在充分高的锥上全纯且 $op("Im") phi_nu(z) <= 0$，$phi_nu(z)/z -> 0$；概率测度由它在正虚轴一条射线上的取值唯一确定，并在弱收敛下逐点连续。点质量给出 $phi_(delta_a) = a$，平移按 $phi_(mu * delta_a) = phi_mu + a$ 作用，正伸缩有相应的伸缩律。

#theorem[Greenstein 解析延拓][设 $nu$ 为有限 Borel 测度，$a < b$。$G_nu$ 能从上半平面越过区间 $(a,b)$ 解析延拓，当且仅当 $nu$ 在 $(a,b)$ 上的限制具有非负的实解析密度。]

#proof[密度的实解析性给出它在共轭不变邻域上的全纯延拓，区间外的部分在以 $(a,b)$ 为直径的圆盘内解析，局部延拓再由同一性原理粘合。]

形式幂级数方面，设 $R$ 为交换环，$f$ 为线性系数可逆的一元形式幂级数。盒式 S 级数 $cal(S)_f$ 是把 $X cal(S)_f(X)$ 代入 $f - f(0)$ 恰得 $X$ 的唯一级数。借助非交叉分拆上的单点根级数 $E_(f,g)$，把 $E_(f,g)$ 代入 $f$ 或把 $E_(g,f)$ 代入 $g$ 都得到 $f$ 与 $g$ 的盒式卷积。

#theorem[盒式 S 级数的乘法性][设 $f,g$ 为常数项等于 $1$、线性系数可逆的形式幂级数。则 $f$ 与 $g$ 的盒式卷积的 S 级数等于 $cal(S)_f cal(S)_g$。]

Voiculescu 的形式 S 级数正是自由累积量级数的盒式 S 级数，故自由独立元满足 $S_(c_i c_j) = S_(c_i) S_(c_j)$；自由 Poisson 元的 S 级数为 $c^(-1)(r+X)^(-1)$。

最后转向 q-高斯系综。连续 q-Hermite 多项式由 $h_0 = 1$、$h_1 = 2X$ 及 $h_(n+2) = 2X h_(n+1) - (1-q^(n+1)) h_n$ 递归定义，并有三角展开 $ h_n(cos theta | q) = sum_(k=0)^n binom(n,k)_q e^(i(n-2k)theta) $。当 $abs(q) < 1$ 时，角密度 $ w_q(theta) = frac(1, 2pi) (q;q)_infinity abs((e^(2 i theta); q)_infinity)^2 $ 在 $(0,pi)$ 上为正，且 $ integral_0^pi h_n(cos theta | q) h_m(cos theta | q) w_q(theta) dif theta = delta_(n,m) (q;q)_n $。经 $theta arrow.r.bar 2 cos theta / sqrt(1-q)$ 推前得到单变量 q-高斯测度 $nu_q$；重标多项式 $H_n$ 在其下正交，平方范数为 $lr([n]_q)!$。二元测度 $mu_(q,rho)$ 由 Poisson 核给出，混合矩为 $delta_(n,m) rho^n lr([n]_q)!$，拓扑支撑是整个盒子。

设 $cal(H)$ 为实内积空间，$-1 <= q < 1$。q-变形 Fock 空间 $Gamma_q(cal(H))$ 是各阶张量幂的代数直和按 q-对称化内积完备化所得的 Hilbert 空间，其中 q-对称化算子为 $ P_q^((n)) = sum_(sigma in S_n) q^(iota(sigma)) U_sigma $，$iota(sigma)$ 是排列的反演数。产生算子与湮灭算子 $a_f^*$、$a_f$ 均有界，场算子 $X_f = a_f + a_f^*$ 自伴，满足 $ a_f a_g^* - q a_g^* a_f = chevron.l f, g chevron.r I $。真空期望 $bb(E)(T) = chevron.l Phi, T Phi chevron.r$ 是迹，且 $bb(E)(X_f X_g) = chevron.l f, g chevron.r$。Wick 算子满足 $Psi(f_1 times.o dots.h times.o f_n) Phi = f_1 times.o dots.h times.o f_n$；由张量反转得到的右场算子与左场算子交换，真空向量对 q-高斯代数分离，故 Wick 乘积由其在真空上的作用唯一确定。

#theorem[Wick–q-Hermite 识别][设 $-1 <= q < 1$，$f,g$ 为单位向量。则 $Psi(f^(times.o n)) = H_n(X_f | q)$，且 $ bb(E)(H_n(X_f | q) H_m(X_g | q)) = delta_(n,m) chevron.l f, g chevron.r^n lr([n]_q)! $。]

于是当 $abs(q) < 1$ 时，$X_f$ 在真空态下的分布为 $nu_q$，联合多项式矩由二元测度给出。对子空间 $K$，到由 $\{X_f | f in K\}$ 生成的子代数的非交换条件期望把 $Psi(g_1 times.o dots.h times.o g_m)$ 送到 $Psi(P_K g_1 times.o dots.h times.o P_K g_m)$，且这样的算子唯一。
