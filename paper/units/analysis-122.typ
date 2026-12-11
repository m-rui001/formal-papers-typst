== 圆周 Fourier 延拓、投影常数与连续小波

设 $bb(T) = bb(R) slash (2 pi bb(Z))$ 为赋弧长测度的圆周，$kappa(w) = (cos w, sin w)$ 为单位圆周的标准参数化。对 $f in L^2(bb(T))$，以 $hat(f)(k)$ 记其 Fourier 系数，以 $e_k(w) = e^(i k w)$ 记第 $k$ 个特征。

#definition[圆周 Fourier 延拓][
  对 $x in bb(R)^2$ 令
  $ cal(E) f (x) = integral_(bb(T)) f(w) e^(- i chevron.l x, kappa(w) chevron.r) dif w , $
  并称 $lr(\{ k in bb(Z) | hat(f)(k) != 0 \})$ 为 $f$ 的频谱。
]

Cauchy–Schwarz 不等式给出一致界 $norm(cal(E) f (x)) <= sqrt(2 pi) norm(f)_(L^2)$。单个模式可以精确求出：
$ cal(E) e_k (r cos phi, r sin phi) = 2 pi (-i)^k e^(i k phi) J_k(r) , $
其中 $J_k$ 为 $k$ 阶 Bessel 函数；又 $abs(J_k(r)) <= C / sqrt(r)$（$r >= 1$），故六次径向积分 $integral_0^infinity J_0(r)^6 r dif r$ 收敛且严格为正。若 $p = sum_(k in S) c_k e_k$ 为有限三角多项式，则 $integral_(bb(T)) norm(p)^2 = 2 pi sum_(k in S) norm(c_k)^2$，而 $norm(cal(E) p)_(L^6(bb(R)^2))^6$ 展开为按公共三重和分组的六重 Bessel 模式之和；特别地，常数函数满足
$ integral_(bb(R)^2) norm(cal(E) c (x))^6 dif x = (2 pi)^7 norm(c)^6 integral_0^infinity J_0(r)^6 r dif r . $
单位圆上的尖锐延拓猜想断言，对任意 $f in L^2(bb(T))$ 都有
$ integral_(bb(R)^2) norm(cal(E) f (x))^6 dif x <= (2 pi)^4 (integral_0^infinity J_0(r)^6 r dif r) (integral_(bb(T)) norm(f(w))^2 dif w) , $
且常数函数取等。借助对称 Fourier 部分和的 $L^2$ 收敛与 Fatou 引理，这一估计可由多项式情形定量地推广到一般函数：若支集含于某个有限集的多项式都满足可改进为减去谱亏损项 $delta sum_(k != 0) norm(c_k)^6$ 的版本，则同一版本对所有 $f in L^2(bb(T))$ 成立；当 $delta > 0$ 时，等号迫使全部非零 Fourier 系数消失，因而极值函数恰为常数。

设 $G$ 为紧交换拓扑群，$hat(G)$ 为其特征群。对有限集 $Lambda subset hat(G)$，以 $C_Lambda(G)$ 记由 $gamma in Lambda$ 张成的三角多项式子空间，以 $D_Lambda(x) = sum_(gamma in Lambda) gamma(x)$ 记 Dirichlet 核，以 $S_Lambda f = sum_(gamma in Lambda) hat(f)(gamma) gamma$ 记 Fourier 部分和算子。特征在 $C(G, bb(C))$ 中线性无关，故 $dim C_Lambda(G) = abs(Lambda)$；三角多项式在 $C(G, bb(C))$ 中一致稠密。

#theorem[Berman–Marcinkiewicz–Rudin 公式][
  记 $lambda_(bb(C))(C_Lambda(G))$ 为 $C_Lambda(G)$ 在 $C(G, bb(C))$ 中的投影常数，则
  $ lambda_(bb(C))(C_Lambda(G)) = norm(S_Lambda) = integral_G norm(D_Lambda(x)) dif mu_G (x) . $
  此外 $integral_G norm(D_Lambda)^2 dif mu_G = abs(Lambda)$，因而 $integral_G norm(D_Lambda) dif mu_G <= sqrt(abs(Lambda))$；$S_Lambda$ 也是与左平移表示交换的、值域为 $C_Lambda(G)$ 的唯一连续线性收缩。
]

#proof[
  由卷积公式 $(S_Lambda f)(x) = integral_G f(x y^(-1)) D_Lambda(y) dif mu_G(y)$，取符号适当的一致连续函数可得范数的下界，上界由三角不等式直接得到；唯一性则由特征的一维性与线性无关性推出。
]

投影常数在乘积群上具有乘法性：若 $E_i subset hat(G_i)$ 有限，$E = times.o.big_i E_i$ 为张量谱，则 $lambda_(bb(C))(C_E(product_i G_i)) = product_i lambda_(bb(C))(C_(E_i)(G_i))$；取循环特征的幂谱便得到相应的一维分解。

回到圆周。记单侧指数和 $P_N(x) = sum_(n=0)^(N-1) e^(i n x)$，则
$ norm(P_N(x))^2 = frac(lr((sin(N x / 2)))^2, lr((sin(x / 2)))^2) quad (x in.not 2 pi bb(Z)) , $
并且 $norm(P_N(x)) <= N$，当 $N >= 2$ 时等号成立当且仅当 $x in 2 pi bb(Z)$。

#proposition[主瓣上的增益亏损][
  令 $G_N(x) = norm(P_N(x))^2 / N$，$L_N(x) = N - G_N(x)$。则 $L_N$ 在主瓣 $lr([0, pi / N])$ 上单调，$N >= 2$ 时严格递增；对一切 $N > 0$ 与 $x in bb(R)$，
  $ 0 <= L_N(x) <= frac(N^3, 12) x^2 , quad abs(L_N(x) - frac(N^3, 12) x^2) <= frac(N, 12) x^2 + frac(N^5, 360) x^4 , $
  从而 $lim_(x -> 0) frac(L_N(x), x^2) = frac(N (N^2 - 1), 12)$。
]

在实直线上取酉 Fourier 变换 $hat(psi)(xi) = (2 pi)^(-1/2) integral_(bb(R)) psi(x) e^(- i xi x) dif x$，它在 $L^1(bb(R)) inter L^2(bb(R))$ 上满足 Plancherel 恒等式。对这样的 $psi$，定义可容许常数
$ C_psi = 2 pi integral_(bb(R)) frac(norm(hat(psi)(xi))^2, abs(xi)) dif xi in [0, infinity] , $
并称 $C_psi < infinity$ 的 $psi$ 为可容许小波。可容许性要求零均值：若 $psi in L^1(bb(R))$ 且 $C_psi < infinity$，则 $hat(psi)(0) = 0$，即 $integral_(bb(R)) psi(x) dif x = 0$；反之，均值非零时 $C_psi = infinity$。零均值并满足 Daubechies 的充分条件时可容许；奇 Haar 小波给出 $L^2$ 归一化的可容许小波，而 $(0, 1)$ 的特征函数表明可积且平方可积并不蕴含可容许。

对 $a > 0$、$b in bb(R)$，子小波为 $psi^(a, b)(x) = a^(-1/2) psi((x - b) / a)$，连续小波变换为 $(T_psi f)(a, b) = integral_(bb(R)) f(x) psi^(a, b)(x) dif x$，复值情形取共轭。子小波保持 $L^2$ 范数，故 Cauchy–Schwarz 不等式给出 $abs((T_psi f)(a, b)) <= norm(f)_2 norm(psi)_2$；在频域一侧，$(T_psi f)(a, b)$ 是 $sqrt(2 pi) sqrt(a) hat(f)(omega) overline(hat(psi)(a omega))$ 的逆 Fourier 变换。

#theorem[小波变换的极值性][
  设 $psi in L^1(bb(R)) inter L^2(bb(R))$ 且 $integral_(bb(R)) psi(x)^2 dif x = 1$，又 $c > 0$、$a_0 > 0$、$b_0 in bb(R)$。则
  $ (T_psi (c psi^(a_0, b_0)))(a, b) <= c , $
  且等号仅在 $(a, b) = (a_0, b_0)$ 处成立。
]

#proof[
  不等式由 Cauchy–Schwarz 不等式与子小波的 $L^2$ 范数不变性得到；等号要求两个 $L^2$ 函数成比例，再由平移与伸缩的唯一性确定参数。
]

设 $V$ 为有限维实内积空间。$L^1(V, bb(C))$ 关于卷积与对合 $f^star(v) = overline(f(-v))$ 构成交换非含幺 Banach 星代数，Young 不等式给出 $norm(a * b) <= norm(a) norm(b)$。Fourier 变换是到 $C_0(V, bb(C))$ 的压缩非含幺星代数同态且为单射，其值域 $W_0(V)$ 称为连续 Wiener 代数；当 $V$ 非平凡时，$W_0(V)$ 无单位元，在 $C_0(V, bb(C))$ 中不闭，且为真子代数。在单位化代数中，Gelfand 特征恰为把 $(c, a)$ 送到 $c$ 的无穷远特征与把 $(c, a)$ 送到 $c + hat(a)(xi)$ 的 Fourier 特征，而 $a$ 的谱为 $hat(a)(V) union \{0\}$。由此得到保持零点的 Wiener–Lévy 定理：若 $F$ 在该谱的邻域上全纯且 $F(0) = 0$，则复合函数仍属于 $W_0(V)$。

最后设 $E$ 为赋 Lebesgue 测度的有限维实内积空间。对方向 $y in E$，方向 Hilbert 变换 $H_y$ 是符号 $m_y^("dir")(xi) = - i op("sgn") chevron.l xi, y chevron.r$ 所对应的 $L^2(E)$ Fourier 乘子。以 $gamma_E$ 记标准高斯测度，高斯旋转恒等式给出
$ integral_E op("sgn") chevron.l v, y chevron.r y dif gamma_E (y) = sqrt(frac(2, pi)) frac(v, norm(v)) , $
其中 $v = 0$ 时两边均为零；因此 Riesz 符号可写成方向符号的高斯平均 $m_v(xi) = sqrt(frac(pi, 2)) integral_E chevron.l y, v chevron.r m_y^("dir")(xi) dif gamma_E (y)$。利用一维 Hilbert 变换的 $L^p$ 有界性、线性等距下的等变性以及沿 $E tilde.eq bb(R) times bb(R)^(n-1)$ 的正交切片，对每个 $1 < p < infinity$ 存在只依赖于 $p$ 的常数 $h_p$，使一切维数与一切方向 $y$ 都有
$ norm(H_y f)_(L^p(E)) <= h_p norm(f)_(L^p(E)) . $
