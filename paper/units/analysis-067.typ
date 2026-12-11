== 单位圆盘与半平面上的 Hardy 空间

设 $bb(D)$ 为开单位圆盘，$bb(T)$ 为单位圆，$sigma$ 为 $bb(T)$ 上归一化的弧长概率测度。设 $E$ 为复赋范空间，$L^2(bb(T); E)$ 为 $sigma$ 上平方可积的 $E$-值函数空间，$hat(f)(n)$ 表示 $f$ 的第 $n$ 个 Fourier 系数。

#definition[边界 Hardy 空间][负频 Fourier 系数全为零的元素构成 $L^2(bb(T); E)$ 的闭子空间，记作 $H^2(bb(T); E)$。每个 $f in H^2(bb(T); E)$ 在 $bb(D)$ 上有全纯延拓 $f(w) = sum_(n=0)^infinity w^n hat(f)(n)$，且 $f$ 由该延拓唯一决定。]

圆盘一侧的空间 $cal(H)_2(bb(D); E)$ 由 $bb(D)$ 上全纯、且各同心圆周均值的平方一致有界的函数组成。乘法算子 $S f(z) = z f(z)$ 是 $H^2(bb(T); E)$ 上的等距单向移位。若 $E$ 为 Hilbert 空间，则 $E$ 的任一 Hilbert 基沿移位轨道给出 $L^2(bb(T); E)$ 与 $H^2(bb(T); E)$ 的 Hilbert 基。对 $w in bb(D)$ 与 $x in E$，Szegő 核 $k_w x$ 的第 $n$ 个 Fourier 系数为 $overline(w)^n x$，其圆盘函数为 $(1 - overline(w) z)^(-1) x$。记 $S^*$ 为 $S$ 的伴随，则 $S^* S = I$，亏格公式 $(I - S S^*) f = k_0 (f(0))$ 成立，且 $norm((S^*)^n f) -> 0$。

#theorem[再生性与点值估计][对任意 $f in H^2(bb(T); E)$ 与 $w in bb(D)$，以 $k_w x$ 与 $f$ 作内积可再生 $w$ 处的点值，并且 $norm(f(w)) <= norm(f) / sqrt(1 - abs(w)^2)$。]

#proof[将 $f$ 按 Fourier 模式展开并应用 Parseval 恒等式；估计是 Cauchy–Schwarz 不等式在 $k_w$ 上的应用，其范数平方为 $(1 - abs(w)^2)^(-1)$。]

当 $1 < p < infinity$ 时，$L^2$ 上向 Hardy 子空间的正交投影唯一地延拓为 $L^p(bb(T))$ 上的有界复线性投影，其值域恰为负频 Fourier 系数消失的闭子空间；余投影给出相应的分解，在 $p = 2$ 时它与正交投影一致。

设 $bb(C)_+$ 为开右半平面，其上的 Hardy 空间 $H^2(bb(C)_+; E)$ 由右半平面内全纯、且竖直线上平方积分对横坐标一致有界的函数组成，范数平方为 $(2 pi)^(-1) integral_(-infinity)^(infinity) norm(F(i omega))^2 dif omega$。闭右半平面上连续、开半平面内全纯且满足 $norm(F(s)) <= C / (1 + norm(s))$ 的函数属于该空间。

#theorem[半平面上的 Paley–Wiener 等距][对 $g in L^2(0, infinity)$，单侧 Laplace 变换 $(cal(L) g)(z) = integral_0^infinity g(t) e^(-z t) dif t$ 属于 $H^2(bb(C)_+; bb(C))$，且 $norm(cal(L) g)^2_(H^2) = integral_0^infinity norm(g(t))^2 dif t$；反之，每个 $F in H^2(bb(C)_+; bb(C))$ 都是某个几乎处处唯一的 $g in L^2(0, infinity)$ 的 Laplace 变换。]

#proof[竖直线上逐点的 Plancherel 恒等式给出等距性，全纯性由积分号下求导得到；逆命题由正实轴上的唯一性定理推出。]

该空间的再生核为 $K_u(s) = (s + overline(u))^(-1)$，其范数平方为 $(2 "Re" u)^(-1)$，从而有点值估计 $norm(F(s_0)) <= sqrt(norm(F)^2_(H^2) / (2 "Re" s_0))$，$F(s) = (s+1)^(-1)$ 在 $s_0 = 1$ 处取等号；此外 $integral_0^1 norm(F(x))^2 dif x <= pi norm(F)^2_(H^2)$。上半平面的 $H^p$ 空间有类似的内点估计：$norm(f(z)) <= (4/pi) ("Im" z)^(-1/p) norm(f)$，其中 $1 <= p < infinity$。

设 $theta in L^infinity(bb(T))$，$T_theta$ 为相应的 Toeplitz 算子。内乘子是指属于 $H^infinity(bb(T))$ 且几乎处处模为 $1$ 的符号；若 $theta$ 为内乘子，则 $theta H^2(bb(T)) = "ran"(T_theta)$ 是闭子空间，$T_theta$ 给出等距同构 $H^2(bb(T)) tilde.eq theta H^2(bb(T))$，而到该子空间的正交投影为 $T_theta T_theta^*$。模型空间 $K_theta = (theta H^2(bb(T)))^perp$ 在 $theta in H^infinity(bb(T))$ 时对 $S^*$ 不变。对 $w in bb(D)$ 与 $r in bb(N)$，广义 Szegő 核 $k_(w, r)$ 的圆盘函数为 $z^r / (1 - overline(w) z)^(r+1)$，它再生 $r$ 阶导数，并满足 $S^* k_(w, r+1) = k_(w, r) + overline(w) k_(w, r+1)$。

#theorem[有限 Blaschke 模型空间的结构][设 $alpha_1, dots, alpha_N in bb(D)$ 两两不同，$B = product_(i=1)^N b_(alpha_i)^(n_i)$ 为有限 Blaschke 乘积。则 $K_B$ 由广义 Szegő 核 $k_(alpha_i, r)$（$0 <= r < n_i$）张成，故其复维数为 $sum_(i=1)^N n_i$，且 $op("det")(S^*|_(K_B)) = product_(i=1)^N overline(alpha_i)^(n_i)$。]

#proof[这些核构成 $S^*|_(K_B)$ 的 Jordan 链，线性无关性由导数再生性质得到；行列式由各链上特征值 $overline(alpha_i)$ 的重数读出。]

#theorem[Sarason 广义插值定理][设 $theta$ 为内乘子，$T$ 为 $K_theta$ 上与 $S^*|_(K_theta)$ 交换的有界算子。则存在解析乘子 $a in H^infinity(bb(T))$，使 $T$ 是 $T_a$ 在 $K_theta$ 上的压缩，且 $norm(a) <= norm(T)$；当 $T$ 为压缩时，可取 $a$ 的圆盘函数为 $bb(D)$ 到闭单位圆盘的全纯映射。]

#proof[对每个 $n$ 反复应用一步的 Sarason–Parrott 压缩提升，得到定义在 $K_(z^n theta)$ 上的延拓；由 $union.big_(n>=0) K_(z^n theta)$ 在 $H^2(bb(T))$ 中稠密，这些延拓拼成所需的乘子。]

#corollary[内–外分解][每个非零 $f in H^2(bb(T))$ 可写成 $f = T_I O$，其中 $I$ 为内乘子，$O$ 为 $H^2(bb(T))$ 中的外函数；并且 $f$ 几乎处处可表为 $h_2 / h_1$，其中 $h_1, h_2 in H^infinity(bb(T))$ 且 $h_1$ 为外乘子。]

奇异内乘子由 $bb(T)$ 上与 $sigma$ 互奇异的有限 Borel 测度 $mu$ 参数化：其圆盘函数为 $exp(-H_mu)$，其中 $H_mu$ 为 Herglotz 变换；该参数化在相差单位常数的意义下唯一，并按原子部分与连续部分分解为 $s_mu = s_(mu_a) s_(mu_c)$。

此外，圆盘 Carleson 测度 $nu$（常数为 $K$）给出嵌入 $integral_(bb(D)) norm(f(z))^2 dif nu(z) <= K norm(f)^2$ 及其双线性形式；有理符号的 Hankel 算子为有限秩，符号属于 $H^infinity(bb(T)) + C(bb(T))$ 时 Hankel 算子紧；$cal(H)_1(bb(D); E)$ 中的函数由 Poisson 积分表示并满足相应的逐点控制。
