#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（2/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（2/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 圆盘增长类与系数乘子不等式

记 $bb(D)$ 为 $bb(C)$ 中以原点为心、半径为 $1$ 的开圆盘。

#definition[圆盘增长类][设 $M$ 为实数。称函数 $f : bb(C) -> bb(C)$ 属于圆盘增长类 $cal(S)_M$，若 $f$ 在 $bb(D)$ 上解析，并且对每个 $z in bb(D)$ 成立 $norm(f(z)) <= M / (1 - norm(z))$。]

这一类对常数 $M$ 单调：$cal(S)_M subset.eq cal(S)_(M')$，只要 $M <= M'$。乘以复数 $c$ 把 $cal(S)_M$ 映入 $cal(S)_(norm(c) M)$，除以正数 $M$ 则把 $cal(S)_M$ 归约为 $cal(S)_1$；模不超过 $1$ 的径向伸缩保持类不变。若 $cal(S)_M$ 非空则必有 $M >= 0$，特别地在原点有 $norm(f(0)) <= M$。常数函数 $1$ 属于 $cal(S)_1$；函数 $z |-> (1 - z)^(-1)$ 也属于 $cal(S)_1$，尽管它在边界点 $1$ 处有极点。系数一致有界的多项式亦然：若复多项式 $p$ 的各次系数模均不超过 $M$，则其取值函数属于 $cal(S)_M$。

论证用到圆盘上的共形映射与调和优函数。实参数 $a$（$abs(a) < 1$）给出单位圆盘的自同构 $w |-> (a - w) / (1 - a w)$，它保持圆盘并满足边界距离的畸变估计；Joukowsky 变换 $zeta |-> zeta + zeta^(-1)$ 在圆环上给出三圆插值；另有把 $bb(D)$ 映为右半圆盘、并将 $1$、$-1$、$0$ 分别送到 $1$、$0$、$sqrt(2) - 1$ 的共形映射，它在角点 $-1$ 附近是压缩的。对圆盘 $bb(D)(0, R_0)$ 上不恒为零的解析函数，每个开径向区间内都存在一个半径，使相应的圆周上没有零点；在这样的圆周上可应用 Poisson–Jensen 公式，得到 $log norm(f)$ 的调和优函数。

#theorem[内切圆周上 $log norm(f)$ 的平均][对 $r in [3/4, 1)$ 令 $A(r) = log(8 / (r (1 - r)))$。若 $f in cal(S)_1$，且闭圆盘 $overline(D)(z_0, r) subset.eq overline(D)(0, 1)$ 与单位圆周相切，则
$ (2 pi)^(-1) integral_0^(2 pi) log norm(f(z_0 + r e^(i theta))) dif theta <= A(r). $]

#proof[内切圆盘到单位圆周有一段显式的弦距下界，它控制 $1 - norm(z)$ 在该圆周上的下坠；把它代入增长条件并作 Poisson–Jensen 调和优函数，即得上述积分估计。]

#theorem[径向区间下界][存在绝对常数 $c_1, c_2 > 0$，使得对任意 $f in cal(S)_1$ 与任意 $b in (0, 1]$，有
$ norm(f(0))^(c_1 / b) <= e^(c_2 / b) sup_(x in [1 - b, 1 - b / 2]) norm(f(x)). $]

#proof[将 $f$ 沿径向作伸缩平移后，在平移圆盘上取无零点半径并应用 Poisson–Jensen 公式；在切于边界的角点附近用半圆盘共形映射与帐篷函数的 Poisson 积分，把小弧上的增长界与整体调和优函数拼接起来，得到所需的区间上确界下界。]

此界对衰减速度是精确的：对每个自然数 $n$，多项式 $f_n (z) = ((1 + z) / 2)^n$ 属于 $cal(S)_1$，满足 $norm(f_n (0)) = 2^(-n)$，而它在区间 $[1 - b, 1 - b / 2]$ 上的上确界也以同一指数速率衰减。对一般 $M$ 与满足 $norm(f(0)) = 1$ 的归一化函数，相应的不等式经伸缩化为区间 $[1 - 5a/4, 1 - a]$ 上的版本。

解析函数在圆盘内部的取值由其边界上的径向平均控制：$H^p (bb(D))$ 中的函数在每点的赋值有仅依赖于 $p$ 与该点模的精确上界，而边界径向平均给出范数；系数的幂权级数下界与 Abel 求和的核估计则为后面的乘子估计提供工具。

接下来转向单位圆盘上的 Hardy 空间 $H^p (bb(D))$ 与 Bergman 空间 $A^p (bb(D))$。若把多项式 $P$ 依其系数展开分别嵌入这两个空间，则对每个实数 $r >= 1$ 有收缩嵌入
$ norm(P)_(A^(2 r)) <= norm(P)_(H^r), $
特别地 $norm(P)_(A^4) <= norm(P)_(H^2)$；而 $A^2$ 中多项式的范数平方为 $sum_m norm(a_m)^2 / (m + 1)$。

#theorem[系数乘子不等式][设 $p >= 2$。存在只依赖于 $p$ 的常数 $C_p > 0$，使对任意 $n$ 与任意复数列 $c_1, dots, c_n$ 有
$ norm(sum_(k=1)^n c_k k^(1/p - 1/2) z^k)_(H^p) <= C_p sqrt(sum_(k=1)^n norm(c_k)^2). $]

对 Bergman 空间有平行的结论：对角乘子 $k^(2/p - 1/2)$ 把 $ell^2$ 有界地映入 $A^p (bb(D))$，即
$ norm(sum_(k=1)^n c_k k^(2/p - 1/2) z^k)_(A^p) <= C'_p sqrt(sum_(k=1)^n norm(c_k)^2), $
其中 $C'_p$ 只依赖于 $p$。在 $p = 4$ 的情形常数可取为 $1$：$norm(sum_(k=1)^n c_k z^k)_(A^4) <= sqrt(sum_(k=1)^n norm(c_k)^2)$。

#proof[$p = 2$ 的 Hardy 情形即 Parseval 恒等式，$p = 2$ 的 Bergman 情形由单项式正交性直接给出；一般情形结合单项式范数的计算与上述收缩嵌入得到。]

#remark[][两个乘子不等式都对有限和成立，并由此经完备化延拓到整个 $ell^2$；其逐点多项式形式与按指标集写出的变体给出同样的界。]

== 单位圆盘上的函数空间

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘，记 $dif A(z) = pi^(-1) dif x dif y$ 为其上的归一化面积测度。本节讨论由面积积分或径向平均定义的圆盘函数空间，并给出它们的 Hilbert 结构、再生核、算子与对偶。

#definition[圆盘函数空间][
设 $1 <= p < infinity$。Bergman 空间 $A^p(bb(D))$ 由 $bb(D)$ 上全纯且满足
$ norm(f)_(A^p)^p = integral_(bb(D)) abs(f(z))^p dif A(z) < infinity $
的函数组成；调和 Bergman 空间 $b^p(bb(D))$ 把全纯条件换成调和；Dirichlet 空间 $D^p(bb(D))$ 由全纯且 $f' in A^p$ 的函数组成，范数为 $norm(f)_(D^p) = lr(( abs(f(0))^p + norm(f')_(A^p)^p ))^(1/p)$；Hardy 空间 $H^p(bb(D))$ 由全纯且径向平均
$ M_p(f, r) = integral_(bb(T)) abs(f(r e^(i theta)))^p dif theta $
在 $0 <= r < 1$ 上一致有界的函数组成，范数取这些平均的上确界。Bloch 空间 $cal(B)(bb(D))$ 由使 $lr((1 - abs(z)^2)) abs(f'(z))$ 在 $bb(D)$ 上一致有界的全纯函数组成，范数为 $abs(f(0))$ 与该上确界之和；$"BMOA"(bb(D))$ 由全纯且
$ sup_(a in bb(D)) norm(f(phi_a (z)) - f(a))_(H^2) < infinity $
的函数组成，其中 $phi_a(z) = (a - z)/(1 - overline(a) z)$ 为圆盘的 Möbius 对合。
]

这些空间都是完备的：$A^p$、$b^p$、$D^p$、$H^p$ 与 Bloch 空间是 Banach 空间，而实值调和 Hardy 空间 $h^p$（$0 < p < infinity$）是完备的 F-空间，其收敛蕴含局部一致收敛。每个空间中的元素都在 $bb(D)$ 上由其 Taylor 级数表示，各阶 Taylor 系数泛函与内点处的点值泛函都是连续的。

#theorem[Bergman 空间的点值估计][
对任意 $f in A^p(bb(D))$ 与 $z in bb(D)$，有
$ abs(f(z)) <= (1 - abs(z)^2)^(-2/p) norm(f)_(A^p) $，
且常数 $1$ 是最佳的。径向膨胀 $f(z) mapsto f(r z)$（$0 <= r <= 1$）是 $A^p(bb(D))$ 上的压缩算子，并在 $r -> 1^-$ 时强连续，因而多项式在 $A^p(bb(D))$ 中稠密。
]
#proof[对以 $z$ 为中心的伪双曲圆盘使用全纯函数的积分平均值公式，再结合单叶全纯映射的换元不等式；取适当的核函数可知常数不可改进。圆平均的单调性给出径向膨胀的压缩性。]

#theorem[$A^2(bb(D))$ 的再生核与投影][
以面积积分定义内积，则 $lr(\{ sqrt(n + 1) z^n \})_(n >= 0)$ 是 $A^2(bb(D))$ 的标准正交 Hilbert 基，Taylor 系数 $a_n$ 满足
$ norm(f)_(A^2)^2 = sum_(n=0)^infinity abs(a_n)^2 / (n + 1) $。
Bergman 核 $K(z, w) = (1 - overline(z) w)^(-2)$ 给出再生元：$lr(chevron.l K_z, f chevron.r) = f(z)$，且 $norm(K_z) = (1 - abs(z)^2)^(-1)$。到全纯子空间上的正交投影 $P$ 是自伴的幂等算子，并有积分表示
$ (P f)(z) = integral_(bb(D)) f(w) / (1 - z overline(w))^2 dif A(w) $。
]
#proof[单项式的正交性由极坐标下的积分直接算出；再生性质先对多项式验证，再用稠密性取极限。投影由闭子空间上的正交投影给出，积分公式则由核的范数收敛展开逐项积分得到。]

#theorem[Dirichlet 空间的分解与点值估计][
映射 $f mapsto (f(0), f')$ 是 $D^p(bb(D))$ 到 $bb(C) times A^p(bb(D))$ 的等距同构；在闭子空间 $D_0^p = lr(\{ f in D^p | f(0) = 0 \})$ 上，求导是到 $A^p(bb(D))$ 的等距同构。算子 $J f(z) = (z f(z))'$ 给出 $D^p(bb(D))$ 与 $A^p(bb(D))$ 之间的有界线性同构。点值估计随 $p$ 分为三种情形：$p < 2$ 时有 $abs(f(z)) <= C (1 - abs(z)^2)^(1 - 2/p) norm(f)$；$p = 2$ 时有 $abs(f(z)) <= (1 + sqrt(log(1/(1 - abs(z)^2)))) norm(f)$；$p > 2$ 时点值泛函一致有界。幂函数 $(1 - z)^(-s)$ 属于 $D^p(bb(D))$ 当且仅当 $s = 0$ 或 $s$ 的实部小于 $2/p - 1$。
]
#proof[等距同构由 $f(z) = f(0) + integral_0^z f'(w) dif w$ 得到。三种点值估计分别来自导数的 Bergman 点值估计、Parseval 恒等式与 Cauchy–Schwarz 不等式，以及嵌入 $D^p arrow.r.hook A^p$。幂函数的判别归结为 $(1 - z)^(-s-1)$ 的面积可积性。]

#theorem[Bloch–Bergman 对偶][
配对
$ lr(chevron.l f, g chevron.r) = integral_(bb(D)) overline(W f(z)) g(z) dif A(z), quad W f(z) = (1 - abs(z)^2)(2 f(z) + z f'(z)) $
给出 Bloch 空间 $cal(B)(bb(D))$ 与 $A^1(bb(D))$ 的连续对偶之间的反线性同构，两边的范数只相差绝对常数。在单项式上，配对化为
$ lr(chevron.l f, z^n chevron.r) = overline(a_n)/(n + 1) $，
其中 $a_n$ 是 $f$ 的第 $n$ 个 Taylor 系数；点值泛函在此同构下的原像正是 Bergman 核。
]
#proof[权函数 $W f$ 一致有界，故配对连续；由单项式配对公式与 Bergman 核的点态估计可构造连续逆，并得到两侧的范数界。]

#theorem[Hardy 空间上的复合算子][
设 $phi$ 为 $bb(D)$ 的全纯自映射，则 $C_phi f(z) = f(phi(z))$ 是 $H^p(bb(D))$ 上的有界算子，且
$ (1 - abs(phi(0))^2)^(-1/p) <= norm(C_phi) <= ((1 + abs(phi(0)))/(1 - abs(phi(0))))^(1/p) $。
特别地，$phi(0) = 0$ 时 $norm(C_phi) = 1$。此外，当 $1 < p < infinity$ 时 $H^p(bb(D))$ 一致凸，因而自反。
]
#proof[上界由全纯函数的次调和平均值不等式与 $phi(0)$ 处的偏差估计得到；下界由单位范数的试验函数 $(1 - abs(a)^2)^(1/p) (1 - overline(a) z)^(-2/p)$ 给出。一致凸性来自 Clarkson 型不等式。]

在 Hardy 空间一侧，Szegő–Cauchy 核 $k_w(z) = (1 - overline(w) z)^(-1)$ 属于每个 $H^p(bb(D))$，其线性张成在 $H^p(bb(D))$ 中稠密；在 $p = 2$ 时它在单位圆周上给出再生性质。调和情形有平行的理论：$b^2(bb(D))$ 分解为 $z A^2(bb(D))$ 与反全纯部分 $overline(A^2(bb(D)))$ 的正交直和，其再生核为 $K(z, w) + K(w, z) - 1$。调和 Hardy 空间上的归一化调和共轭在各自拓扑下是连续的，这一结论既可由 Borel–Carathéodory 估计得到，也可由同心圆盘上的 Parseval 等距得到。上述结果的基础是圆盘上的次调和平均值不等式及其对导数的相应形式。

在 $A^2(bb(D))$ 上，以本性有界函数为符号的 Toeplitz 算子满足 $norm(T_phi) <= norm(phi)_infinity$，其伴随为 $T_(overline(phi))$；若符号在边界附近消失，则 $T_phi$ 是紧算子。归一化 Bergman 核沿趋近边界的网弱收敛于零，故恒等算子不是紧的。

在带权 Bergman 空间 $A_alpha^p(bb(D))$ 上，当 $1 < alpha + 2 < p$ 时，Hilbert 矩阵算子
$ (cal(H) f)(z) = integral_0^1 f(t)/(1 - t z) dif t $
是有界算子，并可表示为加权复合算子族 $T_t$ 的积分；幂函数 $(1 - z)^(-gamma)$ 在 $gamma$ 趋于 $(alpha + 2)/p$ 时范数发散，由此得到下界 $pi / sin((alpha + 2) pi/p) <= norm(cal(H))$。复合算子在 $D^2(bb(D))$ 上的有界性则由广义计数函数给出的换元公式刻画。

最后，$"BMOA"(bb(D))$ 连续嵌入 $H^2(bb(D))$，并满足导数界 $lr((1 - abs(a)^2)) abs(f'(a)) <= norm(f)$ 与内部的对数增长估计；径向膨胀在 $"BMOA"$ 上是压缩的，加权 Carleson 嵌入与 Fefferman 的 $H^1$–$"BMOA"$ 配对不等式均成立。

== 整函数环、指数多项式与区域 Hardy 空间

设 $cal(O)(bb(C))$ 为全平面全纯函数构成的交换 $bb(C)$-代数，对整函数 $f$ 记 $o(f,a)$ 为它在 $a$ 处的消失阶。整函数可逆当且仅当无处为零，此时它形如 $e^g$；而 $g divides f$ 当且仅当对一切 $z$ 有 $o(g,z) <= o(f,z)$。非零整函数的零点集闭且离散。

#theorem[Helmer 定理][
两个整函数互素当且仅当零点集不交；此时存在整函数 $u, v$ 使 $u f + v g = 1$。任意两个整函数生成的理想是主理想，其生成元在 $z$ 处的消失阶为 $o(f,z)$ 与 $o(g,z)$ 中的较小者。
]

#proof[按重数提出公因子以化为无公共零点的情形，再构造 Bézout 恒等式。]

于是 $cal(O)(bb(C))$ 是整闭的 Bézout 整环：给定被 $o(f,z)$ 逐点控制的重数函数，可把 $f$ 分解为 $f = d q$ 使 $o(d,z)$ 恰为该重数函数。其不可约元恰是与某个 $z - a$ 相伴的整函数，不可约与素等价；但该环不是 Noether 环，也不是唯一分解整环。

#theorem[Weierstrass 除子实现与整插值][
设重数函数 $m : bb(C) -> bb(N)$ 的支集闭且离散，则存在非零整函数 $f$ 使 $o(f,z) = m(z)$。特别地，每个闭离散集是某个非零整函数的单零点集；对任意序列 $a : bb(Z) -> bb(C)$，存在整函数 $f$ 使 $f(k) = a(k)$，且在每个 $a(k) != 0$ 时可取 $f$ 无处为零。
]

证明依赖初等因子的偏差估计与在紧集上一致收敛的典范乘积，插值部分再由除子实现与 Bézout 恒等式得到。赋予紧开拓扑后，$cal(O)(bb(C))$ 成为 Fréchet 代数，其中的收敛等价于在每个闭圆盘上的一致收敛，多项式稠密；仿射复合算子、平移算子与求导算子均连续，求导与平移交换，并以在 $0$ 处取零的原函数算子为连续右逆。

#definition[指数多项式][
称 $f : bb(C) -> bb(C)$ 为阶不超过 $q$ 的指数多项式，若存在 $P_i, Q_i in bb(C)[X]$，$op("deg") Q_i <= q$，使 $f(z) = sum_i P_i(z) e^(Q_i(z))$。它们构成对求导封闭的 $bb(C)$-子代数，$q = 0$ 时恰为多项式函数。
]

每个指数多项式有支集由在 $0$ 处消失的多项式组成的唯一规范表示，由此得到精确阶 $q_f$、$q$ 次频率集 $Omega_q(f)$ 以及分解
$ f(z) = F_0(z) + sum_(w in Omega_q(f)) F_w(z) e^(w z^q) $，
其中 $F_w$ 的阶不超过 $q - 1$，且在频率集不含 $0$ 时分解唯一；求导保持精确阶与频率集。阶不超过 $1$ 的指数多项式有同阶原函数；无处为零的指数多项式形如 $e^Q$；而 $z mapsto e^(e^z)$ 不是指数多项式。若整函数 $M_w$ 的 Nevanlinna 特征为 $o(r^q)$ 而 $sum_(w in W) M_w(z) e^(w z^q) = 0$ 恒成立，则所有 $M_w = 0$，这是 Borel–Nevanlinna 线性无关性定理。对有限集 $W$，令 $h_W(theta) = max_(w in W) op("Re")(overline(w) e^(i theta))$，并令 $C(op("co")(W)) = integral_0^(2 pi) h_W(theta) dif theta$ 为其凸包的周长；它非负，且为正当且仅当 $W$ 含两个不同的点。

#theorem[Steinmetz 渐近][
设 $q >= 1$，$f$ 为非零的阶不超过 $q$ 的指数多项式，$W_q^0(f) = lr(\{ 0 \}) union overline(Omega_q(f))$。则
$ T(r,f) = C(op("co")(W_q^0(f)))/(2 pi) r^q + o(r^q) $，$ N(r,0;f) = C(op("co")(overline(Omega_q(f))))/(2 pi) r^q + o(r^q) $；
特别地，$f$ 的 Nevanlinna 阶等于其精确指数阶。
]

#proof[在避开零点的圆上作 Blaschke–Poisson 分解，结合角分离与 Markov 小模估计，得到 $log norm(f)$ 与主项之差的圆周平均为 $o(r^q)$。]

沿避开有限平局集的射线，非零指数多项式有模的下界与对数导数的上界，并存在开爆破扇形。

在单位圆盘上，Hardy–Littlewood 径向极大定理给出：对每个 $0 < p < infinity$ 存在常数 $C$，使全纯函数 $f$ 的径向极大函数 $M_(upright("rad")) f(theta) = sup_(0 < r < 1) norm(f(r e^(i theta)))$ 的 $p$ 次幂的圆周积分被 $f$ 的 Hardy 范数的 $p$ 次幂控制。次调和函数满足圆均值不等式，且这一性质在全纯拉回下保持。

对平面区域 $W$，令 $N_p(W)$ 为圆盘 Hardy $p$-范数在所有从单位圆盘到 $W$ 的全纯双射上的下确界；$p > 0$ 且此下确界有限时，称 $W$ 容许 $H^p(W)$。在单连通真区域上，这等价于每个这样的双射属于圆盘 Hardy 空间，也等价于 $w mapsto norm(w)^p$ 在 $W$ 上有调和优超。

称 $W$ 关于 $a$ 为阶 $sigma$ 的螺旋状集，若对 $z in W$ 与 $t <= 0$ 总有 $a + (z - a) e^(t e^(-i sigma)) in W$；$sigma = 0$ 时为星形集。阶 $abs(sigma) < pi/2$ 且含中心的螺旋状集可缩，因而单连通。记 $cal(A)_(r,W)$ 为圆 $abs(z) = r$ 上含于 $W$ 的圆弧长度的最大者，$cal(A)_W$ 为其对 $r > 0$ 的下确界；螺旋状集的 $cal(A)_(r,W)$ 关于 $r$ 反单调并趋于 $cal(A)_W$，有界集的 $cal(A)_W$ 为 $0$。Hansen 定理断言：开、单连通的真区域若关于 $0$ 为阶 $abs(sigma) < pi/2$ 的螺旋状集，则对 $p > 0$ 它容许 $H^p(W)$ 当且仅当 $p cal(A)_W < pi$；含 $0$ 时单连通性自动成立。作为对照，有界单连通区域对一切 $p > 0$ 容许 $H^p$，任意单连通真区域在 $p < 1/2$ 时成立，而张角为 $alpha$ 的角域恰在 $p < pi/alpha$ 时成立。

== 指数型整函数、Herglotz 变换与 Fuchsian 群

设 $f$ 为整函数，圆周最大模记作 $M(r) = max_(abs(z) = r) abs(f(z))$。其增长阶与指数型分别为
$ rho(f) = op("limsup")_(r -> infinity) frac(log log M(r), log r), quad tau(f) = op("limsup")_(r -> infinity) frac(log M(r), r), $
其中对数内的量均以 $1$ 截断。有限指数型等价于存在 $C, a > 0$ 使 $abs(f(z)) <= C e^(a abs(z))$；有限型蕴含 $rho(f) <= 1$，而 $rho(f) < 1$ 蕴含 $tau(f) = 0$。指数型在平移、反射与乘以非零常数下不变，对加法次可加，求导不使型增大。$z mapsto e^(zeta z)$ 的型为 $abs(zeta)$，$e^(z^2)$ 的阶为 $2$ 而型为无穷，多项式的型为 $0$。$f$ 的 Borel–Laplace 变换是
$ cal(B) f(zeta) = sum_(k = 0)^infinity frac(f^((k))(0), zeta^(k + 1)). $

#theorem[Cauchy–Borel 反演与 Whittaker 公式][设 $f$ 为整函数。当 $abs(zeta) > tau(f)$ 时上述级数绝对收敛且在闭圆盘外一致收敛，故 $cal(B) f$ 在该区域上全纯；对任意 $r > tau(f)$ 与 $z in bb(C)$，
$ f(z) = frac(1, 2 pi i) integral.cont_(abs(zeta) = r) e^(zeta z) cal(B) f(zeta) dif zeta. $
此外对任意中心 $z_0$ 有 $ tau(f) = op("limsup")_(n -> infinity) abs(f^((n))(z_0))^(1/n). $]

#definition[外 Herglotz 变换][设 $f$ 在单位圆上可积，记 $c_k(f)$ 为其第 $k$ 个 Fourier 系数。对 $abs(z) > 1$ 令
$ cal(H) f(z) = frac(1, 2 pi) integral_0^(2 pi) f(e^(i theta)) frac(z + e^(i theta), z - e^(i theta)) dif theta. $]

#theorem[Privalov 正则性与实部恢复][设 $f$ 为单位圆上 Hölder 指数为 $alpha in (0, 1)$ 的函数。则 $cal(H) f$ 在 $abs(z) > 1$ 上全纯，并有 Laurent 展开
$ cal(H) f(z) = c_0(f) + 2 sum_(k = 1)^infinity c_(-k)(f) z^(-k). $
它连同其边界积分值连续延拓到 $abs(z) >= 1$，延拓在圆周上仍为 $alpha$-Hölder 的，非切向逼近与上确界均受仅依赖于 $alpha$ 的常数控制；若 $f$ 取实值，则延拓在圆周上的实部恰为 $f$。]

#proof[全纯性由对参数求导得到，展开式由核的级数展开逐项积分得到；边界估计来自对奇异核的 Privalov 分解，实部恢复则因为核的实部正是 Poisson 核。]

切向求导与 $cal(H)$ 交换，各阶复导数连续延拓到闭圆盘外并满足一致的 $C^(kappa, alpha)$ 型估计；经 $z mapsto 1/z$ 可得单位圆盘内的对应变换及其边界正则性。单边 Dirichlet 核的 $L^1$ 范数为 $O(log (M + 2))$，由此得到 Laurent 多项式边界值的对数上界。

称复多项式 $P$ 为复 Hurwitz 稳定的，若 $P != 0$ 且其一切根的实部为负；实多项式与实矩阵的相应概念要求一切复根或特征值的实部为负，稳定的首一系数数组成开集。将 $P(i X)$ 唯一地写成 $F(X) - i G(X)$，其中 $F, G$ 为实多项式，并反复作 Euclid 约化 $(F, G) mapsto (G, -R)$，$R$ 为 $F$ 除以 $G$ 的余式。

#theorem[Frank 约化与 Routh–Hurwitz 判据][首一复多项式 $P$ 复 Hurwitz 稳定，当且仅当上述约化中出现的全部对角主元为正；不借助除法的行列式递推给出同样的主元。若 $p$ 为 $n$ 次首一实多项式，则 $p$ 稳定当且仅当其 Hurwitz 行列式 $Delta_1, dots, Delta_n$ 全为正。]

#proof[依据是 Hermite–Biehler 交错定理：稳定性等价于 $F$ 与 $G$ 的实根交错，也等价于 Wronskian 在实轴上严格为正；每步约化保持交错性并使次数降一，主元的正性逐次累积即为稳定性。实系数情形下主元与 Hurwitz 行列式满足降阶恒等式，由此得到后一断言。]

由此可得二、三、四次多项式的显式系数判据，实系数特例回到经典的 Routh–Hurwitz 条件。对复矩阵 $M$，稳定性等价于其特征多项式稳定，于是齐次方程 $x'(t) = M x(t)$ 的解指数衰减，仿射方程 $x'(t) = M x(t) + u$ 的解指数收敛到唯一的平衡点。

最后考虑上半平面 $cal(H)$ 上的 Fuchsian 群。其双全纯自同构恰为 $"PSL"(2, bb(R))$ 的 Möbius 作用；$bb(C)$ 上无不动点的单射全纯自映射是平移，故自由作用的两个双全纯自同构必交换。Schwarz–Pick 原理给出双曲距离、导数与双曲面积的不增性。映射 $z mapsto exp(-2 pi i log z / log a)$ 把扇形覆盖到圆环；若全纯自映射把伸缩 $z mapsto e^(pi / M) z$ 共轭为 $g$，则 $g$ 的平移长度不超过 $pi / M$，若这对一切 $M$ 成立，则 $g$ 的提升满足 $abs(op("tr") A) <= 2$。由 $mat(delim: "(", 1, 2; 0, 1)$ 与 $mat(delim: "(", 1, 0; 2, 1)$ 的射影像生成的 Sanov 子群自由生成秩二自由群，无挠、离散且余有限；更一般地，离散无挠子群中任意两个不交换元素自由生成秩二自由子群。

称子群 $Gamma$ 为初等的，若它在 $cal(H)$ 或理想边界上有有限轨道。离散群为初等的当且仅当它有有限指数的循环子群，无挠时即循环群本身。非初等子群恰含两个理想不动点集不相交的双曲元素，余有限 Fuchsian 群皆非初等。记 $cal(L)(Gamma)$ 为双曲元素平移长度所成的长度谱；平移长度由 $abs(op("tr") A) = 2 cosh(ell / 2)$ 决定，故 $e^(ell / 2)$ 在射影迹域上整。非初等子群的长度谱生成的加法子群在 $bb(R)$ 中稠密，因而长度谱不可能含于任何循环加法子群，初等双曲循环群给出反例。

#theorem[Mess 刚性定理][设 $Gamma$ 为非初等、凸紧且极限集为第二类的 Fuchsian 群，这里凸紧是指存在非空闭的测地凸不变集，其上的作用余紧。则保持 $Gamma$ 的双曲轴集合的子群 $"autAxes"(Gamma)$ 离散，且 $Gamma$ 在其中指数有限；任何两个轴集合相同的此类群彼此可公度。]

#proof[边界测地线局部有限且两两超平行，其公垂线足给出保轴群的离散轨道；再由凸紧性提供的紧集覆盖得到有限指数，最后由轴集合的相同推出两个群互相包含有限指数子群。]

== 增长阶、Hadamard 分解与半平面 Hardy 空间

亏格为 $p$ 的 Weierstrass 初等因子指 $E_p(z) = (1 - z) exp(z + frac(z^2, 2) + dots.c + frac(z^p, p))$，其中 $p = 0$ 时取 $E_0(z) = 1 - z$；它的对数导数是 $frac(z^p, z - 1)$。在 $norm(z) <= 1/4$ 上有 $exp(-8 norm(z)^(p+1)) <= norm(E_p(z))$，在全平面上有指数幂上界，并且复共轭与 $E_p$ 可交换。

#definition[规范除子与规范乘积][设 $D : bb(C) -> bb(N)$。若 $D(0) = 0$，且对每个 $R > 0$ 集合 $lr(\{ rho in bb(C) | D(rho) != 0 and norm(rho) <= R \})$ 有限，则称 $D$ 为规范除子。对非负整数 $p$ 与规范除子 $D$，定义亏格 $p$ 的规范乘积为 $ P_(p, D)(z) = product_(rho in "supp" D) E_p lr((frac(z, rho)))^(D(rho)) $。]

整函数 $f$ 的非零零点除子 $D_f$（在原点取零，其余点取 $f$ 的解析消失阶）总是规范除子。若 $D$ 满足 $sum_(rho) D(rho) norm(rho)^(-(p+1)) < infinity$，则 $P_(p, D)$ 是整函数，且它在每点的消失阶恰为 $D$ 在该点的值；若 $p <= r <= p + 1$ 且 $sum_(rho) D(rho) norm(rho)^(-r) < infinity$，则 $P_(p, D)$ 的增长阶不超过 $r$。Dupuy–Levin 的最小模定理给出规范乘积在适当圆周上的模的下界。

#theorem[Levin 最小模定理][设 $R > 0$，$f$ 在圆盘 $norm(z) <= 2 e R$ 上全纯，$f(0) = 1$，且在该圆盘上 $norm(f(z)) <= M$（$M >= 1$）。则对任意 $delta in (0, 1)$，存在半径 $r > (1 - delta) R$，使 $f$ 在圆周 $norm(z) = r$ 上的模有仅依赖于 $M$ 与 $delta$ 的正下界。]

#proof[把 $f$ 写成零点多项式与无零点因子的乘积。先取一个避开全部零点模长的圆周，使零点多项式在该圆周上有一致下界，这由有限乘积的径向下界保证；再用最大模原理估计无零点因子。整函数的情形是其特例。]

增长阶一侧的工具是 Hadamard 三线定理：若 $f$ 在竖直带 $a < op("Re") z < b$ 内全纯、在闭带上连续且有界，并令 $M(sigma) = sup_t norm(f(sigma + i t))$，则 $log M$ 是 $sigma$ 的凸函数，因而 $ log M((1 - theta) a + theta b) <= (1 - theta) log M(a) + theta log M(b) $。三圆定理给出同心圆最大模关于 $log r$ 的对数凸性。Phragmén–Lindelöf 原理把有界性假设放宽为亚临界双指数增长或多项式增长。指数函数 $z |-> exp(alpha z)$ 在三线不等式中取等号，$exp(exp(-i z))$ 在带 $(-pi/2, pi/2)$ 上表明双指数阈值是临界的，而 Laurent 单项式 $(z - c)^k$ 在三圆不等式中取等号。

记 $M_f(r) = sup_(norm(z) = r) norm(f(z))$。非恒定整函数满足 $M_f(r) -> infinity$，有限阶整函数的增长阶由 $ rho(f) = op("limsup")_(r -> infinity) frac(log log M_f(r), log r) $ 给出。

#theorem[Hadamard 分解定理][设 $f$ 为非零整函数，增长阶不超过 $rho >= 0$。则存在次数不超过 $floor(rho)$ 的复多项式 $P$，使 $ f(z) = z^m exp(P(z)) P_(floor(rho), D_f)(z) $，其中 $m$ 是 $f$ 在原点的消失阶，$D_f$ 是 $f$ 的非零零点除子。]

#proof[由 Borel–Carathéodory 定理与 Cauchy 估计，若 $exp(H)$ 的增长阶不超过 $rho$，则 $H$ 是次数不超过 $floor(rho)$ 的多项式。去掉原点的零点因子后所得整函数无零点，故为某个多项式的指数；零点的倒数幂可和性保证相应规范乘积为整函数且消失阶与 $f$ 一致。取商即得分解。]

分解中零点部分由 $D_f$ 唯一确定，而指数因子在相差整指数的意义下唯一；限制到多项式指数时分解唯一。增长阶为零的例子是多项式，增长阶为 $3$ 的无零点例子是 $exp(z^3)$。当增长阶不超过 $1$ 时，对数导数有部分分式展开：存在常数 $B$，使在 $f(s) != 0$ 处 $ frac(f'(s), f(s)) = B + frac(m(0), s) + sum_(rho != 0) m(rho) lr((frac(1, s - rho) + frac(1, rho))) $，求导后 $ (frac(f', f))'(s) = -frac(m(0), s^2) - sum_(rho != 0) frac(m(rho), (s - rho)^2) $，这里 $m(rho)$ 是零点重数。

现在转向右半平面 $bb(C)_+ = lr(\{ s | op("Re") s > 0 \})$。若 $F$ 在其上全纯，且竖直积分 $integral_(-infinity)^infinity norm(F(x + i omega))^2 dif omega$ 对 $x > 0$ 一致有界，则 $F$ 是某个唯一的 $sigma in L^2(0, infinity)$ 的单侧 Laplace 变换，从而给出 $L^2(0, infinity)$ 与 $H^2(bb(C)_+)$ 的等距同构；这一条件只依赖于 $F$ 在半平面内的取值，并对加法、数乘与有界全纯乘子封闭。每个 $F in H^2(bb(C)_+)$ 有典范延拓 $tilde(F)$，它在虚轴上几乎处处等于其边界 $L^2$ 类，并满足 $ norm(F)^2 = frac(1, 2 pi) integral_(-infinity)^infinity norm(tilde(F)(i omega))^2 dif omega $ 以及 Cauchy 再生公式 $ F(s) = frac(1, 2 pi) integral_(-infinity)^infinity frac(tilde(F)(i omega), s - i omega) dif omega $；Poisson 公式是其相应的实部表示。再生核 $k_w(s) = frac(1, s + overline(w))$ 满足 $norm(k_w)^2 = frac(1, 2 op("Re") w)$，其线性张成在 $H^2(bb(C)_+)$ 中稠密，而规范化再生核在 $op("Re") w -> 0$ 时弱收敛于零。

#definition[半平面 Carleson 测度][对 $t in bb(R)$ 与 $L > 0$ 令 $ Q_(t, L) = lr(\{ s in bb(C) | 0 <= op("Re") s <= 2 L and t - L <= op("Im") s <= t + L \}) $。若 Borel 测度 $mu$ 在闭右半平面之外为零，且对一切 $t$ 与 $L > 0$ 有 $mu(Q_(t, L)) <= 2 C L$，则称 $mu$ 为常数 $C$ 的半平面 Carleson 测度。]

#theorem[Carleson 嵌入定理][设 $mu$ 是支撑在闭右半平面上的 Borel 测度。则 $mu$ 是半平面 Carleson 测度，当且仅当存在常数 $K$，使对一切 $F in H^2(bb(C)_+)$ 有 $ integral_(bb(C)) norm(tilde(F)(s))^2 dif mu(s) <= K norm(F)^2 $。]

#proof[正向把测度分成虚轴上的边界部分与其余部分：前者被常数倍的弧长测度控制，后者按 Carleson 方块分解并用再生核估计。反向取规范化的再生核作试验函数，由它在方块上的积分下界推出方块测度的估计。]

若对每个 $epsilon > 0$ 存在 $r in (0, 1)$，使凡是中心 $L + i t$ 落在 $lr(\{ z in bb(C)_+ | op("Re") z < r or 1/r < norm(z) \})$ 中的方块都满足 $mu(Q_(t, L)) <= 2 epsilon L$，则称 $mu$ 为消失 Carleson 测度；这等价于对每个 $epsilon > 0$ 存在紧集 $K$，使 $mu(bb(C) without K) < epsilon$。消失测度都是 Carleson 测度。

#theorem[紧性刻画][半平面 Carleson 测度 $mu$ 的 Carleson 嵌入 $H^2(bb(C)_+) -> L^2(mu)$ 是紧算子，当且仅当 $mu$ 是消失 Carleson 测度。]

#proof[必要性利用规范化再生核在虚轴附近的弱消失性；充分性先在紧集上得到紧嵌入，再由紧集外的测度任意小控制尾项。]

虚轴上的弧长测度是 Carleson 测度但不是消失的，其嵌入有界而不紧；内点处的 Dirac 测度是消失的；面积测度限制在闭右半平面上不是 Carleson 测度，因为方块的面积 $4 L^2$ 随 $L$ 二次增长。最后，半平面 Blaschke 序列是满足 $sum_i frac(op("Re") z_i, 1 + norm(z_i)^2) < infinity$ 的点列，相应的规范 Blaschke 因子之积局部一致收敛，并在 $H^2(bb(C)_+)$ 中实现给定的零点；Smirnov 类 $N^+(bb(C)_+)$ 对代数运算与有界全纯乘子封闭，其中边界值属于 $L^2$ 的函数必属于 $H^2(bb(C)_+)$，并由此得到唯一性。

== 半平面上的 Hardy 空间与多项式稳定性

设 $sigma_0, D in bb(R)$ 且 $D > 0$，记右半平面 $H_(sigma_0) = lr(\{ s in bb(C) | sigma_0 < "Re" s \})$。映射 $z |-> sigma_0 + D (1 - z)/(1 + z)$ 把单位圆盘双全纯地映到 $H_(sigma_0)$，其逆为 $s |-> (D - (s - sigma_0))/(D + (s - sigma_0))$。相应的 Poisson 核 $P_D (t) = D / (pi (D^2 + t^2))$ 是 $bb(R)$ 上的概率密度，并通过变量替换与圆周上的归一化测度相联系；其短区间上的积分可由泊松加权的整体积分控制，由此得到双曲正切级数式的逐步离散化与数值界。

#definition[右半平面 Hardy 类][ 称 $(F, f)$ 属于横坐标 $sigma_0$ 处的 Hardy 类，若 $F$ 在 $H_(sigma_0)$ 上全纯，$f$ 几乎处处可测，且当 $epsilon -> 0^+$ 时切片 $t |-> F(sigma_0 + epsilon + i t)$ 的平方范数在每个紧区间上平均收敛于 $f$，同时这些切片的平方积分在 $epsilon > 0$ 上一致有界。]

该类对边界函数的几乎处处修改、竖直平移封闭；把横坐标严格增大时，边界迹变为光滑的全纯函数。衰减指数 $s |-> exp(-(s - sigma_0))$ 属于此类，而无界的线性函数不属于此类。

#theorem[切片的一致有界性][ 若 $(F, f)$ 属于横坐标 $sigma_0$ 处的 Hardy 类，则对每个 $epsilon > 0$，$F$ 在闭半平面 $lr(\{ s | sigma_0 + epsilon <= "Re" s \})$ 上有界。]

#proof[由切片平方积分的一致界、均值性质与水平方向的局部控制推出。]

借助 Cayley 变换把 $F$ 拉回单位圆盘 Hardy 空间，可得边界唯一性：若 $f$ 在一个正测度集上为零，则 $F$ 恒为零；特别地，在非空开区间上为零已足够。反之，若 $F$ 不恒为零，则 $f$ 几乎处处非零，并且成立 Szegő–Jensen 型对数积分不等式，把 $log norm(f(t))$ 的泊松加权积分与 $F$ 在内点处的非零值联系起来。对数正部的变分估计由 $u |-> (1/2) log^+ u$ 的最小凹上界与对偶变分不等式给出。

上半平面 $Pi_+ = lr(\{ z in bb(C) | 0 < "Im" z \})$ 上的 Hardy 空间 $H^2(Pi_+)$ 由全纯且
$ norm(f)^2 = sup_(y > 0) integral_(bb(R)) norm(f(x + i y))^2 dif x < infinity $
的函数组成。

#theorem[$H^2(Pi_+)$ 的内点估计][ 对 $f in H^2(Pi_+)$、$z in Pi_+$ 及 $n in bb(N)$，有
$ norm(f(z)) <= 2 norm(f) / (sqrt(pi) sqrt("Im" z)) $，
$ norm(f^((n))(z)) <= (2^(n + 3/2) n! norm(f))/(sqrt(pi) ("Im" z)^(n + 1/2)) $。
此外，$f$ 在任何水平带状区域中当 $abs("Re" z) -> infinity$ 时趋于零。]

#proof[对以 $z$ 为中心、落在 $Pi_+$ 内的圆盘应用 Cauchy 公式与 Poisson 核的积分估计。]

在竖直半带状区域上，成立 Phragmén–Lindelöf 型最大模原理：若全纯函数在两条竖直边界射线与水平底边上受控，且沿竖直方向的增长为 $O(exp(B exp(K abs("Im" z))))$，其中 $K < pi/(b - a)$，则它在整个区域上受同一界控制；下方的半带状区域、消失原理与唯一性原理由对称性得到。

对 $alpha > -1$，右半平面上的加权 Bergman 空间 $cal(A)^2_alpha$ 由全纯且关于测度 $pi^(-1) ("Re" z)^alpha dif x dif y$ 平方可积的函数组成。点值泛函连续，并满足
$ norm(f(z))^2 <= 4 max(2^alpha, (2/3)^alpha) ("Re" z)^(-(alpha + 2)) norm(f)^2 $，
竖直直线上的平方积分亦受相应控制。Laplace 变换给出它与 $L^2((0, infinity), dif mu_alpha)$ 的等距同构，其中 $dif mu_alpha (t) = Gamma(alpha+1)/(2^alpha t^(alpha+1)) dif t$，并由此得到显式的再生核；对数坐标变换又把它与 $L^2(bb(R))$ 等距地联系起来。

上半平面的 Bloch 空间 $B_infinity(Pi_+)$ 由全纯且半范数 $sup_(z in Pi_+) ("Im" z) norm(f'(z))$ 有限的函数组成，配以范数 $norm(f(i)) +$ 该半范数后成为复 Banach 空间，点值与导数值泛函均连续。有界全纯函数连续地嵌入其中，范数不超过其上界的 $3$ 倍。若全纯函数沿实轴每一点的上半平面极限为零，或在整个 $Pi_+$ 上被 $M sqrt("Im" z)$ 控制，则它恒为零。

对全纯符号 $g$，Volterra 型算子由
$ (J_g f)(z) = integral_0^1 f((1-t) z_0 + t z) g'((1-t) z_0 + t z)(z - z_0) dif t $
定义，并满足分部积分恒等式 $J_g f + I_g f = g f - f(z_0) g(z_0)$。$J_g$ 与 $I_g$ 从 $H^2(Pi_+)$ 到 $B_infinity(Pi_+)$ 的有界性、紧性，分别由加权范数
$ sup_z sqrt("Im" z) norm(g'(z))$、$sup_z norm(g(z))/sqrt("Im" z)$
及其在边界附近与无穷远处的行为刻画。

最后考虑多项式。非零复多项式称为上半平面稳定，若它在 $lr(\{ z | 0 < "Im" z \})$ 上无零点；多元情形要求在所有坐标均位于上半平面的点处不为零。

#theorem[稳定性的保持算子][ 半平面稳定性在下列操作下保持：正实数伸缩与闭上半平面内的平移、带符号的倒数反演、闭上半平面内的变量特化、求偏导与任意阶 Hasse 导数、非负系数线性组合意义下的 Lieb–Sokal 型扰动，以及任意实权下的初始型；并且在紧集上一致收敛或系数收敛（总次数有界或支集固定）时也封闭。]

#proof[特化与极限情形由多圆盘上的 Hurwitz 定理得到；微分与 Lieb–Sokal 型结论由对数偏导数的虚部非正及归纳论证得到；初始型则是稳定多项式的齐次化极限。]

单变量情形可通过根的位置与对数导数的部分分式展开刻画，并给出 Gauss–Lucas 定理与微分扰动的稳定性；多元情形可沿复直线切片化为单变量问题。齐次稳定多项式的非零系数具有相同的辐角，其整数指数支集构成跳系统；互素二项式的稳定性可由指数支集与系数比完全分类。Walsh 的一步极化与对称多重仿射极化保持稳定性，并保持相应的次数界。对实系数且复化稳定的多重仿射多项式，成立 Rayleigh 型不等式：若 $i != j$，则
$ f(x) (partial_i partial_j f)(x) <= (partial_i f)(x) (partial_j f)(x) $。
若 $f$ 系数非负、复化稳定且总次数不超过 $d$，则其 $d$ 次齐次化的多重仿射极化仍然稳定；系数非负这一条件不可省去。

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

== 调和 Bloch 空间、平面位势与双曲域

设 $bb(D)$ 为复平面上的开单位圆盘。对 $bb(D)$ 上的复值调和函数 $f$ 与 $alpha in bb(R)$，令
$ w_alpha(f, z) = (1 - norm(z)^2)^alpha (abs(partial_z f(z)) + abs(partial_(bar z) f(z))) $，$z in bb(D)$。

#definition[调和 $alpha$-Bloch 空间][
若 $w_alpha(f, z)$ 在 $bb(D)$ 上一致有界，则称 $f$ 属于调和 $alpha$-Bloch 空间 $cal("HB")(alpha)$，其半范数与范数分别为 $op("sup")_(z in bb(D)) w_alpha(f, z)$ 与 $abs(f(0)) + op("sup")_(z in bb(D)) w_alpha(f, z)$。若当 $norm(z) -> 1$ 时 $w_alpha(f, z) -> 0$，则称 $f$ 属于小调和 $alpha$-Bloch 空间 $cal("HB")_0(alpha)$。
]

每个 $f in cal("HB")(alpha)$ 都可写成 $f = h + bar(g)$，其中 $h$、$g$ 为圆盘上的全纯函数，$h(0) = 0$，$h' = partial_z f$；$partial_z f$ 与 $overline(partial_(bar z) f)$ 亦全纯。点值与两个 Wirtinger 导数的取值泛函皆连续，故 $cal("HB")(alpha)$ 与 $cal("HB")_0(alpha)$ 都是复 Banach 空间。径向积分给出增长界：$alpha = 1$ 时为对数增长，$0 < alpha < 1$ 时一致有界，其余情形为幂型增长。若 $phi$ 为圆盘的全纯自映射且 $alpha >= 1$，则由 Schwarz–Pick 的加权畸变界可知复合算子 $f mapsto f(phi(z))$ 在 $cal("HB")(alpha)$ 上有界。

单项式的范数由一个径向权函数控制。对 $n >= 1$、$alpha > 0$ 与 $x in [0, 1]$，令
$ H_(n, alpha)(x) = x^(n - 1) (1 - x^2)^alpha $，
其峰值点为 $r_n(alpha) = sqrt((n - 1) / (n - 1 + 2 alpha))$，$n = 1$ 时约定为 $0$。峰值点随 $n$ 严格递增且恒小于 $1$，相邻峰值之比 $H_(n, alpha)(r_(n + 1)) / H_(n, alpha)(r_n)$ 趋于 $1$ 并有正的统一界，从而沿 lacunary 子列的相应求和受几何级数控制。

#theorem[对称调和单项式的范数][
设 $alpha > 0$，$n >= 1$，$u_n(z) = z^n + bar(z)^n$。则 $u_n in cal("HB")_0(alpha)$，且
$ norm(u_n) = 2 n H_(n, alpha)(r_n(alpha)) $，又
$ n^(alpha - 1) norm(u_n) -> 2 (2 alpha / e)^alpha $（$n -> infinity$）。
]

#proof[
由于 $abs(partial_z u_n) + abs(partial_(bar z) u_n) = 2 n norm(z)^(n - 1)$，权重化为 $2 n H_(n, alpha)(norm(z))$；该函数在 $[0, r_n]$ 上递增、在 $[r_n, 1]$ 上递减，故最大值在 $r_n$ 处取得。代入峰值处的闭式并取极限即得渐近式。
]

#theorem[径向膨胀与 Cesàro 平均的紧性][
设 $alpha > 0$，$0 <= r < 1$。径向膨胀算子 $K_r f(z) = f(r z)$ 是 $cal("HB")(alpha)$ 上的有界算子，范数不超过 $1$，并把 $cal("HB")(alpha)$ 映入 $cal("HB")_0(alpha)$；特别地 $K_r$ 是紧算子。若 $r_k in [0, 1)$，则 Cesàro 平均 $L_n = (n + 1)^(-1) sum_(k = 0)^n K_(r_k)$ 在 $cal("HB")(alpha)$ 与 $cal("HB")_0(alpha)$ 上也都是紧算子。
]

#proof[
权重比估计给出 $w_alpha(K_r f, z) <= r w_alpha(f, r z)$，而当 $norm(z) -> 1$ 时 $r z$ 留在紧圆盘内、因子 $(1 - norm(z)^2)^alpha$ 趋于零，故像落在小空间内。固定 $r$ 时 $K_r f$ 由 $f$ 在紧圆盘上的限制决定，像集相对紧；$L_n$ 是有限个紧算子的平均。
]

归一化序列 $v_n = u_n / norm(u_n)$ 是弱零列：任一紧算子把它依范数送到零，沿 lacunary 子列的 Cesàro 平均以 $O(1 / N)$ 衰减。取有理测试函数 $f_(a, alpha)(z) = (1 - abs(a)^2)^(m + 1 - alpha) (1 - bar(a) z)^(-m)$（$m$ 为不小于 $alpha$ 的最小整数与 $1$ 中的较大者），可得权重比判据：若 $f mapsto f(phi(z))$ 在 $cal("HB")_0(alpha)$ 上有界，则 $(1 - norm(z)^2)^alpha / (1 - norm(phi(z))^2)^alpha abs(phi'(z))$ 有界；反之统一的加权畸变界保证在 $cal("HB")(alpha)$ 上有界。

对紧支集的 $C^1$ 函数 $u : bb(R) -> bb(C)$，逐点 Cauchy 主值 Hilbert 变换定义为
$ H u(s) = lim_(delta -> 0^+) pi^(-1) integral_(abs(s - s') >= delta) frac(u(s'), s - s') dif s' $。
对称截断积分的极限等于在 $(0, infinity)$ 上折叠的 Lebesgue 积分。$H$ 是复线性的，与共轭可交换，关于平移等变，把偶函数变为奇函数、把实值函数变为实值函数，并把 $C_c^infinity$ 映入 $C^infinity$。若 $u$ 是偶的、非负的、在 $[0, infinity)$ 上非增且 $u(0) > 0$，则对 $s > 0$ 有 $op("Re") H u(s) > 0$。

#theorem[扰动的 Sokhotski–Plemelj 极限][
设指标集 $K$ 上给定族 $s_p$、$g_p(·, epsilon)$ 与 $W_p(·, epsilon)$，连同极限 $g_(0, p)$、$W_(0, p)$ 一致支于 $[-R, R]$，且 $abs(s_p) <= R_0$，各族的界与 Lipschitz 常数与 $p$、$epsilon$ 无关，$g_(0, p)$ 为 $C^1$。则当 $epsilon -> 0^+$ 时，
$ integral frac(g_p(s', epsilon), (s_p - s') + epsilon W_p(s', epsilon)) dif s' $
在 $p in K$ 上一致收敛到 $pi H(g_(0, p))(s_p) - i pi g_(0, p)(s_p)$。去掉指标族即得逐点版本。
]

#proof[
将积分按 $abs(s' - s_p) >= delta$ 与近处小圆盘分裂：远处由一致 Lipschitz 控制与一致收敛取极限，近处利用 $g_(0, p)$ 的 $C^1$ 性把奇异核换成主值与半圆留数，扰动项 $epsilon W_p$ 由 Lipschitz 界控制。
]

Chebyshev 权 $1 / sqrt(1 - rho^2)$（区间外延拓为零）的主值积分与矩 $M_k = integral_(-1)^1 rho^k sqrt(1 - rho^2) dif rho$ 均可显式求值，带多项式权与三次势的情形由同一局部化截断得到。

平面 Borel 测度 $mu$ 的对数势 $G^mu(z) = integral log norm(z - y) dif mu(y)$ 关于测度的加法与数乘可加、齐次。若 $mu$ 是紧集 $K$ 上的有限测度，则 $G^mu$ 在 $bb(C) without K$ 上调和，且 $G^mu(z) - mu(bb(C)) log norm(z) -> 0$（$z -> infinity$）；当 $mu$ 非零时更有 $G^mu(z) -> +infinity$。若存在 $s > 0$、$C$ 使每个闭圆盘满足 $mu(B(z, r)) <= C r^s$，则 $G^mu$ 全平面连续，Ahlfors 正则测度即满足此条件；$s = 0$ 不可放宽，Dirac 质量是反例。若 $K$ 紧且每个边界点都存在 Perron 障碍，则对任意 $f in C(K)$，外 Dirichlet 问题在 $K^c$ 上有唯一的有界调和延拓，由单调 Perron 穷竭与无穷远处的 Kelvin 反演得到，并由此定义无穷远处的调和测度。

#definition[双曲域与 Poincaré 密度][
平面开连通集 $Omega$ 称为双曲域，若存在全纯覆盖映射 $p : bb(D) -> Omega$。对 $w in Omega$ 与满足 $p(0) = w$ 的覆盖 $p$，定义 Poincaré 密度 $rho_Omega(w) = abs(p'(0))^(-1)$；它与 $p$ 的选取无关，并在 $Omega$ 上严格为正。
]

密度满足拉回恒等式 $rho_Omega(p(u)) abs(p'(u)) = (1 - norm(u)^2)^(-1)$，在全纯映射下收缩，在双全纯映射下不变；圆盘上 $rho_(bb(D))(z) = (1 - norm(z)^2)^(-1)$。曲率 $-1$ 的双曲距离是圆盘双曲距离在所有提升上的下确界的两倍，下确界可取到，且与覆盖的选取无关。Deck 变换是圆盘自同构并保持双曲距离；deck 极限集是轨道在单位圆周上的聚点集，与基点无关，deck 群有限时为空。省略两个不同点的连通开集、单连通真子集、圆盘与半平面都是双曲域，双曲开集对开子集封闭。

#theorem[双曲度量原理][
设 $D_1 subset.eq D_2$ 为双曲域，则对 $u, v in D_1$ 有 $d_(D_2)(u, v) <= d_(D_1)(u, v)$；若包含严格且 $u != v$，则 $d_(D_2)(u, v) < d_(D_1)(u, v)$。双全纯映射保持双曲距离。
]

#proof[
包含映射是全纯的，由密度的 Schwarz–Pick 收缩与域的单调性，沿曲线的长度比较给出弱不等式；严格情形下由恒等原理排除等号。
]

把半平面经 Cayley 变换映到圆盘，即得伪双曲形式 $op("tanh")(d(u, v) / 2) = abs(u - v) / abs(1 - bar(v) u)$，一般圆盘与半平面有相应公式。Schwarzian 范数 $op("sup")_(z in Omega) abs(S_f(z)) / rho_Omega(z)^2$ 在 Schwarzian 恒为零的双全纯映射下不变，特别地在 Möbius 变换下不变。单叶性内半径是使“Schwarzian 范数不超过 $c$ 的局部单叶函数必整体单叶”成立的最大 $c$：范数严格小于它的局部单叶函数必整体单射。该半径在 Möbius 变换下不变，去掉有限个点不增大，圆盘上不超过 $2$。

== 单位圆盘上的内函数：径向边界、遍历性与 Cowen 分类

设 $bb(D)$ 为复平面上的开单位圆盘，$bb(T) = partial bb(D)$ 为单位圆周，$m$ 为 $bb(T)$ 上归一化的弧长测度。对圆盘上的函数 $g$ 与 $xi in bb(T)$，当 $r -> 1^-$ 时 $g(r xi)$ 的极限若存在，记为 $g^*(xi)$，称为 $g$ 在 $xi$ 处的径向边界值。

#definition[内函数][全纯自映射 $g : bb(D) -> bb(D)$ 称为内函数，如果对 $m$-几乎处处的 $xi in bb(T)$，径向边界值 $g^*(xi)$ 存在且模为 $1$。]

有界全纯函数总具有径向极限，并可由它恢复。

#theorem[Fatou 径向极限定理与 Poisson 表示][设 $h$ 为 $bb(D)$ 上的有界全纯函数。则 $h^*$ 在 $bb(T)$ 上 $m$-几乎处处存在并且可测，且对每个 $w in bb(D)$，$h(w)$ 等于 $h^*$ 关于 $m$ 的 Poisson 积分。反之，若有界可测函数的 Poisson 积分在 $bb(D)$ 上处处为零，则该函数 $m$-几乎处处为零。]

#proof[径向极限的存在性即 Fatou 定理；Poisson 表示由有界调和函数的边界理论给出，唯一性则由 Poisson 核的逼近性质得到。]

对 $w in bb(D)$，以 Poisson 核为密度相对于 $m$ 定义调和测度 $omega_w$。它在原点处就是 $m$，与 $m$ 有相同的零测集，关于它的积分就是 Poisson 积分。

#theorem[Löwner 调和测度推进定理][设 $g$ 为内函数，$w in bb(D)$。则 $g^*$ 关于 $omega_w$ 的像测度等于 $omega_(g(w))$。特别地，$g^*$ 关于 $m$ 非奇异；当 $g(0) = 0$ 时，$g^*$ 保测。]

#proof[Poisson 积分与全纯自映射的复合相容；先对连续边界函数取极限，再令 $w$ 趋于边界，即得所述的测度等式。]

内函数类对复合与迭代封闭，并且有链式法则 $(h compose g)^* = h^* compose g^*$ 与迭代等变性 $(g^(n))^* = (g^*)^(n)$，二者均在 $m$-几乎处处的意义下成立。若内函数有内部不动点，则其径向边界映射是保守的。

下面转向边界附近的解析结构。记 $Z(B)$ 为有界全纯元素 $B$ 在圆盘内的零点集。

#theorem[Hoffman 解析延拓定理][设 $B$ 为 Blaschke 元素，$A subset bb(T)$ 与 $overline(Z(B))$ 不相交。则 $B$ 可越过 $A$ 解析延拓。特别地，$B$ 在 $xi in bb(T)$ 处有不受限的圆盘极限当且仅当 $xi in.not overline(Z(B))$，且此时极限的模为 $1$。]

#proof[在与零点闭包不相交的边界弧附近，Blaschke 乘积的对数导数一致有界，因而乘积可越过该弧解析延拓；反向推论由零点列趋于 $xi$ 时乘积趋于零得到。]

不受限的圆盘极限蕴含同一点处的径向极限，而没有不受限极限的边界点构成 $F_sigma$ 集。借助圆反射 $x |-> 1 / overline(g(1 / overline(x)))$ 可以把内函数延拓到圆周之外：边界奇点集是圆周上的闭集，在其补集上存在最大亚纯延拓。例如原子奇异内函数 $S(z) = op("exp")((z+1)/(z-1))$ 是内函数，且 $1$ 是它的奇点。相关的边界模 Schwarz 反射原理断言：若全纯函数在圆盘内一段圆弧附近有定义，且沿该弧的边界模极限恒为 $1$，则它可越过该弧全纯延拓。

零测集上的原子势是构造具有指定径向极限的 Blaschke 乘积的关键。每个 $F_sigma inter G_delta$ 零测集 $E subset bb(T)$ 可写成闭集递增并 $E = union.big_n F_n$ 与开集递减交 $E = inter.big_n U_n$，且 $F_n$ 与 $U_n^c$ 之间有正距离；每个非空闭零测集还支撑一个总质量不超过 $1$ 的原子测度，其 Poisson 积分在该闭集上一致趋于 $+infinity$。

#theorem[Berman–Nicolau 径向极限定理][设 $E subset bb(T)$ 为零测的 $F_sigma inter G_delta$ 集。则存在 Blaschke 元素 $B_0$，它可越过 $bb(T) without overline(E)$ 解析延拓并在 $E$ 上径向极限为 $0$；也存在 Blaschke 元素 $B_1$，其径向极限为 $1$ 的边界点集恰为 $E$。若 $m(E) != 0$，则这样的 $B_0$ 不存在。在 $B_0$、$f_1$ 与满足 $norm(g) <= 1$ 的 $g$ 给定后，Nicolau 的构造给出在 $E$ 上具有指定径向极限的 Blaschke 元素。]

#proof[在每个闭片 $F_n$ 上取原子测度并作相应的 Blaschke 乘积，其 Poisson 势在 $F_n$ 上一致发散，于是径向极限被控制在指定的集合上；正测度情形由 F. Riesz 的障碍定理排除。]

最后考虑迭代动力学。设 $g$ 具有边界 Denjoy–Wolff 点 $p in bb(T)$，经 Cayley 变换把 $p$ 送到无穷远，$g$ 化为上半平面的全纯自映射 $h$，其迭代逃向无穷。以 $d_n = d_h(h^(n)(i), h^(n+1)(i))$ 记轨道的双曲步长，考察轨道重整化族 $Phi_n = M_n^(-1) compose h compose M_n$：它局部有界，其局部一致收敛子列的极限或为恒等映射，或为无不动点的双全纯自同构。

#theorem[Cowen 分类定理][设 $g$ 为 $bb(D)$ 的全纯自映射，具有边界 Denjoy–Wolff 点 $p in bb(T)$。则 $g$ 恰为双抛物型、双曲型或单抛物型之一，且此型对迭代不变；每个全纯自映射都具有唯一的 Cowen 型。]

#proof[步长下确界为零时，极限只能是恒等映射，对应双抛物型；步长下确界为正时，极限是平移或伸缩，分别对应单抛物型与双曲型。借助模型区域上的单叶畸变估计与局部逆的拼接，可在每种情形构造吸收基本集。]

基本集的存在性即上述分类的几何内容。对不是椭圆自同构的内函数，其径向边界映射拟遍历当且仅当它是保守的，且这一性质对迭代不变。由对称 Herglotz 级数经 Cayley 共轭得到的内函数是双抛物型的，但其径向边界映射不保守，说明这些判据是尖锐的；恒等映射则说明必须排除椭圆自同构。

== Jacobi theta 函数的零点、Littlewood 矩形引理与光滑 Jordan 域上的边界正则性

设 $tau$ 位于上半平面，记 $theta(z, tau)$ 为二变量 Jacobi theta 函数。逐项积分给出 $integral_0^1 theta(x, tau) dif x = 1$，故它不恒为零。

#theorem[Jacobi theta 函数的零点][
$theta(w, tau) = 0$ 当且仅当 $w in (1 + tau)/2 + bb(Z) + tau bb(Z)$；并且每个零点都是单零点，即其亚纯阶在该格点上为 $1$，在其余各点为 $0$。
]

#proof[
半周期点 $(1 + tau)/2$ 处的零点及其单性由平移公式与准周期关系直接得到，周期性把它搬遍整个格点；反向的包含关系由双周期亚纯函数的零极点计数给出。
]

对 $x in bb(C)$ 令 $theta_x(z, tau) = theta(z - (1 + tau)/2 - x, tau)$。它是不恒为零的整函数，零点恰为平移格点 $x + bb(Z) + tau bb(Z)$，关于 $z |-> z + 1$ 周期，关于 $z |-> z + tau$ 准周期。

#theorem[椭圆函数的 theta 商分解][
给定参数 $x_1, dots, x_N$ 与 $y_1, dots, y_N$，商 $q(z) = frac(product_(i=1)^N theta_(x_i)(z, tau), product_(j=1)^N theta_(y_j)(z, tau))$ 是亚纯函数，其在 $z$ 处的亚纯阶等于模格点与 $z$ 同余的 $x_i$ 的个数减去同余的 $y_j$ 的个数。反过来，任何关于 $1$ 与 $tau$ 双周期的亚纯函数都可以写成 $c dot q(z)$，其中 $sum_i x_i - sum_j y_j in bb(Z)$，且这样的表示在相差一个非零常数倍的意义下唯一。
]

#proof[
零点格点的结构给出阶的计算，准周期公式给出 $1$-周期性，而 $tau$-周期性恰要求指数因子的抵消，即 $sum_i x_i - sum_j y_j in bb(Z)$。把给定函数的零点与极点排成参数即得存在性，唯一性则归结为双周期整函数必为常数。
]

接下来设 $g$ 在 $[a, b]$ 上连续且处处不为零。它的连续辐角提升是指满足 $g(t) = |g(t)| e^{i theta(t)}$ 的连续函数 $theta$。任何两个提升的端点增量相同，故 $Delta theta = theta(b) - theta(a)$ 是良定的。提升对乘积、除法、共轭与整数次幂封闭；若 $g$ 的值域含于不含零点的圆盘或半平面，则 $|Delta theta| < pi$ 或 $|Delta theta| <= pi$。若 $f$ 沿 $C^1$ 曲线 $gamma$ 全纯且无零点，则对数导数的积分满足
$ integral_a^b gamma'(t) frac(f'(gamma(t)), f(gamma(t))) dif t = log |f(gamma(b))| - log |f(gamma(a))| + i (theta(b) - theta(a)) $，
其中 $theta$ 是 $f compose gamma$ 的提升。把它用于矩形的四条边，便得到矩形上的辐角原理：若 $f$ 在包含闭矩形的开集上全纯且边界无零点，则内部零点个数（按重数计）等于沿边界正向一周的辐角改变量除以 $2 pi$。

沿水平线段 $x |-> f(x + i T)$，Jensen–Backlund 方法用 $op("Re") f$ 的零点个数控制 $|Delta theta|$；并且对 $[a, b]$ 上的连续函数 $theta$ 有
$ floor(frac(|theta(b) - theta(a)|, 2 pi)) <= op("card") lr(\{ t in (a, b) : e^{i theta(t)} = -1 \}) $。

#theorem[Littlewood 矩形引理][
设 $z, w in bb(C)$ 满足 $op("Re") z <= op("Re") w$、$op("Im") z <= op("Im") w$，$f$ 在包含闭矩形 $R(z, w)$ 的开集上全纯，并在下、上、右三条边上无零点。则矩形内任意有限个零点（按重数计）到左边界的横坐标距离之和，由 $f$ 在左边上的辐角改变量控制。
]

#proof[
沿四条边计算对数导数的积分，并用 Backlund 界控制上、下、右三边的贡献，即可把零点项与左边上的辐角改变量分离开。
]

#definition[$C^{k, alpha}$ 光滑 Jordan 域][
平面集合 $D$ 称为 $C^{k, alpha}$ 光滑的 Jordan 域，如果它是 Jordan 域，且其边界可由一条 $2 pi$-周期的 $C^k$ 正则简单闭曲线 $gamma$ 参数化（$gamma'(t) != 0$），并且存在 $C >= 0$ 使 $norm(gamma^{(k)}(s) - gamma^{(k)}(t)) <= C |s - t|^alpha$。
]

这一定义关于正则阶 $k$ 与指数 $alpha in [0, 1]$ 单调，并对平移与非零伸缩不变；关于内点作反演时，外部区域仍是同样正则性的 Jordan 域。单位圆盘对一切 $k$ 与 $alpha$ 都是 $C^{k, alpha}$ 域，开单位正方形虽是 Jordan 域，却对任何 $k >= 1$ 都不是。

设 $f$ 是由单位圆盘到 $C^{1, alpha}$ Jordan 域 $D$（$0 < alpha <= 1$）上的双全纯映射。Koebe $1/4$ 定理与 Schwarz–Pick 引理给出
$ frac(1, 4) |f'(z)| (1 - |z|^2) <= op("dist")(f(z), partial D) <= |f'(z)| (1 - |z|^2) $。
同时，$D$ 的边界具有一致的局部楔形坐标：存在只依赖于 $D$ 的 $r_0, A > 0$，使每个边界点附近经旋转后，边界落在张角由 $A r^alpha$ 控制的楔形内，而到边界距离最小的内点落在该点的内法线上。

#theorem[Warschawski 一致导数界][
设 $D$ 是 $C^{1, alpha}$ Jordan 域，$0 < alpha <= 1$，$f$ 是由单位圆盘到 $D$ 的 Riemann 映射，并按 Carathéodory 定理连续单射地延拓到闭圆盘。则存在只依赖于 $D$ 的常数 $c, C > 0$，使
$ c <= frac(|f'(z)| (1 - |z|^2), op("dist")(f(z), partial D)) <= C $
对一切 $z in bb(D)$ 成立；从而延拓后的 $f$ 在闭圆盘上是双 Lipschitz 映射。
]

#proof[
调和屏障与局部楔形坐标给出 Green 函数沿内法线的两侧线性比较，即 $-log |f^{-1}(w)|$ 与 $op("dist")(w, partial D)$ 可比，再与上面的距离–导数估计结合即可。
]

由此，$D$ 关于分段线性弧是拟凸的。

两个边界工具：闭圆盘上处处不为零的连续函数具有连续对数，若它在圆盘内全纯则该对数也全纯；圆周同胚 $f(e^{i theta}) = gamma(s(theta))$ 可提升为严格单调的双 Lipschitz 映射 $s : bb(R) -> bb(R)$。此外，由弦差对数的一致收敛，可得 $L = log f'$ 的全纯分支的 Herglotz 表示 $L(z) = i cal(H)[v](z) + op("Re") L(0)$。

#theorem[内部 Kellogg–Warschawski 定理，$k = 1$ 的情形][
设 $D$ 是 $C^{1, alpha}$ Jordan 域，$0 < alpha < 1$，$f$ 是延拓到闭圆盘的 Riemann 映射。则 $f'$ 可以连续地延拓到闭圆盘，且该延拓具有 $alpha$-Hölder 连续性。
]

#proof[
把 Herglotz 表示与 Privalov 型边界正则性相结合，再令 $r arrow.r 1$ 取极限，即得导数的边界延拓。
]

最后是一组谱计算结果。设 $(Omega, P)$ 为概率空间，$(x_i)$ 为一族复随机变量。若 $bb(E)|x_i|^2 = 1$，则称其为单位功率的；若 $bb(E) x_i = bb(E) x_i^2 = 0$，则称其为二阶旋转对称的。当各 $x_i$ 独立且具有有限四阶矩 $mu_4 = bb(E)|x_i|^4$ 时，
$ bb(E)(|x_u|^2 |x_v|^2) = delta_(u v) mu_4 + (1 - delta_(u v)) $，
并且对 $a != b$、$c != d$ 有
$ bb(E)(x_a overline(x_b) overline(x_c) x_d) = 1_(a = c and b = d) $。
等概率独立同分布的 QPSK 星座 $lr(\{1, i, -1, -i\})$ 是满足 $mu_4 = 1$ 的例子。

对周期为 $N$ 的实序列 $x$ 记循环平均 $m(x) = frac(1, N) sum_n x(n)$、周期自相关 $r_x(k) = sum_n x(n) x(n - k)$，并以 $F x$ 记其酉离散 Fourier 变换。Parseval 恒等式、Wiener–Khinchin 关系与四阶范数恒等式分别给出
$ sum_k |(F x)_k|^2 = sum_n x(n)^2, quad sum_k r_x(k) = (N m(x))^2, quad sum_k r_x(k)^2 = N norm(F x)_4^4 $。
若 $x$ 只取 $0$ 与 $1$，则功率谱方差
$ op("PSV")(x) = frac(1, N) norm(F x)_4^4 - m(x)^2 >= 0 $；
相应的正负号序列 $1 - 2x$ 满足 $r_(1 - 2x)(k) = N (1 - 4 m(x)) + 4 r_x(k)$。取 $x$ 为子集 $C$ 的特征序列时，$r_x(k)$ 恰为 $C times C$ 中差为 $k$ 的有序对数目。

== 复分析专题：算子 Schwarz–Pick 原理、周期 Cauchy 积分、Picard 定理与加权 $L^2$ 存在性

设 $H$ 为复 Hilbert 空间，$T$ 为 $H$ 上的有界线性算子。$T$ 的右亏格算子定义为 $D_T = (1 - T^* T)^(1/2)$，它正且自伴，满足 $D_T^2 = 1 - T^* T$；压缩算子的亏格算子范数不超过 $1$，并有交织关系 $T D_T = D_(T^*) T$。若 $norm(C) < 1$，则 $D_C$ 与 $D_(C^*)$ 均可逆。

#definition[Potapov–Halmos 变换][
设 $C$ 为严格压缩算子。闭算子单位球上的 Potapov–Halmos 变换定义为
$ Psi_C (T) = D_(C^*)^(-1) (T - C) (1 - C^* T)^(-1) D_C $。
]

亏格恒等式
$ 1 - Psi_C(T)^* Psi_C(T) = D_C (1 - T^* C)^(-1) (1 - T^* T) (1 - C^* T)^(-1) D_C $
表明它把闭单位球映入自身；$Psi_(-C)$ 是它的逆，而 $Psi_C(0) = -C$。对取值于压缩算子的全纯函数 $B$，$z |-> Psi_C(B(z))$ 仍全纯；相应的缺陷商 $(1 + F(w) C^*)^(-1) F(w)$ 在 $F(0) = 0$ 时全纯，其 Taylor 系数有只依赖于 $norm(C)$ 的算子范数界。

#theorem[Anderson–Rovnyak 高阶算子 Schwarz–Pick 不等式][
设 $B$ 为开单位圆盘到 $H$ 上压缩算子闭单位球的全纯映射，$a$ 为圆盘内一点。则 $B$ 在 $a$ 处的各阶导数由 $B(a)$ 的两个亏格算子控制：经 $D_(B(a)^*)^(-1)$ 与 $D_(B(a))^(-1)$ 归一化之后，$n$ 阶导数满足一个只含 $n$ 与 $a$ 的显式范数界。
]

#proof[
把 $B$ 换成 $z |-> Psi_(B(a))(B(z))$，所得函数仍取值于闭单位球并在 $a$ 处取零，于是可对各阶导数反复使用算子 Schwarz 引理；严格压缩情形下归一化算子可逆，不作归一化的变体由同一论证给出。
]

当 $f(0)$ 为正规算子时，Allu–Halder 的平移圆盘系数界给出 $f$ 在原点处 Taylor 系数的相应估计；单侧移位算子构造的反例说明正规性假设不可去除。

周期为 $2 pi$ 的 Cauchy 型积分以半余切核 $k(tau, z) = cot((tau - z) / 2)$ 为基础，它关于两个变量都以 $2 pi$ 为周期，并在 $delta <= abs("Im" tau - "Im" z)$ 时满足一致界 $norm(cot((tau - z) / 2)) <= (1 + e^(-delta / 2)) / (1 - e^(-delta / 2))$。对周期数据 $g$，周期 Cauchy 变换为
$ cal(C) g (z) = (4 pi i)^(-1) integral_0^(2 pi) cot((tau - z) / 2) g(tau) dif tau $，
它在实轴之外全纯且仍以 $2 pi$ 为周期：正频模式 $e^(i tau)$ 在上半平面被再生为 $e^(i z)$，在下半平面消失。带状边界积分是上下两条水平线积分之差，当 $g$ 在 $abs("Im" w) < rho$ 上全纯且 $0 < r < rho$ 时，它在 $abs("Im" z) < r$ 上等于 $g(z)$。

同一套周期积分还给出刚性结论。若 $f$ 在开集上连续且在水平线 $"Im" z = y_0$ 之外全纯，则它在该水平线上也全纯。$2 pi$-周期的整函数若在上下两个方向都有界则恒为常数，若在其中一个方向趋于 $c$ 则恒等于 $c$；若 $f(z) / cos(n z)$ 在两个方向都有界，则 $f$ 是次数不超过 $n$ 的三角多项式。相应的最大模原理、齐次 Riemann–Hilbert 唯一性、水平围道的平移不变性、Sokhotski–Plemelj 跳跃公式与离围道的一致界亦同时成立。

模函数 $j$ 把上半平面中 $j(z) != 0, 1728$ 的点映到 $bb(C) without {0, 1728}$ 上并构成拓扑覆叠。定义在非空开凸集上且取值避开 $0$ 与 $1728$ 的全纯映射可以全纯提升到上半平面；若 $H$ 在 $"Re" w < a$ 上全纯并满足 $H(w + 2 pi i) = A H(w)$，$A in "SL"(2, bb(Z))$，则 $abs(op("tr") A) <= 2$：当迹的绝对值小于 $2$ 时 $A$ 的六次幂作用恒等，等于 $2$ 时 $A$ 共轭于平移（相差符号）。

#theorem[Picard 大定理][
设 $g$ 在去心圆盘 $lr(\{0 < abs(z) < r\})$ 上全纯，并同时避开 $0$ 与 $1728$，则 $g$ 在 $0$ 处亚纯。
]

#proof[
把 $g$ 沿极坐标提升为半平面上的全纯函数，绕原点的单值性由 "SL"(2, bb(Z)) 中的一个矩阵给出；上述单值群分析表明其迹的绝对值不超过 $2$，两种情形分别化为周期全纯函数，从而 $g$ 在原点附近可控并可延拓。
]

由此得到小定理：省略两个不同复数值的整函数必为常数；亚纯形式则断言黎曼球面映射若省略三个两两不同的值即为常数。无穷远点处，若 $f$ 有本性奇点，则球面上至多有两个例外值，其余每个值都被无穷多次取得；$e^z$ 的例外集恰为 $lr(\{0, infinity\})$，说明这一界是精确的。

设 $f$ 在 $q_0$ 处有 $m$ 阶极点，主要部分为 $sum_(j=1)^m c_j (q - q_0)^(-j)$，并记 $f$ 在原点的 Taylor 展开为 $sum F_n q^n$。则收敛半径为 $norm(q_0)$，且
$ F_n q_0^n / binom(n + m - 1, m - 1) -> c_m (-q_0)^(-m) $，
相邻系数之比趋于 $q_0$。若有两个极点 $q_1, q_2$，留数为 $r_1, r_2$，则 $F_n q_1^n + r_1 / q_1 + (r_2 / q_2) (q_1 / q_2)^n -> 0$。当两个极点共轭且系数为实数时，相邻系数的符号变差密度收敛到 $alpha / pi$，而前 $n$ 项中非零项的个数 $S_n$ 满足 $op("limsup")_(n -> infinity) n / S_n <= 2$；例子 $lr((1 + z^2)^(-1))$ 表明常数 $2$ 是精确的。

最后考虑平面上的加权 $L^2$ 理论。实值次调和函数 $u$ 上半连续、Borel 可测、局部可积，并满足圆周平均不等式 $u(z) <= (2 pi)^(-1) integral_0^(2 pi) u(z + r e^(i theta)) dif theta$。用支集在闭圆盘 $lr(\{abs(w) <= delta\})$ 内的归一化径向光滑核作卷积得到 $u_delta$，则 $u_delta$ 仍次调和，$u <= u_delta$，且 $u_delta$ 逐点收敛到 $u$。

#theorem[平面 Hörmander 加权 $L^2$ $overline(partial)$ 存在定理][
设 $u$ 为 $bb(C)$ 上的实值次调和函数，$g in L^2_"loc"(bb(C))$ 满足 $integral_(bb(C)) norm(g(z))^2 e^(-u(z)) dif z < infinity$。则存在分布意义下的解 $beta$，使 $overline(partial) beta = g$，并且 $beta$ 关于同一权 $e^(-u)$ 平方可积且满足相应的 $L^2$ 估计。
]

#proof[
先对光滑次调和权证明，再以径向磨光 $u_delta$ 逼近一般权并取弱极限；磨光核的圆周平均单调性保证加权估计在极限下保持。
]

配套的逼近方法使用两类工具：其一是两两相距至少 $4 epsilon$ 的区域族上取值于 $[0, 1]$ 的光滑截断函数，其梯度有与区域无关的界 $C / epsilon$；其二是圆盘上全纯函数的 $L^2$ 平均值估计。借助它们可以把局部全纯的模型函数粘合起来，并用 $overline(partial)$ 方程修正为整函数。若权允许取广义实值，从而容许对数型的 $-infinity$ 穿孔势，则先用截断 $max(-n, u)$ 化归实值情形，再令 $n -> infinity$。

== 度限制多项式凸包、径向 Bergman 空间与径向极限代数

设 $iota$ 为有限指标集，$K subset bb(C)^iota$，$d$ 为自然数或无穷。$K$ 的 $d$-多项式凸包 $cal(P)_d(K)$ 由总次数不超过 $d$ 的多项式刻画：$z in cal(P)_d(K)$ 当且仅当对每个这样的多项式 $P$ 及实数 $c$，只要 $abs(P(w)) <= c$ 对一切 $w in K$ 成立，就有 $abs(P(z)) <= c$。

#definition[几何凸包与 Oka 凸包][几何 $d$-凸包 $cal(P)^g_d(K)$ 由这样的 $z_0$ 组成：对每个在 $z_0$ 处消失、次数不超过 $d$ 的多项式 $P$，存在 $r >= 0$ 使 $lr(\{ z | P(z) = r \}) inter K$ 非空。Oka $d$-凸包 $cal(P)^"Oka"_d(K)$ 进一步对连续依赖于参数 $t >= s$、各切片为次数不超过 $d$ 的多项式的代数超曲面族 $F_t$ 提出要求：若 $F_s(z_0) = 0$，且超曲面 $lr(\{ z | F_t(z) = 0 \})$ 随 $t -> infinity$ 逃向无穷，则存在 $t >= s$ 使该超曲面与 $K$ 相交。]

称 $K$ 为 $d$-多项式凸，若 $cal(P)_d(K) subset K$；若存在有限的 $d$ 使之成立，则称 $K$ 有限多项式凸。

#theorem[Stolzenberg 特征][设 $K subset bb(C)^iota$ 紧。则
$ cal(P)(K) = cal(P)_infinity(K) = cal(P)^g_infinity(K) = cal(P)^"Oka"_infinity(K) = inter.big_(d in bb(N)) cal(P)_d(K) = inter.big_(d in bb(N)) cal(P)^"Oka"_d(K). $
特别地，$K$ 多项式凸当且仅当对每个 $z_0 in.not K$ 存在逃向无穷的代数超曲面族把 $z_0$ 与 $K$ 分离。]

#proof[可数交等式由多项式次数的有限性得到；Oka 方向的包含关系是 Stolzenberg 的超曲面族构造，其余方向由定义与最大值原理直接推出。]

当 $d = 1$ 时，$cal(P)_1(K)$ 恰为 $K$ 的实凸包。平面上，若 $K$ 紧且多项式凸，则 $cal(P)^"Oka"_1(K) = K$。

设 $omega$ 为 $[0, 1)$ 上的有限正 Borel 测度。若存在 $C > 0$ 使 $omega([r, 1)) <= C omega([(1+r)/2, 1))$ 对一切 $r in [0, 1)$ 成立，则称 $omega$ 属于径向倍增类 $hat(cal(D))$。此类测度在 $(0, 1)$ 上有严格正的尾：只要 $omega([0, 1)) > 0$，就有 $omega([r, 1)) > 0$ 对每个 $0 < r < 1$ 成立。

#theorem[矩倍增刻画][设 $omega$ 为 $[0, 1)$ 上的有限 Borel 测度，且对每个 $0 < r < 1$ 有 $omega([r, 1)) > 0$。以 $omega_n$ 记 $omega$ 的 $n$ 阶径向矩。则 $omega in hat(cal(D))$ 当且仅当存在 $C > 0$ 使 $omega_n <= C omega_(2n)$ 对一切 $n$ 成立。]

#proof[两个方向都是把尾区间上的质量与矩互相估计。]

Lebesgue 测度以常数 $2$ 属于该类；$0$ 处的点质量虽满足矩不等式，却不属于该类。

#definition[测度加权 Bergman 空间][设 $mu$ 为集中在单位圆盘上的有限 Borel 测度。$L_a^2(mu)$ 由单位圆盘上全纯且平方可积的函数组成，圆盘外以零延拓。若全纯子空间在 $L^2(mu)$ 中闭，且在每个紧子集上点值由 $L^2(mu)$ 范数一致控制，则称 $mu$ 具有 Bergman 再生核 Hilbert 空间性质。]

在此条件下 $L_a^2(mu)$ 是 Hilbert 空间，点值泛函连续，其再生核 $K_mu$ 满足 $f(w) = integral f(z) overline(K_mu(z, w)) dif mu(z)$，具有 Hermite 对称性，并由全纯性与平方可积性唯一确定。给定 $[0, 1)$ 上的有限 Borel 测度 $omega$，令 $omega times m$ 为单位圆盘上的径向测度 $dif(omega times m)(r e^(i theta)) = dif omega(r) dif theta / pi$。单项式在其下正交：当 $m = n$ 时 $integral overline(z^m) z^n dif(omega times m) = 2 integral_0^1 r^(2n+1) dif omega$，否则积分为零。

#theorem[径向 Bergman 核][设 $omega$ 为 $[0, 1)$ 上的有限 Borel 测度。则 $omega times m$ 具有 Bergman 再生核 Hilbert 空间性质，当且仅当对每个 $0 < r < 1$ 有 $omega([r, 1)) > 0$。此时
$ K_(omega times m)(z, w) = sum_(n=0)^infinity c_n (z overline(w))^n, quad c_n^(-1) = 2 integral_0^1 r^(2n+1) dif omega. $]

取 $omega$ 为 Lebesgue 测度即得面积测度，其核为 $(1 - z overline(w))^(-2)$。

设 $f$ 在单位圆盘上全纯且导数处处不为零，则称 $f$ 局部单叶；其预 Schwarz 导数为 $P_f = f'' / f'$，预 Schwarz 范数为 $norm(P_f) = sup_(abs(z) < 1) (1 - abs(z)^2) abs(P_f(z))$。

#theorem[预 Schwarz 估计][单位圆盘上每个规范化单叶函数满足 $(1 - abs(z)^2) abs(P_f(z)) <= 6$，从而 $norm(P_f) <= 6$；函数 $z / (1+z)$ 的范数恰为 $4$。阶 $alpha >= 0$ 的星形函数是规范单叶的，因而局部单叶并满足同一界。]

若 $p$ 在单位圆盘上全纯且 $alpha <= op("Re") p <= beta$，则 $(1 - abs(z)^2) abs(p'(z)) <= 2 (beta - alpha) / pi$，差商形式及其 Bloch 型收缩的对数导数变体有相同的界。

在多圆盘一侧，令 $bb(T)^d$ 上的测度为归一化 Haar 概率测度，$H^2(bb(T)^d)$ 是 $L^2(bb(T)^d)$ 中由非负多重指标 Fourier 模生成的闭子空间；它恰由至少一个坐标为负的 Fourier 系数全为零的元素组成，并以 $e_alpha$ 为标准正交基。对 $f in H^2(bb(T)^d)$，内部幂级数 $F(z) = sum_alpha hat(f)(alpha) product_i z_i^(alpha_i)$ 在单位多圆盘上绝对收敛，满足 $abs(F(z)) <= norm(f) product_i (1 - abs(z_i)^2)^(-1/2)$，且由 $F$ 唯一确定 $f$。

对 $phi in L^infinity(bb(T)^d)$，Toeplitz 算子 $T_phi$ 是乘以 $phi$ 后再向 $H^2(bb(T)^d)$ 作正交投影；其矩阵元为 $chevron.l e_alpha, T_phi e_beta chevron.r = hat(phi)(alpha - beta)$，伴随为 $T_(overline(phi))$，且 $norm(T_phi) <= norm(phi)_infinity$。坐标移位 $T_(z_i)$ 是等距算子，两两交换并与彼此的伴随交换，而且是纯的：$((T_(z_i))^*)^n f -> 0$。在双圆盘上，$H^2(bb(T)^2)$ 等距同构于 $ell^2(bb(N), H^2(bb(T)))$，每个元素按第一坐标的次数作正交纤维展开。

圆盘 Bergman 空间 $A^2(bb(D))$ 以 $epsilon_n = sqrt(n+1) z^n$ 为标准正交基，其移位 $M_z$ 满足 $M_z epsilon_n = sqrt((n+1)/(n+2)) epsilon_(n+1)$ 与 $1/sqrt(2) norm(f) <= norm(M_z f) <= norm(f)$。对有界线性算子 $T$ 与闭子空间 $cal(M)$，游荡子空间为 $cal(W)_T(cal(M)) = cal(M) inter (T cal(M))^perp$；当 $T$ 有下界时，$cal(M)$ 是 $cal(W)_T(cal(M))$ 与 $T cal(M)$ 的正交直和。对 Bergman 移位存在严格递减的闭不变子空间链，其游荡空间由稀疏指标集生成。

最后考虑径向极限代数。$H^infinity_"r"(bb(C)_+)$ 是闭上半平面上有界、内部全纯、边界值由竖直平移的极限给出的函数所成的赋范闭 Banach 代数。它有 Poisson 表示 $f(w) = integral_(-infinity)^infinity P_w(t) f(t) dif t$，实轴迹几乎处处相同即推出函数相同，并且 $norm(f) = sup_(x in bb(R)) abs(f(x))$；边界上一致收敛的序列仍在代数中，平方和型的 Poisson 不等式亦成立。连续边界代数 $C_"A,infinity"(bb(C)_+)$ 等距嵌入其中，其中在无穷远处有有限极限的函数构成闭子代数 $C_"A"(bb(C)_+)$，它经 Cayley 变换 $z |-> (z - i)/(z + i)$ 与圆盘代数等距同构。函数 $1/(z+i)$ 属于后者，$e^(i z)$ 属于前者却不属于后者。

两个变量的理论以 Osgood 定理为基础：若 $G times V$ 上的函数对每个变量分别全纯且局部有界，则它联合全纯。据此定义 $H^infinity_"r"(bb(D)^2)$ 与切片圆盘代数 $C^S_"A"(bb(D)^2)$：前者由 distinguished boundary $bb(T) times bb(T)$ 唯一确定，范数等于该边界上的上确界；径向压缩把它映入后者，并给出二维 Poisson 积分表示。上半平面的二元情形有平移卷积形式的相应理论。

== 复平面上的最佳逼近、单叶函数类与临界点

设 $bb(D)$ 为开单位圆盘。设 $K subset.eq bb(C)$，$f : bb(C) -> bb(C)$。定义一致范数
$ norm_K (f) = sup_(z in K) abs(f(z)) , $
在 $K$ 为空或 $f$ 在 $K$ 上无界时约定为 $0$。它非负、对 $K$ 单调，并在有界时满足三角不等式与正齐次性。记
$ E_n (f,K) = inf_(op("deg") p <= n) norm_K (f - p) , quad E_(n,n)(f,K) = inf_(p,q) norm_K (f - p / q) , $
后者的下确界取遍在 $K$ 上无极点的 $(n,n)$ 型有理函数。二者非负、对 $n$ 反单调，且
$ E_(n,n)(f,K) <= E_n(f,K) <= norm_K (f) . $
非负数列 $(a_n)$ 称为超指数衰减，若对每个 $C > 1$ 存在 $M > 0$ 使 $a_n <= M C^(-n)$；这等价于 $lim_(n -> infinity) a_n^(1/n) = 0$，并对逐点控制、求和与非负数乘封闭。

#theorem[超指数收敛与分支点障碍][
设 $K$ 紧。若 $f$ 为整函数，则 $(E_n(f,K))_n$ 超指数衰减；若 $f$ 在 $K$ 的某开邻域上全纯，且在 $bb(C) without K$ 上亚纯，或在 $K$ 外某个离散集之外全纯，则 $(E_(n,n)(f,K))_n$ 超指数衰减。反之，若 $f$ 在 $K$ 上与一串重叠圆盘上的全纯分支重合而该链带有单值性障碍，则 $(E_(n,n)(f,K))_n$ 不超指数衰减。函数 $z |-> exp((z-2)^(-1))$ 与 $z |-> sqrt(3/2 - z)$ 在闭单位圆盘上分别给出正反见证。
]
#proof[整函数情形用 Taylor 截断与柯西估计；亚纯情形把极点并入逼近元的分母再作同样估计。分支点情形中，沿闭路解析延拓所得的分支与原分支之差给出有理误差的下界，而代换 $z = s^2$ 后的 Heron–Padé 逼近给出其上界。]

圆盘与 Jordan 域上的增长估计控制逼近速率。若 $op("deg") P <= n$ 且 $0 < r <= abs(z - c)$，则 $abs(P(z))$ 不超过 $norm_(overline(B)(c,r))(P) (abs(z-c)/r)^n$；对 Jordan 域 $D$ 及其外部保角映射 $phi$，在 $z in.not D$ 处有 $abs(P(z)) <= norm_(overline(D))(P) abs(phi(z))^n$。于是 $E_n$ 的几何衰减蕴涵向水平域的全纯延拓，$D_r$ 上的全纯性给出速率 $O(s^(-n))$，而奇点则给出由 $phi$ 决定的精确速率或阻止超保形收敛。

#theorem[实区间上有理与多项式逼近的分离][
在 $I = [-1,1] subset bb(C)$ 上，存在常数 $C_0 > 0$、$c > 1$ 与 $C_2 > 0$，使
$ E_(n,n)(abs(z), I) <= C_0 c^(-sqrt(n)) , quad E_n(abs(z), I) <= C_2 / (n+1) . $
复多项式误差 $E_n(abs(z), I)$ 与实区间上 $t |-> abs(t)$ 的 $n$ 次最佳一致误差相等。
]
#proof[有理界由显式的根式有理逼近给出；多项式界用折线逼近的一致估计，再经实数与复数情形的对应转移。]

设 $S$ 为 Hausdorff 的一维复流形，其全纯图册在每点诱导出局部同调生成元，由此给出典范的同调定向。

#theorem[典范定向与映射次数][
设 $f : X -> Y$ 为紧 Riemann 曲面 $X$ 到预连通 Hausdorff Riemann 曲面 $Y$ 的有限全纯映射。则 $f$ 的同调映射度等于其解析次数，且
$ chi(X) = op("deg")(f) chi(Y) - R(f) , $
其中 $R(f)$ 为分支指数之和；特别地，紧连通的 $S$ 满足 $chi(S) = 2 - dim_(bb(Q)) H_1 (S; bb(Q))$。若 $tau$ 为反全纯同胚，则其同调映射度为 $-1$，且把 $Y$ 的典范定向拉回为 $X$ 的典范定向的反向。
]
#proof[局部重数为 $1$ 的点处局部指数为 $+1$，一般点由局部模型得到，分支指数来自有限多个临界点处的局部重数。有限 CW 型由在每个穿孔周围挖去光滑坐标帽得到，故穿孔后的曲面仍适用上述公式。]

对 $f : bb(C) -> bb(C)$ 定义 Schwarzian 导数
$ S(f)(z) = (2 f'''(z) f'(z) - 3 f''(z)^2) / (2 f'(z)^2) , $
在临界点处约定为 $0$；它只依赖于 $f$ 在该点的芽，恒等映射与常值映射的 Schwarzian 导数为零，而 $S(exp) = -1/2$。

#theorem[Schwarzian 导数的链法则与 Möbius 不变性][
若 $f$ 在 $g(z)$ 处全纯，$g$ 在 $z$ 处全纯且 $f'(g(z)) != 0$，则
$ S(f compose g)(z) = S(f)(g(z)) g'(z)^2 + S(g)(z) . $
若 $a d - b c != 0$ 且 $c f(z) + d != 0$，则
$ S((a f + b) / (c f + d))(z) = S(f)(z) ; $
特别地，非退化 Möbius 变换的 Schwarzian 导数为零。
]
#proof[前一式由对数导数 $f''/f'$ 的链法则及恒等式 $S(f) = (f''/f')' - (1/2) (f''/f')^2$ 得到；Möbius 不变性则把复合分解为仿射变换与反演，并逐项验证。]

现设 $cal(A)$ 为 $bb(D)$ 上满足 $f(0)=0$、$f'(0)=1$ 的全纯函数类，$cal(S)$ 为其中单叶者。星形类 $cal(S)^*$ 与凸类 $cal(C)$ 分别由像集关于原点星形与像集为凸集定义；近凸类 $cal(K)_0$ 由存在 $g in cal(C)$ 使 $op("Re")(f'/g') > 0$ 定义；Aksentiev–Ozaki–Nunokawa 类 $cal(U)$ 由差商 $f(z)/z$ 处处非零且 $abs(z^2 f'(z)/f(z)^2 - 1) < 1$ 定义。

#theorem[单叶函数类的包含关系][
$ cal(C) subset.eq cal(S)^* subset.eq cal(K)_0 subset.eq cal(S) , quad cal(U) subset.eq cal(S) . $
Noshiro–Warschawski 类与阶 $alpha >= 0$ 的星形类都含于 $cal(K)_0$。几何星形与解析条件 $op("Re")(z f'(z)/f(z)) > 0$ 等价；凸性等价于单叶且像集为凸集。
]
#proof[近凸函数的单叶性由沿连线积分并利用 $g$ 的凸性得到；星形与解析刻画的等价由辐角原理给出；$cal(U)$ 的判别法则排除 $f(z)/z$ 的零点并控制其对数导数。]

若 $p = q compose omega$，其中 $omega$ 为 $bb(D)$ 的自映射且 $omega(0)=0$，则称 $p$ 从属于 $q$。当 $q$ 单叶、$q(0)=0$ 且像集为凸集时，Rogosinski 定理给出系数界 $abs(p_n) <= abs(q_1)$；从属于 $cal(C)$ 的函数满足 $abs(p_n) <= 1$，而 $z |-> q(z^n)$ 使该界取等，星形而非凸的 Koebe 函数说明凸性假设不可去。对 $bb(D)$ 上绝对值不超过 $1$ 的全纯函数 $psi$，有 $abs(psi'(0)) <= 1 - abs(psi(0))^2$、$abs(psi_2) <= 1 - abs(psi(0))^2$，对规范化的正实部函数有 $abs(p_3 - p_1 p_2) <= 2$。$k$ 次根变换 $F_k(z) = z exp(H(z^k)/k)$ 满足 $F_k(z)^k = f(z^k)$ 并保持单叶性；反之，若 $g in cal(S)$ 的局部全纯逆为 $f$，则 $abs(b_k) <= 4^(k-1)$（$k >= 2$）。

设 $P in bb(C)[z]$ 的次数为 $n >= 2$，且 $P'(z) != 0$。Smale 比值定义为
$ gamma(P,z) = (1/abs(P'(z))) inf_(P'(w)=0) abs(P(z)-P(w))/abs(z-w) . $

#theorem[Smale 平均值定理及其对偶][
存在临界点 $w$ 使
$ abs(P(z) - P(w)) / abs(z - w) <= 4 abs(P'(z)) ; $
对偶地，存在临界点 $w$ 使差商不小于一个只依赖于 $n$ 的正下界。当 $n = 2$ 时，前式中的常数可改进为 $(n-1)/n = 1/2$，而后一式的下界为 $abs(P'(z))/2$。
]
#proof[关键是在不含临界值的圆盘上取 $P$ 的全纯逆分支，并把沿路径的提升与临界点的重心表示相结合；二次情形可直接计算。]

所用工具是解析隐函数分支与适当路径提升：$G(eta_0,u_0)=0$ 且 $partial_u G(eta_0,u_0) != 0$ 时存在局部唯一的全纯分支；对多项式，只要圆盘不含临界值便有全纯逆分支。由此可表述 Smale 猜想的弱形式、尖锐形式与规范化形式以及 Dubinin–Sugawa 对偶猜想，尖锐形式蕴含弱形式。

== 单位圆盘上的单叶函数、势论与 T 对偶

记 $bb(D)=lr(\{z in bb(C) | abs(z)<1\})$。若 $f$ 在 $bb(D)$ 上全纯且单射，并满足 $f(0)=0$、$f'(0)=1$，则称 $f$ 属于规范单叶函数类 $cal(S)$。Koebe 函数及其旋转
$ k_theta(z)=frac(z,(1-upright("e")^(i theta)z)^2) $
属于 $cal(S)$，其 Taylor 展开为 $sum_(n>=0)(n+1)upright("e")^(i n theta)z^(n+1)$，并遗漏射线 $lr(\{-(1/4)upright("e")^(-i theta)t | t>=1\})$。若 $g$ 在外域 $lr(\{abs(zeta)>1\})$ 上全纯单射且
$ g(zeta)=zeta+b_0+sum_(n=1)^infinity b_n zeta^(-n), $
则称其为外域单叶展开；对 $f in cal(S)$，$g(zeta)=1/f(1/zeta)$ 即是这样的展开，且 $b_0=-f''(0)/2$。对 $z_0 in bb(D)$，圆盘 Möbius 重整化
$ F_(z_0)(w)=frac(f((w+z_0)/(1+overline(z_0)w))-f(z_0),(1-abs(z_0)^2)f'(z_0)) $
仍属于 $cal(S)$，其二次 Taylor 系数为 $frac(1,2)(1-abs(z_0)^2)frac(f''(z_0),f'(z_0))-overline(z_0)$。

#theorem[Gronwall 面积定理与 Koebe 畸变][
设 $g$ 为外域单叶展开，则
$ sum_(n=1)^infinity n abs(b_n)^2 <= 1. $
等号成立当且仅当 $abs(b_1)=1$ 且 $b_n=0$（$n>=2$），此时 $g$ 是 Joukowski 映射 $zeta+b_0+b_1 zeta^(-1)$。

设 $f in cal(S)$，$z in bb(D)$。则 $abs(f''(0)/2)<=2$，等号成立当且仅当 $f=k_theta$；并且
$ frac(1-abs(z),(1+abs(z))^3)<=abs(f'(z))<=frac(1+abs(z),(1-abs(z))^3), quad frac(1-abs(z),1+abs(z))<=abs(frac(z f'(z),f(z)))<=frac(1+abs(z),1-abs(z)). $
特别地，$lr(\{abs(w)<1/4\}) subset f(bb(D))$，即 $f$ 遗漏的每个值 $w$ 都满足 $abs(w)>=1/4$。
]
#proof[
面积不等式由 Laurent 展开与 Green 公式比较像域面积得到，等号迫使高阶系数消失。系数界来自把面积定理应用于 $f$ 的奇平方根提升 $h$（$h(z)^2=f(z^2)$）；畸变估计则是在 $z$ 处作 Möbius 重整化后重复同一论证。
]

此外，若 $f$ 在闭圆盘上全纯且边界绕数处处不超过 $1$，则 $f$ 在 $bb(D)$ 上单射，并把 $bb(D)$ 同胚地映到其绕数内部；圆盘的单叶内半径恰为 $2$。

Grunsky 核 $F_f(z,w)$ 是 $bb(D) times bb(D)$ 上对称的二元全纯函数，由差商核的全纯对数分支给出，在 Koebe 情形化为 $log(1-z w)$；其 Taylor 系数 $gamma_(n,k)(f)$ 构成对称矩阵，并与 $g$ 的 Faber 多项式系数相对应。

#theorem[de Branges 系数定理][
对任意 $f in cal(S)$ 与整数 $n>=1$，
$ abs(frac(f^((n))(0),n!))<=n. $
对每个 $n$ 与 $theta$，$k_theta$ 达到等号；去掉单射性或缩小定义域时结论均不再成立。
]
#proof[
Grunsky 不等式给出系数平方和的加权控制。把它与 Lebedev–Milin 指数不等式以及由 Jacobi 多项式部分和定义的 de Branges 权函数结合；权函数的单调性与非负性来自 Askey–Gasper 正性。由此得到 Herglotz 型速度正性，再对规范单叶从属链作离散步逼近即得 Milin 对数系数不等式，最后经 Milin–Robertson 约化推出系数界。
]

此外，$cal(S)$ 中每个函数都属于 $H^p(bb(D))$（$0<p<1/2$），而 Koebe 函数不属于 $H^(1/2)(bb(D))$，说明指数是精确的。

设 $u$ 在开集 $U subset bb(C)$ 上次调和，即其值可取 $-infinity$ 并逐点满足圆平均值不等式。若非负函数 $phi$ 满足 $log phi$ 在 $U$ 上次调和，则称 $phi$ 在 $U$ 上对数次调和。

#theorem[比较原理与可去奇点][
设 $u$ 在开集 $U$ 上次调和。若闭圆盘 $overline(B)(c,R) subset U$，$g$ 在其边界圆周上连续且 $u<=g$，则 $u$ 在该圆盘内不超过 $g$ 的 Poisson 积分；若 $U$ 有界且 $u$ 在每个边界点处的上极限不超过 $0$，则 $u<=0$。

若 $u$ 在 $U without \{z_0\}$ 上次调和，并在某个去心圆盘上有上界，则 $u$ 可延拓为 $U$ 上的次调和函数；对数次调和函数有同样的可去奇点定理。
]
#proof[
比较原理是圆周上的最大值原理与圆平均值不等式的推论。可去奇点情形中，Ransford 的边界亏损积分有限性保证 $u$ 在几乎所有小圆周上可积，再由圆平均值不等式控制圆心处的值。
]

调和函数是次调和的，减去调和函数保持次调性。对数次调和性对逐点乘积、非负数乘、非负幂与逐点最大封闭，全纯函数的模是对数次调和的；例如 $abs(z)^2$ 在 $bb(C)$ 上对数次调和，而 $1-abs(z)^2$ 在 $bb(D)$ 上不是。

圆盘自同构是形如 $z mapsto u (z-a)/(1-overline(a)z)$ 的全纯双射。

#theorem[圆盘自同构的分类与边界动力学][
每个圆盘自同构 $phi$ 诱导单位圆周上的同胚，并满足 Herglotz–Poisson 恒等式
$ op("Re") frac(phi(w)+phi(z),phi(w)-phi(z))=abs(phi'(w))^(-1) op("Re") frac(w+z,w-z). $
若 $phi != id$，则它恰为下列三类之一：椭圆型（有圆盘内不动点）、双曲型（圆周上两个不动点）、抛物型（圆周上唯一不动点）。后两类分别共轭于标准形 $z mapsto ((1+d)z+(1-d))/((1+d)+(1-d)z)$（$0<d<1$）与 Cayley 平移，且其边界轨道在非不动点处单射。
]
#proof[
分类由不动点在圆盘内外的分布给出。把双曲型与抛物型共轭到标准形后，迭代公式由显式共轭算出，轨道单射性随之成立。
]

#theorem[Blaschke 商与模一水平曲线][
若复有理函数 $r$ 在单位圆周上无穷多个点满足 $abs(r(z))=1$，则 $r$ 是两个有限 Blaschke 乘积之商；反之，这种商在圆周上无极点且处处取模一。设 $p_1,p_2$ 为复有理函数，则或者 $lr(\{abs(p_1)=1\}) inter lr(\{abs(p_2)=1\})$ 至多含 $(op("deg") p_1+op("deg") p_2)^2$ 个点，或者存在有理函数 $q$ 与 Blaschke 商 $b_1,b_2$，使 $p_1$ 与 $p_2$ 分别等于 $b_1$ 与 $b_2$ 同 $q$ 的复合。
]
#proof[
圆周上取模一的条件迫使 $r$ 与其反射共轭满足恒等式，由零点分布即可写成 Blaschke 商。二分法先对公共右因子 $q$ 作分解，剩余部分的交点由次数界控制。
]

在紧致玻色子方面，半径为 $R$ 的圆紧化给出手征动量对 $(n/R+w R, n/R-w R)$，对角位移轨形把半径变为 $(W/N)R$。

#proposition[Tambara–Yamagami 融合环与环面 T 对偶][
在整融合环 $bb(Z)[bb(Z)_k] plus.o bb(Z)cal(D)$ 中，
$ eta_a eta_b=eta_(a+b), quad eta_a cal(D)=cal(D), quad cal(D)^2=sum_(a in bb(Z)_k) eta_a, $
且当 $k>=2$ 时 $cal(D)$ 不可逆。
设 $Lambda in "GL"_2(bb(R))$，$B$ 为二阶实反对称矩阵，令 $G=Lambda^upright("T")Lambda$。由 $G$ 与 $Lambda^upright("T")B Lambda$ 构造的广义 Narain 度量 $cal(G)$ 对称、正定，并满足 $cal(G)eta cal(G)=eta$，其中 $eta$ 是 $(2,2)$ 型配对。任意模参数对 $(tau,rho)$ 都可由这样的 $(Lambda,B)$ 实现；位移轨形、镜像、时空反演与 $"SL"(2,bb(Z))^2$ 的作用均使 $cal(G)$ 按相应的矩阵合同变换。
]
#proof[
融合规则由 $eta_a$ 与 $cal(D)$ 在基上的乘法验证，$cal(D)$ 不可逆是因为其平方的系数和大于 $1$。度量性质由分块矩阵的显式表达与 $G$ 的正定性得到；协变性则逐一核对各变换在电荷格上的整表示。
]

== 加权解析函数空间与加权复合算子

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘。圆盘上的径向权是指在 $[0, 1)$ 上严格正、连续、不增并且在 $t -> 1$ 时趋于 $0$ 的函数 $v$；附加 $v(0) = 1$ 时称其为规范化的。整函数情形所用的权是 $[0, infinity)$ 上严格正、连续、不增，并且对每个 $k$ 都有 $t^k v(t) -> 0$ 的函数。权序列则从另一个方向给出这族权的来源。

#definition[权与加权空间][
对同一类的两个权 $v_1, v_2$，若存在 $C >= 1$ 使 $v_2(t) <= C v_1(t)$ 处处成立，记 $v_1 prec v_2$；互相控制时记 $v_1 tilde.eq v_2$。称权为对数凸的，若 $t |-> -log v(e^t)$ 在其定义域上是凸函数；圆盘权还常换成平移权 $w(t) = (1 - t) v(t)$。

设 $M = (M_p)_(p in bb(N))$ 为正数序列，满足 $M_0 = 1$ 与 $M_p^(1/p) -> infinity$。称 $M$ 为对数凸的，若对 $p >= 1$ 有 $M_p^2 <= M_(p-1) M_(p+1)$；称其具有适度增长性，若存在 $C >= 1$ 使 $M_(p+q) <= C^(p+q+1) M_p M_q$。它的伴随函数定义为 $omega_M(t) = sup_p log frac(M_0 t^p, M_p)$（$t > 0$），由此得到整函数权 $v_M(t) = e^(-omega_M(t))$ 与圆盘权 $v_(M,bb(D))(t) = e^(-omega_M(1/(1-t)))$。序列之间的比较由 $(M_p/N_p)^(1/p)$ 是否有界以及是否趋于 $0$ 给出，分别称为增长控制与严格增长控制。Gevrey 序列 $(p!)^s$ 是规范化的对数凸权序列，而常值序列 $1$ 不是权序列。

给定权 $v$，$H_v^infinity(bb(D))$ 是圆盘上全纯且 $abs(f(z)) v(abs(z))$ 有界的函数所成的空间，$H_v^0(bb(D))$ 是其中加权模在 $abs(z) -> 1$ 时趋于 $0$ 的函数构成的闭子空间；整函数的情形同样定义 $H_v^infinity(bb(C))$ 与 $H_v^0(bb(C))$。
]

#theorem[加权空间的基本性质][
每个 $H_v^infinity$ 与 $H_v^0$ 都是完备的，$H_v^0$ 等距地嵌入 $H_v^infinity$，单项式 $z |-> z^n$ 属于这两个空间。若 $v_1 prec v_2$，则有连续的线性包含 $H_(v_1)^infinity arrow.r.hook H_(v_2)^infinity$。在整函数的情形，范数收敛蕴含逐点收敛，点值映射 $f |-> f(z)$ 连续且其范数不超过 $v(abs(z))^(-1)$，多项式在 $H_v^0(bb(C))$ 中按范数稠密。
]

更一般地，可以取圆盘上连续且严格正的权 $nu$。此时 $H_nu^infinity(bb(D))$ 是使 $norm(f)_nu = sup_(z in bb(D)) nu(z) abs(f(z))$ 有限的全纯函数空间，它仍是 Banach 空间，逐点估计 $abs(f(z)) <= nu(z)^(-1) norm(f)_nu$ 在每个紧子集上一致成立。取 $nu(z) = (1 - abs(z)^2)^alpha$ 得到增长空间 $A^(-alpha)(bb(D))$；取常值权 $1$ 则回到 $H^infinity(bb(D))$，其中的单项式范数恒为 $1$。

当 $-1 < alpha$ 时，规范化的加权面积测度 $dif A_alpha(z) = frac(alpha + 1, pi) (1 - abs(z)^2)^alpha dif A(z)$ 是圆盘上的概率测度，其径向矩由 Beta 积分给出。相应的加权 Bergman 空间 $A_alpha^p(bb(D))$（$0 < p < infinity$）是完备的准 Banach 空间；当 $p >= 1$ 时，它与未规范化的加权 Bergman 空间只相差一个依赖于 $alpha$ 的常数因子。

圆盘上的对合自同构 $sigma_a(z) = frac(a - z, 1 - overline(a) z)$ 交换 $a$ 与 $0$，并满足 $1 - abs(sigma_a(z))^2 = frac((1 - abs(a)^2)(1 - abs(z)^2), abs(1 - overline(a) z)^2)$。以它为基础的检验函数为 $f_(a, gamma, k)(z) = (frac(1 - abs(a)^2, (1 - overline(a) z)^2))^gamma sigma_a(z)^k$。

#theorem[检验函数、单项式与乘子][
函数 $f_(a, gamma, k)$ 关于 $(a, z)$ 连续且关于 $z$ 全纯，它在 $a$ 处低于 $k$ 阶的导数消失，而 $k$ 阶导数满足
$ f_(a, gamma, k)^((k))(a) = (-1)^k k! (1 - abs(a)^2)^(-(k + gamma)) $.
取 $gamma = 0$ 与 $gamma = alpha$ 分别得到 $H^infinity(bb(D))$ 与 $A^(-alpha)(bb(D))$ 中的检验函数，后者的范数与 $(k + 1)^(-alpha)$ 同阶。

在 $A_alpha^p(bb(D))$ 中，点值与各阶导数均有按 $(1 - abs(z)^2)^(-(k + (alpha + 2)/p))$ 衰减的估计，单项式范数满足 $norm(z^m) asymp (m + 1)^(-(alpha + 1)/p)$。当 $p = 2$ 时有 Parseval 恒等式 $norm(f)^2 = sum_n c_(alpha, n) abs(a_n)^2$，其中 $a_n$ 为 Taylor 系数，$c_(alpha, n) = n! frac(Gamma(alpha + 2), Gamma(n + alpha + 2))$；并且 $alpha$ 增大时 $L^2(dif A_alpha)$ 范数不增。

设 $-1 < alpha <= beta$。全纯函数 $g$ 是 $A_alpha^2(bb(D))$ 到 $A_beta^2(bb(D))$ 的逐点乘子，当且仅当 $g in A^(-(beta - alpha)/2)(bb(D))$；径向膨胀 $z |-> g(a z)$（$abs(a) < 1$）不增大乘子范数。模型乘子 $g_0(z) = (1 - z^2)^(-(beta - alpha)/2)$（$alpha < beta$）的乘子范数满足
$ norm(g_0)_M^2 <= 2^(-(beta - alpha)) frac(Gamma(beta + 2), Gamma(alpha + 2)) (frac(Gamma(1 + alpha/2), Gamma(1 + beta/2)))^2 $.
]

#proof[点值与导数估计由圆盘上的 Cauchy 估计给出，单项式范数的阶则由径向积分的 Beta 矩公式算出，Parseval 恒等式来自单项式系的正交性。乘子的刻画在增长空间与核函数检验之间互相转换；模型乘子的界归结为 Legendre 的 Gamma 倍元公式与 Gauss 超几何求和定理。]

设 $H^2$ 为单位圆盘上的 Hardy 空间，$k_w$ 为 Szegő 再生核。对 $psi in H^infinity(bb(D))$ 与圆盘的全纯自映射 $phi$，解析 Toeplitz 算子 $T_psi$ 由 $(T_psi x)(z) = psi(z) x(z)$ 唯一确定，加权复合算子定义为 $W_(psi, phi) = T_psi C_phi$。旋转给出的酉共轭把 $W_(psi, phi)$ 变为符号旋转后的同类算子，因而谱在旋转下不变。

#theorem[加权复合算子的谱][
算子范数满足 $norm(T_psi) = sup_(z in bb(D)) abs(psi(z))$，伴随算子在再生核上的作用为 $T_psi^* k_w = overline(psi(w)) k_w$ 与 $W_(psi, phi)^* k_w = overline(psi(w)) k_(phi(w))$。复合算子 $C_phi$ 可逆当且仅当 $phi$ 有全纯的双侧逆；$W_(psi, phi)$ 可逆当且仅当 $T_psi$ 与 $C_phi$ 均可逆。

若迭代 $phi^((n))$ 在圆盘上一致收敛于 $a$，则 $0$ 属于 $W_(psi, phi)$ 的谱；若 $psi$ 在 $a$ 处连续，则 $sigma(W_(psi, phi)) subset sigma(psi(a) C_phi)$。对每个 $n$ 还有
$ sigma(W_(psi, phi)) union \{0\} = sigma(W_(psi^((n)), phi)) union \{0\} $.
若 $psi(a) != 0$，则 $psi(a) C_phi$ 的每个特征值都属于 $W_(psi, phi)$ 的近似点谱；若 $C_phi$ 的点谱在谱中稠密，则两个谱相等。
]

#proof[伴随作用由再生核的再生性质直接算出，范数公式的下界取自再生核、上界来自 $H^infinity$ 的乘子作用。谱包含关系利用符号替换 $psi |-> psi^((n))$（其中 $psi^((n)) = psi compose phi^((n))$）下迭代算子之间的关系，并结合近似点谱在一致收敛下的稳定性；可逆性部分则由分解 $W_(psi, phi) = T_psi C_phi$ 与复合算子可逆性的刻画得到。]

== 加权 Hardy 空间与高阶加权 Dirichlet 空间

设 $beta.alt : bb(N) -> bb(R)$ 为正数列。若每项严格为正，且在扩充实数中 $1 <= op("liminf")_(n -> infinity) root(n, beta.alt_n)$，则称 $beta.alt$ 为一个圆盘权；等价地，存在 $r in [0, 1)$ 使 $r^n <= beta.alt_n$ 对充分大的 $n$ 成立。常数权 $1$、Bergman 权 $1/(n+1)$ 与 Dirichlet 权 $n+1$ 都是圆盘权，而 $2^(-n)$ 不是。

#definition[加权 Hardy 空间][设 $beta.alt$ 为圆盘权。$H^2(beta.alt)$ 是单位圆盘上形如 $f(z) = sum_(n=0)^infinity a_n z^n$ 的全纯函数所成的空间，其范数由 $norm(f)^2 = sum_(n=0)^infinity abs(a_n)^2 beta.alt_n$ 给出。]

系数映射 $f -> (a_n sqrt(beta.alt_n))_n$ 是到 $ell^2(bb(N), bb(C))$ 的线性等距同构，故 $e_n(z) = z^n / sqrt(beta.alt_n)$ 构成标准正交基。权的比较给出连续嵌入：若 $beta.alt^1_n <= C beta.alt^2_n$，则 $H^2(beta.alt^2)$ 连续嵌入 $H^2(beta.alt^1)$；两权互相控制时两空间同构；对本质递减的权，以尾部上确界包络替换 $beta.alt$ 不改变空间。圆盘内点 $z$ 处的再生核为 $K_z(w) = sum_(n=0)^infinity (overline(z) w)^n / beta.alt_n$，点值泛函与各阶导数泛函均连续。经典空间是其中的两个特例：$H^2(bb(D))$ 与 $H^2(1)$ 等距同构，Bergman 空间与 $H^2((n+1)^(-1))$ 等距同构。

#theorem[Schur 条件与乘子代数][设 $w$ 为圆盘权。若存在 $C > 0$ 使 $sum_(k=0)^n w_n / (w_k w_(n-k)) <= C$ 对所有 $n$ 成立，则 $H^2(w)$ 在逐点乘法下成为 Banach 代数，且 $norm(f g) <= sqrt(C) norm(f) norm(g)$；此时圆盘上的全纯函数 $f$ 诱导有界乘子算子，当且仅当 $f$ 属于有界全纯函数代数。]

权 $w_n = (n+1)^2$ 可取 $C = 8$，而常数权不满足任何这样的条件，这解释了 $H^2$ 不在逐点乘法下封闭。乘子算子的范数与 $norm(f)$ 等价，其伴随以再生核为特征向量。算子 $T$ 是 Hilbert–Schmidt 算子当且仅当 $sum_n norm(T e_n)^2 / w_n$ 收敛；对 $abs(a) < 1$，膨胀复合算子 $f mapsto (z mapsto f(a z))$ 是压缩且为 Hilbert–Schmidt 算子，其 Hilbert–Schmidt 范数的平方为 $(1 - abs(a)^2)^(-1)$。

若全纯自映射 $phi$ 的预复合保持 $H^2(beta.alt)$，闭图定理给出有界复合算子 $C_phi f (z) = f(phi(z))$。对常数权这正是 Littlewood 从属原理；对本质递减的权，任何固定原点的 $phi$ 都满足该条件，条件乘子 $f mapsto w(z) f(psi(z))$ 的保持性也由常数权提升而来。Schwarz 共轭 $f mapsto (z mapsto overline(f(overline(z))))$ 是共轭线性等距对合；若 $C_phi$ 与它对称，则 $phi(z) = phi'(0) z$。

#theorem[Kacnel'son 对角相似定理][设 $H$ 为复 Hilbert 空间，$(b_n)_(n >= 0)$ 为其可数 Hilbert 基，$M$ 为 $H$ 上的有界线性算子。设 $(gamma_n)$ 为正的单调不减数列，并满足有序消失条件：若 $gamma_m < gamma_n$，则 $lr(chevron.l b_m, M b_n chevron.r) = 0$。则存在唯一的有界算子 $Gamma^(-1) M Gamma$，其矩阵元为 $(gamma_n / gamma_m) lr(chevron.l b_m, M b_n chevron.r)$，并且 $norm(Gamma^(-1) M Gamma) <= norm(M)$。]

#proof[令 $U_t$ 为逐坐标乘以 $e^(i t rho_n)$ 的酉算子，把 $U_(-t) M U_t$ 对归一化 Lorentz 核 $(pi (1 + t^2))^(-1)$ 作 Bochner 积分。该核与 $e^(i x t)$ 配对得到 $e^(-abs(x))$，故平均后的算子在矩阵元上恰为 $Gamma^(-1) M Gamma$；积分平均不增范数，结论随之而来。]

条件不能减弱：以权 $gamma_n = n+1$ 相似前向移位，得到范数恰为 $1$ 的有界加权移位；若改用上三角的秩一算子，或把权换成非单调的或处处非零的负数列，则具有上述矩阵元的算子不再有界。

设 $mu$ 为单位圆周上的正 Borel 测度，$P_mu$ 为其 Poisson 积分，$m >= 1$。高阶加权 Dirichlet 积分为 $ D_(mu, m)(f) = frac(1, m! (m-1)!) integral_D abs(f^((m))(z))^2 P_mu(z) (1 - abs(z)^2)^(m-1) dif A(z) $，$m = 0$ 时取径向的 Hardy 型上确界。记 $sigma$ 为归一化弧长测度，圆周平均的 Parseval 恒等式给出 $D_(sigma, m)(f) = sum_(k >= m) binom(k, m) abs(a_k)^2$，特别地 $D_(sigma, m)(z^k) = binom(k, m)$，且有降阶不等式 $D_(sigma, m-1)(f) <= abs(a_(m-1))^2 + m D_(sigma, m)(f)$；对一般测度，单项式的积分等于 $mu$ 的总质量乘以同一二项式系数。

记 $cal(H)_(mu, m)$ 为使 $D_(mu, m)(f) < infinity$ 的全纯函数空间，其中前 $m$ 个 Taylor 系数为零者记为 $hat(cal(H))_(mu, m)$。半内积由 $m$ 阶导数的面积积分给出，它在 $hat(cal(H))_(mu, m)$ 上正定并使其成为 Hilbert 空间；$D_(mu, m)(f) = 0$ 当且仅当 $f$ 是次数不超过 $m-1$ 的多项式，故 $cal(H)_(mu, m)$ 线性同构于 $bb(C)^m$ 与 $hat(cal(H))_(mu, m)$ 的直和。当 $mu = sigma$ 时，归一化单项式 $binom(k+m, m)^(-1/2) z^(k+m)$ 构成标准正交系，移位 Taylor 部分和依范数收敛，单项式张成稠密子空间。点值与至多 $m$ 阶导数的点值泛函在圆盘的紧子集上一致有界。

对单位圆周上的 $zeta$ 与 $kappa > 0$，令 $Omega_zeta(kappa) = lr(\{ z | abs(z) < 1 and abs(z - zeta) < kappa sqrt(1 - abs(z)^2) \})$；这样的 oricyclic 逼近区域包含相应的 Stolz 区域。

#theorem[高阶局部 Douglas 公式][设 $m >= 1$，$zeta$ 在单位圆周上，$f$ 在单位圆盘上全纯。则 $D_(delta_zeta, m)(f) < infinity$ 当且仅当存在 $alpha in bb(C)$ 与全纯函数 $g$，使 $f(z) = alpha + (z - zeta) g(z)$ 且 $D_(sigma, m-1)(g) < infinity$。此时 $D_(delta_zeta, m)(f) = D_(sigma, m-1)(g)$，沿每个 $Omega_zeta(kappa)$ 有 $f(z) -> alpha$，且分解 $(alpha, g)$ 唯一。]

#proof[反向将分解代入 Parseval 公式并逐项比较 Taylor 系数。正向取 $alpha$ 为径向极限，令 $g(z) = (f(z) - alpha)/(z - zeta)$，利用系数递推 $b_k - zeta b_(k+1) = a_(k+1)$ 把两种积分化为同一级数；$g$ 属于 Hardy 型空间，故 $f$ 沿 oricyclic 区域趋于 $alpha$。]

作为推论，$f$ 的 Taylor 级数在 $zeta$ 处收敛到 $alpha$，当 $m >= 3$ 时该收敛是无条件的；有限个 Dirac 测度的正组合可逐点化为上述公式，其有限性等价于每个支点处的有限性。反例是 $(1 - z)^(-1)$，它在 $1$ 处的 Dirac 积分对每个 $m >= 1$ 都发散；而 $m = 1$ 时，即使 Dirac 积分有限，边界 Taylor 级数的无条件收敛仍可能失败。

== 无零点多项式的对数逼近与 Denjoy–Wolff 映射的极值双曲速率

设 $I subset.eq bb(C)$ 为实单位区间 $[0, 1]$ 在复平面中的像。对 $delta > 0$，记
$ U_delta = lr(\{ z in bb(C) | d(z, I) < delta \}) $
为 $I$ 的开邻域。点 $z$ 到 $I$ 的最近点恰为 $min(max("Re" z, 0), 1)$，因此 $d(z, I) <= r$ 蕴含 $norm(z) <= 1 + r$。集合 $U_delta$ 是开凸集，当 $delta > 0$ 时单连通，并且随 $delta$ 单调增大；这些是把多项式的零点排除在外所需的全部几何条件。

#definition[保角多项式][
对每个 $delta > 0$，存在有理系数多项式 $phi_delta in bb(Q)[X]$、目标点 $w_0(delta) in (0, 1)$、次数界 $D(delta) >= 2$ 以及尺度参数 $S(delta)$，使得 $phi_delta(0) = 0$，$phi_delta(w_0(delta)) = 1$，$op("deg") phi_delta <= D(delta)$，并且
$ phi_delta lr(\{ w in bb(C) | norm(w) <= 1 \}) subset.eq U_delta . $
]

#proof[由单位圆盘到 $U_delta$ 的保角映射的有理多项式逼近及其径向压缩得到；次数界 $D(delta)$ 关于 $1/delta$ 指数增长，而 $1 - w_0(delta)$ 由 $S(delta)$ 控制。]

#theorem[无零点多项式的对数逼近][
设 $g in bb(C)[X]$ 的次数不超过 $n$，$g(0) = 1$，且 $g$ 在 $U_delta$ 上无零点。则存在 $U_delta$ 上满足 $L(0) = 0$ 与 $exp(L(w)) = g(w)$ 的全纯对数分支 $L$、只依赖于 $n$、$delta$、$epsilon$ 的截断阶 $K$，以及关于前 $K$ 个系数的有理系数多元多项式 $P_(K, delta)$，使得
$ norm(L(1) - P_(K, delta)(g_1, dots, g_K)) <= epsilon . $
]

#proof[把 $g$ 与保角多项式复合后在单位圆盘上展开对数幂级数并截断；截断阶的量级为 $exp(O(1/delta)) (1 + log(n / min(epsilon, 1)))$，误差由尾部估计给出。]

用 $g$ 在 $0$ 处的各阶导数值代替系数，可得同一逼近的导数变量版本；对实系数多项式 $p$ 作特例化，则得到 $p(1) > 0$ 以及 $P_(K, delta)$ 对 $log p(1)$ 的逼近。反之，若只要求多项式在 $[0, 1]$ 上严格为正而不在其复邻域上无零点，则任何只依赖前 $K$ 个系数的 $K$ 元多项式都无法在所有这类多项式上一致逼近 $log p(1)$。

以下设 $bb(H)$ 为上半平面。对 $c > 0$，记无穷远处的非切向扇形
$ S_c = lr(\{ w in bb(H) | abs("Re" w) < c "Im" w \}) . $
在旋转 Cayley 变换 $z |-> I (tau + z) / (tau - z)$（$norm(tau) = 1$）下，$S_c$ 中趋于无穷的极限与 $tau$ 处 Stolz 区域内的非切向极限相互对应。由此得到上半平面自同构在无穷远处的刚性：若一个双全纯自同构把 $bb(H)$ 中余有界的部分仍送到余有界集，则它必为 $w |-> a w + b$，其中 $a > 0$，$b in bb(R)$；圆盘到上半平面的对应结论给出 $psi(z) = a I (tau + z) / (tau - z) + b$。

#definition[双曲圆盘映射与极值双曲速率][
设 $g$ 为单位圆盘的全纯自映射，在圆盘内无不动点，其 Denjoy–Wolff 点 $tau$ 位于单位圆周上，角导数 $alpha in (0, 1)$；称这样的 $g$ 为双曲圆盘映射。更一般地，设 $Omega$ 为双曲域，记 $g^([n])$ 为第 $n$ 次迭代。称 $g$ 在 $Omega$ 上以乘子 $alpha$ 达到极值双曲速率，若存在 $z, w in Omega$ 与常数 $C$，使
$ abs(d_Omega (g^([n]) z, w) - n log(1 / alpha)) <= C quad (n in bb(N)) . $
]

该条件与基点和初始点的选取无关，并在双全纯共轭下保持；在 $bb(H)$ 上，域双曲距离就是 Poincaré 度量。对双曲圆盘映射，每条正向轨道从某一步起始终落在 $tau$ 处的同一个 Stolz 区域内，因而迭代是非切向收敛的。

#theorem[迭代轨道上的定量速率][
设 $g$ 为单位圆盘的全纯自映射。

+ 若 $g$ 为双抛物型，则对任意 $z, w$ 有 $d(g^([n]) z, g^([n]) w) -> 0$，且步长 $d(g^([n+1]) z, g^([n]) z) -> 0$；非自同构的椭圆型映射同样具有前一条压缩性质。
+ 若 $g$ 在单位圆周上一点 $p$ 处的边界角导数 $delta$ 满足 $0 <= delta < 1$，则对每个 $z$ 级数 $sum_n (1 - norm(g^([n]) z))$ 收敛；特别地，双曲型映射具有满足 $0 < delta < 1$ 的边界 Denjoy–Wolff 点，因而属于这种情形。
+ 若某条轨道的步长最终满足 $2 d(g^([n+1]) z_0, g^([n]) z_0) <= 1 / n + C / n^r$，其中 $r > 1$，则双曲距离至多对数增长，$1 - norm(g^([n]) z)$ 具有反线性下界，而级数 $sum_n (1 - norm(g^([n]) z))$ 发散。
]

#proof[成对双曲距离的单调下降来自 Schwarz–Pick 引理；各条结论分别由各类 Cowen 模型下的双曲度量渐近、角导数给出的 Julia 极限圆收缩，以及步长与径向距离之间的比较得到。]

圆盘的 Poisson 核 $P_z(zeta)$ 满足精确的 Möbius 比值恒等式，并由此得到双曲 Harnack 下界 $exp(- 2 d(z, w)) P_w(zeta) <= P_z(zeta)$ 与逐点振荡估计 $abs(P_z(zeta) - P_w(zeta)) <= (exp(2 d(z, w)) - 1) P_w(zeta)$。对绝对值不超过 $M$ 的边界函数积分，Poisson 积分的振荡被 $M (exp(2 d(z, w)) - 1)$ 控制。因此，若 $u$ 是 $g$-不变的有界 Poisson 积分，且成对双曲距离趋于零，则 $u(z) = u(w)$；特别地，双抛物型映射的不变有界 Poisson 积分必为常数。

现设 $f$ 为 $bb(H)$ 的全纯自映射，$lambda > 1$，并且 $f(w) / w$ 在每个扇形 $S_c$ 中非切向地趋于 $lambda$。作为 Pick 函数，$f$ 有唯一的 Nevanlinna 表示，其线性系数为 $lambda$、测度 $mu$ 有限。相应的虚部恒等式给出 Julia 型估计 $lambda "Im" w <= "Im" f(w)$，从而每条正向轨道在 $bb(H)$ 中趋于无穷，且沿轨道的虚部比趋于 $lambda$。

#theorem[极值双曲速率的判据][
在上述假设下，以下三条等价：

+ $f$ 在 $bb(H)$ 上以乘子 $lambda$ 达到极值双曲速率；
+ Nevanlinna 测度满足 $integral log(1 + abs(t)) dif mu < infinity$；
+ $f$ 的任一全纯 Koenigs 线性化 $H$，即满足 $H(f(w)) = lambda H(w)$ 的映射 $H : bb(H) -> bb(H)$，在每个扇形中满足 $H(w) / w -> 1$。
]

#proof[由对数可积性构造归一化线性化 $Psi(w) = lim_(n -> infinity) f^([n])(w) / lambda^n$，再在扇形上作局部全纯反演并比较 Poincaré 距离；反向则由沿扇形轨道的距离增长与 $H$ 的渐近行为推出。]

圆盘版本给出对应的刻画：若 $g$ 是以 $tau$ 为 Denjoy–Wolff 点、乘子为 $alpha$ 的双曲圆盘映射，$h$ 是满足 $h(g(z)) = alpha^(-1) h(z)$ 的全纯线性化，则 $g$ 达到极值双曲速率当且仅当 $h$ 在 $tau$ 处具有相应的非切向渐近行为。

#example[达到与未达到极值速率的映射][
双曲 Möbius 自同构 $z |-> (1 + 3 z) / (3 + z)$ 以 $tau = 1$ 为 Denjoy–Wolff 点、乘子 $alpha = 1 / 2$，并达到极值双曲速率；上半平面的伸缩 $w |-> 2 w$ 以恒等映射为线性化，同样达到极值速率。反之，抛物平移 $w |-> w + 1$ 不具有 $n log 2 + O(1)$ 形式的极值增长。
]

== 可压缩 Euler 方程的熵结构、基本波与复 Hessian 几何

设 $U = (rho, m, E)$ 为 $bb(R) times bb(R)^d times bb(R)$ 中的守恒状态，$rho$ 为密度，$m$ 为动量，$E$ 为总能量。对多方指数 $gamma > 1$，压强为 $p(U) = (gamma - 1)(E - norm(m)^2/(2 rho))$，声速满足 $c^2 = gamma p/rho$。物理容许状态集 $cal(G)_d = lr(\{ U | rho > 0, E - norm(m)^2/(2 rho) > 0 \})$ 是凸集。

#definition[容许状态的几何刻画][
令 $xi(v) = (norm(v)^2/2, -v, 1)$。则 $U in cal(G)_d$ 当且仅当 $rho > 0$ 且对一切 $v in bb(R)^d$ 都有 $chevron.l U, xi(v) chevron.r > 0$；等价地，以 $rho I_d$ 为首块的镶边对称矩阵正定。
]

以参考状态定义无量纲熵 $s = log(p/p_0) - gamma log(rho/rho_0)$，Tadmor 数学熵为 $eta(U) = - rho s/(gamma - 1)$；它与 $-rho log(p/((gamma - 1) rho^gamma))$ 仅差一个仿射项。改变参考状态只使熵增减一个关于 $rho$ 的线性项。

#theorem[熵对与粘性耗散][
设 $gamma > 1$。数学熵在 $cal(G)_d$ 上严格凸，其梯度 $w(U) = D eta(U)$ 给出熵变量。取熵通量 $f_(eta, j) = eta u_j$，则 $D f_(eta, j)(U) = chevron.l w(U), D F_j(U) chevron.r$，且 $chevron.l w(U), F_j(U) chevron.r - f_(eta, j)(U) = m_j$。对牛顿应力与 Fourier 热流，粘性熵产生恒非负，相应的扩散矩阵对称半正定。
]
#proof[严格凸性由 Hessian 的正定性给出；相容性与势恒等式由 $p$ 的表达式逐项求导得到。粘性部分中应力与熵变量的收缩相消，只余应力与速度梯度的收缩及热流项，二者分别非负。]

#proposition[双曲性与 Rusanov 不变域][
若 $gamma > 1$ 且 $U in cal(G)_d$，则第 $j$ 个方向通量的 Jacobi 矩阵可实对角化，特征值为 $u_j - c, u_j, dots, u_j + c$，特征多项式的实根也恰为这三个速度。若左右状态均容许且波速 $c_R$ 不小于两者的 $|u_j| + c$，则 Rusanov 中间状态仍属于 $cal(G)_d$。
]
#proof[显式构造左右特征向量矩阵并验证相似对角化；不变域由波移状态的能量恒等式与配方法得到。]

在径向对称下，标量场 $x |-> f(norm(x))$ 与向量场 $x |-> u(norm(x)) omega(x)$（$omega(x) = norm(x)^(-1) x$）的导数可以显式写出，向量场的散度为 $u'(r) + (d - 1) u(r)/r$。当 $gamma != 0, 1$ 且 $rho, c != 0$ 时，以声速表述的径向非守恒方程组等价于质量、动量、能量三个守恒型径向方程。特征线上的密度幂律 $mu(t) = |t/t_0|^alpha$ 是方程 $mu'(t) = (alpha/t) mu(t)$ 在 $(-infinity, 0)$ 上满足 $mu(t_0) = 1$ 的唯一解，$alpha < 0$ 时在 $t -> 0^-$ 处发散。

自相似约化状态由 Rankine–Hugoniot 关系连接：$1 + V_1 = ((gamma - 1)(1 + V_0)^2 + 2 C_0^2)/((gamma + 1)(1 + V_0))$，$C_1^2 = C_0^2 + (gamma - 1)/2 ((1 + V_0)^2 - (1 + V_1)^2)$。从静止前状态 $(0, 0)$ 出发得到 Guderley 波后状态 $V_1 = -2/(gamma + 1)$、$C_1 = sqrt(2 gamma (gamma - 1))/(gamma + 1)$，它满足 1-激波的 Lax 熵条件。节点处线性化的特征斜率与特征指数由 Wronskian 与判别式表示，并满足主指数占优与斜率的严格排序。

等熵情形 $p = C rho^gamma$ 的机械总能 $Phi(rho, m) = norm(m)^2/(2 rho) + C rho^gamma/(gamma - 1)$ 在 $rho > 0$ 上严格凸；在真空边界处它沿射线退化，而保守变量下 $rho -> 0^+$ 时动能项发散。相应的 Dafermos 相对熵给出弱解的稳定性。

#corollary[相对熵与弱强唯一性][
设 $C > 0$，$gamma > 1$。若积分相对熵在 $[0, T]$ 上连续并满足积分形式的 Dafermos 相对熵不等式，则有 Grönwall 型稳定性估计；特别地，若两个解具有相同初值，则它们几乎处处相等。
]

一维正压守恒律中，1-波与 3-波的激波曲线由 Hugoniot 因子给出，稀疏波由积分 $integral_(rho_1)^(rho_2) sqrt(P'(s))/s dif s$ 给出。当 $rho P''(rho) + 2 P'(rho) > 0$ 时比容压强函数严格凸，于是激波满足严格的 Lax 熵不等式，且左右波曲线恰交于唯一的正密度。

#definition[S 形分数流][
归一化区间 $[0, 1]$ 上的分数流 $f$ 称为 S 形的，如果 $f(0) = 0$、$f(1) = 1$，$f$ 在 $(0, 1)$ 上二阶可微，且存在唯一的拐点 $s^*$，使 $f$ 在 $[0, s^*]$ 上严格凸、在 $[s^*, 1]$ 上严格凹。
]

S 形分数流严格递增且 $f'(s^*) > 1$，因而存在唯一的内部不动点与唯一的左单位斜率点。弦切方程 $f'(s) = (f(s) - Lambda)/(s - Lambda)$ 在 $Lambda < 0$ 或 $Lambda > 1$ 时于 $(0, 1)$ 内恰有两个解，分居 $s^*$ 两侧；在端点 $Lambda = 0$ 时只有唯一的 Welge 点 $s_2 f'(s_2) = f(s_2)$ 位于 $(s^*, 1)$，在 $Lambda = 1$ 时只有唯一解位于 $(0, s^*)$。对称三次流 $f(s) = 3 s^2 - 2 s^3$ 以 $s^* = 1/2$ 为拐点，二次 Brooks–Corey 流在两相黏度为正时也是 S 形的。

在测度值解方面，支撑半径一致有界的 Young 测度序列在开集上弱星序列预紧，Tartar 判据把一致有界函数列的 Young 测度极限刻画为满足相应条件的测度值函数。自相似剖面族若在塌缩区间上集中质量而在其外趋于两态阶梯函数，则按分布收敛到带 Dirac 权的阶梯函数，其带真空隙的变体与提升到时空区域的情形同样成立。跳跃连续通量的不连续点集可数，并可由连续单调的 1-Lipschitz 参数化补全其图像。平面上的定量 div–curl 不等式则给出 $L^(p')$ 与 $W^(-1, p)$ 之间的定量控制。

最后考虑复几何。设 $S_k(A)$ 为复矩阵特征多项式系数的实部给出的第 $k$ 个基本对称不变量；对 Hermite 矩阵，它是特征值的第 $k$ 个基本对称多项式。记 $cal(L)(phi, z)$ 为实函数 $phi$ 在 $z$ 处的 Levi 矩阵。

#theorem[Gårding 锥与实复 Hessian 比较][
闭 Gårding 锥由满足 $S_j(A) >= 0$（$1 <= j <= m$）的 Hermite 矩阵组成。若 $A$ 属于该锥而 $B$ 半正定，则 $A + B$ 也属于该锥，且 $S_j(A) <= S_j(A + B)$。在 Hermite 半正定锥上 $A |-> (op("det") A)^(1/n)$ 是凹函数，Minkowski 行列式不等式成立。若 $phi$ 在 $z$ 附近为 $C^2$ 凸函数，$H$ 为其实 Hessian 矩阵，则 $op("det") H <= (2^n S_n(cal(L)(phi, z)))^2$。
]
#proof[单调性由 $S_j$ 的特征值表示推出；Minkowski 不等式由凹性沿 $t |-> A + t B$ 积分得到。实复比较先对实对称矩阵验证分块行列式恒等式，再取特殊化。]

此外，一阶复 Hessian 算子等于实 Euclid Laplace 算子的四分之一；Hermite 正定矩阵属于开 Gårding 锥，正实数倍与酉共轭都保持闭锥。

== 连续框架

设 $H$ 为 $bb(R)$ 或 $bb(C)$ 上的内积空间，$(Omega, mu)$ 为测度空间。族 $tau : Omega -> H$ 称为弱可测的，若对每个 $h in H$，函数 $alpha mapsto lr(chevron.l tau alpha, h chevron.r)$ 可测。有限维时弱可测与强可测一致。

#definition[连续 Bessel 族与连续框架][
设 $0 < a <= b$。弱可测族 $tau$ 称为连续 $(a, b)$-框架，若对每个 $h in H$，函数 $alpha mapsto norm(lr(chevron.l tau alpha, h chevron.r))^2$ 关于 $mu$ 可积，且
$ a norm(h)^2 <= integral_Omega norm(lr(chevron.l tau alpha, h chevron.r))^2 dif mu(alpha) <= b norm(h)^2. $
只要求上界时称为连续 $b$-Bessel 族；两个界相等时称为紧框架，$a = b = 1$ 时称为连续 Parseval 框架。
]

连续 Bessel 族诱导三个有界算子：分析算子 $T_tau : H -> L^2(Omega, mu)$ 把 $h$ 送到系数函数 $alpha mapsto lr(chevron.l tau alpha, h chevron.r)$ 的 $L^2$ 类，综合算子 $T_tau^*$ 是它的伴随，框架算子为 $S_tau = T_tau^* T_tau$。

#theorem[框架算子][
设 $tau$ 为连续 $b$-Bessel 族。则 $norm(T_tau) <= sqrt(b)$，$S_tau$ 自伴、正且 $norm(S_tau) <= b$，并有
$ lr(chevron.l S_tau h, h chevron.r) = integral_Omega norm(lr(chevron.l tau alpha, h chevron.r))^2 dif mu(alpha). $
若 $tau$ 为连续 $(a, b)$-框架，则 $a norm(h)^2 <= lr(chevron.l S_tau h, h chevron.r) <= b norm(h)^2$，$S_tau$ 可逆，$norm(S_tau^(-1)) <= a^(-1)$，且 $T_tau$ 下有界、值域闭。
]

#proof[上界由 Bessel 条件与稠密性得到，下界由框架条件得到；下界表明 $S_tau$ 自伴、正且下有界，故在完备空间中可逆，并给出 $a^(-1)$ 的逆范数界。]

在完备的 $H$ 中，连续 Bessel 族是连续框架，当且仅当 $S_tau$ 可逆，当且仅当 $T_tau$ 下有界，当且仅当 $T_tau$ 单射且值域闭。紧框架恰对应 $S_tau = a "id"$；Parseval 框架的分析算子是等距。取计数测度时，上述概念与离散 Bessel 族、离散框架重合。有限维时连续 $b$-Bessel 族满足 $integral_Omega norm(tau alpha)^2 dif mu(alpha) <= b dim H$，归一化的连续 Bessel 族迫使 $mu$ 为有限测度。

#proposition[规范对偶][
设 $tau$ 为连续框架，记 $hat(tau)(alpha) = S_tau^(-1/2)(tau alpha)$，$tilde(tau)(alpha) = S_tau^(-1)(tau alpha)$。则 $hat(tau)$ 是连续 Parseval 框架，$tilde(tau)$ 是 $tau$ 的对偶连续框架，即 $T_(tilde(tau))^* T_tau = "id"$；对任意对偶框架 $omega$ 与 $h in H$，
$ integral_Omega norm(lr(chevron.l omega alpha, h chevron.r))^2 dif mu(alpha) = integral_Omega norm(lr(chevron.l tilde(tau) alpha, h chevron.r))^2 dif mu(alpha) + integral_Omega norm(lr(chevron.l omega alpha - tilde(tau) alpha, h chevron.r))^2 dif mu(alpha). $
]

#proof[第一部分由 $S_tau$ 的谱演算得到；等式把 $omega$ 沿 $tilde(tau)$ 正交分解后逐项积分，因而规范对偶使系数的 $L^2$ 能量最小。]

把向量族换成取值于一族 Hilbert 空间 $K_alpha$ 的有界线性算子族 $chi_alpha : H -> K_alpha$，并把定义中的内积换成 $norm(chi_alpha h)^2$，即得连续 g-框架，其分析算子取值于平方可积截面模去几乎处处相等所成的直积分空间。为此先固定可测 Hilbert 丛：一列截面 $e_n$ 使每个纤维中 $lr(\{ e_n(alpha) | n in bb(N) \})$ 张成稠密子空间，且 $alpha mapsto lr(chevron.l e_m alpha, e_n alpha chevron.r)$ 可测。若每个 $alpha mapsto lr(chevron.l e_n alpha, s alpha chevron.r)$ 几乎处处可测，则 Dixmier 定理断言纤维内积与范数也几乎处处可测；纤维完备时，平方可积截面模去几乎处处相等所得的空间是 Hilbert 空间。弱可测的连续 g-Bessel 族的 g-框架算子自伴、正且范数不超过 Bessel 界，g-框架等价于该算子可逆，其规范对偶为 $chi_alpha S_chi^(-1)$；两个算子族 $xi$、$chi$ 的混合算子满足 $lr(chevron.l S_(xi, chi) f, g chevron.r) = integral_Omega lr(chevron.l chi_alpha f, xi_alpha g chevron.r) dif mu(alpha)$。若固定有界算子 $L$ 或 $K$ 并把下界中的 $norm(h)$ 换成 $norm(L^* h)$ 或 $norm(K^* h)$，便得到连续 $L$-框架与连续 K-框架；要求两族 $(X, Y)$ 的交叉积分夹在 $a norm(f)^2$ 与 $b norm(f)^2$ 之间则得到连续双框架，受控框架是其特例。

在欧氏空间 $bb(C)^n$ 上，弱可测等价于可测，Bessel 条件等价于平方可积，连续框架等价于 Gram 矩阵满足 $op("det")(G(u)) != 0$，Parseval 框架等价于 $G(u) = 1$，因而连续框架之集在 $L^2$ 中是开集。设 $H$ 的维数为 $d$，则 $m$ 次对称 Hilbert 张量空间的维数为 $binom(d + m - 1, m)$；若 $tau$ 弱可测且 $alpha mapsto norm(tau alpha)^(2m)$ 可积，则纯对称张量族是其上的连续 Bessel 族，且框架算子的迹为 $integral_Omega norm(tau alpha)^(2m) dif mu(alpha)$。

设 $tau : Omega -> H$ 与 $omega : Delta -> H$ 满足 $norm(tau alpha) <= 1$、$norm(omega beta) <= 1$，称
$ c(tau, omega) = sup_(alpha, beta) norm(lr(chevron.l tau alpha, omega beta chevron.r)) $
为两族的互相关度，此时 $c(tau, omega) <= 1$ 且阈值 $(1 + c(tau, omega))^2 / 4$ 落在 $(0, 1]$ 内。

#theorem[乘性熵不确定性原理][
设 $tau$ 与 $omega$ 分别为 $(Omega, mu)$、$(Delta, nu)$ 上的 $1$-有界连续 Parseval 框架，$phi$ 为 $(0, 1]$ 上严格正、连续、递减且次乘的函数。记
$ E_phi(h; tau) = integral_Omega norm(lr(chevron.l h, tau alpha chevron.r))^2 phi(norm(lr(chevron.l h, tau alpha chevron.r))^2) dif mu(alpha). $
则对单位向量 $h$，两个 $phi$-熵之积 $E_phi(h; tau) E_phi(h; omega)$ 有一个严格正的下界；指标集有限时不需要额外的可测性与可积性假设。
]

例如，$alpha mapsto (cos alpha, sin alpha)$ 在 $[0, 2 pi]$ 上给出连续框架，其框架算子为 $pi$ 倍恒等算子；$t mapsto (1, e^(2 pi i t))$ 在 $[0, 1]$ 上给出连续 Parseval 框架；常数非零族关于计数测度不是 Bessel 族。

== 围道积分与留数演算

设 $E$ 为复 Banach 空间。称 $f : bb(C) -> E$ 在 $z_0$ 处亚纯，若存在整数 $n$ 使 $z mapsto (z - z_0)^n f(z)$ 在 $z_0$ 的去心邻域上可去地延拓；$f$ 在 $z_0$ 处的留数记作 $op("Res")_(z_0) f$。留数与连续 $bb(C)$-线性映射可交换，并满足平移不变性、仿射换元法则以及反射法则 $op("Res")_(z_0)(f(-z)) = -op("Res")_(-z_0) f$；偶函数在对称点处的留数互相抵消，特别地在原点的留数为零。

#definition[常用围道][设 $c in bb(R)$，$R > 0$。以 $c$ 为中心、$R$ 为半径的开上半圆盘是 $lr(\{ z in bb(C) | 0 < "Im" z and norm(z - c) < R \})$，其正向边界由自左向右的水平直径与逆时针半圆弧拼成；下半圆盘与左半圆盘的边界分别由共轭与乘以 $i$ 得到。闭圆环扇形是 $lr(\{ r e^(i theta) | r in [r_1, r_2], theta in [theta_1, theta_2] \})$，$r_1 = 0$ 时即闭圆扇形；$cal(Q)_N$ 是以 $N + 1/2$ 为半边长的正方形。]

#lemma[高阶极点的留数][设 $f$ 在 $z_0$ 处亚纯，极点阶数不超过 $m >= 1$。若 $G$ 在 $z_0$ 解析，且在 $z_0$ 的去心邻域上 $(z - z_0)^m f(z) = G(z)$，则
$ op("Res")_(z_0) f = frac(G^((m-1))(z_0), (m-1)!) $。
若 $phi$ 在 $z_0$ 解析而 $f$ 至多有一阶极点，则 $op("Res")_(z_0)(phi f) = phi(z_0) op("Res")_(z_0) f$；若 $f$ 的亚纯阶为整数 $n$，则 $op("Res")_(z_0)(g f'/f) = n g(z_0)$。]

#theorem[半圆盘与矩形上的留数定理][设 $Gamma$ 是上半圆盘或左半圆盘的正向边界，或是矩形 $lr([a_1, a_2] times [b_1, b_2])$ 的逆时针边界，$U$ 是包含闭区域的开集，$S$ 是 $Gamma$ 内部有限个点。若 $f$ 在 $U without S$ 上全纯、在 $S$ 上亚纯，则
$ integral.cont_Gamma f(z) dif z = 2 pi i sum_(s in S) op("Res")_s f $。
若 $f$ 在整个 $U$ 上全纯，则积分为零。]
#proof[边界曲线在 $U$ 中零同调，对区域内部每一点的绕数为 $1$；把围道积分拆成直径与圆弧（或四条边）之和后，结论即零同调形式的留数定理。]

#theorem[圆弧估计与扇形旋转][设 $a > 0$。若在 $[0, pi]$ 上 $norm(f(c + R e^(i theta))) <= M$，则 $e^(i a z) f(z)$ 沿上半圆弧的积分的模不超过 $pi M / a$；若沿某滤子 $R M_R -> 0$，则该积分趋于零，下半圆弧有相应的变体。若 $g$ 在闭圆环扇形上连续、在其内部全纯，则正向边界上的积分为零；令外半径趋于无穷且外圆弧积分消失，即得沿正实轴的积分等于沿射线 $u mapsto u e^(i alpha)$ 的积分。]

特别地，若 $norm(g(R e^(i theta))) <= C e^(-gamma R^2 sin(2 theta))$，则外圆弧积分消失，于是对 $gamma > 0$ 有
$ integral_0^infinity e^(i gamma r^2) dif r = frac(sqrt(pi / gamma), 2) e^(i pi / 4) $；
其 Abel 阻尼形式给出 $integral_0^infinity r e^((-epsilon + i gamma) r^2) dif r = (2(epsilon - i gamma))^(-1)$。不带阻尼时线性权 $r e^(i gamma r^2)$ 的积分发散，说明圆弧消失条件不可省略。

#corollary[级数求和与部分分式][设 $S$ 是与 $bb(Z)$ 不交的有限集，$f$ 在 $S$ 之外全纯、在 $S$ 上亚纯，且 $norm(z^2 f(z))$ 在无穷远处有界。沿 $cal(Q)_N$ 的边界积分 $pi op("cot")(pi z) f(z)$ 并令 $N -> infinity$，得
$ sum_(n in bb(Z)) f(n) = - sum_(s in S) op("Res")_s (pi op("cot")(pi z) f(z)) $。
以 $pi / sin(pi z)$ 代替余切核即得交错级数的对应公式；取 $f(z) = (z - w)^(-1)$ 得 Mittag–Leffler 展开
$ frac(pi, sin(pi w)) = frac(1, w) + sum_(n=1)^infinity (-1)^n lr(( frac(1, w - n) + frac(1, w + n) )) $，
并可求出 $sum_(n in bb(Z)) 1/(n^2 + a^2)$ 的闭式。]

#theorem[加权辐角原理][设 $C$ 是开集 $U$ 中零同调的闭曲线，$f$ 在 $U without S$ 上全纯且无零点，在有限集 $S$ 上亚纯，$g$ 在 $U$ 上全纯。则
$ integral.cont_C g(z) frac(f'(z), f(z)) dif z = 2 pi i sum_(s in S) op("ord")_s f dot g(s) $。
取 $g = 1$ 即通常的辐角原理；$C$ 经过零点或极点时，公式以主值形式成立。]

同样的方法给出解析反演的 Lagrange 公式：若 $f$ 在开集 $U$ 上全纯单射，$g$ 在 $z_0$ 解析，则 $g$ 与 $f$ 的局部逆的复合在 $f(z_0)$ 处的 $n$ 阶导数等于 $(n-1)!$ 乘以 $z mapsto g'(z) lr((frac(z - z_0, f(z) - f(z_0))))^n$ 在 $z_0$ 的留数；例如 $z mapsto z e^(-z)$ 的局部逆在原点的 $n$ 阶导数为 $n^(n-1)$。

绕过负实轴的 Hankel 围道 $cal(H)(kappa)$ 给出 $Gamma$ 函数倒数的表示：对 $kappa > 0$ 与 $"Re" a > 0$，
$ integral_(cal(H)(kappa)) t^(s-1) e^(a t) dif t = frac(2 pi i, Gamma(1 - s)) a^(-s) $，
其值与 $kappa$ 无关。若 $f$ 在无穷远点亚纯，其无穷远留数定义为 $-op("Res")_0(w^(-2) f(w^(-1)))$，当 $z f(z) -> L$ 时它等于 $-L$；若 $f$ 在有限集 $S$ 之外全纯并在 $S$ 与无穷远点亚纯，则各点留数之和为零，由此可得亚纯函数的部分分式分解。

== 凸函数的包络、次梯度与变分问题

设 $E$ 为实向量空间，$f : E -> bb(R) union \{+infinity, -infinity\}$ 为广义实值函数，其上图集为 $op("epi") f = lr(\{ (x, r) in E times bb(R) | f(x) <= r \})$。上图集为凸集的函数称为凸函数，上图集为闭集的函数称为下半连续函数。

#definition[凸包络][设 $C subset E$ 且 $g : E -> bb(R)$。称 $g$ 为 $f$ 在 $C$ 上的凸包络，若 $g$ 在 $C$ 上凸、逐点不超过 $f$，并且支配 $f$ 在 $C$ 上的每个凸下界函数。凸包络若存在必唯一，且等于全体凸下界函数的逐点上确界；取负则把凸包络变为凹包络。]

对任意广义实值函数，凸包络是所有上图为凸集且不超过 $f$ 的函数的上确界，下半连续包络为逐点下极限，二者复合得到闭凸包络，它在拓扑向量空间中幂等。若 $f$ 不取值 $-infinity$，则凸包络由有限凸组合公式给出：$op("conv") f (y) = inf sum_i w_i f(z_i)$，下确界取遍所有满足 $sum_i w_i z_i = y$、$w_i >= 0$、$sum_i w_i = 1$ 的有限凸组合。闭凸函数沿有效定义域中的线段径向连续，并在有限维空间中由稠密子集上的取值唯一确定。

有限维空间中的两类经典松弛是这一构造的直接实例：在 $ell_(infinity)$ 单位立方体上，$ell_1$ 范数是非零坐标个数函数的凸包络；在谱范数单位球上，矩阵的核范数是秩函数的凸包络。二元乘积在矩形上的凹包络是两个仿射函数的最小值，其凸下界是相应两个仿射函数的最大值。若 $f$ 下半连续且超线性，则其全局凸包络连续、处处有次梯度，并由有限凸组合达到。

凸性使差商沿每条射线单调，因而单侧方向导数无条件存在，并给出次梯度的完整刻画。

#theorem[方向导数与次梯度][设 $f$ 在凸集 $S$ 上凸，$x$ 为 $S$ 的内点。右方向导数
$ f'_+(x; v) = inf_(t > 0, x + t v in S) frac(f(x + t v) - f(x), t) $
关于 $v$ 次可加且为凸函数，左方向导数关于 $v$ 为凹函数。若 $f$ 在 $x$ 处连续，则 $partial f(x)$ 非空，且有极大公式
$ f'_+(x; v) = sup_(ell in partial f(x)) ell(v) $；
$partial f(x)$ 为单点当且仅当 $f$ 在 $x$ 处 Gâteaux 可微。]

一维情形可进一步精细化。凸函数的右、左斜率导数分别是前向与后向割线斜率的下确界与上确界，且 $m in partial H(x)$ 当且仅当 $H'_-(x) <= m <= H'_+(x)$。实轴上的凸函数几乎处处可微，可微凸函数自动为 $C^1$；逐点收敛的凸函数列必局部一致收敛，若极限可微，导数也局部一致收敛。一般赋范空间中，凸函数若在某个球上有上界，则在同心缩小球上 Lipschitz，故连续凸函数局部 Lipschitz。

#theorem[凸函数的正则性][设 $f$ 为实 Banach 空间上的连续凸函数。若底空间可分，则 $f$ 在一个稠密 $G_delta$ 集上 Gâteaux 可微；若其强对偶空间可分，则 $f$ 在一个稠密 $G_delta$ 集上 Fréchet 可微。在 Hilbert 空间中，$f$ 的梯度在可微点处自动连续，因而可微凸函数在开集上是 $C^1$ 的。]

共轭运算把正则性与强凸性联系起来。Fenchel–Young 不等式 $f(x) + f^*(y) >= lr(chevron.l x, y chevron.r)$ 中等号成立当且仅当 $y in partial f(x)$，此时亦有 $x in partial f^*(y)$。

#theorem[共轭的强凸对偶][设 $H$ 为实内积空间，$f : H -> bb(R)$ 凸且梯度 $L$-Lipschitz，$L > 0$。则 $f^*$ 在其有效定义域上是 $(1/L)$-强凸的：对 $x in partial f^*(y_0)$ 与任意 $y$，
$ f^*(y) >= f^*(y_0) + lr(chevron.l x, y - y_0 chevron.r) + (1 / (2 L)) norm(y - y_0)^2 $。]

在对偶对 $(E, F, B)$ 上，函数 $b(x, y) = f(x) + f^*(y)$ 是双势函数，其两个变元分别凸且下半连续，并满足广义 Fenchel–Young 界。

#theorem[变分问题的存在唯一性][设 $X$ 为实 Banach 空间，$f : X -> bb(R) union \{+infinity\}$ 下半连续且 $c_0$-强凸，$c_0 > 0$，$S$ 为含有 $f$ 的有限值点的非空闭凸集。则 $f$ 在 $S$ 上有唯一极小点 $x^*$，且对一切 $x in S$ 有
$ c_0 norm(x - x^*)^2 <= f(x) - f(x^*) $。
若 $xi in partial f(x)$，则 Bregman 散度满足 $c_0 norm(x' - x)^2 <= f(x') - f(x) - xi(x' - x)$，且次微分映射是 $2 c_0$-强单调的。]

对下半连续凸函数，一个非空有界的下水平集已足以推出所有下水平集有界、沿余紧滤子趋于 $+infinity$，以及全局极小值的存在。完备内积空间上的凸正则化问题 $f mapsto Q(T f) + lambda phi(norm(f))$ 有唯一极小点，并在相应假设下落在伴随算子 $T^*$ 的值域中。

#theorem[Choquet 表示定理][设 $K$ 为 Hausdorff 局部凸实拓扑向量空间中的非空紧凸集，其子空间拓扑第二可数。则 $K$ 的极点集是 $G_delta$ 集，且每个 $x_0 in K$ 都是某个集中在极点集上的 Borel 概率测度 $mu$ 的重心，即对每个连续仿射泛函 $a$ 有 $a(x_0) = integral a dif mu$。]

在 $K$ 上的有限 Borel 测度之间可定义凸膨胀序：两测度质量相等、对每个连续线性泛函积分相等，且对 $K$ 上每个连续凸函数积分不减。每个测度都被某个极大测度支配，极大测度集中在极点集上。

其余方向可概括如下。代数核（径向内部）给出无需拓扑的 Hahn–Banach 分离：若非空凸集的代数核非空，则它与任一非空凸集可被非零线性泛函分离。$epsilon$-次微分在局部凸空间中恒非空，并在 Banach 空间中以 $sqrt(epsilon)$ 的精度逼近精确次梯度。梯度簇集刻画次微分：在有效定义域内部，$partial f(y)$ 是梯度簇集的凸包，边界点处还需加上法锥。闭单位球上有界的正齐次函数构成 Banach 空间。

== 凸函数的构造、对偶与极值结构

先给出把给定的非负二阶导数拼成整体凸函数的显式构造。设 $0<c$，$P>0$，$tau in (0,c)$，记半宽 $w=min(tau,c-tau)$。

#definition[三角形密度与凸原函数][令
  $ T(t)=frac(P,w) max(0,1-frac(abs(t-tau),w)) $，
  $ F(x)=y_0+d_0 x+integral_0^x T(t)(x-t) dif t $。
  则 $T$ 在 $bb(R)$ 上连续、非负且支集含于 $(0,c)$，在 $[0,c]$ 上的总质量为 $P$、一阶矩为 $P tau$；$F$ 属于 $C^2$，$F''=T$，故整体凸，并有 $F(0)=y_0$、$F'(0)=d_0$。]

#proof[帐篷函数在 $tau$ 两侧线性、在 $tau$ 与区间端点处为零，质量与一阶矩可直接积分算出；对 $F$ 求导两次并用微积分基本定理即得 $F''=T$。]

#theorem[凸 $C^2$ Hermite 插值][设 $a<b$。给定端点值 $y_0,y_1$、满足 $d_0<d_1$ 的端点斜率以及非负的端点二阶导数 $s_0,s_1$，存在 $bb(R)$ 上的凸 $C^2$ 函数 $g$，使 $g(a)=y_0$、$g(b)=y_1$、$g'(a)=d_0$、$g'(b)=d_1$、$g''(a)=s_0$、$g''(b)=s_1$。]

#proof[把 $[a,b]$ 归一化为 $(0,c)$，在两端各放置一个帐篷密度使其峰值达到给定的二阶导数，中段取零，并调节两段原函数的初值与初斜率使接点处的取值与一阶导数相等；斜率之差为正保证所需总质量为正。]

对数凸性提供另一类保凸运算。设 $s$ 是实向量空间的凸子集，$f$ 在 $s$ 上非负；若对 $x,y in s$ 与 $a,b>=0$、$a+b=1$ 有 $f(a x+b y)<=f(x)^a f(y)^b$，则称 $f$ 在 $s$ 上对数凸。此时 $f$ 必为凸函数；严格为正时，对数凸性等价于 $log f$ 的凸性；定义域为开集时，$f$ 或恒为零，或处处严格为正。

#theorem[对数凸函数的封闭性][逐点乘积、非负实数次幂以及两个对数凸函数之和仍为对数凸函数，沿滤子逐点收敛的极限亦然。满足反向不等式且严格为正的函数称为对数凹函数：它对乘积与正数幂封闭，其倒数对数凸；$f$ 二阶可微时，$f'' f<=(f')^2$ 刻画对数凹性。]

#proof[乘积与幂的情形由加权算术–几何平均不等式得到；和的封闭性归结为 Hölder 型估计；极限情形只需对 Jensen 型不等式逐点取极限。]

对正函数作对数–对数变换 $s |-> log f(e^s)$，幂函数变为仿射函数；若 $f$ 正且递减而变换后为凸，则 $f$ 本身凸，反之不成立。

加权凸性把通常的凸性纳入同一框架。设 $s subset bb(R)$ 凸，$h:bb(R)->bb(R)$。若对 $x,y in s$ 与 $t in [0,1]$ 有 $f((1-t)x+t y)<=h(1-t)f(x)+h(t)f(y)$，则称 $f$ 在 $s$ 上 $h$-凸；$h$ 为恒等映射时即通常的凸性。当 $h>=0$ 时，此类函数对加法、非负数乘与逐点上确界封闭，非负函数还关于权函数单调。不含零的集合上以调和平均代替算术平均则定义调和凸函数，在正区间上它等价于 $u |-> f(1/u)$ 的凸性。

#theorem[广义 Hermite–Hadamard 不等式][设 $a<b$，$f$ 在 $[a,b]$ 上 $h$-凸且可积，$h$ 在 $[0,1]$ 上可积且 $h(1/2)>0$，则
  $ frac(f((a+b)/2), 2 h(1/2)) <= frac(1,b-a) integral_a^b f(x) dif x <= (f(a)+f(b)) integral_0^1 h(t) dif t $。
  取 $h(t)=t^k$（$k>-1$）得幂权形式，$k=1$ 时即经典的 Hermite–Hadamard 不等式；调和凸函数经倒数换元后有对应的调和型双重不等式。]

#proof[下界把中点处的 $h$-凸不等式与关于中点的对称积分结合；上界对每一点用 $h$-凸不等式再关于 $t$ 积分。]

对偶理论是另一条主线。在完备实内积空间 $V$ 上，若 $g$ 整体可微且严格凸，则梯度单射，Fenchel–Young 等式成立当且仅当 $y=nabla g(x)$，共轭 $g^*$ 的上确界可达当且仅当 $y$ 落在梯度的值域中，而该值域正是 $g^*$ 有效域的内部；有限维时梯度给出 $V$ 与其值域之间的同胚。若 $nabla g$ 在 $x$ 处的严格导数可逆，则共轭梯度在 $nabla g(x)$ 处的 Hessian 是它的逆，行列式亦取倒数。有限指数多项式的对数 Laplace 势是这一框架的典型例子，其 Legendre 速率函数在支撑集凸包的内部光滑。

收敛与对偶相互印证：有限维空间上有限值凸函数列的上图收敛等价于局部一致收敛，而正常闭凸函数列的上图收敛等价于其共轭逐点收敛；Fenchel–Moreau 双共轭定理与 Fenchel–Rockafellar 强对偶（连同次微分和规则及共轭的下确界卷积）在相对内蕴内部的限定条件下成立，无限定条件时只有弱对偶与次微分的包含关系。

极点是紧凸集的另一面。局部凸 Hausdorff 实拓扑向量空间中，紧凸集等于其极点凸包的闭包，且闭包不可省；有限维时紧凸集恰为其极点的凸包。无直线多面体只有有限个极点，并可写成极点凸包与衰退锥之和；沿衰退射线非减的凹函数在该多面体上于某个极点处取得全局最小值。

最后，若干不等式由优超关系统一：两参数 Gini 均值在偏差核凸时次可加；Karamata 乘积不等式在 $x$ 被 $y$ 优超时给出 $product_i y_i <= product_i x_i$，等号当且仅当两者互为排列；Herfindahl 指数严格 Schur 凸，而概率向量的双随机平均由遍历系数控制。

== 凸分析中的范数、强凸性与包络

设 $d$ 为正整数。对 $1 <= q < infinity$，在 $bb(R)^d$ 上定义 $norm(x)_q = (sum_(i=1)^d abs(x_i)^q)^(1/q)$，并令 $norm(x)_infinity = op("max")_i abs(x_i)$。这些范数随指数递减：若 $1 <= q_1 <= q_2$，则 $norm(x)_(q_2) <= norm(x)_(q_1) <= d^(1/q_1 - 1/q_2) norm(x)_(q_2)$；特别地，$norm(x)_1$ 与 $norm(x)_(1+1/op("log") d)$ 只相差一个绝对常数因子。对共轭指数 $p$ 与 $q$ 有 $abs(lr(chevron.l u, v chevron.r)) <= norm(u)_p norm(v)_q$，等号情形由 $abs(u)^p$ 与 $abs(v)^q$ 的成比例性刻画。

#definition[平方范数势][固定 $x_0 in bb(R)^d$ 与 $1 < q$，令 $V_q (x) = frac(1, 2) norm(x - x_0)_q^2$。]

#theorem[范数幂的强凸性][设 $1 < q <= 2$，并令 $p = q / (q - 1)$。则 $V_q$ 在全空间上 Fréchet 可微，其第 $i$ 个坐标梯度为 $norm(x - x_0)_q^(2-q) abs(x_i - x_(0,i))^(q-2) (x_i - x_(0,i))$，且 $norm(nabla V_q (x))_p = norm(x - x_0)_q$。此外对任意 $x, y$ 都有
$ V_q (y) >= V_q (x) + lr(chevron.l nabla V_q (x), y - x chevron.r) + frac(q - 1, 2) norm(y - x)_q^2 $。]

#proof[对 $q <= 2$ 逐坐标作二阶估计以得到余项的下界，再用 Hölder 不等式对坐标求和；坐标超平面上的可微性由差商的一致控制单独得到。]

限制 $q <= 2$ 是精确的：对任意 $q > 2$ 与 $mu > 0$，$V_q$ 在 $bb(R)^2$ 上于 $(1, 0)$ 处沿方向 $(0, 1)$ 不是 $mu$-强凸的。

设 $e_k (x)$ 为 $x_1, dots, x_d$ 的 $k$ 次初等对称和。

#theorem[Maclaurin–Newton 不等式][若各 $x_i >= 0$ 且 $1 <= j <= k <= d$，则 $ (e_k (x) / binom(d, k))^j <= (e_j (x) / binom(d, j))^k $；当 $2 <= k <= d$ 时等号成立当且仅当各坐标相等。对任意实坐标与 $1 <= k < d$，还有 $ (e_(k-1)(x) / binom(d, k-1)) (e_(k+1)(x) / binom(d, k+1)) <= (e_k (x) / binom(d, k))^2 $。]

#proof[把质量从较大坐标转移到较小坐标的 Robin-Hood 变换不减小 $e_k$，反复施行即可把非负向量化为常向量；Newton 不等式由同一变换的增量公式作二阶比较得到。]

Robin-Hood 变换同时刻画了优超关系。把坐标递减重排后，若 $x$ 的前 $k$ 个最大坐标之和总不超过 $y$ 的对应和，且两者总和相等，则称 $x$ 被 $y$ 优超；此时 $x$ 可由长度不超过 $n$ 的 Robin-Hood 转移链变为 $y$。于是若 $f$ 在包含 $y$ 全体坐标的凸集上凸，则把 $f$ 作用于各坐标后仍保持相应的弱优超关系，对递增凸函数与弱优超同样成立。在 Hausdorff 局部凸实拓扑向量空间中，若某集合的闭凸包紧，则该闭凸包的极点全部落在原集合的闭包中：极点若表成有限凸组合，则每个带正权的点必等于它，再对紧凸集之并取凸包并取极限即可。于是紧凸集 $K$ 由 $S$ 的闭凸包生成，当且仅当 $K$ 的极点含于 $S$ 的闭包。

#lemma[有向距离的凹性][设 $S$ 为实赋范空间中的凸集，且 $S$ 与其补集均非空。函数 $delta_S (x) = op("dist")(x, S^c) - op("dist")(x, S)$ 是 $1$-Lipschitz 的，并且在整个空间上凹。]

正齐次凸函数可由生成集构造。设 $S subset E$，$F : E -> bb(R)$ 在 $S$ 上非负，且 $S$ 中元素的正系数有限组合充满 $E$。令 $G(x)$ 为所有表示 $x = sum_i w_i eta_i$（$w_i > 0$，$eta_i in S$）上 $sum_i w_i F(eta_i)$ 的下确界，则 $G$ 是 $E$ 上的规范，即非负、正齐次、次可加的凸函数，并且是 $S$ 上不超过 $F$ 的最大规范；$F$ 本身能延拓为全空间上的规范，当且仅当 $G$ 在 $S$ 上等于 $F$。取 $S$ 为单位球面、$F ≡ 1$，所得规范正是范数。

#proposition[Luxemburg–Orlicz 对偶][设 $rho$ 为实向量空间上取值于 $bb(R)_(>=0) union {infinity}$ 的凸模函数，$rho(0) = 0$。其 Luxemburg 规范 $norm(x)_rho = inf {c > 0 | rho(x / c) <= 1}$ 正齐次且次可加，并在 $x$ 属于模锥时有限；在径向左连续的条件下，$rho(x) <= 1$ 等价于 $norm(x)_rho <= 1$。相应的 Orlicz 规范满足 $norm(x)_rho <= norm(x)_(rho, "Orlicz") <= 2 norm(x)_rho$，且二者由广义 Hölder 不等式互相控制。]

在坐标空间上，取非负权 $a_i$，则加权幂平均 $M_r (q) = (sum_i a_i q_i^(1/r))^r$ 在 $r >= 1$ 时是象限上的凹函数，其坐标超梯度由显式公式给出；而在凸锥上，严格正的一阶正齐次拟凹函数必为凹函数。

包络与共轭给出另一类构造。对正常函数 $f$，透视函数 $tilde(f)(x, t) = t f(x / t)$（$t > 0$）的共轭由 Maréchal 公式给出。若 $f$ 正常、下半连续且上图凸，则退化函数 $f^infinity (d) = op("sup")_(t > 0) (f(x + t d) - f(x)) / t$ 与基点无关，并等于 $f$ 的共轭定义域的支撑函数。有限族凸函数之逐点最大值的双共轭等于各自双共轭的逐点最大值。若 $E$ 有限维、$S$ 紧且 $f$ 在 $S$ 上下半连续，则 $f$ 在 $S$ 上的凸包络在 $op("conv") S$ 上处处由至多 $op("dim") E + 1$ 个点的凸组合达到，并等于在 $S$ 上不超过 $f$ 的连续仿射函数取值的上确界。在多面体上，凸下半连续函数自动连续，紧凸多面体则是其有限个极点的凸包。

== 相对内部、拟凹连续性与半凸正则性

设 $E$ 为有限维实赋范空间。凸集 $C subset.eq E$ 的相对内部是它在其仿射包中的内部，记作 $"relint" C$；取闭包不改变相对内部。记 $C$ 的极点集为 $"ext" C$，暴露点集为 $"exp" C$。与相对内部相交的凸面只能是集合本身，而极大真面总是暴露面。

#theorem[相对内部、适当分离与暴露点][
  设 $E, F$ 为有限维实赋范空间，$T : E -> F$ 为线性映射，$C subset.eq E$ 为凸集，则 $T("relint" C) = "relint"(T(C))$，且 $"relint"(overline(C)) = "relint" C$。若 $C_1, C_2 subset.eq E$ 非空凸且 $"relint" C_1 inter "relint" C_2 = emptyset$，则存在非零连续线性泛函 $ell$ 与 $c in bb(R)$，使 $sup_(x in C_1) ell(x) <= inf_(y in C_2) ell(y)$，并且 $C_1, C_2$ 不同时含于超平面 $lr(\{ z | ell(z) = c \})$。若 $K$ 为紧凸集，则 $"ext" K subset.eq overline("exp" K)$。
]

#proof[第一个等式由相对内部的刻画得到：点属于相对内部，当且仅当沿其仿射包中的每个方向都能向两侧作微小的移动。分离则先对差集 $C_1 - C_2$ 的闭包取支撑超平面，再平移回原来的两个集合。极点逼近暴露点，靠的是在紧凸集上用支撑泛函的极值点逼近给定的极点。]

拟凹函数在开线段上满足 $op("min")(f(x), f(y)) <= f(t x + (1 - t) y)$，拟凸性则把不等号反向；取负把二者互相转化。偶的拟凹函数在全空间上于原点取得最大值，并沿每条正射线单调不增。

#theorem[拟凹函数的方向连续性][
  设 $E$ 为有限维实 Hausdorff 拓扑向量空间，$f : E -> bb(R)$ 在 $E$ 上拟凹。则 $f$ 在 $a$ 处连续，当且仅当对每个方向 $b in E$，一元函数 $t |-> f(a + t b)$ 在 $0$ 处连续。
]

充分性的思路是：若 $f(b) > f(a)$，半连续性沿连线从 $b$ 传播到 $a$；取一组基逐方向应用，再由拟凹性合并各方向。平面上的径向衰减函数 $x |-> 1 / (1 + norm(x))$ 严格拟凹且连续，而抛物线脊 $lr(\{ (u, v) | u != 0 and v = u^2 \})$ 的示性函数沿每条过原点的直线连续却在原点间断，说明拟凹性假设不可去掉。

#definition[半凹与半凸][
  设 $E$ 为实内积空间，$Omega subset.eq E$，$K in bb(R)$。称 $w : Omega -> bb(R)$ 为 $K$-半凹的，若对每个 $x in Omega$ 存在 $p in E$，使
  $ w(y) <= w(x) + lr(chevron.l p, y - x chevron.r) + (K / 2) norm(y - x)^2 $
  对一切 $y in Omega$ 成立；称 $w$ 为 $K$-半凸的，若 $-w$ 为 $K$-半凹的。
]

在凸集上，$K$-半凹性等价于 $x |-> (K / 2) norm(x)^2 - w(x)$ 的凸性。半凸半凹函数在内部可微，梯度局部 Lipschitz；若函数在闭球 $overline(B)(x_0, 2 r)$ 上连续且同时半凸半凹，则它在该球上具有 $C^(1,1)$ 正则性。

#theorem[半凸半凹函数的正则性][
  设 $E$ 为完备实内积空间，$S subset.eq E$ 为凸集，$f : S -> bb(R)$ 同时为 $K$-半凸与 $C$-半凹，并在 $S$ 上连续。则 $f$ 在 $S$ 的每一点可微，其梯度在 $S$ 的内部局部 Lipschitz。若 $S$ 含闭球 $overline(B)(c, r)$ 且含于闭球 $overline(B)(c, R)$，则梯度在 $overline(B)(c, r)$ 上的 Lipschitz 常数只依赖 $K, C, r, R$。
]

#proof[半凸性与半凹性给出上下两侧的二阶 Taylor 控制，把一维的凹函数可微性用于每条线段即得可微性；再用二阶差分估计把梯度差控制为距离的常数倍。边界上的常数由内球上的估计与凸性延拓得到。]

单变元理论更为精确。设 $G$ 在区间 $U$ 上凹，$x$ 为 $U$ 的内点，则 $G$ 在 $x$ 处右可微，右导数不超过左导数，凹次微分恰为闭区间 $lr([ D_(+) G(x), D_(-) G(x) ])$，而右导数在内部单调不增。由此得到凹次微分的介值定理与中值定理：若 $x_1 < x_2$ 为内点，则存在 $x in lr([x_1, x_2])$，使 $(G(x_2) - G(x_1)) / (x_2 - x_1)$ 属于 $G$ 在 $x$ 处的次微分。

若 $L : bb(R) -> bb(R)$ 连续可微、严格凸且超线性，并满足 $L(0) = 0$ 与 $L(a) > 0$（$a != 0$），则其 Legendre–Fenchel 共轭 $H(p) = sup_(a in bb(R)) (p a - L(a))$ 处处有限、连续可微，仍是严格凸超线性函数；$H$ 的导数是 $L$ 的导数的反函数，二次共轭恢复 $L$。典型例子是 $a |-> a^2 / 2$，其共轭仍是 $p |-> p^2 / 2$。

强拟凸函数在开线段上严格小于两个端点值的最大者，因而在非空闭凸集上有唯一的广义投影，该投影由一阶变分不等式刻画。包络方面，若 $S$ 为紧集而 $f$ 在 $S$ 上连续，则凸包络与凹包络分别由其图形凸包在竖直纤维上的下端与上端给出；当定义域是单纯形与紧凸集的乘积、且各块函数对单纯形变量凹时，凸包络对各块可加。最后，在开集 $Omega$ 上逐点收敛的最终凸函数族，在有限维空间中自动在 $Omega$ 的紧子集上一致收敛，且极限仍为凸函数。

== 广义高木函数与凸分析中的若干定理

记 $d(x)$ 为实数 $x$ 到最近整数的距离，它与 $x$ 到整数格 $bb(Z)$ 的度量距离相同。两族单参数的广义高木型函数由下面的定义给出。

#definition[广义高木型函数][
对 $q > 0$ 与 $x in bb(R)$，令
$ T_q (x) = sum_(n=0)^infinity (2 d(2^n x))^q / 2^n, quad S_q (x) = sum_(n=0)^infinity d(2^n x) / 2^(n q - 1). $
当 $q >= 0$ 时第一族满足自相似方程 $T_q (x) = (2 d(x))^q + T_q (2 x) / 2$。
]

在 $q = 1$ 时两族函数恒等，即经典的白朗芒日函数；在 $[0, 1]$ 上有 $T_2 (x) = 4 x (1 - x)$，而 $q = 2$ 时两族函数在整个 $bb(R)$ 上恒等。两族级数都可以对任意权函数 $rho in L^1([0, 1])$ 逐项积分。

#theorem[积分常数与重合的尖锐性][
对 $q > 0$，
$ integral_0^1 T_q (t) dif t = 2 / (q + 1), quad integral_0^1 S_q (t) dif t = 2^q / (2^(q + 1) - 2). $
当 $q in (0, 1) union (2, infinity)$ 时第一个常数严格小于第二个，当 $q in (1, 2)$ 时相反；两个常数相等当且仅当 $q = 1$ 或 $q = 2$。若 $q > 0$ 且 $q != 1, 2$，则 $T_q$ 与 $S_q$ 不恒等。
]
#proof[逐项积分后两式化为几何级数；两个常数的比较归结为初等不等式。]

非空集上一致凸函数的模满足 $phi(0) <= 0$，若 $phi(0) >= 0$ 则 $phi(0) = 0$。

#theorem[一致凸函数的一阶下界与离散 Jensen 不等式][
设 $f$ 在赋范空间的凸集 $s$ 上以模 $phi$ 一致凸，$phi(0) <= 0$，且 $f$ 在 $x in s$ 处有 Fréchet 导数 $f' (x)$。则对任意 $y in s$，
$ f(y) >= f(x) + f' (x) (y - x) + phi(norm(y - x)). $
在一维实区间上取通常导数的形式。对有限个点与凸组合系数，离散 Jensen 不等式带有由模 $phi$ 给出的余项；当模非负单调时，还有相邻差分型的 Jensen 不等式。
]
#proof[一阶下界由一致凸性沿趋向 $x$ 的方向取极限得到；离散情形对各点反复应用该下界并求和。]

#theorem[无界 Straszewicz 定理与 Milman 逆命题][
设 $E$ 为有限维实赋范空间，$C$ 为闭凸集，则 $C$ 的每个极点都属于其暴露点集的闭包。设 $T subset.eq E$，则 $overline(op("conv") T)$ 的每个暴露点属于 $overline(T)$，若 $T$ 闭则属于 $T$；对极点亦然。
]
#proof[在唯一暴露点处作削帽引理，把问题局部化到紧凸截口，再引用紧情形的经典定理。]

抛物线 $x mapsto x^2$ 的上图是无界闭凸集，原点是暴露点。闭性条件不可省：$T = (0, 1)$ 时 $1$ 是其闭凸包的暴露点却不属于 $T$；唯一暴露条件也不可省。

对正元组 $x, y$，把坐标按递减次序重排，若对每个 $k$ 都有前 $k$ 个坐标之积满足 $P_k (x) <= P_k (y)$，则称 $x$ 被 $y$ 弱对数控制，记作 $x prec_(w log) y$；若还有 $product_i x_i = product_i y_i$，则称 $x$ 被 $y$ 对数控制。弱对数控制等价于坐标取对数后的弱次控制，并在取非负实幂下封闭。幂平均判据指出：若对每个 $p > 0$ 都有 $x^p prec_w y^p$，则 $x prec_(w log) y$；依据是幂平均在 $r -> 0^+$ 时趋于几何平均。若 $x prec y$，则 $x^(-1) prec_(w log) y^(-1)$；若 $x prec_(w log) y$ 且 $p >= 0$，则 $product_i (1 + x_i^p) <= product_i (1 + y_i^p)$。弱对数控制严格弱于对数控制，且与弱次控制互不蕴含。

核 $K$ 在 $I times J$ 上非负，且对 $x_1 <= x_2$、$y_1 <= y_2$ 满足 $K(x_1, y_1) K(x_2, y_2) >= K(x_1, y_2) K(x_2, y_1)$ 时，称为二阶全正；不等号反向时称为二阶反向正则。由 Cauchy–Binet 恒等式，二阶全正在离散有限和的复合下封闭。典型例子是 $y^x$ 在 $bb(R) times (0, infinity)$ 上二阶全正，$(-log u)^i$ 在 $bb(N) times (0, 1]$ 上二阶反向正则。由 Abel 分部求和，总和相等且尾和逐项不超过另一组的权重与单调函数配对时，期望保持大小关系；用于二阶全正的权重族即得 Misra–van der Meulen 的期望单调性引理。去掉一条尾和不等式后结论可能失效。

#theorem[稠密点收敛到紧集上的一致收敛][
设 $E$ 是有限维实赋范空间中的开集，$D subset.eq E$ 且 $E subset.eq overline(D)$，$f_n$ 在 $E$ 上凸。若 $f_n$ 在 $D$ 上逐点有界或逐点收敛，则 $f_n$ 在 $E$ 上局部有界且局部等度 Lipschitz。若 $E$ 凸且 $f_n$ 在 $D$ 上逐点收敛，则极限唯一。若极限函数 $g$ 在 $E$ 上连续，则 $f_n$ 在 $E$ 的每个紧子集上一致收敛于 $g$。
]
#proof[先用 Hahn–Banach 分离作单纯形顶点的微扰，在稠密点上得到局部界，再沿凸组合把控制推广到整个开集。]

单调函数列在 $[a, b]$ 上若在含端点的稠密子集上逐点收敛到连续函数，则按上确界范数一致收敛；端点条件与紧性都不可省，例如 $x^2 / (n + 1)$ 在 $bb(R)$ 上逐点收敛到零，却不一致收敛。只要求落在子集内的线段满足凸不等式的段凸性，在凸集上与通常的凸性等价，并对和、非负数乘、逐点最大与逐点极限封闭。

#theorem[弱星对偶下的 Fenchel–Moreau 定理与上图和][
设 $E$ 为实局部凸拓扑向量空间，并取 $E$ 与其弱星对偶之间的自然配对。若 $f$ 的实上图凸、下半连续且不取 $-infinity$，则 $f^(star star) = f$；对偶侧对弱星下半连续的函数同样成立。Moreau–Rockafellar 次微分和规则以及 $(f + g)^*$ 的下确界卷积的可达性，在局部上有界这一限定条件下成立。进一步，
$ "epi" (g + h)^* = overline("epi" g^* + "epi" h^*) $
在弱星对偶与 $bb(R)$ 的乘积拓扑下成立；在限定条件下右端的闭包可以去掉。
]
#proof[把自然配对与强对偶配对互相转移，再引用 Fenchel–Moreau 定理与 Rockafellar 的和规则。]

闭凸包可由 Hahn–Banach 分离表示为对偶不等式给出的集合。对闭凸集 $D$ 与 $a in D$，方向 $v$ 属于 $D$ 的衰退锥当且仅当对所有 $t >= 0$ 有 $a + t v in D$。对真、下半连续且实上图凸的 $f$，其衰退函数满足 $f^infinity (d) = sup_(phi in "dom" f^*) phi(d)$，并等于 $delta_("dom" f^*)$ 的共轭，零下水平集则是 $"dom" f^*$ 的负极锥。限定条件不可省：有效定义域不相交的两个示性函数使上图和的闭包等式失效。

== 广义凸性：$p$-凸、伪连续、Schur 凸与偶凸

设 $E$ 为实线性空间，$p > 0$。对 $x, y in E$，开 $p$-凸线段定义为 $(x, y)_p = lr(\{ t x + (1 - t^p)^(1/p) y | t in (0, 1) \})$。

#definition[$p$-凸集与 $p$-凸函数][称 $s subset E$ 为 $p$-凸的，若对任意 $x, y in s$ 及满足 $a, b >= 0$、$a^p + b^p = 1$ 的 $a, b$，都有 $a x + b y in s$。设 $s$ 为 $p$-凸集；称 $f : E -> bb(R)$ 在 $s$ 上 $p$-凸，若对上述 $x, y, a, b$ 恒有 $f(a x + b y) <= a f(x) + b f(y)$。]

$p = 1$ 时这就是通常的凸集与凸函数。一般地，$s$ 为 $p$-凸当且仅当对一切 $x, y in s$ 有 $[x, y]_p subset s$。含原点的 $p$-凸集对指数单调：若 $0 < p_1 <= p$，则 $p$-凸蕴含 $p_1$-凸。$p$-凸的正锥对加法封闭，且当 $0 < p <= 1$ 时它就是通常的凸锥。$p$-凸性对闭包与内部封闭；若内部非空，则 $op("cl")(op("int") s) = op("cl") s$ 且 $op("int")(op("cl") s) = op("int") s$，其依据是内部线段引理：$x in op("int") s$、$y in op("cl") s$ 时 $[x, y)_p subset op("int") s$。实直线上的开射线与开区间、含原点的开球与闭球都是 $p$-凸的；而当 $0 < p < 1/2$ 时，远离原点的小球不再是 $p$-凸的。

$f$ 在 $s$ 上 $p$-凸当且仅当其上镜图 $lr(\{ (x, r) in E times bb(R) | x in s, f(x) <= r \})$ 是 $E times bb(R)$ 中的 $p$-凸集。$p$-凸函数对非负数乘、和以及逐点取最大封闭，实线性泛函与半范数都是 $p$-凸的。若 $0 < p < 1$ 且 $0 in s$，则 $f(0) <= 0$；非负的 $p$-凸函数若在内点处取到全局最大值，则它恒为零。在开球上有上界的 $p$-凸函数也有下界，在闭区间 $[a, b]$ 上它有界，且 $f(x) <= op("max")(op("max")(f(a), f(b)), 0)$。

#lemma[区间 Jensen 不等式][设 $(V, rho)$ 为概率空间，$I subset bb(R)$ 为任意凸集（不必闭），$g$ 在 $I$ 上凸，$delta$ 可积且几乎处处取值于 $I$。则 $integral delta dif rho in I$，并且
$ g(integral delta dif rho) <= integral g(delta) dif rho $
；$g$ 严格凸时等号成立当且仅当 $delta$ 几乎处处为常数。]

#proof[凸函数在其定义域的每个内点处都有仿射支撑，而可积函数的平均值仍落在 $I$ 中，于是对逐点不等式积分即可，端点处不需要连续性假设。]

凹函数的对应不等式以及由二阶导数下界 $alpha$ 得到的 Taylor 型下界 $f(x) >= f(t) + f'(t)(x - t) + frac(alpha, 2)(x - t)^2$ 同样成立。作为应用，对非负可测函数 $X$ 与 $0 < q <= p$ 有幂平均不等式
$ (integral X^q dif rho)^(1/q) <= (integral X^p dif rho)^(1/p) $
，且当 $q < p$ 时等号成立当且仅当 $X$ 几乎处处为常数。

设 $E$ 为一致凸的实半赋范空间，以 $delta_E$ 记其凸性模。对 $R > 0$、$x, y in overline(B)(0, R)$ 与 $lambda in [0, 1]$，平方范数满足定量不等式
$ norm(lambda x + (1 - lambda) y)^2 <= lambda norm(x)^2 + (1 - lambda) norm(y)^2 - frac(1, 32) delta_E(min(2, norm(x - y) / R))^2 norm(x - y)^2 $
；这是把中点亏损估计转移到整条线段上再作用于平方范数所得。特别地，平方范数在闭球上一致凸，因而严格凸；上确界范数平面则不是一致凸的。

#theorem[Schu 引理][设 $E$ 为一致凸的实半赋范空间，$0 < b <= c < 1$，$0 <= a$，且 $t_n in [b, c]$。若 $norm(x_n)$ 与 $norm(y_n)$ 的上极限均不超过 $a$，而 $norm(t_n x_n + (1 - t_n) y_n) -> a$，则 $norm(x_n - y_n) -> 0$。]

#proof[对每个 $n$ 把闭球二次不等式用于 $x_n, y_n$，所得右端的亏损项当 $n -> infinity$ 时趋于零，而其系数由 $t_n$ 与 $norm(x_n - y_n)$ 控制，故差趋于零。]

范数恒不超过 $a$ 的 Dotson 引理、常权情形与对称权情形都是它的特例。权不能趋于零，范数的收敛不能换成上极限，去掉一致凸性后结论也不成立。

设 $X$ 为拓扑空间。称 $f : X -> bb(R)$ 上伪连续，若对任意 $x, y in X$ 且 $f(x) < f(y)$，存在 $x$ 的邻域 $V$ 使 $f(x') < f(y)$ 对一切 $x' in V$ 成立；$-f$ 上伪连续时称 $f$ 下伪连续，两者兼得时称 $f$ 伪连续。上伪连续等价于每个集 $lr(\{ x | f(x) < f(y) \})$ 为开集；上半连续函数上伪连续，连续函数下伪连续，这些性质对取负、连续前置复合与严格单调的后置复合封闭。在连通空间上，$f$ 伪连续当且仅当它可写成 $f = h compose u$，其中 $u$ 连续而 $h$ 严格递增；因而总存在与 $f$ 序等价的连续函数。伪连续性严格弱于半连续性：$x <= 0$ 时取 $x$、否则取 $x + 1$ 的跳跃函数是伪连续的。

#theorem[Minty 最优性判据][设 $E$ 为实 Hilbert 空间，$X subset E$ 凸，$f$ 连续且在 $E$ 上半严格拟凸。对 $x_0 in X$，$x_0$ 是 $f$ 在 $X$ 上的极小点，当且仅当对任意 $y in X$ 与任意属于修正水平集法锥的 $y^*$ 都有 $lr(chevron.l y^*, y - x_0 chevron.r) >= 0$。]

#proof[必要性直接由极小性得到；充分性则对水平集作分离，把与 $y$ 相关的法锥元素与拟凸性结合起来推出 $f(y) >= f(x_0)$。]

修正水平集取严格下水平集的非空邻域部分，其法锥夹在水平集法锥与严格水平集法锥之间，并在半严格拟凸时与前者相等。定理中的连续性可减弱为伪连续性，这正是上述表示定理的用处所在。

设 $Omega subset bb(R)^n$ 置换不变。若 $x, y in Omega$ 且 $x$ 被 $y$ 控制，则称 $phi$ 在 $Omega$ 上 Schur 凸，当 $phi(x) <= phi(y)$。若 $g$ 在包含所有坐标的区间上凸，则可分和 $sum_i g(x_i)$ 是 Schur 凸的；置换不变的凸函数也是 Schur 凸的。

#theorem[Marshall–Olkin–Schur–Ostrowski 判据][设 $Omega subset bb(R)^n$ 凸、置换不变且内部非空，$phi$ 在 $Omega$ 上连续、在 $op("int") Omega$ 上 Fréchet 可微。则 $phi$ 在 $Omega$ 上 Schur 凸，当且仅当 $phi$ 置换不变且对一切 $x in op("int") Omega$ 与 $i, j$ 有 $(x_i - x_j)(partial_i phi(x) - partial_j phi(x)) >= 0$。]

#proof[必要性沿初等的 Robin Hood 转移求导得到；充分性则利用此类转移生成控制关系，再用连续性过渡到边界。]

Schur 凹的判据只需把不等号反向；$n = 2$ 时条件化为 $(x_1 - x_0)(partial_1 phi - partial_0 phi) >= 0$ 与置换不变性。

最后设 $E$ 为实拓扑线性空间。称 $C subset E$ 偶凸（Fenchel），若每个 $x_0 in.not C$ 都被某个连续线性泛函 $x^*$ 严格分离，即 $x^*(x - x_0) < 0$ 对一切 $x in C$ 成立；等价地，$C$ 是包含它的全部开半空间之交。开凸集、局部凸空间中的闭凸集、任意交与乘积都保持这一性质，而开上半平面并上负半轴是凸而非偶凸的例子。取扩张实值函数 $f$，令广义耦合 $c(x, (x^*, y^*, alpha))$ 在 $y^*(x) < alpha$ 时等于 $x^*(x)$、否则等于 $+infinity$，并定义 $c$-共轭 $f^c(w) = sup_x (c(x, w) - f(x))$ 及其转置 $c'$-共轭。两者构成反序的 Galois 对应，并满足 Fenchel–Young 不等式。

#theorem[偶凸 Fenchel–Moreau 定理][设 $f : E -> overline(bb(R))$ 处处不等于 $-infinity$。则 $f$ 偶凸当且仅当 $(f^c)^(c') = f$；对偶地，每个 $c'$-初等函数的逐点上确界 $g$ 都满足 $(g^(c'))^c = g$。]

#proof[只需证明分离引理：偶凸函数在任一点下方可由一个 $c$-初等函数严格逼近，于是双共轭在每点都达到原值。]

经典的 Fenchel 共轭无法区分开半直线与闭半直线的示性函数，而广义共轭在边界对偶点处取值不同，从而能分辨二者。

== 凸多面体上的边界面分析、Sobolev 正则性与卷积光滑化

设 $F$ 为有限维实 Hilbert 空间，$n = op("dim") F$。给定有限指标集 $I$、单位向量族 $(nu_i)_(i in I)$ 与实数族 $(c_i)_(i in I)$，由严格半空间不等式切出的开多面体记作 $ Omega = lr(\{ x in F | forall i in I, lr(chevron.l x, nu_i chevron.r) < c_i \}) $。它开且凸；非空时其闭包由把 $<$ 换成 $<=$ 得到的闭多面体给出。记 $Gamma_i$ 为边界与超平面 $lr(\{ x | lr(chevron.l x, nu_i chevron.r) = c_i \})$ 之交，称为第 $i$ 个面；只在一个不等式上取等号的边界点构成开面，任意两个面的交构成脊，边界恰为各开面与脊轨迹的无交并。

#theorem[凸域的定量 Lipschitz 定理][若开凸集 $Omega subset F$ 满足 $B(x_0, r) subset Omega subset B(x_0, R)$，其中 $0 < r$，则对每个 $eta in (0, 1)$，$Omega$ 是 Lipschitz 域，Lipschitz 常数可取 $L_eta = (1 + eta) R / ((1 - eta) r)$；特别地可取 $3 R / r$，而任意 $L > R / r$ 都可作为常数。]

#proof[把边界局部写成凸函数的图，用内切球与外接球控制该函数在切向上的斜率。]

只要 $F$ 与 $bb(R) times E$ 等距同构，任意开凸集（不必有界）都是 Lipschitz 域。法向两两不同时，两个不平行超平面之交是 $n - 1$ 维 Hausdorff 测度零集，故脊轨迹是零测集，每个开面在所属的闭面中占满 $(n - 1)$ 维测度。开单位立方体有 $2n$ 个面，每面面积为 $1$；平面 L 形域虽非凸，仍是 Lipschitz 域。

对 $C^3$ 函数 $u$ 记 Bochner–Reilly 向量场 $cal(B)_u = Delta u gradient u - D(gradient u) gradient u$，逐点有 $op("div") cal(B)_u = (Delta u)^2 - norm(D(gradient u))_"HS"^2$；在平直超平面附近，若 $u$ 沿切向为常数或法向导数为零，它的法向分量消失。Rellich 向量场 $cal(R)_(u, x_0) = lr(chevron.l x - x_0, gradient u chevron.r) gradient u - (1/2) norm(gradient u)^2 (x - x_0)$ 的散度为 $lr(chevron.l x - x_0, gradient u chevron.r) Delta u - (n - 2)/2 norm(gradient u)^2$。

#theorem[逐面 Gauss–Green 公式][设法向两两不同。对紧支 $C^1$ 向量场 $Phi$，
$ integral_Omega op("div") Phi(x) dif x = sum_(i in I) integral_(Gamma_i) lr(chevron.l Phi(x), nu_i chevron.r) dif cal(H)^(n-1)(x) $。
若 $Omega$ 有界，则此式对任意 $C^1$ 向量场成立，边界面积等于各面面积之和且有限。]

#proof[在每个开面附近把多面体局部化为半空间并用平直边界上的散度定理，再用单位分解拼合；脊是零测集，不产生贡献。]

#corollary[Rellich–Pohozaev 恒等式][设 $Omega$ 为有界开凸多面体，$u in C^2(F)$ 在每个面 $Gamma_i$ 上为零。则
$ integral_Omega lr(chevron.l x - x_0, gradient u(x) chevron.r) Delta u(x) dif x - (n - 2)/2 integral_Omega norm(gradient u(x))^2 dif x = 1/2 sum_(i in I) (c_i - lr(chevron.l x_0, nu_i chevron.r)) integral_(Gamma_i) norm(gradient u(x))^2 dif cal(H)^(n-1)(x) $。
若锚点 $x_0$ 属于闭多面体，右端非负。]

把梯度场代入逐面公式即得 Green 第一恒等式。设 $1 <= p <= infinity$：有界开凸多面体上有连续线性延拓算子 $cal(E) : W^(1,p)(Omega) -> W^(1,p)(F)$，$p < infinity$ 时直到边界的光滑函数在 $W^(1,p)(Omega)$ 中稠密，值嵌入 $W^(1,p)(Omega) -> L^p(Omega)$ 紧；当 $1 <= p < n$ 时有临界嵌入 $W^(1,p)(Omega) arrow.r.hook L^(p^*)(Omega)$，次临界指数时嵌入仍紧，而 $n < q < infinity$ 时有 Morrey 嵌入 $W^(1,q)(Omega) arrow.r.hook C^(0, 1 - n/q)(overline(Omega))$。

#theorem[多面体迹与零迹刻画][设 $Omega$ 为有界开凸多面体，$1 <= p < infinity$。存在连续线性算子 $T_(partial Omega) : W^(1,p)(Omega) -> L^p(partial Omega, cal(H)^(n-1))$，它在 $overline(Omega)$ 上连续的函数上与边界值一致，并由此唯一确定；限制到 $Gamma_i$ 得到面迹 $T_i$。并且 $u in W_0^(1,p)(Omega)$ 当且仅当对所有 $i$ 有 $T_i u = 0$。]

#proof[延拓与稠密性把 Lipschitz 域上的迹理论搬到多面体，唯一性由光滑函数的稠密性得到，零迹刻画由分部积分公式给出。]

多面体上还成立 Grisvard 的 $L^2$ Hessian–Laplacian 恒等式：在各面上为零的 $C^2$ 函数满足 $integral_Omega norm(D^2 u)_"HS"^2 dif x = integral_Omega (Delta u)^2 dif x$，远离脊轨迹时直到开面的局部 $H^2$ 椭圆正则性成立；在正交盒 $Q = product_m (a_m, b_m)$ 上这一等式整体成立，弱 Dirichlet 问题的解唯一且属于 $W^(2,2)(Q)$。复值情形给出复 Green 恒等式、阻抗边界条件下的 Helmholtz 型变分形式与 $k$-移位 Gårding 不等式。

光滑化方面，McShane–Whitney 包络 $E_(kappa, alpha) u(x) = sup_(y in S) (u(y) - kappa d(x, y)^alpha)$ 在整个空间上是 $(kappa, alpha)$-Hölder 的，截断到 $[-M, M]$ 后仍如此。记 $phi_delta(x) = delta^(-n) phi(x / delta)$，$u^delta = u * phi_delta$。

#lemma[径向磨光的定量估计][设 $phi in C^2(E)$ 支撑在单位球内且 $integral phi = 1$，$C_j(phi) = integral norm(D^j phi)$。若 $u$ 在闭球 $overline(B)_delta(x)$ 上是 $(kappa, alpha)$-Hölder 的，则 $abs(u^delta(x) - u(x)) <= kappa delta^alpha$，$norm(D u^delta(x)) <= C_1(phi) kappa delta^(alpha - 1)$，且当 $A >= C_2(phi) / 2$ 时，$z mapsto u^delta(z) + A kappa delta^(alpha - 2) norm(z)^2$ 在 $x$ 处的二阶导数半正定。]

#proof[把 $u(x - y) - u(x)$ 代入中心化的导数表示，再用伸缩核的质量守恒与导数的 $L^1$ 常数。]

由此得到边界到整体的 Hölder 等价：在有界开集上（$0 < alpha < 1$），$u$ 在 $overline(Omega)$ 上整体 $alpha$-Hölder、内部磨光误差为 $O(delta^alpha)$、闭球上确界差为 $O(delta^alpha)$ 三者互相等价。半空间磨光核 $K((t, y), w) = t^(-d) rho(t^(-1)(y - w))$ 把 $L^2$ 边界数据磨光成半空间上的 $C^1$ 函数，对 $alpha$-Hölder 边界数据满足 $norm(D^j) <= C_j t^(alpha - j)$，$j = 1, 2, 3$。一维时，局部绝对连续函数与光滑核的卷积可交换求导，$(phi * u)' = phi * u'$，并在带权 $L^r(omega dif x)$ 中收敛；上确界范数下的乘积磨光以速率 $K sigma$ 逼近 $K$-Lipschitz 函数，并保持逐坐标单调性、置换不变性与常数平移等变性。

#theorem[Titchmarsh 卷积定理][设 $T > 0$，$f, g in L^1(0, T)$，前向卷积 $(f *_0 g)(tau) = integral_0^tau f(s) g(tau - s) dif s$。记 $ell_T(f) = sup lr(\{ ell in (0, T) | f = 0 "几乎处处于" (0, ell) \})$。则 $f *_0 g$ 在 $(0, T)$ 上几乎处处为零，当且仅当 $T <= ell_T(f) + ell_T(g)$。]

#proof[正向由卷积的因果支撑传播得到；反向先证 Phragmén 的指数矩定理：闭区间上连续且所有指数矩一致有界的函数必为零，再对 $f$ 作 Mikusiński 的 $t$-乘子自举。]

复值函数、半直线与整条直线上左支撑的函数同样满足这一加法性，$m$ 重卷积的初始消失长度精确可加；作为推论，Volterra 第二类方程的解唯一，连续函数的自卷积若在 $[0, 2a]$ 上消失则在 $[0, a]$ 上消失。

最后，一阶矩概率密度 $rho$ 给出 Chen–Mangasarian 光滑化 $hat(phi)_rho(mu, x) = integral_(-infinity)^x (x - t) rho_mu(t) dif t$，它是凸的 $C^1$ 函数，且 $-D_2(rho) mu <= hat(phi)_rho(mu, x) - max(x, 0) <= D_1(rho) mu$；对称密度的绝对值光滑化满足 $0 <= phi_rho(mu, x) - abs(x) <= kappa(rho) mu$，单交叉的累积分布支配蕴含逐点支配。规范核给出闭式，例如代数核的光滑化为 $sqrt(4 mu^2 + x^2)$。空间乘子时间卷积 $(cal(G)_(K, b) f)(t, y) = b(y) integral K(s) f(t - s, y) dif s$ 在 $L^2(bb(R) times Y)$ 上的算子范数不超过 $norm(b)_infinity norm(K)_1$；小于 $1$ 时 $I - cal(G)$ 由 Neumann 级数可逆，逆的范数不超过 $(1 - norm(b)_infinity norm(K)_1)^(-1)$，因果粘弹性记忆核是其特例。

== 平面 Beltrami 方程、Cauchy 奇异积分与 corona 定理

#definition[Beltrami 系数与规范化解][设 $mu : bb(C) -> bb(C)$ 可测，$0 <= k < 1$。若几乎处处有 $abs(mu(z)) <= k$，则称 $mu$ 为一个 $k$-Beltrami 系数。映射 $f$ 称为 $mu$ 的 Beltrami 解，若它几乎处处满足 $partial_(bar z) f = mu partial_z f$，其中 $partial_z$ 与 $partial_(bar z)$ 是 Wirtinger 导数；若它还把 $0$ 与 $1$ 分别送到 $0$ 与 $1$，则称它为规范化解。]

记 $T$ 为紧支函数与 Cauchy 核 $1/(z - w)$ 作卷积所得的 Cauchy 变换，$B$ 为 Beurling 变换，于是 $partial_(bar z)(T h) = B h$。当 $mu$ 紧支时，主解形如 $f(z) = z + T h(z)$，其中 $h$ 是方程 $h = mu + mu B h$ 的 $L^p$ 解。对 $p > 2$，$T$ 在紧支 $L^p$ 数据上有一个只依赖支撑半径与 $p$ 的全局上确界界，并且几乎处处可微，其实线性导数为 $v -> (B h)(z) v + h(z) bar(v)$。

#lemma[光滑紧支系数的主解正则性][设 $mu$ 是紧支的 $C^1$ 函数，$abs(mu) <= k$，且 $p > 2$ 满足 $k norm(B)_(L^p) < 1$。则 $h$ 有一个支集含于某个闭圆盘内的全局 $(1 - 2/p)$-Hölder 连续代表 $h^*$，而 $f(z) = z + T h^*(z)$ 是全平面上的 $C^1$ 映射，逐点满足 Beltrami 方程。]

这是用差商估计 $h$ 的 $W^(1,p)$ 范数、再取 Morrey 型 Hölder 代表并代入 $T$ 的导数公式得到的。

在 Lipschitz 图 $gamma(t) = t + i phi(t)$ 上，取核 $K_epsilon(z) = phi_("cut")(norm(z) / epsilon) / z$ 的光滑截断 Cauchy 算子。其 $L^2$ 有界性由 $T(1)$ 方法给出：三点的 Menger 曲率满足 Melnikov 恒等式，Haar 系数矩阵反对称，再对二进区间作嵌套分裂与 Schur 检验，并结合 Carleson 装填估计。

#theorem[Lipschitz 图上 Cauchy 积分的有界性][设 $phi$ 是 $L_0$-Lipschitz 函数。则对每个 $epsilon > 0$，截断 Cauchy 算子在 $L^2(bb(R))$ 上一致有界，其算子范数只依赖 $L_0$；相应的极大截断算子在 $L^2$ 上有界，并且对 $1 < p < infinity$ 有只依赖 $L_0$ 与 $p$ 的 $L^p$ 界。]

#proof[由 Melnikov 曲率恒等式得到与尺度无关的局部 $L^2$ 检验估计，再由 $L^2$ 界推出弱 $(1,1)$ 界与极大算子的 good-$lambda$ 不等式，最后作分层积分得到 $L^p$ 界。]

同样的论证适用于连通的 Ahlfors–David $1$-正则平面集，并给出同时控制所有截断尺度的 $L^p$ 控制函数。借助光滑逼近、等度连续子列、Lusin $(N)$ 性质与面积公式，光滑紧支情形的结果可以传给任意紧支 $L^infinity$ 系数；再用反演把外部问题化归为紧支问题。

#theorem[可测 Riemann 映射定理][设 $0 <= k < 1$，$mu$ 是任意的 $k$-Beltrami 系数。则存在球面上的 Beltrami 解 $Phi$，它把 $0$、$1$ 与 $infinity$ 分别送到 $0$、$1$ 与 $infinity$；这样的解唯一，并且在 $mu$ 几乎处处为零的开集上全纯。此外，解关于 $mu$ 的 $L^infinity$ 范数在每个紧集上一致 Lipschitz 连续，任意两个具有同一 Beltrami 系数的解只相差一个 Möbius 变换。]

#proof[先对光滑紧支系数取 $C^1$ 逼近列，用面积公式与 Lusin 性质抽取等度连续子列的极限；外部部分经反演得到，唯一性与刚性则由 Weyl 全纯性与 Möbius 变换的三点传递性推出。]

#corollary[整体 Stoïlow 分解][设 $f : bb(C) -> bb(C)$ 是整体 $K$-拟正则映射，$K >= 1$。则存在整函数 $g$ 与全平面上的拟共形同胚 $h$，使得 $f = g compose h$；反之，每个这样的复合都是整体拟正则映射。]

取 $f$ 的 Beltrami 系数并解相应的 Beltrami 方程，再对 $g = f compose h^(-1)$ 应用 Weyl 全纯性，即得分解；逆向命题由拟正则映射的复合封闭性给出。

#theorem[Carleson corona 定理][设 $Omega subset bb(C)$ 为开集，$f_1, ..., f_n in H^infinity(Omega)$，$n >= 1$。若存在 $delta > 0$ 使 $max_j abs(f_j(z)) >= delta$ 在 $Omega$ 上处处成立，则存在 $g_1, ..., g_n in H^infinity(Omega)$ 与只依赖 $n$、$delta$ 的常数 $C$，使得 $sum_j f_j g_j = 1$ 且 $norm(g_j) <= C$。]

#proof[把问题化为有界全纯函数代数 $H^infinity_b(Omega)$ 中的 corona 问题；$n = 1$ 时解是显式的，$n = 2$ 的基例由 Wolff 的 $bar partial$ 构造给出，一般情形则由 Gelfand 的 corona 等价与单位圆盘在极大理想空间中的弱 $*$ 稠密性得到。]

上半平面的情形由 Cayley 变换拉回。在代数上，上述条件等价于有限元组生成单位理想，也等价于它在 Gelfand 特征标空间上不同时为零；均匀下界假设不可去掉，因为 $(1 - z)/2$ 在圆盘上逐点非零却不给出 corona 解。圆盘内的点值特征标两两属于同一个 Gleason 部分，而由边界超滤子得到的特征标落在平凡 Gleason 部分上；每个非零元都有内-外分解，外函数可逆当且仅当它在平凡 Gleason 部分上处处非零。

同一框架还给出 Poincaré–Koebe 一致化：每个覆盖单连通的 Hausdorff 第二可数一维复解析流形都双全纯同胚于 Riemann 球面、$bb(C)$ 或上半平面 $bb(H)$；紧的情形只能是球面，而带有非常值有界全纯函数的非紧情形只能是上半平面。

== 单位圆盘上的 Corona 定理、显式插值与传递自同构分类

设 $f : bb(C) -> bb(C)$ 实可微。其实线性导数在 $1$ 与 $i$ 处的取值决定两个复数
$partial_z f(z) = frac(D f(z)(1) - i D f(z)(i), 2)$ 与
$partial_(overline(z)) f(z) = frac(D f(z)(1) + i D f(z)(i), 2)$。
复 Jacobi 行列式为 $J_f(z) = norm(partial_z f(z))^2 - norm(partial_(overline(z)) f(z))^2$，
逐点 Beltrami 系数为 $mu_f(z) = partial_(overline(z)) f(z) slash partial_z f(z)$，分母为零时约定取 $0$。这些量只依赖于 $f$ 在该点的芽。实数 $k$ 称为可容许的 Beltrami 偏心率界，若 $0 <= k < 1$；相应的极大伸缩率为 $K(k) = frac(1 + k, 1 - k)$，其反函数为 $k(K) = frac(K - 1, K + 1)$。

#definition[规范化的仿射 Beltrami 映射][对 $c in bb(C)$，令 $f_c(z) = frac(z + c overline(z), 1 + c)$。若 $norm(c) < 1$，则 $f_c$ 是 $bb(C)$ 上的同胚。]

#proof[由 $norm(c) < 1$ 得 $1 + c != 0$，故 $f_c$ 是可逆的实线性映射，从而是同胚；它的 Beltrami 系数恒为 $c$。]

Wolff 的证明以势论估计为起点：以 $log frac(1, norm(z))$ 为权的 Green 恒等式把单位圆盘 $bb(D)$ 上函数的 Laplacian 与边界积分联系起来。若 $f$ 在半径大于 $1$ 的圆盘上全纯，且在闭单位圆盘上 $norm(f) <= 1$，则
$integral.double_(bb(D)) norm(f'(z))^2 (1 - norm(z)^2) dif A(z) <= pi$，
再由 Möbius 变换得到一般的 Carleson 测度嵌入，其常数是显式的普适常数。设全纯组 $f_1, dots, f_n$ 满足 $max_m norm(f_m(z)) >= delta > 0$，记 $S = sum_m norm(f_m)^2$，并令
$phi_j = frac(overline(f_j), S)$，$G_(j k) = phi_j partial_(overline(z)) phi_k$。
这一 Koszul 单位分解及其 $overline(partial)$ 数据满足一致的逐点界。

#theorem[单位圆盘上的 corona 定理][设 $f_1, dots, f_n$ 在 $bb(D)$ 上全纯，且对一切 $z in bb(D)$ 有 $max_j norm(f_j(z)) >= delta > 0$。则存在 $bb(D)$ 上的全纯函数 $g_1, dots, g_n$，使 $sum_(j=1)^n f_j g_j = 1$，且各 $norm(g_j)$ 被只依赖于 $n$ 与 $delta$ 的常数控制。]

#proof[先解方程 $partial_(overline(z)) a_(j k) = G_(j k)$，得到光滑解；再用 Hahn–Banach 延拓、$L^1$ 与 $L^infinity$ 的对偶以及 $H^2$ 校正把这些解改造成全纯解。所需的能量估计由 Carleson 嵌入给出。]

Peter Jones 给出了插值问题的显式构造。把 $bb(D)$ 中的点列按模长递增排序，模长相同者按指标排序。对一致分离序列 $lr((z_k))_(k in bb(N))$，令
$Phi_k(w) = sum_(k lt.eq j) frac(1 + overline(z_j) w, 1 - overline(z_j) w) (1 - norm(z_j))$
为尾部 Herglotz 和，$B_k$ 为去掉第 $k$ 个因子的 Blaschke 乘积，第 $k$ 个插值项由 $w_k$、$B_k$、核 $frac(1 - norm(z_k)^2, 1 - overline(z_k) zeta)$ 的平方以及一个相位指数因子组成。

#theorem[显式 Carleson 插值定理][设 $lr((z_k))_(k in bb(N))$ 是 $bb(D)$ 中分离常数为 $delta > 0$ 的一致分离序列。则对任意有界目标序列 $lr((w_k))$，存在 $bb(D)$ 上的有界全纯函数 $F$ 使 $F(z_k) = w_k$，且 $norm(F)_infinity$ 被只依赖 $delta$ 的常数与 $sup_k norm(w_k)$ 的乘积控制。有限集与任意集合的变体由同一构造给出。]

#proof[插值函数是上述各项的级数；逐项估计给出级数的收敛与范数界，在 $z_k$ 处其余各项由分离条件消失。]

圆盘上的双曲几何提供了除法工具。记伪双曲距离 $rho(z, w) = norm(frac(z - w, 1 - overline(w) z))$，则
$1 - rho(z, w)^2 = frac((1 - norm(z)^2)(1 - norm(w)^2), norm(1 - overline(w) z)^2)$。
对合 Möbius 自同构 $phi_a(z) = frac(a - z, 1 - overline(a) z)$ 保持 $bb(D)$ 与 $rho$，并满足 $phi_a(0) = a$、$phi_a(phi_a(z)) = z$。

#proposition[有限 Blaschke 除法界][设 $f$ 在 $bb(D)$ 上有界全纯，$norm(f) <= M$，且在有限集 $F subset bb(D)$ 的每点处为零。则对一切 $w in bb(D)$，
$norm(f(w)) <= M product_(a in F) rho(w, a)$。]

#proof[对单个零点 $a$ 作分解 $f = q (z - a)/(1 - overline(a) z)$ 且 $norm(q) <= M$，再对有限个零点归纳。若此外 $norm(f(w)) >= eta > 0$，取对数即得 $sum_(a in F) (1 - rho(w, a)^2) <= 2 log frac(M, eta)$。]

单值化理论给出传递自同构群的分类。上半平面的每个双全纯自同构都是唯一元素 $g in "PSL"_2(bb(R))$ 的 Möbius 作用。其中心化子具有刚性：若非平凡元 $h$ 同时与 $g_1$、$g_2$ 交换，则 $g_1$ 与 $g_2$ 交换；这归结为与非标量矩阵交换的两个 $2 times 2$ 实矩阵彼此交换，以及 $"SL"_2(bb(R))$ 中不存在两个反对易的矩阵。另一方面，不存在从上半平面到紧空间的商映射，其纤维恰为某个自由交换子群的轨道。

#theorem[传递自同构群的分类][设 $X$ 是紧、连通、Hausdorff、第二可数的 Riemann 曲面，其双全纯自同构群传递作用。则 $X$ 双全纯等价于黎曼球面或某个复环面。]

#proof[按单值化的三种类型分别讨论：椭圆型给出黎曼球面；抛物型给出复环面；双曲型则由上述中心化子刚性与上半平面自同构的刻画归结为自由交换子群的轨道商，而这种商不可能是紧空间。]

#remark[紧性与连通性不可省略][$bb(C)$ 与上半平面的自同构群都是传递的，但它们不紧；两个黎曼球面的不交并是紧曲面且自同构群传递，但不连通。]

最后，Stolz 角与 Frostman 平移给出逼近工具：对边界点 $zeta in partial bb(D)$ 与张角 $A >= 1$，Stolz 角 $Gamma_A(zeta)$ 中的点使分母 $norm(1 - overline(zeta) z)$ 有一致下界；对有界全纯函数作 Frostman 平移并取圆周平均，可得到有限 Blaschke 乘积的逐点逼近，再结合外函数约化，把 Treil 的稳定秩定理归约为有限 Blaschke 插值问题。

== 有界全纯代数、Beltrami 方程与黎曼单值化

设 $Omega subset.eq bb(C)$。$Omega$ 上的有界全纯函数构成复代数 $H^infinity(Omega)$，上确界半范数为 $norm(f)_(H^infinity(Omega)) = sup_(z in Omega) norm(f(z))$。

#definition[Corona 组与 Bézout 解][
设 $f = (f_1, dots, f_n)$ 为 $H^infinity(Omega)$ 中的 $n$ 元组。若 $norm(f_j) <= 1$，且对每个 $z in Omega$ 存在 $j$ 使 $delta <= norm(f_j(z))$，则称 $f$ 为一致有界的 $delta$-corona 组。若存在 $g_j in H^infinity(Omega)$ 满足 $norm(g_j) <= C$ 与 $sum_j f_j(z) g_j(z) = 1$，则称该组以界 $C$ Bézout 可解。
]

#theorem[重标化归约][
若对每个 $B > 0$，一致有界的 $(delta / B)$-corona $n$ 元组都可解，则任意一致有界的 $delta$-corona $n$ 元组也可解。
]
#proof[把元组除以 $B$ 归一化后求解，再把所得解乘回相应常数。]

Cayley 变换 $cal(C)(z) = (z - i)/(z + i)$ 是上半平面与开单位圆盘 $bb(D)$ 之间的双射，其逆为 $i(1 + w)/(1 - w)$。沿这两个变换拉回，corona 组的条件与 Bézout 可解性连同界 $C$ 在两个区域之间等价。

记 $rho(z, w) = norm((z - w)/(1 - overline(w) z))$ 为伪双曲距离。圆盘内的点列称为一致分离的，若存在 $delta > 0$ 使 $product_(j != k) rho(z_j, z_k) >= delta$；称为 Blaschke 列，若 $sum_k (1 - norm(z_k)) < infinity$。一致分离列必为 Blaschke 列。

#definition[规范 Blaschke 乘积][
对 $a in bb(D) without lr(\{ 0 \})$，令 $b_a(z) = overline(a)/norm(a) dot (a - z)/(1 - overline(a) z)$，并取 $b_0(z) = z$。给定 $u in S^1$ 与 Blaschke 列 $(z_k)$，令 $B(z) = u product_k b_(z_k)(z)$。
]

#theorem[Blaschke 乘积的性质][
恒有 $norm(b_a(z)) = rho(z, a)$。若 $(z_k)$ 是 Blaschke 列，则 $B$ 在 $bb(D)$ 上有界全纯，$norm(B) <= 1$，其零点集恰为 $lr(\{ z_k \})$；若 $B$ 处处不为零，则它是模为 1 的常数。有限 Blaschke 乘积与一致分离列的无穷乘积称为插值 Blaschke 元，其有限乘积组成 Carleson–Newman 类 $cal(F)$；该类对乘法封闭，其中处处不为零的元只能是模为 1 的常数。
]

点列 $a_n = 1 - 8^(-(n+1))$ 一致分离，其伪双曲乘积有下界 $exp(-8/7)$；相应的无穷乘积在 $7/8$ 处为零而在 $0$ 处不为零。Riesz 性质断言每个 Blaschke 元都是内函数，在此性质下 $cal(F)$ 中的元也都是内函数。

对 $norm(B) <= 1$ 与 $w in bb(D)$，Frostman 位移 $B_w = (B - w)/(1 - overline(w) B)$ 仍满足 $norm(B_w) <= 1$，且 $norm(B - B_w) <= 2 norm(w)/(1 - norm(w))$。对 $norm(zeta) = 1$，Stolz 角为 $Gamma_alpha(zeta) = lr(\{ z in bb(D) | norm(z - zeta) < alpha (1 - norm(z)) \})$。有限个 Stolz 角不能覆盖 $bb(D)$；若 $B$ 的零点均为实数，则它们都落在 $Gamma_2(-1) union Gamma_2(1)$ 之中。

对 $Gamma subset bb(C)$ 记弧长测度 $sigma_Gamma = cal(H)^1|_(Gamma)$。可求长集指 $sigma_Gamma$ 为一维可求长测度的可测集；Ahlfors–David 1-正则集指 $sigma_Gamma(B(z, r))$ 与 $r$ 在每个球上相互比较的集合。紧区间的 Lipschitz 像可求长；非退化紧区间、Lipschitz 常数为 $L$ 的图像、$L$-弦弧曲线的像分别是常数为 $2$、$2(1 + L)$、$2 L^2$ 的正则集。

#theorem[曲线外 Cauchy 积分][
设 $Gamma$ 闭且 $f in L^1(sigma_Gamma)$，令 $cal(C)_Gamma f(z) = 1/(2 pi i) integral_Gamma f(zeta)/(zeta - z) dif sigma_Gamma(zeta)$，其中 $z in.not Gamma$。则它在 $bb(C) without Gamma$ 上全纯；若 $Gamma$ 有界，则它在无穷远处趋于零；若在 $Gamma$ 上有 $norm(zeta - z) >= d > 0$，则其模由 $norm(f)_(L^1(sigma_Gamma))$ 与 $d^(-1)$ 控制。
]
#proof[在积分号下对 $z$ 求导，被积函数的导数在远离 $Gamma$ 的紧集上一致可积；后两个断言由积分的绝对值估计得到。]

#definition[Beltrami 拉回][
对 $mu, F : bb(C) -> bb(C)$，令
$ (F^* mu)(z) = (partial_(overline(z)) F(z) + mu(F(z)) overline(partial_z F(z))) / (partial_z F(z) + mu(F(z)) overline(partial_(overline(z)) F(z))) $。
]

在 $F$ 复可微的点，拉回化为 $mu(F(z)) overline(F'(z))/F'(z)$，故在共形点保持 $norm(mu)$。若 $norm(mu(F(z))) <= k_2 < 1$、$norm(partial_(overline(z)) F(z)) <= k_1 norm(partial_z F(z))$ 且 $k_1 < 1$，则 $norm((F^* mu)(z)) <= (k_1 + k_2)/(1 + k_1 k_2) < 1$。把定义中的等式交叉相乘得到不带除法的几乎处处交织形式，它在分母几乎处处非零时与拉回等价，对复合满足链式法则，并可在可数开覆盖上分片黏合。

称 $f$ 绝对连续于直线，若它在每个闭的轴平行矩形内几乎每条水平线与竖直线上的限制都绝对连续；实 $C^1$ 映射具有这一性质，而实轴上的阶跃函数几乎处处可微却不然。解析 $K$-拟共形同胚是绝对连续于直线、$norm(D f)^2$ 局部可积、几乎处处可微并满足 $K$-失真不等式的同胚；去掉同胚条件即得 $K$-拟正则映射。

整体 $k$-Beltrami 系数指几乎处处满足 $norm(mu) <= k < 1$ 的 Lebesgue 强可测函数。扩充复平面 $bb(C) union lr(\{ infinity \})$ 的自同胚若在平面部分给出最大伸张由 $k$ 控制的拟共形同胚，便称为 $mu$ 的球面解；再要求它固定 $0$、$1$ 与无穷远点即得规范化解。固定无穷远点的球面解与 Möbius 自同胚复合仍是球面解，并可限制为平面解。

最后设 $S$ 为一维复流形，以 $p$ 为心取全纯坐标圆盘 $d$。函数在 $S$ 上调和或次调和，是指它在每个坐标图下与坐标的复合调和或次调和；圆盘上的边界值可由 Poisson 积分提升为调和函数。在 $S without lr(\{ p \})$ 上次调和、在某个紧集之外非正、且在 $d$ 内满足 $v + log norm(d) <= C$ 的函数构成 Green 函数的 Perron 族；先取圆盘内的 Poisson 提升再解外部 Dirichlet 问题，即得 Schwarz 交错算子。若 $S$ 上的有界次调和函数皆为常数且成立外部极大值原理，则 Green 函数与抛物偶极子的构造都归结为相应的外部问题。

== 稳定秩与单位圆盘上的有界解析函数代数

设 $A$ 为含幺交换环。称 $(f_1, f_2) in A^2$ 为可逆对，若存在 $g_1, g_2 in A$ 使 $f_1 g_1 + f_2 g_2 = 1$；称它为可约对，若存在 $h in A$ 使 $f_1 + h f_2 in A^times$。可约对必可逆：若 $f_1 + h f_2 = u in A^times$，则 $f_1 u^(-1) + f_2 (h u^(-1)) = 1$。反之不然，整数环上 $(2, 5)$ 可逆而不可约，$(2, 4)$ 不可逆，$(1, 0)$ 可约。

#definition[稳定秩与有界单位 Bézout 解][
若 $A$ 中每个可逆对都可约，则称 $A$ 的 Bass 稳定秩为 $1$，记作 $"bsr"(A) = 1$。设 $A$ 为赋范交换环，若单位群 $A^times$ 在 $A$ 中依范数稠密，则称 $"tsr"(A) = 1$；若 $A^times$ 不稠密而 $A^2$ 中可逆对的集合依范数稠密，则称 $"tsr"(A) = 2$。对 $C in bb(R)$，称 $(f_1, f_2)$ 具有界为 $C$ 的单位 Bézout 解，若存在单位 $g_1 in A^times$ 及 $g_2 in A$ 使 $f_1 g_1 + f_2 g_2 = 1$，且 $norm(g_1), norm(g_1^(-1)), norm(g_2) <= C$。
]

#proposition[基本性质][
赋范交换环中，具有界单位 Bézout 解的对必可约；交换 Banach 环中，$"tsr"(A) = 1$ 推出 $"bsr"(A) = 1$。
]

#proof[
若 $f_1 g_1 + f_2 g_2 = 1$ 且 $g_1$ 为单位，则 $f_1 + (g_2 g_1^(-1)) f_2 = g_1^(-1)$ 为单位。后一断言是 Banach 环的一般不等式 $"bsr"(A) <= "tsr"(A)$ 在秩 $1$ 时的情形。
]

这些概念在最简单的环上即可区分：有理数域的 Bass 稳定秩为 $1$，而整数环不是；实数域的拓扑稳定秩为 $1$，因而不会等于 $2$。在实数域上，对 $(1, 0)$ 具有界为 $1$ 的单位 Bézout 解，而 $(0, 0)$ 对任何界都没有这样的解。

记 $D = B(0, 1) subset bb(C)$ 为开单位圆盘，$H^infinity_b(D)$ 为 $D$ 上有界解析函数组成的 Banach 代数。Schwarz 共轭反射 $f^*(z) = overline(f(overline(z)))$ 是 $C_b(D, bb(C))$ 上的等距对合，并保持 $H^infinity_b(D)$。其中满足 $f^* = f$ 的元称为实对称的；它们构成 $H^infinity_b(D)$ 的含幺实子代数 $H^infinity_(bb(R))(D)$，且在范数下闭，故自身为交换 Banach 代数。实对称性的典型例子是坐标函数 $z$，常值函数 $i$ 则不是。实轴刻画给出：$f in H^infinity_(bb(R))(D)$ 当且仅当对所有 $x in (-1, 1)$ 有 $op("Im") f(x) = 0$；并且 $H^infinity_(bb(R))(D)$ 中的对在该子代数中可逆，当且仅当它在 $H^infinity_b(D)$ 中可逆。

对 $f_1, f_2 in H^infinity_b(D)$，称 $f_1$ 在 $f_2$ 的实零点处具有常号，若对每个满足 $f_2(x) = 0$ 的 $x in (-1, 1)$ 都有 $op("Re") f_1(x) > 0$，或者都有 $op("Re") f_1(x) < 0$。对 $(1, z)$ 而言这是平凡成立的。其定量近似形式把条件 $f_2(x) = 0$ 换成 $abs(f_2(x)) < epsilon$。这一条件关于阈值 $epsilon$ 反单调，正阈值情形推出精确情形，并在正实数伸缩下保持。

#lemma[Corona 下界][
对 $f_1, f_2 in H^infinity_b(D)$ 记 $eta(f_1, f_2) = inf_(z in D) (abs(f_1(z)) + abs(f_2(z)))$。若 $f_1 g_1 + f_2 g_2 = 1$，则 $eta(f_1, f_2) >= (max(norm(g_1), norm(g_2)) + 1)^(-1) > 0$。特别地，每个可逆对都满足 $eta(f_1, f_2) > 0$。
]

#proof[
在每点 $z in D$ 对恒等式取模并用三角不等式，再取下确界即可。该下确界非负、不超过 $norm(f_1) + norm(f_2)$，且对非负实数正齐次。
]

#theorem[单位圆盘上的稳定秩定理][
其一（Treil）：对每个 $delta > 0$ 存在 $C >= 0$，使任意满足 $norm(f_1) <= 1$、$norm(f_2) <= 1$ 且 $eta(f_1, f_2) = delta$ 的对 $(f_1, f_2)$ 都具有界为 $C$ 的单位 Bézout 解。其二（Suárez）：$"tsr"(H^infinity_b(D)) = 2$。
]

在 Treil 定理的表述中，条件 $eta(f_1, f_2) = delta$ 可等价地换成逐点下界 $abs(f_1(z)) + abs(f_2(z)) >= delta$，两种表述经缩放互相转化。在该定理的假设下，满足此下界的对都可约，故 $"bsr"(H^infinity_b(D)) = 1$。另一方面，无需任何假设，每个单位 $u$ 都满足 $norm(z - u) >= 1$；由 Rouché 定理可知坐标函数 $z$ 不在单位群的范数闭包中，因此 $"tsr"(H^infinity_b(D)) >= 2$。结合 Suárez 定理，$H^infinity_b(D)$ 中任意一对都能在范数下被可逆对任意逼近，即可逆对的集合稠密。

#theorem[实对称子代数中的稳定化][
对任意 $delta > 0$ 与 $epsilon > 0$，存在 $C >= 0$，使 $H^infinity_(bb(R))(D)$ 中任意满足 $norm(f_1) <= 1$、$norm(f_2) <= 1$、$eta(f_1, f_2) = delta$ 且在 $f_2$ 的 $epsilon$-近似实零点处具有常号的对 $(f_1, f_2)$，都具有界为 $C$ 的单位 Bézout 解。
]

常号条件的必要性无需上述定理：$H^infinity_(bb(R))(D)$ 中每个可约对都在 $f_2$ 的实零点处具有常号，并且存在 $epsilon > 0$ 使近似形式成立。于是，在上述定理的假设下，$H^infinity_(bb(R))(D)$ 中的对可约，当且仅当它可逆且存在 $epsilon > 0$ 使近似常号条件成立。

#example[Bass 稳定秩的障碍][
在 $H^infinity_(bb(R))(D)$ 中，对 $(z, 4z^2 - 1)$ 可逆，因为 $z dot (4z) + (4z^2 - 1) dot (-1) = 1$；但 $4z^2 - 1$ 的实零点为 $plus.minus 1/2$，而 $z$ 在这两点取相反的符号，故常号条件不成立，该对不可约。因此 $"bsr"(H^infinity_(bb(R))(D)) >= 2$，从而 $"tsr"(H^infinity_(bb(R))(D)) >= 2$。
]

== Crouzeix–Palencia 定理与秩一 Cowen–Douglas 曲率

设 $Omega subset bb(C)$ 为非空有界开凸域，其边界由逆时针的单位速率 $C^2$ 映射 $sigma : bb(R) -> bb(C)$ 以周期 $L$ 参数化。圆盘是这类域的例子；更一般地，任意非空紧凸集 $K$ 与其开邻域 $U$ 之间都夹着一个这样的光滑凸域，其边界可由光滑极坐标规范显式构造，即取一个光滑 $2p+4$ 次齐次凸函数的负幂作为极半径。记 $cal(A)(Omega)$ 为在 $Omega$ 内全纯、在 $overline(Omega)$ 上连续的函数代数，$W(A)$ 为算子 $A$ 的数值域。

#definition[切半平面与双层位势核][
对边界点 $sigma$ 及其单位法向 $nu$，内切半平面为
$ Pi_sigma = lr(\{ z in bb(C) | "Re"(nu overline(sigma - z)) > 0 \}) $，
实双层位势核为
$ mu(sigma, z) = frac(1, pi) frac("Re"(nu overline(sigma - z)), abs(sigma - z)^2) $。
]

点 $z$ 属于 $Omega$，当且仅当它落在所有切半平面 $Pi_(sigma(s))$ 之中。

#lemma[双层位势的质量恒等式][
对每个 $z in Omega$ 有 $integral_0^L mu(sigma(s), z) dif s = 2$；对每个边界点 $sigma_0 in partial Omega$ 有 $integral_0^L mu(sigma(s), sigma_0) dif s = 1$，并且核在边界上关于两个变量一致有界。
]

对算子 $A$ 相应地定义算子值核
$ mu(sigma, A) = frac(1, 2 pi) (nu (sigma - A)^(-1) + overline(nu) ((sigma - A)^(-1))^*) $。
若 $overline(W(A)) subset Pi_sigma$，则它是正自伴算子，从而在 $overline(W(A)) subset Omega$ 时有 $integral_0^L mu(sigma(s), A) dif s = 2 I$。边界 Cauchy 变换
$ C(phi, z) = frac(1, 2 pi i) integral_0^L phi(sigma(s)) frac(sigma'(s), sigma(s) - z) dif s $
给出 $cal(A)(Omega)$ 中函数 $f$ 的共轭延拓 $g$：它连续到 $overline(Omega)$，满足 $g(partial Omega) subset op("conv")(overline(f(partial Omega)))$ 与 $norm(g)_infinity <= norm(f)_infinity$。于是对称化估计成立：$norm(f(A) + g(A)^*) <= 2 norm(f)_infinity$。

#theorem[Crouzeix–Palencia 定理][
设 $A$ 为复 Hilbert 空间上的有界算子，$Omega$ 为光滑有界凸域且 $overline(W(A)) subset Omega$。则对每个 $f in cal(A)(Omega)$，
$ norm(f(A)) <= (1 + sqrt(2)) op("sup")_(z in overline(Omega)) abs(f(z)) $。
]

#proof[把 $f(A)$ 写成算子双层位势的边界积分，由其正性与质量恒等式把积分化为正算子值测度；再结合共轭延拓的范数压缩与上述对称化估计，经 Cauchy–Schwarz 不等式得到常数 $1 + sqrt(2)$。]

#corollary[][
对任意有界算子 $A$、任意包含 $overline(W(A))$ 的开邻域 $U$ 以及 $U$ 上的全纯函数 $f$，都有
$ norm(f(A)) <= (1 + sqrt(2)) op("sup")_(z in U) abs(f(z)) $；
特别地，对每个多项式 $p$ 有 $norm(p(A)) <= (1 + sqrt(2)) op("sup")_(z in W(A)) abs(p(z))$。最优常数 $Q$ 满足 $2 <= Q <= 1 + sqrt(2)$。
]

对于矩阵，可以把常数精确化。称紧集 $K$ 是 $n$ 阶矩阵 $A$ 的 $C$-谱集，若 $sigma(A) subset K$ 且对每个在 $K$ 的某邻域上全纯的 $f$ 有 $norm(f(A)) <= C norm(f)_K$；当 $K$ 等于其填充包时，只需对多项式验证。所有这样的 $C$ 的下确界记作 $cal(M)_K(A)$。

#proposition[最优谱常数][
若这样的 $C$ 存在，则 $cal(M)_K(A) >= 1$ 且下确界可以取到；对可逆矩阵 $S$ 有
$ cal(M)_K (S^(-1) A S) <= norm(S) norm(S^(-1)) cal(M)_K (A) $。
任何包含 $sigma(A)$ 的有界开集 $D$ 的闭包都是某个 $C$ 的 $C$-谱集；若 $D$ 有界凸，则 $cal(M)_(overline(D))(A)$ 等于 $norm(f(A))$ 在 $cal(A)(D)$ 中满足 $norm(f)_infinity <= 1$ 的函数上的上确界。
]

若 $cal(M)_(overline(D))(A) > 1$，则存在 $f in cal(A)(D)$ 与正交单位向量 $x, y$，使它们见证该最优常数；二阶幂零矩阵 $2 E_(0,1)$ 在闭单位圆盘上的最优谱常数恰为 $2$。

Crouzeix 猜想断言常数 $2$ 可以取代上面的 $1 + sqrt(2)$。它对正规算子、自伴算子与正规矩阵成立；但 $A = 2 E_(0,1)$ 与 $p(z) = z$ 给出 $norm(p(A)) = 2$ 而 $op("sup")_(z in W(A)) abs(p(z)) = 1$，故任何 $C < 2$ 都不成立。把数值域换成谱则不存在有限常数（取 $E_(0,1)$）；限制到实标量同样失败，二阶实反对称矩阵的数值域为 $\{0\}$ 而范数为 $1$。

最后考虑 Cowen–Douglas 类。设 $Omega subset bb(C)$ 开，$n >= 1$；算子 $T$ 属于 $B_n(Omega)$ 当且仅当 $T - z$ 的核在 $Omega$ 上维数恒为 $n$、这些核的张成在空间中稠密、且 $T - z$ 在 $Omega$ 上满射。非空开集上 $B_0(Omega)$ 为空。若 $gamma$ 是 $T$ 在开集上的全纯特征截面，即 $gamma(omega) != 0$ 张成 $op("ker")(T - omega)$，则秩一曲率定义为
$ cal(K)_T(omega) = -"Re"(partial_omega partial_(overline(omega)) op("log") norm(gamma(omega))^2) $，
它与截面的选取无关，并可写成
$ cal(K)_T(omega) = - frac(norm(gamma(omega))^2 norm(gamma'(omega))^2 - abs(lr(chevron.l gamma(omega), gamma'(omega) chevron.r))^2, norm(gamma(omega))^4) <= 0 $。

#theorem[秩一 Cowen–Douglas 分类][
设 $Omega subset bb(C)$ 为连通开集，$T_1, T_2 in B_1(Omega)$ 是完备复 Hilbert 空间上的算子。则 $T_1$ 与 $T_2$ 酉等价，当且仅当 $cal(K)_(T_1) = cal(K)_(T_2)$。
]

#proof[等范数的全纯映射的 Gram 形式由极化恒等式确定；曲率相等给出局部全纯截面的调和规范对齐，据此在局部特征截面上构造等距，再用连通域上局部特征截面的稠密性延拓到全空间。]

后移位在开单位圆盘上属于 $B_1$，其曲率为 $cal(K)(omega) = - (1 - abs(omega)^2)^(-2)$；对满足 $norm(c) >= 1$ 的标量 $c$，$c$ 倍后移位的曲率为 $- norm(c)^2 / (norm(c)^2 - abs(omega)^2)^2$。于是模为 $1$ 的倍数与后移位酉等价，模大于 $1$ 的倍数则与之不等价；前移位不属于 $B_1$。

== 时滞微分方程、差分方程与时间尺度演算

设 $tau : bb(R) -> bb(R)$，记 $tau_min(t) = inf lr(\{ tau(v) | v >= t \})$。称 $tau$ 在 $[a, infinity)$ 上可容许，若它在 $[a, infinity)$ 上几乎处处可测，对所有 $t >= a$ 有 $tau(t) <= t$，并且 $tau(t) -> infinity$。可容许性向上传递；恒等时滞与常时滞 $t - r$ 是基本例子，超前变元 $t + 1$ 则不可容许。在有下界的射线上 $tau_min$ 单调，其迭代在 $tau(t) -> infinity$ 时仍趋于无穷。

#definition[线性时滞方程的解][设 $c$ 在 $[a, infinity)$ 上局部可积，$tau$ 可容许。称 $x$ 是方程 $x'(t) + c(t) x(tau(t)) = 0$ 在 $[t_0, infinity)$ 上的解，若 $x$ 在 $[tau_min(t_0), infinity)$ 上局部绝对连续，并且对几乎处处的 $t >= t_0$ 有 $x'(t) + c(t) x(tau(t)) = 0$。]

解集对取负与数乘封闭，零函数恒为解；局部绝对连续性给出积分形式与增量估计。在 $c$ 局部可积、时滞一致有界时成立尾部唯一性。对最终连续的函数有三分法：振荡、最终严格正或最终严格负。例如 $sin t$ 满足 $x'(t) + x(t - pi\/2) = 0$。

#theorem[常时滞方程的存在唯一性][设 $E$ 为实 Banach 空间，$Delta > 0$，$F : E times E -> E$ 连续且对第一个变元一致 $K$-Lipschitz。给定 $[-Delta, 0]$ 上的连续历史 $phi$，方程 $q'(t) = F(q(t), q(t - Delta))$ 在 $[-Delta, infinity)$ 上存在唯一解，且在 $[-Delta, 0]$ 上与 $phi$ 一致。]

#proof[用步进法在长度 $Delta$ 的区间上逐段求解常微分方程，段与段之间由已确定的历史衔接；唯一性由区间上的积分 Grönwall 不等式给出，逐段延拓即得整体结论。]

设 $r >= 0$，$cal(H) = C([-r, 0], E)$，历史段 $x_t$ 定义为 $x_t(theta) = x(t + theta)$。

#theorem[线性历史方程的适定性][设 $L(t) : cal(H) -> E$ 为连续线性算子，$z$ 连续。则初值问题 $x'(t) = L(t) x_t + z(t)$、$x_s = phi$ 在 $[s - r, infinity)$ 上有唯一解；解算子 $T(t, s)$ 构成半直线发展族，并在 $L$ 一致有界时满足指数增长界。解对历史与外力连续依赖；在有限维情形下该发展族最终紧。]

#proof[先在紧区间上用 Picard 迭代构造解，由历史范数上的 Grönwall 估计得到界与唯一性，再按区间粘合；发展族性质与紧性由解对初值的连续依赖及有限维空间上的有界集列紧性推出。]

分数阶情形把导数换成 Caputo 导数；向量场称为因果的，若 $F(t, x)$ 只依赖 $x$ 在 $[-r, t]$ 上的限制，连续性与 Lipschitz 条件逐层加强。

#proposition[Caputo 分数阶时滞方程的积分等价][设 $0 < alpha <= 1$，$F$ 为具有时滞视界 $r$ 的连续因果向量场，$x$ 在 $[-r, T]$ 上连续并与历史 $phi$ 在 $[-r, 0]$ 上一致。则 $x$ 在 $(0, T)$ 上满足 Caputo 分数阶方程当且仅当它满足以 $(t - s)^(alpha - 1) \/ Gamma(alpha)$ 为核的 Volterra 积分方程；整体解由逐段延拓得到。]

#proof[对连续函数应用 Riemann–Liouville 积分与求导的互逆关系，再结合因果性把滞后项固定在已确定的区间上。]

转向离散指标。设 $x(n + 2) = p(n) x(n + 1) + q(n) x(n)$，Casoratian $W(x, y)(n) = x(n) y(n + 1) - x(n + 1) y(n)$ 满足乘积公式；两个尾部解只要其 Casoratian 非零便张成全部尾部解，$q$ 非零时尾部解可向后延拓为整体解。非零解 $psi$ 称为极小解，若任何不与它成比例的整体解最终非零且 $psi(n)\/x(n) -> 0$；极小解在相差非零常数因子的意义下唯一。

#theorem[Birkhoff–Adams 渐近实现与极小解][设系数 $A, B$ 具有全阶 Poincaré 展开，极限特征根为 $r_1 != r_2$。则存在尾部解 $x_i (n) tilde.eq r_i^n n^(alpha_i) sum_k c_(i k) n^(-k)$，其 Casoratian 趋于非零极限；若 $B$ 处处非零，它们可延拓为整体基，且模较小的一支为极小解。双根情形下出现 Frobenius 型解 $r^n n^alpha$，指标根相差正整数或相等时第二解含 $log n$ 项；等模且指数实部相等时不存在极小解。]

#proof[把形式级数代入差分算子并逐阶比较系数，得到可实现的形式解，再用 Borel–Ritt 实现与压缩映射把形式解修正为真解；极小性由 Casoratian 的渐近与比值判据得出。]

在有界变差情形，$c_n -> q > 1$ 且 $sum_n abs(c_(n+1) - c_n) < infinity$ 时存在一对共轭振荡解，而不存在极小解。分数阶差分以二项记忆核 $k^alpha(n) = (-1)^n binom(-alpha, n)$ 为基础，它满足 Chu–Vandermonde 卷积恒等式；负阶核在 $0 <= gamma <= 1$ 时绝对可和且绝对值之和为 $2$。单边 $Z$ 变换把卷积化为乘积并满足前移公式，$T$ 抽取由单位根滤波给出；绝对可和序列的因果卷积代数上，可逆性等价于其幂级数在闭单位圆盘上无零点。

格点方面，离散 Dirichlet 能量与逆平方 Hardy 质量给出尖锐的 Hardy 不等式；有限程位移卷积方程具有唯一性、对称性保持、叠加原理与 Duhamel 公式。格点热核 $K_ell(t) = e^(-2 a t) I_ell(2 a t)$ 由修正 Bessel 函数的 Laurent 生成函数得到，其 Laplace 变换为 $1\/sqrt(s^2 + 4 a s)$ 乘以 $((s + 2a - sqrt(s^2 + 4 a s))\/(2a))^abs(ell)$。

最后设 $bb(T)$ 为实直线的非空闭子集，前跳算子 $sigma(t)$ 与粒度 $mu(t) = sigma(t) - t$ 区分右散点与右稠点；Hilger delta 导数、右稠连续函数类与由阶梯延拓定义的 delta 积分构成其微积分，并满足微积分基本定理与平均值不等式。右稠连续函数在紧区间上有界。

#theorem[时间尺度指数与常数变易][设 $p$ 回归。则指数函数 $e_p(t, s)$ 处处非零，满足半群律、前跳关系 $e_p(sigma(t), s) = (1 + mu(t) p(t)) e_p(t, s)$ 与 delta 导数关系 $(e_p(tau, s))^Delta(t) = p(t) e_p(t, s)$；齐次初值问题的解唯一。非齐次方程 $x^Delta = d x + f$ 的解为 $x(t) = e_d(t, a) x_a + integral_a^t e_d(t, sigma(s)) f(s) Delta s$。]

#proof[指数函数由柱面变换的 delta 积分与负跳变符号计数构造，上述诸律由 delta 积分的区间可加性与单跳公式推出；常数变易公式对右稠连续函数逐点求 delta 导数即得。]

== 广义 Dirichlet 多项式、离散分数阶演算与 Dirichlet 型

设 $omega : I -> bb(R)$ 为一族实频率，$J subset I$ 为有限集。对 $xi in bb(R)$，边界指数特征
$ e_xi (t) = exp(-i xi t) $
是一致范数为 $1$ 的有界连续函数，满足 $e_(xi+eta) = e_xi e_eta$、$e_(-xi) = overline(e_xi)$，且不同的频率给出不同的特征。记
$ cal(H)_infinity^J (omega) = "span"_(bb(C)) lr(\{ e_(omega_j) | j in J \}), $
这是广义 Dirichlet 多项式空间；$omega$ 单射时 $lr(\{ e_(omega_j) | j in J \})$ 线性无关并构成无条件基，故维数等于 $J$ 的基数。取 $omega(n) = log n$ 即得普通 Dirichlet 多项式 $sum_(n in J) a_n n^(-i t)$。

#theorem[均值正交性与系数提取][
对任意 $xi in bb(R)$，
$ lim_(T -> infinity) frac(1, 2T) integral_(-T)^T e^(-i xi t) dif t = cases(1 & "若" xi = 0, 0 & "若" xi != 0). $
若 $omega$ 单射，$D = sum_(j in J) a_j e_(omega_j)$ 且 $m in J$，则
$ lim_(T -> infinity) frac(1, 2T) integral_(-T)^T D(t) e^(i omega_m t) dif t = a_m, $
从而 $abs(a_m) <= norm(D)_infinity$。
]
#proof[
把积分直接算出并取极限即得正交性。将 $D$ 的展开代入后，除 $j = m$ 外的各项都由正交性消失，剩下的一项给出系数；系数不等式则是取一致范数的直接推论。
]

把 $D$ 延拓为整函数 $F(s) = sum_(j in J) a_j exp(-omega_j s)$。若所有频率非负，则 Phragmén–Lindelöf 原理给出闭右半平面上的逐点界 $abs(F(s)) <= norm(D)_infinity$，因而
$ sup_(op("Re") s >= 0) abs(F(s)) = norm(D)_infinity. $
若某个频率为负，则相应的单项在开右半平面上无界，说明频率非负这一条件不可省去。

设 $G$ 为交换拓扑群。连续同态 $beta : bb(R) -> G$ 的像稠密时称为 Dirichlet 映射；若对每个 $i in I$ 存在连续特征 $h_(omega_i)$ 使 $h_(omega_i)(beta(t)) = e^(-i omega_i t)$，则称 $beta$ 对 $omega$ 适配。稠密性保证这样的特征唯一，$omega$ 单射时 $i mapsto h_(omega_i)$ 也是单射。每个连续特征沿 $beta$ 都由唯一实频率表示，且 $bb(R)$ 的连续特征恰为 $t mapsto e^(-i xi t)$。

#theorem[紧群上的遍历均值公式][
设 $G$ 为紧交换群，$beta$ 为 Dirichlet 映射，$mu_G$ 为 Haar 概率测度。则对任意 $f in C(G, bb(C))$，
$ lim_(T -> infinity) frac(1, 2T) integral_(-T)^T f(beta(t)) dif t = integral_G f dif mu_G, $
并且拉回保持一致范数：$norm(t mapsto f(beta(t)))_infinity = norm(f)_infinity$。
]
#proof[
先对特征函数验证：特征沿 $beta$ 是指数函数，由均值正交性知极限为它在群上的积分。再用三角多项式的一致稠密性推广到连续函数；范数等式由像的稠密性得到。
]

在适配的紧群上，Bohr 对应
$ cal(H)_infinity^J (omega) arrow.l.r.double C_(E_(omega, J))(G), quad E_(omega, J) = lr(\{ h_(omega_j) | j in J \}) $
是线性等距同构，逆为沿 $beta$ 的拉回。借此，多项式空间的投影常数可写成 Haar 积分，也可与辅助群无关地由遍历均值表示，一般有上界 $sqrt(abs(J))$。若频率在 $bb(Q)$ 上线性无关，则
$ norm(sum_(j in J) a_j e_(omega_j))_infinity = sum_(j in J) abs(a_j), $
单项式基常数等于 $1$，投影常数化为有限维环面上的积分。普通 Dirichlet 多项式的情形可由素数指数向量的截断化为有限素数环面，其单项式基常数等于相应指数集合的 Sidon 常数；整数频率上的投影常数恰为 Lebesgue 常数，$J = lr(\{1, 2\})$ 时为 $4/pi$。

在离散一侧，记 $bb(N)_(x_0) = lr(\{ x_0 + n | n in bb(N) \})$ 为单位步长的离散射线。Cesàro 核 $K_nu (j)$ 是离散分数阶二项式系数，$Gamma(nu) != 0$ 时等于 $frac(Gamma(nu + j), Gamma(nu) Gamma(j + 1))$，一般由二项环上的多重选取给出：零阶时为 Kronecker 符号，一阶时恒为 $1$，正整数阶时化为普通二项式系数。

#definition[因果分数阶和与 Caputo 差分][
对实数阶 $nu$ 与取值于实线性空间的序列 $f$，定义
$ (S^nu f)(n) = sum_(j=0)^n K_nu (n - j) f(j), quad Delta_C^nu x = S^(1 - nu) (Delta x), $
其中 $Delta$ 为单位前向差分。二者都只依赖不超过 $n$ 的前缀，并且对输入序列线性。
]

核的 Chu–Vandermonde 恒等式 $sum_(k=0)^n K_alpha (k) K_beta (n - k) = K_(alpha + beta) (n)$ 对任意实阶成立，故 $S^alpha S^beta = S^(alpha + beta)$，$S^(-nu)$ 是 $S^nu$ 的左逆。

#theorem[Caputo–Volterra 等价与分数阶微积分基本定理][
对任意实阶 $nu$ 与序列 $x$、$f$，
$ Delta_C^nu x = f quad <=> quad x(n) = x(0) + sum_(j=1)^n K_nu (n - j) f(j - 1) quad (n >= 1), $
并且 $S^nu (Delta_C^nu x)(n) = x(n) - x(0)$。特别地，当 $0 < alpha <= 1$ 时，Caputo 方程 $Delta_C^alpha x(1 - alpha + n) = f(x(n)) - x(n)$ 与分数阶 Volterra 求和方程等价，而 $alpha = 1$ 时后者退化为迭代 $x(t + 1) = f(x(t))$。
]
#proof[
把 $x$ 写成常数部分与移位分数阶和之和，再用 $S^nu$ 与 $S^(1 - nu)$ 互为逆的卷积恒等式验证；反向则对 $x - x(0)$ 作同样计算。移位分数阶和在第 $n$ 项恰为 Cesàro 和的第 $n - 1$ 项，故两式互相转化。
]

向后差分一侧同样成立：$nabla$ 分数阶和满足半群律，Riemann–Liouville 差分把上升阶乘幂 $s mapsto (s - x_0)^(overline(beta - 1)) / Gamma(beta)$ 送到 $K_(beta - alpha) (n)$，并把 $s mapsto (s - x_0)^(overline(alpha - 1)) / Gamma(alpha)$ 变为点质量。离散 Laplace 变换把下降阶乘幂 $t^((upsilon - 1))$ 变为 $Gamma(upsilon) / s^upsilon$（$s > 0$）并满足卷积定理；离散 Mittag-Leffler 核在 $abs(lambda) < 1$ 时收敛，并由同一类卷积递推刻画。

线性 Volterra 方程的特征系数为 $c_m = K_(-alpha) (m) - delta_(m, 1) (a - 1)$；带一步延迟时特征符号为 $(1 - b z)(1 - z)^alpha - (a - 1) z$，系数多出 $- b K_(-alpha) (m - 1)$ 一项。稳定区域由曲线
$ B_alpha (t) = frac(sin(alpha pi / 2 + t(1 - alpha / 2)), sin(alpha pi / 2 - t alpha / 2)) $
与纵坐标 $A_alpha (t)$ 界定；在此区域内特征符号在闭单位圆上无零点，方程具有因果 $ell^1$ 预解式与常数变易公式，由此得到平衡点的线性化渐近稳定性。$0 < alpha < 1$ 时不存在非常数的精确周期解。

#definition[Beurling–Deny 型与 Kigami 型 Dirichlet 型][
设 $mu$ 为 $X$ 上的测度，$cal(D)$ 为 $L^2(mu)$ 的稠密线性子空间。对称、非负、闭且对正常收缩满足 $cal(E)(phi compose u, phi compose u) <= cal(E)(u, u)$ 的双线性型 $cal(E)$ 称为 Beurling–Deny 型 Dirichlet 型。有限顶点集 $V$ 上对称、非负、零空间恰由常数函数组成、并对单位截断 $u mapsto min(max(u, 0), 1)$ 满足同一收缩不等式的双线性型称为 Kigami 有限 Dirichlet 型。
]

#theorem[基本不等式与离散实现][
两种情形都满足极化恒等式与 Cauchy–Schwarz 不等式
$ cal(E)(u, v)^2 <= cal(E)(u, u) cal(E)(v, v). $
若测试子空间在 $L^2(mu)$ 中稠密，则弱 Dirichlet Laplace 算子由关系 $cal(E)(u, v) = - lr(chevron.l f, v chevron.r)$ 唯一确定。Kigami 型对正数倍与和封闭；有限图上的每个离散 Laplace 矩阵 $D$ 都给出能量型 $cal(E)(u, v) = - sum_(p, q) D_(p q) u(p) v(q)$，而有限离散空间上的对称非负 Markov 型都给出定义域为全空间的 Beurling–Deny 型。
]
#proof[
极化恒等式把双线性型化为二次型，Cauchy–Schwarz 不等式由非负性得到，唯一性则来自测试子空间的稠密性。离散情形只需直接验证矩阵诱导的型满足零空间条件与收缩条件；两点能量型 $(u(1) - u(0))(v(1) - v(0))$ 是最小的非平凡例子，零型与负型都不满足所需条件。
]

== 整数格点上的离散 Hardy 空间与离散调和分析

设 $m in bb(Z)^n$、$N in bb(N)$，对称离散立方体是
$ S_(m,N) = lr(\{ k in bb(Z)^n | forall i, abs(k_i - m_i) <= N \}) $，
$n=1$ 时它就是对称整数区间。给定严格正的序列 $omega : bb(Z)^n -> bb(R)$，以 $mu_omega$ 记以 $omega$ 为密度的计数测度，并定义
$ norm(x)_(ell^p_omega) = lr(( sum_(k in bb(Z)^n) abs(x(k))^p omega(k) )^(1/p)) $。
有限集上的加权 Hölder 不等式与 $mu_omega$ 上的分层积分公式是这一框架的基本工具。对 $p,q>0$，离散 Morrey 范数定义为
$ norm(x)_(l^p_q) = op("sup")_(m, N) abs(S_(m,N))^(1/q - 1/p) lr(( sum_(k in S_(m,N)) abs(x(k))^p )^(1/p)) $；
它关于 $q$ 递减、关于 $p$ 递增，$p=q$ 时退化为 $ell^p$ 范数，而 $p>=1$ 时所得空间是完备的。中心极大算子由
$ M x(m) = op("sup")_(N in bb(N)) frac(sum_(k in S_(m,N)) abs(x(k)), abs(S_(m,N))) $
给出。

#theorem[离散极大算子的有界性][
对任意 $t>0$，
$ t dot abs(lr(\{ m in bb(Z)^d | M x(m) > t \})) <= 3^d norm(x)_(ell^1) $；
若 $1<p$，则 $M$ 在 $ell^p(bb(Z)^d)$ 上有界；若 $1<p<=q$，则 $M$ 在 $l^p_q(bb(Z)^d)$ 上有界。
]
#proof[有限族对称立方体可抽出两两不交的子族，使其膨胀仍覆盖全部中心，由此得到水平集的弱型估计；强型结论由离散 Marcinkiewicz 插值推出，Morrey 情形则逐个立方体作局部估计后取上确界。]

在 $bb(Z)$ 上，权 $omega$ 属于离散 Muckenhoupt 类 $A_p$（$1<p$），若存在常数 $C$ 使每个整数区间 $J$ 都满足
$ lr((frac(1, abs(J)) sum_(k in J) omega(k))) lr((frac(1, abs(J)) sum_(k in J) omega(k)^(-1/(p-1))))^(p-1) <= C $；
$p=1$ 时条件化为平均值被 $omega(k)$ 逐点控制，$A_infinity$ 是各 $A_p$ 的并。这些类关于 $p$ 单调，并与共轭权 $omega^(-1/(p-1))$ 的类互相对偶。

#theorem[离散 Gehring 自改进][
若 $omega in A_infinity(bb(Z))$，则存在 $r>1$ 与常数 $C$，使每个整数区间 $J$ 都满足
$ abs(J)^(1-1/r) lr(( sum_(k in J) omega(k)^r )^(1/r)) <= C sum_(k in J) omega(k) $；
若 $1<p$ 且 $omega in A_p(bb(Z))$，则存在 $epsilon>0$ 使 $omega in A_(p-epsilon)(bb(Z))$。
]
#proof[对 $A_infinity$ 权作离散的反向 Hölder 自改进论证，再由反向 Hölder 类与 $A_p$ 类的关系推出指标的开性。]

对 $0<alpha<n$，离散 Riesz 位势由
$ I_alpha b(j) = sum_(i != j) abs(i - j)^(alpha - n) b(i) $
给出；分数次极大算子 $M_alpha$ 是把上述平均中的分母换成 $abs(S_(m,N))^(1-alpha/n)$ 所得的算子，$alpha=0$ 时它就是 $M$。

#theorem[离散 Riesz 位势的有界性][
设 $n>=1$，$0<alpha<n$，$1<p<n/alpha$，$1/q = 1/p - alpha/n$。则存在常数 $C$，使
$ norm(I_alpha b)_(ell^q(bb(Z)^n)) <= C norm(b)_(ell^p(bb(Z)^n)) $
对所有 $b in ell^p(bb(Z)^n)$ 成立；端点 $p=1$ 不成立。
]
#proof[用一维核的坐标乘积控制 $n$ 维核，并以分数次极大算子与 $ell^p$ 范数的几何平均逐点控制 $I_alpha$，再对分数次极大算子使用强型 $(p,q)$ 估计。]

在 $bb(Z)$ 上，若权属于双权分数次 Muckenhoupt 类 $cal(A)(p,q)$，即区间上 $omega^q$ 的平均与 $omega^(-p/(p-1))$ 的平均的乘积一致有界，则同一强型不等式对加权范数成立，其基础是 Riesz 位势与分数次极大算子之间的离散 good-$lambda$ 不等式。相应地也有加权弱型估计，其中自然的空间是弱 $ell^p_omega$ 空间，其拟范数由水平集 $mu_omega(lr(\{ k | abs(x(k)) > lambda \}))$ 的 $lambda$ 倍取上确界给出。与之相关的另一类空间是离散 BMO 空间，它由序列与其在对称区间上的平均值之差的平均绝对值的一致上确界定义。

#definition[离散 Hardy 空间][
设 $P_t$ 为 $bb(Z)^n$ 上的离散 Poisson 核，即对 $t>0$ 一致地属于 $ell^1$ 的非负核。对序列 $b$ 令
$ b^*(j) = op("sup")_(t>0) abs((P_t * b)(j)) $。
当 $0<p<=1$ 时，离散 Hardy 空间 $H^p(bb(Z)^n)$ 由满足
$ norm(b)_(H^p) = norm(b)_(ell^p) + norm(b^*)_(ell^p) < infinity $
的序列组成。
]

设 $0<p<=1$ 并令 $d_p = floor(n (p^(-1) - 1))$。支撑在立方体 $Q = S_(k_0, m)$ 内的序列 $a$ 称为 $(p, infinity, d_p)$-原子，若 $norm(a)_(ell^infinity) <= abs(Q)^(-1/p)$，且 $a$ 与所有次数不超过 $d_p$ 的格点多项式正交。特别地，每个原子的总和为零，且 $norm(a)_(ell^1) <= 1$。

#theorem[离散 Hardy 空间的原子分解][
设 $n>=1$，$0<p<=1$。存在只依赖于 $n$ 与 $p$ 的常数 $C$，使每个 $b in H^p(bb(Z)^n)$ 可写成
$ b = sum_(k in bb(N)) lambda_k a_k $，
其中 $a_k$ 为 $(p, infinity, d_p)$-原子，系数满足 $sum_k abs(lambda_k) <= C^(1/p) norm(b)_(H^p)$；该级数的部分和在 $ell^r(bb(Z)^n)$（$r>=p$）与 $ell^infinity(bb(Z)^n)$ 中收敛，并在每个格点处逐点收敛。
]
#proof[对径向极大函数的水平集作离散 Calderón–Zygmund 分解，在每个停止立方体上减去低次多项式矩以得到原子，再按停止时间归纳并估计系数。]

反过来，点质量 $delta_0$ 在 $n>=1$ 时不属于 $H^p(bb(Z)^n)$：此时 $P_t * delta_0 = P_t$，其极大函数在无穷远处按 $abs(j)^(-n)$ 衰减，而该序列不在 $ell^p$ 中。另一方面，格点偶极 $delta_0 - delta_(e_0)$ 属于 $H^1(bb(Z)^n)$，故 $H^1(bb(Z)^n)$ 非平凡。维数 $n=0$ 是退化情形：此时 $P_t$ 恒为零，$delta_0 in H^p(bb(Z)^0)$ 却不能写成原子的级数。

== 分布的支集、点支集结构与球面多层分布

设 $E$ 为有限维实赋范空间，$F$ 为实赋范空间，$Omega subset E$ 为开集。支集紧的 $C^infinity$ 映射 $Omega -> F$ 构成检验函数空间 $cal(D)(Omega, F)$，其上的连续线性泛函称为 $F$ 值分布；整体空间上的速降函数空间 $cal(S)(E, F)$ 的对偶称为缓增分布。缓增分布到分布的典范嵌入连续且单射。对 $a in E$，Dirac 分布 $delta_a$ 由 $lr(chevron.l delta_a, phi chevron.r) = phi(a)$ 定义。分布 $T$ 的支集 $op("supp") T$ 是使 $T$ 在其补集上恒为零的最小闭集；缓增分布的支集与它作为分布的支集相同。$Omega$ 上的光滑映射空间按各阶导数在紧集上的上确界半范数成为局部凸空间，限制、方向导数与拉回都是连续线性算子。

光滑函数与检验函数及分布的乘法对加法、数乘与复合封闭，并与连续线性映射的复合可交换。方向导数 $partial_v$ 满足 Leibniz 法则。

#lemma[分布的 Leibniz 法则][设 $g in C^infinity(Omega, bb(R))$，$v in E$，$T in cal(D)'(Omega, F)$。则 $ partial_v (g T) = (partial_v g) T + g (partial_v T) $，并且对每个 $k in bb(N)$，$partial_v^k (g T)$ 按二项式系数展开为 $partial_v^(k-j) g$ 与 $partial_v^j T$ 之积之和。]

#proof[先在检验函数上验证一阶公式，再对 $k$ 归纳；分布情形由对偶性得到。]

取 $T = delta_a$ 得乘子求值律 $g delta_a = g(a) delta_a$ 与 $g partial_v delta_a = g(a) partial_v delta_a - (partial_v g)(a) delta_a$；特别地，在 $a$ 处为零的光滑函数零化 $delta_a$。在直线上有完整公式
$ (x - a)^m partial^k delta_a = cases((-1)^m frac(k!, (k - m)!) partial^(k - m) delta_a & "若" m <= k, 0 & "若" k < m) $。
有限多个 Dirac 分布线性无关，其有限组合的支集恰为系数非零之点。Dirac 分布的 Fourier 变换是缓增平面波 $xi mapsto e^(-2 pi i lr(chevron.l xi, x chevron.r))$，其逆变换回到 $delta_x$。若 $cal(F) u$ 的支集含于 $K$ 且速降符号 $sigma$ 在 $K$ 的邻域上等于 $1$，则以 $sigma$ 为符号的 Fourier 乘子保持 $u$ 不变。

#theorem[点支集分布的结构定理][设 $Omega subset bb(R)$ 为开集，$a in Omega$，$T in cal(D)'(Omega, F)$ 的支集含于 $lr(\{a\})$。则存在 $N in bb(N)$ 与 $c_0, dots, c_N in F$，使 $T = sum_(k=0)^N c_k delta_a^((k))$，且系数由 $c_k = (-1)^k lr(chevron.l T, tau_k chevron.r)$ 唯一确定，其中 $tau_k$ 是在 $a$ 附近等于 $1$ 的截断函数乘以 $frac((x - a)^k, k!)$。]

#proof[若检验函数在 $a$ 处直到 $N$ 阶的导数全为零，则射影消失原理给出它被 $T$ 零化；把检验函数分解为 Taylor 射影与余项，再用 Dirac 导数与归一化 Taylor 基的双正交性读出系数。]

在 $bb(R)^d$ 上，相应结论对多重指标导数 $partial^alpha delta_a$ 成立：它们线性无关、支集为 $lr(\{a\})$，且支集含于一点的缓增分布恰为其有限线性组合；一维缓增情形还等价于分布对原点处平坦的速降函数取零。

#theorem[开集乘积上的核定理][设 $Omega_1 subset E_1$、$Omega_2 subset E_2$ 为开集，$B$ 为 $cal(D)(Omega_1, bb(R))$ 与 $cal(D)(Omega_2, bb(R))$ 上的双线性泛函，且在每对紧集上受有限阶半范数控制。则存在唯一的 $K in cal(D)'(Omega_1 times Omega_2, bb(R))$，使对一切检验函数 $phi$、$psi$ 有 $lr(chevron.l K, phi (x) psi (y) chevron.r) = B(phi, psi)$。]

#proof[存在性由局部半范数界经紧集局部化得到；唯一性来自可分检验函数决定乘积空间上的分布。]

局部可积核的情形由累次积分表出，两个这样的核给出同一分布当且仅当几乎处处相等；$L^2(bb(R))$ 对角配对的核非零且支集含于对角线。

记 $cal(Z)(E)$ 为所有多项式矩为零的速降函数空间，$Psi(E)$ 为在原点处各阶导数全为零的速降函数空间，Fourier 变换给出二者的拓扑线性同构，它们的对偶分别记作 $cal(Z)'(E)$ 与 $Psi'(E)$。限制映射 $cal(S)'(E, bb(C)) -> Psi'(E)$ 是满射，其核恰为支集含于原点的缓增分布；故两个支集均避开原点的缓增分布只要在 $Psi(E)$ 上相同便相等，对 $cal(Z)'$ 的相应陈述经 Fourier 变换表述。乘以 $log(norm(xi)^2)$ 是 $Psi(E)$ 上的连续线性算子，对偶地给出 $cal(Z)'$ 上的对数 Laplace 算子。更一般地，若 $P$ 在原点之外光滑，且各阶导数在无穷远处受多项式控制、在原点附近受负幂控制，则乘以 $P$ 是 $Psi(E)$ 上的连续算子，并通过 Fourier 共轭给出 $cal(Z)'$ 上的伪微分算子；常数、缓增函数、齐次幂、对数符号与径向 Bernstein 函数都满足这一条件，而 $e^(norm(xi)^2)$ 不满足。

#definition[球面上的单层与多层分布][设 $E$ 为实内积空间，$S = lr(\{ xi in E | norm(xi) = 1 \})$。若存在球面上的分布 $U$，使 $lr(chevron.l T, phi chevron.r) = lr(chevron.l U, op("res")_S phi chevron.r)$ 对一切速降函数 $phi$ 成立，则称缓增分布 $T$ 为单层分布。记 $cal(R)$ 为分布意义下的径向导数；若存在单层分布 $U_0, dots, U_N$ 使 $T = sum_(k=0)^N cal(R)^k U_k$，则称 $T$ 为阶至多 $N$ 的多层分布。]

#theorem[球面支集分布的多层刻画][设缓增分布 $T$ 的支集含于单位球面 $S$。则存在 $N$ 使 $T$ 为阶至多 $N$ 的多层分布。并且，$T$ 为阶至多 $N$ 的多层分布，当且仅当乘以 $norm(xi)^2 - 1$ 的 $N+1$ 次幂后为零；特别地，单层分布恰为被 $norm(xi)^2 - 1$ 零化的缓增分布。]

#proof[环形截断函数的伸缩引理给出 $T$ 的有限阶射影消失性；径向 Taylor 射影延拓把检验函数分解为球面射影部分与被零化的余项，系数的唯一性由径向与球面乘积的唯一性得到。]

在频率一侧，$T$ 的 Fourier 变换为阶至多 $N$ 的多层分布，当且仅当 $(op("id") + Delta)^(N+1) T = 0$。

#example[收缩管平均与 Heaviside 分布][设 $U subset E$ 为开集，$F in C^1(U)$ 的梯度在 $U$ 上处处非零，$phi$ 为支集含于 $U$ 的连续函数，并记 $T_epsilon = lr(\{ x in U | abs(F(x)) < epsilon \})$。则当 $epsilon -> 0^+$ 时，
$ frac(1, 2 epsilon) integral_(T_epsilon) phi(x) dif x -> integral_(U inter F^(-1)(lr(\{0\}))) frac(phi(x), norm(nabla F(x))) dif mu_(n-1)(x) $，
这一极限由余面积公式的精确分解与纤维积分在零附近的连续性得到。若梯度在零点消失，如 $F(x) = x^2$，该平均发散。在 $bb(R)$ 上，Heaviside 分布 $lr(chevron.l H, phi chevron.r) = integral_0^infinity phi(t) dif t$ 满足 $H' = delta_0$。]

== 左支集分布的因果卷积、齐次分布与周期分布

设 $T$ 是直线上的复值分布。若存在 $a in bb(R)$ 使其分布支集含于 $[a, infinity)$，则称 $T$ 左支有界；这样的分布构成复线性空间 $cal(D)'_+(bb(R), bb(C))$，并自然地嵌入全直线上的分布空间。点质量 $delta_c$ 属于其中，平移算子由 $(S_tau T)(phi) = T(x mapsto phi(x + tau))$ 给出，满足 $S_(tau_1 + tau_2) = S_(tau_1) S_(tau_2)$。局部可积函数 $f$ 所确定的正则分布左支有界，当且仅当 $f$ 在某个 $(-infinity, a)$ 上几乎处处为零；若 $f, g$ 分别在 $(-infinity, a)$、$(-infinity, b)$ 上几乎处处为零，则其卷积在 $(-infinity, a + b)$ 上恒为零。

#definition[因果卷积][设 $T, S in cal(D)'_+$，其分布支集分别含于 $[a, infinity)$ 与 $[b, infinity)$。取在 $(-infinity, b - 2]$ 上为零、在 $[b - 1, infinity)$ 上为一的光滑函数 $chi_b$，令
$ (T * S)(phi) = S ( y mapsto chi_b (y) T ( x mapsto phi (x - y) ) ) . $
此定义与截断函数 $chi_b$ 的选取无关，并且 $T * S$ 的分布支集仍含于 $[a + b, infinity)$。]

#theorem[因果卷积的代数结构][因果卷积使 $cal(D)'_+$ 成为交换复代数，单位元为 $delta_0$，且 $delta_a * delta_b = delta_(a + b)$，故每个 $delta_c$ 都是可逆元。又若 $T * S = 0$，则 $T = 0$ 或 $S = 0$，即 $cal(D)'_+$ 是整环。]

#proof[支集的下有界性保证截断只改变一个有界区间上的值，结合律、交换律与截断无关性遂可逐项验证。整环性用光滑磨光核逼近：取支于 $[0, 1/(n+1)]$、质量为一的非负光滑函数 $rho_n$，则 $T * rho_n$ 是光滑函数且逐点趋于 $T$；若 $T * S = 0$，则 $(T * rho_n) * S = 0$，由此推出 $T * rho_n = 0$，再令 $n -> infinity$。]

更具体地，$T$ 与检验函数 $rho$ 的因果卷积是由光滑函数 $x mapsto T(y mapsto rho(x - y))$ 给出的正则分布；若 $rho$ 支于 $[c, infinity)$，则该函数支于 $[a + c, infinity)$。空间 $cal(D)'_+$ 带有由各固定阈值子空间诱导的局部凸 Hausdorff 归纳极限拓扑；在此拓扑下平移与左、右卷积算子均连续，且每个有界集有统一的左支界。光滑因果磨光 $T * rho_n -> T$ 在该拓扑中成立，有限阶梯函数也在其中序列稠密。

转向齐次性。设 $E$ 为有限维实赋范空间，记其维数为 $d$。对非零实数 $r$，分布的伸缩由 $(D_r^* T)(phi) = T(x mapsto phi(r^(-1) x))$ 定义，并满足 $D_(r s)^* = D_r^* D_s^*$ 与 $partial_v D_r^* T = r D_r^* partial_v T$；当 $r > 0$ 时几何拉回为 $sigma_r^* T = r^(-d) D_r^* T$。反射 $R^* T$ 与 $T(x mapsto phi(-x))$ 配对，由此得到偶部与奇部，且每个分布的偶奇分解唯一。径向欧拉算子由转置给出：$(cal(E) T)(phi) = -T(x mapsto D phi(x)(x) + d phi(x))$，在任一基下它等于 $sum_i b_i^* partial_(b_i) T$。

#definition[正齐次分布][设 $Omega subset E$ 为开集，且对一切 $r > 0$ 有 $r Omega subset Omega$。若对每个 $r > 0$ 都有 $D_r^* T = r^(d + lambda) T$，则称 $T$ 在 $Omega$ 上是 $lambda$ 次正齐次的；等价地，$sigma_r^* T = r^lambda T$。]

#theorem[欧拉齐次分布定理][开锥上的分布 $T$ 是 $lambda$ 次正齐次的，当且仅当 $cal(E) T = lambda T$。方向导数使齐次次数降低一，乘以 $mu$ 次正齐次的光滑函数使次数升高 $mu$。]

#proof[在 $r > 0$ 处对 $s mapsto (D_s^* T)(phi)$ 求导，得 $r^(-1) (D_r^* (d T + cal(E) T))(phi)$；把正齐次关系代入即得必要性，反向由沿 $r$ 积分得到。]

于是 $delta_0$ 是 $-d$ 次正齐次的偶分布，其 $k$ 阶方向导数是 $-d - k$ 次正齐次的，奇偶性为 $(-1)^k$。在一维实直线上，零次正齐次实分布恰为正、负半轴特征函数所给分布的线性组合。在非平凡有限维空间上，支于原点且零次正齐次的分布必为零。

最后考虑周期情形。周期为 $T$ 的 $d$ 维环面上的光滑函数在 $C^k$ 半范数族下构成完备的复 Fréchet 代数，并可与单位周期的情形线性同胚地等同；光滑乘法与微分算子由对偶转移到其连续对偶上。

#theorem[周期分布的傅里叶对偶][设周期分布为上述光滑函数空间上的连续复线性泛函，频率 $n$ 的傅里叶指数模记作 $e_n$，并令 $hat(u)(n) = u(e_(-n))$。光滑环面函数的傅里叶系数比 $norm(n)$ 的任意幂衰减得都快，其傅里叶级数在 Fréchet 拓扑中无条件收敛到它本身；反之，任意速降系数序列唯一确定一个光滑环面函数。周期分布的傅里叶系数至多多项式增长，恒有 $u(f) = sum_n hat(u)(-n) hat(f)(n)$，因而傅里叶系数唯一确定周期分布；一个周期分布由光滑函数给出，当且仅当其傅里叶系数速降。]

算子 $P$ 称为全局次椭圆的，如果 $P u$ 光滑总推出 $u$ 光滑；这一性质在可逆光滑指数乘子的共轭下不变。

#theorem[Greenfield–Wallach 判别法][设 $P$ 在傅里叶系数上为乘子，即 $hat(P u)(n) = sigma(n) hat(u)(n)$。则 $P$ 全局次椭圆，当且仅当 $norm(sigma(n))$ 有多项式下界。特别地，二维环面上的实向量场 $D_t + alpha D_x$ 全局次椭圆，当且仅当 $alpha$ 是非刘维尔无理数。]

== 平坦 Schwartz 函数、径向分布与缓增分布空间的结构

设 $E$ 为有限维实赋范空间，$F$ 为完备局部凸空间。记 $cal(S)(E,F)$ 为 $E$ 上取值于 $F$ 的 Schwartz 函数空间，$cal(S)'(E,F)$ 为其上的缓增分布空间；对开集 $Omega subset E$，记 $cal(D)(Omega,F)$ 为测试函数空间，$cal(D)'(Omega,F)$ 为分布空间。

#definition[平坦 Schwartz 函数与平坦零化子][设 $A subset E$。在 $A$ 上平坦的 Schwartz 函数构成子空间
$ cal(S)_A (E,F) = lr(\{ f in cal(S)(E,F) | forall n in bb(N), forall x in A, D^n f(x) = 0 \}) , $
其中 $D^n f$ 是 $f$ 的 $n$ 阶 Fréchet 导数。$cal(S)'(E,F)$ 中零化 $cal(S)_A (E,F)$ 的分布也构成子空间，记作 $cal(S)'_A (E,F)$。]

平坦子空间关于消失集反向单调，对并集取下确界；由于各阶导数连续，在 $A$ 上平坦等价于在其闭包上平坦。它是 Schwartz 拓扑下的闭子空间，沿任意方向求导以及左乘任意函数都保持平坦性；在包含 $A$ 的开集上消失、或拓扑支集与 $A$ 不交的函数都在 $A$ 上平坦。反过来，每个平坦 Schwartz 函数都可由支集与 $A$ 不交的紧支光滑函数在 Schwartz 拓扑下逼近。平坦零化子关于 $A$ 单调，并对求导与乘法封闭；支集含于 $A$ 的缓增分布必属于 $cal(S)'_A (E,F)$。

以 $bb(R)^d$ 的坐标超平面 $H_j = lr(\{ x | x_j = 0 \})$ 的并 $H$ 为例，支集落在任一闭象限内的 Schwartz 函数在 $H$ 上平坦，而按符号截断给出直积分解
$ cal(S)_H (bb(R)^d, bb(C)) tilde.equiv product_(sigma in lr(\{0,1\})^d) cal(S)_sigma , $
其中 $cal(S)_sigma$ 是支集落在闭象限 $lr(\{ x | forall j, sigma_j x_j >= 0 \})$ 内的 Schwartz 函数构成的闭子空间。

#theorem[超平面支集的结构定理][设 $E = bb(R)^(d+1)$，$H_j = lr(\{ x | x_j = 0 \})$，$T in cal(S)'(E,bb(C))$。则 $T$ 零化所有在 $H_j$ 上平坦的 Schwartz 函数，当且仅当存在 $N in bb(N)$ 与 $d$ 维缓增分布 $T_0, dots, T_N$，使
$ T = sum_(k=0)^N delta_0^((k))(x_j) times.o T_k , $
其中 $delta_0^((k))$ 是 $bb(R)$ 上原点处的 $k$ 阶 Dirac 导数，$times.o$ 表示沿第 $j$ 个坐标与其余坐标的张量积；各 $T_k$ 由 $T$ 唯一确定。]

#proof[记 $J_j^k phi$ 为 $phi$ 沿第 $j$ 个坐标求 $k$ 阶导数后限制到 $H_j$ 上所得的截面。横截求导与零点处的截断 Taylor 基双正交，故 $delta_0^((k))(x_j) times.o T_k$ 作用于 $phi$ 等于 $(-1)^k T_k (J_j^k phi)$，有限和为零时各系数皆为零。又存在有限横截阶数 $N$，使 $T$ 在所有阶数不超过 $N$ 的横截截面全为零时取零值，按 $k <= N$ 展开即得结论。]

解析方法给出对应的围道平移：若 $f$ 在带形 $bb(R) times [0,eta]$ 上全纯并一致满足 $norm(f(t + i y)) <= C (1 + t^2)^(-1)$，则
$ integral_(-infinity)^infinity f(t) dif t = integral_(-infinity)^infinity f(t + i eta) dif t , $
同一等式对 $t mapsto f(t) e^(2 pi i x t)$ 成立，多维情形在各坐标上分别平移，衰减条件取乘积型界或多项式界。在 Fourier 变换下坐标偏导与坐标乘法互换，即 $cal(F)(partial_j T) = 2 pi i x_j cal(F)(T)$；由于坐标乘法在 Schwartz 空间上有连续线性右逆，坐标乘法与坐标偏导在缓增分布空间上均为满射。

#theorem[Hermite 展开与核性][$cal(S)(bb(R)^d,bb(C))$ 是 Fréchet 空间，也是核空间。存在由一维 Hermite 函数逐坐标相乘得到的多重指标族 $Psi_alpha$（$alpha in bb(N)^d$），使每个 $f$ 都等于其 Hermite 投影的无条件收敛级数
$ f = sum_alpha chevron.l f, Psi_alpha chevron.r Psi_alpha , $
且系数由 $f$ 的有限个 Schwartz 半范数一致控制，并随 $abs(alpha)$ 快速衰减。]

#theorem[径向投影与径向分布][设 $E$ 为非平凡的有限维实内积空间。对实值测试函数 $phi$，令
$ phi^o (r) = (sigma_(d-1))^(-1) integral_(S^(d-1)) phi(r w) dif sigma(w), quad tilde(phi)(x) = phi^o (norm(x)) . $
则 $phi mapsto tilde(phi)$ 是 $cal(D)(E,bb(R))$ 上的连续线性投影，其像恰为径向测试函数空间，并且保持积分、与伸缩交换。对分布 $T$，令 $tilde(T)(phi) = T(tilde(phi))$，则 $T$ 径向当且仅当 $tilde(T) = T$。]

#proof[球面平均给出偶的紧支光滑函数，故 $tilde(phi)$ 是测试函数；只依赖范数的函数在球面平均下不变，而正交不变性保证 $tilde(phi)$ 径向。分布一侧用光滑径向磨光逼近 $phi$，即得 $T(phi) = T(tilde(phi))$。]

径向测试函数还有光滑偶分解：$phi$ 径向当且仅当存在偶测试函数 $psi$ 使 $phi(x) = psi(norm(x))$。原点处的 Dirac 分布是径向的，而它沿任何非零方向的导数都不是。

测试函数空间具有相应的局部凸结构。固定紧集 $K$ 时，$cal(D)_K (E,bb(R))$ 是 Fréchet 空间且为核空间，并连续嵌入 $cal(S)(E,bb(R))$；$cal(D)(Omega,bb(R))$ 是核的、桶状的和有界型的，其有界集恰为某个 $cal(D)_K$ 中的有界集，闭有界集是紧集。强对偶 $cal(D)'(Omega,bb(R))$ 完备且为 Suslin 空间，可分 Schwartz Fréchet 空间的强对偶同样如此。

缓增分布空间在弱 \* 拓扑下是 Lusin 空间，赋予 Borel $sigma$-代数后是标准 Borel 空间，并与 $bb(N) -> bb(R)$ Borel 同构；维数为正时它不满足第一可数性。每个缓增分布由其 Hermite 系数序列 $alpha mapsto T(Psi_alpha)$ 完全决定，该序列具有多项式增长，而任何满足多项式增长界的序列都合成一个缓增分布。实一维情形有实 Hermite 展开，$cal(S)(bb(R),bb(R))$ 可分；连续对称非负的协方差算子可经 $L^2(bb(R))$ 的内积分解。

最后，Schwartz 空间对完备射影张量积封闭：
$ cal(S)(bb(R)^m,bb(C)) hat(times.o)_pi cal(S)(bb(R)^n,bb(C)) tilde.equiv cal(S)(bb(R)^(m+n),bb(C)) , $
纯张量 $f times.o g$ 映为逐点乘积 $(x,y) mapsto f(x) g(y)$；沿任一坐标分裂可得相应的张量分解，并由此定义缓增分布的坐标切片张量积。

== 收缩磨光、二进平方函数与弹性张量

设 $E$ 为有限维实内积空间，$U subset E$ 为开集。若存在 $x_0 in E$ 与 $R > 0$，使得闭球 $overline(B)(x_0,R) subset U$，且对任意 $x in U$、$y in B(x_0,R)$ 与 $t in [0,1]$ 都有 $(1-t)x + t y in U$，则称 $U$ 关于球 $B(x_0,R)$ 星形。有界 Lipschitz 区域 $Omega$ 局部具有这一性质：在边界坐标图中，只要参数满足 $2 L b < a$，$Omega$ 与柱体的交就关于一个显式的内部球星形；由此得到 $overline(Omega)$ 的有限开覆盖以及从属于该覆盖的光滑单位分解。

#definition[收缩磨光算子][设 $rho$ 为支集在半径 $3/4$ 的闭球内的光滑径向概率核，$rho_delta (x) = delta^(-d) rho(delta^(-1)x)$。对 $0 < delta < R$ 令 $kappa_delta = 1 - delta/R$，并对支集在 $U$ 内的函数 $v$ 定义
$ S_delta v(x) = integral rho_delta (x - y) v(x_0 + kappa_delta^(-1)(y - x_0)) dif y. $
则 $S_delta v$ 是 $U$ 内的光滑试验函数。]

#theorem[收缩磨光的逼近与梯度估计][设 $U$ 关于 $B(x_0,R)$ 星形，$0 < delta < R$。若 $v in L^1(U)$，则 $integral_U norm(S_delta v - v) dif x -> 0$，并且 $S_delta v$ 在 $U$ 上依测度收敛于 $v$。若 $|v| <= M$ 几乎处处成立，则 $norm(S_delta v) <= M$ 且 $norm(nabla S_delta v) <= delta^(-1) M integral norm(nabla rho)$；若 $v$ 的零延拓是常数为 $C$ 的 $gamma$-Hölder 函数，则 $norm(nabla S_delta v) <= (delta^(gamma-1) / kappa_delta^gamma) C integral norm(nabla rho)$。对 $u in W_0^(1,p)(U)$ 恒有 $nabla(S_delta u) = kappa_delta^(-1) S_delta(nabla u)$。]
#proof[把 $U$ 以 $x_0$ 为中心按因子 $kappa_delta$ 收缩，所得集合仍留在 $U$ 内并留出宽度为 $r delta$ 的内部余量，再作通常的磨光逼近即可。梯度公式由变量替换与求导得到，Hölder 情形的界来自零延拓的 Hölder 估计。]

此外，对 $[0,infinity)$ 上凸且单调并满足 $Phi(0)=0$ 的 $Phi$，有逐点 Jensen 不等式 $Phi(norm(S_delta v(x))) <= S_delta(w)(x)$，其中 $w(z) = Phi(norm(v(z)))$。若 $u in W_0^(1,p)(Omega)$ 与一个在 $overline(Omega)$ 上连续的函数 $g$ 几乎处处相等，则 $g$ 在 $partial Omega$ 上为零。

二进立方体是形如 $Q_(k,m) = product_i [m_i 2^(-k), (m_i+1)2^(-k))$ 的半开立方体，其子立方体由上一层按各坐标二等分得到；一维情形即区间 $[a 2^(-ell), (a+1)2^(-ell))$，原点处的区间 $[0,2^(-k))$ 与壳层 $[2^(-k), 2^(-(k-1)))$ 是其中的基本例子。

#definition[二进鞅差与二进平方函数][设 $f$ 在每个二进立方体上可积。对二进立方体 $Q$，令 $Delta_Q f$ 为 $f$ 在 $Q$ 的各子立方体上的平均值与在 $Q$ 上的平均值之差。记 $cal(D)(Q_0)$ 为含于 $Q_0$ 的全体二进立方体，二进平方函数定义为
$ S_(Q_0) f(x) = lr(( sum_(Q in cal(D)(Q_0)) abs(Delta_Q f(x))^2 ))^(1/2). $
]

在弹性力学部分，$norm(dot)$ 表示 Frobenius 范数，$lr(chevron.l A, B chevron.r)$ 表示相应内积。三维与二维的 Voigt 表示分别给出对称矩阵与 $bb(R)^6$、$bb(R)^3$ 之间的线性同构，并保持内积；在平面情形，应力与工程应变的旋转矩阵由 Reuter 对角矩阵共轭，并互为转置取负。刚度与柔度矩阵在坐标架旋转下保持互逆，二维正交各向异性刚度对一切角度不变当且仅当两个主模量相等且 $2 c_33 = c_11 - c_12$；平面应力的各向同性刚度则对所有角度不变。

#definition[Walpole 投影与各向同性张量][设 $d >= 1$。对实方阵 $A$ 令 $"dev"(A) = A - d^(-1) op("tr")(A) 1$，并令 $cal(J)$ 为恒等矩阵与自身的张量积除以 $d$，$cal(K) = cal(I) - cal(J)$，其中 $cal(I)$ 为四阶对称恒等张量。则 $cal(J)$ 与 $cal(K)$ 分别把对称矩阵投到球形部分与偏量部分，且 $norm(A)^2 = d^(-1) op("tr")(A)^2 + norm("dev"(A))^2$。形如 $a cal(J) + b cal(K)$ 的四阶张量称为各向同性张量，取 $a = d kappa$、$b = 2 mu$ 即得各向同性线弹性刚度。]

设 $f$ 在正象限上置换等变。若对称矩阵 $U$ 谱分解为 $U = Q^top op("diag")(v) Q$，则 $Phi(U) = Q^top op("diag")(f(v)) Q$ 定义了正定对称矩阵锥上的各向同性张量函数，且由 $f$ 唯一确定。

#theorem[各向同性张量函数的单调性等价][设 $f$ 在正象限上置换等变，$Phi$ 为其诱导的张量函数。则 $Phi$ 在正定对称矩阵锥上关于 Frobenius 内积单调，当且仅当 $f$ 在正象限上关于欧氏内积单调。若 $Phi$ 在该锥上为 $C^1$，则相应的强单调性也彼此等价。]
#proof[正交共轭保持 Frobenius 内积，并在对角矩阵上化为欧氏内积；把两个正定矩阵同时对角化即可把矩阵不等式化为向量不等式，反向则取对角矩阵。强单调性的情形对导数作同样处理。]

若 $f$ 是正象限上某个 $C^2$ 势的梯度，则其 Jacobi 矩阵处处对称，且 $f$ 单调当且仅当这些 Jacobi 矩阵半正定。

各向同性弹性静力 Green 张量的 Fourier 符号 $hat(Gamma)_0(xi)$ 是零次齐次的偶函数，按 Walpole 投影分解为局部各向同性部分与非局部部分；它把 $xi$ 与自身的张量积映为其 $d lambda_J$ 倍，把横向剪切模态映为其 $(2 mu_0)^(-1)$ 倍，并在 $kappa_0, mu_0 > 0$ 时半正定。声张量 $Q(D,n)_(i k) = sum_(j,l) n_j D_(i j k l) n_l$ 满足 Legendre–Hadamard 恒等式 $v^top Q(D,n) v = lr(chevron.l v times n, D : (v times n) chevron.r)$。以 $J_2$ 偏量不变量定义的 von Mises 屈服函数给出关联塑性，其径向返回映射满足 Karush–Kuhn–Tucker 互补条件与耗散恒等式 $lr(chevron.l sigma, Delta epsilon^p chevron.r) = Delta gamma sigma_y$，相应的切线刚度无条件半正定。

#theorem[单块 Biot 变分问题的适定性][设 $U$、$Q$ 为完备实 Hilbert 空间，$m_U$、$a_E$、$m_P$、$a_D$ 为连续双线性形式，$b$ 为耦合形式，$rho, S_epsilon >= 0$，$tau > 0$。若 $a_E$ 与 $a_D$ 强制，$m_U$ 与 $m_P$ 半正定，则
$ A((u,p),(v,q)) = frac(rho, tau^2) m_U(u,v) + a_E(u,v) - alpha b(v,p) + alpha b(u,q) + S_epsilon m_P(p,q) + tau a_D(p,q) $
是强制形式，因而对每个连续线性泛函 $ell$ 存在唯一的 $x$ 满足 $A(x,y) = ell(y)$，并且 $norm(x) <= c^(-1) norm(ell)$，其中 $c$ 为强制常数。在不可渗透且不可压缩的极限 $S_epsilon = 0$、$a_D = 0$ 下，加入压力稳定项 $beta a_"stab"(p,q)$（$beta > 0$）可恢复强制性。]
#proof[反对称耦合项在对角线上相消，$A(x,x)$ 由质量、弹性与扩散三项控制；应用 Lax–Milgram 定理即得唯一可解性与稳定性估计。]

该单块形式与含二阶固体惯性、一阶流体储量的后向 Euler 时间步等价。

== 电磁向量分析与椭圆边值问题的边界连续性

梯度、散度与旋度由坐标偏导数定义，满足莱布尼茨法则，二阶连续可微时有 $nabla times (nabla phi) = 0$、$nabla dot (nabla times u) = 0$。余子式恒等式 $M((M^T u) times (M^T v)) = op("det")(M)(u times v)$ 给出叉积在坐标变换下的反变变换律。旋度可按分布意义理解，相应的空间记作 $H("curl"; Omega)$，其切向边界迹为 $nu times E$。

#definition[时谐麦克斯韦方程组][设 $epsilon, mu : bb(R)^3 -> bb(C)^(3 times 3)$ 为复材料张量，$omega in bb(R)$，$J$ 为复向量场。称可微向量场 $E, H$ 在 $Omega$ 上满足时谐麦克斯韦方程组，若
$ nabla times E = i omega mu H, quad nabla times H = -i omega epsilon E + J. $
对实材料 $(epsilon, mu, sigma)$，复相对介电常数取为 $epsilon_r = epsilon + frac(i, omega) sigma$。]

#proposition[横平面波][设 $norm(d)_2 = 1$ 且 $d dot P = 0$。则 $E(x) = e^(i omega d dot x) P$ 与 $H(x) = e^(i omega d dot x) (d times P)$ 满足 $nabla times E = i omega H$ 与 $nabla times H = -i omega E$，从而在任何开集上求解自由空间的时谐麦克斯韦方程组。]

静电偶极子核 $K(x) = -frac(1, 4 pi norm(x)^3)(I - 3 P_x)$ 由沿 $x$ 的正交投影 $P_x$ 给出；它在垂直超平面上取特征值 $1$、在 $x$ 的直线上取特征值 $-2$，并具有负三次齐次性与正交等变性。

#theorem[皮奥拉变换与场方程的不变性][设 $F : bb(R)^3 -> bb(R)^3$ 为二阶连续可微的微分同胚，记 $M = D F^(-1)$，$x = F^(-1)(tilde(x))$。对协变拉回场 $tilde(u)(tilde(x)) = M(x)^T u(x)$ 有
$ tilde(nabla) times tilde(u)(tilde(x)) = frac(1, op("det")(M(x))) M(x) (nabla times u)(x). $
于是在电流的推前 $tilde(J) = op("det")(M)^(-1) M J$ 与材料张量的推前 $tilde(gamma) = op("det")(M)^(-1) M gamma M^T$ 之下，时谐麦克斯韦方程组在双射坐标变换下双向保持。]

#proof[由施瓦茨引理，$M^T$ 的各列无旋；把余子式恒等式逐列作用于 $nabla times u$ 即得所求恒等式，仿射情形与仅假设列无旋的逐点形式同此论证。]

沿参数曲面拉回向量场对应的 $1$-形式，其外微分给出旋度的通量，由此得到矩形、球带、球冠与圆环上的开尔文–斯托克斯公式。径向吹胀 $F_(a,b)(y) = (a + b norm(y)) hat(y)$ 把球壳双射到球壳，并保持材料推前的一致椭圆性。

设 $Omega subset bb(R)^n$ 为有界开集。零边值类 $W_0^(1,p)(Omega, mu)$ 的元素若有一个在 $overline(Omega)$ 上连续、在 $Omega$ 外为零的代表，则该代表在全空间上连续且唯一；反之亦然。形式伴随 $a^* = a^T$ 保持一致椭圆性与强可测性，并给出原始问题与伴随问题的格林对偶；低维与一维情形有带一致先验常数的可解性，右端逐点有序时连续代表也逐点有序。

对非散度型算子 $cal(L)_(a,b,0)$，障碍函数在 $Omega$ 内二阶连续可微、在 $overline(Omega)$ 上连续、在边界点 $xi$ 处为零而在他处为正，并满足 $cal(L)_(a,b,0) w <= 0$。凸开集的每个边界点容许任意半径的外球，由此得到径向负幂障碍；局部外锥条件下有角指数型的锥障碍。扎伦巴二分法断言：去心球在球心处存在超调和障碍函数，当且仅当 $n <= 1$。

#definition[外测度密度与维纳容量条件][设 $mu$ 为度量空间 $X$ 上的测度。称 $Omega$ 在 $x_0$ 处具有参数 $(theta_0, R_0)$ 的外测度密度，若 $theta_0, R_0 > 0$ 且对一切 $0 < R <= R_0$ 有 $theta_0 mu(B_R(x_0)) <= mu(B_R(x_0) without Omega)$；对每个边界点都成立时称为一致外测度密度。变分狄利克雷 $2$-容量 $"cap"_2(K, U)$ 是所有在 $K$ 上不小于 $1$ 的光滑紧支试验函数的能量下确界。称 $Omega$ 在 $x_0$ 处满足维纳条件，若归一化的二进容量级数发散。]

欧氏开集满足一致利普希茨边界条件时，具有一致外测度密度，并有内部软木螺旋球、两侧一致的球体积界与边界环带体积的线性上界。

#theorem[边界整体连续性与赫尔德正则性][设 $Omega subset bb(R)^n$（$n >= 1$）为具有一致外测度密度的有界开集；设 $a$ 为可测的一致椭圆矩阵场，$c$ 为有界非正函数，$f in L^r(Omega, mu)$，其中 $r > max(1, n/2)$。则狄利克雷问题 $-op("div")(a nabla u) + c u = f$ 有唯一弱解 $u in W_0^(1,2)(Omega, mu)$，它有唯一的连续零边值代表 $u_c$，后者在 $bb(R)^n$ 上整体赫尔德连续，并满足 $W_0^(1,2)$ 范数与 $C(overline(Omega))$ 范数的先验估计以及对右端的利普希茨稳定性。]

#proof[把零阶项并入右端化为纯主部方程；庞加莱强制性给出 $W_0^(1,2)$ 估计，内部的德乔治–纳什–莫泽理论给出球上的振幅衰减。再将非负截断零延拓、并把系数在 $Omega$ 外取为 $lambda I$，得到球上的整体弱下解，由外测度密度驱动的边界振幅收缩与幂次衰减，把几乎处处估计升级为连续代表的整体赫尔德估计。]

#theorem[维纳判据与边界正则性的算子无关性][设 $dim E >= 3$，$Omega subset E$ 为有界开集，$x_0 in partial Omega$。则 $x_0$ 处存在拉普拉斯算子的佩龙障碍函数，当且仅当 $Omega$ 在 $x_0$ 处满足维纳容量条件；对任意对称、可测、一致椭圆的矩阵场 $a$，$x_0$ 是 $-op("div")(a nabla dot)$ 的正则边界点，当且仅当同一容量条件成立。]

因此边界正则性独立于一致椭圆的对称系数，外测度密度推出维纳条件，故有界利普希茨域与外锥域的每个边界点都正则；证明依赖容量势、能量与容量的恒等式、平衡测度与格林势的定量界。条件的尖锐性同样清楚：维数不小于 $3$ 时单点容量为零，去心球的球心不正则，一维中则正则；内裂缝 $(0,1) union (1,2)$ 在 $1$ 处不满足外测度密度；若 $2 r < n$，单位球上不存在从 $L^r$ 到 $C(overline(B)_1)$ 的一致估计。

== 椭圆边值系统的变分与函数空间基础

设 $E$ 为实 Hilbert 空间，$a$ 为其上的连续双线性型，$gamma : E -> T$ 为到实 Banach 空间 $T$ 的连续线性满射。记 $E_0 = op("ker") gamma$，并设 $a$ 在 $E_0$ 上强制，即存在 $c_0 > 0$ 使 $a(v_0, v_0) >= c_0 norm(v_0)^2$ 对一切 $v_0 in E_0$ 成立。

#definition[调和子空间与调和提升][向量 $u in E$ 称为 $a$-调和的，若对一切 $v_0 in E_0$ 有 $a(u, v_0) = 0$；全体 $a$-调和向量构成闭子空间 $cal(H)_a$。由 Lax–Milgram 定理，存在唯一的连续线性投影 $P_0 : E -> E_0$ 使 $a(P_0 w, v_0) = a(w, v_0)$；其补投影 $Pi_a = "id" - P_0$ 以 $cal(H)_a$ 为像、以 $E_0$ 为核。]

#theorem[Dirichlet–Neumann 算子][在上述假设下 $E = cal(H)_a plus.o E_0$ 是拓扑直和，$Pi_a$ 经 $gamma$ 下降为连续线性右逆 $H_(a,gamma) : T -> E$。若 $w in E$ 满足 $gamma w = phi$，则 $norm(H_(a,gamma) phi - w) <= norm(a)/c_0 norm(w)$。对任意 $phi in T$ 与 $E_0$ 上的连续线性泛函 $ell$，边值问题 $gamma u = phi$、$a(u, v_0) = ell(v_0)$ 有唯一解。定义 $Lambda_(a,gamma) : T -> T^*$ 为 $(Lambda_(a,gamma) phi)(psi) = a(H_(a,gamma) phi, v)$，其中 $gamma v = psi$；此定义与延拓 $v$ 的选取无关。]

#proof[强制性与 Lax–Milgram 定理给出 $P_0$ 的存在、唯一与连续性，投影的幂等性给出直和分解；右逆性质由 $gamma$ 的满射性得到，逼近界是同一估计的直接推论。Green 恒等式 $(Lambda_(a,gamma) phi)(gamma v) = a(H_(a,gamma) phi, v)$ 说明该算子与延拓无关。]

当 $a$ 对称时，$Lambda_(a,gamma)$ 也对称，且调和提升在所有同迹延拓中极小化能量，取等号仅当它就是该提升；转置形式满足 $(Lambda_(a^T,gamma) psi)(phi) = (Lambda_(a,gamma) phi)(psi)$。若 $a$ 在整个 $E$ 上强制，则 $c norm(phi)^2 <= norm(gamma)^2 (Lambda_(a,gamma) phi)(phi)$，因而 Dirichlet–Neumann 形式无条件强制。把 $Lambda_(a,gamma) + b$ 的强制性与 Lax–Milgram 定理结合，即得耦合 Robin 与非齐次 Neumann 问题的唯一可解性。转向区域情形。坐标分裂等距把 $bb(R)^d$ 与 $bb(R) times bb(R)^(d-1)$ 等同并保持体积，Lipschitz 区域在该模型表述下仍为 Lipschitz 区域；有界开凸集与正交盒自动是有界 Lipschitz 区域，无界半空间则不是。

#theorem[分数阶迹与提升][设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域。边界迹 $W^(1,2)(Omega) -> L^2(partial Omega)$ 的值域含于 $H^(1/2)(partial Omega)$ 且连续，其核恰为 $W^(1,2)_0(Omega)$。当 $d >= 2$ 时存在有界右逆 $H^(1/2)(partial Omega) -> W^(1,2)(Omega)$，向量值情形同样成立。对任意阶 $k$，存在保迹的连续线性幂等投影 $W^(k+1,2)(Omega) -> W^(k+1,2)(Omega)$，其像为迹核的 Hilbert 补。]

#proof[模型半空间上的 Gagliardo–Slobodeckij 半范数可写成乘积型积分，再用二进壳层分解控制奇异核；右逆由紧支磨光核的 $C^1$ 延拓给出。局部化到边界图卡后用有限光滑单位分解粘合，高阶情形由 Hilbert 空间嵌入与正交分解得到。]

在有界 Lipschitz 区域上，$W^(m,2)(Omega) -> W^(k,2)(Omega)$（$k < m$）是紧嵌入，部分边界迹的核给出闭的混合 Dirichlet 空间。

记 $epsilon(u) = (nabla u + (nabla u)^T)/2$ 为对称应变。全空间上有 $norm(nabla v)^2 <= 2 norm(epsilon(v))^2$。为把它限制到弯曲边界，对 $L$-Lipschitz 图 $t = phi(y)$ 引入光滑正则化距离 $delta$，满足 $2/3 (phi(y) - t) <= delta(t, y) <= 2 (phi(y) - t)$ 且 $norm(nabla delta) <= 2 + 2L$。沿纤维的反射延拓保持应变，误差由一维 Hardy 不等式控制，由此得到光滑上图上的 Korn 估计。

#theorem[Korn 不等式][设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域。则存在只依赖于 $Omega$ 的 $C > 0$，使 $norm(u)_(H^1) <= C (norm(epsilon(u))_(L^2) + norm(u)_(L^2))$ 对一切 $u in H^1(Omega; bb(R)^d)$ 成立。若 $Omega$ 连通且 $Gamma_D subset partial Omega$ 具有正的 $(d-1)$ 维表面测度，则对一切 $u in H^1_(Gamma_D)(Omega; bb(R)^d)$ 有 $norm(u)_(H^1) <= C norm(epsilon(u))_(L^2)$。]

#proof[光滑上图上的估计经边界图卡与单位分解局部化到区域上，全空间不等式处理内部支集，再配合 Rellich–Kondrachov 紧性作反证。第二式由第一式、迹的提升与 Poincaré 型论证得到。]

夹持条件不可去：纯 Neumann 情形下非零刚体平移属于应变算子的核，$d >= 2$ 时斜对称线性位移场给出 $norm(nabla u)$ 不受 $norm(epsilon(u))$ 控制的反例。

散度方程的求解依赖 Bogovskii 算子。其核由紧区间上的双线性算子 $A(f, w)$ 反对称化得到，即 $B_w f = A(f, w) - A(w, f)$，并满足精确恒等式 $op("div") B_w f = f integral w - w integral f$。

#theorem[散度右逆与 Stokes 适定性][设 $Omega subset bb(R)^d$ 为连通有界 Lipschitz 区域。则存在连续线性右逆 $B : L^2_0(Omega) -> H^1_0(Omega; bb(R)^d)$ 使 $op("div") B f = f$，并有各阶 $W^(k,2)_0(Omega) -> H^(k+1)_0(Omega; bb(R)^d)$ 的版本。于是压力–散度耦合形式满足 Babuška–Brezzi inf–sup 条件，且 $C norm(p)_(L^2) <= norm(nabla p)_(H^(-1))$ 对一切 $p in L^2_0(Omega)$ 成立。对任意 $nu > 0$、$f in L^2$ 与 $g in L^2_0$，齐次 Dirichlet Stokes 问题有唯一弱解 $(u, p) in H^1_0 times L^2_0$，并满足 $H^1 times L^2$ 稳定性；在 $C^(k+2,gamma)$ 区域上解具有 $H^(k+2) times H^(k+1)$ 正则性。]

#proof[在关于开球星形的区域上，反对称核配合磨光核的加权 Fourier–Sobolev 估计给出 $H^k -> H^(k+1)$ 估计与余项的 $L^2$ 界；再用有限星形开覆盖、光滑单位分解与连通性图上的质量转移粘合为全局右逆。inf–sup 条件与负范数不等式由右逆直接推出，再由鞍点问题理论得到解的存在唯一与稳定性，高阶正则性由局部模型估计迭代得到。]

零均值条件与连通性都不可去：常数函数与非连通区域上两个分支的示性函数之差均不在散度算子的值域中。若存在净散度通量非零的出流场，则无需零均值约束的混合出流压力形式仍满足 inf–sup 条件。

最后考虑各向同性线性弹性；梯度与各向同性弹性双线性型在正交变换下不变。

#theorem[混合边值线性弹性][设 $mu > 0$ 且 $2 mu + d lambda > 0$。在连通有界 Lipschitz 区域上，各向同性 Hooke–Lamé 双线性型在 $H^1_(Gamma_D)(Omega; bb(R)^d)$ 上强制，齐次与非齐次混合 Dirichlet–Neumann 边值问题有唯一弱解，并具有只依赖于区域、夹持集与材料参数的稳定性估计。若区域为 $C^(k+2,gamma)$ 的，则弱解具有 $H^(k+2)$ 正则性。]

#proof[在 $H^1_0$ 上有恒等式 $2 norm(epsilon(u))^2 = norm(nabla u)^2 + norm(op("div") u)^2$，结合夹持第一 Korn 不等式得到强制性，再用 Lax–Milgram 定理得到齐次问题的适定性，非齐次情形先提升边界数据。高阶正则性由展平的 Lamé 模型在原点的局部 $H^2$ 估计以及内部球与边界图卡上的逐阶提升得到。]

== 椭圆边值系统的高阶正则性

设 $cal(A) : M_(I times J)(bb(R)) -> M_(I times J)(bb(R))$ 为线性映射，代表一个常系数二阶偏微分系统的主部。对空间余向量 $xi$ 与极化 $eta$，记 $xi times.o eta$ 为它们的秩一外积，$lr(chevron.l P, Q chevron.r)_"F"$ 为 Frobenius 内积；由 $norm(xi times.o eta)^2 = norm(xi)^2 norm(eta)^2$ 可知该外积的范数是分离的。$cal(A)$ 在 $xi$ 处的声学主象征 $L_(cal(A))(xi)$ 由恒等式

$ lr(chevron.l zeta, L_(cal(A))(xi) eta chevron.r) = lr(chevron.l xi times.o zeta, cal(A)(xi times.o eta) chevron.r)_"F" $

唯一确定。

#definition[椭圆性层级][称 $cal(A)$ 为 $kappa$-强椭圆的，若 $kappa > 0$ 且对一切 $P$ 有 $kappa norm(P)^2 <= lr(chevron.l P, cal(A) P chevron.r)_"F"$。称其为 $kappa$-Legendre–Hadamard 椭圆的，若对一切 $xi$、$eta$ 有 $kappa norm(xi)^2 norm(eta)^2 <= lr(chevron.l xi times.o eta, cal(A)(xi times.o eta) chevron.r)_"F"$。称其为 Petrovskii 椭圆的，若对每个 $xi != 0$ 矩阵 $L_(cal(A))(xi)$ 可逆。存在这样的 $kappa$ 时省略前缀。]

#theorem[椭圆性层级与各向同性 Lamé 阈值][$kappa$-强椭圆蕴含 $kappa$-Legendre–Hadamard 椭圆，后者又蕴含 Petrovskii 椭圆；在 Legendre–Hadamard 假设下还有 $norm(L_(cal(A))(xi)^(-1) eta) <= norm(eta) / (kappa norm(xi)^2)$（$xi != 0$）。设空间维数至少为二，$cal(D)_(lambda, mu)(P) = mu P + (lambda + mu) op("tr")(P) I$ 为梯度-散度型各向同性 Navier–Lamé 张量，$cal(C)_(lambda, mu)(P) = lambda op("tr")(P) I + mu (P + P^top)$ 为对称应变型张量。则二者为 Legendre–Hadamard 椭圆当且仅当 $mu > 0$ 且 $lambda + 2 mu > 0$，为 Petrovskii 椭圆当且仅当 $mu != 0$ 且 $lambda + 2 mu != 0$；$cal(D)_(lambda, mu)$ 强椭圆当且仅当 $mu > 0$ 且 $mu + |I|(lambda + mu) > 0$，而 $cal(C)_(lambda, mu)$ 从不强椭圆。]

#proof[前两个蕴含只需把 $P$ 取成秩一矩阵；逆象征的界由对偶的下界 $norm(L_(cal(A))(xi) eta) >= kappa norm(xi)^2 norm(eta)$ 得到。Lamé 情形的阈值来自主象征 $mu norm(xi)^2 I + (lambda + mu)(xi times.o xi)$ 的显式分解及其逆矩阵。]

边界上的定性由一阶常微分方程组 $partial_t w = A w$（$t >= 0$）决定。称有界算子 $A$ 谱双曲，若其特征多项式没有实部为零的复根；此时 $A$ 的稳定子空间与不稳定子空间都是 $A$-不变的，二者给出直和分解，沿该分解的典范 Riesz 投影满足向前与向后的指数二分估计。稳定子空间可等价地刻画为渐近衰减、向前轨道有界、投影的不动点以及在 $[0, infinity)$ 上的指数衰减。边界算子 $B$ 与 $A$ 满足 Shapiro–Lopatinskii 条件，若 $B$ 限制到稳定子空间上是双射；此时该限制给出 $G$ 与稳定子空间的连续线性同构，边值问题在稳定方向唯一可解。二阶方程 $w'' = R^2 w$ 通过伴随算子化为一阶形式，$R$ 的特征根全在右半平面时 $R$ 可逆。

#example[半平面 Dirac 符号][取切向符号 $A_D(xi)(u, v) = (-xi u, xi v)$ 与对角迹 $B_+(u, v) = u + v$。$A_D(xi)$ 的特征值为 $plus.minus xi$，故 $xi != 0$ 时它谱双曲，其稳定子空间由 $xi$ 的符号确定为一坐标轴，Shapiro–Lopatinskii 条件即化为迹算子在该坐标轴上不消失。]

非线性和乘积项由 Sobolev 代数控制。

#theorem[超临界 Sobolev 代数与 Moser 叠加][设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域，$d < 2m$ 且 $k <= m$。则逐点乘法唯一地实现为有界双线性映射 $W^(m,2)(Omega) times W^(k,2)(Omega) -> W^(k,2)(Omega)$；特别地 $W^(m,2)(Omega)$ 是 Banach 代数，正整数次幂与逐分量乘法均封闭。若 $F in C^(m+1)(bb(R)^N, bb(R))$ 且 $F(0) = 0$，则 $u |-> F(u)$ 把 $W^(m,2)(Omega)^N$ 的每个有界球映入 $W^(m,2)(Omega)$，并在该球上 Lipschitz 连续。]

#proof[用线性等距同构把问题搬运到欧氏球上的光滑稠密逼近，再以临界与次临界的 Sobolev 嵌入配合多重线性 Hölder 指数分配完成归纳。]

常数乘法、有界光滑乘法、欧氏球上的乘积与叠加等基例，以及 $W_0^(m,2)(Omega)$ 上带显式常数的乘法估计均已单独建立。条件 $d < 2m$ 是尖锐的：一维、零阶时单位区间上的逐点乘法不封闭。

边界附近的几何由 Nitsche 的图上反射处理。设 $phi : E -> bb(R)$ 全局 $L$-Lipschitz，$G = lr(\{ (t, y) in bb(R) times E | t > phi(y) \})$ 为其上图。

#lemma[Nitsche 上图 Korn 不等式][存在只依赖于 $L$ 与 $phi$ 的常数 $C > 0$，使每个紧支 $C^1$ 向量场 $w$ 的梯度的 $L^2(G)$ 范数由其对称梯度的 $L^2(G)$ 范数控制。]

#proof[构造位于图像下方的 $C^2$ 正则化竖直距离函数，借其梯度把 $w$ 沿图像作保持应变的反射延拓到全空间，再对延拓场应用全空间的 Korn 不等式。]

对平直半空间，这一构造退化为两项反射算子 $N_(a, b)$（$a + b = 1$），它是 $W^(1,2)$ 上的连续线性延拓；$W^(k,2)$ 中有限正则 $C^k$ 乘法的唯一实现为其高阶版本。

变分基础同样齐备：部分 Dirichlet 子空间 $H^1(Omega, Gamma)$ 在 $W^(1,2)(Omega)$ 中闭且完备，嵌入 $W^(1,2)(Omega) arrow.r.hook L^2(Omega)$ 紧；当 $Gamma$ 的边界测度为正时，Dirichlet 能量在 $H^1(Omega, Gamma)$ 上强制，边界平均增强型能量在全空间上强制，而 $Gamma = emptyset$ 时两种强制性都失效。迹算子 $W^(1,2)(Omega) -> L^2(partial Omega)$ 紧，迹的 $q = 2 + 1/(2d)$ 次幂可积，零边界平均的 Neumann 弱解有全局 $L^infinity$ 界。

#theorem[混合边界的高阶正则性][设 $Omega subset bb(R)^d$（$d >= 2$）为有界 $C^(k+2,gamma)$ 区域，边界分为不相交的 Dirichlet 部分 $Gamma_D$ 与 Neumann 部分 $Gamma_N$。若 $u in H^1(Omega; bb(R)^d)$ 是混合边界 Navier–Lamé 系统的弱解，则 $u in H^(k+2)(Omega; bb(R)^d)$ 并满足 Agmon–Douglis–Nirenberg 型位移估计；对混合 Dirichlet–Neumann 的 Stokes 系统，速度与压力分别提升到 $H^(k+2)$ 与 $H^(k+1)$。]

#proof[先在平直化模型区域上用切向差商与法向导数恢复建立 $H^2$ 基例，并对阶数归纳得到 $W^(1,2) -> W^(m+2,2)$；再在局部图卡上用剪切微分同胚把解拉回半空间，结合截断交换子与 Sobolev 拼接得到整体估计。Stokes 情形另需半空间上因果 Fourier 乘子给出的 Bogovskii 右逆来控制压力。]

二维壳弹性张量的二次型在对称矩阵 $T$ 上有精确分解 $frac(4 lambda mu, lambda + 2 mu) op("tr")(I^(-1) T)^2 + 4 mu op("tr")((I^(-1) T)^2)$，故当 $lambda >= 0$、$mu > 0$ 时逐点非负，并在紧集上一致椭圆。

== 向量值 Sobolev 空间、应变与紧性基础

设 $Omega subset.eq bb(R)^d$ 为开集。对每个非负整数 $k$，记 $H^k(Omega; bb(R)^d) = (W^{k,2}(Omega))^d$，其范数取欧氏 $ell^2$ 乘积范数；相应的零边值空间记作 $H_0^k(Omega; bb(R)^d)$，而 $H_0^1(Omega; bb(R)^d)$ 到 $H^1(Omega; bb(R)^d)$ 的典范包含是等距的。当 $k <= m$ 时，由各分量上的降阶嵌入可得到连续线性的嵌入 $H^m(Omega; bb(R)^d) -> H^k(Omega; bb(R)^d)$，它同时把 $H_0^m$ 送入 $H_0^k$。值映射 $H^1(Omega; bb(R)^d) -> L^2(Omega; bb(R)^d)$ 也是连续线性的。此外记 $L_0^2(Omega)$ 为积分消失的平方可积函数所成的子空间。

#definition[弱微分算子与对称应变][
对 $u in H^1(Omega; bb(R)^d)$，弱梯度 $nabla u in L^2(Omega; bb(R)^{d times d})$ 的分量为 $(nabla u)_(i j) = partial_j u_i$，弱散度为 $op("div") u = sum_i partial_i u_i in L^2(Omega)$，线性化对称应变 $epsilon.alt(u)$ 的分量为
$ epsilon.alt(u)_(i j) = frac(1, 2) (partial_j u_i + partial_i u_j) . $
这些算子都是连续线性的，并可限制到 $H_0^1(Omega; bb(R)^d)$ 上。
]

各向同性线弹性的 Hooke–Lamé 双线性形式定义为
$ a_(mu, lambda)(u, v) = 2 mu lr(chevron.l epsilon.alt(u), epsilon.alt(v) chevron.r) + lambda lr(chevron.l op("div") u, op("div") v chevron.r) , $
其中内积取 $L^2$ 内积。它是 $H^1(Omega; bb(R)^d)$ 上的连续双线性形式。在测度有限的区域上，常值向量场 $v in bb(R)^d$ 可看作 $H^1(Omega; bb(R)^d)$ 中的刚性平移场，其应变与散度均为零。

#theorem[Hooke–Lamé 形式的热力学强制性][
若 $mu > 0$ 且 $2 mu + d lambda > 0$，则对一切 $u in H^1(Omega; bb(R)^d)$ 有
$ op("min")(2 mu, 2 mu + d lambda) norm(epsilon.alt(u))^2 <= a_(mu, lambda)(u, u) . $
]
#proof[
把应变分解为球部与无迹部分，逐点比较 $norm(epsilon.alt(u))^2$ 与 $abs(op("div") u)^2$，再对 $Omega$ 积分即可。
]

#theorem[向量值 Poincaré 不等式与高阶紧性][
设 $Omega$ 有界。则存在 $C > 0$，使对一切 $u in H_0^1(Omega; bb(R)^d)$ 有 $C norm(u)^2 <= norm(nabla u)^2$。若此外 $Omega$ 在某个仿射等距下变为 Lipschitz 区域，则当 $k < m$ 时降阶嵌入 $H^m(Omega; bb(R)^d) -> H^k(Omega; bb(R)^d)$ 是紧算子；标量与零边值情形同样成立。
]
#proof[
Poincaré 不等式由各分量上的标量不等式相加得到。紧性则先在 Lipschitz 区域上对标量空间证明，再逐分量推广。
]

等阶的情形不可能紧：在任意正维数 $d$ 下，$L^2(B(0, 1))$ 上的恒等算子都不是紧算子。

在全空间上，对有限维实内积空间上的连续线性算子 $A$，记其对称部分为 $frac(1, 2)(A + A^*)$，并以对一组标准正交基求和的方式定义其 Hilbert–Schmidt 范数的平方；这一数量与标准正交基的选取无关。

#theorem[全空间 Korn 第一不等式][
若 $f : bb(R)^d -> bb(R)^d$ 是具有紧支集的全局 Lipschitz 向量场，且几乎处处有 Fréchet 导数 $D f$，则
$ integral_(bb(R)^d) norm(D f)_"HS"^2 dif x <= 2 integral_(bb(R)^d) norm(frac(1, 2)(D f + (D f)^*))_"HS"^2 dif x . $
]
#proof[
先对光滑的紧支集向量场逐点展开 Hilbert–Schmidt 范数并估计反对称部分，再用磨光逼近与弱下半连续性过渡到 Lipschitz 情形。
]

在展平的半空间上，可以对弱解作切向微分：与法向坐标无关的微分保持原方程，而沿切向的微分给出相应的切向方程。在局部化的 $C^{k+2}$ 边界坐标卡上，取嵌套的截断函数 $eta_1 prec eta_2$，则剪切黏性项与截断函数的梯度之间有精确的交换子公式，其系数由坐标卡的导数给出。

最后设 $Omega subset bb(R)^2$ 有界，$theta : V -> bb(R)^3$ 为 $C^3$ 浸入。记第一基本形式为 $I$、第二基本形式为 $II$，则混合分量为 $b^alpha_beta = sum_sigma I^(alpha sigma) II_(sigma beta)$，它与形算子的分量只差一个符号。对切向位移 $v in H_0^1(Omega; bb(R)^2)$，其协变曲面导数由
$ v_(alpha, beta) = partial_beta v_alpha - sum_sigma Gamma^sigma_(alpha beta) v_sigma $
给出；当 Christoffel 符号在 $Omega$ 的闭包上连续时，它是取值于 $L^2(Omega)$ 的连续线性算子。弱二阶导数则给出连续线性映射 $partial_alpha : W^{2,2}(Omega) -> W^{1,2}(Omega)$，并保持零边值子空间；曲面上的乘法由闭包上连续的有界函数给出。

#theorem[壳层系数的正则性][
在 $theta$ 为 $C^3$ 且正则的开集上，第二基本形式的系数 $b_(i j)$ 与第二类 Christoffel 符号 $Gamma^k_(i j)$ 都是 $C^1$ 函数。
]
#proof[
这些系数由 $theta$ 的一阶与二阶导数经有理运算得到，故由 $C^3$ 正则性损失一阶。
]

== 椭圆方程解的临界集

设 $U subset.eq bb(R)^d$ 为开集。矩阵值函数 $A : U -> bb(R)^(d times d)$ 称为在 $U$ 上一致椭圆，如果它逐点对称，并且存在 $lambda_0 in (0, 1]$，使
$ lambda_0 norm(xi)^2 <= sum_(i,j) A_(i j)(x) xi_i xi_j <= lambda_0^(-1) norm(xi)^2 $
对一切 $x in U$ 与 $xi in bb(R)^d$ 成立。若进一步 $alpha in (0, 1]$，且每个矩阵元 $x |-> A_(i j)(x)$ 在 $U$ 上是常数 $M$ 的 $alpha$-Hölder 连续函数，则称 $A$ 满足 Hölder 界 $(alpha, M)$；逐元 Lipschitz 的系数对应 $alpha = 1$。两类条件在平移与正伸缩 $z |-> x_0 + r_0 z$ 下保持，Hölder 常数按 $M |-> M r_0^alpha$ 缩放。

#definition[弱解、临界集与奇异集][设 $U subset bb(R)^d$ 为开集。称 $u in C^1(U)$ 是散度型方程 $op("div")(A nabla u) = 0$ 在 $U$ 上的弱解，如果对每个紧支于 $U$ 的光滑检验函数 $psi$ 都有
$ integral_U sum_(i,j) A_(i j)(x) partial_i psi(x) partial_j u(x) dif x = 0 . $
其临界集定义为 $cal(C)(u, U) = lr(\{ x in U | nabla u(x) = 0 \})$，奇异集定义为 $cal(S)(u, U) = lr(\{ x in U | u(x) = 0, nabla u(x) = 0 \})$。]

经典解自然满足弱形式，而任意仿射函数都是常系数方程的弱解。临界集关于区域包含关系单调；非零斜率的仿射函数临界集为空，常值函数的临界集则是整个定义域。

倍增性是控制临界集的关键定量假设。设 $u$ 在 $B_(4 r_0)(x_0)$ 上连续，$N_0 >= 0$。若对一切 $x in B_(2 r_0)(x_0)$ 与 $0 < r < r_0$ 均有
$ integral_(B_(2 r)(x)) (u(y) - u(x))^2 dif y <= 2^(d + 2 N_0) integral_(B_r(x)) (u(y) - u(x))^2 dif y , $
则称 $u$ 在 $(x_0, r_0)$ 具有频率参数 $N_0$ 的归一化 $L^2$ 振荡倍增性。另一种常用形式只要求在 $B_(2 r)(x) subset U$ 时把上式的倍数换成常数 $D_0$，二者通过 $N(D_0) = log(max(1, D_0)) / (2 log 2)$ 相互转换。在倍增性下，某个子球上恒为零的 $L^2$ 振荡迫使函数在整个连通开集上为常数。

#lemma[调和函数在临界点处的刚性][设 $d >= 2$，$h$ 在 $B_5(0) subset bb(R)^d$ 上调和，并在 $overline(B_1(0))$ 中有临界点。则不存在这样的非常数 $h$，使得对某 $d - 1$ 个两两正交的单位方向 $v_1, dots, v_(d - 1)$ 及实数 $a_j, b_j$，恒有 $lr(chevron.l v_j, nabla h(z) chevron.r) + a_j h(z) = b_j$。]

#proof[对 $h$ 在同心球上的 $L^2$ 振荡作球谐展开并使用 Parseval 恒等式，得到倍增量 $cal(H)_h(2 r)^2 <= cal(H)_h(r) cal(H)_h(4 r)$ 的精确单调性以及 $4 cal(H)_h(r) <= cal(H)_h(2 r)$ 的下界；沿正交方向积分所得的常微分方程组再结合临界点条件，迫使各阶球谐分量消失。]

#theorem[Huang–Jiang 临界集界][设 $d >= 2$，$lambda_0 in (0, 1]$，$alpha in (0, 1)$，$M >= 0$，$N_0 >= 0$。则存在仅依赖于 $(d, lambda_0, alpha, M, N_0)$ 的常数 $C > 0$，使对 $B_4(0) subset bb(R)^d$ 上任意一致椭圆且满足 Hölder 界 $(alpha, M)$ 的系数 $A$，以及任意非常数弱解 $u$：若 $u$ 在 $(0, 1)$ 具有频率参数 $N_0$ 的归一化 $L^2$ 振荡倍增性，则
$ cal(H)^(d - 2) lr((cal(C)(u, B_4(0)) inter B_1(0))) <= C . $]

#proof[用 $A(x_0)^(1/2)$ 适配坐标定义适配频率，冻结系数并作 $C^1$ 调和逼近，再以频率的二进单调性把一般情形约化为归一化调和函数。调和情形由球谐展开、齐次性的频率夹逼与 Jones $beta_(d - 2)$ 数估计控制临界集所含球的平面倾角；多尺度 Reifenberg 映射链与离散堆积定理随即给出所需覆盖。]

#corollary[无条件界][对一切 $d >= 2$、$alpha in (0, 1]$、$M >= 0$ 与 $N_0 >= 0$，上述单位球界均成立。特别地，$alpha = 1$ 给出逐元 Lipschitz 系数的临界集界，$A equiv I_d$ 给出经典调和函数的临界集界，而奇异集满足 $cal(H)^(d - 2) lr((cal(S)(u, B_4(0)) inter B_1(0))) <= C$。当 $d = 2$ 时，$cal(C)(u, B_4(0)) inter B_1(0)$ 是有限集，其基数不超过 $floor(C)$。]

由伸缩不变性可把单位球界搬到任意球 $B_(4 r_0)(x_0)$，并在半径有界时保持对未缩放 Hölder 常数的依赖；结合有限球覆盖以及 $C^1$ 微分同胚与 Lipschitz 边界领口映射下的临界集前推估计，得到任意连通开集中紧子集上的余维二 Hausdorff 测度有限性。一维时非非常数弱解的临界集为空。

余维二的指数是尖锐的，临界集也不能换成奇异集。

#example[Simon 的三维反例][令 $g(t) = 1 + frac(1, 16) sin t$，$a(t) = frac(1, 16) sin t - frac(1, 256) (cos^2 t - sin^2 t)$，并置
$ u_g(x_0, x_1, x_2) = x_0 x_1 + g(x_2)^2 , quad A_a(x) = mat(delim: "(", 1, a(x_2), 0; a(x_2), 1, 0; 0, 0, 1) . $
则 $A_a$ 在 $bb(R)^3$ 上一致椭圆且逐元 Lipschitz，$u_g in C^infinity(bb(R)^3)$ 是 $op("div")(A_a nabla u_g) = 0$ 在每个开集上的非常数弱解。其临界集为 $lr(\{ x in bb(R)^3 | x_0 = x_1 = 0, g(x_2) g'(x_2) = 0 \})$，奇异集为空，故临界集无限且与奇异集严格分离。]

== 椭圆型方程的先验估计与 Dirichlet 可解性

设 $Omega subset.eq bb(R)^n$（$n >= 1$）为有界开集。给定矩阵值函数 $a = (a_(i j))$、向量值函数 $b$ 与标量函数 $c$，考虑非散度型算子
$ L u = sum_(i,j) a_(i j)(x) partial_i partial_j u + sum_i b_i(x) partial_i u + c(x) u. $
称 $L$ 在 $Omega$ 上一致椭圆，若存在常数 $0 < lambda <= Lambda$，使对几乎处处的 $x in Omega$ 及一切 $xi in bb(R)^n$ 都有
$ lambda norm(xi)^2 <= sum_(i,j) a_(i j)(x) xi_i xi_j <= Lambda norm(xi)^2. $

#definition[零迹空间][对 $1 < p < infinity$，记
$ X_p(Omega) = W^(2,p)(Omega) inter W_0^(1,p)(Omega), $
即二阶弱导数属于 $L^p(Omega)$、且一阶部分具有零迹的函数所成的空间。它是 $W^(2,p)(Omega)$ 的闭子空间，并对加法与数乘封闭。]

区域的边界几何为这些估计提供局部坐标。称 $Omega$ 为 $C^1$ 域，若每个边界点附近都有 $C^1$ 微分同胚把边界拉直；此时单位外法向 $nu$ 在边界上连续，若区域是 $C^(1,1)$ 的则 $nu$ 还是整体 Lipschitz 的。对有界凸 $C^1$ 域，支撑超平面存在且唯一，而严格凸性可以由支撑超平面与闭包恰交于一点来刻画。若区域是 $C^2$ 的，则存在一致宽度的内部边界环带，其上到边界的距离函数 $d$ 为 $C^2$，满足 $norm(nabla d) = 1$ 且 $D^2 d (nabla d) = 0$。

内部估计是一切全局估计的起点。

#lemma[内部 Calderón–Zygmund 估计][设 $a$ 在 $Omega$ 上连续且逐点椭圆，$b$、$c$ 可测且有界，$1 < p < infinity$。若 $u in W^(2,p)(Omega)$，则对任意紧集 $K subset Omega$ 存在常数 $C$，只依赖于 $n$、$p$、$lambda$、$Lambda$、系数界以及 $K$ 到 $partial Omega$ 的距离，使得
$ norm(D^2 u)_(L^p(K)) <= C ( norm(L u)_(L^p(Omega)) + norm(u)_(L^p(Omega)) ). $
此外，同心球上有尺度不变的插值：对任意 $epsilon > 0$，
$ norm(nabla u)_(L^p(B_r)) <= epsilon norm(D^2 u)_(L^p(B_(2 r))) + C(epsilon) norm(u)_(L^p(B_(2 r))), $
其中 $C(epsilon)$ 与半径 $r$ 无关。]

若 $Omega$ 为 $C^(1,1)$ 域，则在每个边界点附近用 $C^(1,1)$ 坐标把边界拉直，化为半空间上的零迹问题；再借助奇延拓与常系数预解式的 Neumann 级数吸收变系数部分，得到相应的边界估计。结合内部估计、有限覆盖以及 Haar 测度的伸缩性，即得全局估计。

#theorem[全局强解的存在唯一性][设 $Omega$ 为有界 $C^(1,1)$ 域，$1 < p < infinity$，$L$ 一致椭圆且 $c <= 0$ 几乎处处成立。则对每个 $f in L^p(Omega)$，齐次 Dirichlet 问题
$ cases(L u = f & "在" Omega "中", u = 0 & "在" partial Omega "上") $
存在唯一解 $u in X_p(Omega)$，并存在常数 $C$ 使
$ norm(u)_(W^(2,p)(Omega)) <= C norm(f)_(L^p(Omega)). $
非齐次边界值 $g in W^(2,p)(Omega)$ 的情形同样可解，且解关于 $(f, g)$ 连续依赖。]

有界 $C^(1,1)$ 域上的一致估计还给出零阶项符号的必要性：若 $c$ 在单位区间上恒为 $pi^2 > 0$，则第一个 Dirichlet 特征函数给出齐次问题的非零解，全局强制性失效。

#proof[把内部估计与边界估计拼成全局先验估计，再沿从 Laplace 算子到 $L$ 的仿射同伦得到一致的强制估计。$t = 0$ 时的可解性由 Lax–Milgram 定理与 $W^(2,2)$ 正则性的逐次提升给出，于是连续性方法给出存在性；唯一性则由强制估计得到。]

有界 $C^(1,1)$ 域同时是 Lipschitz 域，因而继承通常的 Sobolev 理论：嵌入 $W^(1,p)(Omega) arrow.r.hook L^q(Omega)$ 在 $1/p <= 1/q + 1/n$ 时成立，$W_0^(1,p)(Omega)$ 上有 Poincaré 不等式，而遗忘最高阶弱导数的算子 $W^(k+1,p)(Omega) -> W^(k,p)(Omega)$ 是紧的。这些事实保证了零迹子空间的闭性与弱解的紧性极限。

提高系数与区域的正则性，同一方法给出 Schauder 型结论。

#theorem[全局 Schauder 估计与可解性][设 $Omega$ 为有界 $C^(2,alpha)$ 域，$0 < alpha < 1$，系数属于 $C^(0,alpha)(Omega)$ 且 $c <= 0$。则 Dirichlet 问题 $L u = f$、$u = phi$ 在 $C^(2,alpha)(overline(Omega))$ 中存在唯一解，且
$ norm(u)_(C^(2,alpha)(Omega)) <= C ( norm(f)_(C^(0,alpha)(Omega)) + norm(phi)_(C^(2,alpha)(Omega)) ). $]

#corollary[Laplace 算子][特别地，对有界 $C^(2,alpha)$ 域，每个 $f in C^(0,alpha)(Omega)$ 都有唯一的 $u in C^(2,alpha)(Omega) inter C^0(overline(Omega))$ 满足 $Delta u = f$ 且在 $partial Omega$ 上为零；调和函数的 Dirichlet 问题亦唯一可解。]

散度型拟线性方程需要另一套工具。设 $A : Omega times bb(R)^N -> bb(R)^N$ 满足 Carathéodory 条件：对每个 $xi$，映射 $x |-> A(x, xi)$ 可测；对几乎处处的 $x$，映射 $xi |-> A(x, xi)$ 连续，并且存在 $C_1, C_2 > 0$ 使
$ lr((A(x, xi), xi)) >= C_1 norm(xi)^p, quad norm(A(x, xi)) <= C_2 (1 + norm(xi)^(p - 1)), quad A(x, 0) = 0. $

#proposition[弱 Harnack 不等式与截断原理][设 $1 < p < infinity$，$u >= 0$ 是 $-op("div") A(x, nabla u) >= 0$ 在 $bb(R)^N$ 上的局部弱上解。则当 $p < N$ 时，对任意 $0 < q < N (p - 1) / (N - p)$ 及任意球 $B(x_0, 2 r)$，有
$ op("ess inf")_(B(x_0, r)) u >= C ( 1 / abs(B(x_0, 2 r)) integral_(B(x_0, 2 r)) u^q dif x )^(1/q), $
其中 $C$ 只依赖于 $N$、$p$、$q$、$C_1$、$C_2$。此外，若 $op("div") A(x, nabla v) >= a$，则 $v_+ = max(v, 0)$ 满足 $op("div") A(x, nabla v_+) >= 1_(lr(\{ x | v(x) > 0 \})) a$。]

#proof[前一结论由 Moser 迭代给出：球上的尺度不变 Sobolev 不等式与对数型 BMO 估计互相配合，先降低指数再升高指数。后一结论则由正部截断的弱梯度逐点等于原梯度在正集上的限制得到。]

一阶形式理论给出平行的结论。设 $cal(D)^+ = d + delta$、$cal(D)^- = d - delta$ 为外微分形式上的 Hodge–Dirac 算子。若 $F in H^1(Omega; Lambda bb(R)^n)$ 满足 $cal(D)^- F = M cal(D)^+ F$，其中 $norm(M)_(L^infinity(Omega)) <= M_0 < 1$，则对任意截断函数 $psi in C_c^infinity(Omega)$，有 Caccioppoli 型不等式
$ norm(psi cal(D)^+ F)_(L^2(Omega))^2 + norm(psi cal(D)^- F)_(L^2(Omega))^2 <= C norm(F)_(L^2(Omega))^2, $
其中 $C$ 只依赖于 $n$、$M_0$ 与 $psi$ 的导数界；特别地，解在相对紧子区域上的 $H^1$ 范数由其 $L^2$ 范数控制。解的集合对限制到子区域、数乘与取负封闭，而零形式总是解。

== 椭圆型方程的极值原理、Schauder 估计与边值问题

设 $Omega subset.eq bb(R)^n$ 为开集，$D u$ 与 $D^2 u$ 分别记 $u$ 的梯度与 Hessian，$Delta$ 为欧氏 Laplace 算子。本节的结论沿着两条主线展开：系数与区域的正则性决定解的正则性，而极值原理控制解的零阶项。

#definition[非散度型算子、散度型椭圆性与区域类][
对系数场 $a_(i j)$、$b_i$、$c$ 与 $u in C^2(Omega)$，非散度型二阶线性算子由
$ cal(L)_(a,b,c) u (x) = sum_(i=1)^n sum_(j=1)^n a_(i j)(x) D^2 u(x)(e_i, e_j) + sum_(i=1)^n b_i(x) D u(x)(e_i) + c(x) u(x) $
给出；当 $a$ 为单位矩阵且低阶项消失时它就是 $Delta$。该算子在 $W^(2,p)(Omega)$ 中还有强形式，它与经典形式在几乎处处意义下相容。称散度型系数场 $A$ 在 $Omega$ 上一致椭圆，若存在 $0 < lambda <= Lambda$ 使几乎处处有
$ lambda abs(xi)^2 <= lr(chevron.l A(x) xi, xi chevron.r) <= Lambda abs(xi)^2 . $
有界非空开集称为 $C^(1,1)$ 类（相应地 $C^(2,alpha)$ 类），若每个边界点都有局部 $C^(1,1)$（相应地 $C^(2,alpha)$）展平微分同胚把边界映到超平面。$C^(2,alpha)$ 域必为 $C^(1,1)$ 域，且是正则开集；欧氏球与有界开区间都是 $C^(2,alpha)$ 域。
]

#lemma[强制性极值原理][
设 $cal(L)_(a,b,c)$ 的主部二次型非负，$op("tr")(a) <= T$，$norm(b) <= beta$，$c <= -gamma_0 < 0$。若 $u$ 在 $overline(Omega)$ 上连续、在 $Omega$ 内二阶连续可微、在 $partial Omega$ 上为零，且 $abs(cal(L)_(a,b,c) u) <= F$ 于 $Omega$，则
$ norm(u)_(L^infinity(overline(Omega))) <= F / gamma_0 . $
在全空间与半空间上只要求 $u$ 有界；单侧版本给出带边界数据的相应上界。
#proof[给 $u - F/gamma_0$ 加上二次障碍惩罚项并取内部极大点，令惩罚常数趋于极限即可；下界由 $u$ 与 $-u$ 的对称性得到。一维区间与半直线上的弱、强极值原理以及端点处的 Hopf 引理是同一论证的特例。]
]

#theorem[全局 $C^(2,alpha)$ 估计与 Dirichlet 问题的可解性][
设 $Omega subset.eq bb(R)^n$ 为有界 $C^(2,alpha)$ 域，$0 < alpha < 1$，系数 $a_(i j), b_i, c in C^(0,alpha)(overline(Omega))$，$a$ 一致椭圆且 $c <= 0$。则对任意 $f in C^(0,alpha)(overline(Omega))$ 与 $phi in C^(2,alpha)(overline(Omega))$，边值问题
$ cal(L)_(a,b,c) u = f "于" Omega, quad u = phi "于" partial Omega $
存在唯一解 $u in C^(2,alpha)(overline(Omega))$，并有只依赖区域、$alpha$ 与系数范数的先验估计。相应地，在 $bb(R)^(n+1)$ 上若 $c <= -gamma_0 < 0$，则
$ norm(u)_(C^(2,alpha)) <= C norm(cal(L)_(a,b,c) u)_(C^(0,alpha)) , $
而 $c = 0$ 时不存在这样的有限常数。
#proof[在标准化边界图卡中把算子拉回并冻结系数，得到半空间上小振荡系数的扰动问题，再用半空间预解式与内部缩放 Schauder 估计逐层提升；零阶项由极大值原理控制，全局范数由插值不等式闭合，最后以连续性方法得到存在性。]
]

#proposition[散度型弱解的 Caccioppoli 不等式与 Neumann 问题的 $H^2$ 可解性][
设 $A$ 可测且一致椭圆，$u in W^(1,2)(Omega)$ 是 $-op("div")(A nabla u) = 0$ 的弱解。则对每个满足 $overline(U) subset Omega$ 的开集 $U$，存在只依赖 $U$、$n$ 与椭圆常数的 $C > 0$ 使
$ integral_U abs(nabla u)^2 dif x <= C integral_Omega u^2 dif x , $
且有界解序列在 $W^(1,2)(Omega)$ 中有弱收敛子列。另一方面，在有界 $C^(1,1)$ 域上，对任意 $alpha, beta > 0$ 与 $f in L^2(Omega)$，移位齐次 Neumann 问题 $(alpha I - beta Delta) u = f$ 在 $W^(2,2)(Omega)$ 中唯一可解，并满足全局先验估计 $norm(u)_(W^(2,2)) <= C (norm(Delta_w u)_(L^2) + norm(u)_(L^2))$。
#proof[前者用截断函数作检验函数并吸收交叉项；后者把弱形式与 Green 第一、第二恒等式对照，再用 $H^2$ 内部估计与边界图卡得到全局正则性。]
]

#example[半直线 Green 核与一维均匀化][
对 $lambda > 0$，半直线上带齐次 Neumann 条件 $u'(0) = 0$ 的方程 $-u'' + lambda u = w$ 的 Green 核为
$ K_lambda (x, s) = frac(1, sqrt(lambda)) exp(-sqrt(lambda) max(x, s)) cosh(sqrt(lambda) min(x, s)) . $
它满足 $integral_0^infinity K_lambda (x, s) dif s = 1 / lambda$（$x >= 0$），相应的积分算子在 $L^2(0, infinity)$ 上自伴且范数不超过 $1 / lambda$。一维散度型方程 $(a u')' = f$ 在 $[x_L, x_R]$ 上带混合边值条件时，解由通量 $F(xi) = g_R - integral_xi^(x_R) f(s) dif s$ 的积分显式给出；纯 Dirichlet 齐次问题的常通量由柔度的区间平均决定，等效系数即调和平均
$ overline(a) = lr(( frac(1, x_R - x_L) integral_(x_L)^(x_R) a(xi)^(-1) dif xi ))^(-1) , $
当 $0 < m <= a <= M$ 时它落在 $m$ 与 $M$ 之间，离散与连续两种形式的调和平均—算术平均不等式均成立。
]

其余方向上，结论同样完整：带双曲正弦反应项的半线性 Poisson 方程在双边 $L^infinity$ 有界闭凸 Sobolev 子集上有唯一弱解并满足 Stampacchia 界；有界 $C^2$ 域的内向符号距离函数在边界的一个管状邻域内二阶连续可微；Hodge–Dirac 算子的平方逐分量等于 Laplace 算子，并给出全局 $L^2$ 能量恒等式。

== 等角紧框架

设 $bb(K)$ 为实数域或复数域，$H = bb(K)^d$。对 $d times n$ 矩阵 $Phi$，记其列向量为 $(phi_j)_(j in J)$，以 $Phi^*$ 表示共轭转置。

#definition[等角紧框架][称 $Phi$ 为 $A$-紧框架矩阵，若 $A > 0$ 且 $Phi Phi^* = A I_d$；其列族恰为 $H$ 的 $A$-紧框架。称 $Phi$ 为 $(b,a)$-等角的，若 $b > 0$，$a >= 0$，每列满足 $norm(phi_j)^2 = b$，且对任意 $j != k$ 有 $abs(lr(chevron.l phi_j, phi_k chevron.r)) = a$。同时满足这两个条件的矩阵称为 $(A,b,a)$-等角紧框架。]

对单位向量族记互相干性 $mu(Phi) = max_(j != k) abs(lr(chevron.l phi_j, phi_k chevron.r))$。等角紧框架满足 $d A = n b$ 与 $ a^2 = frac(b^2 (n - d), d (n - 1)) $，因而 $d <= n$，且等号成立当且仅当 $a = 0$；此时列族是等范数正交族，$n = d$ 时列向量线性无关。

#theorem[Welch 界及其等号情形][设 $n$ 维内积空间中有 $m$ 个单位向量，$1 <= n < m$。则
$ sqrt(frac(m - n, n (m - 1))) <= mu(Phi) $
且等号成立当且仅当该族是 $m / n$-紧框架并具有常相干性。特别地，$m = n + 1$ 时下界为 $1 / n$。]

#proof[将厄米矩阵迹的 Cauchy–Schwarz 不等式用于 Gram 矩阵，即得平方形式的界；等号条件同时给出紧性与常相干性。]

#theorem[Bukh–Cox 相干性下界][设 $n > d > 0$，$tau_1, dots, tau_n$ 为 $d$ 维内积空间中的单位向量。则 $mu(tau)$ 不小于一个只依赖于 $d$ 与超出量 $q = n - d$ 的显式量；当 $q = 1$ 时该下界化为 $1 / d$，即一阶 Welch 界。]

条件 $n > d$ 不可去掉：$bb(R)^2$ 的标准正交基满足 $n = d$ 而相干性为零。一维空间中任意两个单位向量的内积模都是 $1$，而此时上述下界从不超过 $1$。

#theorem[Gerzon 界][设 $Phi$ 为 $d times n$ 的 $(b,a)$-等角矩阵，$a < b$。在实数域上 $n <= d (d + 1) / 2$，在复数域上 $n <= d^2$。对 $d > 1$ 的等角紧框架此界仍成立；若等号成立，则 $Phi$ 必为等角紧框架，其相干性分别为 $b / sqrt(d + 2)$ 与 $b / sqrt(d + 1)$。]

#proof[秩一外积 $phi_j phi_j^*$ 线性无关；实情形它们落在维数为 $d (d + 1) / 2$ 的对称矩阵空间中，复情形落在维数为 $d^2$ 的厄米矩阵空间中，维数计数给出上界。达到上界时这些外积张成相应空间，从而推出紧框架性。]

矩阵的稀疏度是线性相关的列子族的最小基数；当 $d < n$ 时，稀疏度等于 $d + 1$ 当且仅当每个 $d times d$ 列子方阵的行列式非零。

#proposition[相对界与稀疏界][对任意 $(b,a)$-等角矩阵有 $n (b^2 - d a^2) <= d (b^2 - a^2)$；若 $d a^2 < b^2$，则 $ n <= frac(d (b^2 - a^2), b^2 - d a^2) $。若 $a > 0$，则每个线性相关的列子族 $S$ 满足 $abs(S) >= 1 + b / a$，故当 $d < n$ 时 $"spark"(Phi) >= 1 + b / a$；对等角紧框架这化为 $ 1 + sqrt(frac(d (n - 1), n - d)) $。]

#theorem[切换等价与 Naimark 补][若 $Phi^* Phi = Psi^* Psi$，则存在酉矩阵 $U$ 使 $Psi = U Phi$。若 $Phi$ 的非对角列内积全为零或全不为零，则 $Phi$ 与 $Psi$ 切换等价当且仅当两者的列范数、内积模及互异三元组的三重积完全相同；参数相同的两个等角紧框架切换等价当且仅当三重积全同。若 $Phi$ 是 $d times n$ 的 $(A,b,a)$-等角紧框架且 $d < n$，则存在 $n - d$ 维的 Naimark 补 $Psi$，满足 $Psi^* Psi = A I_n - Phi^* Phi$，且 $Psi$ 是 $(A, A - b, a)$-等角紧框架。]

向量对称群由保持全部两两内积的置换组成，线对称群则由保持三重积的置换组成。正交等角紧框架与正单纯形等角紧框架具有完全的向量对称群；向量对称群 2-传递的等角紧框架只能是这两类，线对称群在三元子集上传递时结论分为三种情形。单纯形等角紧框架右乘适当的模为一的列相位后即成为正单纯形。

构造方面，$bb(R)^n$ 中 $n + 1$ 个顶点的正单纯形是相干性为 $1 / n$ 的紧框架，达到 Welch 界；二十面体的四个等角单位向量相干性为 $1 / sqrt(5) > 1 / 3$，却不构成任何紧框架，说明等号刻画中的紧性不可去。平面上的三条等角直线给出 $(3 / 2, 1, 1 / 2)$-等角紧框架，复平面上的四面体构型给出 $(2, 1, 1 / sqrt(3))$-等角紧框架，而实数域上不存在 $2 times 4$ 的等角矩阵。有限阿贝尔群 $G$ 的 Fourier 矩阵的 $X$-行子矩阵是等角紧框架当且仅当 $X$ 是 $G$ 的差集；取有限域中平方剩余的行可得 Paley 等角紧框架，其参数为 $(q, (q - 1) / 2, sqrt((q + 1) / 4))$。素数阶循环 Fourier 矩阵的任意方子矩阵行列式均非零。实斜 conference 矩阵 $C$ 给出 Gram 矩阵为 $I + i C / sqrt(2 d - 1)$ 的复等角紧框架，Paley 构造在 $q + 1$ 阶给出这样的矩阵，且它在 Möbius 变换下仅相差一个对角符号。互相无偏基在 $d >= 2$ 时至多有 $d + 1$ 个，而对每个素数幂 $q$ 都存在 $q + 1$ 个。互相无偏的实单位范数等角紧框架与元素为 $1$ 或 $-1$ 的成对双等角符号矩阵相互对应，双曲-辛配对差集由此给出一族无穷多的例子。

在无穷维内积空间中，常相干紧框架的相干性必为零，因而其向量两两正交；在完备情形下，非零常相干 $A$-紧框架乘以 $1 / sqrt(A)$ 后成为一组 Hilbert 基。

== 遍历对偶原理、可延拓流与有限域限制

设 $E$ 为有序实向量空间，$u in E$。若对每个 $x in E$ 存在 $r >= 0$ 使 $x <= r u$，则称 $u$ 为序单位，并记上、下规范为 $p_u (x) = op("inf") lr(\{ c | x <= c u \})$ 与 $q_u (x) = op("sup") lr(\{ c | c u <= x \})$。设 $T$ 为保持 $u$ 的正线性算子，$S_n f$ 与 $A_n f$ 分别表示 $f$ 沿 $T$ 的 $n$ 阶 Birkhoff 和与平均。把 $f$ 换成上边缘 $f + T g - g$ 并取最小、最大控制常数，即得遍历包络。

#definition[上、下遍历包络][
$U(T,u,f) = op("inf") lr(\{ c in bb(R) | exists g in E, thin f + T g - g <= c u \})$，$L(T,u,f) = op("sup") lr(\{ c in bb(R) | exists g in E, thin c u <= f + T g - g \})$。
]

序列 $n mapsto p_u (A_n f)$ 次可加，$n mapsto q_u (A_n f)$ 超可加，因而分别收敛到 $U(T,u,f)$ 与 $L(T,u,f)$。归一化的 Cesàro 势把有限时域平均写成上边缘。

#lemma[Cesàro 势的上边缘恒等式][
设 $tau : X -> X$，$g : X -> M$，并令 $u_n (x) = n^(-1) sum_(m=0)^(n-1) S_m g (x)$。则 $g + u_n "compose" tau - u_n$ 恰为 $g$ 的有限时域 Birkhoff 平均。
]

#proof[
由 Birkhoff 和的递推关系逐项相消即得；对线性算子与恒等映射，这一恒等式化为 $x - (u_n (x) - T u_n (x)) = A_n x$ 的 $upright("I") - T$ 型上边缘形式，连续性与线性性在各种变体下均保持。
]

#theorem[遍历对偶原理][
对每个 $f in E$ 存在 $T$-不变状态 $phi$（即 $phi(u) = 1$ 且 $phi "compose" T = phi$）使 $phi(f) = U(T,u,f)$，从而 $U(T,u,f) = op("sup")_phi phi(f)$。若 $X$ 为非空紧 Hausdorff 空间，$tau : X -> X$ 连续，$T g = g "compose" tau$ 作用于 $C(X, bb(R))$，则 $T$-不变状态与 $tau$-不变正则 Borel 概率测度一一对应，于是
$ U(T,1,f) = op("sup")_mu integral_X f dif mu = inf_(g in C(X,bb(R))) op("sup")_(x in X) lr(( f(x) + g(tau(x)) - g(x) )) = inf_(n >= 1) op("sup")_(x in X) A_n f(x) $，
且上确界由遍历的不变概率测度达到。
]

#proof[
Hahn–Banach 延拓给出在 $f$ 处取到上包络的不变状态，不变状态空间弱星紧且由遍历测度生成；Riesz–Markov–Kakutani 定理完成泛函与测度的对应，次可加性与 Fekete 引理给出有限时域公式。
]

#corollary[Oxtoby–Lorentz 一致遍历等价][
在上述紧空间情形，对 $f in C(X,bb(R))$ 与 $c in bb(R)$，以下等价：$A_n f$ 一致收敛于 $c$；$A_n f(x) -> c$ 对每个 $x$ 成立；$L(T,1,f) = U(T,1,f) = c$；对每个 $tau$-不变概率测度 $mu$ 有 $integral_X f dif mu = c$；对每个 $epsilon > 0$ 存在连续函数 $g$ 使上边缘 $f + g "compose" tau - g$ 与 $c$ 的误差一致小于 $epsilon$。
]

特别地，每个连续自映射都承认遍历的不变正则概率测度。

现设 $E$ 为 $n$ 维实赋范空间，$Omega subset E$ 为开集。

#definition[可延拓流与可延拓上同调][
$Omega$ 上的 $r$ 维复流是光滑紧支复值 $r$-形式空间 $cal(D)^r (Omega)$ 上的连续复线性泛函；其边界为 $partial T = T "compose" upright("d")$，外导数为 $upright("d") T = (-1)^(n - r) partial T$。若 $T$ 是 $E$ 上某个整体流的限制，则称 $T$ 可延拓。闭可延拓 $r$ 维流模去恰当可延拓 $r$ 维流所得的商空间记作 $H_"ext"^(n-r)(Omega)$。
]

可延拓性对加法、数乘、边界与外导数封闭，故闭、恰当可延拓流分别构成子空间；$H_"ext"^p (Omega) = 0$ 当且仅当每个闭可延拓 $(n-p)$ 维流是某个可延拓流的外导数。若 $n = k + 1$，则紧支 $k$ 维复形式的外导数的最高次系数对 Haar 测度的积分为零。非空性由正半直线上的 Dirac 质量给出，而局部可积流 $omega mapsto integral e^(1 / x_0) omega$ 不能延拓到整条直线。

最后设 $F$ 为有限交换环，$e$ 为本原加性特征，多数结论要求 $F$ 为奇特征有限域。抛物面 $P_(m+1) = lr(\{ (xi, xi dot xi) | xi in F^m \}) subset F^m times F$ 赋归一化曲面测度 $dif sigma$，环境空间赋计数测度；Fourier 变换与延拓算子分别记作 $hat(g)$ 与 $cal(E) f$。对共轭指数 $r, r'$，延拓界 $L^2 (P, dif sigma) -> L^r$ 与限制界 $L^(r') -> L^2 (P, dif sigma)$ 互相等价且常数相同，一般有限子集 $V subset F^n$ 上的最佳常数满足 $R^*_V (p -> r) = R_V (r' -> p')$，关于两个指数单调并关于插值参数对数凸。核 $K = (dif sigma)^(∨) - delta_0$ 在非零高度处可由二次 Gauss 和配方算出，并满足 $abs(K) <= abs(F)^(-m \/ 2)$，由此得到 Stein–Tomas 型 $L^2$-$L^1$ 限制不等式、六维加法能量界以及高维 Bourgain 端点延拓界。

#theorem[三维与四维抛物面的强型延拓界][
设 $F$ 为奇特征有限域且 $-1$ 不是平方。则对每个 $r > 32 \/ 9$ 存在只依赖于 $r$ 的常数 $C_r$，使 $R^*_(P_3)(2 -> r) <= C_r$；若 $F$ 为素数域且其特征模 $4$ 余 $3$，则范围改进为 $r > 188 \/ 53$。对奇素数域上的四维抛物面有 $R^*_(P_4)(2 -> 3) <= C$，而 $r < 3$ 时一致有界性不成立。
]

#proof[
将 $g$ 按水平切片作二进分解，结合切片 $L^4$ 核卷积估计、双线性切片矩形界与点线关联界；在素数域情形再用以正交标架变换得到的二进网格关联估计改进中间区域，各区域由单调性合并。
]

与之相关，Kakeya 极大算子 $h^* (v) = op("max")_(z_0) sum_(t in F) abs(h(z_0 + t v, t))$ 在维数 $d >= 3$ 时满足只依赖于 $d$ 的界 $K_(F,d)(d -> d) <= C_d$，平面情形有 $K_(F,2)(2 -> 2) <= sqrt(2)$，而 $p > d$ 时常数随域的增大而无界。平坦圆盘 $V_d = lr(\{ (u, u dot u, v, u dot v) | u, v in F^(d-1) \}) subset F^(2d)$ 的延拓猜想断言：当 $1 \/ r <= (d-1) \/ (2d)$ 且 $(d-1) \/ p + (d+1) \/ r <= d-1$ 时延拓常数对有限域一致有界；这一指数区域的必要性已由体积条件与仿射子空间条件给出。

== 非线性压缩、平均算子与加速迭代的不动点理论

压缩条件不必是线性的：只需用一个比较函数控制距离的收缩。

#definition[Boyd–Wong 规范][
设 $phi : bb(R) -> bb(R)$。若对每个 $t > 0$ 有 $phi(t) < t$，且 $phi$ 在 $[t, infinity)$ 上于 $t$ 处上半连续，则称 $phi$ 为 Boyd–Wong 规范。自映射 $T : X -> X$ 称为关于 $phi$ 的非线性压缩，若对任意 $x, y in X$ 有 $d(T x, T y) <= phi(d(x, y))$。
]

线性函数 $t mapsto c t$（$c < 1$）与次线性函数 $t mapsto c t / (1 + a t)$（$c <= 1$，$a > 0$）都是规范，非负规范乘以 $[0, 1]$ 中的数仍是规范；严格次恒等且在 $(0, infinity)$ 上上半连续的函数也都是规范。

#theorem[Boyd–Wong 不动点定理][
设 $(X, d)$ 为完备非空度量空间，$phi$ 为 Boyd–Wong 规范，$T$ 为关于 $phi$ 的非线性压缩，则 $T$ 有唯一不动点，且每条 Picard 轨道 $T^n (x_0)$ 都收敛于它。闭的非空前向不变子集上同样成立。
]

#proof[
由上半连续性，在每个 $t > 0$ 处存在 $eta < t$，使充分接近 $t$ 的 $s >= t$ 满足 $phi(s) <= eta$，迭代因而成为 Cauchy 列；唯一性由 $phi(t) < t$ 直接得到。
]

完备性与右上半连续性都不可去：$(0, 1]$ 上的 $x mapsto x / 2$ 没有不动点，仅假定 $phi(t) < t$ 时也有反例。映射 $g(s) = s / (1 + abs(s))$ 满足 $abs(g(s) - g(t)) <= abs(s - t) / (1 + abs(s - t) / 2)$，却不是任何常数 $k < 1$ 的 Lipschitz 压缩。

Daftardar–Jafari 分解把方程 $c = f + L(c) + N(c)$ 展开为 $c_0 = f$ 与 $c_(m+1) = L(c_m) + G_m$，$G_m$ 是 $N$ 的非线性增量。无需可加性即有 $sum_(i <= n) G_i = N(S_(n+1))$；当 $L$ 可加时，$S_(n+1)$ 恰为第 $n$ 个 Picard 迭代。若该映射是常数 $kappa < 1$ 的压缩，则级数收敛于唯一解，并有 $d(S_(n+1), c^*) <= kappa^n / (1 - kappa) d(f, T(f))$。

Krasnoselskii 平均算子 $T_t (x) = (1 - t) x + t T(x)$ 满足 $(T_t)_s = T_(s t)$，且当 $t != 0$ 时与 $T$ 有相同的不动点。非扩张、拟非扩张、$k$-严格伪压缩、$k$-半压缩与渐近正则构成一个层级；实内积空间中，$T$ 为 $k$-严格伪压缩当且仅当 $T_(1-k)$ 非扩张。Picard、Mann、Ishikawa 与混合迭代都可写成平均算子的迭代，凸不变集对这些格式封闭；当 $T$ 是常数 $q < 1$ 的压缩时，混合迭代的收缩因子 $q (1 - lambda (1 - q))$ 严格小于 Picard、Mann 与 Ishikawa 的相应因子。

对 $P(u) + z = u$，若 $P$ 在非空闭集上是常数 $K < 1$ 的 Lipschitz 映射，则解唯一且关于 $z$ 满足 $(1 - K)^(-1)$-Lipschitz 估计。

#theorem[Krasnosel'skii 和算子定理][
设 $E$ 为实 Banach 空间，$C subset E$ 为非空闭凸集，$P$ 在 $C$ 上是常数 $K < 1$ 的 Lipschitz 映射，$Q$ 在 $C$ 上连续且 $overline(Q(C))$ 紧，并且对所有 $x, y in C$ 有 $P(x) + Q(y) in C$，则 $P + Q$ 在 $C$ 中有不动点。
]

#proof[
由闭性，$P(x) + y$ 对每个 $y in overline(Q(C))$ 仍是 $C$ 上的严格压缩，其唯一解连续依赖于 $y$；于是 $y mapsto P(y) + Q(y)$ 的解算子与 $Q$ 复合后是 $C$ 上的紧自映射，应用 Schauder 不动点定理即可。
]

闭球特例与各项必要性反例都已给出。同一框架还给出 Krasnoselskii–Zabreiko 定理：若 $F$ 连续、把有界集映为相对紧集，并在余有界集上与有界线性算子 $A$ 渐近线性，而 $1$ 不是 $A$ 的特征值，则 $F$ 有不动点。Karakostas 定理则处理耦合算子 $z mapsto F(z, J z)$：当 $F$ 关于第一变元等度压缩时，参数化解算子连续，再由紧性得到不动点。

#theorem[Granas–Dugundji 非线性择一][
设 $E$ 为实赋范空间，$K subset E$ 为闭凸集，$U subset K$ 在 $K$ 中相对开且 $0 in U$。若 $T : E -> E$ 在 $overline(U)$ 上连续，把 $overline(U)$ 映入 $K$，并把有界集映为相对紧集，则或者 $T$ 在 $overline(U)$ 中有不动点，或者存在 $x in partial_K U$ 与 $lambda in (0, 1)$ 使 $x = lambda T x$。
]

关键工具是以内点为中心的 Minkowski 规范收缩：它把闭凸邻域外的点沿射线送到边界上，从而把问题化为闭凸邻域上的 Leray–Schauder 定理，即边界非逃逸条件下连续映射有不动点；射线解集与边界的分离由 Urysohn 型截断完成。原点属于 $U$ 与 $U$ 的有界性都不可去。

设 $E$ 为实向量空间，$B$ 为其上的对称正定双线性型，$norm(x)_B = sqrt(B(x, x))$。对 $u = G(u)$，残差为 $w(u) = G(u) - u$；在权重和为 $1$ 的约束下极小化 $norm(sum_j alpha_j w_j)_B$ 称为 Anderson 最小二乘问题，它总有解。相邻差坐标 $theta_j = sum_(r <= j) alpha_r$ 给出与单位和权重的双射，并满足 $sum_(j=0)^m alpha_j w_j = w_m - sum_(j < m) theta_j (w_(j+1) - w_j)$；深度为 $1$ 时还有勾股型增益恒等式。

#theorem[Anderson 加速的局部线性收敛][
设 $G$ 在闭球 $overline(B)(u^*, r)$ 上是常数 $c < 1$ 的压缩，其 Fréchet 导数在该球上 $a$-Lipschitz，且 $G(u^*) = u^*$。则存在只依赖于 $r, c, a$ 及权重界的 $delta > 0$，使从 $overline(B)(u^*, delta)$ 内出发、每步取 Anderson 最小二乘权且无阻尼的深度 $m$ 轨道，其残差以线性速率趋于 $0$；深度为 $1$ 的情形与单纯形约束的变体同样成立。
]

#proof[
在 $u^*$ 处作多点 Taylor 展开，单位和条件使一阶项相消，剩余的二次缺陷由导数的 Lipschitz 常数控制；压缩性则把残差范数按几何速率压低。
]

非扩张映射的收敛理论由弱闭原理统一：一致凸空间中 $I - T$ 在闭凸集上弱序列闭，故近似不动点列的弱聚点仍是不动点，由此得到 Opial 定理与 Reich 的弱收敛定理；Hilbert 空间中，线性压缩的平均迭代强收敛于初始点在不动点子空间上的正交投影。

#theorem[Browder–Göhde–Kirk 不动点定理][
设 $E$ 为一致凸实 Banach 空间，$C subset E$ 为非空有界闭凸集，$T : E -> E$ 把 $C$ 映入自身且在 $C$ 上非扩张，则 $T$ 在 $C$ 中有不动点。
]

#proof[
取 $C$ 中一条有界 Picard 轨道，一致凸性保证它在 $C$ 中的渐近中心唯一存在，而非扩张性迫使该中心是不动点。
]

其余结论沿用同一思路：Kohlberg–Neyman 定理给出 $norm(T^n y) / n$ 趋于最小位移；Elsner–Koltracht–Neumann 定理保证旁压缩序列收敛于公共不动点；Goebel–Kirk 定理把存在性推广到渐近非扩张映射；锥上的压缩与扩张定理、Birkhoff–Kellogg 特征值定理、锥壳定理、Mawhin 延拓定理与 Precup 定理则分别处理锥、开集与序结构。

== 压缩映射、径向截断与迭代收敛

设 $iota$ 为指标集，$(E_i)_(i in iota)$ 为一族完备赋范交换群（特别地，实或复 Banach 空间）。称一族映射 $F_i : E_i times RR -> E_i$ 满足二次压缩条件，如果存在常数 $C_0, a_0, b_0, L_0 > 0$，使得当 $norm(x) <= b_0$、$abs(a) <= a_0$ 时有
$ norm(F_i(x, a)) <= C_0 (abs(a) + norm(x)^2) $，
同时 $F_i$ 关于状态局部 Lipschitz（其系数随 $norm(x) + norm(x')$ 线性增长），关于参数为 $L_0$-Lipschitz。置
$ r_1 = min(b_0, frac(1, 4 C_0)) $，$ a_1 = min(a_0, frac(r_1, 2 C_0), frac(1, 4 C_0)) $。

#theorem[参数压缩不动点定理][若 $(F_i)$ 满足二次压缩条件，则对每个 $i$ 与每个 $abs(a) <= a_1$，$F_i(dot, a)$ 把闭球 $overline(B)(0, r_1)$ 映入自身，且限制在该球上是压缩常数为 $frac(3, 4)$ 的压缩映射；特别地，它在该球中有唯一不动点 $x_i(a)$，并且
$ norm(x_i(a)) <= frac(4, 3) C_0 abs(a) $。
对 $abs(a), abs(a') <= a_1$，相应的两个不动点满足
$ norm(x_i(a) - x_i(a')) <= 4 L_0 abs(a - a') $。]

#proof[由 $r_1 <= frac(1, 4 C_0)$ 与 $a_1 <= frac(r_1, 2 C_0)$，对 $norm(x) <= r_1$ 有 $norm(F_i(x, a)) <= C_0 a_1 + C_0 r_1^2 <= frac(3, 4) r_1$，闭球的不变性与 $frac(3, 4)$ 的压缩估计由同一不等式的差商形式得到。再用压缩映射原理得存在唯一性；把 $x = F_i(x, a)$ 代入并迭代一次即得线性振幅界，两个不动点相减后利用参数的 Lipschitz 性即得后一估计。]

例如实直线上的 $F(x, a) = a + x^2$ 以 $C_0 = a_0 = b_0 = L_0 = 1$ 满足全部条件，此时 $r_1 = frac(1, 4)$、$a_1 = frac(1, 8)$；而当 $a > frac(1, 4)$ 时方程 $a + x^2 = x$ 无实解，在 $a = 0$ 时 $x = 0$ 与 $x = 1$ 都是 $lr([-1, 1])$ 内的不动点，说明参数的小性与闭球的限制都不可去掉。

下面转向用于数值验证的定量版本。设 $E$ 为实 Banach 空间，$T : E -> E$ 在闭球 $overline(B)(overline(x), r)$ 上 Fréchet 可微，并设
$ norm(T(overline(x)) - overline(x)) <= Y $，$ norm(D T(overline(x))) <= Z_1 $，$ norm(D T(z) - D T(overline(x))) <= Z_2 norm(z - overline(x)) $。
二次半径多项式定义为
$ p(r) = Y + (Z_1 - 1) r + frac(1, 2) Z_2 r^2 $。

#theorem[半径多项式压缩定理][在上述假设下，若 $p(r) <= 0$，则 $T$ 把 $overline(B)(overline(x), r)$ 映入自身；若此外 $Z_1 + Z_2 r < 1$，则 $T$ 在该球上以 $Z_1 + Z_2 r$ 为压缩常数，从而在该球中有唯一不动点。]

#proof[二阶 Taylor 余项给出 $norm(T(z) - overline(x)) <= Y + Z_1 r + frac(1, 2) Z_2 r^2 <= r$，故闭球自映；对两点作同样的中值型估计得 Lipschitz 常数 $Z_1 + Z_2 r$，压缩映射原理给出唯一性。]

将其用于 Newton 型算子 $T(x) = x - A(F(x))$，其中 $A$ 是导数的近似逆。若 $A$ 单射，则 $T$ 的不动点恰为 $F$ 的零点；$A$ 的单射性可由 Neumann 级数给出的满射性（$norm("id" - A compose B) < 1$ 蕴含 $A$ 满射）与“有限维投影加尾部”的分块单射性自动得到，于是得到球内唯一零点定理。例如取 $F(x) = x^2 - 2$、$overline(x) = frac(3, 2)$、$r = frac(1, 4)$、$Y = frac(1, 12)$、$Z_1 = 0$、$Z_2 = frac(2, 3)$，则 $p(frac(1, 4)) = - frac(7, 48) <= 0$，从而 $lr([frac(5, 4), frac(7, 4)])$ 中有唯一零点；反之 $x^2 + 1$ 在 $overline(B)(0, frac(1, 2))$ 上的半径多项式取正值，故无零点。此外，若非扩张映射 $S$ 保持区域 $D$ 及 $D$ 上 $F$ 的零点并固定 $overline(x)$，则该唯一零点 $tilde(x)$ 满足 $S(tilde(x)) = tilde(x)$。

设 $E$ 为实赋范空间，$R >= 0$。称连续映射 $V : E -> E$ 满足 Schaefer 先验界，如果凡是满足 $u = theta V(u)$ 且 $theta in lr([0, 1])$ 的 $u$ 都满足 $norm(u) <= R$；这等价于解集 $lr(\{ u in E | exists theta in (0, 1), u = theta V(u) \})$ 在 $E$ 中有界。

#theorem[局部化 Leray–Schauder–Schaefer 定理][若 $V$ 满足 Schaefer 先验界，并把闭球 $overline(B)(0, R + 1)$ 映入某个紧集，则 $V$ 有不动点 $u$，且 $norm(u) <= R$。]

#proof[用径向收缩 $w mapsto min(1, frac(R + 1, norm(w))) w$ 截断 $V$，得到把 $overline(B)(0, R + 1)$ 映入自身且像相对紧的连续映射，由闭球上的 Schauder 不动点定理得到不动点 $u$。若 $norm(u) = R + 1$，则 $u = theta V(u)$ 且 $theta < 1$，与先验界矛盾，故 $norm(u) <= R$，此时截断映射与 $V$ 重合。]

在实直线上紧性条件自动满足：只要 $V$ 连续且满足先验界，即可在 $overline(B)(0, R)$ 中得到不动点。

再看一致凸性提供的迭代工具。$E$ 一致凸当且仅当对每个 $0 < epsilon <= 2$ 存在 $delta > 0$，使单位闭球中满足 $norm(s - t) >= epsilon$ 的 $s, t$ 都有 $norm(frac(s + t, 2)) <= 1 - delta$。

#lemma[Schu 引理][设 $E$ 一致凸，$0 < p <= q_n <= r < 1$，且 $"limsup" norm(s_n) <= g$、$"limsup" norm(t_n) <= g$。若 $norm((1 - q_n) s_n + q_n t_n) -> g$，则 $norm(s_n - t_n) -> 0$。]

#proof[对凸组合的范数作一致凸的中点型估计；若差范数不趋于零，则可抽出与 $q_n in lr([p, r])$ 相容的分离子列，使凸组合的范数严格小于 $g$ 某个固定量，与假设矛盾。]

#theorem[Xu 不等式][设 $E$ 为一致凸实赋范空间，$p > 1$，$r > 0$。则存在 $lr([0, infinity))$ 上连续、严格递增的凸函数 $g$，$g(0) = 0$，使对任意 $norm(x), norm(y) <= r$ 及 $0 <= t <= 1$ 有
$ norm((1 - t) x + t y)^p <= (1 - t) norm(x)^p + t norm(y)^p - g(W_p(t)) norm(x - y)^p $，
其中 $W_p(t) = t (1 - t)^p + t^p (1 - t)$ 满足 $2^(1 - p) min(t, 1 - t) <= W_p(t) <= 2 min(t, 1 - t)$。反之，对每个 $p > 1$ 与 $r > 0$ 存在这样的 $g$ 即刻画 $E$ 的一致凸性。]

实直线上 $p = 2$ 时有精确恒等式 $abs(t s + (1 - t) u)^2 = t abs(s)^2 + (1 - t) abs(u)^2 - W_2(t) abs(s - u)^2$；而在赋上确界范数的 $RR^2$ 上，该不等式对任何 $p > 1$ 都失效，可见一致凸性不可去。

最后考虑一维迭代。称 $h : RR -> RR$ 在 $s$ 上是 $L$-下 Lipschitz 的，如果对 $s$ 中 $y < x$ 有 $- L (x - y) <= h(x) - h(y)$；这等价于 $x mapsto h(x) + L x$ 在 $s$ 上单调。Krasnoselskii 平均算子为 $T_t(x) = (1 - t) x + t h(x)$。

#theorem[Hillam 定理][设 $h$ 在 $lr([a, b])$ 上连续且自映，并在该区间上 $L$-下 Lipschitz，$L >= 0$。则对 $0 < t <= frac(1, 1 + L)$ 与任意 $x_0 in lr([a, b])$，迭代 $x_(n + 1) = T_t(x_n)$ 收敛于 $h$ 在该区间中的一个不动点。]

#proof[由 $t (1 + L) <= 1$ 知 $T_t$ 在区间上单调，故迭代序列单调且有界，从而收敛；连续性给出极限为不动点。]

这一结论对单侧区间 $lr([a, c])$（在 $[a, c]$ 上 $x < h(x)$（$x != c$）且 $h(c) = c$）及其镜像同样成立，并给出实直线上的单调或振荡二分。若 $h$ 在 $lr([a, c])$ 上可微、二阶导数在开区间上存在、$h(c) = 0$、$h$ 在 $[a, c)$ 上不为零且 $h(x) h''(x) >= 0$，则 Newton 迭代从任意初值单调收敛于 $c$。例如 $h(x) = 1 - x^2$ 在 $lr([0, 1])$ 上是 $2$-Lipschitz 的自映但不是压缩映射，其 Picard 迭代在 $0$ 与 $1$ 之间振荡，而 $t = frac(1, 3)$ 的 Krasnoselskii 迭代收敛。

设 $B$ 为 $E$ 上的内积型双线性形式，$w_0, dots, w_m$ 为残差窗口。单纯形约束的 Anderson 混合在概率单纯形上极小化 $norm(sum_j alpha_j w_j)_B$；极小值总存在，并由一阶变分不等式刻画。深度为 $1$ 时，无约束的尾权有闭式 $alpha_1 = frac(B(w_0, w_0 - w_1), norm(w_0 - w_1)_B^2)$（分母为零时取 $0$）且唯一；单纯形约束的尾权只需把它截断到 $lr([0, 1])$。这些权可组织成动态深度 $m_k <= min(k, m)$ 的尾部轨道，在 $k >= N$ 之后成立的移位尾部递推把根的 $R$-线性收敛率传递到尾部。

== 双线性压缩、模度量空间与强非扩张算子

设 $X$ 是赋范空间，$B : X times X -> X$ 为连续双线性映射。算子范数界 $norm(B) <= eta$ 与逐点估计 $norm(B(x, y)) <= eta norm(x) norm(y)$ 彼此等价，其中 $eta >= 0$。由恒等式
$ B(x, x) - B(y, y) = B(x - y, x) + B(y, x - y) $
得到二次部分的 Lipschitz 估计
$ norm(B(x, x) - B(y, y)) <= eta (norm(x) + norm(y)) norm(x - y) $。
因此，只要 $norm(x_0) + eta R^2 <= R$，闭球 $overline(B)(0, R)$ 就被下述映射映入自身，且其上的 Lipschitz 常数为 $2 eta R$。

#definition[二次不动点映射][对 $x_0 in X$，定义 $T_(x_0, B) : X -> X$ 为 $T_(x_0, B)(x) = x_0 + B(x, x)$。]

#theorem[双线性压缩不动点定理][设 $X$ 是非平凡赋范数域 $bb(K)$ 上的 Banach 空间，$eta > 0$，$norm(B) <= eta$，且 $4 eta norm(x_0) < 1$。则方程 $x = x_0 + B(x, x)$ 在开球 $B(0, (2 eta)^(-1))$ 内有唯一解 $x$，并且 $norm(x) <= 2 norm(x_0)$。]

#proof[取 $R = 2 norm(x_0)$，闭球 $overline(B)(0, R)$ 不变，而 $T_(x_0, B)$ 在其上以 $4 eta norm(x_0) < 1$ 为压缩常数，故压缩映射原理给出解及其范数界。球内唯一性直接由二次估计得到，不需要完备性。]

从 $x^((0)) = 0$ 出发的迭代 $x^((n+1)) = x_0 + B(x^((n)), x^((n)))$ 始终留在该闭球中，并以几何速率
$ norm(x^((n)) - x) <= 2 norm(x_0) (4 eta norm(x_0))^n $
收敛；解还满足 $norm(x - x_0) <= 4 eta norm(x_0)^2$，并且对 $x_0$ 局部 Lipschitz 依赖。保持 $x_0$ 且与 $B$ 交换的压缩加法映射必保持该解。以 $B(x, y) = x y$、$eta = 1$、$x_0 = 3/16$ 为例，小解为 $1/4$，而 $3/4$ 是球外另一解，说明唯一性半径不可扩大；$x_0 = 1/4$ 为临界情形，$x_0 > 1/4$ 时实解不存在。

下面转向取值于有序模的度量。设 $R$ 是偏序拓扑环，$E$ 是拓扑 $R$-模。闭子集 $P subset E$ 称为有序模锥，若它非空、含零、不等于 $lr(\{ 0 \})$，并且对非负标量 $a, b$ 及 $x, y in P$ 有 $a dot x + b dot y in P$。它诱导出平移不变的锥序 $prec.eq$（即 $y - x in P$）及其严格形式，锥内部的元素则给出更强的序。

#definition[模度量][设 $P$ 是 $E$ 中的有序模锥。映射 $d : X times X -> E$ 称为 $X$ 上的 $R$-度量，若 $0 prec.eq d(x, y)$，$d(x, y) = 0$ 当且仅当 $x = y$，$d$ 对称，且 $d(x, z) prec.eq d(x, y) + d(y, z)$。]

收敛性由锥内部控制：对每个内部元 $c$，最终有 $d(x_n, l) prec c$；类似地定义锥 Cauchy 列与完备性。在有限维实向量空间中，矩阵按元素比较给出偏序环，其算子范数拓扑与乘积拓扑一致，非负象限是关于该矩阵作用的有序模锥，其内部为严格正象限。

#theorem[矩阵诱导的模度量][设 $n$ 有限，$A$ 是元素非负的实方阵，且每一列至少有一个严格正的元素。则
$ d_A(x, y) = A (abs(x_j - y_j))_j $
是 $bb(R)^n$ 上关于非负象限锥的 $R$-度量。若 $A$ 元素非负且复谱半径小于 $1$，则 $A$ 属于几何级数类，即 $sum_(j >= 0) A^j$ 在该拓扑中收敛。]

该框架还包含比较函数、弱相容映射对以及条件 $(C)$ 压缩等概念，其定义均以锥序表述。

最后考虑实内积空间 $E$ 上的迭代算法。算子 $T$ 称为满足条件 $(S)$，若对任意差有界的两列 $(x_n)$、$(y_n)$，由
$ norm(x_n - y_n) - norm(T x_n - T y_n) -> 0 $
可推出 $(x_n - y_n) - (T x_n - T y_n) -> 0$。非扩张且满足条件 $(S)$ 的算子称为强非扩张算子；恒等算子与平移共轭保持这一性质，而反射 $x mapsto -x$ 不满足条件 $(S)$。

#definition[平均算子与强非扩张性][设 $alpha in (0, 1)$。$T$ 称为 $alpha$-平均的，若它可写成恒等算子与某个非扩张算子的凸组合。实内积空间上的 $alpha$-平均算子都是强非扩张的；特别地，$lambda in (0, 2)$ 时坚定非扩张算子的 $lambda$-松弛是强非扩张的。]

平均算子对复合封闭：有限个平均算子的复合仍为平均算子，若它们有公共不动点，则复合的不动点集等于各不动点集的交。对非空闭凸集 $C$，反射 $cal(R)_C = 2 P_C - I$ 是非扩张的；由有限族 $lr(\{ C_i \})$ 的反射复合 $cal(V)$ 得到的 Douglas–Rachford 算子 $cal(T) = frac(1, 2)(I + cal(V))$ 是坚定非扩张的，从而是 $1/2$-平均的、强非扩张的，并且当交集内部非空时其不动点集恰为交集。

#theorem[Dye–Reich 收敛定理][设 $E$ 是实 Hilbert 空间，$T_0, dots, T_(m-1)$ 是强非扩张算子，且 $inter.big_i "Fix"(T_i) != emptyset$。若指标列 $h : bb(N) -> lr(\{ 0, dots, m - 1 \})$ 是 $M$-准周期的，即每个长度为 $M$ 的连续窗口都取遍全部指标，则无约束乘积 $P_n = T_(h(n)) circle.small dots.c T_(h(0))$ 生成的序列 $(P_n x)$ 弱收敛于 $inter.big_i "Fix"(T_i)$ 中的一点。]

#proof[轨道关于公共不动点集是 Fejér 单调的，因而有界。由准周期性可抽取指标块，使每个算子在块中出现的次数一致；结合强非扩张性与有界序列的弱聚点引理，可得每个弱聚点都是公共不动点，而不同子列的弱聚点必相同。]

在闭凸集上，非扩张算子满足 Opial 的弱闭性原理，于是渐近正则的非扩张算子的 Picard 序列弱收敛于其不动点；这正是上述结论在单算子情形下的形式。

== 剪切流稳定性、点涡动力学与 Fock 空间上的算子

设 $U$ 为区间 $[a,b]$ 上的速度剖面，$k in bb(R)$ 为波数，$c in bb(C)$ 为复相速度。函数 $phi$ 称为 Rayleigh 剪切模态，若 $phi(a)=phi(b)=0$、在 $[a,b]$ 上二阶连续可微且满足 $ (U(y)-c)(phi''(y)-k^2 phi(y))-U''(y)phi(y)=0. $ 相应的 Rayleigh 泛函为 $ cal(Q)_k(phi;a,b)=integral_a^b (abs(phi'(y))^2+k^2 abs(phi(y))^2) dif y. $

#theorem[Rayleigh、Fjørtoft 与 Howard 定理][设 $U$ 与 $U''$ 在 $[a,b]$ 上连续，且存在模态使 $op("Im")(c)!=0$。则
$ integral_a^b frac(U''(y),abs(U(y)-c)^2)abs(phi(y))^2 dif y=0. $
因此存在 $y_* in (a,b)$ 使 $U''(y_*)=0$；并且对每个 $U_s in bb(R)$，存在 $y in (a,b)$ 使 $U''(y)(U(y)-U_s)<0$。若 $op("Im")(c)>0$ 且 $U_min<=U(y)<=U_max$，则 $c$ 位于以 $[U_min,U_max]$ 为直径的半圆盘内。]

#proof[将模态方程乘以 $overline(phi)$ 并分部积分，得到 $ cal(Q)_k(phi;a,b)+integral_a^b frac(U''(y),U(y)-c)abs(phi(y))^2 dif y=0, $ 其虚部即第一式，其实部给出 $cal(Q)_k$ 的正性；拐点与 Fjørtoft 条件由被积函数的符号讨论得到。半圆盘结论则由约化振幅 $W=phi/(U-c)$ 的散度型方程乘以 $overline(W)$ 后取实部得到。]

平面无粘点涡动力学由 Biot–Savart 核 $K(z)=i z/(2 pi abs(z)^2)$ 给出：它在去心平面上无散且无旋，沿任意正向圆周的切向环量为 $1$。给定有限指标集上的环量 $Gamma_j$ 与位置 $z_j$，Kirchhoff 速度场为 $V_Gamma(z)_j=sum_k Gamma_k K(z_j-z_k)$，相互作用 Hamilton 量为 $H_Gamma(z)=frac(1,2)sum_(j,k)Gamma_j Gamma_k G(z_j-z_k)$，其中 $G(z)=-(2 pi)^(-1)op("log")abs(z)$。

#theorem[Kirchhoff 点涡系统的辛结构与守恒律][设 $z(t)$ 为无碰撞轨道并满足 $z'_j(t)=V_Gamma(z(t))_j$。则 $V_Gamma$ 是 $H_Gamma$ 的辛梯度，即对任意切向量 $dot(z)$ 有 $ D H_Gamma(z)(dot(z))=sum_j Gamma_j lr(chevron.l i V_Gamma(z)_j, dot(z)_j chevron.r). $ 沿轨道，线性冲量 $sum_j Gamma_j z_j$、角冲量 $sum_j Gamma_j abs(z_j)^2$、涡间位力 $sum_(j,k)Gamma_j Gamma_k abs(z_j-z_k)^2$ 以及 $H_Gamma$ 均为常数。若所有 $Gamma_k>=0$ 且 $Gamma_j>0$，则 $abs(z_j(t))$ 沿轨道有界。]

#proof[辛梯度表示来自 $G$ 的导数是垂直于径向的 $K$；各守恒律分别对应平移、旋转、缩放对称性及 Hamilton 量沿流的守恒，最后一个结论由角冲量的守恒与环量的非负性推出。]

在上半平面，核满足 $overline(K(w))=-K(overline(w))$，故不可穿透边界可由镜像法实现：把每个涡旋关于实轴反射为反号像涡，速度场取物理涡与像涡贡献之差，Hamilton 量为加倍系统相互作用能的一半。该速度场在无碰撞构型空间上任意阶光滑且局部 Lipschitz，故初值问题局部适定，且上半平面的轨道恰为反射对称的 Kirchhoff 轨道。沿轨道，水平冲量 $sum_j Gamma_j op("Im")(z_j)$ 与 Hamilton 量守恒。等环量对旋涡对、反号平移偶极子及平行于边界运动的单涡给出整体解；反之，静止的相异涡旋与非零环量的静止单涡都不是解。

Fock 空间一侧固定 $alpha>0$。对可测符号 $phi$，高斯热变换 $B_beta phi(z)=frac(beta,pi)integral_(bb(C)) phi(w)e^(-beta abs(z-w)^2) dif A(w)$ 与 $t$-Berezin 变换 $tilde(phi)_t=B_(alpha t/2)phi$ 在 $phi in "BMO"(bb(C),dif A)$ 时连续，并满足只依赖于 $beta$ 的估计 $ frac(beta,pi)integral_(bb(C)) abs(phi(w)-B_beta phi(z))e^(-beta abs(z-w)^2) dif A(w)<=C_beta norm(phi)_"BMO"；$ 属于 $L^infinity$ 与在无穷远处消失这两种性质均与参数无关。对正 Borel 测度 $mu$，其 Berezin 变换与球质量 $mu(B(z,delta))$ 在 $L^p$、$C_0$ 及格点序列的 $ell^p$、$c_0$ 意义下彼此等价。

Banach Fock 空间 $F_alpha^p$ 由满足 $f e^(-alpha abs(z)^2/2) in L^p$ 的整函数组成，范数随指标单调，故有连续包含 $F_alpha^p subset.eq F_alpha^q$；再生核 $K_z(w)=e^(alpha overline(z) w)$ 的范数恰为 $1$。在 $bb(C)^d$ 上，多指标偏导 $partial^beta$ 满足多元 Leibniz 法则，并与原点处的全纯 Taylor 系数相差一个阶乘。指数型整函数类 $cal(E)_d$ 等于 $union_(r>0) E_r^(d)$，其中 $E_r^(d)$ 以 $q_r(U)=sup_beta abs(partial^beta U(0))/r^(abs(beta))$ 为范数并与 $ell^infinity$ 线性等距，其 Taylor 多项式在 $s>r$ 的范数下以 $(r/s)^(m+1)$ 的速率收敛。平方可积整函数空间 $cal(F)_alpha^2(bb(C)^d)$ 以归一化单项式为标准正交 Hilbert 基，并满足 $ norm(f)^2=sum_beta frac((product_j (beta_j)!)abs(hat(f)(beta))^2,alpha^(abs(beta))). $ 对 $m<=n$，沿前 $m$ 个坐标的限制算子是压缩的，其伴随是柱状的最小 $L^2$ 全纯延拓，消失子空间的正交补给出正交 Bergman 投影。无界 Toeplitz 算子 $T_v h=P(v h)$ 定义在使 $v h$ 平方可积的元素上，并在由 $c<1/2$ 的高斯增长全纯函数组成的稠密子空间上保持不变。

#theorem[加权复合算子的有界性与复对称性][设 $psi,phi$ 为整函数。若对每个 $h in cal(F)_alpha^2(bb(C))$ 都有 $z mapsto psi(z)h(phi(z))$ 平方可积，则 $W_(psi,phi)h(z)=psi(z)h(phi(z))$ 定义有界算子，且 $ W_(psi,phi)^* K_w=overline(psi(w))K_(phi(w)), quad abs(psi(w))e^(alpha abs(phi(w))^2/2)<=norm(W_(psi,phi))e^(alpha abs(w)^2/2). $ 对仿射指数符号 $(C e^(D z), A z+B)$，条件 $norm(A)<1$，或 $norm(A)=1$ 且 $D+alpha A overline(B)=0$，保证有界性；给定仿射指数反酉共轭 $J$，$W_(psi,phi)$ 为 $J$-对称的当且仅当 $phi$ 是仿射映射而 $psi$ 是相应的指数型权函数。]

#proof[有界性由闭图定理得到，核的伴随公式由再生性直接验证；仿射指数情形通过在再生核上估值得到，复对称性判据则由共轭在再生核上的显式作用与核的完全性推出。]

== 迭代格式的标量递推与 Fejér 单调性

度量空间与内积空间中，松弛迭代与扰动迭代的收敛性大多归结为两类工具：非负标量序列所满足的递推不等式，以及迭代点到目标集的距离的逐点压缩。

#theorem[Robbins–Siegmund 递推][设非负实数列 $(u_n)$、$(alpha_n)$、$(b_n)$、$(epsilon_n)$ 满足
$ u_(n+1) <= (1 + alpha_n) u_n - b_n + epsilon_n $
并且 $sum_(n=0)^infinity alpha_n < infinity$、$sum_(n=0)^infinity epsilon_n < infinity$。则 $(u_n)$ 有上界并收敛于某个有限非负极限，耗散列 $(b_n)$ 可和且 $b_n -> 0$。]

#proof[逐次迭代递推，可把 $u_n$ 用初值、扰动的部分和以及乘积 $product_(k<n)(1+alpha_k)$ 控制。由 $sum_n alpha_n < infinity$，该乘积有界且收敛于正数，故 $u_n$ 有上界而 $sum_n b_n$ 有限。再由 $b_n -> 0$ 与扰动的可和性，即得 $u_n$ 收敛。]

其定量形式给出指数型 Grönwall 界：$u_n$ 不超过初值与扰动部分和之和经上述乘积放大所得的量。取 $alpha_n = 0$ 便得到加性准 Fejér 递推 $u_(n+1) <= u_n - b_n + epsilon_n$，此时只需扰动可和。

Halpern 迭代、粘性迭代与邻近点迭代的定量收敛率则归结为收缩型递推。

#theorem[Xu 的收缩扰动递推][设 $(U_k)$ 终归非负，$0 <= theta_k <= 1$，$gamma_k >= 0$，且终归有
$ U_(k+1) <= (1 - theta_k) U_k + theta_k epsilon_k + gamma_k $。
若 $sum_(k<n) theta_k -> infinity$，$sum_k gamma_k < infinity$，并且 $epsilon_k -> 0$，则 $U_k -> 0$。]

#proof[对 $U_k$ 超出任意 $delta > 0$ 的部分作归纳估计，把它与乘积 $product_(i<k)(1-theta_i)$ 比较。部分和发散使该乘积趋于零，而 $epsilon_k -> 0$ 与 $gamma_k$ 的可和性使余项可以任意小。]

把 $epsilon_k -> 0$ 换成 $op("limsup")_(k -> infinity) epsilon_k <= 0$，或改写成商形式 $U_(k+1) <= (1 - theta_k) U_k + zeta_k$ 并假设 $zeta_k / theta_k -> 0$，结论不变。部分和发散与 $zeta_k/theta_k -> 0$ 两个条件都不可省。

Sabach–Shtern 递推给出显式速率。设 $0 < gamma <= 1$，$2 <= N <= J$，$c_n <= L$，$s_0 <= L$，$a_n = N/(gamma (n+J))$，且 $s_(n+1) <= (1 - gamma a_(n+1)) s_n + (a_n - a_(n+1)) c_n$，则 $(s_n)$ 满足形如 $s_n <= K/(n+D)$ 的双曲界，从而可提取线性收敛速率 $phi(k) = K(k+1) - D$，即当 $n >= phi(k)$ 时 $s_n <= 1/(k+1)$。条件 $2 <= N$ 是精确的。

距离的逐点压缩由 Fejér 单调性刻画。设 $X$ 为伪度量空间，$C subset X$；若对每个 $z in C$ 与每个 $n$ 都有 $d(x_(n+1), z) <= d(x_n, z)$，则称 $(x_n)$ 关于 $C$ 是 Fejér 单调的。这一性质对目标集的缩小与指标平移封闭，常值序列关于任何集合都是 Fejér 单调的。若 $C$ 非空，则迭代点的值域有界，到每个锚点的距离单调收敛，到 $C$ 的下确界距离 $d(x_n, C)$ 也单调收敛。

#theorem[Fejér 单调序列的收敛][设 $X$ 为完备度量空间，$C$ 为非空闭集，$(x_n)$ 关于 $C$ 是 Fejér 单调的。若 $d(x_n, C) -> 0$，则 $(x_n)$ 强收敛于 $C$ 中某点。设 $E$ 为完备实内积空间，$(x_n)$ 关于非空集 $C subset E$ 是 Fejér 单调的，并且每个弱收敛子列的弱极限都属于 $C$，则 $(x_n)$ 弱收敛于 $C$ 中某点。]

#proof[强收敛情形由锚点距离的 Cauchy 性得到。弱收敛情形用到三点平方范数恒等式：若 $x_n$ 弱收敛于 $x^*$ 而 $y != x^*$，则终归有 $norm(x_n - x^*) < norm(x_n - y)$，从而 $op("liminf") norm(x_n - x^*) < op("liminf") norm(x_n - y)$，故弱聚点唯一。]

设 $E$ 为实内积空间。映射 $T$ 称为单调的，若 $lr(chevron.l T x - T y, x - y chevron.r) >= 0$；称为 $m$-强单调的，若该内积不小于 $m norm(x-y)^2$；称为 $beta$-余强制的，若 $beta norm(T x - T y)^2 <= lr(chevron.l T x - T y, x - y chevron.r)$；称为坚定非扩张的，若 $norm(T x - T y)^2 + norm((x - T x) - (y - T y))^2 <= norm(x - y)^2$。

#theorem[坚定非扩张算子的刻画][对实内积空间上的映射 $T$，以下条件等价：$T$ 坚定非扩张；$T$ 是 $1$-余强制的；$I - T$ 坚定非扩张；$2T - I$ 是 $1$-Lipschitz 的。此外，$T$ 坚定非扩张当且仅当它是 $1/2$-平均的，即 $T = 1/2 (I + N)$，其中 $N$ 是 $1$-Lipschitz 映射。]

#proof[由范数平方的展开式，坚定非扩张性可改写为 $1$-余强制性；对 $I - T$ 重复同一展开，并注意 $2T - I$ 的定义，即得其余等价。]

强单调算子在 $m >= 0$ 时单调，并满足 $m norm(x-y) <= norm(T x - T y)$；余强制算子给出 $beta^(-1)$-Lipschitz 界；两类算子对加法与非负数乘封闭。若 $A$ 单调，$gamma > 0$，而 $J$ 满足预解式恒等式 $x = J x + gamma A (J x)$，则 $J$ 坚定非扩张，且 $J x = x$ 当且仅当 $A x = 0$。Browder 的半闭原理说：若 $S$ 是 $1$-Lipschitz 的，$x_n$ 弱收敛于 $x^*$，而 $x_n - S x_n$ 依范数收敛于 $y$，则 $S x^* = x^* - y$；特别地，当残差范数趋于零时 $x^*$ 是 $S$ 的不动点。

设 $N$ 是 $1$-Lipschitz 映射且不动点集非空，$mu_n in [0,1]$。则 Krasnoselskii–Mann 迭代 $x_(n+1) = (1 - mu_n) x_n + mu_n N x_n$ 关于 $N$ 的不动点集是 Fejér 单调的，并且 $sum_n mu_n (1 - mu_n) norm(x_n - N x_n)^2 < infinity$；若还有 $sum_n mu_n (1 - mu_n) = infinity$，则 $norm(x_n - N x_n) -> 0$。

设 $E$ 为实赋范空间，$f: E -> bb(R)$ 在 $y$ 处 Fréchet 可微。Bregman 散度定义为 $D_f(x, y) = f(x) - f(y) - f'(y)(x - y)$；它在对角线上为零，对势函数的线性组合是线性的，并且对连续线性泛函与常数扰动不变。

#theorem[Bregman 散度的恒等式与一阶刻画][对任意 $x, y, z in E$，
$ D_f(x, z) = D_f(x, y) + D_f(y, z) + (f'(y) - f'(z))(x - y) $，
且 $D_f(x, y) + D_f(y, x) = (f'(x) - f'(y))(x - y)$。若 $s$ 为凸集，则 $f$ 在 $s$ 上是 $m$-强凸的，当且仅当对一切 $x, y in s$ 有 $f(x) >= f(y) + f'(y)(x - y) + m/2 norm(x - y)^2$，也当且仅当 $f'$ 在 $s$ 上是 $m$-强单调的。]

#proof[前两式由定义直接展开得到。强凸性的两个刻画互推，只需在两点上写出切线下界并相加、相减。]

取 $m = 0$ 得凸性的一阶刻画，严格凸性对应严格不等式与导数的严格单调性。若 $f'$ 在凸集上是 $L$-Lipschitz 的，则 $abs(D_f(x, y)) <= L/2 norm(x - y)^2$，并有下降界 $f(x) <= f(y) + f'(y)(x - y) + L/2 norm(x - y)^2$。Baillon–Haddad 定理断言：若 $f$ 凸且可微，其梯度映射 $g$ 是 $L$-Lipschitz 的，则 $g$ 是 $1/L$-余强制的。例：$f(x) = 1/2 norm(x)^2$ 给出 $D_f(x, y) = 1/2 norm(x - y)^2$，而 $-1/2 norm(x)^2$ 的散度严格为负。

#theorem[线性算子与坚定非扩张激活的级联][设 $U_n: cal(H)_n -> cal(H)_(n+1)$ 为有界线性算子，$Q_n$ 为坚定非扩张映射，$S_m$ 为 $Q_m, U_m, dots, Q_1, U_1$ 的逐层复合。由切片范数递推定义的复杂度系数 $theta_0 = 1$、$theta_n = sum_(i<n) theta_i norm(U_(n-1) dots U_i)$ 满足
$ norm(U_m dots U_0) <= theta_m / 2^(m-1) <= product_(k=0)^(m-1) norm(U_k) $，
并且 $norm(S_m x - S_m y) <= theta_m / 2^(m-1) norm(x - y)$。]

#proof[把复合算子按最后一层的下标展开，得到 $theta_m$ 等于对切割点集合求和的切片范数乘积之和；上述两侧估计由逐项比较得到，而 Lipschitz 界由对层数的归纳得到。]

== 带限函数、几乎周期函数与傅里叶逼近

设 $E$ 为有限维实内积空间，$H$ 为复希尔伯特空间。角频率 Bochner–傅里叶变换由 $(cal(F)_B f)(xi) = (2 pi)^(-d/2) integral_E e^(-i lr(chevron.l x, xi chevron.r)) f(x) dif x$ 给出，它在 $L^2(E; H)$ 上延拓为酉等价，并在 $L^1 inter L^2$ 上几乎处处与此积分一致；相应的 Parseval 恒等式、反射反演公式与高斯不动点性质随之成立。

#definition[带限函数][设 $sigma >= 0$。若 $f in L^2(E; H)$ 的傅里叶变换在 $lr(\{ xi in E | norm(xi) > sigma \})$ 上几乎处处为零，则称 $f$ 为 $sigma$-带限的。]

带限函数属于所有阶的 Sobolev 空间，因而几乎处处等于光滑函数；其平方可积谱支集有界，故逆变换可写成显式积分。在实直线上，核 $k_sigma (t) = (sigma / pi) "sinc" (sigma t)$ 是 $sigma$-带限的，满足再生性质 $integral f(t) k_sigma (t - s) dif t = f(s)$（$f$ 连续且 $sigma$-带限）与 $integral k_sigma (t)^2 dif t = sigma / pi$；而高斯函数对任何带宽都不带限。

#theorem[Bernstein 不等式][设整函数 $F$ 满足 $norm(F(z)) <= M e^(sigma abs("Im" z))$，$sigma >= 0$。则对任意 $x in bb(R)$ 有 $norm(F'(x)) <= sigma M$；若 $f$ 为连续 $sigma$-带限函数且 $norm(f) <= M$，则 $norm(f^((N))(x)) <= sigma^N M$。]
#proof[由 Phragmén–Lindelöf 原理把实轴上的界延拓到半平面，再用半径 $N / sigma$ 圆上的 Cauchy 估计；带限情形经整延拓化归。迭代差分给出样本收缩界 $norm((Delta_T^N f)(x)) <= (T sigma e)^N M$。]

对有界连续函数，若其缓增分布的傅里叶变换在支集与 $I$ 不交的一切 Schwartz 函数上为零，则称它分布带限于 $I$。当 $I$ 紧时，范数不超过 $1$ 的此类函数在局部一致度量下构成紧空间，其中元素满足只依赖于 $I$ 的一致 Lipschitz 界；平移保持谱支集，复共轭把谱支集反射为 $-I$。若 $2 a d < 1$，带限于 $[-a, a]$ 的有界连续函数由其在格点 $d bb(Z)$ 上的取值唯一确定；临界情形 $2 a d = 1$ 失效，$x |-> sin(pi x / d)$ 即为反例。

在周期为 $T$ 的加法圆周上，用归一化 Haar 概率测度定义傅里叶系数 $hat(f)(n)$。

#theorem[Hausdorff–Young 不等式][设 $1 <= p <= 2$，$q$ 为其共轭指数。则 $f |-> hat(f)$ 是 $L^p$ 到 $ell^q(bb(Z))$ 的压缩算子，范数恰为 $1$；$p = 2$ 时为等距。]
#proof[端点 $p = 1$ 来自逐点界 $norm(hat(f)(n)) <= integral norm(f(theta)) dif theta$，$p = 2$ 即 Parseval 恒等式，中间情形由插值得到；单模特征给出等号。]

Bernstein 定理断言，圆周上指数 $alpha > 1 / 2$ 的 Hölder 函数具有绝对收敛的傅里叶级数，并逐点无条件收敛到自身；Lipschitz 情形是其特例，偶函数则化为余弦级数。圆周上的 Sobolev 乘子按符号逐频作用，绝对导数 $|D|$ 以 $2 pi abs(n) / T$ 为符号，正频与负频投影给出 Hardy 分解；光滑实函数乘法与 Hardy 投影的交换子在高频处按任意幂次衰减。

#definition[Bohr 几乎周期函数][设 $E$ 为半赋范加法交换群。连续函数 $f : E -> F$ 称为 Bohr 几乎周期的，如果对每个 $epsilon > 0$，其 $epsilon$-几乎周期集 $lr(\{ tau in E | forall x, norm(f(x + tau) - f(x)) < epsilon \})$ 相对稠密。]

#theorem[Bochner 定理][设 $E$ 为真空间，$f$ 有界连续。则 $f$ 几乎周期当且仅当其平移族在有界连续函数空间中完全有界；若 $F$ 完备，则等价于平移族的闭包紧。]
#proof[正向由几乎周期集的相对稠密性构造有限 $epsilon$-网；反向由完全有界性提取相对稠密的几乎周期。]

实直线的 Bohr 紧化实现为 $bb(T)^bb(R)$ 中全体（不必连续）同态构成的闭子群，其上赋归一化 Haar 概率测度；特征 $chi_lambda$ 给出它的全部连续特征，并生成一致稠密的 $*$-子代数。Besicovitch 空间 $"AP"^2(bb(R))$ 是三角多项式在平均内积下的完备化，它与 $L^2(bb(R)_B)$ 及 $ell^2(bb(R))$ 酉同构；Bochner–Fejér 核给出保持 Bohr 谱包含关系的三角多项式一致逼近。几乎周期函数对有限乘积、和与一致极限封闭，有限族共享相对稠密的几乎周期集，而在无穷远处消失的几乎周期函数只有零。

其余方向各有一个明确结论。Carleman 唯一性定理说，满足指数型增长界并在一列正实数 $lambda_n$ 上消失的整函数，在 $liminf_(n -> infinity) n / lambda_n > sigma / pi$ 时恒为零，由此得到非谐指数族在 $[-sigma, sigma]$ 上的完备性，以及 Nyquist 间距下的双边正交基；临界密度下结论失效。Chang 的大谱定理断言，有限交换群上子集 $A$ 的 $alpha$-大谱中，离解子集的大小受 $alpha^(-2) log(abs(G) / abs(A))$ 控制，且存在少量特征生成其大谱。Sahasrabudhe 的有界复杂度定理指出，整系数取自有限集且零点个数有界的三角多项式，其频率区间可分成少于 $D$ 段，使系数在每段上以 $D$ 为周期；两个假设都不可去。坐标盒上的傅里叶模式关于归一化体积正交归一，并满足 Parseval 恒等式、卷积公式与逐点反演；欧氏球与环的示性函数的傅里叶变换由 Bessel 函数给出。单位圆上，等距配置对系数在 $1 + X$ 中非负的多项式势是普遍最优的。此外还有交错对数与锯齿级数的逐点收敛与可积控制、块状卷积与分块离散傅里叶变换的反演和 Parseval 恒等式、Abel 正则化的尾矩反演，以及实解析函数次水平集的非集中估计。

== 圆周、离散群与紧群上的傅里叶展开

设 $T>0$，以 $lambda$ 记加法圆周 $bb(R)/T bb(Z)$ 上的归一化 Haar 概率测度，$hat(f)(n)$ 记 $f$ 的复 Fourier 系数。把复模式拆成余弦与正弦两族实模式，即得实三角展开。

#definition[实三角系数][设 $f : bb(R)/T bb(Z) -> bb(R)$ 可积。对 $n >= 1$ 令
  $ a_n(f) = 2 integral f(theta) cos(n theta) dif lambda(theta), quad b_n(f) = 2 integral f(theta) sin(n theta) dif lambda(theta), $
  并以 $a_0(f)/2$ 为常数项。$N$ 次实部分和为
  $ a_0(f)/2 + sum_(n=1)^N (a_n(f) cos(n theta) + b_n(f) sin(n theta)). $]

实系数与复系数只差取实部或虚部。实部分和在 $L^2$ 中收敛到 $f$，并有相应的 Parseval 恒等式；有理系数的三角多项式在连续函数空间中依一致范数稠密，因而也在 $L^2$ 中稠密。

#theorem[M. Riesz 投影与周期共轭][设 $1<p<infinity$。把 $L^p(lambda)$ 函数映为其严格正频率部分的投影 $P_+$ 是有界线性算子；周期共轭算子 $tilde(H) = -i (2 P_+ - upright("id") + P_0)$ 亦有界，且满足 $tilde(H)(tilde(H) f) = -(f - hat(f)(0))$。对称部分和算子 $S_N$ 的算子范数关于 $N$ 一致有界。]

#proof[出发点是解析三角多项式的偶次幂不等式 $norm(op("Im") F)_(2m) <= 4^m norm(op("Re") F)_(2m)$，它由展开 $F^(2m)$ 并利用正频率使积分为零得到；再由偶次幂的稠密性、对偶与调制得到一般指标下的有界性。]

在有限循环群 $bb(Z)/L bb(Z)$ 上，酉离散 Fourier 变换由矩阵 $F_n$ 给出，其元素为 $(F_n)_(k j) = n^(-1/2) exp(-2 pi i k j / n)$。循环卷积满足 $F_n (x ast y) = sqrt(n) (F_n x) dot.o (F_n y)$，并有 $sum_k norm(hat(f)(k))^2 = L sum_j norm(f(j))^2$。

#theorem[循环矩阵的谱分解][设 $C(v)$ 为由 $v in bb(C)^n$ 生成的循环矩阵。则
  $ C(v) = F_n^H op("diag")(sqrt(n) F_n v) F_n, $
  其行列式为 $product_k sqrt(n) (F_n v)_k$，且 $C(v)$ 可逆当且仅当这些特征值均非零。反之，复 $n$ 阶矩阵被 $F_n$ 酉对角化当且仅当它是循环矩阵。]

#proof[把 $C(v) x$ 写成循环卷积并应用卷积定理即得谱分解；逆向由 $F_n$ 的酉性与平移不变性直接比较得到。]

在矩形网格上，二维酉变换是 $F_(n_r) times.o F_(n_c)$；对行、列同时周期平移不变的矩阵恰被它酉对角化，自相关函数满足 Wiener–Khinchin 型恒等式，其四阶矩满足 Parseval 型等式，扁平化后的结论相同。按 2 的幂递推的 Cooley–Tukey 分解把长度 $N$ 的变换的计算量降到 $3 N log_2 N / 2$ 次复运算；离散 Haar 小波变换在任意层数上保持内积与能量。步长为 $d$ 的规则抽取在谱域表现为混叠：$F (S^H S) F^H = (1/d) (J_d times.o I_n)$，再经混叠纤维的聚类置换化为块对角形式。四型离散余弦变换矩阵则同时对称、正交规范且为对合。

#proposition[Donoho–Stark 支集不等式][对 $bb(Z)/L bb(Z)$ 上任一非零复值函数 $f$，
  $ L <= abs(op("supp") f) dot abs(op("supp") hat(f)). $
  偶数示性函数在 $bb(Z)/4bb(Z)$ 上取到等号。]

#proof[把 $norm(f)_2^2$ 分别在时域与频域展开，再用 Cauchy–Schwarz 不等式比较两边即得。]

设 $G$ 为紧拓扑群，$(rho_i)$ 为一族不可约表示模型，$d_i$ 为其维数。对 Banach 空间 $E$ 值函数定义半双线性系数 $hat(f)_i (xi, eta) = integral_G lr(chevron.l rho_i(x)^* xi, eta chevron.r) f(x) dif x$；系数族按 $sum_i d_i sum_(a, b) norm(hat(f)_i (e_b, e_a))^p < infinity$ 组成加权序列空间 $cal(S)_p$。

#theorem[紧群上的 Plancherel 等距][在不可约表示骨架上，$f |-> hat(f)$ 给出 $L^2(G; E)$ 到 $cal(S)_2$ 的线性等距同构，其逆为逐表示求和的 Fourier 综合；特别地
  $ norm(f)_2^2 = sum_i d_i sum_a sum_b norm(hat(f)_i (e_b, e_a))^2. $
  若 $1<=p<=2$ 且 $q$ 与 $p$ 共轭，则 $cal(S)_p$ 中的系数族可综合为 $L^q(G; E)$ 中的元素。]

#proof[有限支撑综合的 Schur 正交性给出范数公式，Bessel 不等式保证系数族落在 $cal(S)_2$ 中，再由 Fourier 系数唯一性得到满射。]

圆周上的余弦多项式在 $[0, pi]$ 上非负时满足 Fejér 型系数界 $abs(c_k) <= 2 c_0$，非零时为严格不等号；Egerváry–Szász 极值多项式可写成平方模，并在首项系数达到极值时唯一。

#theorem[有限余割平方和][对 $1<=n$ 与 $j<=n$，
  $ sum_(k=1)^(n-1) frac(cos(2 pi k j / n), sin(pi k / n)^2) = frac(n^2 - 6 n j + 6 j^2 - 1, 3). $
  取 $j=0$ 得 $sum_(k=1)^(n-1) frac(1, sin(pi k / n)^2) = frac(n^2 - 1, 3)$。]

#proof[把被求和项写成单位根弦长的二次差分，再用去点几何特征和的取值（$n divides m$ 时为 $n-1$，否则为 $-1$）对 $m$ 求和。]

复对称矩阵 $A$ 的实部正定时，$x |-> exp(-x^top A^(-1) x / 4)$ 的 Fourier 变换为 $exp(-4 pi^2 xi^top A xi)$，其中行列式平方根取由单位矩阵处取值 $1$ 唯一确定的连续分支。指数型小于 $pi$ 的整函数若在充分长的整数区间上为零则恒为零；Duffin–Schaeffer 定理给出 $L^2([-pi, pi])$ 上的非谐 Fourier 框架；de Leeuw–Kahane–Katznelson 定理表明平方可和是存在连续 Fourier 控制的精确条件。区间上的 Dirichlet 正弦系构成 $L^2(0, pi)$ 的正交规范基并给出加权 Sobolev 尺度，一维离散 Dirac 游走的传播子有精确的 Fourier 积分表示，有限交换群上的 Delsarte 方法则用 Fourier 系数非负的检验函数给出差集回避集的大小上界。

== 傅里叶分析：算子界、特殊核与正交展开

设 $E$ 为非平凡有限维实内积空间，$cal(S)(E)$ 为其上的 Schwartz 函数空间，$cal(F)$ 为傅里叶变换。对 $1 <= p <= 2$，以 $p'$ 记 $p$ 的共轭指数。

#theorem[傅里叶变换的 $L^p$ 延拓][设 $1 <= p <= 2$。傅里叶变换由 $cal(S)(E)$ 唯一地连续线性延拓为算子 $cal(F)_p : L^p(E) -> L^(p')(E)$，且 $norm(cal(F)_p) <= 1$。它在 $p = 2$ 时与酉的 $L^2$ 傅里叶变换几乎处处一致，在 $L^1(E) inter L^p(E)$ 上与经典傅里叶积分一致。]
#proof[由 $cal(S)(E)$ 在 $L^p(E)$ 中的稠密性以及 $p = 1$、$p = 2$ 两端的估计作插值；端点处的恒等由 Plancherel 定理给出。]

平移把 $cal(F)_p f$ 变为乘以 $xi |-> e^(2 pi i lr(chevron.l xi, h chevron.r))$ 的函数，差分 $x |-> f(x + h) - f(x)$ 则变为乘以 $e^(2 pi i lr(chevron.l xi, h chevron.r)) - 1$。更一般地，满足 Lizorkin 符号界的乘子在伸缩 $xi |-> c xi$ 下其常数按 $abs(c)^(- beta)$ 改变，因而可由 $cal(S)(E)$ 连续延拓为 $L^q(E) -> L^s(E)$ 的算子，范数不超过符号界常数。

#theorem[指数条件的必要性][若存在常数 $C$ 使 $norm(cal(F) phi)_(L^q) <= C norm(phi)_(L^p)$ 对一切 $phi in cal(S)(E)$ 成立，则 $p <= 2$ 且 $q = p'$。]
#proof[取复高斯 $phi_b (x) = e^(- b norm(x)^2)$，其中 $"Re" b > 0$，让 $b$ 分别趋于正实轴与虚轴并比较两端范数的增长阶即可。Plancherel 定理给出 $p = q = 2$、$C = 1$ 的情形，说明条件非空。]

一维上若干核的傅里叶变换可以精确求出，并由此得到正定性。

#proposition[指数核的反演表示与正定性][设 $a > 0$。对一切 $t in bb(R)$，
$ e^(- a abs(t)) = (a / pi) integral_(-infinity)^infinity e^(i x t) / (x^2 + a^2) dif x . $
因此对任意有限指标集、节点 $x_j in bb(R)$ 与复权 $c_j$，有
$ 0 <= sum_(i, j) overline(c_i) c_j e^(- a abs(x_j - x_i)) , $
实系数的情形是其特例。]
#proof[右端是洛伦兹核的傅里叶反演。代入二次型并交换积分次序后，被积函数成为 $abs(sum_j c_j e^(i x_j x))^2 / (x^2 + a^2)$，故二次型为实数且非负。]

同一类计算给出双曲正割与双曲 Poisson 核的变换：$integral_(-infinity)^infinity e^(- i omega x) / cosh(a x) dif x = pi / (a cosh(pi omega / (2 a)))$，而 $K_y (x) = sin y / (cosh x - cos y)$ 在 $0 < y < 2 pi$ 时满足 $integral_(-infinity)^infinity e^(i x omega) K_y (x) dif x = 2 pi sinh((pi - y) omega) / sinh(pi omega)$，在 $omega = 0$ 处取光滑极限 $2(pi - y)$。二者均由带状区域内的围道平移得到。二次相位的振荡积分则在反常意义下收敛。取 $0 < u < pi$，符号 $4 pi + 2 hat(K)_(2u)$ 严格为正，其倒数在 $L^1(bb(R))$ 中的原像给出卷积方程 $4 pi rho + 2 (K_(2u) * rho) = F$ 的唯一解。

设 $G$ 为有限加法阿贝尔群，$hat(G)$ 为其特征群。对 $f : G -> bb(C)$ 与 $chi in hat(G)$，令 $cal(F)_G f (chi) = sum_(x in G) chi(-x) f(x)$，并令 $(f * g)(x) = sum_(y in G) f(y) g(x - y)$。

#theorem[离散 Parseval 恒等式与支集不确定性][对 $f, g : G -> bb(C)$，
$ sum_(chi in hat(G)) overline(cal(F)_G f (chi)) cal(F)_G g (chi) = abs(G) sum_(x in G) overline(f(x)) g(x) , $
且 $cal(F)_G (f * g) = cal(F)_G f · cal(F)_G g$。若 $f$ 非零，则 $abs(G) <= abs("supp" f) · abs("supp" cal(F)_G f)$。此外，对子群 $H <= G$ 有 $cal(F)_G 1_H = abs(H) 1_(H^perp)$，从而 $abs(H) · abs(H^perp) = abs(G)$，其中 $H^perp = lr(\{ chi in hat(G) | chi|_H = 1 \})$。]
#proof[前两条由特征的正交关系与变量替换得到。支集不等式先对有限支撑函数证明，再取极限。]

区间上的正交系给出另一类精确恒等式。在 $(0, L)$ 上，正弦系 $sin((n pi / L)(L - x))$（$n >= 1$）在 $L^2(0, L)$ 中完备并满足 Parseval 恒等式，其系数还满足 $sum_n abs(c_n) / (n + 1) < infinity$。在有界区间 $(a, b)$ 上，归一化的 Neumann 余弦模态 $e_0 = (b - a)^(-1/2)$ 与 $e_n = sqrt(2 / (b - a)) cos(n pi (x - a) / (b - a))$ 构成 $L^2(a, b)$ 的 Hilbert 基；若 $u in H^2(a, b)$ 满足 $u'(a) = u'(b) = 0$，则 $sum_n lambda_n^4 abs(lr(chevron.l u, e_n chevron.r))^2 = integral_a^b (u''(x))^2 dif x$，其中 $lambda_n = n pi / (b - a)$。

#theorem[高阶周期 Wirtinger 不等式][设 $f : bb(R) -> V$ 在 $[a, b]$ 上绝对连续，$V$ 为有限维实内积空间，$f(a) = f(b)$，且 $f$ 与所有阶数低于 $N$ 的谐波正交。则 $integral_a^b norm(f)^2 dif x$ 被 $integral_a^b norm(f')^2 dif x$ 的常数倍控制，该常数最佳，等号当且仅当 $f$ 在 $[a, b]$ 上是纯 $N$ 次谐波。特别地，对 $2 pi$ 周期且零均值的 $C^1$ 实值函数，$integral_0^(2 pi) f(theta)^2 dif theta <= integral_0^(2 pi) f'(theta)^2 dif theta$；若还与一次谐波正交，则左端可乘以 $4$。]
#proof[在 $[a, b]$ 上展开为 Fourier 级数，对阶数低于 $N$ 的项用正交性，再逐项比较。]

圆周上的 Fejér 核 $F_N$ 满足 $abs(F_N (x)) <= N$ 与二次尾部界 $abs(F_N (t)) <= T^2 / (4 N t^2)$。Cesàro–Fejér 平均的极大算子对 $1 < p < infinity$ 是强 $(p, p)$ 型，常数与周期及函数无关；若 $2 N_s <= N_(s + 1)$，则稀疏平方函数满足 $sum_s integral abs(S_(N_s - 1) f - sigma_(N_s) f)^2 dif x <= (4 / 3) integral abs(f)^2 dif x$。非负三角多项式的 Fejér–Egerváry–Szász 系数界、Fejér 求积节点与权的离散正交关系，以及由小的低频指数和推出的等距稳定性，均由同一核的正性得到。

称整函数 $G : bb(C)^d -> bb(C)$ 具有指数型 $t$，若对每个 $epsilon > 0$ 存在 $C$ 使 $abs(G(x + i y)) <= C e^((t + epsilon) norm(y))$ 对一切 $x, y in bb(R)^d$ 成立。

#theorem[Paley–Wiener–Schwartz 刻画][设 $1 <= p <= infinity$，$t >= 0$，$f in L^p(bb(R)^d)$。则 $f$ 与某个指数型为 $t$ 的整函数几乎处处相等，当且仅当它的缓增分布傅里叶变换的支集含于半径 $t$ 的闭球。若指数型为 $0$ 且 $1 <= p < infinity$、$d >= 1$，则 $f = 0$；$p = infinity$ 时常数函数说明此结论失效。]
#proof[正向延拓由带状区域上的 Cauchy 估计得到；反向先在 $d = 1$、$p = 2$ 的情形借助 Paley–Wiener 乘子建立，再推广到一般指数。]

在整函数一侧，Ingham 无穷 sinc 乘积给出 Ingham–Beurling–Björck 定理：对任意带宽 $B > 0$ 与次指数阶 $0 < sigma < 1$，存在实轴上取实值的非零 $B$ 带限函数，其衰减快于 $e^(- abs(x)^sigma)$；临界阶 $sigma = 1$ 不可能。同一类乘子还给出热核指数族 $e^((n + 1)^2 pi^2 t)$（$n in bb(N)$）在 $L^2([0, t_2])$ 中的双正交族，其范数对每个 $epsilon > 0$ 满足次指数界。

其余方向的结果可概括如下。离散 Schur 判别法给出 Hilbert 矩阵不等式，其最佳常数为 $pi$，并推出符号满足 $abs(a_n) <= C / (n + 1)$ 的 Hankel 算子在 $L^2(bb(N))$ 上有界。Hadamard 稀疏序列的对称谱中，任一非零整数作为两个元素之差的表示重数有只依赖于间隙比 $q$ 的一致上界。$(2M + 1) Lambda$ 周期函数可分解为 $2M + 1$ 个 $Lambda$ 周期 Bloch 模态，分析与合成算子互为代数逆并满足 Parseval 型恒等式。平面上的角模态在傅里叶变换下由 $n$ 阶 Hankel 变换给出。圆周上带非负阻尼的半波算子 $abs(D) - sigma^2 + i sigma M_chi$ 在高频处一致可逆，并满足一致的 $L^2$ 预解式估计；无阻尼时结论失效。Hardy 空间上的复合算子满足 Littlewood 从属范数界，其 Berezin 变换具有显式公式 $(1 - abs(alpha)^2) / (1 - overline(alpha) phi(alpha))$。正频相对论演化满足 Hegerfeldt 瞬时扩散。取有限字母表值并满足双侧线性递推的序列，在足够长的区间上必为周期。

== 傅里叶分析中的唯一性、衰减与指数基

设 $E$ 为巴拿赫空间。单侧拉普拉斯变换与有限测度的特征函数是本节反复使用的两类积分变换。

#definition[单侧拉普拉斯变换与特征函数][对 $f : bb(R) -> E$ 与 $w in bb(R)$，令
$ cal(L) f (w) = integral_0^infinity e^(- w x) f(x) dif x. $
对 $bb(R)$ 上的有限博雷尔测度 $mu$，令 $hat(mu)(t) = integral_(bb(R)) e^(i t x) dif mu$。]

变换对 $f$ 线性并齐次，正伸缩 $c > 0$ 满足 $cal(L)(f(c dot))(w) = c^(-1) cal(L) f (w/c)$，在右半线上可对 $w$ 求导，导数的变换为 $cal(L)(f')(w) = w cal(L) f(w) - f(0)$；对可积的因果卷积，变换等于两个变换之积。指数函数与 Gamma 密度的变换可显式算出，在虚轴上取特殊值即回到指数衰减的傅里叶变换。

#lemma[Lerch 唯一性][设 $f$ 在 $[0, infinity)$ 上连续，$x |-> e^(- w_0 x) f(x)$ 在 $(0, infinity)$ 上可积。若对每个 $n in bb(N)$ 都有 $cal(L) f (w_0 + 1 + n) = 0$，则 $f$ 在 $[0, infinity)$ 上恒为零。]

#proof[令 $h(x) = e^(-(w_0 + 1) x) f(x)$，则 $integral_0^infinity x^n h(x) dif x = 0$ 对一切 $n$ 成立。由多项式在相应带权可积空间中的稠密性，$h$ 与自身的内积为零，故 $h = 0$。]

特别地，两个连续函数若尾部指数可积且拉普拉斯变换在 $(w_0, infinity)$ 上相等，则它们处处相等。

#theorem[特征函数衰减与反演正则性][设 $mu$ 为 $bb(R)$ 上的有限博雷尔测度，$k in bb(N)$。若存在 $C, T > 0$ 与 $beta > k + 1$，使 $norm(hat(mu)(t)) <= C abs(t)^(- beta)$ 对 $abs(t) >= T$ 成立，则反演密度
$ rho_mu (x) = (2 pi)^(-1) integral_(bb(R)) e^(- i t x) hat(mu)(t) dif t $
属于 $C^k(bb(R))$，且 $mu$ 以 $rho_mu$ 为勒贝格密度。若此条件对每个 $k$ 成立，则 $rho_mu$ 光滑。]

#proof[衰减假设使 $abs(t)^j norm(hat(mu)(t))$ 对 $j <= k$ 可积，故反演积分可在积分号下求导 $j$ 次。]

衰减速度同时限制了支集的几何：非零紧支集有限测度的特征函数不可能满足 $norm(hat(mu)(t)) <= C e^(- c abs(t))$，而 $hat(mu)(t) -> 0$ 已足以推出 $mu$ 无原子。高斯测度满足任意阶多项式衰减却不紧支集，说明这两方面的假设都不可省去。

#theorem[开球上的傅里叶唯一性][设 $Omega subset bb(R)^d$ 可测且有界，$q in L^1(Omega; bb(C))$。若对某个开球 $B(xi_0, rho)$ 中每个 $xi$ 都有 $integral_Omega q(y) e^(- i lr(chevron.l xi, y chevron.r)) dif y = 0$，则 $q = 0$ 几乎处处。]

#proof[固定方向 $eta$，则 $z |-> integral_Omega q(y) e^(- i (lr(chevron.l xi_0, y chevron.r) + z lr(chevron.l eta, y chevron.r))) dif y$ 是整函数，并在实轴的一段区间上为零，故恒为零。当 $d >= 2$ 时，$kappa(u - v)$（$u, v$ 遍历单位球面）充满闭球 $overline(B(0, 2 kappa))$，于是傅里叶积分在一个开球上消失，再作一次解析延拓即得结论。]

#theorem[指数和的 L¹ 下界][设 $m_0 < m_1 < dots < m_(S-1)$ 为严格递增的整数，$c_j in bb(C)$。则存在绝对常数 $c > 0$，使
$ integral_0^(2 pi) abs(sum_(j=0)^(S-1) c_j e^(i m_j theta)) dif theta >= c sum_(j=1)^(S-1) abs(c_j) / j. $]

#proof[把相位分成 $S$ 个小区间并对每个频率作局部化，逐层提取第 $j$ 个系数，得到以 $1/j$ 加权的下界；$L^2$ 侧的对照由 Parseval 恒等式给出。]

#theorem[Kadec 四分之一定理][设 $t : bb(Z) -> bb(R)$ 满足 $abs(t_j - j) <= delta < 1/4$。则指数族 $lr(\{ x |-> e^(i t_j x) : j in bb(Z) \})$ 是 $L^2([- pi, pi]; bb(C))$ 的里斯基。]

#proof[将 $1 - cos(mu x)$ 与 $sin(mu x)$ 在 $[- pi, pi]$ 上分别展成余弦级数与半整数正弦级数，其系数绝对值之和为 $1 - cos(pi mu) + sin(pi abs(mu))$，在 $delta < 1/4$ 时严格小于 $1$，故扰动算子可逆。]

其余主题给出同一图景的不同侧面。圆周上，低频消失的平方可积函数满足高阶谱隙不等式 $N^2 integral norm(f)^2 <= sum_(n in bb(Z)) n^2 norm(hat(f)(n))^2$，等号仅在频率集中于 $plus.minus N$ 时成立；Hadamard 稀疏谱的函数属于 $L^4$，在正测度集上消失即恒为零，实绝对收敛稀疏三角级数的每个水平集测度为零。多项式衰减的连续函数满足多维泊松求和公式，矩阵值维纳代数中逐点可逆的符号其逆仍在代数内。上 majorant 性质对偶数指数成立而在 $p = 3$ 失败，$L^1$ 与 $L^2$ 的下 majorant 常数均为 $1$。非平稳相位分部积分给出任意阶衰减，Cotlar–Stein 引理处理几乎正交算子族，局部平均采样在 $T_"max" sigma < pi$ 时给出几何收敛的迭代重建。Matérn 核的谱密度给出分数阶 Sobolev 空间的等价范数，半整数正弦基给出修正希尔伯特变换，Landau 的稀疏指数系在多区间域上完备，对数势能与 Nazarov–Jaming 不确定性原理则从能量与测度两端约束谱的稀疏程度。

== 振荡积分、带限函数与傅里叶对偶

设 $E$ 为有限维实内积空间，其上的酉傅里叶变换记作 $cal(F)$。相位导数的符号与大小控制振荡积分的衰减。

#theorem[Van der Corput 振荡积分估计][
设 $a <= b$，$F : [a, b] -> bb(R)$。若 $F$ 可微，$F'$ 连续、处处非零且单调，则
$ abs(integral_a^b e^(i F(t)) dif t) <= C (inf_(t in [a, b]) abs(F'(t)))^(-1) $；
若 $F$ 二阶可微且在 $[a, b]$ 上 $F'' >= mu$ 或 $F'' <= -mu$，则该积分不超过 $C mu^(-1/2)$。更一般地，若 $F$ 为 $C^k$ 且 $abs(F^((k))) >= c$，则积分有 $O(c^(-1/k))$ 型的界，高阶常数可取 $C_k = 2 dot 2^k - 2$。带非负单调权或 $C^1$ 复振幅的积分满足同型的不等式。
]

#proof[一阶情形在 $F'$ 不变号的子区间上把相位线性化并分部积分；二阶情形先截出 $abs(F') <= sqrt(mu)$ 的部分，再对余下的区间应用一阶估计。高阶情形归结为次水平集 $lr(\{ t in [a, b] | abs(F^((k))(t)) <= u \})$ 的测度估计。]

带限函数在频域上由支集刻画。

#definition[Paley–Wiener 空间][
对任意频率集 $Omega subset E$，令 $op("PW")(Omega)$ 为 $L^2(E, bb(C))$ 中 $cal(F) f$ 在 $Omega$ 外几乎处处为零的元素所成的子空间；一维对称情形记 $op("PW")_B = op("PW")([-B, B])$。
]

对任意 $Omega$，$op("PW")(Omega)$ 是闭子空间；$Omega$ 可测时，正交投影由频域乘以 $Omega$ 的示性函数给出，且 $op("PW")(Omega)$ 与 $L^2(Omega)$ 酉等价；$Omega$ 为凸集时，$L^1$ 情形的成员既可由傅里叶变换的拓扑支撑刻画，也可由逐点内部条件刻画。平移保持带宽，调制与伸缩按频率比例改变带宽，逐点乘积使带宽相加。

#theorem[Paley–Wiener 整函数刻画][
设 $sigma >= 0$。连续函数 $f : bb(R) -> bb(C)$ 为 $sigma$-带限的，当且仅当 $f in L^2(bb(R))$ 且 $f$ 可延拓为整函数 $F : bb(C) -> bb(C)$，满足 $abs(F(z)) <= C e^(sigma abs(op("Im") z))$。
]

#proof[正向把频谱截断到 $[-sigma, sigma]$ 后对复参数积分，被积函数关于 $z$ 整并给出指数型界；反向先用 Phragmén–Lindelöf 原理把实轴上的 $L^2$ 条件与指数型界传递到全平面，再由 $L^2$ 情形的论证恢复频谱支集。]

#corollary[采样重构与 Bernstein 不等式][
设 $sigma > 0$，$f$ 为连续 $sigma$-带限函数。则
$ f(x) = sum_(n in bb(Z)) f(n pi / sigma) op("sinc")(sigma x - n pi) $
对每个 $x$ 成立；若 $abs(f) <= M$，则 $abs(f^((n))(x)) <= sigma^n M$，步长为 $T$ 的前向差分满足 $abs(Delta_T^n f(x)) <= (abs(T) sigma)^n M$。
]

#proof[采样公式是 Paley–Wiener 空间中 sinc 再生核所成标准正交基的展开；导数界由 Riesz 的离散导数插值级数逐项估计得到。]

整数格上以周期序列加权的求和可化为对偶级数。记 $hat(K)(ell) = sum_(a=0)^(c-1) K(a) e^(-2 pi i a ell / c)$。

#theorem[周期 Poisson 求和公式][
设 $c >= 1$，$K : bb(Z) -> bb(C)$ 为 $c$-周期序列，$V$ 为 Schwartz 函数。则
$ sum_(n in bb(Z)) K(n) V(n) = 1/c sum_(ell in bb(Z)) hat(K)(ell) hat(V)(-ell / c) $，
其中 $hat(V)$ 为 $V$ 的傅里叶变换。若 $hat(V)$ 在 $[-B, B]$ 外恒为零，则右端截断为有限和。
]

#proof[将整数按模 $c$ 分组，对每组应用整数格上的 Poisson 求和，再用有限循环群上的 Fourier 反演把周期权换成其离散傅里叶系数。]

实解析周期函数的梯形求积误差等于非零混叠项之和，因而指数收敛。在有限乘积环面上，逐坐标的离散傅里叶变换可沿各轴依次施行，多级循环矩阵被字符对角化；长度为 $2M$ 的循环变换满足 Danielson–Lanczos 蝶形分解，由偶、奇子列的 $M$ 点变换组合而成。

#theorem[对偶群的拓扑与 Plancherel 测度][
设 $G$ 为局部紧 Hausdorff 交换群，$m$ 为其正则 Haar 测度。则对偶群 $hat(G)$ 上由 $L^1(G, m)$ 的傅里叶变换诱导的弱\*拓扑与紧开拓扑重合；$hat(G)$ 上使 Plancherel 等距成立的 Haar 测度唯一。
]

#proof[紧集上的一致收敛蕴含对每个可积函数的积分收敛，反向由紧支连续函数逼近可积函数得到；测度的唯一性来自 Plancherel 等距在紧支连续函数上已确定内积。]

有限群的情形由代数刚性控制。素数阶 Fourier 矩阵的任意方子阵非奇异，由此得到不确定性原理：非零信号 $f$ 在 $bb(Z) slash p bb(Z)$ 上满足 $abs(op("supp") f) + abs(op("supp") hat(f)) >= p + 1$，该界在合数阶时失效。乘积群 $bb(Z)_q^n$ 上有 Fourier 反演、Plancherel 恒等式与噪声算子的超收缩性：当 $1 < p <= 2$ 且 $rho^2 <= (p-1)/q$ 时，$T_rho f$ 的 $L^2$ 范数不超过 $f$ 的 $L^p$ 范数。加权一侧则有 Pitt 不等式：对 $1 < r_2 <= r_1 < infinity$ 及满足相容条件的幂权，$abs(x)^(-s_1) f$ 的 $L^(r_1)$ 范数控制 $abs(xi)^(-s_2) hat(f)$ 的 $L^(r_2')$ 范数。此外还有径向函数的 Bessel 型傅里叶公式、四元数双边傅里叶变换的 $L^2$ 等距、随机 Fourier 特征的无偏逼近、圆盘上极坐标张量基的完备性判据，以及用 Bohr–Fourier 系数判别拟周期函数非周期性的准则。

== 傅里叶分析：主值奇异积分、环面乘子与格点谱分解

设 $E$ 为 $n$ 维实内积空间，$F$ 为复巴拿赫空间。方向 $v in E$ 上的 Riesz 变换是符号为 $xi mapsto -i lr(chevron.l xi, v chevron.r) / norm(xi)$ 的傅里叶乘子，其空间核 $K_v$ 关于 $y$ 奇、关于 $v$ 也奇，因而在每个环域上的积分为零。径向奇性 $norm(y)^(1-n)$ 在单位球上可积，衰减 $norm(y)^(-n)$ 在球外平方可积，故 $K_v$ 在单位球外属于 $L^2$。

#definition[截断与去奇异化的 Riesz 积分][对 $epsilon > 0$ 与 $x in E$，截断积分为
$ I_epsilon f (x) = integral_(lr(\{ y in E | norm(y) > epsilon \})) K_v (y) f (x - y) dif y $，
去奇异化积分为
$ I f (x) = integral_(norm(y) < 1) K_v (y) (f (x - y) - f (x)) dif y + integral_(norm(y) >= 1) K_v (y) f (x - y) dif y $。]

#theorem[Riesz 变换的主值表示][若 $f in L^2 (E, F)$ 在 $x$ 附近满足局部 Lipschitz 条件，则 $lim_(epsilon -> 0^+) I_epsilon f (x) = I f (x)$；若 $f$ 为 $C^1$ 函数，则主值在每一点存在。进一步，对满足 $f, hat(f) in L^1 (E, F) inter L^2 (E, F)$ 的 $C^1$ 函数，有
$ I f (x) = integral_E (-i lr(chevron.l xi, v chevron.r) / norm(xi)) hat(f) (xi) e^(2 pi i lr(chevron.l x, xi chevron.r)) dif xi $，
且 $L^2$ 意义下的 Riesz 变换与 $I f$ 几乎处处相等。]

#proof[核的奇性使环域上的积分为零，截断积分因而可拆成环域上的去奇异化积分与球外积分；局部 Lipschitz 条件保证前者在 $epsilon -> 0^+$ 时收敛。频率侧公式先在 Schwartz 类上由乘子公式得到，再经逼近推广。]

在负半直线上考虑 Robin 拉普拉斯算子，其边界条件为 $u'(0) + alpha u(0) = 0$。广义特征函数 $K_alpha (k, x) = k cos (k x) - alpha sin (k x)$ 满足 $partial_x K_alpha + alpha K_alpha = -(alpha^2 + k^2) sin (k x)$，由此给出变换 $cal(F)_alpha f (k) = integral_(-infinity)^0 f (x) K_alpha (k, x) dif x$ 的分部积分公式。当 $alpha > 0$ 时反演公式为
$ cal(F)_alpha^(-1) F (x) = integral_0^infinity 2 / (pi (alpha^2 + k^2)) F (k) K_alpha (k, x) dif k $，
并给出半直线上的谱展开；当 $alpha < 0$ 时谱中多出平方可积的束缚态 $phi_alpha (x) = e^(-alpha x)$，它与所有连续谱模态正交。

在 $d$ 维单位环面上，卷积的傅里叶系数逐点相乘，Parseval–Plancherel 恒等式成立。有界符号诱导 $L^2$ 乘子，其算子范数不超过符号的上确界，伴随对应共轭符号；偶的算子值符号诱导 $L^2 (bb(T)^d, E)$ 上的乘子。矩形部分和是投影算子，并依 Pringsheim 意义在 $L^2$ 中收敛。

#theorem[环面上的 de Leeuw 转移与 Mihlin–Hörmander 定理][设 $1 < p < infinity$，$d >= 1$ 且 $2 N > d$。若 $M$ 是 $bb(R)^d$ 上连续有界的符号并诱导有界的 $L^p (bb(R)^d)$ 乘子，则它在 $bb(T)^d$ 上诱导有界的 $L^p$ 乘子，算子范数不超过 $bb(R)^d$ 上的范数。若 $m$ 满足 $N$ 阶 Mihlin 条件（常数为 $A$），则存在只依赖 $d, N, p$ 的常数 $C$ 使相应乘子的 $L^p$ 算子范数不超过 $C A$。]

#proof[高斯窗特征 $x mapsto e^(2 pi i lr(chevron.l k, x chevron.r)) e^(-pi a norm(x)^2)$ 的傅里叶变换是 $a^(-d/2) e^(-(pi / a) norm(xi - k)^2)$，周期化的高斯和把 $bb(R)^d$ 上的配对逼近 $bb(T)^d$ 上的配对。先对有限三角多项式建立范数界，再用三角多项式在 $L^p (bb(T)^d)$ 中的稠密性取极限。]

同一方法给出 $bb(T)^d$ 上尖锐的二进 Littlewood–Paley 不等式。在圆周上，单调乘子满足 Stechkin 界，相移算子的 $L^p$ 范数一致有界，支集宽度为 $N$ 的频带函数的 $L^p$–$L^q$ 范数之比由 $(N + 1)^(1/p - 1/q)$ 控制。

平面 Bravais 格子由线性无关的 $a_1, a_2$ 生成，倒格基 $b_1, b_2$ 满足 $lr(chevron.l a_i, b_j chevron.r) = 2 pi delta_(i j)$。中心倒格原胞 $D^*$ 上的傅里叶系数与 $bb(T)^2$ 上的系数一致，并满足 Parseval 恒等式；倒格周期的 $C^2$ 调和函数必为常数。

#theorem[平面环面上的 Helmholtz–Hodge 分解][设 $F$ 为倒格周期的实解析向量场。则 $F$ 可唯一地（势函数相差常数）分解为 $F = -"grad" psi + "grad"^perp Phi + h$，其中 $psi$ 与 $Phi$ 分别为无旋势与无散势，$h$ 为常值调和部分。]

#proof[实解析周期函数的傅里叶系数按格点范数指数衰减，相应级数可逐项求导。按频率解耦地解出两个势；周期 Poisson 方程 $Delta f = g$ 可解当且仅当 $integral_(D^*) g = 0$，此时解在相差常数的意义下唯一。]

在 $L^2 (E; H)$ 上，平移 $tau_h$ 是强连续的酉算子，Plancherel 变换把它变为乘以调制符号 $xi mapsto e^(i lr(chevron.l h, xi chevron.r))$。于是有界算子平移不变当且仅当其 Plancherel 共轭与所有调制乘子交换，并进一步与所有 Schwartz 乘子交换；特别地每个有界 $L^2$ 傅里叶乘子都平移不变。

#theorem[带限函数的 Bernstein 不等式][设 $sigma >= 0$，$f$ 为连续的 $sigma$-带限函数。则 $f$ 属于 $C^n$，各阶导数仍为 $sigma$-带限，并满足 $norm(f^((n)))_(L^2) <= sigma^n norm(f)_(L^2)$。]

#proof[在频率侧求导对应乘以 $2 pi i xi$，带限性把积分限制在 $abs(xi) <= sigma$ 上，Plancherel 恒等式给出范数界；光滑性由频率积分的绝对收敛得到。]

负阶 Riesz 位势乘子 $(-Delta)^(alpha/2)$ 在频率侧是乘以 $norm(2 pi xi)^alpha$；在 Schwartz 函数与紧支光滑函数上，偶数阶情形等于迭代的负拉普拉斯 $(-1)^m Delta^m$。一维主值 Hilbert 变换是符号 $-i op("sgn")(xi)$ 的乘子，其导数等于一阶 Riesz 位势。

实直线上，$H^1 (bb(R))$ 中函数的逆傅里叶变换属于 $L^1$，且 $norm(cal(F)^(-1) f)_(L^1) <= 1 / sqrt(pi) (norm(f)_(L^2) + norm(f')_(L^2))$。单位帐篷函数是区间示性函数的自卷积，其傅里叶变换为 $op("sinc")(pi xi)^2$；由此光滑化的梯形窗，其傅里叶变换按 $abs(xi)^(-3)$ 衰减。

球面指数积分由 Bessel 函数给出：$integral_(S^(n-1)) e^(-i lr(chevron.l x, omega chevron.r)) dif sigma (omega) = (2 pi)^(n/2) norm(x)^(-nu) J_nu (norm(x))$，其中 $nu = (n - 2) / 2$。由此得到径向函数的 Fourier–Hankel 公式与逐点 Hankel 反演。单位球示性函数的傅里叶变换由一维径向余弦变换给出，其 $L^1$ 范数在半径 $R$ 的球上至少为 $c R^((n-1)/2)$；对至多有 $d$ 个零点的连续 $2 pi$-周期函数，可构造次数 $m$（$2 m <= d$）的三角多项式使其乘积处处非负。

在离散情形，矩形二维 DFT 满足 Parseval–Plancherel 恒等式；沿频率射线的投影把二维阵列约化为一维信号，其 DFT 恰为原阵列在射线上的 DFT 值。多层 Toeplitz 矩阵可零填充地嵌入循环矩阵（要求 $M_k >= 2 n_k - 1$），从而矩阵向量乘积由多轴 FFT 精确计算。

其余结果沿同一主线展开：随机傅里叶特征的 Gram 矩阵无偏地逼近高斯核矩阵，平面 Riesz 能量的 Mattila 傅里叶表示，以及圆盘上 Takenaka–Malmquist 系统的标准正交性。

== 三角级数的精确求和、Wiener 代数与 X 射线变换

Dirichlet 的分部求和判别法是本节所有条件收敛求和的共同出发点。设 $E$ 为完备赋范空间，$(a_n)$ 是递减趋于 $0$ 的实数列，$(b_n)$ 是 $E$ 中的序列，并记 $B_n = sum_(k < n) b_k$。

#lemma[Dirichlet 判别法][
  若存在常数 $M$ 使 $norm(B_n) <= M$ 对一切 $n$ 成立，则级数 $sum_(n=0)^infinity a_n b_n$ 在 $E$ 中收敛。
]
#proof[由分部求和，部分和可改写为 $a_n B_n$ 与 $sum_(k<n)(a_k - a_(k+1)) B_k$ 之和。前者趋于零，后者的系数非负且总和不超过 $a_0$，故由 $B_k$ 的一致有界性得到收敛。]

取 $b_n = e^(i n x)$，便得到经典 Fourier 级数的逐点求和。

#theorem[经典三角级数][
  对 $0 < x < 2 pi$，
  $ sum_(m=1)^infinity frac(sin(m x), m) = frac(pi - x, 2) $；
  对 $0 < theta < pi$，
  $ sum_(n=0)^infinity frac(sin((2 n + 1) theta), 2 n + 1) = frac(pi, 4) $。
  以 $frac(pi, 2) f$ 代入奇次谐波并取高次幂分母，还得到对 $0 <= f <= 2$ 成立的
  $ sum_(n=0)^infinity frac(sin((2 n + 1) frac(pi, 2) f), (2 n + 1)^3) = frac(pi^3, 16) f (1 - f / 2) $
  及其变体。
]
#proof[先用 Dirichlet 判别法得到逐点收敛，再对部分和作 Abel 变换并取极限；高次幂分母的情形可由所得等式逐项积分得到。]

把指标平移一个非整数 $theta$，同一判别法给出整数格点上的扭转级数。

#theorem[扭转格点和][
  设 $0 < theta < 1$。当 $x in.not 2 pi bb(Z)$ 时，对称部分和
  $ sum_(m=-M)^M frac(e^(i x (m + theta)), m + theta) $
  收敛于
  $ frac(pi, sin(pi theta)) e^(2 pi i theta (floor(x / (2 pi)) + 1 / 2)) $。
  二次分母的情形对一切 $x in bb(R)$ 绝对可和；若 $z = x - 2 pi floor(x / (2 pi) + 1 / 2)$，则
  $ sum_(m in bb(Z) without \{0\}) frac(e^(i x m), m^2) = frac(pi^2, 3) - pi abs(z) + frac(z^2, 2) $。
]
#proof[将正负指标配对，并对对称部分和应用 Dirichlet 判别法；二次分母的级数绝对收敛，其和由已知的锯齿函数展开逐项积分得到。]

判别法的积分版本是区间上的一致 Riemann–Lebesgue 引理：若 $f$ 在 $[a, b]$ 上可积，则部分积分 $x mapsto integral_a^x e^(i omega t) f(t) dif t$ 当 $abs(omega) -> infinity$ 时关于 $x$ 一致趋于零；把指数函数换成圆周上的特征标，结论不变。在圆周上，函数 $theta mapsto (1 - e^(i theta))^(lambda - j)$（取主值）在 $theta = 0$ 处有分数阶奇性。若 $N, D$ 由整数次指数函数与这类分数幂有限组合而成，$norm(D(theta)) >= c_0 > 0$，且 $m - 1 < lambda < m$，则 $m$ 次分部积分给出 Fourier 积分 $O(n^(-1-lambda))$ 的衰减，因而其 Fourier 系数绝对可和。

接下来考虑卷积代数。

#definition[Wiener 代数][
  设 $G$ 为加法群，$omega : G -> bb(R)$ 满足 $omega(0) = 1$、$omega(g) > 0$ 与 $omega(g + h) <= omega(g) omega(h)$。则
  $ ell^1_(omega)(G) = lr(\{ a : G -> bb(C) | sum_g abs(a(g)) omega(g) < infinity \}) $
  关于卷积成为含单位元的 Banach 代数，范数为 $sum_g abs(a(g)) omega(g)$。取 $omega equiv 1$ 即得 $ell^1(G)$，其 $bb(Z)$ 情形称为 Wiener 代数。
]

#theorem[Wiener 的 $1/f$ 定理][
  设 $f$ 是圆周上的连续函数，其 Fourier 系数绝对可和。若 $f$ 处处不为零，则 $1/f$ 的 Fourier 系数也绝对可和。等价地，$ell^1(bb(Z))$ 中的元素可逆，当且仅当它的 Fourier 级数处处不为零。
]
#proof[$ell^1(bb(Z))$ 的特征标恰为各点处的 Fourier 级数取值，故其谱等于 Fourier 级数的值域；可逆性等价于谱不含零，再由 Wiener 的 Tauber 定理得到逆元的系数可和性。]

由此可得零自由元素的 Bohr–Wiener–Lévy 分解 $a = e^(i m theta) e^w$，其中 $m in bb(Z)$ 为绕数而 $w in ell^1(bb(Z))$；以及 Wiener–Lévy 定理：若 $h$ 在 $f$ 的值域的邻域上全纯，则 $h$ 与 $f$ 的复合仍属于 Wiener 代数。连续群的情形与之平行：$L^1(E)$ 的非零特征标恰为 Fourier 变换在各频率处的取值，因此存在 $g in L^1(E)$ 使 $g + f * g = f$，当且仅当 $1 + hat(f)(xi) != 0$ 对一切 $xi in E$ 成立。$L^1(bb(R))$ 的 Tauber 唯一性定理则说，若 $K in L^1(bb(R))$ 的 Fourier 变换光滑且处处不为零，则 $K$ 的平移在 $L^1(bb(R))$ 中张成稠密子空间，从而与 $K$ 的卷积为零的本质有界函数必为零。与之呼应，Rudin 的零指数型定理断言：若整函数 $F$ 对每个 $epsilon > 0$ 满足 $abs(F(z)) <= gamma (1 + norm(z))^N e^(epsilon norm("Im" z))$，则 $F$ 是多项式。

最后考虑欧氏空间中的投影与 X 射线变换。

#theorem[X 射线变换的单射性][
  设 $E$ 为实内积空间，其维数至少为 $2$，$g in L^1(E)$。若对每个单位向量 $omega$ 与每个紧支连续函数 $psi$ 都有
  $ integral_E psi(P_omega x) g(x) dif x = 0 $，
  其中 $P_omega x = x - chevron.l x, omega chevron.r omega$ 是到 $omega^perp$ 的正交投影，则 $g = 0$ 几乎处处。
]
#proof[Fubini 定理把投影积分写成 $omega^perp$ 上的积分，其被积函数是 $g$ 沿直线 $y + bb(R) omega$ 的积分，即 X 射线变换，故后者几乎处处为零；Fourier 切片定理再把它换成 $hat(g)$ 在垂直于 $omega$ 的频率上消失，取足够多的方向即得 $g = 0$。]

其余方向的结果包括：de la Vallée Poussin 核的一致 $L^1$ 界与 Hölder 空间上的 Fejér–Jackson 逼近估计；实指数 Müntz–Szász 定理中条件 $sum_(omega != 0) abs(omega)^(-1) = infinity$ 的必要性；加权 Fourier 空间的再生核公式与核插值的最优性；以及圆周上等距点配置对周期 Gaussian 能量的普遍最优性。
#context metadata(counter(page).get().first()) <pages>
