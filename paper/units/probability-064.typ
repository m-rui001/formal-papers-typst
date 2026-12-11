== 经验过程：集中不等式、覆盖数与一致极限定理

设 $(alpha, P)$ 为概率测度空间，$cal(F)$ 为 $alpha$ 上实值函数之类。

#definition[经验平均与归一化经验过程][
设 $kappa$ 为有限指标集，$n = abs(kappa)$，$x : kappa -> alpha$ 为样本。对可测函数 $f : alpha -> bb(R)$，定义
$ hat(P)_x f = n^(-1) sum_(i in kappa) f(x_i), quad bb(G)_x f = sqrt(n) (hat(P)_x f - integral f dif P) $.
对函数类 $cal(F)$，称
$ norm(hat(P)_x - P)_(cal(F)) = op("sup")_(f in cal(F)) abs(hat(P)_x f - integral f dif P) $
为 $cal(F)$ 上的经验上确界偏差。
]

若样本各分量两两独立且共同服从 $P$，则 $hat(P)_X f$ 无偏而 $bb(G)_X f$ 中心化，并且二阶矩可以精确计算：
$ op("Cov")(hat(P)_X f, hat(P)_X g) = op("Cov")_P(f, g) / n $，
$ op("Cov")(bb(G)_X f, bb(G)_X g) = op("Cov")_P(f, g) $，
$ op("Var")(bb(G)_X f) = op("Var")_P(f) $。

#theorem[经验偏差的集中不等式][
设改动样本的任一坐标使 $norm(hat(P)_x - P)_(cal(F))$ 的改变量至多为 $B / n$。若 $X_i$ 相互独立，则对一切 $lambda in bb(R)$，
$ bb(E) exp(lambda (norm(hat(P)_X - P)_(cal(F)) - bb(E) norm(hat(P)_X - P)_(cal(F)))) <= exp(lambda^2 B^2 / (8 n)) $，
从而对 $t >= 0$ 有
$ bb(P)(norm(hat(P)_X - P)_(cal(F)) - bb(E) norm(hat(P)_X - P)_(cal(F)) >= t) <= exp(- 2 n t^2 / B^2) $。
]
#proof[经验偏差关于每个坐标是 $B / n$-Lipschitz 的，对这一有界差分函数应用 McDiarmid 不等式。]

当 $cal(F)$ 中的函数一致有界，$abs(f) <= M$ 时可取 $B = 2 M$；两点 Rademacher 样本表明该阶不可改进。若函数类可数且 $abs(f_j) <= a$、$integral f_j dif P = 0$，记 $Z = op("sup")_j sum_i f_j(X_i)$ 与 $sigma^2 = op("sup")_j sum_i bb(E) f_j(X_i)^2$，则 Bousquet 不等式给出
$ bb(P)(Z >= bb(E) Z + sqrt(2 sigma^2 t) + frac(2, 3) a t) <= exp(-t) $；
其证明先建立有限乘积空间上的一步方差界，再对对数矩母函数作归纳，绝对值形式由指标集的对称化得到。在可积包络 $H$ 之下还有 Efron–Stein 型方差界 $op("Var")(Z) <= 2 n^(-1) integral H^2 dif P$ 与单侧对称化 $bb(E) op("sup")_(f in cal(F)) (hat(P)_X f - P f) <= 2 frak(R)_(n, P)(cal(F))$。若一致有界类具有多项式型经验 $L^2$ 覆盖数，则链式论证给出 $bb(E) Z$ 的 Giné–Guillou 型上界及其极大指数尾不等式。

#theorem[Dudley 熵积分界][
设 $(T, d)$ 为伪度量空间，$(X_t)_(t in T)$ 为可测过程，其增量满足次高斯条件
$ bb(E) exp(lambda (X_t - X_s)) <= exp(lambda^2 sigma^2 d(t, s)^2 / 2) $。
若有限集 $S subset T$ 的直径不超过 $D$，则存在绝对常数 $c$ 使
$ bb(E) op("sup")_(t in S) X_t <= bb(E) X_(t_0) + c sigma integral_0^D sqrt(log N(epsilon, S, d)) dif epsilon $。
]
#proof[在尺度 $D 2^(-k)$ 上取有限网并作二进链式分解，用次高斯性控制每一层的最大增量，再对尺度求和。]

归一化经验 Rademacher 过程关于经验 $L^2$ 伪度量具有次高斯增量，因而其复杂度由截断熵积分控制。若熵积分有限且过程 Doob 可分，则样本轨道几乎必然一致连续，上确界的尾、矩与中心化矩母函数均由熵积分、直径与增量尺度控制；熵积分有限还蕴含全有界性。经验 $L^2$ 覆盖数对平移、差与有界乘积封闭，Lipschitz 参数族的覆盖数由参数空间立方体的网格给出。

#theorem[括号熵与 Glivenko–Cantelli 定理][
设 $cal(F)$ 中每个函数 $P$-几乎处处可测，且对每个 $epsilon > 0$，括号数 $N_"[]"(epsilon, cal(F), L^1(P))$ 有限。则 $cal(F)$ 是 $P$-Glivenko–Cantelli 的，即
$ norm(hat(P)_(X, n) - P)_(cal(F)) -> 0 $ 几乎必然成立。
]
#proof[取有限 $epsilon$-括号覆盖，括号内的偏差由两端点控制：$abs(hat(P)_x f - P f) <= max(abs(hat(P)_x u - P u), abs(hat(P)_x l - P l)) + integral (u - l) dif P$，再对有限多个端点应用强大数定律。]

括号数对函数类单调、对 $epsilon$ 反单调。Lipschitz 参数族的括号数由参数空间的外部覆盖数控制；紧伪度量参数集上的 Carathéodory 族在可积控制包络下具有有限括号数，由此得到 Wald–Jennrich 型一致强大数定律。对关于 $x$ 凸的随机被积函数，凸性与紧集上的可积控制给出一致 Lipschitz 包络，故紧集上的像类括号数有限，凸一致大数定律成立，并可同时对所有紧集与变样本量取一致；去掉可积控制则结论失效。反之，无原子测度下有限子集示性函数类的括号数恒为无穷，因而不满足一致大数定律。

#theorem[闭球族的 VC 维数与覆盖界][
在欧氏空间 $bb(R)^d$ 中，正半径闭球之族的 VC 维数恰为 $d + 1$。对任意 Borel 概率测度 $Q$ 与 $epsilon in (0, 1]$，存在基数至多为 $C_d epsilon^(-2d)$ 的内部 $epsilon$-网，其中 $C_d$ 只依赖于 $d$。
]
#proof[上界由 Radon 的仿射分割定理给出：$d + 2$ 个点可分成两个非空部分且其凸包相交，闭球无法打散这样的点集；下界由原点与标准基构成的单纯形实现。覆盖界则由 Haussler 的 $L^1$ 填充引理与 VC 类的打包界得到。]

同一 Radon 论证给出开齐次半空间族的 VC 维数恰为 $d$；锚定盒族 $lr([0, x))$ 的 VC 维数也恰为 $d$，并由此得到不含 $sqrt(log d)$ 因子的 $O(sqrt(d N))$ 期望星偏差界。对一致有界的 VC 类，Pollard–Haussler 界给出与样本量无关的经验 $L^p$ 覆盖数的多项式界；有限维线性子空间的伪维数不超过其维数。实值类的尺度敏感复杂度由 $gamma$-fat-shattering 维数刻画：全变差不超过 $L$ 的函数类，其 $gamma$-fat-shattering 维数至多为 $1 + floor(L / (2 gamma))$，而 $[0, 1]$ 上的 $L$-Lipschitz 类恰好达到该值。

#theorem[多元经验过程的泛函中心极限定理][
设 $D$ 为 $[0, 1]^l$ 上的 Polish Davydov–Zitikis 空间，三角阵列的样本量 $k_n -> infinity$，各行分布函数 $J_n$ 在 $[0, 1]^l$ 上一致收敛于连续分布函数 $F_mu$。则归一化经验过程
$ V_(k_n)(omega, x) = sqrt(k_n) (H_(k_n)(omega, x) - J_n(x)) $
作为 $D$-值随机元依分布收敛于以 $F_mu$ 为中心的钉扎布朗桥。
]
#proof[先用逐行耦合把各行化归独立同分布情形；以张量帽基作多线性网格插值，用 Rosenthal 不等式控制 $(2l + 2)$ 阶矩增量，再由二进链式论证得到插值过程在连续函数空间中的紧性；有限维分布由多元经验中心极限定理给出，最后用度量 Slutsky 定理过渡到 $D$。]

网格插值的统一误差为 $k^(-1/(2l+2))$ 阶并依概率消失，上确界范数亦依分布收敛；若极限分布函数有跳跃，则结论失效。
