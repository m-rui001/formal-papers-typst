#import "/paper/lib/preamble.typ": *
#let unit-label = "测度论"
#set document(title: "测度论——Measure Theory", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[测度论]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Measure Theory]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[37 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 629 个模块的内容，分为 37 节，涵盖 最优输运、Geometric、Integral、Function、Measure、构造、Group、覆盖、Measurable Space、向量测度、Set Algebra、容量、径向投影、Euclidean Configuration、选择，共 15 个方向。各节先给出定义，再给出主要结果。

#remark[规模][最优输运 141 个模块；Geometric 102 个模块；Integral 93 个模块；Function 91 个模块；Measure 76 个模块；构造 33 个模块；Group 33 个模块；覆盖 16 个模块；Measurable Space 13 个模块；向量测度 9 个模块；Set Algebra 7 个模块；容量 6 个模块；径向投影 6 个模块；Euclidean Configuration 2 个模块；选择 1 个模块。]
#pagebreak()
== 容量、信念函数与 Choquet 积分

设 $cal(A)$ 为布尔代数。函数 $f : cal(A) -> bb(R)$ 称为有限可加赋值，如果 $f(bot) = 0$，且对任意不交元 $a, b$ 有 $f(a or b) = f(a) + f(b)$。有限可加赋值满足模律
$ f(a or b) + f(a and b) = f(a) + f(b) $，
并且对任意非空有限族 $(A_i)_(i in I)$ 成立布尔容斥恒等式
$ f(or.big_(i in I) A_i) = sum_(emptyset != J subset.eq I) (-1)^(|J|+1) f(and.big_(j in J) A_j) . $
若还有 $f(top) = 1$ 且 $f$ 非负，则称 $f$ 为有限可加概率测度；它自动单调，并可由有限族两两不交时的可加性刻画。

#definition[Dempster–Shafer 信念函数][
设 $cal(A)$ 为布尔代数。函数 $f : cal(A) -> bb(R)$ 称为信念函数（或全单调的归一化容量），如果 $f(top) = 1$、$f(bot) = 0$、$f$ 非负，并且对任意正整数 $n$ 与任意 $A_1, dots, A_n in cal(A)$ 有
$ sum_(emptyset != J subset.eq lr(\{1, dots, n\})) (-1)^(|J|+1) f(and.big_(j in J) A_j) >= 0 . $
]

信念函数总是超模的，即 $f(a) + f(b) <= f(a or b) + f(a and b)$；特别地它在不交元上超可加，从而单调，信念取 $1$ 的元素对有限交封闭。信念函数有限可加，当且仅当对每个 $a$ 都有 $f(a) + f(a^c) = 1$，此时它恰好是有限可加概率测度。在至少含两个元素的集合 $W$ 上，把 $W$ 映为 $1$、把每个真子集映为 $0$ 的空信念函数是信念函数但不有限可加。

#theorem[Shafer 表示定理][
设 $W$ 为有限集。集函数 $b : cal(P)(W) -> bb(R)$ 是信念函数，当且仅当存在基本概率赋值 $m$，即满足 $m(emptyset) = 0$、$m >= 0$ 与 $sum_(B subset.eq W) m(B) = 1$ 的集函数，使得
$ b(X) = sum_(B subset.eq X) m(B) quad (X subset.eq W) . $
此时 $m$ 由 Möbius 反演唯一确定：
$ m(A) = sum_(B subset.eq A) (-1)^(|A without B|) b(B) . $
]

#proof[正向结论由布尔容斥恒等式给出全单调性；反向则对全单调不等式归纳，得到反演系数逐点非负。幂集格上的 Möbius 反演互为逆运算，故质量函数唯一。]

由此可知：$b$ 有限可加当且仅当质量全部集中在单点上，即 $sum_(x in W) b(\{x\}) = 1$；信念为 $1$ 的集合的全体之交（核）恰为所有焦元（$m(A) > 0$ 的集合）之并；若一族集合的真子集信念均为零，则它们的信念之和不超过 $1$。

再考虑一般子集族上的实值容量。设 $cal(S) subset.eq cal(P)(Omega)$，$nu : cal(P)(Omega) -> bb(R)$。若 $nu$ 在 $cal(S)$ 上非负且 $nu(emptyset) = 0$，则称其为 $cal(S)$ 上的容量；再要求保持包含关系即得单调容量。在单调容量中，对不交元成立 $nu(A union B) <= nu(A) + nu(B)$ 的称为次可加的，成立 $nu(A union B) + nu(A inter B) <= nu(A) + nu(B)$ 的称为次模的，反向不等式给出超模容量。还可进一步要求下连续、上连续与阶连续，并定义遗传零集与零可加性。取 $cal(S)$ 为可测集族，即得可测空间上的相应概念。

#proposition[单调次可加容量][
设 $nu$ 为可测空间上的单调次可加容量。则对任意可测集 $A, B$ 有 $nu(A union B) <= nu(A) + nu(B)$ 以及
$ abs(nu(A) - nu(B)) <= nu(A without B union B without A) . $
此外 $nu$ 零可加，并且上连续蕴含下连续。
]

#proof[把并集分解为不交并，并对对称差的两部分分别使用单调性与次可加性；零集情形由同两个性质直接得到。]

与容量相联系的还有共轭集函数 $overline(nu)(A) = nu(Omega) - nu(A^c)$：它在空集取零的集函数上是对合，把单调容量映为单调容量，把次模集函数映为超模集函数，并把上连续换成下连续。容量还可外延到任意子集，令
$ nu^*(S) = op("inf") lr(\{ nu(A) | A "可测且" S subset.eq A \}) $，
则它在可测集上与 $nu$ 一致，是全幂集上的单调容量；若 $nu$ 单调且次可加，外延仍次可加。有限测度的实值函数是单调、次模、阶连续且零可加的容量；凹畸变与平方根畸变 $A |-> sqrt(mu(A))$ 给出次模容量。

#definition[Choquet 积分][
设 $nu$ 为可测空间 $(Omega, cal(F))$ 上的集函数，$f$ 为有界可测函数。其 Choquet 积分定义为
$ integral^"C"_nu f = integral_0^infinity nu(lr(\{ x | t <= f(x) \})) dif t + integral_(-infinity)^0 (nu(lr(\{ x | t <= f(x) \})) - nu(Omega)) dif t . $
若 $a <= f <= b$，则它等于 $a nu(Omega) + integral_a^b nu(lr(\{ x | t <= f(x) \})) dif t$。
]

#theorem[次可加性与共单调可加性][
若 $nu$ 是次模容量，$f, g$ 是有界可测函数，则
$ integral^"C"_nu (f + g) <= integral^"C"_nu f + integral^"C"_nu g . $
若 $nu$ 只是单调容量，而 $f, g$ 共单调，则等号成立。
]

#proof[把积分写成水平集上的分层表示，并逐层使用次模不等式。共单调时两函数的水平集两两嵌套，分层求和可以直接重排。]

Choquet 积分对被积函数单调、可平移、对非负数齐次，常数函数 $c$ 的积分为 $c nu(Omega)$，并且关于上确界范数是 Lipschitz 的。当 $nu$ 取有限测度时，它与通常的积分一致。限制到可测子集 $S$ 上时，用 $A |-> nu(A inter S)$ 代替 $nu$ 即可，相应的性质与界逐条成立。

#example[单调集测度与离散积分][
在有限集合上，取值于非负实数、在空集上为零且单调的集函数称为单调集测度。设 $x_((1)) <= dots <= x_((n))$ 是 $x$ 的排序值，$U_k$ 是秩不小于 $k$ 的指标构成的上尾集。则生存函数 $t |-> mu(lr(\{ i | t < x_i \}))$ 是阶梯函数，而离散 Choquet 积分与 Shilkret 积分分别为
$ integral^"C"_mu x = sum_(k=1)^n x_((k)) (mu(U_k) - mu(U_(k+1))) , quad integral^"S"_mu x = max_k x_((k)) mu(U_k) , $
其中 $U_(n+1) = emptyset$。二者与排序置换的选取无关，并对被积函数单调。计数测度与二进测度 $E |-> sum_(i in E) 2^i$ 是典型的单调集测度，后者在整个幂集上严格单调。
]

== 测度的构造：柱集、联合可测性与可测选择

设 $A$ 为可数离散可测空间，记 $Omega = bb(N) -> A$ 为单侧序列空间。对长度 $n$ 的有限词 $u$，词柱 $[u]$ 是前 $n$ 个坐标被 $u$ 固定的序列所成的集合。词柱连同空集构成 $pi$-系统并生成乘积 $sigma$-代数；可数乘积概率测度在 $[u]$ 上的质量等于 $product_(i < n) mu_i(lr(\{ u_i \}))$，而两个有限测度只要在所有词柱上取值相同就处处相同。由长度 $m$ 的词柱生成的子 $sigma$-代数随 $m$ 递增，其上确界就是乘积 $sigma$-代数。

#definition[柱状预测度][设 $A$ 为有限字母表。有限词上的非负实值函数 $w$ 称为柱状预测度，若对每个有限词 $u$ 都有 $ w(u) = sum_(a in A) w(u a) $。]

#theorem[柱测度的构造与唯一性][设 $A$ 为有限离散可测空间，$w$ 为柱状预测度。则存在 $Omega$ 上的 Borel 测度 $mu$，使 $mu([u]) = w(u)$ 对每个有限词 $u$ 成立，并且这样的 $mu$ 唯一。]

#proof[各阶边缘测度组成射影族，在词柱上给出有限可加内容，应用 Carathéodory 扩张定理即得测度；唯一性来自词柱构成的 $pi$-系统。]

取各坐标概率为 $p_i$ 与 $1 - p_i$ 的乘积作权，便得到非齐次 Bernoulli 乘积测度；它在 $0 < p_n < 1$ 时对开集赋正质量，在 $delta <= p_n <= 1 - delta$ 时无原子。在词柱滤子下，两个有限测度 $mu << nu$ 在含 $x$ 的长度 $m$ 词柱上的质量之比是第 $m$ 层柱 $sigma$-代数下的条件期望，故当 $m -> infinity$ 时几乎处处收敛到 Radon–Nikodym 导数。对有限字母表上的无原子有限测度，长度 $n$ 的词柱质量随 $n$ 一致趋于零，因而每个非空开闭集可按给定比例近似分成两个非空开闭集。

#theorem[Carathéodory 联合可测性][设 $X$ 为开集可测的可伪度量空间并带有可数稠密序列 $(d_i)$，$Y$ 为任意可测空间。若对每个 $i$ 截面 $y |-> f(d_i, y)$ 可测，而对每个 $y$ 截面 $x |-> f(x, y)$ 连续，则 $f : X times Y -> Z$ 联合可测。若连续性只对 $nu$-几乎处处的 $y$ 成立，则存在与 $f$ 在 $mu times.o nu$-几乎处处相等的可测修正。]

#proof[对每个 $n$ 取最小指标 $k_n(x)$，使 $d_(k_n(x))$ 与 $x$ 的距离小于 $(n+1)^(-1)$。纤维 $lr(\{ x | k_n(x) = i \})$ 是开球 $B(d_i, (n+1)^(-1))$ 减去有限个开球之并，故 $k_n$ 可测；阶梯逼近 $g_n(x, y) = f(d_(k_n(x)), y)$ 的原像按这些纤维分解为可测集之并。$g_n$ 在 $f$ 关于 $x$ 连续的点上逐点收敛到 $f$。]

#definition[解析集、余解析集与双解析集][设 $X$ 为拓扑空间。若 $A subset.eq X$ 是某个 Polish 空间的连续像，则称 $A$ 为解析集；若 $X without A$ 解析，则称 $A$ 为余解析集；若 $A$ 与其补集都解析，则称 $A$ 为双解析集。]

#theorem[Lusin 分离与 Suslin 定理][设 $X$ 为 Polish 空间并赋 Borel $sigma$-代数。两个不交的解析集可被 Borel 集分离；子集 $A subset.eq X$ 是 Borel 集当且仅当它是双解析集。]

#proof[分离由解析集的正则表示逐层构造可测集得到。Suslin 定理的一方向是 Borel 集皆解析，另一方向把分离定理用于 $A$ 与其补集。]

Hausdorff 空间若其底集解析，则称为 Suslin 空间，等价地它是 Baire 空间 $bb(N)^bb(N)$ 的连续满射像；此类空间对连续满射像、闭嵌入与可数乘积封闭，基数不超过连续统。若 Hausdorff 空间带有更细的 Polish 拓扑，则称为 Lusin 空间，此时两个拓扑生成同一 Borel $sigma$-代数。对可测的 Suslin 格式，其 Suslin 核在任何 $s$-有限测度下都是零测可测的，于是乘积可测集在 Suslin 空间坐标上的投影也是零测可测的。

#theorem[可测选择定理][设 $X$ 为可测空间，$Y$ 为赋 Borel $sigma$-代数的 Polish 空间，集值映射 $Phi : X -> cal(P)(Y)$ 取非空闭值。若对每个开集 $U subset.eq Y$，下逆像 $lr(\{ x | Phi(x) inter U != emptyset \})$ 可测，则存在可测映射 $phi : X -> Y$ 使 $phi(x) in Phi(x)$ 处处成立，并且存在可数族 $(phi_n)$，使 $Phi(x)$ 是 $lr(\{ phi_n(x) | n in bb(N) \})$ 的闭包。]

#proof[取 $Y$ 的可数基，按下逆像的可测性逐层选取可测的逼近点，使其在每个纤维中稠密；闭值条件保证极限仍落在纤维内。]

在完备 $s$-有限测度空间上，图可测的对应到 Suslin 空间有处处可测选择，去掉完备性仍可得几乎处处可测选择，由此可得 Filippov 隐函数定理。若对应取非空紧值且上、下半连续，目标函数在其图上连续，则上确界值函数连续，最大值对应取非空紧值且上半连续；与选择定理结合即得可测的最大值选择。对 Carathéodory 映射，若每个参数有唯一零点而空间为 $sigma$-紧 Borel 度量空间，则零点映射可测。

三分 Cantor 集上的 Cantor 测度给 $n$ 级三进柱赋质量 $2^(-n)$，它是 Ahlfors 正则的，维数恰为 $gamma = frac(log 2, log 3)$。公平掷币乘积测度经二进展开推前为区间上的 Lebesgue 测度，而有偏 Bernoulli 测度与之互相奇异。在第二可数局部紧 Hausdorff 空间上，Borel 测度可沿可测映射作纤维分解，并可由紧支撑连续函数的可数稠密序列刻画。

== 覆盖论证、密度拓扑与近似微积分

设 $(X, d)$ 为伪度量空间，其上赋有 $sigma$-代数与测度 $mu$，闭球记为 $overline(B)(x, r)$。

#definition[加倍测度][称 $mu$ 为闭球加倍测度，若存在常数 $gamma >= 1$，使对一切 $x in X$ 与 $r > 0$ 都有
$ 0 < mu(overline(B)(x, r)) < infinity, quad mu(overline(B)(x, 2r)) <= gamma mu(overline(B)(x, r)). $
若上式只在每个 $x$ 的某个小尺度范围内成立，则称 $mu$ 局部加倍；称 $mu$ 渐近加倍，若对 $mu$-几乎处处的 $x$ 有
$ lim sup_(r -> 0) mu(overline(B)(x, 2r)) / mu(overline(B)(x, r)) < infinity. $]

迭代加倍不等式给出二进尺度上的体积增长与球心平移估计。加倍测度是 $sigma$-有限且 Borel 正则的，并迫使 $X$ 可分、第二可数；有限维实赋范空间上的 Haar 测度即其例。球测度的半连续性是覆盖论证的技术基础：$mu(B(x, r))$ 联合下半连续，$mu(overline(B)(x, r))$ 联合上半连续且关于半径右连续。由此可知局部加倍轨迹为闭集，严格的下幂增长轨迹为 $G_delta$ 集。

#theorem[闭球 Lebesgue 密度定理][设 $mu$ 是渐近加倍的 Borel 测度，且在闭球上有限。则对任意子集 $S subset X$，$mu$-几乎处处的 $x in S$ 满足
$ lim_(r -> 0) mu(overline(B)(x, r) inter S) / mu(overline(B)(x, r)) = 1. $]

#proof[把 $X$ 分解为可数个闭的局部加倍片；在每一片上，半径 $r$ 的闭球可被至多 $M^4$ 个半径 $r/2$ 的闭球覆盖，迭代后得到任意相对尺度下的覆盖数估计，再配合 Vitali 型选取即得结论。]

#corollary[密度拓扑][设 $mu$ 满足闭球 Lebesgue 密度性质。称零可测集 $U$ 为密度开集，若 $U$ 中每一点都是 $U$ 沿闭球的密度 $1$ 点。在 $sigma$-有限假设下密度开集对任意并封闭，因而构成细于度量拓扑的密度拓扑。该拓扑是 Baire 的，其无处稠密集恰为零测集。]

#theorem[闭球平均与极大算子][记
$ A_r f(x) = 1 / mu(overline(B)(x, r)) integral_(overline(B)(x, r)) f dif mu. $
在闭球加倍测度下，对 $1 <= p < infinity$ 有 $norm(A_r f)_(L^p(mu)) <= gamma^(1/p) norm(f)_(L^p(mu))$；若测度还 Borel 正则，则对 $f in L^p$ 有 $A_r f -> f$ 几乎处处并在 $L^p$ 中收敛。中心闭球极大算子
$ M f(x) = sup_(r > 0) 1 / mu(overline(B)(x, r)) integral_(overline(B)(x, r)) norm(f) dif mu $
在第二可数度量空间上满足与测度无关的弱型 (1,1) 不等式 $mu(lr(\{ x | M f(x) > t \})) <= N integral norm(f) dif mu / t$，并对 $1 < p < infinity$ 满足强型 (p,p) 估计，常数只依赖于几何重数 $N$ 与 $p$。]

#proof[弱型估计来自半径有界的两测度 Besicovitch 覆盖不等式，强型估计由弱型估计与分层截断得到；加倍情形下则把闭球按二进尺度分解并用加倍性控制相邻尺度的重叠。强型 (1,1) 不可期待：$[0, 1]$ 的特征函数属于 $L^1(bb(R))$，其闭球极大函数却有无穷的 $L^1$ 范数。]

超度量空间中，任意半径有界的闭球族都能抽出两两不交的子族，其 $tau$-扩大仍覆盖原来的并，故局部有限 Borel 测度的微分定理与密度定理无需加倍性。定量 Besicovitch 性质由重数界 $N$ 刻画：有限维实赋范空间满足它，无穷维 Hilbert 空间 $ell^2$ 则对任何有限 $N$ 都不满足。

称 $f : X -> Y$ 在 $x$ 处有 $mu$-近似极限 $y$，若对 $y$ 的每个邻域 $V$，集合 $lr(\{ z | f(z) in.not V \})$ 在 $x$ 处沿闭球的密度为零；近似极限等于 $f(x)$ 时称 $f$ 在 $x$ 处近似连续。Hausdorff 目标空间中近似极限唯一，并对局部几乎处处相等、连续后复合与乘积映射相容。

#theorem[Denjoy–Stepanov 定理][设 $X$ 为第二可数的 Besicovitch 度量空间，$mu$ 为其上局部有限的 Borel 测度，$Y$ 为度量空间。则每个 $mu$-几乎处处可测的映射 $f : X -> Y$ 在 $mu$-几乎处处近似连续。一致局部加倍的局部有限测度下结论同样成立。]

#proof[由密度定理，开集的原像在去掉一个零测集后是密度开集；逐点应用 Lusin–Menchoff 的密度开邻域刻画即可。]

闭球 Lebesgue 点蕴含近似连续性，反之需局部有界性：在二进区间上高度为 $4^(n+1)$ 的尖峰函数属于 $L^1(bb(R))$，在 $0$ 处近似连续，但 $0$ 不是它的闭球 Lebesgue 点。

称 $f : E -> F$ 在 $x$ 处近似可微，导数为 $L$，若对每个 $epsilon > 0$，集合 $lr(\{ y | norm(f(y) - f(x) - L(y - x)) <= epsilon norm(y - x) \})$ 在 $x$ 处密度为 $1$。

#theorem[Whitney 逼近定理与面积公式][设 $U$ 为欧氏空间中的开集，$f$ 为几乎处处强可测映射。则 $f$ 在 $U$ 上几乎处处近似可微，当且仅当对每个 $epsilon > 0$ 存在 $g in C^1$，使 $f$ 与 $g$、$f$ 的近似导数与 $g$ 的导数在一个测度小于 $epsilon$ 的集合之外一致。此外，若 $Phi$ 在 $U$ 上几乎处处近似可微，则对非负可测函数 $h$ 有
$ integral_U abs(op("det") D Phi(x)) h(Phi(x)) dif x = integral_(Phi(U)) h(y) N(Phi, y) dif y, $
其中 $N(Phi, y)$ 为纤维 $Phi^(-1)(y)$ 的基数。]

#proof[紧集上的 Whitney $C^1$ 延拓定理由二进分解与光滑单位分解给出，与 Lusin 度量的完备性结合即得逼近定理。面积公式把 $U$ 分解为可数个近似可微的单射 $C^1$ 片，在每片上应用经典换元公式后求和；不满足 Lusin 条件 (N) 的映射可在零测集上重新定义而保持近似导数。]

覆盖论证还有若干应用。若 $mu$ 在 $K$ 上局部加倍、$mu(X without K) = 0$，且零可测集 $E$ 在 $K$ 的每一点处沿闭球的下密度一致不小于 $c > 0$，则 $mu(E) = mu(X)$。称 $E$ 对加倍测度为薄集，若 $X$ 上每个闭球加倍测度都使它为零测集；一致多孔集、真线性子空间与 Lipschitz 函数的图都是薄集，非空开集都是胖集。Kleinbock–Wang 定理给出 $[0, 1]^d$ 上矩形上极限集具有全测度的充分条件：中心集序列对半径序列局部遍在，且 $sum_k product_i psi_k(i) / rho_k(i)$ 发散。若以 $A$ 中点为中心的闭 $epsilon$-球测度至多为 $M$，则 $mu(A) <= N_epsilon(A) M$。

== 欧氏配置与钉住的树边长集的维数阈值

设 $d$ 为正整数，$bb(R)^d$ 为 $d$ 维欧氏空间，$cal(L)^d$ 为其上的勒贝格测度。对 $R >= 0$，记轴对齐闭立方体
$ [-R, R]^d = lr(\{ x in bb(R)^d | forall i, -R <= x_i <= R \}) $。
它是 Borel 可测的，并且体积为 $(2R)^d$。

#definition[上勒贝格立方密度][
对任意子集 $E subset bb(R)^d$，其上勒贝格立方密度定义为
$ overline(delta)(E) = limsup_(R -> +infinity) frac(cal(L)^d (E inter [-R, R]^d), (2R)^d) $。
称 $E$ 具有正上勒贝格密度，如果 $overline(delta)(E) > 0$。
]

由体积公式立即得到上界 $overline(delta)(E) <= 1$，而具有正上勒贝格密度的集合必非空。这个量只要求集合在越来越大的立方体中占有固定比例的份额，因而是几何 Ramsey 理论中刻画“大”集合的一种自然判据。

#definition[欧氏全等、平行四边形与相似配置][
两个子集 $A, B subset bb(R)^d$ 称为欧氏全等，如果存在 $bb(R)^d$ 的全局等距自同构 $f$ 使 $f(A) = B$。
四个点 $p_1, p_2, p_3, p_4$ 称为构成平行四边形，如果它们两两不同且 $p_2 - p_1 = p_4 - p_3$；若此外 $p_1, p_2, p_3$ 不共线，则称为非退化平行四边形。
对三点 $x_1, x_2, x_3$，称 $A$ 含有与之相似的配置，如果存在 $y_1, y_2, y_3 in A$ 使 $(y_1, y_2, y_3)$ 与 $(x_1, x_2, x_3)$ 相似。特别地，$E$ 含有边长为 $t$ 的正三角形，是指 $t > 0$ 且存在三点 $x_1, x_2, x_3 in E$ 两两距离均为 $t$。
]

于是“$A$ 含有平行四边形”就是存在四点满足上述条件，非退化情形的要求相同。以下把这些配置限制在平面，并考察一个有限图在平面集合中的全部实现所给出的边长数据。

#definition[边长向量与钉住的树边长集][
设 $T$ 是有限简单图，顶点集为 $V$，边集为 $E(T)$。顶点映射 $psi : V -> bb(R)^2$ 沿每条边 $e = lr(\{a, b\})$ 取距离 $abs(psi(a) - psi(b))$，所得的向量 $ell_psi in bb(R)^(E(T))$ 称为 $psi$ 的边长向量。
固定顶点 $v$、钉点 $x in bb(R)^2$ 与子集 $A subset bb(R)^2$。钉住的边长集是所有满足 $psi(v) = x$ 且 $psi(V) subset A$ 的单射实现 $psi : V arrow.r.hook bb(R)^2$ 的边长向量所组成的集合。
]

边长向量的每个坐标都非负，单射实现时严格为正；钉住的边长集关于 $A$ 的包含关系单调，对钉点与集合同时施行平面等距变换保持不变，而当钉点落在 $A$ 之外时集合为空。

#theorem[Ou–Taylor 钉住的树边长维数阈值定理][
设 $T$ 是具有 $k >= 1$ 条边的有限树，$v$ 是它的一个顶点，$A subset bb(R)^2$。存在由 $T$ 决定的维数阈值：只要 $dim_(cal(H))(A)$ 超过该阈值，就存在钉点 $x in A$，使钉住的边长集具有正的 $k$ 维勒贝格测度。
]

#proof[
证明对树的边数作归纳：从钉点出发逐边延伸，在每个已有顶点处考察下一条边的可容许长度。Hausdorff 维数假设保证这样的可选长度集合足够大，逐边累乘后得到边长向量所组成的集合具有正的 $k$ 维测度。
]

#corollary[不可数性][
在上述定理的假设下，存在钉点 $x in A$，使 $A$ 实现 $T$ 的不可数多个互不相同的边长向量。
]

维数假设不能去掉。若 $A subset bb(R)^2$ 有限，则 $dim_cal(H)(A) = 0$，而任何至少含一条边的有限简单图在有限集 $A$ 中的单射实现只有有限多个，钉住的边长集至多有限，测度为零。例如两点集 $A = lr(\{0, e_0\})$ 在钉点 $0$ 处给出单边树 $K_2$ 的非空实现，但维数为零。反之，半边长 $R > 0$ 的闭立方体 $[-R, R]^d$ 具有满的 Hausdorff 维数 $d$；特别地，$[-1, 1]^2$ 是含原点的紧集，其维数大于 $5/4$，并且对单边树 $K_2$ 在原点处的钉住边长集具有正的一维测度。

== 重排、弱收敛与条件期望

设 $(alpha, mu)$ 为测度空间，$f : alpha -> overline(bb(R))_(>= 0)$ 为非负扩充实值函数。

#definition[递减重排与等测][$f$ 的递减重排是 $(0, infinity)$ 上的函数 $f^*$，由
  $ c < f^*(s) <=> s < mu lr(\{ x | c < f(x) \}) $
  唯一确定。定义在 $(beta, nu)$ 上的非负函数 $g$ 与 $f$ 等测，是指对每个阈值 $c$ 都有
  $ mu lr(\{ x | c < f(x) \}) = nu lr(\{ y | c < g(y) \}) $。]

等测是等价关系，并在几乎处处相等、乘以常数、取正幂与截断减法下封闭；等测函数具有相同的递减重排、本质上确界与 $L^p$ 半范数。在有限测度空间上，递增重排由 $f_*(s) = f^*(mu(alpha) - s)$ 给出，它在 $(0, mu(alpha))$ 上与 $f$ 等测，因而对任意可测的 $Phi$ 保持下积分。

#theorem[重排不等式与 Lorentz 空间的赋范性][对任意测度 $mu$ 与 $mu$-几乎处处可测的 $f, g : alpha -> overline(bb(R))_(>= 0)$，
  $ integral^(-)_alpha f(x) g(x) dif mu <= integral^(-)_0^infinity f^*(s) g^*(s) dif s $。
  记 $norm(f)_(L^{p,q})$ 为由 $norm(f)^*$ 定义的 Lorentz 泛函，$norm(f)_(L^{p,q})^("**")$ 为以极大重排代替递减重排所得的 Calderón 泛函。若 $(p_1, p_2)$ 与 $(q_1, q_2)$ 是 $[1, infinity]$ 中的共轭指数对，则对几乎处处强可测的 $f, g$ 有
  $ integral^(-)_alpha norm(f(x)) norm(g(x)) dif mu <= norm(f)_(L^{p_1, q_1}) norm(g)_(L^{p_2, q_2}) $。
  又当 $1 <= q <= infinity$ 时 Calderón 泛函次可加；当 $1 < p <= infinity$ 时存在只依赖 $p$ 的常数 $C_p$ 使
  $ norm(f)_(L^{p,q}) <= norm(f)_(L^{p,q})^("**") <= C_p norm(f)_(L^{p,q}) $。]

#proof[把各积分写成超水平集测度的重积分，再逐层比较被积函数；后两式由重排的单调性及对数 Haar 测度的伸缩不变性得到。]

Lorentz 泛函可由剖面 $R$ 直接定义：在 $q = infinity$ 时取 $op("sup")_(s > 0) s^(1/p) R(s)$，在 $0 < q < infinity$ 时取 $lr(( integral_0^infinity (s^(1/p) R(s))^q dif s / s ))^(1/q)$，而在 $p = 0$ 或 $q = 0$ 时取 $0$。这里的积分针对对数 Haar 测度 $dif s / s$，它在 $0$ 附近发散，并在伸缩 $s mapsto c s$（$c > 0$）下不变；相应的 $L^r$ 范数满足常数为 $2^(max(1/r - 1, 0))$ 的 Minkowski 型不等式。泛函关于 $R$ 单调且正齐次。重排不等式一般严格：在两点计数测度空间上取互不相交的示性函数，左端为 $0$ 而右端为 $1$。

设 $(E, d)$ 为扩张伪度量空间。对 $f, g : alpha -> E$，Ky Fan 距离定义为
$ d_"KF"(f, g) = op("inf") lr(\{ epsilon | mu lr(\{ x | epsilon < d(f(x), g(x)) \}) <= epsilon \}) $。
它满足三角不等式，$d_"KF"(f, g) <= c$ 当且仅当 $mu lr(\{ x | c < d(f(x), g(x)) \}) <= c$，而 $d_"KF"(f, g) = 0$ 当且仅当 $f = g$ 几乎处处。

#theorem[依测度收敛的度量化][在任意测度空间上，$f_i$ 依 $mu$-测度收敛于 $g$ 当且仅当 $d_"KF"(f_i, g) -> 0$。若 $E$ 完备，则 Ky Fan 距离下的 Cauchy 列有极限，并可取几乎处处强可测的极限；在有限测度空间上，对几乎处处相等的函数取商即得完备度量空间，其拓扑正是依测度收敛的拓扑。]

例如 $f_n = bb(1)_([n, infinity))$ 在 $bb(R)$ 上处处趋于 $0$，但 $d_"KF"(f_n, 0) = 1$，说明测度的有限性不可省；反之 $[0, 1]$ 上的二进打字机序列依测度收敛于 $0$，却在每一点发散。

对 $mu$-几乎处处可测的扩充实值函数构成的非空族 $cal(U)$，其本质下确界 $Y$ 是指：$Y$ 几乎处处可测，对每个 $U in cal(U)$ 有 $Y <= U$ 几乎处处，且任何满足这两条性质的 $Z$ 都满足 $Z <= Y$ 几乎处处。在 $sigma$-有限测度空间上本质下确界存在且几乎处处唯一，并可由族中一列 $U_n$ 的逐点下确界实现；若族对两两取小封闭，还可取 $U_n$ 单调不增。本质上确界由取负得到。逐点确界则未必可测：在 $[0, 1]$ 上由所有单点尖峰组成的不可数族，其逐点上确界为 $1$，而本质上确界几乎处处等于 $0$。

设 $(Omega, m_0, mu)$ 为有限测度空间，$E$ 为实 Banach 空间。对 $1 <= p < infinity$ 与子 $sigma$-代数 $m$，Bochner 空间 $L^p(mu; E)$ 上的条件期望是值域为 $m$-可测子空间的压缩线性投影，并满足塔性质；若 $m_n$ 为递增的子 $sigma$-代数，则 $mu[f | m_n]$ 在 $L^p$ 中收敛到关于 $m_n$ 所生成的 $sigma$-代数的条件期望。实值情形下，Ando 定理断言：$1 < p < infinity$ 且 $p != 2$ 时，有限测度空间上每个固定常数函数 $1$ 的压缩线性投影都是某子 $sigma$-代数的条件期望；$p = 2$ 时有正交投影反例。若 $P$ 与 $id - P$ 都是压缩投影，则 $2P - id$ 是自逆线性等距，反之亦然。

#theorem[Bochner 空间中的 Dunford 弱紧性][设 $(Omega, Sigma, mu)$ 为有限测度空间，$E$ 为自反实 Banach 空间。$L^1(mu; E)$ 的子集 $K$ 的弱闭包紧，当且仅当 $K$ 依范数有界且一致可积。]

#proof[必要性由弱紧集的有界性及可积函数族的绝对连续性得到；充分性则对一致可积列作对角抽取，得到依测度收敛的截断列，再由 $L^1$–$L^infinity$ 对偶与自反性识别其弱极限。]

自反性不可省：单点 Dirac 空间上 $ell^1(bb(N))$ 的标准基有界且一致可积，其弱闭包却不紧。特别地，$L^1(mu)$ 具有 Dunford–Pettis 性质，即弱紧算子把弱收敛列映为范数收敛列；其二次对偶可分解为可数可加部分与纯有限可加部分。

#theorem[Brezis–Lieb 定理][设 $0 < p < infinity$，$f_i, g in L^p(mu)$，且 $f_i -> g$ 几乎处处。若 $norm(f_i)_p$ 最终有界，则
  $ integral_Omega abs(norm(f_i(x))^p - norm(f_i(x) - g(x))^p - norm(g(x))^p) dif mu -> 0 $，
  从而 $integral_Omega norm(f_i(x))^p dif mu - integral_Omega norm(f_i(x) - g(x))^p dif mu -> integral_Omega norm(g(x))^p dif mu$。]

#proof[由一致幂余项估计 $abs(norm(a + b)^p - norm(a)^p) <= epsilon norm(a)^p + C norm(b)^p$、几乎处处收敛与积分的绝对连续性，应用控制收敛定理。]

由此得到 Riesz–Scheffé 判据：几乎处处收敛且 $norm(f_i)_p -> norm(g)_p$ 时 $norm(f_i - g)_p -> 0$；依测度收敛的版本同样成立。$p = infinity$ 时结论失效：$f_n = bb(1)_([0, 1]) + bb(1)_([n + 2, n + 3])$ 处处收敛于 $bb(1)_([0, 1])$，而 $L^infinity$ 误差恒为 $1$。

== 函数空间的重排、Orlicz 结构与范数的光滑性

设 $(alpha, mu)$ 为测度空间，$f : alpha -> [0, infinity]$ 几乎处处可测。$f$ 的递减重排 $f^*$ 是 $(0, infinity)$ 上单调不增且与 $f$ 等测的函数。Hardy–Littlewood 极大重排在 $t > 0$ 时等于 $t^(-1) integral_0^t f^*(s) dif s$，在 $t <= 0$ 时取 $f$ 的本质上确界；它逐点控制 $f^*$，在 $bb(R)$ 上单调不增，并满足次可加性，而递减重排本身逐点并不次可加，这正是取平均的原因。若对一切 $t > 0$ 都有 $integral_0^t f^*(s) dif s <= integral_0^t g^*(s) dif s$，则称 $f$ 被 $g$ 次优超；这一关系等价于两个极大重排的逐点比较，并可由水平截断的对偶刻画给出。卷积的极大重排则由 O'Neil 不等式控制，其右端是 $t$ 乘以两个函数的极大重排在 $t$ 处取值之积，再加上尾部积分 $integral_t^infinity f^*(s) g^*(s) dif s$。

#definition[Lorentz 范数][对 $0 < p, q < infinity$，令
$ norm(f)_(L^(p,q)) = lr(( integral_0^infinity (s^(1/p) f^*(s))^q dif s / s ))^(1/q), $
并在 $q = infinity$ 时取 $op("sup")_(s > 0) s^(1/p) f^*(s)$。几乎处处强可测且此量有限的函数构成 Lorentz 空间 $L^(p,q)(mu)$。]

#theorem[Hardy 平均不等式与指数阶梯][对任意测度与 $1 < p$，极大重排的 $L^p(0, infinity)$ 半范数被 $f^*$ 的 $L^p(0, infinity)$ 半范数控制；当 $f$ 几乎处处可测时，后者等于 $integral f^p dif mu$ 的 $p$ 次根。又若 $0 < p < infinity$、$0 < q_1 <= q_2 <= infinity$，则
$ norm(f)_(L^(p,q_2)) <= (q_1/p)^(1/q_1 - 1/q_2) norm(f)_(L^(p,q_1)), $
特别地 $L^(p,q_1)(mu) subset.eq L^(p,q_2)(mu)$，而对角情形 $q = p$ 恰好回到 $L^p(mu)$ 范数。]

Young 函数是 $[0, infinity) -> [0, infinity]$ 上的凸函数 $Phi$，满足 $Phi(0) = 0$、左连续、强制，且不在正数处恒为 $0$ 或 $infinity$。其 Legendre–Fenchel 余函数 $Phi^*(s) = op("sup")_(t >= 0) (t s - Phi(t))$ 仍是 Young 函数，并有 Young 不等式 $t s <= Phi(t) + Phi^*(s)$。幂函数 $t^p$（$1 <= p < infinity$）、$op("exp") t - 1$ 与在 $[0,1]$ 上为 $0$、在 $(1, infinity)$ 上取 $infinity$ 的障碍函数都是例子。给定 $Phi$，定义模 $rho_Phi(f) = integral Phi(norm(f(x))) dif mu$ 与 Luxemburg 半范数 $norm(f)_(L^Phi) = op("inf") lr(\{ c > 0 : rho_Phi(f/c) <= 1 \})$；几乎处处强可测且此半范数有限的函数构成 Orlicz 空间 $L^Phi(mu)$。实值情形下，$Phi$ 为偶的凸函数，在原点以外严格为正，且满足 $Phi(t)/t -> 0$（$t -> 0^+$）与 $Phi(t)/t -> infinity$，这就是 $N$-函数；由密度 $phi$ 生成的 $Phi(t) = integral_0^abs(t) s phi(s) dif s$ 是其典型来源。

#theorem[Orlicz–Hölder 不等式与 $Delta_2$ 准则][对任意测度空间与 Young 函数 $Phi$，
$ integral norm(f(x)) norm(g(x)) dif mu <= 2 norm(f)_(L^Phi) norm(g)_(L^(Phi^*)). $
若 $Phi$ 满足整体 $Delta_2$ 条件 $Phi(2t) <= K Phi(t)$，则 $f in L^Phi(mu)$ 当且仅当 $rho_Phi(f) < infinity$；在有限测度空间上，渐近 $Delta_2$ 条件保证 Luxemburg 半范数对集合的绝对连续性以及尾部截断的范数收敛。取 $Phi(t) = t^p$ 时 Luxemburg 半范数恰为 $L^p$ 范数，取障碍函数时恰为本质上确界。]

对 $1 < p < infinity$，带符号幂映射 $s mapsto abs(s)^(p-2) s$ 是 $s mapsto abs(s)^p / p$ 的导数，严格单调，且与共轭指数 $q$ 的对应映射互为逆映射；它逐点提升为 $L^p(mu) -> L^q(mu)$ 的算子，并给出幂泛函的梯度。

#theorem[$L^p$ 幂泛函的 Fréchet 可微性][设 $1 < p < infinity$。泛函 $u mapsto norm(u)^p / p$ 在整个 $L^p(mu)$ 上（含 $u = 0$）严格 Fréchet 可微，其导数为
$ h mapsto integral abs(f(x))^(p-2) f(x) h(x) dif mu, $
算子范数等于 $norm(f)^(p-1)$。于是范数 $u mapsto norm(u)$ 在原点之外严格可微，$u mapsto norm(u - q_0)$ 在 $u != q_0$ 处严格可微。]

#proof[导数的连续性来自带符号幂映射的模估计：当 $1 < p <= 2$ 时它整体 $(p-1)$-Hölder 连续，当 $2 <= p$ 时在有界集上 Lipschitz；余项估计即给出严格可微性。端点 $p = 1$ 不可放宽，因为 $abs(s)$ 在 $0$ 处不可微。约束 $integral K(x) u(x) dif mu = c$ 下的范数极值点则满足 $K$ 与 $abs(u)^(p-2) u$ 之间的 Euler–Lagrange 型关系。]

一维的两点极化把函数在关于 $b$ 对称的两点上的值重新分配，使较大值落在选定半直线上。它保持可测性、等测性、各 $L^p$ 范数与 Lipschitz 常数，不增大 $L^1$ 距离，并使非负函数乘积的积分不减；沿适当的轴序列反复极化，在 $L^1$ 中收敛到对称递减重排，而对称递减重排本身是所有极化的不动点。由此得到重排不等式。

#theorem[Riesz 重排不等式][设 $E$ 为有限维实内积空间，$f, g, h : E -> [0, infinity]$ 非负且几乎处处可测。把三者分别换成各自的对称递减重排后，
$ integral_E integral_E f(x) g(x - y) h(y) dif y dif x $
不会减小。对可测集 $A, B, C$，结论是把它们换成同测度的中心球；若核严格径向递减，则等号成立当且仅当这些集合是相差平移的中心球。]

#proof[先用层蛋糕公式化为集合情形，再对单位向量作 Steiner 对称化；每次对称化不减小三重积分，迭代后逼近中心球。]

其余方向可概括如下。混合范数空间先对第一变量取 $L^q$ 半范数、再对第二变量取 $L^r$ 半范数；当 $q = r$ 时它与乘积测度上的 $L^q$ 重合，并满足各向异性 Hölder 不等式，Orlicz 情形有相应的迭代 Luxemburg 范数比较。反向 Hölder 不等式断言：若 $0 < p < 1$ 且 $1/p + 1/q = 1$，则 $norm(f)_p norm(g)_q <= integral f g dif mu$。在任意可测空间上，若可测随机向量序列的范数下极限有限，则可抽出可测的严格递增随机指标子列使其有界。下解析函数在 s-有限测度下几乎处处可测，其下确界投影仍为下解析函数。

== 重排、对称化与积分收敛准则

设 $E$ 为有限维实赋范空间，$mu$ 为其上的可加 Haar 测度。对 $Omega subset.eq E$，以原点为中心、与 $Omega$ 等测的开球记作 $Omega^*$；测度无限时它取为整个空间。函数在 $Omega$ 上的重排，就是把它的水平集换成同心球层。

#definition[对称递减重排与对称递增重排][设 $f : E -> [0, infinity]$ 可测。对称递减重排 $f^*$ 是截断函数 $1_Omega f$ 的 Schwarz 重排，它在 $Omega^*$ 上沿半径递减；对称递增重排由
$ f_*(z) = sup lr(\{ t >= 0 | mu(Omega) - mu(B(0, norm(z))) < mu(lr(\{ y in Omega | t < f(y) \})) \}) $
给出，即把水平集的径向体积分布反向。]

#theorem[保测性与 Hardy–Littlewood 下界][在上述设定下，$f^*$ 与 $f$ 等测，因而两者在各自定义域上的 $L^p$ 半范数对一切 $p in [0, infinity]$ 相等，并且在 $f$ 的下积分有限时 Bochner 积分保持不变。若 $Omega$ 的测度有限，$u, v >= 0$ 且乘积 $u v$ 在 $Omega$ 上可积，则把对称递增重排与对称递减重排配对时有
$ integral_(Omega^*) u_* v^* dif mu <= integral_Omega u v dif mu . $]

#proof[由 Cavalieri 原理，重排只改变水平集的形状而不改变其测度，故等测性以及 $L^p$ 范数、积分的保持都是层蛋糕表示的直接推论。Hardy–Littlewood 下界先对示性函数用保测性，再经单调逼近得到一般情形。]

在平面 $bb(R)^2$ 上，函数形式的 Steiner 对称化沿第一个坐标进行：固定 $x_2$，把 $t |-> f(t, x_2)$ 换成它在直线上的对称递减重排。所得函数关于 $x_1$ 偶对称、在 $x_1 > 0$ 上单调不增，并且在每条水平线上与 $f$ 等测。于是在水平纤维区域 $lr(\{ x | x_2 in T \})$ 上，它与 $f$ 整体等测，$L^p$ 半范数（$1 <= p < infinity$）、带竖直权的矩以及竖直方向的加权积分均保持不变，并满足 Riesz–Steiner 下积分不等式。Burton 的切片衰减估计表明，Steiner 对称函数在条带 $lr(\{ abs(x_1) > r \})$ 上的 $L^p$ 范数随 $r$ 衰减；取 $r = sqrt(abs(x_1))$ 得到平方根型推论。

#theorem[有限族 Steiner 对称化的同时收敛][设 $E$ 为非平凡有限维实内积空间，$s_1, dots, s_m$ 为有限体积的可测集。则存在半径 $r_1, dots, r_m$ 与一个严格递增的方向序列，使得沿该序列逐次作 Steiner 对称化时，各 $s_i$ 同时收敛到球 $B(0, r_i)$，其中 $mu(B(0, r_i)) = mu(s_i)$。]

#proof[关键步骤是有限族的 BV 紧性：若各族分量的周长一致有界，则可取一个严格递增的方向子列，使所有分量同时收敛且周长不增。对三个集合的情形直接作单调性论证，一般的有限族再由归纳得到。]

下面转向积分收敛。记 $T[f](t) = mu(lr(\{ abs(f) > t \}))$ 为可测函数 $f$ 的尾部函数。

#definition[一致可积与尾部集中][设 $(alpha, mu)$ 为测度空间，$lr((g_i)_(i in I))$ 为 Bochner 可积函数族。若对每个 $epsilon > 0$ 存在 $M > 0$，使
$ integral_(lr(\{ norm(g_i) > M \})) norm(g_i) dif mu < epsilon $
对一切 $i$ 成立，则称该族等度可积；若对每个 $epsilon > 0$ 存在测度有限的可测集 $K$，使 $integral_(K^c) norm(g_i) dif mu < epsilon$ 对一切 $i$ 成立，则称该族尾部集中。$L^1$ 范数一致有界、等度可积且尾部集中的函数族称为一致可积且尾部集中。]

#theorem[Bochner–Vitali 收敛定理][设 $E$ 为实赋范空间，$g_n$ 与 $g_0$ 均 Bochner 可积。则
$ integral norm(g_n - g_0) dif mu -> 0 $
当且仅当 $g_n$ 依测度收敛到 $g_0$，且族 $lr(\{ g_n \})$ 一致可积且尾部集中。]

#proof[必要性由依测度收敛与 $L^1$ 收敛的经典论证给出；充分性用尾部集中把积分限制到有限测度集，再由等度可积性控制大值部分，剩余部分依测度收敛。]

由此得到 Riesz–Scheffé 型判别：若 $g_n$ 依测度收敛且 $integral norm(g_n) dif mu -> integral norm(g_0) dif mu$，则 $L^1$ 收敛成立，且 $lr(\{ g_n \})$ 一致可积且尾部集中。$L^1$ 收敛蕴含 Bochner 积分收敛，连续复合保持依测度收敛；在有限测度空间上尾部集中自动成立。两类反例说明两个条件互不蕴含：$bb(R)$ 上平移的区间示性函数 $1_([n, n+1])$ 等度可积且 $L^1$ 有界却不尾部集中，而收缩的高峰 $(n+1) 1_((0, 1/(n+1)))$ 尾部集中却不满足等度可积。

de la Vallée–Poussin 判别法给出等度可积的 Orlicz 刻画。若函数族等度可积，则存在非负、单调、凸的超线性函数 $Phi$（$Phi(0) = 0$，$Phi(t)/t -> infinity$），使 $integral Phi(norm(g_i)) dif mu$ 一致有界；反之这样的控制推出等度可积性，在有限测度空间上它刻画一致可积性。对单个可积函数，$Phi$ 还可取成被指数函数控制。

#theorem[单调 Stieltjes 尾部比较][设 $T : (0, infinity) -> [0, infinity)$ 反单调、右连续且在无穷远处消失，$nu_T$ 为由它生成的 Stieltjes 测度，即 $nu_T((t, infinity)) = T(t)$。若对一切 $t > 0$ 有 $T[f](t) <= T(t)$，则对任何在 $(0, infinity)$ 上单调不减、$H(0) = 0$ 且 $lim_(t -> 0^+) H(t) = 0$ 的可测函数 $H$，有
$ integral_X H(abs(f)) dif mu <= integral_0^infinity H(t) dif nu_T(t) . $]

#proof[先把 $H$ 写成简单阶梯函数的单调极限，对每层用 Chebyshev–Markov 型尾部不等式 $G^+(t) T[f](t) <= integral G^+(abs(f)) dif mu$，再取极限。]

上述定理中的 $H$ 可取为广义 Young–Orlicz 函数 $A$，即在 $[0, infinity)$ 上连续、严格递增、$A(0) = 0$，且 $A(u)/u$ 在零与无穷远处分别趋于 $0$ 与无穷的函数。给定 $N$-函数 $Phi$ 与维数 $n$，Donaldson–Trudinger 的 Sobolev 共轭 $Phi_*$ 定义为
$ Phi_*^(-1)(s) = integral_0^s Phi^(-1)(tau) tau^(-(n+1)/n) dif tau $
的广义逆。当 $Phi$ 的指标满足 $0 < ell <= m < n$ 时，$Phi_*$ 仍是 $N$-函数，并满足 Simonenko 指标界、Fukagai–Narukawa 伸缩界与整体 $Delta_2$ 条件，其 $C^1$ 幂变换 $Phi_*(t)^((n-1)/n)$ 在全直线上连续可微；此外 $Phi(t)/Phi_*(t) -> 0$（$t -> infinity$），即共轭给出超线性控制。

最后，设 $T$ 为局部紧群形式的时间轴，右平移 $f^h(t) = f(t+h)$ 作用在局部 $L^p$ 空间上，给出 Bebutov 位移动力系统；Stepanov 半范数 $norm(f)_(S^p, t) = lr((integral_t^(t+1) norm(f(s))^p dif s)^(1/p))$ 定义了 Stepanov 有界函数空间。在有限区间上，时间反演 $f(t) |-> f(T-t)$ 是 $L^2$ 上自逆的线性等距：它保持范数与区间积分，一阶导数变号而二阶导数不变号。

== Köthe 函数空间、有界下振荡与分布同构

#definition[Köthe 函数空间][设 $(Omega, Sigma, mu)$ 为测度空间。实 Banach 格 $X$ 称为 $(Omega, mu)$ 上的 Köthe 函数空间，若它带有线性嵌入 $X arrow.r.hook L^0(mu)$，$f |-> [f]$，且 $abs([f]) <= abs([g])$ 蕴含 $norm(f) <= norm(g)$；若常值类 $1$ 属于 $X$，则称 $X$ 为 Banach 函数空间。若 $X$ 中单调、范数有界且几乎处处收敛于 $g in L^0(mu)$ 的序列必有 $g in X$，则称 $X$ 具有 Fatou 性质。]

绝对可和级数满足 Riesz–Fischer 定理：若 $sum_(k in bb(N)) norm(f_k) < infinity$，则 $sum_(k in bb(N)) [f_k]$ 几乎处处绝对收敛，且 $[sum_(k in bb(N)) f_k] = sum_(k in bb(N)) [f_k]$ 几乎处处成立；特别地，范数收敛蕴含某个子列几乎处处收敛。其证明只需对部分和应用 $L^0(mu)$ 中的三角不等式与单调收敛。对 $1 <= p <= infinity$，$L^p(mu)$ 是具有等距 Fatou 性质的 Köthe 函数空间；$mu$ 有限时它是 Banach 函数空间，而 $L^1(bb(R))$ 不是，因为 $1$ 不可积。

设 $X$、$Y$ 为 Köthe 函数空间。乘子空间 $cal(M)(X, Y)$ 由所有 $h in L^0(mu)$ 组成，使逐点乘积 $h [f]$ 对每个 $f in X$ 都是 $Y$ 中某元素的像。

#theorem[乘子的自动连续性][从实 Banach 格到赋范实心格的每个正线性算子自动有界；特别地，$h in cal(M)(X, Y)$ 给出的乘法算子 $M_h : X -> Y$ 连续。若 $X$ 为 Banach 函数空间，则 $cal(M)(X, Y)$ 在算子范数下完备，且 $h |-> M_h$ 是线性等距。]

取 $Y = L^1(mu)$ 得伴随空间 $X'$。此时有 Köthe–Hölder 不等式 $integral abs(h [f]) dif mu <= norm(h) norm(f)$，且 $norm(h)$ 等于 $abs(integral h [f] dif mu)$ 在单位球上的上确界。

#theorem[Lorentz–Luxemburg 定理][设 $mu$ 有限，$X$ 为具有等距 Fatou 性质的 Banach 函数空间。则 $f |-> [f]$ 给出 $X$ 到 $X''$ 的线性等距同构，且 $norm(f) = sup_(norm(h) <= 1) integral abs(h [f]) dif mu$。]

#proof[压缩性来自 Köthe–Hölder 不等式；反向估计由单位球上的对偶公式与等距 Fatou 性质得到，满性随之而来。]

$cal(M)(X, X)$ 恒等距同构于 $L^infinity(mu)$；有限测度下 $L^p$ 到 $L^q$ 的乘子空间是 $L^r$，其中 $q^(-1) = p^(-1) + r^(-1)$，而在无原子情形中 $p < q$ 时该空间为零。

设 $E$ 为赋范空间。Köthe–Bochner 空间 $Z(mu, E)$ 由范数轮廓 $omega |-> norm(Phi(omega))$ 落入 $Z$ 的等价类组成；$E$ 完备时它完备而无需 $Z$ 的 Fatou 性质，$Z = L^p$ 时它等距同构于 $L^p(mu; E)$。代数张量积 $E times Z$ 上的范数 $Delta_Z$ 在基本张量上满足 $norm(x) norm(g)$ 的乘积公式，介于内射与投射张量范数之间；其完备化在可测简单函数稠密时等距同构于 $Z(mu, E)$。当 $E$ 为 Banach 格时，$Z(mu, E)$ 按逐点几乎处处序成为实心 Banach 格。

若 $X$ 中与 $f$ 范数等可测的函数都与 $f$ 等范数，则称 $X$ 重排不变；$L^p$ 空间均如此。在无原子或原子等质量的有限测度空间上，对 $f in X$ 与 $h in X'$ 有
$ integral abs(h [f]) dif mu <= integral_0^infinity f^*(t) h^*(t) dif t <= norm(h) norm(f) $，
其中 $f^*$ 为递减重排。概率空间中这给出连续嵌入 $L^infinity(mu) arrow.r.hook X arrow.r.hook L^1(mu)$，且 $norm(1) integral abs([f]) dif mu <= norm(f)$。

以下设 $f : bb(R) -> bb(R)$。它在有界区间 $I$ 上的下平均振荡为 $frac(integral_I f dif x, abs(I)) - op("ess inf")_I f$；BLO 半范数是它在 $I_0$ 的所有有界子区间上的上确界，局部可积且半范数有限时记 $f in "BLO"(I_0)$。该半范数对正仿射变换协变、次可加，且为零当且仅当 $f$ 几乎处处为常数。

#lemma[F. Riesz 上升日引理][设 $I$ 为非退化有界区间，$g$ 在 $I$ 上可积，且 $frac(integral_I g dif x, abs(I)) <= a$。则存在可数个两两不交的开子区间 $J subset I$，使 $g$ 在每个 $J$ 上的平均值等于 $a$，且在 $I without union.big_J J$ 上几乎处处有 $g <= a$。]

#theorem[Coifman–Rochberg 比较定理][在有界区间 $I_0$ 上，BMO 半范数不超过 BLO 半范数的两倍，故 $"BLO"(I_0) subset "BMO"(I_0)$；并且 $f$ 与 $-f$ 同属 BLO 当且仅当 $f$ 本性有界。]

例如 $x |-> -log x$ 属于 $"BLO"((0, 1))$，半范数为 $1$ 而它本性无界；$log x$ 不属于 $"BLO"((0, 1))$，但其 BMO 半范数不超过 $2$。反复应用上升日引理可得单侧 John–Nirenberg 衰减：集合 $lr(\{ x in I_0 | t < f(x) - op("ess inf")_(I_0) f \})$ 的测度随 $t$ 指数衰减；若 $alpha norm(f)_("BLO") < log 2$，则 $exp(alpha f)$ 在 $I_0$ 上指数可积。

最后考虑 $L^p$ 子空间之间的分布结构。线性映射 $T : X -> L^p(mu')$ 称为保分布的，若每个 $x in X$ 与 $T x$ 同分布。

#theorem[Cramér–Wold 定理与延拓][有限测度空间上，保分布的线性映射保持任意有限元组的联合分布；同分布关系在 $L^p$ 极限下稳定，且保分布同构可同时延拓到由子空间生成的 $sigma$-代数所对应的 $L^p$ 与 $L^2$ 空间上。]

若 $L^2$ 上的正交投影在 $L^p$ 上有界，则称其像为正交补子空间；这类子空间在保分布同构下保持，并在共轭指数之间具有对偶性。条件期望子空间是 $1$-正交补的，概率空间上的零均值超平面是 $2$-正交补的。对取值于 $\{-1, 0, 1\}$ 的函数有 Rosenthal 三值对偶 $norm(f)_p norm(f)_q = norm(f)_2^2$。沿保分布嵌入压缩算子即得正交因子，其误差与精确形式对恒等算子之差及复合封闭。

== 整体绝对连续性与 $L^p$ 空间的对偶

设 $X$ 为赋范空间，$S subset.eq bb(R)$。

#definition[整体绝对连续][
称映射 $f : bb(R) -> X$ 在 $S$ 上整体绝对连续，若对每个 $epsilon > 0$ 存在 $delta > 0$，使得对任意有限族开区间 $(a_i, b_i)$，其端点均属于 $S$ 且两两不交，只要 $sum_i (b_i - a_i) < delta$，就有 $sum_i norm(f(b_i) - f(a_i)) < epsilon$。
]

该条件只需对非退化开区间检验，并等价于对可数族开区间的相应陈述。在紧区间上它与通常的区间绝对连续性一致。整体绝对连续性对定义域 $S$ 是反单调的，并蕴含 $f$ 在 $S$ 上一致连续与局部绝对连续；若 $I$ 为区间，则 $f$ 在 $I$ 上局部绝对连续当且仅当它在 $I$ 的每个紧子集上整体绝对连续。Lipschitz 映射总是局部绝对连续的，恒等映射在任意 $S$ 上整体绝对连续，而 $x mapsto x^2$ 在 $bb(R)$ 上局部绝对连续却不整体绝对连续。

#definition[有限测度可积与超水平有限][
设 $mu$ 为 $bb(R)$ 上的测度，$S subset.eq bb(R)$ 可测。称 $f$ 属于 $L^1_G(S, mu)$，若 $f$ 在 $S$ 上几乎处处强可测，且对每个满足 $K subset.eq S$ 与 $mu(K) < infinity$ 的可测集 $K$，$f$ 在 $K$ 上可积。称 $f$ 属于 $L^1_H(S, mu)$，若 $f$ 在 $S$ 上几乎处处强可测，且存在 $M > 0$ 使 $mu(lr(\{ x in S | M <= norm(f(x)) \})) < infinity$。
]

$L^1(S, mu)$ 中的函数以及任意常值函数都属于 $L^1_G(S, mu)$；当 $mu$ 局部有限时，$L^1_G(S, mu)$ 中的函数在 $S$ 上局部可积。对 Lebesgue 零测可测的 $S$ 有 $L^1_G(S) subset.eq L^1_H(S)$；对 Borel 集 $S$，$f in L^1_G(S)$ 当且仅当 $f = g + h$，其中 $g in L^1(S)$，$h in L^infinity(S)$。恒等映射在 $bb(R)$ 上局部可积，但既不属于 $L^1_G(bb(R))$，也不属于 $L^1_H(bb(R))$。

#theorem[区间上的特征刻画][
设 $I subset.eq bb(R)$ 为区间，$f : bb(R) -> bb(R)$。则 $f$ 在 $I$ 上整体绝对连续，当且仅当 $f$ 在 $I$ 上局部绝对连续且其导函数 $f'$ 属于 $L^1_G(I)$。
]

#proof[
局部绝对连续的函数在区间上几乎处处可微，而区间去掉其内部后至多剩两个点，因而是零测集。必要性由绝对连续性给出的积分估计推出 $f'$ 在每个有限测度子集上可积；充分性则把 $f$ 写成其导函数的积分，再用有限测度可积性控制有限族小区间上增量之和。
]

特别地，整体绝对连续函数的导数必属于 $L^1_H(I)$，故超水平有限性给出排除整体绝对连续性的判据。

下面转向 $L^p$ 空间。设 $(alpha, mu)$ 为测度空间，$E$ 为可赋予内积结构的赋范加法交换群，这包括 $bb(R)$、$bb(C)$ 以及实、复 Hilbert 空间。

#proposition[Clarkson 不等式][
设 $1 < p < infinity$，$q$ 为其共轭指数，$f, g in L^p(mu; E)$。若 $2 <= p$，则 $ norm(f+g)^p + norm(f-g)^p <= 2 (norm(f)^q + norm(g)^q)^(p-1) $；若 $1 < p <= 2$，则 $ norm(f+g)^q + norm(f-g)^q <= 2 (norm(f)^p + norm(g)^p)^(q-1) $。
]

两式各有等价的幂平均形式；$1 < p <= 2$ 时还有弱形式 $frac(1,2)(norm(f+g)^p + norm(f-g)^p) <= norm(f)^p + norm(g)^p$，以及 $1 < r <= min(p, q)$ 时的次临界 $(r, s)$ 型不等式。证明先在非负函数上建立指数不超过 $1$ 的反向 Minkowski 不等式，再逐点作用于范数。

设 $mu, nu$ 为 $alpha$ 上的 $sigma$-有限测度，$p, r in (0, infinity)$。则存在处处严格正的可测函数 $g$ 同时属于 $L^p(mu)$ 与 $L^r(nu)$。以 $n g$ 为尺度对 $f$ 作逐点径向截断：在 $norm(f(x)) <= n g(x)$ 处取 $f(x)$，否则把 $f(x)$ 缩放到范数 $n g(x)$。截断不增大点态范数，保持 $L^p(mu)$ 中的成员资格，并在 $L^p(mu)$ 中收敛到 $f$；若 $g in L^r(nu)$，截断也属于 $L^r(nu)$。

#proposition[联合稠密性][
若 $nu$ 关于 $mu$ 绝对连续，$1 <= p < infinity$ 且 $0 < r < infinity$，则 $L^p(mu; E) inter L^r(nu; E)$ 在 $L^p(mu; E)$ 中稠密。
]

赋予交集空间和范数后，只要 $E$ 完备且 $1 <= p, r$，它就是 Banach 空间，并连续线性地嵌入两个因子空间；向 $L^p(mu; E)$ 的嵌入总是单射，向 $L^r(nu; E)$ 的嵌入在 $mu$ 关于 $nu$ 绝对连续时才是单射。两个因子空间上相容的有界线性算子可借助闭图像定理限制为交集空间上的有界线性算子。取 $mu$ 为 Lebesgue 测度加上点 $0$ 的 Dirac 测度即见后一单射条件不可去除。

#theorem[$L^p$ 的对偶][
设 $mu$ 为 $sigma$-有限测度，$p, q$ 为共轭指数且 $1 <= q < infinity$。则积分配对给出线性等距同构 $L^p(mu) tilde.eq (L^q(mu))^*$。若 $E$ 为可分赋范空间且 $1 <= p < infinity$，则弱 $*$ Bochner 空间 $L^q_(w*)(mu; E^*)$ 线性等距同构于 $L^p(mu; E)$ 的连续对偶。
]

#proof[
标量情形先在有限测度上建立表示，再用 $sigma$-有限分解与 Hölder 不等式得到满射性。Bochner 情形利用每个可分子模都落在某个可分闭子模所对应的 $L^p$ 空间的等距像中，再由可数稠密序列控制逐点算子范数，从而构造弱 $*$ 可测的对偶值函数。
]

弱 $*$ 可测性是指对每个 $x in E$，映射 $omega mapsto f(omega)(x)$ 几乎处处强可测；在可分的 $E$ 上，这蕴含逐点算子范数的几乎处处强可测性。$q = infinity$ 时上述同构不成立：在 $bb(R)$ 上 $L^infinity inter L^1$ 在 $L^infinity$ 中不稠密。

最后以 $L^1(mu)$ 为预对偶，在 $L^infinity(mu)$ 中定义弱 $*$ 收敛：$F_i$ 弱 $*$ 收敛到 $G$，当且仅当对每个 $h in L^1(mu)$ 有 $integral F_i h dif mu -> integral G h dif mu$。弱 $*$ 极限唯一，且该收敛对加法、数乘与滤子复合封闭；范数收敛蕴含弱 $*$ 收敛，而范数是弱 $*$ 下半连续的。若族最终范数有界，只需对 $L^1(mu)$ 的一个稠密子集检验配对收敛。

#theorem[弱 $*$ 序列紧性][
设 $mu$ 为 $sigma$-有限测度且 $L^1(mu)$ 可分。则 $L^infinity(mu)$ 中每个范数有界序列都有弱 $*$ 收敛的子列，其极限满足同一范数界。
]

#proof[
对 $L^1(mu)$ 的可数稠密族逐次抽取子列并取对角列，再由稠密判别法与范数的弱 $*$ 下半连续性得到结论。
]

在 $bb(R)$ 上，滑动示性函数 $u_n = bb(1)_([n, n+1])$ 的范数恒为 $1$，弱 $*$ 收敛到 $0$，却不依范数收敛；$v_n = bb(1)_([0, 1]) + bb(1)_([n, n+1])$ 则弱 $*$ 收敛到非零的 $bb(1)_([0, 1])$。

== 几何测度论的基本工具

设 $X$ 为度量空间。对 $s >= 0$，$s$ 维 Hausdorff 测度 $cal(H)^s$ 由直径覆盖定义；若只允许用可数族开球覆盖并取半径 $s$ 次幂之和的下确界，则得到开球 Hausdorff 含量 $cal(H)^s_(infinity, "ball")$。两种含量至多相差因子 $2^s$，因而它们与 $cal(H)^s$ 的零集完全相同。$s>0$ 时单点的含量为零，$s=0$ 时非空集合的含量至少为 $1$，而 $K$-Lipschitz 映射使含量至多放大 $K^s$ 倍。

设 $(X, cal(B), mu)$ 为测度空间。对任意函数 $g : X -> [0, infinity]$，定义其上 Lebesgue 积分为
$ integral^* g dif mu = inf lr(\{ integral^- h dif mu | h "可测且" g <= h "几乎处处" \}) . $
它对函数与测度均单调，对非负常数齐次，在可测函数上与下 Lebesgue 积分相等；常值函数 $c$ 的上积分为 $c mu(X)$，且上积分为零当且仅当 $g$ 几乎处处为零。

#theorem[Eilenberg–Harrold 余面积不等式][设 $X$ 为 Borel 度量空间，$F subset X$，$f : X -> bb(R)$ 在 $F$ 上为 $K$-Lipschitz。则对任意 $alpha in bb(R)$，
$ integral^* cal(H)^alpha (F inter f^(-1)(lr(\{y\}))) dif y <= K cal(H)^(alpha+1)(F). $
当 $f$ 为 $1$-Lipschitz 时常数可取为 $1$。]

#proof[将 $F$ 分成可数个直径充分小的部分，在每一部分上把纤维的 $alpha$ 维覆盖与 $F$ 的 $alpha+1$ 维覆盖对应起来，再利用上积分的可数次可加性。]

因此，若在某个正测度集上几乎每个纤维的 Hausdorff 维数都至少为 $r>0$，则 $"dim"_H F >= r+1$。同一论证的乘积形式给出柱体下界：对任意 $E subset X$ 与 Lebesgue 零测集 $T subset bb(R)$，
$ cal(L)^1(T) cal(H)^s(E) / 2 <= cal(H)^(s+1)(E times T), $
其中乘积取 $ell^2$ 乘积度量。

在单位立方体 $[0,1)^n$ 中，第 $k$ 层的半开二进立方体两两不交或相互嵌套。给第 $k$ 层的方块赋权 $2^(-k alpha)$，对覆盖取权重和的下确界即得 $alpha$ 维二进网含量；它沿递增集合列连续，且正的 $alpha$ 维 Hausdorff 测度蕴含正的网含量。各向异性版本把立方体换成时间步长 $2^(-a_k)$、空间步长 $2^(-b_k)$ 的方块，其中 $a_k, b_k$ 单调，相应的嵌套二分法、含量连续性与加权 Frostman 定理同样成立。

#theorem[Frostman 引理][设 $E subset bb(R)^n$ 为 Borel 可测集或解析集，$alpha >= 0$ 且 $cal(H)^alpha(E) > 0$。则存在有限非零 Borel 测度 $mu$ 与常数 $C < infinity$，使得 $mu(E^c) = 0$ 且对一切 $x in bb(R)^n$、$r>0$ 有 $mu(overline(B)(x,r)) <= C r^alpha$。]

#proof[紧集情形由二进网的极大不交子族构造测度；解析集先抽取正测度的紧子集；Borel 集则用网含量的连续性由紧子集逼近。]

#proposition[曲线的弧长公式][设 $V$ 为有限维实内积空间，$gamma : bb(R) -> V$ 在 $[a,b]$ 上 Lipschitz 且在 $(a,b)$ 上单射。则
$ cal(H)^1(gamma([a,b])) = integral_a^b norm(gamma'(t)) dif t. $
若 $gamma$ 为 $C^1$ 且在有界开区间上单射，则同一等式对 $gamma((a,b))$ 成立，并且不需要 Lipschitz 假设。]

#proof[一维面积公式把导数范数的积分与像的测度联系起来，Banach 指示函数定理则把全变差与像的一维 Hausdorff 测度等同；开区间情形取紧子区间的并。]

例如圆弧 $theta mapsto c + R e^(i theta)$（$theta in (0, 2 pi)$）的长度为 $2 pi abs(R)$，而抛物线弧 $t mapsto t + i t^2$ 的长度为 $integral_0^1 sqrt(1 + 4 t^2) dif t$。

若存在 Borel 测度 $mu$ 与常数 $c_1, c_2 > 0$，使得对一切 $x in E$ 与 $0 < r < R_0$ 有
$ c_1 r^s <= mu(E inter overline(B)(x,r)) <= c_2 r^s, $
则称 $E$ 为 Ahlfors–David $s$-正则集。

#theorem[维数重合][设 $E$ 为非空有界、有限质量的 Ahlfors–David $s$-正则集。则
$ "dim"_H E = "dim"_P E = overline("dim")_B E = "dim"_A E = s, $
紧集情形还与下维数 $"dim"_L E$ 重合。]

#proof[正则性给出闭球的倍增性质与填充数界，由此得到 Assouad 维数的上界；两个方向的 Hausdorff 测度比较由覆盖论证给出，其余维数夹在 Hausdorff 维数与 Assouad 维数之间。]

在 $bb(R)^d$ 的闭集 $K$ 上，Schmidt 的 $(alpha, gamma)$-博弈由双方交替收缩闭球构成：合法对局在 $alpha gamma < 1$ 时确定唯一的极限点，且 $K$ 闭时该极限点落在 $K$ 中。若对每个 $gamma in (0,1)$ Alice 都有策略迫使极限点落入 $E$，则称 $E$ 在 $K$ 上 $alpha$-获胜。

#theorem[获胜集与维数][设 $K subset bb(R)^d$ 闭，$alpha in (0,1)$，$E$ 在 $K$ 上 $alpha$-获胜。则 $"dim"_L K <= "dim"_H (E inter K)$；若 $K$ 内部非空，则 $"dim"_H (E inter K) = d$。$alpha$-获胜集对可数交封闭，而当 $alpha > 1/2$ 时 $bb(R)^d$ 的真子集都不是 $alpha$-获胜的。]

#proof[对每个 $gamma$ 构造嵌套的闭球树，由质量分布定理得到维数下界；下维数的界则用可数覆盖的变分刻画。]

嵌套闭区间组成的 Cantor 树，若第 $k$ 层分支数 $m_k >= 2$、兄弟区间的间隙为单调递减的 $epsilon_k > 0$，则
$ liminf_(k -> infinity) frac(log product_(j<k) m_j, -log(m_k epsilon_k)) <= "dim"_H S. $
取 $m_k = 2$、$epsilon_k = 3^(-(k+1))$ 即得三分 Cantor 集的下界 $log 2 / log 3$。平面四角 Cantor 集 $C = C_(1/4) times C_(1/4)$ 的斜投影 $pi_tau (u,v) = tau u + v$ 满足 $"dim"_H pi_tau(C) >= 1/2$，且 $pi_(1/2)(C) = [0, 3/2]$；当 $p, q$ 的末位非零四进制数字均为奇数时，$pi_(p/q)(C)$ 的 Lebesgue 测度为零且维数严格小于 $1$。对有限维实内积空间中的 Borel 可数 $1$-可求长集，Federer 投影不等式用坐标投影的纤维重数积分控制其 $1$ 维 Hausdorff 测度。

Alberti 表示把限制测度分解为曲线片段上的概率测度与参数 Lebesgue 测度的推前。Bate 的分解定理给出二分：紧度量空间上的有限测度要么在某个正测度子集上具有有界双 Lipschitz 曲线的 Alberti 表示，要么存在闭的曲线锥使测度沿该方向被压扁；在欧氏空间中，$n$ 个线性无关方向上的 Alberti 表示迫使集合含有正测度的双 Lipschitz 片。

集合 $E subset bb(R)$ 的 Fourier 维数是使某个支撑在 $E$ 上的概率测度的 Fourier 变换以 $(1 + abs(xi))^(-beta/2)$ 衰减的 $beta in [0,1]$ 的上确界。它不超过 Hausdorff 维数；欧氏版本取值于 $[0,d]$，单点与仿射超平面的 Fourier 维数为零，而紧区间上连续函数图像的 Fourier 维数至多 $1$。

== 几何测度：规范 Hausdorff 测度、填充测度与赢集

设 $X$ 为 Borel 度量空间，$mu$ 为其上的测度。

#definition[规范函数与规范 Hausdorff 测度][
设 $f : bb(R) -> bb(R)$ 在 $(0, infinity)$ 上单调、连续、严格为正，且 $lim_(r -> 0^+) f(r) = 0$，则称 $f$ 为规范函数；幂函数 $r |-> r^s$（$s > 0$）与 $r |-> exp(-1 slash r)$ 都是规范函数。若存在 $c > 1$ 与 $r_0 > 0$，使 $f(2 r) <= c f(r)$ 对一切 $0 < r <= r_0$ 成立，则称 $f$ 为倍增的。令 $w_f$ 在 $0$ 与 $infinity$ 处取 $0$ 与 $infinity$、在有限正数 $d$ 处取 $f(d)$，以 $w_f("diam" U)$ 为权的 Carathéodory 度量覆盖测度记作 $cal(H)^f$，称为规范 Hausdorff 测度。幂规范是倍增的，而 $r |-> exp(-1 slash r)$ 不是。
]

#theorem[规范测度的比较][
设 $f, g$ 为规范函数。若对充分小的 $r > 0$ 有 $f(r) <= c g(r)$，则 $cal(H)^f <= c cal(H)^g$；若 $f(r) slash g(r) -> 0$，则每个 $cal(H)^g$-有限集都是 $cal(H)^f$-零集；若 $f(r) slash g(r) -> L$，其中 $0 < L < infinity$，则 $cal(H)^f = L cal(H)^g$。若 $r |-> f(r) slash g(r)$ 单调，则极限 $L$ 存在，$cal(H)^g$-零集仍为 $cal(H)^f$-零集，$cal(H)^g$-满测集仍为 $cal(H)^f$-满测集。
]
#proof[覆盖权之比逐项控制两种测度；单调比值情形下极限存在由单调性给出，零集与满测集的转移则由前两条取极限得到。]

测度在一点处的局部增长由点态维数刻画。对 $X$ 上的测度 $mu$ 与点 $x$，令
$ underline(d)_mu(x) = liminf_(r -> 0^+) frac(log mu(B(x, r)), log r) , quad overline(d)_mu(x) = limsup_(r -> 0^+) frac(log mu(B(x, r)), log r) , $
其中零测度球取 $infinity$、无穷测度球取 $0$。它对测度的次序反向、对正有限数乘不变，把开球换成闭球不改变其值，并在双 Lipschitz 映射下不变。

#theorem[质量分布原理][
设 $E subset X$ 且 $mu(E) > 0$。若对每个 $x in E$ 都有 $s <= underline(d)_mu(x)$，则 $s <= "dim"_H E$；特别地，若每个 $x in E$ 处最终有 $mu(B(x, r)) <= C r^s$，则 $cal(H)^s(E) > 0$。对规范 Hausdorff 测度，若 $mu$ 在 $E$ 上无原子，且对充分小的集合 $U$ 有 $mu(E inter U) <= c w_f("diam" U)$，则 $mu(E) <= c cal(H)^f(E)$；闭球形式给出同样的结论。
]
#proof[在 $E$ 的一个可测子集上点态估计变为一致，再用球的 Vitali 型覆盖把质量分摊到直径幂上。]

填充测度沿相反方向构造：令 $P^s_delta(E)$ 为一切有限个两两不交、球心在 $E$ 中、半径不超过 $delta$ 的闭球族上 $sum_i (2 r_i)^s$ 的上确界，并令 $P^s_0(E) = inf_(delta > 0) P^s_delta(E)$。它对闭包不变且次可加，却不满足可数可加性：$bb(Q) inter [0, 1]$ 的每个单点预测度为零，而 $P^1_0(bb(Q) inter [0, 1]) >= 1$。按可数覆盖正规化即得 Tricot–Sullivan 填充外测度 $cal(P)^s$，它是度量外测度；相应的填充维数 $"dim"_P$ 对可数并取上确界，在 Lipschitz 映射下不增，并满足
$ "dim"_H E <= "dim"_P E <= overline("dim")_B E . $
Olsen 的多重分形测度以 $mu(overline(B)(x, r))^q (2 r)^t$ 为权，在 $q = 0$ 时退化为经典维数。

#theorem[Hausdorff 测度的上集密度定理][
设 $X$ 为 Borel 度量空间，$t >= 0$，$E subset X$ 且 $cal(H)^t(E) < infinity$。对 $cal(H)^t|_E$-几乎处处的 $x in E$，由包含 $x$ 的子集 $U subset E$ 给出的上 $t$-维集密度不超过 $1$。在 $bb(R)$ 上把 $U$ 限制为闭区间时，同一上界成立，并且 $cal(H)^t|_E$ 的上闭区间密度几乎处处等于 $1$。
]
#proof[若某点处密度超过 $1$，则可用一列直径趋于零的小集盖住 $E$ 的正测度部分，并使直径的 $t$ 次幂之和任意小，与有限性矛盾。]

#theorem[Kirchheim 的球测度公式与度量 Rademacher 定理][
设 $E$ 为 $n$ 维实赋范空间，$s subset E$ 有界，则 $s$ 的 Haar 外测度不超过半径为 $"diam" s / 2$ 的闭球的 Haar 外测度；特别地，半径 $r$ 的闭球的 Hausdorff 测度为 $(2 r)^n$。设 $f : E -> X$ 为 Lipschitz 映射，$X$ 为伪度量空间，则 $f$ 几乎处处度量可微：存在半范数 $N$ 使
$ abs("dist"(f(y), f(z)) - N(y - z)) = o(norm(y - x) + norm(z - x)) , $
且这样的 $N$ 唯一；$f$ 的像中度量导数退化的部分是零测集。
]
#proof[等径不等式由凸性论证给出；度量可微性由方向导数的紧性得到，退化轨迹的零测性则由覆盖论证推出。]

赢集给出典型的满维集合。Schmidt 的 $(alpha, beta)$-对策在完备度量空间上进行：双方交替取闭球，每次所取的球包含于前一个球，半径按比例 $alpha$ 与 $beta$ 缩小；若 $alpha beta < 1$，合法对局确定唯一的极限点。若 Alice 有策略使极限点总落在 $S$ 中，称 $S$ 为 $(alpha, beta)$-赢集；$alpha$-赢集稠密且对可数交封闭。McMullen 的绝对对策与超平面绝对对策给出更强的赢集，并可转移到 Schmidt 赢集；在完备 Ahlfors $s$-正则空间中，Schmidt 赢集满维。

$O(n)$ 的归一化 Haar 概率测度推前到 $k$-维正交投影的 Grassmann 流形上，得到唯一的 $O(n)$-不变概率测度，它也是标准高斯矩阵列空间投影的推前测度；$U(n + 1)$ 的 Haar 测度推前则给出复射影空间上的 Fubini–Study 测度。Grassmann 测度下的 Beta 分布、小球反集中与负矩估计给出投影定理。

#theorem[Marstrand 投影定理][
设 $A subset bb(R)^n$ 为解析集。若 $"dim"_H A <= m <= n$，则对几乎每个 $m$-维正交投影 $P$ 有 $"dim"_H (P(A)) = "dim"_H A$；若 $m < "dim"_H A$，则几乎每个投影的像具有正的 $m$ 维 Hausdorff 测度。
]

#theorem[Beresnevich–Velani 质量转移原理][
设 $g$ 为倍增规范函数，$mu$ 在局部紧集 $K subset X$ 上关于 $g$ 规范 Ahlfors 正则，$f$ 为规范函数且 $r |-> f(r) slash g(r)$ 单调趋于 $infinity$。若对每个 $z in K$ 与 $rho > 0$，$mu$-几乎处处的 $x in B(z, rho) inter K$ 都属于 $limsup_i B(x_i, g^(-1)(f(r_i)))$，则
$ cal(H)^f(K inter limsup_i B(x_i, r_i)) = cal(H)^f(K) , $
其中 $g^(-1)(y) = sup lr(\{ t > 0 | g(t) <= y \})$ 是 $g$ 的广义逆。
]
#proof[在变换后的球上作加权 Cantor 树分枝，用有限层质量估计得到 $cal(H)^f$ 的下界，再以 Vitali 填充传回原来的球。]

另一类正则性是局部均匀性：称 $mu$ 局部 $k$-均匀，若对其支撑中每个 $x$ 与 $0 < r <= 1$ 都有 $mu(B(x, r)) = omega_k r^k$，$omega_k$ 为 $k$ 维单位球体积。Kowalski–Preiss 猜想断言，$bb(R)^(n + 1)$ 中局部 $n$-均匀测度的支撑在每个连通分支上局部落在某个次数不超过 $2$ 的非零多项式的零点集内，仿射超平面满足该结论。Bate 定理指出：若 $S subset X$ 纯 $n$-不可求长、$cal(H)^n(S) < infinity$ 且其上几乎处处下球密度为正，则把 $S$ 映成 $cal(H)^n$-零集的 $1$-Lipschitz 映射 $X -> bb(R)^m$ 构成残差且稠密的集合。Gołąb 定理说明，一维 Hausdorff 测度在紧连续统的 Hausdorff 度量极限下下半连续。

== 投影、容量与限制投影

设 $E$ 为有限维实内积空间。秩 $k$ 的投影 Grassmann 流形 $op("Gr")_k(E)$ 由 $E$ 上自伴、幂等且迹为 $k$ 的连续线性自同态组成，它与 $E$ 的 $k$ 维线性子空间一一对应，是算子空间中的闭有界集，并且非空当且仅当 $k <= op("dim") E$；取正交补则把它送到余维数为 $k$ 的投影 Grassmann 流形。对自同态 $A$ 记平方 Hilbert–Schmidt 范数 $norm(A)_"HS"^2 = op("tr")(A^* A)$，它在任一标准正交基 $b_i$ 下等于 $sum_i norm(A b_i)^2$，并满足 $norm(A v)^2 <= norm(A)_"HS"^2 norm(v)^2$ 与 $norm(A)^2 <= norm(A)_"HS"^2$。

#theorem[倾斜–迹恒等式][设 $P, P_0 in op("Gr")_k(E)$，$P_0^perp$ 为 $P_0$ 的余投影，则
$ norm(P - P_0)_"HS"^2 = 2 (k - op("tr")(P P_0)) = 2 op("tr")(P P_0^perp) $，
且 $norm(P P_0^perp)_"HS"^2 = frac(1, 2) norm(P - P_0)_"HS"^2$。]

以 $op("Gr")_k(E)$ 为纤维便得到 Allard 的变分理论。

#definition[k-变分][设 $Omega subset E$ 为开集。$E times "End"(E)$ 上的测度 $V$ 称为 $Omega$ 上的 $k$-变分，若它支在 $Omega times op("Gr")_k(E)$ 上，并对任意紧集 $K subset Omega$ 有 $V(K times op("Gr")_k(E)) < infinity$。其空间权测度 $norm(V)$ 是向 $E$ 的投影，密度为 $Theta^k(norm(V), x) = op("liminf")_(r -> 0^+) norm(V)(B(x, r)) / (omega_k r^k)$，其中 $omega_k$ 为 $k$ 维单位球的体积。]

对 $X in C_c^1(Omega; E)$，一阶变分为 $delta V(X) = integral op("tr")(P D X(x)) dif V(x, P)$；若它对所有这样的 $X$ 恒为零，则称 $V$ 平稳。若 $V$ 是可数 $k$-可求长集上带可测重数的 Hausdorff 测度经 $x mapsto (x, Q(x))$ 的推前，则称 $V$ 可求长，重数几乎处处为整数时称为整变分。$k$ 维平面给出的平坦变分是平稳整变分，而集中在一点的变分既不可求长也不平稳。

#theorem[Allard 的 Caccioppoli 倾斜–高度不等式][设 $V$ 是 $Omega$ 上的平稳 $k$-变分，$P_0 in op("Gr")_k(E)$，且闭球 $overline(B(x_0, r))$ 含于 $Omega$。记
$ E_"tilt" = r^(-k) integral_(B(x_0, r) times op("Gr")_k(E)) norm(P - P_0)_"HS"^2 dif V $，
$ E_"height" = r^(-(k+2)) integral_(B(x_0, r) times op("Gr")_k(E)) norm(P_0^perp (x - x_0))^2 dif V $。
则存在只依赖于 $k$ 的常数 $C$，使半径 $r/2$ 处的倾斜超出量不超过 $C$ 倍的半径 $r$ 处的高度超出量；带截断的加权形式为 $integral eta^2 norm(P - P_0)_"HS"^2 dif V <= 8 integral norm(D eta)^2 norm(P_0^perp (x - x_0))^2 dif V$。]

称 $U subset X$ 纯 $k$-不可求长，若它与每个可数 $k$-可求长集的交都是 $cal(H)^k$-零测集；这等价于与每个从 $bb(R)^k$ 的子集出发的 Lipschitz 映射的像相交为零测。零测集、子集、可数并以及 $cal(H)^k$-几乎处处相等的集合都保持这一性质，双 Lipschitz 嵌入保持并反射它；$k = 0$ 时只有空集是纯不可求长的，而在 $n$ 维内积空间中纯 $n$-不可求长恰为体积零集。对偶地，若 Borel 测度 $mu$ 绝对连续于 $cal(H)^k$ 且支在某个可数 $k$-可求长集上，则称它可数 $k$-可求长；这一性质对数乘、限制与可数和封闭。

#theorem[Federer 分解][设 $X$ 为完备的扩张度量 Borel 空间，$cal(H)^k(E) < infinity$。则 $E$ 可写成不交并 $E = R union U$，其中 $R$ 可数 $k$-可求长而 $U$ 纯 $k$-不可求长；若 $E = R_1 union U_1 = R_2 union U_2$ 是两个这样的分解，则 $R_1$ 与 $R_2$ 的对称差是 $cal(H)^k$-零测集。]

Riesz 核 $K_beta(x, y) = d(x, y)^(-beta)$ 的能量 $I_beta(mu)$ 是关于 $mu$ 的二重积分；$E$ 上概率测度能量的下确界的倒数称为 $beta$-容量。$gamma$-Frostman 测度在 $0 <= beta < gamma$ 时具有一致有界的 $beta$-势与有限的 $beta$-能量，而有限 $s$-能量的非零测度给出 $s <= op("dim")_H$。当 $0 < s < op("dim") E$ 时，Plancherel 公式把能量写成 $I_s(mu) = c_(d, s) integral norm(hat(mu)(xi))^2 norm(xi)^(s - d) dif xi$，于是特征函数的幂律衰减 $norm(hat(mu)(xi)) <= C norm(xi)^(-beta/2)$ 给出维数下界 $min(d, beta)$。

#theorem[Frostman 定理][设 $E subset bb(R)^n$ 为解析集。则 $op("dim")_H E$ 等于所有使 $E$ 上存在有限 $s$-能量的非零有限 Borel 测度的 $s >= 0$ 的上确界，也等于使 Riesz $beta$-容量为正的 $beta >= 0$ 的上确界。]

自相似结构由指标集上的转移 $sigma$ 与子集族 $B$ 给出：若每个 $theta in S$ 是某条容许序列的嵌套交 $inter.big_k B(alpha_k)$ 的唯一点且直径趋于零，则称 $(sigma, B)$ 为 $S$ 的自相似覆盖，严格嵌套结构自动给出其嵌套极限集的自相似覆盖。带权形式在可数指标集上以 $sum_(beta in sigma(alpha)) r(beta)^s <= r(alpha)^s$ 一类条件给出 $op("dim")_H S <= s$，而严格嵌套结构配合最终进入的指标集给出正 Hausdorff 测度与反向不等式；$b$-进区间是典型例子，由此重新得到 $op("dim")_H [0, 1] = 1$。在有限离散字母表 $A$ 的序列空间上，加权首差距离 $d_r(x, y) = product_(i < n) r(x_i)$（$n$ 为首个不同位）是超度量并诱导乘积拓扑，词柱集恰为闭球；相应的 Frostman 型引理给出两个字母、均匀权 $1/2$ 时全空间的 Hausdorff 维数为 $1$。

#theorem[限制投影定理][设 $gamma(theta) = frac(1, sqrt(2)) (cos theta, sin theta, 1) in bb(R)^3$。对任意 Borel 集 $K subset bb(R)^3$，对 Lebesgue 几乎处处的 $theta$ 有
$ op("dim")_H pi_(gamma(theta))(K) = min (op("dim")_H K, 1) $。]

对任意方向 $v$，恒有 $op("dim")_H pi_v(s) <= min (op("dim")_H s, 1)$。上述定理的证明把 $bb(R)^3$ 中的板状 Schwartz 波包作二进 Littlewood–Paley 频率分解，经圆锥到抛物锥的线性变换得到频率不相交的波包族，再用 Frostman 二进覆盖与 Borel–Cantelli 引理把坏角集化为可数个覆盖集，其 Lebesgue 测度界由 $ell^2(L^6)$ 型解耦估计给出。$x$ 轴线段与平面大圆的例子说明“几乎处处”与非平面假设都不可减弱。

其余几何测度论工具在同样的框架下给出：有限测度的有界 Lipschitz 距离在紧空间上与弱收敛等价，并给出推前比较与 Dirac 测度之间的精确公式；开球 Ahlfors 正则性与闭球正则性等价，并给出不交球打包与 Vitali 覆盖的重数界；子空间球的体积为 $omega_k R^k$，其上 $ell^1$-范数的平均值控制中心的 $ell^2$-范数；Stiefel 流形上的均匀测度使各列具有亚高斯集中；矩形到矩形的质量转移原理与加权 Jarník–Besicovitch 指数给出矩形极限集的维数下界；Ważewski 的连续统参数化定理则把有限长度的预连通集与一维 Hausdorff 测度联系起来。

== 中心 Cantor 集、中心 Hausdorff 测度与函数图形的维数

设 $0 <= alpha < 1$，在 $bb(R)$ 上反复作用两个相似映射 $phi_0 (x) = frac(1-alpha, 2) x$ 与 $phi_1 (x) = frac(1+alpha, 2) + frac(1-alpha, 2) x$，并记 $C_0 (alpha) = [0, 1]$。

#definition[中心 Cantor 集][
第 $n$ 层预 Cantor 集由 $C_n (alpha) = phi_0 (C_(n-1)(alpha)) union phi_1 (C_(n-1)(alpha))$ 给出，中心 Cantor 集定义为 $C_alpha = inter.big_(n >= 0) C_n (alpha)$。
]

序列 $C_n (alpha)$ 递减，每个 $C_n (alpha)$ 恰为 $2^n$ 个长为 $((1-alpha)/2)^n$ 的闭区间之并，而 $[0, 1] without C_alpha$ 恰是各层挖去的开间隙之并。因此 $C_alpha$ 紧且自相似，$alpha = 1/3$ 时它就是经典的三进 Cantor 集。在任一分支区间上，$C_alpha$ 的最小元与最大元是分支端点，任意两个有界间隙彼此分离。所用的一般工具是：紧集乘积的可数递降交在连续映射下的像等于各层像之交。

中心 Hausdorff 测度要求覆盖球的球心落在被覆盖的集合中，球形 Hausdorff 测度则只限制球的直径。

#definition[中心与球形 Hausdorff 测度][
设 $X$ 为伪度量空间。对 $S subset X$ 与 $delta > 0$，令 $C_delta^s (S)$ 为一切满足 $S subset union.big_n overline(B)(x_n, r_n)$、$0 < r_n$、$2 r_n <= delta$ 的可数覆盖上 $sum_n (2 r_n)^s$ 的下确界，其中中心覆盖要求 $x_n in S$，球形覆盖不作此要求。令 $C_0^s (S) = sup_(delta > 0) C_delta^s (S)$，并令 $C^s (A) = sup_(E subset A) C_0^s (E)$；球形外测度 $cal(H)_"sph"^s$ 由相应的 $delta$-尺度预测度对 $delta$ 取上确界得到。
]

#theorem[中心测度、球形测度与经典测度的比较][
对 $s >= 0$，$C_0^s$ 可数次可加且对闭包单调，$C^s$ 与 $cal(H)_"sph"^s$ 在度量空间上都是度量外测度，并限制为 Borel 测度。它们与经典 Hausdorff 测度满足
$ cal(H)^s (S) <= C_0^s (S) <= 2^s cal(H)^s (S), quad cal(H)^s (S) <= cal(H)_"sph"^s (S) <= 2^s cal(H)^s (S). $
$K$-Lipschitz 映射给出 $K^s$ 倍的估计，而比为 $r > 0$ 的双射相似给出精确等式 $C^s (h(S)) = r^s C^s (S)$。零维球形测度是计数测度，且 $C_0^1 ([0, 1]) = cal(H)_"sph"^1 ([0, 1]) = 1$。
]

若在 $A$ 的每点处有任意小的闭球满足 $c (2 r)^s <= mu(overline(B)(x, r))$，则 $mu(A)$ 由 $c$ 与 $C^s (A)$ 控制，这是中心 Vitali 上密度定理的内容。

#theorem[Newhouse 厚度与和集][
设 $K subset bb(R)$ 紧，$tau >= 0$。若对 $K$ 的每个有界间隙 $(u, v)$，其左右两侧的桥长都至少为 $tau (v-u)$，则称 $K$ 的 Newhouse 厚度至少为 $tau$。若非空紧集 $F_0, dots, F_(k-1)$ 的厚度为正且其间隙尺度逐层分离，则 $F_0 + dots + F_(k-1)$ 是闭区间。特别地，若两个紧集的厚度之积不小于 $1$，且互不落在对方的无界间隙中，则其和集含有区间。
]

当 $0 < alpha < 1$ 时，$C_alpha$ 的厚度至少为 $frac(1-alpha, 2 alpha)$；经典三进 Cantor 集的厚度至少为 $1$ 但达不到 $2$，两点集则没有正厚度。在分支限制上，厚度沿严格单调的双 Lipschitz 映射保持。

设 $(f_i)_(i in iota)$ 是 $bb(R)^n$ 上有限个压缩相似映射，压缩比 $r_i in (0, 1)$，$|iota| >= 2$，相似维数 $s$ 由 $sum_i r_i^s = 1$ 确定。在符号空间 $iota^bb(N)$ 上取概率为 $r_i^s$ 的 Bernoulli 乘积测度，经编码映射推前得到支撑在吸引子 $E$ 上的自然自相似概率测度 $mu^*$。它满足 $mu^* = sum_i r_i^s (f_i)_* mu^*$，并且是满足这一等式的概率测度中唯一的一个。

#theorem[自相似测度的密度公式][
记闭球密度为 $theta_mu^s (x, d) = mu(overline(B)(x, d)) / (2 d)^s$。在开集条件下，$cal(H)^s (E)$ 严格为正且有限，$mu^*$ 与限制在 $E$ 上且具有相似伸缩性的测度成比例，并且
$ C^s (E) = lr(( sup_(x in E, d > 0) theta_(mu^*)^s (x, d) ))^(-1). $
对球形测度有 $cal(H)_"sph"^s (E) <= theta_(mu^*)^s (x, d)^(-1)$，并有相应的密度刻画。
]

更精细的尺度由规范函数给出。对规范函数 $f$，令 $cal(H)^f_delta (E)$ 为直径不超过 $delta$ 的可数覆盖上 $sum_n w_f (op("diam")(t_n))$ 的下确界，并令 $cal(H)^f (E) = sup_(delta > 0) cal(H)^f_delta (E)$。取对数规范函数 $h_s (r) = (log(1/r))^(-s)$（$0 < r < e^(-1)$），则 $h_s (lambda r) / h_s (r) -> 1$，故 $cal(H)^(h_s)$ 在相似变换下不变。定义对数 Hausdorff 维数为
$ "dim"_("log") (E) = inf lr(\{ s > 0 | cal(H)^(h_s) (E) = 0 \}). $
若 $0 < cal(H)^(h_s) (E) < infinity$，则 $"dim"_("log") (E) = s$；可数集的对数维数为 $0$，而具有正 $alpha$ 维 Hausdorff 测度的集合对数维数为 $infinity$。

最后考虑函数图形，记 $f$ 在 $s$ 上的图形为 $Gamma_f (s)$。投影给出 $"dim"_H (s) <= "dim"_H (Gamma_f (s))$，反 Lipschitz 映射不减维数，而 Lipschitz 函数的图形与定义域双 Lipschitz 等价，故各种维数相同。若 $f$ 的其余坐标在 $s$ 上 Lipschitz，则坐标投影与剪切映射都是图形之间的双 Lipschitz 映射，各坐标图形的 Hausdorff 维数因而相等。

#theorem[有界变差与 Hölder 图形的维数][
设 $a < b$，$f : [a, b] -> E$ 取值于度量空间。若 $f$ 有界变差或绝对连续，则 $Gamma_f ([a, b])$ 的 Hausdorff 维数、packing 维数与上下盒维数都等于 $1$。若 $f$ 为 $sigma$-Hölder 函数，则实值情形 $overline("dim")_B Gamma_f ([a, b]) <= 2 - sigma$，取值于 $bb(R)^M$ 时上界为 $1 + M (1 - sigma)$。
]

若 $f$ 在 $[a, b]$ 上连续且 $sup_n 2^(n(alpha-1)) sum_k "osc"(f, I_(n, k)) < infinity$，则 $overline("dim")_B Gamma_f ([a, b]) <= 2 - alpha$；反之，$overline("dim")_B Gamma_f ([a, b]) <= 1 + beta$ 当且仅当对每个 $alpha < 1 - beta$ 上述加权和有界，即 $f$ 属于每个二进振荡空间 $V_alpha ([a, b])$。若对每个 $t_1$ 与 $0 < delta <= delta_0$ 都存在 $t_2$ 使 $abs(t_1 - t_2) <= delta$ 且 $abs(f(t_1) - f(t_2)) >= c delta^sigma$，则 $2 - sigma$ 是其图形盒维数的下界。

== Minkowski 含量与抛物型 Hausdorff 测度

设 $S subset.eq bb(R)^n$。对 $epsilon > 0$，记 $N_epsilon(S)$ 为 $S$ 的闭 $epsilon$-邻域，即 Minkowski 香肠，并令
$ gamma_x = frac(pi^(x/2), Gamma(x/2 + 1)) $
为 $x$ 维欧氏单位球的体积常数；于是 $gamma_0 = 1$，$gamma_2 = pi$，而 $bb(R)^n$ 中半径为 $r$ 的闭球的体积恰为 $gamma_n r^n$。集合 $S$ 的 $d$ 维 Minkowski 比值是 $op("vol")(N_epsilon(S)) / (gamma_(n-d) epsilon^(n-d))$；去掉因子 $gamma_(n-d)$ 得到的未规范化比值与它只相差一个依赖于 $n - d$ 的正因子。

#definition[Minkowski 含量与 Minkowski–Bouligand 维数][
设 $S subset.eq bb(R)^n$，$d in bb(R)$。沿 $epsilon -> 0^+$ 取上述比值的上极限与下极限，分别得到 $S$ 的上、下 $d$ 维 Minkowski 含量 $overline(M)_d(S)$ 与 $underline(M)_d(S)$。若二者都等于 $c$，则称 $S$ 的 $d$ 维 Minkowski 含量为 $c$，这等价于 Minkowski 比值在 $epsilon -> 0^+$ 时收敛。若 $underline(M)_d(S) > 0$ 且 $overline(M)_d(S) < infinity$，则称 $S$ 是 $d$-Minkowski 非退化的。上 Minkowski–Bouligand 维数是使未规范化 $delta$ 维比值沿 $epsilon -> 0^+$ 趋于 $0$ 的指数 $delta >= 0$ 中的最小者，下维数是使同一比值的下极限趋于无穷的指数的上确界。
]

这些量具有常用的稳定性：下含量不超过上含量，上含量对包含关系单调并且对取闭包不变；闭邻域的体积在正位似下按 $x^n$ 缩放；有限个非退化集合的并仍非退化，而非退化集合本身非空且满足 $0 <= d <= n$。Kneser–Stachó 单调性断言，当 $x >= 1$ 时 $op("vol")(N_(x epsilon)(S)) <= x^n op("vol")(N_epsilon(S))$，当 $0 < x <= 1$ 时不等号反向；因此闭邻域体积被 $epsilon^(n-d)$ 的常数倍从两侧控制，恰好等价于 $S$ 的 $d$-Minkowski 非退化性。

#theorem[体积夹逼与盒维数等价][
设 $N(S, epsilon)$ 为覆盖 $S$ 所需的半径 $epsilon$ 的闭球的最小个数。则对任意 $epsilon > 0$，
$ N(S, 2 epsilon) gamma_n epsilon^n <= op("vol")(N_epsilon(S)) <= N(S, epsilon) gamma_n (2 epsilon)^n $。
因此 $S$ 的上、下 Minkowski–Bouligand 维数分别等于其上、下盒计数维数；特别地，$d$-Minkowski 非退化集的上盒维数为 $d$。
]
#proof[下界把覆盖球的体积相加，并利用这些球都落在 $N_epsilon(S)$ 中；上界则把 $N_epsilon(S)$ 放入各覆盖球的 $2 epsilon$-邻域。两侧的体积渐近阶相同，故两种维数一致。]

非退化性在双 Lipschitz 映射下不变，这一结论对任意两个欧氏空间之间的映射成立，并可特别用于 $bb(R)$ 到 $bb(R)^n$ 的嵌入。直线与一维欧氏空间之间的标准等距同构保持闭邻域的体积，因而把直线上的计算搬到任意欧氏空间中。

#example[幂序列][
对 $alpha > 0$，取 $E_alpha = lr(\{ k^(-alpha) | k in bb(N), k >= 1 \}) subset.eq bb(R)$。则 $E_alpha$ 是 $frac(1, alpha + 1)$-Minkowski 非退化的，上盒维数为 $frac(1, alpha + 1)$，规范化 Minkowski 含量为
$ (frac(2, alpha sqrt(pi)))^(frac(alpha, alpha + 1)) (alpha + 1) Gamma(frac(alpha, 2(alpha + 1)) + 1) $。
]

均匀自相似 Cantor 集给出另一种精确计算。设 $N >= 2$，$0 < r < 1/N$，$s = frac(1 - N r, N - 1)$，$d = -frac(op("log") N, op("log") r)$。由 $N$ 个形如 $r x + j(r+s)$ 的相似映射生成的集合 $E_(N, r) = inter.big_k E_k subset.eq [0, 1]$，在每个几何壳层 $s r^(k+1)/2 <= epsilon <= s r^k / 2$ 上有精确的邻域体积公式，由此得到未规范化上含量 $2 N (s/2)^d frac(1 - r, 1 - N r)$ 与下含量 $frac(2, 1 - d) (frac(1 - d, 2 d))^d$；二者严格不等，说明 Minkowski 含量一般并不存在。对轮廓函数 $g(t) = (s/2)^(d-1) t^(d-1) + 2 (s/2)^d t^d$ 应用权重为 $1 - d$ 与 $d$ 的加权算术–几何平均不等式，即得下含量的界，并在临界点 $t^* = frac(1 - d, d s) > 1$ 处取等。中三分 Cantor 集是 $N = 2$、$r = 1/3$ 的特例。

对于嵌入 $bb(R)^n$ 的单位立方体 $K_m = [0,1]^m times lr(\{ 0 \})^(n-m)$（$m <= n$），Steiner 公式给出精确的邻域体积 $sum_(k=0)^m binom(m, k) 2^(m-k) gamma_(n-k) epsilon^(n-k)$，其中 $binom(m, k) 2^(m-k)$ 是 $m$ 维立方体的 $k$ 维面的个数；其首项表明 $K_m$ 的规范化 $m$ 维 Minkowski 含量为 $1$，上盒维数为 $m$。

#definition[抛物型 Hausdorff 测度与维数][
在时空 $bb(R) times bb(R)^d$ 上赋予乘积的欧氏度量。给定 $alpha > 0$，闭 $alpha$-抛物柱体是形如 $[t, t+c] times product_(j=1)^d [x_j, x_j + c^(1/alpha)]$ 的集合，其中 $0 < c <= 1$。对 $beta >= 0$，令 $Phi_alpha^beta(A)$ 为 $A$ 的所有可数柱体覆盖上 $sum_k c_k^beta$ 的下确界；再对尺度取上确界即得 $alpha$-抛物型 $beta$-Hausdorff 外测度 $cal(P)^beta_alpha$，它由 Carathéodory 构造诱导出度量外测度。抛物型 Hausdorff 维数 $op("dim")_(cal(P)^alpha)(A)$ 是使 $cal(P)^beta_alpha(A) = 0$ 的最小 $beta$。
]

含量与外测度的零点相同，抛物型维数对可数并稳定，并且时空中的每个子集都有有限的抛物型维数。Peres–Sousi 引入的 $H$-抛物型含量用同一族柱体而以 $H$ 重新标度指数，其维数与 $op("dim")_(cal(P)^alpha)$ 之间满足一个只依赖于 $H$ 的缩放关系，其中 $0 < H <= 1$。

#theorem[与 Hausdorff 维数的比较及切片公式][
对任意 $A subset.eq bb(R) times bb(R)^d$ 与 $alpha > 0$，有 $op("dim")_H A <= op("dim")_(cal(P)^alpha) A$；当 $0 < alpha <= 1$ 时还有
$ op("dim")_H A <= alpha op("dim")_(cal(P)^alpha) A + (1 - alpha) $，$ op("dim")_(cal(P)^alpha) A <= op("dim")_H A + (frac(1, alpha) - 1) d $。
特别地，$alpha = 1$ 时抛物型维数与 Hausdorff 维数相等。若 $C in bb(R)^d$，$T subset.eq bb(R)$，则当 $d >= 1$ 时
$ op("dim")_(cal(P)^alpha)(T times lr(\{ C \})) = max(alpha, 1) op("dim")_H T $。
]
#proof[比较不等式来自柱体与球之间的尺度换算；切片公式把 $T$ 的 $delta$-覆盖与柱体覆盖互相转换，并用到时间投影上的 Hausdorff 测度下界。]

两个反例说明比较界不能改进：单点的 $2$-抛物型维数为 $0$，而 $S = lr(\{ (t, 0) | t in [0, 1] \})$ 满足 $op("dim")_H S = 1$ 而 $op("dim")_(cal(P)^2) S = 2$，即抛物型维数可以严格大于 Hausdorff 维数。

#theorem[抛物型 Frostman 引理][
设 $alpha > 0$，$beta >= 0$，$E subset.eq bb(R) times bb(R)^d$ 为解析集（特别地，Borel 集），且 $cal(P)^beta_alpha(E) > 0$。则存在支撑于 $E$ 的 Borel 概率测度 $mu$ 与常数 $C > 0$，使对每个尺度为 $c$ 的 $alpha$-抛物柱体 $P$ 都有 $mu(P) <= C c^(beta / max(alpha, 1))$；当 $0 < alpha <= 1$ 时指数就是 $beta$。若 $beta < op("dim")_(cal(P)^alpha) E$，同样结论成立。
]
#proof[先在紧集上作标准的极大分离小球构造，再由解析集的内正则性取出正测度的紧子集；阈值情形通过选取略大的指数并应用单调性归入前一情形。]

上述指数是精确的：在 $bb(R) times bb(R)$ 中，单位时间段 $[0, 1] times lr(\{ 0 \})$ 支撑一个满足 $c^(1/2)$ 衰减的 Borel 概率测度，而单点不支撑任何正指数的衰减界。

== 群上的 Haar 测度：自同构模、商空间与 Følner 序列

设 $G$ 为局部紧拓扑群，$mu$ 为其正则左 Haar 测度。群自同构把左 Haar 测度推前为另一个左 Haar 测度，因而只产生一个伸缩因子。

#definition[自同构的 Haar 模][设 $G$ 为局部紧拓扑群，$mu$ 为正则左 Haar 测度。拓扑群自同构 $phi$ 的 Haar 模是唯一的正数 $delta(phi)$，使 $phi_* mu = delta(phi) mu$；它不依赖于 $mu$ 的选取。]

映射 $phi mapsto delta(phi)$ 是自同构群（赋 Braconnier 拓扑）到正实数群的连续同态；对内共轭自同构，它与模特征 $Delta$ 重合。因此紧群与局部紧交换群都是幺模群。在 $bb(R)$ 上，每个连续加法自同构都是乘以某个非零常数 $a$，其模为 $abs(a)$；于是乘以 $2$ 的模为 $2$，取负的模为 $1$。更一般地，$"GL"_n(bb(R))$ 中的矩阵 $A$ 作用在 $bb(R)^n$ 上的模为 $abs(op("det") A)$，同一公式对局部紧赋范域成立。四元数体上乘以单位 $c$ 的模为 $norm(c)^4$。

#theorem[正规子群的 Weil 商公式][设 $N$ 为局部紧 Hausdorff 群 $G$ 的闭正规子群，$mu_G$、$mu_N$ 分别为 $G$ 与 $N$ 上的左 Haar 测度，记 $Q$ 为 $G$ 模 $N$ 的商群。则 $Q$ 上存在唯一的正则左 Haar 测度 $bar(mu)$，使对每个 $f in C_c(G, bb(R))$ 有
$ integral_G f(x) dif mu_G(x) = integral_Q lr(( integral_N f(x s) dif mu_N(s) )) dif bar(mu)(x) . $
同一公式对 $L^1(G, E)$ 中的函数成立，其中 $E$ 为实 Banach 空间。]

#proof[右 $N$-不变的函数可下降到 $Q$；对 $C_c(Q, E)$ 中的函数先取轨道平均的原像，再用 $mu_G$ 的左不变性比较两种积分，即得公式与唯一性。零测集沿投影的转移由开集情形的公式推出。]

设 $N$、$G$ 为局部紧拓扑群，$phi : G -> op("Aut")(N)$ 为连续同态，记 $S$ 为相应的半直积，其元素记为 $(n, g)$。

#theorem[半直积的模特征][在上述记号下，
$ Delta_S(n, g) = Delta_N(n) delta(phi(g)) Delta_G(g) . $
特别地，若 $N$ 与 $G$ 幺模，则 $S$ 幺模当且仅当 $delta(phi(g)) = 1$ 对所有 $g$ 成立；若 $N$ 幺模而 $G$ 紧，则 $S$ 自动幺模。]

#proof[Haar 测度可写成乘积测度 $mu_N times (delta(phi(dot))^(-1) mu_G)$，直接比较左右平移的伸缩因子；一般情形由 $C_c(S, bb(R))$ 上正线性泛函的 Riesz–Markov 表示得到。]

作用模对 $phi$-不变的闭正规子群及其商逐点相乘，并且半直积模去该子群所得的 Haar 测度与相应的商半直积的 Haar 测度一致。

#definition[紧 Følner 序列][设 $mu$ 为局部紧群 $G$ 上的左 Haar 测度。紧集序列 $(F_n)$ 称为左 Følner 序列，若每个 $mu(F_n)$ 有限且为正，并且对每个紧集 $K$，
$ lim_(n -> infinity) mu((K F_n) triangle.small F_n) / mu(F_n) = 0 . $]

#theorem[紧 Følner 序列的存在性][局部紧、$sigma$-紧、Hausdorff 的可平均群上存在紧左 Følner 序列；若群还是幺模的，则存在双侧紧 Følner 序列。]

#proof[由紧 Reiter 条件取非负、积分为 $1$ 的 $f in C_c(G)$，使其在 $L^1$ 中对 $K$ 中元素的左平移 $epsilon$-几乎不变；对 $f$ 作卷积光滑后，用 Namioka 的层蛋糕恒等式选取超水平集。]

紧左 Følner 序列经紧邻域 $B$ 平滑得到的 $B F_n$ 是 van Hove 序列，且渐近密度不变；Lindenstrauss 引理保证存在常数为 $2$ 的 tempered 子序列。对称区间在 $bb(Z)$ 与 $bb(R)$ 上给出显式例子。体积增长次指数的适当伪度量群自动幺模，欧氏空间的闭球构成右 Følner 族。

第二可数拓扑群的离散子群有 Borel 可测的严格基本域，每个右陪集恰与它交于一点；相应的可测同构把 $sigma$-有限左不变测度推前为计数测度与商测度的乘积。局部紧群上的左 Haar 测度对右乘作用拟不变，其 Radon–Nikodym 上同调就是模特征。

#theorem[Kemperman 和集不等式][设 $G$ 为紧连通 Hausdorff 交换群，$mu$ 为归一化 Haar 概率测度。若 $A$、$B$ 为非空紧子集，则
$ mu(A + B) >= min(1, mu(A) + mu(B)) . $]

#proof[先对集合卷积函数 $x mapsto mu(B inter (x - A))$ 建立连续型 Pollard 不等式，再用 Dyson 变换对 $mu(A) + mu(B)$ 作归纳。]

有限维环面上，非空开集满足 Macbeath–Kemperman 不等式，迭代和集满足 $mu(k A) >= min(1, k mu(A))$。圆周上的 Raikov 定理不假定可测性，以外测度与内测度给出同样的下界。与之相关，两个正测度集的和集具有非空内部。圆周的二进环分割则给出关于旋转的强 Raimi 分割。

== 积分不等式、集值积分与子列收敛

设 $(Omega, mu)$ 为测度空间。对共轭指数 $1 < p, q < infinity$，$1/p + 1/q = 1$，实值 Hölder 不等式为
$ integral abs(f g) dif mu <= (integral abs(f)^p dif mu)^(1/p) (integral abs(g)^q dif mu)^(1/q) $。
记 $u = abs(f)^(p/2) / norm(f)_p^(p/2)$，$v = abs(g)^(q/2) / norm(g)_q^(q/2)$，则 Hölder 比值与归一化密度之间的 $L^2$ 距离有双侧定量控制。

#theorem[Hölder 不等式的等号与稳定性][设 $f in L^p(mu)$，$g in L^q(mu)$，且二者范数均为正。Hölder 不等式取等号，当且仅当存在不同时为零的常数 $A, B$，使 $A abs(f)^p = B abs(g)^q$ 几乎处处成立。又存在只依赖 $p, q$ 的常数 $0 < c <= C$，使
$ c integral (u - v)^2 dif mu <= 1 - integral abs(f g) dif mu / (norm(f)_p norm(g)_q) <= C integral (u - v)^2 dif mu $，
并且
$ integral abs( abs(f)^p / norm(f)_p^p - abs(g)^q / norm(g)_q^q ) dif mu <= 2 sqrt(max(p, q) (1 - integral abs(f g) dif mu / (norm(f)_p norm(g)_q))) $。]

#proof[把 Hölder 不等式写成 $L^2$ 中的 Cauchy–Schwarz 不等式，再对标量 Young 不等式的余项作双侧估计
$ min(alpha, 1 - alpha) (s - t)^2 <= alpha s^2 + (1 - alpha) t^2 - s^(2 alpha) t^(2(1 - alpha)) <= max(alpha, 1 - alpha) (s - t)^2 $，
逐点积分即得。]

指数为负时不等式反向。函数 $t mapsto t^(-gamma)$ 在 $(0, infinity)$ 上凸，由此得到负指数的 Minkowski 型不等式。

#theorem[反向 Minkowski 不等式][设 $gamma > 0$，$f, g$ 为非负可测函数，则
$ (integral f^(-gamma) dif mu)^(-1/gamma) + (integral g^(-gamma) dif mu)^(-1/gamma) <= (integral (f + g)^(-gamma) dif mu)^(-1/gamma) $。
当 $g = c f$（$c > 0$）时等号成立；Bochner 积分与有限和的形式相同。]

对 $(0, kappa]$ 上非负单调递减的 $h$，Hardy 平均算子定义为 $H h (t) = t^(-1) integral_0^t h(s) dif s$。单调性给出 $h(t) <= H h (t)$，而 $H h$ 仍单调递减。

#theorem[Hardy 平均不等式][设 $1 < p$，$0 < kappa$，$h$ 在 $(0, kappa]$ 上非负、单调递减且 $h in L^p((0, kappa])$。则 $H h in L^p((0, kappa])$，且
$ integral_0^kappa (H h)^p dif t <= (p / (p - 1))^p integral_0^kappa h(t)^p dif t $，
若 $h$ 不几乎处处为常数则严格不等。Melas 的 $(p, beta)$ 精细化在幂函数 $t mapsto c t^(-1 + 1/epsilon)$、$beta = epsilon - 1$ 时取等。]

#proof[由 $H h$ 的单调性作层蛋糕分解，并在超水平集上作停时估计；幂函数是 $H$ 的特征函数，从而给出等号情形。]

集值映射的积分把函数积分推广为集合。逐点包含保持可积选择，Aumann 积分对集合包含单调，并满足 Minkowski 型超可加性与非零数乘的齐次性。

#definition[Aumann 积分][设 $E$ 为实赋范空间，$F : Omega -> cal(P)(E)$ 为集值映射。Bochner 可积函数 $f : Omega -> E$ 称为 $F$ 的可积选择，若对每个 $omega$ 有 $f(omega) in F(omega)$。所有可积选择的积分所成的集合称为 $F$ 的 Aumann 积分，记作 $integral_Omega F dif mu$。]

#theorem[Aumann 积分的凸性与紧性][设 $E$ 为有限维实赋范空间。若几乎处处 $F(omega)$ 为凸集，则 $integral_Omega F dif mu$ 为凸集。若 $(Omega, mu)$ 为有限测度空间，$F$ 取紧值、可测且可积有界，则 Aumann 积分非空且紧；若测度无原子，则它进一步是凸集，并且等于各纤维取凸包后所得集值映射的 Aumann 积分。]

#proof[紧性来自可积有界集值映射的可测选择表示与 $L^1$ 中的一致可积性；凸性则归结为有限维空间上的 Lyapunov 分割定理。]

在 $[0, 1]$ 上取 Lebesgue 测度，有 $integral_0^1 lr(\{ 0, 1 \}) dif t = [0, 1]$；而对 Dirac 测度 $delta_0$，
$ integral lr(\{ 0, 1 \}) dif delta_0 = lr(\{ 0, 1 \}) $ 不是凸集，说明无原子条件不可省。

#theorem[Komlós 子列定理][设 $(Omega, mu)$ 为有限测度空间，$(f_n)$ 为 $L^1(mu)$ 有界的可积函数列。则存在严格递增的子列指标 $phi$ 与可积函数 $f$，使算术平均 $n^(-1) sum_(k <= n) f_(phi(k))$ 几乎处处收敛于 $f$；对任何进一步的子列同样成立。]

#proof[先作对称截断使各层属于 $L^2$，用有限可测划分的递增滤子逼近并作对角抽取，再结合 Doob 的 $L^2$ 极大不等式与 Kronecker 引理。$L^2$ 有界列的情形直接来自 Hilbert 空间中范数有界列的弱收敛子列。]

球面上的积分常通过正交切片化为一维积分。设 $n >= 2$，$x$ 为单位向量，则内积 $y mapsto lr(chevron.l x, y chevron.r)$ 把球面测度推前为 $[-1, 1]$ 上密度正比于 $(1 - t^2)^((n - 3)/2)$ 的测度，因而对 Borel 可测的 $phi$ 有
$ integral_(S^(n - 1)) phi(lr(chevron.l x, y chevron.r)) dif sigma(y) = abs(S^(n - 2)) integral_(-1)^1 phi(t) (1 - t^2)^((n - 3)/2) dif t $，
且两端可积性等价；角向积分经代换 $t = sin phi$ 归结为 Euler 的 Beta–Gamma 恒等式
$ integral_0^1 t^(a - 1) (1 - t)^(b - 1) dif t = Gamma(a) Gamma(b) / Gamma(a + b) $，其中 $a, b > 0$。

同一加权思想也支配奇异积分的估计。设 $E$ 为 $N$ 维实赋范空间，$nu$ 为 Haar 测度，$0 <= mu < N$。在 $E times E$ 上以 $norm(x - y)^(-mu)$ 加权得到乘积 Hilbert 空间 $L^2_mu(E times E)$，乘以 $norm(x - y)^(-mu/2)$ 给出它与 $L^2(nu times nu)$ 的线性等距同构。于是对 $rho in L^2_mu(E times E)$ 与 $psi, phi in L^(4N/(2N - mu))(nu)$，双线性交换配对
$ integral.double rho(x, y) psi(x) phi(y) norm(x - y)^(-mu) dif nu(x) dif nu(y) $
恰为 $rho$ 与秩一核 $psi times.o phi$ 的 Hilbert 内积，从而被
$ norm(rho)_(L^2_mu) norm(psi times.o phi)_(L^2_mu) <= C norm(rho)_(L^2_mu) norm(psi)_(L^(4N/(2N - mu))) norm(phi)_(L^(4N/(2N - mu))) $
控制；$mu = 0$ 时常数可取为一。整格 $bb(Z)^N$ 上以欧氏距离为核的离散和满足同样的 Hardy–Littlewood–Sobolev 型不等式。

在 $L^1$ 收敛问题上，Vitali 定理表明：有限测度空间上一致可积且几乎处处收敛的函数列必在 $L^1$ 中收敛，而正部的一致可积性可由指数矩 $integral exp(max(f_i, 0)) dif mu$ 的一致有界保证。反向地，在半直线 $[a, infinity)$ 上单调递减且广义积分收敛的函数 $f$ 必满足 $lim_(x -> infinity) x f(x) = 0$。重排方面，把集合 $Omega$ 换成同体积的中心球不增大加权 $L^2$ 泛函 $phi(Omega) = integral_Omega g(x)^2 dif x$（$g$ 为正齐次径向权），严格不等在两者相差正测度时成立。

其他表示与收敛问题也遵循同一思路：局部紧 Hausdorff 空间上，适应子空间 $E subset C(X, bb(R))$ 上的正线性泛函必由正则 Borel 测度表示；有界区间上核 $1/(x-a)$ 的 Cauchy 主值，在 $(f(x) - f(a))/(x-a)$ 可积时存在，并可写成 $f(a) log((B - a)/(a - A))$ 与一个 Lebesgue 积分之和；一维绝对连续性则由连续性、有界变差与 Luzin 条件 $(N)$ 共同刻画。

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

== 树状极大算子、弱收敛与 Vitali 型定理

#definition[树状族与树极大算子][设 $(X, mu)$ 为测度空间。树状族 $cal(T)$ 是一列可数可测分割 $cal(T)_m$（$m in bb(N)$）：每层由测度为正的可测集构成，其并为 $X$，且第 $m+1$ 层的每个集合包含于第 $m$ 层的某个集合。记 $I_m(x)$ 为第 $m$ 层中唯一含 $x$ 的集合。对非负可测函数 $f$ 令
$ cal(M)_(cal(T)) f(x) = sup_(m in bb(N)) frac(1, mu(I_m(x))) integral_(I_m(x)) f dif mu $,
对实值函数 $phi$ 令 $cal(M)_(cal(T)) phi(x) = cal(M)_(cal(T)) abs(phi)(x)$。]

树极大算子是可测的，并等于所有含 $x$ 的树立方体上平均值的上确界。

#theorem[Melas 的 Bellman 不等式][设 $(X, mu)$ 为概率空间，$1 < p < infinity$，$beta > 0$。对一切非负可测函数 $f$，树极大算子满足尖锐的 $(p, beta)$ 型 Bellman 不等式：$cal(M)_(cal(T)) f$ 的 $p$ 次幂的积分被 $f^p$ 与 $cal(M)_(cal(T)) f$ 的 $beta$ 次幂之积的积分控制，常数最佳；该不等式还可局部化到任意超水平集 $lr(\{ x | t < cal(M)_(cal(T)) f(x) \})$ 上。]

#proof[给定高度 $t$，Calderón–Zygmund 停止立方体两两不交，其并恰为超水平集。在每个停止立方体上把 $f$ 换成它在祖先立方体上的平均值，问题化为对树结构的归纳，再由停止条件得到所需的积分估计；同一分解还给出局部化的弱 $(1,1)$ 型不等式。]

取 $beta = 1/(p-1)$ 即得 Doob–Hardy 型的 $L^p$ 极大不等式，从而 $cal(M)_(cal(T))$ 是强 $(p,p)$ 型算子：$phi in L^p(mu)$ 蕴含 $cal(M)_(cal(T)) phi in L^p(mu)$。在 $(0,1]$ 的标准二进区间树上，于 $(0,1/2]$ 取 $2$、于 $(1/2,1]$ 取 $1$ 的阶梯函数 $phi$ 满足 $integral phi^2 dif x = 5/2 < 25/8 = integral (cal(M)_(cal(T)) phi)^2 dif x$，而且该算子不存在强 $(1,1)$ 型界。另一方向，对取值于 Banach 空间 $E$ 的连续函数，等距网格的黎曼和 $frac(b-a, n) sum_(k=0)^(n-1) f(a + k(b-a)/n)$ 收敛到 Bochner 积分 $integral_a^b f(x) dif x$，左端点与右端点取样是它的特例。

在紧区间 $[a,b]$ 上，称 $u_k$ 弱收敛于 $f$，若二者都可积且对一切 $g in L^infinity([a,b])$ 有 $integral_a^b u_k g dif x -> integral_a^b f g dif x$；借助等距对偶 $L^infinity tilde.eq (L^1)^*$，这与 $L^1([a,b])$ 作为 Banach 空间的弱收敛一致。对 $s subset bb(R)$，局部弱收敛要求在每个含于 $s$ 的紧区间上成立。一致可积性可由连续模 $omega(s,t) = sqrt(sup_k integral_s^t abs(u_k) dif x)$ 刻画，它随 $abs(t-s) -> 0$ 一致趋于零。

#theorem[序列 Dunford–Pettis 紧性][$[a,b]$ 上的一致可积序列必有子列在 $L^1([a,b])$ 中弱收敛；若序列在每个 $[0,T]$（$T > 0$）上一致可积，则有对角子列在 $L^1_"loc"([0, infinity))$ 中弱收敛。]

#proof[一致可积性给出弱拓扑下的相对紧性，对可数个紧区间取对角线即得。]

若非负权 $w_k$ 在 $L^1([a,b])$ 中弱收敛于 $w^*$，则对非负可测的 $f_k$ 有 $integral_a^b w^* liminf_k f_k dif x <= liminf_k integral_a^b w_k f_k dif x$。二次型版本断言，若 $a_k > 0$ 几乎处处，$a_k^(-1) arrow.r.squiggly (a^*)^(-1)$ 且 $v_k arrow.r.squiggly A$，则 $integral_a^b a^* A^2 dif x$ 不超过 $integral_a^b a_k v_k^2 dif x$ 的下极限。常值序列总是弱收敛于自身，而 $u_k = k$ 不弱收敛于任何函数。

#definition[Gelfand 空间 $L^q_(w^*)$][设 $X$ 为赋范空间，$1 <= q <= infinity$。对 $f : (a,b) -> X^*$，若非负函数 $g in L^q(a,b)$ 满足对几乎处处的 $t$ 与一切 $x in X$ 有 $abs(f(t)(x)) <= g(t) norm(x)$，则称 $g$ 为 $f$ 的标量 $L^q$ 优函数。令
$ norm(f)_(q, w^*) = inf_(g in cal(G)) norm(g)_q $,
其中 $cal(G)$ 为 $f$ 的标量 $L^q$ 优函数全体，无优函数时取 $infinity$；$L^q_(w^*)(a,b;X^*)$ 由弱星意义下逐点可积且具有标量 $L^q$ 优函数的 $f$ 组成。]

弱星几乎处处相等是指对每个 $x in X$，两个标量配对函数几乎处处相等；它是等价关系，在可分空间 $X$ 上与真正的几乎处处相等一致，并可沿强可测曲线取值。相应的集合 Gelfand 积分在弱星几乎处处相等下不变，满足对偶范数估计与相邻开区间上的可加性，并在 Bochner 可积时与 Bochner 积分相同。Bochner 空间 $L^q(a,b;X^*)$ 等距嵌入 $L^q_(w^*)(a,b;X^*)$。对 $X = bb(R)$，$t |-> t dot upright("id")$ 属于每个 $L^q_(w^*)(0,1)$，而 $t |-> t^(-1/2) dot upright("id")$ 属于 $L^1_(w^*)(0,1)$ 但不属于 $L^infinity_(w^*)(0,1)$。

#theorem[期望泛函的弱上半连续性][设 $X$ 为紧伪度量空间，其开集均可测，$u : X -> bb(R)$ 上半连续且有下界。则映射 $mu |-> integral_X u dif mu$ 在概率测度空间的弱拓扑上上半连续。]

#proof[有下界的上半连续函数对任意 Borel 概率测度都可积；把 $u$ 写成连续函数递减列的极限，再用弱收敛对连续函数成立以及单调收敛定理。]

对偶地，有上界的下连续函数的期望泛函下半连续，故连续函数的期望泛函弱连续。$[0,1]$ 上的示性函数 $upright(1)_(lr(\{0\}))$ 说明不能改成连续：$delta_(1/(n+2))$ 弱收敛于 $delta_0$ 时，其期望由 $0$ 跳到 $1$。Dirac 映射 $x |-> delta_x$ 在可分度量空间中，更一般地在遗传 Lindelöf 的完全正则 $T_2$ 型 Borel 空间中，是闭拓扑嵌入；度量空间紧当且仅当其概率测度空间在弱拓扑下紧。对闭集 $H$，支撑在 $H$ 上的概率测度构成弱拓扑中的闭集，并与 $H$ 上的概率测度空间可测同构，且保持积分。

#theorem[滤子广义 Vitali 收敛][设 $(X,mu)$ 为有限测度空间，$1 <= p < infinity$，$cal(F)$ 为可数生成的滤子。若 $f_i$ 最终几乎处处强可测并沿 $cal(F)$ 依测度收敛于 $g in L^p(mu)$，且族 $lr(\{f_i\})$ 沿 $cal(F)$ 最终一致可积，则 $norm(f_i - g)_(L^p(mu)) -> 0$；反之亦然。]

#proof[在可数生成的滤子上，几乎处处收敛蕴含依测度收敛；于是只需把经典 Vitali 定理的截断与积分估计逐项搬到沿滤子最终成立的版本。]

$p = 1$ 时这给出 Bochner 积分的收敛 $integral_X f_i dif mu -> integral_X g dif mu$。在无原子有限测度空间上，单一尺度的小集合一致界已经足够：若存在 $delta > 0$ 与 $M$ 使对一切 $i$ 及测度不超过 $delta$ 的可测集 $s$ 有 $norm(f_i)_(L^p(s)) <= M$，则该族一致可积，并自动升级为概率论意义下的一致可积，每个 $f_i$ 可积且 $integral_X norm(f_i) dif mu$ 有一致界。无原子性不可省：Dirac 测度上的常值函数 $h_n = n$ 一致可积，但积分无界。$(0,1]$ 上取值为 $t^(-1)$、支集为 $(0,t)$ 的滑动尖峰函数则说明逐点收敛与一致可积缺一不可。

== 积分表示、容量积分与极坐标分解

设 $Omega$ 为集合，$H subset Omega -> bb(R)$ 为实值函数构成的实向量子空间。若 $f in H$ 时点态绝对值 $|f|$ 仍属于 $H$，则称 $H$ 为向量格。由 $H$ 中全体函数对 Borel $sigma$-代数的拉回生成的 $sigma$-代数记作 $sigma(H)$。

#definition[向量格上的 Daniell 积分][若 $H$ 为向量格，正线性泛函 $I : H -> bb(R)$ 满足：对每个点态递减且逐点收敛到 $0$ 的序列 $(u_n) subset H$，有 $I(u_n) -> 0$，则称 $I$ 为 $H$ 上的 Daniell 积分。]

#theorem[幺元 Daniell–Stone 表示定理][设向量格 $H$ 含常函数 $1$，$I$ 为 $H$ 上的 Daniell 积分。则存在 $(Omega, sigma(H))$ 上的测度 $mu$，使 $integral_Omega f dif mu = I(f)$ 对一切 $f in H$ 成立；每个这样的测度都满足 $mu(Omega) = I(1)$，而 $I(1) = 1$ 时可取概率测度。]

#proof[先用单调类论证把 $I$ 沿递增序列延拓到 $sigma(H)$ 上的非负可测函数，再用单调逼近得到可数可加测度；Dini 型控制保证延拓的良定义。]

该定理在有界连续函数空间 $C_b(X)$ 上有直接的形式：若 $X$ 为伪度量 Borel 空间，则有界连续函数生成的 $sigma$-代数就是 Borel $sigma$-代数，自上在 $0$ 处有序连续且满足 $I(1) = 1$ 的正线性泛函恰由概率测度的积分给出，而在有界连续函数上取值相同的两个有限 Borel 测度必相等。更一般地，对凸、单调且自上连续的泛函 $Psi : C_b(X) -> bb(R)$，有对偶表示 $Psi(f) = sup_mu (integral_X f dif mu - Psi^*(mu))$，其中 $Psi^*(mu) = sup_(f in C_b(X)) (integral_X f dif mu - Psi(f))$ 取遍有限 Borel 测度；次线性情形与两点最大值泛函是它的特例。连续性假设不可去：收敛序列空间上的极限泛函不是 Daniell 积分（由尾部示性函数见证），也不存在可数可加测度表示它；尾上确界泛函同样破坏对偶表示。

#definition[非对称 Choquet 积分][设 $nu$ 为 $Omega$ 上的实值集函数，$h : Omega -> bb(R)$ 可测，令上尾分布为 $T_nu(h)(t) = nu(lr(\{ omega | t < h(omega) \}))$。若 $T_nu(h)$ 在 $(0, infinity)$ 上 Lebesgue 可积，且 $t |-> T_nu(h)(t) - nu(Omega)$ 在 $(-infinity, 0)$ 上可积，则称 $h$ 关于 $nu$ 是 Choquet 可积的，并定义 $integral h dif nu = integral_0^infinity T_nu(h)(t) dif t + integral_(-infinity)^0 (T_nu(h)(t) - nu(Omega)) dif t$。]

#theorem[次可加性与控制收敛][设 $nu$ 单调且次模。若 $g, h$ 非负且 Choquet 可积，则 $g + h$ 亦可积且 $integral (g + h) dif nu <= integral g dif nu + integral h dif nu$。若 $nu$ 还次可加并自上连续，$h_n$ 逐点收敛于 $h$，且 $|h_n| <= g$，其中 $g$ Choquet 可积，则 $h$ 可积且 $integral h_n dif nu -> integral h dif nu$。]

#proof[对尾分布逐层使用次模性，把 $g + h$ 的上尾分布控制为 $g$ 与 $h$ 的上尾分布的平移之和；控制收敛则由单调逼近与嵌套示性函数之差的估计推出。]

次可加性对有下界及一般可积函数有相应变体，超模容量给出相反方向的不等式。取 $nu$ 为有限测度时，Choquet 可积性与 Bochner 可积性等价且两种积分相等；一般单调容量下还有非负性、正齐次性、平移公式，以及关于共轭容量与取负的对偶。次模性与次可加性都不可去：三点容量与 $bb(N)$ 上对有限集赋 $0$ 的容量给出反例。

正象限上的超球坐标由归纳方式给出：先取 $x_0 = r sin theta_0$，再以 $r cos theta_0$ 为新半径对余下的角参数化。

#theorem[正象限的超球坐标换元][映射 $(r, theta) |-> x$ 是 $(0, infinity) times (0, pi/2)^n$ 到 $(0, infinity)^(n+1)$ 的同胚，其坐标满足 $x_i = r sin theta_i product_(j < i) cos theta_j$（$i < n$）与 $x_n = r product_(j < n) cos theta_j$，Jacobi 密度为 $J_n(r, theta) = r^n product_(j < n) (cos theta_j)^(n - j - 1)$。因此对任意非负函数 $f$，
$ integral_((0, infinity)^(n+1)) f(x) dif x = integral_0^infinity integral_((0, pi/2)^n) f(x(r, theta)) J_n(r, theta) dif theta dif r $
并且对取值于任意实赋范空间的函数有同样的 Bochner 换元公式。]

平面积分几何中的若干核函数可以显式算出。主值反余切 $op("arccot")(u) = pi/2 - op("arctan")(u)$ 满足半角恒等式 $op("arccot")((2R + s)/sqrt(4R^2 - s^2)) = 1/2 op("arccos")(s/(2R))$（$0 < s < 2R$），由此得到圆盘弦长密度的三角闭式。方框上的对称距离积分与单点跨立积分分别为 $integral_(-L)^L integral_(-L)^L |t_1 - t_2| dif t_2 dif t_1 = 8/3 L^3$ 与 $2L(L^2 - s^2)$，半圆矩 $integral_0^R (R^2 - rho^2)^(3/2) dif rho = 3 pi/16 R^4$ 及其各阶变体同样有闭式。

最后考虑径向结构。设 $(X, mu)$ 为测度空间，$rho : X -> bb(R)$ 非负可测。所谓径向极分解，是指一族球面测度 $sigma_r$ 与 Jacobi 密度 $J(r, x)$，使 $integral_X g(rho(x)) psi(x) dif mu = integral_0^infinity g(r) (integral J(r, x) psi(x) dif sigma_r(x)) dif r$ 对非负的 $g, psi$ 成立；$W(r) = integral J(r, x) dif sigma_r(x)$ 称为径向权。由此定义径向 Hardy 算子 $H_rho f(x) = integral_(rho(z) <= rho(x)) f(z) dif mu$ 与其共轭 $H_rho^* f(x) = integral_(rho(x) < rho(z)) f(z) dif mu$。

#theorem[径向两权 Hardy 不等式][设 $(X, mu, rho)$ 具有径向极分解，$1 < p <= q < infinity$，$u, v$ 为权。若
$ B = sup_(R > 0) (integral_(rho > R) u dif mu)^(1/q) (integral_(rho <= R) v^(-1/(p-1)) dif mu)^(1 - 1/p) < infinity $
则 $H_rho : L^p(v) -> L^q(u)$ 有界；反之有界性蕴含 $B$ 有限，故 $B$ 是最佳常数。端点 $p = 1$、$1 <= q < infinity$ 的情形由含 $v^(-1)$ 本性上确界的常数刻画，共轭算子 $H_rho^*$ 有对应的充要条件。]

#proof[球面切片公式把积分化为关于半径的一维积分，再对半径的区间分解应用经典的 Bradley 两权 Hardy 定理；必要性由取半径区间的示性函数得到。]

典型的径向极分解包括：有限维实赋范空间上以任意点为中心的加性 Haar 测度的极分解；$bb(R)^d$ 上体积测度的极分解，其中取 $u(x) = norm(x)^(-(d+1))$、$v(x) = norm(x)^(-1/q)$ 时端点常数为 $op("vol")(S^(d-1))^(1/q)$，取 $p = q = 2$、$u(x) = norm(x)^(-(d+2))$、$v(x) = norm(x)^(d-2)$ 时 Bradley 常数为 $op("vol")(S^(d-1))/2$；齐次群上关于齐次拟范数的 Haar 测度的极分解，例如 Heisenberg 群上 Korányi 规范的径向权为 $r^3$ 乘以单位拟球面的测度；以及 Cartan–Hadamard 流形上黎曼体积测度关于基点的极分解，其径向权在常负曲率时具有显式表达式。

== 尖锐 Young 卷积不等式、强对数凹测度与双权 Hardy 不等式

设 $1 < p$，$p' = p / (p - 1)$ 为其共轭指数。Beckner 常数与三线性常数分别定义为
$ C_p = sqrt(frac(p^(1/p), (p')^(1/p'))) , quad B(c_1, c_2, c_3) = sqrt(frac(product_(i=1)^3 (1 - c_i)^(1 - c_i), product_(i=1)^3 c_i^(c_i))) . $
它们恒正，满足 $C_p C_(p') = 1$ 与 $C_2 = 1$，且 $B$ 可分解为三个 $C_p$ 值的乘积；特别地 $B(2/3, 2/3, 2/3) = C_(3/2)^3 = sqrt(3)/2 < 1$。

#theorem[尖锐 Young 卷积不等式][
设 $1 < p, q, r$ 满足 $1/p + 1/q = 1 + 1/r$，$f, g : bb(R) -> [0, infinity]$ 可测，则
$ norm(f * g)_(L^r(bb(R))) <= C_p C_q C_(r') norm(f)_(L^p(bb(R))) norm(g)_(L^q(bb(R))) $。
若 $E$ 为有限维实赋范空间、$mu$ 为其上的加性 Haar 测度，则同一不等式对 $E$ 上的函数成立；更一般地，对 $k >= 2$、$p_i > 1$、$r > 1$ 且 $sum_i 1/p_i = k - 1 + 1/r$，有
$ norm(f_0 * f_1 * ... * f_(k-1))_(L^r(E)) <= C_(r') product_i C_(p_i) product_i norm(f_i)_(L^(p_i)(E)) $，
而 $sum_i 1/p_i = k - 1$ 时有相应的 $L^infinity$ 端点形式。
]
#proof[一维情形由 Barthe 的最优传输证明给出：把一对 $(x, y)$ 沿最优映射推前到 $(x, x + y)$，再对三个因子分别用 Hölder 不等式并优化参数。$bb(R)^d$ 上的情形逐坐标应用一维结果，并以 Minkowski 积分不等式合并各坐标的积分；一般赋范空间的情形经 Haar 测度的坐标化归约到这一情形。多重卷积的结论由对因子数归纳得到。]

三线性形式为：若 $c_i in (0, 1)$ 且 $c_1 + c_2 + c_3 = 2$，则二重积分 $integral.double f_1(x)^(c_1) f_2(y)^(c_2) f_3(x + y)^(c_3) dif x dif y$ 被 $B(c_1, c_2, c_3)$ 与各 $f_i$ 的 $L^1$ 范数的相应幂的乘积所控制。标准高斯密度在 $c_1 = c_2 = c_3 = 2/3$ 时取等，故常数尖锐。把上述 $L^r$ 界用于均匀分布的指示函数，可得独立均匀随机向量之和的小球概率界，其常数由 $C_((k+1)/k)^(k+1) = (1 + 1/k)^(k/2) / sqrt(k + 1)$ 给出；在 $bb(R)$ 上取区间 $[-1, 1]$ 与 $k = 2$ 时该界为 $sqrt(3)/2 < 1$，因而非空洞。

#definition[强对数凹测度][
设 $E$ 为有限维实内积空间，$kappa > 0$，$V : E -> bb(R)$ 使 $V(x) - (kappa/2) norm(x)^2$ 为 $x$ 的凸函数。记
$ Z = integral_E e^(-V(x)) dif x , quad f(x) = Z^(-1) e^(-V(x)) , $
并令 $rho$ 为以 $f$ 为密度、关于 Lebesgue 测度的测度。
]

强凸函数在有限维内积空间上连续，并在唯一一点 $x_0$ 取得全局最小值，且 $V(x) >= V(x_0) + (kappa/2) norm(x - x_0)^2$。因此 $f(x) <= f(x_0) e^(-(kappa/2) norm(x - x_0)^2)$：$Z$ 有限且为正，$rho$ 是概率测度，关于 Lebesgue 测度绝对连续，拓扑支撑为全空间，并具有各有限阶矩；密度 $f$ 属于有界变差函数空间，且有显式的全变差界。

#theorem[Brascamp–Lieb 方差与协方差不等式][
设 $rho$ 如上，$v in E$。则
$ "Var"_rho (lr(chevron.l x, v chevron.r)) <= norm(v)^2 / kappa $。
若 $P subset E$ 为可测凸集且 $rho(P) > 0$，则同一界对限制在 $P$ 上并归一化的条件测度成立。对 $C^1$ 函数，成立带 Hessian 权的方差与协方差不等式，并推出 Poincaré 不等式、Bakry–Émery 对数 Sobolev 不等式以及协方差的 Cauchy–Schwarz 型估计。
]
#proof[一维情形先对 $C^3$ 势用单调传输把测度送到标准高斯，并结合高斯 Poincaré 不等式；再以凸磨光与紧穷竭推广到任意可测的强对数凹密度。高维情形沿单位方向投影，由 Prékopa–Leindler 定理知边缘仍强对数凹，再应用一维结论。]

常数 $kappa^(-1)$ 是尖锐的：二次势 $V(x) = (kappa/2) norm(x)^2$ 给出各向同性高斯并取等，而 $kappa = 0$ 的 Laplace 族 $V_epsilon(x) = epsilon abs(x)$ 表明一致界不再成立。与方差为 $a > 0$ 的中心各向同性高斯作卷积后，所得势仍强凸，其最佳参数为 $(kappa^(-1) + a)^(-1)$，二次势情形给出等式。

#theorem[Talagrand 二次传输–熵不等式][
设 $rho$ 为 $kappa$-强对数凹概率测度，$nu$ 为 $E$ 上任意概率测度，则
$ W_2(rho, nu)^2 <= (2/kappa) cal(H)(nu | rho) $；
对两个 $kappa$-强对数凹测度，相应的二分之一阶 Rényi 散度界亦成立。
]
#proof[沿唯一的位移插值考察熵的凸性，并由强凸性给出其二阶导数的下界；二次势情形可由直接计算得到取等。]

常数同样尖锐：二次势满足参数为 $c$ 的二次传输–熵不等式当且仅当 $c >= kappa^(-1)$。以上理论可推广到在凸的有效定义域之外取 $+infinity$ 的正常、下半连续的 $kappa$-强凸势：此时未归一化密度可积，并有二次加仿射的下界与高斯包络，故条件与无条件的 Brascamp–Lieb 界以及协方差矩阵的 Loewner 序界仍然成立。

#definition[双权 Hardy 算子与 Bradley 常数][
对 $t > 0$ 置
$ H f(t) = integral_0^t f(s) dif s , quad H^* f(t) = integral_t^infinity f(s) dif s . $
对 $1 < p <= q < infinity$ 与权 $h, omega$，定义
$ B_(p, q)(h, omega) = sup_(t > 0) lr(( integral_t^infinity h(s) dif s ))^(1/q) lr(( integral_0^t omega(s)^(-1/(p - 1)) dif s ))^(1 - 1/p) . $
]

#theorem[Bradley 双权 Hardy 不等式][
设 $1 < p <= q < infinity$，$h, omega$ 为几乎处处可测的非负权。则对所有可测的 $f$，
$ norm(H f)_(L^q(h)) <= C norm(f)_(L^p(omega)) $
成立当且仅当 $B_(p, q)(h, omega) < infinity$，且最佳常数与 $B_(p, q)(h, omega)$ 只相差依赖于 $p, q$ 的因子。
]
#proof[充分性由对单调积分的幂不等式与对偶论证给出，必要性则代入截断的检验函数；对共轭算子 $H^*$，用倒数变换把问题化归为前向情形。]

有限区间 $(0, b)$ 上有同样的刻画，其常数对右端点 $b$ 单调，并可由把内权在区间外延拓为 $+infinity$ 的截断权归约到半直线情形；$p = q = 2$ 时相应二次不等式的尖锐因子为 $4$，并由此得到满足 $f(0) = 0$ 的 $C^1$ 函数的一阶导数型 Hardy 不等式。例如在 $(0, 1)$ 上取 $h = omega = 1$ 时常数为 $1/2$，而半直线上相应常数为 $+infinity$。离散情形对序列的 $ell^p$ 半范数给出 $1 <= p <= q <= infinity$ 全范围内的 Muckenhoupt–Bradley 刻画，最佳常数与相应离散测试常数之间相差因子 $p^(1/q) (p')^(1/p') in [1, 2]$，且该因子等于 $2$ 当且仅当 $p = q = 2$。

== 可测空间中的生成、分离与扩张

设 $(Omega, cal(F))$ 为可测空间。若 $M subset Omega$ 可测当且仅当 $M$ 或其补集可数，所得 σ-代数称为可数-余可数 σ-代数。它由全体单点生成，是使单点可测的最粗者，单射与纤维可数的映射对它可测。它等于离散 σ-代数、可数生成、可数分离，三者各自等价于 $Omega$ 可数；不可数时它严格粗于 Borel σ-代数，实直线上每个非空开区间都不可测。

非负有理数在 $bb(R)_(>=0)^infinity$ 中严格序稠密，故 $f : Omega -> [-infinity, infinity]$ 可测当且仅当每个严格上水平集 $lr(\{ x | t < f(x) \})$ 可测，非负值与下水平集的变体亦然；逐点上确界的上水平集是各自上水平集的并，故部分上确界仍可测。

设 $X$ 为可测空间，$Y$、$Z$ 为非空标准 Borel 空间。Doob–Dynkin 定理指出，$g$ 的拉回 σ-代数包含于 $f$ 的拉回 σ-代数，当且仅当 $g = h compose f$ 对某个可测 $h$ 成立；两者相等当且仅当互相可测分解。限制到子集时结论不变，联合拉回由 $f^(-1)(a) inter g^(-1)(b)$ 生成。

#definition[零集扩张][设 $(Omega, m_0, P)$ 为测度空间，$m <= m_0$ 为子 σ-代数，记 $cal(N)_P = lr(\{ A in m_0 | P(A) = 0 \})$。称 $m^P = sigma(m union cal(N)_P)$ 为 $m$ 的 $P$-零集扩张。]

此时 $s in m^P$ 当且仅当存在 $m$-可测集 $t$ 使 $s triangle t in cal(N)_P$，且 $m^P$ 是 $m_0$ 与几乎处处 σ-代数之交。它单调、幂等，互相绝对连续的测度给出相同扩张；$P$ 完备时它就是几乎处处 σ-代数，不完备时两步都严格。

#theorem[稠密坐标生成][设 $X$ 为第二可数局部紧空间，$Y$ 为第二可数正则空间，$S subset X$ 稠密。则 $"C"(X, Y)$ 上的 Borel σ-代数等于限制映射 $f mapsto f|_S$ 下乘积 σ-代数的拉回；特别地，$g : Z -> "C"(X, Y)$ 可测当且仅当对每个 $x in S$，$z mapsto g(z)(x)$ 可测。]

#proof[稠密性使每个坐标求值由 $S$ 上的取值确定，第二可数性保证所需生成元可数。]

于是存在可数稠密集生成该 σ-代数，$"C"([0, 1], bb(R))$ 可取有理数网格；稠密性不可去，仅由一点处求值生成的 σ-代数严格更粗。Polish 空间值可测函数列的逐点收敛点集可测，取可测回退值的极限函数亦可测。

子 σ-代数之间可赋予全变差伪度量 $d_mu(G_1, G_2)$，即两个方向上可测集之间对称差测度的最佳逼近之最大值。概率空间上它不超过 $1/2$，Rogge 不等式用它控制两个条件期望之差的 $L^2$ 范数。

乘积空间上由竖直与水平切片生成的张量积 σ-代数，其出射映射可测当且仅当分别可测。若单点可测，任意子集的对角线像都可测，故 $bb(R) times bb(R)$ 上它不可数生成且严格精于 Borel 乘积 σ-代数。函数空间上的柱状 σ-代数是乘积 σ-代数的拉回，由分离柱体生成，并给出柯里化的可测等价。

#theorem[Blackwell 原子定理][设 $(alpha, m_alpha)$ 为标准 Borel 空间，$m_1, m_2 <= m_alpha$ 为可数生成的子 σ-代数。若每个点关于两者的可测原子相同，则 $m_1 = m_2$。]

#proof[可数生成性使每个原子成为可数交；两个 σ-代数在原子上逐点一致，故可测集在每个原子上取常值。]

可测原子是包含该点的全部可测集之交，随 σ-代数精细化而缩小，并沿拉回与迹保持；子空间与几乎处处版本由此得到。可数生成性不可去：实直线上可数-余可数 σ-代数与 Borel σ-代数的原子都是单点。

称 $A subset X$ 为投影解析集，若它是某个标准 Borel 空间 $Z$ 上可测集 $B subset X times Z$ 的第一投影；补集为投影解析集者称为投影余解析集。在 Polish 空间上它恰为拓扑解析集，即 $X times bb(N)^bb(N)$ 中闭集的第一投影；在标准 Borel 空间上它对可数并、交、乘积及可测像封闭。Novikov 可数分离定理断言，可数个投影解析集若交为空，则可用交为空的可测超集分离；对偶地，可数个投影余解析集覆盖 $X$ 时可用可测子集收缩。由此得到 Souslin 定理：集合可测当且仅当它既投影解析又投影余解析；开集可测的 Hausdorff 空间中解析集亦满足分离结论。

函数称为上半解析，若其严格上水平集皆为投影解析集；下半解析对偶。它们对逐点最大、可数上确界、和及正可测倍乘封闭；实值函数可测当且仅当它既上半解析又下半解析。若 $A$ 投影解析且 $u$ 上半解析，则参数上确界 $x mapsto sup_(z in A) u(x, z)$ 仍上半解析。

集合称为泛可测，若它对每个有限测度零可测，等价地，对每个概率测度零可测。泛可测集构成 σ-代数 $cal(M)^u$，它是各有限测度下几乎处处 σ-代数的下确界，关于拉回封闭且幂等。开集可测的 Hausdorff 空间中解析集皆泛可测。

#theorem[泛可测与唯一扩张][设 $(X, cal(M))$ 为可测空间，$cal(M)^u$ 为其泛 σ-代数，$mu$ 为 $s$-有限测度。则 $mu$ 唯一地扩张为 $cal(M)^u$ 上的测度，且扩张诱导的外测度不变。]

#proof[扩张由完备化后截断得到；唯一性由单调类论证得到。]

实直线上泛 σ-代数严格介于 Borel σ-代数与离散 σ-代数之间。

== 测度的格结构、分解与表示

设 $X$ 为可测空间。测度全体按逐点序构成完备格，其交、并可由可测分割显式写出。

#definition[测度的交与并][
对测度 $mu$、$nu$ 及可测集 $A$，令
$ (mu and nu)(A) = op("inf")_(E) (mu(E inter A) + nu(A without E)) , quad (mu or nu)(A) = op("sup")_(E) (mu(E inter A) + nu(A without E)) $，
其中下确界与上确界取遍所有可测集 $E$。二者分别是 $mu$、$nu$ 在此格中的交与并，交的下确界还可把 $E$ 放宽为任意子集。
]

#lemma[模性与全变差][
对任意测度 $mu$、$nu$ 有 $ (mu and nu) + (mu or nu) = mu + nu $。若二者皆有限，则 $mu or nu = mu + nu$ 当且仅当它们互相奇异，并且全变差距离 $d(mu, nu)$ 满足 $ (mu or nu)(X) = (mu and nu)(X) + d(mu, nu) $。
]

#proof[在每个可测集上用分割公式比较两边的值即得模性；互相奇异的刻画与全变差恒等式则由有限测度的 Jordan 分解给出。]

格运算与密度相容：若 $rho$ 为参照测度，$f$、$g$ 为可测密度，则交、并分别对应密度 $f and g$ 与 $f or g$，并且在比较集 $lr(\{ x | f(x) <= g(x) \})$ 上同时取到。

#theorem[测度锥中的 Riesz 分解][
设 $mu$、$nu$、$sigma$ 为 $sigma$-有限测度且 $sigma <= mu + nu$，则存在 $sigma$-有限测度 $sigma_1 <= mu$ 与 $sigma_2 <= nu$，使 $sigma = sigma_1 + sigma_2$。
]

#proof[取同时控制三者的 $sigma$-有限测度作参照，把测度换成 Radon–Nikodym 密度，问题化为逐点分解；再用比较集上的截断得到两部分。]

对有限族逐项施行此论证，可得有限和形式的分解；若 $mu_1 + mu_2 = nu_1 + nu_2$ 且四个测度均有限，则存在四个有限测度同时按行、按列细分这两个分解。在 $sigma$-有限情形下，交对并、并对交都满足左分配律。

局部有限符号测度由其极小 Jordan 分解 $m = m^+ - m^-$ 表示，正、负变差互相奇异且在紧集上有限，这样的分解是唯一的。若 $m$ 关于正测度 $rho$ 绝对连续，则 $m$ 由其 Radon–Nikodym 导数唯一确定，相应的换元公式成立。

#theorem[Riesz–Markov–Kakutani 表示][
设 $X$ 为局部紧 Hausdorff 空间。$C_c(X, bb(R))$ 上在序区间上有界的线性泛函，恰为某个局部有限符号测度的积分；$C_0(X, bb(R))$ 上的连续线性泛函恰为有限符号 Radon 测度的积分，且这一对应保持范数。
]

#proof[正部与负部分别由正泛函的表示定理给出，二者互相奇异；范数恒等式由全变差的内正则性得到。]

有界 Lipschitz 函数 $f : X -> bb(R)$ 赋以范数 $ max(norm(f)_infinity, |f|_("Lip")) $ 后构成 Banach 空间，并在有界一致连续函数中一致稠密。有限符号测度关于它的对偶范数称为 Fortet–Mourier 范数：它不超过全变差范数，在正锥上与全变差范数相等，而全变差范数关于 Fortet–Mourier 拓扑下半连续。概率测度的重心由混合测度给出，它对弱拓扑连续。

称测度 $mu$ 无原子，如果每个正测度可测集都含有测度严格更小的正测度可测子集。无原子测度必为半有限测度；在标准 Borel 空间上，$sigma$-有限测度无原子当且仅当每个单点的测度都为零。

#theorem[Sierpiński 值域定理][
设 $mu$ 无原子，$E$ 为可测集，则 $lr(\{ mu(B) | B subset.eq E, B "可测" \}) = [0, mu(E)]$。
]

#proof[先取测度任意小的正测度子集，再以可数步截取并取极限。]

由此，每个 $sigma$-有限测度唯一地分解为纯原子部分与无原子部分之和。在标准 Borel 空间上，赋有总质量相同的正有限无原子测度的两个空间可测同构；一般地，任意无原子概率空间都支撑一个服从 $(0,1)$ 上 Lebesgue 分布的随机变量，并能把任何标准 Borel 概率测度实现为某个可测映射的像测度。

#theorem[集中紧性原理][
设 $E$ 为非空伪度量空间，$(nu_n)$ 为有限非负 Borel 测度序列且 $nu_n(E) -> L > 0$。令 $Q_n(r) = op("sup")_y nu_n(overline(B)(y, r))$ 为 Lévy 集中函数。则存在严格递增子列，沿此子列成立集中紧性三分法中的某一个结论；在紧性情形下，对任意 $gamma > 0$ 存在 $R$ 与 $k$ 使 $nu_(n_k)(overline(B)(x_k, R)) >= L - gamma$。
]

#proof[对集中函数沿半径作二分讨论，并利用总质量收敛到正极限。]

同一框架还给出若干具体工具。有限维实赋范空间上的加性 Haar 测度满足乘法型 Brunn–Minkowski 不等式 $ mu(A)^(1-theta) mu(B)^theta <= mu((1-theta) A + theta B) $，并由此得到开球膨胀的体积下界。欧氏球中沿单位向量方向宽度有界的集合，可由正交 Cavalieri 切片得到体积与条件测度的上界。有限测度族满足容斥原理与各阶 Bonferroni 截断不等式，而在指标集上取无圈图可得 Hunter–Worsley 型的并集上界。有向逆系统的柱集代数上的有限可加内容若可数可加，则延拓为逆极限测度，且各坐标投影保测。局部有界变差的 càdlàg 函数给出 Lebesgue–Stieltjes 积分及分部积分公式。

== 测度的分解、表示与紧性

设 $(X, Sigma)$ 为可测空间。称 $mu$ 为半有限的，若每个正测度可测集都含有正有限测度的可测子集；称可测集 $E$ 为纯无穷的，若 $mu(E) = infinity$ 且 $E$ 的可测子集只有零测度与无穷测度两种可能。每个测度都可加地分解为半有限部分与纯无穷部分之和，前者取有限测度可测子集的上确界。$sigma$-有限测度都是半有限的，实直线上的计数测度则半有限而不 $sigma$-有限。勒贝格型分解把测度写成绝对连续部分与奇异部分之和，参考测度零化单点时还可再分出原子部分。有限测度的半连续性——每个可测的参考零测集都严格小于全测度——等价于它与参考测度不互相奇异。矩形上的乘积内容可延拓为 Carathéodory 乘积测度，两个因子 $sigma$-有限时它与通常的乘积测度一致。

#definition[泛质量与泛测度][
设 $X$ 为诺特拓扑空间，$rho$ 为其上的有限 Borel 测度，$Z$ 为不可约闭子集。$Z$ 关于 $rho$ 的泛质量定义为
$ m_rho(Z) = op("inf") lr(\{ r in bb(R) | exists F, F subset Z and r = rho(Z without F) \}) $
其中 $F$ 取遍 $Z$ 的真闭子集。若 $Z$ 不能被可数多个真闭子集覆盖，则存在取值于 $\{0,1\}$ 的 Borel 概率测度 $nu_Z$，使对每个闭集 $F$ 有 $nu_Z(F) = 1$ 当且仅当 $Z subset.eq F$；若 $Z$ 可数可穷竭，则取 $nu_Z = 0$。
]

#theorem[诺特空间上有限 Borel 测度的分解][
设 $X$ 为诺特空间，$rho$ 为有限 Borel 测度。则
$ rho = sum_Z m_rho(Z) nu_Z $
且 $sum_Z m_rho(Z) = rho(X)$。此外，有限 Borel 测度序列若在闭集上一致收敛，则按全变差距离收敛。
]
#proof[把 $rho$ 限制在不可约闭集上并反复剥离真闭子集的质量，即得泛质量与泛测度；诺特性保证不可约闭集族上的求和可控，余项为零。全变差结论由闭集上一致收敛与全变差的闭集刻画得到。]

与分解相伴的是密度估计。记 $mu_f$ 为 $mu$ 沿可测自映射 $f : X -> X$ 的像测度。

#lemma[拟不变性与密度的双向界][
设 $mu$ 为 $sigma$-有限测度，$f$ 可测，且 $c mu <= mu_f <= C mu$，其中 $0 < c < infinity$、$C < infinity$。则 $mu$ 与 $mu_f$ 互相绝对连续，并且
$ c <= frac(d mu_f, d mu) <= C $
$mu$-几乎处处成立。反之，拟不变性连同密度的上下界可推出上述双向不等式。
]

#theorem[Riesz–Markov–Kakutani 表示][
设 $K$ 为紧 Hausdorff 空间。映射 $mu arrow.r.bar (f arrow.r.bar integral f dif mu)$ 是全变差赋范的 Borel 测度空间与 $C(K, bb(R))$ 的连续对偶之间的线性等距同构，并把正测度对应到在非负连续函数上取非负值的泛函。把 $L^1(mu)$ 中的 $g$ 送到带密度测度 $g mu$ 的嵌入也是等距的；当 $mu$ 零化单点时，Dirac 测度不在其像中。对局部紧第二可数 Hausdorff 空间，$C_0(X, E)$ 的连续对偶线性等距同构于有界变差向量测度空间。
]

#theorem[有限测度的逐点相对紧性][
设 $S$ 为可测空间上的有限测度族。$S$ 在按可测集取值收敛的逐点拓扑下相对紧，当且仅当它质量有界且沿任何递减至空集的可测集列一致衰减；此时每个逐点柯西序列都收敛于有限测度。若每个测度都绝对连续于有限测度 $kappa$，则上述条件又等价于其 Radon–Nikodym 密度在 $L^1(kappa)$ 中弱相对紧，也等价于这些密度的一致可积性。
]
#proof[充分性由紧集类上的有限交性质与对角线选取得到；必要性则用不衰减的递减列构造不收敛的子列。密度的等价刻画由逐集积分的连续性给出。]

弱拓扑一侧，全变差拓扑严格细于弱拓扑：实直线上 $delta_(1/(n+1))$ 弱收敛于 $delta_0$，而全变差距离恒为 $2$；但在有限离散空间上二者相同。总质量一致有界的 Borel 测度序列在局部紧第二可数 Hausdorff 空间上有弱星收敛子列，全变差沿这种收敛下半连续。给定连续规范函数 $psi >= 1$，$psi$-弱拓扑由 $psi$-有界连续函数的积分生成，可由距离
$ d_psi(mu, nu) = d(mu, nu) + abs(integral psi dif mu - integral psi dif nu) $
度量化，并在局部一致 $psi$-可积的集合上与相对弱拓扑重合。底空间为 Polish 空间时，有限测度空间在窄拓扑下是 Polish 空间，其 Giry 可测结构与 Borel 结构一致。

#proposition[有限原子矩表示与符号 Hausdorff 矩定理][
设 $Phi : X -> bb(R)^n$ 的各坐标都可积。则矩向量 $integral Phi dif mu$ 属于点值向量 $Phi(x)$ 的凸锥包，且存在不超过 $n$ 个点与严格正的权，使它是这些点值向量的正权组合。在 $[0,1]^n$ 上，多重指标序列 $s$ 是某个有限符号测度的矩序列，当且仅当相应的 Bernstein 系数 $ell^1$ 和对次数一致有界；此时表示测度唯一，其全变差范数等于这些 Bernstein 和的上确界。
]

测度代数把可测集按零测度对称差取商：可局部化测度的测度代数是完备布尔代数，而 $sigma$-有限性等价于半有限性加上可数链条件。带可数交性质的可测超滤子与取值于 $\{0,1\}$ 的概率测度一一对应，不存在自由超滤子这一性质由 Ulam 的可测基数刻画。在闭球有限的伪度量空间上，$tau$-可加性等价于具有满支撑。

== 有限可加测度、测度代数与实值可测基数

设 $(X, Sigma)$ 为可测空间。$X$ 上的#emph[有界荷]是一个实值集函数 $mu$：它在空集与不可测集上取 $0$，对不交的可测集可加，并且取值有界。全体有界荷记作 $"ba"(X, Sigma)$。对 $mu in "ba"(X, Sigma)$ 与可测集 $A$，令
$ mu^+(A) = op("sup")_(B subset.eq A) mu(B) $，
其中 $B$ 取遍可测集；再令 $mu^- = (-mu)^+$、$abs(mu) = mu^+ + mu^-$。

#theorem[Jordan 分解][设 $mu in "ba"(X, Sigma)$。则 $mu = mu^+ - mu^-$，且 $abs(mu) = mu^+ + mu^-$。以 $abs(mu)(X)$ 为范数，$"ba"(X, Sigma)$ 是 Banach 空间；按逐点序它还是 Banach 格，格运算由 Bochner–Phillips 公式给出。]
#proof[正变差的可加性由取并与取交验证，分解式再逐点作用到可测集上；全变差范数的完备性与格结构是标准的。]

若对任意两两不交的可测集列 $(A_n)_(n in bb(N))$ 有 $mu(union.big_(n) A_n) = sum_(n) mu(A_n)$，则称 $mu$ 可数可加，其全体构成闭子空间 $"ca"(X, Sigma)$。若被 $mu^+$ 或 $mu^-$ 控制的非负可数可加荷只能是 $0$，则称 $mu$ 纯有限可加，其全体记作 $"pfa"(X, Sigma)$。

#theorem[Yosida–Hewitt 分解][每个有界荷唯一地写成 $mu = mu_"ca" + mu_"pfa"$，其中 $mu_"ca" in "ca"(X, Sigma)$，$mu_"pfa" in "pfa"(X, Sigma)$；并且 $norm(mu) = norm(mu_"ca") + norm(mu_"pfa")$。]
#proof[分别对正负部分取其可数可加部分并作差，即得分解；两个分量在全变差格中正交，由此得到范数的可加性。]

有限测度与可数可加荷互相对应，一般情形即符号测度。

记 $B(X, Sigma)$ 为 $X$ 上一致有界的可测实函数按上确界范数构成的 Banach 代数，简单函数在其中稠密。每个有界荷 $mu$ 先在简单函数上积分再连续延拓，得到 $B(X, Sigma)$ 上的连续线性泛函 $f mapsto integral f dif mu$。

#theorem[Dunford–Schwartz 对偶][映射 $mu mapsto (f mapsto integral f dif mu)$ 是 $"ba"(X, Sigma)$ 与 $B(X, Sigma)$ 的连续对偶之间的线性等距同构。]
#proof[反向构造把泛函在可测集的示性函数上的取值作为集函数，由示性函数的可加性与泛函的有界性即得范数相等。]

设 $P$ 为 $X$ 上的有限可加 Markov 核，即每点 $x$ 处给定一个非负次概率荷 $P_x$，且 $x mapsto P_x(E)$ 可测。它诱导 $B(X, Sigma)$ 上的算子 $T$，由 $(T f)(x) = integral f dif P_x$ 给出，以及对偶算子 $A = T^*$，满足 $integral T f dif mu = integral f dif (A mu)$。

#theorem[Šidák 不变荷存在定理][非空可测空间上的每个有限可加 Markov 核都存在不变的有限可加概率荷 $mu$，即 $mu >= 0$、$mu(X) = 1$ 且 $A mu = mu$。若核可数可加，则不变荷的两个 Yosida–Hewitt 分量各自不变。]
#proof[在范数有界的荷中取轨道平均的弱\* 聚点；弱\* 紧性保证聚点存在，取极限即得不变性。]

设 $mu$ 为有限测度。测度代数 $cal(A)(mu)$ 是可测集模零测集所成的 Boolean 代数，配备 Fréchet–Nikodym 距离 $d(a, b) = mu(a triangle b)$，并成为完备 Boolean 代数；取补、对称差平移、二元并以及赋值 $a mapsto mu(a)$ 都是 $1$-Lipschitz 的。在可数链条件下，任意子集的上确界可由它的某个可数子集达到。

#theorem[测度代数的可分性][设 $mu$ 为有限测度。则 $cal(A)(mu)$ 可分当且仅当 $L^p(mu)$ 对 $1 <= p < infinity$ 可分，也当且仅当存在可数生成的子 $sigma$-代数 $Sigma_0$，使每个可测集与某个 $Sigma_0$-可测集只差零测集。特别地，可数生成可测空间上的有限测度具有可分的测度代数。]
#proof[可分性用可数生成子代数逼近任意可测集来刻画，而有限测度下 $L^p$ 的可分性由简单函数逼近得到。]

保测 Boolean 同态自动是单射，保测自同构是上述距离的等距映射。在非空标准 Borel 概率空间上，几乎处处可逆的保测点变换模零测集所成的群与保测自同构群典范同构，可数生成可测空间上的保测自同构群在弱拓扑下是 Polish 群。

称基数 $kappa$ 为实值可测的，如果在离散可测空间 $(kappa, cal(P)(kappa))$ 上存在一个在每个单点处取零的概率测度。称集合 $X$ 是 Ulam 不可测的，如果 $X$ 上每个在单点处取零的有限测度恒为零；这等价于 $abs(X)$ 不是实值可测的。

#theorem[Ulam 定理][没有不超过 $aleph_1$ 的实值可测基数。若 $kappa$ 不是实值可测的，则其后继也不是；若奇异基数 $kappa > aleph_0$ 之下没有实值可测基数，则 $kappa$ 也不是。若实值可测基数存在，则其中最小者弱不可达。]
#proof[后继情形用 Ulam 矩阵把集合分成几乎不交的块，奇异情形对 $kappa$ 以下的基数逐个应用后继结论；最小者的弱不可达性则由这两种情形推出。]

因此在 Ulam 不可测的离散空间上，每个有限测度都集中在可数支撑上，并可写成正质量单点处的 Dirac 测度的加权和。连续统假设下 $bb(R)$ 是 Ulam 不可测的；而 $[0, 1]$ 的 Borel 结构上的 Lebesgue 测度表明，这些结论不能脱离离散性。

对 $0 < l < s < m$，有 $L^p$ 范数的对数凸性
$ norm(f)_(L^s)^s <= norm(f)_(L^l)^(l (m - s)/(m - l)) norm(f)_(L^m)^(m (s - l)/(m - l)) $，
$m = infinity$ 时相应地变为 $norm(f)_(L^s) <= norm(f)_(L^l)^(l / s) norm(f)_(L^infinity)^((s - l) / s)$。在赋 Haar 测度的有限维实赋范空间上，局部可积函数的开球精确代表几乎处处等于原函数，几乎每点都是 Lebesgue 点。在单位超立方体 $[0, 1]^d$ 上，若有限 Borel 测度对每个与立方体相交的非空开集都赋正质量，则内缩角盒的测度有一致的正下界，限制在立方体上的 Lebesgue 测度即是这样的测度。熵正则化 Wasserstein 重心问题中，可容许的对偶势族是满足加权和为零条件的连续势对，重心目标变换自动满足该条件。

== 预测度的度量完备化与饱和超空间

设 $X$ 为集合，$Omega subset cal(P)(X)$ 为集合代数，即对补集和有限并封闭的子集族。$Omega$ 上的可加内容是映射 $m : Omega -> [0, infinity]$，满足 $m(emptyset) = 0$，并且对不交的 $A, B in Omega$ 有 $m(A union B) = m(A) + m(B)$。

#definition[可数可加与有限内容][称 $m$ 可数可加，若对 $Omega$ 中两两不交且并仍属于 $Omega$ 的序列 $(A_n)$，有 $m(union.big_n A_n) = sum_n m(A_n)$。若 $m(X) != infinity$，则称 $m$ 有限。]

#theorem[可数可加性的刻画][集合代数上的可加内容可数可加，当且仅当它是 $sigma$-次可加的。]
#proof[可数可加性直接给出 $sigma$-次可加性。反之，把可数并中的重叠部分逐层剥离成不交并，再用有限可加性与单调性逼近。]

由 $m$ 可诱导 $X$ 上的 Carathéodory 外测度 $m^*$，即对 $Omega$ 的可数覆盖取和的下确界。若 $m$ 是 $sigma$-次可加的，则 $m^*$ 在 $Omega$ 上与 $m$ 一致；此时 Carathéodory 可测集构成 $sigma$-代数，$m^*$ 在其上给出测度 $\hat m$，且仍与 $m$ 在 $Omega$ 上一致。

当 $m$ 有限时，可以在 $Omega$ 上取实值对称差伪度量。

#theorem[Fréchet–Nikodym 伪度量][设 $m$ 有限。对 $A, B in Omega$ 令 $d_m(A, B) = m(A triangle B)$，取其实数值。则 $d_m$ 是 $Omega$ 上的伪度量，$Omega$ 按包含关系成为布尔代数；取补是等距映射，二元并是 $2$-Lipschitz 的，质量映射 $A mapsto m(A)$ 是 $1$-Lipschitz 的。]
#proof[对称差满足三角不等式，其余性质由 $m$ 的有限可加性直接得到。二元并的界由联合估计 $d_m(A_1 union A_2, A_3 union A_4) <= d_m(A_1, A_3) + d_m(A_2, A_4)$ 给出。]

记 $overline(Omega)$ 为 $Omega$ 关于 $d_m$ 的 Hausdorff 完备化。布尔运算与序关系由连续延拓提升到 $overline(Omega)$ 上，使其仍为布尔代数；取补仍是等距映射，二元并与对称差都是 $2$-Lipschitz 的。

#theorem[延拓赋值][实值质量映射一致连续，故唯一延拓为 $overline(m) : overline(Omega) -> bb(R)$，并由此给出 $[0, infinity]$-值赋值。它是 $1$-Lipschitz 的，等于到零元的距离，并满足 $overline(m)(E) = 0 <=> E = bot$、模律 $overline(m)(E union F) + overline(m)(E inter F) = overline(m)(E) + overline(m)(F)$，以及对有限不交并的有限可加性；距离与赋值满足 $bar(d)(E, F) = overline(m)(E triangle F)$。]

完备化还有一种由集合直接给出的描述。

#definition[Cauchy 逼近闭包][设 $m$ 有限。定义 $tilde(S)$ 为所有满足如下条件的子集 $S subset X$ 构成的族：存在 $Omega$ 中的 Cauchy 序列 $(B_n)$，使 $m^*(B_n triangle S) -> 0$。]

#theorem[Carathéodory 等价][设 $m$ 有限且 $sigma$-次可加。则 $tilde(S)$ 是集合代数；子集 $S$ 属于 $tilde(S)$ 当且仅当 $S$ 是 Carathéodory 可测的，并且此时 $m(B_n) -> m^*(S)$。]

#theorem[与测度代数的等距同构][设 $m$ 为集合代数 $Omega$ 上有限且 $sigma$-次可加的可加内容，$\hat m$ 为相应的 Carathéodory 测度。则存在等距等价 $Phi : overline(Omega) -> cal(M)(hat m)$，它同时是布尔代数的序同构，并保持赋值，即 $\hat m(Phi(E)) = overline(m)(E)$。特别地，$overline(Omega)$ 是完备布尔代数，$overline(m)$ 对可数不交族可数可加，任意上确界被 $Phi$ 保持。]
#proof[把 $overline(Omega)$ 的元素用 Cauchy 序列表示，并将序列的极限集送入测度代数；外测度为零的对称差给出同一类，故映射良定义。等距性与赋值保持性来自 $bar(d)(E, F) = overline(m)(E triangle F)$ 以及 $m^*$ 在 $Omega$ 上与 $m$ 一致；满射性来自每个可测集都可由 $Omega$ 的 Cauchy 序列逼近。]

将 Cauchy 逼近闭包模去 $m^*$-零对称差所得的商，与 $overline(Omega)$ 等距且序同构，因此也与测度代数同构；可数并可由对角 Cauchy 序列显式构造。以限制在 $[0, 1]$ 上的 Lebesgue 测度为例，相应的完备化正是其测度代数。

另一条线索是测度取值的几何实现。设 $X$ 为拓扑空间。

#definition[饱和超空间][非空紧集 $A subset X times [0, 1]$ 称为饱和的，若 $A$ 与 $X times \{1\}$ 相交、包含 $X times \{0\}$，并且沿每条竖直纤维向下封闭。全体饱和非空紧集记为 $bar(M)(X)$，赋予 Vietoris 子空间拓扑与 Hausdorff 距离。]

#theorem[饱和超空间的性质][若 $X$ 为 Hausdorff 空间，则饱和非空紧集在 Vietoris 拓扑中闭；若 $X$ 紧且 Hausdorff，则 $bar(M)(X)$ 紧。其度量即 $X times [0, 1]$ 上的 Hausdorff 距离，当 $X$ 为完备度量空间时 $bar(M)(X)$ 完备。]
#proof[两个端点条件与向下封闭性都是闭条件，故取极限仍保持。紧性由非空紧集空间在 $X times [0, 1]$ 紧时紧得到。]

连续映射 $f : X -> Y$（$Y$ 紧）诱导推前 $bar(M)(f)$，由此得到紧 Hausdorff 空间范畴上的自函子。连续 $T$-范数给出作用 $r ast A = lr(\{ (x, T(r, t)) | (x, t) in A \})$；它保持饱和性，关于 $(r, A)$ 联合连续，并使有限加权上确界连续依赖于各族。

#theorem[Hausdorff 投影界][设 $X$ 有界，$A, B subset X times Y$ 为非空紧集，且二者到 $Y$ 的投影相同。则在 $X times Y$ 的上确界度量下，它们的 Hausdorff 距离不超过 $op("diam")(X)$。特别地，$bar(M)(X)$ 中任意两个元素的距离不超过 $op("diam")(X)$。]

支撑在单点 $x_0$ 上的饱和集 $({x_0} times [0, 1]) union (X times {0})$ 对应 Dirac 型的星测度。饱和性中的三个条件缺一不可：两点集 ${(0, 0), (0, 1)}$ 不是饱和的，而满足两个端点条件的紧集仍可能因缺少某个中间点而失败。

== 最优传输的离散结构与经验逼近

设 $X$ 为度量空间，记 $cal(P)_"fin"(X)$ 为 $X$ 上有限支撑概率测度的全体。对 $0 < p < infinity$，概率测度 $mu$ 与 $nu$ 的 $p$-Wasserstein 距离是在所有耦合上取的下确界
$ W_p(mu, nu) = inf_pi (integral_(X times X) d(x, y)^p dif pi)^(1/p) $。
若 $mu = sum_i w_i delta_(x_i)$ 而 $nu = sum_j v_j delta_(y_j)$，则耦合可以用矩阵刻画。

#definition[离散耦合][设 $w = (w_i)_(i in I)$ 与 $v = (v_j)_(j in J)$ 是有限指标集上的权向量，即各分量非负且总和为 $1$。非负矩阵 $W = (W_(i j))$ 称为 $w$ 与 $v$ 的 #emph[离散耦合]，若对每个 $i$ 有 $sum_j W_(i j) = w_i$，对每个 $j$ 有 $sum_i W_(i j) = v_j$。]

每个这样的矩阵给出耦合 $sum_(i, j) W_(i j) delta_((x_i, y_j))$，反之有限支撑测度之间的任何耦合都由某个离散耦合矩阵实现。这类矩阵构成传输多面体，它在有限维空间中紧，所以 $W_p^p$ 的下确界总由某个离散耦合达到。

把总质量为零的有限支撑符号测度记作 $cal(F)_0(X)$，并赋予 Arens–Eells 范数 $norm(eta) = sup_f abs(integral f dif eta)$，其中 $f$ 取遍 $X$ 上所有 $1$-Lipschitz 函数。

#theorem[有限支撑的 Kantorovich–Rubinstein 对偶][设 $mu, nu in cal(P)_"fin"(X)$。则 $W_1(mu, nu) = norm(mu - nu)$。特别地，固定基点 $x_0$ 后，把 $mu$ 送到 $mu - delta_(x_0)$ 的映射是到 $cal(F)_0(X)$ 的等距嵌入，其像为凸集。]

#proof[任一耦合与任一 $1$-Lipschitz 函数给出 $norm(mu - nu) <= W_1(mu, nu)$；反向不等式在有限支撑上对逐点 Lipschitz 延拓取极值即得。]

在实赋范空间上，线性期望 $sum_x mu(x) x$ 是关于 $W_1$ 的 $1$-Lipschitz 重心。

对 $N$ 个点 $x_1, dots, x_N in X$，其经验测度为 $frac(1, N) sum_(i=1)^N delta_(x_i)$。

#lemma[Birkhoff–von Neumann 经验匹配][设 $N >= 1$，$x_1, dots, x_N$ 与 $y_1, dots, y_N$ 为 $X$ 中的点。则
$ W_2^2(frac(1, N) sum_(i=1)^N delta_(x_i), frac(1, N) sum_(i=1)^N delta_(y_i)) = min_(sigma in S_N) frac(1, N) sum_(i=1)^N d(x_i, y_(sigma(i)))^2 $，
其中 $S_N$ 是 $N$ 元置换群；将 $d^2$ 换成 $d$ 得到 $W_1$ 的相应公式。]

#proof[经验测度之间的耦合矩阵是双随机矩阵，Birkhoff–von Neumann 定理把它写成置换矩阵的凸组合，而线性代价在顶点处取到极小。]

在配置空间上取平方可和的乘积度量并按 $N^(-1/2)$ 归一化，所得距离具有张量化性质：$N$ 重乘积测度之间的归一化距离恰为 $W_2(mu, nu)$。

#theorem[经验测度的确定性逼近][设 $X$ 为可分伪度量空间且开集可测，$0 < p < infinity$。则每个具有有限 $p$ 阶矩的概率测度都是一列经验测度在 $W_p$ 下的极限。若 $X$ 为第二可数的标准 Borel 空间且 $1 <= p < infinity$，则该逼近在 $p$-Wasserstein 空间中成立。]

#proof[取直径趋于零的可数有限划分，把每个胞腔中的测度替换为该胞腔内一点处的原子测度，误差由胞腔直径控制。]

#theorem[紧底空间上的拓扑与一致收敛][设 $X$ 为紧度量空间，$1 <= p < infinity$。则 $p$-Wasserstein 空间与赋弱拓扑的全体 Borel 概率测度同胚，因而是紧的，并且 $W_p$-收敛等价于弱收敛。在闭球紧的赋范空间上，对由矩约束给出的矩球以及任意 $eta > 0$，存在 $N$，使一切 $n >= N$ 的 $n$ 点经验测度与球中任一概率测度之间的期望 $W_1$ 误差都不超过 $eta$。]

若概率测度具有轻尾，即某个拉伸指数矩有限，则经验 $W_p$ 偏差满足拉伸指数集中；当尾指数不小于 $p$ 时得到真正的指数衰减。

#corollary[无穷阶的障碍][在 $bb(R)$ 上，$frac(1, 2) delta_0 + frac(1, 2) delta_1$ 在 $W_infinity$ 度量下不能由任何确定性点列的经验测度逼近，因此经验逼近定理中 $p < infinity$ 的限制不可去掉。]

在绝对连续一侧，最优耦合由凸势刻画：若有限维实内积空间上的概率测度 $mu$ 在所有 Lipschitz 图像上为零（例如 $mu$ 关于 Haar 测度绝对连续，或 $mu$ 是指数高于余维一的 Ahlfors 正则测度），则二次代价的最优耦合唯一，并集中在某个凸函数的梯度图像上。相应的位移 $T(x) - x$ 属于由光滑紧支撑函数的梯度在 $L^2(mu)$ 中的闭包所定义的 Wasserstein 切空间，并与所有无散向量场正交。沿连续性方程的绝对连续曲线，最小范数的切速度给出位移的一阶展开。熵正则化的 Schrödinger 势在零噪声极限下收敛到具有 $C^(1,1)$ 正则性的 Brenier 势，并给出协方差收缩估计。

== 最优传输的对偶、唯一性与定量估计

设 $X$ 与 $Y$ 为 Polish 伪度量空间，$cal(P)(X)$ 为 $X$ 上 Borel 概率测度全体。对非负下半连续代价 $c : X times Y -> [0, infinity]$，最优传输问题是在给定边缘的耦合上极小化积分代价。

#definition[传输代价与 Wasserstein 距离][
  记 $"Cpl"(mu, nu)$ 为边缘分别为 $mu$ 与 $nu$ 的耦合全体，传输代价为
  $ cal(T)_c (mu, nu) = inf_(pi in "Cpl"(mu, nu)) integral c(z) dif pi(z) $。
  取 $c(x, y) = d(x, y)^p$ 并在具有有限 $p$ 阶矩的概率测度上取 $p$ 次根，即得 $p$-Wasserstein 距离 $W_p$。
]

对偶是这一结构的核心。$p = 1$ 时 Kantorovich–Rubinstein 公式把 $W_1$ 写成 Lipschitz 函数期望差的上确界；在 Polish 假设下该上确界可达。

#theorem[Polish 空间上的 Kantorovich 对偶][
  设 $1 <= p < infinity$，$mu, nu in cal(P)(X)$ 具有有限 $p$ 阶矩。则
  $ W_p(mu, nu)^p = sup_(f, g) lr(( integral f dif mu + integral g dif nu )) $，
  其中上确界取遍所有满足 $f(x) + g(y) <= d(x, y)^p$ 的全局 Lipschitz 势对。特别地，存在 $1$-Lipschitz 函数 $f$ 使 $W_1(mu, nu) = integral f dif mu - integral f dif nu$；若 $pi$ 是最优耦合，则 $f(x) - f(y) = d(x, y)$ 在 $pi$ 几乎处处成立，且当 $mu != nu$ 时 $f$ 的 Lipschitz 半范数恰为 $1$。
]
#proof[
  有界连续势的 Polish 对偶给出等式，而代价 $d^p$ 的共轭势保持 Lipschitz 正则性，故上确界可限制在 Lipschitz 势对上；紧性与下半连续性保证可达，互补松弛由等号条件积分得到。
]

一维情形可以显式求解。记 $F_mu$ 为 $mu$ 的分布函数，$Q_nu$ 为 $nu$ 的分位函数，复合 $Q_nu compose F_mu$ 给出单调非减的传输映射。

#theorem[一维单调耦合的唯一性][
  设 $mu, nu in cal(P)(bb(R))$，$1 < p < infinity$，且 $p$ 次幂代价的传输代价有限。则由分位函数构造的单调耦合是唯一的 $W_p$-最优耦合。更一般地，对连续非负严格凸函数 $h$，位移代价 $h(x - y)$ 的最优耦合唯一；任何支撑在序链上的耦合都与单调耦合相等。
]
#proof[
  下闭象限上的质量由两个边缘唯一确定，故链支撑耦合只能是单调耦合；严格凸性排除其余最优解。指数 $p = 1$ 时唯一性失效，紧支撑的两点测度即可给出反例。
]

经验测度的收敛速率由二进分解给出。

#theorem[经验测度的非渐近收敛速率][
  设 $mu$ 为 $bb(R)^d$ 上具有有限 $q$ 阶矩的 Borel 概率测度，$q > 1$，并排除临界指数：$d <= 2$ 时 $q != 2$，$d > 2$ 时 $q != d/(d-1)$。则存在只依赖于 $d$ 与 $q$ 的常数 $C > 0$，使对每个 $n >= 1$，
  $ bb(E)[W_1(mu, hat(mu)_n)] <= C r_(d, q)(n) $，
  其中 $d = 1$ 时 $r_(d, q)(n) = n^(-1/2) + n^(-(q-1)/q)$，$d = 2$ 时多出因子 $log(1+n)$，其余维数由同一率函数给出。
]
#proof[
  将 Kantorovich–Rubinstein 对偶限制在二进 Haar 函数上，在二进环与各分辨率上求和；环上质量由矩条件控制，经验频率的偏差由乘积测度下的二项 $L^1$ 估计给出，重级数求和即得率函数。
]

熵正则化使问题严格凸化。固定温度 $epsilon > 0$，以 $cal(T)_epsilon (mu, nu)$ 记加入相对熵惩罚后的传输代价，$S_epsilon$ 记相应的 Sinkhorn 散度。

#theorem[熵正则传输的拉回不变性与收缩][
  设 $f$ 与 $g$ 可测，$epsilon != 0$。则把代价与势沿 $f$ 与 $g$ 拉回所得的熵传输代价，等于把边缘沿 $f$ 与 $g$ 前推所得的熵传输代价，Sinkhorn 散度同样如此。若 $c_1 <= a c_2$ 且 $a < infinity$，则相应代价之比不超过 $max(a, 1)$。若 $f$ 为 $K$-Lipschitz，则 $p$ 次幂代价的熵传输以 $max(K^p, 1)$ 为因子收缩，二次代价时指数为 $2$，且该常数在 $0 < K < 1$ 时是尖锐的。
]
#proof[
  耦合沿 $f$ 与 $g$ 的前推与拉回互为逆运算，相对熵在确定性前推下不变；收缩估计由代价的逐点比较与 $max(a, 1)$ 的单调性得到，尖锐性由 $bb(R)$ 上 $delta_0$ 与 $delta_1$ 在伸缩映射下的直接计算给出。
]

二次代价在椭圆分布族上可以精确计算。以 $cal(N)(m, Sigma)$ 记均值 $m$、协方差 $Sigma$ 的多元高斯分布，$Sigma$ 允许退化。

#corollary[高斯分布的二次代价与 Gelbrich 下界][
  对任意具有有限二阶矩的概率测度 $mu, nu$，
  $ W_2(mu, nu)^2 >= norm(m_mu - m_nu)^2 + op("tr")lr(( Sigma_mu + Sigma_nu - 2 (Sigma_mu^(1/2) Sigma_nu Sigma_mu^(1/2))^(1/2) )) $；
  当 $mu$ 与 $nu$ 为高斯分布时等号成立。
]
#proof[
  耦合的联合协方差矩阵分块半正定，交叉协方差的迹以 Bures 平方根的迹为上界；高斯情形由正交 Procrustes 最优耦合取到等号。
]

上述结论还有若干自然的延伸。若 $E$ 为真赋范空间，$1 <= p_1 < p_2 < infinity$，则二阶矩不超过给定界的测度在 $cal(P)_(p_1)(E)$ 中相对紧，而 $p_1 = p_2$ 时该结论失效。二次 Wasserstein 重心在可分 Hilbert 空间上由成对代价的多边缘问题刻画，并在平移与正定仿射前推下等变，两点重心即测地插值。有限支撑测度上的 $W_1$ 由置换匹配达到，分数边缘的最优耦合可取为同一分数阶。测度值映射的最优耦合的可测选择、Markov 核混合下 $W_p$ 的凸性，以及 Arens–Eells 空间与尖点 Lipschitz 函数空间的对偶，也在同一框架内成立。条件的必要性由反例说明：$bb(R)$ 上测度列 $(1 - 1/(n+1)) delta_0 + (n+1)^(-1) delta_(sqrt(n+1))$ 弱收敛到 $delta_0$ 且一阶矩收敛，但二阶矩与 $W_2$ 距离均不收敛。

== 最优传输的舍入、量化与对偶

设 $I$、$K$ 为有限指标集，$r : I -> bb(R)$、$c : K -> bb(R)$ 为非负边际，且二者总质量相等。对 $I times K$ 上的实矩阵 $C$ 与 $P$，运输代价是逐项配对 $lr(chevron.l C, P chevron.r) = sum_(i,j) C_(i j) P_(i j)$。

#definition[传输多面体与对偶可行对][
传输多面体 $cal(P)(r, c)$ 是行和为 $r$、列和为 $c$ 的非负矩阵之集；它非空当且仅当两边际总质量相等。势对 $(f, g)$ 称为对偶可行的，若对一切 $i in I$、$j in K$ 有 $f_i + g_j <= C_(i j)$。
]

#theorem[离散 Kantorovich 对偶][
设 $r$、$c$ 非负且总质量相等（总质量为零亦可）。则运输代价在 $cal(P)(r, c)$ 上取到最小值，且
$ min_(P in cal(P)(r, c)) lr(chevron.l C, P chevron.r) = max_(f + g <= C) lr(( sum_i r_i f_i + sum_j c_j g_j )) $。
]
#proof[对偶可行对逐项给出下界，弱对偶由此成立；有限维线性规划的原问题与对偶问题同时可达，取最优计划与最优势即得等式。]

近似计划往往不满足边际约束。舍入算法分三步：先按行截断，使第 $i$ 行的和不超过 $r_i$；再按列截断；最后把剩余的行列亏量按比例补回。

#theorem[舍入的可行性与误差][
设 $P >= 0$，并记其舍入为 $hat(P)$。若 $r$、$c$ 非负且总质量相等，则 $hat(P) in cal(P)(r, c)$，且
$ sum_(i,j) abs(P_(i j) - hat(P)_(i j)) <= sum_i abs(sum_j P_(i j) - r_i) + 2 sum_j abs(sum_i P_(i j) - c_j) $。
于是对任意矩阵 $W$，配对的改变量不超过 $norm(W)_(infinity)$ 乘以上式右端；只修补一侧边际时，同类估计以 $C$ 的振幅为常数。
]
#proof[截断只缩小各行与各列的和，故非负性保持；亏量按比例分配后边际恰好补齐，逐项比较即得 $ell^1$ 估计。]

有限可测划分给出另一种离散化：设 $lr(\{ Q_i \})$ 是几乎处处覆盖 $mu$ 的两两不交可测族，$c_i$ 为代表点，则量化测度为 $sum_i mu(Q_i) delta_(c_i)$，把每个胞腔整体搬到其中心的图耦合是它与 $mu$ 的耦合。若每个胞腔到其中心的距离不超过 $delta$，则 $W_2(mu, mu')^2 <= delta^2$。在欧氏空间中可取 Voronoi 胞腔，此时量化是最优的。

#theorem[Voronoi 量化的最优性][
设 $S$ 为有限生成元集，$mu$ 支撑在可测集 $Omega$ 上，$mu_S$ 为按 Voronoi 胞腔分配质量所得的量化测度。则对 $0 < p < infinity$ 有
$ W_p(mu, mu_S)^p = integral_Omega op("dist")(x, S)^p dif mu $，
且 $mu_S$ 在一切由 $S$ 承载的测度中使 $W_p(mu, nu)$ 最小。
]
#proof[每个点归入最近的生成元，胞腔内的质量整体搬到该生成元，所得耦合给出上界；由 $S$ 承载的任意测度都给出逐点下界，两者相等。]

在连续情形，对偶由 Lipschitz 势刻画。

#theorem[Kantorovich–Rubinstein 对偶的可达性][
设 $X$ 为波兰伪度量 Borel 空间，$mu$、$nu$ 为一阶矩有限的概率测度。则
$ W_1(mu, nu) = sup_f lr(( integral f dif mu - integral f dif nu )) $，
其中 $f$ 取遍 $1$-Lipschitz 实函数，且上确界可以取到；还可要求 $f$ 在任意给定基点处为零，或只要求 $f$ 在 $(mu + nu)$ 的支集上 Lipschitz。
]
#proof[在支集上 Lipschitz 的势可延拓到全空间并保持常数，故归结为整体情形；紧性给出极值势，而减去基点处的值不改变积分之差。]

对符号测度，符号代价定义为正负部交叉组合的普通 Wasserstein 距离。总质量相等且各部一阶矩有限时，它等于差测度正负部之间的 $W_1$，并满足三角不等式；对 $p > 1$ 三角不等式失效。舍去公共部分不会减小距离。对不平衡传输，代价为运输代价加上与质量亏量成正比的惩罚 $lambda$；下半连续代价的原问题在波兰空间上可达，并有相应的强对偶，两点之间的值为 $min(c(x, y), 2 lambda)$。

#definition[切片距离][
设 $Phi : Theta -> X -> Z$ 联合可测，$sigma$ 为 $Theta$ 上的概率测度，记 $mu_theta$、$nu_theta$ 为 $mu$、$nu$ 沿 $Phi_theta$ 的推前。切片距离是函数 $theta |-> W_p(mu_theta, nu_theta)$ 在 $L^p(sigma)$ 中的范数。实半赋范空间上的最大切片距离是 $sup_(norm(ell) <= 1) W_p(mu_ell, nu_ell)$，其中 $mu_ell$、$nu_ell$ 是沿连续线性泛函 $ell$ 的推前。
]

#theorem[切片距离的分离性与比较][
在可分实 Banach 空间上，对任意 $p != 0$ 与有限 Borel 测度 $mu$、$nu$，最大切片距离为零当且仅当 $mu = nu$。在有限维实内积空间上，以单位球面上的均匀测度作切片时，切片距离对线性等距同构不变，且对 $0 < p$ 有 $"SW"_p(mu, nu) <= kappa_(d,p) W_p(mu, nu)$，其中 $kappa_(d,p)$ 是球面上各向同性的 $p$ 阶绝对矩常数。
]
#proof[分离性由 Cramér–Wold 定理给出；等距同构把单位球面映到单位球面并保持均匀测度，故切片距离不变；比较不等式由一维平移恒等式与球面矩公式逐方向积分得到。]

投影可能丢失信息：沿单一坐标投影的切片距离可以为零，而最大切片距离仍为正。其余结果给出稳定性与集中性：Wasserstein 距离可由全变差控制，且两点情形取等号；一维上 $W_2$ 经符号平方映射化归为 $W_1$，并由此得到经验测度的非渐近集中不等式；Strassen 定理给出闭加厚条件下的耦合存在性，并精确刻画 Prokhorov 距离；沿 Lipschitz 向量场的流保持有界支集与绝对连续性，并以 Grönwall 型估计控制推前测度的距离；绝对连续曲线的最小范数切速度场存在且唯一。

== 弱最优传输、重心凸序对偶与非平衡传输

设 $(X, Sigma_X)$ 与 $(Y, Sigma_Y)$ 为可测空间。弱最优传输以弱费用泛函 $C(x, p)$ 代替经典的点对点费用，其中 $p$ 是 $Y$ 上的测度，而 $C$ 取值于 $[0, infinity]$。

#definition[弱传输费用][对 $X$ 上的测度 $mu$ 与 $Y$ 上的测度 $nu$，令
$ cal(V)_C (mu, nu) = inf_kappa integral_X C(x, kappa_x) dif mu(x), $
其中下确界取遍所有把 $mu$ 推前为 $nu$ 的马尔可夫核 $kappa : X arrow.r Y$。若不存在这样的核（例如 $mu(X) != nu(Y)$），则该费用等于 $infinity$。]

给定势函数 $psi : Y arrow.r bb(R)$，其弱 $C$-变换为
$ psi^C (x) = inf_p lr(( C(x, p) - integral_Y psi dif p )), $
其中 $p$ 取遍使 $psi$ 可积的概率测度。逐点对偶容许性可以完全刻画：实数 $r$ 满足 $r <= psi^C (x)$ 当且仅当对每个概率测度 $p$ 都有
$ ( r + integral_Y psi dif p )_+ <= C(x, p). $
费用泛函的逐点控制保持弱传输费用的相应不等式。可测映射 $T : X arrow.r Y$ 的 Dirac 核给出上界 $cal(V)_C (mu, nu) <= integral_X C(x, delta_(T(x))) dif mu(x)$，其中 $nu$ 是 $mu$ 在 $T$ 下的像；若 $C(x, delta_x) = 0$ 对 $mu$-几乎处处的 $x$ 成立，则 $cal(V)_C (mu, mu) = 0$。当 $Y$ 为非空标准 Borel 空间且 $mu$ 有限时，$cal(V)_C$ 也可写成对耦合取下确界的形式。

对乘积可测的费用 $c : X times Y arrow.r [0, infinity]$，取线性泛函 $C_c (x, p) = integral_Y c(x, y) dif p(y)$。此时经典 Kantorovich 费用满足 $cal(T)_c (mu, nu) <= cal(V)_(C_c) (mu, nu)$；若 $Y$ 非空标准 Borel 且 $mu$ 有限，则等号成立。

#theorem[弱 Kantorovich 对偶不等式][设 $phi in L^1 (mu)$、$psi in L^1 (nu)$，且对每个 $x$ 与每个概率测度 $p$ 都有 $phi(x) + integral_Y psi dif p <= C(x, p)$，等价地 $phi(x) <= psi^C (x)$。则
$ integral_X phi dif mu + integral_Y psi dif nu <= cal(V)_C (mu, nu). $]

#proof[把逐点假设用于任一容许核 $kappa$ 的取值 $kappa_x$，对 $mu$ 积分，再用 Fubini 定理与 $psi$ 的可积性。]

设 $E$ 为实赋范空间。对非负函数 $theta : E arrow.r [0, infinity]$，重心弱费用定义为 $B_theta (x, p) = theta (x - integral_E y dif p(y))$，若恒等函数对 $p$ 不可积则取 $infinity$。测度 $nu$ 的中心化马尔可夫膨胀是指一对 $(eta, delta)$，其中 $eta$ 是 $E$ 上的概率测度，$delta$ 是马尔可夫核，使 $delta$ 把 $eta$ 推前为 $nu$，且 $integral_E y dif delta_x (y) = x$ 对 $eta$-几乎处处的 $x$ 成立。

#theorem[重心投影定理][设 $E$ 为可分实 Banach 空间，$mu$ 为 Borel 概率测度，$nu$ 为使恒等函数可积的 Borel 测度。则
$ cal(V)_(B_theta) (mu, nu) = inf_((eta, delta) in cal(D)(nu)) integral_E integral_E theta(x - y) dif delta_x (y) dif mu(x). $]

#proof[一个方向由对每个核作重心分解得到；反向依赖可分性下可测选择的存在性。]

条件 Jensen 不等式把重心弱费用与同一凸函数给出的经典 Kantorovich 费用联系起来。取 $theta(z) = norm(z)^2$ 时，可分实 Hilbert 空间上的条件方差分解把 $integral integral norm(x - y)^2 dif delta_x (y) dif mu(x)$ 拆成重心偏差项与核内方差项之和。

#theorem[Dobrushin 最大耦合][设 $mu$、$nu$ 为 $X$ 上质量相等的有限测度，离散 Hamming 费用 $h$ 在 $X times X$ 的对角线上取 $0$、其余取 $1$。存在耦合 $pi$ 使
$ 2 integral h dif pi = norm(mu - nu)_("TV"), $
并且 $pi$ 对费用 $h$ 是最优的。]

#proof[由 Jordan 分解的格运算，$mu$ 与 $nu$ 的交 $mu and nu$ 等于 $mu$ 减去 $mu - nu$ 的正部；据此构造的耦合与全变差的逐点公式吻合。]

若费用 $c$ 在对角线上为零且有有限上界 $M$，则等质量有限测度满足 $2 cal(T)_c (mu, nu) <= M norm(mu - nu)_("TV")$；在距离可测的扩张伪度量空间上，若对角线的直径有界 $D$，则 $2 W_1 (mu, nu) <= D norm(mu - nu)_("TV")$。

#definition[非平衡传输费用][称 $pi$ 为 $(mu, nu)$ 的次耦合，若它的两个边缘分别被 $mu$ 与 $nu$ 控制。给定费用 $c$ 与惩罚系数 $lambda$，令
$ U_(c, lambda) (mu, nu) = inf_pi lr(( integral c dif pi + lambda lr(( (mu(X) - pi(X times Y)) + (nu(Y) - pi(X times Y)) )) )), $
其中下确界取遍所有次耦合 $pi$。]

#theorem[截断费用恒等式][设 $c$ 可测，$mu$、$nu$ 为质量相等的有限测度。则对每个 $lambda in [0, infinity]$，
$ U_(c, lambda) (mu, nu) = cal(T)_(min(c, 2 lambda)) (mu, nu). $]

#proof[把次耦合缺失的质量沿对角线补回成平衡耦合，再逐点比较两侧的费用。]

等质量时，$U_(c, lambda)$ 也等于部分传输费用加 $2 lambda epsilon$ 对 $epsilon <= mu(X)$ 取下确界；若 $c(x, x) = 0$，则 $U_(c, lambda) (mu, nu) <= lambda norm(mu - nu)_("TV")$。在标准 Borel 扩张伪度量空间上它满足三角不等式；当 $0 < lambda < infinity$ 时，它在概率测度上度量弱收敛；在 Polish 度量空间上，$U_(d, lambda) (mu, nu) = 0$ 当且仅当 $mu = nu$。质量不等时它与经典费用可以相差悬殊：实直线上存在 $cal(T)_d = infinity$ 而 $U_(d, 1) = 1$ 的情形。

对可测非负权函数 $f$ 与符号测度 $eta$，加权 $f$-变差范数定义为
$ norm(eta)_f = sup_g abs(integral g dif eta), $
其中 $g$ 取遍满足 $abs(g) <= f$ 的可测函数。由 Hahn–Jordan 分解，它等于 $integral_E f dif abs(eta)$，在 $f$ 可积时即为通常的 Bochner 积分。把它用于 $eta = mu - nu$ 得到有限测度间的加权 $f$-变差距离；它满足三角不等式，权取常数 $1$ 时退化为全变差距离。

一般 $L^p$-Wasserstein 距离对每个 $p in (0, infinity)$ 定义为
$ W_p (mu, nu) = lr(( inf_(pi in cal(P)(mu, nu)) integral d(x, y)^p dif pi ))^(1 / max(p, 1)). $
当 $p >= 1$ 且距离联合可测时，它与通常的 $L^p$-Wasserstein 距离一致；当 $p <= 1$ 时，它就是费用 $d^p$ 的原始传输费用。借助 Dobrushin 最大耦合可得，若 $mu$、$nu$ 等质量且 $d(x, x_0)^p$ 对 $abs(mu - nu)$ 可积，则
$ W_p (mu, nu)^(max(p, 1)) <= 2^(max(p, 1) - 1) integral d(x, x_0)^p dif abs(mu - nu) (x). $
常数在 $p >= 1$ 时是精确的：实直线上取 $delta_1$、$delta_(-1)$ 与 $x_0 = 0$，两侧都等于 $2^p$。若 $d(x, x_0)^p <= c f(x)$，右端可换成 $2^(max(p, 1) - 1) c norm(mu - nu)_f$。反向地，对非负 $L$-Lipschitz 函数 $phi$ 有
$ lr(( integral phi^p dif mu ))^(1 / max(p, 1)) <= lr(( integral phi^p dif nu ))^(1 / max(p, 1)) + L^(min(p, 1)) W_p (mu, nu). $

这些比较把全变差收敛提升为带矩的收敛。若 $0 <= p < tilde(p)$，截断 $R >= 1$，且 $tilde(p)$ 阶矩有限，则权为 $1 + d(x, x_0)^p$ 的变差距离被 $2 R^p norm(mu - nu)_("TV")$ 与一个尾项之和控制。若全变差以 $C exp(- c t)$ 指数衰减，且 $tilde(p)$ 阶矩关于时间一致有界，则该变差距离也指数衰减，速率可取任意小于 $c (1 - p / tilde(p))$ 的常数；对初值一致的情形，结论对初值一致成立。

== Wasserstein 重心编码、特征流与集中现象

设 $d, m$ 为正整数。$bb(R)^d$ 上的概率测度称为具有有限二阶矩，如果 $integral norm(x)^2 dif mu < infinity$。向量 $w = (w_1, dots, w_m)$ 称为单纯形权重，如果 $w_j >= 0$ 且 $sum_(j=1)^m w_j = 1$；其坐标都不超过 $1$。

#definition[二次 Wasserstein 重心与重心 Gram 矩阵][
设 $D = (mu_1, dots, mu_m)$ 是由 $bb(R)^d$ 上有限二阶矩概率测度组成的字典，$w$ 为单纯形权重。若概率测度 $mu$ 具有有限二阶矩，并在所有概率测度中极小化加权和 $sum_(j=1)^m w_j W_2^2(mu, mu_j)$，则称 $mu$ 为 $(D, w)$ 的二次 Wasserstein 重心。若 $mu$ 关于 Lebesgue 测度绝对连续，记 $T_j$ 为从 $mu$ 到 $mu_j$ 的二次最优传输映射，并定义重心 Gram 矩阵
$ G(mu, D)_(j l) = integral lr(chevron.l T_j (x) - x, T_l (x) - x chevron.r) dif mu . $
]

有限族总存在重心；若某个正权重原子绝对连续，则重心唯一，在单纯形顶点处重心恰为相应的原子。最优传输映射可以可测地选取且几乎处处唯一，其位移平方的积分等于 $W_2^2(mu, mu_j)$。重心 Gram 矩阵对称、半正定，满足 $w^top G(mu, D) w = integral norm(sum_(j=1)^m w_j (T_j (x) - x))^2 dif mu$。若 $mu$ 是 $(D, w)$ 的绝对连续重心，则 $G(mu, D) w = 0$，等价地 $sum_(j=1)^m w_j T_j (x) = x$ 对 $mu$-几乎处处的 $x$ 成立。

#theorem[重心编码的刻画][
设字典 $D$ 与目标测度 $mu$ 满足重心编码的正则性假设：所涉及的测度绝对连续、具有有限二阶矩，并支撑在同一开凸集上。则单纯形权重 $w$ 使 $mu$ 成为 $(D, w)$ 的二次 Wasserstein 重心，当且仅当 $G(mu, D) w = 0$。特别地，$mu$ 可由 $D$ 重心表示当且仅当 $G(mu, D)$ 的零空间含有单纯形权向量；两个以同一权向量为零向量的正则测度必相等。
]
#proof[
必要性正是重心处的一阶变分条件 $sum_(j=1)^m w_j T_j (x) = x$。充分性由 $W_2^2$ 的展开给出：任一竞争测度与 $mu$ 的加权代价之差可写成与 Gram 二次型相关的非负量，它在 $G w = 0$ 时消失。最后的断言由重心唯一性得到。
]

下面转向特征流。设 $E$ 为实 Banach 空间，$a < b$。向量场 $v : bb(R) times E -> E$ 称为 $[a, b]$ 上的全局 Carathéodory 场，如果对每个 $x$ 函数 $t |-> v(t, x)$ 几乎处处强可测，且存在可积函数 $M, L$ 使 $norm(v(t, x)) <= M(t)$、$norm(v(t, x) - v(t, y)) <= L(t) norm(x - y)$ 几乎处处成立。此时初值问题有唯一连续解，满足 $Phi(t) = x_0 + integral_(t_0)^t v(s, Phi(s)) dif s$ 与半群律；双侧 $L^1$ Grönwall 估计给出
$ norm(Phi(t, t_0, x) - Phi(t, t_0, y)) <= exp(integral_(t_0)^t L(s) dif s) norm(x - y) . $
若 $v$ 联合可测，并在每个紧集上具有可积的范数上界与 Lipschitz 商、空间上几乎处处连续，则称 $v$ 为局部 Carathéodory 场；经径向收缩后它化为全局场。若 $v(t)$ 几乎处处可微且导数范数被可积函数控制，则全局流关于初值 Fréchet 可微。

#proposition[极大解的逃逸二分][
设 $v$ 为 $[a, b]$ 上的局部 Carathéodory 场，$t_0 in [a, b)$，$x_0 in E$，记 $T$ 为从 $(t_0, x_0)$ 出发的极大前向存在时刻。则或者 $T = b$，且任何在 $[t_0, b)$ 上有界的解可连续延拓到 $[t_0, b]$；或者 $T < b$，此时极大解在 $[t_0, T)$ 上逃出每一个有界球，其速度积分发散。
]
#proof[
在任意闭子区间上局部唯一性保证解可粘合成极大解。若解保持有界，则由紧集上的可积包络与 Grönwall 估计可得延拓；反之若不能延拓，速度积分必然发散。
]

对局部场作时空磨光，即把零延拓的场与乘积光滑核作卷积，可得光滑场，其支集落在 $[a - 1, b + 1]$ 内，范数与空间 Lipschitz 常数分别由 $M$ 与 $L$ 的时间磨光控制，并在紧集上一致 $L^1$ 逼近原场。

#theorem[连续性方程的特征流表示][
设 $a < b$，$v$ 为 $[a, b]$ 上的局部 Carathéodory 场，$nu_t$ 是窄连续的一族有限测度，满足连续性方程 $partial_t nu_t + op("div")(v_t nu_t) = 0$。则对 $nu_a$-几乎处处的 $x$，从 $x$ 出发的极大特征线存在到时刻 $b$；并且对每个 $t in [a, b]$，$nu_t$ 是 $nu_a$ 在映射 $x |-> Phi(t, a, x)$ 下的推前测度。以任意 $t_0 in [a, b)$ 代替 $a$ 结论同样成立。
]
#proof[
先对光滑紧支场的解用 Duhamel 公式得到表示，再用时空磨光逼近局部场。沿极大轨线的速度积分的期望有界，于是由逃逸二分排除几乎处处提前爆破。
]

最后考虑集中现象。记 $cal(X)$ 为完备概率度量测度空间的同构类空间，$cal(P)_X = lr(\{ Y in cal(X) | Y <= X \})$。

#definition[可观测距离与金字塔][
对测度 $mu$ 与 $alpha >= 0$，$alpha$-部分直径是满足 $mu(A) >= alpha$ 的可测集 $A$ 的直径的下确界；$(1 - kappa)$-可观测直径是 $mu$ 在 $1$-Lipschitz 映射下的推前测度的 $(1 - kappa)$-部分直径的上确界。两个空间的 Gromov 可观测扩展距离 $d_"obs"$ 是使双方 $1$-Lipschitz 函数的分布彼此接近的最小误差，Box 距离 $d_"Box"$ 则由耦合给出。$cal(X)$ 中闭、非空、向下闭且向上有向的子集称为金字塔。
]

可观测距离满足三角不等式，不超过 Box 距离，并在同构下不变。在标准 Borel 空间上，它等于对所有耦合取下确界的 Ky Fan 型 Hausdorff 距离，由此得到距离小于给定值时的耦合见证。相应地，$cal(P)_(X_n)$ 弱收敛于 $cal(P)_(X_0)$ 当且仅当 $X_n$ 在可观测距离下收敛于 $X_0$。

#theorem[球面与高斯金字塔][
半径为 $sqrt(n)$ 的 $n$ 维球面族在可观测距离下没有 Cauchy 子列，因而同构类空间在此距离下非紧；但该球面族生成的金字塔弱收敛于高斯金字塔，后者是各有限维标准高斯空间所生成金字塔之并的 Box 闭包。
]
#proof[
由耦合表示把问题化为比较球面与高斯空间上 Lipschitz 检验函数的分布；投影极限与径向 Lipschitz 构造给出所需的比较，维数的增长排除了球面族的可观测紧性。
]

== 最优传输的锥构造与经验 1-Wasserstein 收敛速率

设 $(X, d_X)$ 为伪度量空间。函数 $Omega : bb(R) -> [0, 1]$ 称为锥衰减核，若它在 $(-infinity, 0]$ 上恒等于 $1$，在 $(0, infinity)$ 上严格小于 $1$，并满足次乘法性 $Omega(u + v) >= Omega(u) Omega(v)$。次乘法性蕴含 $Omega$ 单调不增，故 $Omega$ Borel 可测，且 $Omega(z) = 1$ 当且仅当 $z <= 0$；对任意 $c > 0$，$z |-> Omega(z / c)$ 仍是锥衰减核。截断余弦核 $Omega_"HK"(z) = cos(min(max(z, 0), pi / 2))$ 与高斯核 $Omega_"GH"(z) = exp(-max(z, 0)^2)$ 是两个典型例子。

#definition[广义度量锥][给定尺度参数 $delta > 0$ 与锥衰减核 $Omega$，$X$ 上的广义度量锥由顶点 $o$ 与射线点 $[x, r]$（$x in X$，$r > 0$）组成，其距离由
$ d([x, r], [y, s]) = 2 delta sqrt(r^2 + s^2 - 2 r s Omega(d_X(x, y) / (2 delta))) $
与 $d(o, [x, r]) = 2 delta r$ 给出。]

若这一距离在 $X$ 为度量空间时满足三角不等式，则称 $(delta, Omega)$ 为度量锥核。锥距离满足径向伸缩恒等式、同纤维恒等式 $d([x, r], [x, s]) = 2 delta abs(r - s)$ 以及下界 $2 delta abs(r - s) <= d([x, r], [y, s])$。截断余弦核与高斯核对每个 $delta > 0$ 都给出度量锥核。

#theorem[锥空间与异质半耦合][若 $X$ 完备可分且 $Omega$ 在 $[0, infinity)$ 上连续，则广义度量锥是 Polish 空间，径向坐标、方向坐标（在顶点之外）与映射 $(x, r) |-> [x, r]$ 均连续。$X times Y$ 上的测度对 $(gamma_0, gamma_1)$ 称为从 $mu$ 到 $nu$ 的半耦合，若 $gamma_0$ 的第一边缘为 $mu$、$gamma_1$ 的第二边缘为 $nu$；空间非空且 $nu$ 有限时它存在。两个半耦合沿三空间上的粘合可复合成新的半耦合，右空间为标准 Borel 空间时粘合存在；在紧度量 Borel 空间上，异质半耦合构成弱紧集。]

其度量工具是加权 Hellinger 亲和
$ H_Phi (mu, nu) = integral Phi(z) sqrt(frac(dif mu, dif (mu + nu))(z)) sqrt(frac(dif nu, dif (mu + nu))(z)) dif (mu + nu)(z), $
它与控制测度的选取无关，关于两个测度对称，并满足 $H_1 (mu, nu) <= sqrt(mu(Z) nu(Z))$，等号当且仅当 $nu(Z) mu = mu(Z) nu$。乘积空间上的张量 Hellinger 亲和在权函数分离变量时分解为边缘亲和之积，且关于测度单调、关于权有限可加。

以下设 $hat(mu)_omega = K^(-1) sum_(k < K) delta_(omega_k)$ 为独立样本 $omega in X^K$ 的经验测度。Hoeffding 不等式给出可测集上经验频率偏差的指数衰减界，对两两不交的可测集族则有控制 $ell_1$ 偏差的 Bernstein 型集中不等式。若 $integral exp(norm(x)^a) dif mu(x) <= A$ 且 $a > 1$，则由 $norm(x) <= exp(norm(x)^a)$ 知 $mu$ 的一阶矩有限，且尾部一阶矩、经验截断尾部偏差与经验平均范数的大偏差均受指数型上界控制。

以 $D_R$ 记 $bb(R)^p$ 中的 $infinity$-范数闭球。把 $[-R, R]$ 逐层二等分，得到 $D_R$ 的嵌套剖分：第 $L$ 层有 $2^(p L)$ 个二进小立方体，每个点与其中心的距离不超过 $R / 2^L$，第 $L + 1$ 层的小立方体含于其父立方体。再令 $B_0 = D_1$，$B_n = D_(2^n) without D_(2^(n-1))$，则 $B_0, dots, B_N$ 覆盖 $D_(2^N)$，且伸缩指数矩条件给出 $mu(B_n) <= A exp(-(2^(n-1))^a)$。

#lemma[多尺度望远镜界][设 $B subset.eq D_(2^n)$ 可测，$C_(m, u)$ 为 $B$ 在第 $m$ 层的二进小立方体。则对任意 Lipschitz 常数为 $1$ 且 $f(0) = 0$ 的 $f$ 与任意深度 $L$，
$ abs(integral_B f dif nu - integral_B f dif mu) <= sum_(m < L) (2^n / 2^(m + 1)) sum_u abs(nu(C_(m, u)) - mu(C_(m, u))) + 2^n (nu(B) + mu(B)). $]

在内壳层与中间外壳层上分别取定各层容差，使带权总和不超过 $epsilon$ 的固定份额，再用 Bernstein 集中估计每个小立方体上的频率偏差，即得壳层上的集中不等式。

#theorem[经验 1-Wasserstein 距离的集中][设 $E$ 为维数 $p != 2$ 的有限维实赋范空间，$mu$ 为 $E$ 上的 Borel 概率测度，$a > 1$，$A >= 1$，且 $integral_E exp(norm(x)^a) dif mu(x) <= A$。则存在只依赖于 $E$、$a$、$A$ 的常数 $c > 1$ 与 $q > 0$，使对任意样本量 $K$ 与 $epsilon > 0$，
$ mu^(times.o K) lr(\{ omega : W_1 (mu, hat(mu)_omega) > epsilon \}) <= cases(c exp(-q K epsilon^(max(p, 2))) & "若" epsilon <= 1, c exp(-q K epsilon^a) & "若" epsilon > 1). $]
#proof[先在 $infinity$-范数坐标下证明：伸缩指数矩条件把问题截断到有限个二进壳层，多尺度望远镜界把壳层上的 Kantorovich–Rubinstein 偏差化为各层小立方体上经验频率偏差的加权和，再对内壳层、中间外壳层与最外层分别用 Bernstein 集中与并集界，并把各层误差预算相加。一般范数的情形由 Auerbach 定理归结为此：$p$ 维实赋范空间与 $bb(R)^p$ 的 $infinity$-范数空间线性等价，可取坐标映射的 Lipschitz 常数为 $1$、其逆的 Lipschitz 常数为 $p$，沿此映射推前耦合即可。]

把上述尾界看作 $epsilon$ 的分段函数，它关于 $epsilon$ 与 $K$ 均单调不增。给定置信水平 $beta$，反解可得闭式半径
$ r_K = cases((log(c / beta) / (q K))^(1 / max(p, 2)) & "若" log(c / beta) / q <= K, (log(c / beta) / (q K))^(1 / a) & "否则"), $
使尾界在 $r_K$ 处的取值恰为 $beta$；只要 $log(c / beta_K) / K -> 0$，就有 $r_K -> 0$。常数 $c > 1$ 的要求不可去掉，对称两点分布给出反例。

#corollary[几乎必然收敛][在无限乘积空间 $X^bb(N)$ 上赋予乘积测度 $mu^(times.o bb(N))$。若 $mu$ 满足上述尾界且标定半径趋于 $0$，则由 Borel–Cantelli 引理，对几乎每个样本，经验测度最终落在半径 $r_K$ 的 $1$-Wasserstein 球内，因而 $W_1 (mu, hat(mu)_K) -> 0$ 几乎必然成立。]

欧氏空间上的速率由
$ rho_d (n) = cases(0 & "若" n = 0 "或" d = 0, n^(-1 / 2) & "若" d = 1, log(n + 2) / sqrt(n) & "若" d = 2, n^(-1 / d) & "若" d >= 3) $
给出，它趋于 $0$ 且满足 $n^(-1 / 2) <= rho_d (n)$。

#theorem[欧氏空间上的经验速率][设 $d >= 1$，$q > 2$，记 $M_q (mu)$ 为 $mu$ 的 $q$ 阶矩。存在只依赖于 $d$ 与 $q$ 的常数 $C > 0$，使对每个具有有限 $q$ 阶矩的 Borel 概率测度 $mu$，
$ bb(E) lr([ W_1 (mu, hat(mu)_n) ]) <= C (1 + sqrt(M_q (mu))) rho_d (n), $
并对 $epsilon > 0$ 有 $mu^(times.o n) lr(\{ omega : W_1 (mu, hat(mu)_omega) > epsilon \}) <= C (1 + sqrt(M_q (mu))) rho_d (n) / epsilon$。]
#proof[对二进壳层与二进小立方体使用二项分布的 $L^1$ 偏差估计与离散 Cauchy–Schwarz 不等式求和，再用 Markov 不等式得到尾界。]

这些速率是最优的：单位立方体 $[0, 1]^d$ 上的均匀测度给出确定性的 $n^(-1 / d)$ 下界，而对称两点测度 $(delta_0 + delta_(e_0)) / 2$ 以正概率给出 $1 / (4 sqrt(n))$ 的下界。

== 最优传输中的度量结构、单调耦合与传输射线

度量测度空间之间的同构是一对互为逆的保测等距映射，可取逆、作复合与取恒等；$sqrt(d(x_1, x_2)^2 + d(y_1, y_2)^2)$ 型乘积构造对其是函子式的。

设 $X$ 为可测空间，$cal(G)$ 为一族实值测试函数。积分概率度量为
$ d_(cal(G))(mu, nu) = sup_(f in cal(G)) abs( integral f dif mu - integral f dif nu ) $，
只取对两测度均可积的 $f$。它对称并满足三角不等式。例子有 $1$-Lipschitz 函数类（在紧伪度量空间上给出 $1$-Wasserstein 距离）、全变差类、不超过前两者的 Dudley 有界 Lipschitz 类，以及再生核 Hilbert 空间的单位球。

设每个 $X_i$ 为有限线性序。乘积格上的函数 $f$ 次模，若对任意 $x, y$ 有
$ f(x and y) + f(x or y) <= f(x) + f(y) $，
其中 $x and y$ 与 $x or y$ 为逐坐标的最小值与最大值。

#lemma[乘积格上次模性的成对刻画][$f$ 次模，当且仅当固定除两个坐标以外的其余坐标后，所得的每个二元切片都次模；当每个 $X_i$ 是有限整数区间时，只需检验相邻坐标对。]
#proof[反向对 $x$ 与 $y$ 相差的坐标个数作归纳，每步把一个坐标换成公共值；正向是直接的特例。]

该刻画成对最优：$bb(R)^3$ 上的 $x -> x_1 x_3$ 对相邻坐标对满足次模不等式，却不是次模函数。离散度 $inf_(a in bb(R)) sum_i abs(y_i - a)$ 非负、在下中位数处达到且次模。

#theorem[单调多边缘耦合的唯一性与次模最优性][设 $mu_i$ 为 $X_i$ 上的概率质量函数，$F_i^-(a)$、$F_i(a)$ 分别为严格小于 $a$ 与不超过 $a$ 的累积质量，$I_i(a) = lr([F_i^-(a), F_i(a)))$。则存在唯一的单调多边缘耦合，其支集在乘积序中构成链，由各分位区间之交 $inter.big_i I_i(x_i)$ 的 Lebesgue 测度给出；它使每个次模代价在所有以 $mu_i$ 为边缘的耦合中总代价最小，反之这一极小性刻画次模代价。]
#proof[分位区间两两不交且铺满单位区间，故按其交的测度赋质量即得耦合，链性由区间的全序性保证；前缀公式 $pi(lr(\{ z | z <= x \})) = op("min")_i F_i(x_i)$ 使单调耦合由边缘唯一确定，次模不等式则给出最优性。]

设 $E$ 为赋范空间，$u$ 为 $1$-Lipschitz 势。相异点对 $(x, y)$ 饱和，若 $u(x) - u(y) = d(x, y)$；凸集 $Omega$ 中极大的饱和线段称为传输射线。

#lemma[饱和线段上的梯度][设 $u$ 在凸集 $Omega$ 上 $1$-Lipschitz，$(x, y)$ 为饱和点对。则 $u$ 在线段 $[x, y]$ 上仿射；在其内部且属于 $Omega$ 内部的点处可微，梯度为 $frac(x - y, norm(x - y))$。若可微点同时位于两条饱和线段上，则二者方向一致。]
#proof[沿饱和线段 $u$ 的增量等于弧长，故其上线性；梯度范数不超过 $1$ 而饱和方向的变化率已是 $1$，故梯度为该方向的单位向量。]

前向与后向射线长度都超过 $r$ 的可微点构成内部层；在紧凸集上梯度在该层上是 $4/r$-Lipschitz 的，射线长度上半连续且 Borel 可测，前向长度为零而后向长度为正的端点集是加性 Haar 零集。

半离散情形中，Laguerre 势 $u(x) = op("max")_i lr(chevron.l x, y_i chevron.r) + c_i$ 是凸的分片仿射函数，在闭幂胞 $P_i = lr(\{ x in E | chevron.l x, y_j chevron.r + c_j <= chevron.l x, y_i chevron.r + c_i \})$ 的内部梯度恒为 $y_i$，不同幂胞的交界面在 $y_i$ 两两不同时含于超平面。对正的连续次高斯密度 $f$，梯度映射把 $f dif x$ 推前为 $sum_i M_i delta_(y_i)$，$M_i$ 是 $P_i$ 的质量。

设 $phi$ 为非负半轴上的严格递增双射。称 $phi$ 属于 Matkowski–Minkowski 类，若共轭加法 $(u, v) -> phi(phi^(-1)(u) + phi^(-1)(v))$ 在非负象限上凹。此时对概率测度与非负可测函数 $f_0, f_1$ 有
$ phi^(-1)( integral phi(f_0 + f_1) dif mu ) <= phi^(-1)( integral phi(f_0) dif mu ) + phi^(-1)( integral phi(f_1) dif mu ) $，
二阶连续可微、二阶导数为正且两阶导数之比超可加者属于该类；恒等映射、$x -> x^p$（$p >= 1$）与 $x -> x^2/(x+1)$ 是例子，平方根不是。

在二次 Wasserstein 空间上，凸组合满足 $W_2((1 - t) mu + t nu, mu)^2 <= t W_2(nu, mu)^2$。泛函称为有线性导数，若沿凸混合线段其增量等于 $L$ 关于混合测度的积分；它对和、数乘与差封闭，并满足四点 Schwarz 对称性，与控制无关者可分解为 $l(x, v) + f(m, x)$。

#theorem[有限混合的可识别性][测度族 $cal(A)$ 可识别，若两个由其中两两不同的成分组成的正权重有限凸组合相等，则成分个数相同且成分与权重经指标双射对应。若 $cal(A)$ 中的测度可映为线性无关的实函数，使有限正权混合对应于加权和，则 $cal(A)$ 可识别；特别地，实内积空间上正半定协方差的多元高斯测度构成可识别混合族。]
#proof[把混合等式经该映射化为线性关系即得；高斯情形使用矩母函数 $integral op("exp")(chevron.l t, x chevron.r) dif N(m, S) = op("exp")(chevron.l t, m chevron.r + frac(1, 2) chevron.l t, S t chevron.r)$，不同参数的高斯测度的矩母函数线性无关。]

#definition[Wasserstein–Fisher–Rao 距离][设 $(N, d)$ 为伪度量空间，$delta > 0$。$mu$ 与 $nu$ 的半耦合是 $N times N$ 上的一对测度 $(gamma_0, gamma_1)$，其第一边缘为 $mu$、第二边缘为 $nu$。对控制测度 $gamma$ 令核 $k_delta(u, v) = op("cos")(op("min")(frac(d(u, v), 2 delta), pi))$ 及能量
$ cal(E)_delta(gamma_0, gamma_1) = 4 delta^2 lr(( gamma_0(N) + gamma_1(N) - 2 integral sqrt(frac(d gamma_0, d gamma)) sqrt(frac(d gamma_1, d gamma)) k_delta dif gamma )) $。
该能量与控制测度无关；$delta = 1/2$ 时它是点提升到度量锥后锥距离平方的积分。WFR 距离为 $d_delta(mu, nu) = sqrt(inf_(gamma_0, gamma_1) cal(E)_delta(gamma_0, gamma_1))$，取遍所有半耦合；到零测度的距离为 $2 abs(delta) sqrt(mu(N))$。]

#theorem[WFR 距离的三角不等式][设 $N$ 为第二可数的标准 Borel 伪度量空间，$delta > 0$。则对任意有限测度 $mu$、$nu$、$rho$ 有 $d_delta(mu, rho) <= d_delta(mu, nu) + d_delta(nu, rho)$。]
#proof[$delta = 1/2$ 时能量是度量锥上平方距离的积分，锥距离满足三角不等式；再由 Radon–Nikodym 导数几何平均在推前下的 Cauchy–Schwarz 不等式粘合两段半耦合，一般情形由尺度变换得到。]

== 加权齐次负 Sobolev 半范数与二阶 Zolotarev 距离

设 $E$ 为实赋范空间，$T subset E$ 可测，$mu$ 为 $T$ 上的测度，$w : E -> bb(R)$ 为非负权函数。称 $phi : E -> bb(R)$ 为光滑有界检验函数，若它二阶连续可微，函数值与一阶导数均有全局界，且 $D phi$ 为全局 Lipschitz 映射；其全体记为 $cal(P)$。对 $phi in cal(P)$ 定义加权 Dirichlet 能量 $cal(E)_w (phi) = integral_T w(x) norm(D phi (x))^2 dif mu$。

#definition[加权齐次负 Sobolev 半范数][对可测函数 $h : E -> bb(R)$ 令
$ norm(h)_(H^(-1)(T, w)) = sup_phi abs(integral_T h(x) phi(x) dif mu) $，
上确界取遍 $cal(P)$ 中满足 $cal(E)_w (phi) <= 1$ 的函数，该量取值于 $[0, infinity]$。当 $w equiv 1$ 时简记为 $norm(h)_(H^(-1)(T))$。]

#theorem[Poincaré–Wirtinger 估计][若 $T$ 为有界凸开区域，则存在仅依赖于 $T$ 的常数 $C$，使每个零均值的 $h in L^2(T)$ 满足
$ norm(h)_(H^(-1)(T)) <= C norm(h)_(L^2(T)) $。]

#proof[取以 $h$ 为源的 Poisson 问题的解作检验函数，用区域的凸性控制其梯度能量，再由分部积分把能量改写为对偶配对。]

加权漂移 Laplace 算子的分部积分公式与弱梯度表示把上述上确界改写为加权能量的下确界，半范数的齐次性与伸缩性由此直接得到。

对凸区域上的有界概率密度 $f$ 与扰动 $h$，二次 Wasserstein 距离与 $norm(h)_(H^(-1)(T))$ 之间存在非渐近的双边比较，其常数只依赖于区域与密度的界；证明基于线性插值的 Benamou–Brenier 作用量估计。区域必须连通：存在紧的不连通区域使该比较失效。对无穷小扰动 $f + epsilon h$，$W_2$ 的一阶线性化极限与 $W_2^2$ 的线性化极限都由 $norm(h)_(H^(-1)(T))$ 给出；交换高斯分布与对角高斯分布的 Bures–Wasserstein 距离有显式闭式，且 $W_2^2$ 关于对角高斯参数联合凸。

#definition[$C^(1,1)$ 势与二阶 Zolotarev 距离][设 $E$ 为有限维实内积空间。称 $u : E -> bb(R)$ 具有 $1$-Lipschitz 梯度，若 $u$ 连续可微且 $nabla u$ 为 $1$-Lipschitz 映射；这等价于 $u$ 可微且其导数为 $1$-Lipschitz。对有限 Borel 测度 $mu, nu$ 定义
$ Z_2(mu, nu) = sup_u (integral u dif nu - integral u dif mu) $，
上确界取遍所有具有 $1$-Lipschitz 梯度的 $u$，取值于 $[0, infinity]$。]

这一函数类有多种刻画：Le Gruyer 的三点刻画；以及凸性-半凹刻画，即 $x |-> norm(x)^2/2 - u(x)$ 与 $x |-> norm(x)^2/2 + u(x)$ 都凸。函数 $norm(x)^2/2$ 属于此类而 $norm(x)^2$ 不属于；原点归一化 $u(x) - u(0) - chevron.l nabla u(0), x chevron.r$ 保持该性质。

#theorem[Zolotarev 距离的基本性质][$Z_2$ 满足三角不等式，并在平移下不变、在数乘伸缩 $x |-> c x$ 下二次齐次。若 $mu, nu$ 的一阶矩可积而均值不同，则 $Z_2(mu, nu) = infinity$；等均值且二阶矩有限的概率测度使 $Z_2$ 有限。若 $mu$ 在凸随机序下先于 $nu$，则
$ (op("Var")(nu) - op("Var")(mu))/2 <= Z_2(mu, nu) $。
对等均值的 $mu, nu in cal(P)_2(E)$，存在具有 $1$-Lipschitz 梯度的势达到上确界。]

#definition[平衡三方案][对 $E^3$ 上的概率测度 $pi$ 定义三点代价
$ J(pi) = frac(1,2) integral_(E^3) (norm(z - x)^2 + norm(z - y)^2) dif pi $。
称 $pi$ 为 $mu$ 与 $nu$ 之间的平衡三方案，若它是二阶矩有限的概率测度，前两个边缘分别为 $mu$ 与 $nu$，且对每个光滑向量场 $Phi$ 有 $integral chevron.l z - x, Phi(x) chevron.r dif pi = 0$，对第二个变量同理；记此类为 $Sigma(mu, nu)$。]

这一条件等价于 $(1,3)$ 与 $(2,3)$ 两个二元边缘分别是一步鞅耦合。平衡三方案保证 $mu$ 与 $nu$ 均值相等，且 $mu$ 在凸随机序下先于第三边缘。

#theorem[方差分解与对偶][设 $pi in Sigma(mu, nu)$，$rho$ 为其第三边缘，则
$ J(pi) = V(rho) - frac(1,2)(V(mu) + V(nu)) $，且 $Z_2(mu, nu) <= J(pi)$。
若 $mu, nu in cal(P)_2(E)$ 的均值同为 $m$，则 $mu times nu$ 沿 $(x, y) |-> (x, y, x + y - m)$ 的推前是一个平衡三方案，并且存在 $bar(pi) in Sigma(mu, nu)$ 达到 $inf_(pi in Sigma(mu, nu)) J(pi)$。]

#proof[方差分解由展开二次型并用鞅条件消去交叉项得到；弱对偶则是对每个 $C^(1,1)$ 势逐点应用二阶上界后积分。存在性由弱紧性与代价的下半连续性给出。]

强对偶断言 $Z_2(mu, nu) = inf_(pi in Sigma(mu, nu)) J(pi)$。其逐点最优性判据由保持 $2$-半凹性的凸化（函数 $z |-> norm(z)^2 - Phi(z)$ 的凸包）与中点梯度目标
$ z_u(x, y) = frac(x + y, 2) + frac(nabla u(y) - nabla u(x), 2) $
给出：最优势与最优三方案使质量集中在 $z = z_u(x, y)$ 上。相异的 Dirac 测度之间不存在平衡三方案。

== 径向投影、集合代数与超平面选择

设 $cal(B)$ 为 $alpha$ 上的集合代数，即含空集与全集并对补集与有限并封闭的集合族。实值集函数 $phi$ 在 $cal(B)$ 上称为有界的，若存在 $b$ 使 $abs(phi(X)) <= b$ 对一切 $X in cal(B)$ 成立，此时记 $norm(phi)_(cal(B)) = sup_(X in cal(B)) abs(phi(X))$。称 $phi$ 在 $cal(B)$ 上次模，若对 $A, B in cal(B)$ 有 $phi(A union B) + phi(A inter B) <= phi(A) + phi(B)$；等号成立时称 $phi$ 在该对集合上模。

对集合 $S$ 的有限分割 $P$，其各部分之并生成的代数记为 $cal(B)_P$，相应的商集函数为 $phi / P (A) = phi(union_(p in A) p)$，并记 $sigma_P (phi) = sum_(p in P) phi(p)$。

#theorem[分割与分解][设 $phi(emptyset) = 0$。则 $phi$ 在 $cal(B)$ 上次模当且仅当对每个可测有限分割 $P$，商函数 $phi / P$ 在全幂集上次模；此时 $phi(S) <= sigma_P (phi)$，且细分不减小 $sigma_P$。若 $phi$ 模，则对每个可测分割有 $sigma_P (phi) = phi(S)$。在有限基类型上，每个次模函数都可写成一个递增次模函数与一个递减次模函数之和。]

#proof[分割提升是序保持的单射，故商函数的次模性等价于 $phi$ 在 $cal(B)_P$ 上的次模性；对部分个数归纳即得关于分割和的结论。]

对非负次模函数可定义上界荷 $overline(phi)(X) = sup_P sigma_P (phi)$，上确界取遍 $X$ 的可测有限分割；它是有限可加的非负荷，并且是所有控制 $phi$ 的非负荷中极小的一个。下界荷 $underline(phi) = phi - phi^(star star)$ 则是使 $phi - mu$ 递增的荷中极大者，其中对偶由 $X |-> phi(X^c) + overline(phi)(X) - phi(alpha)$ 给出。

#theorem[Choquet 有限表示与紧致性转移][在有限基类型上，$phi$ 为无穷交替集函数当且仅当它有唯一的非负主击中示性函数展开。设 $P_1, P_2$ 为乘积封闭的集函数性质，则 $psi$ 在 $cal(B)$ 上可分解为分别满足 $P_1, P_2$ 的两部分，当且仅当存在逐点包络，使每个可测有限商都可分解。]

#proof[展开的存在性由对集合大小的归纳给出，唯一性由示性函数组的线性无关性得到；紧致性转移则是对有限商族应用 Tychonoff 定理并取一致极限。]

设 $E = bb(R)^d$，$y in E$。径向投影 $pi^y(x) = norm(x - y)^(-1)(x - y)$ 把 $E without {y}$ 送到单位球面，其像记为 $pi^y(E)$。

#theorem[径向投影的 Hausdorff 维数界][对任意 $E subset bb(R)^d$ 与 $y$，有 $"dim"_H pi^y(E) <= "dim"_H E$，且 $"dim"_H (E without {y}) <= "dim"_H pi^y(E) + 1$。当 $1 <= k < d$ 时，$k$ 维坐标子空间使后一不等式取等。]

#proof[第一个不等式由 $pi^y$ 在远离 $y$ 的球环上的 Lipschitz 性得到；第二个不等式把 $E without {y}$ 嵌入乘积 $pi^y(E) times [0, 1]$，再用乘积维数界。]

紧集 $K$ 的球面阴影的可见性具有正则性：使球面测度为零的中心集是 $G_delta$ 集。结合正交群的 Haar 平均（沿单位向量轨道推前 Haar 概率测度得到球面测度）、Riesz 能量的投影界与热核的频率及物理次ordination恒等式，可得

#theorem[径向可见性定理][设 $E subset bb(R)^d$ 为 Borel 集且 $"dim"_H E > d - 1$，则使 $pi^y(E)$ 的 $(d-1)$ 维 Hausdorff 测度为零的中心 $y$ 构成的集合是 Borel 集，其 Hausdorff 维数有只依赖于 $d$ 与 $"dim"_H E$ 的上界。对 $k < d$ 且 $k - 1 < "dim"_H E <= k$ 的小集情形，以及 $"dim"_H E <= d - 1$ 的情形，严格降维的中心集也有相应的维数上界。]

最后，Clerico 的超平面选择定理断言：在标准 Borel 空间 $cal(A), cal(B)$ 上，若 $f : cal(A) times cal(B) -> bb(R)$ 上半解析，$phi : cal(B) -> bb(R)^m$ 可测，且对每个 $a$ 存在半径 $r$ 的 $ell^infinity$ 球中的 $gamma(a)$，使 $f(a, b) <= chevron.l gamma(a), phi(b) chevron.r$ 对所有 $b$ 成立，则存在 Borel 可测的 $a |-> gamma(a)$ 满足同样的支配条件；去掉上半解析性后结论不成立。

== 向量测度的卷积、半变差与凸性定理

设 $(X, Sigma)$ 为可测空间，$E$ 为实赋范空间，$mu : Sigma -> E$ 为可数可加向量测度。其半变差由对偶公式给出：$norm(mu)_("sv")(s)$ 等于所有满足 $norm(ell) <= 1$ 的连续线性泛函 $ell in E^*$ 复合所得符号测度 $ell compose mu$ 在 $s$ 上全变差的上确界。半变差对数乘齐次，在可测集上限制时与限制测度相容，对 Dirac 向量测度取 $norm(v)$ 或 $0$；实值符号测度的半变差就是全变差；与连续线性映射复合至多把半变差乘以该映射的算子范数。

#theorem[Bartle–Dunford–Schwartz 夹逼与连续性][对任意子集 $s$ 有
$ sup_(t subset s, t in Sigma) norm(mu(t)) <= norm(mu)_("sv")(s) $；
若 $s$ 可测，则反向有 $norm(mu)_("sv")(s) <= 2 sup_(t subset s, t in Sigma) norm(mu(t))$。
此外 $norm(mu)_("sv")(s) = 0$ 当且仅当 $mu$ 在 $s$ 的每个可测子集上为零；对可数族有 $norm(mu)_("sv")(union_i A_i) <= sum_i norm(mu)_("sv")(A_i)$；若 $S_n$ 递减且交为空，则 $norm(mu)_("sv")(S_n) -> 0$。]

全变差有限的向量测度构成一个实子空间，当 $E$ 完备时它在全变差范数下完备；标量值向量测度总有界变差。取值于 $ell^2(bb(N))$ 的调和对角测度 $S |-> (1_S (k) / (k+1))_k$ 可数可加且半变差有限，但全变差为无穷，因而没有界变差。

每个向量测度都有控制测度：存在单位球中的泛函族 $(psi_m)$，使 $nu = sum_m 2^(-(m+1)) abs(psi_m compose mu)$ 是有限测度，并且 $nu(s) -> 0$ 蕴涵半变差趋于零。Pettis 等价把强零集绝对连续性、半变差零性、所有泛函复合的绝对连续性、范数意义下的 $epsilon$-$delta$ 连续性与半变差的 $epsilon$-$delta$ 连续性连成一条。

#theorem[Vitali–Hahn–Saks 定理][设 $nu$ 为任意非负测度，$(mu_n)$ 为 $E$ 值向量测度序列，若每个 $mu_n$ 对 $nu$ 绝对连续且 $(mu_n (S))$ 对每个可测集 $S$ 构成 Cauchy 列，则该列在 $nu$ 的 Fréchet–Nikodym 空间上一致连续。]

#proof[对有限测度 $nu$，可测集的对称差空间等距嵌入 $L^1(nu)$ 且像闭，故完备；逐点收敛的连续函数列在该空间上一致连续，再由 Baire 范畴定理得到。]

#definition[Radon–Nikodým 性质][赋范空间 $E$ 称为具有 Radon–Nikodým 性质，若对每个有限测度空间与每个对 $mu$ 绝对连续的有界变差 $E$ 值向量测度，都存在 Bochner 可积的密度。]

实直线、有限维实赋范空间以及每个自反空间都具有该性质；当 $E^*$ 具有该性质时，有限测度空间上的积分配对给出 $L^1(mu; E^*)$ 与 $L^infinity(mu; E)$ 之间的等距对偶。

#theorem[Lyapunov 凸性定理][设 $(nu_0, dots, nu_(d-1))$ 为有限个符号测度，其全变差均无原子，则向量测度 $S |-> (nu_i (S))_i$ 的值域是紧凸集；对任意 $theta in [0, 1]$，存在可测集 $E$ 使每个 $nu_i (E) = theta nu_i (alpha)$。]

#proof[把测度视为 $L^1(mu_0)^*$ 中的弱星紧凸集，用 Krein–Milman 定理取极端点，再用无原子性排除非平凡的极端点。]

Dirac 测度的值域为 ${0, 1}$，说明无原子性不可省；$sigma$-有限性也不可省。Uhl 的弱形式把这一结论推广到 Banach 空间值向量测度：若不定 Bochner 积分非原子，则其值域的闭包是范数紧凸集。

#theorem[Nikodym 收敛与一致有界][若 $(mu_n)$ 逐点 Cauchy，则对每个递减至空集的可测列 $S_n$ 有 $sup_n norm(mu_n)_(s v)(S_n) -> 0$；若 $(mu_n)$ 逐点收敛到 $mu_0$，则 $mu_0$ 可数可加。若向量测度族 $(mu_i)$ 逐点有界，则其半变差在 $i$ 与 $s$ 上一致有界。]

#proof[两个结论都通过在 Fréchet–Nikodym 空间上应用 Baire 范畴定理与一致有界原理得到。]

两个取值于非交换群或含零因子的赋范代数的向量测度可以作卷积，其定义是把乘积向量测度沿乘法或加法映射推前；这类卷积一般不交换，并可能出现非零测度卷积为零的情形。

== 紧 Hausdorff 群上的正则概率测度与卷积

设 $G$ 为紧 Hausdorff 拓扑群，Borel 结构由拓扑生成。正则 Borel 概率测度 $mu$ 由它在连续实函数上的积分唯一确定。其拓扑支撑 $"supp" mu$ 是满足如下条件的点集：$x in "supp" mu$ 当且仅当 $mu$ 在 $x$ 的每个开邻域上取正值。

#theorem[支撑的基本性质][正则概率测度的支撑是紧集、非空且测度为 $1$。若闭集 $K$ 满足 $mu(K) = 1$，则 $"supp" mu subset K$。Dirac 测度 $delta_x$ 的支撑为 ${x}$，且在 $T_1$ 空间中 $x |-> delta_x$ 是单射；支撑含于 ${x}$ 的正则概率测度只能是 $delta_x$。支撑含于有限集 $s$ 的正则概率测度恰是以 $s$ 中点为原子的有限凸组合，而有限凸组合 $sum_i w_i delta_(x_i)$ 的支撑由权严格为正的 $x_i$ 组成。]

#proof[紧性由开覆盖与正则性得到；有限凸组合的刻画则把测度分解到单点上并用连续函数分离这些点。]

紧群上的归一化 Haar 概率测度是一个正则概率测度，其支撑为整个群。

#definition[卷积][两个正则概率测度 $mu, nu$ 的卷积 $mu * nu$ 由 Riesz–Markov–Kakutani 表示定义：它是满足
$ integral f dif (mu * nu) = integral integral f(x y) dif nu dif mu $
对每个 $f in C(G, bb(R))$ 成立的唯一正则概率测度。]

这一运算使正则概率测度构成一个以 $delta_1$ 为单位元的交换幺半群（在群交换时）。Dirac 测度满足 $delta_x * delta_y = delta_(x y)$，有限凸组合的卷积仍由对应系数给出，Haar 测度满足左吸收 $m_G * mu = m_G$。

#theorem[精确的 Borel 卷积公式][对每个 Borel 集 $B$ 有
$ (mu * nu)(B) = integral y, mu(B y^(-1)) dif nu = integral x, nu(x^(-1) B) dif mu $。
当 $G$ 第二可数时，这一卷积与乘积测度沿乘法映射的推前一致。]

#proof[先对开集用连续函数的单调逼近建立公式，再用测度类的单调类定理推广到全部 Borel 集；被积函数的可测性由紧群上正则测度的内正则性得到。]

#theorem[Wendel 定理][对紧 Hausdorff 群上的正则概率测度 $mu, nu$ 有 $"supp" (mu * nu) = "supp" mu * "supp" nu$。一个正则概率测度在卷积幺半群中可逆当且仅当它是 Dirac 测度。Hausdorff 拓扑群的每个非空紧子半群含单位元并对求逆封闭，因而是子群。]

#proof[支撑的乘法律由开邻域上的正测度刻画与紧性推出；可逆性则把 $mu * nu = delta_1$ 的支撑等式与紧子半群的结构定理结合。]

#theorem[Kawada–Ito 定理][设 $mu$ 是紧 Hausdorff 群上的幂等正则概率测度，则其支撑是闭紧子群 $H$，且 $mu$ 是 $H$ 上归一化 Haar 概率测度沿子群包含映射的推前。特别地，支撑为整个群时 $mu = m_G$，支撑为单点时 $mu = delta_1$。]

#proof[由幂等性与 Wendel 定理，$"supp" mu$ 是子群；再证明 $mu$ 在 $H$ 的平移下不变，从而由 Haar 测度的唯一性得到结论。]

== 上半连续最大值定理与 Tjur 条件概率

设 $X, A$ 为拓扑空间，$Gamma : X -> cal(P)(A)$ 为对应。称 $Gamma$ 在 $x$ 处上半连续，若对 $Gamma(x)$ 的每个开邻域 $V$ 存在 $x$ 的邻域 $U$，使 $Gamma(u) subset V$ 对一切 $u in U$ 成立。给定 $F : X times A -> overline(bb(R))$，定义值函数 $v(x) = sup_(a in Gamma(x)) F(x, a)$ 与 argmax 对应
$ Gamma^*(x) = lr({ a in Gamma(x) | F(x, a) = v(x) }) $。

#theorem[半 Berge 最大值定理][若 $Gamma$ 上半连续且取非空紧值，$F$ 在 $Gamma$ 的图上联合上半连续，则 $v$ 上半连续，且每个 $Gamma^*(x)$ 非空紧；当 $A$ 为 Hausdorff 空间时 $Gamma^*(x)$ 是闭集。]

#proof[对任意 $x$ 与 $epsilon > 0$ 取达到近似上确界的点，用上半连续性把它限制在一个紧纤维中，再由上半连续函数的紧集可达性取极限。]

在第一可数的定义域与伪可度量化的值域上，紧值上半连续性有序列刻画：$Gamma$ 在 $x$ 处上半连续当且仅当对每对序列 $u_n -> x$ 与 $a_n in Gamma(u_n)$，$(a_n)$ 有子列收敛到 $Gamma(x)$ 中的点。取常值对应 $x |-> [-1, 1]$ 与闭半直线的示性函数可以看到，上半连续的目标函数给出的值函数仍上半连续，但连续版本的 Berge 定理不适用；而在紧区间上不上半连续的目标函数其 argmax 对应处处为空。

#theorem[可测 argmax 选择][设 $X$ 的开集可测，$A$ 为 Polish 空间并赋予 Borel 结构。若 $Gamma$ 上半连续且取非空紧值，$F$ 在 $Gamma$ 的图上联合上半连续，则 $Gamma^*$ 是 Effros 可测的，并且存在 Borel 可测映射 $sigma : X -> A$ 使 $sigma(x) in Gamma^*(x)$ 对所有 $x$ 成立。实值目标函数的相应结论由把 $F$ 嵌入扩充实数得到。]

#proof[先由上半连续性证明图与 argmax 图的可测性，再用 Polish 空间上可测紧值对应的可测选择定理取 Borel 截面。]

#definition[Tjur 条件概率与测度分解][设 $X$ 为第二可数局部紧 Hausdorff 空间，$t : X -> Y$ 连续，$mu$ 为 $X$ 上的 Borel 测度。称概率测度 $mu_y$ 为 $mu$ 在 $t x = y$ 处的 Tjur 条件概率，若对每个紧支撑连续函数 $f$ 与每个 $epsilon > 0$，存在 $y$ 的开邻域 $V$，使对每个可测集 $B subset V$ 且 $(t_\# mu)(B) > 0$ 都有
$ abs(integral f dif mu_y - frac(integral_(t^(-1)(B)) f dif mu, (t_\# mu)(B))) < epsilon $。
称族 $y |-> mu_y$ 为 $mu$ 沿 $t$ 在开集 $U$ 上关于基测度 $nu$ 的 Tjur 分解，若每个 $mu_y$ 是概率测度、$y |-> integral f dif mu_y$ 在 $U$ 上连续、$mu_y$ 集中在纤维 $t^(-1)({y})$ 上，并且对 Borel 集 $B subset U$ 有 $integral_B integral f dif mu_y dif nu = integral_(t^(-1)(B)) f dif mu$。]

Tjur 条件概率在 $y in "supp" (t_\# mu)$ 处唯一，且集中在相应纤维上，其拓扑支撑也含于该纤维。分解的基测度必为 $t_\# mu$ 在 $U$ 上的限制，并且分解公式对有界连续函数与 Borel 集同样成立。

#theorem[Tjur 等价定理][设 $U subset "supp" (t_\# mu)$ 为开集。则族 $y |-> mu_y$ 是 $mu$ 沿 $t$ 关于 $t_\# mu$ 的 Tjur 分解，当且仅当每个 $mu_y$ 是 $mu$ 在 $y$ 处的 Tjur 条件概率；这样的分解在逐点意义下唯一。]

#proof[正向由分解公式对收缩邻域取极限得到；反向则利用开集上逐点条件概率的弱星连续性自动成立，再用可数稠密测试函数族把逐点极限与分解公式对接。]

分解还具有函子性：若 $mu$ 沿复合映射 $r compose s$ 有 Tjur 分解，则 $y |-> (s_\# mu_y)$ 是 $t_\# mu$ 沿 $r$ 的 Tjur 分解。
#context metadata(counter(page).get().first()) <pages>
