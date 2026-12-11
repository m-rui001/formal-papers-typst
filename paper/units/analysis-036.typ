== $c_0$-直和的序结构与 $C^1_0(bb(R))$ 的对偶表示

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$(X_i)_(i in I)$ 为一族 $bb(K)$-赋范向量空间。

#definition[$c_0$-直和][
  令
  $ (plus.o.big_(i in I) X_i)_(c_0) = lr(\{ (x_i)_(i in I) | norm(x_i) -> 0 \}) $，
  并赋予范数 $norm(x) = op("sup")_(i in I) norm(x_i)$。
]

当每个 $X_i$ 完备时，该空间是 Banach 空间。坐标嵌入 $X_i arrow.r.hook (plus.o.big_(i in I) X_i)_(c_0)$ 是等距的，坐标投影是压缩的。对有限子集 $s subset I$，记 $P_s$ 为保留 $s$ 中的坐标、将其余坐标置零的投影，则 $P_s x$ 沿有限子集的有向族收敛于 $x$，因而每个元素都是其坐标向量之无条件收敛和。重编号、不交并上的分解以及乘积指标集上的逐层合并都给出线性等距同构；在离散指标集上，常纤维的 $c_0$-直和就是 $C_0(I, E)$。

可数个 $c_0$-直和的 $c_0$-直和仍与自身等距同构，这只需把 $bb(N) times bb(N)$ 重新编号。这一稳定化是下列分解定理的关键。

#theorem[Pełczyński 分解定理][
  设 $X$、$Y$ 为 Banach 空间。若 $X$ 与 $Y$ 互相可补地嵌入，且 $Y$ 线性同胚于 $(plus.o.big_(n in bb(N)) Y)_(c_0)$，则 $X$ 与 $Y$ 线性同胚。
]

#proof[
  由可补嵌入写出 $X$ 与 $Y$ 各自的直和分解，反复代入 $Y$ 的 $c_0$-分解式以吸收两侧的直和项，再用重编号把所得的两个可数直和配对。
]

#proposition[$c_0$-直和的对偶][
  配对 $ell(x) = sum_(i in I) a_i(x_i)$，其中 $a_i in X_i^*$ 且 $sum_(i in I) norm(a_i) < infinity$，给出线性等距同构
  $ (plus.o.big_(i in I) X_i^*)_(ell^1) tilde.eq lr((plus.o.big_(i in I) X_i)_(c_0))^* $。
]

取 $X_n = ell_p^(n+1)(bb(K))$，$1 <= p < infinity$，得到模型空间 $c_0(ell^p)$。每个有限维块都以 $1$-可补的方式嵌入其中，$C_0(bb(N), bb(K))$ 亦然，并且该空间与自身的可数 $c_0$-直和线性同胚。

直和上的序按坐标定义：$x <= y$ 当且仅当对一切 $i$ 有 $x_i <= y_i$。逐坐标取上确界与下确界使它成为分配格；若每个纤维的范数是实心的，则上确界范数也是实心的；若每个纤维的范数序连续，则直和的范数也序连续。直积、有限 $ell^p$-直积以及模型空间 $c_0(ell^p)$ 都继承序连续性。等距性却不能保证序有界：令 $cal(K) = (plus.o.big_(n=0)^infinity ell_2^(2^n)(bb(R)))_(c_0)$，在第 $n$ 块上作用归一化的 Walsh–Hadamard 矩阵（正交且对合），得到范数为 $1$ 的分块对角算子 $T$。取正元 $w$，其第 $n$ 块为 $(n+1)^(-1) 2^(-n/2) (1, dots, 1)$，则 $T$ 作用于区间 $[0, w]$ 所得的集合在 $cal(K)$ 中无上界，故 $T$ 不是序有界算子。

#definition[$C^1_0(bb(R))$][
  $C^1_0(bb(R))$ 是由所有连续可微函数 $f : bb(R) -> bb(R)$ 组成的空间，其中 $f(x) -> 0$ 且 $f'(x) -> 0$（$abs(x) -> infinity$），范数取
  $ norm(f) = op("sup")_(x in bb(R)) abs(f(x)) + op("sup")_(x in bb(R)) abs(f'(x)) $。
]

映射 $f mapsto (f, f')$ 是到 $C_0(bb(R)) times C_0(bb(R))$（取 $ell^1$-范数）的线性等距嵌入，故 $C^1_0(bb(R))$ 是 Banach 空间，其中的收敛等价于函数与导数同时一致收敛。紧支光滑函数自然地落入该空间。取支集在 $[-1, 1]$ 内的非负磨光核 $eta$（积分为 $1$）与在 $[-1/4, 1/4]$ 上等于 $1$ 的光滑截断函数 $chi$，则 $M_(eta, chi, T) f = (f star eta_T) chi(dot.c / T)$（$T > 0$）是 $C^1_0(bb(R))$ 上的连续线性算子，且当 $T -> infinity$ 时 $M_(eta, chi, T) f -> f$。因此试验函数在 $C^1_0(bb(R))$ 中稠密，两个取值于 Hausdorff 拓扑向量空间的连续线性映射只要在试验函数上一致便处处相同。导数在无穷远处消失的条件不可省去：$g(x) = sin(x^2) / sqrt(1 + x^2)$ 连续可微且在无穷远处消失，但 $g'$ 不趋于 $0$。

#theorem[$C^1_0(bb(R))$ 的 Riesz 表示定理][
  每个连续实线性泛函 $ell$ 都可写成
  $ ell(f) = integral f dif nu + integral f' dif mu $，
  其中 $nu$、$mu$ 是全变差正则的有限符号 Borel 测度；每个连续实线性复值泛函 $Lambda$ 都可写成
  $ Lambda(f) = integral f dif nu + i integral f' dif mu $，
  其中 $nu$、$mu$ 是复 Borel 测度。
]

#proof[
  把泛函限制到两个坐标上，分别应用 $C_0(bb(R))$ 上的 Riesz 表示定理，再借助试验函数的稠密性把所得的测度对延拓为全空间上的表示。
]

反之，每一对这样的测度都给出连续线性泛函，其算子范数不超过两个全变差的最大值；例如 $(delta_0, delta_0)$ 给出非零泛函 $f mapsto f(0) + i f'(0)$。表示并不唯一：若复测度 $w$ 支于某个紧区间且总质量为零，则测度对 $lr((i w, w((-infinity, dot.c]) dif t))$ 表示零泛函，光滑情形即 $lr((i w' dif t, w dif t))$，其中 $w$ 为紧支的 $C^1$ 函数。这是分部积分公式的直接体现。

#example[表示的不唯一性][
  测度对 $lr((i (delta_0 - delta_1), 1_([0, 1]) dif t))$ 中的两个测度都非零且全变差正则，但它所定义的泛函在 $C^1_0(bb(R))$ 上恒为零。
]
