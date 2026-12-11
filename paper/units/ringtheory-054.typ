== Frobenius 型环、Rees 代数与实谱

设 $R$ 为结合环。对 $S subset.eq R$，令
$ "Ann"_l(S)=lr(\{x in R | forall s in S, x s=0\}), quad "Ann"_r(S)=lr(\{x in R | forall s in S, s x=0\}) $
二者构成子集与单侧理想之间的反调 Galois 联络，交换时二者重合。正则左模或右模为内射模的环分别称为左自内射环或右自内射环；左右自内射且左右 Artin 的环称为拟 Frobenius 环。

#theorem[自内射与拟 Frobenius 判别][
若 $R$ 为左 Noether 环，则 $R$ 左自内射当且仅当每个主右理想均满足
$ "Ann"_r("Ann"_l(a R))=a R $
且对任意左理想 $I_1,I_2$ 有
$ "Ann"_r(I_1 inter I_2)="Ann"_r(I_1)+"Ann"_r(I_2) $
若 $R$ 左 Artin 且左自内射，则 $R$ 为拟 Frobenius 环。拟 Frobenius 环的左右零化子给出左右理想格的反序同构，其左模投射当且仅当内射；有限长度模之间的非退化双线性配对也诱导子模格的反序同构。
]
#proof[
第一个等价由 Baer 判据及 Ikeda–Nakayama 的延拓论证得到。左 Artin 情形下，将单位分解为原始正交幂等元，并比较不可分解投射模的单模基座，再应用 Eilenberg–Nakayama 对称性。拟 Frobenius 环是 Noether 环，故 Bass–Papp 定理保证内射模直和仍内射；Zorn 引理进一步把内射模分解为投射—内射直和项。正交对偶则由有限长度归纳得到。
]

Bass–Papp 定理说明，任意内射左模的直和仍内射当且仅当 $R$ 为左 Noether 环。主左理想所成集合有限且按包含全序的环称为左链环；左右链条件同时成立时称为链环，而链环必为拟 Frobenius 环。

对有限环，圆值加性特征标 $chi$ 称为生成特征标，若映射 $a arrow.r (x arrow.r chi(a x))$ 是 $R$ 到全部圆值加性特征标的双射。具有生成特征标的有限环称为有限 Frobenius 环；这一概念不要求交换性。生成特征标满足正交关系
$ sum_(x in R) chi(a x)=cases(op("card")(R) & a=0, 0 & a != 0) $
非零剩余类环、有限域以及有限 Frobenius 环上的矩阵环均为其例。

以下设 $R$ 为交换环，$I$ 为理想。Rees 代数定义为
$ cal(R)(I)=lr(\{f in R lr([T]) | forall n in bb(N), "coeff"_n(f) in I^n\}) $
其 $n$ 次齐次部分由 $I^n T^n$ 组成。扩张 Rees 代数
$ cal(E)(I)=R lr([I T,T^{-1}]) subset.eq R lr([T,T^{-1}]) $
具有内部 $bb(Z)$ 分次，负次数部分为整个 $R$。对理想族 $(L_i)_i$，多分级 Rees 代数要求多重指数为 $nu$ 的系数属于 $product_i L_i^(nu_i)$。多中心扩张则由形如 $x/a^nu$ 的代表元构成，并使各中心元成为非零因子、相应理想包含于其生成的主理想。

模 $J$ 的纤维锥定义为 $cal(F)(I,J)=cal(R)(I)/(J cal(R)(I))$；局部环中取极大理想即得特殊纤维环，其 Krull 维数称为 $I$ 的解析展度。一次齐次映射 $I arrow.r cal(R)(I)$ 诱导满射
$ op("Sym")_R(I) arrow.r.twohead cal(R)(I) $
其核称为 Rees 挠理想；该映射为单射时，称 $I$ 为线性型理想。

#theorem[Rees 代数的退化、约化与稳定性][
记 $u=T^{-1}$，则有
$ cal(E)(I)/(u) tilde.eq op("gr")_I(R), quad cal(R)(I)/(I cal(R)(I)) tilde.eq op("gr")_I(R), quad cal(E)(I)/(u-1) tilde.eq R $
若 $I$ 有限生成且 $K subset.eq I$，则 $cal(R)(I)$ 是 $cal(R)(K)$ 上的有限模当且仅当 $K$ 是 $I$ 的约化；此时各纤维锥的 Krull 维数相同，特别地，局部环中 $K$ 与 $I$ 的解析展度相等。若 $R$ 为 Noether 环，则序列 $op("Ass")_R(R/I^t)$ 从某项起稳定。
]
#proof[
三个商环的同构由 Laurent 分次及常数项映射直接给出。约化与模有限性的等价来自有限生成和整依赖，并经纤维锥之间的有限同态推出维数不变。伴随素数的稳定性利用短正合列
$ 0 arrow.r I^n/I^(n+1) arrow.r R/I^(n+1) arrow.r R/I^n arrow.r 0 $
以及伴随分次环的 Noether 性和有限多个伴随素数。
]

线性型可由生成族的核是否由一次齐次线性关系生成来刻画，并在平坦扩张下上升、忠实平坦扩张下下降且可局部检验；零理想、正则主理想及长度至二的正则序列均为线性型。引入变形变量再消去可得到 Rees 定义理想及其 Gröbner 基。Jacobian 对偶模去基环极大理想后唯一，Taylor 矩阵给出单项式合冲；对图的边理想，Rees 定义理想的收缩为环面理想，偶闭道与相邻边分别给出二项式关系和线性关系。

#definition[实谱][
交换环 $R$ 的实谱 $op("Sper")(R)$ 是所有素锥 $alpha subset.eq R$ 的集合；这里 $alpha$ 是包含 $1$ 且对加法、乘法封闭的子集，满足 $alpha union (-alpha)=R$，并且 $alpha inter (-alpha)$ 为素理想。支撑映射
$ op("supp")(alpha)=alpha inter (-alpha) $
取值于 $op("Spec")(R)$。Harrison 拓扑由严格正性开集
$ cal(P)(f)=lr(\{alpha in op("Sper")(R) | -f in.not alpha\}) $
生成。
]

实谱非空当且仅当 $R$ 半实；所有支撑的交给出零理想的实根式，故 $R$ 形式实当且仅当该交为零。支撑映射连续，Harrison 拓扑中的特化关系恰为素锥包含关系，因此实谱是 $T_0$ 空间；环同态还以反变方式诱导实谱之间的连续映射。
