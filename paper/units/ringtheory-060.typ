== 素谱、扎里斯基格与斯坦利深度

设 $R$ 为交换环。$"Spec" R$ 的可构造拓扑由基本开集 $D(f)$ 及其补集生成；有限布尔组合称为可构造集，可构造集的任意交称为 pro-可构造集。

#theorem[谱态射与可构造集][若 $f:R->S$ 为环同态，则素理想收缩给出谱映射 $"Spec" S->"Spec" R$；在可构造拓扑下它连续且为真映射，因而是闭映射。若 $Z$ 为 pro-可构造集，其像仍为 pro-可构造集且拟紧，作为子空间是谱空间，其 Zariski 闭包等于特化闭包。子集 $E subset "Spec" R$ 可构造，当且仅当存在有限呈现同态 $f:R->S$，使 $E$ 为 $"Spec" S->"Spec" R$ 的像。]

#proof[基本开集的原像仍为基本开集；可构造拓扑中紧空间到 Hausdorff 空间的连续映射为真。有限呈现代数实现有限布尔运算，反向则由可构造拓扑中的闭性得到。]

在 $"Spec" bb(Z)$ 中，$\{f r a k t u r(0)\}=inter.big_(n>=1)D(n)$ 是 pro-可构造而非可构造的；$D(2)$ 与闭点 $\{f r a k t u r(2)\}$ 则给出正面例子。

极大谱是素谱的拓扑子空间，基本开集成基且空间拟紧。Jacobson 环的两种谱具有相同的开、闭集格；零维时二者同胚，并等价于素谱具有 $T_1$、Hausdorff、全分离性以及可构造拓扑与 Zariski 拓扑相同。Boolean 环同构于其素谱开闭集所成的 Boolean 环。记 $J(R)$ 为 Jacobson 根，则 $R$ 半局部当且仅当 $R/J(R)$ 为 Artin 环；中国剩余定理给出
$ R/J(R) tilde.equiv product_(f r a k t u r(m) in "Max" R) R/f r a k t u r(m) $，
且该商为半单环。对子模类 $D$，以 $V_D(N)=lr(\{L in D | N subset.eq L\})$ 为闭子基的结构空间是 $T_0$ 空间，特化序为包含；有限生成模的真子模结构空间是谱空间，Noetherian 情形下谱性等价于不可约闭集有泛点。

#definition[Zariski 格与 Joyal 支撑][将 $R$ 放宽为交换半环。有限生成元列表按所生成理想的根相等取商，得到 Zariski 格 $cal(L)(R)$；映到根理想是序嵌入，单元素列表代表 $D(f)$。到有界分配格 $L$ 的 Joyal 支撑是满足
$ d(1)=top, quad d(0)=bot, quad d(f g)=d(f) and d(g), quad d(f+g)<=d(f) or d(g) $
的映射 $d:R->L$。每个格元素都是有限个基本支撑的并。]

#theorem[Joyal 泛性质与无点比较][任意 Joyal 支撑唯一延拓为有界格同态 $cal(L)(R)->L$，故支撑与有界格同态等价。半环同态诱导协变格同态；局部化给出
$ cal(L)(R_f) tilde.equiv lr(\{u in cal(L)(R) | u<=D(f)\}) $。
在经典情形下，$cal(L)(R)$ 与 $"Spec" R$ 的紧开集偏序同构。]

#proof[根理想的逐项幂判据使构造良定义，基本支撑生成整个格，故延拓唯一。局部化与紧开集的比较分别由下降集分解和基本开集基得到。]

现设 $K$ 为域，$S=K[x_i | i in sigma]$，并取 $bb(Z)^sigma$-分次 $S$-模 $M$。

#definition[Stanley 分解与深度][若 $m$ 齐次且乘法映射 $K[Z]->M$ 单射，则 $m K[Z]$ 称为 Stanley 空间。有限个 Stanley 空间的分次直和称为 Stanley 分解，其深度为各变量集大小的最小值；模的 Stanley 深度是所有分解深度的上确界：
$ "sdepth"(M)=op("sup")_(cal(D)) op("min")_i abs(Z_i) $。
标准 $bb(Z)$-分次由总次数给出，是多重分次的粗化。Hilbert 分解把分次向量空间写成有限个分次代数 retract 的移位直和；Hilbert 深度是各 retract 模分次深度最小值的上确界。普通分次深度取齐次极大理想对 $M$ 的 grade，Stanley 猜想断言其不超过 $"sdepth"(M)$。]

#lemma[短正合列与滤过][若 $0->U->M->N->0$ 是分次短正合列，则
$ op("min")("sdepth" U,"sdepth" N)<="sdepth" M $。
齐次升滤过给出相继商深度最小值对 $"sdepth" M$ 的下界；每个有限生成分次模均存在 Stanley 分解。]

#proof[沿满射提升 $N$ 的齐次生成元，并与 $U$ 的分解合并即可。滤过逐层应用该构造，有限生成模的情形由 Noetherian 归纳得到。]

零模的深度为 $infinity$；非零有限变量模满足 $"sdepth" M<=abs(sigma)$，取等号时 $M$ 自由。单项式子商的深度由指数锥分割刻画，平方自由情形则由 Boolean 区间分割刻画，并可转化为相邻次数层之间的包含匹配。有限生成 $bb(Z)$-分次模具有齐次素滤过，乘以不属于素理想的变量使相应素商的 Krull 维数下降一。有限变量时，多重分次 retract 与 $bb(Z)$-分次 retract 均可化为坐标情形，并有
$ "sdepth"_1(M)<="hdepth"_1(M), quad "sdepth"_n(M)<="hdepth"_n(M)<="hdepth"_1(M) $。

#theorem[Hilbert–Serre 分子与 Uliczka 正性定理][设 $sigma$ 有限，$M$ 为有限生成 $bb(Z)$-分次 $S$-模，并记
$ "HP"_M(X)=sum_(j in bb(Z)) op("dim")_K M_j X^j $。
若 $M$ 非零且非负分次，则存在唯一 $G in bb(Z)[X]$，使 $(1-X)^d"HP"_M(X)=G(X)$ 且 $G(1)>0$，其中 $d$ 为 $M$ 的 Krull 维数。对任意 $M$，$"hdepth"_1(M)$ 等于使 $(1-X)^e"HP"_M(X)$ 的 Laurent 系数全非负的 $e$ 的上确界；非负分次时可改用形式幂级数。若 $M$ 非零，该上确界是有限最大值，且不超过 $d$。]

#proof[Hilbert–Serre 定理给出有理展开及分子在 $1$ 处的正性。对正分子作 Uliczka 的非负有理分解即可得到充分性；系数最终严格为正及维数上界给出反向结论和有限性。]

取齐次极大理想 $f r a k t u r(m)=(x_i | i in sigma)$。当 $sigma$ 有限非空时，Boolean 区间分割的上下界与上述正性定理给出
$ "sdepth"(f r a k t u r(m))="sdepth"_1(f r a k t u r(m))="hdepth"_n(f r a k t u r(m))="hdepth"_1(f r a k t u r(m))=ceil(abs(sigma)/2) $。
例如在 $bb(Q)[X_0,X_1,X_2]$ 中，该值等于 $2$。
