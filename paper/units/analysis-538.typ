== Banach 格上的算子与弱紧性类

设 $E$ 为实 Banach 格，记 $E^*$ 为其序对偶，$B_E$ 为闭单位球。对 $A subset E$，其#emph[实体包]为 $op("sol")(A) = lr(\{ y in E : exists x in A, abs(y) <= abs(x) \})$。序列 $(x_n)$ 称为#emph[不交的]，若对任意 $m != n$ 有 $abs(x_m) and abs(x_n) = 0$。

#definition[特殊子集类][
设 $A subset E$ 范数有界。$A$ 称为 #emph[limited 集]，若 $E^*$ 中每个弱\* 零序列在 $A$ 上一致收敛于零；称为 #emph[Dunford–Pettis 集]，若把弱\* 零序列换成弱零序列时同样成立。$A$ 称为 #emph[L-弱紧的]，若 $op("sol")(A)$ 中每个不交序列依范数收敛于零；称为 #emph[几乎序有界的]，若对每个 $epsilon > 0$ 存在 $u >= 0$ 使 $A subset [-u, u] + epsilon B_E$；称为 #emph[几乎 limited 的]，若 $E^*$ 中每个不交的弱\* 零序列在 $A$ 上一致收敛于零。
]

这些类对 ε-逼近封闭：若对每个 $epsilon > 0$，$A$ 都能被全有界集、相对范数紧集、相对弱紧集、limited 集、Dunford–Pettis 集、几乎序有界集或 L-弱紧集在 $epsilon$ 球内吸收，则 $A$ 本身属于相应的类；其中相对范数紧性、limited 与 Dunford–Pettis 三种情形需要空间完备。Aliprantis–Burkinshaw 的实体半范数逼近定理进一步给出，$A$ 为 L-弱紧集当且仅当对每个 $epsilon > 0$ 存在 $u in E^a$、$u >= 0$，使 $A subset [-u, u] + epsilon B_E$。这里 $E^a$ 是 $E$ 的#emph[序连续部分]，由使 $[0, abs(x)]$ 中每个不交序列依范数收敛于零的元素组成；它是实体子空间，本身是范数序连续的 Banach 格，每个 L-弱紧集都含于其中，且 $E^a = E$ 当且仅当 $E$ 的范数序连续。

#definition[算子类][
对连续线性算子 $T : X -> Y$，若 $T(B_X)$ 分别是 limited 集、几乎序有界集、L-弱紧集，则称 $T$ 为 limited 算子、半紧算子、L-弱紧算子；若 $T$ 把每个相对弱紧集或每个 limited 集映为 L-弱紧集，则分别称为几乎 L-弱紧算子与 limited L-弱紧算子。对 $T : E -> Y$，若它把每个序区间映为相对范数紧集、limited 集或相对弱紧集，则分别称为 AM-紧、序 limited 与序弱紧算子；若它把每个范数有界不交序列 $(x_n)$ 映为范数零列或弱零列，或对每个弱收敛序列 $(g_n) subset Y^*$ 有 $g_n (T x_n) -> 0$，则分别称为 M-弱紧、limited M-弱紧与几乎 M-弱紧算子；把输入换成不交的弱零列即得几乎 Dunford–Pettis 算子。算子族 $cal(F)$ 的相应性质由合并像 $union.big_(T in cal(F)) T(B_X)$ 定义。此外，$T : E -> F$ 称为#emph[序有界的]，若它把序区间映为序有界集；称为#emph[正则的]，若它是两个正算子之差。
]

#theorem[Meyer–Nieberg 对偶][
设 $X$ 为实赋范空间，$F$ 为实 Banach 格。则 $T : X -> F$ 为 L-弱紧算子当且仅当其伴随 $T^* : F^* -> X^*$ 为 M-弱紧算子。若 $F$ 的范数序连续，则 L-弱紧、半紧与几乎 limited 三类算子重合。
]

#proof[其基础是不交性对偶原理：对范数有界集 $A subset E$ 与 $B subset E^*$，$op("sol")(A)$ 中每个不交序列在 $B$ 上一致收敛于零，当且仅当 $op("sol")(B)$ 中每个不交序列在 $A$ 上一致收敛于零；取 $A = B_X$ 即可。]

由此可知 L-弱紧算子必弱紧，值域完备时的 M-弱紧算子也弱紧；而正算子之间的控制 $0 <= S <= T$ 保持 L-弱紧性、半紧性与序连续算子范数。

#theorem[Lozanovsky 定理][
设 $E$ 为实 Banach 格，$F$ 为范数序连续的实 Banach 格，$T : E -> F$ 正则。则 $T$ 有唯一的 Riesz–Kantorovich 模 $abs(T)$，且 $T$ 的算子范数序连续当且仅当 $T$ 同时为 L-弱紧与 M-弱紧算子。
]

#proof[范数序连续的 Banach 格在序区间上 Dedekind 完备，故 $abs(T) x$ 可由 $abs(y) <= x$ 时 $abs(T y)$ 的上确界构造。必要性来自不交序列上的估计，充分性则把 $T$ 分解为正负部后逐个逼近。]

若 $E$ 是 AL-空间，则由 Chen–Wickstead 定理，到 $F$ 的 L-弱紧算子必正则，其模保持算子范数并且仍为 L-弱紧。

#theorem[Dodds–Fremlin 刻画][
设 $E$ 为实 Banach 格，$Y$ 为实 Banach 空间。则 $T : E -> Y$ 序弱紧当且仅当对每个 $u >= 0$ 与 $[-u, u]$ 中每个不交序列 $(d_n)$ 有 $norm(T d_n) -> 0$。此时 $T$ 经过某个范数序连续的实 Banach 格分解。
]

#proof[必要性对 $T$ 与序区间典型嵌入的合成应用 Gantmacher 定理。充分性依赖 Bessaga–Pełczyński 的无 $c_0$ 准则：若值域不含 $c_0$ 的同构拷贝，则 $T$ 序弱紧；分解由 $c_0$ 上的级数算子构造。]

#corollary[Buhvalov 定理][
范数序连续的实 Banach 格具有 Gelfand–Phillips 性质，即其每个 limited 集相对范数紧。
]

#proof[此时主带投影是压缩的，而每个主带的对偶闭单位球弱\* 序列紧（可分情形由对偶球的弱\* 序列紧性，一般情形由 Amir–Lindenstrauss 引理），故各主带具有 Gelfand–Phillips 性质，再结合 Grothendieck 逼近引理。]

在范数序连续的 Banach 格中，几乎 limited、L-弱紧与几乎序有界三类集合重合，且 $E$ 具有性质 (d)：不交弱\* 零序列的模序列仍弱\* 零。对偶侧的判据是：$E^*$ 单调完备，故其范数序连续当且仅当它是 KB-空间，当且仅当 $E$ 中每个范数有界不交序列弱收敛于零。Elbour 定理指出，若 $E^*$ 的格运算弱\* 序列连续，则几乎 limited 集就是 limited 集。

这套理论在 $c_0$ 与 $ell^infinity$ 上分离得最清楚。Phillips 引理断言，若 $(f_n)$ 是 $ell^infinity$ 上的弱\* 零序列，则 $sum_k abs(f_n (e_k)) -> 0$；由此 $c_0$ 的单位球经自然嵌入在 $ell^infinity$ 中是 limited 集，该嵌入是 limited 算子。但在 $c_0$ 自身中，单位球不是几乎 limited 的，坐标泛函给出反例，故 $c_0$ 不具有对偶不交 Schur 性质，而 $ell^infinity$ 具有。Elbour–Afkir–Sabiri 判据则表明，若到非平凡空间 $Y$ 的每个紧算子 $T : E -> Y$ 都几乎 M-弱紧，则 $E^*$ 是 KB-空间。离散且范数序连续的 Banach 格的序区间相对范数紧；无穷维范数序连续的赋范 Riesz 空间含有由非负单位向量组成的不交序列，而序连续而非 KB 的 Banach 格含有 $c_0$ 的同构拷贝。
