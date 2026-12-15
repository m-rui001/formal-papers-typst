#import "/paper/lib/preamble.typ": *
#let unit-label = "最优化"
#set document(title: "最优化（2/2）——Optimization", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[最优化（2/2）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Optimization]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[50 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 单调算子、极大单调性与分裂方法

设 $B$ 为实赋范空间，$B^*$ 为其强对偶空间，以 $(x^*,x)$ 表示对偶配对。对 $T:B -> B^*$，若对所有 $u,v in B$ 有 $(T u - T v,u-v) >= 0$，则称 $T$ 单调；若 $u != v$ 时不等式严格，则称严格单调。若对每个 $u,v$，实函数 $t |-> (T(u+t v))(v)$ 连续，则称 $T$ 半连续；若 $T$ 将每个闭球映为范数有界集，则称有界；若 $frac((T u)(u),norm(u)) -> +infinity$ 当 $norm(u) -> infinity$，则称强制；若存在 $R>0$ 使 $norm(u)>R$ 时 $Gamma(u) < (T u)(u)$，则称 $T$ 相对 $Gamma in B^*$ 几乎强制。

这些性质对加法、非负伸缩、减去固定对偶泛函及连续线性扰动稳定；严格单调算子必单射，强制算子相对任意对偶泛函均几乎强制。

#theorem[Browder--Minty 满射定理][设 $B$ 为自反实 Banach 空间，$T:B -> B^*$ 单调、半连续，并相对某 $Gamma in B^*$ 几乎强制，则存在 $u in B$ 使 $T u = Gamma$。若 $T$ 严格单调，则解唯一；若 $T$ 强制，则对每个 $Gamma in B^*$ 均唯一可解。]

#proof[关键是把方程化为有限维或可分的 Galerkin 逼近，并在弱拓扑下对截断算子族应用 KKM 相交定理。先得到有界弱收敛的近似解，再由半连续性把极限代入。Minty 的单调性技巧消去残余项，故极限确为解；严格单调性随即给出唯一性。]

转向集值算子。设 $H$ 为实内积空间，$A:H -> cal(P)(H)$。若对任意 $u in A(x)$、$v in A(y)$ 有 $chevron.l x-y,u-v chevron.r >= 0$，则称 $A$ 单调；若其图像不能真扩张为另一单调算子的图像，则称极大单调。对 $gamma>0$，方程 $y in x + gamma A(x)$ 的解集称为预解式 $J_(gamma A)(y)$。

#theorem[Minty 定理与预解式][设 $H$ 为实 Hilbert 空间。则 $A$ 极大单调当且仅当 $A$ 单调且 $I+A$ 满射；等价地，对每个 $gamma>0$ 和 $y in H$，方程 $y in x + gamma A(x)$ 有唯一解 $x=J_(gamma A)(y)$。预解式 $J_(gamma A)$ 牢固非扩张，其不动点集等于 $A$ 的零点集；当 $A$ 是闭凸集 $C$ 的法锥时，$J_(gamma A)$ 就是到 $C$ 的度量投影。]

由预解式、度量投影及更一般的切割算子可见牢固非扩张与强拟非扩张的联系；它们的不动点集凸且强序列闭，在公共不动点非空时，严格正凸组合及有限复合仍保持相应性质。对偶 Banach 空间中的极大单调性可由 Fitzpatrick 函数 $F_A$ 刻画：$x^* in A(x)$ 当且仅当 $F_A(x,x^*)=(x^*,x)$。循环单调性等价于图像落在某凸势函数的次微分中；在 Hilbert 空间中，极大循环单调性恰为 $Gamma_0$ 势函数的次微分。

#theorem[分裂方法的收敛性][设 $H$ 为实 Hilbert 空间，$A$ 极大单调，$B$ 为 $beta$-余强制且 $beta>0$。若 $gamma in (0,2 beta)$、$A+B$ 有零点，且 $lambda_n in [0,2-gamma/(2 beta)]$ 并满足相应非可和条件，则
$ x_(n+1) = (1-lambda_n)x_n + lambda_n J_(gamma A)(x_n - gamma B(x_n)) $
弱收敛到零点；无松弛时亦然。道格拉斯–拉赫福德算子的不动点与 $A+B$ 的零点对应，在 $lambda in (0,2)$ 下为 $lambda/2$-平均，若满足误差界则线性收敛。Tseng 前向–后向–前向法把单值部分放宽为单调 $L$-Lipschitz，在 $gamma L<1$ 时仍弱收敛。]

此外，带误差的大步长混合近端外梯度法给出点态 $O(1/k)$ 残差界与遍历 $O(k^(-3/2))$ 复杂度；Halpern 与反射 Halpern 迭代在正半定算子半范数下具有 $O(1/(k+1))$ 速率，自适应 $e^(-1)$ 衰减重启在误差界假设下线性收敛。预解式族关于步长参数联合牢固非扩张，这一性质支撑上述分裂格式的稳定性。

== 单调算子、预解式与分裂算法

#definition[坐标单调性][设 $n$ 为有限指标集，记
$ bb(R)_+^n = lr(\{ x in bb(R)^n | forall i, 0 <= x_i \}) . $
称实值函数 $f$ 在 $bb(R)_+^n$ 上坐标单调，若 $x,y in bb(R)_+^n$ 且逐坐标 $x_i <= y_i$ 时总有 $f(x) <= f(y)$；若在 $x != y$ 时总有严格不等式，则称严格坐标单调。]
这一定义等价于乘积偏序下的单调性；在有限指标集上，也等价于每次只增大一个坐标时的单调性。非负加权坐标和、正权加权和、坐标和及幂和给出例子，而逐坐标最大值只坐标单调而不严格。

#theorem[强制极小][设 $S$ 为拓扑空间的非空闭子集，$f:S->bb(R)$ 下半连续，且当点在 $S$ 中离开每个紧集时 $f$ 趋于 $+infinity$。则 $f$ 在 $S$ 上达到全局极小。特别地，$bb(R)_+^n$ 上的坐标单调函数沿余紧方向强制，当且仅当它沿每条正坐标射线 $t |-> f(t e_i)$ 趋于 $+infinity$。]
连续映射将闭集映入非负象限时，上述极小存在性可传给复合函数。

以下设 $H$ 为实希尔伯特空间。集合值算子 $A:H->cal(P)(H)$ 称为单调，若 $u in A(x)$、$v in A(y)$ 时
$ chevron.l x-y, u-v chevron.r >= 0 ; $
不能真扩充时称为极大单调。预解式 $J_(gamma A)=(I+gamma A)^(-1)$ 与 Yosida 近似是基本工具：极大单调算子的预解式处处唯一存在且非扩张，Yosida 近似为 $gamma^(-1)$-Lipschitz 且 $gamma$-余强制，其图由预解式参数化；当 $gamma -> 0^+$ 时 Yosida 近似强收敛到 $A(x)$ 的最小范数元，当 $gamma -> infinity$ 时预解式强收敛到零集上的度量投影。预解式演算对平移、缩放及逆算子封闭，次微分 $partial phi$ 的预解式就是近端映射。

#theorem[极大单调和定理][设 $A,B:H->cal(P)(H)$ 为极大单调算子。若 $op("dom")(A)=H$，则 $A+B$ 极大单调；若 $op("dom")(B)=H$，结论相同。]
去掉全定义域条件时结论一般会失效。

对真闭凸函数 $f,g$ 与 $sigma>0$，近端 Douglas–Rachford 算子为
$ T(w)= w+op("prox")_(sigma g)(2 op("prox")_(sigma f)(w)-w)-op("prox")_(sigma f)(w) . $

#theorem[Douglas–Rachford 的 KKT 刻画][设 $f,g$ 为真闭凸函数，$sigma>0$。点 $w$ 是上述算子的不动点，当且仅当存在 $d^*, nu^*$ 使 $nu^* in partial f(d^*)$、$-nu^* in partial g(d^*)$ 且 $w=d^*+sigma nu^*$；此时 $d^*$ 是 $f+g$ 的全局极小点。]
当松弛参数 $omega in (0,2)$ 时，松弛迭代满足 Fejér 下降，有限维中在精确或可和误差下收敛到极小点。三算子 Davis–Yin 分裂把上述格式统一：当 $A,B$ 极大单调、$C$ 为 $beta$-余强制且 $0<gamma<=2 beta$ 时，所得算子是 $2 beta/(4 beta-gamma)$-平均的，并满足
$ op("zer")(A+B+C)=J_(gamma B)(op("Fix")(T)) ; $
取 $C=0$ 或 $B=0$ 分别回到 Douglas–Rachford 与前向–后向分裂。

#theorem[Tseng 前向–后向–前向的线性收敛][设 $C$ 非空闭凸，$G$ 在 $C$ 上 $mu$-强单调且全局 $L$-Lipschitz。取 $0<s L<1$，令
$ tilde y = op("proj")_C(y - s G(y)), quad y^+ = tilde y - s (G(tilde y)-G(y)) . $
若 $y_*$ 解变分不等式，则
$ norm(y^+ - y_*)^2 <= (1 - omega(mu,L,s)) norm(y-y_*)^2, quad omega(mu,L,s) = frac(2 mu s (1-s^2 L^2), 2 mu s + (1-s^2 L^2)) . $
因此迭代、投影中点及包含残差均以该率线性收敛。]

称 $T$ 为 $alpha$-强拟非扩张，若对每个不动点 $y$ 有
$ norm(T x-y)^2 + alpha norm(x-T x)^2 <= norm(x-y)^2 . $

#theorem[Krasnoselskii–Mann 迭代][设 $T$ 为 $alpha$-强拟非扩张且有不动点，松弛参数 $gamma_k in [0,1+alpha]$。则 $z_(k+1)=(1-gamma_k)z_k+gamma_k T z_k$ 为 Fejér 单调，且加权残差平方可和。若 $gamma_k(1-gamma_k+alpha)$ 最终有正下界，则 $z_k-T z_k -> 0$；在希尔伯特空间中若 $T$ 弱闭零，则迭代弱收敛到不动点，并有遍历 $O(1/ sqrt(k))$ 残差率。]

变度量版本将上述收敛替换为 $M$-范数，得到加权 Opial 弱收敛和预处理前向–后向分裂。非平稳 Douglas–Rachford 通过步长平移保持预解式，在零集非空时弱收敛。次微分流给出 $0 in u'+partial phi(u)$ 与演化变分不等式解的等价、最小选择原理及 Bruck 弱收敛；$abs(x)$ 的流在有限时间到达零，而 $e^(-x)$ 的流趋于下确界却无最小值并逃向无穷。伪单调、鞍点次微分、多面体误差界、Seeger 交替投影与子空间耦合 ADMM 也由同一套极大单调性与 Opial 工具处理。

== 标准干扰函数、成对单调性与复合预解式

#definition[标准干扰函数][
设 $S$ 为有限非空指标集，$I: bb(R)_+^S -> bb(R)_+^S$。若对任意 $q in bb(R)_+^S$，均有 $I(q)_k>0$、坐标单调，且对 $0<beta<1$ 有 $I(beta q)_k > beta I(q)_k$，则称 $I$ 为标准干扰函数；若坐标单调可加强为严格单调，则称为严格标准干扰函数。可行功率盒为
$ cal(P)(p^"max") = lr(\{ q in bb(R)_+^S | forall k, q_k <= p_k^"max" \}) . $
用户 $k$ 在 $q$ 处的信干噪比为 $q_k / I(q)_k$，所有用户中的最小值为 $gamma_I(q)=min_k q_k/I(q)_k$。
]

#theorem[最大最小信干噪比][
设 $I$ 为标准干扰函数且在 $cal(P)(p^"max")$ 上连续，则 $gamma_I$ 在 $cal(P)(p^"max")$ 上取得最大值。若各 $p_k^"max">0$，任一最优向量 $q^*$ 都满足 $gamma_I(q^*)>0$ 且各坐标为正。进一步，若存在 $t^*>0$ 使
$ q^*_k=t^* I(q^*)_k quad (forall k) $
并在某个指标处触及上界，则 $q^*$ 是全局最优；当 $I$ 严格标准时，反之亦然，且全局最优向量唯一。
]

上述结论的关键是缩放不等式：任一可行向量可与饱和坐标比较，经单调性和缩放估计得到其最小信干噪比不超过平衡值；严格标准性保证取等时坐标逐项一致。

#definition[成对单调性与正则性][
设 $D$ 是实内积空间中的非空集合。对集合值算子 $F_1,F_2:D -> 2^cal(H)$，若任取 $x_i in F_1(x)$、$y_i in F_1(y)$、$u_i in F_2(x)$、$v_i in F_2(y)$ 都有
$ chevron.l x_i-y_i, u_i-v_i chevron.r >= 0 , $
则称 $(F_1,F_2)$ 成对单调；单值情形只需对任意 $x,y$ 验证相应不等式。将右端加强为 $alpha norm(x-y)^2$ 时，称为 $alpha$-强成对单调。对单值映射 $A,v$，若
$ norm(A x-A y) <= L norm(v x-v y), $
则称为 $L$-成对 Lipschitz；若
$ c norm(A x-A y)^2 <= chevron.l A x-A y, v x-v y chevron.r , $
则称为 $c$-成对余强制。取 $v$ 为恒等映射时，这些概念分别还原为通常的单调性、强单调性、Lipschitz 性和余强制性。
]

#theorem[成对单调性的基本推论][
若 $(A,v)$ 为 $alpha$-强成对单调，$(B,v)$ 为成对单调，则 $A+B$ 的零点至多一个。若 $(B,v)$ 成对单调而 $(A,v)$ 为 $alpha$-余强制，则 $A$ 在 $A+B$ 的零点集上为常值。又若 $A$ 为 $L$-Lipschitz、$v$ 为 $L_v$-Lipschitz 且 $(A,v)$ 为 $alpha$-强成对单调，则在空间非平凡时 $alpha <= L L_v$；若 $(v,A)$ 为 $alpha$-余强制且 $(A,v)$ 为 $L$-成对 Lipschitz，而 $v$ 不是常值映射，则 $alpha <= L$。
]

#definition[$R$-连续与序列闭图][
设 $E,F$ 为实赋范空间，$A:E -> 2^F$，且 $x_0 in op("dom") A$。若存在 $sigma>0$ 及非减函数 $rho$，满足 $rho(0)=0$、当 $r>0$ 趋于 $0$ 时 $rho(r) -> 0$，使得对 $norm(x-x_0)<=sigma$ 及 $y in A(x)$，总存在 $y_0 in A(x_0)$ 满足
$ norm(y-y_0) <= rho(norm(x-x_0)), $
则称 $A$ 在 $x_0$ 处 $R$-连续。去掉局部半径限制即为全局 $R$-连续；若对任意紧集 $K subset.eq F$，上述估计可限制在 $y in A(x) inter K$ 上统一选取，则称为紧 $R$-连续。类似地，若 $x_n -> x_0$、$y_n in A(x_n)$、$y_n -> y_0$ 必推出 $y_0 in A(x_0)$，则称 $A$ 在 $x_0$ 处有序列闭图；将 $x_n$ 的收敛换为弱收敛即得到弱到强序列闭图。
]

若 $A$ 在 $0$ 处有序列闭图并把某去心闭球映入紧集，则 $A$ 在 $0$ 处 $R$-连续；反之，紧 $R$-连续且 $A(0)$ 闭等价于在 $0$ 处有序列闭图。这些准则也给出 $R$-连续成立与失效的具体极端例子。

在完备实内积空间中，Opial 原理指出：若 $norm(x_n-z)$ 对某非空集合中的每个 $z$ 都收敛，且所有弱聚点均属于该集合，则序列弱收敛；此外，满足 $norm(x-y)<=C norm(v x-v y)$ 的线性映射必有连续左逆，并保持这种反向弱收敛。这些工具用于复合预解式。

对 $F:cal(H)->2^cal(H)$ 和 $v:cal(H)->cal(H)$，定义变换预解式和扭曲预解式
$ T_F^v(w)=v lr((F+v)^(-1)(w)), quad J_F^v(x)=(F+v)^(-1)(v x) . $

#theorem[复合预解式与强收敛][
若 $(F,v)$ 成对单调，则 $T_F^v$ 处处至多单值，其不动点集等于 $v$ 作用于 $F$ 的零点集所得的像；当 $F+v$ 满射时，其单值选择为牢固非扩张映射。若进一步 $v$ 在定义域上单射，则 $J_F^v$ 也至多单值。对 $alpha$-强成对单调且 $L$-Lipschitz 的 $v$，当 $gamma>0$ 且 $gamma B+v$ 满射时，$T_(gamma B)^v$ 的 Lipschitz 常数不超过 $lr((1+alpha gamma \/ L^2))^(-1)$；相应地，$J_F^v$ 的像收缩及原变量稳定性也由同一常数控制。最后，对含不动点的 $1$-Lipschitz 映射，在步长最终非负并满足经典 Halpern–Wittmann 条件时，迭代 $y_(k+1)=lambda_k u+(1-lambda_k)T(y_k)$ 强收敛到不动点。
]

== 多目标优化：帕累托效率、标量化与一阶理论

设 $U$ 为决策空间，$S subset.eq U$ 为可行集，$iota$ 为有限指标集，$J: U -> bb(R)^iota$ 为目标映射，记 $J(u)_i$ 为第 $i$ 个目标值。多目标优化的核心是在目标向量之间建立偏序，并由此区分可行点的效率。

#definition[强支配与帕累托效率][
对 $y,z in bb(R)^iota$，若 $forall i, y_i < z_i$，称 $y$ 强支配 $z$。称 $u^* in S$ 为弱帕累托有效，若不存在 $u in S$ 使 $J(u)$ 强支配 $J(u^*)$；称 $u^*$ 为帕累托有效，若不存在 $u in S$ 使 $J(u) <= J(u^*)$ 按分量成立且 $J(u) != J(u^*)$。当 $iota$ 非空时，帕累托有效蕴涵弱帕累托有效。
]

加权和是最基本的标量化。对 $w in bb(R)^iota$，令
$ W_w(u) = sum_(i in iota) w_i J(u)_i . $

#theorem[加权和与切比雪夫标量化][
若 $w_i > 0$ 对所有 $i$ 成立，则 $W_w$ 在 $S$ 上的任一极小点均帕累托有效；若 $w_i >= 0$ 且极小点唯一，结论仍成立。归一化权 $w_i / n_i$（$n_i>0$）不改变上述结论。凸情形下，$u^*$ 为 Geoffrion 恰当有效当且仅当存在严格正权 $w$ 使 $u^*$ 极小化 $W_w$；此时 Geoffrion 恰当有效与 Benson 恰当有效等价。非凸情形加权和可能遗漏帕累托点，而加权切比雪夫目标
$ C_(w,z)(u) = max_i w_i abs(J(u)_i - z_i) $
给出完备刻画：若 $z < J(u)$ 对所有 $u in S$ 成立，则 $u^*$ 弱帕累托有效当且仅当存在严格正权 $w$ 使 $u^*$ 极小化 $C_(w,z)$；并且帕累托有效点可由 $w_i = (J(u^*)_i - z_i)^(-1)$ 捕获。
]#proof[
若正权极小点被另一可行点按分量改进，则加权和严格下降，矛盾；唯一性情形相同。凸情形的恰当有效刻画来自闭凸锥的支撑超平面引理。切比雪夫部分中，倒数权使 $C_(w,z)(u^*)=1$，而任何使所有坐标严格小于 $J(u^*)$ 的点都会给出小于 $1$ 的值，故弱帕累托有效性等价于该极小性。
]

另一类完备化是 $epsilon$-约束方法。对主指标 $i_0$ 与阈值向量 $epsilon$，令
$ S_epsilon(i_0) = lr(\{ u in S | forall i != i_0, J(u)_i <= epsilon_i \}) . $

#theorem[$epsilon$-约束完备性与字典序][
设目标空间为线性序。则 $u^*$ 帕累托有效当且仅当 $u^* in S$ 且对每个主指标 $i_0$，$u^*$ 在 $S_{J(u^*)}(i_0)$ 上极小化 $J_(i_0)$。另一方面，$u^*$ 是字典序极小点，当且仅当对每个 $i$，$u^*$ 在所有满足 $J(u)_j = J(u^*)_j$（$j<i$）的可行点上极小化第 $i$ 个坐标；字典序极小点必为帕累托有效。在有序半环上取相邻比无穷小的正权时，加权和严格保持字典序；对整数主目标且次目标差有界 $D<M$ 的情形，Big-$M$ 目标 $g + M f$ 等价于两级字典序。
]#proof[
若 $u^*$ 帕累托有效，并在某个 $S_{J(u^*)}(i_0)$ 上被改进，则该改进点按分量不超过 $J(u^*)$ 且在 $i_0$ 严格更小，矛盾。反之，若存在弱支配 $u^*$ 的点，取严格改进的坐标为主指标即得矛盾。字典序部分由逐层前缀极小化的定义直接得到。
]

字典序也可由锥序表达。在 $bb(R)^m$ 上定义字典序锥
$ K_m = lr(\{0\}) union lr(\{ z in bb(R)^m | exists k, z_k > 0 and forall i < k, z_i = 0 \}) . $
它闭、凸、尖且全序，并且 $y-x in K_m$ 等价于按字典序 $x <= y$。对集合 $A,B subset.eq bb(R)^iota$，上型关系 $A <=^u B$ 表示每个 $a in A$ 均被某个 $b in B$ 在上方控制，下型关系 $A <=^l B$ 表示每个 $b in B$ 均被某个 $a in A$ 在下方控制。二者与加权标量最小关系在相应条件下均为预序，严格关系蕴涵弱关系，并分别具有 Minkowski 锥差与锥和刻画。

一阶理论由梯度凸包给出。设 $E$ 为实内积空间，$g_i$ 为有限个梯度。MGDA 方向定义为
$ d = -min lr(\{ norm(u) | u in "conv" lr(\{g_i | i in iota\}) \}) $
所对应的最小范数点取负；等价地，$d=0$ 当且仅当 $0 in "conv" lr(\{g_i\})$，即一阶帕累托临界，并且 $chevron.l g_i, d chevron.r <= -norm(d)^2$。若令
$ C = lr(\{ v in E | forall i, chevron.l g_i, v chevron.r >= 0 \}) $
为非冲突锥，将每个 $g_i$ 正交投影到 $C$ 得到 $g_i^C$，并令 $d_U = sum_i g_i^C$，则 $norm(g_i^C)^2 <= chevron.l g_i, d_U chevron.r$，且 $d_U=0$ 当且仅当不存在方向 $v$ 使所有 $chevron.l g_i, v chevron.r <= 0$ 且至少一个严格小于；此外 $d_U=0$ 蕴涵 $d=0$。

在有不等式约束 $g_j(x) <= 0$ 的可行集上，若 $x$ 局部弱帕累托有效、各目标可微且 Abadie 约束规范成立，则存在乘子 $lambda_i >= 0$（不全为零）与 $mu_j >= 0$ 使
$ sum_i lambda_i nabla J_i(x) + sum_j mu_j nabla g_j(x) = 0, quad mu_j g_j(x) = 0 . $
凸情形下局部帕累托有效即全局帕累托有效，且弱帕累托有效与一阶帕累托临界一致。扩展实值函数 $u_0(x) = sup_(z in S) min_i (J_i(x) - J_i(z))$ 给出无参数判据：$u_0(x)=0$ 当且仅当 $x$ 弱帕累托有效。

有限总体的非支配排序由递归首层 $F_0 = \{ u in P | forall v in P, not (J(v) <= J(u) and J(v) != J(u)) \}$ 给出；各层为反链，并分割整个总体，且后一层每点被前一层某点严格支配。拥挤距离按每个坐标排序后相邻差求和，边界点取 $+infinity$，并在正坐标仿射变换下不变。超体积 $"HV"(Y, "ref") = "Leb"(union.big_(y in Y) [y, "ref"])$ 对帕累托过滤不变，且在正坐标仿射变换 $z_i |-> a_i z_i + b_i$ 下乘以 $product_i a_i$。

== 自然梯度：Fenchel 对偶、Sobolev 空间与谱预条件

#definition[配对共轭与镜像映射][
设 $X,Y$ 为实赋范空间，$B: X times Y -> RR$ 为连续双线性配对。对 $Phi:X->RR$，定义
$ Phi^*(y) = sup_(x in X) (B(x,y)-Phi(x)), $
称为 $Phi$ 关于 $B$ 的扩展实值 Fenchel–Legendre 共轭；上确界有限时取其实值。若 $m:X->Y$ 为镜像映射、$n:Y->X$ 为其逆映射，则步长为 $alpha$、方向为 $g in Y$ 的镜像下降步为
$ x^+ = n(m(x)-alpha g). $
]

由定义立即得到 Fenchel–Young 不等式 $B(x,y) <= Phi(x)+Phi^*(y)$；当 $B(chevron.l dot,y chevron.r)$ 恰为 $Phi$ 在 $x$ 处的 Fréchet 导数时取等。严格凸函数的 Fréchet 导数单射，这保证镜像映射可逆。若 $A:X->Y$ 是连续线性同构且 $B(u,A v)=B(v,A u)$，则修正势
$ Phi_A(x)=frac(1,2) B(x,A x) $
的实值共轭为 $Phi_A^*(y)=frac(1,2) B(A^(-1)y,y)$，并满足
$ D Phi_A^*(y)(v)=B(A^(-1)y,v) quad (v in Y). $

#theorem[逆镜像映射][
设 $Phi$ 为 $mu$-强凸，$0<mu$，且在 $y_0$ 的邻域 $U$ 上 $g:Y->X$ 满足
$ D Phi(g(y))(v)=B(v,y) quad (v in X, y in U). $
则 $Phi^*$ 在 $U$ 上可微，且
$ Phi^*(y)=B(g(y),y)-Phi(g(y)), quad D Phi^*(y)(v)=B(g(y),v). $
因此 $g$ 正是共轭函数的逆镜像映射。
]

记 $Phi$ 的 Bregman 散度为 $D_Phi(x,z)=Phi(x)-Phi(z)-B(x-z,op("grad")Phi(z))$。若 $n$ 是 $op("grad")Phi$ 的右逆，则镜像步 $x^+=n(op("grad")Phi(x)-alpha g)$ 极小化泛函
$ z arrow.r D_Phi(z,x)+alpha B(z-x,g). $
这正是镜像下降的变分含义；当镜像映射取线性同构 $A$ 时，它退化为预条件梯度步 $x-alpha A^(-1)g$。

#theorem[实阶 Sobolev 空间与 Bessel 位势][
设 $E$ 为有限维实内积空间。对任意 $s in RR$，全空间 $H^s(E)$ 由 Fourier 变换满足
$ norm(u)_(H^s(E))^2 = integral_E (1+norm(xi)^2)^s abs(hat u(xi))^2 dif xi < infinity $
的函数组成。周期情形则在模长为 $L$ 的 $d$ 维环面上，以波向量 $k in bb(Z)^d$、频率 $omega_k=2 pi k \/ L$ 的 Fourier 系数刻画：
$ norm(u)_(H^s_(upright("per")))^2 = L^d sum_(k in bb(Z)^d) (1+abs(omega_k)^2)^s abs(hat u(k))^2. $
两类空间均为 Hilbert 空间。Bessel 位势算子 $(I-Delta)^r$ 分别按乘子 $(1+norm(xi)^2)^r$ 与 $(1+abs(omega_k)^2)^r$ 作用，并给出等距同构 $H^s -> H^(s-2r)$；当 $s_1 <= s_2$ 时有连续嵌入 $H^(s_2)->H^(s_1)$。更一般地，若正偶乘子 $sigma$ 满足
$ c(1+norm(xi)^2)^((s_1-s_2)\/2) <= sigma(xi) <= C(1+norm(xi)^2)^((s_1-s_2)\/2), $
则它诱导从 $H^(s_1)$ 到 $H^(s_2)$ 的连续线性同构；周期情形以 $(1+abs(omega_k)^2)$ 替换 $(1+norm(xi)^2)$。
]

$H^s$ 与 $H^(-s)$ 之间有连续对偶配对，Plancherel 公式将其写成 Fourier 变换的积分或级数，并满足 Cauchy–Schwarz 估计。算子
$ J_s=(I-Delta)^s : H^s -> H^(-s) $
是 Riesz–Bessel 对偶同构，且有余强制性恒等式
$ chevron.l u,J_s u chevron.r = norm(u)_(H^s)^2. $
对 $K >= 0$，令 $P_(<= K)$ 为保留 $norm(xi)<= K$（周期情形为 $abs(omega_k)<= K$）的谱截断。若 $s_1 <= s_2$，全空间中有
$ norm(u-P_(<= K)u)_(H^(s_1)) <= (1+K^2)^((s_1-s_2)\/2) norm(u)_(H^(s_2)), $
周期情形有对应的谱截断估计。对 $s >= 0$，将 $(I-Delta)^(-s):L^2->H^(2s)$ 作带限截断产生 $O(K^(-2s))$ 的 $L^2$ 尾项误差。此外，$H^1(E)$ 与弱导数空间 $W^(1,2)(E)$ 等距同构；$bb(R)$ 上具高斯谱的元在任意实阶空间中均非零。

在周期与全空间两种情形中，令
$ Phi_s(u)=frac(1,2) chevron.l u,J_s u chevron.r=frac(1,2)norm(u)_(H^s)^2. $
该势严格凸，其导数为 $D Phi_s(u)(v)=chevron.l v,J_s u chevron.r$，共轭为 $Phi_s^*(y)=frac(1,2)norm(y)_(H^(-s))^2$，且共轭的导数由逆镜像映射 $(I-Delta)^(-s)$ 给出。因此 Sobolev 镜像下降退化为
$ u_(t+1)=u_t-alpha (I-Delta)^(-s) g_t. $
在 Fourier 侧，更新先把模态乘以 $(1+lambda^2)^s$ 后减去 $alpha hat g_t$，再除以同一因子；合并后
$ hat u_(t+1)=hat u_t-alpha(1+lambda^2)^(-s)hat g_t, $
其中 $lambda=norm(xi)$ 或 $abs(omega_k)$。乘子 $r arrow.r (1+r^2)^(-s)$ 是低通滤波：当 $s>0$ 时它在 $[0,infinity)$ 上严格递减，在 $r->0$ 时趋于 $1$，在 $r->infinity$ 时趋于 $0$，故高频模态受到更强阻尼。

#example[循环矩阵的谱求解][
在模 $N$ 的循环群上，设 $C_c$ 为以 $c$ 生成的循环矩阵，$u$ 为向量。矩阵乘法等于循环卷积，且离散 Fourier 变换 $cal(F)$ 将其对角化：
$ hat(C_c u)(k)=hat c(k)hat u(k). $
共轭转置对应核 $m arrow.r overline(x(-m))$，故 $C_x^dagger C_x$ 仍为循环矩阵。若所有 $hat c(k)!=0$，方程 $C_c d=g$ 的解由逐点除法 $hat d(k)=hat g(k)\/hat c(k)$ 给出，且 $C_c$ 可逆。对正则化正规矩阵
$ H_epsilon=C_x^dagger C_x+epsilon I, $
只要 $abs(hat x(k))^2+epsilon>0$，便有
$ hat(H_epsilon^(-1)g)(k)=frac(hat g(k),abs(hat x(k))^2+epsilon). $
这是逐点谱除法与谱预条件在有限维循环群上的实现。
]

== 非凸优化中的网络潮流、稀疏正则与弱凸一阶分析

#definition[交流网络][
设 $B$ 为母线集，$E$ 为有向支路集，支路 $e$ 的起点、终点与复导纳分别为 $s(e)$、$t(e)$、$y_e$。记 $u_e=V_{s(e)}$、$v_e=V_{t(e)}$，支路电流定义为 $I_e=y_e(u_e-v_e)$，其发送端复功率为 $S_e=u_e overline(I_e)$。把所有以母线 $i$ 为端点的支路电流、复功率按离开 $i$ 的方向相加，分别记为 $I_i$、$S_i$。若 $I_i$ 等于指定电流注入，则称满足节点电流定律；若 $S_i$ 等于指定复功率注入，则称满足复功率平衡。
]

#theorem[特勒根功率恒等式][
在任一交流网络中，
$ sum_(i in B) I_i = 0, quad sum_(i in B) S_i = sum_(e in E) overline(y_e) norm(u_e-v_e)^2 . $
当所有 $op("Re") y_e >= 0$ 时，总流出有功功率 $sum_i op("Re") S_i$ 非负。又若 $V_i != 0$ 且注入满足 $S_i=V_i overline(I_i)$，则节点电流定律与复功率平衡等价。
]
#proof[
将每条支路的两个端点贡献相加，立即得到上面的复功率恒等式，而电流项逐支路抵消。取实部后，各项乘以 $op("Re") y_e$，从而得到非负性。相容注入下，将 $S_i=V_i overline(I_i)$ 除以 $overline(V_i)$，即知两种平衡等价。
]

极坐标下写 $V_k=v_k e^(upright("i") theta_k)$。对串联导纳为 $g+upright("i") b$、总充电电纳为 $b_c$ 的 $Pi$ 型支路，发送端有功潮流为
$ P_(1,2) = g v_1^2 - g v_1 v_2 cos(theta_1-theta_2) - b v_1 v_2 sin(theta_1-theta_2). $
反向潮流交换两端即可。把母线上的并联电导和关联支路的潮流相加，得到节点有功注入。

#proposition[$Pi$ 型支路的损耗与全局守恒][
正反两向有功潮流之和为
$ P_(1,2)+P_(2,1) = g norm(V_1-V_2)^2 = g(v_1^2+v_2^2-2v_1v_2 cos(theta_1-theta_2)). $
因此 $g>=0$ 时支路有功损耗非负；全网节点有功注入之和等于节点并联损耗与全部支路串联损耗之和。节点有功注入在全体相角平移下不变，无功潮流则分解为串联无功与线路充电两部分。
]
#proof[
支路复电流取实部即给出极坐标有功公式。正反两向相加时含 $b$ 的项抵消，只剩 $g norm(V_1-V_2)^2$；对全网求和后，跨母线项两两抵消，余下并联项与各支路损耗。
]

考察闭区间 $[a,b]$ 上严格单峰的函数，即存在 $x^*$ 使函数在 $[a,x^*]$ 严格增、在 $[x^*,b]$ 严格减。令 $phi$ 为黄金比，定义两个内点
$ x_L=frac(b+phi a,1+phi), quad x_R=a+(b-x_L). $
若 $f(x_L)>f(x_R)$，保留 $[a,x_R]$，否则保留 $[x_L,b]$。

#proposition[黄金分割搜索][
黄金比满足 $phi^2=phi+1$，故 $x_L=a+frac(b-a,phi^2)$，且上述两个子区间各有一个探测点恰为原来的另一个探测点。第 $n$ 次迭代后的区间宽度为原宽度的 $phi^(-n)$ 倍并趋于 $0$；若初区间包含单峰函数的峰点，则每个迭代区间都包含它，左探测点收敛于该峰点，而且区间内任一点 $y$ 满足
$ abs(y-x^*) <= frac(b-a,phi^n). $
因此达到任意绝对或相对宽度容差都只需有限步。
]
#proof[
一次截断后保留子区间的长度恰为原长的 $phi^(-1)$，重合的探测点可直接复用。严格单峰性保证较优探测点所在的一侧必含峰点，故归纳得区间包含峰点；几何收缩给出误差界与有限终止。
]

稀疏正则方面，设形状参数 $a>0$，定义标量变换 $l_1$ 罚函数与其互补罚函数
$ rho_a(x)=frac(abs(x),a+abs(x)), quad c_a(x)=1-rho_a(x). $
在有限个半范数空间的乘积上，令 $sum_i c_a(norm(w_i))$ 为分块互补罚函数。它的系数趋于零时，分块罚函数趋于零范数块的个数，而 $rho_a$ 趋于非零指示函数。再令
$ Omega_m=lr(\{ w | w "的非零坐标数不超过" m \}), $
以 $iota_m$ 记其特征指示函数。取绝对值最大的 $m$ 个坐标所对应的指标集 $J$ 与截断向量 $w_J$，所有硬阈值向量构成集合 $cal(S)_m(w)$，并定义尾截断逼近
$ tilde(iota)_(m,gamma)(w)=frac(1,2 gamma) sum_(j in J^c) w_j^2 . $

#theorem[稀疏阈值化与 Moreau 包络][
对任意 $w$，$cal(S)_m(w)$ 恰是 $Omega_m$ 对 $w$ 的欧氏度量投影集，且对任意 $tau>0$，
$ op("prox")(tau iota_m)(w)=cal(S)_m(w). $
尾截断逼近与所选的极大指标集 $J$ 无关，并且满足
$ tilde(iota)_(m,gamma)(w)=frac(1,2 gamma) norm(w-y)^2 quad (y in cal(S)_m(w)). $
当 $gamma arrow.b 0^+$ 时，$tilde(iota)_(m,gamma)(w)$ 单调增至 $iota_m(w)$，且 $iota_m$ 的 Moreau 包络正是 $tilde(iota)_(m,tau)$。因此尾截断 $l_0$ 极小化等价于变量分裂问题：对某个 $y$ 极小化
$ P(v)+frac(1,2 gamma) norm(A v-y)^2+iota_m(y). $
]
#proof[
按绝对值从大到小截断，是 $l_2$ 距离下向 $m$-稀疏集投影的刻画；任一极大指标集对应的尾部和相同，故尾截断逼近良定义。直接展开 Moreau 包络的极小化即得 $tilde(iota)_(m,tau)$，而分裂变量 $y$ 的最优位置属于 $cal(S)_m(A v)$，遂得两种极小化等价。
]

最后转向弱凸光滑分析。设 $C$ 是实内积空间中的凸集。称 $f$ 在 $C$ 上 $L$-光滑，若其梯度场在 $C$ 上 $L$-Lipschitz；称 $rho$ 阶弱凸，若 $f(x)+frac(rho,2)norm(x)^2$ 在 $C$ 上凸。凸集上的光滑性给出二次下降估计
$ f(y) <= f(x)+chevron.l g(x),y-x chevron.r + frac(L,2) norm(y-x)^2, $
而弱凸性给出反向的二次下界
$ f(y) >= f(x)+chevron.l g(x),y-x chevron.r - frac(rho,2) norm(y-x)^2. $
在 Hilbert 空间中记正则次微分为 $partial$。对 $Phi=f+g$，其中 $f$ 光滑且 $g$ 全局 $rho$-弱凸，定义右方向导数 $Phi'_+(x;d)$ 及平稳性测度
$ alpha(Phi,x) = - inf_(norm(d)<=1) Phi'_+(x;d). $
令 $hat g(y)=g(y)+frac(rho,2)norm(y)^2$，并定义复合平稳集
$ S_x=lr(\{ nabla f(x)+v-rho x | v in partial hat(g)(x) \}). $

#theorem[方向平稳性的距离刻画][
有支撑函数公式
$ Phi'_+(x;d) = max_(w in S_x) chevron.l w,d chevron.r . $
因此 $alpha(Phi,x)$ 等于原点到 $S_x$ 的距离，也等于最小范数投影的范数；并且 $Phi$ 在 $x$ 方向平稳当且仅当 $0 in S_x$。特别地，在零点处对范数函数有 $alpha=0$；而线性方向 $f(y)=chevron.l e,y chevron.r$、$g=0$ 在非平凡空间上给出原点不平稳的分离例子。
]
#proof[
对凸函数 $hat g$ 应用 Moreau--Rockafellar 极大公式，得到 $Phi'_+(x;d)$ 是 $S_x$ 上的最大内积。于是单位球上的下确界等于 $-op("dist")(0,S_x)$，且最小值由指向原点的投影给出。最后，平稳性要求所有方向导数非负，这等价于零向量属于该闭凸平稳集。
]

== 非凸极小化的绝对光滑表示与代理方法

本节讨论非凸极小化中三类相互衔接的工具：绝对线性与绝对光滑表示、代理主化下降，以及流形和变分框架下的一阶条件。

#definition[绝对线性形式与签名域][设 $x in bb(R)^n$。一个带 $s$ 个开关变量的绝对线性形式 $cal A=(c,Z,M,L,d_0,a,b)$ 由严格下三角系统
$ z=c+Z x+M z+L abs(z) $
确定，其中 $abs(z)$ 表示逐坐标绝对值。严格下三角性保证对每个 $x$ 存在唯一解 $z_{cal A}(x)$。其值为 $psi_{cal A}(x)=d_0+chevron.l a,x chevron.r+chevron.l b,z_{cal A}(x) chevron.r$，签名为 $sigma_{cal A}(x)="sgn"(z_{cal A}(x))$，签名域为 $P_sigma(cal A)=\{x | sigma_{cal A}(x)=sigma\}$。]

#theorem[签名分支的凸多面体结构][所有 $3^s$ 个签名域两两不交并覆盖 $bb(R)^n$。每个 $P_sigma(cal A)$ 是凸集，并在零签名坐标所确定的仿射子空间内相对开；其闭包是凸多面体。在闭包上，开关向量与值函数分别等于仿射分支
$ z^{[sigma]}(x)=(I-M-L "diag"(sigma))^{-1}(c+Z x) $
及其对应的线性读出。此外，若 $u in "cl" P_(sigma(u_0))$，则 $P_(sigma(u))$ 包含于 $"cl" P_(sigma(u_0))$。]

#proof[固定签名后，绝对值化为对角符号乘子，三角系统成为唯一可解的线性仿射方程；符号不等式是半空间的交，故得凸多面体。闭包上的恒等式由连续性延拓得到，而包含关系来自凸集与连续分支的相容性。]

将三角系统换为 $C^d$ 的三角系统 $z=F(x,z,abs(z))$，并取 $C^d$ 读出函数，得到绝对光滑形式。它对光滑函数、逐坐标绝对值、线性组合、逐点绝对值与二元极大值封闭，并在每一基点给出增量绝对线性化；该线性化在原点附近与右侧方向导数一致，且二阶余项为 $O(norm(h)^2)$。

#definition[代理主化][设 $S$ 为集合，$f:S->bb(R)$，$g:S times S->bb(R)$。若对每个 $x in S$ 有 $g(x,x)=f(x)$，且对一切 $x,y in S$ 有 $f(y)<=g(y,x)$，则称 $g$ 在主化 $f$，称 $g$ 为 $f$ 的代理主化。]

于是当 $x_(k+1)$ 满足 $g(x_(k+1),x_k)<=g(x_k,x_k)$ 时，有 $f(x_(k+1))<=f(x_k)$；若代理间隙严格，则目标值严格下降。沿这样的轨道，目标值单调，有下界时收敛到其下确界，代理下降量可求和且趋于零。取锚定极小还使全局极小点成为代理的固定点；在可微情形，主化迫使目标函数与代理在锚点具有相同的一阶导数。标量仿射均方误差目标经配方给出最优均衡器 $bar c/T$ 与最小值 $(T-norm(c)^2)/T$；其权重变分形式 $w epsilon - "log" w$ 在 $w=epsilon^{-1}$ 处取最小值 $1+"log" epsilon$，由此得到对数速率对偶。

#theorem[Hermitian 与环面二次主化][设 $L,M$ 为 Hermitian 矩阵，$q_A(x)="Re"(x^H A x)$。若 $M-L$ 半正定，则
$ g(x|x_0)=q_M(x)+2"Re"(x^H(L-M)x_0)+q_(M-L)(x_0) $
在 $x_0$ 与 $q_L$ 相切，且 $g(x|x_0)-q_L(x)="Re"((x-x_0)^H(M-L)(x-x_0))$。反向命题也成立：该主化对所有 $x$ 成立当且仅当 $M-L$ 半正定。在球面 $norm(x)_2^2=R$ 上，以大于 $Q$ 的最大特征值的 $mu$ 作曲率，可得仿射主化，其极小点为 $sqrt R(mu I-Q)y/norm((mu I-Q)y)$。在复单位环面上，当 $lambda I-Omega$ 半正定时，$g(v|v_0)=f(v)+"Re"((v-v_0)^H(lambda I-Omega)(v-v_0))$ 主化 $f(v)="Re"(v^H Omega v)-2"Re"(v^H phi)$，极小点由向量 $(lambda I-Omega)v_0+phi^*$ 的逐项相位对齐给出。]

#proof[差值恒等式直接展开即得前半部分；半正定性保证差值为非负实数。球面情形用 Rayleigh 商把二次项压到线性项，环面情形则在每个模长为 $1$ 的坐标上分别作相位对齐，由内积的 Cauchy–Schwarz 不等式取得等号。]

#proposition[一维单峰搜索][若 $f$ 在区间 $[a,b]$ 上严格单峰，极小点为 $x_0$，则比较两个内点 $x_1<x_2$：当 $f(x_1)<=f(x_2)$ 时必有 $x_0<=x_2$，且保留区间 $[a,x_2]$ 仍严格单峰；另一情形对称。黄金分割比取 $tau=phi.alt^{-1}$，每步按同一比例收缩，$k$ 步后括号宽度为 $tau^k(b-a)$，中点误差至多为其一半。Fibonacci 搜索在预算 $N$ 下第 $k$ 步宽度为 $F_(N-k)(b-a)/F_N$；最后的 $epsilon$ 扰动使宽度为 $(b-a)/F_N+epsilon$。凸函数在任一极小点处弱单峰，严格凸时严格单峰；函数凸性等价于其上境图的凸性。]

例如 $sqrt(abs(x))$ 在 $[-1,1]$ 上严格单峰但并不凸，而常数函数凸却不严格单峰，说明两类条件互不包含。

#proposition[斜流形的切投影与单纯形参数化][列范数全为 $1$ 的实 $r times n$ 矩阵组成斜流形 $cal(O B)(r,n)$，它在 Frobenius 范数下是维数 $(r-1)n$ 的光滑嵌入子流形。在 $A$ 处，切空间与法空间分别为
$ lr(\{Z | "diag"(A^T Z)=0\}), quad lr(\{A "diag"(d) | d in bb(R)^n\}), $
斜投影为 $P_A Z=Z-A"diag"(A^T Z)$，并满足勾股公式 $norm(P_A Z)_F^2=norm(Z)_F^2-norm("diag"(A^T Z))_F^2$。将 $A+Z$ 的每一列除以该列范数得到度量收缩，它保逐项非负并在零步恒等。列和为 $1$ 的非负矩阵单纯形与斜流形通过逐项平方对应：$H$ 属于该单纯形当且仅当 $H$ 为某个非负斜流形矩阵的逐项平方；此时 $sum_(i j)sqrt(H_(i j))$ 等于该矩阵的逐项 $l_1$ 范数。]

#proof[对列范数约束求导得到切条件，约束梯度生成法空间，正交分解即给出投影公式；列归一化就是逐列球面投影。单纯形矩阵的逐列正平方根经归一化即落在斜流形上，反向则由逐项平方直接得到。]

上述下降框架的收敛性可由 Kurdyka–Łojasiewicz 性质控制：对有限维空间上的扩展实值函数，只要迭代序列有界并满足充分下降与次梯度误差可和，便具有有限长度并收敛；若步长受辅助非负序列之和控制，则整列有限长度收敛。

最后考虑复合规划 $min_x (f(x)+phi(x))$，约束为逐分量的 $g(x)<=0$ 与 $h(x)=0$，其中 $f,g,h$ 为 $C^1$ 函数、$phi$ 局部 Lipschitz。Mordukhovich 极限次微分在 $phi$-关注性收敛下序列外半连续，在局部极小点包含 $0$，并与 $C^1$ 函数相加满足和规则，对局部 Lipschitz 函数有界。近似驻点可由 $epsilon$-稳定性刻画，即存在范数不超过 $epsilon$ 的极限次梯度；该条件在可行域之外不可能成立。

== 非凸优化中的严格鞍点、交替下降与近端 KL 收敛

设 $E$ 为实希尔伯特空间，$f:E->bb(R)$ 在 $x$ 处二次可微，记其梯度与黑塞算子为 $nabla f(x)$ 和 $H_f(x)$。若
$ nabla f(x)=0, quad exists v in E, quad chevron.l v, H_f(x)v chevron.r <0, $
则称 $x$ 为 $f$ 的严格鞍点。有限维情形下，这等价于梯度为零且 $H_f(x)$ 有严格负特征值，也等价于 $x$ 的 Morse 指数为正。

对负梯度流 $phi_t$，定义半径 $r$ 的前向受限集
$ F(x,r)=lr(\{ y in E | norm(y-x)<=r,\ forall t>=0,\ norm(phi_t(y)-x)<=r \}). $
它闭且可测。由严格鞍点附近的锥形 Lyapunov 排斥估计，在 Hessian 特征基的某个坐标方向上，$F(x,r)$ 的截面至多含一个点，故由 Fubini 定理其平移不变 Haar 测度为零。任何收敛到 $x$ 的轨道最终进入充分小的球，因此其初值属于 $F(x,r)$ 的整数时刻逆向像的可数并。

#theorem[严格鞍点稳定集的零测性][
设 $E$ 为有限维实希尔伯特空间，$f:E->bb(R)$ 全局二次连续可微，且 $nabla f$ 全局 $K$-Lipschitz。对任意严格鞍点 $x$，沿负梯度流收敛到 $x$ 的初值集合为零体积；对任意可数严格鞍点集合，其稳定集之并对每个平移不变 Haar 测度均为零测集。
]

#proof[
关键是局部化。取充分小球 $B_r(x)$，严格鞍点处的排斥估计使前向受限集沿某个不稳定特征坐标的截面为单点集，因而其测度为零。任一趋近 $x$ 的轨道最终留在 $B_r(x)$ 内，于是稳定集包含于
$ union.big_(n in bb(N)) phi_(-n)(F(x,r)) $
的可数并；流为同胚，保持 Haar 测度，故该并集零测。最后对可数个鞍点再取可数并即可。
]

转向标量复信道。对 $T in bb(R)$、$h,g in bb(C)$，令
$ epsilon_T(h,g)=abs(g)^2 T-2 upright("Re")(g h)+1 . $
称 $g^*=overline(h)/T$（$T>0$）为线性 MMSE 均衡器。当 $abs(h)^2=S$、$I>0$ 时，配方给出
$ epsilon_(S+I)(h,g)=(S+I) abs(g-overline(h)/(S+I))^2 + I/(S+I), $
故 MMSE 均衡器唯一最小化该均方误差，最小值是 $I/(S+I)$。对权重 $omega>0$ 与误差 $epsilon>0$，定义二进单位加权泛函
$ V(omega,epsilon)=frac(omega epsilon-1,ln 2)-log_2 omega+1 . $

#definition[复均方误差与加权变分][
上述 $epsilon_T(h,g)$、$g^*=overline(h)/T$ 及 $V(omega,epsilon)$ 分别称为复标量均方误差、线性最小均方误差均衡器和二进单位加权均方误差泛函。
]

#theorem[速率—加权均方误差对偶][
设 $S>=0$、$I>0$、$abs(h)^2=S$。对任意 $omega>0$ 与 $g in bb(C)$，有
$ 1-log_2(1+S/I)<=V(omega,epsilon_(S+I)(h,g)). $
等号成立当且仅当
$ omega=frac(S+I, I), quad g=frac(overline(h), S+I). $
]

其证明只需先用标量不等式 $1+log_2 epsilon<=V(omega,epsilon)$（等号当且仅当 $omega=epsilon^(-1)$），再代入配方后的最小均方误差并取最优值。

对于 $v in bb(C)^N$，记 Hermitian 秩一外积 $v v^("H")$；非负权重下的样本平均
$ overline(R)=frac(1,M) sum_(m=0)^(M-1) w_m v_m v_m^("H") $
为半正定 Hermitian 矩阵。由此诱导的实二次型及其样本平均在凸集上凸；并且 $p |-> a p-2b sqrt(p)+c$ 在 $[0,infinity)$ 上凸当且仅当 $b>=0$。对目标 $f(a,b,c)$ 依次最小化三个变量所得的三块坐标下降，保持可行性且每轮目标不增。若目标值有下界，则目标值收敛到下确界，相邻目标值之差趋于零。

最后考虑非凸非光滑近端下降。在二次上界
$ h(y)<=h(x)+chevron.l nabla h(x),y-x chevron.r+frac(L,2)norm(y-x)^2 $
下，近端步满足曲线 Armijo 下降当且仅当 $alpha L<=1-delta$；回溯在有限步终止，并给出接受步长的显式正下界。有限维中，若 $g$ 本征、下半连续且有实下界，则其近端预解非空；近端步的余量属于 $g$ 在步点的 Fréchet 次微分，从而亦属于极限次微分。

#theorem[近端 KL 下降的线性收敛与有限终止][
设 $z_k$ 在实希尔伯特空间中收敛到 $z^*$，$phi(z_k)$ 单调下降趋于 $phi(z^*)$，且 $phi$ 在 $z^*$ 处具有次微分 Kurdyka–Łojasiewicz 性质。若相对次梯度误差在下一步 $z_(k+1)$ 得到控制，则 $z_k$ 到 $z^*$ 为 R-线性收敛。若双侧 Łojasiewicz 指数为 $theta=0$，序列在有限步到达 $z^*$；若 $theta in [0,1/2]$，结论仍为 R-线性收敛。
]

== 非线性规划的最优性条件与罚函数方法

考虑实巴拿赫空间上的光滑约束极小化问题。

#definition[非线性规划与 KKT 条件][
设 $E$ 为实巴拿赫空间，$f:E->bb(R)$，等式约束 $h_i:E->bb(R)$（$i in I$）与不等式约束 $g_j:E->bb(R)$（$j in J$）。可行集与起作用集分别为
$ cal(F) = lr(\{ x in E | h_i(x) = 0, g_j(x) >= 0 \}), quad cal(A)(x) = lr(\{ j in J | g_j(x) = 0 \}). $
定义拉格朗日函数
$ L(x,mu,lambda) = f(x) - sum_(i in I) mu_i h_i(x) - sum_(j in J) lambda_j g_j(x). $
若 $x in cal(F)$、$lambda_j >= 0$、互补条件 $lambda_j g_j(x) = 0$ 成立，且 $D_x L(x,mu,lambda) = 0$，则称 $(x,mu,lambda)$ 为 KKT 三元组。
]

若等式约束及起作用不等式约束的 Fréchet 导数线性无关，称该点满足 LICQ；若等式导数线性无关，且存在方向 $d$ 使 $D h_i(x)d=0$、$D g_j(x)d>0$（$j in cal(A)(x)$），称满足 MFCQ；若可行集的 Bouligand 切锥等于线性化可行锥，称满足 ACQ。有限约束下 LICQ 蕴含 MFCQ，MFCQ 蕴含 ACQ；仿射约束恒满足 ACQ。

#theorem[一阶必要条件][
设 $x_0$ 是 $f$ 在 $cal(F)$ 上的局部极小点。若 $f$ 在 $x_0$ 可微、约束严格可微且 LICQ 成立，则存在唯一乘子 $(mu,lambda)$ 使 $(x_0,mu,lambda)$ 为 KKT 三元组。以 MFCQ 或 ACQ 替代 LICQ 时，仍存在 KKT 乘子，但未必唯一。无约束规范时，在适当可微性下存在不全为零且满足 $z_j>=0$、$y_0>=0$ 的 Fritz–John 乘子 $(y_0,y_i,z_j)$，其中 $y_0$ 可能为零。
]

对 KKT 三元组 $(x_0,mu,lambda)$，定义临界锥
$ cal(C)(x_0,lambda) = lr(\{ d in E | D h_i(x_0)d=0, D g_j(x_0)d>=0 (j in cal(A)(x_0)), D g_j(x_0)d=0 (lambda_j>0) \}). $

#theorem[二阶条件][
设目标与约束二阶可微。若 $D_x^2 L(x_0,mu,lambda)(d,d)>0$ 对所有非零 $d in cal(C)(x_0,lambda)$ 成立，则 $x_0$ 是严格局部极小点，并在邻域内具有二次增长。反之，若 $x_0$ 是局部极小点且 LICQ 成立，则 $D_x^2 L(x_0,mu,lambda)(d,d)>=0$；无约束规范时，可用 Fritz–John 拉格朗日函数的二阶导数得到相应非负性，但曲率可能仅由 $y_0=0$ 的部分控制。
]

外点罚以非负函数 $P$ 刻画约束违背，令 $Q_tau(x)=f(x)+tau P(x)$。精确罚则把等式与不等式违背同时并入一个 $1$-范数型罚项。

#theorem[外点罚与精确罚][
设 $P>=0$ 且 $P(x)=0 <=> x in cal(F)$。若 $x_k$ 全局极小化 $f+tau_k P$，其中 $0 <= tau_k -> infinity$，则 $P(x_k)$ 不增并趋于零，任何聚点都可行且为原问题的全局极小点；若仅有 $P(x_k)->0$ 而无 $tau_k -> infinity$，聚点仍具有同样的可行性与最优性。另一方面，在 LICQ 与一阶 KKT 条件下，当罚参数 $rho$ 超过相应乘子阈值时，原问题的局部极小点也是
$ f(x) + rho( sum_i |h_i(x)| + sum_j op("max")(-g_j(x),0)) $
的局部极小点。
]

分式规划可由辅助变量化为二次形式，也可用参数化方法求解。

#theorem[分式规划的等价形式][
设 $g>0$。对复值分子 $f$，$x_0$ 最大化 $norm(f(x))^2/g(x)$ 当且仅当 $(f(x_0)/g(x_0),x_0)$ 最小化
$ Phi(v,x) = norm(v)^2 g(x) - 2 op("Re")(overline(v) f(x)). $
对实值分子，$x_0$ 最小化 $f(x)/g(x)$ 当且仅当它以 $r=f(x_0)/g(x_0)$ 最小化 $f-r g$。函数 $F(r)=op("inf")_K (f-r g)$ 随 $r$ 单调不增；在可行集紧且 $g$ 连续正的条件下，$F(r)=0$ 当且仅当 $r$ 为最优比值，且 Dinkelbach 迭代
$ r_(k+1) = f(x_(k+1))/g(x_(k+1)) $
在初始上界假设下单调下降并收敛到该值。
]

作为非线性约束的重要松弛工具，双线性乘积的 McCormick 包络给出精确凸包；对两两交互图，当图为森林时逐边松弛仍然精确，而四环会产生严格间隙。

== 非线性规划中的替代优化、灵敏度与二次规划

设 $E$ 为实赋范空间，考虑带等式与不等式约束的非线性规划 $min\{ f(x) | h_i(x)=0,\ g_j(x)>=0 \}$，记其可行集为 $S$。以下围绕替代逼近、可分离分配、二阶最优性与二次规划展开。

对 $b>0$ 与辅助变量 $z>0$，记
$ Phi(a,b,z)=a^2 z+frac(1,4 b^2 z). $
这是比值 $a/b$ 的二次变换替代。

#theorem[替代不等式与罚逼近][当 $b>0,z>0$ 时，$a/b<=Phi(a,b,z)$，等号成立当且仅当 $2 a b z=1$；对有限和逐项应用即得 $sum a_i/b_i$ 的替代上界，且在 $z_i=1/(2 a_i b_i)$ 处取等。若 $a>=0$ 为凸函数而 $b>0$ 为凹函数，则复合替代保持凸性，因而代理极小化产生的序列可行且目标单调下降；目标有下界时目标值收敛。锚定二次替代分别给出 $ln(1+x^2/y)$ 的全局凹下界与 $x y$ 的全局凸上界，并在锚点相切。若代理问题与原问题在一点具有相同的约束值和一阶导数，则该点的 Fritz–John 乘子完全一致。对紧区域上的外二次罚 $f+mu C$，当 $mu -> +infinity$ 时罚值趋于约束最优值，最小点聚于可行最优集；在强制条件或存在严格次水平紧集时结论同样成立。]

设 $s$ 为有限指标集、$P in bb(R)$。集合
$ Delta_(s,P)=lr(\{ alpha : s -> bb(R) | forall i in s, 0 <= alpha_i, sum_(i in s) alpha_i=P \}) $
称为预算为 $P$ 的尺度单纯形；将非负条件改为 $alpha_i>0$ 得到其相对内部。

#theorem[尺度单纯形上的可分离优化][在 $Delta_(s,P)$ 上极大化可分离凹效用时，若每个边际函数 $f_i'$ 在 $[0,infinity)$ 上严格递减，则满足 KKT 互补条件的可行点唯一，并且是全局最大点。对 $xi_i>0$，在相对内部极小化 $sum_(i in s) xi_i/alpha_i$ 的唯一解为
$ alpha_i^*=frac(P sqrt(xi_i), sum_(j in s) sqrt(xi_j)), $
最小值为 $(sum_(j in s) sqrt(xi_j))^2/P$；在闭单纯形边界上若 $alpha_i=0$ 而 $xi_i>0$，延拓目标为 $+infinity$，故同一解仍是闭单纯形上的唯一极小点。饱和有理对数效用也由阈值活动集给出唯一的水箱填充解。]

#definition[活动核与强二阶条件][设 $x$ 可行。所有等式约束及在 $x$ 处活跃的不等式约束的一阶导数之公共零空间称为活动核 $K_x$。若每个活跃不等式的 KKT 乘子严格为正，称严格互补；若拉格朗日函数关于 $x$ 的二阶导数在 $K_x$ 上正定，即对一切非零 $v in K_x$ 有 $D_x^2 L(x,mu,lambda)[v,v]>0$，则称强二阶充分条件成立。]

#theorem[二阶最优性与参数灵敏度][设 $x$ 为二阶连续可微的 KKT 点。若严格互补与强二阶条件成立，则存在 $c>0$ 及 $x$ 的邻域，使对可行 $y$ 有
$ f(y)>=f(x)+c norm(y-x)^2, $
故 $x$ 是严格局部极小点；若再加 LICQ，则附近的 KKT 对唯一，且 $x$ 为孤立局部极小点。反之，在 LICQ 下，局部极小点的拉格朗日 Hessian 沿切向可行方向非负。相同正则条件下，活动 KKT 线性化可逆，扰动后的 KKT 解与原问题局部极小点关于参数局部可微，包络定理给出最优值导数等于拉格朗日函数对参数的偏导。]

#proof[在 $x$ 处展开拉格朗日函数：约束的一阶项由 KKT 条件消去，强二阶条件在活动核上给出正定二次项，严格互补控制边界方向，于是得到局部二次增长与严格极小性。加入 LICQ 后，活动约束导数线性无关，活动 KKT 映射的线性化可逆；由隐函数定理得到参数解的局部可微性。最后对最优值恒等式求导，KKT 平稳性与互补性消去乘子项，即得包络公式。]

对矩阵 $H$、向量 $g$ 及线性约束 $A p<=b$，记
$ q(p)=g^T p+frac(1,2)p^T H p, $
其可行多面体记为 $P$。

#theorem[二次规划的 KKT 条件与 Frank–Wolfe 可达性][若 $H$ 半正定，则 KKT 条件恰好刻画 $q$ 在 $P$ 上的全局最优；若 $H$ 正定且 $P$ 非空，则全局最小点唯一并满足 KKT。若去掉半正定性，只要 $q$ 在非空凸多面体上有下界，Frank–Wolfe 定理仍保证最小值在某点达到；此结论对有限个凸多面体之并也成立。多面性不能替换为一般闭凸性：在非多面闭凸集上线性函数可以有下界而无最小点。对非退化严格凸二次规划，即 $H$ 正定、活跃约束满足 LICQ 且严格互补，KKT 块矩阵可逆，最优解和乘子关于参数局部连续可微，并可由该逆矩阵给出灵敏度。]

作为二次对偶的应用，在任意实内积空间上，软间隔与硬间隔支持向量域描述均具有无维数假设的强对偶和 KKT 解。软间隔的对偶权重满足 $0<=lambda_i<=C$ 与 $sum lambda_i=1$；在 KKT 点，严格内点的乘子与松弛量为零，边界支持向量满足 $0<lambda_i<C$，离群点满足 $lambda_i=C$。于是离群点数乘以 $C$ 不超过 $1$，存在边界支持向量时严格小于 $1$；取 $C=1/(epsilon N)$ 即得标准的离群点与支持向量计数界。

== 无导数优化中的直接搜索、二次模型与罚方法

设 $E$ 为实向量空间。若集合 $D$ 的正锥包等于 $E$，称 $D$ 正生成 $E$，有限表按其元素集同样定义。标准有符号坐标基与最小正基都是典型例子；正生成性在可逆线性变换下保持。正维空间中，有限正生成集至少含 $n+1$ 个元素，且对任意非零 $v$ 存在 $d in D$ 使内积为正。

设 $x in bb(R)^n$，$delta$ 为尺度，$G$ 为方阵。格点网格定义为
$ M(x, delta, G) = lr(\{ x + delta G z | z in bb(Z)^n \}) . $
它包含中心且平移不变；整数细分包含原网格，并在正维、$G$ 可逆、$delta != 0$ 与 $abs(k) >= 2$ 时严格扩大。网格自适应搜索的尺度函数 $min(Delta, Delta^2)$ 单调，且与 $Delta$ 之比趋于零，幂次层级给出相应嵌套。

插值模板更新时只出现坐标秩二对称扰动 $E_(k,w) = e_k w^T + w e_k^T$。若 $W$ 对称可逆，置 $H=W^(-1)$、$a=H e_k$、$b=H w$、$alpha=e_k^T H e_k$、$tau=e_k^T H w$、$q=w^T H w$ 与 $D=(1+tau)^2-alpha q$，则
$ op("det")(W+E_(k,w)) = op("det")(W) D, $
且 $D != 0$ 时
$ (W+E_(k,w))^(-1) = H + D^(-1) lr( q a a^T + alpha b b^T - (1+tau)(a b^T+b a^T) ) . $
单点替换与坐标反射均可归入这一形式。

最小 Frobenius 范数二次插值以基点 $x_0$ 为中心，令 $y_i = "nodes"_i - x_0$，共有 $m$ 个节点。取坐标矩阵 $M_X$，其首行为 $1$，其余各列为 $y_i$ 的坐标；再令 $(A_X)_(i j) = 1/2 chevron.l y_i, y_j chevron.r^2$，并置 KKT 矩阵
$ K_X = mat(delim: "(", A_X, M_X^T; M_X, 0) . $
KKT 方程等价于零空间条件 $sum_i lambda_i = 0$、$sum_i lambda_i y_i = 0$ 与 $H = sum_i lambda_i y_i y_i^T$。若 $K_X$ 可逆且每个 Lagrange 多项式在半径 $Delta$ 的闭球上绝对值不超过 $Lambda$，称模板为 $Lambda$-适应。

#theorem[最小 Frobenius 范数插值][
若 $K_X$ 可逆，则 KKT 系统有唯一解，并给出所有可行中心二次模型中 Frobenius 范数最小的 Hessian。相应 Lagrange 多项式满足 Kronecker 性质 $ell_i("nodes"_j) = delta_(i j)$，精确复现仿射函数，且 $Lambda$-适应性在正交变换下不变。以 $x_0$ 为中心的 $2n+1$ 点正交十字模板在 $Delta > 0$ 的闭球上为 $1$-适应。若 $f$ 具有 $L$-Lipschitz 梯度并以 $Lambda$-适应模板插值，则中心及球上的梯度误差为 $O((Lambda+kappa_B)Delta)$，函数值误差不超过 $((m Lambda+1/2)(L+kappa_B))Delta^2$。当插值值仅有 $kappa Delta^2$ 的误差时，模型 Hessian 范数由 $Lambda$ 直接控制，可去掉外部的 $kappa_B$ 假设；确定二次模板含 $n(n+3)/2+1$ 点时，梯度误差常数为 $O(n^4)$。
]

称 $A$ 为充分集，若 $A subset.eq overline(op("int") A)$；称 $A$ 为 $f$ 的连续集，若 $f$ 在 $A$ 上有限且连续。在 $A$ 内取 $f$、在 $A$ 外取 $+infinity$ 得到极端障碍。若 $a in overline(A)$，且某邻域内障碍的下确界等于 $a$ 处顺序聚点集的下确界，则称 $a$ 为广义局部极小点。对中心 $x$ 与历史集 $H$，覆盖算子由闭单位球中使 $x+d$ 到 $H$ 的距离最大的方向 $d$ 组成。覆盖序列从可行点出发，迭代点属于历史，历史单调递增，并按覆盖方向更新且保持障碍值不增。

#theorem[覆盖直接搜索的收敛性][
设 $X$ 可划分为充分连续集，且所有实下水平集有界。则覆盖序列的任一聚点都是 $f$ 在 $X$ 上的广义局部极小点；若该聚点可行且 $f$ 在此下半连续，则它是通常的局部极小点。结论在真半范数加法群中成立，并给出由单点历史起始的有限算法运行形式；在任意聚点处，历史点集的并在单位球内稠密。
]

#proof[
障碍值沿迭代单调不增，故在聚点 $x^*$ 处取得极限。历史包含每步迭代点且单调扩张；覆盖算子的最远点性质保证任一靠近 $x^*$ 的点均可由历史中的点逼近，因此历史并在单位球内稠密。于是极限值属于 $x^*$ 处的顺序聚点集，障碍在 $x^*$ 邻域的下确界等于该顺序聚点集的下确界，按定义得到广义局部极小。若 $x^*$ 可行且 $f$ 下半连续，则该下确界等于 $f(x^*)$，从而局部最优；有界实下水平集保证聚点存在。
]

在闭箱 $B$ 上，设其由 $l_i <= x_i <= u_i$ 给出，并取 $alpha_i >= 0$。坐标 $alpha$BB 欠估计为
$ U_(l,u,alpha)(x) = f(x) + sum_i alpha_i (l_i-x_i)(u_i-x_i) . $
箱内乘积非正，故 $U_(l,u,alpha) <= f$；各顶点处取等号，整体间隙不超过 $sum_i alpha_i (u_i-l_i)^2/4$，中点处间隙取等。所有 $alpha_i$ 相等时称均匀 $alpha$BB 模型。

#theorem[$alpha$BB 的凸性与强凸性][
设 $l_i<u_i$，$f$ 在闭箱上二次连续可微。坐标 $alpha$BB 模型为凸欠估计器，当且仅当对每个 $x$ 有 $nabla^2 f(x) + 2 op("diag")(alpha)$ 半正定。均匀模型中使模型凸的最小参数为 $op("max")(0, op("sup")_x lr(-lambda_("min")(nabla^2 f(x))/2))$；将 $0$ 换为强凸模数 $mu$ 即得 $mu$-强凸的相应阈值。若 $f$ 的梯度 $L$-Lipschitz，则均匀模型为 $(2alpha-L)$-强凸，特别当 $alpha >= L/2$ 时凸。严格箱条件不可省略，单点箱给出反例。
]

当 Hessian 未必半正定时，取正则化矩阵 $M+(2alpha+r)I$。若 $M+2alpha I$ 半正定且 $r>0$，则该移位正定，其逆的范数不超过 $1/r$。对 $g != 0$，正则化牛顿步 $p = -(M+(2alpha+r)I)^(-1)g$ 严格下降，且 $norm(p) <= norm(g)/r$，并有定量界
$ g^T p <= -frac(norm(g)^2, norm(M)+2alpha+r), quad g^T p <= -frac(r norm(g) norm(p), norm(M)+2alpha+r) . $

对等式约束 $h(u)=0$ 与目标 $phi(u)$，取非负残差罚 $sigma$，令
$ L(u,c) = phi(u) + c sigma(h(u)), quad q(c) = op("inf")_(u in U) L(u,c) . $

#theorem[精确罚参数与对偶间隙][
设 $sigma(0)=0$ 且 $sigma>=0$。则 $q$ 弱受约束最优值支配：$h(u)=0$ 时 $q(c) <= phi(u)$；$q$ 关于 $c$ 单调不减且为凹函数。若极小元选择 $c mapsto u_c$ 的残差 $sigma(h(u_c))$ 在 $c_0$ 连续，则 $q$ 在 $c_0$ 可微且 $q'(c_0) = sigma(h(u_(c_0)))$。若 $overline(c)>=0$ 使每个 $c >= overline(c)$ 的无约束极小元都满足约束，则称其为精确罚阈值；此时对一切 $c >= overline(c)$ 有 $q(c) = phi(u_c)$，$c$ 是 $q$ 在非负参数上的最大点，且 $overline(c)$ 处的极小元在更大参数下仍为极小元。若每个正参数子问题均有极小元，则最小非负精确罚阈值唯一。
]

参数更新可取 $c^+ = c + (alpha+1)s norm(h(u))$；当残差为正时它严格增大参数。原对偶罚步长区间由 $min(eta, norm(h(u))_2)$ 与 $max(beta, norm(h(u))_1 + norm(h(u))_2)$ 界定，$eta<beta$ 时非空。纯 Polyak 更新为 $c^+ = c + (overline(q)-q(c))/sigma(h(u))$；若 $q'(c) = sigma(h(u)) != 0$，这正是 $q$ 的牛顿根步。

#example[一维精确罚阈值][
取 $U=Y=bb(R)$，$phi(u)=u^2/2$，$h(u)=u+1$，$sigma(y)=abs(y)$。约束问题唯一解为 $u=-1$；最小非负精确罚阈值为 $overline(c)=1$。当 $c<1$ 时无约束极小点不满足约束，而当 $c>=1$ 时极小点落在 $u=-1$，故阈值不可再降低。
]

== 非光滑优化中的变分结构与随机平滑

以下总设 $H$ 为实希尔伯特空间，$E$ 为有限维实内积空间。对函数 $f$ 与向量场 $g$，若沿任意线段的积分基本定理成立，则称 $g$ 为 $f$ 的线积分梯度；对集值映射 $Y$，其有效域为 $lr(\{ x | Y(x) != emptyset \})$，并以 Hausdorff 距离定义 $L$-Lipschitz 性。这一语言把参数最优值函数与非光滑约束统一到变分分析中。对非空 $Y$ 上的 $L$-Lipschitz 函数 $f$，下卷积 $x |-> inf_(w in Y)(f(w)+L norm(x-w))$ 给出与 $f$ 在 $Y$ 上一致的最大全局 $L$-Lipschitz 延拓；当 $Y$ 凸且 $f$ 凸时该延拓仍凸。

强拟凸是非光滑凸性的一种二次加强。称 $phi:K-> bb(R)$ 在凸集 $K$ 上 $rho$-强拟凸，若对 $x,y in K$ 及 $a,b >= 0$，$a+b=1$，

$ phi(a x + b y) <= max(phi(x), phi(y)) - frac(rho, 2) a b norm(x - y)^2. $

当 $rho=0$ 时它退化为拟凸；模量关于 $rho$ 单调，强凸函数必强拟凸，且极小点附近有二次增长。

#definition[强拟凸][
上述不等式定义 $rho$-强拟凸性。其定义域必凸，限制到凸子集仍保持同一模量；加上常数不变，非负倍数 $c$ 把模量缩放为 $c rho$。
]

#theorem[Lara 存在唯一性][
设 $K$ 为非空闭凸集，$phi:K-> bb(R)$ 下半连续且 $rho$-强拟凸，其中 $rho>0$，并设所在空间为真赋范空间。则 $phi$ 在 $K$ 上取得唯一全局极小点。
]

#proof[
关键工具是径向球下界：若在距 $x_0$ 为 $R$ 的球面上 $phi$ 不小于 $m_R$，则沿射线有线性加二次的增长。于是子水平集有界，极小化序列有界；由下半连续性与闭性取得极小点，严格二次项保证唯一。
]

对非负强凸分子与正凹分母的分数比 $f/g$，若分母有上界 $M$，则比值保持 $sigma/M$ 强拟凸，从而得到唯一极小点。拟凸函数的 Greenberg–Pierskalla 拟次微分

$ partial^q f(w) = \{ g in H | f(w') < f(w) => ⟨g, w' - w⟩ <= 0 \} $

是闭凸锥，包含零，并随 $w$ 远离极小点给出下降方向。若 $f$ 关于极小集满足 $p$ 阶 Hölder 增长，则 Kiwiel 型估计给出单位拟次梯度与指向极小点的位移之间的下界；随机噪声版本在条件期望意义下仍成立，近似次梯度也可沿球面运输校正为精确次梯度。对凸函数，右方向导数等于次梯度内积的上确界；由此在方向与下降量满足二次界时存在次梯度 Armijo 步长，强凸性进一步给出下方有界与紧子水平集。

弱凸性把非凸性控制为一个二次项。称 $f$ 在凸集 $C$ 上 $rho$-弱凸，若函数 $f(x)+(rho/2) norm(x)^2$ 在 $C$ 上凸；$f$ 为 $rho$-弱凹若 $-f$ 为 $rho$-弱凸。连续弱凸函数的 Clarke 广义梯度集局部有界、图闭，且为 Marchaud 映射和保守场；具有 $L$-Lipschitz 导数或 Hessian 范数不超过 $L$ 的函数是 $L$-弱凸的。有限个弱凸函数的最大值仍为弱凸。

#theorem[Clarke 和规则][
设 $f_1,f_2$ 均为连续弱凸函数，模量分别为 $rho_1,rho_2$。则在每一点 $x$，

$ partial_C (f_1+f_2)(x) = partial_C f_1(x) + partial_C f_2(x). $

有限和按归纳得到；去掉弱凸性时等式可以失效。
]

#proof[
对二次移位后的凸函数应用凸次微分和规则，再把二次项吸收回 Clarke 广义梯度，即得等式。有限和由归纳得到；反例可取 $f_1(x)=abs(x)$ 与 $f_2(x)=-abs(x)$ 在原点处。
]

借助二次移位，弱凸函数也可纳入凸分析：对闭凸正常正则项 $r$，复合目标 $F=f+r$ 在 $0<gamma$ 且 $1-rho gamma>0$ 时具有唯一近端点，近端映射为 $(1-rho gamma)^(-1)$-Lipschitz，Moreau 包络可微且其梯度为 $(x-op("prox")_gamma F(x))/gamma$。扩展实值弱凸函数同样由割线不等式定义，其二次移位属于 $Gamma_0$，且 Fréchet 次微分与极限次微分处处重合。对有限个具有 Lipschitz 梯度的函数的最大值，Danskin–Clarke 公式把它在一点的 Clarke 广义梯度写成活跃梯度之凸包。

零阶随机平滑把非光滑函数变为可微函数。设 $gamma_E$ 是 $E$ 上标准高斯测度，定义高斯平滑

$ g_mu f(x) = integral f(x+mu u) dif gamma_E(u). $

若 $f$ 为 $L$-Lipschitz，则 $g_mu f$ 仍为 $L$-Lipschitz，误差不超过 $abs(mu) L sqrt(d)$，其中 $d$ 为空间维数；当 $0<mu$ 时 $g_mu f$ 为 $C^1$，其梯度可写成一点估计的期望，且梯度为 $L/mu$-Lipschitz。球平滑以单位球上的均匀测度代替高斯测度，而两点估计 $frac(d, 2 epsilon)(g(x+epsilon u)-g(x-epsilon u))u$ 在球面上无偏。沿线性等距嵌入 $F-> E$ 的子空间平滑，若 $f$ 的梯度 $L_1$-Lipschitz，则函数误差不超过 $mu^2 L_1 d_F/2$，并保持 $L_1$-光滑性；向量值球平滑在连续映射上给出可微化与 Rademacher 雅可比表示。对偶范数矩估计进一步给出一般范数下两点评分的二阶矩界，并在欧氏空间与 $ℓ^1$ 情形给出特化。

#theorem[Goldstein 平滑梯度定理][
设 $g$ 在以 $x$ 为心、半径 $delta+r$ 的闭球上 $M$-Lipschitz，其中 $0<delta$、$0<r$。则球平滑 $g_delta$ 在 $x$ 处可微，且其梯度属于 $g$ 在 $x$ 处的 Goldstein $delta$-次微分。
]

#proof[
局部 Lipschitz 性允许在积分号下求导，所得梯度是单位球面上的平均。由 Goldstein 次微分的定义，该平均属于相应的 $delta$-次微分。闭球上的一致 Lipschitz 估计还给出邻域收敛，因此可微性可在邻域中传递。
]

作为具体例，加权 $ℓ^1$ 函数 $Phi_w(x)=sum_i w_i abs(x_i)$ 在 $w>=0$ 时凸且连续，其次微分按坐标刻画为：$x_i != 0$ 时第 $i$ 分量为 $w_i op("sgn")(x_i)$，$x_i=0$ 时可在 $[-w_i,w_i]$ 中任取。连续函数只要可写为两个凸函数之差即为 DC 函数；用其中一个凸分量的仿射下界替换它，便得到 DC 代理上界。Cobb–Douglas 函数在非负权且权和为 $1$ 时是凹的，配以强凸分子可产生强拟凸分数比；径向幂 $c norm(x)^p$ 的拟次微分在非零点包含归一化径向向量。

== 最优搜索与在线凸优化

#definition[搜索问题与计划类][设 $(X, mu)$ 为测度空间，$s subset X$ 为可能性区域。目标密度 $pi$ 在 $s$ 上非负、在 $s$ 外为零且 $integral_s pi dif mu = 1$；努力分配 $f$ 在 $s$ 上非负可积且在外为零，其成本为 $integral_s f dif mu$。检测函数 $d$ 满足 $0 <= d(x,y) <= 1$ 且 $d(x,0)=0$，边际效力记为 $d_x'(y)$。若 $d$ 关于努力连续可微且 $d_x'$ 连续、严格正并严格递减，则称其为正则检测函数。主观检测概率为 $P(f)=integral_s d(x,f(x)) pi(x) dif mu$。累计搜索计划 $phi$ 在每时刻给出分配并对时间非降；若其成本恒等于预算 $E(t)$，则 $phi in Phi(E)$。若 $phi_* in Phi(E)$ 且每个时刻的检测概率都不小于同预算类中任何计划，则称 $phi_*$ 一致最优。]

正则检测函数严格递增，且对不同的 $y,y_0 >= 0$ 有
$ d(x,y)-d(x,y_0) < d_x'(y_0)(y-y_0). $
其边际效力严格递减并趋于 $0$；$d(x,y)=1-exp(-w(x)y)$（$w(x)>0$）是典型例子。

记 $q_x(y)=pi(x)d_x'(y)$，$Lambda_0 = op("ess sup")_(x in s) q_x(0)$，并令
$ q_x^(-1)(lambda) = op("sup") lr(\{ y >= 0 | q_x(y) >= lambda \}), quad Q(lambda)=integral_s q_x^(-1)(lambda) dif mu. $
Stone 水填充计划为
$ phi_*(x,t)=q_x^(-1)(Q^(-1)(E(t))). $

#theorem[水填充最优性][设 $pi$ 为目标密度、$d$ 在 $s$ 上正则、$E$ 非负且单调。则 $phi_* in Phi(E)$；对任意努力分配 $f$ 与任意 $t$，当 $integral_s f dif mu <= E(t)$ 时有 $integral_s d(x,f(x))pi(x) dif mu <= integral_s d(x,phi_*(x,t))pi(x) dif mu$。因此 $phi_*$ 在 $Phi(E)$ 中一致最优，且在忽略零测集的意义下唯一。]

#proof[关键是按边际回报阈值分配努力：拉格朗日乘子表明，在总量约束下每一点的边际回报应相等。对固定 $x$，$q_x(y) >= lambda$ 等价于 $y <= q_x^(-1)(lambda)$，故 $Q$ 是预算与阈值之间的严格递减连续函数。反解 $lambda=Q^(-1)(E(t))$ 使预算恰好用尽；检测函数的严格凹性保证阈值分配最大化积分，任意非阈值分配的损失可写成正值积分。]

当 $mu(s) in (0, infinity)$、$pi(x)=1/mu(s)$ 且检测同质 $d(x,y)=d_0(y)$ 时，水填充计划化为均匀分配 $phi_*(x,t)=E(t)/mu(s)$，检测概率为 $d_0(E(t)/mu(s))$。对 Koopman 指数 $d_0(y)=1-exp(-w y)$，此值为 $1-exp(-w E(t)/mu(s))$。若 $E(t)->infinity$ 且对几乎处处的正密度点有 $d(x,y)->1$，则水填充计划的检测概率趋于 $1$。在离散计数测度或欧氏空间 Lebesgue 测度下，若 $d_x$ 连续凹且非降（欧氏情形右连续单调并满足切片可测），Arkin–Stone 紧性论证保证一致最优动态计划存在。

#definition[虚拟队列近端步][设 $E$ 为实内积空间，$X subset E$ 为凸集，$g_k:X->bb(R)$ 为凸函数，$q_k>=0$，$alpha,beta>=0$，$s,u in E$。定义
$ Phi(x)=alpha chevron.l s,x chevron.r + alpha beta sum_k q_k max(g_k(x),0)+norm(x-u)^2. $
若 $Phi$ 在 $X$ 上取得唯一极小点 $w$，称 $w$ 为虚拟队列近端步；在非空紧凸集上，当各 $g_k$ 连续凸时该极小点存在唯一。]

#theorem[可行一步不等式][设 $w$ 为虚拟队列近端步，$0<alpha$，$norm(s)<=G$。对任意满足 $g_k(y)<=0$（所有 $k$）的 $y in X$，有
$ chevron.l s, u-y chevron.r <= frac(G^2 alpha,2)+frac(norm(y-u)^2-norm(y-w)^2,alpha). $ ]

#proof[由 $w$ 的极小性，将 $Phi(y)-Phi(w)$ 展开并用各 $g_k$ 的凸性估计惩罚项，得到含非负惩罚的二次不等式。条件 $g_k(y)<=0$ 使惩罚项消失；对 $2 alpha chevron.l s, w-u chevron.r$ 配方并结合 $norm(s)<=G$，即得所述形式。]

#theorem[在线凸优化的遗憾界][设 $X$ 为直径 $D$ 的凸集，梯度范数不超过 $G$。投影在线梯度下降取步长 $eta=D/(G sqrt(T))$ 时，静态遗憾不超过 $O(D G sqrt(T))$；对 $m$-强凸正则 $psi$ 和 $L$-Lipschitz 损失，FTRL 取步长 $alpha sqrt(m)/(L sqrt(t+1))$ 给出 $O(sqrt(T))$ 遗憾。尺度自由 FTRL 对任意满足 $norm(u)<=D$ 的 $u$ 有梯度自适应界
$ sum_t chevron.l v_t, z_t-u chevron.r <= frac(7,2) D sqrt(sum_t norm(v_t)^2), $
乘以指数权重并重标度梯度即得折扣遗憾的同类界。多专家虚拟队列方法以对数专家先验和路径长度 $P_x=sum_t norm(y_(t+1)-y_t)$ 给出动态遗憾界：其界由 $sqrt(T)$ 项与对数路径因子 $log(1+P_x/D)$ 组成，且常数可取为与 $T,m$ 无关。]

#proof[投影在线梯度下降用投影非扩张与配平方：一步给出到比较点距离平方的收缩，累加后优化步长。FTRL 用强凸正则的二次增长控制每步稳定性，再对 Lipschitz 损失求和。虚拟队列一步不等式把约束违反转为非负惩罚，与专家权重的指数更新相消，从而留下对数路径因子。]

相应下界由一维 Rademacher 和给出：在非空紧致域 $X$ 上，任意因果在线线性算法的期望遗憾至少为 $L op("diam")(X) sqrt(2T)/4$。因此上述 $O(sqrt(T))$ 界在阶上最优。

多智能体共识的平方分散度在对称正半定双随机混合下按第二大特征值收缩；离散选择、在线二分匹配与 MetaGrad 的专家网格为上述在线界提供离散可测性和自适应实现。

== 表演性优化与分段线性凸优化

本节讨论决策依赖分布下的表演性优化，以及分段线性凸函数的上境图、对偶与逼近。

#definition[分布敏感度][
设 $X$ 为伪度量空间，$Z$ 为带可测结构的伪度量空间，$D:X -> cal(M)(Z)$ 为测度值映射。若 $epsilon >= 0$ 且对一切 $x,x' in X$ 有
$ W_1(D x, D x') <= epsilon op("dist")(x,x'), $
则称 $D$ 为 $epsilon$-敏感，其中 $W_1$ 为基于耦合的 $1$-Wasserstein 距离。
]

#theorem[敏感期望界][
当 $W_1(mu,nu)<=r$ 时，对任意 $L$-Lipschitz 且关于 $mu,nu$ 可积的 $phi$，有
$ abs(integral phi dif mu - integral phi dif nu) <= L r. $
对 $epsilon$-敏感族 $D$，右端为 $L epsilon op("dist")(x,x')$。在实内积空间中，均值向量 $integral z dif mu$ 的平移也不超过同一上界。此外，对测度取期望保持强凸性与梯度 Lipschitz 性。
]

#proof[
对任意耦合 $pi$，由 $phi$ 的 Lipschitz 性逐点估计 $abs(phi(z)-phi(z'))$，积分后取下确界即得。均值向量界取向量值 $phi(z)=z$；保持性由积分的线性与单调性直接推出。
]

设 $E$ 为完备实内积空间，$l:E times Z -> bb(R)$。定义表演风险与解耦风险
$ V(theta)=integral l(theta,z) dif (D theta), quad F(theta_1,theta_2)=integral l(theta_1,z) dif (D theta_2). $
若 $theta_*$ 最小化 $theta -> F(theta,theta_*)$，则称 $theta_*$ 表演稳定；记 $G(theta)=op("argmin")_(theta') F(theta',theta)$ 为重复风险最小化映射。

#theorem[表演稳定性与压缩][
若 $D$ 为 $epsilon$-敏感，每个 $l(dot,z)$ 为 $mu$-强凸且其梯度 $L$-Lipschitz，并且 $epsilon L < mu$，则存在唯一表演稳定点，且 $G$ 为 $L epsilon / mu$-Lipschitz。阈值 $epsilon L = mu$ 处唯一性可失效。
]

#proof[
冻结目标仍强凸光滑，故极小点唯一。在两个极小点处使用一阶变分不等式，并由敏感期望界比较梯度，得到 $mu norm(G theta-G theta') <= L epsilon norm(theta-theta')$。
]

在乘积希尔伯特空间上，相应表演鞍点问题在同样条件下存在唯一均衡；投影原始—对偶迭代的收缩因子为
$ rho = sqrt(1-2 eta mu + eta^2 L^2)+eta epsilon L, $
当 $eta$ 使 $0<rho<1$ 时线性收敛。半径 $c$ 的范数截断把期望偏差控制在 $max(B-c,0)$ 内；总变差敏感时，有界检验函数的期望差由 $2M beta$ 乘距离控制。

转向分段线性凸优化。对有限指标集 $K$、斜率 $mu_k$ 与阈值 $theta_k$，令
$ p(u)=max(0, max_(k in K) mu_k (u-theta_k)). $
称 $x$ 满足 $p$ 的线性上境图，若 $0<=x$ 且 $mu_k(u-theta_k)<=x$ 对所有 $k in K$ 成立。

#theorem[分段线性上境图与 BPR 切线下界][
对任意 $K$，$p(u)<=x$ 当且仅当上述线性上境图条件成立；若 $x_i$ 是各分量延迟的上境图变量，则
$ sum_i p_i(u_i) <= sum_i x_i, $
且正权重下等号成立当且仅当每个 $x_i=p_i(u_i)$。对 BPR 延迟 $q(u)=tau(1+alpha(u/c)^4)$，其切线 $q(u_0)+q'(u_0)(u-u_0)$ 处处不超过 $q(u)$，严格正参数下仅于 $u=u_0$ 接触。
]

#proof[
上境图等价是最大值的定义；和式界由逐项相加得到，等号条件来自非负权与松弛非负。BPR 切线界即凸性，由四阶项的非负平方分解可见切触唯一性。
]

再设有限指标集 $s$、单价 $c_j$、容量 $C_j$ 与负载 $o$，令
$ L_a(o)=a o - sum_(j in s) max(0,a-c_j) C_j, quad m(o)=max_(j in s) L_(c_j)(o), $
空集时 $m(o)=0$。这是箱约束分配 $0<=phi_j<=C_j$、$sum_(j in s) phi_j=o$ 的线性代价最小值函数。

#theorem[箱约束线性最小化的强对偶][
若 $C_j>=0$ 且 $0<=o<=sum_(j in s) C_j$，则 $m(o)$ 等于所有可行分配 $phi$ 的代价 $sum_(j in s) c_j phi_j$ 的下确界，并由按单价排序的贪心分配达到；任意斜率的支撑线 $L_a(o)$ 在可行负载区间上均不超过 $m(o)$。
]

#proof[
弱对偶由 $L_a(o)<=sum_(j in s) c_j phi_j$ 得到。在断点 $a=c_j$ 处按 $c_j<a$ 取满、$c_j>a$ 取零可实现互补松弛并取等；任意 $a$ 的线位于相邻断点线之下，故最大值 $m$ 控制所有支撑线。
]

对称绝对值包络的正价格 KKT 系统同样迫使上境图变量等于包络值；有限最大仿射函数的最大凸下包络及其极大—极小格表示给出凸表示的闭包性质。最后，紧区间上的连续函数可由分段线性函数一致逼近，相应凸组合混合整数松弛的投影紧致，并且在细分加密下自适应算法有限终止。

== 原始–对偶方法：对偶分解、算子度量与分裂算法

#definition[约束耦合、共识与超梯度][
设 $I$ 有限，$H$ 为实内积空间，$f_i:X_i -> bb(R)$，$g_i:X_i -> H$，$S_i subset X_i$，$b in H$。记
$ cal(X)(b) = lr(\{ x in product_(i in I) S_i | sum_i g_i(x_i)=b \}), $
$ cal(L)(x,lambda) = sum_i lr(f_i(x_i)+chevron.l lambda,g_i(x_i) chevron.r) - chevron.l lambda,b chevron.r, $
$ q(lambda)=op("inf")_(x in product_i S_i) cal(L)(x,lambda). $
共识情形以有限集 $Omega$ 代替 $I$，要求存在 $u$ 使 $Phi_omega(x_omega)=u$；若 $sum_omega lambda_omega=0$，称乘子平衡，此时拉格朗日函数在可行点上化为 $sum_omega f_omega(x_omega)$。若函数 $q$ 在 $lambda$ 处满足 $q(lambda') <= q(lambda)+chevron.l lambda'-lambda,s chevron.r$，则称 $s$ 为 $q$ 在 $lambda$ 处的超梯度。
]

#theorem[对偶上升与遍历原始恢复][
若各局部项在 $S_i$ 上下有界且有可行点，则 $q(lambda)<=sum_i f_i(x_i)$。若 $x_i$ 极小化 $lambda$ 处的局部拉格朗日函数，则残差 $s=sum_i g_i(x_i)-b$ 是 $q$ 在 $lambda$ 处的超梯度，且沿 $lambda_(t+1)=lambda_t+alpha_t s_t$ 有
$ norm(lambda_(t+1)-lambda^*)^2 <= norm(lambda_t-lambda^*)^2 - 2 alpha_t lr(q(lambda^*)-q(lambda_t)) + alpha_t^2 norm(s_t)^2 . $
取 $alpha_t=alpha_0/sqrt(t+1)$，求和得某 $t<T$ 的对偶间隙为 $O(lr((1+op("log") T)/sqrt(T)))$。对 $g_j x<=0$ 的投影次梯度法，步长 $epsilon_0/(t+1)$ 使乘子收敛到非负对偶极小点；强对偶下，加权平均
$ overline(x)_t^nu = lr(sum_(s=1)^t s^nu)^(-1) sum_(s=1)^t s^nu x_s quad (nu>0) $
渐近可行且目标趋优，聚点属于原始最优集，最优集为单点时全序列收敛。
]

#proof[
关键是把逐块极小化写成全局拉格朗日函数的下界。对任意 $lambda'$，
$ cal(L)(x,lambda') >= cal(L)(x,lambda)+chevron.l lambda'-lambda,s chevron.r, $
取下确界即得 $s$ 为超梯度。展开更新式并利用此不等式，即得单步距离估计；求和后用调和级数界 $sum_(t<T)1/(t+1)<=1+op("log") T$。遍历恢复由凸性把加权平均代入约束与目标，再用对偶下界夹逼；单点情形由唯一聚点推出全序列收敛。
]

#definition[半正定算子、鞍点算子与预条件度量][
对连续线性算子 $P$，若 $P$ 自伴且 $chevron.l z,P z chevron.r >=0$ 对所有 $z$ 成立，称其自伴随半正定，并记 $q_P(z)=chevron.l z,P z chevron.r$、$norm(z)_P=sqrt(q_P(z))$。即使存在非零 $z$ 使 $norm(z)_P=0$，仍有退化 Cauchy–Schwarz 不等式与三点恒等式
$ 2 chevron.l P(a-b),b-c chevron.r = norm(a-c)_P^2 - norm(b-c)_P^2 - norm(a-b)_P^2 . $
由此得 $chevron.l P(a-b),b-c chevron.r <= (norm(a-c)_P^2 - norm(b-c)_P^2)/2$。对 $A:X->Lambda$，令
$ cal(B)_alpha(x,lambda)=(alpha x+A^* lambda, A x+alpha lambda) ; $
当 $alpha>=0$ 时其半正定当且仅当 $alpha>=norm(A)$，故 PDHG 步长阈值 $eta norm(A)<=1$ 最优；三块退化 ADMM 算子
$ cal(A)_eta = mat(delim: "[", 0,0,0; 0,eta A^*A,-A^*; 0,-A,eta^(-1) I) $
对一切 $eta>0$ 自伴随半正定。有限简单图 $G$ 上，设 $D$ 为有向边关联矩阵、$S$ 为反向矩阵，$R=(I+rho D^T D)^(-1)$，局部代理 $x=R(u+D^T z)$，则松弛共识 ADMM 的转移矩阵和仿射输入为
$ T=I-beta(I+S-2 rho S D R D^T), quad b=2 beta rho S D R u. $
对鞍点问题，记 $cal(F)(x,lambda)=partial_x L(x,lambda) times partial_lambda(-L(x,lambda))$，则 $0 in cal(F)(x,lambda)$ 当且仅当 $(x,lambda)$ 为全局鞍点；结构拉格朗日函数 $L=f+Phi-h$ 的次微分在有限值处计算，当 $Phi=-chevron.l lambda,A x-b chevron.r$ 时，两个分量分别平移 $A^*lambda$ 与 $-(A x-b)$。平滑–非光滑费马规则为 $-nabla psi(x) in partial phi(x)$；若 $f$ 凸且梯度 $M$-Lipschitz，则有三点不等式
$ f(y)-f(x) <= chevron.l nabla f(z),y-x chevron.r + M/2 norm(z-y)^2 . $
在实 Hilbert 空间 $H_1,H_2$ 上，设 $L:H_1->H_2$ 有界，Chambolle–Pock 度量与能量为
$ cal(M)_(tau sigma)(x,y)=(tau^(-1)x-L^*y,-L x+sigma^(-1)y), $
$ E_(tau sigma)(x,y,x^*,y^*)=norm(x-x^*)^2/(2tau)+norm(y-y^*)^2/(2sigma)-chevron.l L(x-x^*),y-y^* chevron.r . $
当 $tau,sigma>0$ 且 $tau sigma norm(L)^2<1$ 时该度量为正定二次型；鞍点 KKT 算子
$ cal(T)(x,y)=(partial F(x)+L^* y) times (partial G^*(y)-L x) $
极大单调，其零点由 $-L^* y in partial F(x)$、$L x in partial G^*(y)$ 刻画。单位外推步为
$ x^+=op("prox")_(tau F)(x-tau L^* y), quad y^+=op("prox")_(sigma G^*)(y+sigma L(2x^+-x)). $
复合问题 $op("min")_x(g(x)+f(K x))$ 由 $L=K$、$F=g$、$G^*=f^*$ 给出，其对偶为 $g^*(-K^* u)+f^*(u)$。
]

#theorem[分裂算法收敛与阈值][
设 $F,G^*$ 为正常、下半连续凸函数。若 $tau,sigma>0$、$tau sigma norm(L)^2<1$ 且零点集非空，则有限维空间中单位外推的 Chambolle–Pock 迭代收敛到某个鞍点零点；能量沿迭代 Fejér 单调，步长能量望远镜可和，迭代有界且渐近正则。复合情形在 $gamma tau norm(K)^2<1$ 下从任意初值收敛到复合鞍点。对共识 ADMM，当 $rho>0$ 且 $0<beta<1$ 时，不动子空间的正交补不变，约化转移矩阵 Schur 稳定，故约化平衡方程有唯一解；局部代理只依赖正交补分量，在连通图上平衡处恒为全局平均 $(sum_j u(j,r))/abs(V)$。阈值不可放宽：$tau=sigma=1$、$L=id$ 时度量失去正定性，而 $tau=sigma=2$ 时即使鞍点存在，迭代也可无界；$alpha<norm(A)$ 时 $cal(B)_alpha$ 亦非半正定。
]

#proof[
核心是预条件预解式。近端步等价于鞍点 KKT 算子的预解式不动点，而 $E$ 正是 $cal(M)$ 的二次型。近端算子的非扩张性给出
$ E(z_(k+1),z^*)+E(z_(k+1),z_k)<=E(z_k,z^*) . $
求和后步长项平方可和，故序列有界；有限维中任一聚点由单调性进入零点集，再由 Fejér 单调性推出全序列收敛。复合情形只需把 $L$ 换为 $K$，并取 $F=g$、$G^*=f^*$；共识 ADMM 的稳定性由复反射算子的范数耗散恒等式与正交分解得到，尖锐性则由二次型在负方向上的取值或迭代矩阵谱半径看出。
]

连续时间方面，近端增广拉格朗日 $cal(L)_mu(x,y)=f(x)+cal(M)_(mu g)(T x+mu y)-mu/2 norm(y)^2$ 的原始–对偶向量场全局 Lipschitz，其唯一平衡点恰为鞍点，并具有显式二次 Lyapunov 函数；广义增广拉格朗日对混合约束保持同类性质，且在不等式约束下保持对偶正象限。对全局严格凸–凹的 $F$，鞍点动力学 $dot x=-partial_x F$、$dot y=partial_y F$ 全局渐近收敛；双线性例子 $F(x,y)=x y$ 的周期轨道表明严格性不可省略。

== 鲁棒控制与黎曼优化中的证书

在鲁棒优化中，线性约束对不确定集的全体验证可转化为支撑函数不等式。对 $S subset.eq RR^iota$ 与 $a in RR^iota$，定义
#definition[支撑函数][
$ delta^*(a|S) = op("sup")_(xi in S) a^T xi. $
]
当 $S$ 非空且线性像上有界时，$forall xi in S, a^T xi <= b$ 等价于 $delta^*(a|S) <= b$。记
$ Delta_Gamma = {delta in [0,1]^iota | sum_i delta_i <= Gamma}, quad U(c_0,d,Gamma) = {c_0 + (d_i delta_i)_i | delta in Delta_Gamma}. $
这两类集合分别称为预算多面体与预算不确定集；它们凸、随预算单调，零预算时退化为原点或名义点，整数预算时极点为 $0$-$1$ 向量。一般极点在 $[0,1]$ 中至多有一个分数坐标，并可作互不相交的 $0$-$1$ 分解，故极点集有限；线性最大化在极点上达到。离散预算的子集最大化可化为阈值最小化，Lee--Kwon 约化进一步把阈值指标压缩为 $m$ 及满足 $Gamma <= k < m$ 且 $k-Gamma$ 为偶数的指标，最优值不变。

#theorem[交集支撑函数的精确对偶][
设 $S_1,S_2 subset.eq RR^iota$ 为紧凸集且 $S_1 inter op("int") S_2 != emptyset$。则对任意 $a$，有
$ delta^*(a|S_1 inter S_2) = op("inf")_w (delta^*(w|S_1)+delta^*(a-w|S_2)). $
]
因此交集上的鲁棒线性约束等价于存在 $w$ 使右端不超过 $b$；对变换后的 $l_p$ 球与箱体的交，这一对偶给出有限维线性规划重构。预算多面体上的线性最大化也有强弱对偶，并在极点处达到。

控制方面，连续时间状态空间实现 $(A,B,C,D)$ 的传递矩阵为
$ G(s)=C(s I-A)^(-1)B+D, $
其频率响应为 $G(i omega)$，$H_infinity$ 范数为 $op("sup")_omega norm(G(i omega))$。有限频率网格上的最大值结合 Katz 一阶区间界，可把连续频率上确界化为有限个区间证书；有限个实解析分支的最大值在局部极大点处具有 $C^2$ 正则性。设 $X$ 对称，令
$ M(X)=mat(delim: "(", X A + A^T X + C^T C, X B + C^T D; B^T X + D^T C, D^T D - gamma^2 I). $
#theorem[有界实引理][
对 $gamma>0$，$A$ 为 Hurwitz 稳定且 $op("sup")_omega norm(G(i omega))<gamma$，当且仅当存在对称 $X$ 使 $X$ 正定且 $M(X)$ 负定。严格真情形 $D=0$ 时，三块线性矩阵不等式与两块形式等价。
]

对严格真系统，平方 $H_2$ 范数等于脉冲响应在 $[0,infinity)$ 上的平方 Frobenius 积分，也等于 $op("tr")(C W_c C^T)$，其中 $W_c$ 为可控 Gramian；Hurwitz 稳定性可由严格 Lyapunov 不等式判定，并给出 $H_2$ 上界。全块 $S$-过程则断言：在非空紧致的不确定块集合上，受约束的二次负定性等价于存在分块乘子；空集或非紧致时结论可失效。实解析 Hermitian 矩阵族的 Rellich 局部对角化、全局延拓以及 Puiseux 幂代换分裂，为上述频率证书提供了谱分支的解析基础。

黎曼优化部分考察光滑黎曼流形 $M$。若 $M$ 嵌入有限维欧氏空间，则 $f$ 的黎曼梯度是环境梯度在切空间上的正交投影；沿极小测地线的平行移动定义梯度的 Lipschitz 常数。下述二次上界是核心结果。
#theorem[黎曼下降引理][
若 $M$ 完备且 $f$ 具有 $L$-Lipschitz 黎曼梯度，则对任意 $x in M$ 与 $v in T_x M$，有
$ f(exp_x v) <= f(x) + chevron.l "grad" f(x), v chevron.r + L/2 norm(v)^2. $
]
这里 $exp_x$ 为黎曼指数映射；同一估计对任意径向测地线成立。若进一步满足黎曼 Polyak--Łojasiewicz 不等式
$ 2m(f(x)-f^*) <= norm("grad" f(x))^2 $
且 $m>0$，则临界点给出全局下界，梯度范数控制函数值差距。嵌入子流形的收缩界把欧氏二次上界转为黎曼下降；单位球面上的径向归一化与斜流形上的逐列正交投影给出具体实例。Stiefel 流形上的 Moreau 包络满足一步下降，配合步长 $1/sqrt(t+1)$ 得到非光滑子梯度法的收敛；Bregman Euler--Lagrange 流在 Hessian 上界与径向测地凸性下能量单调，并推出 $O(t^{-p})$ 的收敛速率。

== 调度优化中的区间约束与缩放相对图

设任务 $i$ 在时刻 $s_i$ 开始、持续 $p_i$，执行区间为半开区间 $I_i=[s_i,s_i+p_i)$。时刻 $t$ 的活跃任务由 $s_i<=t<s_i+p_i$ 刻画，累积负载即其个数；$p_i<=0$ 时 $I_i$ 为空，$p_i>0$ 时 $s_i in I_i$。对有限任务集 $A$ 与容量 $c in bb(N)$，若每一时刻的活跃任务数不超过 $c$，称排程 $(s,p)$ 满足容量 $c$。

#theorem[一维半开区间 Helly 定理][有限非空族 $\{I_i\}_{i in Q}$ 有公共点，当且仅当任意 $i,j in Q$ 满足 $s_i<s_j+p_j$；此时最大开始时刻属于所有 $I_i$。若所有 $p_i>0$，只需对不同的 $i,j$ 检验。]
#proof[取 $t_0=max_(i in Q)s_i$。由 $s_i<=t_0$ 及对所有 $i,j$ 的 $s_i<s_j+p_j$ 可得 $t_0<s_i+p_i$，故 $t_0 in I_i$；反之公共点直接给出上述端点不等式。]

容量约束有组合刻画：$c>0$ 时，满足容量 $c$ 当且仅当每个 $c+1$ 元子集含两个区间不交的任务，也等价于可分配到 $c$ 条互不重叠的并行槽。若任务均在 $[a,b]$ 内且总加工量为 $P$，则 $P<=c(b-a)$，故完工期 $M$ 满足 $P/c<=M$。

并行机排程中，每台机器的空闲时间为完工期减去该机加工总量。均匀机的负荷为 $sum_(phi(j)=i)p_j/v_i$，最优完工期夹在总工作量下界与加 $p_max/v_min$ 的贪心上界之间；同速同长时取整给出精确值。加权完工时间由条件 $w_j p_h<=w_h p_j$ 的加权最短加工时间序刻画，平方和分解给出并行机下界。共同交期的提前工作量等于各机负荷截断之和，总量不超过 $min(sum p_j, m d)$。固定顺序路线由前推、后推收紧时间窗，等待向量与开始时间向量仿射等价，前缀有界等待的最小化由贪心填充与 Abel 求和弱对偶求解；等长批处理由最早期限优先分配与到达时刻网格离散化，阈值退化排程可左移，其判定实例有多项式时间编码。

#theorem[预占调度的整数化与 EDF 判据][设释放时刻与加工量为整数。对分量非降的完工目标，任一可行预占排程可化为在每个单位区间 $[m,m+1)$ 上活跃任务恒定的排程；目标严格递增时，最优排程不含相互穿插的两个任务。另设期限 $D_j<=H$ 与禁用槽集 $B$，存在避开 $B$ 的按期排程，当且仅当在线最早期限优先算法成功，且它等价于按期限顺序分配最早空槽。]

#definition[缩放相对图][设 $H$ 为实内积空间，$A:H->2^H$ 为集值算子。对 $u in A(x)$、$v in A(y)$、$x!=y$，令 $phi$ 为 $u-v$ 与 $x-y$ 的夹角，并令
$ z = frac(norm(u-v), norm(x-y)) e^(i phi) quad "或" quad frac(norm(u-v), norm(x-y)) e^(-i phi) . $
这些点连同（当 $A$ 非单值时）无穷远点组成 $A$ 的缩放相对图 $cal(G)(A)$，其有限部分记作 $cal(G)_f(A)$。平移、实伸缩、关系取逆与预解式分别诱导图的平移、伸缩、取逆及变换 $z |-> (1+alpha z)^(-1)$。]

称算子类 $cal(A)$ 为图满的，若 $A in cal(A)$ 当且仅当 $cal(G)(A) subset.eq union.big_(B in cal(A)) cal(G)(B)$。若有限图对每个 $z$ 含有连接 $z$ 与共轭 $z$ 的实线段，或含有连接二者的左、右圆弧，分别称类具有弦性质或弧性质。若类由非负齐次函数 $h$ 的不等式
$ h(norm(u-v)^2, norm(x-y)^2, chevron.l u-v, x-y chevron.r)<=0 $
刻画，则该类必为图满的。

#theorem[算子类的精确图][记 $cal(L)_L$、$cal(N)_theta$、$cal(M)$、$cal(M)_mu$、$cal(C)_beta$ 分别为集值 $L$-Lipschitz、$theta$-平均、单调、$mu$-强单调与 $beta$-余强制类。它们均为图满的，且
$ cal(G)(cal(L)_L)=\{w in bb(C)|abs(w)<=L\},quad cal(G)(cal(N)_theta)=\{w in bb(C)|abs(w-(1-theta))<=theta\}, $
$ cal(G)(cal(M))=\{w in bb(C)|0<=op("Re") w\} union \{infinity\},quad cal(G)(cal(M)_mu)=\{w in bb(C)|mu<=op("Re") w\} union \{infinity\}, $
$ cal(G)(cal(C)_beta)=\{w in bb(C)|abs(w-(2beta)^(-1))<=(2beta)^(-1)\}. $]

对真凸下半连续函数，Baillon–Haddad 定理把 $L$-强光滑与 $L^(-1)$-余强制对应，Moreau 恒等式把预解类化为 $1$-光滑梯度类，Rockafellar–Brezis 积分给出
$ partial cal(F)_(mu,L)=partial cal(F)_(mu,infinity) inter partial cal(F)_(0,L) . $
这些次微分类的图仍为半平面或圆盘，但类本身并非图满的；单调、Lipschitz、平均与余强制类具有右弧性质，取负得到左弧性质。

#theorem[和与复合的图公式][设 $cal(A),cal(B)$ 为有限部分非空的图满类。若至少一类具有弦性质，则
$ cal(G)_f(cal(A)+cal(B))=cal(G)_f(cal(A))+cal(G)_f(cal(B)); $
若至少一类具有弧性质，则
$ cal(G)_f(cal(A) compose cal(B))=cal(G)_f(cal(A)) cal(G)_f(cal(B)). $
特别地，两个 $(1/2)$-平均类复合的有限图为心脏线 $\{z in bb(C)|2 abs(z)^2<=abs(z)+op("Re") z\}$，且该复合类严格含于 $2/3$-平均类。]

== 二阶优化、自和谐函数与集合优化

#definition[带形状的立方正则化模型][
设 $U$ 为正交矩阵。对向量 $s$ 定义形状范数
$ norm(s)_U := norm(U^T s)_3 . $
它是范数，且对 $n$ 维坐标满足
$ n^(-1/6) norm(s)_2 <= norm(s)_U <= norm(s)_2 . $
给定 $f_0,g,B,mu$，定义立方正则化模型
$ m(s) = f_0 + g^T s + frac(1, 2) s^T B s + frac(mu, 3) norm(s)_U^3 . $
]

当 $B=U op("diag")(lambda) U^T$ 时，上式按 $U$ 的坐标分离为一维模型之和；一维模型 $g t + frac(lambda,2)t^2+ frac(mu,3)abs(t)^3$ 的全局极小点有闭式表达，退化情形单独选取 $ -lambda/mu $。在 Hilbert 空间上，类似模型可配任意有界（甚至非对称）的拟牛顿曲率算子与范数等价正则项，接受步由实际下降与模型下降之比决定。

#theorem[自适应立方正则化的全局收敛性][
设 $f$ 为下有界的连续可微函数，梯度连续，曲率算子 $B_k$ 一致有界，正则项 $phi_k$ 一致等价于 Hilbert 范数。若每步取至少不劣于负梯度方向的试探步，并按下降比接受或拒绝，则
$ liminf_(k -> infinity) norm(nabla f(x_k)) = 0 . $
若梯度在步长趋于零的子列对上一致连续，则整条迭代序列满足同一结论。]

#theorem[Newton–Kantorovich 定理][
设 $E,F$ 为 Banach 空间，$f:E→F$ 在凸集 $D$ 上二次可微，$x_0∈D$。记
$ psi_(eta,K)(t) = frac(K,2)t^2 - t + eta , quad t_star = frac(1 - sqrt(1-2K eta), K) , $
并假定 $eta≥0$、$K>0$、$K eta≤1/2$、闭球 $overline(B)(x_0,t_star)⊆D$，且 $f$ 在 $D$ 上满足仿射协变的 Kantorovich 条件。则 Newton 迭代 $x_(k+1)=x_k-D f(x_k)^(-1) f(x_k)$ 收敛到 $D$ 中的一个零点 $x_star∈overline(B)(x_0,t_star)$。此外，$x_star$ 在另一 Kantorovich 根所界定的开球内唯一；当 $K eta=1/2$ 时，它在闭球 $overline(B)(x_0,t_star)$ 内唯一。该条件对值域连续线性等价的后复合保持不变，故定理是仿射协变的。]

#definition[自和谐函数][
设 $f:RR^n→RR$ 凸且 $C^3$，$M≥0$。记 $H(x)=nabla^2 f(x)$，$norm(v)_z=sqrt(v^T H(z)v)$。若
$ abs(D^3 f(x) lr([u,u,u])) <= 2 M (u^T H(x) u)^(3/2) $
对所有 $x,u$ 成立，称 $f$ 为 $M$-自和谐的；由对称三线性极化的 Banach 定理，对角三次界可提升为全三线性界。若 $f$ 凸且 $C^2$，存在 $M>0$ 使
$ H(y)-H(x) <= M norm(x-y)_z H(w) $
对所有 $x,y,z,w$ 在 Loewner 序下成立，称 $f$ 为 $M$-强自和谐的。记 Newton 减量 $lambda(x)=sqrt(nabla f(x)^T H(x)^(-1) nabla f(x))$。]
Loewner 序下的正定二次型夹逼与矩阵区间积分保持正定性，为这些 Hessian 比较提供了基础。

#theorem[自和谐 Newton 理论][
在相应 Hessian 正定或全局严格凸假设下，对 $M$-自和谐函数有 Dikin 夹逼
$ (1-M norm(y-x)_x)^2 H(x) <= H(y) quad (M norm(y-x)_x<1) , $
阻尼 Newton 步满足
$ f(x^+)-f(x) <= -M^(-2) omega(M lambda(x)) , $
且纯 Newton 步在 $lambda(x)<1/M$ 时满足
$ lambda(x^+) <= frac(M lambda(x)^2, (1-M lambda(x))^2) . $
对强自和谐函数，Hessian 及其逆满足 $(1+M norm(y-x)_x)^(-1) H(x) <= H(y)$ 型夹逼，并给出 $C^2$ 阻尼下降 $f(x)-f(x^+) >= frac(1, 4M^2) omega(2M lambda(x))$。所有自和谐函数有全局 Nesterov 下界
$ f(y) >= f(x) + nabla f(x)^T (y-x) + M^(-2) omega(M norm(y-x)_x) , $
以及不要求严格凸的有理下界，其中末项换为
$ frac(norm(y-x)_x^2, 2(1+M norm(y-x)_x)) . $
这里 $omega(t)=t-log(1+t)$。]

在二阶光滑性方面，若 Hessian 为 $rho$-Lipschitz，则三次 Taylor 上界成立；任一满足 $norm(nabla f(x))<=epsilon$ 的点或为 $(epsilon,sqrt(rho epsilon))$-二阶稳定点，或为严格鞍点，后者在有限维时给出负曲率特征方向。对 $L$-光滑且下有界的函数有自界不等式 $norm(nabla f(x))^2 <= 2L(f(x)-f_"low")$。拟牛顿近似中，SR1 更新保持对称并满足割线方程；在保护条件下其有限内存窗口具有 Frobenius 界，且 Byrd–Nocedal–Schnabel 公式将其紧表示为低秩修正。

集合优化中，记 $A <=_l B$ 表示每个 $b∈B$ 被某个 $a∈A$ 在逐坐标序下小于等于；严格版本用强支配。集合值映射 $F:X→2^(RR^ι)$ 的 $l$-弱有效解指 $x_bar∈Omega$ 且不存在 $x∈Omega$ 使 $F(x)$ 严格下集优于 $F(x_bar)$。单侧 Hausdorff 过量为
$ e(A,B)=op("sup")_(a in A) op("inf")_(b in B) norm(a-b) . $
对真锥 $K$ 及内点方向 $e$，Gerstewitz 泛函定义为
$ phi_(K,e)(x)=op("inf") lr(\{ t in RR | t e - x in K \}) . $
对集合值映射，以 $F(z)+K$ 为 $K$-上图，用单侧过量定义锥 Fréchet 上、下子微分；单值实函数时它们退化为通常的 Fréchet 次微分，而沿锥方向的单侧界给出 $K$-Lipschitz 性。

#theorem[集合优化的基本结果][
设 $ι$ 有限。紧集 $A⊆RR^ι$ 的 Pareto 极小集满足外部稳定性：每个 $y∈A$ 都有极小元 $z∈A$ 使 $z<=y$；故非空紧集的 Pareto 极小集非空。单侧过量在左右集合同时加 $K$、取闭包，以及把 $K$ 换为内部时保持相应不变性；当 $B$ 紧且 $alpha>=0$ 时，$e(A,B)<=alpha$ 等价于 $A$ 包含于 $B$ 与半径 $alpha$ 的闭球之和。实心真锥的正规性在赋范空间中等价于存在 $alpha>0$，使 $z,y,y-z∈K$ 时 $norm(z)<=alpha norm(y)$。对 $phi_(K,e)$ 有连续、凸、正齐次和平移协变，且
$ lr(\{x | phi_(K,e)(x) <= r\}) = r e - K . $
此外，$K$-紧致集在局部凸空间中弱 $K$-闭，$K$-序列紧致集在赋范空间中 $K$-有界且 $K$-闭；Pontryagin 差 $A$ 关于 $B$ 由 $forall b in B, x+b in A$ 刻画，其与 $B$ 的和包含于 $A$。有限重向量化 $p$ 的弱有效投影随 $p$ 单调，并逼近下弱有效决策集；决策集有 $m$ 个元素时取 $p=max(1,m-1)$ 即精确。]

== 随机优化的场景方法、机会约束与分布鲁棒性

设 $X$ 为决策空间，$Xi$ 为不确定参数空间，$X(xi) subset.eq X$ 为参数 $xi$ 下的可行集。对有限指标集 $s$ 与样本 $omega$，场景可行集为
$ X_s(omega) = X_0 inter.big_(i in s) X(omega_i), $
其决策 $x$ 的违约概率记为 $V_P(x) = P\{xi | x in.not X(xi)\}$。以下约定 $P$ 为概率测度，并记二项尾式。

#definition[二项尾与后验风险][
对 $h <= N$ 与 $epsilon in [0,1]$，令
$ B(N,h,epsilon) = sum_(i=0)^(h-1) binom(N,i) epsilon^i (1-epsilon)^(N-i). $
定义最小样本量
$ N_0(h,epsilon,beta) = op("inf") lr(\{ N in bb(N) | B(N,h,epsilon) <= beta \}), $
以及由 $B(N,h,epsilon(N,h,beta)) = beta$ 确定的后验风险 $epsilon(N,h,beta)$；约定 $h=0$ 时它等于 $0$，$N<h$ 时等于 $1$。
]
该尾式等于 $1-I_epsilon(h,N-h+1)$，也等于二项分布质量与 Beta 上尾质量；当 $1<= h<= N$ 时它关于 $epsilon$ 严格递减、关于 $N$ 不增。后验风险关于 $h$ 递增、关于 $N$ 递减；特别地 $epsilon(N,1,beta) = 1-beta^(1/N)$。

#theorem[场景可行性保证][
设随机约束确定凸可行集，目标凸，样本最优解唯一，且最优解由至多 $h$ 个支撑场景决定。则对 $epsilon,beta in (0,1]$，当 $B(N,h,epsilon) <= beta$ 时，样本最优解的违约概率不超过 $epsilon$ 的概率至少为 $1-beta$。特别地，若
$ N >= frac(2,epsilon) lr((h + log frac(1,beta))), $
则该保证成立。有限池 $M$ 中相应的超几何尾为
$ H(M,N,h,k) = sum_(i=0)^(h-1) binom(k-1+i,i) binom(M-k-i,N-i), $
当池中比例 $k/M -> epsilon$ 时，除以 $binom(M,N)$ 后趋于 $B(N,h,epsilon)$。
]
#proof[
关键是支撑计数与样本交换性。留一法改变最优解的坐标构成支撑集；若支撑数至多为 $h$，则违约概率大于 $epsilon$ 时相应的坏坐标数不足 $h$，故其概率受 $B(N,h,epsilon)$ 控制。有限池情形只需把有序子集改为超几何抽取，令池规模趋于无穷即得二项极限。
]

#proposition[联合约束的分摊与核分解][
若决策在所有 $P in cal(P)$ 下满足联合机会约束 $P(forall j, g_j(x,xi) <= 0) >= 1-epsilon$，则每个单独约束均满足 $P(g_j(x,xi) <= 0) >= 1-epsilon$。反之，若各单独约束的违约为 $epsilon_j$ 且 $sum_j epsilon_j <= epsilon$，则联合约束成立；统一取 $epsilon_j = epsilon/m$ 即可。对马尔可夫核 $kappa$ 与联合分布 $P_theta times.o kappa$，若联合满足概率至少 $1-bar epsilon$ 且 $bar epsilon <= epsilon_1 epsilon_2$，则
$ P_theta lr( kappa_theta(S_theta) >= 1-epsilon_1 ) >= 1-epsilon_2. $
]
#proof[
联合推出单个来自事件包含，反方向由并集界得到；核分解则由条件违约概率的马尔可夫不等式给出。
]

记 $Phi$ 为标准正态分布函数，并令
$ kappa_G(epsilon) = -Phi^(-1)(epsilon), quad kappa_C(epsilon) = sqrt((1-epsilon)/epsilon). $

#theorem[高斯与均值--协方差半空间约束][
对 $zeta$ 服从 $N(m,S)$ 与 $epsilon in (0,1)$，有
$ P lr(\{ c + lr(chevron.l v, zeta chevron.r) <= 0 \}) >= 1-epsilon $
当且仅当
$ c + lr(chevron.l v, m chevron.r) + kappa_G(epsilon) norm(S^(1/2) v) <= 0. $
将 $N(m,S)$ 换为均值 $m$、协方差 $S$ 的全体概率分布，则同一命题中的 $kappa_G$ 恰换为 $kappa_C$；且 $kappa_G <= kappa_C$。对角协方差 $"diag"(sigma_i^2)$ 时，在 $eta <= 1/2$ 下该约束等价于 Lorentz 二阶锥条件，因而可行集凸；当 $eta > 1/2$ 时凸性一般失效。高斯期望损失在全空间上凸，并可写成二阶锥约束。
]
#proof[
高斯情形由线性泛函为正态变量及分位数直接得到；均值--协方差情形化为单边切比雪夫不等式，等号由两点分布达到。对角情形识别标准差向量后即为二阶锥的旋转表示；凸性阈值来自分位数变号，超过一半后可取相反方向的两点分布破坏凸性。
]

设正半定核 $k$ 满足 $k(xi,xi) <= C$，以 $mu_P$ 记概率测度的核均值嵌入，$"MMD"$ 为两个嵌入之距离。半径 $rho$ 的球记为 $cal(B)_"MMD"(mu_0,rho)$。有限型 $I$ 上，给定凸函数 $phi$ 且 $phi(1)=0$，令 $Delta_I$ 为概率单纯形，
$ cal(B)_phi(q,delta) = lr(\{ p in Delta_I | sum_(j in I) q_j phi(p_j / q_j) <= delta \}). $

#theorem[分布鲁棒模糊集的集中与对偶][
MMD 球关于半径单调、可凸组合封闭。若 $xi_1,dots.h,xi_N$ 独立取自 $P_0$，经验核均值嵌入记为 $mu_N$，则
$ P_0^(times.o N) lr(\{ norm(mu_(P_0)-mu_N) <= sqrt(frac(C,N)) + sqrt(frac(2 C log(1/delta),N)) \}) >= 1-delta, $
从而经验球以概率 $1-delta$ 覆盖 $P_0$。对 $phi$ 散度球，若 $phi >= 0$ 且其延拓下半连续，则当 $delta > 0$ 满足 Slater 条件时
$ op("sup")_(p in cal(B)_phi(q,delta)) lr(chevron.l p, u chevron.r) = op("inf")_(lambda >= 0, xi in bb(R)) lr(\{ xi + delta lambda + sum_j q_j phi_lambda(u_j-xi) \}), $
其中 $phi_lambda(t) = op("sup")_(w >= 0)(t w - lambda phi(w))$。平方 Hellinger 散度给出旋转二阶锥规划，总变差给出线性规划；单纯形上平方 Hellinger 半径的锐界为 $2(1-1/sqrt(abs(I)))$。
]
#proof[
MMD 球凸性由核均值嵌入的线性性与三角不等式得到；集中界来自有界差分的指数矩估计，再对尾概率求和。对偶由芬切尔和杨不等式给出弱对偶，Slater 条件保证强对偶；两种特例分别代入平方 Hellinger 与总变差的共轭，化为旋转二阶锥与线性约束。
]

给定样本损失，经验条件风险价值为最大 $m$ 个损失的平均值；取第 $m+d$ 大损失为阈值，样本外短缺概率记为 $S_D$。

#theorem[经验短缺风险的精确 Beta 律][
在无并列与推送测度无原子的正则条件下，设经验条件风险价值的唯一样本最优解满足支撑假设，且 $1 <= m+d <= N$。则 $S_D$ 服从参数为 $m+d$ 与 $N+1-m-d$ 的 Beta 分布。等价地，对 $epsilon in [0,1]$，
$ P^N lr(\{ S_D <= epsilon \}) = sum_(k=m+d)^N binom(N,k) epsilon^k (1-epsilon)^(N-k). $
无原子性或无并列条件不能去掉：退化点质量或常值损失会使结论失效。
]
#proof[
将样本按损失排序，把 $d$ 维支撑约束与顶部 $m$ 个次序统计量合并；删除一个决定支撑的样本后，短缺事件是否翻转只取决于该样本落在相应分位点之上还是之下。交换坐标计数得到恰好有 $m+d$ 个坐标越过阈值的组合数，除以 $N$ 次独立抽取即得二项上尾，而该上尾由 Beta 分布的累积分布表示。
]

最后，对两阶段随机规划，在最大化约定下先决策后观察的值不超过逐情形最优值的期望，最小化约定下方向相反；对凹或凸收益，Jensen 不等式给出固定决策处的界，取负运算给出值函数之间的对偶。有限场景加权形式与测度积分形式具有相同的单调性、可达性和对偶结构。

== 随机规划中的划分精化、情景分解与两阶段界

设 $Xi$ 为实向量空间中的有限支撑，$p:Xi -> bb(R)$ 非负且 $sum_(xi in Xi) p(xi)=1$。对有限胞腔 $Delta subset.eq Xi$，记 $p(Delta)=sum_(xi in Delta) p(xi)$，并在 $p(Delta)>0$ 时定义条件均值
$ bar xi_Delta = p(Delta)^(-1) sum_(xi in Delta) p(xi) xi, $
否则令其为零。

#definition[有限划分界][
设 $Phi$ 是 $Xi$ 的有限划分。函数 $Q$ 在该划分上的聚集界定义为
$ B_p(Q,Phi)=sum_(Delta in Phi)p(Delta)Q(bar xi_Delta). $
]

当划分按时间顺序分块，或由二叉、多叉分裂逐级生成时，都可以把胞腔组织成分块树。若 $Delta_0$ 是一个节点且 $p(Delta_0)>0$，沿树边使用条件转移概率 $frac(p(Delta_1),p(Delta_0))$，则叶值 $v$ 满足
$ p(Delta_0)V(Delta_0)=sum_(Delta in "leaves"(Delta_0))p(Delta)v(Delta). $
因此二叉树分裂恰增加一个胞腔，而递归求值等价于对叶胞腔加权求和。

#theorem[划分 Jensen 界与精化单调性][
设 $S$ 为凸集且 $Xi subset.eq S$，$Q$ 在 $S$ 上凸。对任意有限划分 $Phi$，
$ B_p(Q,Phi) <= bb(E)_p(Q)=sum_(xi in Xi)p(xi)Q(xi). $
若 $Phi_1$ 精化 $Phi_2$，则
$ B_p(Q,Phi_2) <= B_p(Q,Phi_1). $
当 $Q$ 在 $S$ 上凹时，两式反向；单点划分使聚集界精确等于 $bb(E)_p(Q)$，单胞划分则将其化为 $Q(bb(E)_p(xi))$。
]

#proof[
关键是把期望分解为先取胞腔条件期望、再按胞腔求和。在正概率胞腔上，凸性给出
$ Q(bar xi_Delta) <= p(Delta)^(-1)sum_(xi in Delta)p(xi)Q(xi), $
乘以 $p(Delta)$ 并求和即得第一式，零概率胞腔无贡献。精化时在每个粗胞腔内对子胞腔重复这一条件 Jensen 论证，再由全期望公式合并即得单调性；凹性只需将不等号反向。
]

考虑有限情景空间 $Omega$ 与概率权重 $(w_omega)_(omega in Omega)$。给定情景 $omega$ 时两阶段总成本记为 $F_omega(x)$，均值参数记为 $bar xi=sum_omega w_omega xi_omega$。

#definition[两阶段随机规划的基本值][
取均值参数问题的一个最优解 $hat x$，定义
$ "EVP"=op("inf")_(x in S)F_(bar xi)(x), quad "WS"=sum_omega w_omega op("inf")_(x in S)F_omega(x), $
$ "RP"=op("inf")_(x in S)sum_omega w_omega F_omega(x), quad "EEV"=sum_omega w_omega F_omega(hat x). $
完全信息期望值与随机解价值分别为 $"EVPI"="RP"-"WS"$、$"VSS"="EEV"-"RP"$，相对随机解价值以 $"EEV"$ 归一化。
]

#theorem[两阶段界链与固定补偿][
在相关下界存在的前提下，若均值值函数 $u -> op("inf")_(x in S)F_u(x)$ 在包含所有 $xi_omega$ 的凸集上为凸，则
$ "EVP" <= "WS" <= "RP" <= "EEV", $
故 $"EVPI">=0$、$"VSS">=0$。若 $F_u(x)$ 关于 $(u,x)$ 联合凸且各 $u$-纤维有下界，也得到 $"EVP"<="WS"$；而形如 $F_u(x)=f(x)+L(u)$ 的加性可分线性模型使四项全部相等。固定补偿线性规划是其典型情形：第二阶段值 $Q(x,r)$ 由 $op("inf") lr(\{ sum_j a_j v_j | W v >= r-T x, v>=0 \})$ 给出，在相对完全补偿、原问题可行且对偶可行时关于 $(x,r)$ 联合凸，关于 $r$ 单调，并满足 Jensen 不等式 $Q(x,bar r)<=sum_i p_i Q(x,r_i)$。
]

在补偿问题的记号下，设 $(G_g)_(g in Gamma)$ 是 $Omega$ 的划分，记组权 $p(G)=sum_(omega in G)w_omega$，以及正组权时的条件目标
$ q_G(x)=p(G)^(-1)sum_(omega in G)w_omega q_omega(x). $
令 $L_G=sum_g p(G_g)op("inf")_(x in S)q_(G_g)(x)$，并对任意可行候选族 $(x_g)$ 令 $U(x_g)=op("inf")_g sum_omega w_omega q_omega(x_g)$。

#theorem[情景分组夹逼与粗化单调性][
对任意情景划分 $G$ 及任意可行候选族，
$ "WS" <= L_G <= "RP" <= U(x_g). $
若 $G_1$ 精化 $G_2$，则 $L_(G_1)<=L_(G_2)$；单点划分下 $L_G="WS"$，单组划分下 $L_G="RP"$。若某候选是全局补偿问题的最优解，则上界精确；若 $L_G=U(x_g)$，则二者都等于补偿问题最优值，且达到上界的候选均为全局最优。
]

设 $mu$ 为随机参数分布，$f(y,z)$ 为损失，独立边缘乘积分布对应替代最优解 $z_"ind"$，原分布对应随机最优解 $z^*$。定义
$ "PoC"(mu,f,z_"ind",z^*)=frac(sum_y mu(y)f(y,z_"ind"),sum_y mu(y)f(y,z^*)). $
当 $z^*$ 随机最优、分母为正且 $z_"ind"$ 可行时，$"PoC">=1$。对布尔变量，多线性延拓恰等于独立乘积 Bernoulli 期望，并可构造相关分布使替代解严格劣于随机最优；两阶段集合覆盖在 $d=k^2$ 个元素分成 $k$ 个大小为 $k$ 的块时给出量级 $sqrt d\, op("log") op("log") d \/ op("log") d$ 的相关性价格下界，枢纽容量流与次模代价模型亦给出相应下界。

当各阶段实现相互独立时，情景节点是一条有限序列，节点概率为各阶段权重之积。区块可分离补偿模型把决策分为聚合状态、详细补偿与聚合策略；倒向动态规划在终端取零，按 Bellman 递推求值，根处与第一阶段成本共同给出多阶段最优值。该值等于两阶段广泛式重写的最优值；把策略限制为不随节点变化则得到上界。乘积网格上的支撑划分树给出同样的精化结构：叶概率沿路径相乘且总和为一，叶条件期望位于相应超立方体，凸函数的树聚集界随叶分裂收紧；在未固定坐标上分裂叶保持路径条件均值，并保持节点上图可行性。

== 次模优化中的相关间隙、次模比与贪心逼近

设 $E$ 为有限集，$f$ 为 $E$ 的有限子集上的实值函数，记 $Delta_f(i | S)=f(S union \{i\})-f(S)$ 与 $Delta_f(S | L)=f(L union S)-f(L)$。

#definition[集合分布与相关间隙][
对 $x in [0,1]^E$，记 $cal(D)(x)$ 为单点边际等于 $x$ 的随机子集分布全体，$cal(D)_("pw")(x)$ 为其中满足 $sum_(S: i,j in S) theta(S)=x_i x_j$（$i != j$）的两两独立分布全体。令 $theta_x$ 为独立乘积分布 $theta_x(S)=product_(i in S) x_i product_(i in E without S)(1-x_i)$，并定义
$ F_f(x) = sum_(S subset.eq E) theta_x(S) f(S), quad f^+(x) = op("sup")_(theta in cal(D)(x)) sum_(S subset.eq E) theta(S) f(S), quad f^("pw")(x) = op("sup")_(theta in cal(D)_("pw")(x)) sum_(S subset.eq E) theta(S) f(S). $
比值 $f^+(x) / F_f(x)$ 与 $f^+(x) / f^("pw")(x)$ 分别称为独立相关间隙和两两独立相关间隙。非负加权覆盖函数 $S mapsto sum_(u in union.big_(i in S) C_i) w(u)$ 是多拟阵函数的重要实例。
]

#definition[次模比、曲率与弱次模常数][
对 $L subset.eq U$、$S inter L = emptyset$、$abs(S) <= k$ 且 $Delta_f(S | L) != 0$，定义
$ gamma_(U,k)(f) = op("min")_(L,S) frac(sum_(i in S) Delta_f(i | L), Delta_f(S | L)), $
空族时取 $1$；交换分子分母得到超模比 $eta_(U,k)(f)$。总曲率与 $k$ 限制曲率为
$ kappa_f = 1 - op("min")_(e in E, f(\{e\}) > 0) frac(Delta_f(e | E without \{e\}), f(\{e\})), quad kappa_k(f) = 1 - op("min")_(abs(A) < k, e in.not A, f(\{e\}) > 0) frac(Delta_f(e | A), f(\{e\})), $
无活动项时后者取 $0$。又令
$ c_U = op("sup")_(X subset.eq Y subset.eq U, i in.not Y, Delta_f(i | X) > 0) frac(Delta_f(i | Y), Delta_f(i | X)) $
为弱次模常数，其倒数给出与 $gamma$ 同型的压缩参数。
]

#theorem[相关间隙与均匀拟阵界][
设 $f$ 非负、单调且次模，$x in [0,1]^E$。当 $abs(E) <= 3$ 时，
$ f^+(x) <= 4/3 f^("pw")(x); $
一维界为 $1$，二维常数 $4/3$ 是尖锐的。对秩 $d<r$ 的均匀拟阵，置
$ c_(d,r) = 1 - binom(r, d) (d/r)^d (1-d/r)^(r+1-d), quad gamma_d = 1 - e^(-d) d^d / d!. $
则 $0 < gamma_d <= c_(d,r)$，$c_(d,r)$ 随 $r$ 增大不增且趋于 $gamma_d$；并有
$ gamma_d^(-1) = 1 + (2 pi d)^(-1/2) + O(d^(-1)). $
该拟阵秩函数的多线性延拓对任意边际向量 $q$ 满足
$ F_(d,r)(q) >= c_(d,r) op("min")(d, sum_i q_i). $
]
#proof[
将二元、三元两两独立分布写成有限维线性规划，二维由二变量不等式 $op("min")(1,u+v) <= 4/3 (u+v-u v)$ 得到，三维在八个单调次模生成元上分片验证。均匀拟阵部分先以边际平均化操作降低延拓值，再化为中心概率的截断二项期望，最后代入 $p=d/r$ 并用 Stirling 公式。
]

#theorem[受控贪心逼近][
设 $f$ 单调且 $f(emptyset)=0$。对所有 $U$ 与 $k >= 1$，条件 $1 <= gamma_(U,k)(f)$ 等价于 $f$ 次模。若参数 $gamma in [0,1]$ 满足 $gamma Delta_f(S | L) <= sum_(i in S) Delta_f(i | L)$，则 $p$ 步候选池贪心所得 $S_G$ 对任意 $abs(T) <= p$ 有
$ f(S_G) >= (1 - (1 - gamma/p)^p) f(T) >= (1 - op("exp")(-gamma)) f(T). $
曲率为 $kappa in (0,1]$ 时，相应因子可加强为 $(1 - (1-kappa/p)^p)/kappa$ 与 $(1 - op("exp")(-kappa))/kappa$，$kappa=0$ 时取 $1$；弱次模常数 $c$ 则取 $gamma=1/c$。分批贪心、受限族贪心、加性弱次模与两阶段抗删除估计均有同型保证；次模特例给出基数约束的 $1-e^(-1)$、划分拟阵的 $1/2$、加权集覆盖的对数界，以及背包的 $1-e^(-1)$ 与 $(1-e^(-1))/2$ 下界。
]
#proof[
把最优集尚未选元素的边际和与每一步贪心增益比较，并对剩余最优值归纳，得到精确余量递推；曲率情形再用 $Delta_f(i | S) >= (1-kappa) Delta_f(i | emptyset)$ 控制每一步的损失。
]

#proposition[对偶、舍入与连续松弛][
对所有 $f$ 与 $x in [0,1]^E$，强线性规划对偶给出
$ f^+(x) = op("min")_(lambda_0,lambda_1) lr( lambda_0 + sum_i lambda_1(i) x_i ), $
其中下确界取遍满足 $f(S) <= lambda_0 + sum_(i in S) lambda_1(i)$ 的仿射模上包络；类似地，
$ f^("pw")(x) = op("min")_(lambda_0,lambda_1,lambda_2) lr( lambda_0 + sum_i lambda_1(i) x_i + sum_(i<j) lambda_2(i,j) x_i x_j ), $
其中包络在全部 $S subset.eq E$ 上逐点控制 $f$。任意拟阵基多面体中的点经确定性逐对舍入得到一个基且不降低多重线性延拓；独立集多面体先作坐标提升再舍入，基数限制下分别得到至多 $r$ 与恰为 $r$ 的舍入集。从 $0$ 出发、总速度不超过 $1$ 的分段可微连续贪心轨迹 $y$ 满足 $F_f(y(1)) >= (1-e^(-1)) f(T)$，其中 $T$ 为任意可行目标集。
]
#proof[
对偶式由模函数与二次函数的期望恒等式及有限线性规划强对偶直接得到。逐对舍入每一步保持多面体并增大紧致子空间维数，故有限步终止。连续贪心则由分段积分和次模性得到轨迹的单调增长估计。
]

#example[二维尖锐例][
取 $E=\{0,1\}$，$f(S)=cases(1 & S != emptyset, 0 & S = emptyset)$，并取 $x=(1/2,1/2)$。此时 $F_f(x)=3/4$，$f^("pw")(x)=3/4$，而 $f^+(x)=1$，所以两个相关间隙都等于 $4/3$，说明二维常数不能降低。另一方面，二次基数函数 $S mapsto abs(S)^2$ 在二元集上满足 $gamma_(emptyset,2)(f)=1/2$，显示单调而非次模情形确实会出现严格小于 $1$ 的次模比。
]

== 逐次凸近似的二次代理、对偶与收敛

#definition[二次型与递归代理][
设 $E$ 为实内积空间，$epsilon in RR$，$p in E$，$q in RR$。记
$ Q_(epsilon,p,q)(y) = epsilon norm(y)^2 + lr(chevron.l p, y chevron.r) + q . $
给定权 $tau_r$、初始参数 $(p_0,q_0)$、迭代点 $x_r$、值估计 $v_r$ 与梯度 $g_r$，令
$ p_(r+1)=(1-tau_r)p_r+tau_r(g_r-2 epsilon x_r), $
$ q_(r+1)=(1-tau_r)q_r+tau_r lr( v_r-lr(chevron.l g_r, x_r chevron.r)+epsilon norm(x_r)^2 ), $
并定义 $f_r(y)=Q_(epsilon,p_r,q_r)(y)$。等价地，$f_0=Q_(epsilon,p_0,q_0)$，且
$ f_(r+1)(y)=(1-tau_r)f_r(y)+tau_r lr( v_r+lr(chevron.l g_r, y-x_r chevron.r)+epsilon norm(y-x_r)^2 ) . $
当 $0<tau_r<=1$ 时，这一凸组合保持对目标函数的下界；若局部模型在一点严格下界，则递归代理在该点也严格下界。
]

递归代理在严格凹情形具有闭式极大化公式。以下闭球均写为
$B(c,R)=lr(\{ y in E | norm(y-c)<=R \})$。

#theorem[闭球极大化与最优性间隙][
设 $epsilon<0$，$R>=0$，并令无约束中心 $c_0=-frac(p,2 epsilon)$。定义
$ z^* = cases( c_0 & "若" norm(c_0-c)<=R, c+frac(R,norm(c_0-c))(c_0-c) & "否则" ) . $
则 $z^*$ 是 $Q_(epsilon,p,q)$ 在 $B(c,R)$ 上的唯一极大点，且对任意 $y in B(c,R)$，
$ Q_(epsilon,p,q)(y) <= Q_(epsilon,p,q)(z^*) + epsilon norm(y-z^*)^2 . $
同样结论对每个 $f_r$ 成立。若约束为非空闭二次超水平集 $lr(\{ y in E | eta <= Q_(epsilon_1,p_1,q_1)(y) \})$ 且 $epsilon<0$、$epsilon_1<0$，则极大点也存在且唯一。
]

#proof[
配方给出
$ Q_(epsilon,p,q)(y)=Q_(epsilon,p,q)(z^*)+lr(chevron.l 2 epsilon z^*+p, y-z^* chevron.r)+epsilon norm(y-z^*)^2 . $
当 $c_0$ 落在球内时第一项为零；否则 $z^*$ 是球面上的径向投影，沿任意可行方向的内积不超过零。结合 $epsilon<0$ 即得不等式与唯一性。严格凹二次型的闭超水平集为空集或闭球，故归结为前一句。
]

#theorem[随机代理跟踪][
设 $0<tau<=1$。对任意 $u,delta$，
$ norm((1-tau)u+delta)^2 <= (1-tau)norm(u)^2 + frac(norm(delta)^2,tau) . $
在概率空间上，若适应的扰动误差满足
$ e_(r+1)=(1-tau_r)e_r+tau_r xi_r+delta_r $
且条件二阶矩受控，则 $e_r -> 0$ 几乎必然。由此，对 $epsilon<0$、在凸集上梯度 Lipschitz 的目标函数，若迭代点可预测且代理梯度与值的条件二阶矩有界，则递归二次代理序列几乎必然跟踪目标函数的一阶信息。
]

#proof[
第一式由凸组合展开并加上非负项 $tau(1-tau)norm(u-tau^(-1)delta)^2$ 得到。对条件期望求和后，第二式控制扰动平方和，罗宾斯–西格蒙德引理给出 $e_r -> 0$ 几乎必然。代入二次代理的递推即得跟踪结论。
]

在凸集上，可微凹函数的极大点恰由一阶变分不等式刻画；这一事实在下述对偶与路径收敛中反复使用。

#theorem[乘子存在与强凹稳定性][
设 $S$ 为凸集，$f_0,f_1$ 在 $S$ 上凹。若 $hat x in S$ 在
$S inter lr(\{ y in E | f_1(y)>=0 \})$ 上最大化 $f_0$，且斯莱特条件
$exists x_s in S, thin f_1(x_s)>0$ 成立，则存在 $lambda>=0$ 使 $lambda f_1(hat x)=0$，且对一切 $y in S$，
$ f_0(y)+lambda f_1(y) <= f_0(hat x) . $
若 $f_0,f_1$ 在 $hat x$ 可微，这等价于
$ lr(chevron.l nabla f_0(hat x)+lambda nabla f_1(hat x), y-hat x chevron.r) <= 0 . $
此外，若 $f$ 在 $S$ 上 $m$-强凹，$hat x$ 最大化 $f$，$y$ 最大化 $g$，且 $abs(f(z)-g(z))<=Delta$ 于 $S$，则
$ norm(y-hat x)^2 <= frac(8 Delta,m) . $
受斯莱特约束的同类问题也满足由同一余量控制的扰动界。
]

#proof[
乘子存在性由二维哈恩–巴拿赫分离得到：将 $(f_1(y),f_0(y))$ 的像与通过 $(0,f_0(hat x))$ 的支撑线分离，斜率的相反数即 $lambda$；约束不活跃时取 $lambda=0$。扰动界由强凹极大点的二次增长估计对 $f$ 与 $g$ 各用一次，再与 $abs(f-g)<=Delta$ 合并，消去线性项即可。
]

称 $x^*$ 为约束 $S$ 与 $f_1>=0$ 的 KKT 驻点，若 $x^* in S$、$f_1(x^*)>=0$，存在 $lambda>=0$ 使 $lambda f_1(x^*)=0$，且对一切 $y in S$ 有
$ lr(chevron.l nabla f_0(x^*)+lambda nabla f_1(x^*), y-x^* chevron.r) <= 0 . $

#theorem[内逼近与路径 CSSCA 的 KKT 收敛][
若内逼近子问题与原问题在试探点具有相同目标值与约束值，且子问题约束梯度为原约束梯度的正常数倍，则子问题的 KKT 点经乘子缩放后是原问题的 KKT 点；比例全为一时即单位转移。进一步，若目标连续、$x_n$ 有子列收敛到 $x^*$、$f(x_n)$ 单调不增，且每个 $x_(n+1)$ 极小化在 $x_n$ 处与 $f$ 相切的内逼近模型，则 $x^*$ 为极限最优；当目标凸且约束光滑时，$x^*$ 满足 KKT 条件。对于有界凸集 $C$ 中的路径轨迹，若
$ x_(r+1)=(1-gamma_r)x_r+gamma_r hat(x)_r , $
每个 $hat(x)_r$ 是近似二次子问题的 KKT 点，且代理梯度与值跟踪 $(f_0,f_1)$，则相应评价函数下降，每个聚点为 KKT 驻点；当 $gamma_r -> 0$ 且聚点唯一时，整列收敛到该驻点。
]

#proof[
转移结论直接比较 KKT 条件并按比例缩放乘子。极限最优性来自内逼近模型在 $x_n$ 处与目标相切且始终不低于目标，单调下降的量在极限处迫使一阶最优性。路径情形将阈值上穿引理用于评价函数，先得子列 KKT 驻点，再由紧性与聚点唯一性推出整列收敛。
]

== 平方和、矩问题与 Lasserre 层级

设 $sigma$ 为有限变量集，$cal(P)_sigma = bb(R)[x_i : i in sigma]$。对 $d in bb(N)$，令 $Sigma_(sigma,d)$ 为所有有限和 $sum_j p_j^2$ 组成的锥，其中 $p_j$ 的总次数不超过 $d$。若变量分为两个块 $sigma plus.o tau$，称 $F$ 是 $(d_1,d_2)$-双齐次的，如果它对两块变量分别齐次；由 $(a,b)$-双齐次多项式的平方生成的锥记为 $Sigma_(sigma,tau,a,b)$。给定次数不超过 $d$ 的单项式向量 $v_d(x)$ 与实对称矩阵 $Q$，其 Gram 多项式为 $G_Q(x)=v_d(x)^top Q v_d(x)$。

#definition[次数受限平方和锥][上述锥 $Sigma_(sigma,d)$ 称为半次数至多 $d$ 的平方和锥。若 $F=sum_k g_k^2$ 是 $(d_1,d_2)$-双齐次平方和且 $F!=0$，则次数精确性表明 $d_1,d_2$ 必为偶数，且每个 $g_k$ 都是 $(d_1/2,d_2/2)$-双齐次的。多变量时，$Sigma_(sigma,d)$ 恰为正半定 Gram 矩阵的像。]

单变量情形有精确的次数刻画。对区间或半直线 $I$，以 $Sigma_(I,d)$ 记相应的加权平方和锥：区间情形由 $s_0+(x-a)(b-x)s_1$ 及其奇数次变体生成，半直线情形由 $s_1+(x-a)s_2$ 生成，其中各 $s_i$ 都是次数受限平方和。

#theorem[区间与半直线的 Markov–Lukács 刻画][设 $a<b$。多项式 $p$ 属于 $Sigma_([a,b],d)$ 当且仅当 $deg p <= d$ 且 $p(x) >= 0$ 对所有 $x in [a,b]$ 成立。特别地，当 $d=2m$ 时，这等价于
$ p = s_0 + (x-a)(b-x)s_1, $
其中 $s_0 in Sigma_m$，$s_1 in Sigma_(m-1)$；奇数次由相应的线性加权形式给出。类似地，$p in Sigma_([a,infinity),d)$ 当且仅当 $deg p <= d$ 且 $p$ 在 $[a,infinity)$ 上非负，并等价于 $p=s_1+(x-a)s_2$ 的次数受限表示。表示中的平方和还可细化为至多两个或四个平方。]

相应的半定规划判据来自 Hankel 矩阵：Gram 多项式 $G_Y$ 的第 $m$ 个系数等于 $op("tr")(Y H_(n,m))$，其中 $H_(n,m)$ 是单项式次数和为 $m$ 的选择矩阵。于是次数受限平方和等价于某个正半定 Gram 矩阵，半直线锥则由 Gram 矩阵与局部化矩阵的半正定性共同刻画。

对线性泛函 $L:cal(P)_sigma -> bb(R)$，定义截断矩矩阵与局部化矩阵
$ M_d(L)_(alpha,beta)=L(x^(alpha+beta)), quad M_d(g,L)_(alpha,beta)=L(g x^(alpha+beta)). $

#theorem[Gram–矩对偶][矩阵 $M_d(L)$ 半正定当且仅当 $L$ 在 $Sigma_(sigma,d)$ 上非负；$M_d(g,L)$ 半正定当且仅当 $L(g p^2) >= 0$ 对所有总次数不超过 $d$ 的 $p$ 成立。并且
$ L(G_Q)=op("tr")(Q M_d(L)). $
由此，半正定 Gram 矩阵给出平方和锥的线性矩阵不等式描述。该锥在有限变量系数空间中是闭的；因而有界次数平方和序列的极限仍为平方和，且经高阶坐标幂扰动后，坐标盒上非负或全局非负的多项式均可成为平方和。]

对多项式优化问题，约束集写为 $K=lr(\{ x : g_j(x)>=0 \})$，其二次模由平方和与 $g_j$ 乘平方和生成。若该二次模含有 $R-sum_i x_i^2$ 对某个 $R$，则称其为 Archimedean 的。

#theorem[Lasserre 收敛与平坦截断][若二次模 Archimedean，则 $K$ 紧，Lasserre 矩松弛与平方和下界随阶数单调收紧并收敛到 $min_K f$；严格可行时强对偶成立。另一方面，设 $L(1)=1$，$M_d(L)$ 半正定，所有约束局部化矩阵半正定，且存在 $1<=k<=d$ 使
$ op("rank") M_d(L)=op("rank") M_(d-k)(L). $
则 $L$ 在次数不超过 $2d$ 的多项式上与至多 $r=op("rank")M_d(L)$ 个点的正权原子测度一致。若最优矩解秩为一，便给出唯一全局极小点；在有限实簇上，这一机制在有限阶达到精确并判定不可行性。]

结构化的稀疏理论在此基础上展开：若非零模式包含于有限弦图的复半正定矩阵，可分解为支撑在各团上的半正定矩阵之和，四圈例子说明弦性不可去掉。有限阿贝尔群上频率图被弦图覆盖时，非负函数具有稀疏 Fourier 平方和表示。多项式矩阵不等式也有局部化矩阵对偶；在 Archimedean 矩阵二次模中，严格正定的多项式矩阵属于该模，矩阵矩松弛相应收敛。相关稀疏层级则沿团树分解并收敛到同一最优值。Boolean 超立方体上，模 $x_i^2-x_i$ 的多线性约化给出有限阶精确性。

#theorem[双线性平方与双二次秩][变量分块 $S plus.o T$ 上的双二次形式若可写为双线性形式平方之和，称其为双线性平方和；最小项数称为其秩。对 $m=|S|$、$n=|T|$，最大秩 $"BSR"(m,n)$ 满足
$ "BSR"(m,n) <= m n, quad "BSR"(m,n)="BSR"(n,m), quad "BSR"(m,0)=0, $
它随两块维数单调，且 $"BSR"(2,2)>=3$，由 $(x_0y_0)^2+(x_0y_1)^2+(x_1y_0)^2$ 见证。]

最后，形式 Hessian $h_p(x,y)=sum_(i,j) partial_i partial_j p(x) y_i y_j$ 把凸性与平方和联系起来。$p$ 全局凸当且仅当 $h_p(x,y)>=0$ 对所有 $x,y$ 成立；$p$ 是平方和凸的当且仅当 $h_p$ 是平方和。单变量全局凸多项式与二元齐次凸形式均为平方和凸；三元齐次凸形式若在非零向量消失则平方和凸，且次数不为 $1$ 时必为平方和。非负正象限上的类似结论给出 copositive 平方和凸变体。典型锐性例子如 $1-x^2$ 在 $[-1,1]$ 上非负而非平方和，以及 Motzkin 六次多项式全局非负而非平方和；它们经相应坐标幂扰动后成为平方和。参数 min-max 问题则用联合二次模上的次数受限平方和证书刻画，并在 Archimedean 条件下收敛。

== 信赖域方法与支持向量机

#definition[序列聚点与收敛阶][
设 $X$ 为拓扑空间。称 $y in X$ 为序列 $x : bb(N) -> X$ 的聚点，若存在严格递增指标列 $k_j$ 使 $x_(k_j) -> y$；聚点全体记为 $"Cl"(x)$。在伪度量空间 $(X,d)$ 中，若存在 $0<r<1$ 使最终有
$ d(x_(l+1), x^*) <= r d(x_l, x^*) , $
则称 $x$ $Q$-线性收敛于 $x^*$；若上式中的 $r$ 可换为 $epsilon_l -> 0$，则称 $x$ $Q$-超线性收敛。
]

#theorem[Ostrowski 连通性定理][
设 $(X,d)$ 为度量空间，$x$ 最终位于紧集且 $d(x_(k+1), x_k) -> 0$。则 $"Cl"(x)$ 紧且连通；在固有度量空间中，有界性可代替最终紧性。若 $x^*$ 是 $"Cl"(x)$ 的孤立点，则 $"Cl"(x) = lr(\{x^*\})$ 且 $x_k -> x^*$。此外，$Q$-超线性蕴含对每个 $r in (0,1)$ 的 $Q$-线性，二次收敛与收敛性一起也蕴含 $Q$-超线性。
]

#definition[信赖域二次模型与一阶条件][
设 $E$ 为实内积空间，$H$ 为对称有界线性算子，$g in E$，$Delta > 0$，$I$ 为恒等算子。局部二次模型与信赖域为
$ m(d) = f + lr(chevron.l g, d chevron.r) + (1/2) * lr(chevron.l d, H d chevron.r), quad norm(d) <= Delta . $
若存在 $lambda >= 0$ 使
$ (H + lambda I)d = -g, quad lambda (Delta - norm(d)) = 0, quad forall v, 0 <= lr(chevron.l v, (H + lambda I)v chevron.r), $
则称 $d$（连同 $lambda$）满足 Moré--Sorensen 条件。
]

#theorem[Moré--Sorensen 最优性定理][
当 $H$ 对称时，$d$ 是 $m$ 在信赖域上的全局极小点，当且仅当存在 $lambda$ 满足上述条件。若 $H$ 正定，则极小点与乘子均唯一：内点情形 $lambda = 0$，边界情形由谱方程
$ sum_i (b_i^2) / (beta_i + lambda)^2 = Delta^2 $
确定，其中 $beta_i$ 为 $H$ 的特征值，$b_i$ 为 $g$ 在相应特征基下的坐标。对半正定或不定 $H$，保留移位矩阵的非负性即可得到同样的刻画。
]

进一步，令 $A$ 正定，$sigma > 0$，$p > 2$，考虑
$ J(x) = c^T x + (1/2) * x^T H x + (sigma / p) * norm(x)_A^p, quad norm(x)_A^2 = x^T A x . $
Hsia--Sheu--Yuan 判据把全局极小性化为一阶方程 $(H + sigma norm(x)_A^(p-2) A)x = -c$ 与移位矩阵的非负性，并给出相应的谱方程；所有极小点具有相同 $A$-范数，严格正定时唯一。Cauchy 点沿负梯度射线精确极小模型，Steihaug--Toint 截断共轭梯度则在凸闭信赖域上保持可行并单调降低模型。

约束最优性可由 Hilbert 投影表述。设 $Omega$ 为实 Hilbert 空间中的非空闭凸集，$x in Omega$，法锥与投影负梯度为
$ N_Omega(x) = lr(\{ v | forall y in Omega, lr(chevron.l v, y - x chevron.r) <= 0 \}), quad G_Omega(g,x) = P_(T_Omega(x))(-g), $
其中 $T_Omega(x)$ 为布利冈切锥。

#theorem[约束临界性与多面体面识别][
下列条件等价：存在 $alpha > 0$ 使投影映射满足 $P_Omega(x - alpha g) = x$；对一切 $y in Omega$ 有 $lr(chevron.l g, y - x chevron.r) >= 0$；$-g in N_Omega(x)$；$G_Omega(g,x) = 0$。若 $-g$ 属于 $N_Omega(x)$ 的相对内部，则 $x$ 为非退化临界点。在有限维中，对有限半空间表示的多面体，取等号的约束确定 $x$ 的积极面，其法锥是积极约束法向的非负锥；在非退化临界点附近，可行点与梯度的投影残差趋于零时，积极约束集和积极面的相对内部均被识别。沿投影射线，离开该面的正有界步长与留在该面上的步长分别给出面识别与面保持。
]

将聚点定理与上述临界性结合，可得信赖域类方法的全局收敛性：当目标为 $C^2$、Hessian 有界且模型梯度渐近精确时，充分下降迭代有聚点，且沿子列梯度趋于零，因而聚点为稳定点；惩罚逐次线性规划的聚点满足 $ell_1$ 惩罚的箱约束稳定性。二值信赖域把子问题化为按翻转增益排序的背包，并在半径小于 $1$ 时有限步终止。

支持向量机使用合页损失 $h(m) = max(0, 1-m)$，它是满足 $xi >= 0$ 且 $1-xi <= m$ 的最小松弛。对实内积特征空间中的样本 $(x_i,y_i)$，软间隔目标为
$ J_C(w,b) = (1/2) * norm(w)^2 + C sum_i max(0, 1 - y_i(lr(chevron.l w, x_i chevron.r) + b)) . $

#theorem[支持向量机的最优性][
若 $C >= 0$，则 $J_C$ 在 $H times bb(R)$ 上联合凸；$(w,b)$ 为无约束全局极小点，当且仅当与最小间隔松弛一起给出松弛原问题的全局极小。二次项的严格凸性保证所有最优解具有相同法向量 $w^*$。硬间隔条件 $y_i(lr(chevron.l w, x_i chevron.r) + b) >= 1$ 给出正确分类，且对不同标签样本有 $1/norm(w) <= (1/2) * norm(x_i - x_j)$。一对余多类目标按类分解，其最优法向量族同样唯一。
]

== 变分分析与非光滑优化

本节围绕集值映射的局部正则性、Clarke 非光滑微积分、共轭对偶与 Asplund 空间上的变分原理展开。以下恒设 $X,Y$ 为实 Banach 空间，$E,F$ 为实赋范空间。

#definition[度量正则与 Aubin 性质][称单值映射 $h:X->Y$ 在 $bar x$ 处度量正则，若存在 $kappa>0$ 及 $bar x$ 与 $h(bar x)$ 的邻域 $U,V$，使任意 $x in U$、$y in V$ 都存在 $z in X$ 满足 $h(z)=y$ 且
$ norm(z-x) <= kappa norm(y-h(x)). $
对集值映射 $F:X->cal(P)(Y)$，Aubin 性质是在 $(x_0,y_0) in "gph" F$ 附近以
$ op("dist")(y,F(x')) <= kappa norm(x-x') $
表达的局部伪 Lipschitz 条件。图局部闭、局部有界与序列紧性相互配合，可刻画上半连续性；Berge 最大值定理进一步说明，当约束对应连续且非空紧值、目标函数连续时，参数值函数连续，最大值对应保持上半连续与紧值。]

#theorem[Lyusternik–Graves 定理][设 $h:X->Y$ 在 $bar x$ 处具有严格 Fréchet 导数 $A:X->Y$。若 $A$ 满射，则 $h$ 在 $bar x$ 处度量正则。伴随 $A^*:Y^*->X^*$ 有下界，即存在 $c>0$ 使
$ c norm(y^*) <= norm(A^* y^*), quad y^* in Y^*; $
并且 $A^*$ 的值域在 $X^*$ 中范数闭且弱$*$闭。]

#proof[由开映射定理，$A$ 将单位球映为包含某个双球的集合；取极得到 $A^*$ 的下界。对核方向 $A v=0$，先用 $A$ 解出目标差的线性部分，再以严格可微性的余项作迭代修正。每一步的修正量由下界控制，误差按几何级数缩小，因而得到具有线性率的切线选择与度量正则性。对偶结论则由核的零化子刻画和弱$*$闭性推出。]

对局部 Lipschitz 函数 $f:E->bb(R)$，定义 Clarke 方向导数 $D_C f(x;v)$ 为差商
$ frac(f(y+t v)-f(y), t) $
当 $y->x$、$t->0^+$ 时的上极限，并令
$ partial_C f(x) = lr(\{ xi in E^* | forall v in E, thin xi(v) <= D_C f(x;v) \}). $
局部 Lipschitz 性保证 $D_C f(x;dot.op)$ 有限、正齐次且次可加，故 $partial_C f(x)$ 是非空弱$*$紧凸集。Clarke 正则性等价于沿各方向的单侧差商收敛到该方向导数。对向量值映射，取可微点线性导数沿序列极限的闭凸包，得到 Clarke 广义 Jacobian；有限维中它非空且具有闭图上半连续。Clarke 逆函数定理指出，在等维有限维空间中，若广义 Jacobian 的每个元素都双射，则映射具有局部 Lipschitz 逆。

#theorem[Clarke 变分法则][设 $f:E->bb(R)$ 在线段 $[x,y]$ 上局部 Lipschitz。则存在 $z in (x,y)$ 与 $xi in partial_C f(z)$ 使
$ f(y)-f(x)=xi(y-x). $
若 $x$ 是 $f$ 在闭集 $S$ 上的局部极小点，则
$ 0 in partial_C f(x)+N_C(S,x); $
特别地，无约束时 $0 in partial_C f(x)$。有限和与逐点最大值的相应次微分包含规则同样成立。]

上述中值结论由一维情形沿线段积分并用 Hahn–Banach 分离得到；约束极小情形则对精确距离罚函数应用无约束规则。

在配对 $B:E times F->bb(R)$ 下，凹共轭定义为 $g_*(v)=op("inf")_(x in E)(B(x,v)-g(x))$。Fenchel–Moreau 定理给出闭凸函数的双共轭恒等式；当像集凸时，凹–指标对偶取强形式。在实 Hilbert 空间 $H$ 中，记 $e_lambda^2 psi$ 为二阶 Moreau 包络，Asplund 函数定义为
$ A_lambda psi(x) = op("sup")_(z in H) lr(( lambda^(-1) chevron.l z, x chevron.r - frac(norm(z)^2, 2 lambda) - psi(z) )). $

#theorem[Moreau–Asplund 分解与包络][设 $psi:H->overline(bb(R))$ 为真下半连续函数，$0<lambda$。则
$ e_lambda^2 psi(x)+A_lambda psi(x)=frac(norm(x)^2,2 lambda). $
若 $f:H->bb(R)$ 可微，则前向–后向包络满足
$ phi_lambda(x)=f(x)-frac(lambda,2)norm(op("grad") f(x))^2+e_lambda^2 psi(x-lambda op("grad") f(x)). $
当 $op("grad") f$ 为 $L$-Lipschitz 且 $L lambda<1$ 时，
$ op("inf")_x phi_lambda(x)=op("inf")_x (f(x)+psi(x)). $]

称实 Banach 空间 $X$ 为 Asplund 空间，若每个可分线性子空间都有可分强对偶；有限维空间、强对偶可分空间与 Hilbert 空间均属此类。Kadec–Asplund 重赋范和 Borwein–Preiss 光滑变分原理表明，Fréchet 次梯度可由光滑扰动逼近。以 Fréchet 次梯度的序列极限定义 Mordukhovich 次微分 $partial_M f$ 与法锥 $N$。

#theorem[Asplund 空间上的 Mordukhovich 最优性][设 $X$ 为实 Banach Asplund 空间，$Omega$ 在 $bar x$ 处局部闭，$f:X->bb(R)$ 在 $bar x$ 附近局部下半连续且 $f(bar x)$ 有限。在 $f$ 或 $Omega$ 的适当奇异资格条件下（局部 Lipschitz 情形自动满足），若 $bar x$ 是 $f$ 在 $Omega$ 上的局部极小点，则
$ 0 in partial_M f(bar x)+N(Omega,bar x). $]

#proof[先在极小点附近用 Borwein–Preiss 光滑变分原理构造扰动函数的光滑极小点，使 Fréchet 法锥向量逼近原问题的法向量；再由 Asplund 空间中 Fréchet 法锥的序列刻画过渡到极限法锥与 Mordukhovich 次微分，得到上述包含关系。]

最后，有限维实内积空间上的实解析函数满足 Lojasiewicz 梯度不等式及双边 Kurdyka–Lojasiewicz 性质，并在紧集上具有一致版本；这给出梯度流的定量收敛。

#corollary[实解析梯度流的收敛][设 $f:E->bb(R)$ 在有限维实内积空间上实解析，$u$ 为梯度流 $u'=-op("grad") f(u)$ 的轨道。若轨道有界且其尾闭包位于解析区域内，则 $u$ 具有有限长度并收敛。]

这些界在简单例中已经显现：$t -> abs(t)$ 在原点处的 Clarke 广义梯度为单位对偶球，而 $t -> -abs(t)$ 在原点处的 Fréchet 次梯度为空。

== 非光滑变分分析：次微分、切锥与收敛性

以下恒在实赋范空间或实内积空间上讨论取值于 $overline(bb(R))$ 的函数，并用 $B$ 记对偶对 $(E,F,B)$ 的配对。

#definition[凸分析工具][
对 $S subset E$ 定义特征指示
$ delta_S(x) = cases(0 & x in S, +infinity & x in.not S), $
支撑函数 $sigma_{B,S}(y)=sup_(x in S) B(x,y)$，以及 $f,g:E->overline(bb(R))$ 的下卷积
$ (f square g)(x)=inf_(z in E)(f(z)+g(x-z)). $
]

#theorem[共轭与下卷积][
在关于 $B$ 的 Legendre–Fenchel 共轭下，$delta_S^*=sigma_{B,S}$；当 $E$ 为局部凸空间且 $B$ 表示其对偶时，每个闭凸集 $S$ 都满足 $(sigma_{B,S})^*=delta_S$。若 $f,g$ 处处不为 $-infinity$，则
$ (f square g)^* = f^* + g^*. $
若下卷积在 $x$ 处经 $z$ 精确达到且两项有限，则对应次微分满足
$ partial_B(f square g)(x)=partial_B f(z) inter partial_B g(x-z). $
]

这些恒等式把闭凸集的几何、下卷积与凸共轭统一起来；特别地，Huber 损失 $h_gamma$ 是 $|t|$ 与 $t^2/(2 gamma)$ 的下卷积，因而为 $C^1$ 凸函数，且其 Bregman 散度有下界。类似地，最小时间函数满足规范表示 $cal{T}^F_Omega(x)=inf_{omega in Omega}rho_F(omega-x)$，其在投影点处可由法锥与规范次微分的交分解；有限点下确界的 Moreau 包络与邻近预解式也可分解到活跃分支上。由标量损失生成的半二次正则化满足弱 Moreau–Fenchel 不等式，且相应邻近目标全局凸。

#definition[内切锥与极限次微分][
对 $S subset E$，借距离函数定义内切锥与二阶内切集
$ T_i(S,x)=\{h | x in overline(S) and lim_(t -> 0^+) op("dist")(x+t h,S)/t=0\}, $
$ T_i^((2))(S,x;h)=\{w | x in overline(S) and lim_(t -> 0^+) op("dist")(x+t h+(t^2/2)w,S)/t^2=0\}. $
对 $phi:E->overline(bb(R))$，其在有限值点 $x$ 的极限次微分 $partial phi(x)$ 由 Fréchet 次梯度沿 $u_n->x$、$phi(u_n)->phi(x)$ 的范数极限组成；取 $phi=delta_Omega$ 便得到法锥 $N_Omega(x)$。
]

内切锥恒闭，对集合包含单调、平移不变、正齐次且取闭包不变；对凸集，它与 Bouligand 正切锥一致。二阶内切集非空蕴含一阶方向属于 $T_i(S,x)$，且对凸集为凸。内部位移锥恒开，并恰为补集的 Bouligand 正切锥的补集；相应图导数给出集值映射的内部图导数。欧氏 Lorentz 锥的投影在锥内、负锥内与外部光滑，在边界和原点处的 Bouligand 极限雅可比由相应的分块线性算子集合给出；Clarke 广义雅可比中的每个算子均自伴、半正定且谱位于 $[0,1]$。

#theorem[最优性条件][
若 $phi(x)$ 有限且 $x$ 为局部极小点，则 $0 in partial phi(x)$。对 Hilbert 空间上局部 Lipschitz 的实函数 $f$，Clarke 广义梯度 $partial_C f(x)$ 非空、范数闭且具闭图，并满足 Lebourg 中值定理；当 $f$ 凸时它与凸次微分一致。若 $S$ 凸且 $x in S$ 是 $f$ 在 $S$ 上的局部极小点，则
$ 0 in partial_C f(x)+N_S(x). $
]

这一乘子型条件在光滑扰动及有限和、逐点最大值规则下保持；在局部度量次正则条件下，超双曲光滑还给出约束乘子上界，而导数的度量次正则性推出局部二次增长，并把 KL 指数传给前后向包络。

#theorem[KL 性质与下降轨道][
在完备空间中定义局部斜率
$ |nabla f|(x)=limsup_(y -> x, y != x) frac([f(x)-f(y)]^+, d(x,y)), $
则 Ekeland 变分原理、Lipschitz 变分原理以及有效斜率定义域在图像中的稠密性成立。凹去奇函数在区间内部自动 $C^1$；非临界有限值点具有线性去奇函数，指数 $theta$ 的 Łojasiewicz 界对更大的 $theta$ 仍成立，并蕴含局部 KL 性质。统一化 KL 引理与沿收敛子列的局部 KL 估计推出下降序列的有限长度与全序列收敛。若集值算子并上半连续并具下半连续 Lyapunov 函数，则迭代轨道的有界聚点均为不动点，在适当分量分解下得到全局收敛与局部线性速率。
]

称 $v in N(infinity;Omega)$，若存在 $x_k in Omega$、$norm(x_k)->infinity$ 及 Fréchet 法向量 $w_k->v$；由上图极限法向量相应定义 $partial f(infinity)$ 与奇异次微分，并沿方向 $u$ 定义方向版本。

#theorem[无穷远变分与活动流形][
有限维中，满足无穷远奇异资格条件时，无穷远极限次微分服从有限和与逐点最大值规则；$f$ 在无穷远处 Lipschitz 当且仅当其无穷远奇异次微分退化为 $\{0\}$，且此时无穷远极限次微分有界；欧氏距离的方向无穷远次微分可由目标集显式表示。另若 $f$ 在嵌入子流形 $M$ 上于 $overline(x)$ 部分光滑、近端正则且次微分连续，并且 $v$ 属于 $partial f(overline(x))$ 的内蕴相对内部，则任何满足 $x_n->overline(x)$、$v_n in partial f(x_n)->v$ 的序列最终进入 $M$。
]

== 变分分析中的法锥、次微分与莫罗包络

本节在实赋范空间与内积空间中讨论局部一阶变分几何。设 $E$ 为实赋范空间，$E'$ 为其连续线性对偶。

#definition[正则法锥与正则次微分][
设 $S subset E$，$x in E$。当 $x in S$ 时，$S$ 在 $x$ 处的正则法锥为
$ N_S^F(x) = lr(\{ xi in E' | forall epsilon > 0,\ exists delta > 0,\ forall y in S,\ norm(y-x) < delta => xi(y-x) <= epsilon norm(y-x) \}) . $
当 $x in.not S$ 时令其为空。极限法锥 $N_S^L(x)$ 由序列 $u_n in S$、$xi_n in N_S^F(u_n)$ 在 $u_n -> x$、$xi_n -> xi$ 时的极限 $xi$ 组成。对 $f: E -> bb(R) union \{-infinity, +infinity\}$，当 $f(x)$ 有限时，正则次微分由满足 $f(y) >= f(x) + xi(y-x) - epsilon norm(y-x)$ 的 $xi$ 定义；否则为空。
]

#theorem[凸性与法正则性][
开集在每一点法正则。若 $S$ 凸且 $x in S$，则
$ N_S^F(x) = N_S^L(x) = lr(\{ xi in E' | forall y in S,\ xi(y-x) <= 0 \}) , $
故凸集处处法正则。
]

#proof[
将凸组合 $x + t(y-x)$ 代入正则条件并令 $t -> 0$，可知正则法锥包含于全局凸法锥，反向包含由凸性直接得到。对极限法锥，取 $u_n -> x$ 与 $xi_n in N_S^F(u_n)$，对固定 $y in S$ 有 $xi_n(y-u_n) <= 0$，令 $n -> infinity$ 即得全局不等式。开集情形由内点两侧扰动并令 $epsilon -> 0$ 得到。
]

平面中两坐标轴的并 $S = \{ (u,v) | u v = 0 \}$ 在原点的正则法锥为 $\{0\}$，极限法锥却由在 $e_0$ 或 $e_1$ 上为零的泛函组成，因此既非凸，也不等于正则法锥。

在内积空间中，Moreau–Yosida 包络与近端映射是凸正则化的基本工具：
$ M_tau f(x) = "inf"_(y in H) lr(( f(y) + frac(1, 2 tau) norm(x-y)^2 )), quad "prox"_(tau f)(x) = "argmin"_(y in H) lr(( f(y) + frac(1, 2 tau) norm(x-y)^2 )). $

#theorem[莫罗包络的演算][
设 $f$ 为真下半连续凸函数。对 $lambda, mu > 0$，
$ M_mu(M_lambda f) = M_(lambda+mu) f, quad "prox"_(mu M_lambda f)(x) = frac(lambda, lambda+mu) x + frac(mu, lambda+mu) "prox"_((lambda+mu) f)(x). $
在 $tau > 0$ 处，
$ frac(partial, partial tau) M_tau f(x) = -frac(1, 2) norm(tau^{-1}(x - "prox"_(tau f)(x)))^2. $
若 $f$ 为 $sigma$-强凸，则 $M_tau f$ 的强凸模为 $sigma/(1 + tau sigma)$，且包络强凸当且仅当 $f$ 强凸。对非凸实值函数 $G$，若 $p in "prox"_(tau G)(x)$，则 $tau^{-1}(x-p) in partial^F G(p)$。
]

#proof[
两个复合公式由平方项的代数配方直接合并参数得到；参数导数由包络定理结合近端点的一阶最优性条件给出。强凸模来自同一配方，非凸情形的包含式正是近端最优性条件。
]

在度量空间中，对 $S subset X$ 与 $x in X$，最近点集定义为
$ P_S(x) = lr(\{ y in S | norm(x-y) = "dist"(x,S) \}) . $
在实内积空间中，它是凸投影理论的核心对象。

#theorem[最近点投影][
设 $S$ 为实内积空间中的凸集。则 $y in P_S(x)$ 当且仅当 $y in S$ 且
$ chevron.l x-y, z-y chevron.r <= 0 quad forall z in S . $
因此最近点至多一个；若空间完备且 $S$ 非空闭凸，则该点唯一存在。进一步，在有限维实内积空间中，对任意 $S$ 与任意可加 Haar 测度 $mu$，使 $P_S(x)$ 含多于一点的集合为 $mu$-零测集。
]

#proof[
变分不等式由距离平方在 $y + t(z-y)$ 处的一阶变化得到；两个方向的变分不等式相加给出唯一性，存在性由闭凸投影定理给出。有限维结论由距离函数几乎处处可微，以及可微点处最近点至多一个这一判据得到。
]

有限个闭半空间之交称为凸多面体，有限个凸多面体之并称为多面体集。

#theorem[多面体一阶最优性][
在有限维实内积空间中，设凸多面体 $X$ 与有限线性不等式 $chevron.l c_i, x chevron.r <= d_i$ 定义可行集 $S$。若光滑函数 $F$ 在 $x_* in S$ 取局部极小，则存在 $lambda_i >= 0$ 与 $v in N_X(x_*)$，使
$ 0 = nabla F(x_*) + v + sum_(i in I) lambda_i c_i, quad lambda_i (chevron.l c_i, x_* chevron.r - d_i) = 0 . $
多面体凸函数在其有效域上为有限个仿射函数之最大值，并具有局部 Lipschitz 性与法锥包含稳定性。
]

#proof[
沿可行方向作一阶变分，可将局部极小条件化为活跃约束线性化锥上的非负性；有限维分离引理给出乘子，互补条件来自非活跃约束两侧均可扰动。多面体凸函数的表示定理则由有限维锥生成与法锥对应得到。
]

对移动集 $K(x) = c(x) + C$ 上的拟变分不等式，其解可由单一基集上的投影表示；当中心映射压缩且算子强单调并 Lipschitz 时，步长窗口给出唯一可解性。

在实 Banach 空间中，以解析 $epsilon.alt$-次微分的弱极限定义极限次微分 $partial^L$，并以尺度参数趋零时的弱极限定义奇异次微分。

#theorem[极限次微分与 KL 性质][
真下半连续凸函数的 $partial^L$ 与凸次微分、正则次微分一致；局部 Lipschitz 实值函数的奇异次微分只含零。对参数极小值 $v(x) = "inf"_z P(x,z)$，在适当水平有界条件下，
$ partial^L v(x) subset \{ xi | exists z,\ P(x,z) = v(x),\ (xi,0) in partial^L P(x,z) \} . $
有限点逐点极小保持 KL 指数；平方耦合扰动把指数转移到 $1/2$；高阶 Moreau 包络在阈值 $(p-1)/p$ 以上保持指数。任意几何 o-minimal 结构中的可定义函数均满足次微分 KL 性质。
]

#proof[
凸情形来自 $epsilon.alt$-次微分与法锥的对应及弱极限闭性；局部 Lipschitz 情形由尺度极限受 Lipschitz 常数控制。参数值公式是最优解处一阶条件的提升；KL 转移分别由活跃分支局部化、平方配方估计和 o-minimal 胞腔分解得到。
]

== 变分分析：切锥、次微分与正则化

#definition[正切锥][
设 $S subset E$，$x in E$。正 Bouligand 切锥为
$ T_S^+(x) = \{ v in E | v_n -> v, t_n > 0, t_n -> 0, x + t_n v_n in S "最终" \} , $
其中下标 $n$ 遍历自然数。它是可行曲线在 $x$ 处右割线极限之集；当 $S$ 闭时，$T_S^+(x)$ 为闭锥。
]

正切锥对平移和正齐次伸缩不变，并对并、有限交、笛卡尔积、连续线性映射及闭子模给出相应演算；区间与有限盒的切锥可逐坐标显式刻画，凸集的切锥等于径向锥的闭包。闭凸集到切锥的投影满足 Moreau 正交性、非扩张性和变分不等式，投影为零当且仅当向量属于法锥；Zarantonello 右差商收敛到该投影。多面体的法锥可由临界锥与活动约束的极锥表达，成为法锥链式法则的几何基础。对集值映射，上半连续、calmness 与点态 Lipschitz 连续控制像集的外包与距离；有限闭域上的上半连续分解保持不动点集闭。弱星对偶中，有限支撑非负锥的 Carathéodory 表示、紧锥闭性及齐次与非齐次线性 Farkas 引理，将锥包含化为对偶半空间检验。凸集相对内点交与支撑函数的精确下卷积给出稳健线性不等式分解；相对内点条件失效时，二维相切圆盘与下半平面给出反例。

#theorem[变分原理与误差界][
设 $X$ 为完备度量空间，$f:X-> bb(R)$ 下半连续且有下界 $m$。若 $f(x_0) <= m + epsilon$ 且 $epsilon,r>0$，则存在 $y$ 使
$ f(y) <= f(x_0) - frac(epsilon, r) d(x_0,y), quad d(x_0,y) <= r, $
且 $f(z) > f(y) - frac(epsilon, r) d(y,z)$ 对一切 $z != y$ 成立；从而存在 $f(y_n)-> inf f$ 且度量下降斜率趋于 $0$ 的 Palais–Smale 极小化序列。对凸下半连续泛函，全局线性误差界 $mu d(x,\{f <= c\}) <= max(f(x)-c,0)$ 与度量下降斜率下界 $mu$ 等价；平方误差界对应 Łojasiewicz–Kurdyka 斜率不等式。
]

#definition[下导数与 Clarke 正则性][
对 $f:E-> overline(bb(R))$ 和有限点 $f(x_0)$，Rockafellar 下导数定义为
$ d f(x_0;h) = op("liminf")_(t -> 0^+, u -> h) frac(f(x_0 + t u) - f(x_0), t) . $
它关于方向下半连续且正齐次；若有限，则给出局部下 Lipschitz 控制。方向导数存在时不超过 Clarke 方向导数。称 $f$ 在 $x_0$ 为 Clarke 正则，若方向导数存在且等于 Clarke 方向导数对一切方向成立；凸且局部 Lipschitz 的函数正则，而 $-abs(t)$ 在 $0$ 处不正则。
]

次微分和定理给出 $partial(f+h)(x)subset partial f(x)+partial h(x)$，在 $F$-正则时取等号并可整体化。Clarke–Rockafellar 次微分弱星闭且达到最小对偶范数；在 $F$-正则点，局部度量斜率等于该最小范数。弱次微分以锥支撑函数替代线性支撑，$(0,0)$ 属于弱次微分刻画全局极小；对称次微分合并上下次微分，其有限维局部 Lipschitz 凸包为 Clarke 次微分，并出现严格包含链。一致凸与一致光滑由模和 Young–Fenchel 共轭对偶刻画，$partial f$ 的一致单调性等价于 $f$ 的一致凸性。

#theorem[双侧 Kurdyka–Łojasiewicz 性质][
设 $phi.alt:E-> overline(bb(R))$，$phi.alt(x_0)$ 有限。称 $phi.alt$ 在 $x_0$ 满足指数 $theta in lr([0,1))$ 的双侧 Łojasiewicz 性质，若某邻域 $U$、$eta,c>0$ 使
$ c abs(phi.alt(y)-phi.alt(x_0))^theta <= norm(xi), quad xi in partial phi.alt(y), y in U . $
指数单调：在 $theta_1$ 成立则在所有 $theta_2 in lr([theta_1,1))$ 成立；若 $0 in.not partial phi.alt(x_0)$，则对所有 $theta in lr([0,1))$ 自动成立。局部性质可在紧集上一致化；拟可加去奇异函数对有限和封闭，幂型轮廓属于此类。
]

#theorem[Tikhonov 正则化][
设 $H$ 为实 Hilbert 空间，$f:H-> overline(bb(R))$ 真、凸、下半连续且极小元集非空。泛函 $f_epsilon(x)=f(x)+frac(epsilon,2) norm(x)^2$ 有唯一极小元 $p_epsilon$，且 $p_epsilon-> x^*$ 强收敛，$x^*$ 是 $f$ 的最小范数极小元。若极小元集为空，则 $norm(p_epsilon)-> +infinity$。路径满足 $norm(p_(epsilon_2)) <= norm(p_(epsilon_1))$（$0<epsilon_2<=epsilon_1$）及 Attouch–Cominetti 内积估计；值函数在 $(0,infinity)$ 上可微，导数为 $frac(1,2) norm(p_epsilon)^2$。对 $f(x)=abs(x-1)$，$p_epsilon = min(1, epsilon^(-1))$，值函数在折点仍连续可微。
]

#theorem[倾斜稳定性][
设 $H$ 为有限维实内积空间，$phi.alt:H-> overline(bb(R))$ 真、下半连续且凸，$0 in partial phi(overline(x))$。则 $overline(x)$ 是倾斜稳定局部极小元，当且仅当二阶次微分 $partial^2 phi(overline(x),0)$ 为 $kappa$-下定（某 $kappa>0$）；等价地，存在 Lipschitz 的局部极小元选择 $m(v)$ 满足 $m(0)=overline(x)$。平滑二次函数与 $t^2/2+abs(t)$ 给出正例，零泛函在非平凡空间中不倾斜稳定。
]

对 $C^(1,1)$ 函数，二阶对称次微分非空、序列图像闭，$C^2$ 时退化为 Hessian 像，并给出非光滑二阶 Taylor 公式；SC 导数对平移、局部一致和图像反演保持对称，多面体法锥满足 Poliquin–Rockafellar 包含与 Gfrerer–Outrata 公式。无界 o-极小 KL 不等式由径向与球面梯度分解给出，近端次微分与二阶差商则用于二阶上图可微性。

== 变分分析中的比较静态、均衡、全局斜率与参数值

称 $f: bb(R) -> bb(R)$ 为有限最大仿射函数，若它是非空有限个仿射函数的逐点最大值。此类函数对求和、非负伸缩、有限取最大值与仿射复合封闭，且凸、连续、分段仿射，除有限个分支交点外可微。

#theorem[有限选择包络与单调性][
设 $g(x)=max_(i in I) f_i(x)$ 为非空有限点态最大值。若 $g$ 在 $x_0$ 可微，且某个在 $x_0$ 取到最大值的分支 $f_i$ 也在 $x_0$ 可微，则 $g'(x_0)=f_i'(x_0)$；有限最小值情形对偶。此外，区间上的连续函数若除有限个点外导数均不大于零，则在该区间上反单调。
]
#proof[在最大点处，取到最大值的分支从下方接触 $g$；两者相等且可微，故导数相同。删去有限异常点后分段应用微分中值定理，再由连续性延至端点，即得反单调性。]

设 $X,Y$ 为全序集。称 $f:X times Y -> bb(R)$ 有增差，若 $x_1 <= x_2$、$y_1 <= y_2$ 时
$ f(x_1,y_2)+f(x_2,y_1) <= f(x_1,y_1)+f(x_2,y_2). $
严格增差取严格不等式，减差由取负得到。在有序阿贝尔群上，这等价于第二变元的增量随第一变元不减；在 $bb(N) times bb(N)$ 上只须验证单位矩形。增差对逐点和及非负伸缩封闭。再在格上称 $A$ 强集序先于 $B$，若任取 $a in A$、$b in B$，其交属于 $A$ 而并属于 $B$。

#theorem[Topkis 比较静态][
设 $f:S times T -> bb(R)$ 在 $S times T$ 上有增差。则最大化对应
$ t |-> lr(\{ x in S | forall y in S, f(y,t) <= f(x,t) \}) $
关于 Veinott 强集序单调；在严格增差下，$t_1<t_2$ 时任一 $t_1$ 最大点不大于任一 $t_2$ 最大点，减差时结论反向。有限选择集上的最小、最大最大点选择子也相应单调或反单调。对移动区间 $[a(t),b(t)]$，若端点反单调且目标有严格增差，则任一全局极小点选择子反单调。
]
#proof[取 $t_1<t_2$ 及相应最大点 $x_1,x_2$。若 $x_2<x_1$，把增差不等式与两点分别在不同参数下的最优性比较，只能处处取等，故 $x_2$ 也是 $t_1$ 的最大点、$x_1$ 也是 $t_2$ 的最大点；若 $x_1<=x_2$ 则结论直接。严格不等式排除前者。]

设 $C$ 为凸集。称 $f:C times C -> bb(R)$ 为均衡双函数，若 $f(x,x)=0$，$f(x,y)+f(y,x)<=0$，沿线段 $t |-> f((1-t)x+t z,y)$ 当 $t -> 0^+$ 时的上极限不超过 $f(x,y)$，且 $y |-> f(x,y)$ 凸、下半连续。记
$ "EP"(C,f)=\{x in C | forall y in C, 0<=f(x,y)\}. $
对偶空间值算子 $A:C -> E^*$ 若满足 $chevron.l A x-A y, x-y chevron.r >=0$ 则称单调；相应变分不等式解集为
$ "VI"(C,A)=\{x in C | forall y in C, 0<=chevron.l A x, y-x chevron.r\}, $
其关联双函数为 $f_A(z,y)=chevron.l A z, y-z chevron.r$。

#theorem[Minty 引理与解集结构][
在凸集 $C$ 上，$x$ 是均衡解当且仅当对所有 $y in C$ 有 $f(y,x)<=0$，故
$ "EP"(C,f)=C inter inter.big_(y in C) lr(\{x in C | f(y,x)<=0\}). $
均衡解集为凸；当 $C$ 闭时解集也闭。若 $A$ 连续且单调，则 $x$ 解变分不等式当且仅当对所有 $y in C$ 有 $0<=chevron.l A y, y-x chevron.r$；闭凸约束下变分不等式的解集闭。
]
#proof[必要性来自反称不等式与 $f(x,y)>=0$。反之，若某个 $f(x,y)<0$，沿线段 $z_t=(1-t)x+t y$ 用第三个条件控制 $t -> 0^+$ 的上极限，再用第二变元的凸性与下半连续性推出矛盾；变分不等式即取 $f_A$。]

设 $(X,d)$ 为扩展度量空间，$phi:X -> overline(bb(R))$ 为扩展实值能量。定义 $x$ 处的全局下降斜率
$ |partial_G phi|(x)=sup_(y != x) frac((phi(x)-phi(y))^+, d(x,y)) in [0,infinity]. $

#definition[全局下降斜率][
上式中的量称为 $phi$ 在 $x$ 的全局下降斜率，记作 $|partial_G phi|(x)$。
]

它支配局部的度量下降斜率，并且次可加、对非负倍数正齐次；上截断、限制到子集及沿等距拉回均不会增大它。在通常度量空间中，$|partial_G phi|(x)<=epsilon$ 当且仅当对一切 $y$ 有 $phi(x)<=phi(y)+epsilon d(x,y)$；对下半连续能量，$epsilon$-临界集闭，其上能量的有限值部分为 $epsilon$-Lipschitz。

#theorem[全局斜率的变分原理与凸对偶][
设 $X$ 完备，$f$ 非常值 $+infinity$、下半连续且下有界。对每个 $lambda>0$，存在 $x$ 使 $|partial_G f|(x)<=lambda$ 并满足 Ekeland 下降与邻近估计；有效定义域中每一点都是有限全局斜率点的图形极限。设 $E$ 为实赋范空间，$f$ 不取值 $-infinity$ 且上图为凸集；则在 $f(x)!=+infinity$ 处，全局下降斜率等于局部下降斜率，也等于次微分中元素范数的下确界，故全局斜率有限当且仅当次微分非空。任一次梯度（无需凸性）都给出上界；非凸余弦函数在 $0$ 的局部斜率为 $0$，而全局斜率介于 $frac(2, pi)$ 与 $1$ 之间。
]
#proof[沿近似极小化序列构造直径趋于零的闭球套，完备性给出极限点，再与任意 $y$ 比较函数值即得 Ekeland 估计。凸情形中，次梯度不等式给出上界，反向则用支撑超平面分离上图与相应锥，得到斜率等于次梯度范数下确界。]

对 $f,g:X -> bb(R)$ 及 $s in bb(R)$，在扩展实数中定义
$ f^(or g)(s)=sup_(g(x)<=s) f(x), quad f^(and g)(s)=inf_(s<=g(x)) f(x), $
并以 $g(x)<s$ 定义严格上包络。二者满足 $f^(and g)(s)=-((-f)^(or (-g))(-s))$，且 $f^(or g)$ 随 $s$ 单调不减。称 $g$ 水平有界，若其所有下水平集有界，等价于当 $norm(x)->infinity$ 时 $g(x)->+infinity$；在闭有界集紧的赋范空间中，下半连续且水平有界的函数子水平集紧并取得全局最小值。

#theorem[Berge 半连续性与径向包络][
设 $Gamma:X -> cal(P)(A)$，$F:X times A -> overline(bb(R))$。若 $Gamma$ 在 $t_0$ 下半连续，且 $F$ 在 $t_0$ 处纤维的每一点沿 $Gamma$ 的图下半连续，则上确界值函数在 $t_0$ 下半连续；若 $Gamma$ 在 $t_0$ 上半连续、纤维 $Gamma(t_0)$ 紧且 $F$ 在该纤维上半连续，则上确界值函数在 $t_0$ 上半连续。逐点、限制到参数子集与整体形式由相同论证得到，取负可得下确界值函数的对偶命题。取 $g(x)=norm(x)$ 得 Hahn–Khalil 径向包络
$ underline(alpha)^f(s)=inf_(s<=norm(y)) f(y), quad overline(alpha)^f(s)=sup_(norm(y)<=s) f(y), $
它们满足 $underline(alpha)^f(norm(x))<=f(x)<=overline(alpha)^f(norm(x))$。在闭有界集紧的非平凡实赋范空间中，适当的半连续与水平有界条件使两包络在 $[0,infinity)$ 连续、在无穷远发散到 $+infinity$，并在相应对偶条件下保持正定性。
]
#proof[下半连续结论由下半连续对应给出的逼近点列取极限；上半连续结论用紧纤维抽取收敛子列，并由上半连续控制极限值。径向情形利用球层密度：$s>0$ 时闭球是开球的闭包，非平凡空间中球外集也是严格球外集的闭包，再用上述半连续性与紧性。]

== 变分稳定性与 Wasserstein 分布鲁棒对偶

本节研究参数优化在采样、扰动与收敛下的稳定性，并给出最优传输模糊集上的强对偶。

#definition[采样半无穷问题][
设 $W,E$ 为实向量空间，$P subset.eq W$，$X subset.eq E$，$J: W -> bb(R)$，$g: I times W -> E$，$S subset.eq I$。全半无穷可行集与最优值为
$ F_S = lr(\{w in P | forall t in S, thin g(t, w) in X\}), quad v_S = inf_(w in F_S) J(w). $
对样本 $T: iota -> S$，令 $T_i = T(i)$，置
$ F_T = lr(\{w in P | forall i, thin g(T_i, w) in X\}), quad v_T = inf_(w in F_T) J(w). $
因为 $F_T supset.eq F_S$，总有 $v_T <= v_S$。
]

#theorem[有限样本约化与正则化][
若 $P$ 紧、$X$ 闭且各 $g(t,dot.op)$ 连续，则两类可行集紧；当 $P,X$ 凸且 $g(t,dot.op)$ 仿射时它们凸，故连续 $J$ 在非空紧可行集上达到最小值。若约束经 $m$ 维线性映射分解，则 Helly 原理表明：全不可行性、任一低于 $v_S$ 的严格下界，以及连续样本值的最优恢复，均可在至多 $m+1$ 个样本上检测；对线性子空间型约束，$m$ 个样本即可稳定核并精确恢复最优值。存在内点 Slater 条件时，$T mapsto v_T$ 连续。若 $eta$ 连续严格凸且 $w_*$ 是 $J$ 的最优解中使 $eta$ 最小者，则 $J + epsilon eta$ 的唯一极小点当 $epsilon -> 0^+$ 时收敛于 $w_*$。
]

对约束 $psi_i(w) <= 0$，若约束族在闭可行域上等度连续，则外逼近序列的任一聚点可行，目标连续时该聚点最优；缺少等度连续性时结论会失效。$Gamma$-收敛中，等度强制性保证紧性，进而保证极小值与近似极小点收敛；在第一可数空间上，它等价于上图及特征函数下水平集的 Painlevé–Kuratowski 收敛，图形收敛则给出广义方程解集的外稳定与内恢复。完全正则空间上的 Kenderov–Revalski 变分原则说明，下半连续有下界的泛函经小连续扰动具有强极小；反之，该原则刻画 Tychonoff 空间。

对参数问题 $inf \{g(x,y) | y in Y, thin H(x,y) in D\}$，记
$ V(x,u) = inf_(y in Y, thin H(x,y)+u in D) g(x,y), quad P(x,lambda) = inf_(y in Y) lr( g(x,y) + lambda op("dist")(H(x,y), D) r). $

#theorem[精确罚化][
设 $D != emptyset$ 且 $lambda >= 0$。线性误差界
$ V(x,0) <= V(x,u) + lambda norm(u) $ 对所有 $u$
成立，当且仅当 $P(x,lambda) = V(x,0)$。该性质一旦成立便对所有更大的罚参数保持。若 $g(x,dot.op)$ 为 $kappa_1$-Lipschitz，且 $H(x,dot.op)$ 到可行集有常数 $kappa_2$ 的度量误差界，则阈值 $kappa_1 kappa_2$ 可取。
]

对伪度量空间的子集定义非对称超距
$ "exs"(C,D) = sup_(x in C) inf_(y in D) d(x,y), quad "exs"_rho(C,D) = "exs"(C inter overline(B)(0,rho), D), $
以及截断 Hausdorff 距离 $d_rho(C,D) = max\{ "exs"_rho(C,D), "exs"_rho(D,C)\}$。当目标图为闭集时，扰动图与原图的截断超距连同残差容差若小于 $epsilon$，则相应近似解集到精确解集有定量误差界；广义方程 $0 in S(x)$ 的扰动同样满足该结论。

#theorem[次微分图的定量稳定][
在实 Hilbert 空间上，$Gamma_0$ 函数的次微分图具有定量 Attouch–Wets 稳定性：若原点至 $f,g$ 及其共轭函数的上图的距离均小于 $rho$，则子微分图的双侧 $rho$-截断超距由原函数图的截断超距按显式 Hölder 系数控制。没有共轭函数界时只能得到依赖目标函数的单侧界，且一维反例说明这种依赖不可去除。Mosco 收敛保证 Moreau–Yosida 包络、邻近算子及次微分图稳定，并与共轭函数的 Mosco 收敛等价，即 Wijsman 对偶定理。
]

#definition[最优传输模糊球][
设 $c: Xi times Xi -> bb(R)_(>= 0)$ 可测，$mu_0$ 为参考概率测度。成本预算 $epsilon$、支撑 $S$ 的模糊球为
$ cal(B)_c(S; mu_0, epsilon) = lr(\{ Q | Q(S^c)=0, thin inf_(pi in Pi(mu_0,Q)) integral c dif pi <= epsilon \}). $
取 $c(x,y)=d(x,y)^p$、预算 $rho^p$ 即得半径 $rho$ 的 $p$-Wasserstein 球。若 $P_0 = sum_i w_i delta_(xi_i)$ 是有限支撑经验测度，其中 $w_i >= 0$ 且 $sum_i w_i = 1$，相应模糊球以 $P_0$ 为中心。
]

#theorem[最优传输强对偶][
设 $P_0 = sum_i w_i delta_(xi_i)$，且各支撑点 $xi_i in S$。对适当可积并在 $S$ 上有界的可测 $f$，以及满足 $c(x,x)=0$ 的可测成本，令
$ Phi(lambda) = lambda epsilon + sum_i w_i sup_(xi in S) lr( f(xi) - lambda c(xi_i, xi) r), quad lambda >= 0. $
弱对偶给出
$ sup_(Q in cal(B)_c(S; P_0, epsilon)) integral f dif Q <= inf_(lambda >= 0) Phi(lambda). $
当 $epsilon > 0$ 且相应可积性与有界性成立时，等号成立且右端在有限时达到。对 $p=1$ 的线性增长、$p=2$ 的二次增长及 $1 <= p < infinity$ 的线性增长目标，分别得到相应 $p$-Wasserstein 强对偶；$p=1$ 时全局 Lipschitz 目标还可容许 $epsilon = 0$。若 $S$ 为多面体且 $f$ 是有限个仿射函数之极大，则对偶化为有限维线性规划，$p=1$ 时呈现坐标箱约束；若 $f$ 为有限极大凹函数，Slater 条件给出最优值意义下的强对偶，而不要求原问题达到。
]

在闭球紧的 Borel 度量空间上，闭支撑且指数非零的 Wasserstein 球弱紧且概率一致紧；支撑不闭时弱紧性可以失败，$p=1$ 的球则对凸组合封闭。有限维坐标表示下，逐坐标线性泛函的对偶范数由 Hölder 共轭指数给出。

== 交替方向乘子法与自适应次模优化

设 $H_1,H_2,H_3$ 为实 Hilbert 空间，$A:H_1 -> H_3$、$B:H_2 -> H_3$ 有界，$c in H_3$，$rho>0$。考虑分裂问题
$ min_(x,z) f(x)+g(z) quad "s.t." quad A x+B z=c. $

#definition[增广拉格朗日鞍点][
对真扩展实值 $f,g$，令
$ cal(L)(x,z,lambda)=f(x)+g(z)+chevron.l lambda, A x+B z-c chevron.r, $
$ cal(L)_rho (x,z,lambda)=cal(L)(x,z,lambda)+rho/2 norm(A x+B z-c)^2. $
称 $(x^*,z^*,lambda^*)$ 为鞍点，若它关于 $lambda$ 取极大、关于 $(x,z)$ 取极小。
]

#theorem[ADMM 的遍历与逐点收敛][
设 $f,g$ 真凸。沿精确 ADMM 轨迹在鞍点 $(x^*,z^*,lambda^*)$ 处运行时，原残差 $A x^k+B z^k-c -> 0$、相邻 $B$ 步趋于 $0$，目标值收敛，且对偶变量的任意聚点仍为鞍点；若 $H_3$ 有限维，则 $lambda^k$ 收敛到某鞍点乘子。对带误差更新，误差可和时 Lyapunov 能量有界，遍历平均的拉格朗日间隙为 $O(1/N)$；有界误差给出相应的误差加项，并导出 $O(1/epsilon)$ 迭代复杂度。两项目标均可取扩展实值，因而允许原变量块中的凸指示约束。
]

#proof[
关键是对相邻 $x$、$z$ 子问题的一阶变分不等式作望远镜求和，得到
$ V_(k+1)+rho norm(r_(k+1))^2+rho norm(B(z_(k+1)-z_k))^2 <= V_k $
型能量不等式。误差项按假设可和或有界，故能量单调有下界，剩余项级数收敛。级数收敛迫使残差与步差消失；对偶空间有限维时，有界闭球列紧，任一聚点均满足鞍点条件，再由能量相容性得到唯一极限。
]

对二块对称二次型，令
$ Q=mat(delim: "(", Q_(11), Q_(12); Q_(12)^*, Q_(22)), quad S=mat(delim: "(", 0, 0; 0, Q_(12)^* Q_(11)^(-1) Q_(12)). $
分块乘法给出 $Q+S=L D U$，其中 $L^*=U$、$D$ 为对角块 $Q_(11),Q_(22)$。因此当 $Q_(11),Q_(22)$ 对称正定时，即使 $Q$ 仅半正定或奇异，$Q+S$ 仍严格正定并强制。

#theorem[对称 Gauss–Seidel ADMM 收敛][
三步对称 Gauss–Seidel 扫满足
$ Q x^+ + S(x^+ - x^k)=(r_1,r_2), $
且等价于一个强凸分块二次目标的唯一最小点。以 $S$ 为近端项的多块 ADMM 在 $0<tau<(1+sqrt(5))/2$ 且 KKT 解集非空时，整个原对偶迭代列收敛到 KKT 点。
]

部分实现 $psi$ 记录已观测项目的有限集 $D_psi$ 及其取值；记 $C(psi)$ 为在 $D_psi$ 上与 $psi$ 一致的实现全体，$P(psi)=sum_(phi in C(psi)) p(phi)$。给定目标 $f(S,phi)$，条件边际定义为
$ delta(e,psi)=frac(1,P(psi)) sum_(phi in C(psi)) p(phi)(f(D_psi union lr(\{e\}),phi)-f(D_psi,phi)), $
并在 $P(psi)=0$ 时置零。

#definition[自适应次模性与单调性][
称 $(f,p)$ 自适应次模，若当 $psi'$ 扩充 $psi$、$P(psi')>0$ 且 $e in.not D_(psi')$ 时，$delta(e,psi')<=delta(e,psi)$；称其自适应单调，若 $P(psi)>0$ 时 $delta(e,psi)>=0$。若对每个支撑内实现 $phi.alt$，集合函数 $S |-> f(S,phi)$ 分别为单调或次模，则称逐点单调或逐点次模。
]

逐点单调足以推出自适应单调；对单点质量先验，自适应单调与自适应次模分别退化为确定性单调与次模。一般先验下，逐点次模与自适应次模互不蕴含。

称 $cal(I)$ 为遗传独立族，若 $emptyset in cal(I)$ 且对子集封闭；$R$ 中的基是 $cal(I)$ 内含于 $R$ 的极大集。若同一 $R$ 的任意两基 $B_1,B_2$ 满足 $abs(B_1)<=k abs(B_2)$（$1<=k$），称其为 $k$-有界独立族。

#theorem[分割定理][
在 $k$-有界遗传独立族中，设链 $emptyset=S_0 subset.eq dots subset.eq S_b in cal(I)$ 每步至多增一元，且 $S^* in cal(I)$ 满足对任意 $x in S^*$ 有 $S_b union lr(\{x\}) in.not cal(I)$。则 $S^*$ 可分成 $b$ 个各至多含 $k$ 元的块，特别 $abs(S^*)<=b k$。逐步插入链、空链及列表前缀均为特例；划分拟阵的独立子集族是一有界的。
]

#proof[
沿链记录 $S^*$ 中各元素首次被 $S_t$ 排斥的层数，并按层分组。若某层超过 $k$ 个元素，则在同一有限限制中所得两个基的大小比会超过 $k$，与 $k$-有界性矛盾。特例与划分拟阵直接由定义得到。
]

自适应策略是从观测历史选择项目的决策树，随机策略是确定性策略上的概率分布；以固定全序打破最大条件边际的并列，从而保持无关备选集不变性。截断至 $t$ 步保持遗传可行性，并在自适应单调时使期望效用随 $t$ 单调且不超过原策略。伯努利采样贪心的拒绝项还满足 $sigma$ 与 $1-sigma$ 的终端边际收支界。

#theorem[自适应贪心近似][
设 $(f,p)$ 自适应次模且自适应单调，$f(emptyset,phi)>=0$。记 $E_0=bb(E)_p f(emptyset,Phi)$，$O_k$ 为至多选 $k$ 项策略的最优期望效用。$l$ 步基数贪心在 $l<=k$ 时满足
$ bb(E) f(S^+,Phi) >= E_0 + (1-e^(-l/k))(O_k-E_0), $
故 $l=k$ 给出 $1-e^(-1)$ 近似。对划分拟阵容量 $c_z$ 与块预算 $r_z$，若 $c_z<=(1+alpha)r_z$，则分块贪心可行并达到 $1/(1+alpha)$ 近似。
]

#proof[
由自适应次模性，第 $t$ 次观测后贪心项目的条件边际不小于最优策略剩余收益的 $1/k$。对剩余最优差距迭代此估计，有
$ O_k-bb(E)f(S_t,Phi) <= (1-1/k)(O_k-bb(E)f(S_(t-1),Phi)). $
解递推并用 $1-1/k<=e^(-1/k)$ 即得基数界；划分拟阵情形对每块应用同一估计并按容量加权求和，得到 $1/(1+alpha)$ 因子。
]

== 线性系统的数据驱动控制、变分离散与零阶保持

本节讨论离散线性系统的轨迹数据表示、Hilbert 空间二次跟踪控制的变分离散，以及连续线性系统的零阶保持采样。

#definition[块 Hankel 矩阵与持续激励][
设 $bb(K)$ 为域，$p,L,j in bb(N)$，$z: bb(Z) -> bb(K)^p$。基指标为 $i$ 的深度 $L$、宽度 $j$ 的块 Hankel 矩阵 $H_L(z;i,j)$ 由
$ H_L(z;i,j)_((r,s),c)=z_(i+r+c)(s), quad 0<=r<L, quad 0<=c<j $
给出。对自然指标信号，先令所有负时刻取值 $0$，得到双边延拓。称该信号在时域 $T$ 上为 $L$ 阶持续激励，若
$ L<=T+1, quad op("rank") H_L(z;0,T+1-L)=p L. $
]

#theorem[Willems 基本引理][
设 $A in bb(K)^(n times n)$、$B in bb(K)^(n times m)$ 构成可控的离散线性系统，且 $(u,x)$ 满足 $x_(k+1)=A x_k+B u_k$。若输入 $u$ 至少在 $n+t$ 阶上持续激励，则其输入–状态块 Hankel 数据的像空间恰为所有长度为 $t$ 的输入–状态轨迹所成空间；等价地，相应数据矩阵取得最大秩。对行为可控的输入–输出系统，同样的结论由联合输入–输出块 Hankel 矩阵的秩刻画，并给出分划过去–未来轨迹的预测判据。由此，任意状态反馈增益都可由轨迹数据的线性组合实现；在实或复域上，系统矩阵还可借伪逆由数据唯一辨识。
]
对固定时域 $L$，当 $L$ 不小于系统滞后时，行为空间的维数等于输入作用维数加上最小阶，而自治行为的维数就是最小阶。因此上述包含关系成为等号当且仅当相应的 Hankel 矩阵具有最大秩。

#proof[
可控性使输入能够生成任意状态。持续激励保证输入 Hankel 矩阵行满秩，于是任一目标输入均可写成数据列的线性组合；逐时刻比较状态方程，同一组系数同时生成相应状态。输出由初始状态与输入唯一决定，故输入–输出及分划情形随之成立。
]

#definition[二次跟踪控制][
设 $U,Y$ 为实 Hilbert 空间，$S in cal(L)(U,Y)$，$y_0,y_d in Y$，$lambda>=0$。跟踪代价与约化代价定义为
$ J(y,u)=1/2 norm(y-y_d)^2 + lambda/2 norm(u)^2, quad J_r(u)=J(y_0+S u,u). $
其梯度为
$ nabla J_r(u)=S^*(y_0+S u-y_d)+lambda u. $
若 $U_"ad" subset U$ 为凸容许集，则一阶变分条件为
$ chevron.l nabla J_r(u), v-u chevron.r >=0 quad (v in U_"ad"). $
当 $lambda>0$ 时，最优解还满足投影不动点方程。
]

#theorem[存在唯一性与最优性][
若 $U_"ad"$ 非空闭凸且 $lambda>0$，则 $J_r$ 在 $U_"ad"$ 上有唯一极小元。更一般地，当 $lambda>=0$ 且 $U_"ad"$ 凸时，$u$ 为最优控制当且仅当上述变分不等式成立。此时 $u$ 由
$ u=P_(U_"ad")(u-lambda^(-1)nabla J_r(u))=P_(U_"ad")(-lambda^(-1)S^*(y_0+S u-y_d)) $
刻画，相应的状态–伴随最优性系统与原问题等价。
]

#proof[
将 $J_r(v)-J_r(u)$ 作二次展开：一次项给出变分不等式，二次项为 $frac(1,2) norm(S(v-u))^2+frac(lambda,2) norm(v-u)^2$。在凸情形下二次项非负，从而变分条件既必要又充分。严格正的正则项使约化泛函一致凸，闭凸集上的极小元因而存在且唯一。投影方程与变分不等式是 Hilbert 空间闭凸集投影的等价表述。
]

当控制受向量值 $L^2$ 箱约束时，乘子的投影可逐点化为区间投影，且该投影保持非扩张性，因此无限维变分不等式可化为几乎处处成立的逐点条件。

#theorem[Hinze 变分离散误差估计][
设 $u$ 与 $u_h$ 分别为连续问题及变分离散问题的唯一最优控制，$p_h$ 为离散伴随变量，并记
$ r_h=p_h-S^*(y_0+S u_h-y_d). $
则有核心余强制不等式
$ lambda norm(u-u_h)^2+norm(S(u-u_h))^2 <= chevron.l r_h, u-u_h chevron.r, $
从而
$ norm(u-u_h)<=lambda^(-1) norm(r_h), quad norm(S(u-u_h))<=frac(1,2sqrt(lambda)) norm(r_h). $
]

#proof[
将连续与离散变分不等式分别代入测试方向 $u_h$ 和 $u$ 后相加，一次项消去，余项即为 $chevron.l r_h,u-u_h chevron.r$；左端二阶项恰为 $lambda norm(u-u_h)^2+norm(S(u-u_h))^2$。分别比较该式的两项，或对相关二次式配方，即得控制误差与观测误差的界。
]

考虑连续系统 $x'(t)=A x(t)+B u(t)$，采样步长为 $h>0$。引入状态转移矩阵与保持输入矩阵
$ Phi(h)=upright("exp")(h A), quad B_d(h)=Phi(h) integral_0^h upright("exp")(-tau A) dif tau thin B = integral_0^h upright("exp")(tau A) dif tau thin B. $

#theorem[零阶保持的精确匹配][
设控制分段常值，在每个区间 $[t_k,t_(k+1)]$ 上取 $u_k$。连续状态方程的解在采样时刻满足精确递推
$ x_(k+1)=Phi(h)x_k+B_d(h)u_k. $
将全部状态与输入堆叠为 $bold(X),bold(U)$，则上述递推等价于线性方程 $F bold(X)=G bold(U)$。其状态尾块对应的矩阵 $F_t$ 单射，因此给定初值 $x_0$ 时解唯一，并由正规方程给出
$ bold(X)_t=(F_t^top F_t)^(-1)F_t^top(G bold(U)-F_1 x_0). $
对 $x'(t)=-a x(t)$（$a>0$），零阶保持的收缩因子 $upright("exp")(-a h)$ 对任意 $h>0$ 都严格小于 $1$，而大步长前向欧拉因子 $1-a h$ 可以失去稳定性。
]

#proof[
在相邻节点间控制为常数，对状态方程使用常数变易法即得 $Phi(h)$ 与 $B_d(h)$ 的表达式；逐区间迭代便得到堆叠系统。尾块 $F_t$ 沿状态递推呈单位下三角结构，方程 $F_t z=0$ 由下至上逐块迫使 $z=0$，故 $F_t$ 列满秩且 $F_t^top F_t$ 正定，正规方程给出唯一的状态尾块。标量情形则直接比较指数收缩因子与前向欧拉因子的模长。
]

== 最优控制的最大值原理与逆最优性

本节在实 Hilbert 空间上讨论连续时间最优控制。设控制约束 $Omega$ 为闭凸集，受控系统为
$ dot(x)(t)=f(t,x(t),u(t)), $
成本泛函为
$ J(x,u)=integral_a^b L(t,x(t),u(t)) dif t+Phi(x(b)). $
分段容许过程指 $x(a)=x_0$、$x$ 连续、$u$ 取值于 $Omega$，且相应的积分方程成立。

#definition[Pontryagin 函数][
对状态 $x$、协态 $p$ 与控制 $u$，定义
$ H(t,x,p,u)=L(t,x,u)+lr(chevron.l p, f(t,x,u) chevron.r). $
]

在分段光滑情形，沿候选轨道引入后向伴随轨道，即可把状态变分消去并化为控制变分。

#theorem[Mangasarian–Pontryagin 充分性][
设 $(x_*,u_*)$ 为分段容许过程，并设 $p$ 为沿该过程的后向伴随解。若 $u_*(t)$ 逐点使 $H(t,x_*(t),p(t),dot.op)$ 在 $Omega$ 上取最小值，且终端横截条件由适当闭凸锥的法锥与 $Phi$ 的次微分表述，则 $J(x_*,u_*)<= J(x,u)$ 对所有满足同一端点约束的分段容许过程成立。自由右端点对应 $p(b)in partial Phi(x_*(b))$；固定右端点则无须终端条件。
]

充分性只给出验证准则；必要条件来自针状变分。为处理非线性，在控制空间上赋予完备的 Ekeland 度量，即两个控制之差的本质测度；在长度为 $epsilon$ 的区间上替换控制值所得的针状变分满足距离不超过 $epsilon$。对具有有界向量场与有界状态雅可比的 $C^1$ 正则场，受控轨道关于初值与控制联合 Lipschitz，从而可在几乎处处时刻计算其一阶变分。

#theorem[针状变分与最大值原理][
设受控向量场正则，$(x_*,u_*)$ 为局部最优过程，$p$ 为其后向伴随轨道。则对几乎处处的 $tau$ 以及所有 $v in Omega$，一阶针状变分的灵敏度满足
$ lr(chevron.l p(tau), f(x_*(tau),v)-f(x_*(tau),u_*(tau)) chevron.r)
 +L(tau,x_*(tau),v)-L(tau,x_*(tau),u_*(tau)) >= 0. $
配合终端极限法锥横截条件，即得固定时域与自由时域的非线性 Pontryagin 最大值原理。
]

其几何核心是 Boltyanski 近似锥：若可达集在一点可由有限维凸锥的线性像一阶逼近，则非光滑凸目标的次微分与相应锥可被超平面分离，由此得到抽象最大值原理。

转到离散时间。对系统 $x_(k+1)=A_k x_k+B_k u_k$ 与参考轨 $x_k^g$，令
$ J_N(x_0,u)=sum_(k=0)^(N-1) lr((x_k-x_k^g)^T Q_k (x_k-x_k^g)+u_k^T R_k u_k r)
 +(x_N-x_N^g)^T Q_N (x_N-x_N^g). $
当 $Q_k$ 半正定、$R_k$ 正定时，可作后向 Riccati 递推。

#theorem[有限时域 LQT 完成平方][
令 $P_N=Q_N$，$S_k=R_k+B_k^T P_(k+1)B_k$，$K_k=S_k^(-1)B_k^T P_(k+1)A_k$，
$ P_k=Q_k+A_k^T P_(k+1)A_k-A_k^T P_(k+1)B_k K_k, $
并由后向递推确定协态 $q_k$ 与常数偏移 $c_k$。则对任意控制序列，
$ J_N(x_0,u)=x_0^T P_0x_0-2q_0^T x_0+c_0
 +sum_(k=0)^(N-1)(u_k+K_k x_k-k_k^"ff")^T S_k(u_k+K_k x_k-k_k^"ff"), $
其中 $k_k^"ff"=S_k^(-1)B_k^T q_(k+1)$。因此最优控制唯一地由
$ u_k^"*"=-K_k x_k^"*"+k_k^"ff" $
给出，其成本为 $x_0^T P_0x_0-2q_0^T x_0+c_0$。
]

该二次结构还表明，从任意名义控制出发的一次全步长微分动态规划迭代恰给出上述最优控制。正定离散代数 Riccati 方程在可镇定与可观条件下有唯一正定稳定解，其闭环节满足 Lyapunov 恒等与 Schur 稳定。

逆最优性从另一角度使用平方完成。对控制 Lyapunov 函数 $V$，若 $dot V=phi(u)+beta(u)v+v^3$，则 Cardano 三次根给出一个候选反馈；对二次耗散 $dot V=phi(u)+beta(u)v-v^2$，则出现两个互为对偶的候选反馈。

#theorem[逆最优性与最小模切换][
设 $m>=2$，$V$ 为径向无界的控制 Lyapunov 函数。对 Cardano 型耗散，令
$ q_c=|phi|+frac(2sqrt(3),9)abs(beta)^(3/2)+alpha(V), $
以该量的三次根构造反馈 $kappa_c^"*"$。则任意渐近稳定轨迹的成本满足 $J_c(u,v)>= 2m V(u(0))$，且反馈 $v=kappa_c^"*"$ 取等。对二次耗散，两个候选反馈 $kappa_q^"*"$ 与 $beta-kappa_q^"*"$ 给出同一最小值；取其绝对值较小者为 $kappa_s^"*"$。此时
$ J_q(u,v)=2m V(u(0)) $
当且仅当 $v(t)in \{kappa_q^"*"(u(t)), beta(u(t))-kappa_q^"*"(u(t))\}$ 几乎处处成立。
]

连续时间 LQG 闭环经坐标变换 $(x,hat(x)) -> (x,x-hat(x))$ 化为块三角矩阵，故其特征多项式等于控制器闭环与观测器闭环特征多项式之积；因而闭环稳定当且仅当二者均稳定。

#theorem[Doyle–Stein 分解与渐近环路恢复][
对连续时间系统 $(A,B,C)$，记传递矩阵
$ G(s)=C(s I-A)^(-1)B, $
观测器补偿器
$ K_"obs"(s)=K_"fb"(s I-A+B K_"fb"+H C)^(-1)H, $
以及 Doyle–Stein 滤波增益 $M_H(s)=H(I+C(s I-A)^(-1)H)^(-1)$。Doyle–Stein 恒等式把观测器回路表示为该滤波增益与开环回路的乘积。当输入维数非零且 $G(s)$ 可逆时，不存在有限 $H$ 使 $M_H(s)=B G(s)^(-1)$。反之，若 $q^(-1)H_q -> B N$ 且 $N$ 可逆，则在所有非极点与非传输零点处有 $M_(H_q)(s)->B G(s)^(-1)N$，实现渐近环路恢复。相应高增益滤波方程
$ A Psi_q+Psi_q A^T+V_(10)+q^2 B V B^T-Psi_q C^T V_2^(-1) C Psi_q=0 $
在标准正定与可检测条件下有唯一正定稳定解，且 $(q^2)^(-1)H_q V_2H_q^T -> B V B^T$。
]

== 两人零和博弈、鞍点对偶与极小极大定理

#definition[两人零和博弈与鞍点][
设 $X,Y$ 为两名参与者的纯策略集，$f:X times Y -> bb(R)$ 为支付核；极小化者选择 $x in X$，极大化者选择 $y in Y$，双方收益分别为 $-f$ 与 $f$。称 $(a,b) in X times Y$ 为 $f$ 在 $X times Y$ 上的鞍点，如果
$ forall x in X, forall y in Y, quad f(a,b) <= f(x,b), quad f(a,y) <= f(a,b). $
可行鞍点恰为相应的纯策略纳什均衡；该等价关系在支付取值于偏序加法交换群时同样成立。]
#proof[
必要性直接来自单方偏离条件；充分性则由上式中固定另一参与者时的两个最优性不等式得到。]
#theorem[弱极小极大不等式与鞍点对偶][
设 $X,Y$ 非空，并令
$ underline(v) = sup_(y in Y) inf_(x in X) f(x,y), quad overline(v) = inf_(x in X) sup_(y in Y) f(x,y). $
若每个固定 $y$ 的切片关于 $x$ 在 $X$ 上有下界，且每个固定 $x$ 的切片关于 $y$ 在 $Y$ 上有上界，则 $underline(v) <= overline(v)$。若可行鞍点 $(a,b)$ 存在，则
$ underline(v) = f(a,b) = overline(v). $
此外，在偏序取值下任意两个可行鞍点具有相同的鞍点值。]
#proof[
对任意 $x in X$ 与 $y in Y$，有 $inf_(x' in X) f(x',y) <= f(x,y) <= sup_(y' in Y) f(x,y')$，先后取下上确界与下确界即得弱不等式。若 $(a,b)$ 为鞍点，则固定 $b$ 时 $a$ 达到列下确界，固定 $a$ 时 $b$ 达到行上确界，将上述夹逼用于 $(a,b)$ 便得三者相等。]

当策略集具有紧性与凸性时，弱不等式可以加强为鞍点存在定理。

#theorem[紧凸极小极大定理][
设 $X,Y$ 分别是有限维实赋范空间中的非空紧凸集，$f:X times Y -> bb(R)$ 在 $X times Y$ 上联合连续；若对每个 $y in Y$，固定 $y$ 的截口关于 $x$ 拟凸，且对每个 $x in X$，固定 $x$ 的截口关于 $y$ 拟凹，则 $f$ 在 $X times Y$ 上有鞍点，因而
$ sup_(y in Y) inf_(x in X) f(x,y) = inf_(x in X) sup_(y in Y) f(x,y). $]
#proof[
拟凸性与拟凹性分别保证相应的下水平集与上水平集为凸集，联合连续性与紧致性又保证极值取到。有限维分离定理将不存在鞍点归结为两类凸集的不可分离性，从而迫使下值不超过上值；紧致性使该公共值由一对可行策略实现，得到鞍点。]

有限矩阵博弈是上述理论最重要的特例。设 $M,N$ 为有限非空集，$A=(A_(i j))$ 为实支付矩阵，$Delta(M),Delta(N)$ 为相应概率单纯形，定义双线性期望支付
$ Phi_A(p,q)=sum_(i in M) sum_(j in N) p_i A_(i j) q_j. $

#theorem[冯·诺依曼极小极大定理][
对任意有限矩阵博弈 $A$，存在 $(p^*,q^*) in Delta(M) times Delta(N)$，使得
$ Phi_A(p^*,q) <= Phi_A(p^*,q^*) <= Phi_A(p,q^*) quad (forall p in Delta(M), q in Delta(N)). $
因此
$ sup_(q in Delta(N)) inf_(p in Delta(M)) Phi_A(p,q) = inf_(p in Delta(M)) sup_(q in Delta(N)) Phi_A(p,q). $]
#proof[
固定 $q$ 时，$p |-> Phi_A(p,q)$ 线性，其极小值在单纯形顶点取得；固定 $p$ 时，$q |-> Phi_A(p,q)$ 线性，其极大值亦在顶点取得。于是 $Phi_A$ 分别关于两个变量线性，特别地满足紧凸极小极大定理的条件；单纯形的紧凸性给出混合鞍点，顶点极值性质同时把最优反应化为纯行动上的极值。]

对于有限行动集，任意非负且总和为 $1$ 的权重函数都确定一个混合策略，多个混合策略的时间平均仍是混合策略。加权多数算法每步依据累计损失对各纯行动赋指数权重并归一化；Freund–Schapire 遗憾界断言，对任意损失序列，算法累计损失与事后最优固定纯行动累计损失之差，可由步长参数与行动数所控制的次线性遗憾项界定，并可据此处理矩阵博弈的小扰动。

#example[匹配硬币][
令 $M=N=\{1,2\}$，支付矩阵为
$ A_(i j) = cases(-1 & i=j, 1 & i != j). $
固定一行时，极大化者可选不匹配的一列而得到支付 $1$；固定一列时，极小化者可选匹配的一行而得到支付 $-1$。故纯策略下值与上值分别为 $-1$ 和 $1$，二者严格不等，纯策略鞍点不存在。取均匀混合 $p^*=q^*=(1/2,1/2)$，则无论对手选取何种混合策略，期望支付皆为 $0$，所以 $(p^*,q^*)$ 是混合鞍点，混合值等于 $0$。]

== 有理多面体、覆盖切割与参数混合整数二次规划

设坐标集均有限。有理点是各坐标均属于 $bb{Q}$ 的实向量。

#definition[有理多面体与混合整数包][
记
$ X_bb{Q}=lr(\{x in bb{R}^n divides forall i,\ exists q in bb{Q},\ x_i=q\}). $
有限个有理系数半空间的交称为有理多面体。给定坐标集 $I subset.eq n$，其混合整数包定义为
$ P_I=op("conv")lr(\{x in P divides forall i in I,\ x_i in bb{Z}\}). $
当 $I=n$ 时即整数包。
]

#theorem[有理 Minkowski--Weyl 分解与 Meyer 定理][
非空有理多面体 $P$ 可表为
$ P=op("conv")(V)+op("cone")(R), $
其中 $V$ 为有限有理点集，$R$ 为有限有理射线集；反之，任意这种形式都是有理多面体，且其回收锥等于 $op("cone")(R)$。若 $P$ 有界，则 $P$ 是其有限个有理极点的凸包，且线性目标在某个有理极点取得最大值。进一步，$P$ 的混合整数包及整数包仍是有理多面体；当 $P$ 含有相应整数点时，这些整数包的回收锥与 $P$ 的回收锥相同。
]

#proof[
将 $P$ 齐次化为有理锥，应用有理 Weyl--Minkowski 对偶取得有限有理生成元，再去齐次即得分解；有界情形直接取极点。对整数包，按有界部分的小数部分分类，并沿回收锥平移，只剩有限多个剩余类，每一类化为有界有理多面体的整数包；取有限凸包即得多面体性，且该操作不改变回收锥。
]

设 $n$ 个时期的需求为 $d_i$，生产量 $x_i$，开工指示 $y_i$，目标为
$ min sum_(i=1)^n (p_i x_i+f_i y_i). $
线性松弛满足累计需求不等式、总需求等式以及 $x_i>= 0,\ 0<= y_i<= 1$；混合整数模型再加 $y_i in lr(\{0,1\})$。线性松弛可行集是凸集，混合整数可行集是其子集。需求非负时，逐期生产方案 $x=d,\ y=1$ 可行；例如三个时期取 $(p,f,d)=((3,2,1),(1,1,1),(1,1,1))$，松弛解 $x=(1,1,1), y=(1,1/2,1)$ 的成本为 $17/2$，严格小于任何整数可行解的成本。

对权重 $a_j in bb{N}$ 与容量 $b$，记零一背包集为
$ K=lr(\{x in lr(\{0,1\})^iota divides sum_j a_j x_j<= b\}), $
其凸包称为背包多面体。若 $C$ 满足 $b<sum_(j in C)a_j$ 且删去任一元素后不再满足，则称 $C$ 为极小覆盖，相应的 $sum_(j in C)x_j<= |C|-1$ 是有效不等式。任取 $[0,b]$ 上的超可加函数 $g$，若其值不超过覆盖提升函数，便得到有效的提升覆盖不等式；在点态序下极大的超可加提升称为无支配提升，序无关提升正可由此构造。按层指标 $h(a_j)$ 将 $C$ 外的坐标分为固定集 $I$ 与灵活集 $J$，则提升覆盖不等式定义背包多面体一个面的充要条件由 $I,J$ 的组合关系给出。

#definition[参数混合整数二次规划及其参数域][
考虑
$ q_c(y)=y^T Q y+c^T y,quad H(eta)=lr(\{y in bb{R}^iota divides A y<= eta,\ y_i in bb{Z}\ (i in S)\}), $
并记 $V(c,eta)=op("inf")_(y in H(eta))q_c(y)$。令
$ Gamma=lr(\{eta divides H(eta)!= emptyset\}), $
并令 $E$ 为满足 $eta in Gamma$ 且 $q_c(H(eta))$ 有下界的 $(c,eta)$ 之集。以 $Pi_S$ 表示对 $S$ 坐标的投影。对 $eta_0 in Gamma$，定义
$ hat(Gamma)(eta_0)=lr(\{eta in Gamma divides Pi_S H(eta)=Pi_S H(eta_0)\}), $
$ Gamma^*(eta_0)=lr(\{eta in Gamma divides Pi_S H(eta_0) subset.eq Pi_S H(eta)\}). $
显然 $hat(Gamma)(eta_0) subset.eq Gamma^*(eta_0)$。
]

#theorem[稳定性、可达性与值连续性][
对固定实矩阵 $A$，存在只依赖 $A$ 的常数，给出统一的 Hoffman 误差界、右端扰动的 Lipschitz 界以及有界部分加回收部分分解。无整数约束时 $H$ 在 $Gamma$ 上连续；若 $A$ 有理，则 $Gamma$ 闭，且 $H$ 在 $Gamma$ 上上半连续、在每个 $Gamma^*(eta_0)$ 上下半连续。若 $E!= emptyset$ 且 $A$ 有理，则 $Q$ 在 $A$ 的回收锥上半正定；有理回收锥二次分解把 $q_c$ 分成有限多个强制部分与零曲率射线部分。因此当 $Q,A$ 均有理时，每个 $(c,eta)in E$ 都取得全局最小值；强制或回收锥平凡的情形无需 $Q$ 有理，而 $Q=0$ 即得混合整数线性规划的全局可达性。值函数在 $A$ 有理、$Q$ 任意时联合下半连续，在每个 $Gamma^*(eta_0)$ 内上半连续，故在局部保持投影超集关系的参数集上联合连续。
]

#proof[
若回收锥中存在曲率为负的方向，沿该方向移动便使目标趋于 $-infinity$；故域内二次型在回收锥上半正定。沿回收锥的极射线与零曲率面分层，可把二次型分成有限多个强制部分；按整数坐标的小数部分平移，每部分只余有限多个整数剩余类，从有界部分加回收部分分解与 Hoffman 误差界得到列的紧性和最小值可达。下半连续性来自 $Pi_S$ 投影包含及统一误差界，上半连续性来自上半连续紧切片；在 $Gamma^*$ 内两侧合并即得值函数连续性。
]

没有 $Gamma^*$ 条件时，约束映射与值函数一般不全局连续；有理二次项条件也不能普遍去掉，二维中已有正半定无理二次型在有理约束下不取最小值的例子。

== 多目标优化中的选择、正则化与严格有效性

#definition[向量标准化与 TOPSIS 评分][
设 $X$ 为有限非空候选集，$I$ 为有限非空准则集，评价表为 $M:X times I -> bb(R)$，所有准则均取极小。对 $i in I$ 令列范数
$
r_i = sqrt(sum_(x in X) M(x,i)^2),
$
并将标准化评价取为
$
v(x,i) = cases(frac(M(x,i), r_i) & r_i > 0, 0 & r_i = 0).
$
给定权向量 $w:I -> bb(R)$，令加权评价 $z_w(x,i)=w_i v(x,i)$，并记正、负理想值
$
p_i(w)=op("min")_(x in X) z_w(x,i), quad q_i(w)=op("max")_(x in X) z_w(x,i).
$
正、负分离距离分别为
$
d^+(w,x)=sqrt(sum_(i in I)(z_w(x,i)-p_i(w))^2), quad d^-(w,x)=sqrt(sum_(i in I)(z_w(x,i)-q_i(w))^2),
$
相对贴近度定义为 $C_w(x)=frac(d^-(w,x), d^+(w,x)+d^-(w,x))$，分母为零时约定其值为 $0$。
]

#theorem[TOPSIS 的尺度不变性与有效性][
若第 $i$ 列不全为零，则 $sum_(x in X) v(x,i)^2=1$；标准化在每列乘正常数下不变，而评分对准则的正比例缩放及权向量整体乘正常数均不变。正、负分离距离正是欧氏空间中的距离，故 $0 <= C_w(x) <= 1$。当所有权重严格为正且两候选的评价行不同，则 $d^+(w,x)+d^-(w,x)$ 恒正；此时 $C_w(x)=1$ 当且仅当对所有 $i$ 有 $z_w(x,i)=p_i(w)$。进一步，$d^+(w,x)$ 关于各准则坐标严格单调，故在正权重下 $C_w$ 于任意候选子集上的每个最大点都 Pareto 有效；有限性保证最大值存在，因而总能取到这样的有效点。
]

#definition[锚定正则化泛函][
设 $U$ 非空，$F,G_j:U -> bb(R) union \{ +infinity \}$，且这些函数的共同有效域非空。取有限指标集 $J$ 及参数 $alpha in (0,+infinity)^J$，定义
$
H_alpha(u)=F(u)+sum_(j in J) alpha_j G_j(u),
$
并在共同有效域外取 $+infinity$。其值函数为 $V(alpha)=op("inf")_(u in U) H_alpha(u)$，极小点集为 $op("argmin")_(u in U) H_alpha(u)$。单参数情形即 $J$ 只有一个元素。
]

#theorem[权衡不变原理][
一参数情形中，除正半轴内至多可数个参数外，所有极小点处的 $G_1$ 值相同；有限多参数情形同样，除去参数空间中的一个例外集后，所有极小点处的正则项向量 $(G_j(u))_(j in J)$ 相同。也就是说，在例外参数之外，各极小点不能在参考目标与正则项的权衡上作出不同选择。例外不可去：取 $U=[0,1]$，$F(u)=u$，$G_1(u)=1-u$，区间外令二者为 $+infinity$；当 $alpha=1$ 时，两端点同为 $H_alpha$ 的全局极小点，而 $G_1$ 分别取 $1$ 与 $0$。
]

称 $u^*$ 在 $S$ 上关于 $J$ 严格 Pareto 有效，若 $u^* in S$ 且任何 $u in S without \{u^*\}$ 都不满足逐坐标的 $J(u) <= J(u^*)$。

#theorem[严格有效性与排序锥][
严格有效蕴含 Pareto 有效与弱 Pareto 有效；当目标取值于偏序集时，严格有效等价于 Pareto 有效且在 $u^*$ 处的纤维平凡，即 $J(u)=J(u^*)$ 在 $S$ 上蕴含 $u=u^*$。因此若 $J$ 在 $S$ 上单射，两种有效性重合；对恒等目标亦然。非负权重下，若 $u^*$ 是相应加权和的严格极小点，则它严格有效。最大化非支配按对偶序定义，在有序交换群中等价于对 $-J$ 的极小 Pareto 有效。在 $bb(R)^I$ 中记非负锥、半正锥与严格正锥分别为 $C_N,C_S,C_P$，则 $y<=z$、$y<z$ 与强支配分别等价于 $z-y in C_N$、$z-y in C_S$ 与 $z-y in C_P$；概率单纯形包含于半正锥。
]

设 $S subset.eq U$，$J:U -> bb(R)^I$，正开单纯形为 $Delta_+=\{w in bb(R)^I | forall i, w_i>0,\ sum_i w_i=1\}$。对 $w$ 与 $i in I$，记
$
S_i(w)=\{u in S | forall j in I, w_j J_j(u) <= w_i J_i(u)\}.
$
若 $u^* in S_i(w)$ 且在 $S_i(w)$ 上极小化 $w_i J_i(u)$，称其解第 $i$ 个加权约束子问题。对严格正的 $z$，其倒数权重为 $w_i(z)=frac(z_i^(-1), sum_(j in I) z_j^(-1))$。

#theorem[加权约束标量化的完备性][
设 $I$ 有限非空。任一权向量 $w$ 对应的集合 $S_i(w)$ 覆盖 $S$，且 $u$ 属于所有这些集合当且仅当所有 $w_i J_i(u)$ 相等。若 $w_i>0$ 且 $u^*$ 解每个加权约束子问题，则 $u^*$ 弱 Pareto 有效；若再有目标唯一性，即每个满足 $u in S_i(w)$ 与 $w_i J_i(u) <= w_i J_i(u^*)$ 的 $u$ 都有 $J(u)=J(u^*)$，则 $u^*$ Pareto 有效。反之，若 $u^*$ 弱 Pareto 有效且各 $J_i(u^*)$ 严格为正，取 $z=J(u^*)$ 的倒数权重，则 $u^*$ 解每个子问题，无需凸性或其余符号假设。因而当各目标在 $u^*$ 处严格为正时，弱 Pareto 有效等价于存在 $w in Delta_+$ 使 $u^*$ 解每个子问题；Pareto 有效点亦有相同刻画。将目标平移到底点 $z_0$（逐坐标小于 $J(u^*)$）以下，结论不变。该标量化严格强于加权和：在集合 $\{(1,5),(5,1),(4,4)\}$ 上，点 $(4,4)$ 在权重 $(1/2,1/2)$ 下是所有加权约束子问题的唯一解，却不是任何加权和的极小点。
]

== 非线性规划：正则化、参数灵敏度与半无限方法

设 $F:bb(R)^n -> bb(R)^m$ 连续可微，$r=F(w)$，$J=F'(w)$。对 $lambda>0$，定义 $A_lambda=J^T J+lambda I_n$、$d_lambda=-A_lambda^{-1}J^T r$ 及正则化模型
$ q_lambda(d)=1/2 norm(r+J d)^2 + lambda/2 norm(d)^2. $

#theorem[阻尼高斯–牛顿步][
对任意 $lambda>=0$，$A_lambda$ 对称半正定；当 $lambda>0$ 时正定可逆，$q_lambda$ 的唯一极小点为 $d_lambda$。若 $J^T r != 0$，则 $d_lambda$ 严格下降并满足
$ lambda norm(d_lambda)^2 <= -(J^T r)^T d_lambda <= lambda^{-1} norm(J^T r)^2. $
当 $J$ 为可逆方阵时 $lim_(lambda -> 0^+) d_lambda=-J^{-1}r$；一般地 $lim_(lambda -> infinity)d_lambda=0$，且 $lim_(lambda -> infinity)lambda d_lambda=-J^T r$。行子集版本满足 $J_S^T J_S<=J^T J$，故保持相应性质；沿该方向的实际目标局部严格下降。
]

正定矩阵还给出另一类严格凸二次规划：设 $S$ 正定，$b$ 是 $x^T S^{-1}x$ 在平移上象限 $\{x:x_i>=a_i\}$ 上的极小点，$I=\{i:(S^{-1}b)_i>0\}$，$J=I^c$。

#proposition[正交限二次规划的活跃集][
极小点 $b$ 等价于满足变分不等式或 KKT 互补条件，且唯一；并且 $b_I=a_I$，
$ b_J=S_(J I)S_(I I)^{-1}a_I, quad b^T S^{-1}b=a_I^T S_(I I)^{-1}a_I. $
指标集 $K$ 等于实际活跃集当且仅当 $S_(K K)^{-1}a_K>0$ 及相应的非活跃坐标条件成立。等相关系数矩阵在正定区间内给出极小点与最优值的闭式，二元情形按阈值位置分为内点分支与边界分支。
]

考虑带参数 $p$ 的非线性规划，固定参数即得通常的非线性规划及其 KKT 条件。

#theorem[参数 KKT 灵敏度][
设数据在参考点联合二阶连续可微，且 $(w_0,mu_0,lambda_0)$ 满足线性无关约束规范、严格互补与二阶充分条件。则带活跃约束的 KKT 残差映射关于原始变量可逆，隐函数定理给出邻域上唯一 $C^1$ 解支，其导数由线性化 KKT 方程决定。去掉严格互补时局部唯一性可失效；同一线性化原理表明等式约束强凸问题的值函数 $W(B)=inf\{f(a):L a=B\}$ 以唯一拉格朗日乘子为梯度，并在乘子 Lipschitz 时属于 $C^{1,1}$。
]

多参数二次规划的目标与约束为
$ J(x,z)=1/2 z^T P z+(F x+c)^T z+1/2 x^T Y x, quad G z<=W+S x, $
记其极小点为 $z^*(x)$，最优值为 $V(x)=J(x,z^*(x))$。

#theorem[临界区域覆盖][
若 $P$ 正定，则每个可行参数有唯一极小点。对活跃集 $A$，若 $G_A$ 行满秩，则 $H_A=G_A P^{-1}G_A^T$ 正定，并定义仿射乘子及
$ z_A(x)=-P^{-1}(F x+c+G_A^T lambda_A(x)). $
由 $z_A$ 可行且 $lambda_A>=0$ 得到的临界区域是矩阵半空间多面体。无需线性无关约束规范或非退化性，可行参数集仍为有限个满秩活跃临界区域之并；于是 $z^*$ 连续且分片仿射，$V$ 连续且分片二次，联合 Hessian 块半正定时 $V$ 凸。有限时域约束线性二次调节经状态消元化为此类问题，显式模型预测的首步控制为连续分片仿射律。
]

在实 Hilbert 空间中，考虑等式约束 $L a=B$ 的强凸极小化，取线性化 KKT 牛顿方向并以 Armijo 条件回溯步长。

#theorem[Armijo 拉格朗日–牛顿法][
线性化 KKT 方程在强凸性与 $L$ 满射下唯一可解。由可行初值出发，Armijo 回溯步长有与迭代无关的正常数下界；目标值几何收缩，原始变量全局 $R$-线性收敛，乘子及原始–对偶迭代全局收敛。当回溯参数小于 $1/2$ 且 Hessian 在解处连续时，最终接受单位步，收敛变为超线性；若 Hessian 局部 Lipschitz，则原始与原始–对偶迭代均二次收敛。
]

半无限规划形如
$ min_(x in C) f(x) quad "满足" quad g(x,u)<=0 quad (u in U). $
对 $S subset U$，记 $C_S$ 为仅保留 $u in S$ 的可行集，$M_S(x)=sup_(u in S)g(x,u)$。

#theorem[包络与局部约化][
若 $g(x,dot.op)$ 在 $S$ 上有上界，则 $x in C_S$ 当且仅当 $x in C$ 且 $M_S(x)<=0$。当 $C$ 紧、目标与约束连续且可行集非空时极小点存在；索引集紧时最坏指标可达到，最大违反函数连续。由有限子集反复加入最坏约束的局部约化序列（含近似形式）在紧性下具有全局最优聚点，目标值整体收敛且正最大违反趋于零；若新约束已满足则有限终止。限制问题 $g<=-epsilon$ 在 Slater 与紧性条件下，其最优值随 $epsilon -> 0^+$ 收敛到原值，并可由约束的一致连续模给出显式误差界。
]

例如在 $min x^2$（$x in [-2,2]$）满足 $u-x<=0$（$u in [-1,1]$）的半无限问题中，最坏指标恒为 $u=1$，唯一最优解为 $x=1$，说明包络约化把无穷约束压成单个最坏不等式的效力。

== 二次二进制优化、拟微分与拟 Fejér 单调性

设 $I$ 为有限指标集，二进制向量 $x in \{0,1\}^I$ 上的 QUBO 目标为
$ Phi_(A,b,c)(x)=x^T A x+b^T x+c. $
使 $Phi$ 在所有二进制向量上取最小值的 $x$ 称为全局二进制极小元。仿射变换 $x=(1-z)/2$ 与 $z=1-2x$ 把二进制空间与伊辛自旋空间 $\{-1,1\}^I$ 对应起来。

#theorem[QUBO 归约与存在性][
任一有限维 QUBO 都有全局二进制极小元。对二进制变量，对称空心化并把对角吸收到线性项保持极小元；正数倍缩放亦然。正权松弛等式罚项为零当且仅当 $x_i-alpha_i+s_i=0$，对 $s>=0$ 取极小得到正违反量的平方下界；QUBO 加该罚项经上述变换展开为 $Z Z$、$Z$ 与 $Z^2$ 项，在自旋向量上 $z_i^2=1$，$Z^2$ 项并入常数。独热、半热、二分指派与一元松弛罚项的非负性及零点刻画相应可行性，固定总和时互补划分的激励与罚项保持极小元。二次多重线性式有非负余项的位形式表示，其自足赋值给出部分最优性，顶对偶界是二进制目标的下界。
]

#definition[量化子空间与松弛分裂][
设 $S$ 为实赋范空间中的码字集，标度量化集为 $cal(U)(S)=\{ alpha q | alpha in bb(R), q in S \}$。对有限维内积空间中非空有限 $S$，记 $Pi_S(w)$ 为到 $cal(U)(S)$ 的最近点。符号 $m$ 位码字是各坐标满足 $q_i in bb(Z)$、$abs(q_i)<=2^(m-1)$ 的向量；这些码字的标度量化集称为量化子空间。松弛变量分裂法的泛函与更新为
$ cal(L)_(lambda,beta)(w,u)=f(w)+lambda r(u)+(beta/2) norm(u-w)^2, quad w^+=w-eta(w-u). $
]

#theorem[投影最优性与分裂收缩][
对非空有限 $S$，$Pi_S(w)$ 属于 $cal(U)(S)$ 且使距离极小；沿射线 $bb(R)q$，最优系数为 $alpha^*(w,q)=chevron.l w,q chevron.r / norm(q)^2$，并满足勾股恒等式。当 $lambda=0$、$beta>=0$ 时，$u$-子问题在 $cal(U)(S)$ 上的极小解即最近点投影，而 $w$-子问题的梯度为 $nabla f(w)+beta(w-u)$。分裂步满足
$ norm(w^+-u)^2=norm(w-u)^2-eta(2-eta)norm(w-u)^2. $
因此 $0<=eta<=2$ 时残差非增，$0<eta<2$ 且 $w!=u$ 时严格下降。
]

#definition[拟微分与下平稳性][
设 $Omega$ 为实内积空间中的开集，$Psi:Omega->bb(R)$ 在 $X in Omega$ 局部 Lipschitz 且各方向右导数存在。若非空紧凸集 $U,V$ 满足
$ Psi'(X,g)=sup_(mu in U)chevron.l mu,g chevron.r + inf_(nu in V)chevron.l nu,g chevron.r $
对所有 $g$ 成立，则称 $[U,V]$ 为 $Psi$ 在 $X$ 的拟微分。若 $-V subset.eq U$，则称 $Psi$ 在 $X$ 为下平稳。
]

#theorem[拟微分演算与最优性][
对任一拟微分 $[U,V]$，$-V subset.eq U$ 当且仅当 $Psi'(X,g)>=0$ 对所有方向成立；该条件与拟微分的选取无关，且无约束或开域局部极小点必满足它。若 $not (-V subset.eq U)$，则存在下降方向。拟微分对加法、有限和、数乘、减法、有限逐点最大值与最小值、绝对值及紧参数包络封闭；光滑函数可取 $[\{ nabla Psi(X) \},\{0\}]$，紧参数包络的下平稳性等价于活跃梯度集合的凸包包含 $0$。
]

对 $C subset.eq E$，称 $x_k$ 关于 $C$ 拟 Fejér 单调，若对每个 $z in C$ 存在非负可和序列 $epsilon_k$ 使
$ norm(x_(k+1)-z)^2<=norm(x_k-z)^2+epsilon_k. $
其弱序列聚点集记为 $Omega((x_k))$。对集值映射 $F$ 及 $y_0 in F(x_0)$，若邻域内有
$ op("dist")(x,F^(-1)(y_0))<=kappa op("dist")(y_0,F x), $
则称 $F$ 在 $x_0$ 对 $y_0$ 以常数 $kappa$ 度量次正则，最小常数即次正则模。

#theorem[拟 Fejér 收敛与平均算子][
设 $E$ 为实 Hilbert 空间且 $C$ 非空。若 $x_k$ 关于 $C$ 拟 Fejér 单调，则 $x_k$ 有界且 $norm(x_k-z)$ 对每个 $z in C$ 收敛；它弱收敛于 $C$ 中一点当且仅当全部弱序列聚点属于 $C$。对闭仿射集 $C$，沿 Fejér 单调序列到 $C$ 的最近点投影恒定，若 $x_k arrow.r.squiggly x in C$，则 $x=Pi_C(x_0)$。$alpha$-平均算子的 Krasnoselskii–Mann 迭代在 $lambda_k in [0,1/alpha]$ 且 $sum_k lambda_k(1-alpha lambda_k)=infinity$ 时弱收敛；Hilbert 空间中闭凸集的最近点投影坚定非扩张，平均、拟非扩张及严格拟非扩张算子的复合、有限凸组合与可和凸组合保持相应的非扩张性与公共不动点结论。
]

度量次正则具有闭球刻画并对常数单调；次正则模为无穷当且仅当非次正则。零映射以模零次正则，而二次映射在原点非次正则。仿射最近点投影的刚性与尾部几何收缩相结合，给出 Fejér 单调序列的线性根速率。

== 变分分析中的稳定性、次微分与高阶正则性

本节围绕分布鲁棒优化的定量稳定性与无穷维变分分析展开：先以 Kantorovich 球和 Voronoi 投影建立连续测度与有限支撑测度之间的逼近，再引入 Fréchet 可光滑重赋范与 Asplund 空间，随后讨论次微分、方向切锥、Moreau–Tikhonov 正则化以及 o-极小可定义泛函的 Kurdyka–Łojasiewicz 性质。

#definition[Kantorovich 球与 Voronoi 投影][
设 $(X,d)$ 为伪度量空间，$S subset X$，$Q_0$ 为支撑在 $S$ 上的概率测度，$r >= 0$。以 $K_r(S,Q_0)$ 记满足 $W_1(Q,Q_0) <= r$ 且支撑在 $S$ 上的概率测度 $Q$ 之集。若 $a_1,...,a_V in X$，而 $C_1,...,C_V$ 是 $S$ 关于这些中心的 Voronoi 划分，则称
$ Q^V = sum_(j=1)^V Q(C_j) delta_(a_j) $
为 $Q$ 的 Voronoi 投影。
]

#theorem[最小最大稳定化][
设 $mu$ 支撑在 $S$ 上，且 Voronoi 划分的覆盖半径为 $β$，即 $S$ 中每点到某个中心的距离不超过 $β$。则
$ W_1(mu,mu^V) <= β . $
由此，连续 Kantorovich 球中任一分布在 $W_1$ 距离 $3β$ 内可由支撑在有限中心集上的相应球中的分布逼近，反向逼近误差为 $β$。若 $Z$ 上的损失函数 $f_z$ 均 $K$-Lipschitz，则连续问题与离散问题的极小极大值之差不超过 $3 K β$。
]
#proof[
关键是将测度推送到最近中心并应用 Kantorovich–Rubinstein 对偶。覆盖半径立即给出精确的 $β$ 投影界，连续球与离散球之间的往返估计因而至多为 $3β$。对偶把期望差控制为 $K$ 倍的 $W_1$ 距离，再对最大化集合作 Hausdorff 扰动估计，便得到极小极大值的稳定性。
]

若实赋范空间存在与原有范数等价的 Fréchet 光滑范数，则称其为 Fréchet 可光滑重赋范空间；若 Banach 空间的每个可分闭子空间都有可分强对偶，则称其为 Asplund 空间。

#theorem[Kadec–Asplund 与 Asplund 判据][
可分实 Banach 空间是 Fréchet 可光滑重赋范的当且仅当其对偶可分；此性质对闭线性子空间与连续线性等价封闭。有限维实赋范空间、实内积空间以及 $1 < p < infinity$ 时的 $L^p$ 空间均可如此重赋范。每个完备的 Fréchet 可光滑重赋范空间都是 Asplund 空间，自反空间与 $L^p(mu;E)$（其中 $E$ 一致凸）亦然；但 $ell^1(NN)$ 不是 Fréchet 可光滑重赋范空间。
]
#proof[
在可分对偶情形，Kadec–Asplund 定理构造出等价的光滑范数；反之，光滑范数的对偶映射使强对偶可分。完备光滑重赋范空间的分离论证给出 Asplund 性，而 $L^p$ 情形可由一致凸性得到。最后，$ell^1(NN)$ 具有不可分的强对偶，故不能光滑重赋范。
]

在非光滑情形，Clarke 广义梯度与凸次微分给出一阶替代。凸集的法锥等于其距离函数在集内点的次微分与单位球的交；有限维中凸多面体的 Hoffman 误差界给出全局次横截性。对光滑约束系统 $g^{-1}C$，方向度量次正则性使 Bouligand 切锥满足线性化公式，并在二阶切集上给出相应表示。

对 $p>1$、$γ>0$，定义高阶 Moreau 包络
$ φ_γ^p(x) = inf_y lr( φ(y) + frac(norm(x-y)^p, p γ) ) , $
其极小点集称为高阶近端算子；在适当阈值内它水平有界、近端点存在且外半连续。凸情形 $p=2$ 即经典 Moreau–Yosida 包络。

#theorem[Moreau 包络与 Tikhonov 点][
设 $H$ 为实 Hilbert 空间，$φ$ 为正常下半连续凸泛函，$θ>0$。则 Moreau–Yosida 包络 $φ_θ$ 与 $φ$ 具有相同的全局极小点集；当该集合非空时，两者具有相同的最小范数极小点。若 $φ$ 连续且 $m$-强凸，则其全局极小点唯一存在并满足二次增长估计。对 $ε>0$，Tikhonov 点 $x_ε$ 是 $φ(y)+ε norm(y)^2 \/ 2$ 的极小点，它满足
$ -ε x_ε in ∂φ(x_ε) ; $
当 $φ=f$ 凸且可微时，此条件等价于 $nabla f(x_ε)+ε x_ε=0$。
]
#proof[
Moreau 包络与 $φ$ 有相同的全局下确界，故全局极小点集一致；严格凸惩罚的唯一投影保持最小范数选择。Tikhonov 点的一阶条件由对 $φ(y)+ε norm(y)^2 \/ 2$ 应用凸次微分和规则得到，凸可微情形即化为梯度方程。
]

最后转向有限维可定义变分分析。固定几何 o-极小结构 $D$，若扩展实泛函不取 $-infinity$ 且其图是 $D$-可定义的，则称其为 $D$-可定义泛函；其 Fréchet 次微分图仍然可定义。

#theorem[o-极小 Kurdyka–Łojasiewicz 定理][
设 $D$ 为几何 o-极小结构，$φ : RR^n -> overline(RR)$ 为 $D$-可定义泛函。则 $φ$ 在每一有限点满足局部次微分 Kurdyka–Łojasiewicz 不等式，且 $φ$ 是次微分 KL 函数。若 $D$ 为多项式有界，则 KL 剖面可取幂函数型；对数、指数以及解析幂域中的非半代数函数给出相应的典型实例。
]
#proof[
o-极小量词消去把次微分图与水平集的无穷小几何化为有限个可定义分支。对每个分支应用可定义函数的单调性引理，便得到误差与次梯度下界之间的幂关系；多项式有界性把可能指数限制为有限幂。非半代数实例来自指数与对数扩张，而整数集的指示函数不满足可定义性。
]

== 变分分析中的闭径向锥、邻近算子与次微分

设 $E$ 为实赋范空间，$S subset.eq E$，$x_0 in E$。

#definition[闭径向锥][闭径向锥定义为非负径向位移集合的闭包：
$ cal(R)(S; x_0) = "cl" lr(\{ c(y - x_0) | c >= 0, y in S \}) . $
它总是闭集，对集合包含单调且对非负伸缩齐次，并在 $S$ 与 $x_0$ 同时平移时不变；当且仅当 $S$ 非空时 $0 in cal(R)(S; x_0)$。]

当 $S$ 凸且 $x_0 in S$ 时，上述锥与 Bouligand 切锥 $T_B(S; x_0)$ 一致；一般情形只有 $T_B(S; x_0) subset.eq cal(R)(S; x_0)$。对广义实值函数 $f$，其径向上图导数由
$ f'_r(x_0; h) = op("inf") \{ y | (h, y) in cal(R)(op("epi") f; (x_0, f(x_0))) \} $
给出；其上图闭，方向函数下半连续，且 $x_0$ 为全局极小点当且仅当 $f'_r(x_0; h) >= 0$ 对所有 $h$ 成立。

#definition[外二阶切集][在 $x$ 处沿 $u$ 的外二阶切集为
$ T^2(S; x, u) = lr(\{ v | exists (t_k) (w_k), t_k > 0 and t_k -> 0 and w_k -> v and x + t_k u + 1/2 t_k^2 w_k in S \}) . $
它闭，且若非空则 $u in T_B(S; x)$；零方向满足 $T^2(S; x, 0) = T_B(S; x)$，并对 $u$ 的非负伸缩呈平方齐次。]

#theorem[多面体二阶切集][设 $P = lr(\{ y | forall i, L_i y <= b_i \})$ 为实赋范空间中的多面体，$x in P$。则对每个方向 $u$，
$ T^2(P; x, u) = T_B(lr(T_B(P; x)); u) , $
且内、外二阶切集相等；换言之，在 $L_i x = b_i$ 且 $L_i u = 0$ 的主动约束上，切向量 $v$ 恰须满足 $L_i v <= 0$。]

其要点是把零阶与一阶主动项分开：一阶项决定 $T_B(P; x)$，二阶项只在 $L_i u = 0$ 的约束上继续起作用；反过来沿线性化多面体的方向拼接即可得到所需抛物曲线。

在实 Hilbert 空间 $H$ 中，对广义实值函数 $phi$ 定义 Moreau–Yosida 包络与预解集
$ e_tau phi(x) = op("inf")_z lr( phi(z) + 1/(2tau) norm(z - x)^2 ) ,$
$ J_tau phi(x) = op("argmin")_z lr( phi(z) + 1/(2tau) norm(z - x)^2 ) . $
当 $J_tau phi(x)$ 为单点集时，记其元素为 $op("prox")_(tau phi)(x)$。

#theorem[Moreau–Yosida 正则性][若 $phi$ 为真、下半连续、凸函数且 $tau > 0$，则 $J_tau phi(x)$ 为单点，$e_tau phi$ 在每点 Fréchet 可微，且
$ "grad" e_tau phi(x) = 1/tau lr(x - op("prox")_(tau phi)(x)) ; $
该梯度 $tau^(-1)$-Lipschitz，并成立 Moreau 分解与包络恒等式
$ J_tau phi(x) + tau J_(1/tau) phi^star(x/tau) = x ,$
$ e_tau phi(x) + e_(1/tau) phi^star(x/tau) = (norm(x)^2)/(2tau) . $
更一般地，对 $rho$-凸、下半连续的 $phi$，只要 $1 + rho tau > 0$，邻近点仍唯一，邻近映射的 Lipschitz 常数为 $(1 + rho tau)^(-1)$，而包络梯度公式不变。]

#proof[唯一性来自二次泛函的严格凸性；一阶最优条件 $tau^(-1)(x - p) in partial phi(p)$ 给出预解集的次微分刻画，与共轭次微分互换即得 Moreau 分解。对包络作差分并利用邻近算子的非扩张性，得到梯度公式及 Lipschitz 界；$rho$-凸情形把 $phi - (rho/2) norm(dot)^2$ 化为凸函数，并吸收因子 $1 + rho tau$。]

对集值映射 $K : H -> cal(P)(H)$ 与算子 $A : H -> H$，拟变分不等式要求 $x in K(x)$ 且 $chevron.l A(x), y - x chevron.r >= 0$ 对所有 $y in K(x)$ 成立。若 $K(x)$ 非空闭凸，令 $T_gamma(x) = P_(K(x))(x - gamma A(x))$，则 Noor 刻画表明 $x$ 为解当且仅当 $x = T_gamma(x)$。当 $A$ 为 $mu$-强单调且 $L$-Lipschitz、投影关于参数 Lipschitz 常数为 $lambda$ 时，条件
$ lambda + sqrt(1 - mu^2/L^2) < 1 $
保证唯一可解；步长满足
$ abs(gamma - mu/L^2) < sqrt(mu^2 - L^2 lambda(2 - lambda))/L^2 $
时，$T_gamma$ 为严格压缩。相邻的次微分机制还给出可分离函数的坐标分解、二阶次微分的强凸下界与强度量正则性、邻近正则集上度量投影的局部唯一性，以及 Robinson–Ursescu 度量正则性和图收敛与 Painlevé–Kuratowski 集合收敛的等价。

#theorem[半代数 KL 定理][设 $phi : bb(R)^n -> overline(bb(R))$ 不取 $-infinity$，且其图像 $lr(\{ (x, t) | phi(x) = t \})$ 为半代数集。则 $phi$ 在每个有限点满足幂型次微分 Kurdyka–Łojasiewicz 不等式，因而是次微分 KL 函数；半代数性对求和、线性拉回与半代数指标封闭。进一步，与 $abs(w)^q$（$q > 1$）的可分离幂扰动保持该性质，而收缩因子趋于 $0$ 的递归非精确包络保持求和性。]

== 线性规划对偶与运输问题

设 $K$ 为线性有序域。给定 $m times n$ 矩阵 $A$ 以及 $b in K^m$、$c in K^n$，标准形线性规划及其对偶为
$ op("min") lr(\{ c^T x | A x = b, x >= 0 \}), quad op("max") lr(\{ b^T y | A^T y <= c \}), $
其中向量不等式按分量理解。删去 $x >= 0$ 并将等式改为 $A x >= b$，便得到符号自由变量形式；其对偶要求 $A^T y = c$、$y >= 0$。在变量非负的不等式形式中，原、对偶可行域分别由 $A x >= b, x >= 0$ 与 $A^T y <= c, y >= 0$ 给出。

#theorem[Tucker 斜对称对偶定理][
设 $M$ 为 $n times n$ 斜对称矩阵，即 $M^T = -M$。则存在 $x in K^n$ 使
$ M x >= 0, quad x >= 0, quad x + M x > 0. $
此外，若某坐标满足 $(x + M x)_i > 0$，则 $x_i > 0$ 与 $(M x)_i > 0$ 恰有一个成立。
]
#proof[
关键恒等式为 $x^T M x = 0$。当 $x$ 与 $M x$ 均分量非负时，由 $x^T M x = sum_i x_i (M x)_i$ 可知每个乘积均为零，从而得到坐标正交性；结合 $(x + M x)_i > 0$ 即得严格互补性。存在性由逐坐标的 Tucker 引理递推得到。
]

齐次化后，同一原理给出齐次择一定理：对任意矩阵 $A$，存在 $x >= 0$ 与 $u >= 0$，使 $A x = 0$、$A^T u >= 0$ 且 $x + A^T u > 0$。这一结论是整个强对偶理论的分离基础。

#theorem[强对偶][
在任意线性有序域上，若标准形原问题可行且 $c^T x$ 在所有原可行点上有下界，则原问题与对偶问题均有最优解，且
$ op("min") c^T x = op("max") b^T y. $
更强地，任一原始最优 $x$ 都可与一个对偶可行 $y$ 配对使 $b^T y = c^T x$，反之亦然；可行点满足零间隙当且仅当它为最优。
]
#proof[
弱对偶由恒等式 $c^T x - b^T y = (c - A^T y)^T x >= 0$ 得到。若目标有下界而对偶目标不能达到该下界，将可行系统齐次化并应用 Tucker 择一，所得分离向量正是一个对偶可行向量，进而导出矛盾。目标值的配对及零间隙刻画由同一分离过程套用得到。
]

对不等式形式，精确间隙恒等式
$ c^T x - b^T y = (c - A^T y)^T x + y^T (A x - b) $
立即给出弱对偶与互补松弛判据。符号自由变量形式只将对偶等式改为 $A^T y = c$，在仅假设原问题可行且目标下方有界时，强对偶仍成立。

平衡运输问题是对偶结构的典型实例。对有限指标集 $I,J$ 及非负供给 $s_i$、需求 $d_j$，若总供给等于总需求，则运输多面体为
$ cal(P)(s,d) = lr(\{ P >= 0 | sum_j P_(i j) = s_i, sum_i P_(i j) = d_j \}); $
线性费用为 $sum_(i in I) sum_(j in J) c_(i j) P_(i j)$，对偶势 $(u,v)$ 满足 $u_i + v_j <= c_(i j)$。其约束矩阵每列在源端与汇端各有一个非零项，称为运输关联矩阵。

#theorem[运输多面体的整性][
对任意实费用矩阵与平衡的非负边际，运输原、对偶问题均达到最优且最优值相等；互补松弛条件为 $P_(i j) (u_i + v_j - c_(i j)) = 0$。运输关联矩阵全幺模；当边际为整数时，多面体的每个极点都是整数矩阵，整数包等于多面体本身，故对任意实费用均存在整数最优运输方案。
]

当费用满足 $c_(i j)+c_(i_2 j_2) <= c_(i j_2)+c_(i_2 j)$（$i < i_2$，$j < j_2$）时称为 Monge 矩阵。它与乘积格上的次模性等价，有限矩阵只需检查相邻 $2 times 2$ 子式。

最后考虑字典序二级规划：先最小化 $c^T x$，再在所有原始最优解中最小化次级目标 $d^T x$。强对偶把二级最优性转述为合并规划的存在性条件。

#theorem[二级规划与参数连续性][
在任意线性有序域上，$x$ 为二级原最优解当且仅当存在 $p$ 使 $x$ 原可行、$A^T p <= c$、$c^T x - b^T p <= 0$，且 $(x,p)$ 在所有此类点中最小化 $d^T x$；该合并规划的对偶在有序交换环上满足弱对偶，并具有把可逆子阵与原问题列基相联系的基包含性质。对由有限线性不等式给出的有界实多面体及两个线性目标，其二级最优值是参数区域上的连续分段仿射函数。
]

== 非凸稀疏近端算子

非凸 $ell_q$ 型惩罚在 $q in[0,1)$ 时虽失去凸性，但其标量近端问题仍具有闭式全局解，并且该解可通过径向约化与逐项分解推广到向量和矩阵。

#definition[标量近端问题][
设 $lambda >= 0$、$0 <= q < 1$，定义非凸稀疏惩罚
$ phi_q(x) = cases(0 & x = 0, abs(x)^q & x != 0) . $
当 $lambda > 0$ 时，再令
$ c(lambda,q) = (2 lambda (1-q))^(1/(2-q)), quad kappa(lambda,q) = (2-q) lambda^(1/(2-q)) (2(1-q))^((1-q)/(q-2)) . $
其中 $c(lambda,q)$ 是临界跳跃幅度，$kappa(lambda,q)$ 是区分零分支与活跃分支的阈值。对 $a in RR$，定义目标函数与全局极小点集
$ J_(lambda,q,a)(x) = lambda phi_q(x) + 1/2 (x-a)^2, quad P_(lambda,q)(a) = lr(\{ x in RR | J_(lambda,q,a)(x) = inf_(y in RR) J_(lambda,q,a)(y) \}) . $
]

#theorem[标量闭式刻画][
对 $lambda >= 0$、$0 <= q < 1$，集合 $P_(lambda,q)(a)$ 非空。若 $lambda > 0$，则对每个 $a$，方程
$ x - a + lambda q x^(q-1) = 0 $
在区间 $x > c(lambda,q)$ 内至多有一个解；当 $abs(a) > kappa(lambda,q)$ 时该解存在且唯一，记作 $pi.alt_(lambda,q)(a)$。此时
$ P_(lambda,q)(a) = cases(
  lr(\{0\}) & abs(a) < kappa(lambda,q),
  lr(\{0, op("sgn")(a) c(lambda,q)\}) & abs(a) = kappa(lambda,q),
  lr(\{ op("sgn")(a) pi.alt_(lambda,q)(abs(a)) \}) & abs(a) > kappa(lambda,q)
) . $
]

#proof[
由对称性只需考虑 $a >= 0$。目标函数在无穷远处二次增长且下方有界，故全局极小点存在；非零极小点必满足所列驻点方程。函数 $g(x) = x + lambda q x^(q-1)$ 在 $(c(lambda,q),infinity)$ 上严格递增，因而给出唯一大根 $pi.alt_(lambda,q)(a)$。再比较正分支与 $0$ 处的函数值：对 $x > 0$，等式 $J_(lambda,q,a)(x) = J_(lambda,q,a)(0)$ 等价于
$ a = x/2 + lambda x^(q-1), $
其右端在 $x = c(lambda,q)$ 处取最小值 $kappa(lambda,q)$。因此 $abs(a) < kappa$ 时零为唯一极小点，等于阈值时零与 $op("sgn")(a)c$ 并列，超过阈值时唯一大根为全局极小点。
]

对实内积空间 $H$ 中的向量 $b$ 及 $rho > 0$、$0 <= p < 1$，考虑径向目标
$ F_(rho,p,b)(v) = rho phi_p(norm(v)) + 1/2 norm(v-b)^2, quad v in H, $
并记其全局极小点集为 $M_(rho,p)(b)$。

#theorem[径向约化][
设 $rho > 0$、$0 <= p < 1$、$b in H$。则 $v in M_(rho,p)(b)$ 当且仅当 $r = norm(v) in P_(rho,p)(norm(b))$，并且当 $b != 0$ 时
$ v = frac(r, norm(b)) b, $
而当 $b = 0$ 时 $v = 0$。
]

事实上，固定 $norm(v)=r$ 后，目标中只有内积 $lr(chevron.l v, b chevron.r)$ 随方向变化，其在 $v$ 与 $b$ 同向时达到最大。对矩阵 $A in bb(R)^(m times n)$，记 $A_i$ 为其第 $i$ 行，定义逐项与逐行惩罚
$ E_q(A) = sum_(i=1)^m sum_(j=1)^n phi_q(A_(i j)), quad R_p(A) = sum_(i=1)^m phi_p(norm(A_i)) . $
显然 $E_0$ 是非零元素个数，$R_0$ 是非零行数，而 $R_1$ 是各行欧氏范数之和。

#theorem[矩阵可分近端最优性][
设 $eta > 0$、$0 <= q < 1$。若 $U_(i j) in P_(eta,q)(A_(i j))$ 对所有指标成立，则 $U$ 是目标 $W |-> eta E_q(W) + 1/2 norm(W-A)_F^2$ 的全局极小点。又设 $rho > 0$、$0 <= p < 1$，且对每一行 $r_i in P_(rho,p)(norm(B_i))$；令
$ U_i = cases(frac(r_i, norm(B_i)) B_i & B_i != 0, 0 & B_i = 0) . $
则 $U$ 是目标 $W |-> rho R_p(W) + 1/2 norm(W-B)_F^2$ 的全局极小点。
]

#proof[
逐项目标是各标量近端目标之和，故最小值可逐元素取得，第一段直接由标量闭式刻画得到。逐行目标在行与行之间分离，而每一行上的问题正是向量径向问题，应用径向约化即得第二段的行公式。
]

当 $q=0$ 时，$phi_0$ 是非零指示函数，且 $c(lambda,0)=kappa(lambda,0)=sqrt(2lambda)$，上述公式化为硬阈值规则：$abs(a)<sqrt(2lambda)$ 时极小点为 $0$，$abs(a)=sqrt(2lambda)$ 时 $0$ 与 $a$ 同时为极小点，$abs(a)>sqrt(2lambda)$ 时极小点为 $a$。当 $lambda=1$、$q=1/2$ 时，阈值为 $3/2$，跳跃幅度为 $1$，故在临界点 $a=3/2$ 处 $0$ 与 $1$ 同时为极小点，此即半阈值现象。

条件 $lambda>0$ 与 $q<1$ 均不可省略：若 $lambda=-1$、$q=0$、$a=0$，则 $(0,1]$ 上的函数值趋于 $-1$ 却达不到，近端集为空；若 $q=1$、$lambda=1$，则退化为通常的软阈值规则，在 $a=1$ 时唯一极小点为 $0$，而在 $a=2$ 时唯一极小点为 $1$，与 $q<1$ 时的阈值结构不同。

== 消失约束规划的约束规范与强平稳性

设可行集为 $C$ 的非线性规划在一点处比较 Bouligand 切锥与线性化可行锥，是建立一阶必要条件的常用途径。

#definition[Guignard 约束规范][
设 $P$ 为实内积空间上的非线性规划，目标为 $f$，等式约束为 $g_i(x)=0$，不等式约束为 $h_j(x)>=0$，可行集为 $C$。以 $T_C(x)$ 表示 $C$ 在 $x$ 的 Bouligand 切锥，$L_P(x)$ 表示 $P$ 的线性化可行锥，并以 $N(K)$ 表示锥 $K$ 的极锥。若 $x in C$ 且
$ N(T_C(x))=N(L_P(x)), $
则称 $P$ 在 $x$ 满足 Guignard 约束规范。
]

该条件要求切锥与线性化锥具有相同的极锥；因此 Abadie 条件（两锥相等）推出它。在完备实内积空间、约束有限且约束具有相应可微性时，MFCQ 也推出它。

#theorem[Guignard 一阶必要条件][
设 $x$ 是上述规划的局部极小点，$f$ 在 $x$ 可微，且规划在 $x$ 满足 Guignard 约束规范。则对每个 $d in L_P(x)$ 都有
$ nabla f(x) dot d >= 0. $
若空间完备、约束有限且约束充分可微，则 $x$ 还存在 KKT 乘子，即存在非负的不等式乘子，在活动不等式上满足互补条件，并与等式乘子一起给出驻点方程。
]

消失约束规划可看作上述框架的特殊对象。

#definition[消失约束规划][
设 $E$ 为实内积空间，指标集为 $I,J,K$。消失约束规划形如
$ op("min") f(x) quad "s.t." quad g_i(x)=0, quad h_j(x)>=0, quad G_k(x)>=0, quad H_k(x)G_k(x)>=0. $
称 $x$ 可行，若上述关系全部成立。这里 $G_k$ 称为控制函数，$H_k$ 称为消失函数。把 $G_k>=0$ 与 $H_k G_k>=0$ 视为额外的不等式约束，便得到通常的非线性规划重构，且可行集不变。

在可行点处，按 $(G_k(x),H_k(x))$ 的零、正、负状态可将 $K$ 分为五类
$ I_(00), quad I_(0+), quad I_(0-), quad I_(+0), quad I_(++), $
分别对应 $(0,0)$、$(0,>0)$、$(0,<0)$、$(>0,0)$ 与 $(>0,>0)$。可行点不会出现 $(>0,<0)$，并且 $G_k(x)>0$ 必有 $H_k(x)>=0$。若 $k in I_(00)$ 且 $G_k,H_k$ 在 $x$ 可微，则乘积 $H_k G_k$ 在 $x$ 的导数为零，因而标准非线性规划重构在该点必违反 MFCQ。
]

消失乘积条件还可完全解除为互补松弛形式。

#theorem[Achtziger–Kanzow 松弛等价][
对实数 $G,H$，条件 $H>=0$ 与 $G H>=0$ 等价于存在 $theta>=0$ 使得
$ G+theta>=0, quad H theta=0. $
于是 $x$ 是消失约束规划的可行点，当且仅当等式约束、标准不等式和 $G_k(x)>=0$ 成立，并且存在函数 $theta_k>=0$ 满足 $H_k(x)+theta_k>=0$ 与 $G_k(x)theta_k=0$。
]

记 $L_("VC")(x)$ 为由等式、活动标准不等式以及 $G_k$、$H_k G_k$ 的线性化所确定的消失约束线性化锥。在相应函数可微时，它与标准重构的线性化锥一致，并且包含可行集的 Bouligand 切锥。将 Guignard 条件中的 $L_P(x)$ 换成 $L_("VC")(x)$，即得 MPVC 的 Guignard 约束规范；当 $G_k,H_k$ 在 $x$ 可微时，它等价于标准重构的 Guignard 条件。

#definition[强平稳性][
记消失约束规划的拉格朗日函数为
$ L(x,y,mu,eta^G,eta^H)=f(x)+sum_(i in I)y_i g_i(x)-sum_(j in J)mu_j h_j(x)+sum_(k in K)eta_k^G G_k(x)+sum_(k in K)eta_k^H H_k(x). $
在可行点 $x$，称乘子满足强平稳符号条件，若 $mu_j>=0$、$mu_j h_j(x)=0$，且 $eta^G,eta^H$ 在五类指标上满足由约束活动性规定的消失与互补符号条件；这些条件特别保证 $L(x,y,mu,eta^G,eta^H)=f(x)$。若进一步有 $nabla_x L(x,y,mu,eta^G,eta^H)=0$，则称 $x$ 为强平稳点。相对于集合 $C$ 的强平稳性则要求 $x in C$、$x$ 可行，并将最后的等式替换为
$ -nabla_x L(x,y,mu,eta^G,eta^H) in N(T_C(x)). $
]

#theorem[强平稳性的必要与充分][
设 $x$ 是消失约束规划的局部极小点，目标与约束在 $x$ 可微，且 $x$ 满足 MPVC 的 Guignard 约束规范；当 $G_k,H_k$ 可微时，也可改用标准重构的 Guignard 规范。则 $x$ 存在强平稳乘子。反过来，若 $x$ 相对于 $C$ 强平稳，拉格朗日函数在 $C$ 的某邻域内凸且在 $x$ 可微，并满足相应的退化指标为空的条件，则 $x$ 是 $C$ 与可行集交上的局部极小点；当 $I_(0-)=emptyset$、$I_(+0)=emptyset$ 且凸性在整个 $C$ 上成立时，$x$ 是全局极小点。
]

例如在 $bb(R)^2$ 上考察
$ op("min") \{ y_0+y_1^2 mid y_0>=0, y_1 y_0>=0 \}. $
原点 $(0,0)$ 是双活跃的全局极小点，违反 MFCQ 与 LICQ，但满足 MPVC 的 Guignard 条件并具有强平稳乘子。把目标改成 $-y_0+y_1^2$ 时，原点仍可行却不再是极小点，也不存在强平稳乘子；点 $(0,1)$ 的控制函数为零而消失函数为正，同样给出可行但非极小、且不满足强平稳性的例子。这些例子说明强平稳性恰好捕捉了双活跃与退化控制情形中的关键一阶障碍。

== 稀疏多项式优化与最速下降的收敛理论

设 $iota$ 为有限非空指标集，$R >= 0$。缩放单纯形
$ Delta_iota(R) = lr(\{ x in bb(R)^iota | x_i >= 0, sum_i x_i = R \}) $
在 $R=1$ 时即概率分布集，且对任意 $R$ 为凸集。次数不超过 $d$（无常数项）的多项式可写为各次齐次张量形式之和。对称化张量不改变对角多项式值；将低次项乘以 $lr((sum_i x_i) / R)^(d-m)$ 可齐次化为 $d$ 次形式，在 $R != 0$ 时保持 $Delta_iota(R)$ 上的函数值。

#theorem[缩放单纯形上的多项式最小值][
设 $P(x)=sum_(m=1)^d T_m(x, dots, x)$ 为 $bb(R)^iota$ 上次数不超过 $d$ 的多项式。将它对称化并按 $R$ 齐次化，所得 $d$ 次对称张量形式在 $Delta_iota(R)$ 上与 $P$ 相同。特别地，当 $R >= 0$ 时，$P$ 在 $Delta_iota(R)$ 上取得全局最小值。
]
#proof[
对称化是对多指标作平均，故在对角代入 $x, dots, x$ 时值不变；齐次化利用 $sum_i x_i = R$ 把低次项补为 $d$ 次。缩放单纯形是紧集，连续函数由 Weierstrass 定理取得最小值。
]

令 $S_omega(r) = op("sgn")(r) op("max")(abs(r) - omega, 0)$ 为软阈值。对 $a in bb(R)^iota$，考虑 $L_a(x)=chevron.l a, x chevron.r - omega norm(x)_1$。

#theorem[球面软阈值最优性][
设 $omega >= 0$，$a in bb(R)^iota$。若 $S_omega(a) != 0$，则 $L_a$ 在欧氏单位球面上的最大点为 $S_omega(a) / norm(S_omega(a))_2$；若 $S_omega(a)=0$，则最大值在某个坐标方向取得。进一步，对任意满足 $norm(x)_2=1$ 的 $x$，有 $1 - omega sqrt(abs(iota)) <= norm(S_omega(x))_2$。
]
#proof[
关键是软阈值的逐坐标变分不等式：它给出一维近端问题的上界，等号由 Cauchy–Schwarz 刻画。若 $S_omega(a) != 0$，上界在 $x$ 平行于 $S_omega(a)$ 时取到；死区情形逐坐标均非正，取绝对值最大的坐标方向即可。
]

软阈值能量 $E_omega(x)=sum_i lr(op("max")(abs(x_i)-omega, 0))^2$ 在单位球面上的最小值，在 $0 <= omega <= 1 / sqrt(abs(iota))$ 时由均匀单位向量达到，在 $omega >= 1 / sqrt(abs(iota))$ 时为零。

#proposition[精确最速下降与循环最速下降][
设 $A$ 为实对称正定矩阵，$q(x)=frac(1,2) x^T A x - c^T x$。其唯一极小点为 $x_"min" = A^(-1) c$。对非零梯度 $g=A x-c$，精确步长
$ alpha(g)=frac(g^T g, g^T A g) $
使
$ q(x-alpha g)=q(x)-frac((g^T g)^2, 2 g^T A g), quad (g-alpha A g)^T g = 0. $
以周期 $m$ 运行时，在每个周期边界重算步长并在周期内复用，则梯度满足 $g_(k+1)=(I-alpha_k A)g_k$。
]
#proof[
沿射线把 $q(x-alpha g)$ 写成 $alpha$ 的二次函数，顶点给出精确步长，代入即得减少量；正交性来自二次函数在极小点导数为零。循环最速下降的递推由 $g(x-alpha g)=g(x)-alpha A g$ 逐步迭代得到。
]

对迭代序列 $\{x_k\}$，定义根收敛因子
$ R_1(\{x_k\}, x_"min") = op("limsup")_(k -> infinity) norm(x_k - x_"min")^(1/k) in [0, infinity]. $
$R_1=0$ 为 $R$-超线性，$0<R_1<1$ 为严格 $R$-线性。因子小于 $1$ 等价于存在几何包络 $norm(x_k-x_"min") <= C mu^k$（$0<mu<1$），而 $R_1=0$ 等价于对任意 $r>0$ 最终有 $norm(x_k-x_"min") <= r^k$。$Q$-线性收敛蕴含 $R_1<1$；$R$-超线性与严格 $R$-线性互斥。若误差满足 $m$ 步缩放 $e_(k+m)=q e_k$，则根因子为 $q^(1/m)$。

在 $A=op("diag")(2)$、$c=(6)$、$x_0=0$ 的一维基准中，一次迭代即到达 $x_"min"=(3)$，根收敛因子为 $0$；在 $A=op("diag")(1,3)$、$c=0$、$x_0=(1,1/3)$ 的二维基准中，对任意周期长度 $m >= 1$ 有 $norm(x_k-x_"min")_2=(sqrt(10)/3)2^(-k)$，根收敛因子恰为 $1/2$，呈严格 $R$-线性收敛但非超线性。一般若 $0<lambda_"min" <= lambda_"max"$ 给出 $A$ 的 Rayleigh 商界，令 $kappa=lambda_"max"/lambda_"min"$，则一步最速下降的目标误差收缩为 $(1-frac(2,kappa+1))^2$，$k$ 步后为该因子的 $k$ 次幂；该估计由 Kantorovich 不等式得到，且在二维对角基准上取等号。

对字典矩阵 $A$，定义 $mu(M)=op("max")_(i != j) abs(M_(i j))$ 及
$ tilde(mu)(A)=op("inf") lr(\{ mu(W A) | (W A)_(i i)=1 \}). $
当 $A$ 的列均为单位范数时，$A^T$ 是可行矩阵，故 $tilde(mu)(A) <= mu(A^T A)$，且该下确界由某个单位对角左拟逆 $W$ 达到。若 $(W A)_(i i)=1$ 且非对角元绝对值不超过 $mu$，则 $I-alpha W A$ 在任意有限支撑上给出显式的坐标和收缩界。

#theorem[Tikhonov 加权 Lasso 的 ISTA 收敛][
设
$ F(z)=frac(1,2) norm(y-A z)_2^2 + frac(kappa,2) norm(W z-d)_2^2 + sum_i w_i abs(z_i), $
其中 $kappa >= 0$，$w_i >= 0$。令 $nabla f(z)=A^T(A z-y)+kappa W^T(W z-d)$，并令 $T_t(z)=S_(t w)(z-t nabla f(z))$，其中软阈值逐坐标作用。若 $t>0$，则 $z$ 为全局极小点当且仅当 $T_t(z)=z$。若 $0<t<2/(norm(A)_F^2+kappa norm(W)_F^2)$ 且 $F$ 存在全局极小点，则从任意初值出发的 ISTA 迭代收敛到极小点。
]
#proof[
固定点方程正是 $F$ 的近端一阶最优性条件。Frobenius 范数估计给出平滑部分的二次上界；当 $t$ 小于阈值的倒数关系时，该上界保证每步目标值下降，结合极小点存在得到收敛。
]

#theorem[加权 Lasso 的 KKT 筛选与对角恢复][
对 $F_0(z)=frac(1,2) norm(y-A z)_2^2 + sum_j w_j abs(z_j)$（$w_j >= 0$），设 $hat z$ 为全局极小点，令 $r=A^T(y-A hat z)$。若 $hat z_j=0$，则 $abs(r_j) <= w_j$；若 $hat z_j != 0$，则 $r_j=w_j op("sgn")(hat z_j)$。因此 $abs(r_j)<w_j$ 必推出 $hat z_j=0$。若 $A^T A=op("diag")(d)$ 且 $d_j>0$，则唯一极小点由 $hat z_j=S_(w_j)((A^T y)_j)/d_j$ 给出。又若真实信号 $z$ 在 $S$ 外为零，对 $j in.not S$ 有 $abs((A^T eta)_j) <= w_j$，对 $j in S$ 有 $w_j+abs((A^T eta)_j)<d_j abs(z_j)$，则极小点恰在 $S$ 上非零并保持符号。
]
#proof[
KKT 条件来自 $ell_1$ 项的次微分 $w_j partial abs(z_j)$，严格不等式排除活跃坐标。对角 Gram 情形逐坐标解一维软阈值问题，唯一性由 $d_j>0$ 得到。恢复条件比较信号项与噪声项，严格不等式保证支撑与符号不变。
]

最后，令 $s_p(x)=abs(x)^p op("sgn")(x)$ 为符号幂。

#theorem[有限时间 Lyapunov 比较][
设 $V$ 在 $[t_0, infinity)$ 上非负且局部绝对连续，$alpha,beta>0$，$0<q<1$。若几乎处处有
$ V'(t) <= -alpha V(t)-beta V(t)^q, $
则 $V$ 在有限时间灭绝，灭绝时间由
$ frac(1,alpha(1-q)) op("log") lr(1+frac(alpha,beta) V(t_0)^(1-q)) $
控制。在非奇异终端滑模流形上，关系 $z_1+frac(1,beta) s_gamma(dot(z_1))=0$ 几乎处处给出 $dot(z_1)=-beta^(1/gamma) s_(1/gamma)(z_1)$，从而同样有限时间到达。
]
#proof[
令 $W=V^(1-q)$，链式法则把微分不等式化为 Bernoulli 比较方程，积分即得有限时间灭绝。终端滑模情形代入符号幂的逆关系，得到相同结构的一维比较方程。
]

== 邻近正则集与邻近凸泛函

设 $H$ 为实内积空间。对 $S subset H$ 与 $x in H$，引入邻近法锥如下。

#definition[邻近法锥][
当 $x in S$ 时，定义
$ cal(N)^P(S; x) = lr(\{ v in H | exists sigma >= 0, forall y in S, chevron.l v, y - x chevron.r <= sigma norm(y-x)^2 \}) . $
当 $x in.not S$ 时，规定 $cal(N)^P(S; x) = emptyset$。
]

$v in cal(N)^P(S; x)$ 等价于存在 $tau > 0$，使得 $x$ 是 $x + tau v$ 到 $S$ 的最近点。邻近法锥对非负数乘与向量加法封闭，因而是凸锥；对任意度规投影点 $p$，总有 $x-p in cal(N)^P(S; p)$。它含于 Fréchet 法锥与极限法锥，并在 $S$ 凸时与通常的凸法锥重合。若闭球紧致，则局部闭点处的极限法锥等于沿 $S$ 中收敛序列的邻近法锥极限；特别地，该点为内点当且仅当极限法锥为 $\{0\}$。例如两条正交直线之并的原点，其邻近法锥为 $\{0\}$，而极限法锥严格更大。

#definition[一致邻近正则性][
设 $S subset H$ 闭且 $0 < rho <= infinity$。称 $S$ 为一致 $rho$-邻近正则，若对任意 $x,y in S$ 与 $zeta in cal(N)^P(S; x)$，有
$ chevron.l zeta, y - x chevron.r <= frac(rho^(-1), 2) norm(zeta) norm(y-x)^2 . $
]

记 $cal(N)^P_1(S; x) = cal(N)^P(S; x) inter overline(B)(0,1)$ 为截断邻近法映射。对 $x,y in S$，$u in cal(N)^P_1(S; x)$ 与 $v in cal(N)^P_1(S; y)$，称该映射为 $lambda$-次单调，若
$ chevron.l u-v, x-y chevron.r >= -lambda norm(x-y)^2 . $
下述等价刻画把几何正则性化归为单调性。

#theorem[截断邻近法映射等价][
设 $H$ 完备，$S subset H$ 闭且 $0 < rho <= infinity$。则 $S$ 一致 $rho$-邻近正则，当且仅当 $cal(N)^P_1(S;dot.op)$ 为 $rho^(-1)$-次单调。
]

#proof[
必要性由一致邻近正则不等式分别作用于 $x,y$ 并相减得到。充分性先沿截断法向量的射线传播，得到集合沿法向的二次支撑估计，再令截断半径放大，即还原定义中的不等式。
]

相应结论对闭凸集与截断半径给出完整分类：每个闭凸集对任意 $0<rho<=infinity$ 都一致 $rho$-邻近正则，而在完备空间中，一致 $infinity$-邻近正则恰与凸性等价。平面中闭球外部的临界半径为 $r$，而 $2r$ 已不再成立；平面尖角集则对任何 $rho$ 都不一致邻近正则。

#theorem[管状唯一投影][
设 $H$ 完备，$S subset H$ 非空闭且 $0 < rho <= infinity$，并假定 $cal(N)^P_1(S;dot.op)$ 为 $rho^(-1)$-次单调。若 $"dist"(w,S) < rho$，则 $w$ 在 $S$ 中有唯一最近点 $p$，且 $w-p in cal(N)^P(S; p)$。此外，$S$ 的最近点投影在管状邻域 $\{w | "dist"(w,S) <= theta\}$（$theta < rho$）上 Lipschitz，且 $w |-> "dist"(w,S)^2$ 在该管状邻域内 Fréchet 可微。上述结论特别适用于非空一致 $rho$-邻近正则集。
]

#proof[
存在性来自 Borwein--Preiss 二次变分原理所给出的近似临界点，再利用截断法映射的次单调性控制法向增长。唯一性、Lipschitz 估计及剩余向量属于邻近法锥，均由两点余强制性估计与最近点最优性得到。
]

下面转向扩展实值泛函。对 $beta > 0$，记约束 Moreau--Yosida 预解集
$ J_beta(h+delta_K)(z) = op("argmin")_(y in K) lr(\{ h(y) + frac(norm(y-z)^2, 2 beta) \}) . $

#definition[邻近凸性][
设 $h$ 为 $H$ 上的扩展实值函数，$K,S subset H$。若存在 $alpha > 0$，使得对每个 $z in S$ 预解集非空，且对任意 $p in J_beta(h+delta_K)(z)$ 与 $x in K$，有
$ h(p) <= h(x) + frac(alpha, beta) chevron.l z-p, p-x chevron.r , $
则称 $h$ 在步长 $beta$ 下关于锚集 $S$ 邻近凸。若此性质对 $S=K$ 成立，并且 $K$ 闭、$h$ 为真正泛函且 $K inter op("dom") h$ 非空，则称 $h$ 在 $K$ 上步长 $beta$ 邻近凸。
]

#theorem[预解算子与三点下降][
若 $h$ 以模数 $alpha$ 关于 $S$ 邻近凸，则对 $z in S$，预解集为单点，记为 $p=op("prox")_(beta h)(z)$。该算子满足
$ norm(p_1-p_2)^2 <= chevron.l p_1-p_2, z_1-z_2 chevron.r , quad z_1,z_2 in S , $
即在其锚集上 firm nonexpansive；并有次微分包含
$ frac(alpha, beta)(z-p) in partial lr(h+delta_K)(p) . $
若 $x in K$ 且 $h(x) != infinity$，则三点下降不等式成立：
$ h(p)-h(x) <= frac(alpha, 2 beta) lr(norm(z-x)^2 - norm(p-x)^2 - norm(z-p)^2) . $
]

#proof[
约束预解集的最优性条件给出 Moreau--Yosida 次微分关系，结合邻近凸不等式得到所述包含。对 $z_1,z_2$ 的邻近凸不等式交换次序并相加，交叉项消去即得 firm nonexpansiveness。将 $x$ 直接代入邻近凸不等式并用内积恒等式展开，即化为三点下降。
]

在闭球紧致的实赋范空间中，若 $h$ 在闭集 $K$ 上下半连续，具有非空有效域，且沿线段满足带正模数 $gamma$ 的强拟凸估计，则 $h$ 二次超强制并唯一达到全局极小值。更一般地，在闭球紧致空间中，二次弱强制、下半连续且真正值的泛函，其每个约束 Moreau--Yosida 预解集均非空。二次超强制、范数强制与二次弱强制构成逐级减弱的增长条件。

邻近凸性具有广泛的判定准则：完备内积空间中，闭凸集上的下半连续凸泛函对每个 $beta > 0$ 都邻近凸；闭环上的非负二次函数即使环非凸也邻近凸。在一维闭区间 $[0,r]$ 上，二次函数 $-a x^2 - b x$（$a>0$，$b>=0$）邻近凸的尖锐阈值是 $r/(a r+b) <= beta$。最后，在可分 $ell^2$ 乘积上，各分量以同一模数 $alpha$ 邻近凸时，其和函数仍邻近凸。

== 条件梯度法的线搜索与支撑球凸性

设 $E$ 为实内积空间，$X subset.eq E$ 非空，$f: E -> bb(R)$，$g: E -> E$。给定 $g in E$，若 $v in X$ 且对所有 $z in X$ 有
$ chevron.l g, v chevron.r <= chevron.l g, z chevron.r , $
则称 $v$ 为方向 $g$ 的线性最小化预言。于是任意 $x in X$ 满足间隙 $chevron.l g, x-v chevron.r >= 0$。

#definition[条件梯度轨迹][
设 $(x_t)$、$(v_t)$、$(gamma_t)$ 为序列。若 $x_0 in X$，每个 $v_t$ 是方向 $g(x_t)$ 的线性最小化预言，$0 <= gamma_t <= 1$，且
$ x_(t+1) = (1-gamma_t)x_t + gamma_t v_t , $
则称其为条件梯度轨迹。若每步极小化 $eta in [0,1]$ 上的 $f((1-eta)x_t+eta v_t)$，称为精确线搜索轨迹。记 $a_t = chevron.l g(x_t), x_t-v_t chevron.r$；若 $x_t != v_t$ 且 $L>0$，令
$ gamma_t = op("min")(1, frac(a_t, L norm(x_t-v_t)^2)) , $
分母为零时取 $gamma_t=0$，则称为 $L$ 短步长轨迹。当 $X$ 凸时，两类轨迹的迭代均留在 $X$。
]

#theorem[下降性][
设 $X$ 凸。精确线搜索轨迹满足 $f(x_(t+1)) <= f(x_t)$，故目标值单调不增。若 $g$ 是 $L$-Lipschitz 的且 $L>0$，则短步长轨迹满足
$ f(x_(t+1)) <= f(x_t) - frac(1,2) gamma_t a_t . $
]

#proof[
精确线搜索的下降性直接由 $eta=0$ 可行得到。对短步长，令 $d_t=v_t-x_t$，由 $L$-光滑下降估计，
$ f(x_t+gamma_t d_t) <= f(x_t)-gamma_t a_t + frac(L gamma_t^2,2) norm(d_t)^2 . $
若步长未截断，二次项恰抵消一半线性下降；若截断为 $1$，则由 $L norm(d_t)^2 <= a_t$ 得同样结论。凸性保证迭代仍在 $X$ 中。当 $X$ 紧凸且 $f$ 连续时，逐次在线段上取极小值可构造精确线搜索轨迹，短步长轨迹则由闭式公式确定。
]

#theorem[各向同性二次情形][
设 $X subset.eq E$ 凸，$mu>0$，$q in E$，$c_0 in bb(R)$。对
$ f(z) = frac(mu,2) norm(z-q)^2 + c_0 $
及其梯度 $g(z)=mu(z-q)$，精确线搜索轨迹与 $mu$ 短步长轨迹完全重合。取 $mu=2$、$c_0=0$ 即得平方距离函数的情形。
]

#proof[
在线段 $x+eta(v-x)$ 上，$f$ 是开口向上的二次多项式。记 $b = chevron.l x-q, x-v chevron.r$，极小点由一阶条件给出
$ eta = frac(b, norm(x-v)^2) . $
因 $v$ 是线性最小化预言，$b$ 非负，故截断后仍与短步长公式一致。另一方面，$g(x)=mu(x-q)$ 使短步长公式中的比值恰为同一个数，于是两条轨迹逐步相同。
]

在实内积空间中记闭球为
$ overline(B)(c,r) = lr(\{ z | norm(z-c) <= r \}) . $

#definition[支撑球凸性][
对 $alpha,beta>0$，闭凸集 $X$ 称为 $alpha$-强凸，若每个边界点 $x$ 及外法锥中的每个单位向量 $n$ 都满足
$ X subset.eq overline(B)(x-alpha n, alpha) . $
若存在非空球族 $C$ 使
$ X = inter.big_(c in C) overline(B)(c,alpha) , $
则称 $X$ 为 $alpha$-球交；若改有
$ overline(B)(x-beta n,beta) subset.eq X , $
则称 $X$ 为 $beta$-光滑凸集。
]

#theorem[球交刻画][
设 $E$ 为非平凡完备实内积空间。非空有界集 $X subset.eq E$ 是 $alpha$-强凸的，当且仅当它是 $alpha$-球交。每个正半径闭球 $overline(B)(c,R)$ 都是 $R$-强凸且为 $R$-球交；其球面上的外单位法向恰为
$ n = frac(x-c,R) , $
且该球的直径为 $2R$。直径结论在任意非平凡实赋范空间中同样成立。
]

#proof[
对单位向量 $n$，直接展开可得
$ norm(y-(x-alpha n))^2-alpha^2 = norm(y-x)^2+2 alpha chevron.l n, y-x chevron.r . $
因此球包含条件等价于一个线性支撑不等式。强凸性说明每个边界支撑法向对应的球包含 $X$；对闭有界凸集，借助投影与支撑超平面分离，任意外点必被某个这样的球排除，故 $X$ 等于这些球的交。反向由球族在切点处的半径方向给出所需法向。闭球情形可直接代入上述恒等式，球面单位法向与半径同向且长度为 $1$，遂得所宣称的公式；直径则由对径点与三角不等式得到。
]

#example[圆盘与正方形][
在 $bb(R)^2$ 中，闭单位正方形 $[-1,1]^2$ 闭、凸、紧且非空，但其平边与相邻角点使外支撑球无法在角点包含整个正方形，故它不是任何 $alpha$ 下的 $alpha$-强凸集；角点处倾斜的外单位法向又使内支撑球伸出正方形，故它也不是任何 $beta$ 下的 $beta$-光滑凸集。相对照，闭单位圆盘是 $1$-强凸集和 $1$-球交，直径为 $2$。
]

== 线性规划的基本可行解、极点与强对偶

设 $K$ 为线性有序域，考虑标准形线性规划
$ op("min") { c^T x | A x = b, quad x >= 0 }, $
其中 $A$ 为 $m times n$ 矩阵，可行域记为 $P(A,b)$。对可行点 $x$，令 $J(x)=\{j | 0<x_j\}$。若 $A$ 中由 $J(x)$ 标出的列线性无关，则称 $x$ 为基本可行解。等价地，凡满足 $A w=0$ 且在 $x_j=0$ 的坐标处恒为零的向量 $w$ 必为零。这一零空间刻画表明，基本可行解正是支撑不可再删的可行点。

#theorem[基本可行解与极点][
设 $m,n$ 有限。则 $x$ 为 $P(A,b)$ 的基本可行解，当且仅当 $x$ 是 $P(A,b)$ 的极点。特别地，非空的标准形可行域必含基本可行解，其极点集有限，且每个极点满足
$ abs(J(x)) <= op("rank") A <= op("min")(m,n). $
因此极点总数不超过
$ sum_(k=0)^(op("min")(m,n)) binom(n, k), $
从而也不超过 $2^n$。
]
#proof[
关键是把中点非极性与零空间扰动对应起来。若 $x=(y+z)\/2$ 是两个不同可行点的中点，则 $w=y-x$ 属于 $A$ 的核，并在 $x$ 的零坐标处消失；反之，任一这样的非零 $w$ 在充分小的正、负倍数下给出两个可行点，使 $x$ 成为其中点。故 $x$ 为极点恰等价于 $J(x)$ 所对应的列线性无关。同一支撑上的基本可行解由 $A x=b$ 唯一确定，而支撑大小受秩限制，按支撑计数即得有限性与上述界。
]

支撑缩减给出线性规划最基本的存在性结论。设
$ F_J=\{x in P(A,b) | x_j=0 "（" j in.not J "）" \} $
为由坐标支撑 $J$ 所确定的面。

#theorem[纯化与线性规划基本定理][
设 $x_0 in P(A,b)$，且 $c^T x$ 在面 $F_(J(x_0))$ 上有下界。则存在基本可行解 $x$，满足
$ J(x) subset.eq J(x_0), quad c^T x <= c^T x_0. $
特别地，若目标函数在整个可行域上有下界，则它在某个基本可行解处达到最小值；任一最优解都可纯化为目标值相同而支撑更小的基本最优解。
]
#proof[
若 $x_0$ 尚非基本可行解，取支撑于 $J(x_0)$ 内的非零核向量 $w$。由于目标在相应面上有下界，沿可行双向直线改变时目标不可能严格变化，否则某一方向将导致无下界；故可沿该直线移动到某个非负坐标变为零，或直接走到可行端点，同时保持目标不增并严格缩小正支撑。每次至少删去一个坐标，有限步后得到基本可行解。另一方面，基本可行解只有有限多个，取其中目标最小者；若某可行点目标更小，上述纯化会给出目标更小的基本可行解，矛盾。对最优解作同样纯化，并在目标不降的条件下必保持原值。
]

为描述混合整数凸化，取分块实矩阵 $D=(B\ thin C)$ 及右端 $d$，定义
$ X(D,d)=\{(u,z) in bb(R)^n times bb(R)^m | z in \{0,1\}^m, B u + C z <= d\}. $
对二值向量 $z$，其连续纤维为 $X_z=\{u | B u+C z<=d\}$。

#theorem[混合二值集的极点凸包][
若约束行数有限且 $X(D,d)$ 有界，则对每个二值 $z$，切片 $X_z times \{z\}$ 是 $op("conv") X(D,d)$ 的暴露面，且与第二块等于 $z$ 的仿射层相交后恰恢复该切片，不产生跨二值分配的凸化泄漏。由此
$ op("ext")(op("conv") X(D,d))=op("ext") X(D,d), $
$ op("conv") X(D,d)=op("conv")(op("ext") X(D,d)), $
两者具有相同的有限多个极点；任一线性目标在两个集合上的最小值均在公共极点处达到。此外，凸包中点的第二块位于 $[0,1]^m$，若该块本身为二值向量，则该点已属于 $X(D,d)$。
]
#proof[
有限多个二值 $z$ 对应的纤维均为闭凸多面体；有界性使其紧，故 $X(D,d)$ 为有限个紧集的并，其凸包也紧。对给定二值 $z$，可在有限个二值向量中取一个线性函数，使其最大值只在 $z$ 处取得；由于 $[0,1]^m$ 中非二值向量不能取得该最大值，该函数的极大面恰好是 $X_z times \{z\}$。因此凸包的极点只能落在这些暴露面内，并与各纤维的极点一致。每个有界有限约束纤维等于其极点的凸包，合并有限个纤维即得第二个等式。二值块位于单位立方体以及二值层无泄漏，皆由同一暴露性立即得到。
]

混合二值中的二值条件与有界条件均不可省略：三层整数变量在中间层会破坏极点性，而无界半直线虽只有一个极点，却严格大于该点的凸包。

标准形问题的对偶为
$ op("max") { b^T y | A^T y <= c }. $
其基础是锥形式的 Farkas 择一性：$b$ 属于由 $A$ 的列生成的非负锥，当且仅当每个在诸列上非负的线性函数在 $b$ 上非负；严格形式则断言该包含关系与严格分离超平面恰居其一。对可行原始点 $x$ 与对偶点 $y$，恒有
$ c^T x-b^T y=(c-A^T y)^T x, $
故弱对偶与零间隙条件一目了然。

#theorem[强对偶、互补松弛与择一性][
设标准形线性规划原始、对偶均可行，则两者分别达到有限且相等的最优值。更一般地，只要原始可行且目标有下界，原始与对偶便同时达到相等的最优值。对可行 $x,y$，二者共同最优当且仅当
$ (c-A^T y)_j x_j=0 quad (forall j). $
由此，原始可行时恰有两种互斥情形：有限最优且对偶可达，或原始无下界而对偶不可行；对偶可行时亦有对偶形式。合并即得原始与对偶的四种完备分类。
]
#proof[
弱对偶给出所有对偶可行值的上界。把“存在原始可行点使目标小于给定水平”写成一个非负线性不等式系统，应用 Farkas 严格择一性，可排除正对偶间隙，并在原始有下界时得到对偶最优解；对称地可处理对偶有上界的情形，从而得到强对偶。上面的间隙恒等式说明，共同最优等价于每一项乘积全为零，即互补松弛。若原始无下界，则任何对偶可行点都会由弱对偶给出下界，矛盾，故对偶不可行；反之亦然。对 $A x>=b$、变量无符号限制的形式及其对偶，同样论证成立。
]

最后考察整数性。若整数矩阵 $A$ 的每个方子阵的行列式都属于 $\{-1,0,1\}$，则称 $A$ 为全幺模矩阵。全幺模性对转置、行列重排以及添加单位块封闭；二分图的顶点–边关联矩阵全幺模，有向图的定向关联矩阵也全幺模，而简单无向图的 $0$-$1$ 关联矩阵全幺模当且仅当该图为二分图。

#theorem[Hoffman–Kruskal 定理][
设 $A$ 为有限行整数矩阵。则 $A$ 全幺模，当且仅当对每个整数右端 $b$，多面体
$ Q(b)=\{x in bb(R)^n | 0 <= x, quad A x <= b\} $
的每个极点都是整数向量。因此，若 $A$ 全幺模、$b$ 为整数、$c$ 为实向量，且 $Q(b)$ 非空、$c^T x$ 有下界，则其最小值必在一个整数极点处达到。
]
#proof[
一方面，若某极点的 $n$ 个紧约束线性无关，则由 Cramer 法则，其坐标是相应方阵行列式之比；全幺模性保证分母为 $plus.minus 1$，故坐标全为整数。另一方面，若某个方子阵的行列式不在 $\{-1,0,1\}$ 中，取其所在的行与列并在其余坐标上作适当整数右端配置，可使对应基本解的分母不能整除分子，于是得到非整数极点。最后一个断言由有界目标在多面体极点处达到，以及所有极点均为整数直接推出。
]

== 多目标线性规划的正标量化与参考点目标规划

设 $U$ 为决策空间，$S subset U$ 为可行集，$I$ 为有限非空指标集，目标映射记为 $J: U -> I -> bb(R)$，并简记 $J_i(u)=J(u)_i$。

#definition[Pareto 效率与适当有效性][
若对所有 $i in I$ 有 $J_i(v)<J_i(u)$，则称 $v$ 强优于 $u$。若不存在强优于 $u$ 的可行点，则称 $u$ 为弱 Pareto 有效；若不存在可行点 $v$ 满足对所有 $i$ 有 $J_i(v)<=J_i(u)$ 且至少一个不等号严格，则称 $u$ 为 Pareto 有效。称有效点 $u^*$ 为 Geoffrion 适当有效，若存在 $M>0$，使得只要 $J_i(v)<J_i(u^*)$，就存在 $j in I$ 满足
$ J_j(u^*) < J_j(v), quad frac(J_j(v)-J_j(u^*), J_i(u^*)-J_i(v)) <= M . $
最大化情形的不等号反向；等价地，将其对 $-J$ 定义。
]

#theorem[加权和标量化与 Evans–Steuer 定理][
对非负权向量 $w$，若极大化线性加权目标 $sum_i w_i J_i$ 的可行点 $u^*$ 唯一，且存在 $i$ 使 $w_i>0$，则 $u^*$ 为 Pareto 最大化有效；当所有权都严格为正时，无需唯一性。设 $K$ 为线性序域，$C$ 为线性目标映射，$P=lr(\{ x | A x <= b \})$。则 $x^* in P$ 关于线性目标为 Pareto 有效，当且仅当存在分量全正的权向量 $lambda$，使 $x^*$ 在 $P$ 上极小化 $lambda^T C x$。此结论可推广到混合不等式与等式约束的多面体以及标准概率单纯形，最大化情形由次线性目标取反得到。在实半空间多面体上，线性目标的 Pareto 有效与 Geoffrion 适当有效一致。多面体性不可删去：闭单位圆盘上的有效点 $(-1,0)$ 可对某个线性目标有效，却不能由全正权向量正标量化。
]

#proof[
加权和为正时，任何 Pareto 改进都会使加权值严格下降，故其极小点必有效。对 Evans–Steuer 定理，关键是利用多面体可行方向锥的有限生成结构，把 $x^*$ 的不可改进性转化为目标空间中的分离关系，从而得到分量全正的线性泛函；混合约束与单纯形只改变方向锥的生成元。反过来，全正权下的极小性直接排除 Pareto 改进。圆盘例子说明这一分离步骤在一般凸集上失效。
]

#definition[成就标量化与参考点目标规划][
给定权向量 $w$ 与参考点 $g$，定义成就标量化及增广参考点目标规划为
$ A_(w,g)(J,u) = op("max")_(i in I) w_i (J_i(u)-g_i), $
$ R_(w,g,epsilon)(J,u) = A_(w,g)(J,u) + epsilon sum_(i in I) w_i (J_i(u)-g_i) . $
最大化情形相应定义为
$ A_(w,g)^+(J,u) = op("max")_(i in I) w_i (g_i-J_i(u)), quad R_(w,g,epsilon)^+(J,u) = A_(w,g)^+(J,u) + epsilon sum_(i in I) w_i (g_i-J_i(u)) . $
当权非负时，二者关于目标映射单调；若权非负且不全为零，并且 $epsilon>0$，则强支配使增广目标严格下降。
]

#theorem[参考点标量化的效率刻画][
设 $w_i>=0$。若所有 $w_i>0$，则 $A_(w,g)$ 的可行极小点是弱 Pareto 有效；若极小点唯一且权非负，则它是 Pareto 有效的。若所有 $w_i>0$ 且 $epsilon>0$，则 $R_(w,g,epsilon)$ 的可行极小点必为 Geoffrion 适当有效，且无需 $S$ 凸或对 $g$ 加限制；同一极小点也是 Benson 适当有效的。对任意固定正权 $w$，$u^*$ 弱 Pareto 有效当且仅当 $u^* in S$ 且 $u^*$ 在 $S$ 上极小化 $A_(w,J(u^*))(J,dot)$。若对所有 $i$ 有 $g_i<J_i(u^*)$，令 $w_i=(J_i(u^*)-g_i)^(-1)$，则每个弱有效点 $u^*$ 都极小化 $A_(w,g)$。

引入辅助变量 $delta:I -> bb(R)$ 与 $phi in bb(R)$，称三元组 $(u,delta,phi)$ 可行，若
$ u in S, quad J_i(u)-delta_i=g_i, quad w_i delta_i <= phi quad (forall i in I), $
并令 $Phi_(w,epsilon)=phi+epsilon sum_i w_i delta_i$。则可行三元组极小化 $Phi_(w,epsilon)$，当且仅当 $u$ 极小化 $R_(w,g,epsilon)$、$delta_i=J_i(u)-g_i$ 且 $phi=op("max")_i w_i delta_i$。最大化情形通过 $-J$ 得到，但其线性约束必须写成 $J_i(u)+delta_i=g_i$；若反置为 $J_i(u)-delta_i=g_i$，即使在区间 $[0,1]$、$J(t)=(t,2t)$、$w=(1,1)$、$g=(1,2)$ 的简单情形下也会破坏等价性。
]

#proof[
若 $u$ 不是弱有效点，则存在所有坐标都严格更小的可行点，使 $A_(w,g)$ 严格下降，故正权下的极小点弱有效。对 $R$，若极小点不是 Geoffrion 适当有效，则可取一列可行点，使其一坐标的改进与另一坐标的恶化之比无界；取其中充分大者，最大偏差项与增广和同时下降，矛盾。将参考点取为 $J(u^*)$ 时，$A$ 在 $u^*$ 处为零；若某可行点使其为负，则所有坐标严格改进，这正是弱有效性的精确表述。最后，在极小化中约束 $w_i delta_i<=phi$ 迫使 $phi$ 等于最大加权偏差，消去 $phi$ 与 $delta$ 即得上境图等价。
]

最后考虑情景版。设 $Omega$ 非空，$F:U -> Omega -> I -> bb(R)$，将其展开为定义在 $Omega times I$ 上的目标映射。把上述最大化参考点结论应用于该映射，可知在全正权且 $epsilon>0$ 时，$R^+$ 的可行极小点逐情景为最大 Pareto 有效。给定候选族 $C subset (Omega -> I -> bb(R))$ 与目标 $z in bb(R)^I$，记
$ T(C,z)=lr(\{ omega in Omega | exists y in C, z <= y(omega) \}) . $
其基数表示实现目标 $z$ 的情景数。所有至少在一个情景中可实现的目标构成最佳实现区域；由同一候选 $y in C$ 在所有情景中保证实现的目标构成最坏实现区域，等价于要求 $z$ 不超过 $y$ 的逐坐标情景下确界。由于 $Omega$ 非空，最坏实现区域包含于最佳实现区域。

== 多项式平方和锥、稀疏正分解与矩松弛

设变量集有限，$R[X]$ 表示相应的多项式环；记 $cal(B)_d$ 为总次数不超过 $d$ 的指数多重指标，$cal(H)_d$ 为总次数恰为 $d$ 者。

#definition[Gram 多项式][
对定义在 $cal(B)_d$ 上的矩阵 $Q=(Q_(alpha beta))$，置
$ P_Q(X)=sum_(alpha in cal(B)_d) sum_(beta in cal(B)_d) Q_(alpha beta) X^(alpha+beta). $
称 $P_Q$ 为 $Q$ 的 Gram 多项式；若指标限于 $cal(H)_d$，便得到 $2d$ 次齐次 Gram 多项式。当 $Q$ 在非零系数向量上给出正二次型时，称相应的表示为正定 Gram 表示。
]

#theorem[Hillar 有理 Gram 定理][
设 $f in bb(Q)[X]$。若 $f$ 在 $cal(B)_d$ 上有正定实 Gram 矩阵，则它也有正定有理 Gram 矩阵；对 $cal(H)_d$ 上的齐次表示结论相同。因此 $f$ 可写成有限个次数不超过 $d$ 的多项式的平方和，齐次情形下还可要求这些多项式均为 $d$ 次齐次多项式。
]
#proof[
把 Gram 矩阵的条目视为有理线性方程组的未知量。正定实解位于对称正定锥的内部，而有理线性系统的有理解在其实解空间中稠密，故可作任意小扰动得到正定有理解。再对正定有理矩阵作正对角权分解；每个非负有理权都是四个有理数的平方和，将其吸收到向量中即得平方和表示。
]

#definition[支撑稀疏平方和与运行交性质][
设 $F$ 为指数有限集。若存在有限多个多项式 $g_j$，使 $p=sum_j g_j^2$ 且每个 $g_j$ 的支撑均包含于 $F$，则称 $p$ 属于 $F$ 所确定的稀疏平方和锥。该锥是凸的；并且 $p$ 属于此锥当且仅当存在支撑于 $F$ 的半正定 Gram 矩阵，使其 Gram 多项式等于 $p$。对变量子集族 $(C_h)$，若每个 $h<p-1$ 都存在 $t<=h$ 使
$ C_(h+1) inter union.big_(s<=h) C_s subset.eq C_t, $
则称该族具有运行交性质。
]

#theorem[稀疏正分解与 Putinar 定理][
设 $(C_h)$ 具有运行交性质，且每个 $C_h$ 上的约束系生成阿基米德二次模。若 $f_h$ 支撑于 $C_h$，且 $sum_h f_h$ 在相应基本闭集上严格为正，则在阿基米德条件下，其和可表示为各块约束生成的理想–二次模项之和；加入等式约束后仍成立。此外存在统一的有限松弛阶，使所有更高阶均具有次数有界的证书。其特殊情形包括乘积约束下的阿基米德提升，以及单变量基本闭集上的 Putinar 与 Marshall 基本引理。
]

记形式偏导为 $partial_i$。多项式的形式 Hessian 矩阵以 $partial_i partial_j p$ 为 $(i,j)$ 项；若多项式矩阵 $M$ 可分解为 $V^T V$，则称其为平方和矩阵。若 $p$ 的 Hessian 矩阵是平方和矩阵，则称 $p$ 为平方和凸多项式。

#theorem[Helton–Nie 余项与 Jensen 不等式][
若 $p$ 平方和凸，则对任意 $z$，一阶 Taylor 余项
$ r_z(X)=p(X)-p(z)-sum_(i in sigma) partial_i p(z)(X_i-z_i) $
是平方和。因此 $p$ 全局凸，并满足支撑超平面不等式
$ p(z)+sum_i partial_i p(z)(x_i-z_i) <= p(x). $
若 $p$ 的总次数不超过 $2d$，则 $r_z$ 属于半次数至多 $d$ 的有界次数平方和。又若线性泛函 $L$ 满足 $L(1)=1$ 且其 $d$ 阶矩矩阵半正定，则
$ p((L(X_i))_i) <= L(p). $
]
#proof[
把 Hessian 的平方和分解沿从 $z$ 到 $X$ 的线段作二次积分，便得到余项为平方和；次数限制可逐项截断该表示。最后将余项代入 $L$，恒等项与一次项由 $L(1)=1$ 消去，二次部分由矩矩阵半正定保持非负，即得 Jensen 不等式。
]

对等式组 $E$ 与不等式组 $I$，考虑它们所定义的基本闭半代数集，以及由等式理想与不等式生成的二次模之和，并取其总次数不超过 $2k$ 的截断。线性泛函 $L$ 称为 $k$ 阶矩可行，若 $L(1)=1$、$k$ 阶矩矩阵半正定、各等式的局部化向量为零且各不等式的局部化矩阵半正定。

#theorem[矩–平方和弱对偶与平坦截断][
若 $L$ 在 $k$ 阶矩可行，且 $f-gamma$ 属于相应的截断锥，则 $gamma<=L(f)$。若在某个 $t<=k$ 处矩矩阵平坦、目标总次数不超过 $2t$，且生成元次数与平坦阶相容，则 $L$ 有有限原子表示，其支集落在可行集内并使上述下界达到；提高松弛阶时矩可行性保持。在阿基米德条件下，阶数趋于无穷时得到最优值的收敛逼近。
]
#proof[
弱对偶来自把截断锥中的表示逐项代入 $L$：平方和项由矩矩阵半正定给出非负值，不等式局部化项同理，而等式局部化向量消失。平坦时矩矩阵的有限秩分解给出有限支集；局部化条件保证支点满足约束，目标次数界则使 $L(f)$ 等于这些支点上的加权平均，故极值由某个原子达到。
]

对多项式理想 $I$，模 $I$ 的 $k$ 阶有界平方和给出第 $k$ 阶 theta 体，其层级刻画一阶精确性。对和式分式目标，在可行集紧且分母严格为正时，测度线性规划与原点式最优值相等；阿基米德条件下矩–平方和松弛单调收敛，联合平坦性保证从最优松弛解提取全局极小点。最后，矩形线性替换使形式 Hessian 与 Hessian 型协变，平方和性与全局凸性在可逆线性变换下保持，由此得到齐次凸多项式的零点平移不变性及沿非零零点的坐标约化。例如 $X_0^2+X_1^2$ 具有正定有理齐次 Gram 表示，而 $-(X_0^2)$ 说明凸性条件不可省略。

== 子回路消除与旅行商问题

设 $N$ 为有限客户集，固定仓库 $d$，记 $bar N=N union \{d\}$。所考虑的弧均在完全无环有向图上，即 $a$ 到 $b$ 有弧当且仅当 $a != b$。对非空无重复客户列表 $L=(i_1,dots.h,i_m)$，令 $C_L=(d,i_1,dots.h,i_m,d)$，定义弧指示
$ chi_L(a,b) = cases(1 & "若" (a,b) "在" C_L "中连续出现", 0 & "否则") $
并定义阶势 $tau_L(i)$ 为 $i$ 在 $L$ 中的位置（从 $1$ 计），若 $i in L$，否则为 $1$。

#definition[MTZ 巡游流][
称 $(x,u)$ 为 MTZ 巡游流，若 $x : bar(N) times bar(N) -> \{0,1\}$ 满足 $x(a,a)=0$，仓库满足
$ sum_b x(d,b)=1, quad sum_b x(b,d)=1, $
每个客户满足
$ sum_b x(i,b)=sum_b x(b,i)<=1, $
且 $u:N->\{1,dots,abs(N)\}$ 在 $x(i,j)=1$ 时满足 $u(j)>=u(i)+1$。
]

#theorem[MTZ 刻画][
$(x,u)$ 为 MTZ 巡游流当且仅当存在非空无重复客户列表 $L$ 使 $x=chi_L$。该列表由 $x$ 唯一确定，且其元素恰为单位流出的客户。因此可行的弧流矩阵集合有限。对任意非空无重复列表 $L$，配对 $(chi_L,tau_L)$ 均可行。
]
#proof[
关键是阶势排除客户子回路：若存在客户环，则沿环的阶势严格递增，矛盾。于是从仓库沿唯一出弧出发，只能最终回到仓库且不重复经过客户，所得序列即为 $L$。反向验证由位置函数直接给出。
]

#definition[DFJ 巡游流][
称 $(x,w)$ 为 DFJ 巡游流，若 $x$ 二元，$x(a,a)=0$，$w(d) in \{0,1\}$，$0<=w(i)<=w(d)$，且对每个顶点 $a$ 有
$ sum_b x(a,b)=sum_b x(b,a)=w(a), $
并对每个非空客户子集 $H subset.eq N$ 及 $k in H$，
$ sum_(i in H) sum_(j in.not H) x(i,j)>=w(k). $
]

#theorem[DFJ 与 MTZ 的等价][
若 $w(d)=0$，则 DFJ 流必为 $(0,0)$，而零对总是可行。若 $w(d)=1$，则 $(x,w)$ 为 DFJ 流当且仅当存在阶势 $u$ 使 $(x,u)$ 为 MTZ 流；此时 $w$ 是客户访问指示，弧流唯一对应一个非空无重复客户列表。在二元、无自环、仓库激活和度数平衡条件下，DFJ 割条件等价于客户诱导有向图无有向环。
]
#proof[
割条件阻止客户环；无环时按从仓库出发的访问次序取阶势，即得到 MTZ 流。反之，MTZ 流的出弧沿阶势递增，任何含激活客户的客户子集都必有弧流出，故满足割条件。
]

设 $V$ 为有限顶点集。巡游旅行商问题的割集模型以 $x:V times V->bb(R)$ 为弧决策矩阵：度约束要求每行、每列之和均为 $1$，割约束要求对每个非空真子集 $S$，从 $S$ 流出的弧权之和与流入 $S$ 的弧权之和均至少为 $1$，并要求零对角；线性松弛加上 $0<=x(i,j)<=1$，整数规划要求 $x$ 二元。给定起点 $v_0$ 与终点 $v_d$，路径模型的度约束改为内部点入度、出度均为 $1$，起点出度为 $1$ 而入度为 $0$，终点入度为 $1$ 而出度为 $0$；割约束要求对不含 $v_d$ 的非空 $S$，流出割至少为 $1$，对不含 $v_0$ 的非空 $S$，流入割至少为 $1$。将 $x(v_d,v_0)$ 置为 $1$、其余不变，得到闭合映射 $x^+$。

#theorem[哈密顿刻画与松弛下界][
若 $abs(V)>=2$，巡游整数规划的可行矩阵恰为单圈置换的弧关联矩阵，即哈密顿有向圈的关联矩阵；可行巡游存在且达到最优。巡游线性松弛的可行集凸，其最优值不超过整数规划最优值。若 $v_0 != v_d$，路径整数规划的可行矩阵恰为从 $v_0$ 到 $v_d$ 的生成有向路径的关联矩阵，且一一对应；最优路径存在。此时闭合映射在 $x(v_d,v_0)=0$ 的条件下给出路径线性松弛与巡游线性松弛的双射，故路径松弛的最优值也不超过整数最优值；若 $v_0=v_d$，则无可行路径矩阵。
]
#proof[
度约束给出每个顶点唯一后继或唯一前驱，而割条件排除分离的圈。因此整数可行解只能是一个遍历所有顶点的圈，或一条从起点到终点的生成路径。凸性与下界由整数可行集包含于连续松弛集直接得到；闭合映射把路径的端点缺陷补成巡游，其逆由删去返回弧给出。
]

例如在四顶点集上，两条互不相交的二圈 $0 -> 1 -> 0$ 与 $2 -> 3 -> 2$ 的二元弧矩阵满足全部度约束，却在 $S=\{0,1\}$ 上违反出割约束；在簇内成本为 $1$、簇间成本为 $2$ 的块成本下，它的总成本严格小于任何巡游整数可行解。类似地，部分路径 $0 -> 2$ 与二圈 $1 -> 3 -> 1$ 满足路径度约束，却违反 $S=\{1,3\}$ 的出割约束，说明子回路消除不等式不可省略。
#context metadata(counter(page).get().first()) <pages>
