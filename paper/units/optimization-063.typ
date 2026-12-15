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
