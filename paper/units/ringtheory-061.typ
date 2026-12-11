== Stanley–Reisner 环、图边理想与局部上同调

设 $V$ 为有限顶点集，$Delta$ 是由 $V$ 的有限子集组成的下闭集族，其元素称为面，空集也计入。面数按基数编号，约化欧拉示性数为交错面数之和。

#definition[面数与特征多项式][
对 $k >= 0$，令
$ f_(k-1)(Delta) = op("card") lr(\{ sigma in Delta | abs(sigma) = k \}), quad tilde(chi)(Delta) = sum_(sigma in Delta) (-1)^(abs(sigma)+1). $
非约化欧拉示性数等于约化值加一。在目标秩 $r$ 处定义
$ F_(Delta,r)(X) = sum_(k=0)^r f_(k-1)(Delta) X^(r-k), quad H_(Delta,r)(X) = F_(Delta,r)(X-1), $
$ E_(Delta,r)(X) = sum_(i=0)^r f_(i-1)(Delta) (X-1)^i. $
其中 $h_j(Delta;r)$ 是 $H_(Delta,r)$ 中 $X^(r-j)$ 的系数，$e_k(Delta;r)$ 是 $E_(Delta,r)$ 中 $X^k$ 的系数。
]

#theorem[Dehn–Sommerville 对称][
若 $Delta$ 是秩 $r$ 的单纯形边界，则
$ H_(Delta,r)(X) = sum_(j=0)^r X^j, quad h_j(Delta;r) = h_(r-j)(Delta;r). $
更一般地，欧拉球面复形满足同一对称性；对任意 $Delta$，此对称性等价于
$ e_k(Delta;r) = (-1)^(r-k) f_(k-1)(Delta) quad (0 <= k <= r). $
]
#proof[单纯形边界的面数给出 $H_(Delta,r)(X)=1+X+thin dots+X^r$，其余断言由 $f$、$h$、$e$ 之间的二项式变换得到。]

对交换环 $R$，记 $x_sigma=product_(v in sigma)x_v$。由所有非面生成的理想
$ I_Delta=(x_sigma | sigma in.not Delta) $
是 Stanley–Reisner 理想，而 $R[Delta]=R[V]/I_Delta$。下闭集族与平方自由单项式理想之间有反序双射；支撑满足 $op("supp")(a) in Delta$ 的单项式 $x^a$ 构成 $R[Delta]$ 的标准基。补集为原复形极大面的集合，恰为 Alexander 对偶的极小非面。

若 $G$ 是简单图，则其边理想 $I(G)$ 是独立复形的 Stanley–Reisner 理想，顶点覆盖理想 $J(G)$ 来自独立复形的 Alexander 对偶；两者分别等于遍历顶点覆盖的坐标理想之交与遍历边的端点变量理想之交。独立复形总是 flag 复形，而复形为 flag 当且仅当它等于其一骨架的团复形。路径理想、面理想、超图边理想和闭邻域理想分别由路径、有限极大面、超边和闭邻域的平方自由单项式生成，其成员可由指数支撑刻画。路径图 $P_n$ 的 $t$-路径理想恰有 $n-t+1$ 个连续区段生成元。

#theorem[Hilbert 级数与维数][
设 $A$ 为局部有限的 $bb(N)$-分级代数，$I$ 为齐次理想，$u$ 的次数为 $d$，则
$ "Hilb"(A/I,t) = t^d "Hilb"(A/(I:u),t) + "Hilb"(A/(I+(u)),t). $
设 $k$ 为域，$r=op("max")_(sigma in Delta)abs(sigma)$，则
$ "Hilb"(k[Delta],t) = sum_(i=0)^r f_(i-1)(Delta) frac(t,1-t)^i, $
$ (1-t)^r "Hilb"(k[Delta],t) = sum_(j=0)^r h_j(Delta;r)t^j, quad op("dim") k[Delta] = r. $
]
#proof[余理想递推来自逐次数的正合列。标准单项式按支撑分组后，每个面 $sigma$ 贡献 $frac(t,1-t)^(abs(sigma))$；维数则由极大面给出的坐标素理想确定。]

有限顶点集上，超图边理想的多重分级 Hilbert 级数乘以 $product_(v in V)(1-X_v)$ 后等于边诱导子超图计数级数在 $-1$ 处的值，正且局部有限的加权特化亦然。面理想的最小素理想由最小顶点覆盖给出；Jaramillo–Villarreal 公式把齐次余理想的最小次数及 $v$-数化为关联面独立集的最小基数。闭邻域理想平方的余理想是否为变量理想，也有闭邻域分解判据。

对边理想幂，$x^a in I(G)^n$ 当且仅当存在含 $n$ 条边的多重集 $cal(E)$，使 $a$ 逐坐标支配边指数向量之和。奇闭途径增广给出零临界指数的平方自由余项；二部图没有零临界指数，而 $I(G)^2$ 有零临界指数当且仅当 $G$ 含有支配三角形。

零临界指数 $a$ 满足 $op("rad")(I:x^a)=(x_v | v in V)$。单项式理想 $I$ 的 Takayama 度复形 $Delta_a(I)$ 由这样的面 $F$ 组成：对每个极小生成指数 $m$，存在 $v in.not F$ 使 $a(v)<m(v)$。给 $V$ 赋予线性序后，增广链群以 $k$ 元面为基，边缘由交错删除给出；上链复形与之对偶。以下增广同调均按面基数编号。

#lemma[度复形与锥消失][
对单项式理想 $I$ 与指数 $a$，
$ I_(Delta_a(I)) = op("rad")(I:x^a), quad Delta_a(I)=lr(\{emptyset\}) arrow.l.r.double "a 为零临界指数". $
若下闭集族有锥顶点，即对某个 $v$ 与每个面 $F$ 都有 $F union \{v\}$ 仍为面，则其增广同调与上同调在所有次数消失。
]
#proof[第一式由度复形的成员条件与单项式余理想逐项比较得到；锥顶点给出零调的链同伦。]

#theorem[Takayama 公式][
设 $K$ 为域，$S=K[V]$，$frak(m)=(x_v | v in V)$，$I$ 为单项式理想。对 $b:V -> bb(Z)$，令
$ b_+(v)=op("max")(b(v),0), quad G_b=lr(\{v in V | b(v)<0\}). $
局部上同调 $H^i_(frak(m))(S/I)$ 分解为其 $b$-分次分量，且当 $abs(G_b)<=i$ 时
$ H^i_(frak(m))(S/I)_b equiv tilde(H)^(i-abs(G_b))(op("lk")_(Delta_(b_+)(I))(G_b);K). $
当 $i<abs(G_b)$ 时该分量为零。以非零分次分量总次数的上确界定义 $a_i(S/I)$，则
$ a_i(S/I)=op("sup") lr(\{ abs(a)-abs(F) | F in Delta_0(I), abs(F)<=i, F inter op("supp")(a)=emptyset, tilde(H)_(i-abs(F))(op("lk")_(Delta_a(I))(F);K) != 0 \}). $
]
#proof[将有序 Čech 复形的局部化逐次按 $bb(Z)^V$ 分解后，Čech 转移映射正是链接复形的上边缘；取上同调即得第一式，对非零分次分量取总次数上确界便得到第二式。]

特别地，零次局部上同调非零等价于存在零临界指数，因而等价于相应深度为零。

现在设 $G$ 为有限简单图，记 $alpha(G)$、$tau(G)$ 分别为独立数与顶点覆盖数，并令 $R[G]=R[V]/I(G)$。

#theorem[图边环的不变量][
若 $R$ 为 Noetherian 交换环，则
$ op("dim") R[G] = op("dim") R + alpha(G). $
若 $k$ 为域，则
$ op("ht") I(G)=tau(G), quad op("pd") k[G]+op("depth") k[G]=abs(V), quad op("depth") k[G]<=alpha(G). $
]
#proof[素理想包含 $I(G)$ 当且仅当其坐标变量构成顶点覆盖，故维数与高度分别由极大独立集和极小顶点覆盖控制；Auslander–Buchsbaum 公式给出投影维数与深度之和。]

图同态诱导边环同态，诱导子图嵌入给出单射，图同构给出代数同构。Hochster 构型是两个无边相连的诱导奇圈；域上的 $I(G)$ 正规当且仅当不存在这种构型。二部图的顶点覆盖理想总是正规，而当 $alpha(G)<=2$ 时，其正规性等价于补图边理想的正规性。

可壳化复形的面环是 Cohen–Macaulay 环；一维复形可壳化当且仅当它纯且一骨架连通。边环为 Cohen–Macaulay 时极大独立集等大；若还无孤立顶点，则 $2alpha(G)<=abs(V)$。对弦图，投影维数等于半强不交花束族中花顶点总数的最大值，并可由一个同样大小的极小顶点覆盖实现；Morelli 递推给出深度。

例如，空心三角形有 $h=(1,1,1)$ 且面环为 Cohen–Macaulay；一条边加一个孤立顶点有 $h=(1,1,-1)$，其面环不是 Cohen–Macaulay。两个不交三角形的边理想不正规，而 $P_4$ 的边环满足 $op("pd")=op("depth")=2$。
