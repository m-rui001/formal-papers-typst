== 有序代数结构及其表示

#definition[基本序结构][
设 $R$ 为严格有序环，$E$ 为 $R$-模，$C subset E$ 为尖锥。若存在 $r>=0$ 使 $r y-x in C$，称 $y$ 锥支配 $x$；若 $x,y in C$ 且存在 $a,b>0$ 使 $b x-y in C$、$a y-x in C$，称二者处于同一 Birkhoff–Thompson 部分。偏序交换群称为维数群，若其序平移不变、有向、满足 Riesz 插值且无穿孔。序单位 $u$ 满足 $0<=u$，且对每个 $g$ 存在 $n in bb(N)$ 使 $-n u<=g<=n u$；若 $n g<=u$ 对所有 $n$ 成立均推出 $g<=0$，则称其为 Archimedean 序单位。归一化状态是满足 $s(u)=1$ 的保序加法同态，状态空间赋逐点收敛拓扑。

交换半环上的 Strassen 预序与自然数标准序相容，且加法、乘法均单调；其渐近谱 $X(S)$ 由取值于 $bb(R)_(>=0)$ 的保序半环同态组成。定义
$ r(a)=op("inf") lr(\{n in bb(N) | a<=n\}), quad q(a)=op("sup") lr(\{n in bb(N) | n<=a\}), $
并令
$ tilde(r)(a)=op("inf")_(n>=1) r(a^n)^(1/n), quad tilde(q)(a)=op("sup")_(n>=1) q(a^n)^(1/n). $
]

同一部分关系是等价关系；其各类对加法、正伸缩和序区间封闭。在线性有序环上，零部为 $C inter (-C)$；在线性有序域上，每一部分是凸锥。保锥线性映射诱导部分之间的映射。

群 $G$ 的左正锥是乘法封闭、不含 $1$，且对每个非单位元恰含 $g,g^(-1)$ 之一的子集；它与左不变线性序对应，共轭不变时给出双有序群。交换环的 Brumfiel 偏序是含全部平方且 $P inter (-P)=lr(\{0\})$ 的子半环；$f$-环是乘法保持不交性的格序交换环。剩余化群胚具有左、右剩余 $L,R$，满足 $a*b<=c$ 当且仅当 $b<=L(a,c)$，也当且仅当 $a<=R(c,b)$；乘法单调，并在格的情形下于右侧分配于二元并。量子化中，保持任意上确界的映射必有右伴随。

Archimedean 条件要求正元的自然倍数或幂最终超过任意给定元；自由作用则指非单位元没有不动点。

#lemma[Hölder 型实现][
每个 Archimedean 双有序加法群可保序嵌入 $bb(R)$，乘法情形可保序嵌入正实数乘法群。每个无不动点的实直线自同胚与单位平移共轭。若 $rho:G -> "Homeo"(bb(R))$ 为自由作用，则存在单射加法同态 $phi:G -> bb(R)$ 及连续单调满射 $psi:bb(R) -> bb(R)$，使
$ psi(rho(g)(x))=psi(x)+phi(g). $
可数群可左排序，当且仅当它可单射嵌入 $"Homeo"_+(bb(R))$。
]

任意线性序的自同构群均可左排序，但 $"Homeo"_+(bb(R))$ 不可双排序。Burns–Hale 定理推出局部可指示群可左排序，而双有序群局部可指示。Conradian 序由 $1<g and 1<h => exists n>=1, h<g h^n$ 刻画；共轭交换两个不同元素构成双有序性的障碍。

在线性有序域中，将正整数 $b$ 嵌入域后有 $ceil(a/b)=(ceil(a)+b-1)/b$；自然数分母及 Hermite 截断恒等式有相应形式，条件 $b>0$ 是尖锐的。

$f$-环偏序要求每个 $b$ 可写成 $b=p-n$，其中 $p,n in P$ 且 $p n=0$；在约化交换环上，它与以 $P$ 为正锥的交换 $f$-环格序等价。Brumfiel 判据称，$P[a]=lr(\{p_1 a+p_2 | p_1,p_2 in P\})$ 仍为偏序，当且仅当 $p_1 a+p_2=0$ 推出 $p_1 a=p_2=0$。Zorn 引理给出极大偏序；沿环同态的最弱扩张锥由 $f(a)b^2$ 生成，而形式实环上的平方和构成最小偏序。

#lemma[实正性原理][
设 $F$ 为实闭域，变量集有限，$G$ 为有限多项式族，并令
$ K(G)=lr(\{x in sigma -> F | forall g in G, op("eval")_x(g)>=0\}), $
以 $cal(P)_G$ 表示生成的预序。Artin–Lang 符号转移保证：有限符号条件在实闭域扩张中有解时，在原域中也有解。Krivine–Stengle 原理给出
$ K(G)=emptyset <=> -1 in cal(P)_G, $
以及
$ (forall x in K(G), op("eval")_x(f)>0) <=> (exists t_1,t_2 in cal(P)_G, t_2 f=1+t_1). $
对理想 $I$，其零点集的消失理想等于 $I$ 的实根式；零点集为空当且仅当存在平方和 $s$ 使 $1+s in I$。在实多项式环上，$K(G)$ 紧当且仅当 $cal(P)_G$ 为 Archimedean；此时严格正多项式属于 $cal(P)_G$。对 Archimedean 二次模 $M$，在 $K(M)$ 上严格正的多项式属于 $M$。
]

变量有界序的 Dedekind 割先构造实现点，再由 Artin–Lang 转移符号；紧情形则由 Wörmann 的 Archimedean 判据化为代数包含。

#theorem[Strassen 渐近谱对偶][
设 $S$ 为带 Strassen 预序的交换半环，$A_S$ 为其有理 Grothendieck 代数，其正锥由所有满足 $a<=b$ 的差 $b-a$ 生成。若 $1<=a$，且存在 $k_0$ 使 $2<=a^(k_0)$，则
$ tilde(r)(a)=op("max")_(phi in X(S)) phi(a), quad tilde(q)(a)=op("min")_(phi in X(S)) phi(a). $
]
#proof[
在 $A_S$ 中，$1$ 是序单位而 $-1$ 不属于正锥；锥不等式可由非零催化剂和任意小的相对误差实现。Hahn–Banach 延拓使 Strassen 规范值由归一化状态达到，而状态空间的每个极点均乘法。极状态遂对应于 $X(S)$ 中的谱点，催化可靠性与状态实现给出所需的上下界。
]

格序群中，凸格序子群的陪集空间继承格结构，极集满足三重极化；交换或可表示时，素格序理想分离元素。Archimedean 格序群交换，可表示格序群具有唯一正整数根；凸子群形成完备格，可除包满足泛性质。幂等幺量子化在单位等于顶元时成为 frame；条件稳定 Gelfand 量子化的部分单位组成逆半群，积分交换量子化具有素、准素、根式理想及 Jacobson 根。线性有序实向量空间可借助正 Archimedean 代表元嵌入截断封闭的 Hahn 级数域；Archimedean 向量空间同构于 $bb(R)$，Hahn 域是 Archimedean 完备的，而实 Puiseux 级数域不是。

#example[尖锐性与分离现象][
对 $v in bb(R)^n$，令
$ C^+(v)=lr(\{0\}) union lr(\{x in bb(Z)^n | chevron.l x,v chevron.r>0\}). $
若配对值域稠密，则它是维数群；正元 $u$ 给出唯一归一化状态。当 $v_1!=0$ 时，$A in "GL"_n(bb(Z))$ 将 $C^+(v_1)$ 映为 $C^+(v_2)$，当且仅当存在 $c>0$ 使 $A^T v_2=c v_1$。非二次斜率的平面锥只有恒等序自同构；而从 $sqrt(3)$ 到 $2-sqrt(3)$ 的同构必须使用行列式 $-1$。Scrimger 的无扭格序群不可表示且没有唯一平方根；Jacobi–Prestel 的双变量紧集则给出紧但非 Archimedean 的二次模。
]
