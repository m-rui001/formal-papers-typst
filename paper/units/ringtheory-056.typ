== 单位根、消失和与 Rota–Baxter 型代数

设 $A$ 为整环。乘法阶为 $n$ 的元素称为 $n$ 次本原单位根；记 $"Prim"_n(A)$ 为其全体，$Phi_n$ 为第 $n$ 个分圆多项式。令 $cal(P)(n)$ 为 $n$ 的素因子集，并令 $W(n)=sum_(p in cal(P)(n)) p bb(N)$。由单位根和非零整数系数组成的非空关系，若不含真非空消失子关系，称为极小消失和。

#theorem[分圆单位的素数幂判别][
设 $zeta$ 为整环 $A$ 的 $n$ 次本原单位根。若 $n=p^(k+1)$，其中 $p$ 为素数且 $k in bb(N)$，则
$ product_(eta in "Prim"_n(A)) (1-eta)=p dot.c 1_A, quad (zeta-1)^phi(n)=u dot.c p dot.c 1_A $
其中 $u in A^times$。若 $n$ 不是素数幂，则
$ product_(eta in "Prim"_n(A)) (1-eta)=1, quad 1-zeta^j in A^times quad (op("gcd")(j,n)=1). $
]

#proof[将 $Phi_n(X)$ 在 $X=1$ 处取值。素数幂情形由分圆多项式的显式分解及赋值比较得到；非素数幂时，互素指数对应的差因子均为单位，故乘积为 $1$。]

对有界于 $1$ 的赋值，有 $v(p dot.c 1_A)=v((zeta-1)^phi(n))$；非素数幂且互素指数时，超度量赋范域中 $norm(zeta^j-1)=1$。四次分圆环中 $zeta_4-1$ 的共轭积为 $2$ 且不是单位，而六次分圆环中 $zeta_6-1$ 的逆为 $-zeta_6$。同一计算还给出特征无关的加权部分分式、双极点恒等式及 Eisenstein–余切平方和。

#theorem[消失和的结构定理][
设 $R$ 为特征零整环，$n>0$，且 $zeta$ 为 $n$ 次本原单位根。对 $s>0$，存在指数 $e_i in bb(N)$（$0<=i<s$）使
$ sum_(i=0)^(s-1) zeta^(e_i)=0 $
当且仅当 $s in W(n)$。若 $u_i^n=1$（$1<=i<=s$）且 $sum_(i=1)^s u_i=0$，则仍有 $s in W(n)$。当 $n>1$ 时，最短正消失长度等于 $n$ 的最小素因子。若 $sum_i a_i eta_i=0$ 是长度为 $r$ 的极小消失和，并记 $P_r$ 为不超过 $r$ 的素数之积，则在分式域中
$ (eta_i / eta_0)^(P_r)=1. $
]

#proof[把关系写成整系数多项式在 $zeta$ 处的取值，并用 $Phi_n$ 的整除判据。必要性按素因子分解长度，充分性拼接素数项等比和；一般单位根按其阶归约。Mann 的阶界由逐素数约化及极小性得到。]

令
$ D(a,b)=op("det") mat(delim: "(", 1, 1, 1; a_0, a_1, a_2; b_0, b_1, b_2). $
在特征零整环中，若 $q_0,q_1,q_2$ 两两互素且 $a_j^(q_j)=b_j^(q_j)=1$，则 $D(a,b)=0$ 当且仅当出现六种退化情形：$a$ 或 $b$ 全为 $1$、$a=b$，或某两列均为 $(1,1,1)$。展开行列式并按互素阶分组即可；非互素阶 $q=(2,4,6)$ 与特征 $31$ 的例子表明两项假设均不可删。

对交换群 $G$，称 $G/G^r$ 为 $r$ 次幂类群。若 $H$ 为子群，$x^r=1$、$x^Delta in H$ 且 $op("gcd")(r,abs(Delta))=1$，则 $x in H$。局部除子表示把单位族写成局部单位与参数的整数幂；整数权重隔离一个参数且所得指数与 $r$ 互素时，该参数的幂类来自整体单位。从局部环或半局部环出发的满射环同态在单位幂类群上仍为满射，非局部情形一般不成立。

设 $R$ 为交换半环，$A$ 为不必含幺的结合 $R$-代数。$R$-线性映射 $P:A -> A$ 称为权 $w$ 的 Rota–Baxter 算子，若
$ P(x) P(y)=P(P(x) y+x P(y)+w dot.c (x y)). $
在环情形，其共轭 $tilde(P)=-w dot.c upright("id")_A-P$ 仍为同权算子。若 $M$ 为结合 $A$-双模，左、右作用记为 $l,r$，则相对算子 $T:M -> A$ 满足
$ T(m_1) T(m_2)=T(l(T(m_1),m_2)+r(m_1,T(m_2))). $
树形代数由双线性运算 $prec,succ$ 组成，并满足
$ (x prec y) prec z=x prec (y prec z+y succ z), quad (x succ y) prec z=x succ (y prec z), quad x succ (y succ z)=(x prec y+x succ y) succ z. $
三树形代数再加入第三种运算及相应恒等式。树形总乘法结合；在环情形，$x succ y-y prec x$ 诱导左预李结构，而对称树形结构与 Zinbiel 代数规范等价。

#theorem[Rota–Baxter 分裂与分解][
设 $P$ 为权 $w$ 的 Rota–Baxter 算子，令
$ x prec_P y=x P(y), quad x succ_P y=P(x) y, quad x bullet_w y=w dot.c (x y). $
则三种运算构成三树形代数，其总乘法结合，$P$ 是从总乘法代数到 $A$ 的代数同态，并在该代数上仍为权 $w$ 的 Rota–Baxter 算子。若 $T$ 为相对算子，则
$ m_1 prec_T m_2=r(m_1,T(m_2)), quad m_1 succ_T m_2=l(T(m_1),m_2) $
使 $M$ 成为树形代数，且 $T$ 保持总乘法。像 $op("im") P$ 总是子代数；在环情形，若 $w$ 为单位，则 $op("ker") P$ 也是子代数，且
$ A=op("im") P+op("im") tilde(P). $
幂等线性算子是权 $-1$ 的 Rota–Baxter 算子，当且仅当其像与核均对乘法封闭。
]

#proof[将 Rota–Baxter 恒等式代入各运算即可验证树形及三树形恒等式，总乘法的结合性随即成立。相对情形由双模结合律得到；分解使用 $-w dot.c x=P(x)+tilde(P)(x)$，核的乘法封闭则依赖 $w$ 的可逆性。幂等判据由像与核上的乘法展开直接得到。]

若 $2$ 为单位，仿射变换 $K=2 dot.c P+w dot.c upright("id")_A$ 给出 Rota–Baxter 算子与修正结合 Yang–Baxter 方程解之间的双射；可逆线性等价为 Rota–Baxter 算子，当且仅当其逆为同权加权导子。非平凡含幺环上的权 $0$ 算子不可能满射。Reynolds、Nijenhuis 与平均算子的恒等式均可在基上验证，并保持在树形代数同构下；交换代数上的权 $0$ 情形给出 Zinbiel 代数。

置换代数的运算结合且满足 $x star (y star z)=x star (z star y)$。交换三重结合代数再加入一个交换结合运算及交叉吸收律。其正规单项式为 $(H,T)$，其中 $H$ 是非空有限多重集，乘法为
$ (H_1,T_1) star (H_2,T_2)=(H_1,T_1+H_2+T_2), quad (H_1,T_1) bullet (H_2,T_2)=(H_1+H_2,T_1+T_2). $
有限支撑线性组合构成自由代数，并具有从生成元集合到任意交换三重结合代数的泛同态。子集单项式在注入生成元组上分离不同基元，单个生成元的二进幂也足以分离所有非空子集。

对不必含幺的结合代数 $A$ 及双模 $M$，令 $C^n(A,M)$ 为 $n$ 重 $R$-线性映射。其 Hochschild 面映射满足余单纯形恒等式，故交替和上边缘满足 $delta^(n+1) delta^n=0$；闭上链模去上边缘即为 $"HH"^n(A,M)$。
