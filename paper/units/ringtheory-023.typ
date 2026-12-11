== Hochschild 上同调、Hilbert–Burch 定理与 Hensel 化

#definition[Hochschild 上链与上同调][
设 $R$ 为交换环，$A$ 为结合含幺 $R$-代数，$M$ 为 $A$-双模。$n$ 次 Hochschild 上链是 $R$-多线性映射 $A^n -> M$；上边缘算子给出上链复形，其上同调记作 $"HH"^n(A,M)$。当 $M=A$ 时，带符号杯积将 $f$ 在前 $m$ 个变元上的值与 $g$ 在后 $n$ 个变元上的值相乘，并带有因子 $(-1)^(m n)$；所得上同调代数记作 $"HH"^\*(A)$。
]

#theorem[低次项与可分性][
带符号杯积与 Koszul 符号化的上边缘使上链直和成为分次微分 $R$-代数。自然地，
$ "HH"^0(A,M) tilde.eq M^A, quad "HH"^1(A,M) tilde.eq op("Der")_R(A,M) "/" op("Inn")_R(A,M), $
其中 $M^A$ 是双模中心，$op("Inn")_R(A,M)$ 是内导子；对称双模的内导子为零。特别地，$"HH"^0(A)$ 是 $A$ 的中心，$"HH"^1(A)$ 是外导子；交换时后者就是全体导子，并且 $"HH"^\*(R) tilde.eq R$。若 $A$ 在 $R$ 上可分，则对每个 $R$-中心的双模及 $n>=1$ 均有 $"HH"^n(A,M)=0$；有限指标集的矩阵代数也具有这一性质。
]
#proof[低次同构由上边缘在零个和一个变元时的公式直接得到。符号选择给出分次 Leibniz 法则；分离幂等元则给出上链复形的收缩同伦，矩阵情形使用其标准分离元。]

给定特征 $epsilon:A -> R$，令 $R_epsilon$ 的左右作用均经 $epsilon$ 给出。保持特征的代数同态诱导上链拉回，并与上边缘交换。对规范化的 $2$-上闭链 $c$ 及线性映射 $s$，由它们在 $R times op("ker") epsilon times R$ 上构造的块上三角表示是含幺代数同态，当且仅当 $c=-delta^1 s$。

对内部分次 $R$-代数 $B$，令 $cal(N)(B)$ 为齐次幂零元生成的双边理想。商 $B "/" cal(N)(B)$ 继承分次，并具有到无非零齐次幂零元之分次代数的泛性质；约化代数的该理想为零。域 $K$ 上的 Snashall–Solberg 猜想断言，每个有限维 $K$-代数 $Lambda$ 的 $"HH"^\*(Lambda) "/" cal(N)$ 都是有限生成的 $K$-代数；自内射与对称情形是相应的两个特殊化。

令 $D(Lambda)=op("Hom")_R(Lambda,R)$，其双模作用由 $(a f)(x)=f(x a)$ 与 $(f b)(x)=f(b x)$ 给出，并记 $Lambda$ 对 $D(Lambda)$ 的平方零扩张为 $T(Lambda)$。

#theorem[平凡扩张与有限生成问题][
标准投影 $T(Lambda) -> Lambda$ 与嵌入 $Lambda -> T(Lambda)$ 组成分裂对。显式上链截面与上边缘交换，故诱导的分次同态 $"HH"^\*(T(Lambda)) -> "HH"^\*(Lambda)$ 满射，模去齐次幂零理想后仍满射。若 $K$ 为域且 $Lambda$ 有限维，则 $T(Lambda)$ 是对称 Frobenius 代数，因而是拟 Frobenius 且双边自内射。一般猜想推出自内射与对称两种特殊化；若某个有限维 $Lambda$ 的上同调模齐次幂零理想后不是有限生成的，则 $T(Lambda)$ 给出同时否定三种猜想的有限维对称反例。
]
#proof[截面由循环插入显式构造，并逐次核验其与上边缘交换。映射 $x=(a,f) |-> f(1)$ 给出对称 Frobenius 泛函；满射性则把目标上的非有限生成性传回平凡扩张。]

在上链上以圆插入定义 Gerstenhaber 括号，其 $(1,0)$ 型括号下降到上同调。

#example[分裂投影不保持 Gerstenhaber 括号][
对任意非平凡交换环 $R$，先取 $R$ 对 $R times R$ 的平方零扩张 $B$，再取 $B$ 对其线性对偶的平凡扩张 $E$。沿分裂投影 $E -> B$ 的上同调收缩 $r$ 存在上闭链 $g$ 与 $f$，使得 $r(lr([g,f])) != 0$，而 $lr([r(g),r(f)])=0$。因此分裂投影诱导的上同调映射一般不保持 Gerstenhaber 括号。
]

设 $R$ 为交换环，$A$ 为 $(n+1) times n$ 矩阵。删去第 $k$ 行所得方阵记为 $A_k$，并令
$ Delta_k=(-1)^k op("det")(A_k), quad phi_A(v)=sum_(k=0)^n Delta_k v_k. $

#theorem[Hilbert–Burch 定理][
若 $R$ 为唯一分解整环，且诸 $Delta_k$ 没有共同非单位因子，则由 $A$ 与 $phi_A$ 组成的序列
$ R^n -> R^(n+1) -> R -> 0 $
正合。任何满足 $psi A=0$ 的线性泛函 $psi$ 都满足 $psi=c phi_A$，从而 $op("im") psi=(c) I_n(A)$，其中 $I_n(A)$ 是诸最大子式生成的理想。
]
#proof[Laplace 展开给出重复列子式恒等式，故 $phi_A A=0$。伴随矩阵恒等式与唯一分解整环中的整除性分别给出核的包含关系及线性泛函的比例性。]

像的 $n$ 阶子式理想恰为 $I_n(A)$；若 $M$ 是 $A$ 的余核，则 $op("Fitt")_0(M)=0$，且 $op("ann") op("Fitt")_1(M)=0$ 当且仅当 $A$ 作为线性映射单射。若行、列次数分别为 $d_i,b_j$，且非零元 $A_(i j)$ 的次数为 $b_j-d_i$，则
$ op("deg") Delta_k=sum_(j=0)^(n-1)b_j-sum_(i=0)^n d_i+d_k. $
在次数平衡时，各最大子式具有次数 $d_k$，余维二重数为 $frac(1,2)(sum_(j=0)^(n-1)b_j^2-sum_(i=0)^n d_i^2)$，且该数为整数。Koszul 列给出正例，而公因子及零因子例子表明上述条件不可删去。

最后设 $K$ 为域，$A$ 为其赋值子环。取 $A$ 在可分闭包 $K^"sep"$ 上的赋值延拓 $B$，并令
$ D_B=lr(\{ sigma in op("Gal")(K^"sep"/K) | sigma(B)=B \}), quad K^h=(K^"sep")^(D_B), quad A^h=B inter K^h. $

#theorem[赋值域的 Hensel 化][
分解群 $D_B$ 在 Krull 拓扑中闭，$A^h$ 是 Henselian 局部环。标准同态 $A -> A^h$ 是局部同态，其收缩恰为 $A$；剩余域保持同构，赋值群也不扩张。 moreover，$K^h=K$ 当且仅当 $A$ 本身是 Henselian 赋值环。
]
#proof[有限 Galois 子扩张中的分解自同构可提升到可分闭包，由此得到闭性与 Hensel 提升。剩余域和赋值群的结论来自对有限子扩张的逼近论证。]

例如，$bb(Q)$ 中 $5$-进赋值子环 $bb(Z)_((5))$ 的 Hensel 化严格大于 $bb(Q)$；而 $bb(Q)((X))$ 的 $X$-进赋值子环已经 Henselian，故其 Hensel 化不扩张底域。
