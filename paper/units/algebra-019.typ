== 局部化、符号置换与群环的纤维积和群基

#definition[素数局部化与 Prüfer 群][
设 $J subset.eq bb(N)$。令
$ bb(Z)[J^{-1}] = lr(\{ a/b in bb(Q) | a in bb(Z), b in bb(N), b>0, op("gcd")(a,b)=1, "b 的每个素因子均属于" J \}) . $
记 $R_p=bb(Z)[lr(\{p\})^{-1}]$。当 $p$ 为素数时，$R_p=bb(Z)[1/p]$；称加法商群 $P_p=R_p/bb(Z)$ 为 Prüfer $p$-群，其中 $bb(Z)$ 取嵌入的整数子群。
]

#theorem[局部化与 Prüfer 群][
若加法子群 $A subset.eq bb(Q)$ 含 $1$ 且含非整数元，则存在素数 $p$ 使 $p^{-1} in A$。对素数 $p$，$R_p$ 是 $bb(Z)$ 对由 $p$ 生成的乘法集作局部化所得的环。群 $P_p$ 非平凡，并且
$ forall x in P_p, exists k in bb(N), p^k x=0, quad forall x in P_p, forall n in bb(Z), n!=0, exists y in P_p, n y=x . $
若 $m$ 不是素数，则相应的商群 $P_m$ 是平凡群。
]

#proof[
将 $A$ 中的非整数元写成既约分数 $a/b$，由 Bézout 关系可得 $1/b in A$，再取 $b$ 的任一素因子即可。$P_p$ 的元素可表示为 $a/p^k+bb(Z)$；提高分母的幂并解相应的模同余式，便同时得到 $p$-挠性和可除性。非素数情形没有素数被加入可逆元，故商群平凡。
]

#definition[符号双射][
符号指标集为
$ I_n=lr(\{ (epsilon,i) | epsilon in lr(\{1,-1\}), 1<=i<=n \}) , $
符号反转为 $iota(epsilon,i)=(-epsilon,i)$。与 $iota$ 交换的置换 $sigma$ 称为符号双射，即满足 $sigma compose iota=iota compose sigma$；全体符号双射按复合构成群 $cal(B)_n$。
]

#theorem[超八面体群][
有群同构
$ cal(B)_n arrow.l.r.double C_2 op("wr") S_n, quad abs(cal(B)_n)=2^n n! . $
自然置换表示 $cal(B)_n arrow.r.hook op("Sym")(I_n)$ 是忠实的，普通置换群 $S_n$ 也可对角地嵌入 $cal(B)_n$。特别地，$cal(B)_2$ 非交换。
]

#proof[
符号双射在正指标上的取值给出每个指标的符号以及一个置换，而交换性唯一确定其在负指标上的取值；反之，任一这样的符号和置换都给出符号双射。因此得到 wreath product 的同构及阶数公式。
]

设 $f:R_1 -> T$ 与 $g:R_2 -> T$ 为环同态，其纤维积定义为
$ R_1 times_T R_2=lr(\{ (x,y) in R_1 times R_2 | f(x)=g(y) \}) . $
两个投影具有通常的泛性质：相容的同态对唯一提升到纤维积。

#proposition[纤维积判别][
设 $pi_1:R -> R_1$ 与 $pi_2:R -> R_2$ 均为满射，并满足
$ f compose pi_1=g compose pi_2, quad op("ker")(pi_1) inter op("ker")(pi_2)=0, quad op("ker")(f compose pi_1) subset.eq op("ker")(pi_1)+op("ker")(pi_2). $
则对应 $r arrow.r (pi_1(r),pi_2(r))$ 给出环同构 $R arrow.l.r.double R_1 times_T R_2$。
]

#proof[
核的交为零保证单射性。满射性则由两个投影的满射性及最后一个核条件保证：先分别提升两个分量，再用核之和修正其差。
]

特别地，对任意幺环 $R$ 的双边理想 $U,V$，有
$ R/(U inter V) arrow.l.r.double (R/U) times_(R/(U+V)) (R/V). $
当 $U inter V=0$ 时左端就是 $R$。与底环上的同一自同构相容的两个环自同构也可在纤维积上唯一粘合，并可经由已有同构转移到另一环上。

#theorem[正规子群的群环拉回][
设 $X$ 为群，$Y$ 为有限正规子群，$d=abs(Y)$，并令
$ N_Y=sum_(y in Y)y in bb(Z)[X]. $
记 $(N_Y)$ 为其生成的双边理想，且
$ Delta=op("ker")(bb(Z)[X] -> bb(Z)[X/Y]). $
则 $N_Y$ 位于群环中心，$N_Y^2=d N_Y$，并且
$ Delta inter (N_Y)=0, quad Delta+(N_Y)=op("ker")(bb(Z)[X] -> (bb(Z)/(d bb(Z)))[X/Y]). $
由此有
$ bb(Z)[X] arrow.l.r.double bb(Z)[X/Y] times_((bb(Z)/(d bb(Z)))[X/Y]) (bb(Z)[X]/(N_Y)). $
]
#proof[
正规性使 $N_Y$ 在群基共轭下不变；计算乘积时每个有序对恰出现一次，故得到平方公式。核的两个等式随后给出纤维积判别所需的交与和。
]

另一应用来自分解中心对合。设 $R$ 的加法群无挠，$z$ 为中心对合，则 $R$ 自然嵌入 $bb(Q) times.o_(bb(Z)) R$。令
$ e_+=frac(1,2) times.o (1+z), quad e_-=frac(1,2) times.o (1-z), quad R_+=e_+R, quad R_-=e_-R. $
两个投影均为满射，其子直核理想给出公共商 $C$，并有 $R arrow.l.r.double R_+ times_C R_-$。若环自同构 $Theta$ 固定 $z$ 且 $Theta(r)-r in 2R$，则 $R_+$ 上的恒等与 $R_-$ 上由 $Theta$ 诱导的自同构唯一粘合为 $lambda$，满足
$ 2lambda(r)=(1+z)r+(1-z)Theta(r). $

群自同构 $phi$ 若把每个元素送到其共轭元，则称为保类自同构；其全体记为
$ op("Aut")_c(G)=lr(\{ phi in op("Aut")(G) | forall x in G, exists g in G, phi(x)=g x g^{-1} \}) . $
内自同构均保类，且 $op("Aut")_c(G)=op("Inn")(G)$ 当且仅当 $op("Out")_c(G)=1$；保类自同构在阿贝尔化上恒等。有限群中，任意自同构经内自同构校正后可稳定给定的 Sylow 子群，保类时仍保持这一性质。群为循环-阿贝尔群当且仅当其换位子群循环；$S_3$ 是例子，而 $S_3 times S_3$ 不是。

对有限群 $G$，典范群基是 $G$ 在 $bb(Z)[G]^times$ 中的像。规范化单位指增广为 $1$ 的单位；有限子群 $Y subset.eq bb(Z)[G]^times$ 若满足 $abs(Y)=abs(G)$，且其元素在 $bb(Z)$ 上生成整个群环，则称为规范化群基。第一 Zassenhaus 猜想要求有限阶规范化单位在 $bb(Q)[G]^times$ 中共轭于 $G$ 的元素；第二猜想要求规范化群基共轭到典范有理群基；第三猜想要求每个有限规范化子群共轭映入典范有理群基。环自同构若逐点固定中心，则称为中心自同构；Zassenhaus 分解是指一个群环自同构可写成群自同构的线性扩张与中心自同构的复合。

#theorem[群基与 Zassenhaus 分解][
设 $G$ 有限。典范群基是规范化群基；若 $alpha$ 保持增广，则 $alpha(G)$ 也是规范化群基。若 $abs(Y)=abs(G)$，则 $Y$ 在 $bb(Q)[G]^times$ 中共轭映入 $G$ 当且仅当它共轭映满典范有理群基。第三猜想推出第一猜想，并对有限群推出第二猜想。群自同构 $tau$ 的线性扩张是中心环自同构，当且仅当 $tau in op("Aut")_c(G)$。若 $alpha(G)$ 在有理群环中共轭映入 $G$，则 $alpha$ 具有 Zassenhaus 分解，且两种复合次序等价。
]

#proof[
增广保持性保证 $alpha(G)$ 仍由规范化单位组成并生成群环。有限阶规范化单位生成有限子群，故第三猜想给出第一猜想；将其用于规范化群基即得第二猜想。线性扩张的中心性由共轭类刻画，而有理共轭判据与该刻画相结合便给出分解。
]

若存在不能有理共轭映入 $G$ 的规范化群基，则同时否定第二、第三猜想。与正规商映射相容的中心自同构下降后仍为中心自同构。特别地，$C_2$ 与 $C_4$ 均满足第三猜想。
