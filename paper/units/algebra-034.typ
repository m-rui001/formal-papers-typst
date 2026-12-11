== 张量方程、Nambu–Poisson 代数、李仿代数与 Lyndon–Shirshov 理论

#definition[经典 Yang–Baxter 方程与 Kupershmidt 算子][设 $R$ 为交换环，$L$ 为 $R$ 上的李代数。在 $L times.o_R (L times.o_R L)$ 中分别在第 $1,2$、$1,3$、$2,3$ 个因子上作李括号，并令
$ op("CYBE")(r)=[r_(12),r_(13)]+[r_(12),r_(23)]+[r_(13),r_(23)]. $
若 $op("CYBE")(r)=0$，则称 $r$ 满足经典 Yang–Baxter 方程；若该张量在对角伴随作用下不变，则称其满足修正方程。称 $r$ 斜对称，若 $r^(21)=-r$。若 $V$ 是作用记为 $rho$ 的 $L$-模，线性映射 $T:V -> L$ 的 Kupershmidt 曲率为
$ K_T(u,v)=[T(u),T(v)]-T(rho(T(u))v-rho(T(v))u). $
其消失等价于 $T$ 是权重零的相对 Rota–Baxter 算子，亦即 Kupershmidt $cal(O)$-算子。]

#theorem[张量方程与算子方程][若 $L$ 是自由 $R$-模，则 $U(L)$ 的三重张量中三条腿嵌入给出的交换子之和为零，当且仅当 $op("CYBE")(r)=0$。在伴随模情形，$cal(O)$-算子条件等价于算子型 Yang–Baxter 方程
$ A([A(x),y]+[x,A(y)])=[A(x),A(y)]; $
在余伴随模情形，它等价于相应的 Schouten 曲率消失。]

#proof[展开包络代数中的交换子，其和恰为 $op("CYBE")(r)$ 的三重嵌入；Poincaré–Birkhoff–Witt 定理保证该嵌入在自由模情形下为单射。伴随与余伴随情形分别把相应模作用代入曲率公式即可。]

当 $2$ 在 $R$ 中可逆时，斜对称张量恰为 $t-t^(21)$ 的形式，而上边缘映射 $delta_r(x)=[x,r]$ 满足
$ delta_r([x,y])=[x,delta_r(y)]-[y,delta_r(x)] $
并保持斜对称性。

Filippov 三李代数是带三元括号（对三个变量可加、交替并满足 Filippov 基本恒等式）的模；Nambu–Poisson 代数是其三元括号对每个变量满足 Leibniz 法则的交换结合代数。对理想 $I$，商 $L/I$ 为阿贝尔三李代数当且仅当 $[L,L,L] subset.eq I$；若中心商至多为二维，则 $L$ 必为阿贝尔的。若 $D_1,D_2,D_3$ 是两两交换的导子，则
$ [f_1,f_2,f_3]_D=op("det") mat(delim: "(", D_1 f_1, D_1 f_2, D_1 f_3; D_2 f_1, D_2 f_2, D_2 f_3; D_3 f_1, D_3 f_2, D_3 f_3) $
给出 Nambu–Poisson 括号。

阿贝尔堆带有满足堆结合律与退化律的三元运算，环上的标准运算为 $a-b+c$；$R$-仿射模在其上附加在第一、第三变量中为堆同态的三元标量作用。选定原点后得到切 $R$-模，而堆成为该模上的挠空间。结合仿代数与李仿代数分别具有双仿射的结合乘法与李括号，其切空间分别给出结合代数与李代数，交换子则把结合仿代数变成李仿代数。对任意李仿代数 $P$ 及基点 $o$，令 $frak(g)$ 为其切李代数，则存在唯一的广义导子对 $(kappa,lambda)$ 与 $s in frak(g)$，使 $P$ 同构于模型 $a(frak(g);kappa,lambda,s)$，其括号为
$ lr(\{a,b\})=[a,b]+kappa(a)+lambda(b-a)+s. $

设 $X$ 为线性有序字母表，自由幺半群上的 Shirshov 顺序以空字 $1$ 为最大元，并规定
$ x u<y v <=> x<y or (x=y and u<v) $。
非空字 $w$ 称为结合 Lyndon–Shirshov 字，若对每个非平凡分解 $w=u v$ 都有 $op("DegLex")(v u)<op("DegLex")(w)$；标准括号在结合 Lyndon–Shirshov 字与非结合 Lyndon–Shirshov 树之间给出双射，而每个字具有唯一的 Chen–Fox–Lyndon 分解。

#theorem[Lyndon–Shirshov 基与 Witt 公式][对任意交换环 $R$ 与线性有序字母表 $X$，由结合 Lyndon–Shirshov 字的标准括号所得元素构成自由李代数 $F$ 的 $R$-模基；典范映射进入自由幺半群代数是单射。非零元的首字仍是结合 Lyndon–Shirshov 字，其首项系数等于该元在上述基中的相应坐标。若 $X$ 有限，基数为 $n$，且 $R$ 满足强秩条件，则对 $d>0$，
$ op("rank")_R F_d=op("rank")_R(gamma_d(F)/gamma_(d+1)(F))=frac(1,d) sum_(r divides d) mu(r)n^(d/r). $]

#proof[首字的上三角性给出线性无关；Chen–Fox–Lyndon 分解、特殊括号与 Jacobi 归纳给出张成。限制到固定次数后，Lyndon 字的计数由 Möbius 反演得到；下中心商与齐次分量的自然识别给出最后一个等式。]

设 $S$ 为首一李多项式集合，$w(s)$ 为 $s$ 的结合像的首字，首字重叠与包含分别产生复合
$ [f b]_(w(f))-[a g]_(w(g)) $
与
$ f-[a g b]_(w(g)) $。
复合钻石引理表明，$S$ 是李 Gröbner–Shirshov 基当且仅当这些复合均能由首字严格小于 $w$ 的正规 $S$-字线性表示；此时不可约 Lyndon–Shirshov 字的陪集构成商的一组基，并给出自由李代数到该李理想与不可约部分张成模的直和分解。
