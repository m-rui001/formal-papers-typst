== 导出 Morita 等价与倾斜复形

在预三角范畴中，厚包络是包含给定对象并对同构、平移、区分三角及收缩封闭的最小子范畴。

#definition[完美复形、倾斜复形与导出 Morita 等价][设 $R$ 为交换环，$A,B$ 为 $R$-代数。对任一 $A$，记 $"proj"-A$ 为有限生成射影 $A$-模的范畴，$K^b("proj"-A)$ 为其有界同伦范畴，$D("Mod"-A)$ 为无界导出范畴。$"Perf"(A)$ 是 $A lr([0])$ 在 $D("Mod"-A)$ 中的厚包络。若 $T in K^b("proj"-A)$ 满足对所有 $n != 0$ 均有 $op("Hom")(T,T lr([n]))=0$，且其厚包络为整个范畴，则称 $T$ 为倾斜复形；仅满足消失条件者称预倾斜复形。若存在 $R$-线性三角等价 $K^b("proj"-A) tilde.eq K^b("proj"-B)$，则称 $A,B$ 导出 Morita 等价。]

Balmer–Schlichting 定理说明，区分三角的收缩仍为区分三角；在幂等完备且有二元双积的预三角范畴中，三角子范畴的收缩闭包仍为三角子范畴。存在可数余积时，Bökstedt–Neeman 定理保证预三角范畴幂等完备；相应结论传递到无界同伦范畴以及具有正合可数余积的阿贝尔范畴的无界导出范畴。对有有限双积的幂等完备预加范畴，射影化给出 $"add"(M) tilde.eq "proj"-(op("End")(M)^"op")$，并可逐项提升到有界同伦范畴。完美复形在无界导出范畴中对收缩封闭，因而 $"Perf"(A)$ 与 $K^b("proj"-A)$ 均幂等完备。线性结构还可沿加性局部化、平移与导出范畴下降，基环可取交换半环。

对与整数平移交换的加性函子 $F$，称 $(X,Y)$ 为移位 $F$-双射，若对每个 $n in bb(Z)$，映射 $op("Hom")(X,Y lr([n])) -> op("Hom")(F(X),F(Y) lr([n]))$ 均为双射。

#lemma[Beilinson 判别法][设 $F:cal(C) -> cal(D)$ 为与整数平移交换的加性函子，$cal(G)$ 为 $cal(C)$ 中的对象类。若对 $cal(G)$ 中任意 $X,Y$ 及每个整数 $n$，上述映射均为双射，则 $F$ 在 $cal(G)$ 的厚包络上全忠实。若 $cal(G)$ 生成 $cal(C)$，则 $F$ 全忠实；若此外 $cal(C)$ 幂等完备，则 $F$ 的本质像就是 $F(cal(G))$ 的厚包络；若后者生成 $cal(D)$，则 $F$ 为等价。]

#proof[左右移位双射轨迹对零对象、同构、平移、收缩、二元双积及区分三角封闭；对生成元类作两变量厚闭包归纳，再利用幂等完备性识别本质像即可。]

设 $Gamma$ 为 DG 代数，$K(Gamma)$ 为右 DG 模的同伦范畴。闭链均为边界的对象称无环；与每个无环对象的同态群为零的对象称 K-射影，其全子范畴记为 $K_p(Gamma)$。零次 Yoneda 识别给出 $op("Hom")_(K(Gamma))(Gamma,M) tilde.eq H^0(M)$，且自由右模 $Gamma$ 在 $K(Gamma)$ 中紧。Keller 胞腔分解定理说明，任何含 $Gamma$ 且对同构及相应余积封闭的三角子范畴都包含 $K_p(Gamma)$。在有有限双积的线性预加范畴上，扭曲复形的全化在同伦范畴上给出全忠实三角函子。把 $C^"op"$ 视为集中在零次且微分为零的 DG 代数，比较函子 $K_p(C^"op") -> D("Mod"-C)$ 把闭拟同构变为同构，且 $C lr([0])$ 局部化生成 $D("Mod"-C)$。

#theorem[Rickard–Keller 定理][设 $R$ 为交换环，$A,B$ 为 $R$-代数。若 $T in K^b("proj"-B)$ 为倾斜复形，且 $phi:A tilde.eq (op("End")(T))^"op"$ 为 $R$-代数同构，则存在 $R$-线性三角等价
$ K^b("proj"-A) tilde.eq K^b("proj"-B), quad "Perf"(A) tilde.eq "Perf"(B), $
$ D("Mod"-A) tilde.eq D("Mod"-B), quad D^b("Mod"-A) tilde.eq D^b("Mod"-B). $
若 $A,B$ 均为左诺特环，还得到
$ D^b_("fg")("Mod"-A) tilde.eq D^b_("fg")("Mod"-B). $
反之，无界、有界或左诺特情形下的有界有限生成导出等价均推出导出 Morita 等价，故这样的倾斜复形刻画导出 Morita 等价。]

#proof[取 $T$ 的有界射影代表 $P$，构造非正截断 DG 自同态代数 $Gamma=tau_(<= 0) op("DGEnd")_R(P)$；其零次上同调同构于 $op("End")(T)$。相应 DG 双模给出导出张量函子；倾斜条件验证 Keller 判别法的移位同态双射、完美像与厚生成三项假设，平凡 DG 代数的比较函子遂给出无界导出等价。完美对象的紧性、Milnor 分解以及由正则复形检测的有界性，将等价限制到完美复形、有界射影复形和有界导出范畴；左诺特性再给出有限生成情形。反向结论由完美复形的下降定理及 $A lr([0])$ 的输运得到。]

经典 Morita 等价总提升为导出 Morita 等价，特别包括 $A$ 与 $M_n(A)$（$n>=1$）。导出 Morita 等价保持分裂与正合两种射影 Grothendieck 群，并诱导中心的 $R$-代数同构；对倾斜复形，中心作用 $Z(A) -> Z(op("End")(T))$ 也是同构。因此，中心幂等元只有 $0,1$ 的性质构成障碍。对除环，导出 Morita 等价等价于 $R$-代数同构；交换 $R$-代数也具有同样的刚性。非平凡环不与零环导出 Morita 等价。

#example[上三角矩阵代数的分离][设 $K$ 为域，$T_2(K)$ 为二阶上三角矩阵代数，$e_1,e_2,e_(12)$ 为相应矩阵单位。左理想 $P_1=T_2(K)e_1$、$P_2=T_2(K)e_2$ 满足 $T_2(K) tilde.eq P_1 plus.o P_2$。右乘 $e_(12)$ 的嵌入 $u:P_1 arrow.r.hook P_2$ 给出 $op("Hom")(P_1,P_2)=K u$，而 $op("Hom")(P_2,P_1)=0$。两项 APR 复形 $T_("APR")=P_2 lr([0]) plus.o C(u)$ 是倾斜对象，且 $op("End")(T_("APR"))^"op" tilde.eq T_2(K)$。对象 $S=P_1 lr([-1]) plus.o P_2 lr([0])$ 是严格 silting 而非预倾斜，因为 $op("Hom")(S,S lr([-1])) tilde.eq K$；其对立端同态代数为 $op("End")(S)^"op" tilde.eq K times K$。此外，$P_1 lr([0])$ 是预倾斜但不生成的对象，且 $op("End")(P_1 lr([0]))^"op" tilde.eq K$。两者的分裂射影 Grothendieck 群均为 $bb(Z)^2$，但 $Z(T_2(K)) tilde.eq K$ 而 $Z(K times K)$ 有非平凡幂等元，故 $T_2(K)$ 与 $K times K$ 不导出 Morita 等价。]
