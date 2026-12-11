== Frobenius 理论：完美性、分裂与闭包

对有界集 $P subset.eq bb(R)^d$，记 $L_q(P)=lr(\{u in bb(Z)^d | u/q in P\})$。若 $P$ 的拓扑边界 Lebesgue 测度为零，则
$ lim_(q -> infinity) op("card")(L_q(P)) / q^d = op("vol")(P) $
以边长 $q^(-1)$ 的半开方块铺砌空间，指示函数上的支配收敛给出极限；仿射超平面均为零测集。该条件不可删：有理横坐标的单位方形体积为零，却恰含 $q^2$ 个尺度为 $q^(-1)$ 的格点。

#definition[完美环与完美核][设 $p$ 为素数，$R$ 为交换环且 $p$ 在其中为零。令 $F(x)=x^p$；若 $F$ 为双射，称 $R$ 为 $p$-完美环。完美核
$ R_"perf" = inter.big_(n >= 0) F^n(R) $
是所有迭代像的交；当 $R$ 约化时，它是 $R$ 的最大完美子环。]

#definition[Frobenius 分裂与闭包][Frobenius 分裂是满足
$ sigma(a^p b) = a sigma(b), quad sigma(1) = 1 $
的可加映射 $sigma:R->R$；若 $sigma(I) subset.eq I$，称理想 $I$ 与 $sigma$ 相容。理想 $I$ 的括号幂定义为
$ I^[q] = op("span") lr(\{x^q | x in I\}) $
特征 $p$ 中有 $I^[p^e]=F^e(I)$。再定义
$ I^(1/p^e) = lr(\{x in R | x^(p^e) in I^[p^e]\}), quad I^F = union.big_(e >= 0) I^(1/p^e) $
令 $R^∘$ 为不属于任何极小素理想的元素所成的乘法幺半群；$x in I^*$ 当且仅当存在 $c in R^∘$，使充分大的 $e$ 均满足 $c x^(p^e) in I^[p^e]$。等式 $I^F=I$ 与 $I^*=I$ 分别定义 Frobenius 闭理想与紧闭理想。]

#theorem[完美环的局部性与无穷小刚性][完美性对环同构、任意直积、滤过余极限和局部化稳定，并可在一族生成单位理想的主局部化上，或逐个素理想检验。沿 $F$ 反复取根所得余极限到 $R$ 的典范映射以幂零根基为核；它为同构当且仅当 $R$ 完美，$F$ 满射时 $R$ 模幂零根基同构于该余极限，约化时其像为完美核。若 $A$ 是完美 $R$-代数，则所有 $R$-导数消失，$Omega_(A/R)=0$，故 $A/R$ 形式非分歧；完美环之间的代数形式 étale。若 $f:R->S$ 是 $p$-根式同态，即每个 $b in S$ 的 $b^p$ 属于 $f(R)$，且 $f$ 也是 étale，则 $f$ 为同构。因此 étale 代数的相对 Frobenius 是同构，Frobenius 为 étale 当且仅当环完美，完美环上的 étale 代数仍完美。]

#proof[主开覆盖上的根可相容粘合，故局部性成立。若 $a=b^p$，则 $D(a)=p b^(p-1)D(b)=0$，从而所有导数及 Kähler 微分消失。完美环之间的幂零扩张提升由两侧 Frobenius 双射性得到；相对 Frobenius 在 étale 情形下既 étale 又为 $p$-根式，因而由同构判别为同构。]

括号幂含于普通幂，且正指数不改变根；若理想由 $n$ 个元素生成，则
$ (op("span") s)^(n(q-1)+1) subset.eq (op("span") s)^[q] $
特征 $p$ 中迭代括号幂服从指数加法律，平坦的 $F$ 还使其与交及有限生成商理想可交换。分裂的迭代满足
$ sigma^e(a^(p^e)b)=a sigma^e(b), quad sigma^e(a^(p^e))=a $
故 $F$ 单射且分裂环约化；完美环则有唯一的逆 Frobenius 分裂。分裂对同构、任意直积、局部化、线性可裂子代数及相容商稳定；相容理想构成完全子格，零化子、伴随素理想以及 Noetherian 情形下的极小素理想仍相容。分裂把 $I^[p^e]$ 送回 $I$，故分裂环中 $I^F=I$。一般总有 $I subset.eq I^F subset.eq I^*$；Frobenius 闭包幂等，而在 Noetherian 环中紧闭包幂等，素理想与根式理想紧闭。平坦 Frobenius 或正则性使所有理想紧闭，正规 Noetherian 整环的主理想亦紧闭。

#theorem[Cartier 迹与初始项判别][设 $k$ 为完美环，$Sigma$ 为有限变量集，$S$ 为 $k$ 上的多项式环。令 $Gamma$ 为坐标均属于 $0,dots,p-1$ 的多重指标集；逆 Cartier 算子 $C_gamma$ 由相应系数的唯一 $p$ 次根给出，并满足唯一的展开
$ f = sum_(gamma in Gamma) C_gamma(f)^p X^gamma $
令 $delta_i=p-1$，Frobenius 迹为 $op("Tr")=C_delta$。Kronecker 配对给出
$ S arrow.l.r.double op("End")_(p^(-1))(S) $
若 $op("Tr")(h)=1$，则 $sigma_h(f)=op("Tr")(h f)$ 是分裂，且所有分裂均由此唯一得到；Fedder 判别为
$ sigma_h "与" I "相容" <=> h in (I^[p] : I) $
若多项式 $G$ 关于某单项式序的首项指数为全变量指数，且首项系数的 $p-1$ 次幂为 $1$，则 $op("Tr")(G^(p-1))=1$；所得分裂与每个由 $G$ 的因子生成的理想相容。]

#proof[将单项式按指数模 $p$ 分组并逐系数取根，即得 Cartier 展开及其唯一性。Kronecker 配对给出迹对偶与迹分类，Fedder 判别随即由 $h I subset.eq I^[p]$ 的迹条件得到。初始项情形中只有全变量指数在迹中产生贡献，首项系数的归一化给出迹值 $1$。]

取 $G=product_(i in Sigma) X_i$ 得到标准仿射分裂，它与所有平方自由单项式理想相容；变量枢轴构造则同时相容于各子族生成的理想。若局部环 $R$ 作为标量作用经 $F$ 扭曲的基环上的模是投射的，则真理想 $J$ 的商环分裂可提升为 $J$-相容分裂。闭包链可严格：在 $bb(F)_p[X^2,X^3]$ 中，$X^3 in (X^2)^F$ 而 $X^3 in.not (X^2)$；在 Fermat 三次曲线
$ bb(F)_7[X_0,X_1,X_2]/(X_0^3+X_1^3-X_2^3) $
中，令 $J=(X_0,X_1)$，则 $X_2^2 in J^*$ 而 $X_2^2 in.not J^F$。此外，$bb(F)_p[X_0,X_1]$ 中 $m=(X_0,X_1)$ 满足严格包含 $m^[p] subset m^p$；非约化环中 Frobenius 满射也不必推出完美性。
