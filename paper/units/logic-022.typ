== 抽象代数逻辑的代数化、约化与桥接定理

设 $L$ 为一阶语言，$X$ 为变量集，$cal(T)_L(X)$ 为其项代数，公式即项。结构语句逻辑 $Lambda$ 是满足自反性、单调性、割以及一致代换封闭性的推演关系，集合结论按逐项推演理解；每个有效推演都有有限前提集见证时，称为有限型逻辑。逻辑矩阵由一个 $L$-结构及其指定子集组成，记作 $M=lr(chevron.l A,F chevron.r)$，矩阵推演 $Gamma models_M phi$ 表示每个使 $Gamma$ 中公式均取指定值的赋值也使 $phi$ 取指定值；验证 $Lambda$ 全部规则的矩阵称为模型，推演完全相同时称为特征矩阵。对结构类 $K$，等式推演 $Theta models_K (s approx t)$ 表示在每个 $A in K$ 中满足 $Theta$ 的赋值均满足 $s approx t$，它在代换、子结构嵌入和直积下保持不变；$A$ 的子集若是某个矩阵模型的指定集，便称为 $Lambda$-滤子。

#definition[代数化与等价公式][
设 $tau$ 为一元定义方程组，$rho$ 为二元公式组；$tau(phi)$ 是将 $phi$ 代入 $tau$ 所得的方程集，$rho(s,t)$ 是将 $s,t$ 代入 $rho$ 所得的公式集。称 $Lambda$ 相对于 $K$ 由 $(tau,rho)$ 代数化，若对任意 $Gamma,phi,psi$ 有
$ Gamma tack.r_Lambda phi <=> tau(Gamma) models_K tau(phi) $
以及
$ lr(\{phi approx psi\}) equiv_K tau(rho(phi,psi)), $
其中第二个关系表示两组方程可互相推出；若 $tau,rho$ 均可取为有限集，则称 $Lambda$ 有限代数化。代数化条件同时给出反方向的翻译：$E models_K e$ 当且仅当 $rho(E) tack.r_Lambda rho(e)$，且每个 $phi$ 与 $rho(tau(phi))$ 可互相推出。$rho$ 满足自反性与分离律时称为原代数公式；若还具有对称性、传递性并对所有函数符号满足替换规则，则称为同余公式，相应逻辑分别称为原代数逻辑与等价逻辑。
]

记 $K^*$ 为满足 $K$ 中全部等式 Horn 蕴含的结构类；$A$ 上的同余若使其商结构属于 $K^*$，便称为相对 $K^*$-同余。

#theorem[等价代数语义与 Blok–Pigozzi 同构][
若 $Lambda$ 相对于 $K$ 代数化，则 $K^*$ 对同构、子结构和任意直积封闭，且仍是 $Lambda$ 的代数化类；任意两个代数化类诱导相同的等式推演，因此代数化 $Lambda$ 的等式簇至多一个，等价公式组在逐点可互推的意义下唯一。对每个结构 $A$，$Lambda$-滤子格与相对 $K^*$-同余格保序同构：
$ op("Fi")_Lambda(A) arrow.l.r.double op("Con")_(K^*)(A). $
代数化还可内在刻画为存在同余公式 $rho$ 与定义方程 $tau$，使每个 $phi$ 与 $rho(tau(phi))$ 可互推；Rasiowa–Sikorski 蕴含逻辑即由 $tau(x)=lr(\{x approx (x -> x)\})$ 及 $rho(x,y)=lr(\{x -> y,y -> x\})$ 有限代数化。
]
#proof[
代数化翻译使推演与等式推演互相还原，故等式推演不依赖代数化类的选取；同构、子结构和直积保持 Horn 蕴含，给出 $K^*$ 的闭包性质。滤子 $F$ 对应于由 $rho^A(a,b) subset.eq F$ 定义的同余，反向对应由 $tau$ 在相对同余中的取值给出，往返条件保证二者互逆。
]

设 $F subset A$。同余 $theta$ 与 $F$ 相容，是指 $theta$ 等价的两个元素对 $F$ 具有相同的隶属关系。莱布尼茨同余 $Omega^A(F)$ 由参数一元多项式对 $F$ 的不可分辨性定义，是最大的相容同余；相对于 $Lambda$ 的 Suszko 同余 $tilde(Omega)^A_Lambda(F)$ 是所有包含 $F$ 的 $Lambda$-滤子 $G$ 的 $Omega^A(G)$ 的交。矩阵称为莱布尼茨约化的，若 $Omega^A(F)=bot$；模型称为约化模型，若它是 $Lambda$-模型且 $tilde(Omega)^A_Lambda(F)=bot$；$op("Alg")(Lambda)$ 表示所有约化模型载体结构组成的类。矩阵对相容同余取商不改变其矩阵推演，Suszko 商保持原模型的全部推演且是约化模型；若 $Lambda$ 可代数化，则在每个 $Lambda$-滤子上两种同余重合，两种约化模型概念一致，且每个代数化类都包含于 $op("Alg")(Lambda)$。在纯代数语言下，若 $M$ 是有限约化特征矩阵，则 $Lambda$ 相对于 $op("Alg")(Lambda)=op("ISP")(lr(\{A\}))$ 代数化；若 $Lambda$ 是 $n$-值逻辑，则每个有限特征矩阵的基数均不小于 $n$。

称二元公式集 $I$ 为演绎—分离集，若 $Gamma union lr(\{phi\}) tack.r_Lambda psi <=> Gamma tack.r_Lambda I(phi,psi)$。Craig 插值要求从 $Gamma tack.r phi$ 中析出只使用两侧公共变量的中间公式集，Maehara 插值还允许结论一侧带有附加前提；合并性质要求两个同态嵌入能够拼入同一扩张，相对同余延拓性质要求子结构上的相对同余能够延拓，相干簇是指有限呈现代数的有限生成子结构仍有限呈现。

#theorem[代数—语法桥接定理][
设 $Lambda$ 为有限型逻辑，并相对于等式簇 $V$ 有限代数化，则 $Lambda$ 具有演绎—分离定理当且仅当它具有有限演绎—分离集，也当且仅当 $V$ 具有方程可定义主同余。若 $K$ 是 $Lambda$ 的等价代数语义，则 $K$ 的合并性质推出 $Lambda$ 的 Craig 插值，而 Maehara 插值等价于合并性质与相对同余延拓性质同时成立；相应的有限型版本可选取有限插值集。若 $K$ 还是相干等式簇，且 $Lambda$ 有限型、有限代数化，则右演绎一致插值等价于 $K$ 的相干性与 Maehara 插值同时成立，并推出有限 Maehara 插值。
]
#proof[
Blok–Pigozzi 同构把演绎—分离中的前提消去翻译成主同余的方程定义，反向构造利用 Mal'cev 链和一元多项式表示。插值问题经相对同余对应为合并与同余延拓，一致插值则对应于有限呈现及相干性；有限型假设负责从所得公式族中抽取有限子集。
]
