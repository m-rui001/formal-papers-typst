== 幺半群作用与群代数的结构

设 $S$ 为幺半群，$M$ 为左 $S$-作用；右作用可经对立幺半群化为左作用。

#definition[作用同余与有限呈示][
作用同余是与标量乘法相容的等价关系，其商继承作用。由关系 $r$ 生成的同余是包含 $r$ 的最小者，并可由有限链刻画。子作用的 Rees 同余把该子作用缩成一个类。自由作用 $F_S(X)=X times S$ 的作用为 $t dot (x,s)=(x,t s)$，其等变映射由生成元上的取值唯一决定。有限生成、单项生成和有限呈示分别由有限生成集、单个轨道以及有限生成自由作用的有限生成商刻画。称 $S$ 左相干，若有限呈示左作用的每个有限生成子作用仍有限呈示；右相干性定义于对立幺半群。
]

#theorem[作用商、并合与相干性][
等变映射满足 $M/op("ker")f tilde.eq op("im")f$；若 $c<=d$，则 $(M/c)/(d/c) tilde.eq M/d$，且 $M/c$ 上的同余与 $M$ 上包含 $c$ 的同余保序对应，子作用情形给出菱形同构。并合余积由余积模去识别两腿在公共作用上的像的生成同余得到，故具有泛性质；若对侧映射单射，则本侧典范腿单射，两侧均单射时两像的交恰为公共作用的像。有限呈示对有限生成商、底作用有限生成的二元并合，以及交有限生成的子作用并封闭。对任意作用，其有限生成子作用均有限呈示，当且仅当任意两个单生成子作用的交及各元的零化子同余均有限生成；Gould 定理据此把相干性化为有限生成自由作用的有限生成商上的同一条件。
]

#proof[
生成同余的链式刻画给出商映射的泛性质，从而得到同构与对应定理。把余积模去识别两腿像的生成同余即得并合及其单射性准则。有限生成关系在商、并合和子作用并中的传递给出有限呈示的封闭性。
]

现设 $R$ 为交换环，$G$ 为群，$R[G]$ 为有限支撑的群代数。增广映射为 $epsilon(sum_g a_g g)=sum_g a_g$，其核记为 $Delta$。模维数子群定义为 $D_n(R[G])=lr(\{g in G | g-1 in Delta^n\})$。对子群 $H$，由 $h-1$ 生成的相对增广理想所给出的线性商是左陪集上的有限支撑函数空间；$H$ 正规时左右相对增广理想相同。理想 $Delta^n$ 由词积 $(1-g_1)dots.c(1-g_n)$ 线性张成；在特征零域上，对有限生成群有 $Delta^2=Delta$ 当且仅当其阿贝尔化有限。

固定素数 $p$，令 $Gamma_n(G)$ 为限制下 $p$-中心列，并令 $cal(M)_k(G)$ 为由所有 $p^k$ 次幂生成的子群。在 $bb(Q)[S_n]$ 中，令 $l_n^k=sum_(op("des")(sigma)=k-1) sigma$，$N_n=sum_(i=0)^(n-1)c_n^i$，其中 $c_n$ 为循环移位。以 Worpitzky 多项式 $W_(n,j)(X)=binom(X-j+n,n)$ 的 $X^p$ 系数 $a_n^(p,j)$ 定义欧拉幂等元 $e_n^(p)=sum_(j=1)^n a_n^(p,j)l_n^j$。

#theorem[群代数的主要结构定理][
（1）若 $R$ 为整环且 $I$ 有限，则 $L=R[bb(Z)^I]$ 的单位恰为 $c x^alpha$，其中 $c in R^times$、$alpha in bb(Z)^I$。每个 $R$-代数自同构均由 $lambda in (R^times)^I$ 和 $M in "GL"_I(bb(Z))$ 唯一决定，并满足 $x_i -> lambda_i x^(M e_i)$；自同构群是相应标量群与整数矩阵群的半直积。

（2）若 $G$ 有限阿贝尔，则 $K[G] tilde.eq product_(chi in op("Hom")(G,K^times))K$ 当且仅当 $K$ 含有各元素阶的相应本原单位根且这些阶在 $K$ 中非零；分裂坐标仅差置换。若扭群代数分裂为有限个 $K$ 的直积，则扭曲因子为上边界，并分级同构于普通群代数。特别地，在特征零的代数闭域上，有限生成阿贝尔群代数是有限个 Laurent 多项式整环的非空直积，因而只有有限多个有限维子代数。

（3）若 $F$ 的特征为 $p$，$G$ 为有限 $p$-群，则存在带非降权重的元素 $x_1,dots,x_t$，使 $product_(r=1)^t(x_r-1)^(e_r)$（$0<=e_r<p$）构成与 $Delta$ 的幂滤过相容的基，且 $D_n(F[G])=Gamma_n(G)$。此时 $F[G]$ 为局部环；若 $Delta^M=0$、$Gamma_N(G)=1$，则
$ sum_(i=0)^M op("dim")_F(Delta^i/Delta^(i+1))X^i = product_(w=1)^(N-1)(sum_(j=0)^(p-1)X^(j w))^(op("log")_p abs(Gamma_w(G)/Gamma_(w+1)(G))) $。
有限交换 $p$-群的模群代数同构时，它们作为群同构。

（4）对任意含幺结合环 $R$，$R[G]$ 为素环当且仅当 $R$ 为素环且 $G$ 没有非平凡有限正规子群；它左 Artin 当且仅当 $R$ 左 Artin 且 $R$ 平凡或 $G$ 有限；它半单 Artin 当且仅当 $R$ 半单 Artin，且 $R$ 平凡，或 $G$ 有限并且 $abs(G)$ 在 $R$ 中可逆。

（5）对 $n>=1$ 有 $sum_(p=1)^n e_n^(p)=1$，且 Loday  intertwining 恒等式为 $e_(n+1)^(p)N_(n+1)=iota(e_n^(p-1))N_(n+1)=N_(n+1)iota(e_n^(p-1))$；取逆线性反自同构得到其对偶形式。
]

#proof[
Laurent 代数的结论由有限支集单项式乘法的支集比较得到，矩阵作用给出自同构的合成与逆。特征标幂等元的正交性给出 Fourier 分裂，扭曲情形由上边界所诱导的分级同构归约。阿贝尔情形再结合有限生成阿贝尔群的结构定理。Jennings 基逐步过滤增广理想的幂，并恢复限制下 $p$-中心列的因子；Dietzmann 引理和陪集分解则给出 Connell 的三个判别。下降分层、循环陪集分解及 Worpitzky 递推给出欧拉幂等元的单位分解与 intertwining 恒等式。
]

令 $cal(C)$ 为 $G$ 的共轭类集合。类迹是线性映射
$ tau(sum_g a_g g)=sum_(C in cal(C))(sum_(g in C)a_g)[C] $，
而 $epsilon_C(x)=tau(x)(C)$ 称为共轭类 $C$ 的部分增广。增广为 $1$ 的群代数单位称为正规化单位。

#theorem[类迹、中心与扭单位][
类迹是迹性的，并在群代数单位的共轭作用下不变；交换环上有 $op("ker")tau=[R[G],R[G]]_R$，从而循环商线性同构于 $R^((cal(C)))$。群代数中心以有限共轭类和为基；在非平凡系数环上，中心退化为标量子代数当且仅当有限共轭中心平凡。对有限群及 $x in bb(C)[G]$，Luthar–Passi 公式与加权 Parseval 恒等式分别为
$ abs(G)epsilon_y(x)=abs(y^G)sum_i chi_i(x)op("conj")(chi_i(y)) $，
$ abs(G)sum_C norm(epsilon_C(x))^2/abs(C)=sum_i norm(chi_i(x))^2 $。
若 $u$ 是 $bb(Z)[G]$ 中非平凡的有限阶正规化单位，则 Berman–Higman 定理给出 $epsilon_1(u)=0$；若 $u^n=1$ 且 $op("ord")(g) divides.not n$，Hertweck 支撑定理给出 $epsilon_(g^G)(u)=0$。Cohn–Livingstone 定理断言 $op("ord")(u) divides op("exp")(G)$；当 $r$ 与 $n$ 互素时，Margolis–del Río 公式为 $epsilon_C(u^r)=sum_(D^r=C)epsilon_D(u)$。素数阶正规化单位的部分增广仅支撑在同阶共轭类上，故其素数谱与 $G$ 相同。
]

#proof[
类迹把共轭元素合并，故在交换环上零化交换子，而共轭类代表元给出满射。不可约特征标的正交关系给出部分增广的特征标展开及 Parseval 恒等式。单位共轭不变性与 Fourier 投影给出 Berman–Higman 和 Hertweck 的消失结论；分圆域的 Galois 作用给出互素幂公式，素数幂模同余则推出 Cohn–Livingstone 定理。
]

加权 Parseval 关系还给出有限阶元的界 $sum_C norm(epsilon_C(u))^2/abs(C)<=1$ 与 $norm(epsilon_y(u))^2<=abs(y^G)$；对幂等元 $e$ 更有 $norm(epsilon_y(e))^2<=abs(y^G)op("Re")(epsilon_1(e))$。例如 $bb(Q)[C_2]$ 完全分裂，而 $bb(Q)[C_4]$ 不分裂；$bb(F)_2[C_4]$ 与 $bb(F)_2[V_4]$ 的分级维数不同，因而不作为 $bb(F)_2$-代数同构。
