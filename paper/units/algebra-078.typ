== 星代数的形式参数、正性与结构

设 $R$ 为含幺结合星环，以 $a^\*$ 表示对合。中心元 $epsilon$ 满足 $epsilon in Z(R)$ 与 $epsilon epsilon^\*=1$ 时称为对称元。给定加法子群 $Lambda$，若
$ lr(\{a-epsilon a^\* | a in R\}) subset.eq Lambda subset.eq lr(\{a in R | a=-epsilon a^\*\}) $
且对 $a in Lambda$、$x in R$ 有 $x^\* a x in Lambda$，则称 $Lambda$ 为 Bak $epsilon$-形式参数。其共轭对偶为 $Lambda^\*=lr(\{a in R | a^\* in Lambda\})$；使 $Lambda$ 在左乘下稳定的中心自伴元组成标量子环。理想 $I$ 满足 $a in I$ 蕴含 $a^\* in I$ 时称为星闭理想。

#lemma[形式参数的保持][若 $Lambda$ 为 $epsilon$-形式参数，则其共轭对偶是 $epsilon^\*$-形式参数。沿满的保星环同态，其像仍为相应形式参数；模去星闭双边理想后亦然。任意含幺星环的 Jacobson 根均为星闭理想，故可在模去该根后取形式参数的像。在 $R[X]$ 上逐项共轭系数并固定 $X$ 时，系数均属于 $Lambda$ 的多项式构成 $C(epsilon)$-形式参数，并对标量子环中的仿射平移稳定。若 $S$ 为中心自伴的 Ore 子幺半群，则
$ Lambda_S=lr(\{a/(s^\*s) | a in Lambda, s in S\}) $
是 $R[S^{-1}]$ 中的形式参数，且其中多项式的系数可以统一清分母。]

在交换星半环 $R$ 上，由自伴不定元 $X_i$ 生成的自由含幺星代数以词单项式为 $R$-模基；对合反转词序并共轭系数，词系数唯一确定元素，任意自伴族唯一延拓为保星同态。增广把各 $X_i$ 送到零，其核为增广理想。复线性泛函 $phi$ 满足 $phi(1)=1$ 与 $phi(a^\*a)>=0$ 时称为态；条件正定泛函满足 $psi(1)=0$，并在增广理想上非负。态减去增广泛函仍为条件正定泛函。词次数与 Helton 的 Gram 矩阵引理给出平方和的线性矩阵刻画，并可由截断矩矩阵表述能量极小态的一、二阶条件。对一般自由星多项式代数，二元关系先取对合闭包，再模去所生成的理想同余；从商出发的保星同态恰与湮灭该关系的原同态一一对应。

对自伴元 $x,y$，Jordan 和 $x y+y x$ 自伴，而 Lie 交换子 $x y-y x$ 斜自伴。交换星幺半群上的范数 $x arrow.r x x^\*$ 是乘法同态，可逆元的比值 $u^\*u^{-1}$ 落在酉群中。斜 Hermitian 型满足 $B(x,y)^\*=-B(y,x)$，其符号判别式为
$ Delta(M)=(-1)^(n(n-1)/2)op("det") M $。
保型自同构组成酉等距群；对反射配对，子空间根链依次经过 $X inter X^perp$、$X+X^perp$ 与 $(X inter X^perp)^perp$。另一方面，若 $A$ 为带乘法和相容对合的 $R$-模，子模乘积 $op("span")_R(V W)$ 与子模对合 $V^\*=lr(\{a in A | a^\* in V\})$ 使子模格成为带对合的 quantale；乘积左分配于任意并，对合反转乘法，并具有保星同态下的函子性。矩阵单位子空间说明这种乘法一般不交换。

称星环 $K$ 很适当，若有限和 $sum_(i=1)^n a_i^\*a_i=0$ 蕴含所有 $a_i=0$；很适当蕴含适当。

#definition[平方和锥与 Loewner 序][平方和锥是
$ Sigma^2 K=lr(\{sum_(i=1)^n a_i^\*a_i | n in bb(N), a_i in K\}) $，
即由 Hermitian 平方生成的加法子幺半群。定义 $a <=_L b$ 当且仅当 $b-a in Sigma^2 K$；所得关系在任意星环上为预序，在很适当星环上为偏序。]

平方和锥对合同、保星同态及矩阵合同封闭。实子空间 $V$ 中的 $u$ 称为序单位，若对每个自伴的 $v in V$，存在 $r>=0$ 使 $v+r u in Sigma^2 K$。若赋范星环的内积满足
$ chevron.l a b, c chevron.r=chevron.l b, a^\* c chevron.r $，
则称其与伴随相容；此时该星环很适当。矩阵的 Frobenius 内积满足这一恒等式，并给出酉乘法的等距性及正交投影的勾股公式。

#theorem[有限维结构定理][设 $A$ 为有限维含幺很适当星代数。若基域为 $bb(R)$，则有保星同构
$ A tilde.eq product_(rho) "Mat"_(d_rho)(D_rho), quad D_rho in lr(\{bb(R),bb(C),bb(H)\}) $，
其中各 $d_rho$ 为正整数，各块取标准对合；若基域为 $bb(C)$，则
$ A tilde.eq product_(rho) "Mat"_(d_rho)(bb(C)) $。
若 $A$ 还带有伴随相容内积，则存在正权 $c_rho$，使各块映射 $pi_rho$ 满足
$ chevron.l a, b chevron.r=sum_(rho)c_rho chevron.l pi_rho(a), pi_rho(b) chevron.r, quad norm(a)^2=sum_(rho)c_rho norm(pi_rho(a))^2 $。]
#proof[很适当性迫使有限维代数半单；应用半单代数的矩阵块分解与实除代数分类，并检查对合即得各块。将内积经结构同构搬到各块后，伴随恒等式逐块迫使它成为 Frobenius 内积的正标量倍。]

#theorem[合同标准形][令 $I_(p,q)$ 为含 $p$ 个 $1$ 与 $q$ 个 $-1$ 的对角阵。在 $bb(R)$、$bb(C)$ 与 $bb(H)$ 上，每个可逆 Hermitian 矩阵均共轭合同于某个 $I_(p,q)$，且精确合同唯一确定符号 $(p,q)$。复可逆对称矩阵转置合同于单位阵；特征不为二的域上，可逆反对称矩阵维数为偶数并合同于标准交替块。复斜 Hermitian 矩阵在允许乘以非零标量时合同于满足 $q<=p$ 的符号对角阵，四元数斜 Hermitian 矩阵则共轭合同于 $i I$。]
#proof[对 Hermitian 型作正交分解，正、负子空间的维数给出惯性及其唯一性。复对称型利用各向同性向量分裂，反对称型在特征不为二时逐对配成标准块；斜 Hermitian 情形再分别归约到符号型或纯虚数单位块。]

有限维交换很适当实星代数是有限个 $bb(R)$ 与 $bb(C)$ 的乘积，交换复情形是有限个 $bb(C)$ 的乘积。$bb(R)$、取复共轭的 $bb(C)$ 及实四元数代数均很适当；$bb(C)$ 取平凡对合时虽适当却不很适当，因为 $1^\*1+i^\*i=1+i^2=0$。四元数块与非交换矩阵块 $"Mat"_2(bb(R))$ 分别说明上述分类不能删去四元数因子与大于一的块大小。
