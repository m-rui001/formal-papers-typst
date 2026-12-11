== 外幂上的分解准则、余乘法与 Pfaffian 理论

设 $R$ 为交换环，$V$ 为 $R$-模，记外代数为 $Lambda(V)$，其 $d$ 次齐次部分为 $Lambda_R^d V$。对 $alpha in V^*$，对偶内乘 $i_alpha$ 是零二次型 Clifford 收缩在外幂上的限制；在纯楔上
$ i_alpha(v_0 and dots and v_r) = sum_(j=0)^r (-1)^j alpha(v_j) v_0 and dots and hat(v_j) and dots and v_r. $
这些内乘与左外乘关于行列式配对互为伴随，并满足分次导子规则、平方为零及反交换性。逐次内乘给出对偶外代数的作用；能写成若干向量之楔的齐次元素称为可分解的。

#theorem[Weitzenböck–Gautheron 判别准则][
设 $K$ 为任意域，$V$ 为有限维 $K$-向量空间，且 $r>=2$。则 $theta in Lambda_K^(r+1)V$ 可分解，当且仅当它满足 Weitzenböck 二次交换恒等式。若对偶向量 $beta_0,dots,beta_r$ 满足
$ chevron.l beta_0 and dots and beta_r, theta chevron.r=1, $
则归一化重构公式把 $theta$ 写成由带符号的对偶 $r$-向量内乘所得各因子的纯楔。
]
#proof[纯楔方向由删因子公式直接验证；反向利用归一化重构，并以下交换恒等式消去交叉项。]

条件 $r>=2$ 是锐利的：$r=1$ 时该二次恒等式对所有双向量恒成立。三向量 $theta$ 可分解，当且仅当对所有 $alpha,beta in V^*$ 都有
$ (i_alpha theta) and (i_beta theta)=0. $
特别地，外平方非零的双向量不可分解。

对非负整数 $p,q$，无洗牌余乘法
$Delta_(p,q):Lambda_R^(p+q)V -> Lambda_R^p V times.o Lambda_R^q V$
由配对外乘沿张量积映射下降得到，不需要在 $R$ 中除以阶乘。令 $I$ 为全部指标组成的有序集，则
$ Delta_(p,q)(v_0 and dots and v_(p+q-1)) = sum_(S subset.eq I, abs(S)=p) epsilon(S) v_S times.o v_(I without S), $
其中 $v_S$ 表示按递增次序取得的楔积，$epsilon(S)$ 是相应无洗牌排列的符号。它对线性映射自然，并满足余单位性、余结合性及 Koszul 分次余交换性；若 $mu_(p,q)$ 为外乘，则
$ mu_(p,q)(Delta_(p,q)(theta))=binom(p+q,p)theta. $

#proposition[余乘法对偶与 Laplace 展开][
在相应行列式配对下，对偶空间上的外乘与 $Delta_(p,q)$ 互为伴随。因而任意交换环上的 $(p+q)$ 阶矩阵沿前 $p$ 行或列与其余 $q$ 行或列的 Laplace 展开，均由互补主子式之积组成，并带有无洗牌符号。
]
#proof[在纯楔上按指标子集展开，再将张量积配对分解为两个行列式配对即可。]

自同态 $f$ 在外代数上诱导无穷小导子 $D_f$，其 $d$ 次部分记为 $D_f^d$；同时诱导乘法性的外幂映射 $Lambda^d f$。标准坐标下，后者由 $d$ 阶复合矩阵表示。

#theorem[Sylvester–Franke 迹公式][
设 $V$ 有有限基，其基数为 $n$，且 $1<=d<=n$。则
$ op("tr")(D_f^d)=binom(n-1,d-1)op("tr")(f). $
在次数零及 $d>n$ 时，相应迹均为零。
]
#proof[对由 $d$ 元子集组成的外幂基求对角系数；每个原基指标恰出现在 $binom(n-1,d-1)$ 个子集中。]

复合矩阵的行列式等于 $Lambda^d f$ 的行列式。若模的秩至少为 $k+1$，则 $Lambda^k f=upright("id")$ 当且仅当 $f$ 是标量自同态且其标量的 $k$ 次幂为一；自同构情形相同。最高次外幂上任意行列式为一的自同态均恒等，说明秩界是锐利的。

交替双线性形式 $omega$ 的 $m$ 次除幂给出 $Lambda_R^(2m)V$ 上的线性泛函 $D_m(omega)$；对有序基 $b$ 定义
$ op("Pf")_b(omega)=D_m(omega)(b_1,dots,b_(2m)). $
更一般地，对大小为 $L m$ 的有序基 $b$ 和 $omega in Lambda_R^L V$，超 Pfaffian $op("HPf")_(L,m)(b,omega)$ 由含首指标的 $L$ 元子集上的带符号坐标递推定义，同样不需要除以 $m!$ 或 $2$。记 $I_b$ 为顶次数外积分。

#theorem[超 Pfaffian 的阶乘恒等式][
若 $L$ 为正偶数，$b$ 为大小 $L m$ 的有序基，且 $omega in Lambda_R^L V$，则在交换环 $R$ 中有
$ m! op("HPf")_(L,m)(b,omega)=I_b(omega^m). $
]
#proof[将递推式按首块分组，并用补指标投影的顶积分公式计算其余各项。]

当 $L=2$ 时，超 Pfaffian 与矩阵 Pfaffian 一致。偶次数下成立行列式等变性
$ op("HPf")_(L,m)(b,Lambda^L f omega)=op("det")(f)op("HPf")_(L,m)(b,omega), $
并满足基变换律、指标反转不变性及可分解 $L$-向量的消失律。分块补投影与多项式幂展开进一步把相关顶积分化为后缀超 Pfaffian 的阶乘倍。

对 $2m$ 阶矩阵 $A$，以其严格上三角元构造交替双线性形式，即得特征无关的矩阵 Pfaffian。除幂的顶外积分解给出
$ D_m(omega)(v_1,dots,v_(2m))=op("Pf")_b(omega)op("det")_b(v). $
对交替矩阵还有合同公式
$ op("Pf")(B^T A B)=op("det")(B)op("Pf")(A), $
以及标量齐次性、首行展开、块对角乘法性和环同态自然性。

#theorem[Cayley 恒等式][
设 $R$ 为任意交换环，$A$ 为 $2m$ 阶交替矩阵，即 $A^T=-A$ 且对角元全为零。则
$ op("Pf")(A)^2=op("det")(A). $
]
#proof[比较除幂的顶外积分解与行列式的多线性展开，并将所得恒等式归结到泛交替矩阵。]

奇数阶交替矩阵的行列式在任意特征下均为零。特征二中，未经除幂修正的外幂平方可能恒为零，而 Pfaffian 仍非零；Cayley 恒等式中的零对角条件也不可省略。

对偶数元指标集 $S$，以 $A_S$ 表示相应主子矩阵，并定义主子 Pfaffian 为 $op("Pf")(A_S)$。泛交替矩阵的主子 Pfaffian 对严格上三角变量的偏导数，是删去相应两个指标后的带符号主子 Pfaffian。以补主子 Pfaffian 为下三角元构造的交替矩阵称为 Pfaffian 伴随矩阵 $op("Pfadj")(A)$；它满足
$ op("Pfadj")(A)A=op("Pf")(A)upright("id"), $
并给出任意行的余子式展开。

#theorem[Pfaffian 的 Jacobi 互补子式恒等式][
设 $G$ 为 $2(k+m)$ 阶交替矩阵，$S$ 与 $T$ 分别为前 $2k$ 个和后 $2m$ 个指标。若 $op("det")(G)$ 为单位，则
$ op("Pf")(G_S)=op("Pf")(G)op("Pf")((-G^(-1))_T). $
其普遍多项式版本以 Pfaffian 伴随矩阵代替逆矩阵，因而无需可逆性；按任意排列选取互补指标时还须加入排列符号。
]
#proof[将普遍伴随恒等式代入 $op("Pfadj")(G)=op("Pf")(G)G^(-1)$，再由 Cayley 恒等式取得所需单位性。]

在赋范域且 $2!=0$ 时，沿交替方向 $H$ 的 Fréchet 导数为
$ frac(1,2)op("tr")(op("Pfadj")(A)H). $
若 $A$ 可逆，代入伴随矩阵公式即得以 $op("tr")(A^(-1)H)$ 表示的 Jacobi 逆迹公式。
