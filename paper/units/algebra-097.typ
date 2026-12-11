== 杨–巴克斯特方程的括号与圈集理论

设 $X$ 为集合。对 $r:X times X -> X times X$，以 $r_(12),r_(13),r_(23)$ 表示它在 $X^3$ 各因子上的作用。

#definition[集合论方程][
量子杨–巴克斯特方程、辫方程和五边形方程分别为
$ r_(12) compose r_(13) compose r_(23) = r_(23) compose r_(13) compose r_(12) $，
$ r_(12) compose r_(23) compose r_(12) = r_(23) compose r_(12) compose r_(23) $，
$ s_(23) compose s_(13) compose s_(12) = s_(12) compose s_(23) $。
换位映射 $tau$ 将量子解与辫解互换。若所有坐标平移均双射，称解非退化；若 $r^(21) compose r=op("id")$，称酉，其中 $r^(21)=tau compose r compose tau$。
]

交换性、余交换性及 Long、FS 方程给出 BLS、FS 等类型；Lyubashenko 型解构成全忠实子范畴。

#definition[括号结构][
斜左括号在同一载体上带两个群结构，并满足
$ a dot (b+c)=a dot b-a+a dot c $。
加法交换时称左括号。右括号满足
$ (a+b) dot c=a dot c+b dot c-c $。
兼有两条规律的括号称为双侧括号。弱括号把两个群换成逆半群并满足同一斜左规律；乘法逆半群为 Clifford 半群时称对偶弱括号。
]

群括号中 $1=0$。斜左括号有加法自同构 $lambda_a(b)=-a+a dot b$，且 $lambda_(a dot b)=lambda_a compose lambda_b$；右括号有 $mu_a(b)=b dot a-a$，且 $mu_(a dot b)=mu_b compose mu_a$。弱括号中的 $lambda_a$ 仅为加法自同态。

圈集是带双射左平移并满足 Rump 圈集恒等式的原群；线性圈集还要求载体为交换群，且逆平移保持加法并满足相应复合律。

#theorem[括号、圈集与解][
对斜左括号 $A$，令
$ rho_b(a)=lambda_a(b)^(-1) dot a dot b $，
$ r_A(a,b)=(lambda_a(b),rho_b(a)) $。
则 $r_A$ 是双射、非退化的辫解。对弱括号，以 $rho_b(a)=lambda_a(b)^* dot a dot b$ 代替上式仍得到辫解；加法反向所得解是它的交换相对逆。

固定交换群 $(A,+)$，右括号结构与线性圈集结构一一对应，互逆公式为 $sigma_x=mu_x^(-1)$ 与 $a dot b=sigma_b^(-1)(a)+b$。任意圈集与左非退化酉量子解一一对应，其解映射为
$ R(x,y)=(sigma_y^(-1)(x),sigma_y^(-1)(x) dot y) $。
]

#proof[
分解恒等式 $lambda_a(b) dot rho_b(a)=a dot b$ 及 $lambda,rho$ 的复合律直接给出辫关系。右括号与线性圈集由上述互逆公式恢复；圈集情形则由酉性和第一坐标平移的双射性重构 $sigma$。
]

线性圈集自动非退化，且右括号同态与线性圈集同态对应。$q$-圈集带两种运算，第一种左平移双射并满足混合恒等式；第二种左平移均双射时称正则，正则且两个平方映射均双射时称非退化。正则 $q$-圈集给出双射辫解，非退化 $q$-圈集给出非退化解；每个斜左括号带典范非退化 $q$-圈集。非退化圈集等价于存在对偶运算，有限圈集自动非退化，其收缩仍为非退化圈集当且仅当原圈集非退化。

范畴上，左非退化对合辫解与圈集等价，左非退化对合二次集与左拟群等价；$Delta$-双射性刻画非退化圈集。若 $r$ 为左非退化辫解，其 Soloviev 导出映射为
$ r'(a,b)=(lambda_a(rho_(lambda_b^(-1)(a))(b)),a) $。
它仍为辫解，第一坐标运算自分配，并由剪切双射 $(a,b) mapsto (lambda_a(b),a)$ 与 $r$ Drinfeld 等价；对合时 $r'$ 即换位映射。

非幺环 $R$ 若对每个 $a$ 存在 $b$ 使 $a+b+a ast b=0$，称为 Jacobson 根环。括号上的环乘法定义为 $a ast b=a dot b-a-b$。

#theorem[根环、双侧括号与根基列][
每个元素均幂零的非幺环是 Jacobson 根环；根环中每个元素有唯一双侧拟逆。根环与双侧括号由
$ a compose b=a+b+a ast b $
及 $a ast b=a dot b-a-b$ 互逆对应。

右括号的根基为
$ op("Soc")(A)=op("ker")(mu)=lr(\{ a in A | forall b in A, b ast a=0 \}) $。
其上升根基列满足 $op("Soc")_0(A)=0$，且
$ x in op("Soc")_(n+1)(A) <=> forall a in A, a ast x in op("Soc")_n(A) $。
第 $n$ 项由所有 $n$ 重右结合环乘积消失刻画。对双侧括号，$op("Soc")_n(A)=A$ 当且仅当相应根环中每个 $(n+1)$ 重乘积均为零。
]

右理想是 $mu$-不变的乘法子群，并自动成为加法子群；正规右理想给出商括号。右括号模等价于乘法群的反群到 $op("Aut")(M)$ 的群同态。右括号的典范圈集非退化，其收缩同构于按根基作加法商所得的括号。

Płonka 和把交半格上的左自分配原群粘合，指标投影把运算送到交。强半格解丛则由带解的纤维 $X_alpha$ 及相容连接映射组成，总空间为 $union.sq.big_(alpha in Y) X_alpha$。

#proposition[半格构造与五边形分解][
强半格总映射先把两个元素下降到指标交所在的纤维，再施以该纤维的解；若所有纤维均为辫解，则总映射也是辫解。若各纤维满足 $r_alpha^m=op("id")$，则总映射满足 $R^(m+1)=R$；特别地，对合纤维给出 $R^3=R$。

另一方面，写 $x dot y=(s(x,y))_1$、$theta_x(y)=(s(x,y))_2$。映射 $s$ 满足五边形方程，当且仅当 $dot$ 结合且
$ theta_x(y) dot theta_(x dot y)(z)=theta_x(y dot z) $，
$ theta_(theta_x(y))(theta_(x dot y)(z))=theta_y(z) $。
对合五边形解必交换且非退化。
]

在有限集上，Kashaev–Sergeev 反变线性化给出线性五边形算子；群上的五边形解由正规子群、右横截及选择函数刻画。强半格斜左括号的总空间是对偶弱括号，其左、右映射半群均为 Clifford 半群。有限非平凡斜左括号的辫置换具有正偶数阶。

例子表明这些条件彼此独立：$bb(Z)/4bb(Z)$ 上有非平凡双侧括号，六阶二面体左括号却不是双侧括号；严格上三角 $3 times 3$ 矩阵环给出无限非交换双侧括号；存在根基列恒平凡的八元右括号；五元 Brandt 半群 $B_2$ 是弱括号但不是对偶弱括号。
