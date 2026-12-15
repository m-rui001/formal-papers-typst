== 有界对称域：Jordan 三元系、Bergman 核与矩阵模型

设 $E$ 为复内积空间。$E$ 上的正 Hermitian Jordan 三元系由满足共轭对称性的三重积 $\{u,v,w\}$ 给出，它对第一、第三变量复线性，对第二变量共轭线性。

#definition[基本算子][
记 $D(u,v)w=\{u,v,w\}$，$Q(u)v=frac(1,2)\{u,v,u\}$，$B(u,v)=I-D(u,v)+Q(u)Q(v)$。若 $norm(e)=1$ 且 $\{e,e,e\}=2e$，称 $e$ 为单位三幂等元；若 $\{u,u,v\}=0$，称 $u,v$ 箱正交。
]

正性给出
$ abs(lr(chevron.l y, \{u,u,x\} chevron.r))^2 <= op("Re") lr(chevron.l x, \{u,u,x\} chevron.r) op("Re") lr(chevron.l y, \{u,u,y\} chevron.r). $
取 $x=v$ 时，$lr(chevron.l v,\{u,u,v\}) chevron.r=0$ 当且仅当 $\{u,u,v\}=0$。

#theorem[正交框的坐标化][
设 $(e_i)$ 两两箱正交且都是单位三幂等元。则 $(e_i)$ 为 Hilbert 正交规范族；当 $i,j,k$ 不全相等时 $\{e_i,e_j,e_k\}=0$。因而
$ \{sum_i c_i e_i, sum_i d_i e_i, sum_i f_i e_i\} = sum_i 2 c_i overline(d_i) f_i e_i . $
]

为描述相应的 Bergman 核，引入归一化半多项式核。

#definition[归一化半多项式核][
设 $H:E times E -> bb C$ 关于第一变量全纯、第二变量反全纯，由有限多个全纯多项式模的实幂构成，并满足 $H(z,0)=H(0,xi)=1$ 及 $H(xi,z)=overline(H(z,xi))$。则称 $H$ 为归一化半多项式核。
]

核的实对角 $z |-> op("Re") H(z,z)$ 实解析，且核类对逐点乘积与连续复线性拉回封闭。在复 Hilbert 空间上 $1-lr(chevron.l xi,z chevron.r)$ 是此类核；$2 times 2$ 矩阵域的标准分母为 $1-lr(chevron.l W,Z chevron.r)+op("det")Z overline(op("det")W)$。在平衡域上，Levi 型的相等导致负对数核的实幂乘积恒等；圆盘情形进一步迫使相关指数为整数。

对开集 $U$ 及 Haar 测度 $mu$，$U$ 上全纯平方可积函数构成 Bergman 空间，其再生核记为 $K_U$。势 $Phi_U(z)=log op("Re") K_U(z,z)$ 的 Levi 型给出 Bergman Kähler 度量。由此可定义 Wirtinger 导数、Christoffel 算子与全纯第二基本形式；第二基本形式对称，全测地全纯映射在复合与坐标切片下保持。

#theorem[Bergman 核][
$K_U$ 满足共轭对称及再生公式
$ integral_U K_U(z,w) f(w) dif mu(w)=f(z) quad (z in U) . $
复现 $w$ 处赋值的全纯平方可积函数必等于 $K_U(dot.op,w)$。若有界平衡域 $U$ 含 $0$，则 $K_U(z,0)=(mu(U))^(-1)$；在双全纯变换 $phi$ 下
$ K_U(z,w)=K_U(phi(z),phi(w)) op("det") d phi_z overline(op("det") d phi_w) . $
乘积域的核为各因子核之积；对角值恒正。
]

有限维情形中，Harish–Chandra 有界对称域由正 Hermitian Jordan 三元系、其有界域、秩 $r$、一般范数 $N$、Peirce 维数 $p$ 与传递对称群组成，亏格为 $p+2$。标准势与度量由
$ Phi_D(z)=-log op("Re") N(z,z), quad g_D=partial overline(partial) Phi_D $
给出。一次情形即复 Hilbert 单位球，其势为 $-log(1-norm(z)^2)$，Rudin 变换是其双全纯自同构并保持 Bergman 度量。

#theorem[曲率夹逼][
设 $D$ 的秩为 $r$，$R_D$ 为全纯双截面曲率。则 $R_D(z;u,v)<=0$，且对任意 $v$
$ -2 lr(op("Re") g_D(z;v,v))^2 <= R_D(z;v,v) <= -frac(2,r) lr(op("Re") g_D(z;v,v))^2 . $
]

沿最大正交单位三幂等元框的标准多圆盘嵌入全测地，沿任一单位三幂等元的单位圆盘嵌入也全测地；加权 $L^2$ 乘积的 Christoffel 算子与曲率按分量解耦。

#example[经典矩阵球][
令 $D^I_(p,q)$ 为使 $1-ZZ^*$ 正定的所有 $Z in M_(p times q)(bb C)$ 组成的域，其上 Jordan 三重积为
$ \{A,B,C\}=A B^* C+C B^* A, $
一般范数 $N(Z,W)=op("det")(1-Z W^*)$。其 Bergman 势为 $-log op("Re") N(Z,Z)$，原点 Levi 型是 Frobenius 内积；两两箱正交的单位三幂等元族至多有 $op("min")(p,q)$ 个。Potapov–Hua Möbius 变换给出双全纯自同构并保持 Bergman 度量。特别地，在 $D^I_(2,2)$ 中，Mok 嵌入
$ z |-> mat(delim: "(", frac(z, sqrt(2)), frac(z^2, 2); 0, frac(z, sqrt(2))) ) $
把单位圆盘等距映入，且 $N(F(z),F(z))=1-norm(z)^2$，但 $F''(0)!=0$。
]

对 $r<=s$，$D^I_(r,s)$ 的闭包为使 $1-ZZ^*$ 半正定的紧集；其 Shilov 边界为行等距矩阵集 $\{Z | Z Z^*=1\}$，非空当且仅当 $r<=s$，且右酉群将其传递到标准基点。Potapov–Hua 变换保持该边界；域上全纯并在闭包连续的向量值函数在 Shilov 边界达到最大模。
