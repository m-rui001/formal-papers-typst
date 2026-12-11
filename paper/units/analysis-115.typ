== 圆周、离散群与紧群上的傅里叶展开

设 $T>0$，以 $lambda$ 记加法圆周 $bb(R)/T bb(Z)$ 上的归一化 Haar 概率测度，$hat(f)(n)$ 记 $f$ 的复 Fourier 系数。把复模式拆成余弦与正弦两族实模式，即得实三角展开。

#definition[实三角系数][设 $f : bb(R)/T bb(Z) -> bb(R)$ 可积。对 $n >= 1$ 令
  $ a_n(f) = 2 integral f(theta) cos(n theta) dif lambda(theta), quad b_n(f) = 2 integral f(theta) sin(n theta) dif lambda(theta), $
  并以 $a_0(f)/2$ 为常数项。$N$ 次实部分和为
  $ a_0(f)/2 + sum_(n=1)^N (a_n(f) cos(n theta) + b_n(f) sin(n theta)). $]

实系数与复系数只差取实部或虚部。实部分和在 $L^2$ 中收敛到 $f$，并有相应的 Parseval 恒等式；有理系数的三角多项式在连续函数空间中依一致范数稠密，因而也在 $L^2$ 中稠密。

#theorem[M. Riesz 投影与周期共轭][设 $1<p<infinity$。把 $L^p(lambda)$ 函数映为其严格正频率部分的投影 $P_+$ 是有界线性算子；周期共轭算子 $tilde(H) = -i (2 P_+ - upright("id") + P_0)$ 亦有界，且满足 $tilde(H)(tilde(H) f) = -(f - hat(f)(0))$。对称部分和算子 $S_N$ 的算子范数关于 $N$ 一致有界。]

#proof[出发点是解析三角多项式的偶次幂不等式 $norm(op("Im") F)_(2m) <= 4^m norm(op("Re") F)_(2m)$，它由展开 $F^(2m)$ 并利用正频率使积分为零得到；再由偶次幂的稠密性、对偶与调制得到一般指标下的有界性。]

在有限循环群 $bb(Z)/L bb(Z)$ 上，酉离散 Fourier 变换由矩阵 $F_n$ 给出，其元素为 $(F_n)_(k j) = n^(-1/2) exp(-2 pi i k j / n)$。循环卷积满足 $F_n (x ast y) = sqrt(n) (F_n x) dot.o (F_n y)$，并有 $sum_k norm(hat(f)(k))^2 = L sum_j norm(f(j))^2$。

#theorem[循环矩阵的谱分解][设 $C(v)$ 为由 $v in bb(C)^n$ 生成的循环矩阵。则
  $ C(v) = F_n^H op("diag")(sqrt(n) F_n v) F_n, $
  其行列式为 $product_k sqrt(n) (F_n v)_k$，且 $C(v)$ 可逆当且仅当这些特征值均非零。反之，复 $n$ 阶矩阵被 $F_n$ 酉对角化当且仅当它是循环矩阵。]

#proof[把 $C(v) x$ 写成循环卷积并应用卷积定理即得谱分解；逆向由 $F_n$ 的酉性与平移不变性直接比较得到。]

在矩形网格上，二维酉变换是 $F_(n_r) times.o F_(n_c)$；对行、列同时周期平移不变的矩阵恰被它酉对角化，自相关函数满足 Wiener–Khinchin 型恒等式，其四阶矩满足 Parseval 型等式，扁平化后的结论相同。按 2 的幂递推的 Cooley–Tukey 分解把长度 $N$ 的变换的计算量降到 $3 N log_2 N / 2$ 次复运算；离散 Haar 小波变换在任意层数上保持内积与能量。步长为 $d$ 的规则抽取在谱域表现为混叠：$F (S^H S) F^H = (1/d) (J_d times.o I_n)$，再经混叠纤维的聚类置换化为块对角形式。四型离散余弦变换矩阵则同时对称、正交规范且为对合。

#proposition[Donoho–Stark 支集不等式][对 $bb(Z)/L bb(Z)$ 上任一非零复值函数 $f$，
  $ L <= abs(op("supp") f) dot abs(op("supp") hat(f)). $
  偶数示性函数在 $bb(Z)/4bb(Z)$ 上取到等号。]

#proof[把 $norm(f)_2^2$ 分别在时域与频域展开，再用 Cauchy–Schwarz 不等式比较两边即得。]

设 $G$ 为紧拓扑群，$(rho_i)$ 为一族不可约表示模型，$d_i$ 为其维数。对 Banach 空间 $E$ 值函数定义半双线性系数 $hat(f)_i (xi, eta) = integral_G lr(chevron.l rho_i(x)^* xi, eta chevron.r) f(x) dif x$；系数族按 $sum_i d_i sum_(a, b) norm(hat(f)_i (e_b, e_a))^p < infinity$ 组成加权序列空间 $cal(S)_p$。

#theorem[紧群上的 Plancherel 等距][在不可约表示骨架上，$f |-> hat(f)$ 给出 $L^2(G; E)$ 到 $cal(S)_2$ 的线性等距同构，其逆为逐表示求和的 Fourier 综合；特别地
  $ norm(f)_2^2 = sum_i d_i sum_a sum_b norm(hat(f)_i (e_b, e_a))^2. $
  若 $1<=p<=2$ 且 $q$ 与 $p$ 共轭，则 $cal(S)_p$ 中的系数族可综合为 $L^q(G; E)$ 中的元素。]

#proof[有限支撑综合的 Schur 正交性给出范数公式，Bessel 不等式保证系数族落在 $cal(S)_2$ 中，再由 Fourier 系数唯一性得到满射。]

圆周上的余弦多项式在 $[0, pi]$ 上非负时满足 Fejér 型系数界 $abs(c_k) <= 2 c_0$，非零时为严格不等号；Egerváry–Szász 极值多项式可写成平方模，并在首项系数达到极值时唯一。

#theorem[有限余割平方和][对 $1<=n$ 与 $j<=n$，
  $ sum_(k=1)^(n-1) frac(cos(2 pi k j / n), sin(pi k / n)^2) = frac(n^2 - 6 n j + 6 j^2 - 1, 3). $
  取 $j=0$ 得 $sum_(k=1)^(n-1) frac(1, sin(pi k / n)^2) = frac(n^2 - 1, 3)$。]

#proof[把被求和项写成单位根弦长的二次差分，再用去点几何特征和的取值（$n divides m$ 时为 $n-1$，否则为 $-1$）对 $m$ 求和。]

复对称矩阵 $A$ 的实部正定时，$x |-> exp(-x^top A^(-1) x / 4)$ 的 Fourier 变换为 $exp(-4 pi^2 xi^top A xi)$，其中行列式平方根取由单位矩阵处取值 $1$ 唯一确定的连续分支。指数型小于 $pi$ 的整函数若在充分长的整数区间上为零则恒为零；Duffin–Schaeffer 定理给出 $L^2([-pi, pi])$ 上的非谐 Fourier 框架；de Leeuw–Kahane–Katznelson 定理表明平方可和是存在连续 Fourier 控制的精确条件。区间上的 Dirichlet 正弦系构成 $L^2(0, pi)$ 的正交规范基并给出加权 Sobolev 尺度，一维离散 Dirac 游走的传播子有精确的 Fourier 积分表示，有限交换群上的 Delsarte 方法则用 Fourier 系数非负的检验函数给出差集回避集的大小上界。
