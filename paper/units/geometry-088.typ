== 黎曼流形的比较几何、完备性与谱

设 $(M,g)$ 为无边界光滑黎曼流形，$n=op("dim") M$。对分段 $C^1$ 曲线 $gamma:[a,b] -> M$，其黎曼能量与弧长为
$ E(gamma) = 1/2 integral_a^b norm(gamma'(t))^2 dif t, quad L(gamma) = integral_a^b norm(gamma'(t)) dif t. $
若曲线在所有给定端点的分段 $C^1$ 曲线中分别使二者最小，则称其为能量极小或长度极小曲线。

由 Cauchy–Schwarz 不等式，$L(gamma)^2 <= 2(b-a)E(gamma)$；借助正则化弧长重参数化，可用同端点的常速曲线任意逼近能量。因此，能量极小必为长度极小；$C^1$ 能量极小曲线具有常速 $L(gamma)/(b-a)$，但其逆命题不成立。以下转向曲率比较：当 $n >= 3$ 时，曲率张量正交分解为 Weyl 部分、无迹 Ricci 部分与数量曲率部分，且常截面曲率等价于 Weyl 部分为零并且 Ricci 为 Einstein。

#theorem[Bonnet–Myers 定理][
设 $(M,g)$ 完备、无边界、$n >= 2$，且存在 $k>0$ 使
$ op("Ric")_x(v,v) >= (n-1)k norm(v)^2 $
对一切切向量成立。则任意两点的距离不超过 $pi\/sqrt(k)$，流形直径不超过 $pi\/sqrt(k)$，从而 $M$ 紧致；其基本群 $pi_1(M)$ 有限。若截面曲率处处至少为 $k>0$，则 Ricci 下界自动成立，结论同样成立。
]
#proof[
沿最短测地线取单参数变分，将 Ricci 下界代入指数映射的 Jacobi 场比较，得到其长度 $L$ 必满足 $L <= pi\/sqrt(k)$。完备而有界推出紧致性；对万有黎曼覆盖重复该长度界，得到基本群有限。圆球给出直径界取等号的例子。
]

#theorem[Cartan–Hadamard 定理][
设 $M$ 完备、连通、单连通，且截面曲率处处非正。则对任意 $p in M$，指数映射 $exp_p:T_p M -> M$ 是全局 $C^infinity$ 微分同胚；径向测地线全局极小，即
$ d(p,exp_p v) = norm(v), $
且任意两点由唯一极小测地线相连。此时 $M$ 是 $"CAT"(0)$ 空间，而 $q |-> 1/2 d(q,y)^2$ 处处光滑，其梯度为 $-log_q y$，并有下界
$ op("Hess")(1/2 d(dot.op,y)^2)_q(v,v) >= 2 norm(v)^2. $
]
#proof[
非正曲率使沿测地线的 Jacobi 场不产生共轭点，故指数映射局部微分同胚；完备性使测地线可任意延展，单连通性把覆盖性质化为整体微分同胚。径向比较给出距离恒等式与 Hessian 下界。
]

#theorem[Bishop–Gromov 体积比较][
设 $M$ 完备、无边界、$n >= 2$，且 $op("Ric") >= (n-1)K g$。令
$ s_K(r) = cases(sin(sqrt(K) r)\/sqrt(K) & K > 0, r & K = 0, sinh(sqrt(-K) r)\/sqrt(-K) & K < 0). $
则对任意 $p in M$，函数
$ r |-> frac(op("Vol") B(p,r), omega_(n-1) integral_0^r s_K(t)^(n-1) dif t) $
在 $r>0$ 上单调不增。若 $K=0$，该体积比不超过 $1$，且当 $r -> infinity$ 时收敛于与基点无关的渐近体积比 $"AVR"(M,g)$。特别地，$op("Ric") >= 0$ 时，任何多项式体积增长 $op("Vol") B(p,r) >= c r^beta$ 都满足 $beta <= n$。
]
#proof[
沿从 $p$ 出发的测地线，用矩阵 Riccati 方程与 Jacobi 场比较证明径向 Jacobian 的对应比值单调；积分即得球体积比。单调有界保证极限存在，而不同基点间的 Bishop–Gromov 比较给出基点无关性。
]

在完备流形上，割时不超过第一共轭时，故单射半径不超过共轭半径；在第一共轭时之前，指标形式由唯一 Jacobi 场给出严格极小值。

对非空完备无边界流形，谱底具有 Rayleigh 变分刻画
$ lambda_1(M,g) = inf_(0 != u in C_c^infinity(M)) frac(integral_M norm(nabla u)^2 dif V_g, integral_M u^2 dif V_g). $

#theorem[谱底、Barta 界与闭流形特征基][
上述变分下确界等于 Laplace–Beltrami 算子的 $L^2$ 谱底。Barta 定理断言：若存在严格正的 $C^2$ 函数 $v$ 使 $Delta v <= -lambda v$，则 $lambda <= lambda_1(M,g)$。在闭流形上，Courant–Fischer 极小极大原理定义特征值
$ lambda_0 <= lambda_1 <= lambda_2 <= dots.c, quad lambda_0=0, $
并存在由光滑特征函数构成的 $L^2$ 正交特征基；特征值单调且满足光滑密度约化，相应的 Weyl 计数函数取有限值。在度量为 $dif t^2+e^(2t)g$ 的 horospherical 双曲空间上，取 $v(t,y)=e^(-m t\/2)$ 得 $lambda_1 >= m^2\/4$。
]
#proof[
Rayleigh 商与紧支逼近给出谱底的变分刻画，Courant–Fischer 极小极大原理给出闭流形特征值及其单调性。Barta 下界由逐点 Picone 恒等式积分并分部积分得到。
]

#theorem[共形完备性与覆盖映射][
设 $(M,g)$ 完备、连通、无边界，$f>0$ 光滑。若在某个球外
$ sqrt(f(p)) >= frac(C, d(o,p) log(d(o,p))), $
则共形度量 $f g$ 完备；$sqrt f$ 有统一正下界是其特例。另一方面，从完备无边黎曼流形到同维 Hausdorff 流形的光滑范数扩张映射（即 $norm(d phi v) >= norm(v)$）是覆盖映射；当目标单连通时它是全局微分同胚，局部黎曼等距时则为全局等距。类似地，若共形映射的伸缩因子满足上述衰减界或有统一正下界，且目标单连通，则该映射为全局共形微分同胚。
]
#proof[
共形弧长为 $integral sqrt(f(gamma(t))) norm(gamma'(t)) dif t$：球外衰减下界使趋于无穷的曲线具有无穷长度，从而保证完备性。覆盖部分由完备性保证局部测地线沿任意路径唯一提升，而目标单连通消除了单值障碍。
]

在单位圆球 $S^n$ 上，$op("Ric")=(n-1)g$，对跖点距离为 $pi$，故 Bonnet–Myers 的直径界是尖锐的；horospherical 双曲空间则表明谱底可以严格为正。最后，在 $bb(R)$ 上，$(t^2+1)^(-1\/2)$ 给出满足对数衰减界的完备共形度量，而 $(t^2+1)^(-1)$ 给出直径有限且不完备的共形度量，说明上述衰减条件不能任意减弱。
