== 结构矩阵的行列式、秩与谱理论

设 $K$ 为交换环，所有矩阵指标均为有限集。给定有限线性有序集 $alpha$ 及分组 $r:I -> alpha$、$c:J -> alpha$，若 $c(j)<r(i)$ 就有 $M_(i j)=0$，称 $M$ 为上块三角矩阵；下块三角矩阵将不等号反向。对角纤维块 $M_a$ 是 $M$ 在 $r(i)=c(j)=a$ 上的限制。对 $a_0,dots,a_(N-1) in K$，行循环矩阵由 $(cal(C)(a))_(i j)=a_(j-i)$ 定义，其中指标按模 $N$ 计算，其代表多项式为 $p_a(X)=sum_(j=0)^(N-1)a_j X^j$。中心对称矩阵满足 $M_(i j)=M_(n-1-i,n-1-j)$。压缩子空间定义为 $cal(S)_(a,b)=lr(\{M | i>=a and j>=b => M_(i j)=0\})$。在复数域上，归一化离散 Fourier 矩阵满足 $(cal(F)_N)_(j k)=frac(1,sqrt(N))op("exp")(-frac(2pi upright("i")j k,N))$。若 $A$ 的指标写成 $(u,i)$ 与 $(u,j)$，其块迹由 $(op("tr")_b A)_(i j)=sum_u A_((u,i),(u,j))$ 给出；块迹保持迹、Hermite 性、对称性和半正定性，并与 Kronecker 夹乘相容。

#lemma[块三角分解与秩][
若 $M$ 是按 $r,c$ 分组的上块三角方阵，则
$ op("det") M=product_(a in alpha)op("det")M_a, $
且 $M$ 可逆当且仅当每个 $M_a$ 可逆。若 $K$ 为域，则
$ op("rank")M>=sum_(a in alpha)op("rank")M_a. $
对角纤维块具有满行秩或满列秩时，$M$ 相应具有该性质；下块三角情形相同。
]

余子式矩阵 $op("cof")(A)=op("adj")(A)^T$ 满足 $A op("cof")(A)^T=op("det")(A)1$。若 $C_k(A)$ 是余子式矩阵的前 $k$ 阶主子式，$T_k(A)$ 是 $A$ 的后 $n-k$ 阶主子式，则 Jacobi 恒等式给出
$ op("det")A op("det")C_k(A)=op("det")(A)^k op("det")T_k(A). $
特别地，当 $k>=1$ 时，$op("det")C_k(A)=op("det")(A)^(k-1)op("det")T_k(A)$。线性有序交换环上还有
$ abs(op("det")A)<=product_i sum_j abs(A_(i j)). $
若整数矩阵各行绝对值之和不超过 $k>=1$，则其在特征零域上的核有由至多 $n$ 个整向量组成的基，各坐标绝对值不超过 $k^(n-1)$。整数矩阵的临界群在两侧幺模变换下不变。

#proposition[中心对称的块约化][
令 $cal(J)_m$ 为 $m$ 阶反序矩阵。每个 $2m$ 阶中心对称矩阵均可写成
$ mat(delim: "(", B, C cal(J)_m; cal(J)_m C, cal(J)_m B cal(J)_m) $
的形式，并且
$ op("det")M=op("det")(B+C)op("det")(B-C). $
矩阵 $M$ 可逆当且仅当 $B+C$ 与 $B-C$ 均可逆。当 $2$ 可逆时，其逆仍取同一形式，参数为
$ D=frac(1,2)((B+C)^(-1)+(B-C)^(-1)), quad E=frac(1,2)((B+C)^(-1)-(B-C)^(-1)). $
投影 $P_+=(1+cal(J)_n)/2$ 与 $P_-=(1-cal(J)_n)/2$ 给出偶、奇反序分解，并与中心对称矩阵交换。实对称中心对称矩阵因而有由 $cal(J)_n v=v$ 或 $cal(J)_n v=-v$ 的向量组成的标准正交特征基；奇数阶情形另有相应的 Aitken 行列式分解。
]

#proposition[有界秩子空间][
压缩子空间 $cal(S)_(a,b)$ 中每个矩阵的秩至多为 $a+b$。域 $K$ 上，秩至多 $1$ 的方阵线性子空间在左、右乘可逆矩阵下等价于 $cal(S)_(1,0)$ 或 $cal(S)_(0,1)$ 的子空间。无限域上，秩至多 $2$ 的子空间服从 Atkinson–Lloyd 与 Eisenbud–Harris 的标准形分类。三阶斜对称矩阵空间维数为 $3$，其非零元素秩均为 $2$，且它不等价于 $cal(S)_(2,0)$、$cal(S)_(0,2)$ 或 $cal(S)_(1,1)$ 的子空间。
]

若 $x_i!=y_j$，记 Cauchy 矩阵 $Q(x,y)$ 的元素为 $(x_i-y_j)^(-1)$，则
$ op("det")Q=frac(product_(i<j)(x_j-x_i)(y_i-y_j),product_(i,j)(x_i-y_j)). $
逐项平方所得矩阵满足 Borchardt 恒等式 $op("det")Q^((2))=op("det")Q op("per")Q$。二项式 Vandermonde 矩阵右乘阶乘对角矩阵后化为下降阶乘求值矩阵，其方阵行列式乘以阶乘之积等于通常的 Vandermonde 行列式。Cayley 变换 $cal(T)_(z_0)(Z)=(Z+z_0 1)^(-1)(Z-z_0 1)$ 将适当可逆的斜自伴矩阵变为酉矩阵。Calogero–Perelomov 矩阵的非对角元为 $1+upright("i")op("cot")((r-s)pi/n)$，其特征值为 $2(r+1)-n-1$。

应用上，正定 $B,C$ 及 $c>0$ 满足加权 Gram–cogram 对偶
$ X^T C X<=c B arrow.l.r.double X B^(-1)X^T<=c C^(-1). $
增广 Gram 矩阵的 Schur 补等于正交残差范数的平方。Buckingham 定理把正单位缩放不变关系化为仅依赖无量纲 $Pi$ 群的关系；Chebyshev 加速 gossip 保持平均值并按谱隙几何收敛；列次随机矩阵的阻尼 Neumann 级数给出唯一的 PageRank 向量。厚化 zonotope 的体积由最大子式控制，坐标截断平行六面体可作基于奇异值分解的基约化。分块对角嵌入与循环移位的共轭还给出矩阵群中对角环面的中心型交定理，小阶酉群存在尖锐例外。

#theorem[循环矩阵的谱演算][
设 $N>0$，$omega=op("exp")(2pi upright("i")/N)$，并令 $lambda_j=p_a(omega^(-j))$。则
$ cal(C)(a)=cal(F)_N op("diag")(lambda)cal(F)_N^*, quad op("det")cal(C)(a)=product_(j=0)^(N-1)lambda_j. $
在任意域上，
$ op("rank")cal(C)(a)=N-op("deg")op("gcd")(p_a,X^N-1). $
复数域上还成立
$ op("exp")(t cal(C)(a))=cal(F)_N op("diag")(op("exp")(t lambda_j))cal(F)_N^*. $
列循环矩阵是行循环矩阵的转置，谱值相应取相反相位。以 Kronecker 离散 Fourier 变换作用于块指标，同一结论给出矩形块循环矩阵及循环块矩阵的块对角化；块 Toeplitz 矩阵及其伴随的乘法可由同一组频域块计算。
]

#proof[
循环移位在 Fourier 模上按标量乘法作用，故这些模构成特征向量；离散 Fourier 变换的酉性给出谱分解。$X^N-1$ 的因子分解给出行列式乘积及由最大公因式次数表示的秩公式。指数公式由谱泛函演算得到，块情形则对每个块指标应用同一论证。
]

由此，特征 $p$ 的域上，$p^s$ 阶循环矩阵可逆当且仅当其行和非零。若 $n,p$ 为不同素数且 $p$ 模 $n$ 生成乘法群，则 $p divides op("det")cal(C)(z)$ 当且仅当 $p divides sum_i z_i$，或所有 $z_i$ 模 $p$ 相等。实循环矩阵 Hurwitz 稳定当且仅当所有 Fourier 特征值的实部严格为负；复循环矩阵的 Moore–Penrose 伪逆仍为循环矩阵，并由同一谱公式显式给出。归一化离散 Fourier 矩阵的所有子式非零，当且仅当其阶 $N>=2$ 为素数。三相 Butson–Hadamard 矩阵的阶被 $3$ 整除，而阶大于 $4$ 的实循环 Hadamard 矩阵经 $1/sqrt(N)$ 归一化后不具有有限乘法阶。

#example[三阶循环矩阵][
取 $a=(0,1,1)$，则 $cal(C)(a)$ 是三阶循环图的邻接矩阵，谱值为 $2,-1,-1$。对任意 $t in bb(C)$，其矩阵指数仍为行循环矩阵，首行为
$ lr((frac(op("exp")(2t)+2op("exp")(-t),3), frac(op("exp")(2t)-op("exp")(-t),3), frac(op("exp")(2t)-op("exp")(-t),3))). $
]
