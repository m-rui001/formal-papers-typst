== 离散时间系统的稳定性、协方差转向与输入状态稳定性

#definition[离散线性系统与 Stein 算子][
设 $x_(k+1)=A x_k+B u_k$，$y_k=C x_k$，其中 $A,B,C$ 为实矩阵。若 $A^k -> 0$ 按元素成立，称 $A$ 为 Schur 稳定；若存在增益使相应闭环矩阵 Schur 稳定，称 $(A,B)$ 可镇定；若存在输出注入使 $A-L C$ Schur 稳定，称 $(A,C)$ 可检测。定义 Stein 算子
$ cal(L)_A(P)=P-A^T P A . $
复 Hermitian 情形以共轭转置 $A^H$ 代替 $A^T$。
]

#theorem[Stein–Lyapunov 判据][
对实矩阵 $A$，以下等价：$A$ Schur 稳定；$A$ 的所有复特征值模小于 $1$；对每个正定 $Q$，方程 $cal(L)_A(P)=Q$ 有唯一解。此时
$ P=sum_(k=0)^infinity (A^T)^k Q A^k $
无条件收敛；当 $Q$ 半正定时，$P-Q$ 与 $P$ 均半正定，且 $P$ 保持对称。
]
#proof[将级数代入方程并逐项相消，或沿迭代 $x_(k+1)=A x_k$ 对二次型作望远镜求和，即得方程与收敛性；谱刻画由 Jordan 标准形得到。]

在无限维 Hilbert 空间上，若 $L$ 的 Gelfand 半径小于 $1$，则 Stein 算子 $X-L^H X L$ 的 Neumann 逆有界，并有由稳定性常数给出的平方界；正乘积预解式也满足相应收缩估计。Barraud 谱可解性判据表明，只要 $A$ 的任意两个复特征值满足 $mu_1 mu_2 != 1$，Stein 算子仍是线性同构。可检测性的 Popov–Belevitch–Hautus 判据等价于：不存在模不小于 $1$ 的非零特征向量落在 $op("ker") C$ 中。慢时变系统的小平均扰动指数稳定性则由 Kreisselmeier 块乘积界刻画。

对协方差 $C$、控制噪声协方差 $C_u$ 与反馈增益 $K$，一步协方差传播和阶段代价为
$ C' = (A+B K) C (A+B K)^T + B C_u B^T, quad j(v,K,C,C_u) = norm(v)^2 + op("tr")(K C K^T) + op("tr") C_u . $

#theorem[协方差转向的 LMI 重参数化][
设 $C,C_u$ 半正定，令 $S=K C$，$Y=K C K^T+C_u$。则
$ mat(delim: "[", Y, S; S^T, C) $
半正定，且
$ C'=A C A^T+B S A^T+A S^T B^T+B Y B^T, $
同时 $norm(v)^2+op("tr") Y=j(v,K,C,C_u)$。反之，若该分块矩阵半正定，记 $C^+$ 为 Moore–Penrose 伪逆，则 $K=S C^+$、$C_u=Y-S C^+ S^T$ 给出半正定的 $C_u$，满足 $K C=S$，并精确恢复上述传播式。于是目标协方差与阶段代价的反馈可实现性等价于该半正定可行性，奇异协方差亦由伪逆统一处理。
]
#proof[正向直接由块因式分解
$ mat(delim: "[", Y, S; S^T, C)=mat(delim: "[", 1, K; 0, 1) mat(delim: "[", C_u, 0; 0, C) mat(delim: "[", 1, K; 0, 1)^T $
得到；反向由广义 Schur 补得到 $C_u$ 半正定，并利用核包含关系推出 $S C^+ C=S$，代回即得精确恢复。]

同一协方差锥上，Bures 保真度具有块半正定变分表示并联合凹；Gaussian Wasserstein 距离平方关于均值与协方差联合凸。Kullback–Leibler 协方差正则化 $op("tr")(W S)-op("log") op("det") S$ 严格凸，在 $S=W^(-1)$ 取唯一极小值 $n+op("log") op("det") W$，且下水平集紧。

对 Schur 稳定系统，传递函数 $G(z)=C(z 1-A)^(-1)B$ 的平方 $cal H_2$ 范数为
$ cal(H)_2^2=frac(1, 2 pi) integral_0^(2 pi) op("tr")(G(e^(i theta))^H G(e^(i theta))) dif theta . $
对权重 $Q,R$，称 $(P,K)$ 可行若 $P-1$ 与 $P-(A+B K)P(A+B K)^T-1$ 均半正定，代价为 $J(P,K)=op("tr") lr((Q+K^T R K)P)$。

#theorem[离散 $cal H_2$ 范数与 LQR 半定规划][
当 $A$ Schur 稳定时，$cal(H)_2^2$ 等于 Markov 参数平方和 $sum_(k=0)^infinity norm(C A^k B)_F^2$，也等于 $op("tr")(C^T C cal(S)_(A^T)(B B^T))$，其中 $cal(S)$ 为 Stein 级数。LQR 可行集非空当且仅当 $(A,B)$ 可镇定；任一可行对的闭环均 Schur 稳定，且 $P$ 在 Loewner 序下控制闭环可控 Gramian。若离散代数 Riccati 方程的稳定化解 $X$ 存在，则 $J(P,K)>=op("tr") X$，等号恰给出最优反馈及相应闭环 Gramian；该增益同时极小化闭环 $cal(H)_2$ 范数。
]

输出消失状态轨迹的能量比定义输出-输出增益；KYP 块矩阵的半正定解正是其弱对偶上界。Moore–Penrose 零空间投影则给出 Frobenius 最小二乘与最小范数右逆的勾股分解，并在满秩时给出伪逆谱范数与最小奇异值的对偶关系。

对 $x_(t+1)=f(x_t,d_t)$，称系统关于零为输入状态稳定（ISS），若存在 $cal(K)cal(L)$ 类函数 $beta$ 与 $cal(K)$ 类函数 $gamma$ 使
$ norm(x_t) <= beta(norm(x_0),t)+gamma(op("sup")_(s<t) norm(d_s)) . $
右端再添常数 $c>=0$ 时称为输入状态实际稳定（ISpS）。

#theorem[离散 ISS 与 ISpS 的 Lyapunov 判据][
若存在函数 $V$ 及 $alpha_1,alpha_2,alpha_3 in cal(K)_infinity$、$sigma in cal(K)$ 使
$ alpha_1(norm x) <= V(x) <= alpha_2(norm x), quad V(f(x,d))-V(x) <= -alpha_3(norm x)+sigma(norm d), $
则系统 ISS。区域 ISpS 版本在紧不变域上以有界 Lyapunov 函数、局部上界与一步耗散给出带常数 $c$ 的轨迹界；当 $c=0$ 时化为区域 ISS。两个 ISS 子系统的级联仍为 ISS，而扰动前缀上确界给出统一的比较函数估计。
]
