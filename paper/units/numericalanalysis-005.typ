== 逼近论中的正交展开、有理逼近与样条

设 $phi_0, dots, phi_(m-1)$ 为 $[a,b]$ 上连续函数，定义 Gram 矩阵与矩向量
$ G_(i k)=integral_a^b phi_i (x) phi_k (x) dif x, quad b_i=integral_a^b f(x) phi_i (x) dif x. $

#theorem[正交最小二乘][：若诸 $phi_i$ 线性无关，则 $G$ 正定，极小化系数唯一，且由正规方程 $G c=b$ 给出；等价地，残差 $f-sum c_i phi_i$ 与每个 $phi_i$ 正交。若诸 $phi_i$ 两两 $L^2$-正交，则 $c_i=b_i \/ G_(i i)$。在 $[0,1]$ 上取单项式基，得 $G_(i k)=1\/(i+k+1)$，即正定的 Hilbert 矩阵。]

#proof[把误差写成 $(c-c_*)^T G(c-c_*)+"常数"$。正定性由 $c^T G c=integral (sum c_i phi_i)^2$ 与线性无关得到；一阶变分为零即正规方程。正交时交叉项消失。]

形式幂级数的 $[m\/n]$ Padé 逼近是一对 $(P,Q)$，满足 $op("deg") P<=m$、$op("deg") Q<=n$、$Q!=0$，且 $Q f-P$ 的 $0$ 至 $m+n$ 次系数全为零；若 $Q(0)$ 可逆，称 Baker 型。

#theorem[指数 Padé 与稳定性][：特征零域上的 Baker 型 $[m\/n]$ 逼近除标量外唯一。对 $e^z$，分母与分子满足 $q_(k,m)(-z)=p_(m,k)(z)$，且 $q_(k,m)(z) q_(k,m)(-z)-p_(k,m)(z) p_(k,m)(-z)=(-1)^m$；对角分母在闭左半平面无零点，故对角 Padé 逼近 $A$-稳定并在虚轴上模为 $1$。$(M+1)$ 级 Gauss--Legendre 配置法的稳定函数正是 $p_(M+1,M+1)\/q_(M+1,M+1)$，因而该方法辛、代数稳定且 $A$-稳定。混合阶 $P_(L,M;alpha)=alpha P_(M\/M)+(1-alpha)P_(L\/M)$ 在 $M-2<=L<=M$、$0<=alpha<=1$ 时仍 $A$-稳定，且界 $M-2$ 不可放宽。]

#proof[Padé 条件等价于 Toeplitz 线性系统；代入 $e^z$ 可得上述恒等式。稳定性由虚轴上的能量恒等式推出，而配置法的稳定性函数由配置矩阵行列式化为对角 Padé 比式。]

设 $X$ 紧致，$mu$ 为概率测度，$V$ 为连续实函数的有限维子空间。正求积用节点 $x_j$ 与正权 $omega_j$ 精确表示 $integral f dif mu$，若 $sum omega_j f(x_j)=integral f dif mu$ 对所有 $f in V$ 成立。

#theorem[Tchakaloff 正求积][：存在对所有 $f in V$ 精确的正求积，节点数 $N$ 满足 $1<=N<=op("dim") V+1$；若 $1 in V$，可取 $N<=op("dim") V$，且总权为 $1$。复化子空间亦成立。]

#proof[将 $V$ 的矩向量写成点评价的凸锥组合，再用 Carathéodory 定理把表示降到至多 $op("dim") V+1$ 个点；$1 in V$ 时总权约束省去一个自由度。]

Richardson 外推以除式 $r^p-1$ 逐项消去渐近误差，固定列保持原序列的极限。自然三次样条则是在严格分划上分段三次、二阶导数连续且两端二阶导数为零的函数。

#theorem[样条与核插值][：自然三次样条 $s$ 满足插值条件时，对任意在节点为零的 $g$ 有 $integral_a^b s''(x) g''(x) dif x=0$，故 $s$ 为最小曲率解。次数 $p$ 的夹持 B 样条配置矩阵非奇异，当且仅当每个内部配置点 $t_i$ 满足 $u_i<t_i<u_(i+p+1)$。对严格条件正定核 $Phi$ 与多项式空间 $cal(P)$，鞍点系统
$ sum_j c_j Phi(x_i,x_j)+sum_l d_l b_l(x_i)=y_i, quad sum_j c_j b_l(x_j)=0 $
在充分条件下唯一可解并再生 $cal(P)$ 中的多项式。移动最小二乘的 Backus--Gilbert 生成向量是满足 $A Psi=P(X)$ 并使 $frac(1,2) sum Psi_i^2\/w_i$ 最小的唯一向量。]

#proof[曲率正交由分部积分得到；B 样条部分用局部支集与全正性。核插值由鞍点矩阵的非奇异性及二次泛函的极小性得到，拉格朗日乘子给出矩条件。]

在奇多项式构成的子空间中，$x p(x)-1$ 在 $[a,1]$ 上的最佳一致逼近唯一，并在 $n+1$ 个严格递增点等幅交错；更多点的交错不可能。

#theorem[外边界最大模原理][：设 $K subset bb(C)$ 非空紧致，$partial_("out") K$ 为其填充包 $H(K)$ 的边界。若 $u$ 在 $K$ 上非负、在 $H(K)$ 上连续并在其内部次调和，则 $op("sup")_K u=op("sup")_(partial_("out") K) u$。特别地，若 $f$ 在 $H(K)$ 内部全纯且在其上连续，则 $op("sup")_K abs(f)=op("sup")_(partial_("out") K) abs(f)$；对多项式及有限个全纯函数模的和亦成立。]

#proof[在 $H(K)$ 内部应用次调和函数的最大值原理，再由连续性把上界延拓到边界。填洞后内边界不再是边界，于是只剩外边界。]

#example[Gauss--Legendre 节点][：$n$ 次 Legendre 多项式的根在 $(-1,1)$ 中严格递减，且 $z_(n-1-j)=-z_j$；奇数阶的中根为零。由上半节点得到的非负半网格及其平方严格递减。余纬节点 $theta_j=op("arccos") z_j$ 满足 $theta_(n-1-j)=pi-theta_j$，给出球面求积的对称网格。]
