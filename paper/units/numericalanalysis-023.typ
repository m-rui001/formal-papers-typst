== 有限元空间与 Sobolev 离散估计

设 $M$ 为实向量空间，$P <= M$。线性泛函族 $σ=(σ_i)_(i in I)$ 在 $P$ 上单可解，指节点求值映射
$ Phi_(P,σ): P -> bb(R)^I, quad p |-> (σ_i(p))_(i in I) $
是线性同构。有限时，对偶节点基由 $σ_i(θ_j)=δ_(i j)$ 刻画，节点插值为
$ cal(I)_(P,σ)(v)=sum_(i in I) σ_i(v) θ_i. $
该性质沿线性同构拉回不变；当 $|I|=op("dim") P$ 时，单可解等价于核条件 $σ_i(p)=0$（$forall i$）推出 $p=0$。

对 $d,k$，令
$ Lambda_(d,k)=lr(\{ α in bb(N)^d | sum_(j=1)^d α_j <= k \}), quad |Lambda_(d,k)|=binom(d+k,k), $
并记松弛坐标 $α_d=k-sum_(j=1)^d α_j$。在 $d$ 维仿射单纯形 $S$ 上，以重心权 $(α_1/k,...,α_d/k,α_d/k)$ 取格点 $x_(S,α)$；$k=0$ 时取重心。这些节点构成单纯形 Lagrange 元的 Ciarlet 节点系统。

#theorem[Nicolaides--Ciarlet 单可解性][设 $S$ 为 $d$ 维仿射单纯形。对每个 $k$，点值泛函族 $p |-> p(x_(S,α))$（$α in Lambda_(d,k)$）在总次数不超过 $k$ 的多元多项式空间上单可解。于是存在 Lagrange 基 $ℓ_α$ 满足 $ℓ_α(x_β)=δ_(α β)$，且每个 $p$ 有展开
$ p=sum_(α in Lambda_(d,k)) p(x_(S,α)) ℓ_α, quad sum_(α in Lambda_(d,k)) ℓ_α=1. $]
#proof[关键是把整数格点上的 Newton--Lagrange 多项式按松弛坐标逐个构造；它们在 $Lambda_(d,k)$ 上具有 Delta 性。向参考单纯形作缩放 $x |-> k x$，再经仿射变换搬到 $S$，即得 $ℓ_α$，次数仍不超过 $k$。节点数与多项式空间维数同为 $binom(d+k,k)$，核判据给出单可解，展开式与单位分解随即成立。平面 $P_1$ 中三点不共线时成功，而共线或重合节点失败，说明仿射独立性不可省。]

单纯形的几何与插值常数由形状正则性控制。记重心坐标为 $λ_i$，高度 $h_i=norm(∇λ_i)^(-1)$，外单位法向 $ν_i=-h_i ∇λ_i$，内切半径 $ρ_T=(sum_i norm(∇λ_i))^(-1)$；后者的内切球是 $T$ 内最大的球。若 $op("diam") T <= σ ρ_T$，称 $T$ 为 $σ$-形状正则。此时有分片 Gauss--Green 公式以及分片多项式迹估计：在单面 $F_i$ 上，$h_i integral_(F_i) p^2 <= C_(tr)(d,k,σ) integral_T p^2$，任意边界面上的同类估计也成立，常数仅依赖 $d,k,σ$。

#theorem[向量 $H^1_0$ 散度、旋度与梯度恒等式][设 $Ω subset bb(R)^d$ 为任意开集，$u=(u_1,...,u_d)$ 且 $u_i in W_0^(1,2)(Ω)$。则
$ norm(op("div") u)_(L^2(Ω))^2 + 1/2 sum_(i,j=1)^d norm(partial_j u_i - partial_i u_j)_(L^2(Ω))^2 = sum_(i=1)^d norm(∇u_i)_(L^2(Ω))^2. $
特别地，$norm(op("div") u)_(L^2(Ω)) <= (sum_i norm(∇u_i)_(L^2(Ω))^2)^(1/2)$。]

#proof[对紧支光滑函数连续两次分部积分，得交叉项对称性 $integral_Ω (partial_j u_i)(partial_i u_j)=integral_Ω (partial_i u_i)(partial_j u_j)$，对 $W_0^(1,2)$ 用紧支光滑函数逼近即可，边界项消失。展开右端并汇总交叉项，即得到左端恒等式。该论证不要求边界正则性或 $Ω$ 有界。]

上述 $H^1_0$ 条件不可省：在单位方形 $(0,1)^2$ 上取径向场 $u(x)=(x_0,x_1)$，其梯度范数为 $sqrt(2)$，而散度范数为 $2$，故无零边迹条件时相应不等式失效。

在间断分片场上取体积内积 $(u,v)_h$ 与范数。给定面的法向通量 $β_n$，上风迹 $hat(v)$ 在 $β_n >= 0$ 时取内侧值、在 $β_n<0$ 时取外侧值，下风迹则相反。内部面两侧通量相反时，$β_n hat(v)$ 单值；张量跳跃记为 $V_F=v_1 ⊗ n_1+v_2 ⊗ n_2$，当 $n_2=-n_1$ 为单位法向时，Frobenius 范数满足 $norm(V_F)_"F"^2=norm(v_1-v_2)^2$，边界面上为 $norm(v ⊗ n)_"F"^2=norm(v)^2$。

#theorem[迎风积分分部恒等式][记 $|v|_β$ 为由各面通量正负部定义的上风跳跃半范数。对任意分片向量场 $v$，
$ (v ⊗ β, ∇v)_h - lr(chevron.l (β dot n) hat(v), v chevron.r)_h = -1/2 |v|_β^2. $
等价地，$-(v ⊗ β, ∇v)_h+lr(chevron.l (β dot n) hat(v), v chevron.r)_h=1/2 |v|_β^2$。当逐面通量取为空间变化的平方根算子 $P_F^±=(β dot n_F)_±^(1/2)$ 时，同一恒等式成立，右端为相应的算子通量跳跃半范数平方；该半范数满足三角不等式。]

#proof[逐面按 $β_n$ 的正负验证恒等式
$ 1/2 β_n (norm(v_1)^2-norm(v_2)^2) - β_n(lr(chevron.l hat(v)_1, v_1 chevron.r)-lr(chevron.l hat(v)_2, v_2 chevron.r)) = -1/2 abs(β_n) norm(v_1-v_2)^2. $
内部面两侧通量相反，相加时体积项按方向配对，而上风迹单值，只留下跳跃平方；边界面取外部入流迹为零，得到同一形式。对变系数平方根通量算子，按正负部展开后逐面结论不变。]

离散复形方面，单纯复形的面向量 $(V,E,F,T)$ 的欧拉示性数为 $χ=V-E+F-T$，重心细分保持 $χ$；定向关联矩阵满足 $partial^2=0$。三维 Whitney 形式
$ W_(p q)=λ_p ∇λ_q-λ_q ∇λ_p, quad W_(p q r)=2(lr(λ_p ∇λ_q times ∇λ_r+λ_q ∇λ_r times ∇λ_p+λ_r ∇λ_p times ∇λ_q)) $
满足 $op("curl") W_(p q)=2 ∇λ_p times ∇λ_q$，并有梯度重现、旋度展开和双正交线性无关性。离散余链复形满足 $D_2 D_1=0$，故 $op("Div")_0=op("im") D_1 subset op("ker") D_2$，参考四面体上 $op("dim") op("Div")_0=3$。一维均匀网格上 $M_Q=h I$、$M_Q D=δ$，离散 Hodge 拉普拉斯 $L=δ M_V^(-1) δ^T$ 对称正定，并具有离散 Poincaré 不等式及分片常数 $P_0$ 与连续 $P_1$ 对的离散 inf-sup 稳定性。

均匀 $N times N$ 对角三角剖分将 $(0,1)^2$ 分成 $2N^2$ 个三角形，网宽为 $sqrt(2)/N$，是协调剖分且随 $N$ 增大而加密；二倍加密时，协调 Lagrange 空间、Taylor--Hood 速度空间 $V_h$（连续分片二次）、压力空间 $Q_h$（连续分片一次）及零均值压力子空间均嵌套。一维均匀 $P_1$ 子空间 $V_N$ 上，离散 Dirichlet 拉普拉斯 $Lambda_N$ 对称正定，并满足
$ pi^2 norm(u)^2 <= lr(chevron.l Lambda_N u, u chevron.r) <= 12(N+1)^2 norm(u)^2, $
其 Ritz 解满足 $norm(Lambda_N^(-1) P_N w - Lambda^(-1) w) <= (N+1)^(-2) norm(w)$。在形状正则单纯形上，顶点 $P^1$ 插值的各向异性 $W^(1,infinity)$ 误差为
$ norm(∇(u-I_T u))_infinity <= C (h_T^2 / bar(h)_T) norm(D^2 u)_infinity, $
高阶 Bramble--Hilbert 估计给出相应的 $H^m$ 逼近；单元泡 $b_T=product_i λ_i$ 与面泡 $b_(T,i)=product_(j != i) λ_j$ 及其沿法向常值延拓提供边界迹的稳定构造，常数只依赖形状正则参数。
