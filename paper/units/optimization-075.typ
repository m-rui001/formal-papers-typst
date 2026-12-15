== 原始–对偶方法：对偶分解、算子度量与分裂算法

#definition[约束耦合、共识与超梯度][
设 $I$ 有限，$H$ 为实内积空间，$f_i:X_i -> bb(R)$，$g_i:X_i -> H$，$S_i subset X_i$，$b in H$。记
$ cal(X)(b) = lr(\{ x in product_(i in I) S_i | sum_i g_i(x_i)=b \}), $
$ cal(L)(x,lambda) = sum_i lr(f_i(x_i)+chevron.l lambda,g_i(x_i) chevron.r) - chevron.l lambda,b chevron.r, $
$ q(lambda)=op("inf")_(x in product_i S_i) cal(L)(x,lambda). $
共识情形以有限集 $Omega$ 代替 $I$，要求存在 $u$ 使 $Phi_omega(x_omega)=u$；若 $sum_omega lambda_omega=0$，称乘子平衡，此时拉格朗日函数在可行点上化为 $sum_omega f_omega(x_omega)$。若函数 $q$ 在 $lambda$ 处满足 $q(lambda') <= q(lambda)+chevron.l lambda'-lambda,s chevron.r$，则称 $s$ 为 $q$ 在 $lambda$ 处的超梯度。
]

#theorem[对偶上升与遍历原始恢复][
若各局部项在 $S_i$ 上下有界且有可行点，则 $q(lambda)<=sum_i f_i(x_i)$。若 $x_i$ 极小化 $lambda$ 处的局部拉格朗日函数，则残差 $s=sum_i g_i(x_i)-b$ 是 $q$ 在 $lambda$ 处的超梯度，且沿 $lambda_(t+1)=lambda_t+alpha_t s_t$ 有
$ norm(lambda_(t+1)-lambda^*)^2 <= norm(lambda_t-lambda^*)^2 - 2 alpha_t lr(q(lambda^*)-q(lambda_t)) + alpha_t^2 norm(s_t)^2 . $
取 $alpha_t=alpha_0/sqrt(t+1)$，求和得某 $t<T$ 的对偶间隙为 $O(lr((1+op("log") T)/sqrt(T)))$。对 $g_j x<=0$ 的投影次梯度法，步长 $epsilon_0/(t+1)$ 使乘子收敛到非负对偶极小点；强对偶下，加权平均
$ overline(x)_t^nu = lr(sum_(s=1)^t s^nu)^(-1) sum_(s=1)^t s^nu x_s quad (nu>0) $
渐近可行且目标趋优，聚点属于原始最优集，最优集为单点时全序列收敛。
]

#proof[
关键是把逐块极小化写成全局拉格朗日函数的下界。对任意 $lambda'$，
$ cal(L)(x,lambda') >= cal(L)(x,lambda)+chevron.l lambda'-lambda,s chevron.r, $
取下确界即得 $s$ 为超梯度。展开更新式并利用此不等式，即得单步距离估计；求和后用调和级数界 $sum_(t<T)1/(t+1)<=1+op("log") T$。遍历恢复由凸性把加权平均代入约束与目标，再用对偶下界夹逼；单点情形由唯一聚点推出全序列收敛。
]

#definition[半正定算子、鞍点算子与预条件度量][
对连续线性算子 $P$，若 $P$ 自伴且 $chevron.l z,P z chevron.r >=0$ 对所有 $z$ 成立，称其自伴随半正定，并记 $q_P(z)=chevron.l z,P z chevron.r$、$norm(z)_P=sqrt(q_P(z))$。即使存在非零 $z$ 使 $norm(z)_P=0$，仍有退化 Cauchy–Schwarz 不等式与三点恒等式
$ 2 chevron.l P(a-b),b-c chevron.r = norm(a-c)_P^2 - norm(b-c)_P^2 - norm(a-b)_P^2 . $
由此得 $chevron.l P(a-b),b-c chevron.r <= (norm(a-c)_P^2 - norm(b-c)_P^2)/2$。对 $A:X->Lambda$，令
$ cal(B)_alpha(x,lambda)=(alpha x+A^* lambda, A x+alpha lambda) ; $
当 $alpha>=0$ 时其半正定当且仅当 $alpha>=norm(A)$，故 PDHG 步长阈值 $eta norm(A)<=1$ 最优；三块退化 ADMM 算子
$ cal(A)_eta = mat(delim: "[", 0,0,0; 0,eta A^*A,-A^*; 0,-A,eta^(-1) I) $
对一切 $eta>0$ 自伴随半正定。有限简单图 $G$ 上，设 $D$ 为有向边关联矩阵、$S$ 为反向矩阵，$R=(I+rho D^T D)^(-1)$，局部代理 $x=R(u+D^T z)$，则松弛共识 ADMM 的转移矩阵和仿射输入为
$ T=I-beta(I+S-2 rho S D R D^T), quad b=2 beta rho S D R u. $
对鞍点问题，记 $cal(F)(x,lambda)=partial_x L(x,lambda) times partial_lambda(-L(x,lambda))$，则 $0 in cal(F)(x,lambda)$ 当且仅当 $(x,lambda)$ 为全局鞍点；结构拉格朗日函数 $L=f+Phi-h$ 的次微分在有限值处计算，当 $Phi=-chevron.l lambda,A x-b chevron.r$ 时，两个分量分别平移 $A^*lambda$ 与 $-(A x-b)$。平滑–非光滑费马规则为 $-nabla psi(x) in partial phi(x)$；若 $f$ 凸且梯度 $M$-Lipschitz，则有三点不等式
$ f(y)-f(x) <= chevron.l nabla f(z),y-x chevron.r + M/2 norm(z-y)^2 . $
在实 Hilbert 空间 $H_1,H_2$ 上，设 $L:H_1->H_2$ 有界，Chambolle–Pock 度量与能量为
$ cal(M)_(tau sigma)(x,y)=(tau^(-1)x-L^*y,-L x+sigma^(-1)y), $
$ E_(tau sigma)(x,y,x^*,y^*)=norm(x-x^*)^2/(2tau)+norm(y-y^*)^2/(2sigma)-chevron.l L(x-x^*),y-y^* chevron.r . $
当 $tau,sigma>0$ 且 $tau sigma norm(L)^2<1$ 时该度量为正定二次型；鞍点 KKT 算子
$ cal(T)(x,y)=(partial F(x)+L^* y) times (partial G^*(y)-L x) $
极大单调，其零点由 $-L^* y in partial F(x)$、$L x in partial G^*(y)$ 刻画。单位外推步为
$ x^+=op("prox")_(tau F)(x-tau L^* y), quad y^+=op("prox")_(sigma G^*)(y+sigma L(2x^+-x)). $
复合问题 $op("min")_x(g(x)+f(K x))$ 由 $L=K$、$F=g$、$G^*=f^*$ 给出，其对偶为 $g^*(-K^* u)+f^*(u)$。
]

#theorem[分裂算法收敛与阈值][
设 $F,G^*$ 为正常、下半连续凸函数。若 $tau,sigma>0$、$tau sigma norm(L)^2<1$ 且零点集非空，则有限维空间中单位外推的 Chambolle–Pock 迭代收敛到某个鞍点零点；能量沿迭代 Fejér 单调，步长能量望远镜可和，迭代有界且渐近正则。复合情形在 $gamma tau norm(K)^2<1$ 下从任意初值收敛到复合鞍点。对共识 ADMM，当 $rho>0$ 且 $0<beta<1$ 时，不动子空间的正交补不变，约化转移矩阵 Schur 稳定，故约化平衡方程有唯一解；局部代理只依赖正交补分量，在连通图上平衡处恒为全局平均 $(sum_j u(j,r))/abs(V)$。阈值不可放宽：$tau=sigma=1$、$L=id$ 时度量失去正定性，而 $tau=sigma=2$ 时即使鞍点存在，迭代也可无界；$alpha<norm(A)$ 时 $cal(B)_alpha$ 亦非半正定。
]

#proof[
核心是预条件预解式。近端步等价于鞍点 KKT 算子的预解式不动点，而 $E$ 正是 $cal(M)$ 的二次型。近端算子的非扩张性给出
$ E(z_(k+1),z^*)+E(z_(k+1),z_k)<=E(z_k,z^*) . $
求和后步长项平方可和，故序列有界；有限维中任一聚点由单调性进入零点集，再由 Fejér 单调性推出全序列收敛。复合情形只需把 $L$ 换为 $K$，并取 $F=g$、$G^*=f^*$；共识 ADMM 的稳定性由复反射算子的范数耗散恒等式与正交分解得到，尖锐性则由二次型在负方向上的取值或迭代矩阵谱半径看出。
]

连续时间方面，近端增广拉格朗日 $cal(L)_mu(x,y)=f(x)+cal(M)_(mu g)(T x+mu y)-mu/2 norm(y)^2$ 的原始–对偶向量场全局 Lipschitz，其唯一平衡点恰为鞍点，并具有显式二次 Lyapunov 函数；广义增广拉格朗日对混合约束保持同类性质，且在不等式约束下保持对偶正象限。对全局严格凸–凹的 $F$，鞍点动力学 $dot x=-partial_x F$、$dot y=partial_y F$ 全局渐近收敛；双线性例子 $F(x,y)=x y$ 的周期轨道表明严格性不可省略。
