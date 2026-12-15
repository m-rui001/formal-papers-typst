== 时间积分格式的阶、稳定性与保结构构造

设 $E$ 为实 Banach 空间，考虑方程 $y'=f(y)$ 与线性隐式微分代数方程 $M y'=F(y,t)$。单步法由步映射 $Phi_h$ 给出，其局部截断误差为 $Phi_h(y)-phi_h(y)$，其中 $phi_h$ 为精确流。

#definition[Butcher 表与阶段方程][
设 $A=(a_(i j)) in bb(R)^(s times s)$、$b,c in bb(R)^s$。称 $(A,b,c)$ 为 $s$ 级 Butcher 表；若 $c_i=sum_j a_(i j)$ 则称节点相容，若 $i<=j$ 时 $a_(i j)=0$ 则称显式。对 $f:E->E$，阶段向量 $Y=(Y_i)$ 与步输出由
$ Y_i=y_0+h sum_(j=1)^s a_(i j)f(Y_j), quad y_1=y_0+h sum_(i=1)^s b_i f(Y_i) $
给出；非自治情形在 $f$ 的时间变量中代入 $t+h c_i$。
]

#theorem[收缩阶段的唯一性与扰动界][
若 $f$ 为 $L$-Lipschitz，$0<=theta<1$ 且
$ |h| norm(A)_infinity L<=theta, quad norm(A)_infinity=max_i sum_j |a_(i j)|, $
则阶段算子在上确界范数下为 $theta$-压缩，阶段解与单步输出唯一存在。若阶段方程余项不超过 $Delta$、输出余项不超过 $Delta_"out"$，则
$ norm(Y-Y^*)<=frac(Delta,1-theta), quad norm(y_1-y_1^*)<=|h|norm(b)_1 L frac(Delta,1-theta)+Delta_"out". $
变步长情形由离散 Grönwall 估计给出全局误差界。
]

#proof[
阶段差的上确界估计给出压缩率 $|h| norm(A)_infinity L$，固定点定理遂给存在唯一。余项估计把差代入方程并应用压缩率，输出界由三角不等式得到；变步长界是离散 Grönwall 迭代的直接结果。
]

在具体计算中，归一化 Taylor 系数 $u_k=frac(1,k!)u^((k))(t_0)$ 的乘积服从 Cauchy 卷积；Moore 微分卷积递推把 $(u v)'$ 型方程化为系数递推。

对线性隐式 DAE，Rosenbrock–Wanner 表由严格下三角的 $alpha$、下三角且常对角 $gamma_0!=0$ 的 $gamma$ 以及 $b,hat(b)$ 构成，阶段增量 $k_i$ 由含 $M-(gamma_(i i)d t)J_y$ 的次序线性方程确定，主更新与嵌入更新分别为 $y+sum_i b_i k_i$ 与 $y+sum_i hat(b)_i k_i$。

#theorem[Rosenbrock–Wanner 的线性不变量保持][
设 $J_y,J_t$ 为 $F$ 在 $(y,t)$ 的精确偏导数。若连续线性泛函 $phi.alt$ 在包含 $(y,t)$ 及各阶段点的开集上湮灭 $F$，则任一阶段解 $k$ 满足 $phi.alt(M k_i)=0$，从而
$ phi.alt(M(y+sum_i b_i k_i))=phi.alt(M y), quad phi.alt(M(y+sum_i hat(b)_i k_i))=phi.alt(M y). $
]

#proof[
在开集上对 $phi.alt(F(dot.op,dot.op))=0$ 分别关于状态与时间求导，得 $phi.alt circle.small J_y=0$、$phi.alt(J_t)=0$。将阶段方程与 $phi.alt$ 配对，用严格下三角递推消去已知阶段项，即得 $phi.alt(M k_i)=0$；再对 $b$、$hat(b)$ 加权求和即得两式。
]

Pryce 符号矩阵以 $-infinity$ 表示变量缺失；可行偏移对满足 $c_i>=0$ 与 $S_(i j)<=d_j-c_i$，结构值与偏移和满足弱对偶，紧性在最高值横截上取等，归一化保持可行与紧性。

#theorem[分裂、对称与外推][
在 $P times Q$ 上，漂移剪切 $D_h(p,q)=(p,q+h a(p))$ 与踢动剪切 $K_h(p,q)=(p+h b(q),q)$ 的有限交替复合称为分裂步。权重表回文时格式时间可逆；当 $P=Q=E$ 且赋予
$ omega((p,q),(p',q'))=lr(chevron.l p,q' chevron.r)-lr(chevron.l p',q chevron.r), $
若 $a,b$ 的 Fréchet 导数对称，则每个剪切辛，任意复合及子步拼接亦辛。对光滑时间对称单步法，局部阶 $2n+1$ 自动提升为 $2n+2$；Yoshida–Suzuki 对称组合可再升偶数阶。Richardson 外推
$ R_p(f_h,f_(h/2))=frac(2^p f_(h/2)-f_h,2^p-1) $
消去 $h^p$ 首项，用于 Strang 分裂得到四阶全局收敛。三算子 Trotter、Strang、Yoshida 的局部误差分别为 $O(|h|^2)$、$O(|h|^3)$、$O(|h|^5)$，并在斜伴随生成元下保持酉性。
]

#proof[
相邻漂移或踢动剪切按同一向量场合并，故反向权重恰为逆；导数对称使每个剪切保持辛形式，复合遂辛。回文对称性迫使奇次截断项消失；Yoshida–Suzuki 权重的回文性、和为一及奇次矩消失条件逐级消去偶数阶项。Richardson 组合直接代换展开式即消去 $h^p$ 项。
]

#theorem[强稳定保持与 theta 能量恒等式][
若凸泛函 $J$ 被前向 Euler 步 $E_tau(u)=u+tau L u$ 对所有 $0<=tau<=tau_"FE"$ 保持不增，则 Shu–Osher 凸组合阶段递推在相应有效 Euler 步长条件下保持 $J$ 不增；最优三阶三级格式的全部阶段均满足此性质。对 $theta$-权平均 $v_theta=frac(1+theta,2)b+frac(1-theta,2)a$，有
$ lr(chevron.l b-a,v_theta chevron.r)=frac(1,2)(norm(b)^2-norm(a)^2)+frac(theta,2)norm(b-a)^2. $
故 $theta>=0$ 时数值耗散非负并给出望远镜能量不等式；$theta$-权平均对 $C^2$ 函数的二阶截断界为 $frac(1-theta^2,8)M_2 d t^2$。
]

#proof[
Shu–Osher 每一级写成已有阶段的凸组合以及相应前向 Euler 步；凸性使 $J$ 不增。能量式由内积展开，望远镜求和消去端点项；$theta>=0$ 时剩余耗散项非负。
]

离散变分力学取两点离散拉格朗日量 $L_d$，作用量 $S_d=sum_j L_d(q_j,q_(j+1))$；固定端点变分下 $delta S_d=0$ 等价于离散 Euler–Lagrange 方程与动量匹配，三点内阶段作用量也有相同结论。对于平面隐式线性辛对，非奇异 $A,B$ 满足 $op("det") A=op("det") B$ 时 $A^(-1)B$ 保持标准辛形式；一般情形，若 $D Phi$ 满足 $A D Phi=B$ 且 $op("det") A=op("det") B!=0$，则 $D Phi$ 辛。映射的 Jacobi 行列式恒为一等价于体积保持，向量场 Jacobi 迹为零等价于无散度。

在刚性与隐式格式方面，节点相容、权非零的对角隐式辛表必满足 $a_(i j)=b_j$（$j<i$）与 $a_(i i)=b_i/2$，其阶段方程等价于若干隐式中点步的复合。SDIRK 格式要求全部对角元相同；Nørsett 二级三阶表与 Crouzeix 三级四阶表代数稳定且 $A$-稳定，但不 $L$-稳定。Gauss–Radau 配置表具有 $C(M+1)$ 阶段阶与刚性精确性。Prothero–Robinson 的 $S$-稳定性由精确缺陷分解控制，强 $S$-稳定性由刚性精确表保证，而 Alexander 三级三阶 SDIRK 表是唯一 $A$-稳定的常对角三级三阶格式。
