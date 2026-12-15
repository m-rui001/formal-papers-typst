== 增广拉格朗日、仿射约束优化与 Benders 分解

本节讨论线性耦合约束下的三类工具：分布式共识的交替方向乘子法、增广拉格朗日及其加速原始--对偶算法，以及两阶段规划的 Benders 割平面。以下指标集均有限。

#definition[共识状态与加权鞍点][
设 $J,D$ 为有限集，状态 $y=(u,v,lambda)$ 由局部变量 $u=(u_j)_(j in J)$、公共变量 $v$ 和乘子 $lambda=(lambda_j)$ 组成。共识可行条件为 $u_j=v$，目标函数为
$ phi(u,v)=sum_(j in J) f_j(u_j)+g(v). $
定义变分算子与加权半范数
$ F(u,v,lambda)=(-lambda, sum_j lambda_j, (u_j-v)_j), quad norm(y)_T^2=sum_(j,d) w_(j,d) v_d^2+sum_(j,d) lambda_(j,d)^2 / w_(j,d), $
其中 $w_(j,d)>0$。若 $y^*$ 可行，且其拉格朗日函数关于原始变量取极小、关于乘子取极大，则称 $y^*$ 为鞍点最优。]

#theorem[共识 ADMM 的变分不等式与遍历速率][
若 $y^*$ 鞍点最优，则 $v^*$ 全局极小化 $v |-> sum_j f_j(v)+g(v)$，且对所有状态 $y$ 有
$ phi(u,v)-phi(u^*,v^*)+chevron.l y-y^*,F(y)chevron.r >= 0. $
在正权重 $w$ 下，令 $hat(lambda)_j^+=lambda_j+w_j(v-u_j^+)$、$tilde(y)^+=(u^+,v^+,hat(lambda)^+)$，一步更新对所有测试状态 $z$ 满足
$ phi(u^+,v^+)-phi(u,v)+chevron.l tilde(y)^+-z,F(tilde(y)^+)chevron.r <= frac(1,2)(norm(z-y)_T^2-norm(z-y^+)_T^2). $
连续两步的交叉项非正，从而相对任意鞍点 $y^*$ 有 Fejér 界
$ norm(y^+-y)_T^2 <= norm(y^*-y)_T^2-norm(y^*-y^+)_T^2. $
时变权重满足 $w^((k)) <= (1+c_(k+1)) w^((k-1))$ 及其逆权重同类增长且 $sum c_k<infinity$ 时，加权距离一致有界，步长增量的加权平方可和且趋于零；Cesàro 平均 $bar(y)^i=i^(-1) sum_(k=0)^(i-1) tilde(y)^(k+1)$ 的变分不等式误差为 $O(1/i)$，常权重时上界化为 $frac(norm(y^*-y^0)_T^2,2i)$。]
#proof[
将增广拉格朗日配方，局部与全局一阶最优性分别给出变分不等式；相加并用 $hat(lambda)^+$ 替换乘子即得一步不等式。交叉项由 $g$ 的次微分单调性相消，求和得 Fejér 界；对时变权重先从乘积界控制范数，再对 $i$ 项平均即得 $O(1/i)$。]

#definition[增广拉格朗日与松弛化][
对箱约束区间，截断 $p="clamp"_(l,b)(x)$ 是满足 $p in lr(\{ q | l <= q <= b \})$ 且 $0 <= chevron.l p-x,q-p chevron.r$ 对所有可行 $q$ 成立的唯一投影。双侧约束 $u in u_min <= u <= u_max$、$c(u) in s_min <= s <= s_max$ 可改写为松弛等式 $(u,s)$ 满足 $c(u)=s$ 且 $s$ 落在相应箱中；两种可行集的投影相同，全局极小性等价，$c$ 连续时局部极小性也等价。
定义松弛显式增广拉格朗日
$ L_rho(u,s;y)=f(u)+chevron.l y,c(u)-s chevron.r+frac(rho,2)norm(c(u)-s)^2. $
当 $rho>0$ 时关于 $s$ 的极小点唯一，为 $s^*(u)="clamp"_(s_min,s_max)(c(u)+rho^(-1)y)$，消去后记 $L_rho^"elim"(u)=L_rho(u,s^*(u);y)$。内层屏障子问题使用箱对数屏障 $B_mu(w)=-mu sum_i (log(w_i-w_i^-)+log(w_i^+-w_i))$ 及两侧对偶乘子；KKT 消元给出 Schur 补系统，可用 Cholesky 分解求解。
对线性等式约束 $A x=b$（$E,F$ 为 Hilbert 空间，$A:E->F$ 连续线性，$b in F$，$f$ 凸），记
$ L(x,lambda)=f(x)+chevron.l lambda,A x-b chevron.r, quad L_rho(x,lambda)=L(x,lambda)+frac(rho,2)norm(A x-b)^2. $]

#theorem[增广拉格朗日的精确性与二阶结构][
若 $(x^*,lambda^*)$ 是 $L_rho$ 的鞍点，则 $A x^*=b$，且 $-A^*lambda^*$ 属于 $f$ 在 $x^*$ 的次微分；可微时即 $nabla f(x^*)+A^*lambda^*=0$。当 $rho>0$ 时，$x$ 全局极小化 $x |-> L_rho(x,lambda^*)$ 当且仅当 $x$ 是原约束问题的全局极小点。加入 $frac(epsilon,2)norm(x)^2$（$epsilon>0$）使目标 $epsilon$-强凸，故有唯一极小点；有限维中它随 $epsilon "downarrow" 0$ 选取最小范数约束解。
对松弛形式，在 $(u,s)$ 处精确二阶导数为
$ mat(delim: "(", H_L+rho J_c^T J_c, -rho J_c^T; -rho J_c, rho I), quad H_L=H_f+sum_k (y_k+rho(c_k(u)-s_k))H_(c_k), $
其中 $J_c=D c(u)$。显式 $L_rho$ 在光滑 $f,c$ 下光滑，而 $L_rho^"elim"$ 一般仅一阶可微而非二阶可微。上述块矩阵的 $(u,u)$ 块含约束曲率，高斯--牛顿近似把 $H_L$ 换成 $H_f$，其二次型为 $delta u^T H_f delta u+rho norm(J_c delta u-delta s)^2$；二者对仿射约束恒同，在 $c(u)=s$ 且 $y=0$ 时对任意非线性 $c$ 也重合。]

#proposition[仿射约束的加速原始--对偶与对偶快速梯度][
设 $F$ 为 $mu$-强凸且 $L$-光滑，$A:X->Y$ 为线性算子，$mu_A,L_A$ 为相应的强凸、光滑参数。加速原始--对偶梯度法维护状态 $(x^k,y^k,y^(k-1),x_f^k,y_f^k)$，以 $x_g^k=tau_x x^k+(1-tau_x)x_f^k$、$y_m^k=y^k+theta(y^k-y^(k-1))$、$y_g^k=tau_y y^k+(1-tau_y)y_f^k$ 作插值与动量外推，再作原始、对偶梯度步。取标准参数使 $theta in [1/2,1)$，在鞍点处由距离项与 Bregman 项组成的 Lyapunov 势 $V$ 满足
$ V_(k+1)<=theta V_k, quad V_k<=theta^k V_0; $
于是 $N$ 步原始精度、线性可行性和次优性均按几何速率下降，达到 $epsilon$ 精度只需 $N$ 与 $log(epsilon^(-1))/(1-theta)$ 同阶。
在对偶空间，Fenchel 共轭 $F^*(q)=op("sup")_x(chevron.l q,x chevron.r-F(x))$ 使 $Phi(y)=F^*(A^T y)$ 具有 $frac(L_A,mu)$-光滑梯度，并在适当闭子空间上 $frac(mu_A,L)$-强凸。常动量快速梯度法 $w^k=y^k+beta(y^k-y^(k-1))$、$y^(k+1)=w^k-eta nabla Phi(w^k)$ 几何收敛；原始恢复 $x^k=x^*(A^T y^k)$ 与相应对偶迭代精确交织。等距参数化保持强凸与光滑常数，非等距缩放则可能破坏它们。]

#theorem[Benders 分解、整数割与有限终止][
设 $C subset X times Y$ 凸，$f$ 凸且在非空纤维上下有界，则 $v(x)=op("inf"){f(x,y):(x,y) in C}$ 在投影上凸。若每个 $h_k$ 满足 $h_k(x)<=v(x)$ 于主问题域 $P$，则约束 $h_k(x)<=alpha$ 的松弛主问题以 $c(x)+alpha$ 的最优值为原问题下界；增加割不降低下界，若某个割在极小点取等则下界精确。
对二进制向量 $w,w_0$，置 $d_H(w_0,w)=sum_(i: w_0(i)=1)(1-w_i)+sum_(i: w_0(i)=0)w_i$。则 $1<=d_H(w_0,w)$ 当且仅当 $w!=w_0$；Laporte--Louveaux 割 $w |-> Phi_0-(Phi_0-L)d_H(w_0,w)$ 在 $Phi>=L$ 时有效，而用 $sum_(i: w_0(i)=0)w_i$ 定义的下排除割在 $L<=Phi_0$ 时支配它，并对反单调 recourse 有效。更一般地，Magnanti--Wong 型加强拉格朗日割 $y |-> eta+chevron.l pi,y chevron.r$ 在相应线性规划对偶可行时支配核心点割，多场景非负加权后仍成立。
多面体对偶由有限顶点生成元与 Farkas 衰退锥的有限射线生成元作 Minkowski--Weyl 分解，从而给出有限池 Farkas 可行性证书与不可行证书；据此，多场景线性规划 Benders 迭代在每步加入违反的射线割或顶点割时有限终止，并在单调风险聚合下收敛到全局最优。多面体上线性目标的可达性、紧集与闭约束交的可达性保证主问题极小点存在。]
