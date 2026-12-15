== 加权线性系统与指数卷积的数值理论

#definition[加权指数卷积][
设 $E_1, ..., E_n$ 为独立同分布的单位速率指数变量，权重 $w_i > 0$。对可积函数 $g$，置
$ T_w g(y) = w^(-1) e^(-y/w) integral_0^y e^(x/w) g(x) dif x, quad y > 0. $
单步密度为 $p_w(y)=w^(-1)e^(-y/w)$，并按
$ p_(w_1,...,w_n)(y)=T_(w_1) p_(w_2,...,w_n)(y) $
递推，令 $y <= 0$ 时为零。所得 $p_(w_1,...,w_n)$ 称为加权指数卷积密度。
]

该递推给出 $sum_i w_i E_i$ 的密度。它连续、在 $(0,infinity)$ 上严格正，对权重置换不变；至少两个权重时在 $0$ 处为零。其导数由相同的分部积分递推给出，并满足一阶微分恒等式，使密度至多由非负转非正一次，故为弱单峰。记 $F_w(alpha)=P(sum_i w_i E_i <= alpha)$。在标准概率单纯形上，$F$ 关于 $w$ 连续并达到最大值；关于 $w$ 的一阶变分核为
$ Phi_(w s)(alpha, v) = p_(w s)(alpha) - integral_0^alpha e^(-t/v) p'_w s(alpha - t) dif t. $
对 $alpha > 0$ 及至少两个正权重，任一常值在 $(0,infinity)$ 上至多被该核取两次；在内点严格正极大点处，相同坐标给出相同核值。

#theorem[小概率上界][
设 $E_i$ 相互独立且服从单位速率指数分布，$w_i >= 0$， $sum_i w_i = 1$。对 $0 < alpha <= 1\/2$，
$ P(sum_i w_i E_i <= alpha) <= 1 - e^(-alpha). $
特别地有 $P(sum_i w_i E_i <= alpha) <= alpha$。若 $n=1$、$w_1=1$，则对一切 $0 <= alpha$ 等式 $P(E_1 <= alpha)=1-e^(-alpha)$ 成立；若 $n=2$ 且权重均为 $1\/2$，则在 $(0,1\/2]$ 上不等式严格；而 $1-e^(-alpha)$ 不能作为对所有 $alpha > 0$ 的上界。
]

下面转向线性系统。设 $W$ 为实对称正定矩阵，$C$ 为 $k times n$ 实矩阵，$d in bb(R)^k$。若 $C p=d$ 相容，定义加权最小范数解
$ p^* = W C^T (C W C^T)^(+) d. $
当 Gram 矩阵 $C W C^T$ 可逆时也可用其逆；一般情形伪逆即可。$p^*$ 与在 $W^(-1)$ 所定义内积下投影到解集的投影一致。

#theorem[加权最小范数解与 KKT 鞍点][
在 $W^(-1)$ 所定义的内积下，$p^*$ 是仿射可行集 $\{p | C p=d\}$ 的唯一最小范数元；对任意可行 $p$，有勾股分解
$ p^T W^(-1)p = (p^*)^T W^(-1)p^* + (p-p^*)^T W^(-1)(p-p^*). $
当 $C W C^T$ 可逆时，鞍点系统
$ mat(delim: "(", W^(-1), C^T; C, 0) mat(delim: "(", p; lambda) = mat(delim: "(", g; d) $
有唯一解；其原变量在 $g=0$ 时为 $p^*$，而位于 $C^T$ 值域内的 $g$ 只改变约束乘子。
]

#proof[
关键是把约束乘子消去。由第一式得 $p = W(g - C^T lambda)$，代入第二式得到 $C W C^T lambda = C W g - d$，故 Gram 矩阵可逆时解唯一。再令 $g=0$ 即得 $p=p^*$。勾股分解则由 $C(p-p^*)=0$ 推出 $p-p^*$ 与 $p^*$ 正交。
]

对正权向量 $r_i$ 与相容系统 $A x=b$，加权最小能量
$ E(A,b,r) := op("inf") lr(\{ sum_i r_i x_i^2 | A x=b \}) $
由 $D=op("diag")(r_1^(-1),...,r_n^(-1))$ 所给出的 $D A^T (A D A^T)^(+) b$ 达到；它对 $r$ 单调、对正数缩放齐次，并具有相应的灵敏度下界。进一步，令 $D=op("diag")(d_1,...,d_n)$，置
$ Delta_0 = D lr(g - A^T (A D A^T)^(+) A D g), quad eta = g^T Delta_0. $
当 $d_i>0$ 且 $eta>0$ 时，增广系统 $mat(delim: "(", A; g^T) Delta = mat(delim: "(", 0; tau)$ 的最小加权能量为 $tau^2 \/ eta$，其极小元为 $(tau\/eta) Delta_0$；而 $eta=0$ 当且仅当 $g$ 与 $A$ 的核正交。

对三对角矩阵 $T=op("tridiag")(a,b,c)$，即 $T_(i i)=a_i$、$T_(i+1,i)=b_i$、$T_(i,i+1)=c_i$，Thomas 主元由
$ w_0=a_0, quad w_(k+1)=a_(k+1)-frac(b_k c_k,w_k) $
递推，下因子 $L$ 的对角元为 $1$、次对角元为 $b_k\/w_k$，上因子 $U$ 的对角元为 $w_k$、超对角元为 $c_k$。

#theorem[Thomas 分解与稳定性][
若全部主元 $w_k != 0$，则 $T=L U$，且 $op("det") T = product_k w_k$，前后代入给出 $T x=d$ 的唯一解。若 $T$ 严格行对角占优且最小占优余量为 $delta>0$，则在任意赋范域上所有主元非零，并有
$ norm(x)_infinity <= delta^(-1) norm(d)_infinity. $
在实数域上若对角线元均为正，则所有 $w_k>0$ 且 $op("det") T>0$。Thomas 算法的运算量为 $8(n-1)+1$。严格性不可削弱：即使 $T$ 可逆，弱行对角占优仍可能发生主元消失。
]

对矩阵 $A,B$，$X$ 极小化 $norm(A X-B)_F$ 当且仅当正规方程 $A^*A X=A^*B$；唯一最小范数解为 $A^(+) B$，并有残差与最小范数两种勾股分解。非负对角权可通过左乘或右乘平方根对角阵化为此情形。奇异值阈值截断由谱投影
$ P_"tol" = chi_( \{ s>0, s >= op("max")("tol",0)^2 \} )(A^* A), quad A_"tol" = A P_"tol" $
定义。若 $P_K$ 为到 $ker K$ 的正交投影，则 Eldén 加权伪逆
$ K_L = lr(1 - (L P_K)^(+) L) K^(+) $
满足前两条 Penrose 方程，其列由联合 Gram 矩阵 $K^*K+L^*L$ 的值域投影固定。若 $G=B^*B$ 且 $B$ 可逆，矩阵 $K$ 称为 $G$-酉，是指 $K^* G K=G$；这等价于 $B K B^(-1)$ 为通常酉矩阵。

#theorem[酉 Procrustes 最优性][
设方阵 $M$ 的奇异值分解为 $M=U_1 Sigma U_2^*$，其中 $U_1,U_2$ 为酉矩阵， $Sigma=op("diag")(sigma_i)$ 且 $sigma_i >= 0$。则 $U_1 U_2^*$ 在全体酉矩阵 $U$ 中极小化 $norm(M-U)_F$。更一般地，对 $G=B^*B$（$B$ 可逆）及参考矩阵 $K_0$，存在 $G$-酉矩阵 $K$ 极小化 $norm(B(K_0-K)B^(-1))_F$，且其计算化归为对 $B K_0 B^(-1)$ 的通常 Procrustes 问题。
]
