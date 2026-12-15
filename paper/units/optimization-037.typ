== 一阶优化的步长、邻近分裂与随机收敛

本节讨论实希尔伯特空间 $H$ 上一阶极小化的步长控制、邻近分裂、拟牛顿与随机扰动。下文设 $f : H -> bb(R)$ 可微，$g = nabla f$；若 $g$ 为 $L$-Lipschitz，则称 $(f,g)$ 为 $L$-光滑。

#definition[Polyak–Łojasiewicz 条件][
设 $S subset H$，$f^* in bb(R)$。若存在 $mu>0$ 使
$ f^* <= f(x), quad 2 mu (f(x)-f^*) <= norm(g(x))^2 quad (x in S), $
则称 $(f,g)$ 在 $S$ 上满足常数 $mu$ 的 Polyak–Łojasiewicz 条件；当 $S=H$ 时称为全局条件。
]

#theorem[Polyak 递减增益递推][
设 $v_k>=0$，$alpha_k in (0,1]$，$epsilon_k>=0$，且
$ v_(k+1) <= (1-alpha_k)v_k + epsilon_k quad (k>=k_0). $
若 $sum_(k>=k_0) alpha_k = infinity$ 且 $epsilon_k/alpha_k -> 0$，则 $v_k -> 0$。
]
#proof[
将递推展开，$v_n$ 受初始项的连乘与加权和 $sum_j epsilon.alt_j product_(i>j)(1-alpha_i)$ 控制。由于 $sum alpha_i$ 发散，每个固定尾部的连乘趋于零；再把 $epsilon.alt_j<= delta alpha_j$ 的尾段与有限头段分开，便得极限为零。
]
取 $alpha_k=c(k+1)^(-p)$、$epsilon.alt_k=C(k+1)^(-q)$（$0<=p<=1$，$p<q$，$0<c<=1$，$C>=0$），即得幂律情形的 $v_k -> 0$。

对取扩展实值的真下半连续函数 $psi : H -> overline(bb(R))$，记 $op("prox")_(theta psi)(z)$ 为实现 $psi(u)+frac(1,2theta)norm(u-z)^2$ 极小化的点，并记一步更新为 $tilde x = op("prox")_(theta psi)(x-theta g(x))$。

#theorem[邻近梯度的收敛][
设 $f$ 为凸 $L$-光滑函数，$psi$ 为真下半连续凸函数，$theta in (0,1/L]$，并置 $F=f+psi$。则对任意 $z in op("dom") psi$ 及 $k>=1$，
$ F(x_k)-F(z) <= frac(norm(x_0-z)^2, 2 theta k). $
若 $f$ 还是 $mu$-强凸且 $theta mu<=1$，则迭代向极小点 $x^*$ 线性收敛：
$ norm(x_k-x^*)^2 <= (1-theta mu)^k norm(x_0-x^*)^2. $
若去掉 $f$ 与 $psi$ 的凸性而仅设 $f$ 为 $L$-光滑、$psi$ 真下半连续且有下界，则在 $theta L<1$ 时，限制次梯度残差的最小值趋于零，并在 $O(epsilon.alt^(-2))$ 步内得到 $epsilon.alt$-稳定点。
]
#proof[
凸情形由邻近梯度的三点不等式导出 $2 theta(F(x_(k+1))-F(z))<=norm(x_k-z)^2-norm(x_(k+1)-z)^2$，对 $k$ 求和即得次线性界；强凸性再补上 $mu$ 项，使误差按几何级数收缩。非凸情形由光滑函数的二次上界和邻近下降得到平方步长可和，从而最小限制次梯度残差为 $O(k^(-1/2))$。
]

投影次梯度、二块 ADMM 与算子耦合鞍点利用同一势能机制：闭凸集上的投影次梯度具有 $O(1/sqrt(N))$ 的最佳迭代与遍历界；二块 ADMM 的李雅普诺夫势单调不增并在适当条件下全局收敛；$(x,y)$ 为算子耦合鞍点等价于 $-K^*y in partial G(x)$ 与 $K x in partial F^*(y)$ 同时成立。

#theorem[二循环递推与紧致表示][
在有限维欧氏空间给定历史对 $(s_i,y_i)$ 与正定矩阵 $H_0$。L-BFGS 二循环递推输出等于从 $H_0$ 依次作逆 BFGS 更新所得矩阵作用于 $q$ 的结果，记所得矩阵为 $H$；若所有 $lr(chevron.l y_i,s_i chevron.r)>0$，则 $H$ 正定，且对 $g!=0$，方向 $d=-H g$ 满足 $lr(chevron.l g,d chevron.r)<0$。递归原始 Hessian 近似与其逆 BFGS 近似互逆，并具有紧致表示 $sigma_0 I-U M^(-1)U^T$。
]
#proof[
后向递推记录的 $alpha_i$ 与前向递推逐次消去秩一项，所得等式恰等于按时间折叠的逆 BFGS 更新；正曲率保证每个秩一更新保持正定。紧致表示由矩阵逆引理整理 $M$ 的块结构得到。
]

#theorem[局部 PL 下的随机梯度下降][
设 $F=sum_(i=1)^N f_i$ 在闭球 $B_R(x_0)$ 上满足 $mu$-PL 条件，各 $f_i>=0$ 且为 $beta$-光滑，且 $mu<=N beta$。记 $g_i=nabla f_i$，取步长 $0<eta<=mu/(N^2 beta^2)$，并对独立均匀的随机指标 $omega_k$ 令
$ x_(k+1)=x_k-eta g_(omega_k)(x_k). $
只要轨迹停留在 $B_R(x_0)$ 内，截断势能的条件期望按固定比例下降；若
$ frac(2N sqrt(2 beta sum_i f_i(x_0)), mu alpha) <= R, quad 0<alpha<=1, $
则对每个步数 $n$，轨迹在 $n$ 步内始终留在球内的概率至少 $1-alpha$。
]
#proof[
在未离开球的截断事件上，局部 PL 把势能下降与全梯度平方联系起来，而各 $f_i$ 的非负 $beta$-光滑性给出自界估计，故每步条件期望按固定比例下降。归纳并使用马尔可夫不等式，同时由半径条件控制越界概率，即得结论。
]

#example[二次势上的 Polyak 步长][
在非平凡实希尔伯特空间取 $f(x)=norm(x)^2$、$f^*=0$，则梯度为 $2x$，Polyak 一步迭代把 $x$ 送到 $(1-gamma/2)x$。因此 $gamma=2$ 时一步到达极小点，$gamma=1$ 时按因子 $1/2$ 几何收缩；而 $gamma>4$ 时与极小点的距离反而增大。
]
