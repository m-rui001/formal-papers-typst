== 二阶优化、自和谐函数与集合优化

#definition[带形状的立方正则化模型][
设 $U$ 为正交矩阵。对向量 $s$ 定义形状范数
$ norm(s)_U := norm(U^T s)_3 . $
它是范数，且对 $n$ 维坐标满足
$ n^(-1/6) norm(s)_2 <= norm(s)_U <= norm(s)_2 . $
给定 $f_0,g,B,mu$，定义立方正则化模型
$ m(s) = f_0 + g^T s + frac(1, 2) s^T B s + frac(mu, 3) norm(s)_U^3 . $
]

当 $B=U op("diag")(lambda) U^T$ 时，上式按 $U$ 的坐标分离为一维模型之和；一维模型 $g t + frac(lambda,2)t^2+ frac(mu,3)abs(t)^3$ 的全局极小点有闭式表达，退化情形单独选取 $ -lambda/mu $。在 Hilbert 空间上，类似模型可配任意有界（甚至非对称）的拟牛顿曲率算子与范数等价正则项，接受步由实际下降与模型下降之比决定。

#theorem[自适应立方正则化的全局收敛性][
设 $f$ 为下有界的连续可微函数，梯度连续，曲率算子 $B_k$ 一致有界，正则项 $phi_k$ 一致等价于 Hilbert 范数。若每步取至少不劣于负梯度方向的试探步，并按下降比接受或拒绝，则
$ liminf_(k -> infinity) norm(nabla f(x_k)) = 0 . $
若梯度在步长趋于零的子列对上一致连续，则整条迭代序列满足同一结论。]

#theorem[Newton–Kantorovich 定理][
设 $E,F$ 为 Banach 空间，$f:E→F$ 在凸集 $D$ 上二次可微，$x_0∈D$。记
$ psi_(eta,K)(t) = frac(K,2)t^2 - t + eta , quad t_star = frac(1 - sqrt(1-2K eta), K) , $
并假定 $eta≥0$、$K>0$、$K eta≤1/2$、闭球 $overline(B)(x_0,t_star)⊆D$，且 $f$ 在 $D$ 上满足仿射协变的 Kantorovich 条件。则 Newton 迭代 $x_(k+1)=x_k-D f(x_k)^(-1) f(x_k)$ 收敛到 $D$ 中的一个零点 $x_star∈overline(B)(x_0,t_star)$。此外，$x_star$ 在另一 Kantorovich 根所界定的开球内唯一；当 $K eta=1/2$ 时，它在闭球 $overline(B)(x_0,t_star)$ 内唯一。该条件对值域连续线性等价的后复合保持不变，故定理是仿射协变的。]

#definition[自和谐函数][
设 $f:RR^n→RR$ 凸且 $C^3$，$M≥0$。记 $H(x)=nabla^2 f(x)$，$norm(v)_z=sqrt(v^T H(z)v)$。若
$ abs(D^3 f(x) lr([u,u,u])) <= 2 M (u^T H(x) u)^(3/2) $
对所有 $x,u$ 成立，称 $f$ 为 $M$-自和谐的；由对称三线性极化的 Banach 定理，对角三次界可提升为全三线性界。若 $f$ 凸且 $C^2$，存在 $M>0$ 使
$ H(y)-H(x) <= M norm(x-y)_z H(w) $
对所有 $x,y,z,w$ 在 Loewner 序下成立，称 $f$ 为 $M$-强自和谐的。记 Newton 减量 $lambda(x)=sqrt(nabla f(x)^T H(x)^(-1) nabla f(x))$。]
Loewner 序下的正定二次型夹逼与矩阵区间积分保持正定性，为这些 Hessian 比较提供了基础。

#theorem[自和谐 Newton 理论][
在相应 Hessian 正定或全局严格凸假设下，对 $M$-自和谐函数有 Dikin 夹逼
$ (1-M norm(y-x)_x)^2 H(x) <= H(y) quad (M norm(y-x)_x<1) , $
阻尼 Newton 步满足
$ f(x^+)-f(x) <= -M^(-2) omega(M lambda(x)) , $
且纯 Newton 步在 $lambda(x)<1/M$ 时满足
$ lambda(x^+) <= frac(M lambda(x)^2, (1-M lambda(x))^2) . $
对强自和谐函数，Hessian 及其逆满足 $(1+M norm(y-x)_x)^(-1) H(x) <= H(y)$ 型夹逼，并给出 $C^2$ 阻尼下降 $f(x)-f(x^+) >= frac(1, 4M^2) omega(2M lambda(x))$。所有自和谐函数有全局 Nesterov 下界
$ f(y) >= f(x) + nabla f(x)^T (y-x) + M^(-2) omega(M norm(y-x)_x) , $
以及不要求严格凸的有理下界，其中末项换为
$ frac(norm(y-x)_x^2, 2(1+M norm(y-x)_x)) . $
这里 $omega(t)=t-log(1+t)$。]

在二阶光滑性方面，若 Hessian 为 $rho$-Lipschitz，则三次 Taylor 上界成立；任一满足 $norm(nabla f(x))<=epsilon$ 的点或为 $(epsilon,sqrt(rho epsilon))$-二阶稳定点，或为严格鞍点，后者在有限维时给出负曲率特征方向。对 $L$-光滑且下有界的函数有自界不等式 $norm(nabla f(x))^2 <= 2L(f(x)-f_"low")$。拟牛顿近似中，SR1 更新保持对称并满足割线方程；在保护条件下其有限内存窗口具有 Frobenius 界，且 Byrd–Nocedal–Schnabel 公式将其紧表示为低秩修正。

集合优化中，记 $A <=_l B$ 表示每个 $b∈B$ 被某个 $a∈A$ 在逐坐标序下小于等于；严格版本用强支配。集合值映射 $F:X→2^(RR^ι)$ 的 $l$-弱有效解指 $x_bar∈Omega$ 且不存在 $x∈Omega$ 使 $F(x)$ 严格下集优于 $F(x_bar)$。单侧 Hausdorff 过量为
$ e(A,B)=op("sup")_(a in A) op("inf")_(b in B) norm(a-b) . $
对真锥 $K$ 及内点方向 $e$，Gerstewitz 泛函定义为
$ phi_(K,e)(x)=op("inf") lr(\{ t in RR | t e - x in K \}) . $
对集合值映射，以 $F(z)+K$ 为 $K$-上图，用单侧过量定义锥 Fréchet 上、下子微分；单值实函数时它们退化为通常的 Fréchet 次微分，而沿锥方向的单侧界给出 $K$-Lipschitz 性。

#theorem[集合优化的基本结果][
设 $ι$ 有限。紧集 $A⊆RR^ι$ 的 Pareto 极小集满足外部稳定性：每个 $y∈A$ 都有极小元 $z∈A$ 使 $z<=y$；故非空紧集的 Pareto 极小集非空。单侧过量在左右集合同时加 $K$、取闭包，以及把 $K$ 换为内部时保持相应不变性；当 $B$ 紧且 $alpha>=0$ 时，$e(A,B)<=alpha$ 等价于 $A$ 包含于 $B$ 与半径 $alpha$ 的闭球之和。实心真锥的正规性在赋范空间中等价于存在 $alpha>0$，使 $z,y,y-z∈K$ 时 $norm(z)<=alpha norm(y)$。对 $phi_(K,e)$ 有连续、凸、正齐次和平移协变，且
$ lr(\{x | phi_(K,e)(x) <= r\}) = r e - K . $
此外，$K$-紧致集在局部凸空间中弱 $K$-闭，$K$-序列紧致集在赋范空间中 $K$-有界且 $K$-闭；Pontryagin 差 $A$ 关于 $B$ 由 $forall b in B, x+b in A$ 刻画，其与 $B$ 的和包含于 $A$。有限重向量化 $p$ 的弱有效投影随 $p$ 单调，并逼近下弱有效决策集；决策集有 $m$ 个元素时取 $p=max(1,m-1)$ 即精确。]
