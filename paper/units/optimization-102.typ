== 非凸稀疏近端算子

非凸 $ell_q$ 型惩罚在 $q in[0,1)$ 时虽失去凸性，但其标量近端问题仍具有闭式全局解，并且该解可通过径向约化与逐项分解推广到向量和矩阵。

#definition[标量近端问题][
设 $lambda >= 0$、$0 <= q < 1$，定义非凸稀疏惩罚
$ phi_q(x) = cases(0 & x = 0, abs(x)^q & x != 0) . $
当 $lambda > 0$ 时，再令
$ c(lambda,q) = (2 lambda (1-q))^(1/(2-q)), quad kappa(lambda,q) = (2-q) lambda^(1/(2-q)) (2(1-q))^((1-q)/(q-2)) . $
其中 $c(lambda,q)$ 是临界跳跃幅度，$kappa(lambda,q)$ 是区分零分支与活跃分支的阈值。对 $a in RR$，定义目标函数与全局极小点集
$ J_(lambda,q,a)(x) = lambda phi_q(x) + 1/2 (x-a)^2, quad P_(lambda,q)(a) = lr(\{ x in RR | J_(lambda,q,a)(x) = inf_(y in RR) J_(lambda,q,a)(y) \}) . $
]

#theorem[标量闭式刻画][
对 $lambda >= 0$、$0 <= q < 1$，集合 $P_(lambda,q)(a)$ 非空。若 $lambda > 0$，则对每个 $a$，方程
$ x - a + lambda q x^(q-1) = 0 $
在区间 $x > c(lambda,q)$ 内至多有一个解；当 $abs(a) > kappa(lambda,q)$ 时该解存在且唯一，记作 $pi.alt_(lambda,q)(a)$。此时
$ P_(lambda,q)(a) = cases(
  lr(\{0\}) & abs(a) < kappa(lambda,q),
  lr(\{0, op("sgn")(a) c(lambda,q)\}) & abs(a) = kappa(lambda,q),
  lr(\{ op("sgn")(a) pi.alt_(lambda,q)(abs(a)) \}) & abs(a) > kappa(lambda,q)
) . $
]

#proof[
由对称性只需考虑 $a >= 0$。目标函数在无穷远处二次增长且下方有界，故全局极小点存在；非零极小点必满足所列驻点方程。函数 $g(x) = x + lambda q x^(q-1)$ 在 $(c(lambda,q),infinity)$ 上严格递增，因而给出唯一大根 $pi.alt_(lambda,q)(a)$。再比较正分支与 $0$ 处的函数值：对 $x > 0$，等式 $J_(lambda,q,a)(x) = J_(lambda,q,a)(0)$ 等价于
$ a = x/2 + lambda x^(q-1), $
其右端在 $x = c(lambda,q)$ 处取最小值 $kappa(lambda,q)$。因此 $abs(a) < kappa$ 时零为唯一极小点，等于阈值时零与 $op("sgn")(a)c$ 并列，超过阈值时唯一大根为全局极小点。
]

对实内积空间 $H$ 中的向量 $b$ 及 $rho > 0$、$0 <= p < 1$，考虑径向目标
$ F_(rho,p,b)(v) = rho phi_p(norm(v)) + 1/2 norm(v-b)^2, quad v in H, $
并记其全局极小点集为 $M_(rho,p)(b)$。

#theorem[径向约化][
设 $rho > 0$、$0 <= p < 1$、$b in H$。则 $v in M_(rho,p)(b)$ 当且仅当 $r = norm(v) in P_(rho,p)(norm(b))$，并且当 $b != 0$ 时
$ v = frac(r, norm(b)) b, $
而当 $b = 0$ 时 $v = 0$。
]

事实上，固定 $norm(v)=r$ 后，目标中只有内积 $lr(chevron.l v, b chevron.r)$ 随方向变化，其在 $v$ 与 $b$ 同向时达到最大。对矩阵 $A in bb(R)^(m times n)$，记 $A_i$ 为其第 $i$ 行，定义逐项与逐行惩罚
$ E_q(A) = sum_(i=1)^m sum_(j=1)^n phi_q(A_(i j)), quad R_p(A) = sum_(i=1)^m phi_p(norm(A_i)) . $
显然 $E_0$ 是非零元素个数，$R_0$ 是非零行数，而 $R_1$ 是各行欧氏范数之和。

#theorem[矩阵可分近端最优性][
设 $eta > 0$、$0 <= q < 1$。若 $U_(i j) in P_(eta,q)(A_(i j))$ 对所有指标成立，则 $U$ 是目标 $W |-> eta E_q(W) + 1/2 norm(W-A)_F^2$ 的全局极小点。又设 $rho > 0$、$0 <= p < 1$，且对每一行 $r_i in P_(rho,p)(norm(B_i))$；令
$ U_i = cases(frac(r_i, norm(B_i)) B_i & B_i != 0, 0 & B_i = 0) . $
则 $U$ 是目标 $W |-> rho R_p(W) + 1/2 norm(W-B)_F^2$ 的全局极小点。
]

#proof[
逐项目标是各标量近端目标之和，故最小值可逐元素取得，第一段直接由标量闭式刻画得到。逐行目标在行与行之间分离，而每一行上的问题正是向量径向问题，应用径向约化即得第二段的行公式。
]

当 $q=0$ 时，$phi_0$ 是非零指示函数，且 $c(lambda,0)=kappa(lambda,0)=sqrt(2lambda)$，上述公式化为硬阈值规则：$abs(a)<sqrt(2lambda)$ 时极小点为 $0$，$abs(a)=sqrt(2lambda)$ 时 $0$ 与 $a$ 同时为极小点，$abs(a)>sqrt(2lambda)$ 时极小点为 $a$。当 $lambda=1$、$q=1/2$ 时，阈值为 $3/2$，跳跃幅度为 $1$，故在临界点 $a=3/2$ 处 $0$ 与 $1$ 同时为极小点，此即半阈值现象。

条件 $lambda>0$ 与 $q<1$ 均不可省略：若 $lambda=-1$、$q=0$、$a=0$，则 $(0,1]$ 上的函数值趋于 $-1$ 却达不到，近端集为空；若 $q=1$、$lambda=1$，则退化为通常的软阈值规则，在 $a=1$ 时唯一极小点为 $0$，而在 $a=2$ 时唯一极小点为 $1$，与 $q<1$ 时的阈值结构不同。
