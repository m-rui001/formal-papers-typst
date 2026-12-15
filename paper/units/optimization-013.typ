== 锥规划的对偶、投影与锥结构

#definition[锥线性规划][
设 $X,Y$ 为实 Hilbert 空间，$K subset X$ 为真闭凸锥，其内对偶锥为
$ K^* = lr(\{ y in X | lr(chevron.l y, x chevron.r) >= 0,\ forall x in K \}) $。
对连续线性算子 $A: X -> Y$ 及 $b in Y$、$c in X$，定义原始与对偶可行集
$ cal(P) = lr(\{ x in K | A x = b \}), quad cal(D) = lr(\{ y in Y | c - A^* y in K^* \}) $，
并令 $p = inf_(x in cal(P)) lr(chevron.l c, x chevron.r)$、$d = sup_(y in cal(D)) lr(chevron.l b, y chevron.r)$。若存在 $x in op("int") K$ 使 $A x=b$，称原始 Slater 条件成立；若存在 $y$ 使 $c-A^*y in op("int") K^*$，称对偶 Slater 条件成立。
]

#theorem[强对偶、KKT 条件与 Farkas 择一][
恒有弱对偶 $d <= p$。若对偶 Slater 条件成立，则在任意完备实 Hilbert 空间中 $d=p$。当 $Y$ 有限维时，原始 Slater 条件本身已推出 $d=p$，无需假设 $A$ 满射。此外，$x$ 与 $y$ 分别为原始、对偶最优且零间隙成立，当且仅当 $x in cal(P)$、$y in cal(D)$ 且
$ lr(chevron.l x, c - A^* y chevron.r) = 0 $。
在相同 Hilbert 空间设定下，若存在 $y_0$ 使 $A^* y_0 in op("int") K^*$，则 Farkas 择一为：$cal(P)$ 非空当且仅当对所有满足 $A^* y in K^*$ 的 $y$，都有 $lr(chevron.l b, y chevron.r) >= 0$。半正定锥自对偶时，上述互补松弛化为矩阵乘积为零；Hermitian 半正定锥情形亦然。
]

在矩阵空间中，余正锥与完全正锥互为内对偶，而双非负锥 $bb(S)_+^n inter bb(R)_+^(n times n)$ 的对偶是 $bb(S)_+^n + bb(R)_+^(n times n)$。指数锥提供另一类非自对偶的典型例子。

#proposition[指数锥及其对偶][
三维原始指数锥为
$ K_"exp" = lr(\{ (x,y,z) | (0 < y and y exp(x/y) <= z) or (x <= 0 and y=0 and 0 <= z) \}) $，
其对偶锥为
$ K_"exp"^* = lr(\{ (u,v,w) | (u<0 and 0<=w and -u exp(v/u-1)<=w) or (u=0 and 0<=v and 0<=w) \}) $。
该锥是闭、尖、实心的正则锥，但不自对偶，且对偶运算在 $K_"exp"$ 与 $K_"exp"^*$ 之间互逆。其内部分别由严格不等式刻画；此外，指数锥的图上表示给出对数-和-指数函数的有限锥约束刻画。
]

对于闭凸锥，法锥、极锥与度量投影满足清晰的互补关系，并可用于锥约束最佳逼近的对偶化。

#theorem[法锥、Moreau 分解与锥约束最佳逼近][
设 $K$ 为非空闭凸锥。则 $y in N_K(z)$ 当且仅当 $z in K$、$y in K^circle.small$ 且 $lr(chevron.l y, z chevron.r)=0$；等价地，$y in N_K(z)$ 当且仅当对所有 $alpha>0$ 都有 $z=op("proj")_K(z+alpha y)$。同时成立 Moreau 分解
$ w = op("proj")_K w + op("proj")_{K^circle.small} w $。
对最佳逼近问题
$ min_(x in K, A x = b) 1/2 norm(x-Z)^2 $，
定义对偶函数 $phi(xi) = 1/2 norm(op("proj")_K(A^* xi + Z))^2 - lr(chevron.l b, xi chevron.r)$。它凸且关于 $xi$ 的梯度为 $A op("proj")_K(A^* xi + Z) - b$，其光滑常数为 $norm(A)^2$。当 $A$ 满射、原始 Slater 条件成立且 $Y$ 有限维时，$phi$ 的每个下水平集均紧，故其达到最小值并产生满足互补松弛的原始—对偶最优三元组，且强对偶成立。
]

#proposition[无 Slater 条件时的尖锐现象][
Slater 条件并非纯技术假设。第二阶锥在连续线性映射下的像可以不是闭集，其边界点可落在闭包中而不属于像。在三维半正定锥上，原始与对偶问题均可达到有限最优值而仍有严格正的间隙；具体例子中原始值为 $1$、对偶值为 $0$。反过来，仅有原始 Slater 条件与零间隙并不能保证原始下确界可达：存在对偶 Slater 条件失效而原始下确界不可达的实例。
]

这些闭性与强制性的论证也适用于硬间隔优化：在有限维实内积空间中，闭约束集上的连续线性强制目标在可行时必达到最优，凸约束配内积范数时最优解唯一；有界秩矩阵集为闭集，故上述结论覆盖非凸秩约束情形。随机超平面舍入则由高斯角恒等式推出常数 $alpha_"GW"$，从而给出半定松弛的期望割值下界以及一般二次目标在单位列条件下的相应保证。
