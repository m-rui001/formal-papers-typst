== 巴拿赫代数值的 Wiener 级数与 Wiener 矩阵代数

设 $G$ 为加法群，$B$ 为复巴拿赫代数。离散空间 $ell^1(G, B)$ 由满足 $sum_(g in G) norm(x(g)) < infinity$ 的函数 $x : G -> B$ 组成，其范数为 $norm(x) = sum_(g in G) norm(x(g))$。对 $x, y in ell^1(G, B)$，级数

$ (x * y)(g) = sum_(h in G) x(h) y(g - h) $

绝对收敛，卷积满足结合律与分配律，并且 $norm(x * y) <= norm(x) norm(y)$。于是 $ell^1(G, B)$ 成为巴拿赫代数，单位元是点质量 $delta_0$；点质量满足 $delta_g * delta_h = delta_(g + h)$，而 $b delta_g$（$b in B$）给出代数中的一般点质量。当 $G = bb(Z)$、$B = bb(C)$ 时，这就是经典的 Wiener 代数。

#definition[标量作用与 Fourier 点值][设 $G = bb(Z)$。对 $phi in ell^1(bb(Z), bb(C))$ 与 $x in ell^1(bb(Z), B)$，公式

$ (phi * x)(n) = sum_(m in bb(Z)) phi(m) x(n - m) $

定义 $ell^1(bb(Z), B)$ 上的连续线性算子。对每个 $theta in bb(T)$，映射

$ x mapsto sum_(m in bb(Z)) e^(2 pi i m theta) x_m $

是从 $ell^1(bb(Z), B)$ 到 $B$ 的连续代数同态。]

点值同态把绝对收敛的 Fourier 级数送到 $B$ 中相应的值，这正是下文可逆性假设的含义。

为构造局部化子，在单位圆周 $bb(T)$ 上对 $0 < delta < 1/2$ 定义周期帐篷函数

$ w_delta(theta) = max(0, 1 - norm(theta) / delta) $，

其中 $norm(theta)$ 表示 $theta$ 到零点的圆周距离；梯形局部化子定义为 $t_delta = 2 w_(2 delta) - w_delta$（$0 < delta < 1/4$）。

#lemma[局部化子的 Wiener 范数][帐篷函数连续，其 Fourier 系数为

$ hat(w)_0 = delta, quad hat(w)_n = frac(sin(pi n delta)^2, delta (pi n)^2) quad (n != 0) $，

从而 $w_delta$ 的 Wiener 范数等于 $1$；梯形局部化子 $t_delta$ 的 Wiener 范数不超过 $3$。]

#proof[系数公式由分段积分直接得到，对非零系数求和即知范数为 $1$；梯形函数是两个帐篷函数的线性组合，故其范数不超过 $2 + 1$。]

#lemma[交换子差的衰减][对 $0 < delta < 1/4$、$m in bb(Z)$ 与 $theta_0 in bb(T)$，函数

$ theta mapsto t_delta(theta - theta_0) (e^(2 pi i m theta) - e^(2 pi i m theta_0)) $

的 Wiener 范数在 $delta -> 0^+$ 时趋于 $0$。在 $theta_0 = 0$ 处有定量估计：该范数不超过 $8 delta + C abs(m) sqrt(delta)$，其中 $C$ 为绝对常数。]

#proof[把函数平移到 $theta_0 = 0$ 的情形，展开为有限和后分部积分，并用 Bessel 不等式控制余下的平方可和部分，即得所述的界。]

此外，适当平移的 $M$ 个帐篷函数在 $M >= 5$ 时构成单位分解，这一有限分解是下面定理的局部化工具。

#theorem[Bochner–Phillips 定理][设 $a in ell^1(bb(Z), B)$，$F(theta) = sum_(m in bb(Z)) e^(2 pi i m theta) a_m$。若 $F(theta)$ 对每个 $theta in bb(T)$ 都是 $B$ 中的可逆元，则 $F$ 在 Wiener 代数 $A(bb(T), B)$ 中可逆，即 $F^(-1)$ 也具有绝对收敛的 Fourier 级数。]

#proof[用帐篷函数的单位分解把圆周分成有限段，在每一段上以某个中心点处 $F$ 的逆作为近似逆；由紧性只需有限多个中心，而交换子差的衰减说明局部化子与乘法的误差在 Wiener 范数下任意小，于是局部近似逆可以拼接成全局的近似逆，最后取极限并利用巴拿赫代数的完备性。]

最后考虑算子代数。记 $W(bb(Z))$ 为 Baskakov–Sjöstrand Wiener 矩阵代数。

#definition[Wiener 矩阵][双无限复矩阵 $A = (a_(i j))_(i, j in bb(Z))$ 称为 Wiener 矩阵，若存在非负可和序列 $d : bb(Z) -> bb(R)$，使得

$ abs(a_(i j)) <= d(i - j) $

对一切 $i, j in bb(Z)$ 成立。]

这样的矩阵通过 $(A u)_i = sum_j a_(i j) u_j$ 定义 $ell^2(bb(Z), bb(C))$ 上的有界算子，其算子范数由 $sum_k d(k)$ 控制；矩阵的乘积与共轭转置仍在代数之内。记 $S$ 为移位矩阵。

#theorem[逆闭性][若 Wiener 矩阵 $A$ 在 $ell^2(bb(Z), bb(C))$ 上诱导的有界算子可逆，则其逆算子仍由某个 Wiener 矩阵 $B$ 表示，且 $A B = B A = I$。此外，若有界序列 $x in ell^infinity(bb(Z))$ 满足 $A x = 0$，则 $x = 0$。]

#proof[把 $A$ 视为以可和的主对角序列为系数的 Wiener 级数，用帐篷函数的单位分解作局部化；在每一片上，相应符号在 $B$ 中可逆，由 Bochner–Phillips 定理得到局部逆，再粘合并取极限。证明中用到：复 Hilbert 空间上一致强制的有界算子必可逆。]

#example[三对角矩阵][矩阵 $4 I + S + S^(-1)$ 与 $2 I - S - S^(-1)$ 都是 Wiener 矩阵：前者的主对角元为 $4$、次对角元为 $1$，严格对角占优；后者是一维离散负 Laplace 算子，其主对角元为 $2$、次对角元为 $-1$。]
