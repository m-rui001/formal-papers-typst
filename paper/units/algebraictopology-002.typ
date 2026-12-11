== 示性类、Steenrod 代数与同伦场论

#definition[形式 Chern 根与 Chern 类][设 $R$ 为交换环，$x = (x_i)_(i in I)$ 是 $R$ 中的一族形式 Chern 根。总 Chern 多项式为 $c_t(x) = product_(i in I) (1 + x_i t)$，其 $t^k$ 的系数记为 $c_k(x)$；总 Pontryagin 多项式为 $p_t(x) = product_(i in I) (1 + x_i^2 t^2)$，其 $t^(2k)$ 的系数记为 $p_k(x)$。]

由定义 $p_k(x) = c_k(x^2)$。若 $R$ 是交换 $bb(Q)$-代数，第 $n$ 个有理 Chern 特征标为 $"ch"_n(x) = frac(1, n!) sum_(i in I) x_i^n$；对根族 $(x_i + y_j)_(i,j)$ 有 $"ch"_n = sum_(a+b=n) "ch"_a(x) "ch"_b(y)$。对偶丛的 Chern 类为 $(-1)^i c_i$，而把每条根换成 $x_i$ 与 $-x_i$ 的复化满足 $c_(2k) = (-1)^k p_k(x)$，奇数次 Chern 类为零。

#theorem[Girard–Newton 恒等式][对任意 $n in bb(N)$，
$ sum_(j=0)^(n-1) (-1)^(n-1-j) c_j(x) sum_(i in I) x_i^(n-j) = n c_n(x) $。]

把 $c_t(x)$ 写成根的对数导数形式并比较 $t^(n-1)$ 的系数即得此式；在有理代数上它给出球面的 $(n-1)!$ 型 Chern 阶乘公式。

模 $2$ 的 Steenrod 代数的对偶是 $cal(A)_* = bb(F)_2[xi_1, xi_2, dots]$，其上由余乘积 $Delta(xi_i) = sum_(k=0)^i xi_(i-k)^(2^k) ⊗ xi_k$、增广与对极 $chi$ 构成交换但非余交换的 Hopf 代数。对极满足有序分拆公式 $chi(xi_i) = sum_(pi in "Comp"(i)) product_k xi_(pi_k)^(2^(s_k(pi)))$，且 $chi$ 是对合。截断理想 $I(n)$ 是 Hopf 理想，商代数 $cal(A)_*(n)$ 以指数落在 $lr(\{ 0, dots, 2^(n+1-i)-1 \})_(i=0)^n$ 中的单项式为基。作为 $cal(E)_infinity$-环谱，$H bb(F)_2$ 在 $cal(A)_*$ 上给出 Dyer–Lashof 运算 $Q^s$：生成元级数 $Xi(t) = sum_(k>=0) xi_k t^(2^k-1)$ 在系数取自 $cal(A)_*$ 的形式幂级数环中有唯一乘法逆 $A(t)$，它决定 $Q^s overline(xi)_i$ 的闭式，并给出递推 $Q^(2^i) overline(xi)_i = overline(xi)_(i+1)$；同时 Thom 定向把正次数的配边类送到可分解理想 $I^2$ 中。

分次 Steenrod 平方 $"Sq"^i : A_n -> A_(n+i)$ 满足 $"Sq"^0 = "id"$、Cartan 公式与 Adem 关系；在 $bb(F)_2[X]$ 上它由 $X |-> X + X^2$ 生成，并满足 $"Sq"^1 "Sq"^(2k) = "Sq"^(2k+1)$ 与 $"Sq"^1 "Sq"^(2k+1) = 0$。在对称函数环 $bb(F)_2[w_1, w_2, dots]$ 上有 Wu 公式
$ "Sq"^k(w_j) = sum_(t=0)^k binom(j-k+t-1, t) w_(k-t) w_(j+t) $，
因此若 $m > 0$ 是使 $w_m != 0$ 的最小次数，则 $m$ 是 $2$ 的幂；Thom 模上 $"Sq"^a (U f) = sum_(i=0)^a U w_(a-i) "Sq"^i f$。总 Stiefel–Whitney 类对直和满足乘法公式，Wu 类给出满足截断条件的 Stiefel–Whitney 序列。

#theorem[Čech 可定向性][设 $X$ 为拓扑空间，$l >= 1$，$c = (c_(i j))$ 为覆盖 $U$ 上的连续 $O(l)$-值上闭链，它粘出球丛 $S^(l-1) -> E -> X$。以 $det_2 : O(l) -> bb(Z)/2 bb(Z)$ 所得的 Čech 类记为 $w_1(c)$，则 $c$ 可定向当且仅当 $w_1(c) = 0$，且 $w_1$ 对直和可加。]

#proof[把转移函数连续地约化到 $"SO"(l)$ 等价于该 Čech 上同调类消失；Möbius 上闭链给出不可定向的例子。规范等价的闭上链粘出同胚的球丛，而由 $"SO"(l) -> "SO"(l+1) -> S^l$ 的长正合列归纳可得 $pi_2("SO"(l)) = 0$。]

#theorem[Borel 同伦商][设群 $G$ 作用于拓扑空间 $X$，则 $X_(h G) = E G times_G X -> B G$ 是以 $X$ 为纤维的 Serre 纤维丛。若 $X$ 可缩，则投影是弱同伦等价；等变弱同伦等价在同伦商上诱导弱同伦等价；对自由的商覆盖，同伦商弱等价于轨道空间。]

不动点给出全局截面，平凡作用时 $X_(h G)$ 同胚于 $B G times X$，纤维包含与投影给出同伦群的长正合列。

设 $C$ 为张量三角范畴，其素厚张量理想构成 Balmer 谱 $"Spc"(C)$，并令 $"supp"(X) = lr(\{ cal(P) in "Spc"(C) | X in.not cal(P) \})$。支撑系是取值于拓扑空间 $T$ 的闭子集指派 $sigma$，它满足张量与三角相容条件；此时存在唯一连续映射 $f : T -> "Spc"(C)$ 使 $f^(-1)("supp"(X)) = sigma(X)$，即 Balmer 谱是支撑系的终端对象。

闭子集恰为零轨迹 $Z(cal(F))$，而 $sigma$ 在一点处截出的理想是素厚张量理想。相对于递减的厚张量理想滤链，对象的色型为使它属于第 $n$ 层而不属于第 $n+1$ 层的 $n$；周期有限维向量空间范畴由单位对象厚生成。

设 $G$ 为群，Turaev 的正规化交叉 $2$-上闭链 $theta : G times G -> A$ 满足乘法上闭链条件、对角共轭不变性与交叉交换性。交叉 $G$-代数是带分次 $L_alpha$、共轭作用 $phi_beta : L_alpha -> L_(beta alpha beta^(-1))$ 与 Frobenius 配对 $eta$ 的结合含幺 $K$-代数；群代数 $K[G]$ 与扭曲群代数 $K_theta[G]$ 是其基本例子，其 Frobenius 迹 $epsilon(x) = eta(x, 1)$ 在非中性分量上为零且 $G$-不变，有限个因子的带单位权直和保持非退化性。

#theorem[交叉 $G$-代数与曲面计数][在交叉 $G$-代数中，中性分量 $L_1$ 是交换的，且 $eta(x, y) = epsilon(x y)$。对有限群 $G$，记 $N_(G,g)(z)$ 为满足 $product_(j=1)^g [alpha_j, beta_j] = z$ 的 $2g$ 元组的个数，则 $N_(G,g)(w z w^(-1)) = N_(G,g)(z)$，且 $N_(G,g_1+g_2)(z) = sum_(x in G) N_(G,g_1)(x) N_(G,g_2)(x^(-1) z)$；若 $G$ 交换，则 $N_(G,g)(1) = abs(G)^(2g)$。]

前两条由扭曲交换性作用于同次齐次分量得到；计数公式则是对把手元组作对角共轭与连通和拼接，并按中间的全纯元素 $x$ 分解的结果。

群代数上的恒等系数迹是对称 Frobenius 泛函，当 $abs(G)$ 在 $R$ 中可逆时 $R[G]$ 可分。在 Turaev–Turner 扩张 Frobenius 代数中，把手元 $w = sum_i e_i f_i$ 满足 Dyck 关系 $w theta = theta^3$，故非定向闭曲面配分函数 $epsilon(w^g theta^k) = epsilon(theta^(2g+k+1))$；分裂半单情形给出 Verlinde 公式 $sum_s lambda_s^(1-g)$，取 $lambda_r = (abs(G)^(-1) d_r)^2$ 即得 Mednykh–Frobenius 状态和。扭曲群代数上的 Frobenius 余乘积在边模规范变换下不变，并给出主 $G$-丛的同伦场论配分函数：当把手全纯的总换位子为单位元时它等于 $sum_s lambda_s lambda_s^(-g) chevron.l theta_s, u chevron.r$，否则为零。
