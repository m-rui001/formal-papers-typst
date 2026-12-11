== 对角型 Nichols 代数的结构与反射

#definition[辫状向量空间][设 $K$ 为交换环，$V$ 为 $K$-模。$V$ 上的辫状结构是 $V times.o V$ 的一个 $K$-线性自同构 $c$，满足 Yang–Baxter 方程
$ (c times.o id)(id times.o c)(c times.o id) = (id times.o c)(c times.o id)(id times.o c). $
线性映射 $f : V -> W$ 称为辫状的，若 $c_W (f times.o f) = (f times.o f) c_V$。]

取基 $x_i$（$i in I$）。若 $c(x_i times.o x_j) = q_(i j)(x_j times.o x_i)$，则称辫状关于该基是对角的，$q = (q_(i j))$ 称为对角辫状矩阵，并称 $q_(i j) q_(j i)$ 为互辫状标量。两个对角辫状矩阵 $q, q'$ 称为扭曲等价，若对所有指标有 $q_(i i) = q'_(i i)$ 与 $q_(i j) q_(j i) = q'_(i j) q'_(j i)$。在线性有序的指标集上，每个扭曲等价类有唯一的上三角规范代表，即对 $i < j$ 取 $q_(i j) = 1$。当标量取自交换群时，$q$ 与 $q'$ 扭曲等价当且仅当存在反对称扭曲 $tau$（$tau_(i i) = 1$，$tau_(i j) tau_(j i) = 1$）使 $q'_(i j) = tau_(i j) q_(i j)$，且这样的 $tau$ 唯一。广义 Dynkin 图以 $I$ 为顶点，$i != j$ 相邻当且仅当 $q_(i j) q_(j i) != 1$。

记 $T = K chevron.l x_i | i in I chevron.r$ 为自由结合代数。

#lemma[辫状斜导子][对每个 $k in I$，存在唯一的 $K$-线性映射 $partial_k : T -> T$ 满足 $partial_k (x_a) = delta_(k a)$ 与辫状 Leibniz 法则
$ partial_k (u v) = partial_k (u) v + sigma_k (u) partial_k (v), quad sigma_k (x_a) = q_(k a) x_a. $
在字上它是删去一个 $x_k$ 并乘以前缀辫状积的求和，特别地 $partial_i (x_i^n) = [n]_(q_(i i)) x_i^(n-1)$。对字 $w = k_1 ... k_m$ 令 $partial_w = partial_(k_1) ... partial_(k_m)$，则 $partial_(v w) = partial_v partial_w$，且 $partial_w$ 把 $n$ 次齐次部分映入 $n - m$ 次齐次部分，在 $n < m$ 时为零。]

#proof[在生成元上取定 $partial_k (x_a) = delta_(k a)$，再由 Leibniz 法则递推即可；唯一性来自 $T$ 由生成元生成。字上的公式与 $q$-整数公式由归纳法得出。]

#definition[Nichols 代数][设 $epsilon : T -> K$ 为余单位。Woronowicz–Kharchenko 根定义为
$ cal(I)(q) = lr(\{ u in T | epsilon (partial_w u) = 0 "对所有字" w \}). $
它是 $T$ 的齐次双边理想，且与次数不超过 $1$ 的部分不相交。商代数 $cal(B)(q) = T / cal(I)(q)$ 称为 $q$ 的 Nichols 代数。]

$cal(B)(q)$ 继承 $bb(N)$-分次，其中 $cal(B)^0(q) tilde.eq K$，$cal(B)^1(q) tilde.eq T^1$，次数 $1$ 的生成元线性无关。根是极大的：任何含于 $ker epsilon$ 且在所有 $partial_k$ 下不变的子模都含于 $cal(I)(q)$。任何零化 $cal(I)(q)$ 的代数同态 $T -> A$ 唯一地下降为 $cal(B)(q) -> A$，而 $epsilon$ 下降为 $cal(B)(q)$ 的余单位。此外，$x_i^n in cal(I)(q)$ 当且仅当 $q$-阶乘 $[n]_(q_(i i))!$ 在 $K$ 中为零，所有 $partial_k$ 的核的交恰为 $cal(B)^0(q)$。

辫状伴随算子 $op("ad")_c (x_i)(u) = x_i u - sigma_i (u) x_i$ 给出根向量 $y_(i j)^((m)) = op("ad")_c (x_i)^m (x_j)$。置
$ gamma_(i j)^((m)) = [m+1]_(q_(i i)) (1 - q_(i i)^m q_(i j) q_(j i)), quad Gamma_(i j)^((m)) = product_(s=0)^m gamma_(i j)^((s)). $

#theorem[量子 Serre 判据][设 $i != j$。则 $y_(i j)^((m+1)) in cal(I)(q)$ 当且仅当 $Gamma_(i j)^((m)) = 0$；等价地，$y_(i j)^((m+1))$ 在 $cal(B)(q)$ 中为零当且仅当 $Gamma_(i j)^((m)) = 0$。]

#proof[对 $k != i$ 有 $partial_k (y_(i j)^((m))) = 0$，而 $partial_i (y_(i j)^((m+1))) = gamma_(i j)^((m)) y_(i j)^((m))$。故除字 $j i^(m+1)$ 外，$epsilon partial_w$ 的值都为零，而该字给出 $Gamma_(i j)^((m))$。]

若某个 $gamma_(i j)^((m))$ 为零，称 $q$ 在 $j$ 处沿 $i$ 可容许，并以 $m_(i j)$ 记使 $gamma_(i j)^((m)) = 0$ 的最小 $m$。辫状 Cartan 整数定义为 $c_(i j)(q) = 2$（$i = j$）与 $c_(i j)(q) = -m_(i j)$（$i != j$）。在整环上，$m_(i j) + 1$ 是使 $y_(i j)^((s))$ 在 $cal(B)(q)$ 中消失的最小 $s$。

#theorem[秩一分类][设 $K$ 为域，$I$ 为单点集，$v = q_(i i)$。以 $N(v) in bb(N) union lr(\{ infinity \})$ 记使 $[n]_v = 0$ 的最小 $n >= 2$。若 $N(v) = infinity$，则 $cal(B)(q) tilde.eq K[X]$ 且无限维；若 $N(v) = n < infinity$，则 $cal(B)(q) tilde.eq K[X] / (X^n)$，以 $1, x, ..., x^(n-1)$ 为基，维数为 $n$。]

#proof[单生成元自由代数同构于多项式代数，在整环上 $[m]_v! = 0$ 当且仅当 $n <= m$，故根恰为主理想 $(X^n)$ 或为零。]

特别地，$v = -1$ 给出 $K[X]/(X^2)$，特征 $p$ 下 $v = 1$ 给出 $K[X]/(X^p)$，而 $v$ 为 $m$ 次本原单位根时 $N(v) = m$。秩一时 $cal(B)(q)$ 有限维当且仅当 $N(v) < infinity$，且维数等于 $N(v)$。

为描述反射，需要 Cartan 概形。整数方阵 $A$ 称为广义 Cartan 矩阵，若 $A_(i i) = 2$，$i != j$ 时 $A_(i j) <= 0$，且 $A_(i j) = 0 <=> A_(j i) = 0$。Cartan 概形由室型、每个室上的广义 Cartan 矩阵以及对合的对象反射 $r_i$ 组成，并要求简单反射与室矩阵相容。其 Weyl 群胚由简单反射 $s_i^a : a -> r_i (a)$ 生成，后者是 $bb(Z)^I$ 的线性自同构；所有室共用一个矩阵的常值概形，其顶点群就是经典的 Weyl 群。广义 Weyl 根族是各室的子集族 $Delta^a subset bb(Z)^I$，不含零、对取负封闭、每个根非负或非正，并且沿简单反射相容。Heckenberger 反射由
$ cal(R)_i^((c))(q)_(j k) = q_(j k) q_(i i)^(c_j c_k) q_(i k)^(-c_j) q_(j i)^(-c_k) $
给出；它是对合的，并保持扭曲等价。

#theorem[反射定理][设 $K$ 为域，$q$ 取值于 $K^times$，$i in I$，并设 $q$ 在每个 $j$ 处沿 $i$ 可容许。令 $A_i$ 为右斜导子 $partial_i^R$ 的核，则 $A_i$ 上的截断斜多项式 Ore 扩张带有一个到反射后 Nichols 代数 $cal(B)(cal(R)_i(q))$ 的满代数同态。特别地，若 $cal(B)(q)$ 有限维，则沿任意反射字迭代所得的 Nichols 代数仍有限维。]

#proof[反射后辫状矩阵的斜导子在 Ore 扩张上实现为分次交换子与辫状差算子，于是自由代数到 Ore 扩张的生成元同态零化反射后的根，从而下降为所求满射；有限维性沿满射与截断扩张传递。]

若 $q_(i j) q_(j i) = q_(i i)^(A_(i j))$ 对所有 $i, j$ 成立，称 $q$ 为标准 Drinfeld–Jimbo 型；此时沿 $A$ 的第 $i$ 行反射所得矩阵与 $q$ 扭曲等价，沿任意反射字亦然。秩二时，辫状交换关系 $x_i x_j = q_(i j) x_j x_i$ 在 $cal(B)(q)$ 中成立当且仅当 $i, j$ 在广义 Dynkin 图中不相邻。Heckenberger 的 $12$ 次单位根秩二例给出五个两两扭曲不等价的室，其辫状 Cartan 矩阵正是相应的五室非 Cartan 概形的室矩阵；该概形的正根族在每个室恰有五个正根，例如 $Delta^0_+ = lr(\{ (1,0), (0,1), (1,1), (2,1), (3,1) \})$。

最后，一般辫状向量空间的 Nichols 代数在取定对角基时与 $cal(B)(q)$ 自然同构，有限维性也随之等价。特征零时，若非零向量 $v$ 满足 $c(v times.o v) = v times.o v$，则其 Nichols 代数无限维；秩二仿射型 $A_1^((1))$，即 $q_(00) = q_(11)$、$q_(00)^2 != 1$ 且 $q_(00)^2 q_(01) q_(10) = 1$ 时，同样无限维。
