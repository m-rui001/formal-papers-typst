== Blaschke–Petkantschin 积分几何

#definition[球面常数与贝塔核][
对 $m >= 1$，令
$ omega_m = frac(2 pi^(m/2), Gamma(m/2)), quad kappa_m = frac(omega_m, m). $
其中 $omega_m$ 是 $bb(R)^m$ 中单位球面的面积，$kappa_m$ 是单位球的体积；它们满足 $omega_(m+2) = frac(2 pi, m) omega_m$。不完全贝塔积分定义为
$ B(x; a, b) = integral_0^x t^(a-1) (1-t)^(b-1) dif t, quad a,b > 0. $
二次代换 $t=z^2$ 把它化为一类径向积分，而半整数参数满足
$ B(frac(m,2), frac(k,2)) = frac(2 omega_(m+k), omega_m omega_k). $
]

#definition[Grassmann 流形与不变测度][
设 $2 <= n$。以 $G(n,q)$ 记 $bb(R)^n$ 中 $q$ 维线性子空间的 Grassmann 流形，其上有唯一的 $op("O")(n)$-不变概率测度 $nu_q$；正交群传递作用，Haar 概率沿轨道推前即得 $nu_q$。对线性子空间 $M$，相对 Grassmann 流形 $G(M,p)$ 与 $G^M(n,q)$ 分别由包含于 $M$ 及包含 $M$ 的子空间组成，并带有由等距图表定义的等变概率测度。以 $A(n,q)$ 记 $q$ 维仿射子空间，$op("lin") E in G(n,q)$ 为 $E$ 的方向，$x_E in E inter (op("lin") E)^perp$ 为正交基点。仿射 Grassmann 流形上的标准测度 $mu_q$ 在方向与正交平移上解消为
$ dif mu_q(L + x) = dif nu_q(L) dif x, quad x in L^perp, $
因而对所有欧氏运动不变。
]

作为分解中的雅可比因子，两个子空间 $L,M$ 的子空间行列式 $[L,M]_E$ 取限制正交投影 $M -> L^perp$ 的绝对行列式，并在维数不匹配时补零。它对正交补对偶、交换对称及正交直和消去封闭；正交投影像的体积按 $[M,L]_E$ 缩放。这使 Grassmann 流形上的各向同性矩化为球面常数的乘积。

#theorem[经典元组 Blaschke–Petkantschin 公式][
设 $1 <= m <= n$，$h : (bb(R)^n)^m -> [0, infinity]$ 为 Borel 可测函数，且
$ v_m(x) = sqrt(det(chevron.l x_i, x_j chevron.r)). $
则
$ integral_((bb(R)^n)^m) h dif x = c_(n,m) integral_(G(n,m)) integral_(L^m) h(y) v_m(y)^(n-m) dif y dif nu_m(L), $
其中
$ c_(n,m) = product_(j=0)^(m-1) frac(omega_(n-m+j+1), omega_(j+1)) > 0. $
特别地，当 $m=n$ 时 $c_(n,n)=1$。
]
#proof[
按 $m$ 元组的线性张成子空间分层，把整个积分改写为 Grassmann 积分与纤维积分的迭代。在给定 $L$ 的纤维上，Gram 行列式给出坐标变换的雅可比，其 $(n-m)$ 次幂来自正交补方向。最后对球面常数逐项合并，即得到乘积常数 $c_(n,m)$。
]

#theorem[线性子空间对的张成与相交分解][
设 $F : G(n,p_1) times G(n,p_2) -> [0,infinity]$ Borel 可测。若 $p_1+p_2 <= n$，则几乎每一对子空间不交，且积分可沿其张成空间 $K in G(n,p_1+p_2)$ 分解，纤维权为 $[A,B]_E$ 的显式幂。若 $p_1+p_2 >= n$，则几乎处处横截；令 $gamma = p_1+p_2-n$，交映射几乎处处有定义，并给出到 $G(n,gamma)$ 的测度推前公式，纤维核仍由子空间行列式给出。两种情形下的常数均等于相应球面常数乘积之比，且公式与正交变换相容。
]

#theorem[径向积分与 Crofton 公式][
设 $0 <= q < n$，记 $[h B^n]_q = \{ E in A(n,q) : E inter overline(B)(0,h) != emptyset \}$。则
$ mu_q([h B^n]_q) = kappa_(n-q) h^(n-q). $
更一般地，对可积的径向函数 $g$，
$ integral_(A(n,q)) g(op("dist")(0,E)) dif mu_q(E) = omega_(n-q) integral_0^infinity g(r) r^(n-q-1) dif r. $
相应的高维截面满足 Crofton 恒等式
$ integral_(A(n,k)) cal(H)^k (E inter overline(B)(0,1)) dif mu_k(E) = kappa_n, quad 0 <= k <= n. $
]

相对包含测度与迭代旗分解是上述 Fubini 解消的逐层形式。固定 $L_0 in G(n,r)$，在包含于 $L_0$ 的 $k$ 维仿射子空间上以 $op("dist")(0,E)^(n-r)$ 加权积分，得到极坐标的仿射—线性公式；当 $r=k+1$ 时它化为球面投影公式。

#theorem[仿射相交 Blaschke–Petkantschin 公式][
设 $1 <= n$，$p_1,p_2 <= n$ 且 $n <= p_1+p_2$，并令 $r=p_1+p_2-n$。在 $mu_(p_1) times mu_(p_2)$ 下，几乎每一对仿射子空间方向横截，故 $E_1 inter E_2 in A(n,r)$。对任意非负 Borel 可测 $g$，乘积测度可沿此交空间分解；纤维积分的权由方向子空间行列式 $[op("lin") E_1, op("lin") E_2]_E$ 的显式幂给出，总常数是各维球面常数的乘积之比。该分解在正交变换下不变，并可迭代得到相对包含 Grassmann 流形的旗公式。
]
#proof[
先按方向分离两个仿射基点。横截性只依赖方向，故在几乎处处横截的区域内，可用正交补投影消去一个基点变量。投影的雅可比正是方向子空间行列式的幂；再沿交空间 $A(n,r)$ 分解，并把各步球面常数合并，便得到所需常数。方向分解的横截性保证边界项不影响积分。
]
