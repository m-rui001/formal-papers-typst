== 有限域的线性化、差分与正规基

设 $F=bb(F)_q$，并设 $E/F$ 是次数为 $h$ 的有限扩张。

#definition[线性化多项式][若 $P(X)=sum_(i>=0)a_i X^(q^i)$，则称它为 $q$-线性化多项式。Ore 提升定义为 $cal(L)_q(sum_i a_i X^i)=sum_i a_i X^(q^i)$。在交换 $F$-代数 $A$ 上，$P$ 的代入映射是 $F$-线性的，其零点集是 $F$-子空间。对扩张 $K/F$ 的有限维子空间 $W$，节点多项式定义为 $P_W(X)=product_(w in W)(X-w)$。]

#theorem[线性化演算][设 $q>1$。映射 $cal(L)_q$ 是单射，且其像恰为全体 $q$-线性化多项式；对 $f,g in F[X]$，有 $cal(L)_q(f)(cal(L)_q(g)(x))=cal(L)_q(f g)(x)$，并且 $cal(L)_q(f) divides cal(L)_q(g) <=> f divides g$。当 $h=[E:F]$ 时，把系数组 $c$ 映为自同态 $x arrow.r sum_(i=0)^(h-1)c_i x^(q^i)$ 的映射 $E^h -> op("End")_F(E)$ 是 $E$-线性同构。下标模 $h$ 计算，扭曲卷积的第 $t$ 项为 $sum_r c_r d_(t-r)^(q^r)$；Dickson 矩阵 $D(c)=lr((c_(j-i)^(q^i))_(i,j))$ 将该卷积送到矩阵乘法。节点多项式 $P_W$ 是 $q$-线性化的。]

若 $sigma in op("Aut")_F(E)$ 的阶为 $h$，且 $a_k!=0$，则 $x arrow.r sum_(i=0)^k a_i sigma^i(x)$ 的核满足 $op("dim")_F op("ker") f<=k$。若 $a_k=-1$ 且等号成立，则 $op("N")_(E/F)(a_0)=(-1)^(h(k+1))$。相应的 Frobenius 幂情形在 $op("gcd")(s,h)=1$ 时成立，而右复合 Frobenius 幂只会循环移位线性化系数。

#definition[差分与回旋指标][设 $G$ 为有限加法群，$f:G->G$。方向导数为 $D_a f(x)=f(x+a)-f(x)$，差分解数与差分均匀度分别为 $delta_f(a,b)=abs(lr(\{x in G | D_a f(x)=b\}))$ 及 $delta(f)=op("sup")_(a!=0,b)delta_f(a,b)$。回旋表的项为 $beta_f(a,b)=abs(lr(\{(x,y) in G times G | f(y)-f(x)=b and f(y+a)-f(x+a)=b\}))$，回旋均匀度为 $beta(f)=op("sup")_(a!=0,b!=0)beta_f(a,b)$。环上另有 $D_c f(x,a)=f(x+a)-c f(x)$；其可容许解数的上确界称为 $c$-差分均匀度，等于 $1$ 时称 $f$ 完全 $c$-非线性。差分均匀度等于 $2$ 的函数称为 APN 函数。]

#theorem[Carlitz 置换定理][设 $p>=3$ 为素数。若映射 $f:bb(F)_p->bb(F)_p$ 对所有 $x,y$ 满足 $(f(x)-f(y))^((p-1)/2)=(x-y)^((p-1)/2)$，则 $f$ 是双射，且存在 $a!=0$、$b in bb(F)_p$ 使 $f(x)=a x+b$。]

若仿射同构把 $f$ 的图像送到 $g$ 的图像，则称二者 CCZ 等价；这种等价保持差分均匀度与 APN 性。在有限初等阿贝尔 $2$-群上，APN 函数的 BCT 与 DDT 在非零差处相等，故其回旋均匀度至多为 $2$；回旋均匀度为 $2$ 的双射必为 APN。特征 $2$ 中，弯曲函数恰由 $f(0)=0$、非零方向导数的像两两不同且每个像的补集均为超平面来刻画。因此，当 $n=[F:bb(F)_2]$ 为奇数且 $op("gcd")(t,n)=1$ 时，Gold 函数 $x arrow.r x^(2^t+1)$ 是二次弯曲函数，从而是 APN 函数。

特征 $2$ 的二次方程 $x^2+a x+b=0$ 在 $a!=0$ 时可解，当且仅当绝对迹满足 $op("Tr")(a^(-2)b)=0$；当 $b!=0$ 时，简化三次方程 $x^3+a x+b=0$ 有唯一根，当且仅当 $op("Tr")(a^3/b^2+1)!=0$。奇素域上，若 $f+j X$ 对所有 $0<=j<=p-2$ 均为置换多项式，则 $f(x)=x+f(0)$。

记 $cal(I)_d$ 为次数 $d$ 的首一不可约多项式集合，并令 $N_q(d)=abs(cal(I)_d)$。对 $n>0$，有 $X^(q^n)-X=product_(d divides n)product_(f in cal(I)_d)f$，从而 $n N_q(n)=sum_(d divides n)mu(n/d)q^d$。去掉 $n$ 中的特征素数幂后，$X^n-1$ 的不可约因子由 $q$-分圆陪集索引，其次数为 $q$ 模相应阶的乘法阶。有限交换群上的 Frobenius 轨道与对偶特征轨道可按次数配对，特征正交性则给出离散 Fourier 反演与轨道对角化。

称 $alpha in E$ 完全正规，若它对每个中间域 $M$ 都是正规的。

#theorem[完全正规基定理][有限域的每个有限扩张 $E/F$ 都存在完全正规元 $alpha$；等价地，对每个中间域 $M$，轨道 $lr(\{sigma(alpha) | sigma in op("Gal")(E/M)\})$ 都是 $E$ 的 $M$-基。]

对 $k,ell>0$，定义对角幂和 $sigma_ell(X_1,dots,X_k)=sum_(i=1)^k X_i^ell$。称 $d$ 为 $(p,r)$-可容许的，若 $r>0$ 是满足 $d divides p^r+1$ 的最小正整数。每个变量的一元切片均为置换当且仅当 $op("gcd")(ell,q-1)=1$；当 $k=2$ 时，这也是 $sigma_ell$ 成为置换多项式的充要条件。若 $k>2$ 且 $d=op("gcd")(ell,q-1)>1$ 为 $(p,r)$-可容许的，则 $sigma_ell$ 不是置换多项式。一般情形猜想该判据对所有 $k$ 均成立。纤维计数由 Jacobi 和展开给出，可容许情形的纯 Gauss 和具有显式值；乘法与加法自由元素分别由 Vinogradov 与 Cohen–Huczynska 特征指标恒等式刻画。

#proof[线性化提升的单射性来自指数 $q^i$ 的互异性，系数同构则由次数小于 $|E|$ 的非零多项式根数严格少于 $|E|$ 得到。复合恒等式由 Frobenius 的加法性逐项推出，Dickson 矩阵乘法是其在系数上的展开，节点多项式情形则利用根集对 $F$-加法的封闭性。Carlitz 定理在 $p=3$ 时可直接验证；当 $p>=5$ 时，以 Lagrange 矩多项式比较两边的幂差并利用根数界。完全正规基定理把扩张次数分解为互素部分：特征 $p$ 的素数幂部分使用 Frobenius 算子恒等式，非特征部分使用分圆特征子空间分解，最后由互素次数乘积引理合并。对角幂和的结论由乘法特征与 Jacobi 和展开得到，可容许情形再使用纯 Gauss 和的显式求值。]
