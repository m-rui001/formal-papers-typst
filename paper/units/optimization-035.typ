== 一阶优化：条件梯度、光滑下降与分裂算法

一阶优化的共同结构是用线性化或次梯度给出下降证书，并由步长、曲率或光滑性控制收敛。设 $C$ 为实向量空间中的凸集，$f$ 在 $C$ 上可微，$D f(x)$ 表示其导数。

#definition[条件梯度间隙][
在 $x in C$ 处的 Frank–Wolfe 间隙为 $g_(f,C)(x)=op("sup")_(s in C) D f(x)(x-s)$。若存在 $K>=0$，使得对一切 $x,s in C$ 与 $eta in [0,1]$ 有
$ f(x+eta(s-x)) <= f(x)+eta D f(x)(s-x)+frac(K,2) eta^2, $
则称 $K$ 为 $C$ 上的 Jaggi 曲率常数。
]

若 $D f(x)$ 支撑 $f$，则间隙给出次优性证书：$f(x)-f(z)<=g_(f,C)(x)$ 对所有 $z in C$；零间隙恰好等价于变分不等式 $0<=D f(x)(z-x)$。对复合目标 $f+g$，把 $g$ 的共轭并入同一上确界，得到复合 Wolfe 间隙，其零值等价于 $-D f(x) in partial g(x)$，从而在 $f$ 凸时刻画全局最优。

#theorem[条件梯度收敛率][
设 $f$ 在凸集 $C$ 上凸且具有 Jaggi 曲率常数 $K$，取 $eta_k=frac(2,k+2)$。若 $x_(k+1)=(1-eta_k)x_k+eta_k s_k$，其中 $s_k in C$ 是线性极小化问题的 $delta$-近似解，则对所有 $z in C$ 和 $k>=0$，
$ f(x_k)-f(z) <= frac(2 K (1+delta), k+2). $
]

#proof[
关键是把曲率条件沿线段用于 $x_k$ 与 $s_k$，并用近似线性极小化控制 $D f(x_k)(x_k-s_k)$。由凸性，$f(x_k)-f(z)<=D f(x_k)(x_k-z)$；代入 $eta_k=frac(2,k+2)$ 得到间隙递推并解出，即得所示 $O(1/k)$ 界。
]

在实内积空间上，凸性的一阶形式是 $f(y)>=f(x)+chevron.l nabla f(x),y-x chevron.r$；强凸性加强为二次项。若 $f$ 凸且梯度 $M$-Lipschitz，则 Baillon–Haddad 不等式
$ norm(nabla f(y)-nabla f(x))^2 <= M chevron.l nabla f(y)-nabla f(x),y-x chevron.r $
给出余强制性。光滑凸函数的显式梯度下降 $x_(k+1)=x_k-h nabla f(x_k)$ 在 $0<h L<=1$ 时具有 $O(1/k)$ 次线性率；强凸情形另有 $m norm(x-x^*)<=norm(nabla f(x))$。这一图景还延伸到离散 Łojasiewicz 率：若误差序列满足相应下降与次梯度条件，则按指数 $theta in [0,1)$ 分为有限终止、$R$-线性与多项式尾界，其中 $theta=0$、$theta=1/2$、$theta=3/4$ 分别给出三类典型行为。连续时间对应物是 Opial 弱收敛原理：当 $norm(x_t-z)$ 对每个 $z in S$ 收敛且所有弱聚点属于 $S$ 时，弱极限存在且属于 $S$。

闭凸集上的度量投影 $P_C$ 由变分不等式 $chevron.l x-P_C x,y-P_C x chevron.r <=0$ 刻画，并满足勾股下降式。对两个非空闭凸集 $A,B$，Douglas–Rachford 算子由反射 $R_C=2P_C-op("id")$ 定义为 $T_(A,B)(u)=frac(1,2)(R_B R_A u+u)$；Dykstra 交替投影则直接强收敛到交集的最近点投影。

#theorem[Douglas–Rachford 收敛][
设 $A,B$ 为实 Hilbert 空间中的非空闭凸集，$A inter B != emptyset$。则 $T_(A,B)$ 为 firm nonexpansive，任意初值的 Douglas–Rachford 迭代弱收敛到不动点，其 $A$-投影趋于 $A inter B$ 中的点；在有限维空间中收敛为强收敛。
]

#proof[
关键是 $T_(A,B)$ 的 firm nonexpansiveness 与 $P_A$ 的变分不等式。迭代的 Fejér 单调性给出有界性，渐近正则性使相邻差趋于零；再由 Browder 半闭性得到弱聚点是不动点，最后用 Opial 原理得到唯一弱极限。有限维中闭球紧性把弱收敛提升为强收敛。
]

对单调变分不等式，Korpelevich 外梯度用半步 $overline(x)_k=P_K(x_k-gamma F x_k)$ 与全步 $x_(k+1)=P_K(x_k-gamma F overline(x)_k)$；在 $gamma L<=1$ 下迭代 Fejér 单调，遍历平均的 Minty 间隙为 $O(1/N)$。

对适当下半连续凸函数 $G$ 与可微凸函数 $H$，在基点 $y$ 的凸主化为
$ M_y(x)=G(x)-lr(H(y)+chevron.l nabla H(y),x-y chevron.r). $
点 $x$ 称为 $G-H$ 的 DC 临界点，若 $partial G(x) inter partial H(x) != emptyset$；当 $H$ 在 $x$ 可微时等价于 $nabla H(x) in partial G(x)$。

#theorem[DC 聚点临界性][
若 $z_(k+1)$ 全局极小化 $M_(z_k)$，则 $G(z_k)-H(z_k)$ 单调不增。若轨道留在紧集内，则每个聚点都是 $G-H$ 的 DC 临界点。
]

其证明只用凸主化的单调性与 Bregman 余项的渐近消失；紧性保证可取聚点，次微分的闭性给出相交条件。其余定量结果把同一证书用于几何加权卷积递推、延迟线性最大递推、幂律下降、衰减步长、分布式共识梯度、随机期望光滑下降、裁剪梯度与有限差分估计，分别给出几何、次线性或多项式收敛界；曲率积分与双侧曲率界则把局部二次控制统一为切线误差和插值条件。
