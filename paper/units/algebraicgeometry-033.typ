== 扇与格点多面体的环面几何

设 $N$ 为自由阿贝尔群，$i : N -> V$ 是它在实向量空间 $V$ 中的实现，使 $i(N)$ 为满秩格，并记 $M = "Hom"(N, bb(Z))$。尖凸锥 $sigma subset V$ 的对偶半群是
$ S_sigma = lr(\{ m in M | forall x in sigma, chevron.l m, x chevron.r >= 0 \}) $，
相应的仿射环面图为 $U_sigma = "Spec" bb(C)[S_sigma]$。

#definition[轨道理想][设 $tau$ 是 $sigma$ 的面。在 $tau$ 上恒为零的特征组成饱和子幺半群 $S_sigma inter tau^perp subset S_sigma$。令 $I_(sigma, tau)$ 为由指数不属于 $S_sigma inter tau^perp$ 的全部单项式生成的理想，则限制系数给出
$ bb(C)[S_sigma] slash I_(sigma, tau) tilde.eq bb(C)[S_sigma inter tau^perp] $。]

于是 $"Spec" bb(C)[S_sigma inter tau^perp] arrow.r.hook U_sigma$ 是闭浸入，它刻画 $tau$ 对应的轨道闭包；在无零因子的非平凡交换环上，$I_(sigma, tau)$ 是素理想。锥越大，正交半群越小，所以 $tau mapsto S_sigma inter tau^perp$ 反转包含关系。当 $sigma$ 为格有理锥时，它给出 $sigma$ 的面格与 $S_sigma$ 的饱和子幺半群格之间的反序同构，其逆由饱和子幺半群的公共零点集给出，证明依赖 Gordan 引理与面的局部化。若 $N_sigma$ 是 $sigma$ 在 $N$ 中生成的饱和子格，则它的秩等于 $sigma$ 的实线性张成的维数，而商格 $N slash N_sigma$ 的秩就是相应闭轨道环面的维数。

现设 $Sigma$ 是 $N$ 中的有限扇。每条射线 $rho in Sigma(1)$ 有唯一的本原格生成元 $u_rho$，并对应环面不变素除子 $D_rho$；特征 $m in M$ 给出主除子 $sum_rho chevron.l m, u_rho chevron.r D_rho$。

#theorem[环面除子类群][记 $"Cl"(Sigma)$ 为不变 Weil 除子模去主除子所得的群。若 $Sigma$ 的射线生成 $V$，则
$ "dim"_(bb(Q)) (bb(Q) times.o_"Z" "Cl"(Sigma)) + "rk" N = abs(Sigma(1)) $。
若这些射线生成整个 $N$，则 $"Cl"(Sigma)$ 是自由阿贝尔群，其秩为 $abs(Sigma(1)) - "rk" N$。]

例如 $bb(P)^1$ 的类群由次数同构于 $bb(Z)$；由 $lr((2, -1), (0, 1))$ 生成的奇异扇的类群则是 $bb(Z) slash 2 bb(Z)$。

Cox 齐次坐标环 $bb(C)[x_rho : rho in Sigma(1)]$ 按 $"Cl"(Sigma)$ 分次。锥 $sigma$ 的余集单项式 $hat(x)_sigma = product_(rho in.not sigma(1)) x_rho$ 生成无关理想 $B(Sigma)$；把 $x_rho$ 送到 $chi^(u_rho)$ 的环同态使 $B(Sigma)$ 的元素成为可逆元，其零次子代数同构于 $bb(C)[S_sigma]$。不变 Cartier 除子由整支撑函数刻画，即在每个锥上与某个整特征的实扩张重合的函数。支撑函数模去整体线性特征得到 Picard 群 $"Pic"(Sigma)$，它典范地映入 $"Cl"(Sigma)$；扇正则时此映射是同构，扇单纯时每个除子类有正整数倍落在其像中。$bb(P)^1$ 上的整支撑函数上凸当且仅当其次数非负，严格上凸当且仅当次数为正。

#theorem[环面概形的性质][扇 $Sigma$ 的环面概形 $X_Sigma$ 是正规概形，其结构态射 $X_Sigma -> "Spec" bb(C)$ 分离；当 $Sigma$ 正则时该态射光滑，当 $Sigma$ 完备时它是固有的。]

#proof[对偶半群是饱和的，故其半群代数是正规整环；两个仿射图的交由 $S_(sigma inter tau) = S_sigma + S_tau$ 描述，重叠处的乘法映射因此是满射。固有性由赋值判别法得到：特征在某个锥上非负便给出唯一的延拓。]

#theorem[星形细分的差异公式][设 $Sigma$ 正则，$sigma in Sigma$ 非零，记 $Sigma'$ 为沿 $sigma$ 的星形细分，新增射线 $rho_sigma$ 由 $sigma$ 的本原重心向量 $u_sigma = sum_(rho in sigma(1)) u_rho$ 生成。若 $K_Sigma = - sum_rho D_rho$ 是典范除子，则
$ K_(Sigma') - pi_sigma^* (K_Sigma) = (abs(sigma(1)) - 1) D_(rho_sigma) $。
特别地，该细分不改变典范除子当且仅当 $sigma$ 本身是一条射线。]

把平面 $bb(A)^2$ 沿正象限锥细分即得原点处的吹起，其差异为 $D_(rho_sigma)$。

#theorem[Cox 几何商][设 $Sigma$ 的射线生成 $V$。群 $"Hom"("Cl"(Sigma), bb(C)^times)$ 对角作用于 $bb(C)^(Sigma(1)) without V(B(Sigma))$，其轨道空间到 $X_Sigma$ 的复点集的映射是满的，并且是双射当且仅当 $Sigma$ 为单纯扇。]

#proof[在每个基本图上，零次局部化的商给出相应的仿射图；非单纯锥带有非平凡的稳定子，使轨道空间中出现多余的点。]

设 $P subset bb(R)^2$ 是内部非空的格点多边形，$L = P inter bb(Z)^2$，$Sigma_P$ 为其内法向扇。对 $c in bb(C)^L$ 令 $f_c = sum_(m in L) c(m) chi^m in bb(C)[bb(Z)^2]$，它在 $X_(Sigma_P)$ 中定义一条闭子概形。

#theorem[平面格点多边形的 Baker–Khovanskii–Bertini 定理][存在一个非零齐次多项式 $Delta$，使得当 $Delta(c) != 0$ 时，$f_c$ 不可约，其零点集的闭包是 $X_(Sigma_P)$ 中的光滑射影曲线，并且这条曲线的亏格等于 $P$ 的内部格点数。]

#proof[不可约性来自支撑和的包含关系与严格的和集基数界；光滑性由各边初始多项式的非退化性得到；亏格则通过典范微分的零点与极点计数算出。]

多边形内部为空时该结论不再成立。
