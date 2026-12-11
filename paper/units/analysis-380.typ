== 多复变数的 Dolbeault 方程与 Levi 问题

设 $n >= 1$，$Omega subset bb(C)^n$ 为开集，$mu$ 为 $bb(C)^n$ 上的加性 Haar 测度。记 $z = (z_0, dots, z_(n-1))$，$overline(partial)_j = frac(partial, partial overline(z)_j)$。全纯函数即满足 $overline(partial)_j u = 0$（对一切 $j$）的 $C^1$ 函数。

#definition[Dolbeault 形式][
$(0, q)$-形式是按严格递增多重指标 $I = (i_1 < dots < i_q)$ 编号的系数族 $f_I colon D -> bb(C)$，$q = 0$ 时它就是一个函数。其外微分由
$ (overline(partial) f)_I = sum_(r=1)^q (-1)^(r-1) overline(partial)_(i_r) f_(I without i_r) $
给出。满足 $overline(partial) f = 0$ 的形式称为 $overline(partial)$-闭的，方程 $overline(partial) u = f$ 的解称为 $f$ 的原函数。
]

#definition[Levi 形式与复合曲率][
对实值 $C^2$ 函数 $phi$ 与点 $z$，复 Hessian 矩阵 $L_phi (z) = (frac(partial^2 phi, partial z_i partial overline(z)_j))$ 称为 $phi$ 的 Levi 矩阵；$phi$ 多重次调和当且仅当 $L_phi (z)$ 在每点半正定。由 $L_phi (z)$ 在多重指标上诱导的 $q$ 阶加性复合矩阵记作 $A_(phi, q)(z)$，并记 $Q_(phi, q)(f, z) = lr(chevron.l A_(phi, q)(z)^(-1) f(z), f(z) chevron.r)$。
]

权 $phi$ 称为 $q$-复合正定的，若 $A_(phi, q)(z)$ 正定；此时二次型 $Q_(phi, q)(f, z)$ 非负，且给 $phi$ 加上任意有限个 $C^2$ 多重次调和函数只会使它减小，这一比较不等式是先验估计的核心。

这些对象具有标准的代数性质：系数 $C^2$ 时恒有 $overline(partial)^2 = 0$；Levi 矩阵是 Hermite 的，其半正定性传递给每个复合矩阵 $A_(phi, q)$；对紧支集的 $C^2$ 函数 $F$ 与平坦权 $phi = 0$，有 $integral norm(partial_k F)^2 dif mu = integral norm(overline(partial)_k F)^2 dif mu$。

#lemma[截断的 Friedrichs–Hörmander 估计][
设 $D$ 为开集，$phi$ 为 $D$ 上的 $C^2$ 权，$g$ 为加权 $L^2(D)$ 中的 $(0, q+1)$-形式并在分布意义下满足 $overline(partial) g = beta$，其带权形式伴随方程也成立。若 $chi$ 是支集紧于 $D$ 的光滑截断函数，则对 $chi g$ 作收缩磨光后所得的加权 $L^2$ 估计中，曲率项恰为复合曲率积分 $integral_D Q_(phi, q+1)(g, z) e^(-phi) dif mu$，而换位子只贡献含 $nabla chi$ 的可积项。
]

#theorem[Hörmander 加权 $L^2$ 存在定理][
设 $Omega subset bb(C)^n$ 为伪凸开集，$phi$ 为 $Omega$ 上的 $C^2$ 多重次调和权，$f$ 为 $L^2(Omega, e^(-phi) dif mu)$ 中分布意义下 $overline(partial)$-闭的 $(0, 1)$-形式。则存在 $u in L^2(Omega, e^(-phi) dif mu)$，在分布意义下满足 $overline(partial) u = f$，且可要求 $u$ 与该空间中全体全纯函数正交；这样的解在几乎处处意义下唯一。若 $f$ 光滑，则 $u$ 也光滑。若 $Omega$ 含于半径为 $R$ 的球内，则范数估计的常数可取 $e R^2$。
]

#proof[
把 $phi$ 换成 $phi + rho$，其中 $rho$ 是由凸斜坡函数构造的非负权，它在穷竭函数的某个子水平集上恒为零。对 $f$ 乘以支集紧于 $Omega$ 的截断函数并作磨光，利用上一引理以及 $overline(partial)$-闭形式所成闭子空间上的正交投影与 Riesz 表示定理得到先验界，再令截断半径趋于无穷并取弱极限。光滑性由 $overline(partial)$ 的内部 $C^infinity$ 椭圆性得到。
]

#corollary[Levi 问题][
设 $Omega subset bb(C)^n$ 为开集。以下条件互相等价：$Omega$ 伪凸；$Omega$ 具有光滑严格多重次调和穷竭；$Omega$ 多重次调和凸；$Omega$ 全纯凸；$Omega$ 是全纯域。特别地，伪凸域上每个光滑 $overline(partial)$-闭的 $(0, 1)$-形式都有光滑原函数，第一 Cousin 问题（加性全纯 $1$-上链的分裂）在伪凸域上可解。
]

#proof[
伪凸性经径向磨光与凸斜坡构造给出光滑严格多重次调和穷竭，Hörmander 定理则给出 $overline(partial)$ 的可解性，二者合起来推出全纯凸性与全纯域；反向由 Cartan–Thullen 论证与边界 Levi 形式的正性得到。多圆盘与整个空间上的高次 $(0, q+1)$-形式亦整体可解。
]

在具有紧支集的情形，$overline(partial)$ 方程的可解性还带有一个整体障碍：若 $u$ 为紧支集 $C^1$ 映射而 $h$ 在其支集的邻域上全纯，则 $integral h overline(partial)_j u dif mu = 0$。在维数至少为二时，Ehrenpreis 的紧支集定理断言 $overline(partial)$-闭的紧支集 $(0,1)$-形式总有紧支集原函数，且切片 Cauchy 原函数与坐标的选取无关；而在一维时该结论失效。

#example[Hartogs 球壳与尖锐性][
设 $0 < r < R$，$z = (z_0, z_1)$，并令 $Omega = lr(\{ z in bb(C)^2 | r^2 < norm(z)^2 < R^2 \})$。此开集非空且连通，但每个在其上全纯的函数都唯一延拓到球 $norm(z) < R$，故它不是伪凸域。其上的 Bochner–Martinelli 形式
$ omega_0 = frac(overline(z)_1, norm(z)^4), quad omega_1 = - frac(overline(z)_0, norm(z)^4) $
光滑且 $overline(partial)$-闭，并对任意连续权具有有限的加权 $L^2$ 范数，却不存在分布意义下的原函数。另一方向，一维时紧支集 $C^1$ 解的存在要求全纯矩全部消失；对 Bargmann–Fock 权 $phi_kappa (z) = kappa norm(z)^2$，加权 $L^2$ 估计中的常数 $kappa^(-1)$ 是尖锐的，并由 $z mapsto overline(z)_(j_0)$ 达到。
]
