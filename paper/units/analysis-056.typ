== 实代数曲线的 Schwarz 函数与解析 Besov 空间

把实平面与 $bb(C)$ 等同。设 $P(x,y) in bb(R)[x,y]$，其零点集 $Z_P$ 是一条平面实代数曲线。作 Wirtinger 替换

$ x = (z+w)/2 ，quad y = (z-w)/(2i) $，

得到复化 $Q(z,w) in bb(C)[z,w]$。它沿反对角线 $(z, overline(z))$ 的取值恰为 $P$ 在相应实点处的值，因而 $Q$ 在“共轭系数并交换 $z,w$”这一对合下不变；复化映射是单射，并把非零多项式映为非零多项式。把 $Q$ 看成关于 $w$ 的多项式，其系数是 $z$ 的多项式。

#definition[正则点][若 $z_0 in Z_P$，且偏导数 $P_x$、$P_y$ 中至少有一个在 $z_0$ 处不为零，则称 $z_0$ 为 $P$ 的正则点。]

由 Wirtinger 导数恒等式

$ frac(partial Q, partial w)(z, overline(z)) = (1/2)(P_x + i P_y) $

可知，$z_0 in Z_P$ 为正则点当且仅当 $Q$ 关于 $w$ 的偏导数在 $(z_0, overline(z_0))$ 处非零。不可约曲线的奇点只有有限多个。

#theorem[局部 Schwarz 函数与 Davis–Pollak 反射律][设 $z_0$ 是 $P(x,y)=0$ 的正则点。则存在 $z_0$ 的圆盘邻域 $U$ 与 $U$ 上的全纯函数 $S$，使得 $S(z_0)=overline(z_0)$，在 $U$ 上 $Q(z,S(z))=0$，并在 $Z_P inter U$ 上 $S(z)=overline(z)$；这样的 $S$ 唯一。又设 $f$ 是 $bb(C)$ 上的非常值亚纯函数，若它把某条实代数曲线上的一个非退化连续统（紧、连通且至少含两点）映入另一条实代数曲线，则 $f$ 与 $overline(f)$ 满足由这两条曲线的复化所给出的代数关系。]

#proof[在正则点处对 $Q(z,w)=0$ 应用关于 $w$ 的全纯隐函数定理，并以 $overline(z)$ 作为已知解；唯一性由恒等定理得到，因为非退化连续统的每一点都是聚点。反射律沿连通分支由延拓原理传播。]

直线与圆周给出最简单的例子：实轴的 Schwarz 函数是 $z$，单位圆的 Schwarz 函数是 $1/z$（$z != 0$），而过 $z_1 != z_2$ 的直线的 Schwarz 函数是整函数

$ overline(z_1) + frac(overline(z_2 - z_1), z_2 - z_1) (z - z_1) $，

相应的反射都是对合。整体延拓则需绕过分支点：称连续、单射且模趋于无穷的映射 $gamma : [0,infinity) -> bb(C)$ 为一条割线，其像是闭集；对任意有限集 $F$ 与基点 $z_0 in.not F$，可取一条割线使其像包含 $F$、避开 $z_0$，且补集开、连通并单连通。

#theorem[整体代数延拓与无穷远处的 Puiseux 一致化][设 $Q in bb(C)[z,w]$ 不可约且关于 $w$ 的次数为正。在割线补集上取定 $Q(z,w)=0$ 的一个解析分支，则它在该补集上单值延拓，并在无穷远处由 $z^(-1/d)$ 的幂级数（$d$ 为关于 $w$ 的次数）一致表示。若 $Q$ 是某个实不可约多项式的复化，且该多项式的实零点集无限，则 $Q$ 不可约；一般地，不可约 $Q$ 的光滑仿射曲线是连通的。]

#proof[在光滑基点集上利用覆叠的提升性质作单值延拓；不可约时该基点集开、连通且其补集有限。在无穷远处把 $w$ 视为 $z$ 的代数函数，结论由 Puiseux 定理给出。]

下面转向单位圆盘 $bb(D)$ 上的函数空间。

#definition[零光滑度解析 Besov 空间][设 $1 <= p,q <= infinity$，$f$ 在 $bb(D)$ 上全纯。记 $M_p(r)$ 为 $f'$ 在半径 $r$ 的圆周上关于归一化测度的 $L^p$ 范数。若 $q = infinity$，令

$ norm(f)_(p,q) = sup_(0<r<1) (1-r) M_p(r) $；

若 $q < infinity$，则令 $norm(f)_(p,q)$ 为 $r$ 的函数 $(1-r) M_p(r)$ 关于测度 $dif r / (1-r)$ 在 $(0,1)$ 上的 $L^q$ 范数。半范数有限的 $f$ 构成空间 $cal(B)^0_(p,q)(bb(D))$，并约定在圆盘外取零。]

#theorem[内点估计与完备性][对任意 $1 <= p,q <= infinity$ 及 $z in bb(D)$，

$ (1-abs(z))^2 abs(f'(z)) <= 12 norm(f)_(p,q) ，quad abs(f(z)-f(0)) <= frac(12 abs(z), 1-abs(z)) norm(f)_(p,q) $；

当 $p=infinity$ 时可改进为 $(1-abs(z)) abs(f'(z)) <= 3 norm(f)_(p,q)$ 与 $abs(f(z)-f(0)) <= 3 log frac(1, 1-abs(z)) norm(f)_(p,q)$。点值、导数值与各阶 Taylor 系数都是连续线性泛函，径向伸缩是压缩算子，半范数关于局部一致收敛具有 Fatou 性质，而该空间是完备的。]

#proof[在过 $z$ 的圆周上对 $f'$ 用 Cauchy 公式，再以 Hölder 不等式与 $M_p(r)$ 关于 $r$ 的单调性估计；指数单调性给出相应嵌入，Fatou 性质与完备性由半范数的下半连续性得到。]

#theorem[Besov–Bloch 等价与 Cauchy–Bergman 对偶][空间 $cal(B)^0_(infinity,infinity)(bb(D))$ 与圆盘 Bloch 空间相互连续线性嵌入。对共轭指数对 $(p,p')$、$(q,q')$ 及在某个更大圆盘上全纯的 $f$、$g$，归一化 Cauchy 配对满足

$ abs(lr(chevron.l f, g chevron.r)) <= abs(f(0)) abs(g(0)) + C norm(f)_(p,q) norm(g)_(p',q') $，

其中 $C$ 只依赖指数；此外有嵌入 $cal(B)^0_(p_2,q) subset.eq cal(B)^0_(p_1,q)$（$p_1 <= p_2$）与 $cal(B)^0_(p,q_1) subset.eq cal(B)^0_(p,q_2)$（$q_1 <= q_2$）。]

#proof[Green 公式把圆周配对化为导数与后向移位 $S^*$ 的 Bergman 配对加上常数项，再用 Hölder 不等式以及 Forelli–Rudin 圆周估计：当 $p>1$ 时 $integral_0^(2 pi) abs(1 - r e^(i theta))^(-p) dif theta <= C (1-r)^(1-p)$。]

零点与插值方面，按重数消失的函数可被有限 Blaschke 乘积整除，在 $H^1$ 中对 Blaschke 序列同样成立；由此得到零点容量（满足 $f(0)=1$ 且在给定零点集上消失的 Besov 函数的 $abs(f(0)) + norm(f)_(p,q)$ 的下确界）的 Blaschke 上界，且有限前缀的容量单调收敛到序列容量。Parseval 恒等式给出定量嵌入 $norm(f)_(2,2) <= norm(f)_(H^2)$。对任意 $epsilon > 0$，存在无限 Blaschke 序列，其归一化 Blaschke 乘积的 Bloch 半范数小于 $epsilon$。

最后，四进 Kahane 权生成 $bb(D)$ 上的 Herglotz–Riesz 函数 $H_delta$，其满足 $op("Re") H_delta > 0$，并沿正实轴在 $r_n = 1-4^(-n)$ 处爆破。对 $0 < t <= 1/32$ 有尖锐估计

$ (1-abs(z)^2) abs(H'_(t^4)(z)) <= 2^21 t^2 op("Re") H_(t^4)(z) $，

且对 $0<delta<1$，

$ integral_0^1 sqrt(op("Re") H_delta((1-4^(-(m+1))) e^(2 pi i phi))) dif phi -> 0 quad (m -> infinity) $。
