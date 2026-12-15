== 慢快系统的奇异摄动与慢流形持久性

设 $E_f,E_s$ 为有限维实赋范空间，$I$ 为含 $0$ 的实区间，$U_f subset E_f$、$U_s subset E_s$ 为开集。在 $U_f times U_s times I$ 上考虑慢快系统
$ epsilon dot x = f(x,y,epsilon), quad dot y = g(x,y,epsilon). $
当 $epsilon != 0$ 时，以慢时间 $t$ 和快时间 $tau = frac(t, epsilon)$ 写出的向量场分别为 $lr((epsilon^(-1) f, g))$ 与 $lr((f, epsilon g))$，二者给出相同的轨道，仅时间参数不同。

#definition[图与不变性][
对映射 $h:V_s -> U_f$（$V_s subset U_s$），称
$ Gamma_(V_s)(h) = lr(\{ (h(y),y) | y in V_s \}) $
为 $h$ 的部分图。在快时间下，$Gamma_(V_s)(h)$ 是慢快场的局部不变图当且仅当
$ epsilon upright("d")_y h(y,epsilon)[g(h(y,epsilon),y,epsilon)] = f(h(y,epsilon),y,epsilon). $
在慢时间下，该判据对 $epsilon != 0$ 成立；两边之差称为不变性残量。
]

#definition[临界流形与正规双曲性][
若 $h_0:U_s -> E_f$ 满足 $h_0(U_s) subset U_f$ 且
$ f(h_0(y),y,0)=0 quad (y in U_s), $
则称 $h_0$ 为临界流形。记 $L_y = upright("d")_x f(h_0(y),y,0)$。若所有 $L_y$ 的复化谱均避开虚轴，则称 $h_0$ 正规双曲；若谱点实部全小于 $0$，称为快吸引，全大于 $0$ 称为快排斥，同时具有正、负实部谱点时称为鞍型。特别地，快吸引临界流形必为正规双曲。
]

#theorem[慢流形持久性][
设 $r >= 1$，$f,g,h_0$ 具有 $C^(r+2)$ 正则性，$K_s subset U_s$ 为紧集，且 $h_0$ 在其上正规双曲。则存在 $K_s$ 的开邻域 $V_s$ 及 $epsilon_0>0$，使得对每个 $abs(epsilon)<epsilon_0$，存在唯一的 $C^(r+1)$ 图 $h(y,epsilon)$，满足 $h(y,0)=h_0(y)$ 与上述不变性方程，并且
$ op("sup")_(y in V_s) norm(h(y,epsilon)-h_0(y)) = O(abs(epsilon)). $
该图是 $U_f times V_s$ 中维数为 $op("dim") E_s$ 的 $C^(r+1)$ 子流形，并在慢快场下不变。
]

#proof[
先以紧基集上的光滑截断局部化，并利用部分图的 $C^k$ 坐标把流形写成函数图。再以时间重标度将不变方程化为沿快时间含参数的非线性积分方程；在指数加权曲线空间上，线性部分由横向双曲谱产生的格林算子控制，而非线性项是压缩的。对尺度空间中的压缩映射应用光滑不动点定理，即得唯一解的 $C^(r+1)$ 正则性及对参数的光滑依赖。$O(abs(epsilon))$ 接近性由截断估计与压缩估计直接给出。
]

#theorem[渐近展开与收缩跟踪][
持久慢流形有一阶修正：令 $h_1(y)=partial_epsilon h(y,0)$，则 $h_1$ 是线性化不变方程的唯一解，并且在紧基集上一致地
$ h(y,epsilon)=h_0(y)+epsilon h_1(y)+O(epsilon^2), quad g(h(y,epsilon),y,epsilon)=g(h_0(y),y,0)+O(abs(epsilon)). $
若 $lambda>0$，$z$ 满足 $dot z = -lambda (z-z_0)+r(t)$ 且 $norm(r(t)) <= M$，则
$ norm(z(t)-z_0) <= e^(-lambda t) norm(z(0)-z_0) + frac(M, lambda) lr((1-e^(-lambda t))). $
]

#theorem[局部不变叶状结构][
在充分正则且正规双曲的持久慢流形附近，存在局部 $C^(r+1)$ 中心稳定和中心不稳定不变叶状图 $sigma_s,sigma_u$，它们横截于慢流形并在快时间流下不变，横向指数收缩率由 $L_y$ 的稳定谱实部决定。快吸引情形给出沿快时间向前对慢流形的指数收敛，快排斥情形给出反向时间指数收缩；鞍型情形则在每个可分裂的基点附近得到局部稳定流形与不稳定流形。
]
