== 双曲几何中的测度、四元数空间与等周不等式

设 $kappa>0$。在上半平面 $bb H=\{z in bb C divides upright("Im") z>0\}$ 与单位圆盘 $bb D=\{abs(z)<1\}$ 上，分别令曲率 $-κ$ 的 Poincaré 面积元为
$ dif μ_κ = frac(1, κ y^2) dif x dif y quad (y>0), $
$ dif ν_κ = frac(4, κ (1 - abs(z)^2)^2) dif x dif y quad (abs(z)<1), $
并在模型之外取零。相应的曲线长度元分别为
$ frac(abs(dif z), sqrt(κ) y), quad frac(2 abs(dif z), sqrt(κ) (1 - abs(z)^2)). $

#definition[负常曲率面积与长度][
上述面积测度与长度元给出曲率 $-κ$ 的 Poincaré 面积和曲线长度。面积与长度关于 $κ$ 分别按 $κ^(-1)$ 与 $κ^(-1/2)$ 缩放，且圆盘情形满足有限性不依赖于 $κ$。中心圆盘 $abs(z)<r$ 的面积为 $frac(4π r^2, κ(1-r^2))$，闭圆盘具有同一面积。
]

上半平面与圆盘由 Cayley 变换 $C(w)=frac(i(1+w),1-w)$ 互换。该变换保持曲率 $-κ$ 的 Poincaré 面积、曲线长度以及 Jordan 内部；紧集经变换后仍与实轴保持正距离。

#theorem[等周不等式][
设 $gamma$ 是上述任一模型中的简单闭绝对连续曲线，围成面积为 $A$ 的 Jordan 区域，周长为 $L$。则
$ 4π A + κ A^2 <= L^2. $
若区域由有限多个简单闭曲线围成，且其面积被各 Jordan 内部面积之和控制，或该区域被这些内部之并覆盖，则相应的多分支等周不等式同样成立。
]

转向四元数双曲几何。在 $bb H^(n+1)$ 上取符号 $(n,1)$ 的 Hermite 型 $chevron.l z, w chevron.r=w^* J z$，其中 $J$ 为 Siegel 矩阵。负锥、零锥及其并分别由 $Q(z)=upright("Re") chevron.l z, z chevron.r$ 的符号刻画，右乘非零四元数保持这些锥。

#definition[四元数双曲空间][
将负锥、零锥与非正锥在右四元数射影空间 $bb P(bb H^(n+1))$ 中射影化，得到四元数双曲空间 $bold(H)_(bb(H))^n$、理想边界 $partial bold(H)_(bb(H))^n$ 及其闭包。保持 $J$ 的矩阵组成 $upright("Sp")(n,1)$，其模去中心 $\{ I, -I \}$ 的射影商为 $upright("PSp")(n,1)$。若 $z,w$ 是 $p,q$ 的非零齐次提升，则 Bergman 距离满足
$ cosh^2 frac(ρ(p,q), 2) = frac(abs((chevron.l z, w chevron.r))^2, Q(z) Q(w)). $
]

#theorem[四元数双曲空间的对称性][
$rho$ 是 $bold(H)_(bb(H))^n$ 上的度量，$upright("Sp")(n,1)$ 的各元素均为等距。该群在空间上传递、在理想边界上双传递，并在内点上两点齐性：距离相等的两对点属于同一轨道。任意两个不同内点唯一确定一条有向单位速测地线的有序端点；到四元数直线及测地线的正交投影满足双曲勾股恒等式，并具有唯一最近点性质。理想边界中的实圆恰为全实符号 $(2,1)$ 三维子空间与零锥相交的射影化，且为 $upright("Sp")(n,1)$ 所保持。
]

#proposition[复双曲平面与 Heisenberg 边界][
在 $bb C^(2,1)$ 上，二次型 $Q(z)=2 upright("Re")(z_0 overline(z_2))+abs(z_1)^2$ 的负线与零线分别给出复双曲平面及其理想边界，并与 Siegel 域 $2 upright("Re") z_1+abs(z_2)^2<0$ 等价。除尖点外的边界由三维 Heisenberg 群参数化；其 Cygan 度量左不变并满足三角不等式。不定酉群 $U(2,1)$ 及其射影商 $upright("PU")(2,1)$ 忠实作用，固定尖点的元素唯一分解为伸缩与 Heisenberg 等距之积。等距球面与脊球面在 Heisenberg 坐标中正是相应 Cygan 球面，半径为 $sqrt(2 / norm(M_(2 0)))$。由虚二次序 $cal(O)_d$ 定义的 Picard 模群 $Gamma_d$ 具有由平移和旋转生成的尖点稳定子，其投影核为 $2 sqrt(d)$ 的整数倍竖直平移；最大等距球面的半径为 $sqrt(2)$，并存在范数下降的生成判别。
]

#theorem[Poincaré 球紧化与临界指数][
实双曲 $m$ 维空间的内点与视觉边界连续嵌入单位闭球，Poisson 核及 Lorentz 群作用可连续延拓至该闭球。若集合中的不同点具有统一的距离下界，则半径 $R$ 的球内至多有 $C e^(m R)$ 个点；因此临界指数 $D$ 满足 $D<=m$，且当 $s>m$ 时相应的 Poincaré 级数收敛。极限集由 Poincaré 球像的闭包与边界球的交给出，并且整个视觉边界都属于该极限集。
]
