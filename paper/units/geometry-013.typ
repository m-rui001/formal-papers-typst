== 凯勒几何中的比较估计与连续性方法

#definition[圆盘上的拉普拉斯算子与圆平均][
设 $h: bb(C) -> bb(R)$ 二阶连续可微，定义二维拉普拉斯算子
$ Delta h(z) = D^2 h(z)(1,1) + D^2 h(z)(i,i), $
并记半径为 $r$ 的圆周平均为
$ A_h(r) = frac(1, 2 pi) integral_(-pi)^pi h(r e^(i theta)) dif theta. $
若 $T$ 为全纯函数，则其拉普拉斯满足
$ Delta(h(T(w))) = abs(T'(w))^2 (Delta h)(T(w)). $
]

在闭圆盘上，对满足 $h <= 0$ 且 $h(0) >= -M$ 的次调和函数，圆盘均值公式给出一致指数可积性。利用把 $0$ 送到 $zeta$ 的圆盘自同构，以及复伸缩的实雅可比 $abs(c)^(2d)$，这一估计可提升为任意有限维复范数空间中的球估计。

对实参数 $K$，引入模型函数
$ s_K(r) = cases(sin(sqrt(K) r)/sqrt(K) & K > 0, sinh(sqrt(-K) r)/sqrt(-K) & K < 0, r & K = 0), $
$ c_K(r) = cases(cos(sqrt(K) r) & K > 0, cosh(sqrt(-K) r) & K < 0, 1 & K = 0). $
令 $V_K(r) = omega_(n-1) integral_0^r s_K(t)^(n-1) dif t$，其中 $omega_(n-1)$ 为单位球面体积。

#theorem[Bishop–Gromov 体积比较][
设 $(M,g)$ 为 $n >= 2$ 维完备无边黎曼流形，且 $ "Ric" >= (n-1) K g $。则对任意 $p in M$，体积比
$ R mapsto frac("Vol"(B(p,R)), V_K(R)) $
单调不增。
]

#proof[
沿从 $p$ 出发的径向测地线取平行标准正交标架，径向 Jacobi 矩阵 $A$ 满足 $A'' + R A = 0$，初值为 $A(0)=0$、$A'(0)=I$。Ricci 下界给出迹比较，从而 $det A / r^(n-1)$ 与径向面积密度之比单调不增。在割迹之外积分，再利用零测集的连续性延拓，即得所述体积比单调性。
]

现设 $(M,sigma)$ 为紧致无边凯勒流形，并记第一特征空间
$ Lambda_1(sigma) = lr(\{ u in C^infinity(M, bb(R)) | Delta_sigma u + 2 u = 0 \}). $

#theorem[凯勒 Lichnerowicz–Matsushima 恒等式][
对任意光滑实函数 $f$，令 $K_f = J(nabla f)$。逐点散度恒等式积分后给出
$ integral_M (Delta f)^2 dif V = frac(1,2) integral_M abs(H^-(f))^2 dif V + 2 integral_M "Ric"(nabla f, nabla f) dif V. $
特别地，当 $"Ric" > t g$ 时，相应算子的核平凡；当 $"Ric"=g$ 时，$Lambda_1(sigma)$ 中函数的梯度为实全纯向量场。
]

#proof[
关键是对 $K_f$ 的散度直接展开，并利用凯勒联络无挠以及平行复结构，将二阶项整理为反全纯 Hessian $H^-(f)$。逐点恒等式积分即得主公式。若 $"Ric">t g$，右端除 $abs(H^-(f))^2$ 外由 Ricci 项严格控制，考察相应算子的特征函数即得核平凡；在凯勒–爱因斯坦情形下，公式还刻画了第一特征函数与全纯梯度的对应。
]

记 $sigma_phi$ 为凯勒势 $phi$ 确定的凯勒形式。

#theorem[体积比与垂直半正性][
体积比对 $s$ 光滑且满足乘积公式，其一阶变分为
$ lr[frac(d, d s) log frac(sigma_(phi+s v)^n, sigma_phi^n) r]_(s=0) = frac(1,2) Delta_(sigma_phi) v. $
此外，由 $f_v(u) = chevron.l d v(u), -d v(J u) chevron.r$ 给出的秩一 $(1,1)$-形式半正定，其与其余非负 $(1,1)$-形式的楔积逐点非负。
]

#proof[
在酉标架下同时对角化两个凯勒形式，体积比成为特征值乘积，故光滑且具乘性。对 $s$ 求导即得体积比的一阶变分。秩一部分可由相应表达式的平方结构直接看出半正性，再作外积便得到楔积的非负性。
]

相对于凯勒体积形式的光滑顶形式之比同样逐点光滑；楔积的黎曼范数估计结合紧性，给出紧凯勒流形上光滑二形式的一致逐点范数界。

#theorem[Tian 指数可积性与上确界估计][
设 $(M,sigma)$ 为紧连通复流形，$phi$ 为光滑凯勒势。则成立由 Tian $alpha$ 不变量刻画的一致指数可积性，并得到 $phi$ 的上确界与平均值之差的一致估计。
]

#proof[
沿全纯圆盘应用一维均值不等式与复 Hessian 求值公式，再对坐标卡上的测试函数积分；所得估计与所选坐标卡无关，故在整个紧流形上一致成立。
]

#corollary[由第一特征函数生成的全纯流][
设 $(M,sigma)$ 为紧连通凯勒–爱因斯坦流形，且 $"Ric"(sigma)=sigma$。对 $v in Lambda_1(sigma)$，由 $frac(1,2) nabla_sigma v$ 生成的流 $Phi_s$ 是全局全纯流。双全纯拉回保持体积比与凯勒拉普拉斯，相应的 Aubin 泛函在势函数的常数平移下不变。
]

#proof[
由 $nabla_sigma v$ 的实全纯性，积分曲线保持复结构；紧致性排除有限时刻的逃逸，故流全局存在。拉回的自然性来自链式法则以及体积形式的自然性，而常数平移不改变相应的能量。
]
