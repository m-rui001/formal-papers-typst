== Finsler 度量的体积、曲率与 Zermelo 导航

设 $M$ 是 $n$ 维光滑流形，局部模型为欧氏空间。

#definition[光滑正测度与坐标密度][
设 $mu$ 是 $M$ 上的 Borel 测度。若对每一点 $x in M$，存在以 $x$ 为中心的坐标图及该坐标图上的光滑严格正函数 $sigma$，使得 $mu$ 在坐标图内等于 $sigma$ 乘以勒贝格测度，则称 $mu$ 为光滑正测度，$sigma$ 为该坐标图上的密度。坐标切换时密度按雅可比因子变换，于是连续非负坐标密度由测度唯一决定。
]

非空开集具有严格正测度，且测度局部有限；在紧非空流形上总质量为正，除以总质量即得概率测度，而正数缩放保持光滑正性并相应缩放各坐标密度。黎曼体积测度是其基本例子：在标准欧氏坐标框架下，其坐标密度为 $sqrt(op("det")(g_(i j)))}$。标准高斯分布函数 $Phi$ 严格递增且值域为 $(0,1)$；对 $t >= 0$ 有
$ 1 - Phi(t) <= frac(1,2) exp(-t^2/2). $
其反函数 $Phi^(-1)$ 与等周轮廓 $I(p)=phi(Phi^(-1)(p))$ 用于曲率比较，其中 $phi$ 为标准正态密度。

在 $bb(R)^n$ 上，设 $F$ 为 Minkowski 范数，$B_F=lr(\{ y | F(y) < 1 \})$，并以 $omega_n$ 记欧氏单位球体积。定义
$ sigma_"BH"(F)=frac(omega_n, "Vol"(B_F)), quad sigma_"HT"(F)=frac("Vol"(B_F^*), omega_n), $
其中 $F^*(xi)=sup_(F(y)=1) chevron.l xi, y chevron.r$，$B_F^*=lr(\{ xi | F^*(xi) < 1 \})$。等价地，$sigma_"HT"(F)=omega_n^(-1) integral_(B_F) op("det")(g_(i j)(y)) dif y$，而 Legendre 映射 $cal(L)_F=nabla(frac(1,2) F^2)$ 给出其另一种表述。两者对可逆线性变换等变，并在欧氏范数处归一化为 $1$。

#theorem[Cheng--Shen--Wu 体积公式][
设 $F=alpha phi.alt(beta/alpha)$ 为 $(alpha,beta)$-度量，$b=norm(beta)_alpha$。则其 Busemann--Hausdorff 与 Holmes--Thompson 体积密度相对 $alpha$ 的缩放因子分别为
$ f_"BH"(b)=frac(integral_0^pi sin^(n-2)t dif t, integral_0^pi frac(sin^(n-2)t, phi(b cos t)^n) dif t), $
$ f_"HT"(b)=frac(integral_0^pi sin^(n-2)t T(b cos t) dif t, integral_0^pi sin^(n-2)t dif t), $
其中
$ T(s)=phi(s)(phi(s)-s phi'(s))^(n-2)(phi(s)-s phi'(s)+(b^2-s^2)phi''(s)). $
特别地，对 Randers 轮廓 $phi.alt(s)=1+s$ 有 $f_"HT" equiv 1$；对松本轮廓，维数为 $2$ 时 $f_"BH"(b)=2/(2+b^2)$，它随 $b$ 严格递减，并仅在 $b=0$ 取 $1$。
]

#proof[
关键是把单位球按球面方向作极坐标分解。体积分于是约化为方向角 $t$ 的一维积分，而轮廓函数只通过 $b cos t$ 进入被积函数；对偶体积则由基本张量行列式在极坐标下的径向积分给出。Randers 情形的被积函数恒等化简，松本二维情形的正弦因子可直接积分得到 $2/(2+b^2)$，单调性由分母随 $b$ 增大而增大得到。
]

#definition[喷流曲率、畸变与加权 Ricci][
设 $F$ 为区域上的光滑 Finsler 度量，$G$ 为测地喷流系数，$g_y$ 为基本张量。由 $G$ 对空间变量的一阶导数定义喷流 Riemann 曲率算子 $R_y$。旗曲率与 Finsler Ricci 标量定义为
$ K(x,y,w)=frac(g_y(R_y(w),w), g_y(y,y)g_y(w,w)-g_y(y,w)^2), quad "Ric"(x,y)=op("tr") R_y. $
给定正密度 $sigma$，畸变、S 曲率及其沿喷流的导数 $S_sigma'$ 为
$ tau_sigma(x,y)="log" frac(sqrt(op("det")(g_(i j)(x,y))), sigma(x)), quad S_sigma=D tau_sigma(x,y)(y,-2 G(x,y)), $
$ S_sigma'=D S_sigma(x,y)(y,-2 G(x,y)). $
对 $N>n$，Ohta 加权 Ricci 曲率定义为
$ "Ric"_N(x,y)="Ric"(x,y)+S_sigma'(x,y)-frac(S_sigma(x,y)^2,N-n), quad "Ric"_infinity(x,y)="Ric"(x,y)+S_sigma'(x,y). $
]

#theorem[曲率性质与黎曼桥梁][
喷流曲率满足径向消失 $R_y(y)=0$，且 $R_y$ 与 $"Ric"(x,y)$ 关于 $y$ 正 $2$-齐次。若 $e_i$ 为 $g_y$-正交归一基且 $e_1=F(x,y)^(-1)y$，则
$ "Ric"(x,y)=F(x,y)^2 sum_(i=2)^n K(x,y,e_i). $
反向度量 $F^"rev"(x,y)=F(x,-y)$ 保持畸变与 $"Ric"_N$，并使 $S_sigma$ 反号。将密度乘以正常数 $c$ 使畸变平移 $-"log" c$，但保持 S 曲率与 $"Ric"_N$ 不变。若 $F=sqrt(g(y,y))$ 来自光滑对称正定度量 $g$，则喷流曲率与 Levi-Civita 曲率一致，且 Finsler Ricci 标量等于 Ricci 张量在 $y$ 上的二次型。取黎曼体积测度时畸变恒为零；取归一化体积测度时畸变等于常数 $"log"("Vol"_g(M))$，而 $"Ric"_infinity$ 仍等于 Ricci 二次型。于是单位球面 $S^n$ 关于归一化体积测度满足 $"Ric"_infinity=(n-1)F^2$，即曲率下界为 $n-1$。
]

#proof[
径向消失由喷流系数的正 $2$-齐次性求导得到；在关于 $y$ 的正交基中，$R_y$ 在 $y$ 方向为零，故迹分解为其余方向的旗曲率之和。反向与缩放的断言由畸变、S 曲率及加权 Ricci 的定义直接检查。二次度量时喷流系数等于 Levi-Civita Christoffel 映射的一半，故曲率算子一致；球面的截面曲率为 $1$，从而得到 $(n-1)F^2$。
]

与上述曲率相伴，还可定义 Frölicher--Nijenhuis 一形式 $alpha=d_J S_sigma-d tau_sigma$。它与 Liouville 向量场及测地喷流的内积均为零，其外微分分解为 $d alpha=d_h d_J S_sigma+2 omega_F$，其中 $omega_F$ 是适应二形式；该公式连同沿喷流的李导数一起用于识别不变第一次积分。

#definition[Zermelo 导航度量][
设 $G$ 为 $bb(R)^n$ 上正定对称矩阵，$v$ 为风速向量且 $norm(v)_G < 1$。令 $lambda=1-norm(v)_G^2$，定义
$ alpha=lambda^(-1)G+lambda^(-2)(G v)(G v)^T, quad beta=lambda^(-1)G v, $
$ F_Z(y)=sqrt(y^T alpha y)+chevron.l beta, y chevron.r. $
当 $G$ 与 $v$ 随 $x$ 光滑变化且处处满足上述条件时，称 $(x,y) mapsto F_Z(x)(y)$ 为 Zermelo 导航度量。
]

在 $G$ 正定且 $norm(v)_G<1$ 时，$alpha$ 正定且
$ alpha^(-1)=lambda G^(-1)-lambda v v^T; $
于是 $F_Z$ 是强凸 Minkowski 范数，其对偶范数为
$ F_Z^*(xi)=sqrt(xi^T G^(-1)xi)-chevron.l xi, v chevron.r. $
非零 $y$ 满足导航方程 $norm(F_Z(y)^(-1)y+v)_G=1$，单位指标具有刻画 $F_Z(V-v)=1 <=> norm(V)_G=1$。当 $norm(V)_G=1$ 时，
$ cal(L)_(F_Z)(V-v)=frac(G V,1-V^T G v), $
而对偶范数在协向量 $G V$ 处的梯度为 $V-v$。若 $G(x)$ 与 $v(x)$ 光滑且处处满足条件，则 $F_Z$ 是光滑 Finsler 度量。

例如取 $G=1$、$v=(0,1/2)$，则 $F_Z(e_1)=2$ 而 $F_Z(-e_1)=2/3$，显示度量一般不可逆；当 $norm(v)_G=1$ 时 $lambda=0$，正性条件失效。
