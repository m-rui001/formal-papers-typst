== 平面波前、尖点分类与弱 Finsler 度量

本节先讨论平面曲线芽的局部光滑 $cal(A)$-等价与尖点分类，再述三维波前及其曲率结构，最后给出扩展弱度量、Minkowski 泛函与 Funk 弱度量。

#definition[曲线芽与尖点][
设 $gamma_1,gamma_2:bb(R)->bb(R)^2$ 分别在 $t_1,t_2$ 连续。若存在源空间与目标空间中的局部光滑微分同胚，将 $(t_1,gamma_1(t_1))$ 送到 $(t_2,gamma_2(t_2))$，并在邻域内把 $gamma_1$ 变为 $gamma_2$，则称两曲线芽局部光滑 $cal(A)$-等价。对 $1<=i<j$，称 $gamma$ 在 $t_0$ 为 $(i,j)$-尖点，若它等价于模型曲线 $t -> (t^i,t^j)$ 在 $0$ 处的芽；记该模型为 $bold c_(i,j)$。
]

#definition[Legendre 曲线与波前][
设 $I subset bb(R)$ 为非平凡凸区间，$gamma,nu:I->bb(R)^2$ 光滑且 $norm(nu(t))=1$。若 $lr(chevron.l gamma'(t), nu(t) chevron.r)=0$ 对所有 $t in I$ 成立，则称 $(gamma,nu)$ 为 $I$ 上的光滑 Legendre 曲线；若 $nu$ 可光滑选取，则称 $gamma$ 为 frontal。令 $mu(t)=J nu(t)$，其中 $J$ 为逆时针旋转 $pi/2$，并记第一 Legendre 曲率分量 $ell(t)=lr(chevron.l nu'(t), mu(t) chevron.r)$；第二分量记为 $beta$，当 $gamma$ 正则时满足 $abs(beta(t))=norm(gamma'(t))$。

在三维情形，设 $U subset bb(R)^2$ 为开集，$f,nu:U->bb(R)^3$ 光滑，$norm(nu(q))=1$，且 $nu$ 与 $f$ 的两个坐标切向量正交，称 $(f,nu)$ 为光滑 frontal。令 $lambda(q)=op("det")(f_u(q),f_v(q),nu(q))$。若 Legendrian 提升 $q -> (f(q),nu(q))$ 处处为浸入，即 $f$ 与 $nu$ 的微分没有公共非零核向量，则称其为波前。$lambda$ 的零集为奇点集；若 $lambda(q)=0$ 且 $lambda$ 在该点的微分非零，则奇点非退化。局部等价于标准折叠、燕尾、尖棱或燕尾波前模型的曲面芽，分别称为相应奇点。定向正则 frontal 的第一、第二基本形式给出形状矩阵 $S$，并置 $H=frac(1,2)op("tr") S$、$K=op("det") S$。切向活动标架可定义相对基本形式与相对曲率，在正则点退化为通常曲率。平行波前 $f+t nu$ 的奇点集称为焦点集；在正则点，其元素为 $f(p)+k^(-1)nu(p)$，其中 $k$ 取 $S$ 的非零特征值。
]

#theorem[平面尖点的有限阶判别][
连续曲线芽 $(f,t_0)$ 局部光滑 $cal(A)$-等价于 $(t^2,t^3)$ 当且仅当 $f$ 在 $t_0$ 光滑，$f'(t_0)=0$，$f''(t_0)!=0$，且 $op("det")(f''(t_0),f'''(t_0))!=0$。对 $(3,4)$、$(3,5)$ 与 $(2,5)$ 型，等价性同样由相应阶导数的消失条件与非零横截行列式刻画；这四种类型两两互斥。对于 $(4,5)$ 型，$C^1$ 分类仅需 $f'=f''=f'''=0$ 及 $op("det")(f^((4)),f^((5)))!=0$，而光滑分类还须考察相对七阶不变量，从而分为 $(t^4,t^5)$ 以及七阶项分别为正、负的三型。

Legendre 曲率给出相应判别：$3/2$ 与 $5/2$ 尖点分别由 $beta,ell$ 及其各阶导数的消失与非消失刻画；不同 $(2,3)$、$(2,5)$、$(3,4)$、$(3,5)$ 型在 Legendre 曲线上两两互斥。
]

#proof[
关键是先用源变量重参数化消去低阶项，再用目标空间的局部微分同胚将前两个非零导数向量化为标准基。相应阶数的消失条件保证各阶项按预期消失，而非零行列式保证两个主导向量线性无关；$(4,5)$ 情形余下的七阶模量由相对七阶不变量区分。由此得到上述有限阶判别与三种光滑标准形。
]

#definition[扩展弱度量、Minkowski 泛函与 Funk 度量][
设 $X$ 非空，$delta:X times X -> bb(R)_{>= 0}^infinity$。若 $delta(x,x)=0$ 且 $delta(x,z)<=delta(x,y)+delta(y,z)$，称 $delta$ 为扩展弱度量；它不要求对称性或分离性。对凸集 $Omega subset E$、基点 $x in E$ 与方向 $xi$，定义径向延伸 $r_Omega(x,xi)$ 为所有满足 $t>=0$ 且 $x+t xi in Omega$ 的 $t$ 的上确界，并置 Minkowski 泛函 $mu_{Omega,x}(xi)=r_Omega(x,xi)^(-1)$。

当 $Omega$ 为开凸集且 $x,y in Omega$ 时，令 $a^+(x,y)$ 为射线 $x+t(y-x)$ 离开 $Omega$ 的边界点，定义 Funk 弱度量
$ F_Omega(x,y)=log(frac(norm(x-a^+(x,y)), norm(y-a^+(x,y)))) $
（当射线留在 $Omega$ 内或 $x=y$ 时取 $0$）。它也可写成 $F_Omega(x,y)=-log(1-mu_{Omega,x}(y-x))$，反向公式为 $F_Omega(y,x)=log(1+mu_{Omega,x}(x-y))$。
]

#theorem[弱度量与 Funk 度量的性质][
若 $Omega$ 为含原点的凸集，则由 $mu_{Omega,0}$ 定义的 Minkowski 度量是扩展弱度量；其对称性等价于 $-Omega=Omega$，弱分离性等价于 $Omega$ 不含整条直线；在有限维情形，它处处有限等价于原点属于 $Omega$ 的内部，强分离等价于 $Omega$ 有界。开凸域上的 Funk 度量满足定向三角不等式，因而给出扩展弱度量；在有界开凸域上，其前向拓扑与欧氏子空间拓扑一致。当点列趋向边界时，前向 Funk 距离趋于无穷，而反向距离保持局部有界。对开凸集 $Omega_1,Omega_2$，有
$ F_{Omega_1 inter Omega_2}(x,y)=max(F_{Omega_1}(x,y),F_{Omega_2}(x,y)) $
（$x,y in Omega_1 inter Omega_2$）。在上半平面 $H^+=lr(\{x in bb(R)^2 | x_1>0\})$ 上，$F_(H^+)(x,y)=max(log(x_1/y_1),0)$，故其 Funk 扩展度量不对称且不强分离。
]
