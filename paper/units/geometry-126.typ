== 伪黎曼流形上的 Weyl 分解与低维消失

设 $M$ 为光滑流形，$g$ 为非退化对称双线性形式，$nabla$ 为与 $g$ 相容的联络。记 $n=dim T_x M$，曲率张量 $R$，并令
$ op("Rm")(u,v,w,z)=g_x(R_x(u,v)w,z). $
其度量迹给出 Ricci 张量 $op("Ric")$，再取迹得标量曲率 $op("Scal")$。当 $n != 2$ 时定义 Schouten 张量
$ P = frac(1, n-2) lr(( op("Ric") - frac(op("Scal"), 2(n-1)) g )), $
当 $n=2$ 时约定 $P=0$。令 $B dot.o g$ 表示双线性形式 $B$ 与 $g$ 的 Kulkarni–Nomizu 乘积，则 Weyl 张量定义为
$ W = op("Rm") - P dot.o g. $
相对单位向量 $u$，其电部分为 $E_u(y,z)=W(u,y,z,u)$。

#definition[Schouten 张量与 Weyl 张量][
以上 $P$ 与 $W$ 分别称为 $g$ 关于 $nabla$ 的 Schouten 张量与 Weyl 共形曲率张量；在 $n != 2$ 时，它们分解曲率张量并刻画其共形部分。度量相容且无挠时，降指标曲率张量对前、后两对变元分别反对称，并在交换两对变元时不变；Weyl 张量满足相应的对称性及第一 Bianchi 恒等式。
]

对任意四线性形式 $T$，记 $op("ric")_g(T)$ 为 $T$ 在第一、第四变元上对 $g$ 的度量迹。下面的恒等式是 Weyl 分解的计算核心。

#lemma[Kulkarni–Nomizu 收缩恒等式][
设 $g$ 为对称非退化双线性形式，$B$ 为双线性形式，且 $n=dim V$。则
$ op("ric")_g(B dot.o g) = (n-2) B + op("tr")_g(B) g. $
特别地，当基域特征为零且 $n >= 3$ 时，映射 $B |-> B dot.o g$ 是单射；因此 $B dot.o g = 0$ 蕴含 $B=0$。
]

由上述恒等式，在 $n != 2$ 时 Schouten 张量与 Weyl 张量满足基本的分解关系。

#proposition[Weyl 张量的基本性质][
设 $n != 2$。则
$ op("tr")_g(P) = frac(op("Scal"), 2(n-1)), quad op("Ric") = (n-2)P + op("tr")_g(P) g, $
并且 $W$ 关于 $g$ 的 Ricci 收缩为零：
$ op("ric")_g(W)=0. $
在任意伪正交基 $(b_i)$ 中，这等价于 $sum_i epsilon_i W(b_i,u,v,b_i)=0$，其中 $g(b_i,b_j)=epsilon_i delta_(i j)$ 且 $epsilon_i^2=1$。此外，在 $n >= 3$ 时，常曲率点
$ R(w,u)v = kappa lr(( g(u,v)w - g(w,v)u )) $
的 Schouten 张量为 $P=frac(kappa,2)g$，从而 $W=0$。
]

三维情形可由带符号的度量迹消失得到：若四线性形式 $T$ 对首、末两对变元反对称，并在伪正交基下满足 $sum_i epsilon_i T(b_i,y,z,b_i)=0$，则 $T=0$。这给出以下低维消失定理。

#theorem[三维与四维 Weyl 消失][
在三维流形上，任意度量相容联络的 Weyl 张量恒为零，因而其曲率张量满足
$ op("Rm") = P dot.o g. $
在四维流形上，若联络度量相容且无挠，并且存在非零向量 $v$ 满足 $g_x(v,v) != 0$ 及
$ W_x(v,u,w,z)=0 quad (forall u,w,z), $
则 $W_x=0$。
]

#proof[
三维时取伪正交基 $(b_i)$，此时对 $W=op("Rm")-P dot.o g$ 的加权收缩恰为 $op("ric")_g(W)$，由基本性质它为零；对首、末变元的反对称性使上述三维加权迹消失引理适用，故 $W=0$，并立即得到 $op("Rm")=P dot.o g$。四维时把非零非零向量 $v$ 扩充为伪正交基，$W(v,dot.op,dot.op,dot.op)=0$ 与 Weyl 张量的迹自由性及成对对称性共同迫使其余全部分量消失，故 $W_x=0$。
]

在四维洛伦兹情形，Weyl 张量的特殊退化给出 Petrov 分类中的极端类型。

#definition[Petrov N 型][
设 $dim M=4$ 且 $g$ 为洛伦兹度规。若在点 $x$ 有 $W_x != 0$，并存在非零向量 $k$ 满足 $g_x(k,k)=0$ 以及
$ W_x(k,u,v,w)=0 quad (forall u,v,w), $
则称 $(g,nabla)$ 在 $x$ 为 Petrov N 型，称 $k$ 为该点的四重主零方向。若每一点均为 Petrov N 型，则称其在 $M$ 上处处为 Petrov N 型。当 $nabla$ 度量相容且无挠时，Petrov N 型点的主零方向在相差非零常数倍的意义下唯一。
]

#example[四维 Brinkmann pp-波][
四维平直 Minkowski 时空的 Weyl 张量为零，因而处处不是 Petrov N 型。与之相对，在 $bb(R)^4$ 上取 profile $H(x)=(x_2)^2-(x_3)^2$ 的四维 Brinkmann pp-波度规，它是处处具有洛伦兹签名 $(3,1)$ 的 Ricci 平坦度规。其 Weyl 张量精确为
$ W(u,v,w,z)=(u_0 v_2-u_2 v_0)(w_0 z_2-w_2 z_0)-(u_0 v_3-u_3 v_0)(w_0 z_3-w_3 z_0). $
取标准坐标向量 $e_0,e_1,e_2,e_3$，有 $W(e_0,e_2,e_2,e_0)=-1 != 0$，故 $W$ 处处非零；而沿主零方向 $e_1$ 的四重收缩恒为零，因此该时空处处为 Petrov N 型。
]
