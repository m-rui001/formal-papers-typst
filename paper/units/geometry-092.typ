== 黎曼流形上的分析、曲率与刚性

设 $E$ 为 $n$ 维实内积空间，记 $H^s(E,bb(C))$ 为 Bessel 势 Sobolev 空间。具有至多多项式增长的 Fourier 乘子在每个 $H^s$ 上有界；方向导数 $partial_m$ 把 $H^s$ 映入 $H^(s-1)$，Laplace 算子 $Delta$ 把 $H^s$ 映入 $H^(s-2)$，而 $J^(-2)$ 是 $H^s$ 到 $H^(s+2)$ 的等距。当 $2s>n$ 时，$H^s$ 是乘法代数，乘法满足 Leibniz 规则；二阶 Riesz 算子 $partial_(m_1) partial_(m_2) J^(-2)$ 在 $H^s$ 上有统一界。

#theorem[Sobolev 勾股恒等式][
对任意标准正交基 $(e_i)$ 与 $u in H^(s+1)(E,bb(C))$，
$ norm(u)_(H^(s+1))^2 = norm(u)_(H^s)^2 + (2 pi)^(-2) sum_i norm(partial_(e_i) u)_(H^s)^2. $
]
#proof[
将范数平方写成 Fourier 积分，并利用 $partial_(e_i)$ 的符号 $2 pi i lr(chevron.l xi, e_i chevron.r)$；因 $(e_i)$ 完备，$sum_i lr(chevron.l xi, e_i chevron.r)^2 = norm(xi)^2$，比较被积函数即得。
]

对黎曼流形 $(M,g)$ 上的点 $p$，记 $r_p(x)=d(p,x)$ 与 $q_p(x)=1/2 r_p(x)^2$。

#theorem[法坐标 Hessian 展开][
每点 $p$ 有法球 $B(p,r_0)$ 及常数 $C>0$，使 $q_p$ 在球内光滑、$nabla q_p(p)=0$、$op("Hess") q_p(p)=g_p$，且对所有 $x in B(p,r_0)$ 与 $v,w in T_x M$，
$ abs(op("Hess") q_p(v,w)-g_x(v,w)) <= C r_p(x)^2 norm(v) norm(w). $
此外，$x != p$ 时 $r_p$ 的 Hessian 与上式相差一个 $O(r_p)$ 项。
]
#proof[
沿 $p$ 出发的径向测地线使用 Gauss 引理；横向 Jacobi 场的一阶展开控制指数映射的微分，Taylor 余项为三阶，因而 Hessian 余项为 $O(r_p^2)$。由乘积法则对 $q_p=r_p^2/2$ 的分解即得 $r_p$ 的估计。
]

正定锥 $cal(P)_n$ 的度量 $g_P(U,V)=op("tr")(P^(-1) U P^(-1) V)$ 在共轭 $U -> P^(-1/2) U P^(-1/2)$ 下局部化为 Frobenius 内积，其测地线为
$ gamma(t)=P^(1/2) op("exp")(t op("log")(P^(-1/2) Q P^(-1/2))) P^(1/2), $
矩阵几何中值为 $gamma_(P,Q)(1/2)$。

#theorem[正定锥的 Hadamard 几何][
$(cal(P)_n,g)$ 是完备单连通的 Hadamard 流形，且
$ d(gamma(s),gamma(t)) = abs(s-t) d(P,Q), quad norm(op("log") P - op("log") Q)_"F" <= d(P,Q). $
几何中值满足半平行四边形不等式；对半正定 $C$，$P |-> op("tr")(C P)$ 沿测地线凸，$P |-> op("log") op("det") P$ 沿测地线仿射。
]
#proof[
作变量替换 $U -> P^(-1/2) U P^(-1/2)$，度量化为 Frobenius 度量；指数与对数的度量增加不等式给出对数非扩张。令 $A=P^(-1/2) U P^(-1/2)$、$B=P^(-1/2) V P^(-1/2)$，则曲率分子满足
$ lr(chevron.l R(U,V)V, U chevron.r)_P = -1/4 norm(A B - B A)_"F"^2, $
故截面曲率非正；显式测地线公式又给出完备性。
]

取 $p>1$。对函数 $w$ 定义线性化 $p$-Laplace 张量
$ cal(A)_w(V)=V+(p-2) norm(nabla w)^(-2) lr(chevron.l V, nabla w chevron.r) nabla w, $
以及散度型算子 $cal(L)_w(psi)=op("div")(norm(nabla w)^(p-2) cal(A)_w(nabla psi))$。点态 $p$-Bochner 恒等式把 $cal(L)_w(norm(nabla w)^(2 alpha))$、Hessian 范数与 Ricci 曲率联系起来。

#theorem[p-Laplace 梯度估计][
设 $(M,g)$ 为 $n>=2$ 维完备无边黎曼流形，$op("Ric") >= -(n-1) kappa g$，$kappa>=0$。若 $norm(nabla w)^2$ 在 $nabla w != 0$ 上满足归一化散度型 $p$-Bochner 下解不等式，则对 $p>1$、$alpha>=3/2$，在 $B(o,R/2)$ 上有只依赖 $n,p,alpha,kappa,R$ 的局部 $L^infinity$ 梯度界；半径可取任意大时得全局界，且当 $op("Ric")>=0$ 时相应的 Liouville 刚性成立。
]
#proof[
先由加权 Caccioppoli–Saloff-Coste 积分不等式得到 $L^gamma$ 梯度界，再在同心球上迭代 Nash–Moser 提升到 $L^infinity$；若半径任意大则取极限，非负 Ricci 曲率使极限中的曲率项消失。
]

#theorem[Obata 球面刚性][
设 $(M,g)$ 为紧致连通无边光滑 $n$ 维黎曼流形，$n>=2$，$k>0$。若存在非常值光滑函数 $u$ 满足
$ op("Hess") u = -k u g, $
则 $(M,g)$ 等距于半径为 $1/sqrt(k)$ 的圆球面。等价地，若 $op("Ric") >= (n-1) k g$ 且第一非零 Laplace 特征值为 $n k$，结论同样成立。
]
#proof[
由 Hessian 方程直接计算 $nabla(norm(nabla u)^2 + k u^2)=0$，故能量守恒；在极值点归一化后，沿单位径向测地线得到 $u(op("exp")_p(t v))=cos(sqrt(k) t)$。再比较指数映射的横向微分 $sin(sqrt(k) t)/sqrt(k)$，可知拉回度量为常曲率 $k$ 的球面度量。
]

取 $M$ 的定向双覆盖 $pi: tilde(M) -> M$，赋予拉回度量；甲板变换 $tau$ 为反向等距对合。

#theorem[定向双覆盖的谱分解][
设 $M$ 为紧致无边光滑黎曼流形，正维数，未必可定向。则 $pi$ 为局部等距，且沿 $pi$ 推前体积测度得 $2 dif V_M$；$tilde(M)$ 上的 Laplace–Beltrami 谱按 $tau$ 的偶、奇部分正交分解，偶部分与 $M$ 的谱一致。因此 Weyl 计数函数满足
$ N_(tilde(M))(Lambda)=N_M(Lambda)+N_("odd")(Lambda), quad N_M(Lambda)<=N_(tilde(M))(Lambda). $
覆盖谱的变分特征值满足 $lambda_k(tilde(M))<=lambda_k(M)$。
]
#proof[
甲板变换是等距对合，故平方可积函数空间分解为特征值 $+1$ 与 $-1$ 的特征子空间；体积推前为二倍使偶函数空间与 $M$ 上平方可积函数等距。极小极大刻画逐项比较即得计数分解与单调性。
]

其余几何结论也相互呼应。乘积流形的截面曲率分子可加分解，Gram 行列式多出非负交叉项，故因子曲率非正推出乘积非正；$bb(R)P^n$ 继承曲率 $1$ 的圆度量，其体积为球面的一半。半对称非度量联络 $hat nabla_X Y=nabla_X Y+lr(chevron.l Y,P chevron.r)X$ 的曲率由 Levi-Civita 曲率加上由 $P$ 决定的修正项给出；它保度量当且仅当 $P=0$，且 Weyl 射影曲率与 Levi-Civita 联络相同。等距浸入满足 Gauss–Weingarten 分解，全脐性等价于第二基本形式与度量成比例；法联络保度量。完备连通无边流形若体积至多二次增长则为抛物型。曲线的高阶张力场在等距下自然，而 Maeta 定理断言有限维欧氏空间中不存在单位速度的真 $r$-调和曲线。
