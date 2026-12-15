== 空间形式上的径向几何与特殊和乐

设 $c in bb(R)$。曲率 $c$ 的常曲率空间形式 $M^n(c)$ 在 $c>0$ 时为半径 $1\/sqrt(c)$ 的球面 $bb(S)^n(c)$，在 $c<0$ 时为双曲模型 $bb(H)^n(c)$，而 $c=0$ 时为欧氏空间。记 $"sn"_c$ 为初值问题
$ "sn"_c'' + c "sn"_c = 0, quad "sn"_c(0)=0, quad "sn"_c'(0)=1 $
的解，并令 $"cn"_c = "sn"_c'$。

#definition[常曲率空间形式与径向参数][
球面模型中，半径小于 $pi\/(2 sqrt(c))$ 的闭测地球是测地凸的；双曲模型中，所有闭测地球都是测地凸的，正半径闭球还是凸体。两类模型分别具有传递作用的球面等距与正交洛伦兹等距。球心投影和 Beltrami–Klein 投影分别把半球与双曲空间中的测地凸性化为欧氏凸性。
]

对 $lambda>0$，欧氏 $lambda$-球是半径 $1\/lambda$ 的闭球；球面 $lambda$-球的半径为
$ R_lambda(c) = op("arctan")(sqrt(c)\/lambda)\/sqrt(c), $
它由特征方程 $"cn"_c(R)=lambda "sn"_c(R)$ 刻画。双曲情形在洛伦兹模型中用参数 $w$ 定义
$ B_lambda(c,w) = lr(\{ p in bb(H)^n(c) | -chevron.l p,w chevron.r <= lambda\/sqrt(-c) \}). $
#definition[$lambda$-球与切触参数][
$lambda$-球与半径 $s$ 的测地球相切时，引入径向参数
$ a(s)="cn"_c(s)-lambda "sn"_c(s), quad b(s)=lambda "cn"_c(s)+c "sn"_c(s). $
若 $s>0$，且当 $lambda^2+c>0$ 时 $s<R_lambda(c)$，则称 $s$ 为可容许内半径。
]

双曲 $lambda$-球随 $lambda$ 与 $sqrt(-c)$ 的大小关系分为三种情形：当 $lambda>sqrt(-c)$ 时为半径
$ op("artanh")(sqrt(-c)\/lambda)\/sqrt(-c)$ 的测地球；当 $lambda=sqrt(-c)$ 时为极限球；当 $0<lambda<sqrt(-c)$ 时为等距区域，其特征半径为
$ r_lambda = op("artanh")(lambda\/sqrt(-c))\/sqrt(-c). $

径向体积与边界面积公式依赖局部共形映射下 Hausdorff 测度的变换，以及加权极坐标积分。设 $K subset bb(S)^n(c)$ 是位于开北半球、包含北极于内部的球面凸体，记从北极出发的径向函数为 $rho_K$，径向夹角余弦为 $cos phi_K$。则
#theorem[球面径向公式][
对 $n>=2$ 与 $c>0$，
$ cal(H)^n(K) = integral_(bb(S)^(n-1)) integral_0^(rho_K(u)) ("sn"_c(t))^(n-1) dif t dif sigma(u), $
$ cal(H)^(n-1)(partial K) = integral_(bb(S)^(n-1)) frac(("sn"_c(rho_K(u)))^(n-1), cos phi_K(u)) dif sigma(u). $
]

相应球面径向角比较将边界面积的控制归结为径向函数的比较。对固定 $lambda$ 与可容许 $s$，以 $b(s)>0$ 时的截断阈值 $T in [0,pi\/2]$ 定义截断面积 $A_s(T)$：它由球面面积密度在截断对径距处积分得到；相应的截断体积 $V_s(T)$ 由 Fubini 层上积分给出。若目标面积 $A_0$ 位于端点值之间，则存在唯一阈值 $T(s)$ 满足 $A_s(T(s))=A_0$，并令 $M(s)=V_s(T(s))$。

#theorem[等面积截断体积的单调性][
设 $n>=2$，固定 $lambda>0$ 与目标面积 $A_0$。在阈值位于开区间 $(0,pi\/2)$ 的可容许区间上，$s mapsto T(s)$ 可微，且 $s mapsto M(s)$ 的导数等于由隐函数求导所得的
$ partial_s V_s(T) + partial_T V_s(T) T'(s), quad T'(s)=-frac(partial_s A_s(T), partial_T A_s(T)), $
并且该导数为正。因而在满足 $b$ 非负条件的可容许闭区间上，等面积截断体积严格递增；等距端点 $b(s)=0$ 也可作为区间端点。
]

下面转向特殊和乐。在 $bb(R)^7$ 的标准基下定义
$ phi_0 = dif x_(012)+dif x_(034)+dif x_(056)+dif x_(135)-dif x_(146)-dif x_(236)-dif x_(245). $
对 $2$-形式 $beta$，令 $T(beta)=star(beta and phi_0)$。其 $+2$ 特征空间记作 $Lambda^2_7(bb(R)^7)$，并有余维 $14$ 的互补空间，于是
$ Lambda^2(bb(R)^7)=Lambda^2_7 plus Lambda^2_(14). $
称满足 $beta and star(phi_0)=0$ 的 $2$-形式为 $G_2$-瞬子形式；$alpha mapsto star(alpha and star(phi_0))$ 给出 $1$-形式空间到 $Lambda^2_7(bb(R)^7)$ 的同构。

Gibbons–Hawking 构造在 $bb(R) times bb(R)^3$ 上给出超 Kähler 度量。记投影 $pi:bb(R)^4 -> bb(R)^3$，取正函数 $f$ 与 $1$-形式 $A$，置
$ eta = dif x_0 + pi^* A, quad g = f(pi x) g_(bb(R)^3) + f(pi x)^(-1) eta dot.o eta. $
令 $omega_i$ 为相应地由 $eta$ 与 $f$ 定义的反对称 $2$-形式，例如
$ omega_1 = eta and dif x_1 - f dif x_2 and dif x_3, $
其余两个由循环置换得到。

#theorem[Gibbons–Hawking 方程][
上述三个 $2$-形式均闭，当且仅当 $eta$ 满足单体方程
$ dif eta = pi^* star_(bb(R)^3) dif f, $
等价于 $op("curl") A = op("grad") f$。当 $A$ 在该点附近二次连续可微且满足此方程时，势函数 $f$ 调和，即 $Delta f=0$。特别地，常势函数 $f=c>0$、$A=0$ 给出平坦圆柱解，其形式全闭且度量正定。
]

反向构造可由四元数 Hopf $S^1$ 作用的矩映射、Hopf 联络以及调和势 $f(y)=1\/(2 norm(y))$ 表述。
