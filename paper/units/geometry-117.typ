== 二距离集、曲线芽与四面体几何

#definition[二距离集][
设 $X$ 是有限维实内积空间中的子集。若存在 $0<a<b$，使任意不同 $x,y in X$ 满足 $norm(x-y)^2 in \{a,b\}$，且 $a,b$ 均在某对点的距离中出现，则称 $X$ 为二距离集，称其平方距离比为 $a:b$。若 $X$ 位于平方半径为 $t>0$ 的球面上，则称其为球面二距离集。
]

#theorem[二距离集的绝对界][
有限维实内积空间中的二距离集必有限。若 $X$ 的仿射包维数为 $r$，所在空间维数为 $d$，则
$ abs(X) <= binom(r+2, 2) <= binom(d+2, 2). $
若 $X$ 是平方半径 $t>0$ 的球面二距离集，则
$ abs(X) <= frac(r(r+3), 2) <= frac(d(d+3), 2); $
当 $a+b<=4t$ 时还有
$ abs(X) <= binom(r+1, 2) <= binom(d+1, 2). $
]
#proof[
用多项式方法，对每个 $x in X$ 构造在其余点为零而在 $x$ 处非零的二次多项式。两个距离值使这些多项式可按距离乘积写出，且它们线性无关。仿射维数为 $r$ 时二次多项式空间维数为 $binom(r+2,2)$，于是得到绝对界；限制到球面并模去球面上恒为零的二次式可再降一维。条件 $a+b<=4t$ 使内积形式中的常数项与半径项合并，得到更强的球面界。
]
标准 Johnson 构型由 $e_i+e_j$（$1<=i<j<=d+1$）正交投影到 $d$ 维零和超平面得到，其平方距离比为 $1:2$。

#definition[平面曲线芽的局部等价][
设 $f,g : bb(R) -> bb(R)^2$，给定参数点 $t_1,t_2$。若在相应点附近存在局部 $C^r$ 微分同胚 $sigma$ 与 $Psi$，满足 $sigma(t_1)=t_2$，且在 $t_1$ 附近有
$ Psi(f(t))=g(sigma(t)), $
则称两曲线芽在 $(t_1,t_2)$ 处局部 $C^r$ $cal(A)$-等价；$r=infinity$ 时称为光滑等价。
]

#theorem[平坦扰动消去][
设 $Y$ 在 $0$ 附近光滑，$Y(0)=0$，且存在 $c,delta>0$ 与 $d in bb(N)$ 使
$ Y'(s)>=c abs(s)^d quad (0<abs(s)<delta). $
若 $r$ 在 $0$ 处平坦，则把 $r$ 加到 $Y$ 所在坐标上不改变曲线芽的局部光滑等价类；两个坐标分别满足相应导数条件时结论同样成立，并有整体光滑形式。作为重参数化工具，若 $u$ 在 $0$ 处光滑且 $u(0)>0$，则 $sigma(t)=t u(t)^(1/m)$ 在 $0$ 处光滑，且 $sigma(0)=0$、$sigma'(0)>0$。
]
#proof[
先用光滑根重参数化吸收低阶项，再用反函数定理作目标坐标变换，逐阶消去 Taylor 系数。因扰动函数在 $0$ 处各阶导数均为零，此过程在邻域内收敛；局部构造可沿紧集拼接为整体。反向映射的非零导数保证等价关系可逆。
]
$(p,q)$-尖点模型参数化为 $(t^p,t^q)$。$(2,3)$-尖点不与标准浸入 $(t,0)$ 局部 $C^1$ 等价，而 $(4,5)$-尖点的正规范形是 $(t^4,t^5+t^7)$。在 $(2,3)$ 尖点的两坐标上同时加上非零平坦过渡函数，所得曲线芽仍光滑等价于 $(t^2,t^3)$。

#definition[Cayley–Menger 矩阵与单纯形基本量][
设 $s$ 为 $n$ 维非退化单形，顶点为 $p_0,dots.h,p_n$，记 $l_(i j)=norm(p_i-p_j)$。其加边 Cayley–Menger 矩阵为 $(n+2)$ 阶矩阵
$ C(s)=mat(delim: "(", 0, bold(1)^T; bold(1), D), quad D_(i j)=l_(i j)^2, $
其行列式记为 $op("det") C(s)$。对四面体 $T$，删去第 $l$ 个顶点行列所得 $4$ 阶主子式的行列式记为 $D_l$；删去第 $k$ 行与第 $l$ 列所得子式乘 $(-1)^(k+l)$ 后记为代数余子式 $D_(k l)$。记 $F_i$ 为顶点 $p_i$ 的对面，$h_i$ 为相应高，$nabla lambda_i=h_i^(-2)(p_i-f_i)$ 为重心梯度，$alpha_(i j)$ 为 $F_i,F_j$ 的内二面角。
]

#theorem[体积公式与余子式恒等式][
对任意 $n>=1$ 维单形 $s$，有
$ op("det") C(s)=(-1)^(n+1) 2^n (n! V)^2, $
其中 $V$ 为体积；当 $n=3$ 时 $op("det") C(T)=288 V^2$。对四面体的面有 $D_l=-16 abs(F_l)^2$。对互异顶点 $i,j,k,l$，
$ D_l D_k = D_(k l)^2 + 2 l_(i j)^2 op("det") C(T), quad cos alpha_(k l)=frac(D_(k l), sqrt(D_k D_l)). $
重心梯度满足
$ abs(s) lr(chevron.l nabla lambda_i, nabla lambda_j chevron.r) = - frac(abs(F_i) abs(F_j), n^2 abs(s)) cos alpha_(i j), $
在四面体中化为
$ V lr(chevron.l nabla lambda_i, nabla lambda_j chevron.r) = - frac(1,6) l_(k l) cot alpha_(i j). $
]
#proof[
对 $C(s)$ 作初等行列变换，化为边向量 Gram 矩阵的加边分块；其 Schur 补给出因子 $(-1)^(n+1)2^n$，而边向量 Gram 行列式为 $(n!V)^2$。四面体的面主子式正是该面的 Cayley–Menger 行列式，故为 $-16 abs(F_l)^2$。余子式恒等式和二面角余弦来自伴随矩阵恒等式，梯度公式由重心坐标关系求导得到。
]

#theorem[四面体三角学与立体角][
设 $T$ 为非退化四面体，$P_i$ 为顶点 $i$ 的对面周长，$s_i$ 为顶点 $i$ 所连三棱长度之和，$V$ 为体积。沿棱 $i j$ 的内二面角记为 $beta_(i j)$，顶点 $i$ 的立体角记为 $Omega_i$，$c_(i j k)$ 为顶点 $i$ 处边 $i j,i k$ 夹角的余弦。记顶点 $i$ 处单位棱向量 Gram 矩阵为 $G_i$，则
$ op("det") G_i=frac((6V)^2, l_(i j)^2 l_(i k)^2 l_(i l)^2), $
且对互异 $i,j,k,l$，
$ cos beta_(i j)=frac(c_(i k l)-c_(i j k)c_(i j l), sqrt((1-c_(i j k)^2)(1-c_(i j l)^2))}), $
$ sin beta_(i j)=frac(W_i, sqrt((1-c_(i j k)^2)(1-c_(i j l)^2))}), quad W_i=frac(6V, l_(i j)l_(i k)l_(i l)). $
每个顶点满足 $0<Omega_i<2 pi$，并有 $beta_(i j)+beta_(i k)-beta_(i l)<pi$。$P_i<P_j$ 当且仅当 $Omega_i<Omega_j$；$s_i$ 增大时，对面周长、立体角及顶点处二面角之和减小，等号情形相应等价。令 $Q=P_0P_1P_2P_3$，并定义
$ A=lr((sum_(a<b) l_(a b))) lr((l_(01)l_(23)+l_(02)l_(13)+l_(03)l_(12))) + l_(01)l_(02)l_(12)+l_(01)l_(03)l_(13)+l_(02)l_(03)l_(23)+l_(12)l_(13)l_(23). $
则 Euler–Oosterhout 公式为
$ exp(i Omega_m)=frac(Q+(-A+12 i V)P_m, Q+(-A-12 i V)P_m), quad cot frac(Omega_m,2)=frac(Q/P_m-A,12 V). $
此外，Rudenko 交比恒等式表明 $(exp(i Omega_i))$ 与 $(P_i)$ 的四点交比相等，三点带点交比也对应相等；并成立 Wolstenholme 的余弦和差与半角正弦和差恒等式。
]
#proof[
在顶点取三条单位棱向量，其 Gram 行列式给出 $W_i^2$，并等于 $(6V/(l_(i j)l_(i k)l_(i l)))^2$。对相应单位球面三角形应用球面余弦、正弦定律，即得 $beta_(i j)$ 的公式；球面三角形内角和及边长不等式给出立体角范围与三角不等式。上述复指数公式来自球面三角形的 Möbius 表示，分母恒正；交比等式由有理式交叉相乘得到。单调性由 $Q/P_m-A$ 的比较直接推出。
]
