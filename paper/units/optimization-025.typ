== 无源性、多项式控制与预测控制的稳定性理论

考虑连续时间系统
$ x'(t)=f(x(t),u(t)), quad y(t)=h(x(t),u(t)), $
及其平衡点 $(x^*,u^*,y^*)$。局部输入严格无源性与有界实性都可由局部耗散存储刻画。

#definition[局部耗散存储][
称系统在平衡点附近具有指数 $eta$ 的局部输入严格无源性，若存在开邻域与 $C^1$ 存储函数 $V$，使该邻域内任意前向轨迹满足
$ frac(dif, dif t) V(x(t)) <= u(t)y(t)-eta abs(u(t))^2. $
称其具有增益 $K>0$ 的局部有界实存储，若存在同类函数 $W$ 满足
$ frac(dif, dif t) W(x(t)) <= K^2 abs(u(t))^2-abs(y(t))^2. $
]

对仿射线性系统 $x'=A x+B u$、$y=C x+d u$，取对称矩阵 $M$ 与二次存储 $(x-x^*)^T M(x-x^*)$。令
$ cal(K)(M;Q,S,R)=mat(delim: "[", A^T M+M A-R C^T C, M B-(S+R d)C^T; B^T M-(S+R d)C, -(Q+2S d+R d^2)). $

#theorem[线性 KYP 判据及无源阈值][
上述矩阵半负定等价于沿系统成立的相应供给不等式。取 $(Q,S,R)=(-eta,1/2,0)$ 得指数 $eta$ 的输入严格无源性；取 $(K^2,0,-1)$ 得有界实性。由于在 $(x,u)=(0,1)$ 上该二次型等于 $eta-d$，故必有 $eta<=d$；临界情形 $eta=d$ 还需满足平衡条件 $M B=frac(1,2) C$，正定性与相对阶条件进一步给出不可达的临界情形。
]

无源性在积分器增广与串联下具有稳定性。对任意 $upsilon>0$，平行积分器增广 $z'=upsilon^(-1)(u-u_r)$、$y_a=y+z$ 配以存储 $V+frac(upsilon,2)(z-z^*)^2$，保持原指数 $eta$。若前馈级联的输出为 $h(x,phi(u))+beta u+c$，且原系统具有增益 $K$ 的有界实存储，则对任意实增益 $gamma$，只要 $0<eta<=beta-gamma K$ 且 $eta<beta$，存储 $W/(2(beta-eta))$ 即给出指数 $eta$ 的局部输入严格无源性；当 $gamma=0$ 时严格界 $eta<beta$ 不可放宽。

#theorem[积分器增广与前馈级联][
平行积分器增广在任意正参数 $upsilon$ 下保持局部输入严格无源存储及其指数，从而保持局部输入严格无源性。前馈级联在 $gamma K<beta$ 时可由 $W/(2gamma K)$ 见证指数 $beta-gamma K$ 的无源性；允许 $gamma=0$ 的一般形式由 $W/(2(beta-eta))$ 见证，并在 $gamma=0$ 处呈现严格边界。
]

在混合 $cal(H)_2/cal(H)_infinity$ 综合中，对称矩阵与上三角坐标之间的半向量化构成线性同构，复制与消去算子互为左逆，并有 Kronecker 恒等式
$ upright("vec")(X Y Z)=(Z^T times.o X) upright("vec")(Y). $
据此，闭环 Lyapunov 方程化为线性方程 $Upsilon(K,L)h(P)=-h(S)$。当 $A-B_1K+B_2L$ 为 Hurwitz 矩阵且回归算子满足恒等式时，$Upsilon(K,L)$ 可逆，从而给出唯一对称解及其显式表达式。

#theorem[Hermann–Krener 观测性][
设 $M subset.eq bb(R)^n$ 为开集，$f$ 光滑且完备，读出为 $y=C x$。将直至 $n-1$ 阶的迭代 Lie 导数 $L_f^r(C x)_j$ 及其梯度组成非线性可观测矩阵。若该矩阵在 $x_0$ 处秩为 $n$，则系统在 $x_0$ 局部弱可观测；满秩点集为开集，且系统在开稠密子集上局部弱可观测当且仅当满秩点集在 $M$ 中开稠密。对线性系统 $f(x)=A x$，此矩阵与 Kalman 可观测矩阵一致，故退化为经典的秩判据。
]

#theorem[Jurdjevic–Kupka 多项式可控性][
考虑 $x'=P_(cal(A))(x)+B u$，其中 $P_(cal(A))(x)=cal(A)(x,dots,x)$ 是由 $d+1$ 阶输入对称张量生成: 的 $d$ 次齐次多项式漂移。由 $op("im") B$ 生成并对多重线性收缩 $(v_1,dots,v_d)mapsto cal(A)(v_1,dots,v_d)$ 封闭的最小线性子空间记为 $W_infinity$，则有限步 $n-1$ 已稳定。当 $d$ 为奇数时，系统强可控当且仅当 $W_infinity=bb(R)^n$，等价于第 $n-1$ 步可达子空间为全空间；偶次情形存在反例，表明奇偶假设不可删去。
]

#theorem[模型预测控制的集合稳定性][
设 $x_(k+1)=g(x_k)$，$D$ 正不变，$d_S(x)=inf_(s in S)norm(x-s)$。若集合 Lyapunov 函数 $V$ 满足
$ alpha_1(d_S(x))<=V(x)<=alpha_2(d_S(x)), quad V(g x)-V(x)<=-alpha_3(d_S(x)), $
其中 $alpha_1,alpha_2 in cal(K)_infinity$、$alpha_3 in cal(K)$，则 $S$ 在 $D$ 上渐近稳定。由望远镜求和得
$ sum_(k=0)^(T-1)ell(g^k x_0)<=V(x_0)-V(g^T x_0)<=V(x_0) $
（$V,ell>=0$ 时），从而无限时域阶段代价可和且不超过 $V(x_0)$。在终端控制不变集、终端耗散条件及状态约束下，预测控制可行域递归正不变；任一滚动时域最优反馈使最优值函数满足一步耗散不等式，因而可行域上的闭环系统渐近稳定。
]
