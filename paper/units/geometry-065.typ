== 洛伦兹流形上的零几何与因果结构

设 $(M,g)$ 为光滑洛伦兹流形，时间定向记为 $frak(t)$，以 $p <= q$ 表示因果先后。局部上，非零光滑向量场 $X$ 可经流盒坐标 $(sigma,y)$ 化为 $X=partial_sigma$；输运方程
$ X(Theta)=f $
的解为
$ Theta(sigma,y)=tilde(Theta)(y)+integral_{sigma_0}^{sigma} f(u,y)\,dif u , $
其中 $tilde(Theta)$ 为横向初值。这把沿轨道的积分化为参数积分。

#definition[零标架与 Sachs 光学张量][
设 $g$ 具有签名 $(-,+,+,+)$。光滑零标架 $(s,l,alpha,n)$ 满足 $g(s,s)=g(alpha,alpha)=1$、$g(n,l)=-1$，其余不同向量的配对为零；其中 $l,n$ 为两个零方向。若 $l$ 是仿射零测地向量场（$nabla_l l=0$），令 $B(u,v)=g(nabla_u l,v)$。相对于屏幕 $h$，其分解给出膨胀
$ theta=frac(1,2)(B(s,s)+B(alpha,alpha)) , $
无迹剪切 $sigma(u,v)=frac(1,2)(B(u,v)+B(v,u))-theta h(u,v)$ 与扭转 $omega(u,v)=frac(1,2)(B(v,u)-B(u,v))$。
]

#theorem[局部零标架完备化][
四维洛伦兹流形上任意仿射零测地向量场 $l$ 在每点邻域内可补成光滑零标架。对任一补全，$l$ 的 Sachs 剪切为零当且仅当
$ g(nabla_s l,s)=g(nabla_alpha l,alpha), quad g(nabla_s l,alpha)+g(nabla_alpha l,s)=0 . $
该条件与屏幕选择无关，并等价于 Newman--Penrose 剪切系数消失。
]
#proof[局部补全由零向量的正交补中选择类空对并归一化得到。标架旋转只改变横向分量，而上述两式恰为无迹对称部分的消失，故与屏幕无关。]

#theorem[乘积时空、时间函数与 Wick 度量][
每个预连通、Hausdorff、第二可数的有限维光滑流形都容许完备黎曼度量（Nomizu--Ozeki）。若 $(M,g_M)$ 完备、连通、无边，则乘积时空 $(M times bb(R),g_M plus.o(-dif t^2),partial_t)$ 全局双曲，水平切片 $M times\{t_0\}$ 为柯西面；其因果次序当且仅当 $d_(g_M)(x,y)<=t_2-t_1$。此外，连续函数 $T$ 若沿所有非平凡 Lipschitz 因果对严格增加，称为时间函数；水平集均为 Lipschitz 柯西面时称为柯西时间函数。任一光滑时间函数关于每个光滑黎曼度量局部反 Lipschitz，并在预连通有限维无边流形上可容许。令 $alpha=(-g(nabla T,nabla T))^{-1}$，则
$ g=overline(g)-alpha\,dif T^2, quad g_W=alpha^(-1)overline(g)+dif T^2=alpha^(-1)g+2\,dif T^2 , $
并且 $d_(g_W)(p,q)<=sqrt(2) hat(d)_T(p,q)$。
]
#proof[Nomizu--Ozeki 的构造用可数覆盖和局部度量叠加得到完备度量。乘积情形中，时间坐标给出严格时间函数，底空间完备性保证水平切片为柯西面；因果次序由黎曼测地线的最短性刻画。Wick 估计由逐段比较 $g_W$ 长度与 $T$ 的变差得到。]

#theorem[Raychaudhuri 聚焦与陷阱面][
设 $iota:S -> M$ 是四维洛伦兹流形中的非空紧致无边闭嵌入余维二类空子流形。若其两个未来指向零法向 $e_3,e_4$ 满足 $g(e_3,e_3)=g(e_4,e_4)=0$ 且 $g(e_3,e_4)=-2$，记相应零第二基本形式为 $chi_(e_3),chi_(e_4)$。当 $theta(s)=op("tr")_gamma chi(s)$ 满足
$ frac(d,d s)(Omega(s)^(-1)theta(s))<=-frac(1,2)theta(s)^2-epsilon(s), quad Omega>0 , $
且初始加权膨胀减去 $integral epsilon$ 为负时，末态 $theta<0$。若两个零膨胀处处为负，则 $S$ 为闭陷阱面。
]
#proof[沿零测地线微分膨胀，去掉非负剪切项后得到比较方程；对 $Omega^(-1)theta$ 积分即得末值估计。水平正交补上的正定性保证余项由剪切和横截项控制。]

#theorem[零距离与全局因果编码][
以 $T circle.small beta$ 的延拓变差定义曲线 $beta$ 的零长度，并令 $hat(d)_T(x,y)$ 为连接 $x,y$ 的分段因果曲线的零长度下确界，$x=y$ 时取 $0$。零距离在度量共形变换下不变；在预连通、有限维、无边流形上取值有限，并满足三角不等式与
$ abs(T(y)-T(x))<=hat(d)_T(x,y) . $
若 $T$ 局部反 Lipschitz 且所有水平集为 Lipschitz 柯西面，则 $T$ 全局编码因果性：$p$ 与 $q$ 为因果对当且仅当 $hat(d)_T(p,q)=T(q)-T(p)$。真时间函数（有界区间的原像紧）是充分条件。
]
#proof[下界来自沿分段因果曲线 $T$ 的单调变差，共形不变因定义只依赖 $T$。水平集柯西性把因果编码化为水平集上的局部估计，紧性保证延拓曲线不逃逸。]

在定向四维洛伦兹流形上，度量与定向给出体积形式 $eta$；Weyl 曲率 $W$ 的右霍奇对偶记作 $W^*$，自对偶部分为
$ cal(W)=frac(1,2)(W-i W^*) . $
由复标量 $a=cal(W)_(a b c d)cal(W)^(a b c d)$ 与 $b$ 定义 Ferrando--Sáez 伴随张量 $D$。Petrov D 判据为 $a!=0$ 且 $D=0$；该性质在共形重标度下不变，而 $cal(W)$ 与 $a$ 按固定共形权重变换。

对时间定向时空，定义时间分离
$ tau(p,q)=sup lr(\{ ell_g(gamma) | gamma "为连接" p "到" q "的未来指向因果曲线" \}) . $
它满足反三角不等式 $tau(p,q)+tau(q,r)<=tau(p,r)$，且在有限维无边情形下，严格时间先后等价于 $tau(p,q)>0$。给定完备黎曼度量 $g_R$，沿过去指向 $g_R$ 单位类时场生成全局光滑单参数流；其轨道关于 $g_R$ 的弧长为 $abs(t-s)$，并与任一时间函数严格反向单调。

#example[Schwarzschild 与 Minkowski 见证][
在 Schwarzschild 的 Eddington--Finkelstein 坐标中，半径 $r$ 的球面其向外、向内零膨胀分别为 $2(1-2M/r)/r$ 与 $-2/r$。故 $0<r<2M$ 的球面为陷阱面，而 $r>2M$ 或 Minkowski 情形 $M=0$ 的球面非陷阱。二维 Minkowski 时空中 $T(x,t)=t$ 是柯西且可容许时间函数，并给出 $abs(t_q-t_p)$ 的零距离下界；常零函数不是时间函数。
]
