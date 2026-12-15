== 一阶优化：光滑性、近端与块坐标

#definition[广义光滑性][
设 $E$ 为实希尔伯特空间，$f:E -> bb(R)$。若 $f$ 凸且 Fréchet 可微，并存在非负非减模 $ell$，使得对任意 $x,y$ 有
$ norm(op("grad") f(x) - op("grad") f(y)) <= ell(M_(x,y)) norm(x-y), $
其中 $M_(x,y)$ 是连接 $x,y$ 的线段上 $norm(op("grad") f)$ 的上确界，则称 $f$ 为广义 $ell$-光滑；取 $ell(s)=L_0+L_1 s$ 得 $(L_0,L_1)$-光滑，取 $ell equiv L$ 得 $L$-光滑。
]

对有限和 $F=n^(-1) sum_(i=1)^n f_i$，若各 $f_i$ 可微且
$ n^(-1) sum_(i=1)^n norm(op("grad") f_i(x)-op("grad") f_i(y))^2 <= L^2 norm(x-y)^2, $
则称该族为 $L$-平均光滑；它弱于逐分量 $L$-光滑，却足以控制随机方差。

#theorem[下降界][
设 $f$ 为 $L$-光滑，则对任意 $x,y$，
$ f(y) <= f(x) + lr(chevron.l op("grad") f(x), y-x chevron.r) + frac(L,2) norm(y-x)^2. $
若 $f$ 为 $(L_0,L_1)$-光滑且 $L_0,L_1>0$，则
$ f(z)-f(y)-lr(chevron.l op("grad") f(y), z-y chevron.r) <= frac(L_0+L_1 norm(op("grad") f(y)), L_1^2) (exp(L_1 norm(z-y))-1-L_1 norm(z-y)). $
沿安全步长 $y^+=y-frac(1,4(L_0+L_1 norm(op("grad") f(y)))) op("grad") f(y)$，目标值严格下降。
]

#proof[
沿连接 $x,y$ 的线段对 $t$ 从 $0$ 到 $1$ 积分，并用梯度的 Lipschitz 性即得第一式。第二式沿线段积分，结合 $(L_0,L_1)$-光滑模的 Grönwall 估计；安全步长代入二次下界即可。
]

给定在 $y$ 处可微的凸函数 $Phi$、对偶向量 $v$、权重 $alpha>0$ 与锚点 $y$，令
$ D_Phi(x,y)=Phi(x)-Phi(y)-lr(chevron.l Phi'(y), x-y chevron.r), quad T(x)=v(x)+alpha D_Phi(x,y). $

#theorem[Bregman 三点不等式][
若 $Phi$ 为可微凸函数，$x_+$ 在凸集 $X$ 上最小化 $T$，则对任意 $x in X$ 有
$ v(x_+ - x) <= alpha (D_Phi(x,y) - D_Phi(x,x_+) - D_Phi(x_+,y)). $
若 $Phi$ 强凸且 $alpha>0$，极小点唯一，近端算子关于 $(v,y)$ 连续且 Lipschitz 稳定。
]

其证明由极小点的变分不等式与 Bregman 散度的三点恒等式重排得到。设 $F$ 定义在有限乘积 $product_(i=1)^k C_i$ 上。固定其余块时若 $x_i$ 最小化 $F$，称 $x$ 在第 $i$ 块极小；逐块循环更新称为循环块坐标下降，极大情形类似。

#theorem[块坐标收敛][
若各 $C_i$ 为非空紧凸集，$F$ 凸且 Fréchet 可微，则循环块坐标下降序列的任意聚点是全局极小点。对非凸块上升，若 $F$ 在乘积集上连续，且聚点 $x^*$ 处前 $k-1$ 个块有唯一块极大点，则 $x^*$ 是坐标极大点。
]

复合目标 $F=f+psi$ 中 $f$ 为 $L$-光滑时，加速近端迭代为
$ x_(k+1)=op("prox")_(gamma psi)(y_k-gamma op("grad") f(y_k)), quad y_(k+1)=x_(k+1)+frac(t_k-1,t_(k+1))(x_(k+1)-x_k), $
其中 $t_0=1$，$t_k>=1$，$t_(k+1)^2-t_(k+1)<=t_k^2$。

#theorem[加速近端速率][
对任意 $z$ 属于 $psi$ 的有限定义域以及 $k>=1$，有
$ F(x_k)-F(z) <= frac(2 norm(x_0-z)^2, gamma (k+1)^2). $
若 $x^*$ 为极小点，则还有
$ F(x_k)-F(x^*) <= frac(norm(x_0-x^*)^2, 2 gamma t_(k-1)^2). $
取 $t_k=(k+a)/a$ 且 $a>=2$ 时，后者化为 $a^2 norm(x_0-x^*)^2/(2 gamma (k+a)^2)$。
]

对有限和 $F=n^(-1) sum_(i=1)^n f_i$，在 $L$-平均光滑且 $F(x_0)-f_"min"<=Delta$ 时，SPIDER 以批量与轮长 $ceil(sqrt(n))$、步长 $(2L)^(-1)$ 递归估计梯度，并存在输出 $hat x$ 使
$ bb(E) norm(op("grad") F(hat x))^2 <= epsilon.alt^2, $
且分量梯度查询总数不超过 $9 n + frac(20 sqrt(n) L Delta, epsilon.alt^2)$。

这些界彼此衔接。Adam 在可容许参数 $alpha>0$、$beta_1,beta_2 in[0,1)$、$epsilon.alt>0$ 下用偏差修正矩 $hat m_t=m_t/(1-beta_1^t)$、$hat v_t=v_t/(1-beta_2^t)$ 更新，满足 $abs(Delta theta_t)<=alpha abs(hat m_t)/epsilon.alt$；当 $beta_1=beta_2$ 时 $(hat m_t)^2<=hat v_t$，故单步位移小于 $alpha$。自适应幂步长 $eta_t=min(M^(-1),M^(-(1-alpha))(sum_(i=0)^t a_i)^(-alpha))$ 的加权和由分数幂累积和与 Young 不等式控制。有限记忆 Broyden 两环递归精确等于 Broyden 矩阵乘积；BFGS 势 $op("tr")B-log op("det")B>=n$ 的单调性给全局收敛，Dennis–Moré 条件给超线性收敛；Barzilai–Borwein 长短步长满足谱括号 $1/L<=alpha_s<=alpha_l<=1/mu$，在 $L<2mu$ 时给出 Q-线性收敛。KL 框架下两步下降序列的平方步长可和，连续聚点满足极限次微分包含 $0$；几乎平均算子与度量次正则残差给出 R-线性收敛；强凸两块交替最小化则以几何速率收敛。例如对 $f(x)=frac(1,2) norm(x)^2$，下降界取等且 $L=1$。
