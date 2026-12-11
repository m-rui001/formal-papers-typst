== 整条直线、区间与周期盒上的 Sobolev 空间

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集。对 $1 <= p < infinity$，$W^(1,p)(Omega)$ 的元素由一个 $L^p$ 代表与一个弱梯度代表给出，高阶空间由迭代弱导数归纳定义。整条直线上的 $H^1(bb(R)) = W^(1,2)(bb(R))$ 有唯一的连续代表，记作 $tilde(u)$。

#theorem[整直线上的嵌入与 Agmon 不等式][
设 $u in H^1(bb(R))$。则对任意 $a < b$，
$ abs(tilde(u)(b) - tilde(u)(a)) <= sqrt(b - a) norm(u')_(L^2) $，
且对每个 $x in bb(R)$ 有尖锐的 Agmon 不等式
$ tilde(u)(x)^2 <= norm(u)_(L^2) norm(u')_(L^2) $，
于是 $ norm(tilde(u))_(L^infinity) <= frac(1, sqrt(2)) norm(u)_(H^1) $。
此外，当 $x -> plus.minus infinity$ 时 $tilde(u)(x) -> 0$。
]
#proof[基本定理 $tilde(u)(b) - tilde(u)(a) = integral_a^b u'(t) dif t$ 与 Cauchy–Schwarz 不等式给出两处界，$exp(-abs(x))$ 表明常数尖锐；衰减性由 $u, u' in L^2$ 得到。]

分部积分 $chevron.l u', v chevron.r = - chevron.l u, v' chevron.r$ 在 $H^1(bb(R))$ 上成立，$u in H^2(bb(R))$ 时有 $chevron.l u'', u chevron.r = - norm(u')_(L^2)^2$。把 $u mapsto -u''$ 看作 $L^2(bb(R))$ 上定义域为 $H^2(bb(R))$ 的无界算子，它是自伴、闭且非负的；对每个 $c > 0$，$u mapsto -u'' + c u$ 是 $H^2(bb(R))$ 到 $L^2(bb(R))$ 的同构，预解式范数不超过 $c^(-1)$。紧支势的乘法从 $H^1(bb(R))$ 到 $L^2(bb(R))$ 是紧算子。常系数算子 $u mapsto u'' - c u$ 在 $c > 0$ 时是同构，在 $c = 0$ 时不再满射；若有界连续势 $a$ 在正负无穷处趋于 $c > 0$，则 $u mapsto u'' - a u$ 是指标为零的 Fredholm 算子。

$H^1(bb(R))$ 是 Banach 代数：$norm(u v)_(H^1) <= sqrt(2) norm(u)_(H^1) norm(v)_(H^1)$。$W^(1,1)(bb(R))$ 中的函数有界连续，Young–Sobolev 卷积给出连续双线性算子 $W^(1,1)(bb(R)) times L^2(bb(R)) -> H^1(bb(R))$，范数不超过 $norm(K)_(W^(1,1)) norm(f)_(L^2)$。$H^2(bb(R))$ 上的拟线性散度算子 $u mapsto (u^2 u')'$ 光滑。

在有界区间 $(a, b)$ 上，$1 <= p < infinity$ 时值映射 $W^(1,p)(a,b) -> L^p(a,b)$ 是紧算子，遗忘最高阶弱导数的映射 $W^(k+1,p)(a,b) -> W^(k,p)(a,b)$ 亦然，并由此得到 Ehrling 型插值。$W^(2,p)(a,b)$ 的连续代表在 $(a,b)$ 上是 $C^1$ 的，但导数在内部点的跳跃会阻止一个连续函数属于 $W^(2,p)$。$W^(1,1)(a,b)$ 连续地嵌入有界变差函数空间。

#theorem[单端点 Wirtinger 不等式][
设 $a < b$，$u in H^1(a,b)$ 的连续代表满足 $u(a) = 0$。则
$ norm(u)_(L^2(a,b))^2 <= frac(4 (b-a)^2, pi^2) norm(u')_(L^2(a,b))^2 $，
常数是尖锐的，并由四分之一波 $phi(x) = sin(pi (x-a) / (2(b-a)))$ 达到。若去掉端点条件，常值函数使不等式失效。
]
#proof[由无奇点的 Riccati 型分部积分恒等式，选取使边界项消失的权函数即得不等式；等号情形由 $phi(a) = 0$ 与 $phi''$ 与 $phi$ 成比例验证。]

局部空间 $W^(k,p)_"loc"(U)$ 要求函数及其直到 $k$ 阶的弱导数在 $U$ 的每个紧子集上属于 $L^p$。局部绝对连续且导数局部可积的函数，其古典导数就是弱导数；$W^(1,p)_"loc"(bb(R))$ 中的连续函数局部绝对连续并满足基本定理。$W^(1,infinity)_"loc"$ 对乘积、取倒数、商与对数封闭。绝对值函数属于 $W^(1,infinity)_"loc"(bb(R))$ 但不属于 $W^(2,1)_"loc"(bb(R))$。

#theorem[叠加算子的链式法则][
设 $1 <= p < infinity$，$u_1, dots, u_r in W^(1,p)(Omega)$，$g : bb(R)^r -> bb(R)$ 为 $C^1$ 函数且导数一致有界。则 $x mapsto g(u_1(x), dots, u_r(x))$ 属于 $W^(1,p)(Omega)$，其弱梯度由逐点链式法则给出，并有一致的 $L^p$ 范数界。若 $g$ 只是局部 Lipschitz 的，只要 $u_1, dots, u_r$ 本质有界，同样的结论仍然成立。
]
#proof[先用导数有界情形的 Lipschitz 链式法则逼近，再取极限；局部 Lipschitz 情形在本质有界球上截断，并使用几乎处处的可微性。]

周期情形在边长为 $L$ 的 $d$ 维闭盒 $V_(d,L)$ 上展开。沿每个坐标方向平移 $L$ 不变的函数称为空间 $L$-周期的；减去空间平均即得零均值周期函数。$n$ 阶 Hilbert–Schmidt 能量 $H_(n,L)(u) = integral_(V_(d,L)) abs(nabla^n u)_("HS")^2$ 是周期 Sobolev 范数的齐次部分，并满足对数凸性 $H_(r,L)(u)^2 <= H_(r-1,L)(u) H_(r+1,L)(u)$。对零均值周期场有尖锐的 Poincaré–Wirtinger 不等式 $H_0(u) <= (2 pi)^(-2) H_1(u)$，高阶情形同理；在二维与三维中得到 $H^1$ 到 $L^6$ 的 Sobolev 嵌入，以及 Ladyzhenskaya 型、Agmon 型与 Gagliardo–Nirenberg 型插值；结合多指标 Leibniz 展开，后者给出温和的 Moser 型乘积、三次项与对流项估计。频率侧的格点计数与离散 Schur 判别法给出次临界乘积 $H^s times H^s -> H^(2s - d/2)$（$0 < s < d/2$）与超临界乘积 $H^s times H^r -> H^r$（$s > d/2$）。周期化的 Bessel 势核给出 Bessel–Sobolev 嵌入，Bony 仿积分解则给出周期 Kato–Ponce 不等式及其乘性变体。

#theorem[临界嵌入的失效][
在二维周期盒上存在光滑、零均值、无散的速度场族，使得其梯度的 $L^infinity$ 范数相对于二阶能量的平方根可以任意大。因此临界嵌入 $H^1(bb(T)^2) arrow.r.hook L^infinity(bb(T)^2)$ 即使限制在无散场上也不成立。
]
#proof[取有限三角流函数，叠加频率相近的模态；频率分离使 $L^infinity$ 范数增长，而正交性使二阶能量保持受控。]

各向异性环面 $bb(T)^d_L = product_i bb(R) / (L_i bb(Z))$ 上，周期梯度与周期散度由欧氏对应物下降得到。空间 $H("div")(bb(T)^d_L)$ 是 $L^2$ 向量场与 $L^2$ 标量场乘积中的闭子空间，由对光滑周期测试函数成立的弱 Green 恒等式定义；其元素由向量场分量唯一决定。

抛物情形考虑柱体 $Omega times (t_0, t_1)$ 上的能量空间 $V_2$，其范数为 $norm(u)_(L^(2,infinity)) + norm(D u)_(L^2)$。当几乎处处的切片属于 $W^(1,2)_0(Omega)$ 时，空间-时间 Gagliardo–Nirenberg 不等式给出 $norm(u)_(L^(q,r)) <= C_q norm(u)_(L^(2,infinity))^(1-alpha) norm(D u)_(L^(2, alpha r))^alpha$，并由此得到乘性型与加性型的抛物嵌入。

#theorem[抛物水平集估计][
设 $u$ 在柱体上具有有限 $V_2$ 范数，且截断 $u^k = max(u - k, 0)$ 满足 $V_2(u^k)^2 <= C norm(u^k)_(L^(q,r))^(2(1+kappa))$ 型估计。则 $u$ 本质有界，其本性上界由初值界、时间区间长度、$abs(Omega)$ 与常数 $C, kappa$ 的显式表达式控制；右端含两项时有相应的双项版本。
]
#proof[对截断函数应用 Chebyshev–Hölder 估计，得到水平集测度的递推不等式，再由 De Giorgi 迭代取极限。]

逐点 $L^p$-Picone 残差对 $1 < p$ 非负，且仅在 $X = -Y$ 时为零；结合散度分部积分恒等式，得到加权的 $L^2$、$L^p$ 与 $L^1$ 型 Hardy 不等式以及 CKN 不等式。在 $bb(R)^3$ 上，径向子空间由正交群平均逼近，Strauss 径向衰减引理给出它到 $L^p$（$2 < p < 6$）的紧嵌入。平面 KP-II 能量空间由紧支光滑势的三元组 $(partial_x g, partial_(x x) g, partial_y g)$ 的闭线性张成定义，Schwartz 势在其中稠密。超立方体上的张量积混合 $H^2$ 空间满足 Parseval 恒等式，并连续嵌入 $W^(1,infinity)$。
