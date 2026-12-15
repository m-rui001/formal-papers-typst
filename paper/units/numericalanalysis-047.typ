== 连续模量与 Peetre $K_2$-泛函

本节在单位区间 $I=[0,1]$ 与单位正方形 $I^2$ 上讨论连续函数的二阶连续模量及 Peetre $K_2$-泛函，并以连续模量控制后者。记 $C(I)$、$C(I^2)$ 为相应的一致范数空间，$C^2$ 表示二阶连续可微函数空间。

#definition[连续模量][
设 $f in C(I^2)$，$delta_1,delta_2,delta >= 0$。定义箱模量与欧氏模量
$ omega(f;delta_1,delta_2)=op("sup") lr(\{ abs(f(p)-f(q)) | p,q in I^2, abs(p_1-q_1)<=delta_1, abs(p_2-q_2)<=delta_2 \}), $
$ omega(f;delta)=op("sup") lr(\{ abs(f(p)-f(q)) | p,q in I^2, norm(p-q)<=delta \}), $
以及关于第一变量的部分模量
$ omega^1(f;delta_1)=op("sup") lr(\{ abs(f(x_1,y)-f(x_2,y)) | abs(x_1-x_2)<=delta_1, y in I \}). $
以下上确界均与 $0$ 合并，空集时取 $0$。当 $f in C(I)$ 时，其二阶连续模量定义为
$ omega_2(f;delta)=op("sup") abs(f(x+2h)-2f(x+h)+f(x)), $
其中 $h>0$、$h<=delta$，且 $x,x+h,x+2h in I$。对 $f in C(I^2)$，将 $h$ 换成步向量并对正方形内的二阶差分取上确界，得到二维二阶连续模量 $omega_2(f;delta)$。
]

#definition[Peetre $K_2$-泛函][
对 $f in C(I)$ 与 $delta >= 0$，令
$ K_2(f,delta)=op("inf") lr(\{ norm(f-g)_(C(I)) + delta norm(g'')_(C(I)) | g in C^2(I) \}). $
对 $f in C(I^2)$，令
$ K_2(f,delta)=op("inf") lr(\{ norm(f-g)_(C(I^2)) + delta norm(g)_(C^2(I^2)) | g in C^2(I^2) \}), $
其中
$ norm(g)_(C^2(I^2)) = sum_(i+j <= 2) norm(partial_x^i partial_y^j g)_(C(I^2)). $
光滑函数均限制于相应的区间或正方形。显然 $K_2(f,delta)>=0$，且它关于 $delta$ 单调不减。
]

#theorem[连续模量的基本估计][
设 $f in C(I^2)$，$p,q in I^2$，$delta_1,delta_2>0$。则
$ abs(f(p)-f(q)) <= lr((1+abs(p_1-q_1)/delta_1)) lr((1+abs(p_2-q_2)/delta_2)) omega(f;delta_1,delta_2). $
对 $lambda_1,lambda_2 >= 0$，有
$ omega(f;lambda_1 delta_1,lambda_2 delta_2) <= (1+lambda_1)(1+lambda_2) omega(f;delta_1,delta_2). $
当 $norm(p-q)<=delta$ 时 $abs(f(p)-f(q))<=omega(f;delta)$；并且
$ abs(f(t,s)-f(x,s)) <= lr((1+abs(t-x)/delta_1)) omega^1(f;delta_1). $
对二阶连续模量，减去任一仿射函数不改变其值；在区间上它关于反射 $x |-> 1-x$ 不变，且对 $lambda >= 0$、$delta>0$ 满足
$ omega_2(f;lambda delta) <= (1+lambda)^2 omega_2(f;delta); $
当 $lambda=m in NN$ 时右侧可精确取为 $m^2$。此外 $0<=omega_2(f;delta)<=4 norm(f)_(C)$，且 $lim_(delta -> 0) omega_2(f;delta)=0$。
]

#proof[
对一阶模量，用中间分点把 $p$ 到 $q$ 的坐标增量分成不超过给定尺度的若干步，每一步的变差由模量定义控制，累加后即得两个因子；缩放界由细分区间并重复此估计得到。对二阶模量，仿射函数的二阶差分为零，反射只是重新排列区间内的增量，尺度估计则来自二阶差分在细分下的可加性及凸性计数。最后，$f$ 的一致连续性保证所有充分小的二阶差分同时受控，从而模量在原点趋于零。
]

#theorem[一维 Taylor 余项与 DeVore–Lorentz 上界][
对 $g in C^2(I)$ 及 $x,t in I$，有
$ abs(g(t)-g(x)-g'(x)(t-x)) <= 1/2 norm(g'')_(C(I)) abs(t-x)^2. $
对任意 $f in C(I)$ 与 $delta >= 0$，则
$ K_2(f,delta) <= 27 omega_2(f;sqrt(delta)), quad K_2(f,0)=0. $
]

#proof[
Taylor 余项由对 $g'$ 积分两次直接得到。为估计 $K_2$，先把 $f$ 作保持二阶差分的 Hestenes 边界反射并延拓到整个实轴，再取两次迭代的 Steklov 平均作为光滑逼近。该平均的二阶导数可写成二阶差分的平均，因此逼近误差与 $delta$ 乘二阶导数范数都能由 $omega_2$ 控制；将平滑步长取为 $sqrt(delta)$ 的数量级即得常数 $27$。当 $delta=0$ 时，二阶连续可微函数在 $C(I)$ 中稠密，故下确界为零。这也解释了函数 $t$ 的二阶模量为零，而 $t^2$ 在尺度 $1/4$ 处具有严格正模量。
]

在二维情形，二阶 Taylor 余项受 $norm(g)_(C^2(I^2))$ 与步长平方的常数倍控制；结合局部 Peano 估计，余项在步长趋于零时为 $o(norm(p-q)^2)$。为处理边界，沿四条边依次作保持二阶差分的一维奇反射。

#proposition[Hestenes 边界反射][
对任意 $f in C(I^2)$，上述逐边反射给出连续延拓 $F in C(RR^2)$，使 $F=f$ 于 $I^2$，且
$ norm(F)_(C(RR^2)) <= 169 norm(f)_(C(I^2)). $
在 $I^2$ 的 $h$-邻域（$0<h<=1/8$）上，$F$ 的联合二阶差分受 $omega_2(f;dot.op)$ 的一绝对倍数控制。
]

#proof[
先对一个坐标反射，再对另一坐标反射；一维构造保证二阶中心差分跨过边界时连续，边界与角点处的值也彼此相容，故所得 $F$ 全局连续并在 $I^2$ 上与 $f$ 重合。远离正方形的区域按反射链逐层估计，至多累乘得到常数 $169$；联合二阶差分则按反射层数相加，并由 $f$ 在 $I^2$ 上的二阶模量控制。
]

记步长为 $h>0$ 的一维 Steklov 平均为
$ S_h phi(x) = 1/h integral_(x-h/2)^(x+h/2) phi(u) dif u, $
二维时取张量积并迭代两次。此类平均将二阶偏导数表示为相应二阶差分的平均，因而可直接应用连续模量估计。

#theorem[二维 $K_2$-泛函上界][
对任意 $f in C(I^2)$，有 $K_2(f,0)=0$。存在绝对常数 $C>0$，使对一切 $delta >= 0$，
$ K_2(f,delta) <= C lr( omega_2(f;sqrt(delta)) + op("min")(1,delta) norm(f)_(C(I^2)) ). $
此外，对每个 $delta>0$，可选取仿射函数 $L(x,y)=a x+b y+c$，使上界中不再出现 $norm(f)_(C(I^2))$ 项，而仅出现 $omega_2(f-L;sqrt(delta))$ 的普适常数倍。
]

#proof[
用 Hestenes 延拓把 $f$ 延至平面，再作两次迭代的张量积 Steklov 平均得到光滑函数 $g_h$。由二阶导数的差分表示，逼近误差和 $delta norm(g_h)_(C^2(I^2))$ 分别受 $omega_2(f;h)$ 及与 $h$ 有关的范数项控制；选择 $h$ 与 $sqrt(delta)$ 同阶，并用 $g=0$ 给出的平凡界处理大尺度，即得 Butzer–Berens 型估计。最后，将适当仿射函数从 $f$ 与逼近函数中同时减去，可消去整体范数项，留下仅由二阶模量控制的部分。零函数及 $x^2$ 在尺度 $1/4$ 处的行为表明这些界并非恒等平凡。
]
