== 量子包络代数 $U_q(frak("gl")_2)$、FRT 呈示与 $U_q(frak("sl")_2)$

#definition[量子包络代数及其 Hopf 结构][设 $bb(k)$ 为域，$q in bb(k)$。代数 $U_q(frak("gl")_2)$ 由 $E,F,K_1,K_1^{-1},K_2,K_2^{-1}$ 生成，满足
$ K_i thin K_i^{-1}=K_i^{-1} thin K_i=1,quad K_1 thin K_2=K_2 thin K_1, $
$ K_1 thin E=q thin E thin K_1,quad K_1 thin F=q^{-1} thin F thin K_1,quad K_2 thin E=q^{-1} thin E thin K_2,quad K_2 thin F=q thin F thin K_2, $
$ E thin F-F thin E=frac(K_1 thin K_2^{-1}-K_1^{-1} thin K_2,q-q^{-1}). $
记
$ Omega_1=K_1 thin K_2,quad Omega_2=F thin E+frac(q thin K_1 thin K_2^{-1}+q^{-1} thin K_1^{-1} thin K_2,(q-q^{-1})^2). $
中心商
$ overline(U)_q=U_q(frak("gl")_2)/lr(chevron.l K_1 thin K_2-1 chevron.r) $
中 $K_2=K_1^{-1}$；由 $E,F,K_1 thin K_2^{-1},K_1^{-1} thin K_2$ 生成的子代数给出量子 $frak("sl")_2$。其 Hopf 映射定义为
$ Delta(E)=E times.o 1+K_1 thin K_2^{-1} times.o E,quad Delta(F)=F times.o K_1^{-1} thin K_2+1 times.o F,quad Delta(K_i)=K_i times.o K_i, $
$ epsilon(E)=epsilon(F)=0,quad epsilon(K_i)=epsilon(K_i^{-1})=1, $
$ S(E)=-K_1^{-1} thin K_2 thin E,quad S(F)=-F thin K_1 thin K_2^{-1},quad S(K_i)=K_i^{-1}. $
]

该呈示具有泛性质：满足定义关系的六元组唯一诱导代数同态，同态由 $E,F,K_1,K_2$ 上的值决定，代数归纳将验证归约到生成元及加法、乘法。符号特征把 $E,F$ 送到 $0$，把 $K_i,K_i^{-1}$ 送到 $-1$，故代数对任意参数非平凡。当 $q != 0$ 且 $q-q^{-1} != 0$ 时，基本二维表示由 $E arrow.r E_(0 1)$、$F arrow.r E_(1 0)$、$K_1 arrow.r op("diag")(q,1)$、$K_2 arrow.r op("diag")(1,q)$ 给出。

#definition[张量腿、XXZ 矩阵与 FRT 呈示][对非交换代数 $A$ 上的二阶矩阵 $M$，以 $M_1=M times.o I_2$、$M_2=I_2 times.o M$ 表示第一、第二张量腿，并令 $P$ 为换位矩阵。总迹定义为
$ op("tr")_(12)(N)=sum_p N_(p p). $
三腿嵌入及分块重排与矩阵乘法相容。常参数矩阵及其 Hecke 生成元为
$ R(q)=mat(delim: "(", q,0,0,0; 0,1,0,q-q^{-1}; 0,0,1,0; 0,0,0,q),quad U(q)=P thin R(q)-q thin I_4, $
并令 $R_(21)=P thin R(q) thin P$。带谱参数的 XXZ 矩阵为
$ R(u)=mat(delim: "(", u thin q-u^{-1} thin q^{-1},0,0,q-q^{-1}; 0,u-u^{-1},0,0; 0,0,u-u^{-1},0; q-q^{-1},0,0,u thin q-u^{-1} thin q^{-1}), $
而非对称形式为
$ R^("ns")(u)=u thin R(q)-u^{-1} thin (R(q)^{-1})_(21). $
FRT 代数 $cal(F)_q$ 由上三角矩阵 $cal(L)^+$ 与下三角矩阵 $cal(L)^-$ 的六个非零位置生成：
$ cal(L)^+=mat(delim: "(", l_(11)^+,l_(12)^+;0,l_(22)^+),quad cal(L)^-=mat(delim: "(", l_(11)^-,0;l_(21)^-,l_(22)^-). $
其对角元互为逆元，并满足 $R(q) thin A_1 thin B_2=B_2 thin A_1 thin R(q)$，其中 $(A,B)$ 分别取三种正负组合。RTT 关系对环同态与张量积封闭。其余乘积由矩阵张量乘法给出，余单位满足 $epsilon(cal(L)^plus.minus)=I_2$，反自同态满足 $S(cal(L)^plus.minus)=(cal(L)^plus.minus)^{-1}$。
]

标准同态 $Psi:cal(F)_q -> U_q(frak("gl")_2)$ 由
$ Psi(cal(L)^+)=mat(delim: "(", K_1,(q-q^{-1}) thin K_1 thin F;0,K_2),quad Psi(cal(L)^-)=mat(delim: "(", K_1^{-1},0;-(q-q^{-1}) thin E thin K_1^{-1},K_2^{-1}) $
给出。当 $q != 0$ 且 $q-q^{-1} != 0$ 时，反向映射定义为
$ Phi(E)=-frac(l_(21)^- thin l_(11)^+,q-q^{-1}),quad Phi(F)=frac(l_(11)^- thin l_(12)^+,q-q^{-1}), $
$ Phi(K_1)=l_(11)^+,quad Phi(K_1^{-1})=l_(11)^-,quad Phi(K_2)=l_(22)^+,quad Phi(K_2^{-1})=l_(22)^-. $
以总迹定义
$ D_1=op("tr")_(12)(U_(12) thin Psi(cal(L)^+)_1 thin Psi(cal(L)^+)_2),quad D_2=op("tr")_(12)(U_(12) thin Psi(cal(L)^+)_1 thin Psi(cal(L)^-)_2). $

#definition[$U_q(frak("sl")_2)$ 的两种呈示][Chevalley 型代数 $U_q^("chev")(frak("sl")_2)$ 由 $E,F,K,K^{-1}$ 生成，满足
$ K thin K^{-1}=K^{-1} thin K=1,quad K thin E=q^2 thin E thin K,quad K thin F=q^{-2} thin F thin K, $
$ E thin F-F thin E=frac(K-K^{-1},q-q^{-1}). $
equitable 呈示 $U_q^("eq")(frak("sl")_2)$ 由 $X,X^{-1},Y,Z$ 生成，满足
$ frac(q thin X thin Y-q^{-1} thin Y thin X,q-q^{-1})=1 $
及其循环置换。由 $Y,Z$ 生成的非齐次 Borel 代数记为 $cal(B)_q$；去掉 $X^{-1}$ 所得的二次型 $U_q^("quad")(frak("sl")_2)$ 具有三阶循环自同构 $X arrow.r Y$、$Y arrow.r Z$、$Z arrow.r X$。两种 Casimir 元为
$ Omega_c=F thin E+frac(q thin K+q^{-1} thin K^{-1},(q-q^{-1})^2),quad Omega_e=q thin X+q^{-1} thin Y+q thin Z-q thin X thin Y thin Z. $
Chevalley 型代数上的 Hopf 映射由
$ Delta(E)=E times.o 1+K times.o E,quad Delta(F)=F times.o K^{-1}+1 times.o F,quad Delta(K)=K times.o K, $
$ epsilon(E)=epsilon(F)=0,quad epsilon(K)=epsilon(K^{-1})=1,quad S(E)=-K^{-1} thin E,quad S(F)=-F thin K,quad S(K)=K^{-1} $
确定。
]

两种呈示均由生成元关系的泛性质刻画，同态分别由 $E,F,K$ 或 $X,Y,Z$ 上的值唯一确定。

#theorem[R 矩阵、FRT 与 Hopf 结构][常参数矩阵满足 Yang–Baxter 方程
$ R_(12) thin R_(13) thin R_(23)=R_(23) thin R_(13) thin R_(12), $
当 $q,u,v$ 均非零时还有
$ R_(12)(u/v) thin R_(13)(u) thin R_(23)(v)=R_(23)(v) thin R_(13)(u) thin R_(12)(u/v). $
当 $q != 0$ 时，
$ U^2=-(q+q^{-1}) thin U,quad U_(12) thin U_(23) thin U_(12)=U_(12); $
若 $u,v$ 有非零平方根，则 $R^("ns")(u/v)$ 与 $R(u/v)$ 对角相似。若 $q != 0$ 且 $q-q^{-1} != 0$，则 $Psi$ 与 $Phi$ 互逆，并给出 $cal(F)_q$ 与 $U_q(frak("gl")_2)$ 的 Hopf 代数同构。元素 $Omega_1,Omega_2$ 均为中心元，且
$ Omega_2=E thin F+frac(q^{-1} thin K_1 thin K_2^{-1}+q thin K_1^{-1} thin K_2,(q-q^{-1})^2). $
量子行列式满足
$ D_1=-(q+q^{-1}) thin Omega_1,quad D_2=-(q-q^{-1})^2 thin Omega_2, $
其中第二个等式在上述非退化条件下成立。此外，$l_(11)^+ thin l_(22)^+$ 是中心可逆元，逆元为 $l_(11)^- thin l_(22)^-$；相应商代数继承 Hopf 结构，并同构于 $overline(U)_q$。

另一方面，上述映射使 $U_q(frak("gl")_2)$ 成为 Hopf 代数，且
$ S^2(x)=K_1^{-1} thin K_2 thin x thin K_1 thin K_2^{-1},quad S^{-1}(x)=K_1 thin K_2^{-1} thin S(x) thin K_1^{-1} thin K_2. $
理想 $lr(chevron.l K_1 thin K_2-1 chevron.r)$ 是 Hopf 理想。Chevalley 型代数具有 Hopf 结构并满足 $S^2(x)=K^{-1} thin x thin K$；映射 $E,F,K arrow.r E,F,K_1 thin K_2^{-1}$ 给出到 $U_q(frak("gl")_2)$ 及其中心商的 Hopf 单射。在复数域上，该中心商同构于由两份 $U_q(frak("sl")_2)$ 构成的交叉积，每元唯一写成 $a+b thin K_1$。若 $q-q^{-1} != 0$，equitable 与 Chevalley 呈示 Hopf 同构，且 $S^2(x)=X^{-1} thin x thin X$；在此同构下
$ Omega_e arrow.r (q-q^{-1})^2 thin Omega_c. $
元素 $Omega_c,Omega_e$ 均为中心元，非齐次 Borel 子代数及其在各模型中的像均为右余理想；二次型的循环自同构固定 $Omega_e$。
]

#proof[矩阵恒等式可按有限个指标逐项展开，谱参数情形与 Hecke 关系同理由矩阵乘法验证，对角相似则由所选平方根给出。FRT 的两个方向由泛性质构造，互逆性只需在生成元上检查；量子行列式展开总迹后分别化为 $Omega_1$ 与 $Omega_2$，中心性归结为与生成元交换。Hopf 公理及反自同态平方公式先在生成元上验证，再由代数归纳推广；中心商的 Hopf 结构由 Hopf 理想下降，交叉积同构由两个方向的互逆同态给出。equitable 与 Chevalley 之间的同构同样由泛性质构造，Casimir 的对应及 Borel 子代数的右余理想性质均可在生成元上检查。]

#example[有限维阶梯表示][设 $q != 0$、$q-q^{-1} != 0$，$m in bb(N)$。在基 $v_0,dots,v_m$ 上令
$ X_(i j)=delta_(i j) thin q^(m-2i),quad Y_(i j)=cases(q^(2i-m) & i=j, q^m-q^(2j-m) & i=j+1, 0 & "其余"). $
第三个生成元的矩阵由
$ q thin Z thin X-q^{-1} thin X thin Z=q-q^{-1} $
唯一确定。这些矩阵给出 $(m+1)$ 维 equitable 表示，低维情形与通常的阶梯表示一致。特别地，在 $bb(C)$ 上取 $q=2$ 时 $Omega_e$ 非零，故 equitable 代数非平凡。]
