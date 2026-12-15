== Kähler–Ricci 形式、Monge–Ampère 能量与 Hermitian–Einstein 度量

#definition[Kähler–Ricci 形式][
设 $M$ 为复维数 $n$ 的复流形，$J$ 为其复结构，$sigma$ 为 Kähler 形式。由
$ g_sigma(u,v) = sigma(u,J v) $
得到光滑 Riemann 度量，且 $J$ 关于 $g_sigma$ 平行。定义 Ricci 二形式
$ rho_sigma(u,v) = "Ric"(J u,v). $
其 de Rham 上同调类记为 $[rho_sigma] in H^2_"dR"(M, bb(R))$，而第一 Chern 类为
$ c_1(M) = frac(1, 2 pi) [rho_sigma]. $
沿双全纯映射拉回 $sigma$ 时，其 Ricci 形式与上同调类也随之拉回。
]

#theorem[Ricci 形式的闭性与自然性][
任一 Kähler 流形上，Ricci 二形式满足 $dif rho_sigma = 0$，且该形式与双全纯映射相容。
]
#proof[
关键在第二 Bianchi 恒等式。把 $g_sigma$ 的 Riemann 曲率用 $J$-不变性改写为 $rho_sigma$，再对第二 Bianchi 恒等式作迹收缩，即得闭性。双全纯映射同时保持 $g_sigma$、$J$ 与 Ricci 张量，故拉回相容；由此 $[rho_sigma]$ 与 $c_1(M)$ 得到良好定义。
]

#definition[Monge–Ampère 能量与竖直半正性][
设 $M$ 紧致无边，复维数为 $n$，$sigma$ 为闭的 $J$-不变实二形式，并令 $sigma_phi = sigma + i partial overline(partial) phi$。定义总 Monge–Ampère 体积与能量
$ V_sigma = frac(1,n!) integral_M sigma^n, quad E_sigma(phi) = frac(1,(n+1)!) sum_(j=0)^n integral_M phi sigma_phi^j and sigma^(n-j). $
相应的 Aubin 泛函记为 $I_sigma,J_sigma$，其中
$ I_sigma(phi,psi) = frac(1,n!) integral_M (phi-psi)(sigma_psi^n - sigma_phi^n). $
称子集 $C subset C^infinity(M,bb(R))$ 关于 $sigma$ 竖直半正，若当 $n>=1$ 时对 $v,phi_1,dots,phi_(n-1) in C$ 有
$ - integral_M v (i partial overline(partial) v) and sigma_(phi_1) and dots and sigma_(phi_(n-1)) >= 0, $
而在 $n=0$ 时条件自动成立。
]

由楔积展开直接得到 $E_sigma(0)=0$、$I_sigma(phi,psi)=I_sigma(psi,phi)$ 以及 $J_sigma(phi,psi)+J_sigma(psi,phi)=I_sigma(phi,psi)$；当 $sigma$ 闭时，常数平移满足 $E_sigma(phi+c)=E_sigma(phi)+c V_sigma$。

#definition[Chern 联络与 Hermitian–Einstein 度量][
设 $V -> M$ 为全纯向量丛，$h$ 为 $J$-不变的光滑 Hermitian 度量。Kähler 形式 $sigma$ 在切空间上诱导 Hermitian 内积，并给出收缩 $Lambda_sigma$。$V$ 上的复联络 $nabla$ 若与 $h$ 相容，且其 $(0,1)$ 部分等于全纯结构确定的 $overline(partial)$-算子，则称为 $(V,h)$ 的 Chern 联络；这也是复联络成为 Chern 联络的等价条件。若存在常数 $gamma$ 使
$ i Lambda_sigma F_nabla = gamma "id"_V, $
则称 $h$ 为因子 $gamma$ 的 Hermitian–Einstein 度量；若 $V$ 上存在这样的 $h$ 与 $gamma$，则称 $V$ 允许 Hermitian–Einstein 度量。
]

对闭且 $J$-不变的 $sigma$，在有序对 $(t,phi) in bb(R) times C^infinity(M,bb(R))$ 上定义阿基米德 Deligne–Bott–Chern 对称 $(n+1)$-多线性配对。其求值公式表明，当首槽取 $(0,v)$ 时，配对归结为相应的 $j=0$ 积分。

#theorem[Deligne 配对的桥接与余循环律][
设 $sigma$ 闭且 $J$-不变，则上述配对对称，其定义的能量与 Monge–Ampère 能量 $E_sigma$ 一致。对任意光滑函数 $phi,psi,v$，有精确余循环恒等式
$ E_sigma(phi)-E_sigma(psi)=E_(sigma_psi)(phi-psi) $
以及方向导数公式
$ frac(d, d t) E_sigma(phi+t v) |_(t=0) = frac(1,n!) integral_M v sigma_phi^n. $
]
#proof[
由配对在首槽取 $(0,v)$ 的求值公式，首项为积分 $frac(1,n!) integral_M v sigma_phi^n$，其余项按对称性重组后给出 $E_sigma$，从而得到桥接。对 $t mapsto phi+t v$ 逐项求导，得方向导数公式；再沿从 $psi$ 到 $phi$ 的线段积分一阶导数，即得余循环恒等式。
]

#theorem[Aubin 不等式与能量的凹性][
在竖直半正子集 $C$ 上，$I_sigma$ 非负，且满足精确的 Aubin 不等式
$ frac(1,n+1) I_sigma(phi,psi) <= J_sigma(phi,psi) <= frac(n,n+1) I_sigma(phi,psi). $
若 $C$ 还是凸集，则 $E_sigma$ 在 $C$ 上凹。当 $n<=1$ 时，全体光滑函数都关于任意 $sigma$ 竖直半正。
]
#proof[
沿线段 $phi_t=(1-t)phi+t psi$ 考察 $E_sigma$。竖直半正性恰使其二阶导数非正，故能量凹。一阶导数沿线段单调，比较端点并结合 $I_sigma,J_sigma$ 的定义，即得非负性与两边 Aubin 界。当 $n<=1$ 时，分部积分中剩余项消失，故竖直半正条件自动满足。
]

最后以黎曼球面 $hat(bb(C))$ 为例：Fubini–Study 形式是 Kähler 形式，具有严格正的总 Monge–Ampère 体积，且其能量在全体光滑函数上凹；其相反数虽闭且 $J$-不变，却不满足驯顺条件，因而不是 Kähler 形式。
