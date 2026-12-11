== 无界算子代数的一致拓扑与算子代数中的 M-理想

设 $cal(D)$ 为复内积空间。$cal(D)$ 上的一个 $O^*$-代数是指 $op("End")(cal(D))$ 的一个含单位元的 $bb(C)$-子代数 $cal(A)$，并且对每个 $a in cal(A)$，它含有唯一满足
$ chevron.l a phi thin psi chevron.r = chevron.l phi, a^* psi chevron.r quad (phi, psi in cal(D)) $
的元素 $a^*$，称为 $a$ 的形式伴随。形式伴随由内积唯一确定：两个元素若对一切 $phi, psi$ 给出相同的内积，则必相等；而 $a$ 自伴当且仅当 $chevron.l a phi thin phi chevron.r$ 对一切 $phi in cal(D)$ 为实数。

记 $cal(A)_h$ 为自伴元素所成的实子空间。集合
$ cal(A)_+ = lr(\{ a in cal(A)_h | chevron.l a phi thin phi chevron.r >= 0 "对一切" phi in cal(D) \}) $
是 $cal(A)_h$ 中的尖锥，称为 $cal(A)$ 的正锥，并且对每个 $a in cal(A)$ 都有 $a^* a in cal(A)_+$。

对每个 $a in cal(A)$，映射 $phi |-> norm(a phi)$ 是 $cal(D)$ 上的半范数，由这族半范数生成的拓扑称为图拓扑 $t_(cal(A))$。子集 $M subset cal(D)$ 在图拓扑中有界，当且仅当对每个 $a in cal(A)$，$phi |-> norm(a phi)$ 在 $M$ 上有界。对这样的 $M$ 令
$ p_M (a) = sup_(phi, psi in M) abs(chevron.l a phi thin psi chevron.r) ， $
则 $p_M$ 是 $cal(A)$ 上的半范数；由全体 $p_M$ 生成的拓扑称为一致拓扑 $tau_(cal(D))$。把双线性型换成二次型 $sup_(phi in M) abs(chevron.l a phi thin phi chevron.r)$ 得到同一拓扑，这由极化恒等式得到。

#theorem[正锥的正规性][
在 $cal(A)_h$ 上赋予一致拓扑的诱导拓扑，则正锥 $cal(A)_+$ 是半范数正规的；并且每个连续的实线性泛函 $L$ 都可写成 $L = L_1 - L_2$，其中 $L_1, L_2$ 连续且在 $cal(A)_+$ 上非负。
]

称 $cal(A)$ 可数对合生成，如果它由一个可数子集在对合运算与数乘下生成；此时其自伴部分由一个可数序列在 $bb(R)$ 上张成。对每个 $a in cal(A)$，记 $cal(A)_a$ 为由 $a$ 确定的有界型子空间。

#theorem[一致拓扑的刻画][
设 $cal(A)$ 为可数对合生成的 $O^*$-代数。则一致拓扑 $tau_(cal(D))$ 与 $cal(A)$ 上最细的局部凸向量空间拓扑相同，当且仅当对每个 $a in cal(A)$，子空间 $cal(A)_a$ 在 $bb(C)$ 上有限维。
]
#proof[必要性不需要可数生成：若一致拓扑已是最细的局部凸拓扑，则每个 $cal(A)_a$ 必为有限维。充分性则利用自伴部分的可数张成，由有界型子空间的有限性逐个控制一致半范数。]

#example[端例][
$bb(C)$ 上的全体线性自同态构成一个可数对合生成的 $O^*$-代数，其正锥含 $1$ 而不含 $-1$，并满足上述刻画。反之，在 $ell^2(bb(N))$ 上由坐标投影生成的可数对合生成 $O^*$-代数中，$cal(A)_1$ 是无限维的，故其一致拓扑严格粗于最细局部凸拓扑。
]

现在设 $C$ 为含单位元的复 $C^*$-代数，$A subset C$ 为含单位元的子代数。其双对偶 $A^(**)$ 上有两种 Arens 乘积。

#theorem[Arens 正则性与包络嵌入][
第一种与第二种 Arens 乘积在 $A^(**)$ 上相同。固定 $u in A^(**)$ 时，右乘 $v |-> u v$ 对右因子弱 $sigma(A^(**), A^*)$ 连续；若网 $(u_i)$ 在 $A^(**)$ 中弱星收敛，则对每个 $b in A$，$(u_i b)$ 弱星收敛。此外存在等距线性嵌入 $A^(**) arrow.r.hook C^(**)$，它与标准的双对偶包含相容，把 $A$ 的单位元送到 $C^(**)$ 的单位元，并把 Arens 乘积对应为包络 von Neumann 代数中的算子乘积。
]

#proposition[对偶 L-投影的中心幂等元实现][
设 $Q_0$ 为对偶空间 $A^*$ 上的 L-投影，则其对偶 $M$-投影在 $A^(**)$ 上的作用，恰为某个中心幂等元的左 Arens 乘法与右 Arens 乘法。
]

最后考虑 M-理想的刻画。

#theorem[Effros–Ruan 定理][
设 $J$ 为 $A$ 的不含单位元的子代数。则 $J$ 是 $A$ 的 M-理想，当且仅当 $J$ 是 $A$ 的范数闭双边理想并且具有压缩的双边近似单位。对 $bb(C)$-线性子空间 $J$ 也有同样的刻画。
]

#example[压缩性不可去][
$2 times 2$ 对角代数有真而非平凡的 M-理想。另一方面，含单位元的算子代数中的闭双边理想可以有界的双边近似单位却不是 M-理想，也可以有压缩的左近似单位而既无右近似单位也不是 M-理想。
]
