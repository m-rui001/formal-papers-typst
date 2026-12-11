== Loday–Pirashvili 上链复形与 Leibniz 上同调

设 $R$ 为交换环，$L$ 为左 Leibniz 代数，$M$ 为 $L$ 上的 Leibniz 双模，即 $L$ 以左、右两种方式作用在 $M$ 上并满足 Leibniz 模恒等式。Loday–Pirashvili 的构造在所有次数上取多线性上链而不要求反对称性，因而同时涵盖普通李代数的情形。

#definition[Leibniz 上链与上边缘算子][
  记 $C L^n (L; M)$ 为全体 $R$-多线性映射 $L^n -> M$ 构成的 $R$-模。上边缘算子
  $delta^n : C L^n (L; M) -> C L^(n+1) (L; M)$
  是 $R$-线性映射，其逐点求值公式由三部分组成：各变元对其余变元上取值的左作用项、把一对变元替换为其括号的插入项，以及一个右作用项。若双模对称，即右作用满足 $m dot x = - x dot m$，则右作用项并入对所有指标求和的交错左作用项，上边缘算子只余前两类项。
]

上链复形上有两类基本运算：插入降低次数，李导数保持次数。

#definition[左插入与余伴随李导数][
  对 $x in L$，左插入算子 $iota_x : C L^(n+1) (L; M) -> C L^n (L; M)$ 把 $x$ 代入第一个变元，即
  $(iota_x f)(v_1, dots, v_n) = f(x, v_1, dots, v_n)$。
  余伴随李导数 $theta_x : C L^n (L; M) -> C L^n (L; M)$ 由
  $(theta_x f)(v_1, dots, v_n) = x dot f(v_1, dots, v_n) - sum_(k=1)^n f(v_1, dots, lr([x, v_k]), dots, v_n)$
  给出。
]

#theorem[Cartan 演算][
  在各自有定义的次数上，对任意 $x, y in L$ 与上链 $f$ 有
  $theta_x (iota_y f) - iota_y (theta_x f) = iota_(lr([x, y])) f$，
  $theta_x (theta_y f) - theta_y (theta_x f) = theta_(lr([x, y])) f$，
  以及 $iota_x (delta^(n+1) f) + delta^n (iota_x f) = theta_x f$。
  上边缘算子还与李导数交换，即 $theta_x (delta^n f) = delta^n (theta_x f)$；而 $delta^(n+2) f$ 可由 $theta$ 与 $delta^n$ 经两次插入展开。
]

#proof[这些恒等式都从上边缘算子的逐点求值公式直接展开得到：左作用项、右作用项与括号插入项按 Leibniz 恒等式逐项相消；对称双模的情形只需先把右作用项改写成负的左作用项。]

于是余伴随李导数给出上链复形上的李代数作用，它与上边缘的交换性说明这一作用可以下降到上同调上。

#definition[Leibniz 上同调][
  令 $Z L^n (L; M) = op("ker") delta^n$ 为 $n$ 次上闭链，$B L^0 (L; M) = 0$，$B L^(n+1) (L; M) = op("im") delta^n$ 为上边缘链。$n$ 次 Leibniz 上同调是商模
  $H L^n (L; M) = Z L^n (L; M) / B L^n (L; M)$，
  并配以把上闭链映为其上同调类的商投影。
]

#theorem[上链复形与低次等同][
  上边缘算子平方为零，即 $delta^(n+1) compose delta^n = 0$，故全体上链连同上边缘算子构成非负分次的 $R$-模上链复形，其上同调模与 $H L^n (L; M)$ 典范同构。在次数 $0$、$1$、$2$ 上，后者又分别与按显式公式定义的低次 Leibniz 上同调 $H L^0$、$H L^1$、$H L^2$ 典范线性同构。
]

#proof[平方为零的恒等式同样由逐点求值公式展开并使用 Leibniz 恒等式得到。与复形上同调的同构由上闭链与上边缘链的刻画给出；低次情形则把多线性上链与 $M$、$"Hom"(L, M)$、$"Hom"(L times L, M)$ 之间的标准等同写成与上边缘相容的形式。]

即使括号恒为零，Leibniz 上同调也可能非平凡。

#example[二次上同调的非平凡性][
  设 $R$ 为非平凡交换环。把 $R$ 看作括号恒为零的李代数，并取平凡双模 $R$ 为系数，则二次 Leibniz 上同调模 $H L^2 (R; R)$ 非零。
]

此时上闭链条件与上边缘条件都化为关于平凡作用的显式条件，由逐项计算即得二次 Leibniz 上同调模非零。这说明 Leibniz 上链复形在括号为零时并不退化为普通李代数的情形，上边缘算子中的右作用项仍会带来新的上同调类。

上述构造中的线性性、商投影的泛性质以及与子模结构的相容性都由定义直接得到，这里不再逐一列出。
