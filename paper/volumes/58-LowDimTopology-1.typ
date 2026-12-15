#import "/paper/lib/preamble.typ": *
#let unit-label = "低维拓扑"
#set document(title: "低维拓扑——Low-Dimensional Topology", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[低维拓扑]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Low-Dimensional Topology]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[1 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 20 个模块的内容，分为 1 节，涵盖 Mapping Class Group、Three Manifold、Dehn 手术、管道拼接、量子不变量、Heegaard、Hyperbolic，共 7 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Mapping Class Group 6 个模块；Three Manifold 5 个模块；Dehn 手术 3 个模块；管道拼接 2 个模块；量子不变量 2 个模块；Heegaard 1 个模块；Hyperbolic 1 个模块。]
#pagebreak()
== 曲线交数、Dehn 填充与双曲不变量

环面上的本质简单闭曲线按同痕和反向分类后，对应于 $H_1(T;bb(Z))$ 中的本原向量。标准格上两个本原向量的交错数给出最小几何交数。

#definition[斜率距离][设 $v_1,v_2 in bb(Z)^2$ 为本原向量，令
$ Delta(v_1,v_2)=abs(v_(1,1)v_(2,2)-v_(1,2)v_(2,1)). $
它只依赖相应的两个斜率，称为几何交数距离。]

距离为 $1$ 当且仅当两向量组成有序 $bb(Z)$-基，也当且仅当它们生成 $bb(Z)^2$；该距离在 $op("GL")_2(bb(Z))$ 及坐标变换下不变。对有理斜率 $r=p/q$，有 $Delta(infinity,r)=q$ 及 $Delta(r_1,r_2)=abs(p_1q_2-p_2q_1)$；与经线距离为 $1$ 刻画整数手术，与纬线距离为 $1$ 刻画 $infinity$ 与 $1/n$-手术。$op("GL")_2(bb(Z))$ 通过分数线性变换传递地作用于斜率，每个斜率均有距离为 $1$ 的补斜率。

实心环 $D^2 times S^1$ 的径向缩放 $(w,z)mapsto(r w,z)$ 给出同一结的邻域；外部随半径缩小而增大，并有环带强形变收缩到原外部。子午盘扭转、径向缩放与子午盘旋转保持核心定向，经向反转和镜像反射将其反转；若同时作子午盘共轭，则镜像反射保持核心定向。沿边界斜率粘上实心环即 Dehn 填充。

#theorem[填充判别][标准平凡结沿 $x$ 的填充同胚于 $S^3$ 当且仅当 $x=(1,n)$，且其 Heegaard 亏格为零恰在此时。所有 $(1,-n)$ 斜率彼此纯装饰，表明非平凡结假设不可去。对链环，连通填充空间的相容定向至多一个；同痕粘贴给出同胚填充。在环面 Dehn--Nielsen--Baer 性质下，同一斜率族的填充由斜率决定，经线填充还原环境空间并可删去相应分支。]

映射环面的基本群由纤维基本群与截面类生成，其纤维嵌入单射，绕数同态分裂满射，核恰为纤维基本群之像。标准 Hopf 链环的补空间同伦等价于二维环面，其两分支的优选纬线与标准纬线一致。

#theorem[Heegaard 分解与透镜空间][标准柄体由亏格唯一分类。Heegaard 分裂的两柄体沿闭曲面相交，内部互补；在无边界三维流形中该曲面同胚于亏格 $g$ 的闭可定向曲面。透镜空间 $L(m;ell_0,ell_1)$ 的 Heegaard 亏格在 $m=1$ 时为零，在 $m!=1$ 时为一，并恒等于基本群秩。]

#theorem[管状图与连分数][有限管状图 $P$ 的交点矩阵 $I_P$ 满足拉普拉斯二次恒等式：$-2I_P(x,x)$ 是边差平方和与顶点亏损项 $(-w_i-deg(i))x_i^2$ 之和。因此弱对角占优时 $I_P$ 半负定，每条分支有严格不等式时负定；无环且权不超过 $-2$ 时也负定。对线性管状图，
$ det I_P=(-1)^n K(-w_0,...,-w_(n-1)), $
其中 $K$ 为负连分数。互素 $0<q<p$ 有唯一长度列 $a_i>=2$ 使相应连分数为 $p/q$；$A_n$ 管状图负定且 $abs(det I_(A_n))=n+1$。]

#theorem[双曲度量与地震形变][双曲点间的距离由洛伦兹配对的反双曲余弦给出；超平行测地线的距离下界为交数绝对值之反双曲余弦，在三维双曲空间中该下界达到，直角六边形满足相应余弦律。每个非平凡曲线类与某本原简单闭测地线横截相交；相邻柄的桥元 $a_j a_(j+1)$ 是简单元，并与相邻对偶曲线横截相交；简单闭测地线恰由长度下确界为零刻画。对任意简单多重曲线，Fenchel--Nielsen 坐标给出实解析整体图卡；沿简单闭测地线的地震映射是双边 Lipschitz 的等变自同胚与拟等距，所得扭曲表示单射、离散且余紧。Kerckhoff--Wolpert 扭转定理断言：每一点与简单曲线均可沿扭转路径连续形变，改变相应 Fenchel--Nielsen 坐标。]

#theorem[六元符号系统][称四面体的四个面三元组满足三角不等式、总周长为偶且 $x+y+z+4<=2r$ 时为 $r$-可容许；颜色集上的权 $w$ 与六元组函数 $T$ 若满足 $S_4$ 的四面体对称性及 Biedenharn--Elliott 五边形恒等式，则称为 Turaev--Viro 型 $6j$ 系统。四面体对称性只需在三个 Coxeter 生成元上检验；五边形恒等式可经排序与外面消失性化简。Racah--Wigner 复 $6j$ 符号在根 $e^(pi i/r)$ 处与分因子平方根代数符号一致；偶色子系统与低一阶系统等价，给出同调平凡子系统的判定。]
#context metadata(counter(page).get().first()) <pages>
