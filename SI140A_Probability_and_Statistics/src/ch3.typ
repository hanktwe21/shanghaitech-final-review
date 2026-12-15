#import "template.typ": *

#let Var = math.op("Var")
#let Cov = math.op("Cov")
#let Corr = math.op("Corr")

= 第 4 章 联合分布、变量替换与卷积（Joint Distributions and Transformations）

#block(width: 100%, fill: bg-blue, stroke: (left: 3pt + accent), inset: (x: 10pt, y: 8pt), radius: 2pt)[
  #set text(size: 9.8pt)
  *本章一句话：*前几章一次只盯一个随机变量；这一章把两个（或三个）变量放进同一张"概率表 / 概率曲面"。于是"知不知道其中一个"变成*沿一条线切片*，"两个变量有没有关系"变成*联合能不能拆成边缘的乘积*。2023 期末卷的 45 分（Q2/Q3/Q4）全落在四件事上：*画区域定上下限、写全雅可比、分段做卷积、把二元正态条件化*。
]

#v(-0.1em)
#grid(columns: (auto, 1fr), column-gutter: 8pt, row-gutter: 3pt,
  [#tag[必考]], [三角形区域二重积分：求常数 $c$、求条件概率（2023 Q2，10 分）],
  [#tag[必考]], [联合 PMF 读表：边缘、独立、条件分布、条件方差（2023 Q3，15 分）],
  [#tag[必考]], [二元正态：线性变换构造、联合 PDF、$E[Y|X]$、$Var[Y|X]$（2023 Q4，20 分）],
  [#tag[必考]], [雅可比与卷积：$T = X + Y$、$R = X/(X+Y)$、两个均匀相加、指数相加],
  [#tag[常考]], [Multinomial 的边缘/合并/条件，Poisson 稀疏化后的独立性与协方差（作业 10 P1）],
  [#tag[英文题]], [解答一律英文写；本资料每道例题都给可直接照抄的英文答案],
)

*本章地图。* 先把"联合、边缘、条件、独立"四件事一次讲清（4.2），并配 2023 Q3 的离散真题；*然后*集中练最拉分的二重积分三步法（4.3），用 2023 Q2 与作业 10 P2 各走一遍完整定限；*接着*用协方差把"两个变量一起动"量化（4.4）；*再*处理两类特殊的联合分布——Multinomial 与 Poisson 稀疏化（4.5）；*之后*是本章的技术核心：变量替换与雅可比（4.6）、卷积（4.7）；*最后*把最常见的联合分布 MVN 讲透（4.8），并用作业 10 P4/P6 收尾（4.9）。

和前后章的关系：第 5 章的条件期望 $E[X|Y]$ 就是本章"条件分布"再求一次期望；第 6 章的不等式会用到本章的 $Cov$ 与 $Var(X+Y)$；第 7 章的统计推断则反复调用"二元正态条件化"与"Poisson 稀疏化"。所以本章不是孤立的一章，而是后半学期的*语言基础*。

== 4.1 考什么、怎么考

把 2023 期末卷中本章占分摆出来，复习优先级就一目了然：

#table(columns: (auto, auto, 1fr), inset: (x: 5pt, y: 2pt),
  [题号], [分值], [考的是什么],
  [Q2], [10], [$f = c x^2 y$ 在三角形 $0 <= y <= x <= 1$ 上：求 $c$、求 $Pr(Y <= X^4 | Y <= X^2)$],
  [Q3], [15], [$p(x,y) = (1/6) 2^(-min(x,y))$：边缘、独立、$Pr(X=Y)$、$E[X|Y=2]$、$Var[X|Y=2]$],
  [Q4], [20], [由 iid 标准正态线性构造二元正态：证明、$Corr$、联合 PDF、$E[Y|X]$、$Var[Y|X]$],
)

作业 10 六道题正好把本章的六个动作各练一次：P1 Poisson 三分类、P2 四面体均匀、P3 混合二元正态、P4 MVN 线性组合与条件化、P5 雅可比 $T = X+Y, R = X/(X+Y)$、P6 卷积 $X+Y$ 与 $X+Y+Z$。*期末若出联合分布大题，大概率就是这六道之一的变形。*

*必须背到条件反射的六组公式：*

+ 联合 PDF 合法：$f_(X,Y) >= 0$，$integral.double f_(X,Y)(x,y) dif x dif y = 1$；
+ 边缘：$f_X(x) = integral f_(X,Y)(x,y) dif y$（积分限由支撑决定，*必须画图*）；
+ 条件：$f_(Y|X)(y|x) = f_(X,Y)(x,y) \/ f_X(x)$，条件概率 = 条件密度在区域上积分；
+ 独立：$f_(X,Y)(x,y) = f_X(x) f_Y(y)$ 对所有 $x,y$ 成立（或支撑是矩形且 $f$ 能拆成 $g(x)h(y)$）；
+ 协方差：$Cov(X,Y) = E[X Y] - E[X] E[Y]$，$Var(X+Y) = Var(X) + Var(Y) + 2 Cov(X,Y)$；
+ 变换：$f_(T,R)(t,r) = f_(X,Y)(x(t,r), y(t,r)) dot |det (partial (x,y)) / (partial (t,r))|$；卷积：$f_(X+Y)(t) = integral f_X(x) f_Y(t-x) dif x$。

考试的问法很固定：*第一问求常数 → 第二问求边缘或条件 → 第三问判独立或算协方差*。所以下面每一节都按这个顺序排。

== 4.2 联合、边缘、条件、独立：四件事一次讲清

=== 4.2.1 联合分布：一张表或一张曲面

#term("联合分布", "joint distribution")回答的是"两个变量*同时*落在某处"的概率。离散时它是一张二维表，连续时它是一张曲面。

*离散型。* #term("联合 PMF", "joint PMF")：$p_(X,Y)(x,y) = Pr(X = x, Y = y)$。合法条件是每格非负、全表加起来等于 1。

*连续型。* #term("联合 PDF", "joint PDF")：$f_(X,Y)(x,y)$ 满足
#fx[$Pr((X,Y) in A) = integral.double_A f_(X,Y)(x,y) dif x dif y, quad integral_(-oo)^(+oo) integral_(-oo)^(+oo) f_(X,Y)(x,y) dif x dif y = 1$]
它的值*不是概率*，要积一个面积才是概率；但 $f$ 在一点的大小能告诉你"哪一块更密"。

*联合 CDF。* $F_(X,Y)(x,y) = Pr(X <= x, Y <= y)$。连续时 $f_(X,Y) = (partial^2 F_(X,Y)) / (partial x partial y)$。考试很少直接考联合 CDF，但它是"$f$ 积出来"的严格定义。

一句话理解三者关系：*联合分布是完整信息，边缘是往一个方向压扁，条件是拿刀切一条线*。压扁会丢信息（不同联合可以有同一边缘），切片不会（条件分布 + 边缘 = 联合）。

=== 4.2.2 边缘分布：把不要的变量加掉或积掉

#term("边缘分布", "marginal distribution")就是把另一个变量"处理掉"之后剩下的分布：

#fx[$p_X(x) = sum_y p_(X,Y)(x,y), quad f_X(x) = integral_(-oo)^(+oo) f_(X,Y)(x,y) dif y$]

操作只有一句话：*离散就求和，连续就积分；另一个变量取遍它的全部可能值*。真正的难点不是公式，而是*积分限*——$y$ 的范围通常依赖 $x$，必须回到支撑区域去读。

*小例。* 若 $f_(X,Y)(x,y) = 6(1 - x - y)$，$x > 0, y > 0, x + y < 1$，则固定 $x$ 后 $y$ 从 $0$ 走到 $1 - x$：
#fx[$f_X(x) = integral_0^(1-x) 6(1 - x - y) dif y = 6[(1-x)y - y^2/2]_0^(1-x) = 3(1-x)^2, quad 0 < x < 1$]
这个 $3(1-x)^2$ 在 4.3 节还会以"四面体均匀"的身份再出现一次。

#warn[边缘积分的上下限*不是*固定的 $0$ 到 $1$，而是"在支撑内、固定 $x$ 后 $y$ 的穿入点与穿出点"。$90%$ 的边缘算错都错在这里：先画支撑图，再写不等式，最后才积分。]

=== 4.2.3 条件分布：用除法把联合"切片"

#term("条件分布", "conditional distribution")回答"已知 $Y = y$ 后，$X$ 的分布变成什么样"：

#fx[$p_(X|Y)(x|y) = frac(p_(X,Y)(x,y), p_Y(y)), quad f_(X|Y)(x|y) = frac(f_(X,Y)(x,y), f_Y(y))$]

对连续型，$f_(X|Y)(dot | y)$ 作为 $x$ 的函数是一个合法 PDF（对 $x$ 积分为 1），条件是 $f_Y(y) > 0$。*条件概率*则是把条件密度在事件区域上再积一次：
#fx[$Pr(X in A | Y = y) = integral_A f_(X|Y)(x|y) dif x$]

连续版的 Bayes 公式也是同一个除法，只是分子写成"先验 × 似然"：
#fx[$f_(Y|X)(y|x) = frac(f_(X|Y)(x|y) f_Y(y), f_X(x)), quad f_X(x) = integral f_(X|Y)(x|y) f_Y(y) dif y$]

#tip[条件分布的三个用法：① 题目给联合、问"已知 $Y=2$ 时 $X$ 的分布"——直接除；② 题目给"先验 + 似然"、问后验——连续 Bayes；③ 求 $E[X|Y]$、$Var(X|Y)$——先写条件分布，再套一元公式（第 5 章会系统讲）。]

=== 4.2.4 独立：乘积判据与"矩形支撑"判据

#term("独立", "independence")：若对所有 $x,y$ 都有
#fx[$f_(X,Y)(x,y) = f_X(x) f_Y(y)$]
（连续情形；离散情形把 $f$ 换成 $p$。）
则 $X$ 与 $Y$ 独立。等价说法：条件分布等于边缘分布，$f_(Y|X)(y|x) = f_Y(y)$——*知道 $X$ 不改变 $Y$ 的分布*。

考场上有三个快速判据，按顺序用：

+ *能拆成乘积*：若 $f_(X,Y)(x,y) = g(x) h(y)$ 且支撑是矩形 $a < x < b, c < y < d$，则独立，且 $g,h$ 只差常数倍就是边缘密度。
+ *支撑不是矩形*：例如支撑是三角形 $0 < y < x < 1$，则*一定不独立*。因为给定 $X = 0.9$ 时 $Y$ 只能取 $(0, 0.9)$，而给定 $X = 0.1$ 时 $Y$ 只能取 $(0, 0.1)$——$X$ 的信息改变了 $Y$ 的范围。
+ *支撑是矩形但拆不开*：也不独立。下面这个反例专门打"边缘乘积等于联合"的错觉。

#ex([反例：两个边缘都是 $U(0,1)$，联合却不是乘积])[
  令
  $f_(X,Y)(x,y) = 1 + (2x - 1)(2y - 1), quad 0 < x < 1, quad 0 < y < 1$.
  (a) 验证它是合法 PDF；(b) 求两个边缘；(c) 判断独立。
  #cn[读题：$1 + u v$ 中 $u = 2x-1$、$v = 2y-1$ 都在 $[-1,1]$，所以 $f >= 0$。边缘积分时 $(2x-1)$ 对 $y$ 积出来是 0，于是两个边缘都恰好是 1——这就是"边缘完全一样、联合却不同"的经典构造。]
  #eng[
    (a) For $0 < x < 1$ and $0 < y < 1$, we have $|2x - 1| < 1$ and $|2y - 1| < 1$, so $f_(X,Y)(x,y) >= 1 - 1 = 0$. Moreover
    $integral_0^1 integral_0^1 [1 + (2x-1)(2y-1)] dif y dif x = 1 + 0 = 1$,
    since $integral_0^1 (2y - 1) dif y = 0$. Hence it is a valid joint PDF.
    (b) For $0 < x < 1$,
    $f_X(x) = integral_0^1 [1 + (2x-1)(2y-1)] dif y = 1 + (2x-1) dot 0 = 1$,
    so $X tilde "Unif"(0,1)$; by symmetry $Y tilde "Unif"(0,1)$ as well.
    (c) $f_X(x) f_Y(y) = 1$, which is not equal to $1 + (2x-1)(2y-1)$ for all $(x,y)$ (for instance at $(0,0)$ the joint density is $2$). Equivalently,
    $Pr(X <= 1/2, Y <= 1/2) = 1/4 + (integral_0^(1/2)(2x-1) dif x)^2 = 1/4 + 1/16 = 5/16 != 1/4 = Pr(X <= 1/2) Pr(Y <= 1/2)$.
    Therefore $X$ and $Y$ are not independent, even though both marginals are uniform on $(0,1)$.
  ]
]

#warn[独立看的是*联合*，不是两个边缘各自长什么样。两个边缘都是 $U(0,1)$ 只能说明"压扁后一样"，完全不能推出联合是乘积。反过来，支撑是矩形也只是独立的*必要条件*，不是充分条件。]

=== 4.2.5 二维 LOTUS 与线性性

#term("二维 LOTUS", "2D LOTUS")：算 $g(X,Y)$ 的期望，不用先求 $g(X,Y)$ 的分布，直接对联合分布加权：

#fx[$E[g(X,Y)] = sum_x sum_y g(x,y) p_(X,Y)(x,y), quad E[g(X,Y)] = integral.double g(x,y) f_(X,Y)(x,y) dif x dif y$]

两条最常用的推论：

+ *线性性不需要独立*：$E[X + Y] = E[X] + E[Y]$，对任意联合分布都成立。
+ *乘积期望需要独立*：若 $X,Y$ 独立，则 $E[X Y] = E[X] E[Y]$；反过来不成立（4.4 节给反例）。

#ex([2D LOTUS：两个独立 $U(0,1)$ 的平均距离])[
  设 $X,Y$ iid $tilde "Unif"(0,1)$，求 $E|X - Y|$。
  #cn[读题：$|x-y|$ 在正方形上关于对角线对称，所以只算下半三角形 $y < x$ 再乘 2。这是"分区积分"的最短入门题：被积函数带绝对值，第一件事就是*去掉绝对值、分区*。]
  #eng[
    Since the integrand is symmetric,
    $E|X-Y| = 2 integral_0^1 integral_0^x (x-y) dif y dif x = 2 integral_0^1 (x^2 - x^2/2) dif x = 2 integral_0^1 x^2/2 dif x = 1/3$.
  ]
]

=== 4.2.6 真题演练：2023 Q3（联合 PMF 三问）

#ex([2023 期末 · Q3（15 分）：$p(x,y) = (1/6) 2^(-min(x,y))$])[
  设 $X,Y$ 取非负整数，联合 PMF 为

  $ p_(X,Y)(x,y) = cases(1/6 dot 2^(-min(x,y)) & |x-y| <= 1, 0 & "otherwise".) $

  (a) 求 $X,Y$ 的边缘分布，并判断独立；(b) 求 $Pr(X = Y)$；(c) 求 $E[X | Y = 2]$ 与 $Var[X | Y = 2]$。
  #cn[读题：支撑是"主对角线及上下各一条"，即固定 $x$ 后 $y$ 只取 $x-1, x, x+1$ 三个值。这是本题的全部结构：*边缘求和只有三项*，条件分布也只有三个点。所有几何级数都用 $sum_(k=0)^oo 2^(-k) = 2$。]
  #eng[
    (a) For $x = 0$, $y$ can only be $0$ or $1$, so
    $p_X(0) = (1/6)(2^0 + 2^0) = 1/3$.
    For $x >= 1$, $y in {x-1, x, x+1}$, hence
    $p_X(x) = (1/6)(2^(-(x-1)) + 2^(-x) + 2^(-x)) = (1/6)(4 dot 2^(-x)) = (2/3) 2^(-x)$.
    The same formula holds for $p_Y(y)$ by symmetry, and $1/3 + sum_(x>=1) (2/3) 2^(-x) = 1/3 + 2/3 = 1$. Since
    $p_(X,Y)(0,0) = 1/6 != (1/3)(1/3) = 1/9$, $X$ and $Y$ are not independent.
    (b) On the diagonal $x = y = k >= 0$,
    $Pr(X = Y) = sum_(k=0)^oo (1/6) 2^(-k) = (1/6) dot 2 = 1/3$.
    (c) Given $Y = 2$, the support is $x in {1,2,3}$ with weights proportional to $2^(-min(x,2))$, i.e. $(1/2, 1/4, 1/4)$; these already sum to $1$, so
    $Pr(X = 1 | Y = 2) = 1/2, quad Pr(X = 2 | Y = 2) = 1/4, quad Pr(X = 3 | Y = 2) = 1/4$.
    Therefore
    $E[X | Y = 2] = 1 dot 1/2 + 2 dot 1/4 + 3 dot 1/4 = 7/4$,
    $E[X^2 | Y = 2] = 1 dot 1/2 + 4 dot 1/4 + 9 dot 1/4 = 15/4$,
    and $Var[X | Y = 2] = 15/4 - (7/4)^2 = 11/16$.
  ]
]

#phrase[Given $Y=y$, the conditional PMF of $X$ is proportional to the joint PMF along the line $Y=y$; normalize the weights so that they sum to one.][这张表的所有条件分布都是"沿一条线取三个点，再归一化"。考场上先把三个权重写出来，再除以它们的和，不要一上来就套公式。]

== 4.3 二重积分三步法：画图 → 定限 → 积分

这是本章最拉分、也最容易"一看就会、一写就错"的部分。2023 Q2 只考了 10 分，但同样的定限功夫会出现在 Q4 的联合 PDF、卷积、条件期望里，所以必须练到不看图也能写出上下限。

=== 4.3.1 三步法

*第一步：画图。* 在 $x y$ 平面上画出支撑 $D$（$f > 0$ 的区域），再画出事件区域 $A$。标出所有交点——它们是后面分段的分界点。

*第二步：定限。* 把区域写成不等式。两种标准写法：

- *竖切（Type I）*：$a <= x <= b$，$g_1(x) <= y <= g_2(x)$。适合"上下边界都是 $x$ 的函数"的区域。
- *横切（Type II）*：$c <= y <= d$，$h_1(y) <= x <= h_2(y)$。适合"左右边界都是 $y$ 的函数"的区域。

口诀：*外层看投影（常数限），内层看穿入穿出（函数限）*。先积内层，再积外层；内层的上下限可以含外层变量，外层的上下限必须是常数。

*第三步：积分并验算。* 内层积分把 $y$ 消掉，外层积分得到一个数。概率必须在 $[0,1]$，密度积分必须等于 1；若不对，先回去检查定限。

#fig("joint_region", [三角形支撑 $0 <= y <= x <= 1$：竖切时 $x$ 从 $0$ 到 $1$，对每个固定的 $x$，$y$ 从 $0$（下边界）穿到 $x$（上边界 $y=x$）], w: 52%)

*换序的技巧。* 若一种切法要分段，换另一种可能一段搞定。换序*不是*把两个积分号简单交换，而是重新画图、重新读穿入穿出点。例如区域 $0 <= x <= 1, x^2 <= y <= x$：竖切要分 $x in (0,1)$ 一段（$y$ 从 $x^2$ 到 $x$）；横切则要分 $y in (0,1)$，$x$ 从 $y$ 到 $sqrt(y)$，也是一段。哪种被积函数好积就用哪种。

=== 4.3.2 例 1：2023 Q2 完整演算（$f = c x^2 y$）

#ex([2023 期末 · Q2（10 分）：三角形上的 $c x^2 y$])[
  设 $(X,Y)$ 的联合 PDF 为
  $f_(X,Y)(x,y) = cases(c x^2 y & 0 <= y <= x <= 1, 0 & "otherwise".)$
  (a) 求常数 $c$；(b) 求 $Pr(Y <= X^4 | Y <= X^2)$。
  #cn[读题：支撑是单位正方形里的下半三角形（见下图）。$x$ 的投影是 $[0,1]$；固定 $x$ 后 $y$ 从 $0$ 穿到 $x$。第 (b) 问的关键不是积分，而是先看出 $0 <= X <= 1$ 时 $X^4 <= X^2$，所以 ${Y <= X^4} subset {Y <= X^2}$，条件概率 = 两个概率相除。]
  #eng[
    (a) The support is $0 <= x <= 1$, $0 <= y <= x$. Hence
    $1 = integral_0^1 integral_0^x c x^2 y dif y dif x = c integral_0^1 x^2 dot frac(x^2, 2) dif x = frac(c, 2) dot frac(1, 5) = frac(c, 10)$,
    so $c = 10$.
    (b) Let $A = {Y <= X^2}$ and $B = {Y <= X^4}$. Since $0 <= X <= 1$ implies $X^4 <= X^2$, we have $B subset A$, so $Pr(B | A) = Pr(B) / Pr(A)$. For $A$, at each fixed $x$ the variable $y$ runs from $0$ to $x^2$ (and $x^2 <= x$, so this lies inside the support):
    $Pr(A) = integral_0^1 integral_0^(x^2) 10 x^2 y dif y dif x = integral_0^1 5 x^2 dot x^4 dif x = 5 integral_0^1 x^6 dif x = 5/7$.
    Similarly, for $B$ the upper limit is $x^4$:
    $Pr(B) = integral_0^1 integral_0^(x^4) 10 x^2 y dif y dif x = integral_0^1 5 x^2 dot x^8 dif x = 5 integral_0^1 x^(10) dif x = 5/11$.
    Therefore
    $Pr(Y <= X^4 | Y <= X^2) = frac(5/11, 5/7) = 7/11$.
  ]
]

#warn[第 (b) 问最容易犯的错：把 $Pr(Y <= X^4, Y <= X^2)$ 当成"两个条件相乘"或"先算 $X^4$ 再算 $X^2$"。正确做法只有一条：*交集就是较小的那个事件*，因为 $X^4 <= X^2$。若题目换成 $Pr(Y <= X^2 | Y <= X^4)$，则分母是 $5/11$、分子是 $5/11$，答案是 1——先判断包含关系，再动笔。]

=== 4.3.3 例 2：作业 10 P2，四面体上的均匀分布（三维 → 二维）

#ex([作业 10 · P2：四面体 $x,y,z > 0, x+y+z < 1$ 上的均匀分布])[
  点 $(X,Y,Z)$ 在四面体 $D = {(x,y,z): x > 0, y > 0, z > 0, x+y+z < 1}$ 上均匀分布。
  (a) 求 $f_(X,Y,Z)$ 与 $f_(X,Y)$，写清支撑；
  (b) 求 $f_X(x)$、$f_(Y|X)(y|x)$，并计算 $Pr(Y > X | X = x)$；
  (c) 求 $E[X Y]$、$Cov(X,Y)$、$Corr(X,Y)$，并判断独立。
  #cn[读题：三维均匀的密度 = 1 / 体积。体积用"先 $z$、再 $y$、最后 $x$"积：固定 $x$ 后 $y$ 到 $1-x$，固定 $x,y$ 后 $z$ 到 $1-x-y$。求 $f_(X,Y)$ 就是把 $z$ 积掉；求 $f_X$ 再把 $y$ 积掉。$(X,Y)$ 的支撑是三角形，所以最后一定不独立。]
  #eng[
    (a) The volume is
    $V = integral_0^1 integral_0^(1-x) integral_0^(1-x-y) dif z dif y dif x = integral_0^1 integral_0^(1-x) (1-x-y) dif y dif x = integral_0^1 frac((1-x)^2, 2) dif x = 1/6$.
    Since the density is constant on $D$, $f_(X,Y,Z) = 6$ on $D$ and $0$ otherwise. Integrating out $z$,
    $f_(X,Y)(x,y) = integral_0^(1-x-y) 6 dif z = 6(1-x-y), quad x > 0, y > 0, x+y < 1$.
    (b) Integrating out $y$,
    $f_X(x) = integral_0^(1-x) 6(1-x-y) dif y = 3(1-x)^2, quad 0 < x < 1$.
    Hence for $0 < y < 1-x$,
    $f_(Y|X)(y|x) = frac(6(1-x-y), 3(1-x)^2) = frac(2(1-x-y), (1-x)^2)$.
    For $0 < x < 1/2$, the condition $y > x$ is compatible with $y < 1-x$, so
    $Pr(Y > X | X = x) = integral_x^(1-x) frac(2(1-x-y), (1-x)^2) dif y = frac((1-2x)^2, (1-x)^2)$;
    for $x >= 1/2$ this probability is $0$ because the interval $(x, 1-x)$ is empty.
    (c) Using the marginal $f_X$ and symmetry,
    $E[X] = integral_0^1 x dot 3(1-x)^2 dif x = 1/4, quad E[X^2] = integral_0^1 x^2 dot 3(1-x)^2 dif x = 1/10$,
    so $Var(X) = 1/10 - 1/16 = 3/80$; the same holds for $Y$. Next,
    $E[X Y] = integral_0^1 integral_0^(1-x) x y dot 6(1-x-y) dif y dif x = 6 integral_0^1 x frac((1-x)^3, 6) dif x = integral_0^1 x(1-x)^3 dif x = 1/20$.
    Therefore
    $Cov(X,Y) = 1/20 - (1/4)(1/4) = -1/80, quad Corr(X,Y) = frac(-1/80, 3/80) = -1/3$.
    Since the support of $(X,Y)$ is the triangle $x+y<1$ (not a rectangle), $X$ and $Y$ are not independent; the negative correlation says that a larger $X$ leaves less room for $Y$.
  ]
]

#warn[这道题的作业答案在 $Pr(Y > X | X = x)$ 处多写了一个 $1/2$。按上面的积分，正确结果是 $(1-2x)^2 \/ (1-x)^2$：令 $u = 1-x-y$，则 $integral_0^(1-2x) 2u \/ (1-x)^2 dif u = (1-2x)^2 \/ (1-x)^2$。自己推一遍，别背错答案。]

=== 4.3.4 第三个练习：把"绝对值"拆成两块

#ex([$E|X-Y|$ 的第二解法：先分区再积分])[
  仍设 $X,Y$ iid $tilde "Unif"(0,1)$，用 2D LOTUS 计算 $E[(X-Y)^2]$，并与 $E|X-Y|$ 对照。
  #cn[读题：$(X-Y)^2$ 不需要去绝对值，直接在整个正方形上积；这题用来检查"2D LOTUS + 对称性"是否真的会用。]
  #eng[
    $E[(X-Y)^2] = integral_0^1 integral_0^1 (x-y)^2 dif y dif x = integral_0^1 [ (x-1)^3/3 - x^3/3 ] dot (-1) dif x$.
    A simpler expansion uses independence: $E[(X-Y)^2] = E[X^2] - 2E[X]E[Y] + E[Y^2] = 1/3 - 2 dot 1/4 + 1/3 = 1/6$.
    Note that $E|X-Y| = 1/3$ while $E[(X-Y)^2] = 1/6$, so $E|X-Y| != sqrt(E[(X-Y)^2])$; do not confuse the two.
  ]
]


=== 4.3.5 换序练习：同一区域，两种切法

#ex([换序积分：$0 < x < 1$，$x^2 < y < x$ 上的均匀分布])[
  设 $(X,Y)$ 在区域 $D = {(x,y): 0 < x < 1, x^2 < y < x}$ 上均匀分布。
  (a) 求联合 PDF；(b) 用竖切求 $Pr(X <= 1/2)$；(c) 写出横切的积分式并验证结果。
  #cn[读题：区域夹在 $y = x^2$ 与 $y = x$ 之间，两条曲线在 $(0,0)$ 与 $(1,1)$ 相交。竖切时 $x$ 从 0 到 1，$y$ 从 $x^2$ 穿到 $x$；横切时先看 $y$ 的投影 $(0,1)$，对固定 $y$，左边界是 $x = y$（由 $y <= x$），右边界是 $x = sqrt(y)$（由 $x^2 <= y$）。事件 $X <= 1/2$ 在横切下要分两段，这正是"换序不一定更简单"的例子。]
  #eng[
    (a) The area is $integral_0^1 (x - x^2) dif x = 1/2$, so $f_(X,Y)(x,y) = 2$ on $D$.
    (b) With vertical slices,
    $Pr(X <= 1/2) = integral_0^(1/2) integral_(x^2)^x 2 dif y dif x = 2 integral_0^(1/2) (x - x^2) dif x = 2(1/8 - 1/24) = 1/6$.
    (c) With horizontal slices, $x$ runs from $y$ to $sqrt(y)$ for $0 < y < 1$; the condition $x <= 1/2$ splits the integral at $y = 1/4$ and $y = 1/2$:
    $Pr(X <= 1/2) = integral_0^(1/4) integral_y^(sqrt(y)) 2 dif x dif y + integral_(1/4)^(1/2) integral_y^(1/2) 2 dif x dif y = 5/48 + 3/48 = 1/6$.
  ]
]

#tip[换序的价值在于"让被积函数好积"，不是"必须换"。若竖切只需一段、横切要分三段，就老老实实用竖切。判断标准：*哪种切法的内层积分限更简单、分段更少*。]

== 4.4 协方差与相关系数：两个变量一起怎么动

边缘分布各自都长一样，联合却可以差很远——差别就在"两个变量是否一起动"。#term("协方差", "covariance") 就是给这种"一起动"配一个数：同向动为正，反向动为负，各动各的为零。

=== 4.4.1 定义与双线性

#fx[$Cov(X,Y) = E[(X - E[X])(Y - E[Y])] = E[X Y] - E[X] E[Y]$]

右边那个展开式是考场上的主力：*先算 $E[X Y]$，再减 $E[X] E[Y]$*，比按定义算 $(X - E[X])(Y - E[Y])$ 快得多。

#term("相关系数", "correlation coefficient") 是把协方差"去量纲"：

#fx[$Corr(X,Y) = rho_(X,Y) = frac(Cov(X,Y), sigma_X sigma_Y), quad -1 <= rho <= 1$]

$rho = 1$ 表示 $Y$ 是 $X$ 的严格增线性函数，$rho = -1$ 表示严格减线性函数；$rho = 0$ 叫*不相关*。注意 $Cov$ 带量纲（$X$ 是米、$Y$ 是秒，$Cov$ 就是米·秒），$Corr$ 没有量纲，所以比较"关系强弱"要看 $Corr$。

双线性是计算的全部：对常数 $a,b,c,d$，
#fx[$Cov(a X + b, c Y + d) = a c dot Cov(X,Y)$]
#fx[$Cov(X + Y, Z) = Cov(X,Z) + Cov(Y,Z), quad Cov(X, Y + Z) = Cov(X,Y) + Cov(X,Z)$]
以及 $Cov(X,X) = Var(X)$、$Cov(X,Y) = Cov(Y,X)$。*协方差对每个位置都是线性的*，可以像多项式一样展开，但*不能*把 $Cov(X Y, Z)$ 拆成 $Cov(X,Z) Cov(Y,Z)$——只有"和"能拆，"积"不能拆。

#warn[三个最常见的代数错误：① $Cov(X,Y) = E[X Y] - E[X] E[Y]$ 写成 $E[X Y] - E[X Y]$；② $Cov(2X, 3Y) = 6 Cov(X,Y)$ 写成 $5 Cov$；③ $Var(X + Y) = Var(X) + Var(Y)$ 无条件使用——只有独立（或不相关）时才没有交叉项。]

=== 4.4.2 $Var(X + Y)$ 的展开

由双线性直接得到本章使用频率最高的公式：

#fx[$Var(X + Y) = Var(X) + Var(Y) + 2 Cov(X,Y)$]
#fx[$Var(X - Y) = Var(X) + Var(Y) - 2 Cov(X,Y)$]

推广到 $n$ 个变量：
#fx[$Var(sum_(i=1)^n X_i) = sum_(i=1)^n Var(X_i) + 2 sum_(1 <= i < j <= n) Cov(X_i, X_j)$]

若 $X_1, ..., X_n$ 两两不相关（特别地，独立），交叉项全为 0，于是方差可以直接相加：$Var(sum X_i) = sum Var(X_i)$。这条性质在第 7 章会反复用：样本均值 $overline(X) = (1/n) sum X_i$ 的方差是 $sigma^2 \/ n$，靠的就是"独立 + 方差可加"。

#ex([组合方差：已知 $Var$ 与 $Cov$ 求 $Var(2X - 3Y)$])[
  设 $Var(X) = 4$，$Var(Y) = 9$，$Cov(X,Y) = 3$。求 $Var(2X - 3Y)$ 与 $Corr(X,Y)$。
  #cn[读题：先把系数提到方差外面要*平方*，提到协方差外面只乘一次。$Var(2X) = 4 Var(X)$，$Cov(2X, -3Y) = -6 Cov(X,Y)$。]
  #eng[
    By bilinearity and $Var(a X) = a^2 Var(X)$,
    $Var(2X - 3Y) = 4 Var(X) + 9 Var(Y) - 12 Cov(X,Y) = 4 dot 4 + 9 dot 9 - 12 dot 3 = 16 + 81 - 36 = 61$.
    Also $Corr(X,Y) = 3/(sqrt(4) dot sqrt(9)) = 3/(2 dot 3) = 1/2$.
  ]
]

=== 4.4.3 独立一定不相关，不相关不一定独立

*独立 ⇒ 不相关。* 若 $X,Y$ 独立，则 $E[X Y] = E[X] E[Y]$，所以
#fx[$Cov(X,Y) = E[X Y] - E[X] E[Y] = 0, quad Corr(X,Y) = 0$]
证明只有一行，但方向只有一个：*独立是更强的条件*。

*不相关 ⇏ 独立。* 下面这个反例要背下来：$Y$ 完全由 $X$ 决定，但 $Corr = 0$。

#ex([反例：$Y = |X|$，完全依赖却不相关])[
  设 $X$ 在 ${-1, 0, 1}$ 上等可能，令 $Y = |X|$。求 $Cov(X,Y)$ 与 $Corr(X,Y)$，并说明它们不独立。
  #cn[读题：$X$ 的分布关于 0 对称，所以 $E[X] = 0$；$X|X|$ 是奇函数，正负抵消，所以 $E[X Y] = 0$。但 $Y$ 由 $X$ 唯一决定，显然不独立。这个例子说明"不相关"只排除了*线性*关系，排除不了"绝对值"这种非线性关系。]
  #eng[
    We have $E[X] = 0$ and $E[Y] = (0 + 1 + 1)/3 = 2/3$. Since $X Y = X|X|$ takes values $-1, 0, 1$ each with probability $1/3$,
    $E[X Y] = (-1 + 0 + 1)/3 = 0$,
    so $Cov(X,Y) = 0 - 0 dot (2/3) = 0$ and hence $Corr(X,Y) = 0$. But $Y = |X|$ is a deterministic function of $X$: for instance $Pr(Y = 1 | X = 1) = 1$ while $Pr(Y = 1) = 2/3$, so the conditional distribution differs from the marginal. Therefore $X$ and $Y$ are not independent.
  ]
]

#warn[$Corr(X,Y) = 0$ 只说明"没有线性趋势"，*不*说明"没有关系"。$Y = X^2$、$Y = |X|$、$Y = cos X$ 都可以做到 $Corr = 0$ 但强烈依赖。唯一的例外是*联合正态*：对二元正态，$rho = 0$ 与独立等价（4.8 节证明）。考场上一看到"正态 + 不相关"，才可以写"故独立"。]

=== 4.4.4 指示变量的协方差

若 $A,B$ 是两个事件，$I_A, I_B$ 是它们的#term("指示变量", "indicator variable")，则
#fx[$Cov(I_A, I_B) = Pr(A inter B) - Pr(A) Pr(B)$]
因为 $I_A I_B = I_(A inter B)$，且 $E[I_A] = Pr(A)$。于是*两个事件独立 ⇔ 它们的指示变量不相关*。这条小公式在第 5、6 章算"计数变量的方差"时很好用：把总数写成一堆指示变量之和，$Var$ 就变成"各自方差 + 两两协方差"。

#ex([线性组合的协方差：$U = X + Y$，$V = X - Y$])[
  设 $X,Y$ iid $tilde N(0,1)$，令 $U = X + Y$，$V = X - Y$。求 $Cov(U,V)$，并判断 $U,V$ 是否独立。
  #cn[读题：协方差展开后 $Cov(X,X)$ 与 $Cov(Y,Y)$ 相消。判断独立时不能只用"$Cov=0$"，还要说明 $(U,V)$ *联合*正态——而它是 $(X,Y)$ 的线性变换，而 $(X,Y)$ 联合正态，所以 $(U,V)$ 联合正态。]
  #eng[
    $Cov(U,V) = Cov(X+Y, X-Y) = Var(X) - Cov(X,Y) + Cov(Y,X) - Var(Y) = 1 - 0 + 0 - 1 = 0$.
    Since $(U,V)$ is a linear transformation of the jointly normal vector $(X,Y)$, it is jointly normal; for a jointly normal vector, zero covariance implies independence. Hence $U$ and $V$ are independent (indeed $U,V$ iid $N(0,2)$).
  ]
]

== 4.5 多项分布与 Poisson 稀疏化：把"分类"写成联合分布

二项分布是"每次只有成功/失败两类"；把类别从 2 个推广到 $k$ 个，就是#term("多项分布", "multinomial distribution")。它是本章唯一一个"离散联合分布"的标准模型，也是 2023 Q3 那种"读联合 PMF"题的原型。另一方面，Poisson 过程把每次到达"贴标签"，就得到#term("Poisson 稀疏化", "Poisson thinning")——它和多项分布是同一件事的两种看法。

=== 4.5.1 多项分布：故事、PMF、三个操作

*故事。* 做 $n$ 次独立试验，每次以概率 $p_i$ 落入第 $i$ 类（$i = 1, ..., k$，$sum p_i = 1$）。令 $X_i$ 为落入第 $i$ 类的次数，则 $(X_1, ..., X_k)$ 服从多项分布，记作
#fx[$(X_1, ..., X_k) tilde "Multinomial"(n; p_1, ..., p_k)$]
它的联合 PMF 是
#fx[$p_(X_1, ..., X_k)(n_1, ..., n_k) = frac(n!, n_1! n_2! dots.c n_k!) p_1^(n_1) p_2^(n_2) dots.c p_k^(n_k), quad n_i >= 0, sum n_i = n$]
组合数 $n! \/ (n_1! dots.c n_k!)$ 是"把 $n$ 个球放进 $k$ 个盒子、第 $i$ 盒 $n_i$ 个"的放法数；后面的 $product p_i^(n_i)$ 是每一种放法的概率。由多项式定理，全部概率加起来等于 $(p_1 + dots.c + p_k)^n = 1$。

*操作一：看一个分量（边缘）。* $X_i tilde "Bin"(n, p_i)$。理由很直接：把"第 $i$ 类"和"其他所有类"合并成两组，每次不是第 $i$ 类就是不是，成功概率 $p_i$，做 $n$ 次。
#fx[$Pr(X_i = m) = binom(n, m) p_i^m (1 - p_i)^(n-m), quad m = 0, ..., n$]

*操作二：合并若干类（lumping）。* 把前 $m$ 类合并成一类，则
#fx[$(X_1 + dots.c + X_m, X_(m+1), ..., X_k) tilde "Multinomial"(n; p_1 + dots.c + p_m, p_(m+1), ..., p_k)$]
特别地 $X_1 + dots.c + X_m tilde "Bin"(n, p_1 + dots.c + p_m)$。*合并只改概率，不改"多项"这个结构*。

*操作三：给定一个分量后看剩下的（条件化）。* 若已知 $X_1 = n_1$，则剩下的 $n - n_1$ 次试验只可能落入第 $2, ..., k$ 类，且条件概率要重新归一化：
#fx[$(X_2, ..., X_k) | {X_1 = n_1} tilde "Multinomial"(n - n_1; frac(p_2, 1 - p_1), ..., frac(p_k, 1 - p_1))$]
当 $k = 2$ 时，这就是"二项分布的条件化还是二项分布"：$X_2 | {X_1 = n_1} tilde "Bin"(n - n_1, p_2 \/ (1 - p_1))$。

#table(columns: (auto, 1fr, 1.3fr), inset: (x: 5pt, y: 3pt),
  [操作], [做什么], [结果],
  [边缘], [只留一个 $X_i$，其他求和], [$X_i tilde "Bin"(n, p_i)$],
  [合并], [把几类的计数相加], [仍是多项，概率相加],
  [条件], [固定一个 $X_i = n_i$ 后看其余], [试验次数变成 $n - n_i$，概率重新归一化],
)

=== 4.5.2 多项分布的协方差：为什么是负的

由"合并"立刻得到 $X_i + X_j tilde "Bin"(n, p_i + p_j)$，所以
#fx[$Var(X_i + X_j) = n(p_i + p_j)(1 - p_i - p_j)$]
另一方面，$Var(X_i + X_j) = Var(X_i) + Var(X_j) + 2 Cov(X_i, X_j)$，而 $Var(X_i) = n p_i(1 - p_i)$、$Var(X_j) = n p_j(1 - p_j)$。两式相减：
#fx[$Cov(X_i, X_j) = -n p_i p_j, quad i != j$]
负号很好记：*总次数 $n$ 是固定的*，第 $i$ 类多一次，留给第 $j$ 类的就少一次。所以多项分布的各个分量*永远负相关*（除非 $p_i p_j = 0$），绝不可能独立——这一点和"独立同分布"的二项试验直觉相反，因为 $X_i$ 们共享同一个 $n$。

=== 4.5.3 Poisson 稀疏化：分类之后各走各的 Poisson

*故事。* 到达总数 $N tilde "Pois"(lambda)$；每次到达独立地贴一个标签 $i$，概率为 $p_i$（$sum p_i = 1$）。令 $X_i$ 为第 $i$ 类到达数。则
#fx[$X_i tilde "Pois"(lambda p_i), quad "且 " X_1, ..., X_k " 相互独立"$]
这个结论叫 Poisson 稀疏化：*Poisson 总数按概率 $p_i$ 随机分流后，每一股仍是 Poisson，而且各股独立*。

*证明（用联合 PMF 一步看出）。* 给定 $N = n$ 时，$(X_1, ..., X_k)$ 是多项分布；令 $n = sum x_i$，
#fx[$Pr(X_1 = x_1, ..., X_k = x_k) = e^(-lambda) frac(lambda^n, n!) dot frac(n!, x_1! dots.c x_k!) p_1^(x_1) dots.c p_k^(x_k) = product_(i=1)^k e^(-lambda p_i) frac((lambda p_i)^(x_i), x_i!)$]
最后一个等号用了 $sum p_i = 1$。右边是 $k$ 个 Poisson PMF 的乘积，所以*联合 = 边缘乘积*，既证明了每个 $X_i tilde "Pois"(lambda p_i)$，也证明了它们相互独立。

*反过来（条件化）。* 若 $X tilde "Pois"(lambda_1)$、$Y tilde "Pois"(lambda_2)$ 独立，令 $N = X + Y$，则
#fx[$N tilde "Pois"(lambda_1 + lambda_2), quad X | {N = n} tilde "Bin"(n, frac(lambda_1, lambda_1 + lambda_2))$]
证明就是离散卷积：$Pr(N = n) = sum_(k=0)^n e^(-lambda_1) lambda_1^k \/ k! dot e^(-lambda_2) lambda_2^(n-k) \/ (n-k)!$，再用二项式定理合并成 $e^(-(lambda_1 + lambda_2)) (lambda_1 + lambda_2)^n \/ n!$；条件 PMF 一除就得到二项概率。

*鸡生蛋模型是它的特例。* $N tilde "Pois"(lambda)$ 个蛋，每个以概率 $p$ 孵化。孵出的 $X tilde "Pois"(lambda p)$，没孵出的 $Y = N - X tilde "Pois"(lambda(1-p))$，且 $X,Y$ *独立*。这条结论在排队、保险、稀疏化题目里反复出现。

#warn["稀疏化后独立"只对*Poisson 总数*成立。若总数 $N = n$ 是固定常数，各分类计数是多项分布，彼此*负相关*；只有把 $N$ 也随机化、且 $N$ 是 Poisson 时，各股才独立。做题时先看清 $N$ 是"固定 $n$"还是"$"Pois"(lambda)$"。]

#ex([作业 10 · P1：Poisson 三分类的联合、独立与条件协方差])[
  #hwtag(10)
  包裹总数 $N tilde "Pois"(lambda)$；给定 $N = n$，每个包裹独立地以概率 $p_i$ 属于第 $i$ 类（$i = 1,2,3$，$p_1 + p_2 + p_3 = 1$）。令 $X_i$ 为第 $i$ 类包裹数。
  (a) 求 $(X_1, X_2, X_3)$ 的联合 PMF；(b) 证明 $X_i tilde "Pois"(lambda p_i)$ 且相互独立；(c) 令 $A = {X_1 + X_2 >= 1}$，求 $Cov(X_1, X_2 | A)$，并判断条件独立。
  #cn[读题：第 (a) 问是"全概率"：先乘 $Pr(N = n)$，再乘多项概率，阶乘会约掉。第 (c) 问的关键是 $1_A$：在 $A^c$ 上 $X_1 = X_2 = 0$，所以 $X_1 X_2 I_A = X_1 X_2$，于是 $E[X_1 X_2 | A] = E[X_1 X_2] \/ Pr(A)$，不用真的去算条件分布。]
  #eng[
    (a) Conditional on $N = n$, the vector is multinomial, so for $x_1 + x_2 + x_3 = n$,
    $Pr(X_1 = x_1, X_2 = x_2, X_3 = x_3) = e^(-lambda) frac(lambda^n, n!) dot frac(n!, x_1! x_2! x_3!) p_1^(x_1) p_2^(x_2) p_3^(x_3) = product_(i=1)^3 e^(-lambda p_i) frac((lambda p_i)^(x_i), x_i!)$.
    (b) The joint PMF in (a) is a product of three Poisson PMFs, so $X_i tilde "Pois"(lambda p_i)$ and $X_1, X_2, X_3$ are mutually independent.
    (c) Since $X_1 + X_2 tilde "Pois"(lambda(p_1 + p_2))$, we have $Pr(A) = 1 - e^(-lambda(p_1 + p_2))$. On $A^c$, $X_1 = X_2 = 0$, hence $X_1 X_2 I_A = X_1 X_2$ and
    $E[X_1 | A] = frac(E[X_1], Pr(A)) = frac(lambda p_1, Pr(A)), quad E[X_2 | A] = frac(lambda p_2, Pr(A)), quad E[X_1 X_2 | A] = frac(lambda^2 p_1 p_2, Pr(A))$.
    Therefore
    $Cov(X_1, X_2 | A) = frac(lambda^2 p_1 p_2, Pr(A)) - frac(lambda^2 p_1 p_2, Pr(A)^2) = -frac(lambda^2 p_1 p_2 e^(-lambda(p_1 + p_2)), (1 - e^(-lambda(p_1 + p_2)))^2) < 0$.
    Since the conditional covariance is nonzero, $X_1$ and $X_2$ are not conditionally independent given $A$.
  ]
]

#warn[作业答案在这里有一处笔误：联合 PMF 的因子写成 $e^(lambda p_i)$，应为 $e^(-lambda p_i)$（否则乘起来不等于 1）。考试写答案时用 $e^(-lambda p_i)$，并可用"令 $x_1 = x_2 = x_3 = 0$ 时概率为 $e^(-lambda)$"快速验算。]


=== 4.5.5 连续条件密度：先验均匀、条件均匀

#ex([连续混合：$Y tilde "Unif"(0,1)$，$X | Y=y tilde "Unif"(0,y)$])[
  设 $Y tilde "Unif"(0,1)$，给定 $Y = y$ 时 $X tilde "Unif"(0,y)$。求 $f_X(x)$、$E[X]$ 与 $Pr(Y > 1/2 | X = 1/4)$。
  #cn[读题：先写联合 $f_(X,Y)(x,y) = f_Y(y) f_(X|Y)(x|y) = 1 dot 1/y$，支撑 $0 < x < y < 1$。求 $f_X$ 时固定 $x$，$y$ 从 $x$ 到 1。条件密度 $f_(Y|X)$ 用联合除以 $f_X$，再在 $y > 1/2$ 上积分。]
  #eng[
    The joint density is $f_(X,Y)(x,y) = 1/y$ for $0 < x < y < 1$. Hence for $0 < x < 1$,
    $f_X(x) = integral_x^1 frac(1,y) dif y = -ln x$,
    and $integral_0^1 (-ln x) dif x = 1$. Therefore
    $E[X] = integral_0^1 x(-ln x) dif x = 1/4$,
    which also follows from $E[X] = E[E[X|Y]] = E[Y/2] = 1/4$. For the conditional probability, for $1/4 < y < 1$,
    $f_(Y|X)(y | 1/4) = frac(f_(X,Y)(1/4,y), f_X(1/4)) = frac(1/y, -ln(1/4)) = frac(1, y ln 4)$,
    so
    $Pr(Y > 1/2 | X = 1/4) = integral_(1/2)^1 frac(1, y ln 4) dif y = frac(ln 2, ln 4) = 1/2$.
  ]
]

#warn[连续条件密度的分母是 $f_X(x)$，不是 $1$；条件概率要在条件密度上再积分。另一个易错点：$f_X(x) = -ln x$ 在 $x -> 0$ 时趋于 $oo$，这是允许的（密度可以无界），只要积分为 1。]

== 4.6 变量替换与雅可比：换变量就要乘"伸缩因子"

已知 $(X,Y)$ 的联合 PDF，要求 $(T,R) = (g_1(X,Y), g_2(X,Y))$ 的联合 PDF，只有一条路：*把旧变量用新变量解出来，再乘雅可比行列式的绝对值*。一维时这个因子是 $|dif x \/ dif y|$，二维时是一个 $2 times 2$ 行列式。学生最常错的三处是：方向反了、忘记绝对值、忘记写新支撑。

=== 4.6.1 一维变量替换

设 $Y = g(X)$，$g$ 单调、可导、反函数 $x = g^(-1)(y)$ 存在，则
#fx[$f_Y(y) = f_X(g^(-1)(y)) dot |frac(dif, dif y) g^(-1)(y)|$]
步骤只有四步：*解反函数 → 求导 → 取绝对值 → 写新支撑*。

若 $g$ *不单调*，反函数不止一支，就要把各支的密度*相加*。最典型的例子是 $Y = X^2$：

#ex([非单调变换：$Y = X^2$，$X tilde N(0,1)$])[
  设 $X tilde N(0,1)$，$Y = X^2$。求 $f_Y(y)$。
  #cn[读题：$y > 0$ 时 $x = plus.minus sqrt(y)$ 两支，$dif x \/ dif y = plus.minus 1 \/ (2 sqrt(y))$，取绝对值后两支相同，所以是"一支的密度乘 2"。$y <= 0$ 时没有原像，密度为 0。]
  #eng[
    For $y > 0$ there are two branches $x = sqrt(y)$ and $x = -sqrt(y)$, each with $|dif x \/ dif y| = 1/(2 sqrt(y))$. Adding the two contributions,
    $f_Y(y) = f_X(sqrt(y)) frac(1, 2 sqrt(y)) + f_X(-sqrt(y)) frac(1, 2 sqrt(y)) = frac(1, sqrt(2 pi y)) e^(-y/2), quad y > 0$,
    and $f_Y(y) = 0$ for $y <= 0$. This is the chi-square distribution with one degree of freedom.
  ]
]

*对数正态（lognormal）*是另一道常考小题：若 $X tilde N(mu, sigma^2)$，$Y = e^X$，则 $x = ln y$、$dif x \/ dif y = 1/y$，于是
#fx[$f_Y(y) = frac(1, y sigma sqrt(2 pi)) exp(-frac((ln y - mu)^2, 2 sigma^2)), quad y > 0$]

=== 4.6.2 二维变量替换：雅可比行列式

设 $T = g_1(X,Y)$、$R = g_2(X,Y)$，在支撑上可逆，反解为 $x = x(t,r)$、$y = y(t,r)$。定义#term("雅可比行列式", "Jacobian determinant")
#fx[$J = det frac(partial (x,y), partial (t,r)) = det mat(x_t, x_r; y_t, y_r) = x_t y_r - x_r y_t$]
则
#fx[$f_(T,R)(t,r) = f_(X,Y)(x(t,r), y(t,r)) dot |J|$]

*六步流程（考场上按顺序写，一步都不要跳）：*

+ 写出变换 $t = g_1(x,y)$、$r = g_2(x,y)$ 与旧支撑；
+ 反解出 $x = x(t,r)$、$y = y(t,r)$（通常是一次方程，别怕）；
+ 算四个偏导，组成行列式，*取绝对值*；
+ 把 $x(t,r), y(t,r)$ 代入 $f_(X,Y)$；
+ 用旧支撑推出新支撑（把 $x,y$ 的不等式换成 $t,r$ 的不等式，*必须画图*）；
+ 验算 $integral.double f_(T,R) = 1$。

#warn[三个致命错误：① 用了"正向"雅可比 $partial (t,r) \/ partial (x,y)$——公式里要的是*反解*的 $partial (x,y) \/ partial (t,r)$；若只会算正向，就取倒数 $|J| = 1 \/ |det partial (t,r) \/ partial (x,y)|$。② 忘记绝对值，算出负密度。③ 只换密度不换支撑，把新变量的范围仍写成旧范围——这是丢分最多的一步。]

=== 4.6.3 作业 10 P5：$T = X + Y$，$R = X/(X+Y)$

#ex([作业 10 · P5：指数变量的和与比例])[
  #hwtag(10)
  设 $X tilde "Expo"(lambda)$、$Y tilde "Expo"(mu)$ 独立。令 $T = X + Y$，$R = X/(X+Y)$。
  (a) 求 $(T,R)$ 的联合 PDF；(b) 求 $f_R(r)$ 与 $Pr(R > 1/2)$；(c) 问 $lambda$ 与 $mu$ 满足什么条件时 $T$ 与 $R$ 独立。
  #cn[读题：反解是线性方程组 $x = t r$、$y = t(1-r)$；雅可比行列式算出来是 $-t$，取绝对值 $t$。$(T,R)$ 的支撑是 $t > 0, 0 < r < 1$——这是矩形，但密度里 $e^(-(lambda-mu) t r)$ 把 $t$ 与 $r$ 耦合了，所以不一定独立。]
  #eng[
    (a) The inverse map is $x = t r$, $y = t(1-r)$, with $t > 0$ and $0 < r < 1$. The Jacobian is
    $J = det mat(partial x \/ partial t, partial x \/ partial r; partial y \/ partial t, partial y \/ partial r) = det mat(r, t; 1-r, -t) = -r t - t(1-r) = -t$,
    so $|J| = t$. Since $f_(X,Y)(x,y) = lambda e^(-lambda x) mu e^(-mu y)$,
    $f_(T,R)(t,r) = lambda mu t exp(-lambda t r - mu t(1-r)) = lambda mu t exp(-t[mu + (lambda - mu)r]), quad t > 0, quad 0 < r < 1$.
    (b) Integrate out $t$. With $a = mu + (lambda - mu)r > 0$,
    $f_R(r) = integral_0^oo lambda mu t e^(-a t) dif t = frac(lambda mu, a^2) = frac(lambda mu, [mu + (lambda - mu)r]^2), quad 0 < r < 1$.
    Hence
    $Pr(R > 1/2) = integral_(1/2)^1 frac(lambda mu, [mu + (lambda - mu)r]^2) dif r = frac(mu, lambda + mu)$.
    (c) $T$ and $R$ are independent iff $f_(T,R)(t,r)$ factors into a function of $t$ times a function of $r$. The exponent is $-mu t - (lambda - mu) t r$, so this happens iff $lambda = mu$. In that case $f_(T,R)(t,r) = lambda^2 t e^(-lambda t) dot 1$, i.e. $T tilde "Gamma"(2, lambda)$ and $R tilde "Unif"(0,1)$, independent. For $lambda != mu$, the conditional density
    $f_(R|T)(r|t) = frac((lambda - mu) t e^(-(lambda - mu) t r), 1 - e^(-(lambda - mu)t))$
    depends on $t$, so they are not independent.
  ]
]

=== 4.6.4 Box-Muller：雅可比恰好等于 1

设 $U tilde "Unif"(0, 2 pi)$、$T tilde "Expo"(1)$ 独立，令
#fx[$X = sqrt(2T) cos U, quad Y = sqrt(2T) sin U$]
反解 $t = (x^2 + y^2)/2$、$u = arctan(y/x)$（按象限取角）。直接算
#fx[$det frac(partial (x,y), partial (t,u)) = det mat(frac(cos u, sqrt(2t)), -sqrt(2t) sin u; frac(sin u, sqrt(2t)), sqrt(2t) cos u) = cos^2 u + sin^2 u = 1$]
所以
#fx[$f_(X,Y)(x,y) = f_(T,U)((x^2+y^2)/2, u) dot 1 = frac(1, 2 pi) e^(-(x^2+y^2)/2) = frac(1, sqrt(2 pi)) e^(-x^2/2) dot frac(1, sqrt(2 pi)) e^(-y^2/2)$]
即 $X,Y$ iid $N(0,1)$。这就是*Box-Muller 方法*：用两个均匀/指数随机数造一对独立标准正态。考场上只需写出"雅可比行列式为 1、联合密度分解成两个标准正态"这两句。

== 4.7 卷积：两个独立变量相加

已知 $X,Y$ 的分布，求 $T = X + Y$ 的分布，就是#term("卷积", "convolution")。它本质上是变量替换的一个特例（取 $T = X+Y$、$R = X$，雅可比为 1，再把 $R$ 积掉），但考场上有一套固定的写法：*固定 $x$，让 $y = t - x$，对 $x$ 积分*；积分限来自"$x$ 在 $X$ 的支撑内、$t-x$ 在 $Y$ 的支撑内"这两个条件的交集。

=== 4.7.1 离散与连续卷积公式

*离散：*
#fx[$p_T(t) = sum_x p_X(x) p_Y(t - x)$]
*连续：*
#fx[$f_T(t) = integral_(-oo)^(+oo) f_X(x) f_Y(t - x) dif x = integral_(-oo)^(+oo) f_X(t - y) f_Y(y) dif y$]

*为什么长这样。* 令 $T = X + Y$、$R = X$，反解 $x = r$、$y = t - r$，雅可比
#fx[$det frac(partial (x,y), partial (t,r)) = det mat(0, 1; 1, -1) = -1, quad |J| = 1$]
所以 $f_(T,R)(t,r) = f_X(r) f_Y(t-r)$，再对 $r$ 积分就得到 $f_T(t)$。*独立性在这里是必需的*：只有独立时联合密度才能拆成 $f_X(r) f_Y(t-r)$。

#warn[卷积的三个前提，少一个就会算错：① $X,Y$ *独立*（否则要用联合密度 $f_(X,Y)(x, t-x)$）；② 两个密度都写成*带指示函数*的形式，或明确写出各自的支撑；③ 最后按 $t$ 的取值*分段*——分段点就是两个支撑端点的和。]

=== 4.7.2 两个 $U(0,1)$ 相加：三角形分布

设 $X,Y$ iid $tilde "Unif"(0,1)$，$T = X + Y$。两个密度都只在 $(0,1)$ 上为 1，所以
#fx[$f_T(t) = integral_(-oo)^(+oo) bold(1)_({0 < x < 1}) bold(1)_({0 < t - x < 1}) dif x$]
被积函数为 1 的 $x$ 必须同时满足 $0 < x < 1$ 与 $t - 1 < x < t$，即
#fx[$x in (0,1) inter (t-1, t)$]
卷积值就是*这个交集区间的长度*。按 $t$ 分段：

#table(columns: (auto, auto, auto, auto), inset: (x: 6pt, y: 3pt),
  [$t$ 的范围], [交集 $(0,1) inter (t-1,t)$], [长度], [$f_T(t)$],
  [$t <= 0$], [空集], [0], [0],
  [$0 < t <= 1$], [$(0, t)$], [$t$], [$t$],
  [$1 < t < 2$], [$(t-1, 1)$], [$2 - t$], [$2 - t$],
  [$t >= 2$], [空集], [0], [0],
)

即
#fx[$f_T(t) = cases(t & 0 < t <= 1, 2 - t & 1 < t < 2, 0 & "otherwise".)$]
验算：$integral_0^1 t dif t + integral_1^2 (2-t) dif t = 1/2 + 1/2 = 1$，且在 $t=1$ 处两段都等于 1，连续。图形是一个底边 $[0,2]$、顶点在 $(1,1)$ 的三角形——*两个均匀相加不再是均匀，而是"中间厚、两头薄"*。

#tip[记不住分段点？画两条线段：$X$ 的支撑是 $(0,1)$，$Y$ 的支撑是 $(0,1)$。固定 $t$，把 $Y$ 的支撑平移成 $(t-1, t)$，看它与 $(0,1)$ 的重叠长度。$t$ 从 0 走到 1 时重叠从 0 长到 1；从 1 走到 2 时重叠从 1 缩到 0。分段点自然就是 $t=1$ 和 $t=2$。]

=== 4.7.3 指数 + 指数 = Gamma

设 $X tilde "Expo"(lambda)$、$Y tilde "Expo"(mu)$ 独立，$T = X + Y$。两个密度都只在 $t > 0$ 时有值，且 $0 < x < t$：
#fx[$f_T(t) = integral_0^t lambda e^(-lambda x) mu e^(-mu(t-x)) dif x = lambda mu e^(-mu t) integral_0^t e^(-(lambda - mu)x) dif x$]

*若 $lambda != mu$：*
#fx[$f_T(t) = frac(lambda mu, lambda - mu)(e^(-mu t) - e^(-lambda t)), quad t > 0$]
*若 $lambda = mu$：* 积分变成 $integral_0^t dif x = t$，于是
#fx[$f_T(t) = lambda^2 t e^(-lambda t), quad t > 0$]
这正是 $"Gamma"(2, lambda)$ 的密度。更一般地，$n$ 个 iid $"Expo"(lambda)$ 之和服从 $"Gamma"(n, lambda)$：
#fx[$f_T(t) = frac(lambda^n t^(n-1) e^(-lambda t), (n-1)!), quad t > 0$]
4.6 节 P5(c) 已经遇到这个结论：当 $lambda = mu$ 时 $T = X+Y tilde "Gamma"(2,lambda)$，且 $T$ 与比例 $R = X/(X+Y)$ 独立。

#warn[指数卷积的上下限是 $0$ 到 $t$，不是 $0$ 到 $oo$：因为 $y = t - x > 0$ 要求 $x < t$。若写成 $integral_0^oo$，会多算 $x > t$ 的部分（那里 $y < 0$，密度为 0）。这是卷积分段之外第二个高频错误。]


=== 4.7.4 离散卷积：Poisson 与二项

离散卷积 $p_T(t) = sum_x p_X(x) p_Y(t-x)$ 的两个标准结果，选择题和填空题直接可用：

+ *Poisson 相加：* 若 $X tilde "Pois"(lambda_1)$、$Y tilde "Pois"(lambda_2)$ 独立，则 $X + Y tilde "Pois"(lambda_1 + lambda_2)$。
+ *二项相加（同 $p$）：* 若 $X tilde "Bin"(m,p)$、$Y tilde "Bin"(n,p)$ 独立，则 $X + Y tilde "Bin"(m+n,p)$。

#ex([离散卷积：Poisson 相加])[
  设 $X tilde "Pois"(lambda_1)$、$Y tilde "Pois"(lambda_2)$ 独立，证明 $X + Y tilde "Pois"(lambda_1 + lambda_2)$。
  #cn[读题：直接套离散卷积，再用二项式定理把 $sum_(k=0)^n binom(n,k) lambda_1^k lambda_2^(n-k)$ 合成 $(lambda_1+lambda_2)^n$。]
  #eng[
    For $n >= 0$,
    $Pr(X+Y = n) = sum_(k=0)^n e^(-lambda_1) frac(lambda_1^k, k!) e^(-lambda_2) frac(lambda_2^(n-k), (n-k)!) = e^(-(lambda_1+lambda_2)) frac((lambda_1+lambda_2)^n, n!)$,
    where the last step uses the binomial theorem. Hence $X+Y tilde "Pois"(lambda_1+lambda_2)$.
  ]
]


=== 4.7.5 卷积的 CDF 法：先算面积再求导

卷积公式不是唯一解法。若 $X,Y$ 独立且密度简单，可以先算
#fx[$F_T(t) = Pr(X + Y <= t) = integral.double_(x+y <= t) f_X(x) f_Y(y) dif x dif y$]
再对 $t$ 求导得到 $f_T(t)$。对两个 $U(0,1)$，区域 $x+y <= t$ 是正方形里的三角形：$0<t<=1$ 时面积 $t^2/2$；$1<t<2$ 时面积 $1 - (2-t)^2/2$。于是
#fx[$F_T(t) = cases(0 & t <= 0, t^2/2 & 0 < t <= 1, 1 - (2-t)^2/2 & 1 < t < 2, 1 & t >= 2)$]
求导正好得到 4.7.2 的 $t$ 与 $2-t$。*CDF 法的好处是不用记卷积公式，坏处是要会算区域面积*；两种方法至少掌握一种，另一种用来验算。

== 4.8 二元正态与多元正态：唯一"不相关就独立"的联合分布

#term("多元正态", "multivariate normal, MVN")是本章、也是整门课最重要的联合分布：它的边缘、条件、线性变换、独立性全部有闭式公式，而且 2023 Q4 整整 20 分就考它。理解它的最好方式不是背 PDF，而是记住一句构造：*iid 标准正态经过线性变换，就是 MVN*。

=== 4.8.1 定义与构造

*定义（线性组合版）。* 随机向量 $bold(X) = (X_1, ..., X_n)$ 服从多元正态，若对任意常数向量 $bold(a)$，线性组合 $bold(a)^T bold(X)$ 都是一元正态（允许退化）。这个定义的好处是：*要证明一个向量是 MVN，只需证明它的任意线性组合是正态*；2023 Q4(a) 用的就是这条。

*构造（考场最常用）。* 设 $Z_1, ..., Z_n$ iid $tilde N(0,1)$，$A$ 是 $n times n$ 常数矩阵，$bold(mu)$ 是常数向量，令
#fx[$bold(X) = A bold(Z) + bold(mu)$]
则 $bold(X) tilde N_n(bold(mu), Sigma)$，其中
#fx[$E[bold(X)] = bold(mu), quad Cov(bold(X)) = Sigma = A A^T$]
更一般地，仿射变换保持 MVN：$B bold(X) + bold(c) tilde N(B bold(mu) + bold(c), B Sigma B^T)$。

*联合 MGF：*
#fx[$M_bold(X)(bold(t)) = exp(bold(t)^T bold(mu) + 1/2 bold(t)^T Sigma bold(t))$]
它和一元正态的 $exp(mu t + sigma^2 t^2 \/ 2)$ 完全同构，只是标量换成向量/矩阵。*判断"是不是 MVN"时，MGF 是最快的工具*：若算出的 MGF 能写成这个形式，就是 MVN；若出现 $t^4$ 之类，就不是（4.8.5 的混合正态正是如此）。

#warn[“每个边缘都是正态”*不能*推出“联合是 MVN”。作业 10 P3 的混合正态就是反例：$X,Y$ 各自都是 $N(0,1)$，但 $(X,Y)$ 不是二元正态。要证 MVN，必须证*任意线性组合*正态，或证"它是 iid 正态的线性变换"。]

=== 4.8.2 二元正态的 PDF

设 $(X,Y) tilde N_2(mu_X, mu_Y, sigma_X^2, sigma_Y^2, rho)$，即 $E[X] = mu_X$、$E[Y] = mu_Y$、$Var(X) = sigma_X^2$、$Var(Y) = sigma_Y^2$、$Corr(X,Y) = rho$。联合 PDF 为
#fx[$f_(X,Y)(x,y) = frac(1, 2 pi sigma_X sigma_Y sqrt(1 - rho^2)) exp(-frac(Q(x,y), 2(1-rho^2)))$]
#fx[$Q(x,y) = frac((x-mu_X)^2, sigma_X^2) - 2 rho frac((x-mu_X)(y-mu_Y), sigma_X sigma_Y) + frac((y-mu_Y)^2, sigma_Y^2)$]
标准情形 $mu_X = mu_Y = 0$、$sigma_X = sigma_Y = 1$ 时简化为
#fx[$f_(X,Y)(x,y) = frac(1, 2 pi sqrt(1 - rho^2)) exp(-frac(x^2 - 2 rho x y + y^2, 2(1 - rho^2)))$]
$x^2 - 2rho x y + y^2 = "常数"$ 是椭圆；$rho > 0$ 时椭圆沿 $y = x$ 方向倾斜，$rho < 0$ 时沿 $y = -x$ 倾斜，$|rho|$ 越接近 1 椭圆越扁。

*这个 PDF 怎么来的（一句话）。* 从 $Z_1,Z_2$ iid $N(0,1)$ 出发，令
#fx[$X = sigma_X Z_1 + mu_X, quad Y = sigma_Y(rho Z_1 + sqrt(1-rho^2) Z_2) + mu_Y$]
反解 $z_1 = (x-mu_X)\/sigma_X$、$z_2 = [(y-mu_Y)\/sigma_Y - rho z_1]\/sqrt(1-rho^2)$，雅可比行列式的绝对值是 $1\/(sigma_X sigma_Y sqrt(1-rho^2))$；把 $z_1^2 + z_2^2$ 展开、乘以这个因子，就得到上面的 PDF。*考场上不必每次重推，但要知道分母里的 $sqrt(1-rho^2)$ 来自这个雅可比。*

=== 4.8.3 条件分布：$E[Y|X]$ 与 $Var[Y|X]$

二元正态最重要的性质是"条件分布仍是正态，且条件均值是 $X$ 的线性函数、条件方差是常数"：
#fx[$Y | {X = x} tilde N(mu_Y + rho frac(sigma_Y, sigma_X)(x - mu_X), quad sigma_Y^2(1 - rho^2))$]
于是
#fx[$E[Y | X = x] = mu_Y + rho frac(sigma_Y, sigma_X)(x - mu_X), quad Var[Y | X = x] = sigma_Y^2(1 - rho^2)$]

*怎么记。* 把 $Y$ 写成"$X$ 的线性部分 + 独立残差"：
#fx[$Y = mu_Y + rho frac(sigma_Y, sigma_X)(X - mu_X) + sigma_Y sqrt(1 - rho^2) Z$]
其中 $Z tilde N(0,1)$ 且与 $X$ 独立。
这个分解直接给出：给定 $X = x$ 后，右边只剩常数加 $Z$，所以条件均值是前两项、条件方差是 $(sigma_Y sqrt(1-rho^2))^2 = sigma_Y^2(1-rho^2)$。它也说明*条件方差与 $x$ 无关*——这是正态特有的"同方差"性质，第 5 章的线性回归模型就建立在这条上。

#tip[三个特殊值：$rho = 0$ 时 $E[Y|X] = mu_Y$、$Var[Y|X] = sigma_Y^2$（知道 $X$ 对预测 $Y$ 毫无帮助）；$|rho| = 1$ 时条件方差为 0（$Y$ 被 $X$ 完全线性决定）；$rho > 0$ 时 $X$ 高于均值则预测 $Y$ 也高于均值。]

=== 4.8.4 对 MVN，$rho = 0$ 与独立等价

*若 $rho = 0$：* 把 $rho = 0$ 代入 4.8.2 的 PDF，指数变成 $-(x-mu_X)^2\/(2sigma_X^2) - (y-mu_Y)^2\/(2sigma_Y^2)$，联合 PDF 分解成两个一元正态 PDF 的乘积，所以独立。

*若独立：* 独立 ⇒ $Cov = 0$ ⇒ $rho = 0$。两个方向合起来：*对二元正态，独立 ⇔ 不相关*。

更一般地，对 MVN，*两个分块独立 ⇔ 它们的互协方差矩阵为 0*。用 MGF 看最清楚：若 $Sigma$ 是分块对角 $mat(Sigma_11, 0; 0, Sigma_22)$，则
#fx[$M(bold(t)_1, bold(t)_2) = exp(bold(t)_1^T bold(mu)_1 + 1/2 bold(t)_1^T Sigma_11 bold(t)_1) dot exp(bold(t)_2^T bold(mu)_2 + 1/2 bold(t)_2^T Sigma_22 bold(t)_2)$]
MGF 分解 ⇒ 联合分布分解 ⇒ 独立。

#warn[这条等价*只对 MVN*成立。一般的联合分布里，"不相关"只排除线性关系，排除不了非线性关系（4.4.3 的 $Y = |X|$）；"边缘正态"也推不出"联合正态"（4.8.5 的混合正态）。考试时写"因为 $(X,Y)$ 联合正态且 $Cov = 0$，所以独立"才是完整的；只写"$Cov = 0$，所以独立"会被扣逻辑分。]

=== 4.8.5 真题演练：2023 Q4（20 分，二元正态全流程）

#ex([2023 期末 · Q4：由 iid 标准正态构造二元正态])[
  设 $Z_1, Z_2$ iid $tilde N(0,1)$，$sigma_X, sigma_Y > 0$，$-1 < rho < 1$，定义
  $X = sigma_X Z_1 + mu_X, quad Y = sigma_Y(rho Z_1 + sqrt(1-rho^2) Z_2) + mu_Y$.
  (a) 证明 $(X,Y)$ 服从二元正态；(b) 证明 $Corr(X,Y) = rho$；(c) 写出 $(X,Y)$ 的联合 PDF；(d) 求 $E[Y|X]$ 与 $Var[Y|X]$。
  #cn[读题：这题的四问就是 4.8.1–4.8.3 的依次复述。(a) 把 $(X,Y)$ 写成矩阵 $A (Z_1,Z_2)^T + mu$；(b) 算 $Cov$ 时用 $Z_1,Z_2$ 独立、方差为 1；(c) 直接套 4.8.2 的公式，或把 $A$ 的行列式与 $z_1^2+z_2^2$ 代进去；(d) 套 4.8.3 的条件公式。]
  #eng[
    (a) Write
    $binom(X, Y) = mat(sigma_X, 0; sigma_Y rho, sigma_Y sqrt(1-rho^2)) binom(Z_1, Z_2) + binom(mu_X, mu_Y) = A bold(Z) + bold(mu)$.
    Since $bold(Z) tilde N_2(0, I)$ and $(X,Y)$ is an affine transformation of $bold(Z)$, $(X,Y)$ is bivariate normal with mean $bold(mu)$ and covariance $A A^T$.
    (b) From $A A^T$ (or directly from $Z_1, Z_2$ being independent with unit variance),
    $Var(X) = sigma_X^2, quad Var(Y) = sigma_Y^2(rho^2 + (1-rho^2)) = sigma_Y^2, quad Cov(X,Y) = sigma_X sigma_Y rho$.
    Hence $Corr(X,Y) = Cov(X,Y)\/(sigma_X sigma_Y) = rho$.
    (c) By (a) and the bivariate normal density formula,
    $f_(X,Y)(x,y) = frac(1, 2 pi sigma_X sigma_Y sqrt(1-rho^2)) exp(-frac(Q(x,y), 2(1-rho^2)))$, where $Q(x,y)$ is the quadratic form defined in 4.8.2.
    (d) Since $(X,Y)$ is bivariate normal,
    $E[Y | X = x] = mu_Y + rho frac(sigma_Y, sigma_X)(x - mu_X), quad Var[Y | X = x] = sigma_Y^2(1 - rho^2)$.
  ]
]

=== 4.8.6 作业 10 P3：混合二元正态（不相关但不独立、且不是 MVN）

#ex([作业 10 · P3：$S = plus.minus 1$ 的混合正态])[
  #hwtag(10)
  设 $S$ 以 $1/2$ 取 $plus.minus 1$，给定 $S = s$ 时 $(X,Y) tilde N_2(0, 0, 1, 1, s rho)$，其中 $0 < rho < 1$。
  (a) 求 $X,Y$ 的边缘分布与 $Cov(X,Y)$；(b) 求后验概率 $Pr(S = 1 | X = x, Y = y)$；(c) 求 $X+Y$ 的 MGF，证明 $(X,Y)$ 不是二元正态，并证明 $X,Y$ 不独立。
  #cn[读题：这是"边缘正态 + 不相关，但联合不正态、也不独立"的标准反例。给定 $S$ 时联合密度是二元正态；$S$ 只有两个取值，所以边缘是把两个二元正态按 $1/2$ 混合，混合后仍是标准正态（因为两个分量的边缘都是 $N(0,1)$）。$Cov = 0$ 来自 $E[X Y|S] = s rho$ 对 $S$ 平均为 0。]
  #eng[
    (a) Given $S = s$, both $X$ and $Y$ are $N(0,1)$, so the marginal of $X$ is
    $f_X(x) = 1/2 phi(x) + 1/2 phi(x) = phi(x)$,
    and similarly $f_Y(y) = phi(y)$. Also $E[X] = E[Y] = 0$ and
    $E[X Y] = E[E[X Y | S]] = E[S rho] = rho(1/2) + (-rho)(1/2) = 0$,
    so $Cov(X,Y) = 0$.
    (b) By Bayes' rule, with $phi_2^s$ the bivariate normal density with correlation $s rho$,
    $Pr(S = 1 | X = x, Y = y) = frac((1/2) phi_2^+(x,y), (1/2) phi_2^+(x,y) + (1/2) phi_2^-(x,y)) = frac(1, 1 + exp(-2 rho x y \/ (1 - rho^2)))$.
    (c) Given $S = s$, $X + Y tilde N(0, 2 + 2 s rho)$, so
    $E[e^(t(X+Y)) | S = s] = exp((1 + s rho) t^2)$.
    Averaging over $S = plus.minus 1$,
    $M_(X+Y)(t) = 1/2 e^((1+rho)t^2) + 1/2 e^((1-rho)t^2) = e^(t^2) cosh(rho t^2)$.
    A normal MGF has the form $exp(mu t + sigma^2 t^2 \/ 2)$ and contains no $t^4$ term, whereas $cosh(rho t^2) = 1 + rho^2 t^4 \/ 2 + dots.c$; hence $X+Y$ is not normal. Since a linear combination of a bivariate normal vector must be normal, $(X,Y)$ is not bivariate normal. If $X,Y$ were independent, then $M_(X+Y)(t) = M_X(t) M_Y(t) = e^(t^2/2) e^(t^2/2) = e^(t^2)$, which contradicts $e^(t^2) cosh(rho t^2)$ for $rho > 0$. Therefore $X$ and $Y$ are not independent, despite $Cov(X,Y) = 0$.
  ]
]

#warn[这题把三个概念分得很清楚：*边缘正态*（$X,Y$ 各自都是）、*不相关*（$Cov = 0$）、*联合正态*（不是）。考试若问"$X,Y$ 是否独立"，只算 $Cov = 0$ 就下结论是错的；必须像 (c) 那样用 MGF 或条件分布说明联合结构。]


=== 4.8.7 条件公式的推导：配方

把 4.8.2 的二次型记为 $Q(x,y)$。对 $y$ 配方：
#fx[$Q(x,y) = frac(1, sigma_Y^2)(y - mu_Y - rho frac(sigma_Y, sigma_X)(x - mu_X))^2 + frac(1 - rho^2, sigma_X^2)(x - mu_X)^2$]
代回联合密度：
#fx[$f_(X,Y)(x,y) = frac(1, sqrt(2 pi) sigma_X) e^(-frac((x-mu_X)^2, 2 sigma_X^2)) dot frac(1, sqrt(2 pi) sigma_Y sqrt(1-rho^2)) exp(-frac((y - mu_Y - rho frac(sigma_Y, sigma_X)(x - mu_X))^2, 2 sigma_Y^2(1-rho^2)))$]
第一个因子正好是 $f_X(x)$，所以
#fx[$f_(Y|X)(y|x) = frac(f_(X,Y)(x,y), f_X(x)) = frac(1, sqrt(2 pi) sigma_Y sqrt(1-rho^2)) exp(-frac((y - mu_Y - rho frac(sigma_Y, sigma_X)(x - mu_X))^2, 2 sigma_Y^2(1-rho^2)))$]
这就是 $N(mu_Y + rho sigma_Y \/ sigma_X (x - mu_X), sigma_Y^2(1-rho^2))$。*配方是"为什么条件均值是线性的、条件方差是常数"的最直接证明*；2023 Q4(d) 若要求推导，就写这一步。


=== 4.8.8 多元正态的线性变换与分块公式（选学，简答题可用）

*线性变换。* 若 $bold(X) tilde N_n(bold(mu), Sigma)$，$A$ 是 $m times n$ 矩阵，则
#fx[$A bold(X) + bold(b) tilde N_m(A bold(mu) + bold(b), A Sigma A^T)$]
这条性质说明：*MVN 经过线性变换仍是 MVN*，均值按线性变、协方差按 $A Sigma A^T$ 变。2023 Q4(a) 与作业 10 P4(a) 都是它的特例。

*分块公式。* 把 $bold(X)$ 分成两块 $bold(X)_1, bold(X)_2$，对应地
#fx[$bold(mu) = binom(bold(mu)_1, bold(mu)_2), quad Sigma = mat(Sigma_11, Sigma_12; Sigma_21, Sigma_22)$]
则边缘与条件分别为
#fx[$bold(X)_1 tilde N(bold(mu)_1, Sigma_11)$]
#fx[$bold(X)_1 | {bold(X)_2 = bold(x)_2} tilde N(bold(mu)_1 + Sigma_12 Sigma_22^(-1)(bold(x)_2 - bold(mu)_2), quad Sigma_11 - Sigma_12 Sigma_22^(-1) Sigma_21)$]
把 $2 times 2$ 的情形代进去，就是 4.8.3 的 $E[Y|X]$ 与 $Var[Y|X]$；条件协方差 $Sigma_11 - Sigma_12 Sigma_22^(-1) Sigma_21$ 在标量情形正是 $sigma_Y^2(1-rho^2)$。

#ex([分块公式小例：$Y_1 = X_1 + X_2$，$Y_2 = X_2 + X_3$])[
  设 $X_1, X_2, X_3$ iid $tilde N(0,1)$，令 $Y_1 = X_1 + X_2$、$Y_2 = X_2 + X_3$。求 $(Y_1,Y_2)$ 的协方差矩阵、$Corr(Y_1,Y_2)$，以及 $E[Y_1|Y_2=y]$ 与 $Var[Y_1|Y_2=y]$。
  #cn[读题：$Y_1,Y_2$ 共享 $X_2$，所以协方差是 $Var(X_2)=1$；各自方差是 2。套分块公式时 $Sigma_11=2$、$Sigma_12=1$、$Sigma_22=2$。]
  #eng[
    We have $Var(Y_1) = Var(Y_2) = 2$ and $Cov(Y_1,Y_2) = Var(X_2) = 1$, so
    $Sigma = mat(2, 1; 1, 2), quad Corr(Y_1,Y_2) = frac(1, sqrt(2) sqrt(2)) = 1/2$.
    By the conditional formula,
    $E[Y_1 | Y_2 = y] = 0 + 1 dot (1/2)(y - 0) = y/2$,
    and
    $Var[Y_1 | Y_2 = y] = 2 - 1 dot (1/2) dot 1 = 3/2$.
  ]
]

== 4.9 作业原题精讲：MVN 线性组合与分段卷积

本节两道题是期末的"综合题模板"：P4 把"线性变换 + 协方差 + 条件化"串成一条线，P6 把"卷积 + 分段 + 条件密度"串成一条线。两题都能独立成 15–20 分的大题。

=== 4.9.1 作业 10 P4：三个正态的线性组合与条件化

#ex([作业 10 · P4：$X = Z_1 + Z_2$，$Y = Z_1 + 2Z_2 + 3Z_3$，$W = Z_2 + Z_3$])[
  #hwtag(10)
  设 $Z_1, Z_2, Z_3$ iid $tilde N(0,1)$，定义
  $X = Z_1 + Z_2, quad Y = Z_1 + 2Z_2 + 3Z_3, quad W = Z_2 + Z_3$.
  (a) 写出 $(X,Y,W)$ 的均值向量、协方差矩阵与联合 MGF；(b) 求常数 $a,b$ 使 $R = Y - a X - b W$ 与 $(X,W)$ 独立，并给出 $R$ 的分布；(c) 求 $Pr(Y > 0 | X = 1, W = 0)$。
  #cn[读题：把 $(X,Y,W)$ 写成 $A bold(Z)$，协方差就是 $A A^T$，MGF 就是 $exp(1/2 bold(t)^T Sigma bold(t))$。第 (b) 问的"独立"不是靠肉眼，而是靠"联合正态 + 互协方差为 0"；解两个线性方程即可。第 (c) 问把 $Y$ 写成 $R + (1/3)X + (7/3)W$，条件化后只剩 $R$。]
  #eng[
    (a) With $bold(Z) = (Z_1, Z_2, Z_3)^T$,
    $binom(X, Y, W) = mat(1, 1, 0; 1, 2, 3; 0, 1, 1) bold(Z) = A bold(Z)$.
    Hence $E[(X,Y,W)] = 0$ and
    $Sigma = A A^T = mat(2, 3, 1; 3, 14, 5; 1, 5, 2)$.
    The joint MGF is, with $bold(t) = (s, t, r)^T$,
    $M(s,t,r) = exp(1/2 bold(t)^T Sigma bold(t)) = exp(s^2 + 7t^2 + r^2 + 3 s t + s r + 5 t r)$.
    (b) Write $R = (1-a)Z_1 + (2-a-b)Z_2 + (3-b)Z_3$. Since $Cov(Z_i,Z_j) = delta_(i j)$,
    $Cov(R,X) = (1-a) + (2-a-b) = 3 - 2a - b$,
    $Cov(R,W) = (2-a-b) + (3-b) = 5 - a - 2b$.
    Setting both to zero gives $a = 1/3$, $b = 7/3$. Then
    $R = 2/3(Z_1 - Z_2 + Z_3) tilde N(0, 4/3)$.
    Since $(R,X,W)$ is jointly normal (a linear transformation of $bold(Z)$) and $R$ has zero covariance with both $X$ and $W$, $R$ is independent of $(X,W)$.
    (c) From the definition of $R$, $Y = R + (1/3)X + (7/3)W$. Given $X = 1$ and $W = 0$,
    $Y = R + 1/3 tilde N(1/3, 4/3)$,
    because $R$ is independent of $(X,W)$. Therefore
    $Pr(Y > 0 | X = 1, W = 0) = Pr(R > -1/3) = Pr(Z > -frac(1/3, sqrt(4/3))) = Phi(frac(sqrt(3), 6))$.
  ]
]

=== 4.9.2 作业 10 P6：$X + Y$ 与 $X + Y + Z$ 的分段卷积

#ex([作业 10 · P6：两个均匀之和，再加一个均匀])[
  #hwtag(10)
  设 $X,Y tilde "Unif"(0,1)$、$Z tilde "Unif"(0,2)$ 相互独立。令 $S = X + Y$，$T = X + Y + Z$。
  (a) 求 $f_S(s)$；(b) 求 $f_T(t)$（写清每段积分限）；(c) 求 $Pr(T > 3)$ 与 $Pr(S > 1 | T = 3/2)$。
  #cn[读题：$S$ 就是 4.7.2 的三角形。求 $T$ 时把 $Z$ 的密度 $1/2$ 提出，$f_T(t) = (1/2) integral f_S(s) dif s$，积分限是 $s in (0,2) inter (t-2,t)$；再叠加 $f_S$ 在 $s=1$ 的折点，分段点就是 $t = 1,2,3$。第 (c) 问的条件密度正比于联合密度，注意 $s>1$ 时 $f_S(s) = 2-s$。]
  #eng[
    (a) From 4.7.2, $f_S(s) = s$ for $0 < s <= 1$ and $f_S(s) = 2-s$ for $1 < s < 2$.
    (b) Since $f_Z(z) = 1/2$ on $(0,2)$,
    $f_T(t) = integral f_S(s) f_Z(t-s) dif s = 1/2 integral_(max(0,t-2))^(min(2,t)) f_S(s) dif s$.
    We split at $t = 1, 2, 3$, where the limits or the branch of $f_S$ change.
    For $0 < t <= 1$: $s in (0,t)$ and $f_S(s) = s$, so $f_T(t) = 1/2 integral_0^t s dif s = t^2/4$.
    For $1 < t <= 2$: $s in (0,t)$, split at $s = 1$:
    $f_T(t) = 1/2(integral_0^1 s dif s + integral_1^t (2-s) dif s) = t - t^2/4 - 1/2$.
    For $2 < t <= 3$: $s in (t-2, 2)$, split at $s = 1$:
    $f_T(t) = 1/2(integral_(t-2)^1 s dif s + integral_1^2 (2-s) dif s) = -t^2/4 + t - 1/2$.
    For $3 < t < 4$: $s in (t-2, 2)$ and $f_S(s) = 2-s$, so $f_T(t) = 1/2 integral_(t-2)^2 (2-s) dif s = (4-t)^2/4$.
    (c) $Pr(T > 3) = integral_3^4 (4-t)^2/4 dif t = 1/12$. For the conditional probability, the joint density of $(S,T)$ is $f_(S,T)(s,t) = f_S(s) f_Z(t-s) = f_S(s)/2$ for $0 < t-s < 2$. At $t = 3/2$ and $s in (0,1)$, $t-s in (1/2,3/2) subset (0,2)$, so $f_(S,T)(s,3/2) = s/2$. Also $f_T(3/2) = 3/2 - 9/16 - 1/2 = 7/16$. Hence
    $Pr(S > 1 | T = 3/2) = frac(integral_1^(3/2) (2-s)/2 dif s, 7/16) = frac(3/16, 7/16) = 3/7$.
  ]
]

#warn[P6 的分段点不是背出来的，是"两个积分限 $max(0,t-2)$、$min(2,t)$ 的切换点"加上"$f_S$ 的折点 $s=1$"共同决定的：$t=1$ 是 $f_S$ 折点进入积分，$t=2$ 是上限从 $t$ 变成 2，$t=3$ 是下限从 0 变成 $t-2$ 后越过折点。考场上先把这四个区间写出来，再逐段积分，不要试图用一个式子包打天下。]


=== 4.9.3 本章题型对照

#table(columns: (auto, 1.1fr, 1.1fr), inset: (x: 6pt, y: 3pt),
  [题型], [关键动作], [最常见错误],
  [区域积分], [画支撑、写不等式、定内外限], [内层上限写成常数],
  [独立判定], [联合能否拆成边缘乘积 / 支撑形状], [矩形支撑就判独立],
  [协方差], [$E[X Y] - E[X]E[Y]$，双线性展开], [漏交叉项、系数不平方],
  [变量替换], [反解、雅可比、绝对值、新支撑], [方向反、忘绝对值],
  [卷积], [固定一个、写指示函数、分段], [分段点错、上下限写成 $0$ 到 $oo$],
  [MVN 条件化], [$E[Y|X]$、$Var[Y|X]$ 公式 + 联合正态前提], [不相关直接判独立],
  [多项/稀疏化], [边缘、合并、条件；固定 $n$ vs 随机 $N$], [把 $X_i$ 当独立],
)


=== 4.9.4 加练：$T = X + Y$ 与 $R = X - Y$

#ex([加练：两个均匀的和与差])[
  设 $X,Y$ iid $tilde "Unif"(0,1)$，令 $T = X + Y$、$R = X - Y$。
  (a) 求 $(T,R)$ 的联合 PDF 与支撑；(b) 求 $f_T(t)$ 与 $f_R(r)$；(c) 求 $Cov(T,R)$，并判断 $T,R$ 是否独立。
  #cn[读题：反解 $x = (t+r)/2$、$y = (t-r)/2$，雅可比行列式是 $-1/2$，取绝对值 $1/2$。支撑由 $0<x<1$、$0<y<1$ 换成 $t,r$ 的不等式，得到的是一个"菱形"：$|r| < t < 2 - |r|$，$0<t<2$。$(T,R)$ 的联合密度是常数 $1/2$，但支撑不是矩形，所以不独立。]
  #eng[
    (a) The inverse map is $x = (t+r)/2$, $y = (t-r)/2$, and
    $J = det mat(1/2, 1/2; 1/2, -1/2) = -1/2$, so $|J| = 1/2$.
    The support is $0 < (t+r)/2 < 1$ and $0 < (t-r)/2 < 1$, i.e. $|r| < t < 2 - |r|$ with $0 < t < 2$. Hence
    $f_(T,R)(t,r) = 1/2, quad |r| < t < 2 - |r|$.
    (b) For fixed $t in (0,1)$, $r$ runs from $-t$ to $t$ (length $2t$), so $f_T(t) = (1/2)(2t) = t$. For $t in (1,2)$, $r$ runs from $t-2$ to $2-t$ (length $2(2-t)$), so $f_T(t) = 2-t$. For fixed $r in (-1,1)$, $t$ runs from $|r|$ to $2-|r|$ (length $2-2|r|$), so
    $f_R(r) = (1/2)(2 - 2|r|) = 1 - |r|, quad -1 < r < 1$.
    (c) By bilinearity, $Cov(T,R) = Cov(X+Y, X-Y) = Var(X) - Var(Y) = 0$. But $f_(T,R)(t,r) = 1/2$ on a diamond, which is not a rectangle, so $T$ and $R$ are not independent; equivalently $f_T(t) f_R(r) != 1/2$ on the support.
  ]
]

#warn[这个例子再次说明"不相关 ≠ 独立"：$T$ 与 $R$ 的协方差为 0，但一个变大时另一个的取值范围会变（菱形支撑）。判断独立永远看联合分布，不看协方差一个数。]


=== 4.9.5 加练：二元正态的数值条件概率

#ex([加练：$X tilde N(1,4)$，$Y tilde N(2,9)$，$rho = 1/2$])[
  设 $X tilde N(1,4)$、$Y tilde N(2,9)$，$Corr(X,Y) = 1/2$，且 $(X,Y)$ 联合正态。求 $E[Y|X=3]$、$Var[Y|X=3]$、$Pr(Y > 3.5 | X=3)$ 与 $Pr(Y > 5 | X=3)$。
  #cn[读题：直接套 $E[Y|X] = mu_Y + rho sigma_Y \/ sigma_X (X - mu_X)$，其中 $sigma_X = 2$、$sigma_Y = 3$。条件标准差是 $sigma_Y sqrt(1-rho^2) = 3 sqrt(3/4) = 3 sqrt(3)/2$。]
  #eng[
    Here $mu_X = 1$, $sigma_X = 2$, $mu_Y = 2$, $sigma_Y = 3$, $rho = 1/2$. Hence
    $E[Y|X=3] = 2 + (1/2)(3/2)(3-1) = 2 + 3/2 = 7/2$,
    and
    $Var[Y|X=3] = 9(1 - 1/4) = 27/4$, so the conditional standard deviation is $3 sqrt(3)/2$.
    Since the conditional distribution is normal and symmetric about its mean $7/2$,
    $Pr(Y > 3.5 | X=3) = 1/2$, and
    $Pr(Y > 5 | X=3) = 1 - Phi(frac(5 - 7/2, 3 sqrt(3)/2)) = 1 - Phi(frac(1, sqrt(3)))$.
  ]
]


=== 4.9.6 作业 11 P1：离散卷积求条件 PMF（给定 $T = X + Y$）

#hwtag(11)

#ex([作业 11 · P1：由卷积得 $T$ 的 PMF，再做条件化])[
  设 $X$ 与 $Y$ 独立，$P(X=0) = 1\/4$、$P(X=1) = 1\/2$、$P(X=2) = 1\/4$；
  $P(Y=k) = 1\/2^(k+1)$，$k = 0,1,2,dots$。令 $T = X + Y$。
  对每个非负整数 $k$，求条件 PMF $P(X=x | T=k)$，写出完整分段表达式，并指明 $x$ 与 $k$ 的所有可能取值。
  #cn[读题：这是"先卷积、再条件"的标准两步。先算 $Pr(T=k) = sum_x P(X=x) P(Y=k-x)$，其中 $Y >= 0$ 给出 $x <= k$，$X in {0,1,2}$ 给出 $x <= 2$；
  再对每个 $k$ 用 $P(X=x|T=k) = P(X=x)P(Y=k-x) \/ Pr(T=k)$。$k=0$ 与 $k=1$ 可用的 $x$ 少，必须单独算。]
  #eng[
    (1) Convolution. Since $X$ and $Y$ are independent,
    $Pr(T=k) = sum_(x=0)^(min(2,k)) P(X=x) P(Y=k-x)$.
    For $k=0$: $Pr(T=0) = (1\/4)(1\/2) = 1\/8$.
    For $k=1$: $Pr(T=1) = (1\/4)(1\/4) + (1\/2)(1\/2) = 1\/16 + 1\/4 = 5\/16$.
    For $k >= 2$:
    $Pr(T=k) = (1\/4) 2^(-(k+1)) + (1\/2) 2^(-k) + (1\/4) 2^(-(k-1)) = 9\/2^(k+3)$.
    (2) Conditioning. For each $k$, $P(X=x|T=k) = P(X=x)P(Y=k-x)\/Pr(T=k)$ for $x in {0,1,2}$ with $x <= k$, and $0$ otherwise.
    - $k=0$: only $x=0$, $P(X=0|T=0) = 1$.
    - $k=1$: $P(X=0|T=1) = frac((1\/4)(1\/4), 5\/16) = 1\/5$, $P(X=1|T=1) = frac((1\/2)(1\/2), 5\/16) = 4\/5$.
    - $k >= 2$:
    $P(X=0|T=k) = frac((1\/4)2^(-(k+1)), 9\/2^(k+3)) = 1\/9$,
    $P(X=1|T=k) = frac((1\/2)2^(-k), 9\/2^(k+3)) = 4\/9$,
    $P(X=2|T=k) = frac((1\/4)2^(-(k-1)), 9\/2^(k+3)) = 4\/9$.
    Equivalently,
    $P(X=x|T=k) = cases(1 & quad k=0, 1\/5 & quad k=1 " and " x=0, 4\/5 & quad k=1 " and " x=1, 1\/9 & quad k>=2 " and " x=0, 4\/9 & quad k>=2 " and " x in {1,2}, 0 & quad "otherwise")$.
  ]
  #cn[*中文要点：*① 对每个 $k$，条件 PMF 之和必须为 1（$k=1$ 时 $1/5+4/5$；$k>=2$ 时 $1/9+4/9+4/9$），这是最快的检查；
  ② $k=0$ 只能 $x=0$，所以条件概率是 1 而不是 0；③ 卷积那步把 $Pr(T=k)$ 写出来，条件那步才能约分——这正是"先卷积、再贝叶斯"的顺序。]
]

#warn[作业 11 P1 的参考答案把 $k=0$ 写成 $Pr(X=0|T=0) = 0$，这是笔误：$T=0$ 只能是 $X=0$ 且 $Y=0$，所以 $P(X=0|T=0) = 1$。另外它的卷积式写成 $Pr(T=k)=Pr(X=k) Pr(Y=k)$ 是记号错误，正确写法是 $sum_x P(X=x)P(Y=k-x)$。考场上按上面的写法写。]

== 4.10 本章易错点

#warn[① *边缘积分的上下限凭感觉写。* 看到 $f_(X,Y)$ 就写 $integral_0^1$，完全不管支撑是不是三角形。正确顺序永远是：画支撑 → 写不等式 → 固定外层变量 → 读内层穿入穿出点。$0 <= y <= x <= 1$ 时 $y$ 的上限是 $x$，不是 1。]

#warn[② *条件密度忘记除以边缘。* $f_(Y|X)(y|x)$ 的分子是联合、分母是 $f_X(x)$；算完要检查它对 $y$ 积分是否为 1。条件概率 $Pr(Y in A | X = x)$ 是条件密度在 $A$ 上再积一次，不是把 $x$ 代进联合密度就完事。]

#warn[③ *把"支撑是矩形"当成独立的充分条件。* 矩形只是必要条件；还必须 $f$ 能拆成 $g(x) h(y)$。反例 $f = 1 + (2x-1)(2y-1)$ 在单位正方形上，两个边缘都是 $U(0,1)$，但联合不是乘积。反过来，三角形支撑一定不独立。]

#warn[④ *以为 $Cov = 0$ 就是独立。* 独立 ⇒ $Cov = 0$，反之不然；$Y = |X|$ 的反例中 $Corr = 0$ 但 $Y$ 由 $X$ 完全决定。只有*联合正态*时 $Cov = 0$ 才等价于独立。答题时先写"因为 $(X,Y)$ 联合正态"，再写"且 $Cov = 0$，故独立"。]

#warn[⑤ *$Var(X+Y)$ 漏掉交叉项，或系数忘记平方。* $Var(X+Y) = Var X + Var Y + 2Cov(X,Y)$；$Var(2X-3Y) = 4Var X + 9Var Y - 12Cov(X,Y)$。只有独立（或不相关）时才能把交叉项删掉。]

#warn[⑥ *雅可比方向反了、忘记绝对值、忘记换支撑。* 公式要的是反解的 $partial (x,y) \/ partial (t,r)$，不是正向的 $partial (t,r) \/ partial (x,y)$；行列式要取绝对值；新变量的范围必须由旧支撑重新推。非一一变换（如 $Y = X^2$）还要把各支密度相加。]

#warn[⑦ *卷积不写分段、不写指示函数。* 两个 $U(0,1)$ 相加的密度是 $t$（$0<t<=1$）与 $2-t$（$1<t<2$），不是统一的 $t(2-t)$；指数相加的积分限是 $0$ 到 $t$，不是 $0$ 到 $oo$。分段点来自"两个支撑端点的和"与"密度的折点"。]

#warn[⑧ *多项分布当独立、Poisson 稀疏化不看 $N$ 是否随机。* 多项分布的 $Cov(X_i,X_j) = -n p_i p_j$，负相关，绝不独立；只有 $N tilde "Pois"(lambda)$ 时稀疏化后的各股才独立。若 $N = n$ 固定，各分类计数是多项分布，仍然负相关。]

== 4.11 本章自测清单

#chk[能说出联合 PDF 合法的两个条件，并解释为什么 $f_(X,Y)(x,y)$ 本身不是概率。]

#chk[给定三角形上的 $f = 6(1-x-y)$，能在 3 分钟内写出 $f_X(x)$、$f_(Y|X)(y|x)$，并验证后者对 $y$ 积分为 1。]

#chk[给定 $f = c x^2 y$（$0 <= y <= x <= 1$），能求出 $c = 10$ 与 $Pr(Y <= X^2) = 5/7$，并说清为什么 $Pr(Y <= X^4 | Y <= X^2) = 7/11$。]

#chk[能举出"两个边缘都是 $U(0,1)$、联合却不是乘积"的例子，并算出 $Pr(X <= 1/2, Y <= 1/2) = 5/16 != 1/4$。]

#chk[能证明"独立 ⇒ $Cov = 0$"，并举出"$Cov = 0$ 但不独立"的例子（$Y = |X|$ 或混合正态）。]

#chk[能写出 $Var(X+Y+Z)$ 的完整展开，并在独立时化简为三个方差之和。]

#chk[能写出多项分布的 PMF、$X_i$ 的边缘、$Cov(X_i,X_j)$，并解释负号的来源。]

#chk[能复述 Poisson 稀疏化的结论，并说明"$N$ 固定为 $n$"时为什么各分类计数不独立。]

#chk[给定 $T = X+Y$、$R = X/(X+Y)$，能反解、写出雅可比矩阵、算出 $|J| = t$，并写出新支撑 $t>0, 0<r<1$。]

#chk[能默写二元正态的 $E[Y|X]$、$Var[Y|X]$，并解释为什么 $rho = 0$ 只在联合正态时才等价于独立。]


== 4.12 公式速查

#set text(size: 9pt)
#table(
  columns: (1.5fr, 1fr),
  inset: 5pt,
  stroke: 0.4pt + gray,
  align: (left + horizon, left + horizon),
  table.header([公式], [条件 / 用途]),
  [$integral.double f_(X,Y)(x,y) dif x dif y = 1$], [联合 PDF 归一化],
  [$f_X(x) = integral f_(X,Y)(x,y) dif y$], [边缘：另一个变量积掉],
  [$f_(Y|X)(y|x) = f_(X,Y)(x,y) \/ f_X(x)$], [条件密度，$f_X(x) > 0$],
  [$f_(X,Y)(x,y) = f_X(x) f_Y(y)$], [独立（或支撑为矩形且可分离）],
  [$Cov(X,Y) = E[X Y] - E[X] E[Y]$], [协方差，双线性],
  [$Var(X+Y) = Var X + Var Y + 2 Cov(X,Y)$], [独立时交叉项为 0],
  [$Cov(X_i,X_j) = -n p_i p_j$], [多项分布，$i != j$],
  [$f_(T,R)(t,r) = f_(X,Y)(x(t,r), y(t,r)) dot |J|$], [二维变量替换],
  [$f_(X+Y)(t) = integral f_X(x) f_Y(t-x) dif x$], [卷积，独立时],
  [$E[Y|X] = mu_Y + rho frac(sigma_Y, sigma_X)(X - mu_X)$], [二元正态条件均值],
  [$Var[Y|X] = sigma_Y^2 (1 - rho^2)$], [二元正态条件方差],
)
#set text(size: 10pt)

#table(columns: (auto, auto, 1fr), inset: (x: 6pt, y: 3pt), stroke: 0.4pt + gray,


  table.header([中文], [English], [一句话理解]),
  [联合分布], [joint distribution], [两个变量同时取值的完整概率信息],
  [边缘分布], [marginal distribution], [把不要的变量求和/积分掉],
  [条件分布], [conditional distribution], [沿一条线切片后重新归一化],
  [独立], [independence], [联合等于两个边缘的乘积],
  [协方差], [covariance], [$E[X Y] - E[X] E[Y]$，同向为正、反向为负],
  [相关系数], [correlation coefficient], [协方差除以两个标准差，范围 $[-1,1]$],
  [不相关], [uncorrelated], [$Corr = 0$，只排除线性关系],
  [多项分布], [multinomial distribution], [$n$ 次试验分 $k$ 类的计数向量],
  [Poisson 稀疏化], [Poisson thinning], [Poisson 总数随机分流后各股仍 Poisson 且独立],
  [雅可比行列式], [Jacobian determinant], [换变量时密度的"伸缩因子"的绝对值],
  [卷积], [convolution], [独立变量之和的分布],
  [多元正态], [multivariate normal], [iid 正态的线性变换，线性组合仍正态],
  [二元正态], [bivariate normal], [联合 PDF 由 $mu, sigma, rho$ 完全决定],
  [混合分布], [mixture distribution], [先选一个子总体，再从子总体抽样],
)

#text(size: 8.5pt, fill: gray)[来源：Lecture 6（L6-2026Fall-handwriting.pdf，107 页）；Homework 10 P1–P6、Homework 11 P1；2023 期末 Q2–Q4。]
