#import "template.typ": *

= 第 11 章 公式速查卡与英文句式手册

#block(width: 100%, fill: bg-blue, radius: 4pt, inset: 12pt, stroke: 0.8pt + rgb("#BBD4EA"))[
  *本章一句话*：考前 30 分钟翻这一章。左半是"看到题该调哪个公式"，右半是"英文答案怎么开头"。
  真正的单页考场纸是单独一份 `概率论与数理统计_期末公式速查_A4双面.pdf`，内容比这里更精简，两页以内。
]

== 11.1 分布总表（必须背，卷末不给）

#set text(size: 8.8pt)
#table(
  columns: (auto, 1.9fr, auto, auto, 1.2fr),
  stroke: 0.4pt + rgb("#D5DEE7"),
  inset: 4pt,
  table.header([*分布*], [*PMF*], [*均值*], [*方差*], [*PGF / MGF*]),
  [$"Bern"(p)$], [$p^k (1-p)^(1-k)$, $k=0,1$], [$p$], [$p(1-p)$], [$1-p+p s$],
  [$"Bin"(n,p)$], [$binom(n,k) p^k (1-p)^(n-k)$], [$n p$], [$n p(1-p)$], [$(1-p+p s)^n$],
  [$"Geom"(p)$], [$(1-p)^(k-1) p$, $k>=1$], [$1/p$], [$(1-p)\/p^2$], [$p s\/(1-(1-p)s)$],
  [$"NBin"(r,p)$], [$binom(k-1,r-1) p^r (1-p)^(k-r)$], [$r/p$], [$r(1-p)\/p^2$], [$(p s\/(1-(1-p)s))^r$],
  [$"HGeom"(w,b,n)$], [$binom(w,k)binom(b,n-k)\/binom(w+b,n)$], [$n w\/(w+b)$], [$n p(1-p)(w+b-n)\/(w+b-1)$], [—],
  [$"Pois"(lambda)$], [$e^(-lambda) lambda^k \/ k!$], [$lambda$], [$lambda$], [$e^(lambda(s-1))$],
)

#v(0.4em)
#table(
  columns: (auto, 1.9fr, auto, auto, 1.2fr),
  stroke: 0.4pt + rgb("#D5DEE7"),
  inset: 4pt,
  table.header([*分布*], [*PDF*], [*均值*], [*方差*], [*MGF*]),
  [$"Unif"(a,b)$], [$1\/(b-a)$], [$(a+b)\/2$], [$(b-a)^2\/12$], [$(e^(t b)-e^(t a))\/(t(b-a))$],
  [$"Expo"(lambda)$], [$lambda e^(-lambda x)$, $x>0$], [$1\/lambda$], [$1\/lambda^2$], [$lambda\/(lambda-t)$, $t<lambda$],
  [$N(mu,sigma^2)$], [$1\/(sigma sqrt(2pi)) e^(-(x-mu)^2\/(2sigma^2))$], [$mu$], [$sigma^2$], [$e^(mu t + sigma^2 t^2\/2)$],
  [$"Gamma"(alpha,lambda)$], [$lambda^alpha x^(alpha-1) e^(-lambda x)\/Gamma(alpha)$], [$alpha\/lambda$], [$alpha\/lambda^2$], [$(lambda\/(lambda-t))^alpha$],
  [$"Beta"(a,b)$], [$x^(a-1)(1-x)^(b-1)\/B(a,b)$], [$a\/(a+b)$], [$a b \/((a+b)^2(a+b+1))$], [—],
  [$"Pareto"(alpha,beta)$], [$alpha beta^alpha \/ x^(alpha+1)$, $x>beta$], [$alpha beta\/(alpha-1)$], [$alpha beta^2\/((alpha-1)^2(alpha-2))$], [—],
)

#v(0.3em)
#warn[
  *负二项的参数约定*：本课程用"第 $r$ 次成功时的总试验次数"，所以均值是 $r\/p$。
  若老师写成"失败次数"，均值会差一个 $r$——读题时先看 $k$ 从几开始。
]

== 11.2 期望、方差与 LOTUS 家族

#grid(columns: (1fr, 1fr), column-gutter: 12pt, row-gutter: 4pt,
  [$E[g(X)] = sum_k g(k) p_X (k)$], [$E[g(X)] = integral g(x) f_X (x) dif x$],
  [$E[g(X,Y)] = sum sum g(x,y) p(x,y)$], [$E[g(X,Y)] = integral integral g(x,y) f(x,y) dif y dif x$],
  [$"Var"(X) = E[X^2] - (E[X])^2$], [$"Var"(a X + b) = a^2 "Var"(X)$],
  [$E[X+Y] = E[X] + E[Y]$（无需独立）], [$"Var"(X+Y) = "Var"(X)+"Var"(Y)+2"Cov"(X,Y)$],
  [$"Cov"(X,Y) = E[X Y] - E[X]E[Y]$], [$"Corr"(X,Y) = "Cov"(X,Y)\/(sigma_X sigma_Y) in [-1,1]$],
  [$"Var"(X+Y) = "Var"(X)+"Var"(Y)$（独立）], [$E[X Y] = E[X]E[Y]$（独立；反之不然）],
  [$E[X^2] = "Var"(X) + (E[X])^2$], [$E[(X-c)^2]$ 在 $c=E[X]$ 处最小],
)

#v(0.2em)
#kw[指示变量基本桥]：$E[I_A] = Pr(A)$，$"Var"(I_A) = p(1-p)$，且 $I_(A union B) = I_A + I_B - I_(A inter B)$。

#kw[随机和]：$S = sum_(i=1)^N X_i$，$N$ 与 $X_i$ 独立，则
$E[S] = E[N] E[X]$，$"Var"(S) = E[N] "Var"(X) + "Var"(N)(E[X])^2$，
$M_S (t) = G_N (M_X (t))$。

== 11.3 条件概率、条件期望与最优预测

#grid(columns: (1fr, 1fr), column-gutter: 12pt, row-gutter: 4pt,
  [$Pr(A|B) = Pr(A inter B)\/Pr(B)$], [$Pr(A) = sum_i Pr(A|B_i) Pr(B_i)$],
  [$Pr(B_k|A) = (Pr(A|B_k)Pr(B_k))\/sum_i Pr(A|B_i)Pr(B_i)$], [$E[X|A] = sum x Pr(X=x|A)$],
  [$E[X] = E[E[X|Y]]$（Adam 律）], [$"Var"(X) = E["Var"(X|Y)] + "Var"(E[X|Y])$（Eve 律）],
  [$E[g(Y)X|Y] = g(Y) E[X|Y]$（取已知）], [$E[X Y|Y] = Y E[X]$（丢独立）],
  [$E[X|Y=y] = integral x f_(X|Y)(x|y) dif x$], [$f_(X|Y)(x|y) = f(x,y)\/f_Y (y)$],
)

#v(0.2em)
#kw[二元正态的 MMSE]：$E[Y|X=x] = mu_Y + rho sigma_Y/sigma_X (x-mu_X)$，$"Var"(Y|X=x) = sigma_Y^2 (1-rho^2)$。

#kw[LLSE]（不假设正态）：$hat(Y) = mu_Y + "Cov"(X,Y)/("Var"(X)) (X - mu_X)$，残差方差 $= sigma_Y^2 (1-rho^2)$。
条件期望是*所有*函数里使 $"MSE"$ 最小的那个；LLSE 是*线性*函数里最好的。

== 11.4 联合分布、变换与卷积

#grid(columns: (1fr, 1fr), column-gutter: 12pt, row-gutter: 4pt,
  [$f_X (x) = integral f(x,y) dif y$], [$f(x,y) = f_X (x) f_Y (y)$（独立判据）],
  [$f_(X+Y)(z) = integral f_X (x) f_Y (z-x) dif x$], [$f_(Y)(y) = f_X (g^(-1)(y)) abs(dif g^(-1)\/dif y)$],
  [$f_(U,V)(u,v) = f_(X,Y)(x(u,v), y(u,v)) abs(det J)$], [$J = det mat(x_u, x_v; y_u, y_v)$],
)

#kw[雅可比套路]：先解出 $x = x(u,v)$、$y = y(u,v)$ → 算 $J$ → 写新密度 → *重新确定支撑*（最容易忘）。

#kw[卷积套路]：写出 $integral f_X (x) f_Y (z-x) dif x$ → 用"两个密度都为正"确定 $x$ 的范围 → 分段。

#kw[多项分布]：$p(n_1,dots,n_k) = (n!)/(n_1! dots n_k!) p_1^(n_1) dots p_k^(n_k)$，
$E[N_i] = n p_i$，$"Var"(N_i) = n p_i (1-p_i)$，$"Cov"(N_i,N_j) = -n p_i p_j$（$i != j$）。

== 11.5 不等式、大数定律与抽样

#table(
  columns: (auto, 1fr, 1.6fr),
  stroke: 0.4pt + rgb("#D5DEE7"),
  inset: 4pt,
  table.header([*工具*], [*不等式*], [*什么时候用*]),
  [Markov], [$Pr(X >= a) <= E[X]\/a$（$X>=0$）], [只知道均值，或用来推 Chernoff],
  [Chebyshev], [$Pr(|X-mu| >= a) <= sigma^2\/a^2$], [只知道方差；求样本量],
  [Cantelli], [$Pr(X-mu >= a) <= sigma^2\/(sigma^2+a^2)$], [单边、要更紧的界],
  [Chernoff], [$Pr(X>=a) <= e^(-t a) M_X (t)$，对 $t>0$ 取最小], [有 MGF，求指数尾界],
  [Hoeffding], [$Pr(|macron(X)-mu| >= epsilon) <= 2 e^(-2 n epsilon^2)$], [有界变量，求置信区间/样本量],
  [Jensen], [$E[g(X)] >= g(E[X])$（$g$ 为凸函数时）], [比较期望大小],
)

#kw[熵]：$H(X) = sum_j p_j log_2 (1\/p_j) <= log_2 n$（均匀取等）；固定 $p_1 = p$、其余 $m$ 个等分时
$H_max = -p log_2 p - (1-p)log_2(1-p) + (1-p)log_2 m$。

#kw[蒙特卡洛]：$hat(H) = (1\/n) sum h(X_i)$ 无偏，$"Var"(hat(H)) = "Var"(h(X))\/n$（误差 $prop 1\/sqrt(n)$）。
接受-拒绝：$C >= sup_x f(x)\/g(x)$，接受率 $1\/C$，平均尝试次数 $C$，接受的样本 $tilde f$。
重要性采样：$hat(H) = (1\/n) sum h(Y_i) f(Y_i)\/g(Y_i)$，$Y_i tilde g$；要求 $g(y) > 0$ 在所有 $h(y)f(y) != 0$ 的 $y$ 上成立。

#kw[三个极限定理的区别]：大数定律说 $macron(X)_n -> mu$（*一个数*）；CLT 说
$sqrt(n)(macron(X)_n - mu)\/sigma -> N(0,1)$（*一个分布*）；两者不互相蕴含。

== 11.6 统计推断

#grid(columns: (1fr, 1fr), column-gutter: 12pt, row-gutter: 4pt,
  [$"MSE"(hat(theta)) = "Var"(hat(theta)) + "Bias"(hat(theta))^2$], [$"Bias"(hat(theta)) = E[hat(theta)] - theta$],
  [MOM：令 $E[X^k] = macron(X^k)$ 解参数], [MLE：$hat(theta) = arg max log L(theta)$],
  [$"Beta"(a,b)$ 后验：$a + sum x_i$, $b + n - sum x_i$], [$"Gamma"(a,b)$ 后验：$a + sum x_i$, $b + n$],
  [后验均值 $= (a+x)\/(a+b+1)$（Bernoulli）], [MAP $= (a+x-1)\/(a+b-1)$],
  [$hat(p) +- z_(delta\/2) sqrt(hat(p)(1-hat(p))\/n)$], [$n >= ln(2\/delta)\/(2 epsilon^2)$（Hoeffding）],
)

#kw[置信区间的正确读法]：重复抽样时，约 $1-delta$ 比例的区间覆盖真值。
*不能*说"参数以 $1-delta$ 的概率落在区间内"（频率派参数是常数）。

== 11.7 马尔可夫链

#grid(columns: (1fr, 1fr), column-gutter: 12pt, row-gutter: 4pt,
  [$P_(i j) = Pr(X_(n+1)=j | X_n = i)$，行和为 1], [$mu_n = mu_0 P^n$],
  [$P^((n)) = P^n$（C-K）], [$pi = pi P$，$sum pi_i = 1$],
  [不可约 + 非周期 $=>$ $mu_n -> pi$], [$pi_i p_(i j) = pi_j p_(j i)$（细致平衡）],
  [图上随机游走：$pi_v prop "deg"(v)$], [平均回归时间 $= 1\/pi_i$],
  [吸收时间：$h_i = 1 + sum_j p_(i j) h_j$], [吸收概率：$a_i = sum_j p_(i j) a_j$],
)

== 11.8 英文答题句式（考场直接抄）

#phrase([Let $X$ be the number of ...], [定义变量，第一句永远这么开头])
#phrase([By the law of total probability, conditioning on $Y$,], [全概率/条件化])
#phrase([Since $X$ and $Y$ are independent, $f_(X,Y)(x,y) = f_X (x) f_Y (y)$.], [独立])
#phrase([By LOTUS,], [算 $E[g(X)]$，不要先求 $g(X)$ 的分布])
#phrase([Taking the derivative of the CDF, $f_X (x) = F_X'(x)$.], [由 CDF 求 PDF])
#phrase([By memorylessness of the exponential distribution,], [指数条件概率])
#phrase([By symmetry, $E[X|X+Y] = E[Y|X+Y]$, hence ...], [对称性])
#phrase([Completing the square in the exponent,], [正态/后验配方])
#phrase([Since $(X,Y)$ is jointly normal, zero covariance implies independence.], [二元正态])
#phrase([By Markov's inequality applied to $e^(t X)$,], [Chernoff])
#phrase([Setting the right-hand side equal to $delta$ and solving for $n$,], [样本量])
#phrase([The likelihood is proportional to ...], [MLE])
#phrase([The posterior is proportional to prior $times$ likelihood（先验 $times$ 似然）:], [贝叶斯])
#phrase([The MLE is biased since $E[hat(theta)] != theta$.], [无偏性])
#phrase([First-step analysis gives $h_i = 1 + sum_j p_(i j) h_j$.], [吸收时间])
#phrase([Solving $pi = pi P$ together with $sum_i pi_i = 1$,], [平稳分布])
#phrase([Therefore, the required probability is ...], [收尾])
#phrase([Note that the support of the density is ...], [定积分限前的铺垫])

#text(size: 8.5pt, fill: gray)[来源：Lecture L1–L8、Homework 1–12、2023 Spring 期末真题、Blitzstein & Hwang 附录]
