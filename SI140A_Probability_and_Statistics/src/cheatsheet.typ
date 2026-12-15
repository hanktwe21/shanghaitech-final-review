// 考场公式纸：A4 双面，纯黑白。单独编译：
// typst compile --root ../../.. cheatsheet.typ "../概率论与数理统计_期末公式速查_A4双面.pdf"
#set page(paper: "a4", margin: (x: 1.2cm, y: 1.0cm))
#set text(font: ("Helvetica Neue", "Hiragino Sans GB", "Heiti SC"), size: 8.2pt, lang: "zh", region: "cn")
#set par(leading: 0.58em, spacing: 0.45em, justify: true)
#set list(indent: 0.9em, spacing: 0.2em)
#show heading: it => block(above: 0.55em, below: 0.15em)[
  #text(size: 9.3pt, weight: "bold")[#it.body]
  #line(length: 100%, stroke: 0.5pt)
]
#set heading(numbering: none)

#align(center)[#text(size: 10.5pt, weight: "bold")[SI140A 概率论与数理统计 · 期末公式速查（A4 双面）] #text(size: 8pt)[· 黑白打印 · 可直接手抄]]

#grid(columns: (1fr, 1fr), column-gutter: 14pt, row-gutter: 2pt,
  [
    *1. 离散分布*
    #table(columns: (auto, 1.35fr, auto, auto), stroke: 0.3pt, inset: 2.4pt,
      table.header([*名*], [*PMF*], [*E*], [*Var*]),
      [Bern $p$], [$p^k (1-p)^(1-k)$], [$p$], [$p(1-p)$],
      [Bin $n,p$], [$binom(n,k)p^k (1-p)^(n-k)$], [$n p$], [$n p(1-p)$],
      [Geom $p$], [$(1-p)^(k-1)p$], [$1\/p$], [$(1-p)\/p^2$],
      [NBin $r,p$], [$binom(k-1,r-1)p^r (1-p)^(k-r)$], [$r\/p$], [$r(1-p)\/p^2$],
      [HGeom], [$binom(w,k)binom(b,n-k)\/binom(w+b,n)$], [$n w\/(w+b)$], [$n p q (w+b-n)\/(w+b-1)$],
      [Pois $lambda$], [$e^(-lambda)lambda^k\/k!$], [$lambda$], [$lambda$],
    )
  ],
  [
    *2. 连续分布*
    #table(columns: (auto, 1.45fr, auto, auto), stroke: 0.3pt, inset: 2.4pt,
      table.header([*名*], [*PDF*], [*E*], [*Var*]),
      [Unif $a,b$], [$1\/(b-a)$], [$(a+b)\/2$], [$(b-a)^2\/12$],
      [Expo $lambda$], [$lambda e^(-lambda x)$], [$1\/lambda$], [$1\/lambda^2$],
      [N $mu,sigma^2$], [$(sigma sqrt(2pi))^(-1) e^(-(x-mu)^2\/(2sigma^2))$], [$mu$], [$sigma^2$],
      [Gamma $alpha,lambda$], [$lambda^alpha x^(alpha-1)e^(-lambda x)\/Gamma(alpha)$], [$alpha\/lambda$], [$alpha\/lambda^2$],
      [Beta $a,b$], [$x^(a-1)(1-x)^(b-1)\/B(a,b)$], [$a\/(a+b)$], [$a b\/((a+b)^2(a+b+1))$],
      [Pareto], [$alpha beta^alpha\/x^(alpha+1)$], [$alpha beta\/(alpha-1)$], [$alpha beta^2\/((alpha-1)^2(alpha-2))$],
    )
  ],
)

*3. PGF / MGF*　$G_X (s)=E[s^X]$，$G'(1)=E[X]$，$G''(1)=E[X(X-1)]$；独立和 $G_(X+Y)=G_X G_Y$；
随机和 $G_S = G_N (G_X)$；$M_X (t)=G_X (e^t)$，$M_X^((k))(0)=E[X^k]$，$M_(X+Y)=M_X M_Y$（独立）。
$N$：$e^(mu t+sigma^2 t^2\/2)$；Expo：$lambda\/(lambda-t)$；Gamma：$(lambda\/(lambda-t))^alpha$；Pois：$e^(lambda(e^t-1))$；Bin：$(1-p+p e^t)^n$。

= 4. 期望 · 方差 · 协方差
$E[g(X)]=integral g f$（LOTUS）；$E[X]=integral_0^infinity S(x) dif x$（$X>=0$）；$E[a X+b]=a E X+b$。
$"Var"(X)=E[X^2]-(E X)^2$；$"Var"(a X+b)=a^2 "Var"(X)$；$E[X+Y]=E X+E Y$（*无需独立*）。
$"Var"(X+Y)="Var"X+"Var"Y+2"Cov"(X,Y)$；$"Cov"(X,Y)=E[X Y]-E X E Y$；独立 $=>$ 协方差 0（反之不然）。
$"Corr" in [-1,1]$；$E[I_A]=Pr(A)$，$"Var"(I_A)=p(1-p)$。
随机和：$E S=E N dot E X$，$"Var"S=E N dot "Var"X+"Var"N dot (E X)^2$。

= 5. 条件概率 · 条件期望
$Pr(A|B)=Pr(A inter B)\/Pr(B)$；$Pr(A)=sum_i Pr(A|B_i)Pr(B_i)$；$Pr(B_k|A)=(Pr(A|B_k)Pr(B_k))\/sum_i Pr(A|B_i)Pr(B_i)$。
$E[X|A]=sum x Pr(X=x|A)$；*Adam*：$E[X]=E[E[X|Y]]$；*Eve*：$"Var"X=E["Var"(X|Y)]+"Var"(E[X|Y])$。
取已知：$E[g(Y)X|Y]=g(Y)E[X|Y]$；丢独立：$E[X Y|Y]=Y E X$；线性：$E[a X+b Z|Y]=a E[X|Y]+b E[Z|Y]$。
$f_(X|Y)(x|y)=f(x,y)\/f_Y (y)$；$E[X|Y=y]=integral x f_(X|Y)(x|y) dif x$。
对称性：iid 时 $E[X|X+Y]=(X+Y)\/2$；给定和，指数变量条件均匀：$X|X+Y=s tilde "Unif"(0,s)$。
MMSE：$E[Y|X=x]=mu_Y+rho sigma_Y/sigma_X (x-mu_X)$，$"Var"(Y|X=x)=sigma_Y^2(1-rho^2)$；
LLSE：$mu_Y+"Cov"(X,Y)/("Var"X)(X-mu_X)$。

= 6. 联合 · 变换 · 卷积
$f_X (x)=integral f(x,y) dif y$；独立 $<=>$ $f(x,y)=f_X (x)f_Y (y)$（支撑为矩形）。
$f_(X+Y)(z)=integral f_X (x)f_Y (z-x) dif x$；一维变换 $f_Y (y)=f_X (g^(-1)(y)) abs((dif g^(-1))\/(dif y))$。
二维：$f_(U,V)=f_(X,Y)(x(u,v),y(u,v)) abs(det J)$，$J=mat(x_u,x_v;y_u,y_v)$。
Multinomial：$p = (n!)\/(n_1! dots n_k!) p_1^(n_1) dots p_k^(n_k)$，$E N_i=n p_i$，$"Cov"(N_i,N_j)=-n p_i p_j$。
Poisson 稀疏化：$N_i$ 独立 $"Pois"(lambda p_i)$；给定总数 $n$，$(N_1,dots,N_k) tilde "Multinomial"$。
二元正态：$rho=0 <=>$ 独立；$X+Y$ 与 $X-Y$ 独立（$rho$ 任意且方差相等）。

= 7. 不等式 · 大数定律
Markov：$Pr(X>=a)<=E X\/a$（$X>=0$）。Chebyshev：$Pr(|X-mu|>=a)<=sigma^2\/a^2$。
Cantelli：$Pr(X-mu>=a)<=sigma^2\/(sigma^2+a^2)$。Chernoff：$Pr(X>=a)<=e^(-t a)M_X (t)$，对 $t>0$ 取最小。
Hoeffding：$Pr(|macron(X)-mu|>=epsilon)<=2e^(-2n epsilon^2)$。Jensen：$g$ convex $=>$ $E g(X)>=g(E X)$。
WLLN：$macron(X)_n -> mu$；CLT：$sqrt(n)(macron(X)-mu)\/sigma -> N(0,1)$；连续性修正 $+-0.5$。

= 8. 统计推断
$"MSE"="Var"+"Bias"^2$；$"Bias"=E hat(theta)-theta$；相合：$hat(theta) -> theta$。
MOM：$E[X^k]=macron(X^k)$ 解参数。MLE：$dif log L\/dif theta=0$；Unif：$hat(theta)=X_((n))$，无偏修正 $(n+1)\/n X_((n))$。
Beta–Bern：后验 $"Beta"(a+sum x_i, b+n-sum x_i)$，均值 $(a+sum x_i)\/(a+b+n)$，MAP $(a+sum x_i-1)\/(a+b+n-2)$。
Gamma–Pois：后验 $"Gamma"(a+sum x_i, b+n)$。N–N：$1\/tau_n^2=1\/tau^2+n\/sigma^2$。
CI：$hat(p)+-z_(delta\/2)sqrt(hat(p)(1-hat(p))\/n)$；Hoeffding $epsilon=sqrt(ln(2\/delta)\/(2n))$，$n>=ln(2\/delta)\/(2epsilon^2)$。

= 9. 马尔可夫链
$P_(i j)=Pr(X_(n+1)=j|X_n=i)$，行和 1；$mu_n=mu_0 P^n$；$P^((n))=P^n$。
平稳：$pi=pi P$ 且 $sum pi_i=1$；不可约 + 非周期 $=>$ $mu_n -> pi$。
细致平衡：$pi_i p_(i j)=pi_j p_(j i)$；图上随机游走 $pi_v prop "deg"(v)$。
回归时间 $1\/pi_i$；吸收：$h_i=1+sum_j p_(i j)h_j$，$a_i=sum_j p_(i j)a_j$；赌徒破产 $P_"ruin"=(q\/p)^i$。

= 10. 常用积分 · 数表
$integral_0^infinity x^k e^(-lambda x) dif x=k!\/lambda^(k+1)$；$integral_0^infinity e^(-x^2\/2) dif x=sqrt(2pi)$；$integral x^2 e^(-x^2\/2)=sqrt(2pi)$。
$Gamma(n)=(n-1)!$，$Gamma(1\/2)=sqrt(pi)$；$B(a,b)=Gamma(a)Gamma(b)\/Gamma(a+b)$；$integral_0^1 x^(a-1)(1-x)^(b-1) dif x=B(a,b)$。
$sum_(k>=0)r^k=1\/(1-r)$，$sum_(k>=1)k r^(k-1)=1\/(1-r)^2$。
$Phi(1)=0.841$，$Phi(1.96)=0.975$，$Phi(2)=0.977$；$e^(-1)=0.368$，$e^(-2)=0.135$；$ln 2=0.693$。

= 11. 常用结论（顺手记）

- 顺序统计量：$n$ 个 iid 连续变量，$X_((k))$ 的密度 $n binom(n-1,k-1) F^(k-1)(x)(1-F(x))^(n-k) f(x)$；
  均匀分布时 $E[X_((k))]=k\/(n+1)$。
- 无记忆性：几何与指数是仅有的两个"无记忆"分布。
- 泊松过程：$N(t) tilde "Pois"(lambda t)$；到达间隔 iid $"Expo"(lambda)$；第 $k$ 次到达时间 $"Gamma"(k,lambda)$。
- 负二项 = $r$ 个独立几何之和；Gamma = $alpha$ 个独立指数之和（$alpha$ 为整数时）。
- Beta–Binomial：$X|p tilde "Bin"(n,p)$，$p tilde "Beta"(a,b)$ $=>$ $X$ 服从 Beta–Binomial，$E[X]=n a\/(a+b)$。
- $"Var"(X)=0 <=>$ $X$ 几乎必然等于常数。
- 若 $X,Y$ 独立，则 $E[g(X)h(Y)]=E[g(X)]E[h(Y)]$。
- 二元正态的任一线性组合仍正态；$X,Y$ 独立 $<=>$ $"Cov"=0$。
- 熵：$H=sum p_i log_2(1\/p_i) <= log_2 n$（均匀取等）；固定 $p_1=p$ 其余 3 值等分时 $H_max=-p log_2 p-(1-p)log_2(1-p)+(1-p)log_2 3$。
- 蒙特卡洛：$"Var"(hat H)="Var"(h)\/n$；接受-拒绝 $C >= sup f\/g$、接受率 $1\/C$、平均尝试 $C$；重要性采样 $hat H=frac(1,n) sum h(Y) f(Y)\/g(Y)$，要求 $g>0$ 于 $h f != 0$ 处。

#pagebreak()

#align(center)[#text(size: 9.5pt, weight: "bold")[背面：十二个解题模板 · 分布识别 · 易错清单]]

= 11. 十二个解题模板

+ *求常数 $c$*：令 $integral integral f=1$，先画区域再积。
+ *求边缘*：$f_X (x)=integral f(x,y) dif y$，$y$ 的限从区域读。
+ *判独立*：$f=f_X f_Y$ 且支撑是矩形；有一个不满足就不独立。
+ *条件密度*：$f_(X|Y)=f(x,y)\/f_Y (y)$，分母是边缘不是联合。
+ *卷积*：先定 $x$ 的范围，再分段写 $f_(X+Y)$。
+ *变量替换*：解反函数 → 算 $abs(det J)$ → 写密度 → *重定支撑*。
+ *条件期望*：先写条件密度/PMF，再按定义积或和。
+ *对称性*：iid 时 $E[X|X+Y]=(X+Y)\/2$；顺序统计量等可能。
+ *MLE*：似然 → log → 求导 → *检查边界*（Unif 的 $max$）。
+ *后验*：$p(theta|"data") prop p(theta)L(theta)$，认共轭族读参数。
+ *置信区间*：枢轴量 → 分位数 → 反解参数；Hoeffding 直接套 $epsilon$。
+ *马尔可夫*：平稳解 $pi=pi P$；吸收时间列 $h_i=1+sum p_(i j)h_j$。

= 12. 看到关键词选分布

#table(columns: (1.35fr, 1fr), stroke: 0.3pt, inset: 2.6pt,
  table.header([*题干出现*], [*分布*]),
  [n 次独立试验的成功次数], [Bin],
  [首次成功所需的试验次数], [Geom],
  [第 r 次成功所需的试验次数], [NBin],
  [不放回抽 n 个中的成功数], [HGeom],
  [单位时间/面积内的到达数], [Pois],
  [等待时间、寿命、无记忆], [Expo],
  [等可能落在区间内], [Unif],
  [n 个独立指数之和], [Gamma],
  [独立正态的线性组合], [Normal],
  [标准正态平方和], [$chi^2$],
  [多项计数、稀疏化给定总数], [Multinomial],
)

= 13. 十个高频错误

+ $Pr(A|B)$ 与 $Pr(B|A)$ 互换（Bayes 第一大坑）。
+ 把"不相关"当"独立"（只有联合正态才行）。
+ 求 $E[g(X)]$ 先求 $g(X)$ 的分布（应直接用 LOTUS）。
+ 卷积分段漏掉一半支撑。
+ 雅可比忘绝对值、忘改支撑。
+ $E[X^2|Y]$ 写成 $(E[X|Y])^2$。
+ 置信区间说成"参数落在区间内的概率"。
+ MLE 忽略 $theta >= max x_i$ 的约束。
+ 平稳分布方程少归一化条件。
+ $E[min X_i]$ 写成 $sum 1\/lambda_i$（应为 $1\/sum lambda_i$）。

= 14. 英文句式（开头就写）

Let $X$ be ... / By LOTP, conditioning on $Y$, ... / Since $X$ and $Y$ are independent, ...
By LOTUS, ... / Taking the derivative of the CDF, $f_X = F_X'$. / By memorylessness, ...
By symmetry, ... / Completing the square, ... / By Markov applied to $e^(t X)$, ...
The likelihood is proportional to ... / The posterior is proportional to prior $times$ likelihood.
First-step analysis gives ... / Solving $pi = pi P$ with $sum pi_i = 1$, ...
