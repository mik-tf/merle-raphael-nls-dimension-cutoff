---
title: "The radial Merle-Raphaël Spectral Property holds exactly up to dimension 12"
description: "For radial functions the Spectral Property behind the log-log blow-up law of the mass-critical nonlinear Schrödinger equation holds in dimensions 2 to 12 and in no higher dimension; for all functions the last dimension is 10. The proofs combine estimates uniform in the dimension with outward-rounded interval computation."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "DejaVu Sans Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "The radial Merle-Raphaël Spectral Property"
header-includes:
  - \newtheorem{proposition}[theorem]{Proposition}
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** The proof by Merle and Raphaël of the log-log blow-up law for the mass-critical nonlinear Schrödinger equation in $\mathbb R^d$ rests on a coercivity statement for two explicit Schrödinger operators, called the Spectral Property. We prove that for radial functions, among all $d\ge2$, it holds if and only if $d\le12$. Yang, Roudenko and Zhao had verified the radial property for $d=11,12$ in floating-point arithmetic. A preprint of 23 December 2026 proved it for $d\le11$, found the threshold 12 by floating-point computation up to $d=18$, and left its proof open. We also prove that for all functions the property holds if and only if $d\le10$. This second threshold was first proved in the same preprint; our proof is independent of it and gives an explicit coercivity constant. The positive part uses interval arithmetic with outward rounding, with written error bounds for the infinite tail and a separate argument for the logarithm in dimension two. The negative part covers every higher dimension: monotonicity lemmas for the ground state reduce all $d\ge90$ (for all functions, all $d\ge60$) to one inequality on a compact set, and certified negative directions in finite element spaces settle the remaining dimensions one by one. Failure of the property limits this method of proof. It does not show that the log-log law is false.

**Keywords.** Nonlinear Schrödinger equation, mass-critical, log-log blow-up, ground state, spectral property, computer-assisted proof, interval arithmetic.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25619369](https://doi.org/10.5281/zenodo.25619369). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

The focusing nonlinear Schrödinger equation with mass-critical power,
$$i\,\partial_t\psi+\Delta\psi+|\psi|^{4/d}\psi=0,\qquad \psi(0)=\psi_0\in H^1(\mathbb R^d),\tag{1}$$
has solutions that become infinite in finite time. In dimension two it is the standard model for the self-focusing of a laser beam. The threshold is set by the ground state $Q$, the unique positive radial solution in $H^1$ of
$$\Delta Q-Q+Q^{1+4/d}=0,\tag{2}$$
whose existence, uniqueness and strict decrease in $r=|y|$ are due to Kwong [Kwo89] in full generality. Solutions with mass below that of $Q$ are global [Wei83]. For masses slightly above it, and negative energy, Merle and Raphaël proved in a series of papers [MR03, MR04, MR05, Rap05, MR06] that the solution blows up at the log-log rate
$$\|\nabla\psi(t)\|_{L^2}\sim\left(\frac{\log|\log(T^*-t)|}{T^*-t}\right)^{1/2}$$
up to an explicit constant, where $T^*$ is the blow-up time. Their proof uses one hypothesis about the linearisation of (1) near $Q$, which we now state.

Write $\Lambda f=(d/2)f+y\cdot\nabla f$ and define two Schrödinger operators with decaying potentials,
$$L_1=-\Delta+\frac2d\Big(\frac4d+1\Big)Q^{4/d-1}\,y\cdot\nabla Q,\qquad L_2=-\Delta+\frac2d\,Q^{4/d-1}\,y\cdot\nabla Q.\tag{3}$$
Both potentials are negative. For $\varepsilon=\varepsilon_1+i\varepsilon_2\in H^1(\mathbb R^d)$ consider the orthogonality conditions
$$(\varepsilon_1,Q)=(\varepsilon_1,\Lambda Q)=(\varepsilon_1,yQ)=0,\qquad(\varepsilon_2,\Lambda Q)=(\varepsilon_2,\Lambda^2Q)=(\varepsilon_2,\nabla Q)=0.\tag{4}$$
The *Spectral Property* in dimension $d$, written SP($d$), says that there is a $\delta>0$ such that all $\varepsilon\in H^1$ with (4) satisfy
$$(L_1\varepsilon_1,\varepsilon_1)+(L_2\varepsilon_2,\varepsilon_2)\ \ge\ \delta\left(\int|\nabla\varepsilon|^2+\int|\varepsilon|^2e^{-|y|}\right).\tag{5}$$
The *radial* Spectral Property is the same statement for radial $\varepsilon$; the conditions with $yQ$ and $\nabla Q$ are then empty. The weight $e^{-|y|}$ may be replaced by $e^{-\gamma|y|}$ for any $\gamma>0$ without changing the truth of either property, because each such weighted integral is bounded by a constant times the bracket in (5).

```{=latex}
\begin{theorem}[radial functions]\label{thm:radial}
```

Let $d\ge2$ be an integer. Then the radial Spectral Property holds if and only if $d\le12$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-radial
label: PROVED
-->

The second theorem was proved first in an anonymous preprint of 23 December 2026, cited here as [Ano26]. The proof given here is independent of that one.

```{=latex}
\begin{theorem}[all functions]\label{thm:full}
```

Let $d\ge2$ be an integer. Then SP($d$) holds if and only if $d\le10$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-full
label: PROVED
-->

Both proofs are computer-assisted. The inequalities checked by machine are finite in number and are evaluated in interval arithmetic with outward rounding; everything around them is proved by hand in this paper. Figure 1 shows how the ranges of $d$ are divided among the arguments.

**Related work.** In dimension one the ground state is explicit, and Merle and Raphaël [MR05] reduced the property to a few scalar inequalities. For $d=2,3,4$ Fibich, Merle and Raphaël [FMR06] gave a proof assisted by floating-point computation of the ground state and of the zero-energy solutions of $L_1$ and $L_2$. They also reported that the property as stated fails numerically for $d=5,6$. Yang, Roudenko and Zhao [YRZ18] traced that report to the condition imposed at the edge of the computational ball: the relevant zero-energy solutions decay like $r^{2-d}$ and do not have zero derivative there. With the correct condition they obtained, as a numerically assisted theorem, the Spectral Property for $5\le d\le10$ and its radial version for $d=11,12$. For nonradial functions in $d=11,12$ they call their computation indecisive. Li and Yang [LY26] recently proved with rigorous numerics that the linearised operator of the three-dimensional cubic equation has no embedded eigenvalue, which is a different question about a different operator.

![The state of the Spectral Property in each dimension, for all functions and for radial functions, with the argument that settles it. Every dimension $d\ge2$ is covered.](figures/phase_diagram.png){width=96%}

<!-- audio-description
Two horizontal bars over a dimension axis. The upper bar, for all functions, is marked as holding from two to ten and failing from eleven on, by finite element functions up to fifty-nine and by a uniform argument from sixty. The lower bar, for radial functions, holds from two to twelve and fails from thirteen on, by finite element functions up to eighty-nine and by a uniform argument from ninety.
-->

**The preprint [Ano26].** This preprint determined the threshold for all functions. It proves SP($d$) for $2\le d\le10$ in ball arithmetic, together with the case $d=1$ and two variants of the conditions (4). It also proves that SP($d$) fails for every $d\ge11$, with one explicit trial function of angular momentum two and an exact sum-of-squares certificate valid for all these $d$ at once. That argument for failure is shorter than ours. For radial functions it proves the property for $d=11$. It then reports, from floating-point computation and expressly not as a proof, that the radial property (5) holds at $d=12$ and fails for $13\le d\le18$, and it leaves the certification of the radial threshold open. The proofs here do not use it.

**What is new here.** Theorem \ref{thm:radial} settles the question left open there, for the conditions (4): the radial property is proved at $d=12$ and disproved for every $d\ge13$. Theorem \ref{thm:full} is a second, independent proof of a known result, by a different method and with different programs. It adds the explicit constant $\delta =$ `0x1.0624dd2f1a9fbp-10` ($>9.99\cdot10^{-4}$) in (5) for all $2\le d\le10$. The radial threshold for the variant of (4) with $|y|^2Q$ in place of $\Lambda Q$ is not treated here; for it the preprint reports, again from floating-point computation only, that the property holds up to $d=16$ and fails at $d=17$ and $18$. We searched the public web, arXiv, OpenAlex, Crossref, Zenodo and GitHub on 24 December 2026 and found no other proof of either threshold; Google Scholar, MathSciNet and zbMATH were not searched.

**What failure means.** SP($d$) is a sufficient condition in the argument of Merle and Raphaël. If it fails, that argument, with the quadratic forms (3), the conditions (4) and the bound (5), stops working. The failure proved here therefore says that this route ends at $d=10$, or at $d=12$ for radial data. It does not disprove log-log blow-up in higher dimensions, nor does it exclude a proof with other orthogonality conditions or another functional.

# Reduction to radial problems {#sec.reduction}

Put $u=Q^{4/d}$ and $p=Q'/Q<0$. The potentials in (3) are the radial functions
$$V_1=\Big(1+\frac4d\Big)\frac2d\,r\,p\,u,\qquad V_2=\frac2d\,r\,p\,u.\tag{6}$$
We expand $\varepsilon_1$ and $\varepsilon_2$ in spherical harmonics $Y_\ell$. The two forms in (5) do not mix harmonics. The conditions (4) act only on a few of them: $(\varepsilon_1,Q)$ and $(\varepsilon_1,\Lambda Q)$ on the radial part of $\varepsilon_1$, $(\varepsilon_2,\Lambda Q)$ and $(\varepsilon_2,\Lambda^2Q)$ on the radial part of $\varepsilon_2$, and $(\varepsilon_1,yQ)$, $(\varepsilon_2,\nabla Q)$ on the parts with $\ell=1$. For $\ell\ge2$ there is no condition at all. So SP($d$) is equivalent to a list of independent statements, one for each operator and each $\ell$, provided that one $\delta$ serves for all of them.

The difficulty of high dimensions can be seen directly. For a function $g(r)Y_\ell$ with $g=r^{-(d-2)/2}h$ and $x=\ln r$, one has
$$\frac{(L_1gY_\ell,gY_\ell)}{\|Y_\ell\|^2}=\int_{-\infty}^\infty\Big[h_x^2+\Big(\ell+\frac{d-2}2\Big)^2h^2+r^2V_1h^2\Big]dx.\tag{7}$$
The Hardy constant $(\ell+(d-2)/2)^2$ grows like $d^2/4$, and so does the size of $r^2V_1$ near $r\approx\sqrt d$. Which of the two wins is decided by a constant. The next two sections compute it in the limit of large $d$, with error bounds that hold from $d=60$ on.

# The ground state in large dimension {#sec.ground}

In this section $d>4$ is an integer. We use from the literature that $Q$ exists, is unique and satisfies $Q'<0$ for $r>0$ [Kwo89], that $Q$ decays exponentially with $Q'/Q\to-1$ [BL83], and that the operator $L_+=-\Delta+1-(1+4/d)Q^{4/d}$ has exactly one negative direction, because $Q$ minimises the Gagliardo-Nirenberg quotient [Wei83, Wei85].

## Variables {#sec.variables}

Let
$$\eta=\frac1d,\qquad m=1-2\eta,\qquad c=\eta(1+2\eta),\qquad k=d-2-\frac4d,$$
and, with $x=\ln r$ as independent variable,
$$a=-\frac{rQ'}{dQ}>0,\qquad P=\frac{r^2u}{d^2},\qquad T=\frac{r^2}{d^2}=\eta s,\qquad s=\frac{r^2}d.$$
Equation (2) is then exactly the system
$$a_x=d\,[P-T-a(m-a)],\qquad P_x=(2-4a)P,\qquad T_x=2T,\tag{8}$$
with $a\to0$ at $r=0$ and $a\sim r/d$ at infinity. The potential of $L_1$ becomes $r^2V_1=-2(1+4\eta)d^2aP$.

To see what to expect, let $d\to\infty$ with $s$ fixed. Then (8) forces $P\approx a(1-a)$, and the second equation gives $a_x\approx2a(1-a)$, so $a$ passes from 0 to 1 as $s$ crosses a number of order one. The lemmas below turn this picture into inequalities. The first two compare $a$ with its limits.

```{=latex}
\begin{lemma}\label{lem:zero}
```

For all $r>0$, $a(a-m)\le T+\eta a$. Equivalently, $w=-Q'/Q$ satisfies $w^2-(d-1)w/r-1\le0$, and in particular $w\le1+(d-1)/r$. This holds for every $d\ge2$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-zero
label: PROVED
-->

*Proof of Lemma \ref{lem:zero}.* Let $h=w^2-(d-1)w/r-1$. Equation (2) gives $w'=u+h$. Suppose $h>0$ at some point. Then $w$ lies above the positive root of $w\mapsto h$, which decreases in $r$, while $w$ increases. So $h$ stays positive from there on, $w'\ge h$, and $w$ becomes infinite at a finite $r$. This is impossible, because $Q$ is positive and smooth for all $r$. The first form of the claim is the second multiplied by $r^2/d^2$. $\square$

```{=latex}
\begin{lemma}[monotonicity]\label{lem:mono}
```

The function $a$ is nondecreasing in $r$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-mono
label: PROVED
-->

*Proof of Lemma \ref{lem:mono}.* For a real number $\lambda$ let $v_\lambda=rQ'+\lambda Q=Q(\lambda-da)$. By scaling, $L_+v_\lambda=f_\lambda$ with
$$f_\lambda=Q\Big[\Big(2-\frac{4\lambda}d\Big)u-2\Big].$$
Since $Q'<0$, $u$ is strictly decreasing, so $f_\lambda$ is positive for $r<\rho_\lambda$ and negative for $r>\rho_\lambda$, where $u(\rho_\lambda)=(1-2\lambda/d)^{-1}$, and $\rho_\lambda=0$ if there is no such point. The number $\rho_\lambda$ depends continuously on $\lambda$.

Suppose $a$ is not monotone. It is analytic, vanishes at $r=0$ and tends to infinity, so it has a local maximum $x_0$, followed by a next local minimum $x_3$, and it decreases strictly between them. Take $\lambda=da(x_0)$. Then $v_\lambda\ge0$ near $x_0$ with a double zero at $x_0$, hence $v_\lambda''(x_0)\ge0$, $f_\lambda(x_0)\le0$ and $\rho_\lambda\le x_0$. Equality is impossible: $f_\lambda(x_0)=0$ would give $v_\lambda''(x_0)=0$ and $v_\lambda'''(x_0)=-f_\lambda'(x_0)>0$, against $v_\lambda\ge0$. So $\rho_\lambda<x_0$. In the same way $\rho_\lambda>x_3$ for $\lambda=da(x_3)$.

For $\lambda$ between these two values let $r_\lambda\in(x_0,x_3)$ be the point with $da(r_\lambda)=\lambda$. By continuity there is a $\lambda>0$ with $\rho_\lambda=r_\lambda$; fix it. The nodal interval of $v_\lambda$ that ends at $r_\lambda$ has $v_\lambda<0$ and $f_\lambda>0$. It does not reach $r=0$, because $a(0)=0<\lambda/d$. The nodal interval that starts at $r_\lambda$ has $v_\lambda>0$ and $f_\lambda<0$. It is bounded, because $a\to\infty$. The restrictions of $v_\lambda$ to these two intervals, extended by zero, have disjoint supports, and on each of them the form of $L_+$ equals $\int v_\lambda f_\lambda<0$. So $L_+$ has two negative directions, a contradiction. $\square$

## Bounds for the derivative of $a$ {#sec.derivative}

The next two lemmas enclose $a_x$ between explicit functions of $a$ and $T$. They measure the distance from the limit system by
$$Z=P-T-(1+2\eta)a(m-a).$$

```{=latex}
\begin{lemma}[lower bound]\label{lem:lower}
```

$Z>0$ for all $r>0$. Consequently $a_x=2a(m-a)+dZ\ge2a(m-a)$ and $P\ge T+(1+2\eta)a(m-a)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-lower
label: PROVED
-->

*Proof of Lemma \ref{lem:lower}.* A computation from (8) gives $Z_x=S+qZ$ with
$$S=4a\,[c(m-a)-T],\qquad q=2da-k.$$
The weight $\omega=Q^2r^k$ satisfies $\omega_x=-q\,\omega$, so $(Z\omega)_x=S\omega$. The product $Z\omega$ tends to 0 at both ends. By Lemma \ref{lem:mono} the bracket in $S$ is strictly decreasing, so $S$ changes sign once, from positive to negative. Hence $Z\omega$ first rises from 0 and then falls to 0, and it is positive. The formula for $a_x$ is (8) rewritten with $c\,d=1+2\eta$. $\square$

```{=latex}
\begin{lemma}[upper bound]\label{lem:upper}
```

Let $\Gamma=T(1+c/m)+\eta c$. Where $a>1/2$,
$$a_x\le2a(m-a)+\frac{4a\Gamma}{2a-1}.$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-upper
label: PROVED
-->

*Proof of Lemma \ref{lem:upper}.* First, $S\ge-4a\Gamma$. This is clear where $a<m$. Where $a\ge m$, Lemma \ref{lem:zero} gives $4ac(a-m)\le4c(T+\eta a)\le4a(cT/m+\eta c)$. Now let $\Xi=4\eta a\Gamma/(2a-1)$. Since $q=d(2a-1)+2+4\eta$, $\Gamma_x\le2\Gamma$ and $a_x\ge0$,
$$q\Xi-\Xi_x-4a\Gamma\ \ge\ \frac{4\eta\Gamma}{2a-1}\Big[4\eta a+\frac{a_x}{2a-1}\Big]\ \ge\ 0,$$
so $\Xi_x\le q\Xi+S$. If $Z>\Xi$ at one point, then $((Z-\Xi)\omega)_x=\omega(S+q\Xi-\Xi_x)\ge0$ from there on, and $(Z-\Xi)\omega$ stays above a positive number. But $(Z-\Xi)\omega\le Z\omega\to0$. Hence $Z\le\Xi$, and $a_x=2a(m-a)+dZ$ gives the claim. $\square$

## Position of the transition {#sec.position}

It remains to locate the transition of $a$ on the scale of $s$. Let $s_*$ be the value of $s$ at the point where $a=1/2$; that point is unique by Lemma \ref{lem:lower}. For $d$ with $m>1/2$ let $E(d)$ be the mean of $\sigma\in(0,1)$ for the density proportional to
$$\sigma^{k/2-1}\Big(1+\frac{\sigma^m}{2m-1}\Big)^{-d}.\tag{9}$$

```{=latex}
\begin{lemma}[position]\label{lem:position}
```

Let $d_0>4$. Then $s_*\le1/(2E(d_0))$ for all $d\ge d_0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-position
label: PROVED
-->

*Proof of Lemma \ref{lem:position}.* *(i) The mean of $s$.* Write $\langle\cdot\rangle$ for the mean with respect to $\omega\,dx$. Integrating $\omega_x$, $(T\omega)_x$ and $(Z\omega)_x$ over the line gives
$$\langle a\rangle=\frac k{2d},\qquad\langle aT\rangle=\frac{k+2}{2d}\langle T\rangle,\qquad\langle S\rangle=0.$$
The last identity reads $\langle aT\rangle=c(m\langle a\rangle-\langle a^2\rangle)$, which is at most $c\langle a\rangle(m-\langle a\rangle)$. Therefore
$$\langle T\rangle\le\frac{ck}{k+2}\Big(m-\frac k{2d}\Big).$$
Here $k/d=m-4\eta^2$ and $(k+2)/d=m(1+2\eta)$, so
$$\langle s\rangle=d\,\langle T\rangle\le\frac{(m-4\eta^2)(m+4\eta^2)}{2m}=\frac m2-\frac{8\eta^4}m<\frac12.$$

*(ii) Comparison.* Let $\sigma=s/s_*$ and $\theta=(2m-1)\sigma^{-m}$. By Lemma \ref{lem:lower} the function $\sigma^{-m}a/(m-a)$ is nondecreasing where $a<m$, and at $\sigma=1$ it equals $1/(2m-1)$. With $\hat a=m/(1+\theta)$ this gives $a\le\hat a$ for $\sigma<1$ and $a\ge\hat a$ for $\sigma>1$; the second is trivial where $a\ge m$. The weight $\omega_0=\sigma^{k/2}(1+1/\theta)^{-d}$ satisfies $(\ln\omega_0)_x=k-2d\hat a$, while $(\ln\omega)_x=k-2da$. So $\omega/\omega_0$ increases up to $\sigma=1$ and decreases after it. The first fact shows that the mean of $\sigma$ over $\{\sigma<1\}$ with weight $\omega$ is at least the mean with weight $\omega_0$, which is $E(d)$ because $dx=d\sigma/(2\sigma)$. Points with $\sigma\ge1$ only raise the mean. So $\langle\sigma\rangle\ge E(d)$, and with (i), $s_*E(d)\le\langle s\rangle<1/2$.

*(iii) $E$ is nondecreasing.* It is enough that the logarithmic derivative of (9),
$$\mathcal L(d)=\sigma\frac{d}{d\sigma}\ln\Big[\sigma^{k/2-1}\Big(1+\frac{\sigma^m}{2m-1}\Big)^{-d}\Big]=\frac12\Big[d-2-\frac4d-\frac{2(d-2)}{1+\theta}\Big]-1,$$
with $\theta=(1-4\eta)\sigma^{-m}$ as in (ii), is nondecreasing in $d$ for each fixed $\sigma\le1$, since then the densities have a monotone likelihood ratio. Let $y=-\ln\sigma\ge0$ and $c_0=1-4\eta$, so that $\theta\ge c_0$. Differentiation in $d$ gives
$$2\,\frac{\partial\mathcal L}{\partial d}=\frac{\theta-1}{\theta+1}+\frac4{d^2}+\frac{2(d-2)\theta}{(1+\theta)^2}\Big[\frac4{d^2c_0}+\frac{2y}{d^2}\Big].$$
For $\theta\ge1$ this is positive. For $c_0\le\theta\le1$, the sum of the first and third terms, multiplied by $(1+\theta)^2$, is at least $\theta^2-1+8(d-2)\theta/(d^2c_0)$. This increases in $\theta$ and is 0 at $\theta=c_0$, because $1-c_0^2=8(d-2)/d^2$. $\square$

![Left: the mean $E(d)$ of Lemma \ref{lem:position}, by quadrature, with the certified enclosures at $d=60$ and $d=90$. Right: the bound $1/(2E(d))$ and the position $s_*$ of the transition computed from the ground state in floating point. The dotted line in the right panel marks the level $1/2$. The curves are illustrations; the proof uses the two enclosures only.](figures/large_d.png){width=96%}

<!-- audio-description
Two panels against the dimension. On the left the mean E rises from about 0.79 at dimension sixty towards one, with two small error bars. On the right the bound one over two E falls from about 0.63 towards one half, and the computed position s star stays just below one half, under the bound.
-->

Figure 2 shows both sides of Lemma \ref{lem:position}. The last lemma turns the bound on $s_*$ into a bound on $s$ as a function of $a$.

```{=latex}
\begin{lemma}\label{lem:sbound}
```

Let $1/2<a<m$, $t=(2m-1)a/(m-a)$ and $\bar s\ge s_*$. Then $s\le\bar s\,t\,\big(1+(2\eta/m)(t-1)\big)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-sbound
label: PROVED
-->

*Proof of Lemma \ref{lem:sbound}.* For $a>1/2$, part (ii) of the previous proof gives $\sigma^m\le t$, and $t\ge1$. By Bernoulli's inequality, $t^{1/m}=t\cdot t^{2\eta/m}\le t(1+(2\eta/m)(t-1))$. $\square$

# Failure in all large dimensions {#sec.large}

```{=latex}
\begin{proposition}\label{prop:large}
```

SP($d$) fails for every $d\ge60$, and the radial Spectral Property fails for every $d\ge90$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop-large
label: PROVED
-->

*Proof of Proposition \ref{prop:large}.* Take $\varepsilon_2=0$ and $\varepsilon_1=gY_\ell$ with $g=r^{-(d-2)/2}h$, where $h$ is a function of $a$ supported in $[a_-,a_+]\subset(1/2,m)$. Lemma \ref{lem:lower} makes $a$ a legitimate variable, since $a_x>0$ there. Let
$$\Theta_-=2a(m-a),\qquad\Theta_+=2a(m-a)+\frac{4a\bar\Gamma}{2a-1},$$
where $\bar\Gamma$ is $\Gamma$ with $T=\eta s$ and $s$ replaced by its bound from Lemma \ref{lem:sbound}, with $\bar s=1/(2E(d_0))$. Then $\Theta_-\le a_x\le\Theta_+$. Insert $P\ge(1+2\eta)a(m-a)$ in (7), use $(\ell+(d-2)/2)^2=d^2[m^2/4+\ell\eta+\ell(\ell-2)\eta^2]$, and change variables from $x$ to $a$. This gives
$$\frac{(L_1\varepsilon_1,\varepsilon_1)}{d^2\|Y_\ell\|^2}\le\eta^2\int h'(a)^2\,\Theta_+\,da-\int\frac{n_\ell\,h^2}{\Theta}\,da,\tag{10}$$
$$n_\ell=2(1+4\eta)(1+2\eta)a^2(m-a)-\frac{m^2}4-\ell\eta-\ell(\ell-2)\eta^2,$$
with $\Theta=\Theta_+$ where $n_\ell\ge0$ and $\Theta=\Theta_-$ where $n_\ell<0$. Everything on the right of (10) is an explicit function of $\eta$ and $a$.

For the first claim let $\ell=2$ and $d_0=60$. None of the conditions (4) acts on $\ell=2$. The program encloses $E(60)$ in $[0.792848,0.797989]$, so $\bar s\le0.630638$. It takes $h$ continuous and piecewise linear with 128 pieces on $[516/1024,828/1024]$ and bounds the right side of (10) for all real $\eta\in[0,1/60]$, cut into 256 intervals. On each of them the upper bound is negative. The values lie in $[-0.011961,-0.011395]$ on the interval at $\eta=0$ and in $[-0.0022387,-0.0017996]$ on the interval at $\eta=1/60$, when $h$ is scaled so that the largest absolute value it takes is 1. The distance to zero is always at least 4.1 times the width of the enclosure, and this ratio does not depend on the scale of $h$.

For the second claim let $\ell=0$ and $d_0=90$, where $E(90)\in[0.827570,0.839841]$ and $\bar s\le0.604178$. The program finds three piecewise linear functions on $[516/1024,860/1024]$ such that the right side of (10) is negative definite on their span, for every $\eta\in[0,1/90]$. The smallest ratio of a pivot to its enclosure width is 1.63. On radial $\varepsilon_1$ only the two conditions $(\varepsilon_1,Q)=(\varepsilon_1,\Lambda Q)=0$ act. So the span contains a nonzero function that satisfies them and has a negative form. $\square$

The reason for the failure can be read off in the limit $\eta=0$. There $n_\ell=2a^2(1-a)-1/4$ for every $\ell$, which is positive for $1/2<a<(1+\sqrt5)/4$. In this range, which corresponds to $r$ of order $\sqrt d$, the potential of $L_1$ exceeds the Hardy constant, and since the derivative term in (10) carries the factor $\eta^2$, a negative direction is available at small cost.

# Failure in the remaining dimensions {#sec.finite}

```{=latex}
\begin{proposition}\label{prop:finite}
```

SP($d$) fails for $11\le d\le59$, and the radial Spectral Property fails for $13\le d\le89$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop-finite
label: PROVED
-->

*Proof of Proposition \ref{prop:finite}.* Put $g=r^{-(d-2)/2}h$ for even $d$ and $g=r^{-(d-3)/2}h$ for odd $d$, and let $\hat\ell=\ell+(d-2)/2$. The form of $L_1$ on $gY_\ell$ becomes, up to the factor $\|Y_\ell\|^2$,
$$\int\Big[rh'^2+\Big(\frac{\hat\ell^2}r+rV_1\Big)h^2\Big]dr\quad\text{or}\quad\int\Big[r^2h'^2+\Big(\hat\ell^2-\frac14+r^2V_1\Big)h^2\Big]dr\tag{11}$$
respectively, so that no large power of $r$ occurs. We take $h$ continuous and piecewise linear on a grid of dyadic points, zero at the first and last. Such a function gives an element of $H^1$ with compact support, so there is no truncation error. The matrix of the form is a tridiagonal interval matrix, built from the enclosure of $Q$ described in Section [6.1](#sec.enclosure). The number of negative pivots in its $LDL^T$ factorisation is the number of independent negative directions.

For $\ell=2$ no condition acts. The matrix has at least one certified negative pivot for each $d=11,\dots,59$; the ratio of the pivot to its enclosure width is at least $1.69\cdot10^5$.

For radial functions two conditions act. Let $M$ be the matrix of the form and let the two columns of $C$ hold the weights $Q$ and $\Lambda Q$. If $M$ is invertible, the number of negative directions of $M$ on $\ker C^T$ equals
$$\mathrm{neg}(M)+\mathrm{neg}(-C^TM^{-1}C)-2,\tag{12}$$
where $\mathrm{neg}$ counts negative eigenvalues. For $d=13,\dots,20$ there are two negative directions, and the determinant of $C^TM^{-1}C$ is certified to be negative, so (12) equals 1. For $d=21,\dots,89$ the matrix has at least three negative directions, and two conditions cannot remove them all. $\square$

The certified ratios for radial functions are in Table 1. They are smallest at $d=14$ and $d=20$, next to the dimensions where the count of negative directions changes, and even there the certified quantity is more than 23 times the width of its enclosure.

| dimension | negative directions of $M$ | conditions | smallest ratio to width |
|:----|:--------------|:---|:-----|
| 13 | 2, determinant in $[-1.73257,-1.73182]$ | 2 | $2.3\cdot10^3$ |
| 14 | 2, determinant negative | 2 | $23.7$ |
| 15 to 19 | 2, determinant negative | 2 | $2.8\cdot10^3$ |
| 20 | 2, determinant negative | 2 | $102$ |
| 21 to 89 | at least 3 | 2 | $1.34\cdot10^3$ |

: Failure for radial functions in dimensions 13 to 89.

For the threshold itself the failure can be shown with a function that can be written down. In dimension $d$ let $\varepsilon_2=0$ and
$$\varepsilon_1=r^2\,\big(Q/Q(0)\big)^{\alpha}(1+\beta r^2)\,Y_2.\tag{13}$$
This function lies in $H^1$ and is not subject to any condition. For $d=11$, $\alpha=11/10$ and $\beta=-107/50$, a direct interval integration gives $(L_1\varepsilon_1,\varepsilon_1)\le-0.03926\,\|\varepsilon_1\|^2$, with a distance to zero 464 times the width of the enclosure. Table 2 and Figure 3 give more values. This second computation is independent of the matrices above, and it was carried out for $11\le d\le25$ and $d=27,28,30,31$. The other dimensions rest on the matrices.

| $d$ | $\alpha$ | $\beta$ | upper bound for the quotient |
|--:|:--|:--|--:|
| 11 | $11/10$ | $-107/50$ | $-0.0392$ |
| 12 | $11/10$ | $-121/125$ | $-0.0952$ |
| 13 | $11/10$ | $-637/1000$ | $-0.1498$ |
| 14 | $13/16$ | 0 | $-0.1451$ |
| 20 | $13/16$ | 0 | $-0.4441$ |
| 31 | $13/16$ | 0 | $-0.8833$ |

: Certified upper bounds for $(L_1\varepsilon_1,\varepsilon_1)/\|\varepsilon_1\|^2$ with the function (13), rounded up.

Figure 3 shows the same bounds. Next to them are floating-point values, for $d\le16$, of the lowest eigenvalue $\mu$ of the $\ell=2$ form relative to the weight $r^{-2}$, that is, the minimum of $(L_1h,h)/\int r^{-2}h^2$ over functions of angular momentum 2. The form is positive exactly when $\mu>0$. The sign changes between $d=10$ and $d=11$.

![Left: certified upper bounds for the quotient of the explicit function (13) with $\ell=2$, for $11\le d\le25$ and $d=27,28,30,31$. Right: floating-point values of the lowest eigenvalue $\mu$ of the $\ell=2$ form of $L_1$ relative to the weight $r^{-2}$. The left panel is part of the proof; the right one is an illustration.](figures/l2_quotient.png){width=96%}

<!-- audio-description
Two panels. On the left, points for dimensions eleven to thirty-one all lie below zero and move down from about minus four hundredths to about minus nine tenths. On the right, a decreasing curve crosses zero between dimension ten and dimension eleven.
-->

*Proof of the failure parts of Theorems \ref{thm:radial} and \ref{thm:full}.* For the failure of SP($d$), Proposition \ref{prop:large} covers $d\ge60$ and Proposition \ref{prop:finite} covers $11\le d\le59$. For radial functions the same two propositions cover $d\ge90$ and $13\le d\le89$. $\square$

# Proof for low dimensions {#sec.low}

In this section we prove the positive part of the theorems.

```{=latex}
\begin{proposition}\label{prop:low}
```

SP($d$) holds for $2\le d\le10$ with $\delta =$ `0x1.0624dd2f1a9fbp-10` ($>9.99\cdot10^{-4}$). The radial Spectral Property holds for $2\le d\le12$; for $d=11,12$ one may take $\delta =$ `0x1.0c6f7a0b5ed8dp-20` ($>9.99\cdot10^{-7}$).

```{=latex}
\end{proposition}
```

<!-- statement
id: prop-low
label: PROVED
-->

The method is the one of Fibich, Merle and Raphaël [FMR06]: the number of negative directions of each radial operator is read from the zeros of one solution, and the orthogonality conditions are tested on a small matrix of inner products. The work here is to make each step a proof. We first enclose $Q$, then bound everything that happens beyond the computed radius, and then state what the numbers imply.

## Enclosure of the ground state {#sec.enclosure}

All numbers are intervals with floating-point end points, and every operation rounds outwards. The initial value problem for $u$ and $p$,
$$u'=\frac4d\,p\,u,\qquad p'=1-u-p^2-\frac{d-1}r\,p,\qquad u(0)=b,\quad p(0)=0,\tag{14}$$
is solved on successive intervals with Taylor models of degree 20. Here a Taylor model is a list of intervals $c_0,\dots,c_{19}$ and an interval $C$; it stands for all continuous functions $f$ on the step such that at each time $t$ there are numbers $\gamma_k(t)\in c_k$ and $\gamma(t)\in C$ with $f(t)=\sum_k\gamma_k(t)t^k+\gamma(t)t^{20}$. Sums, products and integrals from 0 of such functions stay in the model computed for them. If the integral operator of (14) maps a model into itself, then the Picard iterates that start in the model stay there and converge to the solution, so the solution belongs to the model.

The value $b=u(0)$ of the ground state is found by bisection with two rigorous tests. The energy $\tfrac12Q'^2-\tfrac12Q^2+\tfrac{d}{2(d+2)}Q^{2+4/d}$ does not increase with $r$. If it is negative at some radius, that is, if
$$p^2<1-\frac d{d+2}\,u,$$
then the solution can neither reach zero nor tend to zero, where the energy would be at least 0. If instead $p<0$ and $p^2>1+(d-1)|p|/r$ at some radius, then $p'<0$ from there on, the inequality persists, $p$ tends to $-\infty$ at a finite radius and $Q$ has a zero there. The initial values with a zero, and those with neither a zero nor decay, form two disjoint open sets, and by [Kwo89] exactly one initial value lies in neither. So the first test shows that $b$ is too small and the second that it is too large. The bracket obtained has width about $10^{-11}$.

Forward integration of (14) is unstable, and it is stopped at a radius of about 14. Beyond it we use $v=r^{(d-1)/2}Q$ and $w=-v'/v$. They satisfy
$$v''=g_\infty v,\qquad w'=w^2-g_\infty,\qquad g_\infty=1+\frac{(d-1)(d-3)}{4r^2}-u.\tag{15}$$
The equation for $w$ is stable when $r$ decreases. Rough bounds valid up to infinity are improved with the exact identity
$$w(r)=w(r+h)e^{-2\varkappa h}+\int_0^he^{-2\varkappa t}\big[\varkappa^2-(w-\varkappa)^2+g_\infty\big](r+t)\,dt,$$
which holds for any number $\varkappa$; the logarithm of $u$ is then integrated forwards. This gives an enclosure of $u$ and $p$ on $[0,R]$, where the final radius $R$ is about 45.

## Bounds beyond the computed radius {#sec.tail}

Fix one of the two operators, with potential $V$, a harmonic $\ell$ and the constant $\delta$ of the proposition. Consider
$$A=(1-\delta)(-\Delta)+V-\delta e^{-r}\tag{16}$$
on functions $r^\ell G(r)Y_\ell$. Put $N=d+2\ell$, $\nu=N-2$ and $\mathcal V=(V-\delta e^{-r})/(1-\delta)$. The equation $A(r^\ell GY_\ell)=r^\ell FY_\ell$ reads, with $\mathcal F=F/(1-\delta)$,
$$G''+\frac{N-1}rG'=\mathcal VG-\mathcal F.\tag{17}$$
Let $\phi$ be the regular solution with $\mathcal F=0$ and $\phi(0)=1$. For each condition that acts on this harmonic, with weight $r^\ell F_j$, let $U_j$ be the regular solution with source $F_j$ and $U_j(0)=0$. The weights $F_j$ are $Q$, $\Lambda Q$ and $\Lambda^2Q$, where by (2)
$$\Lambda Q=\Big(\frac d2+rp\Big)Q,\qquad\Lambda^2Q=\Big(r^2(1-u)+2rp+\frac{d^2}4\Big)Q.$$
On $[0,R]$ these solutions and the integrals $\int_0^RU_iF_jr^{N-1}dr$ are enclosed with Taylor models as before. This subsection bounds what is left. Every integral on $[R,\infty)$ below is evaluated upwards.

```{=latex}
\begin{lemma}[size of the tails]\label{lem:tails}
```

Let $0<\kappa<1$ satisfy $\kappa<1-u(R)$, and $\kappa<1-u(R)-1/(4R^2)$ if $d=2$. Then for $r\ge R$
$$Q(r)\le Q(R)\Big(\frac Rr\Big)^{\lfloor(d-1)/2\rfloor}e^{-\kappa(r-R)},\qquad u(r)\le u(R)\,\frac Rr\,e^{-4\kappa(r-R)/d},\qquad|rp|\le d-1+r.$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-tails
label: PROVED
-->

*Proof of Lemma \ref{lem:tails}.* The third bound is Lemma \ref{lem:zero}. In (15) we have $g_\infty>\kappa$ on $[R,\infty)$, because $u$ decreases and the term $(d-1)(d-3)/(4r^2)$ is negative only for $d=2$. If $w(r_1)<\sqrt\kappa$ at some $r_1\ge R$, then $w'<\kappa-g_\infty<0$ as long as $|w|<\sqrt\kappa$. The derivative stays away from zero there, because $g_\infty$ is bounded below by a number larger than $\kappa$ on $[r_1,\infty)$ (it is continuous, larger than $\kappa$, and tends to 1). So $w$ decreases, reaches 0, and stays negative, since $w'<0$ wherever $w=0$. Then $v$ is eventually increasing, against $v>0$ and $v\to0$. So $w\ge\sqrt\kappa\ge\kappa$. Integration gives $v(r)\le v(R)e^{-\kappa(r-R)}$, which is the first bound with the exponent $(d-1)/2$ in place of its integer part. The second is the power $4/d$ of it, where $2(d-1)/d\ge1$ was used. $\square$

With these bounds, and with $J_n=\int_R^\infty(r/R)^ne^{-\lambda(r-R)}dr=\frac1\lambda+\frac n{\lambda R}J_{n-1}$, one gets explicit numbers
$$\begin{aligned}e&\ge\int_R^\infty t|\mathcal V|\,dt,&\qquad e'&\ge\int_R^\infty\frac{t^2}R|\mathcal V|\,dt,\\ \tau&\ge\int_R^\infty t|\mathcal F|\,dt,&\qquad\theta_j&\ge\int_R^\infty|F_j|\,\varrho\,t^{N-1}dt,\end{aligned}\tag{18}$$
where $\varrho=1$ for $N>2$ and $\varrho=t/R$ for $N=2$. For the sources we use $|\Lambda Q|\le(3d/2-1+r)Q$ and $|\Lambda^2Q|\le(d^2/4+2(d-1)+2r+r^2)Q$. The next lemma says how far a solution can move away from the solution without potential and source. The case $N=2$ occurs only for $d=2$, $\ell=0$; there the second solution of the free equation is a logarithm and needs its own norm.

```{=latex}
\begin{lemma}[solutions beyond $R$]\label{lem:forward}
```

Let $G$ solve (17) on $[R,\infty)$, and let $g_0=G(R)$, $h_0=RG'(R)$.

(i) Let $N>2$, $\omega=(R/r)^\nu$, $G_\infty=g_0+h_0/\nu$ and $G_0=g_0\omega+G_\infty(1-\omega)$. If $\epsilon=e/\nu<1/2$, then for $r\ge R$
$$|G|\le B=\frac{\max(|g_0|,|G_\infty|)+\tau/\nu}{1-\epsilon},\qquad|G-G_0|\le B\epsilon+\frac\tau\nu.$$

(ii) Let $N=2$ and $G_0=g_0+h_0\ln(r/R)$. If $\epsilon=e'<1/2$, then for $r\ge R$
$$|G|\le B\,\frac rR,\quad B=\frac{\max(|g_0|,|h_0|)+\tau}{1-\epsilon},\qquad|G-G_0|\le(B\epsilon+\tau)\frac rR.$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-forward
label: PROVED
-->

*Proof of Lemma \ref{lem:forward}.* (i) Equation (17) says $(r^{N-1}G')'=r^{N-1}(\mathcal VG-\mathcal F)$. Integrating twice from $R$,
$$G(r)=G_0(r)+\int_R^r\frac t\nu\Big[1-\Big(\frac tr\Big)^\nu\Big](\mathcal VG-\mathcal F)(t)\,dt.\tag{19}$$
Since $0\le\omega\le1$, $|G_0|\le\max(|g_0|,|G_\infty|)$. The bracket lies in $[0,1]$. With $B_1$ the supremum of $|G|$ on $[R,r_1]$, (19) gives $B_1\le\max(|g_0|,|G_\infty|)+\epsilon B_1+\tau/\nu$, hence $B_1\le B$ for every $r_1$, and (19) again gives the second bound.

(ii) Now
$$G(r)=G_0(r)+\int_R^rt\ln\frac rt\,(\mathcal VG-\mathcal F)(t)\,dt.\tag{20}$$
We measure $G$ by the supremum of $|G|R/r$. As $1+\ln x\le x$ for $x\ge1$, $|G_0|\le\max(|g_0|,|h_0|)\,r/R$. As $\ln(r/t)\le r/t$ and $t\ge R$, we have $t\ln(r/t)\le t\,r/R$. The source therefore contributes at most $\tau r/R$. If $|G|\le B_1t/R$ on $[R,r_1]$, the potential contributes at most $B_1\frac rR\int_R^\infty\frac{t^2}R|\mathcal V|dt\le B_1e'\frac rR$. The rest is as in (i). $\square$

The zeros of $\phi$ on $[0,R]$ are counted on small cells: where the enclosure of $\phi$ contains zero, the enclosure of $\phi'$ must have a definite and constant sign, so that each such run of cells holds at most one zero. Beyond $R$ the next lemma applies.

```{=latex}
\begin{lemma}[zeros beyond $R$]\label{lem:zeros}
```

The solution $\phi$ has at most one zero in $[R,\infty)$. It has none if $g_0>0$ and, for $N>2$, $G_\infty>B\epsilon$, or, for $N=2$, $h_0>B\epsilon$, where $\tau=0$ in $B$; the same holds with all signs reversed.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-zeros
label: PROVED
-->

*Proof of Lemma \ref{lem:zeros}.* Let $N>2$. In (19) the bracket is at most $1-\omega$, so $\phi\ge g_0\omega+(G_\infty-B\epsilon)(1-\omega)>0$ under the stated condition. Let $N=2$. In (20), $\ln(r/t)\le\ln(r/R)$, so the integral is at most $\ln(r/R)\,Be'$, and $\phi\ge g_0+(h_0-B\epsilon)\ln(r/R)>0$.

For the first statement let $r_1\ge R$ be a zero of $\phi$ and start the integration at $r_1$, where $h_1=r_1\phi'(r_1)\ne0$. For $N>2$ let $\omega_1=(r_1/r)^\nu$ and let $B_1$ be the supremum of $|\phi|/(1-\omega_1)$. In (19) the bracket is at most $1-\omega_1$, so $B_1\le|h_1|/\nu+\epsilon B_1$, and the integral is at most $\frac\epsilon{1-\epsilon}\frac{|h_1|}\nu(1-\omega_1)$, which is less than $\frac{|h_1|}\nu(1-\omega_1)$ because $\epsilon<1/2$. Hence $\phi$ has no further zero. For $N=2$ divide by $\ln(r/r_1)$ instead and use $t\ln(t/r_1)\le t^2/r_1\le t^2/R$. $\square$

To test the orthogonality conditions we need solutions of $AW_j=F_j$ that do not grow. They are combinations of $U_j$ and $\phi$. For any solution $G$ of (17) the quantity $M_G(r)=rG'+\nu G$ satisfies $M_G'=r(\mathcal VG-\mathcal F)$, hence has the limit
$$\Lambda_G=h_0+\nu g_0+\int_R^\infty t(\mathcal VG-\mathcal F)\,dt.\tag{21}$$
We enclose this limit by inserting $G=G_0$ on $[R,R+20]$, cell by cell with the enclosure of $w$ in (15), and by bounding the remaining terms with Lemma \ref{lem:forward} and with (18) from $R+20$ on. When the enclosure of $\Lambda_\phi$ does not contain zero, which was found in all cases where it is needed, put
$$W_j=U_j-\frac{\Lambda_{U_j}}{\Lambda_\phi}\,\phi.\tag{22}$$

```{=latex}
\begin{lemma}[decaying solutions]\label{lem:decay}
```

Let $\gamma=W_j(R)$ and $B=(|\gamma|+\tau/\nu)/(1-\epsilon)$ for $N>2$, $B=(|\gamma|+\tau)/(1-\epsilon)$ for $N=2$. Then for $r\ge R$
$$\Big|W_j-\gamma\Big(\frac Rr\Big)^\nu\Big|\le B\epsilon+\frac\tau\nu\quad(N>2),\qquad|W_j-\gamma|\le B\epsilon+\tau\quad(N=2).$$
Moreover $W_j=O(r^{-\nu})$ for $N>2$, and $W_j$ has a finite limit for $N=2$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-decay
label: PROVED
-->

*Proof of Lemma \ref{lem:decay}.* Write $f=\mathcal VW_j-\mathcal F_j$. By construction $M_{W_j}\to0$, so $M_{W_j}(r)=-\int_r^\infty tf\,dt$. For $N>2$, $(r^\nu W_j)'=r^{\nu-1}M_{W_j}$ and
$$W_j(r)=\gamma\Big(\frac Rr\Big)^\nu-r^{-\nu}\int_R^r\xi^{\nu-1}\int_\xi^\infty tf(t)\,dt\,d\xi.$$
The double integral is at most $\frac1\nu\int_R^\infty t|f|dt$ after division by $r^\nu$, and the argument of Lemma \ref{lem:forward} finishes the bound. Since $f$ decays exponentially, the double integral itself converges, which gives $O(r^{-\nu})$.

For $N=2$ we have $rW_j'=-\int_r^\infty tf\,dt$, and therefore
$$W_j(r)=\gamma-\int_R^\infty tf(t)\min\Big(\ln\frac tR,\ln\frac rR\Big)dt.\tag{23}$$
So $W_j$ is bounded. The part of (23) with the potential is at most $e'\sup|W_j|$, as $\ln(t/R)\le t/R$. The part with the source is at most $\int_R^\infty t\ln(t/R)|\mathcal F_j|dt$, which has a logarithm that is absent from the definition of $\tau$ in (18). It is nevertheless at most $\tau$. Indeed $\ln(t/R)\le(t-R)/R$, the bound used for $t|\mathcal F_j|$ is a sum of terms $\mathrm{const}\cdot t^ne^{-\kappa(t-R)}$ with $n\le3$, and an integration by parts gives
$$\int_R^\infty\frac{t-R}R\,t^ne^{-\kappa(t-R)}dt\le\frac{n+1}{\kappa R}\int_R^\infty t^ne^{-\kappa(t-R)}dt,$$
where $(n+1)/(\kappa R)<1$ since $R>45$ and $\kappa>1/2$. Letting $r\to\infty$ in (23) shows that the limit exists. $\square$

The integration by parts is the following: with $\iota_n=\int_R^\infty t^ne^{-\kappa(t-R)}dt$ the left side times $\kappa R$ equals $\int_R^\infty\big(t^n+n(t-R)t^{n-1}\big)e^{-\kappa(t-R)}dt\le(n+1)\iota_n$.

Finally put $K_{ij}=\int_0^\infty W_iF_jr^{N-1}dr$. The part on $[0,R]$ is a combination of the enclosed integrals of $U_i$ and $\phi$. The part beyond $R$ is $\gamma_i\int_R^\infty(R/r)^\nu F_jr^{N-1}dr$, enclosed cell by cell up to $R+20$ and bounded after that, with an error of at most $(B\epsilon+\tau/\nu)\theta_j$, or $(B\epsilon+\tau)\theta_j$ for $N=2$. Thus every entry of $K$ is enclosed, with the cut at $R$ and the cut at $R+20$ both accounted for.

## From the numbers to the inequality {#sec.index}

Let $z$ be the certified number of zeros of $\phi$ on $(0,\infty)$, or an upper bound for it. We call the restriction of the form of $A$ to one harmonic a sector.

```{=latex}
\begin{lemma}[index and conditions]\label{lem:index}
```

(i) A subspace of compactly supported functions of the sector on which $(A\cdot,\cdot)$ is negative definite has dimension at most $z$.

(ii) Suppose that there is a $z$-dimensional space of vectors $c$ on which $\sum c_ic_jK_{ij}$ is negative definite. Then $(Af,f)\ge0$ for every $f\in H^1$ in the sector that is orthogonal to all weights $F_j$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-index
label: PROVED
-->

*Proof of Lemma \ref{lem:index}.* (i) If such a space had dimension $z+1$, the operator with zero boundary condition on a large ball would have at least $z+1$ negative eigenvalues. The corresponding eigenfunction number $z+1$ has $z$ zeros inside the ball and one on the boundary, and by Sturm comparison $\phi$ would have at least $z+1$ zeros.

(ii) Suppose first that $g$ has compact support, is orthogonal to all $F_j$ and satisfies $(Ag,g)<0$. For $W=\sum c_iW_i$ in the given space we would like to use
$$\begin{aligned}(A(tg+W),tg+W)&=t^2(Ag,g)+2t\sum_ic_i(g,F_i)+\sum_{i,j}c_ic_jK_{ij}\\&=t^2(Ag,g)+\sum_{i,j}c_ic_jK_{ij},\end{aligned}\tag{24}$$
which is negative for $(t,c)\ne0$, and so would contradict (i) in dimension $z+1$. As $W$ need not have compact support, we replace it by $\chi_nW$ with cutoff functions $\chi_n$ that equal 1 on a ball containing the support of $g$. The mixed term does not change. For the last term, multiplying $AW=F$ by $\chi_n^2W$ and integrating by parts gives
$$(A\chi_nW,\chi_nW)=(1-\delta)\int W^2|\nabla\chi_n|^2+\int\chi_n^2WF,\qquad F=\sum_ic_iF_i.\tag{25}$$
The second integral tends to $\sum c_ic_jK_{ij}$. It remains to choose $\chi_n$ such that the first tends to 0.

For $N>2$ let $\chi_n$ fall linearly from 1 at $r=n$ to 0 at $r=2n$. By Lemma \ref{lem:decay} the function $r^\ell W$ is $O(r^{\ell-\nu})$, so the integral is $O(n^{-2}\cdot n^{2\ell-2\nu+d})=O(n^{2-N})$.

For $N=2$ the solution $W$ tends to a constant that is in general not zero, and a linear cutoff leaves a contribution that does not tend to 0. We take the logarithmic cutoff
$$\chi_n(r)=1\ (r\le n),\qquad\chi_n(r)=2-\frac{\ln r}{\ln n}\ (n\le r\le n^2),\qquad\chi_n(r)=0\ (r\ge n^2).\tag{26}$$
It is Lipschitz with compact support, and
$$\int_{\mathbb R^2}|\nabla\chi_n|^2=2\pi\int_n^{n^2}\frac{dr}{r(\ln n)^2}=\frac{2\pi}{\ln n}\longrightarrow0.$$
As $W$ is bounded, the first integral in (25) tends to 0 in this case also.

So for large $n$ the form in (24), with $\chi_nW$ in place of $W$, is negative on the compact unit sphere of the $(z+1)$-dimensional space of pairs $(t,c)$. The functions $tg+\chi_nW$ therefore span a space of dimension $z+1$, which contradicts (i). Hence $(Ag,g)\ge0$.

Now let $f\in H^1$ be orthogonal to all $F_j$. Choose compactly supported $f_n\to f$ in $H^1$ and fixed compactly supported functions $\zeta_i$ in the sector with $(\zeta_i,F_j)$ equal to 1 for $i=j$ and 0 otherwise; they exist because the weights are linearly independent. Then $f_n-\sum_i(f_n,F_i)\zeta_i$ is orthogonal to the weights and tends to $f$, and the form of $A$ is continuous on $H^1$. $\square$

*Proof of Proposition \ref{prop:low}.* The sectors that must be checked are $\ell=0,1,2$ for each of the two operators; for radial functions only $\ell=0$. For $\ell>2$ the form of $A$ exceeds the one with $\ell=2$, for the same radial function, by $(1-\delta)(\ell(\ell+d-2)-2d)\int g^2r^{d-3}dr\ge0$.

For $L_1$ with $\ell=2$ and for $L_2$ with $\ell=1$ and $\ell=2$ the computation gives $z=0$, and the form of $A$ is nonnegative without any condition. In particular the condition with $\nabla Q$ in (4) is not needed. For $L_1$ with $\ell=1$ it gives $z=1$ and $K_{11}<0$. For $L_1$ with $\ell=0$ it gives $z=1$ and $K_{11}<0$ if $d=2$, and $z=2$, $K_{11}<0$ and $\det K>0$ if $d\ge3$. For $L_2$ with $\ell=0$ it gives $z=1$, and a combination $c=(\alpha,1)$ with $\sum c_ic_jK_{ij}<0$. The numbers are in Table 3. By Lemma \ref{lem:index}, $A\ge0$ in every sector under the conditions (4). By the definition (16) of $A$ this is $(L_i\varepsilon_i,\varepsilon_i)\ge\delta\int|\nabla\varepsilon_i|^2+\delta\int|\varepsilon_i|^2e^{-r}$ in every sector, and summation over the harmonics gives (5). $\square$

| $d$ | $L_1$, $\ell=0$ | ratio | $L_1$, $\ell=1$ | ratio | $L_2$, $\ell=0$ | ratio |
|:-|:--------|:-----|:------|:-----|:------|:-----|
| 2 | $-0.13375358$ | $1.8\cdot10^8$ | $-0.6305499$ | $2.6\cdot10^7$ | $-1.4442307$ | $1.4\cdot10^6$ |
| 3 | $2.42107545$ | $1.8\cdot10^7$ | $-0.63409453$ | $2.5\cdot10^7$ | $-1.855781$ | $1.7\cdot10^6$ |
| 4 | $0.223195415$ | $5.8\cdot10^7$ | $-0.72608376$ | $2.3\cdot10^7$ | $-2.638832$ | $1.5\cdot10^6$ |
| 5 | $0.15360906$ | $1.0\cdot10^7$ | $-0.9209318$ | $1.0\cdot10^7$ | $-4.068705$ | $4.6\cdot10^5$ |
| 6 | $0.17063953$ | $6.9\cdot10^6$ | $-1.27017875$ | $1.1\cdot10^7$ | $-6.71405$ | $3.2\cdot10^5$ |
| 7 | $0.24985562$ | $8.5\cdot10^6$ | $-1.879209$ | $1.5\cdot10^7$ | $-11.74962$ | $2.1\cdot10^5$ |
| 8 | $0.44163007$ | $4.4\cdot10^6$ | $-2.94944855$ | $1.8\cdot10^7$ | $-21.6575$ | $8.1\cdot10^4$ |
| 9 | $0.890492$ | $7.2\cdot10^5$ | $-4.8610535$ | $7.1\cdot10^7$ | $-41.8237$ | $5.4\cdot10^4$ |
| 10 | $1.94437$ | $1.7\cdot10^5$ | $-8.318188$ | $4.3\cdot10^6$ | $-84.252$ | $2.8\cdot10^4$ |
| 11 | $4.3231$ | $3.9\cdot10^4$ | not needed | | $-179.02$ | $1.3\cdot10^4$ |
| 12 | $7.8719$ | $1.4\cdot10^4$ | not needed | | $-388.65$ | $1.1\cdot10^4$ |

: Numbers deciding the positive part (each inside its certified enclosure). The ratio is the distance to zero divided by the enclosure width. For $L_1$, $\ell=0$ we give $K_{11}$ at $d=2$ and $\det K$ for $d\ge3$; for $\ell=1$, $K_{11}$; for $L_2$, the form at $(\alpha,1)$. Rows 11, 12 are radial only.

Figure 4 shows the ratios. They fall as $d$ grows because the entries of $K$ vary over more orders of magnitude, and the smallest is still above $10^4$.

![Distance of each deciding number to zero, divided by the width of its enclosure, on a logarithmic scale. A value above 1 is a certified sign. Dimensions 11 and 12 are for radial functions only.](figures/margins.png){width=80%}

<!-- audio-description
Three sets of points over dimensions two to twelve on a logarithmic scale. All lie far above one, between about ten thousand and about two hundred million, and drift down as the dimension grows.
-->

For $d=5$ the determinant is about $0.154$. If zero derivative is imposed at a finite radius, as in [FMR06], a floating-point computation gives about $-0.020$ at radius 14 and about $-0.021$ at radius 20 and at radius 40. The sign is wrong at every one of these radii, so the cause is the boundary condition and not the size of the interval. This agrees with the explanation of Yang, Roudenko and Zhao [YRZ18] and shows why the tail has to be treated by a lemma.

With Section [5](#sec.finite), Proposition \ref{prop:low} completes the proofs of Theorems \ref{thm:radial} and \ref{thm:full}.

# Computer arithmetic and controls {#sec.arith}

All certified numbers come from four short C programs that use IEEE double precision with the rounding mode set upwards. A lower bound is obtained by rounding the negated quantity upwards, so one mode serves both ends of an interval. The programs use only sums, products and quotients, and no library function or square root enters a bound. A certificate is printed only after every inequality it needs has been decided.

Such programs are correct only if the processor rounds as assumed. Before and after every computation a test therefore reads the rounding mode and evaluates six sums, quotients and products whose upward-rounded values are known. If anything differs, the program stops without a certificate. The programs were also given nine tasks that they must refuse, and they refused all of them. The section [Code and data](#sec.code) lists these tests and the compiler settings.

# What the proof relies on {#sec.relies}

The proof uses three published results that we did not reprove. The first is the theorem of Kwong [Kwo89]: the ground state exists, is unique, and satisfies $Q'<0$ for $r>0$. The strict sign of $Q'$ enters every lemma of Section [3](#sec.ground). The second is the exponential decay of $Q$ and of its derivatives, together with the regularity of $Q$ [BL83]. The third is the fact that the linearised operator $L_+$ has exactly one negative direction [Wei85], which is used only in Section [3](#sec.ground).

It also relies on computation: on the IEEE arithmetic of the processor, on the compiler, and on the four programs. The floating-point values in Figures 2 and 3, namely the function $s_*$ and the eigenvalue $\mu$, illustrate the result and are not used in any proof.

The constants $60$ and $90$ in the uniform argument are convenient and not optimal. The choice has no effect on the theorems, because smaller dimensions are treated one by one.

# Concluding remarks {#sec.end}

For radial functions the Spectral Property holds in dimensions 2 to 12 and in no higher dimension. For all functions the last dimension is 10. The two thresholds have different causes. At $d=11$ the property is destroyed by a function of angular momentum two, as was also found in [Ano26]. The orthogonality conditions involve only angular momenta zero and one, so nothing controls this direction once the well of $L_1$ is deep enough to hold a negative state in it. For radial functions this mechanism is absent. The property then survives in two more dimensions, until the conditions no longer remove all negative directions of the radial forms.

In high dimension the picture becomes simple. At radii of order $\sqrt d$ the potential of $L_1$ exceeds the Hardy barrier on a fixed range of the variable $a$. Relative to this excess, the cost of localising a function there is of order $d^{-2}$ and the angular momentum enters only at order $d^{-1}$. The number of negative directions therefore exceeds the number of conditions, and one inequality on a compact set is enough for all large dimensions together.

The failure limits one method of proof. For $d\ge11$, and for $d\ge13$ among radial functions, the coercivity estimate (5) is false. This does not decide whether the log-log law holds in those dimensions.

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/merle-raphael-nls-dimension-cutoff (DOI: 10.5281/zenodo.25619369). The repository contains:

- `code/uniform_cert.c`, the inequality on a compact set of Section [4](#sec.large);
- `code/fail_cert.c` and `code/fem_cert.c`, the failure in single dimensions of Section [5](#sec.finite);
- `code/pos_cert.c`, the positive part of Section [6](#sec.low);
- `code/ivtm.h`, the interval arithmetic and the enclosure of the ground state;
- `code/run_all.sh` and `code/sabotage.sh`, the cases and the tests of Table 4;
- `code/crosscheck_float.py`, a floating-point check of the signs;
- `results/`, the output of every case with checksums;
- `figures/`, the figures and the scripts that draw them.

The certified programs are written in C99 and need nothing beyond the C library. They were compiled with gcc 13.3.0 on x86-64 with these options:

```text
-std=c99 -msse2 -mfpmath=sse -mno-fma
-ffp-contract=off -frounding-math -fno-fast-math
-fno-builtin -fexcess-precision=standard
```

The rounding mode is set through volatile assembly statements, and each computation is entered through a volatile function pointer, so the compiler cannot move arithmetic across the change of mode. A disassembly shows no fused multiplication and no x87 instruction. The 158 output files obtained at optimisation levels `-O0` and `-O2` are byte-identical. Only this compiler was used, and the programs have not been checked by a proof assistant.

The signs were also computed a second time in ordinary floating-point arithmetic, with another integrator and with $\delta=0$, for $3\le d\le13$. That computation gives the same two thresholds. It is a check and not a part of the proof.

Table 4 lists the nine tests that must be refused. Four of them damage the arithmetic, and five ask for a false statement or for one that the method cannot prove. All nine were refused at both optimisation levels.

| Change | Result |
|:----------------------------------|:----------------------------------------|
| rounding to nearest | stopped by the rounding test |
| rounding downwards | stopped by the rounding test |
| flushing of subnormal numbers | stopped by the rounding test |
| mode reset during the run | stopped by the rounding test |
| uniform argument from $d=40$ | form not negative definite |
| failure for $\ell=2$ claimed at $d=10$ | not enough negative directions |
| radial failure claimed at $d=12$ | not enough negative directions |
| SP(11) claimed | $L_1$ at $\ell=2$ and $L_2$ at $\ell=1$ refused |
| radial SP(13) claimed | determinant in $[-1.981,-1.976]$, wrong sign |

: Tests that must be refused.

The fifth line says only that the uniform argument does not reach $d=40$. The Spectral Property does fail there, by the argument of Section [5](#sec.finite).

The following commands reproduce the results. The first compiles the programs, runs all 158 cases at `-O0` and `-O2`, and prints `O0 == O2: 158 outputs` before two SHA-256 digest lines. The second should print nothing. The third should print 18 lines beginning with `caught`.

```bash
bash code/run_all.sh build
diff -r build/O2 results/cases
bash code/sabotage.sh build
```

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[Ano26]** Anonymous, *The Merle-Raphaël spectral property for mass-critical NLS holds exactly in dimensions $d\le10$*, preprint, version 0.1.0-candidate, Zenodo (23 December 2026), doi:10.5281/zenodo.25575538.

**[BL83]** H. Berestycki, P.-L. Lions, *Nonlinear scalar field equations, I existence of a ground state*, Arch. Rational Mech. Anal. **82** (1983), 313-345, doi:10.1007/BF00250555.

**[FMR06]** G. Fibich, F. Merle, P. Raphaël, *Proof of a Spectral Property related to the singularity formation for the $L^2$ critical nonlinear Schrödinger equation*, Physica D **220** (2006), 1-13, doi:10.1016/j.physd.2006.06.010.

**[Kwo89]** M. K. Kwong, *Uniqueness of positive solutions of $\Delta u-u+u^p=0$ in $\mathbb R^n$*, Arch. Rational Mech. Anal. **105** (1989), 243-266, doi:10.1007/BF00251502.

**[LY26]** D. Li, K. Yang, *The linearized cubic NLS has no embedded eigenvalue*, Invent. Math. **245** (2026), 879-975, doi:10.1007/s00222-026-01419-3.

**[MR03]** F. Merle, P. Raphaël, *Sharp upper bound on the blow-up rate for the critical nonlinear Schrödinger equation*, Geom. Funct. Anal. **13** (2003), 591-642, doi:10.1007/s00039-003-0424-9.

**[MR04]** F. Merle, P. Raphaël, *On universality of blow-up profile for $L^2$ critical nonlinear Schrödinger equation*, Invent. Math. **156** (2004), 565-672, doi:10.1007/s00222-003-0346-z.

**[MR05]** F. Merle, P. Raphaël, *The blow-up dynamic and upper bound on the blow-up rate for critical nonlinear Schrödinger equation*, Ann. of Math. **161** (2005), 157-222, doi:10.4007/annals.2005.161.157.

**[MR06]** F. Merle, P. Raphaël, *On a sharp lower bound on the blow-up rate for the $L^2$ critical nonlinear Schrödinger equation*, J. Amer. Math. Soc. **19** (2006), 37-90, doi:10.1090/S0894-0347-05-00499-6.

**[Rap05]** P. Raphaël, *Stability of the log-log bound for blow up solutions to the critical non linear Schrödinger equation*, Math. Ann. **331** (2005), 577-609, doi:10.1007/s00208-004-0596-0.

**[Wei83]** M. I. Weinstein, *Nonlinear Schrödinger equations and sharp interpolation estimates*, Comm. Math. Phys. **87** (1983), 567-576, doi:10.1007/BF01208265.

**[Wei85]** M. I. Weinstein, *Modulational stability of ground states of nonlinear Schrödinger equations*, SIAM J. Math. Anal. **16** (1985), 472-491, doi:10.1137/0516034.

**[YRZ18]** K. Yang, S. Roudenko, Y. Zhao, *Blow-up dynamics and spectral property in the $L^2$-critical nonlinear Schrödinger equation in high dimensions*, Nonlinearity **31** (2018), 4354-4392, doi:10.1088/1361-6544/aacc41, arXiv:1712.07647.
