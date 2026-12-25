---
title: "In which dimensions does the Merle-Raphaël Spectral Property hold?"
description: "A plain-language companion introduction to a proof that the radial Merle-Raphaël Spectral Property holds exactly up to dimension 12"
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "In which dimensions does the Spectral Property hold?"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A strong laser beam can focus itself until it collapses. Merle and Raphaël proved the log-log law of this collapse in the dimensions where a coercivity condition, the Spectral Property, holds. That condition drops off a sharp dimensional cliff: it holds up to dimension 10 for general disturbances, a threshold first proved in a preprint of 23 December 2026, and up to dimension 12 for radial ones, then fails in every higher dimension because the valley in the energy keeps its depth while the cost of confining a disturbance in it goes down. Guaranteed interval arithmetic settles the low and middle dimensions one by one, including dimension 12, full-space failure in dimensions 11 to 59 and radial failure in dimensions 13 to 89, while estimates in $1/d$ capture all large dimensions at once, from 60 on in general and from 90 on in the radial case. It accompanies the research paper *The radial Merle-Raphaël Spectral Property holds exactly up to dimension 12*.

**Keywords.** Nonlinear Schrödinger equation; self-focusing; blow-up; spectral property; interval arithmetic; computer-assisted proof.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25619369](https://doi.org/10.5281/zenodo.25619369). This text is licensed under CC BY 4.0.*

# A beam that focuses itself {#sec.beam}

A strong laser beam changes the glass it passes through. Where the light is brighter, the glass slows it more, and the beam acts as its own lens. Diffraction works against this and spreads the beam out. The nonlinear Schrödinger equation describes the competition,
$$i\,\partial_t\psi+\Delta\psi+|\psi|^{4/d}\psi=0.$$
Here $d$ is the dimension of space. For the cross-section of a beam $d=2$, and $t$ is the distance along the beam. The power $4/d$ is chosen so that focusing and spreading are exactly in balance when the wave is squeezed. This is called the *mass-critical* case.

The balance is decided by one special wave, the *ground state* $Q$. A wave with less mass (total squared intensity) than $Q$ never collapses [Wei83]. A wave with slightly more mass can become infinitely high at a finite time $T$.

# The law of collapse {#sec.law}

The obvious guess for the speed of collapse is that the height of the wave grows like a pure power of the remaining time $T-t$. Computations and formal arguments pointed to a small correction, a logarithm of a logarithm. Between 2003 and 2006 Merle and Raphaël proved that this correction is right in every dimension in which a certain condition, the Spectral Property described below, is known to hold. There the gradient of the wave grows like
$$\left(\frac{\log|\log(T-t)|}{T-t}\right)^{1/2}$$
for waves with negative energy and mass slightly above that of $Q$ [MR05; MR06].

Their proof has one ingredient that depends on numbers. Near the collapse the wave looks like $Q$, shrunk and slightly disturbed. The proof needs to know that a certain energy of the disturbance is positive, once a few special directions have been removed. This is the *Spectral Property*. It is a statement about two explicit operators built from $Q$, and it has to be checked separately in each dimension.

For $d=1$ there is a formula for $Q$, and Merle and Raphaël did the check [MR05]. Fibich, Merle and Raphaël treated $d=2,3,4$ with the help of numerical computation [FMR06], and Yang, Roudenko and Zhao went on, also numerically, to $d=10$ [YRZ18]. For disturbances that depend only on the distance from the centre, called *radial*, their numerical computation reached $d=12$. These numerical checks used ordinary computer arithmetic, without guaranteed error bounds.

# Two last dimensions {#sec.answer}

The paper proves that these are the ends of the road. For radial disturbances the Spectral Property holds for $d=2$ to 12 and fails in every dimension from 13 on. For all disturbances it holds for $d=2$ to 10 and fails in every dimension from 11 on.

The two statements have a different history. The second one, with the number 10, was proved first in an anonymous preprint of 23 December 2026 [Ano26]. The proof in the paper does not use that one and works differently. The first statement was known in part. The same preprint proved the radial property up to dimension 11. For dimension 12 there was only numerical evidence, first from Yang, Roudenko and Zhao and then from the preprint, which also saw the property fail in dimensions 13 to 18. The preprint left the proof open. The new parts are a proof for dimension 12 and a proof that the radial property fails in every dimension from 13 on.

# Why large dimensions fail {#sec.why}

The energy of a disturbance has two parts. The first depends on where the disturbance sits, and one can draw it as a landscape. The second is the cost of confinement: a disturbance squeezed into a narrow valley has to vary quickly, and this costs energy.

A disturbance has a real and an imaginary part, and each has its own operator that measures its energy. The figure shows the landscape of the *first operator*, the one for the real part. The *angular momentum* of a disturbance counts how it varies as one moves around the centre at a fixed distance: zero means that it does not vary, one means that it has opposite signs on opposite sides, and larger numbers mean more changes of sign.

Confinement and landscape compete. The Spectral Property fails if some allowed disturbance can sit in the valley and still have negative total energy.

![The energy landscape of the first operator for disturbances of angular momentum two, in dimensions 4, 10 and 16. The horizontal axis is the distance from the centre divided by $\sqrt d$, and heights are divided by the height at the centre. The curves were computed in ordinary floating-point arithmetic for illustration.](figures/landscape.png){width=80%}

<!-- audio-description
Three curves start at height one at the centre, fall below zero, reach their lowest point near distance one, and rise again. The lowest points are close to minus one fifth for all three dimensions.
-->

The figure shows the landscape for three values of $d$, drawn to a common scale. The valley always lies near $r=\sqrt d$ and reaches down to about one fifth below zero. It hardly changes. What changes is the cost of confinement. When distances are measured in units of $\sqrt d$ and energies in units of the height at the centre, as in the figure, it falls like $1/d^2$. In low dimension the cost outweighs the valley. In high dimension the valley wins.

The Spectral Property removes a few special directions, and one may hope that they block the valley. But these directions are either radial or have angular momentum one. A disturbance of angular momentum two meets no obstacle at all, and it is the one that destroys the property from $d=11$ on. If only radial disturbances are allowed, two of the special directions are still in the way. They keep the energy positive for two more dimensions, and at $d=13$ they no longer suffice.

# How to settle infinitely many dimensions {#sec.how}

There is no formula for $Q$ when $d\ge2$, so numbers are unavoidable. The computer programs of the paper use *interval arithmetic*: every quantity is stored as a lower and an upper bound, and every operation rounds the bounds outward. If the program reports that an interval lies above zero, the true number is above zero, whatever the rounding errors were. The same care is needed for the part of space beyond the last grid point, and there the bounds are proved by hand.

This handles one dimension at a time. For the infinitely many large dimensions the paper uses $1/d$ as a variable. All dimensions from 90 on then correspond to points of the short interval from 0 to $1/90$, and the ground state can be compared with a simple explicit function, with an error that is controlled on the whole interval. The program covers this interval by finitely many small pieces and checks one inequality on each. For all disturbances, 60 is already large enough. The dimensions in between, from 13 to 89 and from 11 to 59, are settled one by one. In each of them the program looks at disturbances made of finitely many straight pieces and proves that enough independent ones among them have negative energy.

# Concluding remarks {#sec.conclusion}

The Spectral Property has a last dimension: 12 for radial disturbances, and 10 for all of them. The reason is a valley in the energy landscape that keeps its depth while the cost of sitting in it goes down.

This limits one method of proof. It does not decide whether the log-log law holds in the dimensions where the property fails.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

This introductory text accompanies *The radial Merle-Raphaël Spectral Property holds exactly up to dimension 12*, by Michaël Perreault, published with its code and data at <https://github.com/mik-tf/merle-raphael-nls-dimension-cutoff>.

# References {#sec.references .unnumbered}

**[Ano26]** Anonymous, *The Merle-Raphaël spectral property for mass-critical NLS holds exactly in dimensions $d\le10$*, preprint, version 0.1.0-candidate, Zenodo (23 December 2026), doi:10.5281/zenodo.25575538.

**[FMR06]** G. Fibich, F. Merle, P. Raphaël, *Proof of a Spectral Property related to the singularity formation for the $L^2$ critical nonlinear Schrödinger equation*, Physica D **220** (2006), 1-13, doi:10.1016/j.physd.2006.06.010.

**[MR05]** F. Merle, P. Raphaël, *The blow-up dynamic and upper bound on the blow-up rate for critical nonlinear Schrödinger equation*, Ann. of Math. **161** (2005), 157-222, doi:10.4007/annals.2005.161.157.

**[MR06]** F. Merle, P. Raphaël, *On a sharp lower bound on the blow-up rate for the $L^2$ critical nonlinear Schrödinger equation*, J. Amer. Math. Soc. **19** (2006), 37-90, doi:10.1090/S0894-0347-05-00499-6.

**[Wei83]** M. I. Weinstein, *Nonlinear Schrödinger equations and sharp interpolation estimates*, Comm. Math. Phys. **87** (1983), 567-576, doi:10.1007/BF01208265.

**[YRZ18]** K. Yang, S. Roudenko, Y. Zhao, *Blow-up dynamics and spectral property in the $L^2$-critical nonlinear Schrödinger equation in high dimensions*, Nonlinearity **31** (2018), 4354-4392, doi:10.1088/1361-6544/aacc41, arXiv:1712.07647.
