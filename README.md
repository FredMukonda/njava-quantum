# njava-quantum

**Quantum VAR and DSGE models**, a package for [NJava](https://github.com/FredMukonda), the pure-Java econometrics platform. The models are
written in the mathematics of quantum theory: path integrals, Hamiltonians, wave functions and energy levels.

"Quantum" is the mathematics here, not the machine. The programs run on an ordinary computer. No quantum computer is used or imitated, and
there is no quantum speed-up.

## Install

```java
xenoInstall("quantum");
Quantum.guide();                         // the functions by task
example("quantum", "quantum_var");       // Zambia: growth, inflation, kwacha
example("quantum", "quantum_potential"); // Zambia: inflation in a potential
example("quantum", "quantum_dsge");      // US: a New Keynesian model with hbar estimated
example("quantum", "quantum_beliefs");   // US: do people's beliefs interfere?
example("quantum", "quantum_zambia_policy"); // Zambia: a rise in the lending rate when beliefs interfere
example("quantum", "quantum_zambia_world"); // how closely are the kwacha and inflation tied to the world?
```

## The quantum VAR

A path x of the economy has the weight exp(-A[x]). The action A adds up over time

    1/2 [ x' G x + (dx)' V (dx) + (ddx)' L (ddx) ]  +  currents

with a potential G, a velocity term V and an acceleration term L, as in Baaquie's work. The currents are antisymmetric terms x(t)' B x(t-k).
They give time a direction, so that one series can lead another. The parameters are found by making the propagator, the correlator of the path
integral, equal to the correlator of the data.

`qorder` compares actions, `qvar` estimates one, `arrowOfTime` tests the currents, `energies` shows how fast movements fade, `irf` gives the
answer to a source J, `forecast` sums over the future paths, and `entanglement` measures how closely a series is tied to the others.

**What is new and what is not.** With currents, an action of order p describes the same processes as an ordinary VAR(p), estimated by the
Yule-Walker equations; the forecasts and responses are those of that VAR. The action without currents is a real restriction. The energies,
the test of the arrow of time and the entanglement are other ways to read the same dynamics.

## The quantum potential (one series)

A series moves like a particle with the Hamiltonian H = -D d2/dx2 + D (W'^2 - W''), W = V/2. The long-run distribution is the square of the lowest
wave function, and exp(-H) gives the exact distribution from one date to the next, also when the potential is not a simple spring:

| shape | potential V | meaning |
|---|---|---|
| `oscillator` | k/2 (u - c)^2 | a spring (Orrell); the same as a linear autoregression |
| `supplydemand` | d exp(-a u) + s exp(b u) | demand against supply (Baaquie, *Statistical microeconomics*) |
| `doublewell` | quartic | can have two valleys, with tunnelling between two regimes |

## The quantum DSGE model

```java
QDsge m = QDsge.of("New Keynesian", "y pi r g", "e", "beta = 0.99, sigma = 1.5, kappa = 0.05, phi = 1.7, rho = 0.8, sg = 0.2, hbar = 0.01", """
    y by households:            y  = y(+1) - (r - pi(+1)) / sigma + g
    pi by firms weight 2:       pi = beta*pi(+1) + kappa*y
    r by central bank:          r  = phi*pi
    g = rho*g(-1) + sg*e
    """).show();
```

A line `y by households: ...` is a decision. The decision maker weighs the paths of the decision by exp(-action / hbar). The stationary path of
the action is the rational expectations solution. Around it the decision has a spread with variance hbar / weight; the weight is the mass, the
resistance to leaving the best path. When the decision is carried out it is measured: one value comes true and everybody starts from it in the next
period. With `hbar = 0` this is the ordinary DSGE model.

`estimate` gives the Bayesian posterior of all parameters, hbar included. `quantumOrClassical` asks whether the data need hbar > 0. `compare` puts the
propagators of the DSGE model and the quantum VAR side by side.

**What to know.** The model is solved to first order. At this order, the quantum spread acts like a one-period shock to each decision, with
variances tied together by the single parameter hbar. So a positive hbar is evidence for spread in decisions; it does not prove that the economy is a
quantum system. In the US example (1984 to 2004) the data give no clear evidence for or against hbar > 0.

## Quantum beliefs

```java
m = m.beliefs("pi: signal pi, gap gap, strength lam, clarity 0.75, interference q");
```

People think of two scenarios for next period's inflation, high and low, `2 gap` apart. Last period's inflation tells them how likely a hot economy is,
and a hot economy makes the high scenario likely, but not certain:

    w = (1 + tanh(strength * signal)) / 2
    P(high) = w c + (1 - w)(1 - c) + 2 q sqrt(w (1 - w) c (1 - c))
    expected inflation = forecast of the ordinary model + gap * (2 P(high) - 1)

The last term of P(high) is the interference of the two paths of thought, with q = cos(phase). With `q = 0` it is the ordinary law of total probability,
and with `gap = 0` the model has rational expectations, so that each version is a special case of the next. People do not foresee changes in their
own mood, only the present one. The clarity c is chosen, not estimated, because the data cannot tell it apart from the gap.

A parameter called `nu` gives the shocks fat tails (Student t with variance 1). `beliefsTest` compares four models with the same data and priors:
rational expectations with normal and with fat-tailed shocks, beliefs with ordinary probability, and beliefs with interference. The marginal likelihoods
come from the draws (modified harmonic mean); a Laplace approximation and the density of q at zero are second opinions. `policy` gives the effect of a
shock from different starting points, because with beliefs the effect depends on where the economy is.

**What the data say.** Change in the log marginal likelihood (above 3 is strong evidence, between -1 and 1 is none):

| data | fat tails | beliefs, ordinary probability | interference |
|---|---|---|---|
| US 1984 to 2007 | +2.43 | -1.05 | +0.24 |
| US 1990 to 2025 | +60.78 | -2.33 | -0.06 |
| US 1960 to 2007 | +74.13 | -1.45 | -0.29 |
| Zambia 1994 to 2020, yearly | +1.30 | -0.05 | -0.03 |

Fat tails matter in the long US samples. Interference gives no clear improvement in any of the four. In data simulated from a model that has strong interference, the
test does find it. There is a reason why it is hard to see: near the average, interference only moves the level of beliefs, which the mean absorbs.
Its effect on dynamics is of second order.

For Zambia at the estimated values, interference changes the effect of a 5 point rise in the lending rate on inflation by about 0.01 point. The US
samples after 2008 include years with a policy rate near zero, which the linear policy rule of the model does not describe. The Zambian model uses yearly
data, the lending rate in place of a policy rate, and leaves out the inflation of 1986 to 1993; it illustrates the method and is not a forecast.

The idea of a DSGE model with interfering scenarios is from S. A. Zenagui, *Integrating Quantum Probability into DSGE Models* (SSRN 6523562). The equations
here are different: scenarios have values, the chances add to 1, the ordinary model is nested, and all versions may have the same fat-tailed shocks.
The two-path interference formula is the usual one of quantum models of judgement (Busemeyer and Bruza, *Quantum Models of Cognition and Decision*).

## A small open economy as an open quantum system

```java
QOpen o = qopen(data, 1, "kwacha inflation").show();     // home; the other series of the data are the world, which home does not move
o.world(12).show();   o.partialTrace().show();   o.links().show();   o.rolling(40).show().plot();
```

Home and the world together are in the pure state whose squared wave function is the distribution of a VAR. The partial trace over the world (Hall,
*Quantum Theory for Mathematicians*, chapter 19) leaves the density matrix of home. It is mixed when home is tied to the world, and its von Neumann
entropy measures the tie. `show` gives entropy and purity at one date and per period of the whole path, `world` the ordinary share of the forecast
variance that comes from the world, `partialTrace` what is lost when only home's own past is known, `links` the pairs, and `rolling` the tie over time.
P-values and the columns "by chance" come from simulated histories in which home and the world are not linked.

**Does the quantum measure show anything that an ordinary VAR misses? No, and there is a proof.** Both sides can be observed at the same time, so everything
that can be observed of home depends only on the diagonal of its density matrix, and this diagonal is the ordinary marginal distribution. For a Gaussian VAR
the entropy is, moreover, a function of the ordinary canonical correlations r alone:

    S = sum of s(nu),   nu = 1 / (2 sqrt(1 - r^2)),   s(nu) = (nu + 1/2) log(nu + 1/2) - (nu - 1/2) log(nu - 1/2)

Mutual information, -1/2 sum of log(1 - r^2), uses the same numbers. For one home series the two always rank ties in the same order. The entropy makes weak
ties look larger, so read it only against its value by chance.

**Zambia** (share of the forecast variance from copper, the US 10-year yield and China after 12 quarters; one lag):

| series and years | from the world | by chance | p-value |
|---|---|---|---|
| kwacha 1996 to 2026 | 19.8% (range 6 to 38) | 5.2% | 0.007 |
| kwacha 1996 to mid 2008 | 8.6% (0 to 25) | 13.0% | 0.704 |
| kwacha 2010 to 2026 | 13.1% (0 to 30) | 9.6% | 0.239 |
| inflation 2010 to 2026 | 8.1% (0 to 28) | 10.2% | 0.561 |

Over the long sample about a fifth of the movement of the kwacha comes from the world, nearly all of it with copper. The tie rests on the world crisis of
2008 and 2009: it is not found before it or after it, and monthly data say the same. For inflation no tie is found, but consumer prices start in 2010
and the ranges are wide, so a share of up to about a quarter cannot be ruled out. "The world" here is these three series; oil, the dollar and the rand are left out.

## Checked against

`/open tests/run_tests.jsh`, 53 offline checks: the Fourier integral of the action against the correlators of the data, closed forms for an AR(1),
the oscillator against least squares, a simulated double well, the growth model of Brock and Mirman, the monetary shock of Gali's chapter 3, the
likelihood of an AR(1), and the recovery of known parameters, hbar included, from simulated data. For
beliefs: the ordinary model as a special case, amplitudes computed by hand, a closed form for the effect of a belief gap, the likelihood against the
Kalman filter, and the recovery of the interference from simulated data.

For the open economy: the partial trace done on a grid, with the eigenvalues of the density matrix, and closed forms for information, variance shares
and forecast errors.

## Sources

- B. E. Baaquie, *Quantum Field Theory for Economics and Finance* (Cambridge, 2018), chapters 4 (acceleration action) and 6 (path integral of asset
  prices): the action, the potential of supply and demand, potentials with two valleys, and calibration by symmetrised correlators. `qvar(z, 2, true)` is
  the Gaussian case of this action, in discrete time and with full matrices. Also arXiv:1211.7172, 1211.7168 and 1211.7166.
- D. Orrell, *Quantum Economics and Finance: An Applied Mathematics Introduction*, chapters 9 to 11 (oscillator, propensity, quantum mass), and
  D. Orrell and M. Houshmand, arXiv:2103.10938. Orrell's mass is m = hbar / (2 omega sigma^2); the `weight` of a decision here is 2 omega m.
- P. Gosselin, A. Lotz and M. Wambst, *A Path Integral Approach to Business Cycle Models with Large Number of Agents*, arXiv:1810.07178.

- B. C. Hall, *Quantum Theory for Mathematicians* (Springer, 2013), chapter 19: density matrices, the tensor product and the partial trace.

Neither of the first two books contains a VAR or a DSGE model. The quantum VAR with currents, its test of the arrow of time, and the quantum DSGE model are
constructions of this package that build on these ideas. Orrell in fact argues (chapter 15) that the quantum approach rules out DSGE models, because
they rest on equilibrium. The model here keeps the equilibrium path and puts quantum spread around it, which is a compromise he may not accept.

Data: see `data/README.txt`.
