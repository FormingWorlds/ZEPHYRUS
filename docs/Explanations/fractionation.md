# Fractionation

A hydrodynamic wind does not carry every species equally. Light species stream out, while heavier ones are dragged along through collisions, lag the flow, and below a species-specific threshold flux they stop escaping altogether while continuing to exert drag on everything that still escapes. Over time this fractionates the atmosphere, enriching it in heavy species, which is one of the main observable signatures escape leaves behind. When the [dispatcher](regimes.md) confirms a hydrodynamic wind, ZEPHYRUS partitions the bulk rate over species with a simultaneous N-species closure (Attia & Lichtenberg 2026[^cite-attia2026]). This page describes what the closure solves, where its coefficients come from, which regimes it applies to, and the algorithm the code runs to solve it.

## The problem and the closure

The classic treatment is the two-species problem of Hunten et al. (1987)[^cite-hunten1987]: a light major species escaping through one heavy species, with a crossover mass separating dragged-along from left-behind. Real atmospheres carry many species at once, and each pair interacts through its own binary diffusion coefficient, so the two-species answer cannot just be applied pairwise. The closure generalises the constant-composition treatment of the multispecies wind equations of Zahnle et al. (1990)[^cite-zahnle1990] to N species escaping simultaneously.

The solved system couples the species drift velocities. For each escaping species $j$, the drag exerted by every other species balances its weight surplus,

$$\sum_{i\,\mathrm{escaping}} \frac{y_i\,(w_i - w_j)}{b_{ij}} \;-\; w_j \sum_{k\,\mathrm{retained}} \frac{y_k}{b_{jk}} \;=\; \frac{m_j\, g_\mathrm{base}}{k_\mathrm{B} T_\mathrm{w}} - \frac{1}{\bar{H}} \tag{1}$$

with these quantities, in the cgs units of the solver:

- $y_i$, the mole fraction of species $i$, here of the atomised elements at the wind base ([the hydrodynamic wind](regimes/wind.md#the-wind-temperature)).
- $w_i$ (cm$^{-2}$ s$^{-1}$), the drift variable of species $i$: the number flux it would carry at unit mole fraction. Its number flux is $\Phi_i = y_i w_i$, so $w_i$ is the total number density times the species' bulk velocity at the base.
- $b_{ij}$ (cm$^{-1}$ s$^{-1}$), the binary diffusion parameter of the pair.
- $m_j$ (g), the particle mass, and $g_\mathrm{base}$ (cm s$^{-2}$), the gravity at the wind base.
- $T_\mathrm{w}$ (K), the wind temperature, and $k_\mathrm{B}$ (erg K$^{-1}$), the Boltzmann constant.
- $\bar{H}$ (cm), the one density scale height that every escaping gas shares. It is an unknown of the solve rather than an input.

Retained species carry $w_k = 0$ and appear only through the second sum on the left. The system closes with the mass constraint that the per-species fluxes carry the bulk mass flux $\phi$ (g cm$^{-2}$ s$^{-1}$) of the dispatched rate,

$$\sum_{j\,\mathrm{escaping}} m_j \Phi_j \;=\; \sum_{j\,\mathrm{escaping}} m_j y_j w_j \;=\; \phi. \tag{2}$$

Which species escape is part of the solution, not an input. A heavy species whose settling under gravity beats the drag the outflow can exert on it drops out of the escaping set and moves to the retained set, where it still appears in the drag sums of Eq. (1). The solver finds the partition into escaping and retained species for which every escaping species has a positive flux and every retained species cannot be lifted. On the randomised ensembles of the test suite, enumerating every candidate partition finds no other. Each heavy species therefore has a threshold bulk flux at which it starts to escape, and below the lowest threshold only the lightest species leaves. The returned per-species rates are non-negative and sum to the bulk rate to rounding precision. The section [solving the closure](#solving-the-closure) below gives the algorithm step by step.

The closure reproduces, as exact special cases, the published treatments it generalises: the two-species crossover of Hunten et al. (1987) in the form of Cherubim et al. (2024)[^cite-cherubim2024], the three-species deuterium system of Gu & Chen (2023)[^cite-gu2023], the trace-minor relations of Odert et al. (2018)[^cite-odert2018] and Zahnle et al. (1990), the non-trace three-species relations of Zahnle & Kasting (2023)[^cite-zahnle2023], and the prescribed-flux partition of Chassefière (1996)[^cite-chassefiere1996], along with the worked Earth, Mars, and Venus numbers of Hunten et al. (1987). The test suite asserts every one of these reductions, and the general formulation is the subject of Attia & Lichtenberg (2026)[^cite-attia2026].

## Coefficients and their provenance

Everything species-dependent enters through the binary diffusion parameters $b_{ij}$, and no compilation measures every pair, so each pair carries a provenance class that travels with the result. The library takes each pair from the first of these sources that has it:

1. Table 2 of Zahnle & Kasting (2023)[^cite-zahnle2023]. Its measured rows trace to the reference measurements of Marrero & Mason (1972)[^cite-marrero1972]. Its other rows are the authors' own estimates and carry a wider uncertainty class.
2. Table 1 of Sasaki & Nakazawa (1988)[^cite-sasaki1988], for a noble gas paired with helium or with H2. The atomised wind contains no H2, so the closure only uses the helium pairs.
3. The reduced-mass and kinetic-diameter scaling rule of Zahnle & Kasting (2023), applied to the measured rows of their Table 2. It is validated in and out of sample against the printed entries, and its pairs also land in a wider uncertainty class.

Table I of Zahnle & Kasting (1986)[^cite-zahnle1986] is a cross-check and not a source: the [tests of the library](../Validation/diffusion.md) compare the rows with it.

The coefficients of rock-forming species (Na, Mg, Si, Fe) are scaled from an estimated diameter (class `scaled*`), and results involving them carry a dedicated flag: no measured coefficient exists for any of their pairs, and sodium and magnesium ionise at the temperatures where rock vapour exists while these are neutral-gas coefficients. Elements that have a mass but no kinetic diameter (Al, P, Cl, K, Ca, Ti, V) are out of reach of the scaling rule, so each takes the coefficients of the nearest-mass species that has one, keeps its own mass in the closure, and raises the `substituted_bij` flag.

## Where it applies

The closure evaluates at the XUV wind base on the atomised composition (molecules are photodissociated well below the launching level, so the escaping gas is atomic). It applies only where a hydrodynamic branch produced the rate. The other branches split their rates differently:

| Branch that produced the rate | Per-species split |
|---|---|
| `hydrodynamic:EL`, `hydrodynamic:RR`, `hydrodynamic:PL` | The N-species closure at the wind base (this page), or reservoir mass fractions with fractionation disabled |
| `boiloff` | Reservoir mass fractions (no fractionation: the flow is fast and bulk) |
| `hydrostatic` | Natively per-species: each species carries its own Jeans flux and supply cap (see [hydrostatic escape](regimes/hydrostatic.md)) |

Reservoir mass fractions come from the `reservoirs` input of `dispatch`. Without that input, or when every reservoir is empty, the split takes the mass fractions of the atomised composition at the wind base and raises the flag `split_from_base_composition`.

The split follows the branch and not the label, which matters under `roche_overflow`, where two readings meet. When the Roche screen renamed a bound state, the label left the rate alone and the split is whatever the branch named in `diagnostics['roche']['rate_branch']` produced. When that field reads `roche_overflow` itself, the tidally driven transfer through L1 was dispatched: it is a bulk flow with no per-species physics, so the elements leave in their reservoir proportions and no closure runs.

## Solving the closure

`solve_closure` in `zephyrus.fractionation` solves Eqs. (1) and (2) for a given composition and bulk flux, `solve_fixed_active` solves them on one fixed partition into escaping and retained species, and `closure_per_species` wraps both for the dispatcher. The solver works in cgs units: $\phi$ in g cm$^{-2}$ s$^{-1}$, $m_i$ in g, $g_\mathrm{base}$ in cm s$^{-2}$, $b_{ij}$ in cm$^{-1}$ s$^{-1}$, and $k_\mathrm{B} T_\mathrm{w}$ in erg, so that $w_i$ and $\Phi_i$ come out in cm$^{-2}$ s$^{-1}$ and $\bar{H}^{-1}$ in cm$^{-1}$.

### Inputs and units

The dispatcher calls `closure_per_species` when a hydrodynamic branch produced the rate, the `fractionate` setting is on, and the rate is positive. It passes the bulk rate $\dot{M}$ (kg s$^{-1}$), the atomised element mole fractions at the wind base, the wind temperature $T_\mathrm{w}$, the planet mass $M_\mathrm{p}$, and the wind-base radius $R_\mathrm{base}$. The wrapper orders the $N$ species by atomic mass, lightest first, renormalises the mole fractions to $\sum_i y_i = 1$, takes the particle masses $m_i$ from the shared mass table, and evaluates every pair's diffusion parameter at the wind temperature as $b_{ij}(T_\mathrm{w}) = b_{ij}(1000\ \mathrm{K})\,(T_\mathrm{w} / 1000\ \mathrm{K})^{0.75}$, with the 1000 K value from the source order of [coefficients and their provenance](#coefficients-and-their-provenance) and the same exponent for every pair. It then converts the base gravity and the bulk rate to per-area quantities over the full sphere,

$$g_\mathrm{base} = \frac{G M_\mathrm{p}}{R_\mathrm{base}^2}, \qquad \phi = \frac{\dot{M}}{4\pi R_\mathrm{base}^2}. \tag{3}$$

`closure_per_species` converts $g_\mathrm{base}$ and $\phi$ to cgs on the way in and returns rates in kg s⁻¹, so the dispatcher sees SI only.

### The linear system on a fixed partition

Write $\mathcal{A}$ for the escaping (active) set, with $n = |\mathcal{A}|$ members $a_1 < a_2 < \dots < a_n$ in mass order, $\mathcal{R}$ for the retained set, and $\beta_j \equiv m_j g_\mathrm{base} / (k_\mathrm{B} T_\mathrm{w})$ for the inverse scale height species $j$ would have on its own. The unknowns are the $n$ drift variables of the escaping species and $\bar{H}^{-1}$. Retained species have $w_k = 0$ by definition. `solve_fixed_active` assembles Eq. (1) for every escaping species, with $\bar{H}^{-1}$ moved to the left side, and Eq. (2) into one linear system of size $n + 1$,

$$\begin{pmatrix} L_{11} & \cdots & L_{1n} & 1\\ \vdots & \ddots & \vdots & \vdots\\ L_{n1} & \cdots & L_{nn} & 1\\ m_{a_1} y_{a_1} & \cdots & m_{a_n} y_{a_n} & 0 \end{pmatrix} \begin{pmatrix} w_{a_1}\\ \vdots\\ w_{a_n}\\ \bar{H}^{-1} \end{pmatrix} \;=\; \begin{pmatrix} \beta_{a_1}\\ \vdots\\ \beta_{a_n}\\ \phi \end{pmatrix}, \tag{4}$$

with the drag block

$$L_{pq} = \frac{y_{a_q}}{b_{a_p a_q}} \quad (p \neq q), \qquad L_{pp} = -\sum_{q \neq p} \frac{y_{a_q}}{b_{a_p a_q}} \;-\; \sum_{k \in \mathcal{R}} \frac{y_k}{b_{a_p k}}. \tag{5}$$

Row $p$ of Eq. (4) is Eq. (1) for species $a_p$, and the last row is Eq. (2). The retained species enter only through the second sum in $L_{pp}$: they are a static background that drags on every escaping species.

The entries of Eq. (4) span more than 20 orders of magnitude (drag coefficients $y/b$ of $10^{-21}$ cm s or less, unit entries in the last column, and products $m y$ near $10^{-24}$ g in the last row), so the matrix is equilibrated on both sides before the solve. Let $\mathsf{M}$ be the matrix of Eq. (4) and $\mathbf{s}$ its right side. $\mathsf{D}_\mathrm{r}$ is the diagonal matrix of the inverse row maxima of $|\mathsf{M}|$, and $\mathsf{D}_\mathrm{c}$ that of the inverse column maxima of $|\mathsf{D}_\mathrm{r} \mathsf{M}|$. The code solves $(\mathsf{D}_\mathrm{r} \mathsf{M} \mathsf{D}_\mathrm{c})\,\mathbf{z} = \mathsf{D}_\mathrm{r}\,\mathbf{s}$ by LU factorisation with partial pivoting (`numpy.linalg.solve`) and returns the unknowns as $\mathsf{D}_\mathrm{c}\,\mathbf{z}$.

With a single escaping species $j$ the system has a closed-form solution, which the code uses in place of the matrix,

$$w_j = \frac{\phi}{m_j y_j}, \qquad \bar{H}^{-1} = \beta_j + w_j \sum_{k \in \mathcal{R}} \frac{y_k}{b_{jk}}. \tag{6}$$

### The retention inequality

A retained species $k$ has zero drift, and at the base its density falls with the gradient $d \ln n_k / dr = -\beta_k + \sum_{i \in \mathcal{A}} y_i w_i / b_{ik}$: the drag of the wind supports part of its weight, which is the drag-augmented scale height of Hunten et al. (1987). Staying behind is consistent only if this gradient is at least as steep as the $-\bar{H}^{-1}$ that the escaping gas shares, since otherwise the species' mole fraction would grow with height and the wind would sweep it up. The code evaluates the residual

$$R_k = \sum_{i \in \mathcal{A}} \frac{y_i w_i}{b_{ik}} \;-\; \left(\beta_k - \bar{H}^{-1}\right), \qquad k \in \mathcal{R}, \tag{7}$$

and retention requires $R_k \le 0$. A partition is the solution when both conditions hold at once: $w_j \ge 0$ for every escaping species and $R_k \le 0$ for every retained one. For two species with the lighter one escaping, $R_2 \le 0$ reduces to $m_2 \ge m_\mathrm{c}$, with $m_\mathrm{c} = m_1 + k_\mathrm{B} T_\mathrm{w}\,\Phi_1 / (b_{12}\, g_\mathrm{base}\, y_1)$ the crossover mass of Hunten et al. (1987).

### The iteration

`solve_closure` runs the following steps.

1. Validate the inputs. The flux $\phi$ must be non-negative, the mole fractions non-negative and summing to 1 within $10^{-6}$, the masses, temperature, and gravity positive, and every off-diagonal $b_{ij}$ finite, positive, and symmetric entry by entry. Any failure raises `ValueError`. The diagonal of $b$ is ignored (the coefficient library fills it with infinity).
2. If $\phi = 0$, return zero fluxes, an empty escaping set, and $\bar{H}^{-1} = \min_j \beta_j$, the limit of the solution as $\phi \to 0^+$, where only the lightest species escapes.
3. Set aside every species with $y_k < 10^{-10}$ (`TRACE_FRACTION`) as a test particle, start with every other species escaping, and fix two tolerances: $\varepsilon_w = 10^{-12}\, \phi / \min_i m_i$ for drifts and $\varepsilon_k = 10^{-12}\, \beta_k$ for the residual of species $k$.
4. Solve Eq. (4), or Eq. (6) when $\mathcal{A}$ has one member, for $w$ and $\bar{H}^{-1}$.
5. Drop: if any escaping species has $w_j < -\varepsilon_w$, move all such species to $\mathcal{R}$ at once and return to step 4. If this empties $\mathcal{A}$, raise `RuntimeError`.
6. Re-admit: evaluate Eq. (7) for every retained species. If any has $R_k > \varepsilon_k$, move the one with the largest residual, and only that one, back to $\mathcal{A}$ and return to step 4, unless that would recreate a partition already solved: then the residual is round-off that the solve itself undoes, and the species stays retained.
7. Accept: set every escaping drift to $\max(w_j, 0)$, which zeroes negative values smaller in magnitude than $\varepsilon_w$, and return $\Phi_j = y_j w_j$ for escaping species and $\Phi_k = 0$ for retained ones. Each test particle takes the trace limit of its own Eq. (1), $w_k = \max(R_k, 0) / \sum_{i \ne k} y_i / b_{ik}$, and the fluxes are rescaled so that Eq. (2) holds. The limit leaves the test particles out of Eq. (2). They can carry more than $10^{-9}$ of the flux (`TRACE_SHARE`), as a light trace can in a weak wind it could supply alone. Steps 3 to 7 then run a second time, and every trace that carries more than $10^{-12}$ of the flux is solved with the majors. A trace that carries less stays a test particle, since its residual is cancellation noise there too. If that second solve does not converge, the test-particle split is kept. `solve_closure` does not report this case, but `closure_per_species` raises the flag `closure_trace_resolve_failed`.

Steps 4 to 6 run at most $4N + 8$ times, after which the solver raises `RuntimeError`. Three rules keep the iteration from repeating itself:

- Step 6 counts a partition as solved from the moment step 4 has solved it, also when step 5 then shrank it. Otherwise, re-admitting a species that step 5 dropped for a negative drift would rebuild that partition at every pass.
- Dropping comes before re-admitting, so the residuals of step 6 are only evaluated on a partition whose drifts are all non-negative.
- Step 6 re-admits a single species per pass, the worst violator. For a species that sits at its threshold, escaping with zero flux and retained with zero residual describe the same state. This rule stops the iteration from alternating between these two labellings.

Test particles are set aside because of round-off. In a fully entrained flow every escaping species drifts at nearly one velocity. The residual of a species at a mole fraction of $10^{-17}$ is then cancellation noise many orders of magnitude above $\varepsilon_k$. Solved with the majors, such a species can move between the sets until the iteration limit. The back-reaction of the test particles on the majors is of the order of their mole fraction.

The code runs no uniqueness check of its own. The test suite enumerates every candidate partition of random systems of three to five species. It finds a single one that satisfies both conditions, the partition the solver returns.

```mermaid
flowchart TD
    IN(["Bulk flux, composition,<br/>masses, T, g, b"]) --> Z{"Is the bulk<br/>flux zero?"}
    Z -- yes --> ZERO(["Zero fluxes,<br/>nothing escapes"])
    Z -- no --> INIT["Set traces aside,<br/>start with every other<br/>species escaping"]
    INIT --> SOLVE["Solve Eq. (4),<br/>or Eq. (6) for one species"]
    SOLVE --> NEG{"Any escaping drift<br/>negative beyond<br/>tolerance?"}
    NEG -- yes --> DROP["Retain all of them"]
    DROP --> SOLVE
    NEG -- no --> RES{"Any retained species<br/>with a positive<br/>residual, Eq. (7)?"}
    RES -- yes --> ADD["Re-admit the one with<br/>the largest residual"]
    ADD --> SOLVE
    RES -- no --> OUT(["Clamp drifts at zero,<br/>add the test particles,<br/>return the fluxes"])
    class ZERO,OUT regime
    class Z,NEG,RES decision
    class INIT,SOLVE,DROP,ADD stage
```

### Degenerate cases

Zero flux is handled in step 2, which the dispatcher never reaches, since it calls the closure only on a positive rate. One escaping species is solved by Eq. (6), with no matrix. A species at its own threshold can be returned inside the escaping set with zero flux, and a species with zero mole fraction carries no flux and exerts no drag, so it can end in either set. In both cases the flux, not membership of the escaping set, is the verdict. An emptied escaping set or an exhausted iteration raises `RuntimeError`, and the test suite reaches neither.

### Outputs

`solve_closure` returns the number fluxes $\Phi_i$. With `return_diag=True` it returns three values: the fluxes, $\bar{H}^{-1}$, and the set of the indices of the escaping species. `closure_per_species` converts the fluxes to per-element mass rates over the full sphere,

$$\dot{M}_i = 4\pi R_\mathrm{base}^2\, m_i\, \Phi_i, \tag{8}$$

in kg s$^{-1}$. It returns three values: these rates, a diagnostics dictionary, and a dictionary of flags. The dispatcher stores the diagnostics as `diagnostics['closure']`, with these keys:

- `active_set` and `retained`: the two sets, by element.
- `inv_H_bar_cgs`: $\bar{H}^{-1}$ in cm$^{-1}$.
- `mass_conservation_rel`: the relative residual $|\sum_i \dot{M}_i - \dot{M}| / \dot{M}$. It is reported and not acted on: no flag or exception depends on it.
- `b_provenance`: the source and uncertainty class of every pair.

The flags join those of the dispatch result:

- `rock_former_bij`: Na, Mg, Si, or Fe is present.
- `substituted_bij`: a coefficient was borrowed from a substitute.
- `closure_trace_resolve_failed`: the solve with the traces did not converge and the test-particle split was kept.

A further helper, `first_threshold(X, m, T, g0, b)`, takes the mole fractions, masses, temperature, gravity, and diffusion parameters in the cgs units above. It returns the bulk mass flux, in g cm$^{-2}$ s$^{-1}$, at which the first heavy species starts to escape. It follows from Eqs. (6) and (7) with only the lightest species $\ell$ escaping and $R_k = 0$,

$$\phi^{*}_{1} = \min_{k \neq \ell}\; \frac{m_\ell y_\ell\, (\beta_k - \beta_\ell)}{y_\ell / b_{\ell k} + \sum_{k' \neq \ell} y_{k'} / b_{\ell k'}}, \tag{9}$$

and the dispatcher does not call it.

### A worked example

A wind of atomic hydrogen, helium, and oxygen at 8000 K, launched from a base at two Earth radii on a five Earth-mass planet:

```python
import math

import numpy as np

from zephyrus.constants import G, kb_cgs
from zephyrus.diffusion import bmatrix, masses_g
from zephyrus.fractionation import closure_per_species, first_threshold
from zephyrus.planets_parameters import Me, Re

composition = {'H': 0.85, 'He': 0.10, 'O': 0.05}
T, M_p, R_base = 8000.0, 5 * Me, 2 * Re

species = list(composition)
X = np.array([composition[s] for s in species])
m = masses_g(species)
g = G * M_p / R_base**2 * 1e2  # cm s^-2
area = 4 * math.pi * (R_base * 1e2) ** 2  # cm^2
phi_1 = first_threshold(X, m, T, g, bmatrix(species, T))
print(f'first threshold  {phi_1 * area * 1e-3:.3e} kg/s')
print(f'mbar g / kT      {np.sum(X * m) * g / (kb_cgs * T):.4e} cm^-1')

for mdot in (2.0e5, 1.0e6):
    rates, diag, flags = closure_per_species(mdot, composition, T, M_p, R_base)
    print(f'mdot = {mdot:.1e} kg/s')
    print('  escaping', diag['active_set'], ' retained', diag['retained'])
    print('  rates   ', {el: f'{r:.3e}' for el, r in rates.items()})
    print(f"  1/Hbar   {diag['inv_H_bar_cgs']:.4e} cm^-1")
    print(f"  residual {diag['mass_conservation_rel']:.1e}")
```

Output:

```text
first threshold  1.175e+05 kg/s
mbar g / kT      3.7879e-09 cm^-1
mdot = 2.0e+05 kg/s
  escaping ['H', 'He']  retained ['O']
  rates    {'H': '1.745e+05', 'He': '2.552e+04', 'O': '0.000e+00'}
  1/Hbar   3.0980e-09 cm^-1
  residual 1.5e-16
mdot = 1.0e+06 kg/s
  escaping ['H', 'He', 'O']  retained []
  rates    {'H': '5.729e+05', 'He': '2.085e+05', 'O': '2.186e+05'}
  1/Hbar   3.7879e-09 cm^-1
  residual 0.0e+00
```

Helium starts to escape at $1.175 \times 10^{5}$ kg s$^{-1}$. At $2 \times 10^{5}$ kg s$^{-1}$ oxygen is still retained and hydrogen carries 87% of the mass loss. At $10^{6}$ kg s$^{-1}$ all three escape. With every species escaping, weighting Eq. (1) by $y_j$ and summing cancels the drag terms pairwise, because $b$ is symmetric, and leaves $\bar{H}^{-1} = \bar{m} g_\mathrm{base} / (k_\mathrm{B} T_\mathrm{w})$ with $\bar{m} = \sum_j y_j m_j$. The solver's multiplier at $10^{6}$ kg s$^{-1}$ matches that independent value to the printed digits. With oxygen retained, part of the wind's momentum goes into holding it up, and $\bar{H}^{-1}$ falls below the mean-mass value.

### How the code departs from the published closures

The system solved is that of Zahnle et al. (1990) in the subsonic, constant-composition limit. It shares their isothermal and neutral-gas assumptions and, like them, neglects thermal diffusion. Three design choices depart from their treatment and from the two-species limit of Hunten et al. (1987). The simplifications the closure makes are listed on the [limitations page](limitations.md#the-fractionation-closure).


- **Prescribed total flux.** Hunten et al. (1987) prescribe the hydrogen flux and Zahnle et al. (1990) the flux of their species 1, and both compute what the heavy species do. Here the bulk mass flux is prescribed by the dispatcher, Eq. (2), and every species' flux, the lightest included, is an output, so each entrained heavy species is charged against the budget the light species would otherwise carry. The prescribed-total construction is that of Chassefière (1996), for two species.
- **No designated primary, solved simultaneously.** Zahnle et al. (1990) write the multispecies system for any number of species but solve it only in truncations: at most two major species, minor species as passive test particles with no back-reaction and no coupling to each other, and the limiting flux through two retained heavies only through an approximate harmonic mean (their Eq. (43)). The code solves for all $N$ drift variables at once, every pair coupled, with hydrogen given no special role.
- **Pair-specific coefficients, no crossover mass.** Hunten et al. (1987) use one diffusion parameter for every pair, which gives every heavy species the same crossover mass. Here each pair has its own $b_{ij}$, so no single crossover mass exists (as Zahnle et al. 1990 note), and the retention inequality of Eq. (7) replaces the crossover-mass test, reducing to it for two species.

[^cite-attia2026]: M. Attia, T. Lichtenberg, *[Atmospheric escape fractionates secondary but not primary atmospheres](https://doi.org/10.48550/arXiv.2608.30106)*, arXiv e-prints, arXiv:2608.30106, 2026. [SciX](https://scixplorer.org/abs/2026arXiv260830106A/abstract).

[^cite-hunten1987]: D. M. Hunten, R. O. Pepin, J. C. G. Walker, *[Mass fractionation in hydrodynamic escape](https://doi.org/10.1016/0019-1035(87)90022-4)*, Icarus, 69, 532-549, 1987. [SciX](https://scixplorer.org/abs/1987Icar...69..532H/abstract).

[^cite-zahnle1990]: K. Zahnle, J. F. Kasting, J. B. Pollack, *[Mass fractionation of noble gases in diffusion-limited hydrodynamic hydrogen escape](https://doi.org/10.1016/0019-1035(90)90050-J)*, Icarus, 84, 502-527, 1990. [SciX](https://scixplorer.org/abs/1990Icar...84..502Z/abstract).

[^cite-zahnle1986]: K. J. Zahnle, J. F. Kasting, *[Mass fractionation during transonic escape and implications for loss of water from Mars and Venus](https://doi.org/10.1016/0019-1035(86)90051-5)*, Icarus, 68, 462-480, 1986. [SciX](https://scixplorer.org/abs/1986Icar...68..462Z/abstract).

[^cite-zahnle2023]: K. J. Zahnle, J. F. Kasting, *[Elemental and isotopic fractionation as fossils of water escape from Venus](https://doi.org/10.1016/j.gca.2023.09.023)*, Geochimica et Cosmochimica Acta, 361, 228-244, 2023. [SciX](https://scixplorer.org/abs/2023GeCoA.361..228Z/abstract).

[^cite-marrero1972]: T. R. Marrero, E. A. Mason, *[Gaseous Diffusion Coefficients](https://doi.org/10.1063/1.3253094)*, Journal of Physical and Chemical Reference Data, 1, 3-118, 1972. [SciX](https://scixplorer.org/abs/1972JPCRD...1....3M/abstract).

[^cite-sasaki1988]: S. Sasaki, K. Nakazawa, *[Origin of isotopic fractionation of terrestrial Xe: hydrodynamic fractionation during escape of the primordial H₂-He atmosphere](https://doi.org/10.1016/0012-821x(88)90120-3)*, Earth and Planetary Science Letters, 89, 323-334, 1988. [SciX](https://scixplorer.org/abs/1988E%26PSL..89..323S/abstract).

[^cite-cherubim2024]: C. Cherubim, R. Wordsworth, R. Hu, E. Shkolnik, *[Strong Fractionation of Deuterium and Helium in Sub-Neptune Atmospheres along the Radius Valley](https://doi.org/10.3847/1538-4357/ad3e77)*, The Astrophysical Journal, 967, 139, 2024. [SciX](https://scixplorer.org/abs/2024ApJ...967..139C/abstract).

[^cite-gu2023]: P.-G. Gu, H. Chen, *[Deuterium Escape on Photoevaporating Sub-Neptunes](https://doi.org/10.3847/2041-8213/acee01)*, The Astrophysical Journal Letters, 953, L27, 2023. [SciX](https://scixplorer.org/abs/2023ApJ...953L..27G/abstract).

[^cite-odert2018]: P. Odert, H. Lammer, N. V. Erkaev, A. Nikolaou, H. I. M. Lichtenegger, C. P. Johnstone, K. G. Kislyakova, M. Leitzinger, N. Tosi, *[Escape and fractionation of volatiles and noble gases from Mars-sized planetary embryos and growing protoplanets](https://doi.org/10.1016/j.icarus.2017.10.031)*, Icarus, 307, 327-346, 2018. [SciX](https://scixplorer.org/abs/2018Icar..307..327O/abstract).

[^cite-chassefiere1996]: E. Chassefière, *[Hydrodynamic Escape of Oxygen from Primitive Atmospheres: Applications to the Cases of Venus and Mars](https://doi.org/10.1006/icar.1996.0229)*, Icarus, 124, 537-552, 1996. [SciX](https://scixplorer.org/abs/1996Icar..124..537C/abstract).
