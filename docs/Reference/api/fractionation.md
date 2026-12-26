# zephyrus.fractionation

::: zephyrus.fractionation
    options:
      members:
        - solve_closure
        - solve_fixed_active
        - first_threshold
        - closure_per_species
        - unfractionated_split
        - TRACE_FRACTION
        - TRACE_SHARE
      show_source: true

## Closure algorithm

The equations and symbols below follow the [fractionation model](../../Explanations/fractionation.md#the-problem-and-the-closure).

`solve_closure` runs the following steps.

1. Validate the inputs. The flux $\phi$ must be non-negative, the mole fractions non-negative and summing to 1 within $10^{-6}$, the masses, temperature, and gravity positive, and every off-diagonal $b_{ij}$ finite, positive, and symmetric entry by entry. Any failure raises `ValueError`. The diagonal of $b$ is ignored (the coefficient library fills it with infinity).
2. If $\phi = 0$, return zero fluxes, an empty escaping set, and $\bar{H}^{-1} = \min_j \beta_j$, the limit of the solution as $\phi \to 0^+$, where only the lightest species escapes.
3. Set aside every species with $y_k < 10^{-10}$ (`TRACE_FRACTION`) as a test particle. Start with every other species escaping. Use $\varepsilon_w = 10^{-12}\, \phi / \min_i m_i$ for drifts and $\varepsilon_k = 10^{-12}\, \beta_k$ for the residual of species $k$.
4. Solve Eq. (4), or Eq. (6) when $\mathcal{A}$ has one member, for $w$ and $\bar{H}^{-1}$.
5. If any escaping species has $w_j < -\varepsilon_w$, move all such species to $\mathcal{R}$ at once and return to step 4. If this empties $\mathcal{A}$, raise `RuntimeError`.
6. Evaluate Eq. (7) for each retained species apart from the test particles. If any has $R_k > \varepsilon_k$, move the one with the largest residual, and only that one, back to $\mathcal{A}$ and return to step 4. If this would repeat a partition, keep the species in the retained set and proceed to step 7. The solver treats the residual as round-off in this case.
7. Set each escaping drift to $\max(w_j, 0)$, which zeroes negative values smaller in magnitude than $\varepsilon_w$, and return $\Phi_j = y_j w_j$ for escaping species and $\Phi_k = 0$ for retained ones. Each test particle takes the trace limit of its own Eq. (1), $w_k = \max(R_k, 0) / \sum_{i \ne k} y_i / b_{ik}$, and the fluxes are rescaled so that Eq. (2) holds.

### Trace species and convergence

A light trace species can supply a weak wind on its own. If the test particles together carry more than $10^{-9}$ of the mass flux (`TRACE_SHARE`), the solver repeats steps 3 to 7. It includes each trace that carries more than $10^{-12}$ of the mass flux among the major species. The other traces remain test particles. If that second solve does not converge, the test-particle split is kept. `solve_closure` does not report this case, but `closure_per_species` raises the flag `closure_trace_resolve_failed`.

Steps 4 to 6 run at most $4N + 8$ times, after which the solver raises `RuntimeError`. The solver uses three rules to avoid repeated partitions.

- Step 6 counts a partition as solved from the moment step 4 has solved it, also when step 5 then shrank it. Otherwise, re-admitting a species that step 5 dropped for a negative drift would rebuild that partition at every pass.
- Dropping comes before re-admitting, so the residuals of step 6 are only evaluated on a partition whose drifts are all non-negative.
- Step 6 re-admits a single species per pass, the worst violator. For a species that sits at its threshold, escaping with zero flux and retained with zero residual describe the same state. This rule stops the iteration from alternating between these two labellings.

Test particles are set aside because of round-off. In a fully entrained flow every escaping species drifts at nearly one velocity. The residual of a species at a mole fraction of $10^{-17}$ is then cancellation noise many orders of magnitude above $\varepsilon_k$. Solved with the majors, such a species can move between the sets until the iteration limit. The back-reaction of the test particles on the majors is of the order of their mole fraction.
