# Validation: `src/zephyrus/dispatcher.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the assembled dispatcher of `zephyrus.dispatcher`.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_dispatcher.py::test_routing_hydrodynamic_and_el_candidate_matches_el_escape` | Cross-implementation check against `zephyrus.escape.EL_escape` (Erkaev et al. 2007[^cite-erkaev2007] form, `scaling=2`) | On a hydrodynamic state, the dispatcher's energy-limited (EL) candidate equals `EL_escape` to $10^{-9}$ relative, for the same efficiency, radii, XUV flux, and tidal factor. The dispatched rate is the smallest of the EL, recombination-limited (RR), and photon-limited (PL) [wind rates](../Explanations/regimes/wind.md). The regime label ends in the name of that rate, for example `hydrodynamic:EL`. |
| `tests/test_dispatcher.py::test_caldiroli_efficiency_geometry_conversion` | Caldiroli et al. (2022)[^cite-caldiroli2022], Appendix A.1 (analytical geometry conversion) | With `efficiency_mode='caldiroli'`, `dispatch` converts the fitted efficiency, defined on an $R_\mathrm{p}^3$ geometry, to the $R_\mathrm{p} R_\mathrm{XUV}^2$ geometry. The factor is $(R_\mathrm{p}/R_\mathrm{XUV})^2$, asserted to $10^{-9}$ relative. Here $R_\mathrm{p}$ is the planet radius and $R_\mathrm{XUV}$ the radius that absorbs the XUV light. On the test state $R_\mathrm{XUV} > R_\mathrm{p}$, so the unconverted value fails. |

## Notes

`test_totality_over_random_physical_inputs` draws 200 random physical inputs. Each must return one regime label, a finite non-negative bulk rate, and finite non-negative per-species rates that sum to the bulk rate. It is a physics invariant test (`@pytest.mark.physics_invariant`).

`test_diagnostics_are_boxed` replaces the diagnostics functions with stubs that return dummy values. The regime label, the rates, and the flags must not change, so the dispatch never reads the diagnostics container.

The test counts 22 routing paths. A path is one combination of the switch outcomes, the winning rate, and the Roche rename (see [how the rate is chosen](../Explanations/regimes.md#how-the-rate-is-chosen)). `test_every_routing_path_has_a_witness_state` runs one planetary state for each of 18 paths. In the other four, the bolometric residual rate (`residual_mode='luminosity_capped'`) wins while the gas is collisionless at the sonic point. A search of 270 hydrogen envelopes found no such state, because the Jeans escape rate stayed at least 45 times larger. The test lists these four as `UNWITNESSED`.

## Anchor type

A cross-implementation check against the released energy-limited function, `EL_escape`, and an analytical geometry conversion for the Caldiroli efficiency.

Date of last comparison against the sources: 2026-08-20.

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).
[^cite-caldiroli2022]: A. Caldiroli, F. Haardt, E. Gallo, R. Spinelli, I. Malsky, E. Rauscher, *[Irradiation-driven escape of primordial planetary atmospheres. II. Evaporation efficiency of sub-Neptunes through hot Jupiters](https://doi.org/10.1051/0004-6361/202142763)*, Astronomy & Astrophysics, 663, A122, 2022. [SciX](https://scixplorer.org/abs/2022A%26A...663A.122C/abstract).
