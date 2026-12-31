# Validation: `src/zephyrus/dispatcher.py`

This page tracks the `@pytest.mark.reference_pinned` tests that anchor the assembled dispatcher of `zephyrus.dispatcher`.

| Test id | Reference | Scope |
|---|---|---|
| `tests/test_dispatcher.py::test_routing_hydrodynamic_and_el_candidate_matches_el_escape` | Cross-implementation check against `zephyrus.escape.EL_escape` (Erkaev et al. 2007[^cite-erkaev2007] form, scaling = 2) | The dispatcher's energy-limited candidate equals the released public entry point evaluated with the same efficiency, radii, flux, and tidal factor to $10^{-9}$ relative, and the dispatched rate is the min(EL, RR, PL) winner named by the sub-label. |
| `tests/test_dispatcher.py::test_nitrogen_wind_onset_matches_chatterjee_pierrehumbert` | Chatterjee & Pierrehumbert (2026)[^cite-chatterjee2026], Sects. 3.2.1 and 3.2.2 | The XUV flux at which a nitrogen atmosphere of 1 bar gets a wind lies within a factor of 2 of their 0.84 W m⁻² on the Earth and 0.2 W m⁻² on Mars. Their wind is polytropic and this one isothermal, so no closer agreement is expected. The density of the recombination-limited wind would put Mars more than 50 times lower. |

## Notes

The guarantee that every physically posed input returns one result (200 random inputs, each returning one label, finite non-negative rates, and per-species sums equal to the bulk rate) and the boxedness of the diagnostics container are asserted as physics invariants in the same file. Eighteen of the twenty-two routing paths the admission rule opens have a witness state in the tests. The other four, a bolometric residual winning while the wind is rarefied, were not found in a search and are listed as unwitnessed.

## Anchor type

Cross-implementation cross-check against the package's released energy-limited function, `EL_escape`, and comparison with published threshold fluxes.

Date of last comparison against the sources: 2026-12-31.

[^cite-chatterjee2026]: R. D. Chatterjee, R. T. Pierrehumbert, *[Novel Physics of Escaping Secondary Atmospheres May Shape the Cosmic Shoreline](https://doi.org/10.3847/1538-4357/ae2ffa)*, The Astrophysical Journal, 998, 236, 2026. [SciX](https://scixplorer.org/abs/2026ApJ...998..236C/abstract).

[^cite-erkaev2007]: N. V. Erkaev, Yu. N. Kulikov, H. Lammer, F. Selsis, D. Langmayr, G. F. Jaritz, H. K. Biernat, *[Roche lobe effects on the atmospheric loss from “Hot Jupiters”](https://doi.org/10.1051/0004-6361:20066929)*, Astronomy & Astrophysics, 472, 329-334, 2007. [SciX](https://scixplorer.org/abs/2007A%26A...472..329E/abstract).
