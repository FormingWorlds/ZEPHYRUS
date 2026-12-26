# zephyrus.composition

`ELEMENT_AMU` lists the 21 supported elements with their masses in atomic mass units (u). Neon and argon carry the masses of the primordial isotopes ²⁰Ne and ³⁶Ar, not the standard atomic weights. `BONDI_VDW_RADIUS_A` lists van der Waals radii in ångström.

::: zephyrus.composition
    options:
      members:
        - parse_formula
        - species_mass_amu
        - atomize
        - mean_particle_mass
        - ELEMENT_AMU
        - BONDI_VDW_RADIUS_A
      show_source: true
