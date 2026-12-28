# zephyrus.energy

`outflow_limit` gives the largest rate that star and interior can pay for, with its parts. The other functions are the steps of that calculation. The [power limit section](../../Explanations/regimes/boiloff.md#the-power-limit) explains the equations, and the [validation page](../../Validation/energy.md) checks them. For a full escape calculation use [`dispatch`](dispatcher.md).

::: zephyrus.energy
    options:
      members:
        - outflow_limit
        - starlight_radius
        - gas_heat
        - lift
        - orbit_mean
        - budget_switches
        - switch_angles
        - orbit_budget
        - check_rate
      show_source: true
