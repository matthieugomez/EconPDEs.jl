# Overview

Each example solves a published model from beginning to end (grid, guess, PDE function,
solution, and plot) and explains the solution economically. The examples are grouped by
field, roughly from the simplest to the most involved. The table shows the features of the
package used by each example beyond the basic ones.

| Example | Features |
|:---|:---|
| [Neoclassical growth](examples/neoclassical_growth.md) | |
| [Consumption–saving: two income states](examples/consumption_saving/consumption_saving_two_income.md) | borrowing constraint + Poisson switching (two unknown functions) |
| [Consumption–saving: diffusion income](examples/consumption_saving/consumption_saving_diffusion_income.md) | 2D + borrowing constraint |
| [Consumption–saving: risky asset](examples/consumption_saving/consumption_saving_risky_asset.md) | 2D + borrowing constraint + portfolio choice |
| [Wang–Wang–Yang: liquidity management](examples/consumption_saving/wang_wang_yang.md) | borrowing constraint + custom boundary conditions (`bc`) |
| [Campbell–Cochrane: habit](examples/asset_pricing/campbell_cochrane.md) | |
| [Wachter: rare disasters](examples/asset_pricing/wachter.md) | |
| [Bansal–Yaron: long-run risk](examples/asset_pricing/bansal_yaron.md) | 2D |
| [Haddad: concentrated ownership](examples/asset_pricing/haddad.md) | 2D |
| [Tuckman–Vila: holding costs](examples/asset_pricing/tuckman_vila.md) | time-dependent (finite horizon) |
| [Gârleanu–Panageas: heterogeneous agents](examples/asset_pricing/garleanu_panageas.md) | four unknown functions |
| [Gârleanu–Panageas with long-run risk](examples/asset_pricing/garleanu_panageas_long_run_risk.md) | 3D + algebraic price functions (`r`, `κC`, `κM`, `κV`) |
| [He–Krishnamurthy: intermediaries](examples/asset_pricing/he_krishnamurthy.md) | |
| [Brunnermeier–Sannikov: endogenous risk](examples/asset_pricing/brunnermeier_sannikov.md) | three unknown functions + occasionally binding constraint |
| [Di Tella: uncertainty shocks](examples/asset_pricing/di_tella.md) | 2D + three unknown functions + algebraic equations (`is_algebraic`) |
| [Gomez: wealth inequality](examples/asset_pricing/gomez.md) | |
| [Leland: optimal default](examples/corporate_finance/leland.md) | variational inequality (`lower_bound`) |
| [Bolton–Chen–Wang: financing constraint](examples/corporate_finance/bolton_chen_wang.md) | free boundary (outer solve on `bc`) |
