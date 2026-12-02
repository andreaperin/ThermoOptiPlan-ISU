# Models

| Folder | Content |
|---|---|
| `multilayer_irz/` | 3-layer OGS model, template: the 15 random inputs are `{{{ :name }}}` placeholders in `MULTI_BW_line_IRZ.prj` |
| `multilayer_irz_nominal/` | same model with the nominal values (μ below) filled in |
| `new_model/` | 1-layer OGS model (Kim, 2026-11), template: 5 random inputs as `{{{ :name }}}` placeholders in `BW_One_Andrea_tempVisc.prj` (T-dependent brine viscosity) and `BW_One_Andrea_constVisc.prj` (5.99e-4 Pa·s) |

## 1-layer model (`new_model/`)

- The sandstone is the middle layer of the 3-layer model (`Sand_3`, medium 1, z = −1309.1 … −1338.0 m, 28.9 m) between two clay layers. The placeholders use the middle-layer names: `thermal_conductivity_sandstone2`, `specific_heat_capacity_sandstone2`, `density_sandstone2`, `sandstone_porosity_parameter_3`, `kappa_Sandstone_3` (`inputs_onelayer()` in `src/inputs.jl`).
- Half domain 4000 × 2000 m, symmetry plane y = 0 (no-flow; Dirichlet T and p only on x = 0, x = 4000, y = 2000). Injection well at x = 1500 m, production well at x = 2500 m (1000 m spacing; the 3-layer model has 1250 / 2250 m).
- Rate: Line source 3.717e-4 m³/(s·m) (the OGS HT pressure equation is volumetric) × 28.9 m = 10.7 L/s in the half domain, 21.5 L/s for the full doublet.
- Template vs Kim's file: only the 5 values (2.38, 820, 2690, 0.2, 2.39e-13) and one comment ("einfügen" → "einfuegen": Mustache cannot read Latin-1). Checked by `scripts/tests/test_onelayer_template.jl`.
- Model code: `src/model_onelayer.jl` (well series at the exact line nodes, crossing year, thermal / pump / net energy); post-processing checked by `scripts/tests/test_onelayer_postprocessing.jl`.

## Layers

| Layer | OGS medium | Mesh group | z [m] | Pumping share |
|---|---|---|---|---|
| top | 1 | `Sand_2` | −1240.2 … −1265.4 | 0.245 |
| middle | 2 | `Sand_3` | −1309.1 … −1338.0 | 0.430 |
| bottom | 3 | `Sand_4` | −1364.6 … −1374.8 | 0.325 |

Solid properties are numbered `sandstone1/2/3`, OGS parameters `_2/_3/_4`; both mean top/middle/bottom.

## Random inputs

All are truncated normal: TN(μ, σ) on [lower, upper]. The name is both the placeholder in the `.prj` and the column name in the datasets. Defined in `src/inputs.jl` as `inputs_v2()` (used by `src/model_3layers.jl` and the v2 datasets).

| Name | Property | Layer | μ | σ | Bounds |
|---|---|---|---|---|---|
| `thermal_conductivity_sandstone1` | solid thermal conductivity [W/(m·K)] | top | 2.38 | 0.25 | [1.785, 2.975] |
| `thermal_conductivity_sandstone2` | | middle | 2.38 | 0.25 | [1.785, 2.975] |
| `thermal_conductivity_sandstone3` | | bottom | 2.38 | 0.25 | [1.785, 2.975] |
| `specific_heat_capacity_sandstone1` | solid specific heat capacity [J/(kg·K)] | top | 820 | 80 | [615, 1025] |
| `specific_heat_capacity_sandstone2` | | middle | 820 | 80 | [615, 1025] |
| `specific_heat_capacity_sandstone3` | | bottom | 820 | 80 | [615, 1025] |
| `density_sandstone1` | solid density [kg/m³] | top | 2690 | 100 | [2400, 2800] |
| `density_sandstone2` | | middle | 2690 | 100 | [2400, 2800] |
| `density_sandstone3` | | bottom | 2690 | 100 | [2400, 2800] |
| `sandstone_porosity_parameter_2` | porosity [–] | top | 0.19 | 0.019 | [0.152, 0.228] |
| `sandstone_porosity_parameter_3` | | middle | 0.20 | 0.020 | [0.160, 0.240] |
| `sandstone_porosity_parameter_4` | | bottom | 0.22 | 0.022 | [0.176, 0.264] |
| `kappa_Sandstone_2` | permeability [m²] | top | 1.56e-13 | 1.56e-14 | [1.248e-13, 1.872e-13] |
| `kappa_Sandstone_3` | | middle | 2.39e-13 | 2.39e-14 | [1.912e-13, 2.868e-13] |
| `kappa_Sandstone_4` | | bottom | 4.97e-13 | 4.97e-14 | [3.976e-13, 5.964e-13] |

Porosity and permeability: σ = 10% of μ, bounds ±20%. Thermal conductivity and heat capacity: bounds ±25%.

## Previous distributions (v1)

The runs sampled before 2026-10 (the PCE runs 128/256/512 and the NAS 1024 run, i.e. the datasets `v1_pce` and `v1_969`) used these distributions, defined in `src/inputs.jl` as `inputs_v1()`:

| Inputs | v1 distribution |
|---|---|
| thermal conductivity, all layers | TN(2.38, 0.25) on [1.5675, 2.6125] |
| porosity top / middle / bottom | TN(0.19 / 0.20 / 0.22, 0.05) on [0.18, 0.23] |
| permeability top / middle / bottom | TN(1.56 / 2.39 / 4.97 e-13, 2.868e-13) on [1.912e-13, 2.868e-13] |
| heat capacity, density | as above |

Porosity and permeability use one window for all layers with σ much larger than the window, so they are almost uniform; the top and bottom permeability nominal values lie outside that window, so all three layers were sampled on the middle-layer range.
