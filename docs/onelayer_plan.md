# 1-layer model: status, data and plan (2026-11-24)

## 1. Status

| Part | State | Where |
|---|---|---|
| Template (Mustache) for Kim's 1-layer model, both viscosity variants | done, tested | `models/new_model/`, `scripts/tests/test_onelayer_template.jl` |
| Inputs of the 1-layer model (middle-layer RVs of `inputs_v2()`) | done | `inputs_onelayer()` in `src/inputs.jl` |
| Well series extractor (T, pressure on the exact well-line nodes) | done, tested on synthetic OGS output | `well_series_fast`, `line_node_ids` in `src/extractor.jl` |
| Crossing year + energy balance (thermal, pump, net) | done, tested (13/13) | `src/performance.jl`, `src/model_onelayer.jl`, `scripts/tests/test_onelayer_postprocessing.jl` |
| Run scripts | written, dry-run up to the OGS call | `scripts/run_nominal_onelayer.jl`, `scripts/run_samples_onelayer.{jl,sh}` |
| A real OGS run of the 1-layer model | **not done**: local `ogs` broken (see 4) | |
| New multi-layer model | not delivered yet: both files in `models/new_model/` are the 1-layer model (const / temp viscosity) | |

Findings while doing it:

- Kim's `.prj` is Latin-1 (one "ü" in a comment); Mustache (UQ.jl `ExternalModel`) crashes on it. The template is pure ASCII now.
- Wells moved: injection x = 1500, production x = 2500 m (3-layer: 1250 / 2250). The old extractor position (x = 2250) must not be reused.
- Half domain with symmetry plane y = 0 (checked on the boundary mesh): energies are doubled for the full doublet (`Doublet.symmetry = 2`).
- Units: OGS HT pressure equation is volumetric (`Kpp = ∇Nᵀ (k/μ) ∇N`), so the Line source is m³/(s·m): Q = 3.717e-4 × 28.9 = 10.7 L/s (half), 21.5 L/s (full).

## 2. Net energy gain

    E_th   = ∫ ρ_w c_w Q (T_prod − T_inj) dt         ρ_w = 1139 kg/m³, c_w = 3461 J/(kg K), T_inj = 30 °C (.prj)
    E_pump = ∫ Q (p_inj − p_prod) / η_pump dt         p = mean pressure on the injection / production line nodes
    E_net  = E_th − E_pump                             [GWh], trapezoid over the 137 output times, full doublet

- η_pump = 0.7 (assumption, one constant in `src/model_onelayer.jl`).
- Δp across the reservoir only: no well friction, no surface losses (OGS models neither). Hydrostatic cancels (same depths).
- Order of magnitude (analytical doublet estimate, k = 2.39e-13 m², 21.5 L/s, μ 0.6–1.1 mPa·s): Δp ≈ 50–80 bar,
  P_pump ≈ 150–250 kW vs P_th ≈ 3–4 MW, i.e. E_pump ≈ 5–8 % of E_th. Not negligible, and ∝ 1/κ: the net energy gain
  will carry the permeability sensitivity that the crossing year does not have. To be confirmed by the first OGS run.
- Caveat: the pressure at a line source is mesh dependent (effective well radius ~ the 0.12 m refinement). Fine for
  sensitivities and comparisons, absolute pump energy only approximate.
- The run scripts store the raw well series, so η, time horizon or a different definition can be changed later
  without rerunning OGS.

## 3. Felix's data (docs/felix_parameter)

Our layer (z ≈ −1310 … −1340 m, T ≈ 70 °C, 1000 m doublet, ~25 L/s) is a **Wealden sandstone** (Lower Cretaceous) north
of Hannover, exactly the setting of the Burgwedel report.

| Source | What is useful |
|---|---|
| Burgwedel final report (TU Clausthal, 2021) | Wealden sands at 1200–1400 m, ~70 °C, 25 L/s+; brine 1.13 g/cm³, 197 g/L; **k–φ relation** (Fig. 16): k [mD] = 1e-6 φ[%]^6.5652 (lab), 1e-7 φ[%]^7.1828 (overburden-corrected); **Table 4**: net thickness and kh of sands 2 and 3 in 10 wells |
| GeneSys report (BGR), Table 7.1 | Wealden cores GB GT1: grain density 2.69 ± 0.05 g/cm³; porosity 14 ± 4 % (thick lower sands, sidewall cores: 17 ± 2 %); permeability 0.1–350 ×1e-15 m² (sidewall mean 1.05e-13); λ (lab, core) 2.7 ± 0.5 W/(m K); c_p sandstone ≈ 740 J/(kg K) at 20 °C (claystone 775, 5 % higher) |
| Orilski et al. (2010) | Wealden λ corrected to in-situ (saturated, 70 °C): mean 1.97, median 2.01, sd 0.30 W/(m K), n = 5015 |

Derived from Burgwedel Table 4 (k = kh / net thickness, 20 values; `scripts/auxiliary/felix_burgwedel_kphi.py`):
overburden-corrected k = 18 … 525 mD, median 171 mD (1.7e-13 m²), geometric mean 126 mD, **ln-sd 1.0**.

Checks against the current inputs (`inputs_onelayer()`, v2 middle layer):

- κ nominal 2.39e-13 m² (242 mD) lies on the corrected k–φ curve at φ = 20.3 % (nominal φ = 20 %): consistent.
- But κ ±20 % is far too narrow (data: factor ~2.7 per σ), and κ, φ sampled independently contradict k ∝ φ^7.2
  (±20 % in φ ⇒ ×0.2 … ×3.7 in k).
- ρ_s: data σ = 50 kg/m³ and ≥ 2600, current σ = 100 on [2400, 2800] is too wide.
- c_p, the most important input (SRC² ≈ 0.78), has only lab values at 20 °C; the in-situ value at 70 °C is higher by
  an uncertain amount: epistemic uncertainty on the mean.
- λ: OGS takes the *solid* λ and mixes it with the brine by porosity; from the in-situ bulk 1.97 ± 0.30 at φ ≈ 0.17,
  λ_s ≈ 2.2–2.3 ± 0.35. The mixing rule (OGS arithmetic vs geometric in the data correction), in-situ correction and
  anisotropy (7–11 %) make the mean uncertain.

## 4. Proposed input model (to decide)

| Input | Current | Proposal | Type |
|---|---|---|---|
| λ_s `thermal_conductivity_sandstone2` | TN(2.38, 0.25), ±25 % | N(μ ∈ [2.0, 2.5], σ = 0.35) on [1.2, 3.5] | p-box |
| c_p `specific_heat_capacity_sandstone2` | TN(820, 80) | N(μ ∈ [740, 830], σ = 40) on [600, 1000] | p-box |
| ρ_s `density_sandstone2` | TN(2690, 100) on [2400, 2800] | TN(2690, 50) on [2550, 2830] | precise |
| φ `sandstone_porosity_parameter_3` | TN(0.20, 0.02), ±20 % | N(μ ∈ [0.17, 0.20], σ = 0.02) on [0.10, 0.26] | p-box |
| κ `kappa_Sandstone_3` | TN(2.39e-13, 2.39e-14), ±20 % | **derived**: ln κ = (1 − w) ln k_corr(φ) + w ln k_lab(φ) + ε | dependent on φ |
| new `kappa_residual` ε | – | N(0, 0.5) | precise |
| new `kappa_trend` w | – | w ∈ [0, 1] (0 = overburden-corrected, 1 = lab curve) | interval |

- κ from φ through the measured Wealden trend replaces an assumed φ–κ correlation coefficient (and the paper search
  for it): the dependence is the data's, the scatter ε covers what the trend misses.
- Checked numerically (midpoints of the p-boxes): implied κ median 165 mD, ln-sd 0.89, 91 % inside the Burgwedel range
  18–525 mD (data: median 171, ln-sd 1.0), corr(φ, ln κ) = 0.83. All constructors work in UQ.jl.
- Candidates for further RVs, now fixed in the .prj: clay λ / c_p / ρ (cap and base rock, heat recharge over 75 y),
  brine viscosity factor (salinity 197 g/L). T_inj and the rate are operational choices, not uncertainties.
- Open issue: with a fixed rate and the wide κ, low-κ samples need several hundred bar (5 % quantile ≈ 35 mD ⇒
  ~7 × the nominal Δp), above any realistic pump / frac pressure, and E_net can become negative. Options: keep (it is
  the performance), cap the pressure (needs a rate that depends on κ in the model), or restrict κ. To discuss with Kim.

## 5. Plan

1. **Unblock OGS locally** (needed only for local tests; the cluster uses `module load OpenGeoSys`):
   your build in `~/Software/ogs/build` links `libpython3.12`, removed by the Solus update to Python 3.14.
   Options: (a) the prebuilt OGS wheel I installed in `~/Software/ogs-py313` (Python 3.13 via uv, nothing system-wide;
   I was not allowed to execute it), (b) rebuild with a Python ≤ 3.13 interpreter (`-DPython_EXECUTABLE=...` from uv),
   (c) test on the cluster only.
2. **Smoke test**: `julia --project=. scripts/run_nominal_onelayer.jl` (one nominal run, both variants if wanted):
   check T_prod curve, Δp magnitude, E_pump / E_th, crossing year. Decide tempVisc vs constVisc (tempVisc is the
   physically consistent one, and Δp grows with the cold front only there).
3. **Decide the input model** (section 4, together with Felix / Kim): then implement `inputs_onelayer_wealden()` with
   the κ(φ) model and add a test.
4. **Simulation campaign** on the cluster (`sbatch scripts/run_samples_onelayer.sh`): for imprecise inputs, sample
   the *envelope* of the p-boxes (outer bounds), so one design covers every distribution inside them.
5. **Surrogates** for crossing year and net energy gain (and E_th, E_pump): make the output column a setting in
   `scripts/surrogates/` (now `:crossing_year` is hard-coded), then LBFM / spline / GP on the new dataset.
6. **Sensitivity on the surrogates**: precise case SRC² + Sobol (first order and total); imprecise case double loop over
   the interval parameters (outer) with Sobol / statistics on the surrogate (inner) ⇒ intervals of the indices.
   OGS is far too expensive for any imprecise propagation, so the surrogate is mandatory here.
7. **Phase 2**: repeat with the new 3-layer model when Kim delivers it (same template procedure and tests).
