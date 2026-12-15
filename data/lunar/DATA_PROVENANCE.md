# Data Provenance — Lunar Interior & Cislunar Inputs (Steps 087–093)

All lunar interior and cislunar inputs are compiled from published
literature and public mission archives; each catalogue row records the
source citation. Every downstream number is generated deterministically
by `scripts/steps/`.

## Lunar interior density model

| File | Content | Source |
| --- | --- | --- |
| `weber_2011_lunar_interior.csv` | 1-D layered seismic model: layer boundaries (depth/radius), Vp, Vs, density for regolith, crust (3 layers), upper/mid/lower mantle, partial-melt boundary layer (PMB), fluid outer core, solid inner core | Weber, R.C., Lin, P.-Y., Garnero, E.J., Williams, Q., Lognonne, P. 2011, "Seismic Detection of the Lunar Core", *Science* 331, 309–312 (DOI: 10.1126/science.1199375); layer values as tabulated in the paper's Fig. 1A/Table S1 and reproduced in the `MOON_WEBER_2011` model of SeisModels.jl v1.6.1 (github.com/anowacki/SeisModels.jl) |

Model notes: upper/lower mantle seismic boundary at 738 km depth
(r = 999.1 km in Weber's 1737.1 km seismic radius convention; 999.4 km
relative to the IAU volumetric mean radius `MOON_RADIUS_M = 1737.4 km`
used in `step_087`–`step_092`, Vp 7.6 -> 8.5 km/s, +11.8%); PMB top at
1257.1 km depth (r = 480 km); core–mantle boundary at 1407.1 km depth
(r = 330 km); inner-core boundary at 1497.1 km depth (r = 240 km).
Mantle density is 3.3–3.4 g/cm^3 throughout — the 738 km boundary is a
velocity discontinuity, not a bulk density jump.

## Deep moonquake catalogue

| File | Content | Source |
| --- | --- | --- |
| `nakamura_2005_dm_locations.csv` | 106 deep moonquake source regions (nests): side, latitude, longitude, depth, depth error, assumed-depth flag; 65 nests carry measured depths, 41 carry assumed depths | Nakamura, Y. 2005, "Farside deep moonquakes and deep interior of the Moon", *J. Geophys. Res.* 110, E01001 (DOI: 10.1029/2004JE002332), Tables 2–3. Retrieved from the NASA PDS Geosciences Node Apollo Seismic Event Catalog (`urn-nasa-pds-apollo_seismic_event_catalog/data/nakamura_2005_dm_locations.csv`, pds-geosciences.wustl.edu); identical table mirrored in github.com/mpanning/lunar_catalog |

## Blue Ghost Mission 1 (BGM1) — LuGRE, LMS, and NGLR-1 datasets (Step 093)

| File | Content | Source |
| --- | --- | --- |
| `lugre_bgm1_optable.csv` | Official 25-operation schedule for the Lunar GNSS Receiver Experiment (LuGRE) across Commissioning (`C`, 15.03–25.25 $R_\oplus$), Transit (`T`, 29.91–52.92 $R_\oplus$), Low Lunar Orbit (`L`, 56.44–62.18 $R_\oplus$), and Lunar Surface (`S`, 55.85–62.45 $R_\oplus$ in Mare Crisium), with official errata applied to `OP23_0` | Parker, J.J.K., Dovis, F., et al. 2025, "Lunar GNSS Receiver Experiment (LuGRE) Mission Data", Zenodo (`10.5281/zenodo.16411687`), `/Ancillary/OPTABLE.csv` |
| `lugre_bgm1_clock_telemetry_summary.csv` | Per-operation 1 Hz clock telemetry summary extracted from all 21 real-time-positioning clock files (`LuGRE/L0/TLM/TLM_CLK_*.csv`, 352,105 valid 1 Hz epochs; 318,775 on the lunar surface): valid epoch counts, duration span, median/MAD clock drift, and 1 s fractional frequency stability $\sigma_y(1\text{ s})$ | Extracted directly from `LuGRE.zip` (`10.5281/zenodo.16411687`) |

LuGRE telemetry note: surface operation `OP76_0` reports $\sigma_y(1\text{ s}) = 0.00$ in the extracted telemetry, an apparent data-fill or extraction artefact; it is treated as missing and excluded from the reported surface stability range $7.77\times10^{-11}$-$1.27\times10^{-10}$.

## Literature registry (used by steps 089/091/093)

Published interior-transition, Blue Ghost Mission 1, and external-constraint
values are registered inline in the step scripts with citations:

- Weber et al. 2011 (*Science* 331, 309): upper/lower mantle velocity
  boundary at 738 km depth.
- Chang et al. 2026 (*Earth, Planets and Space* 78:1,
  s40623-026-02412-z): multi-site Apollo geomagnetic depth sounding;
  deep conductive zone spanning 800–1100 km depth.
- Weber et al. 2011 alternative mantle boundary at ~900 km depth
  (lower-resolution branch of the same inversion family).
- Icarus olivine thermal-asymmetry study (2026): laboratory constraints
  on persistent partial melting below ~700 km depth; nearside–farside
  mantle temperature contrast ~79–180 K.
- Nature 2025 GRAIL tidal-analysis inference of partial-melt onset at
  ~800 km depth (Park et al. 2025, *Nature* 641, 1188).
- Ke et al. 2026 (*Phys. Rev. D* 114, 084008, doi:10.1103/94kl-p7dd):
  equivalence-principle violation estimates from independent LLR residual
  analyses — EPM21 (0.900 ± 3.183)e-14 (1970–2024), INPOP21
  (0.496 ± 3.624)e-14 (1970–2024), DE430 (2.669 ± 7.048)e-14 (to 2016),
  all consistent with zero.
- Parker, J.J.K., Dovis, F., et al. 2026 (*Navigation* 73:1, navi.756) &
  Zenodo (`10.5281/zenodo.16411687`): GNSS reception at the Moon and
  public L1/E1 + L5/E5a mission dataset from Blue Ghost Mission 1.
- Fiorina, F., Minetto, A., et al. 2026 (`arXiv:2610.28695`, Zenodo
  `10.5281/zenodo.23216092`): catalog of 263 dispersive ionospheric and
  plasmaspheric occultation arcs from cislunar and lunar-surface LuGRE
  observations across 0–18,000 km grazing altitude.
- Han, M., Park, S., & Rhee, J.H. 2026 (`arXiv:2610.01018`): lunar-surface
  LuGRE receiver clock synchronization across 7 surface OPs (400,821
  L5/E5a observations), demonstrating satellite nadir-angle + $C/N_0$
  weighting (5.78 m pooled clock-bias RMSE; 1.06 m on `OP78_1`).
- Grimm, R.E., Garrick-Bethel, I., Johnson, C.L., Neal, C.R., Stillman,
  D.E., & the LMS Team 2026 (*57th LPSC*, Abstract #1358); Johnson, C.L.,
  Grimm, R.E., et al. 2026 (*EGU General Assembly*, `EGU26-8526`,
  doi:10.5194/egusphere-egu26-8526); Stillman, D.E., Grimm, R.E., et al.
  2026 (*57th LPSC*, Abstract #1285): Lunar Magnetotelluric Sounder (LMS)
  surface operations and magnetic transfer-function conductivity/temperature
  comparison between Mare Crisium (outside PKT) and Apollo 12 (inside PKT).
- Currie, D.G., et al. 2025/2026 (UMD NGLR-1 Status Report, Oct 17, 2025;
  Zenodo `10.5281/zenodo.20644023`): Next Generation Lunar Retroreflector
  (NGLR-1) deployment in Mare Crisium (61.807°E, 18.560°N) and early
  Grasse/Wettzell/APOLLO laser ranging validation (17× pulse-dispersion
  reduction vs Apollo 15, <24 ps dispersion, 0.79–1.14 mm normal-point
  precision).
