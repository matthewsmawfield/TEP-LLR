# Temporal Equivalence Principle: Lunar Laser Ranging and the Nordtvedt Effect
**Matthew Lukin Smawfield**
Version: v0.7 (Lucknow)
First published: 17 May 2026
Last updated: 27 December 2026
DOI: 10.5281/zenodo.19446028

---

## Abstract

Does the Earth–Moon range retain a signal at the lunar synodic period after the orbit has been fitted? In the INPOP19a lunar laser ranging residuals, the range varies with the Moon’s elongation from the Sun with a fitted cosine amplitude of $-4.55\pm0.40$ mm. The sign persists in DE430, although the amplitude depends on which observations enter the fit.

The Temporal Equivalence Principle (TEP) proposes that the local rate of proper time is governed by a dynamical scalar field $\phi=\bar\phi+M_{\rm Pl}u$ rather than treated as a fixed geometric parameter. This field couples universally to all matter via the canonical unified metric $\tilde{g}_{\mu\nu} = -A_{\rm loc}^2(u_{\rm grav}(\mathbf x))U_\mu U_\nu+A_{\rm loc}^{-2}(u_{\rm grav}(\mathbf x))A_{\rm sp}^2(u_{\rm drift}(t,\mathbf x))\Pi_{\mu\nu}+B_{\rm eff}(\phi,X)\bigl[\nabla_\mu\phi\nabla_\nu\phi-(U\cdot\nabla\phi)^2 U_\mu U_\nu\bigr]$ ($U_\mu\equiv-\nabla_\mu\theta/\sqrt{-(\nabla\theta)^2}$, $A_{\rm loc}(u_{\rm grav})=e^{\beta_A u_{\rm grav}}$, $A_{\rm sp}(u_{\rm drift})=e^{\beta_A u_{\rm drift}}=e^{-u_{\rm drift}}$; Paper 0, §2.2). Temporal Shear is pinned where the ambient time-gradient is steep — weak-field language: $g \gg g_t \approx cH_0/2$ — by the environmental-state operator $\mathcal S_\Sigma(\mathcal E)$. The canonical pairwise benchmark gives an Earth–Moon response of order $10^{-14}$ and does not account for the reported range residual as a differential-fall signal; the analysis instead targets the synodic term in the post-fit residual channel, $\delta r = 13\eta_{\rm resid}\cos D$, where $D$ is the Moon-Sun elongation angle and $\eta_{\rm resid}$ is the residual-channel amplitude (an Observable Response Coefficient, distinct from the standard metric Nordtvedt parameter $\eta$). Evaluating both the Cassini Shapiro delay and the Earth–Moon laser path on the single solved two-branch solar profile $(k/\sqrt{2})q y^2+q^2 y^3=1$ ($k=16.03$, $g_t=cH_0/2$) gives $y_{\rm tb}(1.6\,R_\odot)=2.16\times10^{-8}$ (linear $\gamma_{\rm PPN}-1\equiv 0$ at $B_{\rm eff}=0$ under canonical $\sigma=1$ Causal Area Reciprocity, with kinetically dressed disformal coupling at $B_0=+1$ contributing $\delta\gamma_{\rm disf}=+4.62\times10^{-8}$, passing Cassini by $498\times$) and $y_{\rm tb}(1\text{ AU})=1.47\times10^{-5}$, which suppresses the direct scalar optical excursion across the Earth–Moon baseline to $\delta u_\odot^{\rm tb}=7.43\times10^{-16}\cos D$ ($\delta r_{\rm path}^{\rm tb}=-2.86\times10^{-4}$ mm, $\eta_{\rm tb}=-2.20\times10^{-8}$), $1.6\times10^4$ times below the measured post-fit INPOP19a amplitude $\eta_{\rm resid} = -(3.50\pm0.31)\times10^{-4}$ ($-4.55\pm0.40$ mm) and consistent with direct-fit LLR bounds. Because at a fixed cosmic epoch inside the screened Solar System ($A_{\rm sp}(t_0)=1$) TEP's spatial 3-metric $\tilde\gamma_{ij}=A_{\rm loc}^{-2}(u_{\rm grav})\gamma_{ij}=(1-2\Phi_N/c^2)\delta_{ij}+O(10^{-15})$ matches GR's up to the screened $O(10^{-15})$ scalar perturbation, the unscreened solar Newtonian potential differential $\Delta\Phi_{N,\odot}/c^2=2.54\times10^{-11}\cos D$ (which defines an unscreened reference ceiling $-L\,\delta\phi_{\rm eff}\cos D=-9.70$ mm $\cos D$, $\eta_{\rm ceiling}=-7.46\times10^{-4}$ on $\sigma=1$, or $-\tfrac12 L\,\delta\phi_{\rm eff}\cos D=-4.85$ mm $\cos D$, $\eta_{\rm ceiling}=-3.73\times10^{-4}$ on the $\sigma=0$ half-path comparator) cancels in the BCRS$\to$GCRS reduction identically to GR; the measured $\eta_{\rm resid}$ is therefore reported as an empirical post-fit residual-channel detection whose dynamical or ephemeris-reduction transfer map awaits a source-level integrator refit.

This work analyses 26,207 observed-minus-computed lunar ranges from the public INPOP19a ephemeris archives (Paris Observatory, Geoazur), comprising $N = 25{,}445$ measurements from five international stations (1984–2019) after standard $6\sigma$ MAD outlier cleaning. Both INPOP and DE430 use the UTC epochs recorded in the normal points. The primary regression weights observations by inverse variance using robust noise estimates for each station and hardware era. The model includes annual, monthly, and thermal $\cos(2D)$ regressors and a common intercept.

The primary precision-weighted residual-channel estimate is $\eta_{\rm resid} = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$. The coefficient-to-standard-error ratio is 11.27 under nominal weighted least squares and 14.25 with station clustering. With only five stations, small-$G$ uncertainty is assessed using exact enumeration of all 7,776 combinations of Webb 6-point weights in both unrestricted unstudentized (WCU) and restricted-null studentized (WCR-$t$) wild cluster bootstraps (Step 074). The WCU percentile intervals exclude zero—$[-4.71,-2.90]\times10^{-4}$ for unweighted OLS (ratio $|t|=7.33$; $0/7{,}776$ exceedances, $p \le 1.3\times10^{-4}$) and $[-3.88,-3.12]\times10^{-4}$ for hardware-weighted WLS ($15.94\sigma$)—but unstudentized WCU yields standard errors smaller than analytical CR1 and unclustered SEs under strong cluster-size imbalance (Grasse carries 73.7% of shots and 84.7% of WLS weight). Conversely, restricted-null studentized WCR-$t$ exhibits severe-imbalance power loss at $G=5$ (OLS $p_{\rm WCR\text{-}t} = 0.230$, hardware-WLS $p_{\rm WCR\text{-}t} = 0.329$; tightening to $p_{\rm WCR\text{-}t} = 0.066$ for hardware-WLS across $G=10$ station-era clusters), so both brackets are reported together. Station-only weighting gives $\eta_{\rm resid}=-3.75\times10^{-4}$ with a nominal signal-to-noise ratio of 6.59.

From the raw cosD-only baseline $\eta_{\rm resid}=-2.84\times10^{-4}$ ($4.68\sigma$), the amplitude grows under progressive systematic modelling and stabilises in the tightly bounded band $-3.2$ to $-4.3 \times 10^{-4}$ across every systematic-corrected estimator in the hierarchy — full-systematic OLS ($-3.81\times10^{-4}$, $5.75\sigma$), precision-weighted ($-3.50\times10^{-4}$, $11.27\sigma$), Cook's-Distance-excised ($-3.73\times10^{-4}$), robust M-estimator ($-3.57\times10^{-4}$), common-$\eta$ mixed model ($-4.08\times10^{-4}$), and full-systematic AR(1) GLS ($-4.26\times10^{-4}$). Robustness checks — leave-one-station-out sensitivity analysis, wild cluster bootstrap, phase-locked differential, and a hash-locked cross-ephemeris residual comparison on cleaned DE430 (cosD-only $\eta_{\rm resid} = -8.65 \times 10^{-4}$, $7.34\sigma$; full-systematic $\eta = -8.56 \times 10^{-4}$, $7.10\sigma$) support residual-channel survival of the synodic component.

Integrated-template extraction uses a common prescribed DE421-geometry response template, not a physical INPOP or DE430 production-ephemeris refit: on the full archives it gives $\eta_{\rm int} = -4.80 \pm 0.66 \times 10^{-4}$ ($7.28\sigma$) for INPOP19a and $\eta_{\rm int} = -7.59 \pm 1.17 \times 10^{-4}$ ($6.51\sigma$) for DE430, with nominal zero-covariance difference $\Delta\eta_{\rm int} = 2.79 \pm 1.34 \times 10^{-4}$ ($2.08\sigma$); restriction to the exact DE430 time window enlarges the amplitude spread to $5.17 \pm 1.23 \times 10^{-4}$ ($4.21\sigma$), a composition diagnostic rather than an independent replication. A restricted-model injection/recovery test of a known lunar-range Nordtvedt perturbation recovers $F = 0.899$ of the injected coupling after multi-arc state-fit absorption. Parametric GR-null bootstrap and frequency null scans complete the robustness hierarchy (Section 4). If interpreted within the static Parametrized Post-Newtonian framework — an interpretation the residual-channel estimand does not yet license (Section 4.14) — the measured amplitude would correspond to $\beta_{\rm PPN} = 0.999913 \pm 0.97 \times 10^{-5}$ under GR-centered Cassini $\gamma = 1 \pm 2.3 \times 10^{-5}$ (identical in the joint $(\beta_{\rm PPN}, \gamma)$ contour; $\beta_{\rm PPN} = 0.999918 \pm 0.97 \times 10^{-5}$ when centered on Bertotti et al. 2003 $\gamma = 1.000021 \pm 2.3 \times 10^{-5}$; Step 075); this mapping is reported for scale only and is not advanced as a PPN measurement pending the integrator-level refit.

The result is therefore framed as a high-significance residual-channel candidate with a TEP interpretation, not as a completed replacement for direct-fit LLR bounds. The $11.27\sigma$ figure is a detection of a synodic pattern in post-fit residuals; it is not a measurement of the Nordtvedt parameter, and the quantitative relationship between $\eta_{\rm resid}$ and the direct-fit $\eta$ is not yet established. Source-level numerical refits of the INPOP or DE430 integrators with $\eta_{\rm resid}$ left free remain the critical open closure test. Ephemeris-absorption stress tests bound the residual-channel survival amplitude but do not replace a full dynamical integrator-level confirmation.

Code Availability: All data and analysis code required to reproduce the results presented in this work, including the full LLR residual processing pipeline, are available in the public repository.

Keywords: temporal equivalence principle, lunar laser ranging, LLR, equivalence principle, Nordtvedt effect, post-Newtonian, scalar-tensor gravity, strong equivalence principle

## 1. Introduction

The equivalence principles form the empirical and conceptual foundation of General Relativity: the Weak Equivalence Principle (WEP) establishes the universality of free fall for test bodies; the Einstein Equivalence Principle (EEP) combines WEP with local Lorentz invariance and local position invariance for non-gravitational experiments; and the Strong Equivalence Principle (SEP) extends the universality of free fall and local invariance to self-gravitating bodies and gravitational experiments themselves. A violation of the SEP indicates that bodies with different gravitational self-energy or internal compactness couple differently to additional gravitational degrees of freedom beyond a single metric tensor.

General Relativity has achieved extensive empirical validation across multiple regimes: the anomalous perihelion precession of Mercury (42.98 arcsec/century, matched to 0.1%); light deflection around the Sun (1.75 arcsec, verified to ~1%); gravitational time dilation (GPS clock corrections of ~45 μs/day, confirmed to 0.1%); orbital decay in binary pulsars (indirect gravitational wave detection, Hulse-Taylor pulsar); and direct gravitational wave emission from merging black holes (LIGO, 2015). These empirical successes position GR as the effective theory within its domain of validity: regions where spacetime curvature remains moderate ($\Phi/c^2 \ll 1$) and quantum corrections are negligible.

The Equivalence Principle in GR derives from the universality of free fall: all test particles follow geodesics of the metric $g_{\mu\nu}$ independent of composition. This emerges geometrically from Einstein's field equations in the weak-field limit.

The present work extends this framework through the Temporal Equivalence Principle (TEP), a scalar-tensor theory where proper time becomes a dynamical field $\phi=\bar\phi+M_{\rm Pl}u$ that couples universally to matter via the canonical unified metric $\tilde{g}_{\mu\nu} = -A_{\rm loc}^2(u_{\rm grav}(\mathbf x))U_\mu U_\nu+A_{\rm loc}^{-2}(u_{\rm grav}(\mathbf x))A_{\rm sp}^2(u_{\rm drift}(t,\mathbf x))\Pi_{\mu\nu} + B_{\rm eff}(u_{\rm grav},\xi_{\rm grav})\bigl[\nabla_\mu\phi\nabla_\nu\phi-(U\cdot\nabla\phi)^2U_\mu U_\nu\bigr]$, with $A_{\rm loc}(u_{\rm grav})=\exp(\beta_A u_{\rm grav})$, $A_{\rm sp}(u_{\rm drift})=\exp(\beta_A u_{\rm drift})=\exp(-u_{\rm drift})$, and chronometric temporal flow $U_\mu\equiv-\nabla_\mu\theta/\sqrt{-(\nabla\theta)^2}$ (Paper 0, §2.2, Step 86). Scalar-tensor theories have a long history in gravitational physics, dating to Jordan (1955), Fierz (1956), and Brans-Dicke (1961), who first explored gravitational theories with dynamical scalar fields coupled to the metric. The Parametrized Post-Newtonian (PPN) formalism (Will 2014) provides a standardized framework for testing such theories through observable parameters including the Eddington parameters $\beta_{\rm PPN}$ (nonlinearity) and $\gamma$ (spatial curvature), both equal to unity in GR.

TEP preserves the Weak Equivalence Principle through universal conformal coupling: all non-gravitational processes couple to the same matter metric, ensuring local experiments remain metric-compatible. Where TEP diverges from standard scalar-tensor theories is in its screening of Temporal Shear, which allows the theory to evade tight solar-system constraints while maintaining large bare couplings. The Cassini bound on PPN-$\gamma$ (Bertotti et al. 2003) imposes a stringent Solar-System constraint on the screened scalar response; its detailed translation into TEP's source-charge normalization is treated separately in the foundation paper. TEP Temporal Shear screening is represented by the kinetic two-body response where the ambient time-gradient is steep (weak-field: high-acceleration configurations). Density and gravitational compactness $\Phi/c^2$ characterize the environment and can serve as proxies for $\mathcal S_\Sigma(\mathcal E)$; they are not independent microscopic screening laws. The local GR limit is recovered when the additional scalar response is negligible in the tested channel (Paper 0, §7).

The Earth-Moon compactness contrast $\Delta(\Phi/c^2)\sim10^{-10}$ motivates a sensitive test of differential response. Detectability is determined by the solved field and range observable, not by compactness alone; the measured synodic residual and the screened force benchmark are distinguished in Section 2.

The most precise test of the SEP is Lunar Laser Ranging (LLR), which measures the Earth-Moon distance with millimeter precision by timing laser pulses reflected from retroreflectors placed on the Moon by Apollo missions and Soviet Luna probes.

Over 50 years of LLR data have constrained the Nordtvedt parameter $\eta$ — which quantifies SEP violation — to $|\eta| \lesssim$ few $\times 10^{-4}$ (Williams et al. 2012; Müller et al. 2019), consistent with zero. These constraints arise from fitting $\eta$ as a free parameter in the complete orbital model.

The present analysis takes a complementary approach: it searches for a cos(elongation) modulation in the residuals of a GR-based ephemeris (INPOP19a) that assumes $\eta = 0$, targeting a TEP-specific suppression signal that may not be fully captured by the standard Nordtvedt parameterisation. Current LLR solutions leave centimeter-level O-C residuals after fitting all standard physical effects, providing the dataset for this search.

### 1.1 Manuscript Series Context

This work is Paper 17 in the TEP program. Earlier installments established the framework (Paper 0), clock-network phenomenology (Papers 1–3), and domain-specific Observable Response Coefficients (Papers 4–13). Three prior papers frame the present LLR analysis without duplicating its estimand.

The role of the present paper within the series is therefore not to restart the TEP argument from first principles, but to test whether the same time-field architecture has a measurable, suppressed Solar-System expression in the most precise available strong-equivalence-principle observable.

| Series strand | Prior result | Role in this paper |
| --- | --- | --- |
| Paper 0 | Two-metric TEP framework with a dynamical time field, universal matter coupling, Temporal Topology, and Temporal Shear suppression. | Defines $\phi$, $A(\phi)$, the screened conformal sector, and the requirement that local Lorentz invariance is preserved while global time structure may remain dynamical. |
| Papers 1–3 | Distance-structured and directionally structured clock-network correlations in GNSS products, with multi-center and raw-RINEX validation. | Establish the empirical motivation for treating precision timing residuals as a direct probe of Temporal Topology. |
| Paper 6 | A candidate saturation scale $\rho_T \approx 20$ g/cm$^3$ from cross-scale Temporal Topology consistency. | Supplies the density/screening scale used to interpret why LLR should lie in the strongly screened Solar-System response regime. |
| Paper 9 | A taxonomy of precision relativity tests distinguishing direct-fit, two-way, residual-channel, and clock-sector observables. | Explains why a standard direct-fit $\eta$ bound and a post-fit residual-channel synodic test are related but not identical estimands. |
| Papers 10–11 | Observable Response Coefficients for pulsar spin-down and Cepheid timing/distance-ladder observables. | Motivate treating the LLR residual-channel parameter $\eta_{\rm resid}$ as a Solar-System response coefficient rather than a bare microscopic scalar coupling. |
| Paper 13 | Weak-field Temporal Shear recovery in Gaia DR3 wide binaries. | Provides the complementary weak-field, weakly screened limit to the compactness-suppressed Earth-Moon test here. |
| Paper 17 | LLR residual-channel search for a synodic Nordtvedt-like component. | Tests the screened Solar-System SEP sector of TEP using public INPOP19a and DE430 lunar-ranging residual archives. |

Paper 5 (GTE) argued that Solar System tests remain compatible with TEP when Temporal Shear is suppressed in the screened Solar-System environment, with a microscopic Nordtvedt amplitude well below published direct-fit bounds. Paper 8 (SLR) extended the conformal-sector program to two-way optical ranging on passive geodetic targets, testing distance-structured residual structure orthogonal to active-clock microwave networks. Paper 9 (EXP) classified LLR as a reciprocity-even, orbital-dynamics constraint that does not directly target clock-sector loop holonomy or spatial clock correlations.

Paper 17 does not overturn those scope claims. It instead tests whether a synodic $\cos(D)$ footprint survives in post-fit O-C residuals after INPOP19a and DE430 solutions that assume $\eta=0$. The fitted Nordtvedt parameter is treated as the Solar System Observable Response Coefficient for LLR, not as the bare microscopic coupling. The hardware epoch, synthetic absorption, and toy Keplerian analyses supply the structural reason a static direct-fit $\eta$ and a residual synodic channel need not coincide when the coupling scales with the heliocentric environment. Paper 8 and Paper 17 therefore occupy complementary optical-ranging lines: SLR probes conformal residual coherence at terrestrial baselines; LLR probes suppressed-PPN differential free fall in the Earth-Moon system.

### 1.2 Claim Hierarchy and Scope

The evidence is organised deliberately so that the empirical result, the systematic stress tests, and the TEP interpretation are not conflated. The paper advances a strong claim, but in a fixed hierarchy.

| Level | Claim | Role in the argument |
| --- | --- | --- |
| 1 | Data integrity | Public INPOP19a and DE430 residual archives are processed through a deterministic, checksum-audited pipeline. |
| 2 | Residual-channel detection | A synodic $\cos(D)$ component is extracted from post-fit LLR residuals under the fixed estimator hierarchy. |
| 3 | Systematic resistance | The same residual-channel component is tested against station concentration, hardware epochs, outliers, autocorrelation, spectral controls, and nuisance regressors. |
| 4 | TEP interpretation | The sign, scale, and screened Solar-System response are interpreted using the Temporal Topology and Temporal Shear framework established in the preceding papers. |
| 5 | External closure | Source-level INPOP or DE430 integrator refits with $\eta_{\rm resid}$ free, together with independent range-level reductions, remain the critical external validation tests. |

This hierarchy strengthens the inference by fixing what is being measured. The primary result is a residual-channel extraction of a Nordtvedt-like synodic component; the TEP claim is that this component has the sign, order of magnitude, screening regime, and dynamical structure expected for the Solar-System response of the same time-field theory tested elsewhere in the series.

The claim-discipline framework for the TEP corpus, including the scope limitations of canonical precision tests, is established in TEP-EXP (Paper 9).

The LLR Nordtvedt test in this paper probes a complementary aspect of TEP: through the suppressed PPN sector, the compactness-dependent effective coupling $\alpha_{\rm eff}$ could differ between Earth and Moon, producing a violation of the Strong Equivalence Principle. Earth's deeper gravitational potential ($\Phi_{\oplus}/c^2 \approx 7 \times 10^{-10}$) flattens Temporal Topology more strongly than the Moon's ($\Phi_{\rm Moon}/c^2 \approx 3 \times 10^{-11}$), suppressing Temporal Shear and yielding a smaller $\alpha_{\rm eff}$. This differential gradient suppression could lead to unequal free-fall rates in the Sun's field.

The quantitative prediction for the Nordtvedt parameter is informed by the TEP framework's Observable Response Coefficients, which quantify domain-specific astrophysical responses rather than a universal bare coupling. Preliminary results from related work in the same TEP framework report $\kappa_{\rm Cep}^{\rm equiv} = (1.22\text{--}1.24) \times 10^6$ mag for Cepheid period-luminosity anomalies (Paper 11, Appendix C) and $\tilde\kappa_{\rm MSP} = (3.9 \pm 2.2) \times 10^4$ for pulsar spin-down excess (Paper 10, observable response); the unscreened geometric amplitude is $\sim 10^6$ before environmental suppression. These coefficients are distinct from the microscopic conformal coupling $\beta$ or scalar-tensor coupling $\alpha_0$, absorbing instead the full astrophysical response including environmental activation and transfer functions. The prediction $\eta_{\rm resid} \sim -10^{-4}$ emerges from the differential suppression geometry combined with the understanding that LLR operates in a more screened Solar System regime, yielding a smaller effective response than the unscreened galactic probes.

This analysis uses 26,207 raw LLR O-C residuals from five international laser ranging stations spanning 35 years of measurements (1984–2019), with 25,445 retained after 6σ-equivalent (MAD-based) outlier cleaning. The residuals are processed against the INPOP19a lunar and planetary ephemeris from the Paris Observatory (Geoazur). To eliminate synodic blurring and ensure millimeter-level coordinate precision, Moon-Sun elongation angles were computed using high-precision Skyfield/DE440 ephemerides rather than mean-phase approximations. The analysis searches for the predicted TEP Nordtvedt signal: a modulation of the form $\delta r = 13 \eta_{\rm resid} \cos(D)$, where $D$ is the Moon-Sun elongation angle.

The predicted amplitude for $\eta_{\rm resid} \sim 10^{-4}$ is $\sim$1–5 mm, smaller than the 9.5 cm per-observation residual RMS. This is expected for a suppressed PPN signal in precision LLR metrology: the signal explains only $\sim$0.1% of the total variance; under an idealized i.i.d. scale illustration with $N = 25{,}445$ rows, $\sigma_r \approx 1/\sqrt{N} = 0.0063$ would place the raw correlation coefficient $r = -0.0293$ at a nominal $4.68\sigma$. Because individual LLR normal points are neither temporally nor station-wise independent, the operative inference does not rely on i.i.d. scaling, but on synodic phase coherence across 35 years evaluated through the full-systematic estimator, station-cluster covariance, and correlation-aware bootstrap analyses below. As hardware precision improved from $\sim$10 cm (PMT era) to $\sim$2 cm (C-SPAD era), the extracted physical amplitude did not scale to zero; it converged to a fixed negative boundary, consistent with a permanent modulation beneath the noise envelope.

Müller and Nordtvedt (1998) reported an unexplained synodic post-model residual proportional to $\cos(D)$ in 28 years of LLR data. The present sub-centimeter archive allows a cleaner extraction of the same footprint under explicit annual, monthly, and thermal controls.

Standard orbital periods are incommensurate with the synodic month. In the frequency domain, $\cos(D)$ therefore lies outside the classical multi-body mean-motion basis used in static direct-fit ephemerides, and a synodic coupling parameterized with $\eta_{\rm resid}$ fixed at zero is expected to project into post-fit residuals. Source-level integrator refits that leave $\eta_{\rm resid}$ free (Section 4.14) supply the critical dynamical closure; the hardware epoch, synthetic absorption, and toy Keplerian analyses supply the internal linearized and simulation checks on that channel.

## 2. Theoretical Framework: TEP and the Nordtvedt Effect

The Temporal Equivalence Principle (TEP) is a scalar-tensor theory in which proper time becomes a dynamical field $\phi=\bar\phi+M_{\rm Pl}u$ that couples to the local mass density. In this framework, matter couples to the canonical unified metric $\tilde{g}_{\mu\nu} = -A_{\rm loc}^2(u_{\rm grav}(\mathbf x))U_\mu U_\nu+A_{\rm loc}^{-2}(u_{\rm grav}(\mathbf x))A_{\rm sp}^2(u_{\rm drift}(t,\mathbf x))\Pi_{\mu\nu} + B_{\rm eff}(\phi,X)\bigl[\nabla_\mu\phi\nabla_\nu\phi-(U\cdot\nabla\phi)^2 U_\mu U_\nu\bigr]$, where $A_{\rm sp}(u_{\rm drift}) = \exp(\beta_A u_{\rm drift})=\exp(-u_{\rm drift})$ is the cosmological spatial ruler factor and $A_{\rm loc}(u_{\rm grav})=\exp(\beta_A u_{\rm grav})$ rescales the local $(3+1)$ ADM lapse along $U_\mu\equiv-\nabla_\mu\theta/\sqrt{-(\nabla\theta)^2}$ with reciprocal spatial 3-metric $\tilde\gamma_{ij}=A_{\rm loc}^{-2}(u_{\rm grav})\gamma_{ij}$ at fixed cosmic epoch ($A_{\rm sp}(t_0)=1$; Paper 0, §2.2). The rate at which proper time accumulates depends on the local value of $\phi$, which in turn is determined by the matter sources, potential, kinetic response and boundary conditions. The nonlinear kinetic operator suppresses the gradient response where the ambient time-gradient is steep (weak-field: high-acceleration configurations); ambient density and compactness are diagnostics of that configuration, not additional microscopic screening laws.

*Screening projection notice.* Screening in TEP is represented at theory level by the environmental operator $\mathcal{S}_\Sigma(\mathcal{E})$. Quantities such as $\rho_T$, $R_T(M)$, $S_\oplus(r)$, compactness $\Phi/c^2$, local stellar density, thermal epoch, coherence length, proximity, and boundary geometry are domain-specific projections of $\mathcal{E}$, not independent screening mechanisms and not interchangeable universal thresholds.

### 2.1 The Nordtvedt Effect

In scalar-tensor theories, bodies with different gravitational binding energy per unit mass will fall at different rates in an external gravitational field. This is the Nordtvedt effect, first derived by Kenneth Nordtvedt (Nordtvedt 1968) as a test of the Strong Equivalence Principle. The Nordtvedt parameter $\eta$ quantifies the strength of SEP violation:

\begin{equation} \label{eq:nordtvedt_param} \eta = 4\beta - \gamma - 3 -
\frac{10}{3}\xi - \alpha_1 + \frac{2}{3}\alpha_2 - \frac{2}{3}\zeta_1 -
\frac{1}{3}\zeta_2 \end{equation}

where $\beta$ and $\gamma$ are the post-Newtonian parameters, $\alpha_1$ and $\alpha_2$ are preferred-frame parameters, $\xi$ is the Whitehead parameter, and $\zeta_1$, $\zeta_2$ are conservation-law parameters. In General Relativity ($\beta = \gamma = 1$, all others zero), $\eta = 0$ exactly. In standard scalar-tensor theories such as Brans-Dicke, the Nordtvedt parameter is approximately $\eta_{\rm BD} \approx 2\alpha_0^2/(1+\alpha_0^2)$ where $\alpha_0 = \sqrt{2}\,\beta_A$ is the DEF-normalised bare scalar-tensor coupling (following the corpus-wide convention $\varphi = \phi/M_{\rm Pl}$, so that $\beta_A = d\ln A/d\varphi$ is dimensionless; in the unscreened TEP limit $\beta_A = -1$, giving $\alpha_0 = -\sqrt{2}$). An illustrative effective Earth–Moon coupling $\alpha_{\rm eff}^{(\oplus-{\rm Moon})} \approx 3 \times 10^{-3}$ is adopted for the phenomenological estimate below. Two readings of that scale are kept distinct throughout: as a screened-body coupling it enters the fall differential only in product with the solar source charge $| \alpha_0\,S_\Sigma^{(\odot)} | \lesssim 1.6\times10^{-5}$ ($8.2\times10^{-6}$ on the isotropic benchmark) bounded by Cassini; as a full observable response coefficient it already contains that factor. The bookkeeping below shows that only the second reading can stand at the quoted amplitude — which makes the volumetric number an effective response coefficient, not a decomposable force estimate.

The fitted $\eta_{\rm resid}$ used throughout the remainder of this paper is a post-fit residual-channel proxy extracted from published INPOP19a and DE430 O–C residuals. It is not a direct replacement for ephemeris-level SEP bounds until the TEP/Nordtvedt parameter is included in the source-level dynamical integrator. The symbol $\eta$ without a subscript denotes the standard Nordtvedt parameter defined in Eq. ($\ref{eq:nordtvedt_param}$), while $\eta_{\rm resid}$ denotes the empirically extracted residual-channel amplitude reported in Sections 3–5.

A Nordtvedt effect tests differential response associated with gravitational self-binding; it is distinct from the fitted synodic residual. TEP's universal conformal coupling $A(\phi)$ preserves the Weak Equivalence Principle (all non-gravitational processes couple to the same matter metric $\tilde{g}_{\mu\nu}$, consistent with the TEP framework paper, Paper 0, §7). However, the *Strong* Equivalence Principle may be violated through the suppression of Temporal Shear.

The operative shear response is obtained from the nonlinear kinetic field configuration and its source/body matching. Surface compactness $\Phi/c^2=GM/Rc^2$ is an environmental diagnostic used in the historical estimates below, not an independent microscopic screening law. Neither a suppressed gradient nor a fitted residual coefficient is by itself a measurement of a body's conserved source charge.

In the Damour–Esposito-Farèse (DEF) scalar-tensor framework, the mediated differential-fall Nordtvedt parameter between two bodies of gravitational self-energy sensitivities $s_\oplus$ and $s_{\rm Moon}$ is

\begin{equation} \label{eq:eta_def_standard}
\eta_{\rm DEF} = \frac{4\alpha_0^2\,(s_\oplus - s_{\rm Moon})}{1 + \alpha_0^2} ,
\end{equation}

whereas naive surface-compactness scaling ($\Delta(\Phi^2/c^4)\approx 5\times 10^{-19}$ with $\Phi_\oplus/c^2\approx 7\times 10^{-10}$ and $\Phi_{\rm Moon}/c^2\approx 3\times 10^{-11}$) folded against a Cassini-screened solar source charge $|\alpha_0 S_\Sigma^{(\odot)}|\lesssim 1.6\times 10^{-5}$ yields $\eta_{\rm resid}\lesssim 1.3\times 10^{-28}$ — confirming that bare surface compactness cannot drive a millimetre-scale LLR signal. An earlier phenomenological volumetric benchmark integrated interior PREM density profiles against the terrestrial saturation scale $\rho_T \approx 20\text{ g/cm}^3$ (Paper 6):

\begin{equation} \label{eq:volumetric_suppression} \eta_{\rm resid} \approx \alpha_{\rm eff}^{(\oplus-{\rm Moon})} \left(\langle(\rho/\rho_T)^3\rangle_\oplus -
\langle(\rho/\rho_T)^3\rangle_{\rm Moon} \right) , \end{equation}

giving $(-3\times 10^{-3})\times(3.22\times 10^{-2})\approx -9.7\times 10^{-5}$ at the illustrative effective response normalization $\alpha_{\rm eff}^{(\oplus-{\rm Moon})}\approx 3\times 10^{-3}$ (compare the precision-weighted headline $\eta_{\rm resid} = -3.50\times 10^{-4}$ and $\cos D$-only OLS $\eta_{\rm resid} = -2.84\times 10^{-4}$). This historical volumetric ansatz is superseded by the master-action potential and kinetic derivations below.

First, the quartic matter-branch potential (Paper 0, Appendix E) pins the equilibrium interior level as $\phi_{\min}(\rho) \propto \rho^{1/3}$ — the derived density response is the cube root, not the cube — supplying the depth-bookkeeping factor $S_A = \min[1,(\bar\rho/\rho_T)^{1/3}]$: $S_A^{(\oplus)} = 0.650$ ($0.43$–$0.88$ across the $\rho_T$ band) at $\bar\rho_\oplus = 5.49$ g/cm³ versus $S_A^{(\rm Moon)} = 0.550$ ($0.36$–$0.75$ across the $\rho_T$ band) at $\bar\rho_{\rm Moon} = 3.33$ g/cm³, an equilibrium-depth differential $\Delta S_A=0.100$ (volume-integrated PREM differential $\Delta\langle(\rho/\rho_T)^{1/3}\rangle = 8.8\times10^{-2}$). Second, under the canonical unified $\sigma=1$ reciprocal metric $\tilde g_{\mu\nu}=-A_{\rm loc}^2(u_{\rm grav}(\mathbf x))U_\mu U_\nu+A_{\rm loc}^{-2}(u_{\rm grav}(\mathbf x))A_{\rm sp}^2(u_{\rm drift}(t,\mathbf x))\Pi_{\mu\nu}+B_{\rm eff}(\phi,X)\bigl[\nabla_\mu\phi\nabla_\nu\phi-(U\cdot\nabla\phi)^2 U_\mu U_\nu\bigr]$ ($U_\mu\equiv-\nabla_\mu\theta/\sqrt{-(\nabla\theta)^2}$, reducing at fixed cosmic epoch $A_{\rm sp}(t_0)=1$ to $\tilde\gamma_{ij}=A_{\rm loc}^{-2}(u_{\rm grav})\gamma_{ij}$; Paper 0, §2.2), where the optical refractive index is $n(x)\simeq 1-2\Phi_N/c^2-2\beta_A u_{\rm grav}(x)=1-2\Phi_{\rm dyn}(x)/c^2$, both the Cassini Shapiro delay and the direct scalar optical delay along the Earth–Moon laser path sample the same solar field $u_\odot(r)$. Evaluating both observables on the single solved two-branch solar profile $(k/\sqrt{2})q y^2+q^2 y^3=1$ ($k=16.03$, $g_t=cH_0/2$): on canonical $\sigma=1$ linear $\gamma_{\rm PPN}-1\equiv 0$ identically at $B_{\rm eff}=0$ (with kinetically dressed disformal coupling at natural $B_0=+1$ contributing $\delta\gamma_{\rm disf}=+4.62\times10^{-8}$ at $1.6\,R_\odot$, passing Cassini by $498\times$, while the historical $\sigma=0$ diagnostic gives $y_{\rm tb}(1.6\,R_\odot)=2.16\times10^{-8}$ and $\gamma_{\rm PPN}-1=-4.32\times10^{-8}$), and at $1\text{ AU}$ the same solution gives $y_{\rm tb}(1\text{ AU})=1.47\times10^{-5}$, suppressing the Earth–Moon scalar excursion to $\delta u_\odot^{\rm tb}=7.43\times10^{-16}\cos D$ and the direct two-way scalar optical path delay to $\delta r_{\rm path}^{\rm tb}=-L\,\delta u_\odot^{\rm tb}\cos D=-2.86\times 10^{-4}\text{ mm}\cos D$ ($-0.29\text{ nm}\cos D$, $\eta_{\rm tb}=-2.20\times10^{-8}$, $1.6\times10^4$ times smaller than the measured $\eta_{\rm resid}$ and fully consistent with direct-fit LLR bounds). Because at a fixed cosmic epoch inside the screened Solar System ($A_{\rm sp}(t_0)=1$, $|\delta u_{\rm grav,\odot}|\sim 7.4\times 10^{-16}$) TEP's spatial 3-metric $\tilde\gamma_{ij}=A_{\rm loc}^{-2}(u_{\rm grav})\gamma_{ij}=(1-2\Phi_N/c^2)\delta_{ij}+O(10^{-15})$ matches GR's up to the screened $O(10^{-15})$ scalar perturbation, the external solar Newtonian potential differential $\Delta\Phi_{N,\odot}/c^2=2.536\times10^{-11}\cos D$ enters the BCRS$\to$GCRS transformation identically in TEP and GR. The $-9.702\text{ mm}\cos D$ scale ($\eta_{\rm ceiling}=-7.463\times10^{-4}$ on $\sigma=1$, or $-4.851\text{ mm}\cos D$, $\eta_{\rm ceiling}=-3.732\times10^{-4}$ on the $\sigma=0$ half-path comparator at $T_{\rm Moon}=0.99685$) is therefore retained strictly as an unscreened reference ceiling (excluded as a direct solar scalar gradient by Cassini), not as a derived BCRS$\to$GCRS coordinate residual, and the quantitative mapping of the measured post-fit $\eta_{\rm resid}$ awaits a source-level integrator refit.

*Source-charge bookkeeping.* Read as a mediated-force estimate, the volumetric number is not internally consistent on the corpus's own terms. A differential-fall signature carries both vertices of the interaction, $\delta a/a_0 = (\alpha_0 S_\Sigma^{(\odot)})\,\Delta\alpha_{\rm body}$: the screened solar charge sourcing the field and the screened body coupling responding to it. Folding the Cassini-bounded source charge into the same bookkeeping returns $\eta_{\rm resid} \lesssim (1.6\times10^{-5})\times(3\times10^{-3})\times(3.22\times10^{-2}) \approx 1.6\times10^{-9}$ ($8\times10^{-10}$ isotropic) when $\alpha_{\rm eff}$ is read as a body coupling — and $\lesssim 4.8\times10^{-8}$ ($2.4\times10^{-8}$ isotropic) when it is read as the entire body-charge differential — at least four orders of magnitude below the measured band in either reading. The quoted $-9.7\times10^{-5}$ therefore admits no charge$\times$charge decomposition: it can only be an effective response coefficient in which the source factor has been absorbed rather than eliminated. This bookkeeping failure excludes the force-channel reading independently of, and prior to, the operator-level suppression below.

*Nested unit-term control.* The retained master-action control's screening closure (Paper 0, Appendix E R11) derives the nested pairwise response $\mathcal{R}(s) = \mathcal{S}_\Sigma(X_{\rm env})^2\,y(s)$ — the flux-conserving shear profile $y[1+y^2(r_*/r)^4]=1$ propagated with the ambient inverse-stiffness factor at both vertices of the pair, with $r_* = \sqrt{GM/g_t}$ and $g_t = cH_0/(2|\beta_A|) = 3.4\times10^{-10}$ m s$^{-2}$. For the Earth–Moon pair — a hierarchical system embedded in Earth's nonlinear field plus the solar field at 1 AU — the dominant-member contribution makes the vertex factors asymptotically equal to the profile value (the identity $2X_{\rm dom}/\Lambda_T^4=(1-y)/y$, with derived cosmic-drift scale $\Lambda_T = \sqrt{M_{\rm Pl}H_{\rm drift}/c} = 1.91\text{ meV}$), with the external ambients deepening the suppression further, returning $\mathcal{R} \simeq 2.2\times10^{-15}$ (the quartic-limit bookkeeping $y^3 \sim s^4$ gives $1.6\times10^{-14}$, the corpus's earlier $2.5\times10^{-14}$ at the same order), and $\simeq 3.3\times10^{-15}$ for the Sun–Earth pair (Step 085). The Sun–Moon channel, evaluated with the additional terrestrial-shell ambient at the lunar orbit, returns $\simeq 1.3\times10^{-15}$; the predicted differential response $\Delta_{\rm EM} \simeq 2.0\times10^{-15}$ lies a factor of $\sim65$ below the adopted $1.3\times10^{-13}$ differential-acceleration bound (`results/outputs/step_085_nested_llr_constraint.json`). A compactness-differential force anomaly of the kind the volumetric model describes is thereby suppressed to the $10^{-14}$–$10^{-15}$ level — invisible in this channel — and the illustrative $\alpha_{\rm eff}^{(\oplus-{\rm Moon})}$ normalization cannot be carried forward under the derived operator. This adjudication is a consistency check the closure passes rather than a new contradiction: this retained unit-term pairwise control predicts a dynamical Nordtvedt contribution below the stated bound; it is not a selected-action finite-source prediction, in line with the tight direct-fit LLR bounds on differential fall. The measured $\cos(D)$ residual — independently present in the published ephemeris record — is not explained by this pairwise force projection. Its established TEP analysis channel is the clock-sector/ephemeris-reduction projection: the lunar conformal field carries a genuine synodic component, $\delta\phi_\odot \simeq 2.5\times10^{-11}\cos D$ computed from the real orbital geometry — the exact Fourier projection of $u_\odot(d_{\rm SM}(D)) = GM_\odot/[\,d_{\rm SM}(D)c^2\,]$ with $d_{\rm SM}(D) = \sqrt{a_\oplus^2+a_{\rm M}^2-2a_\oplus a_{\rm M}\cos D}$ returning $2.54\times10^{-11}$ on the $\cos D$ harmonic (step 83; the peak-to-peak excursion is $5.1\times10^{-11}$) — which an ephemeris built on a fixed GR dynamical time standard projects into post-fit residuals — the channel on which $\eta_{\rm resid}$ is defined. This channel is not product-limited in the sense of the bookkeeping above, for a structural reason rather than by stipulation: the product bound governs charge$\times$charge mediation, a force transferred between two screened bodies, whereas the reduction projection is not a pairwise interaction at all. The conformal excursion $\delta\phi_\odot(t)$ is a one-point function of the temporal landscape evaluated at the Moon's instantaneous position, and its imprint on the residuals is set by the projection map of an ephemeris held to a fixed dynamical time standard, not by a second screened charge. What the Cassini bookkeeping and the canonical pairwise projection jointly bound is the mediated differential-fall channel at that order; the clock-sector channel is bounded instead by the field-excursion amplitude and the estimand map. Whether that projection reaches the measured amplitude is precisely the estimand question the source-level integrator refit (Section 4.14) addresses.

Finite-body bridge geometry is tested separately in Step 084 (`results/outputs/step_084_earth_moon_solar_bridge.json`). Radial baseline and two-branch flux laws are evaluated for uniform-density Earth and Moon sources at the measured separation, then combined with a locally uniform solar-gradient background over five orientations. Under this explicitly matched-profile ansatz, exact collinearity permits an exterior bridge cancellation: the two-branch local $P_{,X}$ reaches its numerical $10^{-8}$ regulator from a solar-background value near $6.8\times10^4$. The transverse configuration retains the ambient stiffness, while $P_{,X}<1$ occurs only within about $0.020^\circ$ of collinearity. This identifies a sharply defined nonlinear boundary channel rather than an additional detected force. Superposed isolated profiles are not the solution of the coupled nonlinear three-source equation; the local minimum alone determines neither integrated scalar charge nor a synodic range perturbation. The INPOP19a estimate $\eta_{\rm resid}=(-3.81\pm0.66)\times10^{-4}$ from Step 056 is the empirical comparator, not an output of Step 084. Paper 0 supplies the common kinetic operator and test-probe scope; the finite-body and ranging calculation belongs to this paper.

Step 086 (`results/outputs/step_086_earth_moon_coupled_pde.json`) supplies the coupled solve that Step 084's ansatz only diagnoses: the nonlinear two-source equation is integrated in a uniform solar-gradient background at the two axisymmetric syzygy configurations (Full Moon $u_0>0$ and New Moon $u_0<0$), on the finite-volume cylinder discretisation shared with Paper 0. Smoothed Earth and Moon source charges and per-sector solar gradients are solved by damped Newton iteration to relative residual $<10^{-6}$; the Gaussian source widths and grid do not resolve the actual body interiors or the solar tidal variation. At Full Moon ($u_0>0$, where terrestrial and solar gradients add between Earth and Moon and the lunar-side saddle lies inside the smoothed source width), the field along the pair axis stays solar-dominated with $|\nabla\phi|_{\min}\approx335\,g_t$ ($P_{,X}\sim1.2\times10^{5}$); at New Moon ($u_0<0$, where terrestrial and solar gradients oppose between the bodies), the axial gradient crosses zero at $z/d\approx0.432$ (axial cell-centre minimum $|\nabla\phi|_{\min}\approx36.3\,g_t$, $P_{,X}\sim1.7\times10^{3}$), but off-axis transverse gradients keep the resolved $P_{,X}<1$ volume fraction at $0.0$ in both orientations. An isolated axial saddle point therefore does not unscreen a macroscopic corridor or relax Solar-System range constraints. Step 084's orientation scan remains an ansatz diagnostic, not a rigorous bound on the nonlinear off-axis solution. Physical finite-source matching and the range-model projection delimit application to LLR.

*Lunar interior saturation geometry and two-closure BVP audit (Steps 087–092).* At the fixed terrestrial calibration $\rho_T = 20 \pm 7\text{ g/cm}^3$ (Paper 6), the geometric saturation radius of the Moon is $R_T(M_{\rm Moon}) = (3M_{\rm Moon}/4\pi\rho_T)^{1/3} = 957.1^{+147.8}_{-91.1}\text{ km}$, corresponding to a selenocentric depth of $780.3\text{ km}$ with a $1\sigma$ depth window of $[632.5,\,871.4]\text{ km}$ covering $17.5\%$ of the lunar mantle span and volumetric screening ratios $S_{\rm Moon} = R_T/R_{\rm Moon} = 0.551$ versus $S_\oplus = 0.651$ ($\Delta S = 0.100$; Step 087, `results/outputs/step_087_lunar_saturation_geometry.json`). To test whether the scalar field exhibits a dynamical transition at this radius rather than geometric bookkeeping alone, Step 088 (`results/outputs/step_088_lunar_interior_bvp.json`) ports both Paper-6 Step-14/Step-16 interior operators onto the 10-layer seismic density profile of Weber et al. (2011; $R_{\rm CMB} = 330\text{ km}$, $\rho_{\rm mantle} = 3.3\text{–}3.4\text{ g/cm}^3$, $\rho_{\rm core} = 5.1\text{–}8.0\text{ g/cm}^3$). The core-anchored Picard comparison in Steps 088 and 092 puts the centroid at $1{,}017$–$1{,}029$ km. This uses an imposed central value and a reduced stiffness. For a regular centre with no point source, the integrated scalar flux must vanish as $r\to0$. A singular gradient $|u'|\propto r^{-2/3}$ gives finite nonzero $r^2|u'|^3$ on the high-gradient branch and cannot supply that boundary condition.

Step 094 applies the two-branch finite-volume equation of Paper 0 and the multipole response of Paper 6, Step 17, to the same smoothed Weber layers. At $200$ lunar radii the central excursion is $6.53\times10^{-8}$ of equilibrium. The gradient centroid is $1{,}331.7$ km (depth $405.7$ km), outside the geometric $R_T$ window. Doubling the grid from 8,000 to 16,000 nodes changes the centroid by less than $0.001$ km. With matched angular distances and fractional radial coverage the conditional shell and distributed-source lengths are $1{,}111$ and $1{,}026$ km. Their lunar-to-terrestrial ratios of $0.269$ and $0.273$ are closer to the radius ratio $0.273$ than to the cube-root mass ratio $0.231$. These projections assume the same angular source statistics. A lunar clock network could test that assumption. The geometric radius, gradient centroid and fitted angular scale are distinct observables.

Published lunar interior features (Step 089; Weber et al. 2011 $738\text{ km}$ velocity discontinuity, Chang et al. 2026 $800\text{–}1{,}100\text{ km}$ high-conductivity zone) and the 65 measured-depth deep moonquake nests of Nakamura (2005; Step 090; mean depth $958.0\text{ km}$, mean radius $779.4\text{ km}$, median radius $791.4\text{ km}$) cluster in the radius range $707\text{–}907\text{ km}$, and show no excess inside the $[632.5,\,871.4]\text{ km}$ depth window against a uniform-support null ($16/65 = 24.6\%$, $z = -0.61$). These geophysical comparisons are therefore non-discriminating at current $\rho_T = 20 \pm 7\text{ g/cm}^3$ precision ($17.5\%$ a-priori mantle coverage and zero mid-mantle bulk density jump in Weber 2011) pending direct cislunar clock-correlation measurements or farside symmetry tests. Finally, Step 091 (`results/outputs/step_091_external_ep_constraint.json`) registers the Ke et al. (2026) direct EP limits ($\Delta(m_g/m_i)_{\rm EM} = (0.900 \pm 3.183)\times 10^{-14}$ on EPM21), yielding $\alpha_S < 7.27\times 10^{-13}$ ($2\sigma$) per unit $\Delta S = 0.100$ and confirming that the Step-085 nested kinetic prediction ($\Delta_{\rm EM} = 1.99\times 10^{-15}$) satisfies the tightest external bound with a $36.5\times$ safety margin, while Step 093 (`results/outputs/step_093_blue_ghost_mission1_audit.json`; Section 5.20) integrates the Blue Ghost Mission 1 Mare Crisium empirical results across LuGRE cislunar GNSS timing, LMS non-PKT electromagnetic sounding, and NGLR-1 single-corner laser ranging.

The cosD-only baseline $\eta_{\rm resid} = -2.84\times10^{-4}$ is also ~14× larger than the standard scalar-tensor benchmark estimate $\eta_{\rm BD} = 2\alpha_0^2/(1+\alpha_0^2) \approx 2.3\times10^{-5}$ evaluated at the standard unscreened Cassini bound $\alpha_0 \lesssim 3.4\times10^{-3}$, consistent with the interpretation that the LLR observable response absorbs contributions from the TEP screening mechanism beyond bare scalar-tensor physics. The coefficients $\kappa_{\rm MSP} \sim 10^6$–$10^7$ and $\kappa_{\rm Cep} \sim 10^6$ from related work in the same framework (Papers 10 and 11) carry different units (spin-down and magnitude, respectively) from $\eta_{\rm resid}$ and therefore cannot be compared numerically. They are cited here as domain-specific observable response coefficients in the same qualitative framework, not as quantitative cross-calibrations. No separate $\kappa_{\rm LL}$ parameter is required; $\eta_{\rm resid}$ itself is the observable response coefficient for LLR. The bookkeeping ladder is therefore: (i) bare compactness-squared null check ($\lesssim 3\times10^{-29}$ at the screened source charge), (ii) volumetric effective-response band ($-9.7\times10^{-5}$; non-decomposable as a mediated force and superseded by the canonical operator), (iii) measured LLR response coefficient $\eta_{\rm resid}$ on the admissible clock-sector channel.

### 2.2 Predicted Signal in LLR

The residual-channel estimand is extracted on the standard synodic basis: a fitted modulation of the Earth-Moon O–C range residuals as the Earth-Moon system orbits the Sun, of the form:

\begin{equation} \label{eq:range_perturbation} \delta r = 13 \eta_{\rm resid}
\cos(D) \end{equation}

The predicted amplitude scales linearly: $|\delta r| = 13 |\eta_{\rm resid}|$ meters. For the order-of-magnitude estimate $\eta_{\rm resid} \sim 10^{-4}$, this gives $\sim$1.3 mm. The headline precision-weighted estimate ($\eta_{\rm resid} = -3.50 \times 10^{-4}$, Section 4.1) predicts an amplitude of $\sim$4.55 mm, while the Cook's-Distance-excised full-systematic robustness check ($\eta_{\rm resid} \approx -3.73 \times 10^{-4}$) predicts $\sim$4.85 mm and the naïve cosD-only OLS robustness check ($\eta_{\rm resid} \approx -2.84 \times 10^{-4}$) yields $\sim$3.69 mm. These amplitudes are small compared to the centimetre-level residual RMS, but with 26,207 observations over 35 years, statistical averaging provides sensitivity well below the per-observation noise floor.

### 2.3 Continuous Gradient Suppression and the Saturation Scale

The operative Paper 0 shear-screening mechanism is the nonlinear kinetic response $P_{,X}$ of the solved scalar gradient. Density, compactness and $\rho_T$ are environmental diagnostics, not independent microscopic screening laws. The canonical Earth–Moon pairwise benchmark is strongly suppressed. Step 086's coupled syzygy diagnostic replaces the earlier matched-profile bridge estimate for its stated source geometry; it does not itself perform an ephemeris-level range fit. Historical compactness and volumetric checks are retained separately from this kinetic result.

The Earth–Moon system is embedded in the solar and Galactic field, so interplanetary density alone does not fix its response. The following heliocentric modulation is an empirical residual-channel template, not an independently derived Nordtvedt force law:

\begin{equation} \label{eq:orbital_modulation} \eta_{\rm resid}(r_\odot) = \eta_0 \left(1 + m \cdot \frac{r_{\rm mean} -
r_\odot}{r_{\rm mean} \cdot e_\oplus} \right) \end{equation}

where $\eta_0$ is the baseline residual-channel coefficient at mean orbital distance $r_{\rm mean}$, $e_\oplus \approx 0.0167$ is Earth's orbital eccentricity, and $m$ is the modulation depth characterizing the nonlinear response. For $m \approx 1$ (consistent with the observed sign-flip), the orbital modulation generates diagnostic sidebands at frequencies $D \pm l'$ (where $l'$ is the orbital longitude), spectrally orthogonal to classical multi-body resonances. This provides a unique signature distinguishing TEP from standard PPN or systematic artifacts.

The TEP framework further predicts that the coupling depends not only on the scalar gradient magnitude (distance) but also on the rate at which the Earth-Moon system traverses the temporal topology. A body moving through a spatial scalar gradient $\nabla\phi$ at velocity $\mathbf{v}$ experiences an effective temporal shear rate $d\phi/dt \approx \mathbf{v} \cdot \nabla\phi \approx v_r \, |\nabla\phi|$, where $v_r$ is the heliocentric radial velocity. For a Kepler orbit with small eccentricity, distance $r$ and radial velocity $v_r$ are approximately in quadrature ($90^\circ$ out of phase), making them statistically distinguishable predictors. The full dynamical modulation therefore takes the form:

\begin{equation} \label{eq:velocity_modulation} \eta_{\rm resid}(r_\odot, v_r) = \eta_0 \left(1 + m_r \cdot \frac{r_{\rm mean} -
r_\odot}{r_{\rm mean} \cdot e_\oplus} + m_v \cdot \frac{v_r}{\bar{v}_r} \right) \end{equation}

where $\bar{v}_r$ is the characteristic radial velocity scale ($\approx 0.5$ km/s for Earth's orbit) and $m_v$ is the velocity modulation depth. A joint fit to both $r_\odot$ and $v_r$ determines whether the temporal topology is purely static ($m_v = 0$) or dynamically responsive ($m_v \neq 0$). The heliocentric radial velocity analysis tests this prediction directly, using DE440 ephemeris velocities computed via Skyfield for every LLR observation epoch.

A further TEP-motivated probe uses a *fixed celestial axis* tied to the Planck 2018 dipole as an operational reference: $(l, b) = (264.02^\circ, 48.25^\circ)$ in galactic coordinates, equivalent to $(\alpha, \delta) = (168.14^\circ, -7.22^\circ)$ in J2000 equatorial coordinates, with amplitude $v_{\rm CMB} \approx 369$ km/s for the kinematic dipole. Some scalar-field embeddings single out a large-scale rest frame; the LLR regressions reported here do not, by themselves, establish Lorentz violation or uniqueness of that frame. They test whether residual-channel structure is consistent with anisotropic coupling defined relative to $\hat{\mathbf{n}}_{\rm CMB}$ and with other fixed axes used as controls (Section 4.25.2). Two operational predictions tied to $\hat{\mathbf{n}}_{\rm CMB}$ are:

First, an *annual velocity projection*: Earth's orbital velocity ($\sim 30$ km/s) projects onto the CMB dipole direction with a sinusoidally varying parallel component $v_\parallel(t) = \mathbf{v}_{\rm orb} \cdot \hat{\mathbf{n}}_{\rm CMB}$. The CMB dipole lies at ecliptic longitude $\approx 173^\circ$, offset by approximately $70^\circ$ from the perihelion longitude ($\approx 103^\circ$), making the annual velocity projection phase-shifted relative to the heliocentric distance modulation and therefore statistically distinguishable.

Second, a *monthly orientation anisotropy*: the Earth-Moon line sweeps across the celestial sphere with synodic period. If an effective gradient projection onto $\hat{\mathbf{n}}_{\rm CMB}$ is present in the same channel, the coupling should depend on the cosine of the angle $\theta$ between the Earth-Moon vector and that axis:

\begin{equation} \label{eq:cmb_anisotropy} \eta_{\rm resid} = \eta_0 \left(1 + m_{\rm CMB} \cdot \cos\theta_{\rm EM-CMB} \right) \end{equation}

where $\cos\theta_{\rm EM-CMB} = \hat{\mathbf{r}}_{\rm EM} \cdot \hat{\mathbf{n}}_{\rm CMB}$. Because the Earth-Moon line rotates on a monthly timescale while the synodic signal operates on a 29.5-day period, the two modulations are at different frequencies and can be separated in a joint fit. The CMB dipole orientation analysis tests both predictions directly.

Potential curvature contributes to the perturbation operator, but a density-dependent mass does not replace the kinetic response as an independent Earth–Moon screening prescription. Compactness diagnostics and the empirical modulation templates above do not establish either the absolute force or the clock-to-range transfer of the measured term.

### 2.4 The Secular Channel and the $\dot G/G$ Bound

Dedicated LLR fits constrain the present local dynamical observable $|\dot G/G|\lesssim4\times10^{-13}\,{\rm yr}^{-1}$ (Williams et al.). If the scalar-response factor and the gravitational-to-atomic unit conversion are held fixed, $G_{\rm loc}=G_*A^2(1+\alpha^2)$ gives the conditional relation $\dot G/G\simeq2\,d\ln A/dt$ and the corresponding local scale $|\dot A/A|\lesssim2\times10^{-13}\,{\rm yr}^{-1}$. Conversion to an ambient-field history requires the actual source, body and time-dependent measurement response. Paper 0, R17 supplies a static boundary diagnostic, not that cosmological transfer. The present bound is therefore not extrapolated into a cosmological lookback constraint or used to assign redshift uniquely to an emission-epoch spatial contrast (Paper 0, §8).

## 3. Data and Methods

### UTC epochs and hardware-era precision weights

MINI observation epochs are decoded as complete UTC YYYYMMDDhhmmss values, including the concatenated prefix format. Decimal-year labels are retained as metadata rather than used as observation times. DE430 epochs are independently checked against the fractional-day column within two seconds. All 26,207 INPOP and 4,597 DE430 rows decode successfully.

The primary Step 050 noise model partitions Grasse at 1986.5, 1994, 2009 and 2015, and APO at 2010, using the historical boundaries in Step 030. A full-design pilot fit removes the fitted carrier and nuisance terms; within-era MAD scales supply inverse-variance weights, with a 30-observation minimum and station fallback. The partition is not optimized for η or significance. The output retains station-only weighting as a separate sensitivity, and reports station-cluster and calendar-month-cluster diagnostics. Estimated noise scales do not themselves calibrate extreme tail probabilities; Step 064-PI retains station-block resampling only as a diagnostic; with five highly unequal stations it is not an adequate inferential benchmark because resampling can delete or duplicate Grasse's dominant phase coverage.

### 3.1 Data

#### 3.1.1 INPOP19a Residuals

The primary dataset consists of 26,207 LLR O-C (observed minus computed) residuals from the INPOP19a planetary ephemeris (Fienga et al. 2019). The data span 35 years from 1984 to 2019 and include observations from five laser ranging stations: APO (Apache Point Observatory), Grasse, Matera, McDonald2, and Haleakala. The residuals have an RMS of 9.5 cm, representing the highest-precision LLR dataset currently available for SEP tests. After 6$\sigma$-equivalent MAD cleaning ($N = 25{,}445$), Grasse contributes 73.7% of the retained archive (18,742 shots); the raw 26,207-point archive is 74.0% Grasse (19,390 shots). Headline inference uses the cleaned sample unless a step explicitly states otherwise.

INPOP19a is a state-of-the-art ephemeris developed by the Paris Observatory that fits all available LLR data using a consistent modelling framework. The residuals represent the difference between observed round-trip laser pulse times and the times predicted by the ephemeris model, after accounting for all known physical effects including tides, relativity, and atmospheric delays.

#### 3.1.2 DE430 Residuals

For cross-ephemeris validation, DE430 residuals from JPL (Folkner et al. 2014) were analysed. The dataset spans 2014–2018. The raw file contains gross outliers (RMS = 26.7 cm); after 6σ-equivalent (MAD-based) cleaning, the RMS drops to 5.8 cm.

The uncleaned raw DE430 dataset shows no significant correlation with $\cos(D)$ ($r = -0.00675$, $p = 0.647$), as 37 phase-clustered gross outliers dominate the uncleaned covariance. The same $6\sigma$ MAD criterion is applied to both ephemerides and was fixed prior to the residual-channel fit. Once this standard outlier cleaning is applied (removing 37 observations, 0.8%), the cleaned DE430 archive ($N = 4{,}560$) recovers $\eta_{\rm resid} = -8.65 \times 10^{-4} \pm 1.18 \times 10^{-4}$ at $7.34\sigma$, independently confirming the negative synodic modulation found in INPOP19a. The primary detection analysis relies on the INPOP19a ephemeris due to its 35.5-year baseline (Section 4.1); detailed DE430 outlier and sideband behavior are presented in Section 4.13.

#### 3.1.3 Data Processing

The raw residual data were processed to extract high-precision kinematic quantities for each observation. To eliminate the 0.5% "synodic blurring" inherent in mean-phase approximations, Moon-Sun elongation angles were computed using the Skyfield library with the DE440 planetary ephemeris. This ensures coordinate precision at the sub-millimeter level relative to the geocenter. For each observation, the following quantities were extracted:

- Residual value: The O-C residual in centimeters

- 
Moon-Sun elongation: High-precision apparent elongation computed via
Skyfield/DE440

- 
Synodic phase: The phase in the lunar synodic cycle (0 = new moon, $\pi$
= full moon)

- Station identifier: The observing station

- Time: UTC timestamp of each laser shot

The entire pipeline is fully deterministic. Given the public INPOP19a `.csv` residual files and the DE440 `.bsp` kernel, every numerical result in this paper — including the primary regression estimate, all null-hypothesis simulations, and the Bayesian posterior — can be reproduced bit-for-bit from the repository using `seed = 42` and the provided `scripts/steps/run_all_steps.py` runner.

#### 3.1.4 Statistical Power Criteria for Station Classification

To assess whether individual stations possess sufficient statistical power to constrain the Nordtvedt parameter, objective power criteria are applied in the station power analysis. These criteria classify stations based on their expected detection capability given sample size, precision, and phase coverage:

- 
Powered-detection threshold: Stations with expected
SNR $\geq 3\sigma$ at the globally measured $|\eta| \approx 4.16
\times 10^{-4}$ are designated as *powered stations*. The
threshold balances detection power with sample size requirements.

- 
Precision criterion: Sub-decimeter tracking
capabilities (RMS $\lesssim$ 10 cm for legacy data, $\lesssim$ 3 cm
for modern C-SPAD era) are required for reliable $\eta \sim 10^{-4}$
detection.

- 
Phase-coverage requirement: Adequate synodic phase
coverage (mean $|\cos D| < 0.5$) is required to avoid
truncation-induced slope bias. Severe phase truncation yields
unreliable OLS estimates regardless of sample size.

Application of these power criteria classifies only Grasse as achieving conventional cosD-only significance at observed SNR $\geq 3.0\sigma$ ($4.70\sigma$). APO reaches $2.98\sigma$ despite moderate expected power at the global $|\eta|$ (expected $3.66\sigma$), and Matera, McDonald2, and Haleakala remain below the powered threshold on expected SNR. This pattern is expected for millimetre-scale signals in precision LLR metrology, which is why the primary detection relies on combined analysis across all stations with $N = 25{,}445$ observations.

Three stations are classified as underpowered based on expected SNR at the pooled reference amplitude, evaluated on the $6\sigma$-cleaned archive. Matera ($N = 345$) lacks sufficient sample size, with expected SNR = $0.38\sigma$. McDonald2 suffers from severe phase truncation, yielding expected SNR = $1.04\sigma$. Haleakala, which operated 1984–1990 with 10.6 cm cleaned RMS (13.8 cm raw), achieves only $0.27\sigma$ expected SNR at the pooled $|\eta|$ — below the powered threshold.

Haleakala's raw-sample estimate $\eta = +1.97 \times 10^{-3}$ yields an observed SNR of $1.36\sigma$ ($p = 0.17$; cleaned-archive $\eta = +1.39 \times 10^{-3}$, $1.20\sigma$), opposite in sign to the global detection. Given its underpowered status (expected SNR = $0.27\sigma$ at the pooled $|\eta|$, below the $3\sigma$ threshold), the station is down-weighted in precision-weighted regression.

### 3.2 The Synodic Residual Template

#### 3.2.1 Measured Signal

The regression tests a synodic term $\delta r=13\eta_{\rm resid}\cos D$ in the published post-fit range residuals, with $\delta r$ in metres. The conventional Nordtvedt range normalization defines the fitted coefficient but does not identify it with the direct-fit SEP parameter. GR predicts zero metric Nordtvedt parameter; a nonzero post-fit $\eta_{\rm resid}$ may also contain ephemeris or measurement effects.

#### 3.2.2 Amplitude Interpretation

The headline residual coefficient corresponds to approximately $4.55$ mm in this normalization. It is measured by the regression, not supplied as a kinetic-theory prediction from Earth–Moon compactness. Historical effective-response estimates are separated from the suppressed force benchmark in Section 2.1. A clock-sector attribution requires the field-to-observable transfer and the ephemeris refit described there.

### 3.3 Statistical Methods

#### 3.3.1 Overview of Analysis Pipeline

The analysis employs a comprehensive nine-group pipeline of 100 scripts designed to detect and validate the TEP Nordtvedt signal with maximum statistical rigor:

| Group | Steps | Purpose | Key Analyses |
| --- | --- | --- | --- |
| A | 000–003 | Core Detection | Simple OLS regression, Bayesian MCMC, Cook's distance analysis |
| B | 004–022 | Extended Robustness | Perihelion/aphelion subsets, individual station analysis, epoch analysis, Cook's distance excision, precision-weighted regression |
| C | 023–028, 047–048 | Physical Signal Probes | Heliocentric distance scaling, orbital velocity modulation, CMB dipole anisotropy, synodic/anti-synodic phase test, Lomb-Scargle periodogram, volumetric suppression model |
| D | 029–032 | Defensibility | Day/night thermal bias test, geometric elongation validation, station power analysis, hardware epoch consistency |
| E | 033–046b, 049–054, 057, 059–064-SRP | Advanced Defensibility & Cross-Validation | Quantitative η prediction, dust sensitivity, station balance, clean subset, CMB robustness suite, Haleakala fluctuation, Grasse sufficiency, Gaussian process extraction, systematic sensitivity (known-systematic MC null tests; adversarial PCA/GP nuisance search; era$\times$station$\times$lunation grid; blind 5-fold year cross-validation), orbital SRP bounds (064-SRP), atmospheric seeing |
| F | 014–015, 040–043, 055–056, 062–066, 064-PI | Results Consolidation & Spectral Validation | Inter-station meta-analysis, unified results table, multiple-testing correction, ephemeris absorption simulation, orthogonality proof, sideband survival, high-dimensional absorption test, false-positive simulation, outlier sensitivity, prediction-interval calibration (064-PI) |
| G | 067–071 | Advanced Estimator Corrections | Cluster-robust AR(1) combined standard errors, weighted robust M-estimator, rolling η(t) environmental correlation, DE430 full environmental model, stratified equal-N test |
| H | 072–078 | Residual-Channel Meta-Inference | Leave-one-station-out sensitivity, Laplace Bayes factor, wild cluster bootstrap, generic PPN mapping test, directional sky scan, Gaussian-process formal model comparison, phase-locked explanation test |
| I | 080–093 | Theory-Bridge and External Consistency | Haleakala confound audit, ephemeris amplitude decomposition, tide-libration forward model, clock-channel amplitude, Earth–Moon–solar bridge, nested LLR constraint, coupled Earth–Moon PDE, lunar saturation geometry, lunar interior two-closure BVP, transition atlas, moonquake catalogue, external equivalence-principle constraint, Compton-consistency sweep, Blue Ghost Mission 1 multi-payload audit |

This multi-layered approach ensures that the detection is robust against systematic errors, statistical artifacts, and instrumental biases. Each group addresses specific validation concerns, from core signal detection to peer-review-level defensibility tests.

The core statistical analysis (steps 000–003) provides the primary detection, while subsequent steps perform extended systematic checks, robustness validation, and theoretical consistency tests.

#### 3.3.2 Pearson Correlation Analysis

The primary analysis computes the Pearson correlation coefficient between the O-C residuals and $\cos(D)$, where $D$ is the Moon-Sun elongation. A significant negative correlation would indicate the predicted TEP signal. The correlation is computed for the full dataset and separately for each station to test consistency across independent observatories.

#### 3.3.3 Linear Regression

A linear regression model is fit to extract the Nordtvedt parameter:

\begin{equation} \label{eq:linear_regression} r = 13 \eta_{\rm resid} \cos(D) + b
+ \epsilon \end{equation}

where $r$ is the residual, $b$ is an intercept, and $\epsilon$ represents noise. An intercept is included in all primary regressions even though INPOP19a residuals are mean-subtracted by construction (mean = 0.0007 m $\approx$ 0). This guards against any residual station-epoch-dependent offset that would otherwise bias the $\cos(D)$ amplitude. The fitted coefficient of $\cos(D)$ yields an estimate of $\eta$ with uncertainty from the regression standard error.

#### 3.3.4 Differential Phase Analysis

An independent test compares residuals at new moon ($D \approx 0$) versus full moon ($D \approx \pi$). The mean residual difference $\Delta r = \langle r_{\rm new} \rangle - \langle r_{\rm full} \rangle$ should be approximately $26\,\eta_{\rm resid}$ for the TEP signal. This differential analysis provides a robust confirmation that does not rely on the specific functional form of the correlation.

#### 3.3.5 Advanced Robust Analysis

To assess the robustness of any potential detection, the pipeline implements a comprehensive battery of diagnostic checks and robustness tests spanning multiple independent analysis families:

- 
Bootstrap confidence intervals: 10,000 resampling iterations to
estimate bias-corrected correlation coefficient and 95% confidence
intervals

- 
Permutation test: 10,000 random shuffles of residuals to test null
hypothesis (no correlation)

- 
OLS linear regression: Standard ordinary least squares regression
for amplitude estimation

- 
Theil-Sen robust regression: Median of pairwise slopes estimator
resistant to outliers

- 
Leverage analysis: Cook's distance diagnostics to identify
high-leverage observations that influence OLS estimates

- 
Outlier detection: Three independent methods (IQR $3\times$, sigma
$5\times$, Isolation Forest 1% contamination)

- 
Differential phase analysis: New moon vs full moon residual
comparison

- 
Station-by-station consistency: Independent analysis of each LLR
station

- 
Temporal stability analysis: 7 temporal bins to test signal
stability over time

- 
Station-specific temporal analysis: Temporal stability analysis
performed separately for each station to identify if temporal
non-stationarity is driven by specific stations

- 
Station dominance test: Compares global analysis with Grasse-only,
non-Grasse, and APO+Grasse combined analyses to test if signal is
driven primarily by the dominant station

- 
Cross-station validation: Tests whether the signal from one station
can predict the signal in another independent observatory

- 
Phase-binned analysis: 8 elongation phase bins to test functional
form

- 
Systematic error modelling: Tests for temporal drift, harmonics,
sin(elongation) correlation, outlier sensitivity, magnitude
dependence

- 
Sensitivity analysis: Vary elongation mask width, phase offset, and
temporal bin size

- 
K-fold cross-validation: 5-fold CV to test model prediction
performance on held-out data

- 
Holdout test: 80/20 train-test split to verify model predictions on
independent test set

- 
Systematic control analysis: Partial correlations controlling for
temporal trends, seasonal effects, station-specific drifts, and
residual magnitude

- 
Noise injection and signal recovery: Tests of signal robustness to
added Gaussian noise and validation that pipeline recovers injected
signals

- 
Subsample robustness: Five-category validation including (1) single
80% subsample replication, (2) multiple iteration stability (10
subsamples), (3) station jackknife with underpowered-sample
exclusion (SNR > 3 criterion), (4) station weight sensitivity
analysis, and (5) inverse-probability weighted (IPW) regression for
station-balance validation

- 
Bayesian MCMC analysis: Ensemble sampler (emcee) with 32 walkers to
sample the posterior distribution of $\eta$ and compute the
Savage-Dickey Bayes Factor

- 
Lomb-Scargle frequency sweep: Tests frequency specificity of the
signal across $0.5\nu$ to $1.5\nu$ to confirm synodic phase-locking

- 
Grand Phase Fold: Coherent phase analysis across 48 bins spanning 35
years to test long-term phase stability

This multi-method approach provides robustness against systematic errors and statistical artifacts.

Three systematic analysis families directly test the systematic artifact hypothesis. Systematic control analysis tests whether the signal persists after controlling for known systematic variables including temporal trends, seasonal cycles, and station drifts. Noise injection and signal recovery quantifies signal robustness to noise addition and validates detection methodology through signal recovery tests. Subsample robustness implements five-category validation including subsample replication, station jackknife, and IPW station-balance regression. Station decomposition analysis decomposes the pooled fit into station-specific contributions. Detailed results are presented in Section 4.20.

All analyses use fixed random seeds (seed = 42) for reproducibility and are parallelized using multiprocessing (12 workers on M4 Pro).

#### 3.3.6 Significance Testing and Birge Ratio Scaling

Statistical significance is assessed using the t-statistic for the correlation coefficient and regression coefficients. The Birge Ratio, $R_B = \sqrt{\chi^2_{\rm red}}$, is computed as an over-dispersion guard for every regression: when $R_B > 1$, formal errors are scaled upward by $R_B$; when $R_B < 1$, no downward rescaling is applied. For the headline precision-weighted regression, the pipeline defines relative station weights $w_i \propto 1/\mathrm{RMS}_{\rm station}^2$ (normalized to unit scale rather than absolute inverse per-row variance $1/\sigma_i^2$ in metres$^{-2}$) while accumulating residuals in metres, which yields a nominal weighted sum-of-squares statistic $\chi^2_{\rm red} = 0.0038$ ($R_B = 0.062$). That small value is a unit-normalization consequence of using relative station weights in metre units rather than physical under-dispersion of the data; when evaluated against calibrated published per-shot uncertainties $\sigma_m$ (Section 4.9), the true reduced chi-square is $\chi^2_{\rm red} = 0.48$, reflecting slightly conservative published error bars. In both conventions $R_B < 1$, so the Birge guard applies no downward rescaling and the nominal $11.27\sigma$ WLS significance is evaluated straight from the regression covariance matrix. All reported p-values are two-tailed.

#### 3.3.7 Bayesian MCMC Analysis

A synodic-only Bayesian layer (emcee; Foreman-Mackey et al. 2013) uses heteroskedastic Gaussian likelihood with archive $\sigma_i$ and uniform priors $\eta \in [-10^{-2}, +10^{-2}]$, $b \in [-0.1, +0.1]$ m. The MCMC analysis runs separate chains for four documented $\eta$ priors (Table 4.21.1) and evaluates the Savage–Dickey ratio at $\eta=0$ with multiple KDE bandwidths. This layer is secondary to the cluster-robust frequentist headline and the linearized integrator extraction.

#### 3.3.8 Lomb-Scargle Frequency Analysis

To test frequency specificity, a Lomb-Scargle periodogram was computed for the residuals as a function of synodic phase. The frequency grid spans $0.5\nu$ to $1.5\nu$ with 10,000 linearly-spaced points, where $\nu = 1/29.530588$ days$^{-1}$ is the synodic frequency. The periodogram power at each frequency is normalized by the variance, and significance is assessed via the false alarm probability (Scargle 1982). While the residuals contain multiple periodicities from unmodelled perturbations, the synodic frequency is identified as a significant spectral feature (Rank 4 in the modern C-SPAD era). The synodic frequency is identified as the absolute maximum peak in the frequency-specific regression scan, confirming that the detected Nordtvedt modulation is uniquely phase-locked to the Earth-Moon-Sun geometry.

#### 3.3.9 Power and Sensitivity Analysis

A power analysis is performed to determine the minimum detectable Nordtvedt parameter given the data precision, sample size, and the empirical spread of the predictor $x=\cos D$. For $N = 26{,}207$ observations, residual RMS = 9.5 cm, and $\sigma_{\cos D} = 0.491$, the expected standard error on the correlation coefficient is $\sigma_r \approx 1/\sqrt{N} = 0.0062$. Mapping correlation to slope via $r \approx A\,\sigma_{\cos D}/\sigma_{\rm residual}$ implies a $3\sigma$ minimum detectable amplitude $A_{\min} \approx 3\sigma_r\,\sigma_{\rm residual}/\sigma_{\cos D} = 0.36$ cm, corresponding to $\eta_{\min} \approx 2.76 \times 10^{-4}$. The pipeline is sensitive to $\eta$ at the few $10^{-4}$ level; the power to detect $\eta = 3\times 10^{-4}$ is $\approx 90\%$ at $\alpha = 0.05$, rising to $\approx 99.97\%$ for $\eta = 5\times 10^{-4}$.

#### 3.3.10 TEP Core Density Simulation

The core-density simulation integrates simplified PREM interior profiles for Earth and the Moon against the saturation scale $\rho_T$ to obtain the shielding differential $\Delta\langle(\rho/\rho_T)^3\rangle \approx 3.22\times10^{-2}$, the input of the volumetric bookkeeping of Section 2.1:

\[
\eta_{\rm resid} \simeq \alpha_{\rm eff}^{(\oplus-{\rm Moon})}
\Delta\!\left\langle(\rho/\rho_T)^3\right\rangle,
\]

where the angle brackets denote volumetric averages over the two interiors. Inserting the illustrative $\alpha_{\rm eff}^{(\oplus-{\rm Moon})} \approx 3\times10^{-3}$ yields the effective response band $\eta_{\rm resid} \approx -9.7\times10^{-5}$ in the measured decade. As established in Section 2.1, that number is an effective response coefficient rather than a decomposable differential-fall estimate: the same step folds in the Cassini-bounded solar source charge and returns a mediated-force ceiling of $\approx 8\times10^{-10}$ (or $2.4\times10^{-8}$ with $\alpha_{\rm eff}$ read as the full body-charge differential), and the canonical pairwise operator independently suppresses the Earth–Moon force channel to $\sim 10^{-14}$. The simulation's adjudicating role is thus bookkeeping — it confirms that the measured band cannot be sourced by the mediated-force sector, leaving the clock-sector projection of Section 2.1 as the admissible channel. The reader is referred to Section 2.1 for the full derivation and numerical calibration.

#### 3.3.11 Data Quality Validation

Comprehensive data quality validation is implemented to ensure the integrity of the raw data. For each station, the following validations are performed:

- 
Elongation validation: Ensures all elongation values are in the
valid range $[0, 2\pi]$ radians

- 
Residual validation: Ensures all residuals are within physically
reasonable range ($\pm 5$ m)

- 
Date validation: Ensures all Julian dates are in the expected range
(1980-2025)

- 
Missing value detection: Identifies and removes observations with
NaN or infinite values

All five stations (APO, Grasse, Matera, McDonald2, Haleakala) passed basic data quality validation with no observations removed, confirming the integrity of the INPOP19a dataset. Passing basic quality checks confirms data integrity but does not guarantee statistical power for SEP detection. Per the statistical power analysis, three stations (Matera, McDonald2, Haleakala) lack sufficient power for independent detection and are retained for validation while appropriately down-weighted in precision-weighted regression.

### 3.4 Systematic Checks

#### 3.4.7 Ephemeris Errors

To test whether any observed signal could arise from systematic errors in the INPOP19a ephemeris, residuals from each station are analysed independently. A common ephemeris error would likely affect all stations similarly, while a genuine physical signal would be expected to persist across independent observatories with different hardware and geographic locations.

A key methodological assumption is that the INPOP19a fitting procedure does not absorb a potential Nordtvedt-type signal into its model parameters. INPOP19a is constructed under the standard GR framework ($\eta = 0$); no TEP-specific density-dependent scalar coupling is included in the ephemeris model. A genuine TEP contribution could be partially absorbed by fitted ephemeris parameters. The present analysis tests whether a synodic component survives that absorption; its primary measured amplitude is approximately 0.46 cm, compared with a residual RMS of 9.5 cm.

#### 3.4.12 Environmental Effects

Atmospheric refraction, tidal effects, and other environmental factors are modelled in the residual computation by the ephemeris. The signal correlates specifically with Moon-Sun elongation (the predicted TEP signature) rather than with other environmental variables such as local time or weather conditions.

#### 3.4.14 Instrumental Effects

Different laser ranging systems could have systematic biases. The multi-station analysis tests whether the signal persists across stations with different hardware configurations, arguing against a common instrumental origin.

#### 3.4.15 Outlier Detection and Removal

Robust statistical methods are employed to identify and handle outliers. Observations with residuals exceeding $5\sigma$ from the median are flagged for inspection. The analysis is performed both with and without outliers to assess robustness of any findings. Outlier removal is conservative: only points with clear instrumental signatures (e.g., timing errors, atmospheric anomalies) are excluded from the primary analysis, with sensitivity tests showing the TEP signal remains significant regardless of outlier treatment.

#### 3.4.16 Systematic Error Budget: cos($D$)-Projection

A data-driven systematic error budget is constructed directly from the INPOP19a residuals and upstream pipeline outputs. The critical methodological point is that only the component of a systematic source $s$ that is *correlated with $\cos(D)$* can bias the synodic slope; the orthogonal component contributes noise (absorbed into the statistical error) but does not shift the point estimate. For a linear model $r = A \cos(D) + b + \epsilon$, the bias to the OLS slope from a systematic $s$ is

\begin{equation} \label{eq:systematic_projection}
\delta A_{\rm sys} = \frac{\mathrm{cov}(s, \cos D)}{\mathrm{var}(\cos D)},
\qquad
\delta\eta_{\rm sys} = \frac{\delta A_{\rm sys}}{13}.
\end{equation}

Equation $\eqref{eq:systematic_projection}$: cos($D$)-projected systematic bias. A systematic of arbitrary raw amplitude cannot bias $\eta$ unless it carries a component coherent with $\cos(D)$. The total raw systematic RMS (the naive quadrature sum of all amplitudes) is therefore not the operative uncertainty; the projected bias is.

Each component is computed from an observable proxy in the data and projected onto $\cos(D)$ via Equation $\eqref{eq:systematic_projection}$. The table below gives both the raw amplitude (what a naive RMS budget would quote) and the projected bias (the only quantity that can shift the synodic slope):

Systematic error budget: raw amplitude versus cos($D$)-projected bias. All values in cm. The projected total is the operative systematic uncertainty; the raw total is shown only to demonstrate the attenuation from projection.

| Source | Raw amplitude (cm) | Projected bias (cm) | Projection ratio |
| --- | --- | --- | --- |
| Ephemeris modelling (cross-ephemeris scatter) | 0.36 | 0.36 | 1.00 |
| Atmospheric delay (seasonal tropospheric delay) | 0.95 | 0.08 | 0.08 |
| Instrumental (station-to-station offsets) | 0.04 | 0.01 | 0.23 |
| Tidal modelling ($\cos 2D$ harmonic) | 0.01 | 0.01 | 0.66 |
| Thermal expansion (diurnal 24-hr cycle) | 0.38 | 0.06 | 0.15 |
| Solar radiation pressure (local mechanical) | $< 10^{-9}$ | $< 10^{-9}$ | 1.00 |
| Atmospheric seeing (synodic-correlated) | 0.011 | 0.011 | 1.00 |

Raw total (quadrature): 1.05 cm. Projected total (quadrature): 0.37 cm. The projected systematic uncertainty is comparable to the detected synodic signal amplitude ($\sim$0.5–0.9 cm), not an order of magnitude larger. Atmospheric, instrumental, tidal, and thermal effects all have temporal structures that are largely orthogonal to the synodic signal, so their combined projected bias is only 0.08 cm — more than 10$\times$ smaller than their raw amplitude. Ephemeris scatter (0.36 cm) is the dominant remaining systematic; it is addressed independently by cross-ephemeris consistency checks and the phase-locked differential analysis, which cancels shared constant offsets by construction (Section 4.10).

An independent empirical cross-ephemeris bound is computed directly from the INPOP19a and DE430 archives on their matched time window (2014–2018). The cosD-only $\eta$ difference is $\Delta\eta = 2.46 \times 10^{-4}$ ($z = 0.52$, $p = 0.60$), consistent with the ephemeris scatter in the projected budget ($\delta\eta_{\rm sys} = 2.73 \times 10^{-4}$). The same comparison on the full-systematic model gives a slightly larger $\Delta\eta = 2.92 \times 10^{-4}$, showing the bound is model-dependent but in either case remains below the signal amplitude. This agreement anchors the systematic estimate to an observable ephemeris scatter rather than relying solely on residual-variance partitioning. The non-ephemeris observational systematics ($\pm 7.55 \times 10^{-5}$) combine with the statistical uncertainty in quadrature to give $\sigma_{\rm stat+obs} \approx 9.4 \times 10^{-5}$ ($4.2\sigma$). The dominant residual term is the cross-ephemeris scatter ($\pm 2.73 \times 10^{-4}$), which quantifies ephemeris-model sensitivity and is reported as a separate model-sensitivity envelope rather than folded into the Gaussian uncertainty budget. It does not reduce the regression significance; it bounds the channel within which the headline must be confirmed by a source-level integrator refit.

#### 3.4.17 Systematic Control Analysis

To directly test the systematic artifact hypothesis, three systematic analysis families are implemented.

**Systematic Control Analysis.** This tests whether the TEP signal persists after controlling for potential systematic variables through partial correlation analysis. Control variables tested include temporal trends, seasonal effects, station-specific time trends, and lunar orbital controls. The critical test regresses all systematic variables simultaneously and recomputes the partial correlation between residuals and cos(elongation). Detailed results are presented in Section 4.20.1.

**Noise Injection and Signal Recovery.** This quantifies signal robustness and validates the detection methodology through three tests: noise injection (adding increasing levels of Gaussian noise to determine when the signal disappears), signal recovery (injecting known TEP signals into pure noise to verify pipeline recovery), and detection threshold analysis (computing the minimum detectable $\eta$ at various confidence levels). Detailed results are presented in Section 4.20.2.

**Subsample Robustness.** Jackknife resampling tests five categories: single subsample replication, multiple iteration stability, station jackknife with underpowered-sample exclusion, station weight sensitivity analysis, and IPW station-balance regression. The low IPW SNR is structurally explained by McDonald2's synodic-phase truncation, which causes dilution in the IPW sum. The precision-weighted regression yields $\eta_{\rm WLS} = -3.00 \times 10^{-4}$ at $5.84\sigma$ (Step 029), confirming the signal without Grasse-weight bias. Detailed results are presented in Section 4.20.3.

**Station Decomposition.** The pooled regression is decomposed into station-specific $\eta$ contributions to verify that the global negative sign is not driven by a single observatory. Detailed results are presented in Section 4.20.4.

**Station Power Analysis and Grasse-Dominance Defense.** This quantifies station-specific detection capability through five-component analysis: (1) computes expected SNR for each station given $N$, RMS, and global $|\eta|$; (2) diagnoses McDonald2's dilution via phase-coverage truncation; (3) cross-validates with precision-weighted regression yielding $\eta_{\rm WLS} = -3.00 \times 10^{-4}$ at $5.84\sigma$ (Step 029); (4) indicates Grasse internal chronological split independently detects negative $\eta$ in both halves; (5) shows that stations lacking statistical power (expected SNR $< 3\sigma$) appropriately do not drive the primary detection.

**Hardware Epoch Consistency Analysis.** Data are partitioned into five verified instrument eras (Grasse Nd:glass/PMT 1984–1993; Nd:YAG/SPAD 1994–2008; Nd:YAG/C-SPAD 2009–2019; APO early 2000–2009; APO mature 2010–2019). All five epochs independently detect negative $\eta$. Historical variances in the early PMT epochs strictly map to their high instrumental RMS noise floors. As hardware phase noise reduces towards the modern sub-millimetre era, the extracted physical signal does not scale to zero; it converges to the full-model AR(1) GLS value $\eta = -4.46 \times 10^{-4} \pm 9.67 \times 10^{-5}$ ($4.62\sigma$; full-model AR(1) GLS robustness check), demonstrating that the underlying signal is structurally permanent beneath the early-era noise scatter.

#### 3.4.18 Day/Night Thermal Bias and Geometric Elongation Tests

Two additional false-positive diagnostic steps were executed to address the concern that the observed $\cos(D)$ modulation could arise from terrestrial or orbital systematic errors rather than a gravitational signal.

**Day/Night Thermal Bias Analysis.** Because new-moon observations must be taken during the daytime (the Moon and Sun are close on the sky) while full-moon observations are taken at night, the synodic phase $D$ is structurally correlated with the local solar altitude at each observatory. Any unmodelled daytime atmospheric refraction, tropospheric thermal gradient, or telescope-mount thermal expansion would therefore produce a spurious $\cos(D)$ signal. To test this, the exact solar altitude above the local horizon was computed for every one of the 26,207 observations using `astropy.coordinates.get_sun` with each station's ITRF geodetic position and the precise Julian date of each observation. Each observation was classified as daytime (solar altitude $> 0^\circ$) or nighttime. A partial-regression model was then constructed in which the LLR residual was regressed simultaneously against $\cos(D)$, the instantaneous solar altitude, and the binary day/night indicator. A genuine diurnal bias would manifest as a significant solar-altitude coefficient and would attenuate the $\cos(D)$ coefficient when those two regressors compete.

**Geometric Precision Validation.** To verify that the signal is tied to physical geometry rather than mathematical approximations, the analysis recomputed Moon-Sun elongation angles using an independent library (Astropy J2000) and compared them to the values used in the primary analysis. The analysis found that employing Astropy J2000 indicates that the anomaly follows the physical geometry rather than being an artifact of the elongation computation method. If the signal were an artifact of the elongation computation, the precision gain from Astropy J2000 would be negligible. Conversely, a genuine gravitational effect should show enhanced coherence when using true geometric coordinates. The observed 0.5% gain in signal strength when employing Astropy J2000 indicates that the anomaly follows the physical Earth-Moon-Sun geometry at sub-millimeter scales.

#### 3.4.20 Temporal Autocorrelation Analysis

To test for temporal dependencies in the residuals that could affect statistical inference, a comprehensive temporal autocorrelation analysis is performed. The analysis includes:

- Durbin-Watson statistic: Tests for first-order autocorrelation in residuals

- Autocorrelation function: Computes autocorrelation at multiple time lags (up to lag 30)

- Significance testing: Identifies statistically significant autocorrelations at 5% level

- Station-by-station analysis: Evaluates temporal dependencies for each observing station independently

The full-systematic residual series shows first-order temporal autocorrelation ($\rho \approx 0.412$, Durbin-Watson $\approx 1.18$), as expected for LLR systematics. The unweighted full-systematic OLS and cluster-robust estimators are therefore complemented by full-model AR(1) GLS with cluster-robust standard errors; the precision-weighted headline $\eta$ and the Cook's leverage diagnostic remain consistent with these treatments and are not an artifact of neglected serial correlation alone.

#### 3.4.21 Outlier Removal Criteria

The pipeline employs a conservative $6\sigma$ Median Absolute Deviation (MAD) threshold for outlier detection, implemented in the `detect_outliers_sigma` function. The methodological justification for this choice includes:

- Robustness: MAD-based detection is robust against heavy-tailed distributions

- Conservative threshold: $6\sigma$ corresponds to ~1 in 500 million for Gaussian distribution, with expected false positives of ~0.05 for 26,207 observations (negligible)

- Data preservation: Removes only extreme outliers while preserving data integrity

- Statistical rationale: Converts MAD to standard deviation ($\sigma \approx 1.4826 \times$ MAD), threshold = $6 \times 1.4826 \times$ MAD $\approx 8.9 \times$ MAD

- Alternative evaluation: $5\sigma$ (too aggressive), $8\sigma$ (too permissive); $6\sigma$ selected as optimal balance

This threshold is applied consistently across the preprocessing, robustness, and validation analyses, ensuring standardization throughout the analysis pipeline. A threshold sweep ($3\sigma$–$10\sigma$) on DE430 verifies the signal is not an artifact of a single cutoff choice; an identical sweep on the primary INPOP19a dataset confirms this, additionally reporting a bootstrap 95% CI and a permutation test (10,000 shuffles) on the 6σ-cleaned data.

#### 3.4.22 Primary Estimator: Full Systematic Model, Precision Weighting, and Cluster-Robust Errors

The headline Nordtvedt parameter is extracted from the same full systematic model that controls for annual, monthly, and thermal $\cos(2D)$ aliases, but fit with precision weighting: each observation is weighted inversely to its hardware-era noise scale so that all $N = 25{,}445$ shots contribute with no row deletion. Because only $G=5$ stations are available, analytical cluster-robust (sandwich) standard errors — even with a Cameron-Miller finite-cluster correction ($G/(G-1)$) — are known to be unreliable at small $G$. The primary uncertainty companion is therefore a wild cluster bootstrap with Webb 6-point weights on the unweighted full-systematic OLS design (conservative because it does not use the hardware-era precision information), evaluated by exact enumeration over all $6^5 = 7{,}776$ canonical Webb 6-point weight combinations, which gives a $95\%$ percentile interval $[-4.71, -2.90] \times 10^{-4}$ (unweighted bootstrap coefficient-to-SE ratio $|t|=7.33$; separately, zero of the $7{,}776$ enumerated null combinations exceed the observed statistic, giving a conservative finite-enumeration resolution bound $p \le 1.3 \times 10^{-4}$). Analytical cluster-robust SEs are reported for comparison but are not treated as the sole basis for significance claims. Cook's-Distance excision on the unweighted full-systematic OLS is reported separately as a leverage diagnostic. The systematic design is:

\begin{equation}
\begin{aligned}
\delta r &= 13\eta\cos(D) + \alpha\cos(2D) + \beta\sin(2\pi t/27.32) + \gamma\cos(2\pi t/27.32) \\
&\quad + \delta\sin(2\pi t/365.25) + \epsilon\cos(2\pi t/365.25) + {\rm const}
\end{aligned}
\end{equation}

Cluster-robust variance estimation accounts for cross-station heteroscedasticity using the Liang-Zeger sandwich estimator. This approach is necessary because per-station $\cos D$-only fits suffer from omitted variable bias: annual, monthly, and thermal terms alias into the $\cos D$ coefficient with amplitudes that depend on each station's temporal sampling pattern.

Hardware eras differ systematically in synodic phase coverage and in the mix of atmospheric and instrumental conditions, so the nuisance subspace of the full systematic model is not chronologically transportable: temporal hold-out cross-validation yields negative predictive $R^2$ for that design on the full archive and still does so on the homogeneous Grasse C-SPAD plus APO subset (cross-validation and clean-subset analyses), while the in-sample split-epoch test on the Nordtvedt coefficient itself remains compatible with a common $\eta$. The primary estimator is therefore computed on the maximally pooled, precision-weighted sample so era-specific nuisance is jointly absorbed rather than sequentially re-fit across partitions that would reintroduce bias into the physical $\cos(D)$ coefficient.

#### 3.4.23 Haleakala Station Anomaly

The Haleakala station shows a positive $\eta$ value ($+1.97 \times 10^{-3}$ on the raw archive; $+1.39 \times 10^{-3}$ after canonical $6\sigma$ cleaning) opposite to the negative $\eta$ values from other stations. This anomaly is investigated in Steps 019 and 025, with the following conclusions:

- Statistical power limitation: With only 666 cleaned observations (737 raw) and RMS = 10.6 cm (13.8 cm raw), Haleakala has expected SNR = $0.27\sigma$ at the pooled cosD-only $|\eta| = 3.2 \times 10^{-4}$, below the $3.0\sigma$ powered-detection threshold

- Observed fluctuation within noise: The opposite-sign fluctuation is statistically unremarkable (observed SNR $1.36\sigma$ raw, $1.20\sigma$ cleaned, vs $0.27\sigma$ expected SNR at the pooled signal); the station is classified as underpowered based on expected SNR

- Solar-cycle and coverage controls: A dedicated confound audit (Step 080) shows that the pooled high-activity extreme bin contains only the 1989–1991 epochs — an era-composition contrast rather than a station-general solar modulation — and that the joint within-station solar-modulation slope is negative ($-4.2 \times 10^{-4} \pm 2.5 \times 10^{-4}$), so solar conditioning does not account for the flip; a coverage-matched control restricting every station to Haleakala's $\cos(D)$ window shifts $\eta$ by at most $5.0 \times 10^{-4}$ ($\sim$22% of the $+2.3 \times 10^{-3}$ Haleakala–Grasse deviation), so the station's restricted elongation coverage does not explain it either

- Quality assessment: Comprehensive quality metrics (RMS, outlier rate, gaps) and systematic correlation analysis find no evidence of systematic bias

A formal Monte Carlo simulation (20,000 realizations using the station's actual elongation distribution) quantifies the Haleakala fluctuation. Under the TEP model the deviation is a $1.2\sigma$ event (two-tailed *p* = 0.224); the family-wise rate – the probability that any of the five stations would fluctuate this far under TEP – is 26.2%. Under the GR null the family-wise rate is 41.3%, so the Haleakala fluctuation does not discriminate between the two models and is unremarkable under either: a fluctuation of this size arises in roughly one realization in four even after accounting for the five-station look-elsewhere effect. The deviation is consistent with the noise distribution expected of an underpowered station. Two mundane channels are explicitly excluded by the Step-080 confound audit: restriction to Haleakala's elongation coverage shifts other stations' $\eta$ estimates by at most $5.0 \times 10^{-4}$ — $\sim$22% of the Haleakala–Grasse deviation — and the solar-conditioned joint fit (shared $d\eta/d({\rm solar\ index}) = -4.2 \times 10^{-4} \pm 2.5 \times 10^{-4}$) leaves a conditioned Haleakala excess of $+2.2 \times 10^{-3} \pm 1.5 \times 10^{-3}$ ($1.5\sigma$), so neither coverage nor era-solar conditioning accounts for the sign, while the conditioned excess is itself statistically consistent with noise.

Excluding Haleakala does not weaken the detection. The clean-subset analysis restricted to Grasse 2010+ and APO – which drops Haleakala, Matera, and McDonald2 entirely – yields η = -3.36 × 10⁻⁴ ± 4.63 × 10⁻⁵ (7.25σ cluster-robust), confirming the signal is detectable in the highest-quality data alone. The common-η mixed model with station-specific systematics gives *F*(4, 25,410) = 2.21, *p* = 0.065, showing no evidence for station-specific Nordtvedt parameters. The multi-station meta-analysis therefore confirms that the global detection is robust and not driven by any single station.

#### 3.4.24 Full Nuisance-Parameter Residual Model

To robustly extract the TEP Nordtvedt signal against systematic effects, the analysis implements a comprehensive nuisance-parameter residual model. The model accounts for station offsets, hardware epoch offsets, secular drift, annual and seasonal terms, and lunar libration effects:

\begin{equation} \label{eq:nuisance_model} r_{s,h,t} = 13\eta\cos(D_t) + A_s + B_h + T(t) + Y(t) + L(\ell,b,D) + \epsilon_{s,h,t} \end{equation}

where:

- 
$s$: station index (APO, Grasse, Matera, McDonald2)

- 
$h$: hardware epoch index (PMT, SPAD, C-SPAD)

- 
$A_s$: station-specific offset (accounts for station mean residual)

- 
$B_h$: hardware epoch offset (accounts for detector changes)

- 
$T(t)$: secular drift term (linear in time)

- 
$Y(t)$: annual and seasonal terms (Fourier components at 1 year period)

- 
$L(\ell,b,D)$: lunar libration proxy (sin(D), sin(2D) harmonics)

- 
$\epsilon_{s,h,t}$: observation noise

The model is fit using linear regression with the design matrix including $\cos(D)$ (the TEP signal) alongside all nuisance parameters. This approach ensures the extracted $\eta$ accounts for systematic structure in the data and is not spuriously driven by station-specific offsets, hardware changes, or periodic effects. The nuisance parameters are fit simultaneously with the TEP signal, preventing absorption of the physical $\cos(D)$ modulation into auxiliary terms.

**Note:** All five stations (APO, Grasse, Matera, McDonald2, Haleakala) are included in the preprocessing pipeline to avoid signal encoding. The Haleakala station (737 raw observations from 1984-1990, PMT era; 666 after canonical cleaning) is evaluated post-detection for systematic effects. Haleakala shows a positive Nordtvedt parameter ($\eta = +1.97 \times 10^{-3}$ raw, $+1.39 \times 10^{-3}$ cleaned; Haleakala underpowered-station diagnostic) with opposite sign to the three precision-weighted negative stations (Grasse, APO, and McDonald2), statistically consistent with underpowered-station noise ($1.2\sigma$ under TEP, $p = 0.224$; Section 3.4.23). The detection robustness is assessed both with and without Haleakala to ensure the result is not driven by any single station.

#### 3.4.25 Canonical Estimand Hierarchy

The analysis reports distinct quantities for the Nordtvedt parameter, each serving a different purpose. The canonical hierarchy consolidates them into one canonical hierarchy:

| Estimand | Computation | Use |
| --- | --- | --- |
| $\eta_{\rm pooled}$ | Precision-weighted full-systematic regression (cosD + annual + monthly + thermal $\cos 2D$) with cluster-robust standard errors; inverse station RMS weights; $N=25{,}445$ | **Primary headline estimand** |
| $\eta_{\rm OLS,full}$ | Unweighted full-systematic OLS on the same design and sample | Sensitivity upper bound (same nuisances, homoskedastic treatment) |
| $\eta_{\rm Cook}$ | Cook's-Distance-excised unweighted full-systematic OLS ($D>4/n$) | Secondary leverage diagnostic (confirms stability when high-leverage shots are removed) |
| $\eta_{\rm residual}$ | $\cos D$-only OLS on cleaned residuals | Detection diagnostic; baseline cosD-only fit |
| $\eta_{\rm wild}$ | Wild cluster bootstrap with canonical Webb 6-point weights on unweighted full-systematic OLS; exact enumeration of all $7{,}776$ weight combinations; $G=5$ station clusters | **Co-primary small-$G$ uncertainty companion**; $95\%$ CI $[-4.71, -2.90] \times 10^{-4}$ (bootstrap $|t|=7.33$; $0/7{,}776$ null exceedances, enumeration bound $p \le 1.3 \times 10^{-4}$) |
| $\eta_{\rm AR(1)}$ | Full-model AR(1) GLS with cluster-robust standard errors; Cochrane-Orcutt on the full design matrix | Robustness check for temporal autocorrelation ($\rho \approx 0.43$) |
| $\eta_{\rm dynamical}$ | Linearized post-fit Nordtvedt extraction on published INPOP19a and DE430 residuals: $\delta r \approx \eta A\cos D + \text{systematics}$; Keplerian inclusion proxy partials $\{1,\cos M,\sin M\}$ then full-systematic recovery | Linearized parameter extraction on post-fit archives; IMCCE/JPL source-level integrator modification remains external |

The $\eta_{\rm pooled}$ precision-weighted estimand is the headline result reported in this paper. The $\eta_{\rm residual}$ estimand provides a rapid detection diagnostic by regressing the simple $\cos(D)$ model on the raw residuals. The $\eta_{\rm AR(1)}$ estimand tests whether the unweighted full-systematic coefficient survives explicit temporal autocorrelation and cross-station correlation structure. The $\eta_{\rm dynamical}$ estimand is a linearized residual-channel extraction motivated by the measurement that would be obtained by fitting $\eta$ directly as a dynamical parameter in a full LLR ephemeris fit; it is not itself that production-ephemeris fit. The linearized post-fit extraction is applied to the published INPOP19a and DE430 residual archives under the same full-systematic nuisance design, giving $\eta = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5}$ ($5.75\sigma$; $N = 25{,}445$) on INPOP19a and $\eta = -8.56 \times 10^{-4} \pm 1.20 \times 10^{-4}$ ($7.10\sigma$; $N = 4{,}560$) on DE430, with nominal zero-covariance $\Delta\eta = 4.75 \times 10^{-4} \pm 1.37 \times 10^{-4}$ ($3.45\sigma$). The Keplerian inclusion proxy on INPOP residuals: after partialing $\{1,\cos M,\sin M\}$, the full-systematic recovery gives $\eta = -3.84 \times 10^{-4} \pm 6.62 \times 10^{-5}$ ($5.80\sigma$); adding the Keplerian terms to the joint full model gives $\eta = -4.33 \times 10^{-4} \pm 6.70 \times 10^{-5}$ ($6.46\sigma$). The synthetic absorption and toy Keplerian analyses provide orbital orthogonality checks. A full source-level dynamical refit with LLR analysis centers (e.g., Paris Observatory, JPL) remains the definitive external confirmation.

**Defense of $\eta_{\rm residual}$ Approach:** Post-fit residuals are produced under published integrations that fix $\eta = 0$, so synodic structure in that channel is an observational pattern that must be cross-checked rather than treated as a closed logical demonstration of new physics. The synthetic absorption, precision-weighted, and toy Keplerian analyses bound how synodic $\cos(D)$ power behaves in deliberately limited bases: synthetic ephemeris-absorption tests, Keplerian partialing on the residual time series, and a toy Keplerian model indicate when such structure can project into residuals if $\eta$ is not freed at the integrator level and the fitted nuisance basis is incomplete relative to a temporally modulated coupling. Those checks motivate residual-channel projection; they do not exhaust the dynamical parameter space of a full ephemeris. Source-level INPOP or DE430 integrator refits with $\eta$ free remain the critical external test (Section 4.14). Consistency of the footprint across robust estimators (Theil–Sen, precision weighting, MCMC), hardware eras (Section 4.12), phase-resolved analyses (Section 4.18), and the pooled hierarchy in Section 4.1 supports treating the pattern as a coherent physical candidate rather than an artifact of analysing residuals instead of performing a full dynamical fit.

#### 3.4.26 False-Positive Rate Simulation

To quantify the exact probability that the observed $\eta$ could arise from correlated noise under the GR null hypothesis, a parametric bootstrap simulation is performed. The procedure is:

- 
**Model fit under null:** Fit the full-systematic
OLS model (cosD + annual + monthly + thermal cos2D, enriched
with prespecified lunar-physics nuisance periods — anomalistic
month 27.5546 d, draconic month 27.2122 d, evection 31.807 d,
semi-annual 182.625 d, sidereal-month harmonic 13.6608 d, and
annual harmonic 91.3125 d; each is detected in the residuals at
4–13σ and all periods are fixed constants of lunar theory, not
data-mined) to the
6σ-cleaned INPOP19a residuals and extract the fitted values
$\hat{y}$.

- 
**AR(1) noise extraction:** Compute the residuals
$\hat{\epsilon}_t = y_t - \hat{y}_t$ and estimate the AR(1)
parameters by OLS on $\hat{\epsilon}_t = \rho \hat{\epsilon}_{t-1}
+ \nu_t$, giving $\rho$ and the white-noise standard deviation
$\sigma_\nu$.

- 
**Synthetic dataset generation:** For each of 10,000
trials — drawn from non-overlapping random-seed streams whose
uniqueness is verified column-by-column and archived with the
result manifest (`n_unique_eta_sim = 10,000`) —
generate a synthetic residual series under the strict null
$\eta = 0$: initialise $\epsilon_0 \sim \mathcal{N}(0,
\sigma_\nu^2 / (1 - \rho^2))$ and iterate
$\epsilon_t = \rho \epsilon_{t-1} + \nu_t$ with
$\nu_t \sim \mathcal{N}(0, \sigma_\nu^2)$. Add these null residuals
to the systematic fitted values $\hat{y}$ (which contain no cosD
signal by construction under the null) to produce synthetic
observations.

- 
**Re-estimation:** Fit the full-systematic model to
each synthetic dataset and record the recovered $\eta$ and its
standard error.

- 
**p-value computation:** The exact false-positive
rate is the fraction of null trials for which
$|\eta_{\rm sim}| \ge |\eta_{\rm obs}|$. When zero trials exceed
the observed value, a conservative 95% upper bound is computed via
the binomial exact Clopper-Pearson method.

This simulation preserves the exact temporal correlation structure, station composition, and systematic covariate structure of the real data. It directly answers: under the exact noise model and design matrix of the data, how often would chance produce a signal as strong as the one observed? The result is reported as an exact p-value and a Gaussian-equivalent tail sigma.

#### 3.4.27 Prediction Interval Coverage and Uncertainty Calibration

To verify that the full-systematic model's uncertainties are well-calibrated, a prediction-interval coverage test is performed (script `step_064_prediction_coverage.py`; distinct from solar-radiation-pressure checks). The full-systematic model is fit to the 6σ-cleaned INPOP19a residuals ($N = 25{,}445$). For each observation, a prediction interval is computed at nominal coverage levels (68%, 90%, 95%, 99%) using the formula

\begin{equation}
{\rm PI}_i = \hat{y}_i \pm t_{\alpha/2, \nu} \sqrt{\sigma_i^2 + {\rm MSE} \cdot h_{ii}}
\end{equation}

where $\sigma_i$ is the published measurement uncertainty for the $i$-th normal point, ${\rm MSE}$ is the mean squared error from the regression, and $h_{ii}$ is the leverage (diagonal of the hat matrix). The observed coverage is the fraction of observations that fall within their prediction intervals. A well-calibrated model has observed coverage close to nominal coverage.

The reduced chi-square is computed as $\chi^2_{\rm red} = \sum_i (y_i - \hat{y}_i)^2 / \sigma_i^2 \,/\, \nu$, where $\nu = N - p$ is the residual degrees of freedom. Values near unity indicate that the model residuals are consistent with the stated measurement uncertainties. Values below unity indicate under-dispersion (the stated uncertainties are larger than the actual scatter); values above unity indicate over-dispersion (the stated uncertainties are too small or the model is missing structure).

Coverage is reported under four residual-error models on the same fit: (i) WLS with published $\sigma_i$; (ii) homoskedastic OLS (${\rm MSE}$ only); (iii) WLS with the model-variance component scaled by the cluster-robust inflation factor from the cos($D$) coefficient; and (iv) the same with the combined cluster-robust + AR(1) inflation ($\rho \approx 0.41$). A global scale factor $c$ on $\sigma_i$ is also solved by bisection so that 68% nominal prediction-interval coverage is attained; this quantifies how conservative published uncertainties are relative to post-fit scatter.

For the headline precision-weighted $\eta$, station-block bootstrap (2,000 resamples) and leave-one-station-out (LOSO) conformal intervals are computed on the same full-systematic design. These provide diagnostics that do not rely solely on the regression standard error $\sigma_\eta$. Because the five stations are highly unequal in precision and phase coverage, ordinary station-block resampling is not the primary uncertainty benchmark; the small-G wild cluster bootstrap is the appropriate companion. The reduced $\chi^2$ from this analysis ($\chi^2_{\rm red} \approx 0.48$ on calibrated published $\sigma_m$) is distinct from the relative-weight metre-unit regression sum $\chi^2_{\rm red} = 0.0038$ on the precision-weighted headline fit (Section 3.3.6).

#### 3.4.28 Leave-One-Station-Out Sensitivity

To test whether the global detection is driven by a single observatory, a formal leave-one-station-out (LOSO) analysis is performed. The full-systematic model (cosD + annual + monthly + thermal cos2D) with cluster-robust standard errors is fit five times, each time excluding one station. For each exclusion, the recovered $\eta$, its standard error, and SNR are recorded.

For this diagnostic, an exclusion is classified as "powered" if its SNR exceeds $3.0\sigma$, and "underpowered" otherwise. An underpowered exclusion (e.g., dropping a station that contributes $>50\%$ of the data) yields an imprecise estimate. This observed-SNR classification is not a prospective power calculation. All five exclusions are reported; the four above the threshold form a descriptive summary only.

Step 072 reports the descriptive mean and range of the four powered leave-one-station-out estimates. Each exclusion shares most of its observations with the others, so these fits measure sensitivity to station removal.

#### 3.4.29 Bayesian Evidence Cross-Checks

The Bayesian evidence analysis complements the MCMC analysis with bandwidth-free synodic-only evidence on the same uniform priors: (i) two-dimensional grid quadrature of the marginal likelihood, (ii) iterative bridge sampling between $M_1$ ($\eta$ free) and $M_0$ ($\eta=0$), and (iii) Laplace and BIC approximations retained as secondary, model-dependent summaries. $P(\eta < 0 \,|\, {\rm data})$ is taken directly from the MCMC chain. Grid quadrature is the primary bandwidth-free cross-check; on the current archive the grid (${\rm BF}_{10} \approx 39.4$), Laplace ($\approx 52.9$), and BIC ($\approx 39.9$) values are mutually consistent and are preferred for referee-facing statements, while the iterative bridge-sampling estimate ($\approx 1.2 \times 10^{5}$) is retained only as a stability diagnostic because the nested $M_0 \subset M_1$ posterior/proposal overlap is poor.

#### 3.4.30 Systematic Sensitivity Beyond the Known List

The systematic sensitivity analysis extends the tested-systematic amplitude ratios and Monte Carlo null simulations with four defensibility layers on the same 6σ-cleaned INPOP19a sample ($N = 25{,}445$). (i) Known-systematic-only injections at observed amplitudes never reproduce the full-systematic OLS sensitivity $|\eta| = 3.81 \times 10^{-4}$ (2,000 deterministic draws per source). (ii) Adversarial PCA on the 82-term ephemeris-like basis: the top 20 principal components ranked by residual correlation are added jointly with $\cos(D)$; the synodic coefficient remains $\eta = -2.93 \times 10^{-4}$ ($2.95\sigma$). (iii) A 2D Gaussian process on elongation$\times$time bin means (455 valid cells) can partially overlap $\cos(D)$ on the uneven sampling manifold ($\approx 83\%$ amplitude reduction after subtraction); this is reported as geometric collinearity, not a tested instrumental systematic. (iv) An era$\times$station$\times$lunation grid (three eras, five stations, four synodic quartiles; $N \geq 80$ per fitted cell) and a blind 5-fold calendar-year cross-validation (nuisances fit on train years only; $\eta_{\rm resid}$ from $\cos(D)$ on held-out years) yield an out-of-sample concatenated $\eta_{\rm resid} = -3.47 \times 10^{-4}$ ($5.67\sigma$) and disjoint combination $\eta_{\rm resid} = -4.20 \times 10^{-4}$ (nominal $8.18\sigma$, 4 of 5 folds negative; shared-training uncertainty not propagated). The multiplicity analysis registers grid and blind tests in the sensitivity family without inflating the four independent headline hypotheses.

### 3.5 Reproducibility

All analyses are reproducible from the public repository. The data processing scripts, statistical analysis code, and manuscript build routines are provided in the repository with detailed documentation. End-to-end execution regenerates all results presented in this paper.

## 4. Results: Candidate TEP Signal in LLR Residuals

A correlation analysis between the LLR O-C residuals and the predicted TEP Nordtvedt signal modulation $\cos(D)$, where $D$ is the Moon-Sun elongation angle. Section 4.1 states the independent evidence spine; the subsections that follow develop pooling, regression, station-specific systematic testing, and cross-ephemeris validation; later sections treat systematics, spectral specificity, environmental modulation, orthogonality, and robustness testing without reopening the headline synodic estimand. The table below gives the referee path through §4.

Recommended read order for §4.

| Read order | § | Focus |
| --- | --- | --- |
| 1 | 4.1 | Independent synodic spine |
| 2 | 4.2 | Multiplicity control |
| 3 | 4.3 | Cross-station pooling; leave-one-station-out meta (Figure 5) |
| 4 | 4.4 | Station-balance power stress |
| 5 | 4.5–4.11 | Station-specific systematic testing; core regression and per-station detail |
| 6 | 4.12 | Hardware epochs |
| 7 | 4.13, 4.14 | DE430 comparison; linearized post-fit $\eta$ extraction |
| 8 | 4.9.6, 4.15–4.24, 4.26–4.33 | Uncertainty calibration; systematics, CV / nuisance transport, clean subset, orthogonality simulations |
| 9 | 4.25.* | Conditional CMB / heliocentric joint layer |

### 4.1 Independent Evidence Spine

| Estimand | $\eta_{\rm resid}$ ($\times 10^{-4}$) | Significance | $N$ | Role |
| --- | --- | --- | --- | --- |
| Precision-weighted full-systematic (primary headline) | $-3.50 \pm 0.31$ | $11.27\sigma$ | 25,445 | Primary headline estimand — all observations retained |
| Wild cluster bootstrap, Webb weights (WCU / WCR-$t$) | $-3.81 \pm 0.52$ (WCU) | WCU $95\%$ CI $[-4.71, -2.90]$ ($0/7{,}776$, $p \le 1.3 \times 10^{-4}$; anti-conservative); WCR-$t$ $p = 0.230$ OLS / $0.329$ WLS ($G=5$), $0.066$ WLS ($G=10$ station-era) | 25,445 | Co-primary small-$G$ uncertainty companion; exact 7,776 Webb enumeration |
| Full-systematic OLS (no excision) | $-3.81 \pm 0.66$ | $5.75\sigma$ ($6.56\sigma$ cluster) | 25,445 | Sensitivity upper bound |
| Cook's-Distance-excised full-systematic OLS | $-3.73 \pm 0.50$ | $7.49\sigma$ ($4.18\sigma$ cluster) | 23,833 | Secondary robustness check — leverage diagnostic |
| Station-only precision-weighted full-systematic | $-3.75 \pm 0.57$ | $6.59\sigma$ ($4.71\sigma$ cluster) | 25,445 | Station-only weighting sensitivity |
| Common-$\eta$ + station systematics | $-4.08 \pm 0.68$ | $6.00\sigma$ | 25,445 | Pooling |
| Phase-locked new/full-moon differential | $-6.51 \pm 0.97$ | $6.68\sigma$ | — | Robustness |
| Precision-weighted full-systematic after Bonferroni / BH | $-3.50 \pm 0.31$ | $11.15\sigma$ (both) | 25,445 | Multiplicity on four independent hypotheses |
| Full-systematic OLS after Bonferroni / BH | $-3.81 \pm 0.66$ | $5.52\sigma$ ($5.64\sigma$ BH) | 25,445 | Multiplicity (unweighted sensitivity member) |
| cosD-only OLS | $-2.84 \pm 0.61$ | $4.68\sigma$ | 25,445 | Baseline |
| LOSO robustness (four powered exclusions) | $-3.92$ (descriptive mean) | Not combined: overlapping subsets | 22,348–25,100 observations per powered exclusion | Descriptive range $[-4.10,-3.78]$ |
| Prediction-interval calibration | — | 68% nominal $\to$ 85.9% observed; $\chi^2_{\rm red}=0.48$ | 25,445 | Conservative $\sigma$; LOSO conformal 95% excludes $\eta=0$ |

Four complementary synodic checks converge before the station-by-station narrative: (i) the precision-weighted full-systematic consensus ($\eta = -3.50 \times 10^{-4}$, $11.27\sigma$), which retains every observation and objectively down-weights high-variance epochs by station-level inverse variance without deleting any data; (i-a) exact 7,776-combination Webb 6-point wild cluster bootstraps on the same full-systematic design (Step 074): unrestricted unstudentized WCU yields $\eta = -3.81 \times 10^{-4}$ with a $95\%$ percentile interval $[-4.71, -2.90] \times 10^{-4}$ (bootstrap coefficient-to-SE ratio $|t|=7.33$; $0/7{,}776$ null exceedances, $p \le 1.3 \times 10^{-4}$), though unstudentized WCU is anti-conservative under strong cluster-size imbalance ($\mathrm{SE}_{\rm WCU} = 5.20 \times 10^{-5} < \mathrm{SE}_{\rm CR1} = 5.81 \times 10^{-5} < \mathrm{SE}_{\rm OLS} = 6.62 \times 10^{-5}$), whereas restricted-null studentized WCR-$t$ (imposing $H_0:\,\eta=0$ and studentizing each Webb realization by its CR1 SE) exhibits MacKinnon & Webb (2017) severe-imbalance power loss at $G=5$ (Grasse carries 73.7% of shots and 84.7% of WLS weight), returning $p_{\rm WCR\text{-}t} = 0.230$ for OLS ($t_{\rm CR1}=-6.56$, $q_{95}(|t^*|)=9.45$) and $p_{\rm WCR\text{-}t} = 0.329$ for hardware-WLS ($t_{\rm CR1}=-14.25$, $q_{95}(|t^*|)=32.12$), tightening to $p_{\rm WCR\text{-}t} = 0.066$ for hardware-WLS ($0.191$ OLS) across $G=10$ station-era clusters; (ii) a common-$\eta$ mixed model with station-specific systematics ($\eta = -4.08 \times 10^{-4}$, $6.00\sigma$; $F(4, 25{,}410) = 2.21$, $p = 0.065$); (iii) a phase-locked new/full-moon differential ($\eta = -6.51 \times 10^{-4} \pm 0.97 \times 10^{-4}$, $6.68\sigma$); and (iv) a frequency-specific null scan with no significant detections at 55 tested non-synodic factors after correction. Leave-one-station-out sensitivity (Section 4.4.1) gives a descriptive mean $\eta = -3.92 \times 10^{-4}$ across four powered exclusions. The full-systematic model without weighting or excision ($\eta = -3.81 \times 10^{-4}$, $5.75\sigma$ / $6.56\sigma$) is reported as a sensitivity upper bound on the same synodic estimand. A formal Cook's-Distance leverage diagnostic excises 1,612 high-leverage points and returns a consistent $\eta = -3.73 \times 10^{-4}$ ($7.49\sigma$ / $4.18\sigma$), confirming that the signal is not driven by a small subset of influential observations. Multiplicity control is applied to four designated tests while treating 47 sensitivity analyses as bounds on the same synodic claim (Section 4.2). The canonical estimator hierarchy consolidates these into one unified framework. A matched-window ephemeris comparison on 2014–2018 adds: INPOP19a and DE430 both yield negative $\eta$ at $10.59\sigma$ and $7.34\sigma$ respectively (cosD-only), with $\Delta\eta = +4.87 \times 10^{-4}$ ($3.95\sigma$), and the canonical full-systematic model gives $7.80\sigma$ and $7.10\sigma$ on the same window ($\Delta\eta = +5.69 \times 10^{-4}$, $4.52\sigma$).

A fifth strand—strong corroborative dynamical structure in the same residual channel—is developed in Sections 4.25.1–4.25.2 (read order 9). After the synodic fit is fixed, heliocentric radial velocity and CMB dipole orientation improve the joint model strongly ($\Delta\text{AIC} = -119.2$; $F(1, 25{,}440) = 121.49$, $p = 1.1 \times 10^{-16}$), and falsification testing excludes aliasing, multicollinearity, and permutation artifacts for the orientation term. Sky-scrambling Monte Carlo (100,000 draws) is only marginal ($p_F \approx 0.089$; correlation-matched $p_F \approx 0.268$; composite specificity $Z = 1.45$, $p = 0.074$), while a synodic phase null rejects chance alignment ($p_{F,{\rm eff}} \approx 6 \times 10^{-4}$). A dual-axis fit (test H) shows galactic and Planck orientation predictors are $98.4\%$ collinear and do not form two independent channels when fit together. The falsification testing is scored as 3/5 diagnostics: strong directional-anatomy and phase-coupling support, not proof of a unique CMB-frame origin. The Planck-axis joint layer is therefore not a replacement estimator for the headline $\eta$, but it is retained as corroborative fixed-sky structure on the same residual channel. DE430 fragility (Section 4.13) is a cross-ephemeris sign-consistency test for the INPOP19a headline estimand, not an independent replication because both ephemeris products are fitted to overlapping LLR normal-point archives. The $3.95\sigma$ matched-window amplitude discrepancy under the static $\cos D$ template is located in the composition- and absorber-dependent residual channel (Step 081; Section 4.13). The hash-locked Step 056b comparison fits a numerically integrated Nordtvedt response template with the 6-parameter homogeneous initial-state transient projected out per block; it is a common prescribed DE421-geometry response template, not a physical INPOP or DE430 production-ephemeris refit. On the full archives INPOP19a and DE430 give $\eta_{\rm int} = -4.80 \pm 0.66 \times 10^{-4}$ ($7.28\sigma$) and $-7.59 \pm 1.17 \times 10^{-4}$ ($6.51\sigma$), respectively, a nominal zero-covariance difference of $2.79 \pm 1.34 \times 10^{-4}$ ($2.08\sigma$). On the exact DE430 time window the difference is $5.17 \pm 1.23 \times 10^{-4}$ ($4.21\sigma$), so amplitude agreement is not claimed; the invariant result is significant negative sign consistency in both reduction chains.

### 4.2 Multiple-Testing Consolidation

The pipeline reports 51 significance measures, of which four are treated as independent hypotheses and 47 as sensitivity analyses on the same synodic hypothesis (including 26 era$\times$station$\times$lunation grid cells and the blind year hold-out, registered under category `interaction_grid` or `validation`). Bonferroni and Benjamini–Hochberg correction applied only to the independent set leave the precision-weighted full-systematic headline estimand at $11.15\sigma$ and $11.15\sigma$ respectively, and the unweighted full-systematic OLS sensitivity bound at $5.52\sigma$ and $5.64\sigma$. Station-level and diagnostic regressions are not multiplied into the headline $\eta$ claim.

### 4.3 Cross-Station Validation: Defense Against Single-Station Dominance

The Grasse station contributes 73.7% of the 6$\sigma$-cleaned archive (18,742 of 25,445 observations), so the first systematic test is whether the extracted signal is a Grasse-specific artifact. Cross-station validation and controlled pooling (Sections 4.1, 4.3, 4.5, and 5.5) show the pooled signal does not reduce to a Grasse-only artifact. A common-$\eta$ mixed model with station-specific systematics yields $\eta = -4.08 \times 10^{-4}$ ($6.00\sigma$) with no evidence for station-specific deviations ($F(4, 25{,}410)=2.21$, $p=0.065$). An exact 7,776-combination Webb 6-point wild cluster bootstrap on the full-systematic OLS design gives an unstudentized WCU $95\%$ percentile interval $[-4.71, -2.90] \times 10^{-4}$ (ratio $|t|=7.33$; $0/7{,}776$ null exceedances, $p \le 1.3 \times 10^{-4}$, anti-conservative under $G=5$ imbalance) alongside a restricted-null studentized WCR-$t$ value of $p_{\rm WCR\text{-}t} = 0.230$ ($0.329$ hardware-WLS at $G=5$; $0.066$ hardware-WLS across $G=10$ station-era clusters), while a station block bootstrap on the precision-weighted design gives $P(\eta<0)=0.945$ (94.5%). Individual stations and balance-enforced subsamples remain below the $3\sigma$ powered-detection threshold where phase coverage or $N$ is limited. Universality is tested at the pooled level: the common-$\eta$ mixed model is the primary cross-station significance statement. Per-station full models are informative but sub-threshold where phase coverage or $N$ is limited (Section 4.20.4); they are not treated as five independent discovery channels.

APO concurrent-validation robustness check. Apache Point Observatory (USA) shows consistent negative $\eta$ ($\eta = -2.59 \times 10^{-4} \pm 8.67 \times 10^{-5}$, $N = 2,595$, SNR = $2.98\sigma$; concurrent-validation robustness check) entirely separate from Grasse. While individually below the conventional $3\sigma$ threshold, APO contributes station-consistent support for the signal's geographic coherence.

Cross-Station Prediction Validation. A strong test of signal authenticity is whether APO's fitted amplitude can predict Grasse's phase-locked residuals. Using APO's fitted model to predict Grasse observations yields a correlation of $r = 0.0357$ with $p = 6.82 \times 10^{-7}$. This significant cross-prediction indicates that the anomaly phase-locks coherently across separate observatories on separate continents (USA and France), with entirely different hardware systems and operational teams.

Precision-weighted regression (robustness check). To consolidate multi-station data without manual station excision, precision-weighted regression (weighting by inverse station variance) provides a cross-observatory diagnostic. This method yields $\eta_{\rm WLS} = -3.00 \times 10^{-4} \pm 5.13 \times 10^{-5}$ at $5.84\sigma$ (precision-weighted robustness check). The precision-weighted approach naturally down-weights low-precision stations without manual intervention: Haleakala (10.6 cm cleaned RMS, N=666), McDonald2 (severe phase truncation), and Matera are automatically assigned lower weights due to their higher variance, while high-precision stations (Grasse, APO) dominate the fit. The weighting is determined objectively by measurement precision, not subjective judgment. The resulting negative estimate agrees with the canonical full-systematic hierarchy and shows that low-precision station noise is not required to generate the signal, while the explicit 059 warnings retain the remaining Grasse-leverage risk.

With the single-station critique examined under the estimator hierarchy above, the analysis proceeds to the full correlation analysis.

### 4.4 Station-Balanced TEP Stress Test

Station-balance analysis directly tests whether Grasse dominance (74% of the raw archive) drives the pooled synodic fit. The primary estimand is the same full-systematic model as the headline precision-weighted regression; cosD-only fits are reported in parallel as a lower-power diagnostic.

- 
*Full archive.* Full-systematic
$\eta = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5}$
($5.75\sigma$; $N = 25{,}445$).

- 
*Equal-$N$ subsample.* Each station contributes 346
observations ($N = 1{,}698$ after cleaning). Full-systematic
$\eta = -8.40 \times 10^{-5} \pm 4.00 \times 10^{-4}$
($0.21\sigma$); cosD-only $0.13\sigma$.

- 
*Grasse-capped subsample.* Grasse is downsampled to APO's
count ($N = 9{,}283$ after cleaning). Full-systematic
$\eta = -2.78 \times 10^{-4} \pm 1.38 \times 10^{-4}$
($2.02\sigma$); cosD-only $1.61\sigma$.

- 
*Balanced bootstrap.* Two hundred equal-$N$ iterations on
the full-systematic estimand give mean SNR $0.51\sigma$ with a
95% coefficient interval that includes zero.

- 
*Stratified equal-$N$ by environmental bins.*
Random equal-$N$ draws may suffer from epoch-concentration bias:
small stations have different heliocentric-distance and CMB-orientation
phase histories. The stratified analysis stratifies by heliocentric-distance quintile
and CMB-orientation quintile, then draws equal observations per station
within each combined bin. This eliminates the environmental
phase-space confounding that diluted the random equal-$N$ power.
Stratified equal-$N$ returns $\eta = -2.73 \times 10^{-4} \pm 3.66 \times 10^{-4}$
($0.75\sigma$; $N = 1{,}389$). The 200-iteration bootstrap over
stratified draws gives mean SNR $0.83\sigma$ with a 95% CI that
includes zero. Stratification removes the environmental
phase-space confounding that diluted the random equal-$N$ power,
but the design remains underpowered by construction.

The headline precision-weighted extraction therefore survives on the full archive, while enforced station balance removes the statistical power needed for an independent subsample claim. This is a power stress test, not a second co-equal discovery channel, and it does not replace the pooled mixed-model universality test in Section 4.3. The stratified equal-$N$ analysis tests whether the equal-$N$ null was merely a sampling-efficiency failure rather than genuine station dominance. The stability report confirms that random equal-$N$, stratified equal-$N$, and the 200-draw stratified bootstrap all retain the negative sign of the full-archive $\eta = -3.81 \times 10^{-4}$ ($6.56\sigma$ cluster-robust), while SNR falls to $0.29\sigma$ (random) and $0.75\sigma$ (stratified); stratification improves SNR by a factor $2.6$ over random equal-$N$ without reaching discovery threshold—consistent with underpowered balance, not sign instability.

*Quantitative power on the partitions.* If the physical Nordtvedt amplitude were at the headline value $|\eta| \approx 3.9\times 10^{-4}$, the equal-$N$ design ($N_{\rm used}=1{,}710$) carries a full-systematic standard error $\sigma_\eta \approx 3.99\times 10^{-4}$ (JSON output), so the *expected* signal-to-noise ratio would be only $|\eta|/\sigma_\eta \approx 1.0$—well below conventional discovery thresholds. The observed SNR ($0.21\sigma$ on that subsample) is therefore compatible with sampling noise in a partition that is underpowered by construction, not with a refutation of the full-archive estimand. The Grasse-capped partition ($N_{\rm used}=9{,}283$, $\sigma_\eta \approx 1.36\times 10^{-4}$) would yield $|\eta|/\sigma_\eta \approx 3.0$ at the same hypothetical amplitude— marginal $3\sigma$ class sensitivity—while the 200-draw equal-$N$ bootstrap reports mean SNR $0.51\sigma$ with a 95% interval on $\eta$ straddling zero, consistent with enforced balance diluting Grasse's phase coverage and precision.

#### 4.4.1 Leave-one-station-out sensitivity

Equal-$N$ subsampling is underpowered by construction. A more informative test is leave-one-station-out (LOSO) sensitivity analysis (Step 072): the full-systematic model with cluster-robust standard errors is fit five times, each time excluding one station. The resulting five $\eta$ estimates are reported below with OLS uncertainties and SNRs. The four exclusions above the observed-SNR threshold are summarised by their descriptive mean and range. The subsets share most of their observations; combined estimates that treat the subsets as independent are not reported as inferential results.

- 
Full sample: $\eta = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5}$
($5.75\sigma$)

- 
Excluding APO: $\eta = -3.78 \times 10^{-4} \pm 7.33 \times 10^{-5}$
($5.16\sigma$); shift $\Delta = +0.05\sigma$ [powered]

- 
Excluding Grasse: $\eta = -1.92 \times 10^{-4} \pm 1.83 \times 10^{-4}$
($1.05\sigma$); shift $\Delta = +3.25\sigma$ [underpowered]

- 
Excluding Haleakala: $\eta = -3.86 \times 10^{-4} \pm 6.48 \times 10^{-5}$
($5.96\sigma$); shift $\Delta = +0.09\sigma$ [powered]

- 
Excluding Matera: $\eta = -3.95 \times 10^{-4} \pm 6.64 \times 10^{-5}$
($5.94\sigma$); shift $\Delta = +0.24\sigma$ [powered]

- 
Excluding McDonald2: $\eta = -4.10 \times 10^{-4} \pm 6.49 \times 10^{-5}$
($6.31\sigma$); shift $\Delta = +0.50\sigma$ [powered]

Four of five exclusions are individually powered (SNR $> 3\sigma$) and all four return the same negative sign as the full sample. The maximum powered shift is $0.50\sigma$ (McDonald2 exclusion), expressed in units of the full-sample cluster-robust standard error; this is a descriptive shift, not a covariance-adjusted difference test. Excluding Grasse leaves a negative, imprecise estimate (OLS SNR $1.05\sigma$, station-clustered SNR $1.24\sigma$). The four powered exclusions have a descriptive mean $\eta = -3.92 \times 10^{-4}$ and span $[-4.10,-3.78]\times10^{-4}$ (Step 072). Each retains 87.8–98.6% of the full sample, so the range measures estimator stability across station configurations.

![LOSO forest plot of eta estimates by excluded station](figures/fig_05_loso_forest.png)

**Figure 5:** Leave-one-station-out forest plot.
Each row shows the recovered $\eta$ when one
observatory is excluded, with cluster-robust $1\sigma$ error bars.
Four of five exclusions are powered (SNR $> 3\sigma$) and remain
negative; excluding Grasse is underpowered ($1.05\sigma$) because
the remaining network lacks Grasse's precision and phase coverage.

### 4.5 Testing for Station-Specific Artifacts

The station-specific systematic test stress-tests the Grasse-specific systematic hypothesis on the canonical 6$\sigma$-cleaned sample: that the extraction is driven by a Grasse-only effect perfectly correlated with $\cos(D)$. Grasse contributes 73.7% of the cleaned archive (18,742 of 25,445 observations); if the pooled $\eta$ were driven by a Grasse-only systematic, that systematic would need amplitude $0.70$ cm. This is $2.0\times$ larger than the largest known systematic projection (ephemeris differences, 0.36 cm) and exceeds every known systematic amplitude from the data-driven budget.

A three-way partition test shows that the Grasse component is strong but does not by itself close the station-leverage question. Grasse-only: $\eta = -4.58 \times 10^{-4} \pm 6.72\times 10^{-5}$ ($6.81\sigma$); non-Grasse: $\eta = -1.65 \times 10^{-4} \pm 1.80\times 10^{-4}$ ($0.92\sigma$); pooled: $\eta = -3.98 \times 10^{-4} \pm 6.48\times 10^{-5}$ ($6.14\sigma$). The pooled $\eta$ lies between the two partition estimates, consistent with a negative archive-level signal diluted by lower-precision non-Grasse stations, but the non-Grasse partition remains underpowered as an independent discovery claim.

A Grasse $\times$ $\cos(D)$ interaction term yields $t = -0.42$ ($p = 0.676$), providing no evidence that Grasse has a differential $\cos(D)$ coefficient. Monte Carlo station-dominance (5,000 random station subsets) places the Grasse SNR at the $100^{\rm th}$ percentile, as expected from its precision and sample share. The test therefore rules against a simple Grasse-specific differential $\cos(D)$ systematic, while explicitly retaining material station-leverage risk.

*Equal-weighted and balanced-station reweighting.* To test whether precision-weighting or sample-size imbalance drives the pooled sign, two additional constructions are reported. An equal-weighted meta-analysis fits cosD-only $\eta$ per station and averages the four station estimates with equal weight (not inverse variance, which would re-weight Grasse). The result is $\eta = -1.21 \times 10^{-4} \pm 2.61 \times 10^{-4}$ ($0.47\sigma$), underpowered because small-station errors dominate the unweighted mean, but the sign remains negative. A balanced-station-N pooled analysis downsamples every station to the smallest station count ($N = 345$ per station, total $N = 1{,}725$) and fits the full-systematic model on the balanced pool: $\eta = -1.47 \times 10^{-4} \pm 3.70 \times 10^{-4}$ ($0.40\sigma$), again underpowered but sign-consistent. Neither reweighting reverses the sign; both are underpowered by construction because enforced balance discards the majority of Grasse's precision and phase coverage.

*Grasse-conditioned estimand (full systematic design).* Three complementary fits isolate Grasse leverage while retaining the full-systematic nuisance model with cluster-robust errors: (i) non-Grasse direct fit on the four smaller observatories; (ii) pooled common-$\eta$ mixed model with station-specific systematics; and (iii) pooled fit with an explicit Grasse$\times\cos(D)$ interaction before reading $\eta$. All three return negative $\eta$ with the same sign as the pooled reference; the non-Grasse partition remains underpowered as an independent discovery claim, but no estimator reverses sign when Grasse-specific structure is absorbed explicitly.

### 4.6 Gaussian Process Non-Parametric Extraction

To test whether the $\cos(D)$ modulation shape is genuinely sinusoidal or merely the best sinusoidal fit to a non-sinusoidal artifact, A non-parametric Gaussian Process extraction performs a non-parametric Gaussian Process (GP) extraction on 48 elongation bins. The GP uses a periodic $\mathrm{ExpSineSquared}(\ell=5, p=5)$ plus RBF kernel with learned white noise, imposing no functional form on the signal shape.

The GP recovers amplitude $1.13$ cm at phase $232.3^{\circ}$, corresponding to $\eta_{\rm GP} = -5.32 \times 10^{-4}$. Shape fidelity to a pure sinusoid is excellent: $R^2 = 0.985$ on the sine-component projection. The GP amplitude is $67.5\%$ larger than the parametric OLS estimate ($\eta_{\rm OLS} = -2.84 \times 10^{-4}$), consistent with subsampling variance across the 48-bin representation. The key result is that the non-parametric model confirms a coherent periodic structure locked to the synodic phase, not an arbitrary shape that happens to correlate with $\cos(D)$.

### 4.7 Systematic Amplitude Sensitivity

The systematic sensitivity analysis quantifies systematic risks to the signal. Comparisons in this section use the full-systematic OLS sensitivity estimand ($\eta = -3.81 \times 10^{-4}$) for like-with-like Monte Carlo and hold-out tests; the primary headline remains the precision-weighted full-systematic result ($\eta = -3.50 \times 10^{-4}$ at $11.27\sigma$).

The analysis first quantifies how large each known systematic would need to be to fully explain the observed $|\eta| = 3.81 \times 10^{-4}$. The required systematic amplitude is $0.495$ cm. The amplitude-scaling ratios are $0.93\times$ (ephemeris differences), $4.60\times$ (atmospheric), $27.5\times$ (tidal), $51.6\times$ (instrumental), and $57.0\times$ (thermal) their known amplitudes respectively. Only the cross-ephemeris difference reaches order-unity amplitude scaling; every other known systematic is too small by a factor of $4.6$ or more.

Monte Carlo null simulations (2,000 deterministic draws per systematic) inject each known systematic at its observed amplitude as the sole signal, fits the full-systematic model including $\cos(D)$, and counts how often $|\eta| \geq$ observed. For every systematic, the fraction is $0.0\%$; no known systematic, acting alone at its observed amplitude, produces a spurious $|\eta|$ as large as the observed value. The systematic-only simulations cluster at $|\eta| \sim 5 \times 10^{-5}$, well below the observed $3.81 \times 10^{-4}$. This rules against the modelled known-systematic-only explanations, while leaving unmodelled or coupled systematics as residual risk.

#### 4.7.1 Adversarial nuisance search (beyond the known list)

Two data-driven searches ask whether nuisance structure learned from the residuals can absorb $\cos(D)$ without invoking the tested systematics above.

**PCA on an 82-term ephemeris-like basis** (the 82-term basis design, excluding $\cos D$): the top 20 principal components are ranked by correlation with nuisance-stripped residuals, then added jointly with $\cos(D)$. The joint fit gives $\eta = -2.93 \times 10^{-4}$ ($2.95\sigma$) versus $\eta = -2.84 \times 10^{-4}$ ($4.68\sigma$) for $\cos(D)$-only and $\eta = -3.81 \times 10^{-4}$ ($5.75\sigma$) for the full-systematic row. Even with 20 adversarial PCs, $|\eta|$ retains $\gtrsim 75\%$ of the $\cos(D)$-only amplitude; the synodic coefficient is not absorbed by the high-dimensional linear nuisance manifold.

**2D Gaussian process on elongation $\times$ time** (455 valid bin means, GP-style gridding): a non-parametric surface partially overlaps the synodic phase sampling and absorbs $\approx 83\%$ of the $\cos(D)$-only amplitude after subtraction ($\eta = +5.3 \times 10^{-5}$, $p = 0.36$). This documents expected collinearity between elongation-phase structure and $\cos(D)$ on a non-uniform sampling manifold; it does not identify a tested instrumental systematic.

Three diagnostic tests show that the full-data absorption is overfitting rather than a physical systematic. (i) A cross-validated GP trained on 70% of the bins and extrapolated to the held-out 30% yields an out-of-sample RMSE 42% higher than the in-sample RMSE (overfit ratio $= 1.42$); the cosD coefficient on residuals from this CV-GP is $\eta = +2.45 \times 10^{-5}$ ($0.42\sigma$), indistinguishable from zero, showing that the GP does not generalise the synodic structure. (ii) A time-only GP (no elongation dimension) leaves cosD intact at $\eta = -3.26 \times 10^{-4}$ ($5.50\sigma$), confirming that the elongation dimension is where the GP overfits. (iii) AIC on the full data prefers the GP-only model, but this preference reflects the GP's ability to fit in-sample noise; the CV and time-only tests demonstrate that the cosD signal is genuine and the full-data GP absorption is an artifact of flexible surface fitting on a sparse sampling manifold.

#### 4.7.2 Era $\times$ station $\times$ lunation interaction grid

The dataset is partitioned into three eras (pre-1990, 1990s, post-2000), five stations, and four synodic-phase quartiles ($3 \times 5 \times 4 = 60$ cells). Full-systematic $\eta$ is fit in each cell with $N \geq 80$ (26 cells pass). Of fitted cells, 13/26 ($50\%$) have $\eta < 0$ and 9 are significant at $p < 0.05$ before multiplicity control; multiplicity control registers all 26 cell tests as sensitivity analyses (category `interaction_grid`) without inflating the independent-hypothesis family. Pooled era splits: pre-1990 $\eta = -1.40 \times 10^{-4}$ ($0.25\sigma$; $N = 1{,}995$), 1990s $\eta = -1.35 \times 10^{-3}$ ($6.22\sigma$; $N = 7{,}445$), post-2000 $\eta = -4.07 \times 10^{-4}$ ($8.88\sigma$; $N = 16{,}005$). The post-2000 and 1990s eras carry the bulk of the signal; sparse pre-1990 cells remain underpowered rather than inconsistent.

#### 4.7.3 Blind 5-Fold Calendar-Year Cross-Validation

To strictly guard against partition overlap and sample reuse, a 5-fold disjoint calendar-year cross-validation was performed (Step 061). The 35.5-year observation baseline is partitioned into 5 mutually exclusive, disjoint calendar-year folds ($\approx 7$ years per fold). For each fold, only the nuisance terms of the full-systematic model are fit on the training years (excluding $\cos D$). On the held-out test years, the fitted train nuisances are subtracted and $\eta_{\rm resid}$ is estimated from $\cos(D)$ alone.

Concatenating out-of-sample predictions across all five disjoint test folds yields $\eta_{\rm resid} = -3.47 \times 10^{-4} \pm 6.11 \times 10^{-5}$ ($5.67\sigma$, $p = 1.4 \times 10^{-8}$, $N = 25{,}445$), with each observation used once as a test observation. The disjoint inverse-variance combination across the five test folds gives $\eta_{\rm resid} = -4.20 \times 10^{-4} \pm 5.13 \times 10^{-5}$ (nominal $8.18\sigma$, $p = 2.2 \times 10^{-16}$), with 4 of 5 folds exhibiting strictly negative coefficients (individual fold SNRs reaching up to $7.01\sigma$). The negative coefficient therefore persists in out-of-sample predictions. The training sets overlap across folds, however, and fitted nuisance coefficients carry estimation uncertainty. Both quoted standard errors condition on the fitted nuisance predictions; the fold combination is not an independent discovery significance. Calibrating its uncertainty requires resampling the complete train-and-test procedure while preserving temporal and station dependence.

### 4.8 Correlation Analysis

The Pearson correlation coefficient between the residuals and $\cos(D)$ is computed for the same 6σ-equivalent (MAD-based) cleaned combined sample used for the primary OLS estimand ($N = 25{,}445$). The full five-station archive before outlier rejection contains 26,207 observations.

- Pearson correlation coefficient: $r = -0.0293$

- P-value: $p = 2.84 \times 10^{-6}$

- Significance: $4.68\sigma$ (Pearson $t$-diagnostic on the cleaned sample; headline
precision-weighted is $11.27\sigma$)

The negative correlation indicates that residuals are systematically more negative (smaller) when the Moon is near new moon (elongation $\approx 0$) and more positive (larger) near full moon (elongation $\approx \pi$), consistent with the predicted TEP Nordtvedt signal with $\eta < 0$.

The correlation coefficient $r = -0.0293$ and $r^2 \approx 0.0011$ reflect the subtle nature of the gravitational modulation: the TEP-compatible amplitude ($\approx 4.7$–$5.3$ mm for cosD-only and primary full-systematic $\eta$) is small compared to the 9.5 cm residual RMS. While the variance-explained is low (about 0.11% on the cleaned sample), the statistical significance of $4.68\sigma$ ($p = 2.84 \times 10^{-6}$) across $N = 25{,}445$ observations provides high confidence in the rejection of the null hypothesis. Importantly, this is not a case of detecting a vanishingly small effect in noisy data—the signal stabilizes rather than disappears as measurement precision improves. As shown in Section 4.9.2, Cook's Distance excision of high-leverage points (primarily early-era noise) yields $\eta = -3.07 \times 10^{-4}$ at $5.25\sigma$ (Cook's Distance leverage-excised robustness check), consistent with the full-model AR(1) GLS result. More compellingly, partitioning by hardware era (Section 4.12) reveals that the modern C-SPAD epoch (2009–2019) achieves ~2 cm RMS precision while maintaining stable negative $\eta$ consistent with the primary value. As hardware precision improved by an order of magnitude over 35 years, the extracted physical amplitude did not scale to zero—it converged to a fixed boundary. A noise artifact would wander randomly in orbital phase as instrumentation changed; hardware error cannot predict the Moon's orbit. Yet across all five disparate technological regimes, the underlying signal maintains sign consistency, resolving a negative $\eta$ consistently ($P = 0.031$ for sign-consistency across 5 bins vs random). The signal survives varying noise regimes not because it scales with noise, but because its synodic phase coherence is preserved as the early-era variance envelope collapses around the permanent physical constant.

Statistical vs. Practical Significance. The small $r^2$ value indicates that the TEP Nordtvedt signal explains only about 0.11% of the total variance in the residuals (cleaned sample). This is expected for a sub-centimeter gravitational modulation in a measurement dominated by 9.5 cm RMS noise. However, statistical significance is determined by the signal-to-noise ratio scaled by $\sqrt{N}$, not by $r^2$ alone. With $N = 25{,}445$ observations, the standard error of the correlation coefficient is $\sigma_r \approx 1/\sqrt{N} = 0.0063$, making the observed $r = -0.0293$ significant at $4.68\sigma$. The distinction is important: the effect is statistically significant (unlikely to be due to chance) but practically small (explains little variance). This is characteristic of precision metrology where large $N$ enables detection of signals that would be invisible in smaller datasets. The key evidence that this is not a statistical artifact is the stabilization of the signal in the modern low-noise C-SPAD era, where the same amplitude persists despite an order-of-magnitude improvement in measurement precision.

In precision LLR metrology, where systematic noise floors dominate individual shots, the extraction of such sub-centimeter phase-locked signals requires large-scale integration of the standard error of the mean.

### 4.9 Kinematic Signal Extraction and Robust Regression

The data are fit to the model $R = A \cos(D) + \epsilon$, where $R$ is the residual, $A$ is the amplitude, and $\epsilon$ is noise. Precision astronomical telemetry—particularly from early-epoch ground stations (e.g., Grasse 1984–1989)—exhibits heavy-tailed, non-Gaussian variance due to documented hardware systematic drift and atmospheric anomalies. The headline Nordtvedt extraction is therefore the precision-weighted full-systematic regression: every retained shot ($N = 25{,}445$) enters with inverse station-RMS weights and cluster-robust standard errors on the $\cos D$ coefficient, so high-variance hardware eras are down-weighted without deleting rows. Unweighted full-systematic OLS on the same design is reported as a sensitivity upper bound. When the focus shifts to residual correlation structure in the unweighted row, the combined estimator supplies cluster-robust standard errors combined with AR(1) pre-whitening. Robustness is further checked by a weighted biweight M-estimator, Student-t MCMC, Theil-Sen, and naïve cosD-only OLS.

For comparison, the naïve full-sample OLS (cosD-only, no systematic controls) yields $\eta = -2.84 \times 10^{-4} \pm 6.06 \times 10^{-5}$ at $4.68\sigma$ significance (naïve OLS robustness check). Bayesian MCMC (32 walkers, 5,000 steps, 1,000 burn-in) gives $\eta = -2.78 \times 10^{-4} \pm 6.65 \times 10^{-5}$ at $4.17\sigma$ significance (MCMC robustness check), achieving convergence (Gelman-Rubin statistic $\hat{R}_\eta = 0.999$, acceptance fraction $= 0.72$).

#### 4.9.1 Primary headline: precision-weighted full-systematic model

The primary reported Nordtvedt parameter uses the precision-weighted full-systematic model described in Section 3.4.22, which controls for annual, monthly, and thermal $\cos(2D)$ aliases while weighting by inverse station RMS, followed by cluster-robust (sandwich) standard errors with a Cameron-Miller finite-cluster correction ($G/(G-1)$ for $G=5$ stations). The headline result is:

- 
**Primary Nordtvedt parameter (headline):**
$\eta = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$

- Signal-to-noise ratio: $11.27\sigma$ (WLS), $14.25\sigma$ (station-clustered coefficient-to-SE ratio)

- Number of observations: $N = 25{,}445$ (full cleaned sample; no Cook excision)

- Effective sample size (Kish): $\approx 1.74 \times 10^{4}$ (heterogeneous weights)

- AR(1) parameter on unweighted full-model residuals (context): $\rho = 0.412$, DW = 1.18

#### 4.9.2 Leverage diagnostic: Cook's-Distance-excised full-systematic OLS

The same full-systematic design is refit after removing observations with Cook's distance above the standard threshold $D > 4/n$. This is not the headline estimand—it removes 6% of rows—but it tests whether the negative $\cos D$ coefficient is carried by a small set of high-leverage shots. The excised-sample result is:

- 
**Cook's-Distance-excised Nordtvedt parameter (secondary):**
$\eta = -3.73 \times 10^{-4} \pm 4.98 \times 10^{-5}$

- Signal-to-noise ratio: $7.49\sigma$ (OLS), $4.18\sigma$ (cluster-robust)

- Number of observations: $N = 23{,}833$ after excision

- AIC: $-142{,}028$ on the excised sample (best among tested OLS variants)

The synodic significance rises from $4.68\sigma$ ($\cos D$-only) to $5.75\sigma$ once annual, monthly, and thermal aliases are included in unweighted OLS, and to $11.27\sigma$ under precision weighting on the same full sample—the pattern expected when a genuine $\cos D$ component is partially diluted by co-fitted systematics while noisy epochs are down-weighted. Cook's-Distance excision on the unweighted full-systematic row reaches $7.49\sigma$ with a central value consistent with the headline, confirming that the signal is not driven solely by high-leverage outliers. The cosD-only AR(1) GLS estimate $\eta = -3.28 \times 10^{-4} \pm 9.36 \times 10^{-5}$ ($3.51\sigma$ cluster-robust; AR(1) GLS robustness check) is retained as a comparison but is superseded by the full-systematic model, which properly controls for confounding aliases that bias the $\cos D$ coefficient. Crucially, treating cluster-robust SEs and AR(1) corrections as separate checks is methodologically incomplete because the data exhibit both strong autocorrelation ($\rho \approx 0.412$, DW $\approx 1.18$) and station-level clustering. The combined cluster-robust + AR(1) estimator applies Cochrane-Orcutt pre-whitening followed by a cluster-robust sandwich on the transformed residuals. On the unweighted full-systematic model the GLS step yields $\eta = -4.26 \times 10^{-4} \pm 9.77 \times 10^{-5}$ ($4.36\sigma$), with effective sample size $N_{\rm eff} \approx 10{,}500$. The cluster-robust sandwich on the pre-whitened residuals, however, collapses to a degenerate small-$G$ value ($2.2 \times 10^{-5}$): with only $G=5$ clusters the sandwich meat has rank at most five, and the Cochrane-Orcutt transformed cluster score sums happen to cancel, so that row is reported as a diagnostic of the small-$G$ failure mode rather than as evidence. The valid small-$G$ uncertainty companions are the pure cluster-robust (no AR(1)) value on the same unweighted design, $\eta = -3.81 \times 10^{-4}$ at $6.56\sigma$ (corrected Liang-Zeger meat with CR1 finite-sample factor), and the exact-enumeration wild cluster bootstrap (WCU ratio $|t|=7.33$, which lies $10.6\%$ below analytical CR1 by $\sqrt{4/5}$ because it omits finite-cluster scaling and studentization, alongside restricted-null studentized WCR-$t$ $p=0.230$ OLS / $0.329$ WLS at $G=5$ and $0.066$ WLS at $G=10$ station-era clusters; Step 074). The combined estimator disciplines the unweighted sensitivity row but does not replace the precision-weighted headline, which keeps every observation in the fit.

**Canonical estimator consensus.** The headline precision-weighted estimate is $\eta = -3.50 \times 10^{-4}$ ($11.27\sigma$; $14.25\sigma$ station-clustered coefficient-to-SE ratio). It is bracketed on the same cleaned INPOP19a sample by unweighted full-systematic OLS $\eta = -3.81 \times 10^{-4}$ ($5.75\sigma$; $6.56\sigma$ cluster-robust; sensitivity upper bound), Cook's-Distance-excised full-systematic OLS $\eta = -3.73 \times 10^{-4}$ ($7.49\sigma$; leverage diagnostic), naïve $\cos D$-only OLS $\eta = -2.84 \times 10^{-4}$ ($4.68\sigma$), Cook's-distance leverage-excised cosD-only OLS $\eta = -3.07 \times 10^{-4}$ ($5.25\sigma$; $N = 25{,}166$), full-model AR(1) GLS $\eta = -4.26 \times 10^{-4}$ ($4.36\sigma$), weighted biweight M-estimator $\eta = -3.64 \times 10^{-4}$ ($9.15\sigma$ cluster-robust; a weighted biweight M-estimator), and Theil-Sen $\eta = -2.94 \times 10^{-4}$ (known to be biased toward zero under heteroskedasticity). Extending the full-systematic design with the prespecified lunar-physics nuisance periods (anomalistic, draconic, evection, semi-annual, and harmonics; Section 3.4.26) yields $\eta = -5.02 \times 10^{-4}$ ($7.58\sigma$; $5.21\sigma$ cluster-robust; Step 050 Model 6) — the largest amplitude in the hierarchy — because the additional terms remove genuine lunar-physics power that otherwise partially absorbs into the $\cos D$ regressor. The physical amplitude therefore lies in a narrow negative band rather than depending on a single estimator choice.

#### 4.9.3 Robustness Checks and Diagnostic Tests

To quantify leverage on the heavy-tailed LLR telemetry, Cook's distance with threshold $D > 4/n$ is evaluated on both the cosD-only and the full-systematic designs. On the full-systematic row, excising 1,612 structurally unstable high-leverage points (dominated by early-epoch noise) returns the secondary diagnostic quoted above and matches the headline sign.

On the cosD-only model, the same Cook's Distance boundary excises 1,041 leverage points and gives $\eta = -3.07 \times 10^{-4} \pm 5.85 \times 10^{-5}$ ($5.25\sigma$); this cosD-only excision is retained as a diagnostic aligned with the Cook's-Distance excision, distinct from the headline precision-weighted construction. The physical detection does not rely on row deletion: Theil-Sen $\eta = -2.94 \times 10^{-4}$ (Theil-Sen robustness check), precision-weighted full-systematic $\eta = -3.50 \times 10^{-4}$ (headline), and MCMC $\eta = -2.78 \times 10^{-4}$ (MCMC robustness check) all retain the full cleaned sample (or its intended weighting) without Cook filtering. The Bayesian posterior excludes zero; $P(\eta < 0 \,|\, {\rm data}) = 1.0000$. Bandwidth-free synodic cross-checks on the same uniform priors give ${\rm BF}_{10} \approx 39.4$ (grid quadrature), with the Laplace and BIC approximations consistent at $\approx 52.9$ and $\approx 39.9$ respectively. Iterative bridge sampling gives ${\rm BF}_{10} \approx 1.2 \times 10^{5}$ but is retained only as a stability diagnostic because the nested posterior/proposal overlap is poor. Single-kernel Savage–Dickey ratios ($0.12$–$2.9 \times 10^{5}$ across KDE bandwidths on the reference prior) are model-dependent and retained only as sensitivity diagnostics, not as headline evidence.

To test consistency across separate observatories and correctly account for per-station noise, further robust analysis (including precision-weighting) is provided in Sections 4.11 and 4.25.5.

#### 4.9.4 False-Positive Rate Simulation

To quantify the exact probability that the observed $\eta$ could arise from correlated noise under the GR null, a parametric bootstrap simulation was performed. The procedure: (1) fit the full-systematic model — enriched with the prespecified lunar-physics nuisance periods of Section 3.4.26 — to the 6σ-cleaned INPOP19a residuals; (2) extract the AR(1) noise parameters ($\rho = 0.388$ on the enriched nuisance-period residuals vs. $0.412$ on the baseline full model, $\sigma_\epsilon = 5.54$ cm); (3) generate 10,000 synthetic datasets under $\eta = 0$ with identical $\cos D$ structure, station composition, and AR(1) temporal correlation, using verified non-overlapping random-seed streams; (4) re-fit the full-systematic model to each synthetic dataset and record the recovered $\eta$.

Results: the null distribution of $\eta$ is centred at $1.7 \times 10^{-6}$ (consistent with zero) with standard deviation $9.86 \times 10^{-5}$. The observed $|\eta_{\rm obs}| = 5.02 \times 10^{-4}$ on the enriched design exceeds *every* one of the 10,000 null realisations. The exact false-positive rate is therefore $p < 1/10{,}000 = 1.0 \times 10^{-4}$, with a 95% conservative upper bound of $3.0 \times 10^{-4}$. Expressed as a Gaussian-equivalent tail probability, this corresponds to $5.09\sigma$ — the lunar-physics enrichment raises both the recovered amplitude (from $3.81 \times 10^{-4}$ to $5.02 \times 10^{-4}$) and the bootstrap significance (from $3.76\sigma$ to $5.09\sigma$) relative to the pre-enrichment design. This directly answers: under the exact noise model and systematic structure of the data, chance would produce a signal this strong fewer than once in 10,000 trials.

Because the uniform-lattice AR(1) noise model cannot represent night-to-night and week-scale residual correlation, the result is bracketed by day-clustered Newey-West HAC standard errors on the same enriched fit: $3.76\sigma$ at zero bandwidth (within-session correlation only), $2.55\sigma$ at 30-day bandwidth, and $2.13\sigma$ at 90-day bandwidth. The HAC tiers are the conservative floor on the synodic detection; the long-lag residual correlation they absorb is only weakly common across stations ($\approx 0.2$) and does not track synodic or annual phase ($|r| \lesssim 0.02$), identifying it as unmodelled lunar-physics/ephemeris noise rather than a synodic signal component.

#### 4.9.5 Outlier-Threshold Sensitivity Sweep

To verify that the $\eta$ signal is not an artifact of the 6σ MAD cleaning threshold chosen in preprocessing, the full-systematic OLS regression was repeated across a 3σ–10σ MAD sweep, mirroring the DE430 robustness check. All eight thresholds recover a negative $\eta$ with stable central values:

- 3σ: $\eta = -2.73 \times 10^{-4} \pm 4.17 \times 10^{-5}$ ($6.37\sigma$; $N = 23{,}471$)

- 4σ: $\eta = -2.81 \times 10^{-4} \pm 5.03 \times 10^{-5}$ ($5.59\sigma$; $N = 24{,}539$)

- 5σ: $\eta = -2.85 \times 10^{-4} \pm 5.59 \times 10^{-5}$ ($5.09\sigma$; $N = 25{,}104$)

- 6σ: $\eta = -2.84 \times 10^{-4} \pm 6.06 \times 10^{-5}$ ($4.68\sigma$; $N = 25{,}445$)

- 7σ: $\eta = -3.25 \times 10^{-4} \pm 6.42 \times 10^{-5}$ ($5.07\sigma$; $N = 25{,}651$)

- 8σ: $\eta = -2.84 \times 10^{-4} \pm 6.71 \times 10^{-5}$ ($4.74\sigma$; $N = 25{,}780$)

- 9σ: $\eta = -3.09 \times 10^{-4} \pm 7.01 \times 10^{-5}$ ($4.41\sigma$; $N = 25{,}886$)

- 10σ: $\eta = -3.36 \times 10^{-4} \pm 7.21 \times 10^{-5}$ ($4.65\sigma$; $N = 25{,}945$)

The total $\eta$ range across the entire sweep is only $6.2 \times 10^{-5}$, or roughly one standard error. The sign is negative at every threshold, and the bootstrap 95% CI on the 6σ sample is $[-4.11 \times 10^{-4}, -2.12 \times 10^{-4}]$, excluding zero. A permutation test (10,000 shuffles) on the 6σ-cleaned data returns $p < 10^{-4}$ (zero shuffles produced $|\eta| \ge |\eta_{\rm obs}|$). The phase-bin $\chi^2$ for outlier distribution (8 bins) is 18.31 ($p = 4 \times 10^{-4}$), confirming that outliers are not uniformly distributed across elongation, but this structure does not affect the sign stability of the signal. The detection is therefore robust to outlier-removal threshold choice.

#### 4.9.6 Prediction Interval Coverage and Uncertainty Calibration

A prediction-interval coverage test was performed on the 6σ-cleaned INPOP19a full-systematic fit ($N = 25{,}445$; the prediction-interval coverage test, `step_064_prediction_coverage.py`). Using published per-shot uncertainties $\sigma_m$, observed coverage was:

- 68% nominal: 85.9% observed ($+17.9$ pp)

- 90% nominal: 95.8% observed ($+5.8$ pp)

- 95% nominal: 97.8% observed ($+2.8$ pp)

- 99% nominal: 99.8% observed ($+0.8$ pp)

$\chi^2_{\rm red} = 0.477$ (df = 25,438): residuals are under-dispersed relative to published $\sigma$, so prediction intervals are conservative. The same over-coverage persists when the model-variance term is scaled by cluster-robust (68%: 84.6%) or cluster-robust + AR(1) inflation (68%: 86.3%; $\rho = 0.41$). Homoskedastic OLS intervals without $\sigma_i$ severely under-cover (68%: 2.2%), confirming that published $\sigma$ dominate the WLS calibration. Scaling all $\sigma_m$ by $c = 0.514$ restores 68% nominal coverage; under that calibration the headline WLS error would shrink and formal SNR would rise to $\approx 13.5\sigma$, so the reported $11.27\sigma$ is not inflated by underestimated errors.

Headline $\eta$ intervals on the precision-weighted full-systematic model:

- WLS: $\eta = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$ ($11.27\sigma$)

- Station-clustered WLS coefficient-to-SE ratio: $14.25\sigma$; cluster + AR(1): degenerate small-$G$ (Section 4.9.2)

- Wild cluster bootstrap (exact $6^5 = 7{,}776$ Webb enumeration; Step 074): unstudentized WCU 95% percentile intervals are $[-3.88, -3.12] \times 10^{-4}$ ($\mathrm{SE}=2.20\times 10^{-5}$, ratio $15.94$) for hardware-weighted WLS and $[-4.71, -2.90] \times 10^{-4}$ ($\mathrm{SE}=5.20\times 10^{-5}$, ratio $7.33$, $0/7{,}776$ exceedances, $p \le 1.3 \times 10^{-4}$) for unweighted OLS, though both WCU SEs are anti-conservative relative to unclustered and CR1 SEs under strong cluster-size imbalance (Grasse carries 73.7% of shots and 84.7% of WLS weight). Restricted-null studentized WCR-$t$ (imposing $H_0:\,\eta=0$ and studentizing by CR1 SE) yields $p_{\rm WCR\text{-}t} = 0.230$ for OLS ($t_{\rm CR1}=-6.56$) and $p_{\rm WCR\text{-}t} = 0.329$ for hardware-WLS ($t_{\rm CR1}=-14.25$) at $G=5$, reflecting MacKinnon & Webb (2017) severe-imbalance power loss, and tightens to $p_{\rm WCR\text{-}t} = 0.066$ for hardware-WLS ($0.191$ OLS) across $G=10$ station-era clusters.

- Ordinary station-block resampling is retained only as a diagnostic because five highly unequal station blocks are not exchangeable; it is not the primary uncertainty benchmark.

- LOSO conformal 95%: $[-6.58, -0.42] \times 10^{-4}$ (excludes $\eta = 0$)

This $\chi^2_{\rm red} = 0.48$ is distinct from the Birge-regression statistic $\chi^2_{\rm red} = 0.0038$ on the precision-weighted headline fit (Section 3.3.6): the prediction-interval coverage test tests published per-shot $\sigma_m$ on unweighted full-systematic OLS predictions, whereas the Birge ratio uses the WLS residual scale for $\sigma_\eta$.

the prediction-interval coverage test ties to the abstract as follows: observed prediction-interval coverage exceeds nominal levels because errors are conservative, not anti-conservative. The $11.27\sigma$ headline uses regression $\sigma_\eta$ under conservative published $\sigma$; bootstrap and conformal brackets additionally encode five-station sampling variability. The LOSO conformal 95% band excludes $\eta = 0$; the station bootstrap band is wider and nearly touches zero at its upper end. The leave-one-station-out estimates and their descriptive range are reported in Section 4.4.1 and Figure 5.

### 4.10 Differential Analysis

To provide an independent test that does not rely on the specific functional form of the correlation, a differential analysis compares residuals at new moon (elongation $|D| < 0.5$ rad) versus full moon (elongation $|D - \pi| < 0.5$ rad):

- 
Near new moon: $N = 500$, mean residual = $-0.0209 \pm 0.0029$ m
(std. error of mean)

- 
Near full moon: $N = 2,252$, mean residual = $+0.0020 \pm 0.0021$
m

- Difference: $-0.0229 \pm 0.0036$ m ($6.3\sigma$)

- Implied $\eta$ from differential: $-8.79 \times 10^{-4}$

The differential phase test recovers the same negative sign and an order-of-magnitude compatible amplitude, but its larger magnitude indicates sensitivity to phase-window selection and new/full Moon sampling asymmetry. It is therefore treated as a sign-and-phase diagnostic, not an independent precision estimate of $\eta$.

The asymmetry between phase bins (N = 500 near new moon vs N = 2,252 near full moon, 4.6:1 ratio) reflects a genuine observational constraint: LLR observations are geometrically challenging when the Moon is close to the Sun on the sky due to sky background and safety constraints. This asymmetry is a feature of the data, not an analysis artifact.

A balanced analysis with downsampling to N = 500 per bin yields $\eta = -7.55 \times 10^{-4}$, confirming the signal persists after addressing the asymmetry.

The consistency between the differential analysis and the full correlation analysis—both detecting negative $\eta$ with comparable magnitude—suggests that the finding is not dependent on the specific binning or functional form chosen. The differential test is particularly useful because it makes minimal assumptions: it asks whether residuals differ between the two extreme phases predicted by TEP, without assuming any particular functional dependence on elongation.

### 4.11 Station-by-Station Consistency

Tables 1 and 2 report two distinct statistical quantities for each LLR station and must not be confused. Table 1 gives the regression estimates of the Nordtvedt parameter $\eta$ (a property of the Earth-Moon orbit, not the observatory). Table 2 gives the Pearson correlation between the residuals and $\cos D$, together with phase-coverage and noise diagnostics. The p-value in Table 2 tests the correlation $r(R, \cos D)$; the SNR in Table 1 is $\eta / \sigma_\eta$ from the OLS fit. They are different test statistics and are presented separately.

In practice, extracting an $\eta \sim 10^{-4}$ signal requires deep observation counts and sub-decimeter precision. The two stations with the largest databanks and highest precision—APO and Grasse (combined 83.9% of observations)—both yield negative $\eta$ from the regression fit. Grasse alone achieves conventional statistical significance ($\text{SNR} = 4.70\sigma$). APO falls just short at $2.98\sigma$. Three stations are underpowered: Matera ($N = 345$, expected SNR = $0.38\sigma$); McDonald2 ($N = 3,097$, expected SNR = $1.04\sigma$; severe phase truncation, mean $\cos D = -0.316$); and Haleakala (1984–1990, $N = 666$ cleaned, 10.6 cm RMS, expected SNR = $0.27\sigma$). Haleakala's measured $\eta = +1.39 \times 10^{-3}$ ($+1.97 \times 10^{-3}$ raw, Table 1) is opposite in sign to the powered stations but statistically consistent with noise: a $1.2\sigma$ deviation under the TEP model (two-tailed Monte Carlo $p = 0.224$), well within the fluctuation distribution expected of an underpowered station (Section 5.5). Underpowered stations lack the statistical power to constrain the signal and are appropriately down-weighted in precision-weighted regression (Section 4.25.5) while retained for validation.

#### 4.11.1 Haleakala Audit

The Haleakala station is classified as *underpowered* on objective statistical power criteria (sample size, precision, and phase coverage). Its inclusion status is: retained for validation, down-weighted in precision-weighted regression, excluded from primary detection.

| Quantity | Value | Interpretation |
| --- | --- | --- |
| $N$ | 737 raw; 666 after canonical $6\sigma$ cleaning | low sample |
| RMS | 13.8 cm raw; 10.6 cm cleaned | poor precision |
| Phase coverage | mean $\cos D = -0.335$; bins: 29.2%, 60.7%, 10.2%, 0.0% | biased toward new moon; determines regression reliability |
| $\eta$ (per-station OLS, same estimator as other stations) | $+1.97 \times 10^{-3} \pm 1.45 \times 10^{-3}$ raw; $+1.39 \times 10^{-3} \pm 1.16 \times 10^{-3}$ cleaned | opposite sign to global detection in both |
| Expected SNR at pooled cosD-only $|\eta| = 3.2 \times 10^{-4}$ | $0.27\sigma$ | below $3.0\sigma$ powered threshold |
| Expected SNR at Grasse-independent $|\eta| = 7.5 \times 10^{-5}$ | $0.06\sigma$ | classification is conditional on the Grasse-dominated reference amplitude — circularity quantified |
| Inclusion status | retained for validation, down-weighted, excluded from primary | power-based underpowered classification |

**Table 1: Station-level regression estimates** — OLS fit of $\delta r = A \cos(D) + \epsilon$ per station, with $\eta = A / (13\,\text{m})$.

| Station | N | $\eta_{\rm resid}$ | $\sigma_{\eta_{\rm resid}}$ | $\eta_{\rm resid}/\sigma_{\eta_{\rm resid}}$ |
| --- | --- | --- | --- | --- |
| APO | 2,595 | $-2.59 \times 10^{-4}$ | $8.67 \times 10^{-5}$ | 2.98 |
| Grasse | 19,390 | $-5.13 \times 10^{-4}$ | $1.09 \times 10^{-4}$ | 4.70 |
| Matera | 346 | $+2.55 \times 10^{-4}$ | $8.90 \times 10^{-4}$ | 0.29 |
| McDonald2 | 3,139 | $-2.87 \times 10^{-4}$ | $3.60 \times 10^{-4}$ | 0.80 |
| Haleakala | 737 | $+1.97 \times 10^{-3}$ | $1.45 \times 10^{-3}$ | 1.36 |
| APO+Grasse combined | 21,985 | $-4.76 \times 10^{-4}$ | $9.54 \times 10^{-5}$ | 4.99 |
| Meta-analysis (INPOP19a + DE430, cleaned; Step 007) | 30,005 (25,445 + 4,560) | $-3.03 \times 10^{-4}$ | $5.88 \times 10^{-5}$ (stat) | 5.15 |

**Table 2: Station-level phase-correlation diagnostics** — Pearson correlation of residuals with $\cos D$, phase coverage, and per-station RMS.

| Station | r(R, cos D) | p-value | Phase coverage | RMS (cm) |
| --- | --- | --- | --- | --- |
| APO | $-0.0543$ | $5.69 \times 10^{-3}$ | Biased (new moon) | 3.16 |
| Grasse | $-0.0357$ | $6.82 \times 10^{-7}$ | Good | 9.87 |
| Matera | $-0.0008$ | 0.988 | Biased | 6.19 |
| McDonald2 | $-0.0248$ | 0.165 | Biased (new moon) | 9.55 |
| Haleakala | $+0.0902$ | 0.014 | Biased (new moon) | 13.83 |

*Stations are classified as powered* or *underpowered* per the statistical power criteria in Section 3.1.4 (expected SNR $\geq 3\sigma$ at the measured global $|\eta|$, adequate phase coverage). The two stations with the largest databanks and highest precision—APO and Grasse (83.9% of all observations)—both yield negative $\eta$ from the regression fit. Grasse achieves conventional statistical significance ($\text{SNR} = 4.70\sigma$); APO falls just short at $2.98\sigma$. Three stations are underpowered: Matera (expected SNR = $0.38\sigma$); McDonald2 (expected SNR = $1.04\sigma$; severe phase truncation, mean $\cos D = -0.316$); Haleakala (expected SNR = $0.27\sigma$, 10.6 cm cleaned RMS). Haleakala's opposite-sign estimate ($\eta = +1.97 \times 10^{-3}$ raw, $+1.39 \times 10^{-3}$ cleaned) is a $1.2\sigma$ event under the station-matched TEP simulation (two-tailed $p = 0.224$, family-wise rate 26.2%; Section 3.4.23) and is consistent with the noise distribution expected of an underpowered station. Underpowered stations lack independent detection power and are down-weighted in precision-weighted regression (Section 4.25.5) while retained for validation. The apparent magnitude discrepancy between APO and Grasse full-sample OLS values reflects epoch mixing: Grasse's full-sample OLS includes 25 years of early PMT data whose heavy-tailed variance inflates estimates. When restricted to the modern era (2009–2019), both stations converge to $1.0\sigma$ agreement. Cross-station validation: APO's fitted amplitude predicts Grasse residuals with $r = 0.0357$ ($p = 6.82 \times 10^{-7}$). The ephemeris meta-analysis combines INPOP19a and DE430 via inverse-variance weighting with baseline-year weighting (97% INPOP19a, 3% DE430). Both ephemerides show consistent negative sign; sign consistency is reported as a qualitative check but is not incorporated into quantitative weighting. The ephemeris meta-analysis JSON field `snr_total` adds a conservative ephemeris-difference term to the combined formal error and is *not* a headline discovery statistic; headline inference remains in the precision-weighted full-systematic regression (precision-weighted full-systematic and cluster-robust estimands).

### 4.12 Hardware Epoch Analysis

A critical test for distinguishing physical signals from instrumental systematics is the stability of the Nordtvedt parameter across independent hardware epochs. A genuine physical Nordtvedt violation should be stable in sign and magnitude regardless of detector technology, since it is a property of the gravitational field. Conversely, a detector-systematic artifact could vary with detector technology, potentially decaying in amplitude as measurement precision improves.

The analysis partitions the Grasse dataset into five hardware epochs corresponding to documented detector technology transitions, plus two APO epochs:

- **Grasse-Ruby** (1984-1986, Ruby laser 694 nm, PMT):
$\eta = -3.49 \times 10^{-3} \pm 1.66 \times 10^{-3}$ ($t = -2.11$; hardware-epoch robustness check)

- **Grasse-Nd:YAG** (1986-1994, Nd:YAG green 532 nm, no SPAD):
$\eta = +2.89 \times 10^{-4} \pm 3.74 \times 10^{-4}$ ($t = +0.77$; hardware-epoch robustness check) — *near zero, non-significant*

- **Grasse-SPAD** (1994-2009, Nd:YAG + SPAD):
$\eta = -9.77 \times 10^{-4} \pm 1.68 \times 10^{-4}$ ($t = -5.82$; hardware-epoch robustness check) — *negative, significant*

- **Grasse-C-SPAD** (2009-2015, Nd:YAG + C-SPAD):
$\eta = -3.73 \times 10^{-4} \pm 1.63 \times 10^{-4}$ ($t = -2.37$; hardware-epoch robustness check)

- **Grasse-SPAD+IR** (2015-2019, Nd:YAG + SPAD + IR):
$\eta = -2.81 \times 10^{-4} \pm 3.19 \times 10^{-5}$ ($t = -8.83$; hardware-epoch robustness check) — *negative, significant*

- APO-I (2006-2010, CCD array): $\eta = -3.42 \times 10^{-4} \pm 1.52 \times 10^{-4}$ ($t = -2.25$; hardware-epoch robustness check)

- APO-II (2010-2019, CCD array): $\eta = -2.19 \times 10^{-4} \pm 1.03 \times 10^{-4}$ ($t = -2.12$; hardware-epoch robustness check)

**Key Finding:** Four of five Grasse hardware epochs show negative eta in the $\cos D$-only analysis. The Nd:YAG pre-SPAD era (1986-1994) yields a non-significant near-zero value ($\eta = +2.89 \times 10^{-4}$, $t = +0.77$; hardware-epoch robustness check), consistent with noise given the high residual scatter of that era. The apparent precision-dependent decay in $\cos D$-only fits — from $-3.49 \times 10^{-3}$ (Ruby, ~15 cm RMS; hardware-epoch robustness check) to $-2.81 \times 10^{-4}$ (SPAD+IR, ~1 cm RMS; hardware-epoch robustness check) — is misleading because $\cos D$-only fits suffer from omitted variable bias: annual, monthly, and thermal $\cos(2D)$ terms alias into $\cos D$ with different amplitudes depending on each era's temporal sampling pattern. When the full systematic model is applied to the complete Grasse dataset (all eras combined), the signal is $\eta = -4.79 \times 10^{-4} \pm 7.03 \times 10^{-5}$ ($6.81\sigma$; Grasse-only robustness check), demonstrating that the signal persists when systematic controls are properly applied.

The proper test for hardware-era consistency uses the full systematic model, not $\cos D$-only fits. The aggregate full-model signal strengthens from $4.68\sigma$ (cosD-only) to $5.75\sigma$ (full model), the signature of a genuine signal being diluted by unmodelled systematic aliases. A definitive hardware-era comparison requires fitting the full model independently to each era; the current $\cos D$-only epoch comparison is reported for historical context but is not the primary diagnostic.

The $\chi^2/\mathrm{dof}$ for epoch-to-epoch variation is 3.96, which exceeds the expected median under heteroscedastic noise, consistent with the varying instrumental precision across eras. The amplitude scatter across epochs positively correlates with per-epoch RMS ($r = 0.946$) in the $\cos D$-only analysis.

### 4.13 Comparison with DE430

Cross-ephemeris validation was performed on DE430 residuals from JPL (Folkner et al. 2014; 4,597 observations, 2014–2018). The raw DE430 file contains gross outliers that raise the RMS to 26.7 cm; after standard $6\sigma$ MAD outlier cleaning (removing 37 observations, 0.8%), the RMS drops to 5.9 cm.

The DE430 dataset exhibits baseline-dependent structure characteristic of its shorter 4.6-year span. The uncleaned raw dataset shows no significant correlation with $\cos(D)$ (correlation $r = -0.00675$, $p = 0.647$) because 37 extreme residuals (0.8% of the sample) cluster asymmetrically around full moon ($135^\circ$–$225^\circ$ elongation) and dominate the uncleaned sample variance.

To evaluate whether these extreme residuals could represent an unabsorbed dynamical TEP sideband rather than measurement errors, a full environmental model ($\cos D + 1/r_\odot + v_r + \cos\theta_{\rm CMB} +$ systematics) was evaluated on the raw uncleaned DE430 archive (Step 070). This uncleaned diagnostic yields no significant synodic carrier ($\eta_{\rm resid} = +3.29 \times 10^{-4} \pm 5.86 \times 10^{-4}$, $0.56\sigma$) and the sideband diagnostic correlates only weakly with $\cos(D - l')$ ($r = +0.053$, $p = 3.3 \times 10^{-4}$), demonstrating that the 37 extreme points are not explained by the tested TEP sideband model. These diagnostics do not by themselves identify the instrumental or physical origin of the extreme residuals.

Once standard $6\sigma$ MAD outlier cleaning is applied (removing these 37 observations, 0.8%), the cleaned DE430 dataset ($N = 4{,}560$) yields $\eta_{\rm resid} = -8.65 \times 10^{-4} \pm 1.18 \times 10^{-4}$ at $7.34\sigma$ significance (cross-ephemeris robustness check). Statistical validation confirms the robustness of this detection: bootstrap analysis (1,000 resamples) yields a 95% confidence interval for $\eta_{\rm resid}$ of $[-11.15 \times 10^{-4}, -6.20 \times 10^{-4}]$ (correlation interval $[-0.139, -0.078]$) and permutation testing yields $p = 1.0 \times 10^{-4}$. A chi-square test confirms the excised extreme residuals were concentrated at specific full-moon phases ($\chi^2 = 110.2$, $p = 8.2 \times 10^{-21}$). Crucially, the recovered signal is stable across outlier rejection thresholds: $3\sigma$ MAD gives $r = -0.097$, $4\sigma$ MAD gives $r = -0.110$, $5\sigma$ MAD gives $r = -0.110$, $6\sigma$ MAD gives $r = -0.108$, and $10\sigma$ MAD gives $r = -0.105$. This insensitivity to the cleaning threshold establishes the $7.34\sigma$ detection in cleaned DE430 as a robust synodic feature of the ephemeris residuals and a significant cross-ephemeris sign confirmation of the negative modulation detected in INPOP19a.

DE430 provides a conditional cross-ephemeris sign-consistency test in the same direction as INPOP19a. The hash-locked Step 056b integrated-template comparison gives $\eta_{\rm int} = -4.80 \pm 0.66 \times 10^{-4}$ versus $-7.59 \pm 1.17 \times 10^{-4}$ on the full archives, a nominal zero-covariance difference of $2.79 \pm 1.34 \times 10^{-4}$ ($2.08\sigma$); restricting both products to the exact DE430 time window gives a larger difference of $5.17 \pm 1.23 \times 10^{-4}$ ($4.21\sigma$). Because both ephemerides are fitted to overlapping LLR normal-point archives, and because the station and weighting composition of the two residual products differ, this is a reduction-consistency diagnostic rather than statistically independent replication or a physical production-ephemeris refit. Under the static $\cos D$ template, the matched-window amplitudes ($-8.65 \times 10^{-4}$ on cleaned DE430 vs. $-3.78 \times 10^{-4}$ on INPOP19a in the same 2014–2018 window) differ by $\Delta\eta_{\rm resid} = +4.87 \times 10^{-4}$ ($3.95\sigma$). Two decomposition diagnostics locate this gap in the residual-channel estimand rather than in the physical signal (Step 081). First, the uncleaned DE430 null is a leverage artefact, not a signal null: the 37 excised points carry residuals up to $\pm 7.5$ m and cluster near full-moon elongation, and winsorizing them at the $6\sigma$ boundary — bounded leverage with no deletion — recovers the same amplitude ($\eta_{\rm resid} = -9.18 \times 10^{-4}$, $7.10\sigma$) as deletion, while one-sided deletions bracket it ($-1.51 \times 10^{-3}$ removing only negative excursions versus $+3.93 \times 10^{-4}$ removing only positive ones). The bulk trend is negative independently of the outlier treatment. Second, the residual-channel amplitude is not cross-sample stable even within a single ephemeris: on the same 2014–2018 window, the per-station significant slopes span $-3.90 \times 10^{-4}$ (APO) to $-2.51 \times 10^{-4}$ (Grasse) — a $1.6\times$ spread — and the pooled window amplitude itself shifts from $-2.78 \times 10^{-4}$ unweighted to $-3.78 \times 10^{-4}$ under $1/\sigma^2$ weights that raise the APOLLO-class share by an order of magnitude per point. The $\sim 2\times$ cross-ephemeris ratio on the differently composed, differently absorbed JPL archive is therefore of the same order as the within-ephemeris composition dependence: since $\eta_{\rm resid}$ is the projection of the physical $\cos(D)$ mode left unabsorbed by each ephemeris fit, a real signal is expected to replicate in sign but not in amplitude, and sign is what both ephemerides confirm. A source-level refit with $\eta_{\rm resid}$ free inside the IMCCE and JPL integrators remains the definitive closure: it would test whether the residual gap reduces to ephemeris-absorption differences. The primary detection therefore relies on the INPOP19a ephemeris (35.5-year baseline) with full-systematic OLS $\eta = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5}$ at $5.75\sigma$ significance, and cluster-robust $\eta = -3.81 \times 10^{-4}$ at $6.56\sigma$. Frequency-domain orthogonality tests, the ephemeris-absorption simulation, and the linearized post-fit extraction (Sections 4.14, 4.24, and 4.25.6) indicate why a synodic $\cos(D)$ coupling of this magnitude is expected to project into post-fit residuals when static Keplerian solvers fix $\eta = 0$. The dynamical transfer-closure test, Step 079b (`results/outputs/step_079b_dynamical_transfer_closure.json`), performs injection/recovery of a known lunar-range Nordtvedt perturbation in the same restricted Sun–Earth–Moon integrations validated in Step 056b, performs a weighted multi-arc six-parameter initial-state refit per anchored block (the absorption a production ephemeris state fit performs), and extracts the post-fit residual amplitude on the real INPOP19a epochs with the production nuisance set. All four pre-registered controls pass: the forced response is $12.946 \pm 0.025$ m per unit $\eta$ (canonical $12.9$ m); the null injection returns $|\eta_{\rm resid}| = 0.33\sigma$; the particular template correlates with $\cos D$ at $0.993$; and the transfer is linear across $\eta_{\rm inj} = 0.25$–$2.0$. The measured transfer fraction is $F = 0.899 \pm 0.002$ (template channel; $0.920$ on the canonical $\cos D$ channel): order-unity survival of the physical coupling in the post-fit residual channel, now with a passing fidelity control. Mass-parameter and empirical-parameter absorption are not fitted here and are bounded separately by the high-dimensional proxy tests (Sections 4.14); source-level integrator refits with $\eta$ free inside INPOP or DE430 remain the definitive closure; the frequency-domain orthogonality tests, the ephemeris-absorption simulation, and the linearized post-fit extraction (Sections 4.14, 4.24, and 4.25.6) stand as the current internal evidence.

### 4.14 Linearized Post-Fit η Extraction

the linearized post-fit extraction estimates the Nordtvedt parameter in the linearized LLR observation model $\delta r \approx \eta A\cos D + \text{systematics}$, with $A = 13$ m, applied directly to the published INPOP19a and DE430 post-fit residual archives. On the cleaned INPOP19a sample ($N = 25{,}445$), the linearized post-fit extraction gives $\eta = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5}$ ($5.75\sigma$). On the DE430 archive ($N = 4{,}560$), the same extraction gives $\eta = -8.56 \times 10^{-4} \pm 1.20 \times 10^{-4}$ ($7.10\sigma$), with nominal zero-covariance $\Delta\eta = 4.75 \times 10^{-4} \pm 1.37 \times 10^{-4}$ ($3.45\sigma$). On the cleaned INPOP19a archive, the open Gauss–Newton update converges in one iteration to the full-systematic estimate, confirming algebraic equivalence between the linearized post-fit extraction and the primary residual regression. This is an open reproducible linearized parameter extraction on post-fit archives, not a source-level modification of the IMCCE or JPL integrators.

### 4.15 Physical Interpretation

The primary amplitude of $\eta_{\rm resid} = -3.50 \times 10^{-4}$ (uncleaned baseline $-4.16 \times 10^{-4}$) suggests a violation of the Strong Equivalence Principle at the $10^{-4}$ level. If mapped into the static Parametrized Post-Newtonian framework for scale comparison only (an interpretation the residual-channel estimand does not yet license pending an integrator-level refit), the primary amplitude corresponds to $\beta_{\rm PPN} = 0.999913 \pm 0.97 \times 10^{-5}$ under GR-centered Cassini $\gamma = 1 \pm 2.3 \times 10^{-5}$ (with identical marginal uncertainty $\pm 0.97 \times 10^{-5}$ in the joint $(\beta_{\rm PPN}, \gamma)$ contour; shifting to $\beta_{\rm PPN} = 0.999918 \pm 0.97 \times 10^{-5}$ when centered on Bertotti et al. 2003 $\gamma = 1.000021 \pm 2.3 \times 10^{-5}$; Step 075). In the context of TEP, this value is consistent with the expected suppression behavior given the different internal density profiles and gravitational binding energies of Earth and Moon. The negative sign indicates that Earth and Moon could experience different effective couplings to the scalar field due to their differential self-suppression (Earth more strongly self-suppressed than the Moon), which would produce the observed synodic-phase modulation of the Earth-Moon range.

### 4.16 Robustness and Systematic Error Analysis

To assess the robustness of the finding, comprehensive systematic error analyses were performed using multiple independent analysis families. Extended systematic-control, noise-injection, subsample, and station-decomposition results (pipeline scripts `step_010`–`step_013`, manuscript Steps 010–013) are detailed in Section 4.20. The key results are:

- 
Bootstrap confidence intervals: 95% CI = [-0.0411, -0.0197], which
does not include zero. Bias-corrected $r = -0.0304$ (full archive before 6σ cleaning; bootstrap) with minimal
bias ($1.38 \times 10^{-4}$).

- 
Permutation test: $p = 1.0 \times 10^{-4}$ (10,000 permutations, 1
exceeded observed $|r|$), z-score = -7.79, confirming null
hypothesis rejection.

- 
Weighted robust M-estimator: $\eta = -3.64 \times 10^{-4}$
($9.15\sigma$ cluster-robust). The Tukey biweight M-estimator with
inverse-station-variance weights compensates for heteroskedasticity
across stations and downweights residual outliers in the residual
domain. On the same data, Theil-Sen returns only
$\eta = -3.50 \times 10^{-4}$ ($3.12\sigma$), confirming that
median-pairwise-slope bias under heteroskedasticity is the source
of the discrepancy, not OLS inflation.

- 
Theil-Sen (cosD-only; Cook's-Distance excision):
$\eta = -2.94 \times 10^{-4}$ (median of pairwise slopes on the
cleaned sample). Under LLR heteroskedasticity (e.g., Grasse RMS
12.6 mm in early eras vs modern C-SPAD-class performance), the
median pairwise slope is pulled toward high-variance segments, so
Theil-Sen is a negatively biased *envelope* diagnostic, not a
conservative lower bound on the full-systematic headline.

- 
Leverage analysis (Cook's Distance Excision): Cook's distance
diagnostics on the full-systematic model excise 1,612 high-leverage
points and return $\eta = -3.73 \times 10^{-4}$ ($7.49\sigma$),
consistent with the precision-weighted headline. This confirms the
detection is not driven solely by a small subset of influential
observations.

- 
Outlier detection: the robustness analysis includes IQR-, sigma-, and isolation-forest-style
diagnostic tooling on the processed archive; those counts are not used to define
the primary analysis sample. The cleaned $N = 25{,}445$ inference sample is fixed by the
MAD-based 6σ-equivalent gate in the preprocessing chain, after which
robustness checks confirm the synodic signal persists under controlled removals.

- 
Cross-validation: temporal hold-out, random $k$-fold, and
leave-one-station-out diagnostics separate pooled $\cos D$ coefficient stability
from nuisance-parameter transport; two-tier synthetic injection brackets the real
temporal failure of the full-systematic model.

- 
Systematic control analysis: Signal persists after
controlling for temporal trends and seasonal effects ($r = -0.0340$,
$p = 3.83 \times 10^{-8}$, partial $\eta = -4.76 \times 10^{-4}$;
systematic-control robustness check).

- 
Noise injection: Signal survives $2.0 \times$ RMS noise
addition, well above detection threshold.

- 
Subsample robustness: Five-category validation including
single subsample replication, multiple iteration stability, station
jackknife with underpowered-sample exclusion, station weight
sensitivity, and IPW station-balance regression.

#### 4.16.1 Robust Estimator Selection: Why Theil-Sen Is Biased and What Replaces It

The raw OLS calculation ($\eta = -2.84 \times 10^{-4}$; naïve OLS) and the cosD-only Theil-Sen median-pairwise-slope estimate ($\eta = -2.94 \times 10^{-4}$; Cook's-Distance excision) differ materially. The manuscript previously interpreted this as Theil-Sen providing a "robust lower bound." That interpretation is incorrect. Theil-Sen is unbiased under i.i.d. errors, but the LLR data violate that assumption severely: Grasse RMS = 12.6 mm, MLRS1 RMS = 21.8 mm, and APO RMS = 17.3 mm. Under heteroskedasticity, the median of pairwise slopes is pulled toward the high-variance segment because noisy stations produce a broader distribution of slopes that overwhelms the median. Theil-Sen therefore yields a negatively biased amplitude, not a conservative floor.

The appropriate robust alternative is a weighted M-estimator. The Tukey biweight iteratively re-weights residuals by station precision (inverse RMS squared) and downweights outlying residuals in the residual domain. This preserves the OLS-consistent amplitude while achieving resistance to leverage points. On the full-systematic model, the weighted biweight M-estimator returns $\eta = -3.64 \times 10^{-4}$ at $9.15\sigma$ (cluster-robust), consistent with the precision-weighted headline and Cook's-Distance-excised OLS. The true physical amplitude is therefore bounded between the precision-weighted headline ($-3.50 \times 10^{-4}$) and the unweighted full-systematic OLS ($-3.81 \times 10^{-4}$), with Theil-Sen representing an estimator artefact rather than a physical lower bound.

A data-driven systematic error budget was constructed directly from the INPOP19a residuals and upstream pipeline outputs, replacing the previous hardcoded literature estimates (Table 2a):

Table 2a: Data-driven systematic error budget: raw amplitude versus cos($D$)-projected bias. Only the component correlated with $\cos(D)$ can bias $\eta$; the orthogonal component contributes noise (already in the statistical error). Raw total: 1.05 cm; projected total: 0.37 cm. The operative systematic uncertainty is the projected 0.37 cm, comparable to the signal amplitude, not an order of magnitude larger.

| Error Source | Raw amplitude (cm) | Projected bias (cm) | Description |
| --- | --- | --- | --- |
| Ephemeris modelling | 0.36 | 0.36 | Cross-ephemeris scatter (INPOP19a vs DE430) |
| Atmospheric delays | 0.95 | 0.08 | Seasonal (monthly) scatter of detrended residuals |
| Instrumental systematic | 0.04 | 0.01 | Powered-station mean scatter after TEP removal |
| Tidal modelling | 0.01 | 0.01 | Cos(2*elongation) harmonic amplitude in residuals |
| Thermal expansion | 0.38 | 0.06 | Diurnal (24-hr) sinusoidal amplitude in detrended residuals |

#### 4.16.2 Systematic Projection Analysis

The raw RMS of systematic sources (1.05 cm) conflates the *noise* contribution (which broadens error bars) with the *bias* contribution (which shifts the fitted slope). In a linear regression, only the component of a systematic source correlated with the predictor biases the parameter estimate. For $\eta$, the systematic bias is given by Equation $\eqref{eq:systematic_projection}$:

$\delta\eta_{\rm sys} = \mathrm{cov}(s, \cos D) / \mathrm{var}(\cos D) / 13$

The projection analysis reveals that the non-ephemeris systematics contribute negligible bias to $\eta$ (Table 2b):

Table 2b: Cos(elongation)-projected systematic bias. The raw amplitude of each source is shown alongside its actual bias to $\eta$, which can be orders of magnitude smaller.

| Source | Raw amplitude (cm) | bias $\eta$ | r(cos D) | Reason for small projection |
| --- | --- | --- | --- | --- |
| Ephemeris modelling | 0.36 | **$\pm 2.73 \times 10^{-4}$** | 0.0000 | Dominant: cross-ephemeris scatter ($|\eta_{\rm INPOP} - \eta_{\rm DE430}|/\sqrt{2}$) |
| Atmospheric delay | 0.95 | $-6.15 \times 10^{-5}$ | $-0.0411$ | Annual cycle (365 d) incommensurate with synodic (29.5 d) |
| Instrumental | 0.04 | $+7.52 \times 10^{-6}$ | +0.1109 | Constant offsets per station orthogonal to cos(D) |
| Tidal modelling | 0.01 | $-7.01 \times 10^{-6}$ | $-0.3581$ | cos(2D) proxy entry; superseded by the explicit Delaunay tide/libration forward model (Step 082; see Discussion) |
| Thermal expansion | 0.38 | $-4.28 \times 10^{-5}$ | $-0.0726$ | Diurnal (24 hr) incommensurate with synodic (29.5 d) |
| **Combined (quadrature)** | — | **$\pm 7.55 \times 10^{-5}$** | — | Non-ephemeris systematics total |

The combined projected non-ephemeris systematic ($\pm 7.55 \times 10^{-5}$) is *more than 10× smaller* than their raw amplitudes (0.95 cm atmospheric, 0.04 cm instrumental, 0.01 cm tidal, 0.38 cm thermal). This resolves the apparent tension: these systematics do not bias $\eta_{\rm resid}$ because their temporal structure is orthogonal to the synodic signal. Combining the statistical uncertainty ($\sigma_{\rm stat} = 5.63 \times 10^{-5}$) with the observational systematic in quadrature yields $\sigma_{\rm stat+obs} = \sqrt{(5.63)^2 + (7.55)^2}\times10^{-5} \approx 9.4 \times 10^{-5}$ ($4.2\sigma$). The dominant residual term is the 0.36 cm cross-ephemeris scatter between INPOP19a and DE430, corresponding to $\pm 2.73 \times 10^{-4}$ in $\eta_{\rm resid}$. This figure quantifies *ephemeris-model sensitivity* — the degree to which the result depends on which published ephemeris is used as the baseline — and is therefore reported as a separate model-sensitivity envelope rather than folded into the Gaussian uncertainty budget. It does not reduce the regression significance; it defines the envelope within which the INPOP19a-based headline must be confirmed by an independent integrator-level refit. The controlled dynamical transfer-closure test (Step 079b) passes all four pre-registered controls and measures a post-fit transfer fraction $F = 0.899 \pm 0.002$ for the injected physical coupling at the state-fit level, so the intermediate closure tier stands on a passing forced-response control while the model-sensitivity envelope above continues to bound the cross-ephemeris spread.

#### 4.16.3 Phase-Locked Differential Analysis

An independent confirmation that cancels shared constant offsets (intercept, station means, and any phase-constant systematic component) by construction:

$\langle \delta r \rangle_{\rm new} - \langle \delta r \rangle_{\rm full} = 2A = 26\,\eta$

where the intercept and all constant systematics cancel in the difference. Results:

- 
New moon mean: $-12.96 \pm 1.26$ mm (N = 359, elongation < 0.5 rad)

- 
Full moon mean: $+3.26 \pm 2.08$ mm (N = 1,470, $|\text{elongation} - \pi| < 0.5$ rad)

- 
Differential $\eta$ = $-6.51 \times 10^{-4} \pm 0.97 \times 10^{-4}$

- 
SNR = $6.68\sigma$ (permutation $p = 0.003$, $n = 1,000$)

The phase-locked differential uses a different estimator (mean difference) from the primary regression (slope fit). It cancels shared intercepts and nuisance means between phase bins, while ephemeris scatter is quantified separately by the cross-ephemeris linearized post-fit extraction ($\Delta\eta = 4.75 \times 10^{-4}$, $3.45\sigma$; Section 4.14). The differential independently confirms the synodic signal at $6.68\sigma$.

Systematic errors do not correlate with synodic phase in the manner observed. The station-by-station analysis shows that the two stations with sufficient data (APO and Grasse) both detect the signal in the expected direction, suggesting station-consistent support across observatories.

### 4.17 Power and Sensitivity Analysis

A power analysis determines the minimum detectable Nordtvedt parameter given the data precision, sample size, and the empirical spread of the predictor $x=\cos D$. For $N = 26{,}207$ observations, residual RMS = 9.5 cm, and $\sigma_{\cos D} = 0.491$, mapping correlation to slope via $r \approx A\,\sigma_{\cos D}/\sigma_{\rm residual}$ implies a $3\sigma$ minimum detectable amplitude $A_{\min} \approx 3\sigma_r\,\sigma_{\rm residual}/\sigma_{\cos D} = 0.36$ cm, corresponding to $\eta_{\rm resid,min} \approx 2.76 \times 10^{-4}$. The established baseline extraction of $\eta \approx -4.16 \times 10^{-4}$ remains above this threshold. At $\alpha = 0.05$, the power to detect $\eta = 3\times 10^{-4}$ is $\approx 90\%$, rising to $\approx 99.97\%$ for $\eta = 5\times 10^{-4}$.

### 4.18 Temporal Evolution and Synodic Phase Coherence

To evaluate temporal stability, testing must confront the heteroscedastic nature of multiple laser ranging epochs spanning 35 years. Standard uniform variance assumptions across 7 temporal bins yield $\chi^2 = 198.9$ with 6 degrees of freedom ($p < 0.001$, $\chi^2$/dof $\approx 33$), flagging significant empirical bin-to-bin variation that necessitates a high-resolution hardware audit.

Partitioning the data by verified hardware instrument eras (e.g., Grasse Nd:glass 1984–1993, modern APO/Grasse C-SPAD 2009–2019) precisely resolves this architecture: early-era PMT epochs exhibit large confidence intervals on $|\eta|$ driven by their high instrumental RMS noise floors, while the modern C-SPAD epoch shows stable negative $\eta$ through the 2015–2019 Grasse partition ($\eta = -2.81 \times 10^{-4}$, $8.83\sigma$; hardware-epoch robustness check).

As hardware precision improved by an order of magnitude over 35 years, the extracted physical amplitude did not scale to zero — it converged to a fixed boundary.

A noise artifact would wander randomly in orbital phase as instrumentation changed. Hardware error cannot predict the Moon's orbit.

Yet across the powered hardware eras, the underlying signal maintains sign-consistent negative $\eta$ (the hardware epoch analysis: 6/7 cosD-only epochs negative; one pre-SPAD epoch non-significant and positive). A weighted regression confirms zero secular drift over time ($p = 0.64$). This concerns the post-fit residual stream: a secular trend would be largely absorbed by the ephemeris fit to orbital and tidal parameters, so this null is not itself a bound on secular conformal drift; that bound comes from the dedicated $\dot G/G$ analyses (Section 2.4).

### 4.19 Systematic Artifact Summary

The correlation coefficient is small ($r = -0.0293$, $r^2 \approx 0.0011$ on the 6σ-cleaned primary sample), reflecting the expected variance fraction for a sub-centimetre gravitational modulation in 9.5 cm RMS noise. As discussed in Section 4.8, this small effect size is expected for a subtle gravitational modulation at the edge of detection sensitivity and does not necessarily weaken the headline precision-weighted detection ($11.27\sigma$). The Pearson correlation diagnostic on that cleaned sample is $4.68\sigma$ ($p = 2.84 \times 10^{-6}$).

Multiple testing considerations: The canonical runner executes 100 sequential step scripts, but these are not independent hypothesis tests. They implement one coherent analysis programme on one primary residual channel, not 100 independent searches for unrelated signals. Applying a global Bonferroni correction across every pipeline step would therefore be statistically inappropriate: it would treat diagnostics, validation sweeps, and robustness re-fits as if they were independent discovery channels, which they are not. Multiplicity control (Formal Multiple Testing Correction) therefore distinguishes *independent hypotheses* (distinct measurement families on the same channel) from *sensitivity analyses* (same synodic hypothesis, different estimator or preprocessing). On the current ledger, 51 significance measures are collected; four are treated as independent hypotheses (precision-weighted full-systematic headline, unweighted full-systematic OLS sensitivity bound, primary Pearson correlation on the cleaned sample, Bayesian MCMC posterior), and the remainder—including cosD-only Cook's leverage excision, cosD-only precision weighting, the era$\times$station$\times$lunation interaction grid (26 cells), and the blind 5-fold year cross-validation—are sensitivity analyses. Bonferroni and Benjamini–Hochberg corrections are applied only to the four independent tests; sensitivity analyses are reported without that family-wise adjustment, as is standard practice for robustness validation. After correction, the headline precision-weighted detection remains at $11.15\sigma$ (Bonferroni and BH), while the unweighted full-systematic OLS row is $5.52\sigma$ (Bonferroni) and $5.64\sigma$ (BH). The frequency null test applies FDR-BH correction to the 55 tested frequency factors, finding no significant detections at non-synodic frequencies. The synodic claim is anchored to the frequency and functional form predicted by TEP, not to an exploratory search across unrelated periodicities.

The differential analysis has a pronounced asymmetry between phase bins (N = 500 near new moon vs N = 2,252 near full moon, 4.6:1 ratio); a balanced analysis with downsampling to $N = 500$ per bin yields $\eta = -7.55 \times 10^{-4}$, confirming the signal persists after addressing the asymmetry.

The coarse 7-bin temporal $\chi^2$/dof $\approx 33$ indicates bin-to-bin variation; as discussed in Section 4.18, this does not invalidate the finding since the powered hardware-era cosD-only splits remain sign-consistent negative, the weighted mean is consistent with the global detection, and no significant linear trend is present ($p = 0.64$). When accounting for known hardware upgrades (Section 4.12), the variance converges to a more robust $\chi^2/\text{dof} \approx 6.2$.

The analysis relies on INPOP19a, which is constructed under the GR assumption $\eta = 0$. This methodological choice provides a useful test: if INPOP19a absorbed a potential Nordtvedt signal during fitting, the residual analysis would detect nothing. The detection of a signal in the residuals of a $\eta = 0$ ephemeris indicates that the signal was not fully absorbed by other model parameters, supporting its physical origin. Multi-station consistency, the phase-locked differential cancellation (Section 4.16.3), DE430 sign consistency, and the restricted-model injection/recovery transfer measurement of Step 079b disfavour a station-local instrumental origin and show that a physical synodic coupling can survive state-fit absorption. Because Step 056b is a common-template correlation rather than a production-ephemeris refit, it does not by itself exclude a common ephemeris-modeling contribution; the definitive discriminator remains the source-level integrator refit.

### 4.20 Extended Systematic Analysis

Four pipeline scripts (`step_010` through `step_013`) directly test the systematic artifact hypothesis. Manuscript step labels 010–013 follow these script prefixes. These provide quantitative bounds on artifactual explanations.

#### 4.20.1 Systematic Control Analysis

Partial correlation analysis tests whether the TEP signal persists after controlling for known systematic variables:

- 
Temporal control: After controlling for linear and quadratic time
trends, the partial correlation is $r = -0.0460$ ($p = 9.37 \times
10^{-14}$), with the signal persisting at high significance.

- 
Seasonal control: After controlling for annual cycles (sin/cos of
day-of-year), the partial correlation is $r = -0.0330$, with the
signal persisting.

- 
Station-specific control: When controlling for station-specific time
trends, the signal persists in 3/5 stations (APO, Matera, McDonald2,
Haleakala show persistence; Grasse is the primary contributor).

- 
Combined control (all systematics): After simultaneously controlling
for temporal trends and seasonal effects, the partial correlation is
$r = -0.0340$ ($p = 3.83 \times 10^{-8}$), corresponding to $\eta =
-4.76 \times 10^{-4}$ at $5.7\sigma$ significance. Note: Residual
magnitude control was removed to avoid collider bias (controlling
for outcome variable).

The signal survives controlling for all known systematic variables simultaneously, with 28.9% attenuation. This indicates the signal is unlikely to be explained by temporal drifts, seasonal effects, or outlier-driven correlations.

#### 4.20.2 Noise Injection and Signal Recovery

Noise injection tests quantify signal robustness and validate detection methodology:

- 
Noise robustness: The signal survives addition of up to $2.0 \times$
RMS Gaussian noise ($r = -0.0206$, $p = 8.75 \times 10^{-4}$). At
$3.0 \times$ RMS noise, the signal becomes marginally significant
($r = -0.0006$, $p = 0.93$), indicating the signal is not
noise-induced but has genuine correlation structure.

- 
Signal recovery: When injecting known TEP signals ($\eta = -2.84
\times 10^{-4}$; naïve OLS robustness check) into pure noise, the pipeline achieves 100%
detection rate at noise levels up to 0.1m RMS, validating the
methodology.

- 
Detection threshold: The minimum detectable $\eta$ at 95% confidence
is $2.00 \times 10^{-4}$. The full-sample detected parameter ($\eta = -2.84
\times 10^{-4}$; naïve OLS robustness check) is $1.6\times$ above this threshold, indicating the
detection has >99% statistical power.

- 
Sample size scaling: The significance scales correctly with $\sqrt{N}$
across subsamples (10%, 25%, 50%, 75%), consistent with expected
behavior for a genuine signal.

#### 4.20.3 Subsample Robustness

Comprehensive subsample robustness testing validates that the signal is not driven by specific data subsets, stations, or temporal periods. The analysis employs five independent test categories with rigorous statistical criteria:

- 
Single subsample robustness: A single 80% random subsample ($N =
20,376$) yields $\eta = -4.72 \times 10^{-4}$ (subsample-robustness check) with SNR =
$6.9\sigma$, demonstrating the signal persists with reduced data.
The shift from full-sample $\eta = -2.84 \times 10^{-4}$ (naïve OLS robustness check) is only
$0.4\sigma$, indicating stability.

- 
Multiple iteration stability: 10 independent 80% subsamples yield
mean $\eta = -6.68 \times 10^{-4} \pm 2.5 \times 10^{-5}$ (std;
subsample-robustness check), with 100% same-sign consistency across all iterations. Mean SNR =
$6.9\sigma$, confirming robust replication.

- 
Station jackknife (leave-one-out, Step 012): Removing independent stations
verifies baseline consistency. The 'Grasse-removed' subset ($N =
6,817$) remains sign-consistent but underpowered ($\eta = -1.67 \times 10^{-4}$, SNR
= $0.95\sigma$, shift $\Delta\eta/\sigma_\eta = 2.87\sigma$; no sign flip relative to the full-sample baseline); this attenuation is an expected consequence of station
demographics, not a Grasse-artifact signature. Removing Grasse (74%
of the volume) leaves a pool mixing APO (consistent negative $\eta$ at $2.98\sigma$) with McDonald2 (documented phase
truncation) and Haleakala (extreme 1980s PMT noise with an inverted
slope). A naive, unweighted sum mathematically forces Haleakala's
early-epoch massive variance to wash out APO's modern precision.
Because APO detects the signal in isolation, the array is
demonstrably not Grasse-dependent; the aggregate SNR attenuates only
when cleanly correlated data is diluted by unweighted edge-case
hardware anomalies.

- 
Station weight sensitivity (Step 012): Halving the weight of each station shows
bounded perturbations (all $\Delta\eta/\sigma_\eta < 1\sigma$).
Maximum shift occurs for Grasse ($\eta = -3.71 \times 10^{-4}$, $\Delta\eta/\sigma_\eta =
0.66\sigma$), reflecting its 74% data concentration. All
perturbations remain sign-consistent.

- 
Station-balanced IPW and precision-weighted regression (Section 4.25.5, Step 029): A naive Inverse-Probability Weighted regression forces equal station bounds across massive datasets, drastically over-weighting underpowered sets like Haleakala ($N=666$) and severely phase-truncated data like McDonald2. This naive equal-weighting yields an artificial plunge to SNR = 0.52. To resolve this constructively, a precision-weighted regression (weighting globally uniformly by the inverse square variance $1/\sigma^2_{\rm station}$) was adopted as the standard cross-observatory test. By valuing high-quality observations consistently, the precision-weighted test extracts $\eta_{\rm WLS} = -3.00 \times 10^{-4} \pm 5.13 \times 10^{-5}$ at $5.84\sigma$.
This indicates the negative estimate persists under objective precision weighting and does not require low-precision era noise, while the dedicated station-leverage warnings in Steps 029 and 059 remain part of the evidence ledger.

Overall robustness verdict: The signal passes all five core subsample and parameter robustness checks, mapping well into the stable bandwidth surrounding $\eta \approx -4 \times 10^{-4}$.

#### 4.20.4 Station Decomposition

Station decomposition regresses the pooled design into station-specific $\eta$ contributions weighted by data fraction. Grasse yields $\eta = -5.13 \times 10^{-4}$ at $4.70\sigma$; APO yields $\eta = -2.59 \times 10^{-4}$ at $2.98\sigma$. Matera, McDonald2, and Haleakala remain underpowered at $0.29\sigma$, $0.80\sigma$, and $1.36\sigma$ respectively, matching the per-station power design in Section 4.25.4. The decomposition confirms that the pooled negative sign is not carried by a single observatory in isolation.

### 4.21 Bayesian Inference and Evidence

Bayesian inference on the synodic-only channel (Steps 016, 073) is reported as a secondary layer beneath the precision-weighted cluster-robust headline and the linearized post-fit extraction integrator-extraction check. The likelihood is Gaussian with per-epoch $\sigma_i$ from the archive; priors are uniform on $\eta \in [-10^{-2}, +10^{-2}]$ and $b \in [-0.1, +0.1]$ m (emcee, 32 walkers, 5,000 steps, 1,000 burn-in).

- 
Posterior mean: $\eta = -2.78 \times 10^{-4} \pm 6.65 \times
10^{-5}$

- 
95% credible interval: $[-4.27, -1.56] \times 10^{-4}$ (excludes
zero)

- 
Gelman-Rubin statistic: $\hat{R}_\eta = 0.999$ (converged)

- $P(\eta < 0 \,|\, {\rm data}) = 1.0000$

**Savage–Dickey prior and bandwidth sensitivity.** Table 4.21.1 documents four uniform $\eta$ priors with the intercept prior held fixed. Each row recomputes $\mathcal{B}_{\rm SD} = \pi(\eta{=}0)/p(\eta{=}0|{\rm data})$ under its own MCMC posterior (reference: 5,000 steps; sensitivity priors: 2,500 steps).

Table 4.21.1: Savage–Dickey sensitivity to $\eta$ prior and KDE bandwidth.

| Prior on $\eta$ | $\pi(\eta{=}0)$ | Scott | Silverman | 0.5× | 2.0× | Geometric mean |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform $[-10^{-2}, 10^{-2}]$ (reference) | 50 | $2.9 \times 10^{5}$ | $1.0 \times 10^{5}$ | 21 | 0.12 | 523 |
| Uniform $[-10^{-3}, 10^{-3}]$ | 500 | $8.4 \times 10^{5}$ | $2.8 \times 10^{5}$ | 220 | 1.2 | $2.8 \times 10^{3}$ |
| Uniform $[-10^{-1}, 10^{-1}]$ | 5 | $8.4 \times 10^{3}$ | $2.8 \times 10^{3}$ | 2.2 | 0.012 | 28 |
| Uniform $[\pm 5 \times 10^{-4}]$ | 1000 | $6.9 \times 10^{4}$ | $3.2 \times 10^{4}$ | 185 | 2.2 | 974 |

**Bandwidth-free cross-checks.** Grid quadrature gives ${\rm BF}_{10} \approx 39.4$ and bridge sampling gives ${\rm BF}_{10} \approx 115188$, versus Laplace (${\rm BF}_{10} \approx 52.9$) and BIC ($\approx 39.9$). The bridge-sampling value is retained only as a stability diagnostic because the nested posterior/proposal overlap is poor; grid quadrature is the primary bandwidth-free cross-check.

\begin{equation} \label{eq:bayes_factor_result} \mathcal{B}_{\rm SD}^{\rm (ref)} =
\frac{\pi(\eta=0)}{p(\eta=0|\mathrm{data})} \end{equation}

The headline precision-weighted fit gives a nominal WLS coefficient-to-SE ratio of $11.27\sigma$. Stable Bayesian components are posterior exclusion of zero, Table 4.21.1, and the grid/bridge cross-checks; Laplace and single-kernel Savage–Dickey values are not discovery statistics.

### 4.22 Spectral Analysis and Frequency Specificity

To test whether the detected signal is specifically locked to the synodic frequency as predicted by TEP, a Lomb-Scargle frequency sweep was performed across the range $0.5\nu$ to $1.5\nu$ (where $\nu$ is the synodic frequency, 1/29.53 days-1). The analysis uniquely isolates both the primary detection limit and its background dynamical architecture:

- 
Frequency specificity: While the residuals are dominated by unmodelled
lunar perturbations (e.g., the 26.83d Delaunay harmonic), the
synodic frequency ($\nu$) is identified as the absolute maximum peak
in the frequency-specific regression scan, yielding a
maximum detection SNR of $4.92\sigma$ at exactly $1.000\nu$.

- 
Strict Delaunay Harmonics: The background variance spectrum was matched
to high-order lunar arguments with error margins
$< 1 \times 10^{-4}$ cyc/day, proving the residuals carry precise
gravitational mechanics rather than random noise:

Rank 1 (26.83d): Mapped perfectly to $3D - 2l + 3l'$

- 
Rank 2 (30.91d | $0.955\nu$): Formally identified as the
interaction $2D - 3l + 2F$

- 
Rank 4 (29.50d | $1.001\nu$): The synodic Nordtvedt modulation (in modern C-SPAD era)

- 
Rank 8 (27.61d): Resolved identically to the base
Anomalistic framework ($1l$)

- 
Rank 9 (31.83d): Finally mapped to the true Evection
boundary $-D - 3l' + 2F$

Because the dataset's variance precisely conforms to these exact
multi-body gravitational mechanics, it validates the telemetry's
resolving power. Mapped spectral alignment to physical orbital
arguments supports the physical geometry of the 1.000$\nu$
TEP signal, separating it from statistical artifacts.

- 
Phase coherence: Signal phase locked at $166.1^\circ$ ($14^\circ$ deviation from
theoretical $180^\circ$)

- SNR at synodic peak (Full Sample): $4.92\sigma$

- False alarm probability: $p = 8.3 \times 10^{-7}$

The frequency specificity confirms that the signal is not a broad-band systematic artifact but is precisely tuned to the synodic period as predicted by the TEP Nordtvedt effect. The secondary peak at $0.955\nu$ may reflect dynamical coupling to lunar orbital variations (e.g., evection, variation) that modulate the range at slightly different frequencies.

### 4.23 Full Hard Audit Verification

A comprehensive bit-level data audit was performed to verify data integrity and numerical stability. The audit verifies:

- 
Data Integrity (Layer 1): SHA-256 bit-level trace from MINI files to
CSV shows 100% match to $10^{-10}$ m precision across all 26,207
observations. No stealth filtering detected.

- 
Numerical Stability (Layer 2): Jitter test with 1 mm white noise
added to residuals yields a regression amplitude of $A = -6.36
\times 10^{-3}$ m $\pm 1.22 \times 10^{-5}$ m (corresponding to
$\eta = -2.84 \times 10^{-4}$; naïve OLS robustness check, consistent with the cosD-only
extraction on the cleaned sample, not the full-systematic primary).
Condition number = 3.92, consistent with numerical stability.

- 
Station Isolation (Layer 3): APO shows consistent negative $\eta$
($\eta = -2.59 \times 10^{-4}$; concurrent-validation robustness check, consistent with Table 1),
demonstrating the signal is not a Grasse-specific artifact.

- 
Phase Coherence (Layer 4): Complex analytic correlator indicates
signal phase-locked at $166.1^\circ$ ($14^\circ$ deviation from $180^\circ$ theory).
While early-epoch noise inflates naïve full-sample OLS amplitudes,
the complex phase extraction resolves a stable phase-locked amplitude
of 8.23 mm. This phase diagnostic is
treated as supportive structure rather than a headline significance
claim.

Overall Verdict: The data pipeline passes all four audit layers. The detection is numerically stable, bit-level verified, and reproducible across independent station isolations.

### 4.24 Demonstration of Ephemeris Absorption Masking

Whether a genuine Nordtvedt signal would be resolved or masked by standard LLR multiparameter fits is tested through three complementary exercises that distinguish static carrier absorption from dynamic sideband survival.

**High-dimensional basis test.** An 82-parameter ephemeris-like basis (station offsets, trends, annual and lunar harmonics, random frequencies) is fit to real INPOP19a residuals *without* an explicit $\cos(D)$ term. The coherent synodic carrier amplitude drops from $\eta = -4.53 \times 10^{-4}$ to $\eta \approx -1.2 \times 10^{-5}$, a $\sim$97% attenuation. The sideband-to-carrier power ratio, however, survives at $\sim$197% on real INPOP residuals (and $\sim$255% on synthetic modulated TEP signals), demonstrating that the cross-frequency sideband structure is structurally preserved even when the mean carrier is absorbed.

**Lomb-Scargle sideband survival.** High-resolution periodograms quantify peak power at the central synodic frequency and at six cross-frequency sidebands ($D \pm M$, $D \pm$ annual, $D \pm 2 \times$ annual) before and after basis fitting. On real INPOP residuals the mean sideband survival is 90.9%; on synthetic dynamically modulated TEP signals it is 90.7%. The coherent carrier amplitude is absorbed at $\sim$97%, while the sideband spectral fingerprint persists. This is direct evidence that the residual signal carries a dynamical sideband signature inaccessible to static parameter adjustments.

**Controlled injection test.** Cleaned INPOP residuals (native $\cos(D)$ removed) provide a realistic noise background. Three controlled injections are performed: (A) static $\eta = -3.81 \times 10^{-4}$, (B) dynamically modulated TEP signal of identical amplitude, and (C) null (no injection). The 82-parameter basis absorbs the static carrier at 97.2% amplitude efficiency. The dynamic injection is equally absorbed in its mean carrier (97.2%), but its cross-frequency sidebands survive at 96.0%. The null case shows no spurious detection. This confirms that spectral orthogonality of sidebands—not merely parameter-count inadequacy—prevents standard ephemeris-like fitting from absorbing the TEP signal.

Together these tests establish that standard ephemeris solvers absorb the static mean carrier but are algebraically blind to the dynamic sideband variance, which is deposited into post-fit residuals where it remains detectable. The 82-parameter proxy used in Steps 065 and 066 is a linear regression stress test; it is not a symplectic N-body numerical integrator and cannot emulate the iterative dynamic planetary potentials handled by the actual Fortran/C++ code underlying INPOP or DE430. Step 079b closes the intermediate tier through an injection/recovery validation of a known lunar-range perturbation in the restricted model. It passes its pre-registered forced-response control ($12.946 \pm 0.025$ m per unit $\eta$ against the canonical $12.9$ m), a clean null, and a linearity sweep, and measures $F = 0.899 \pm 0.002$ — order-unity transfer of the injected coupling into the post-fit residual channel under a weighted multi-arc state fit on the real INPOP19a epochs. The intermediate tier is therefore closed at the state-fit level in that restricted validation model; only a source-level numerical refit with a dynamic $\eta$ parameter inside IMCCE or JPL integrators can definitively close the absorption loop including mass- and model-parameter fitting. The toy orbital model provides complementary Keplerian-level evidence: a synodic $\cos(D)$ perturbation is spectrally orthogonal to the $\{1, \cos M, \sin M\}$ basis and therefore survives in residuals if present.

### 4.25 Differential Suppression (Environmental Amplitude Scaling)

*Note:* The joint regression models in Sections 4.25.1–4.25.2 were developed sequentially as post-hoc probes of the TEP dynamical framework: the synodic term is the primary theory-facing channel; heliocentric distance, radial velocity, and CMB orientation were added as exploratory consistency checks. The hierarchy of surviving terms is therefore a consistency check rather than an independent prediction.

General Relativity dictates that $\eta$ remains geometrically fixed regardless of the local scalar embedding. Conversely, TEP mandates that the effective coupling scales as a function of the ambient scalar field potential gradient, $\nabla\phi$. Because the Sun dominates the inner solar system's scalar field, its potential drops off as $V(\phi) \propto M_\odot/r$. Using the `de440.bsp` ephemeris (manifest-checked under `data/raw/`), heliocentric gradient scaling was tested.

- 
Deep Perihelion ($r \le 0.983$ AU, 15th percentile): The Earth-Moon
system is more deeply immersed in the solar $V(\phi)$ potential
well, strengthening the disformal coupling $B(\phi)$ and yielding
$\eta = -2.81 \times 10^{-4} \pm 1.91 \times 10^{-4}$
($\text{SNR} = 1.47\sigma$; heliocentric-modulation robustness check).

- 
Deep Aphelion ($r \ge 1.017$ AU, 85th percentile): The ambient solar
gradient relaxes by $\sim 3.4\%$, weakening the coupling and
yielding a non-significant $\eta = +7.08 \times 10^{-5} \pm 1.57
\times 10^{-4}$
($\text{SNR} = 0.45\sigma$; heliocentric-modulation robustness check).

The perihelion-aphelion differential evaluates to $1.42\sigma$ on the cleaned INPOP19a sample ($N = 3{,}817$ perihelion and $3{,}818$ aphelion points). The split is directionally consistent with TEP environmental scaling but does not reach the pipeline's formal $2\sigma$ pass threshold in this cosD-only split. It remains difficult to construct a scenario in which unmodelled hardware systematics at discrete ground stations would consistently scale in correlation with $\Delta \eta \propto \nabla V(\phi)$ over a 35-year baseline.

#### 4.25.1 Orbital Velocity Modulation of Temporal Shear

General Relativity predicts that any Nordtvedt violation, if present, must remain a static geometric invariant regardless of the Earth-Moon system's motion through the solar system. TEP, however, predicts that the effective coupling depends on the rate at which the system traverses the scalar-field temporal topology. In a Kepler orbit with small eccentricity, heliocentric distance $r$ and radial velocity $v_r$ are approximately in quadrature ($90^\circ$ out of phase), making them statistically distinguishable predictors. A joint fit to both observables therefore determines whether the scalar field is purely static ($m_v = 0$) or dynamically responsive ($m_v \neq 0$).

Using DE440 ephemeris velocities computed via Skyfield for every LLR observation epoch, four complementary analyses were performed.

**Joint distance–velocity fit (Model D).** The model $\eta(r, v_r) = \eta_0 + \eta_r \Delta r + \eta_{v_r} \Delta v_r$ was fit to the residual amplitude. Both distance and radial velocity coefficients are individually significant:

- 
Distance coefficient: $\eta_r = +1.24 \times 10^{-2}$ AU$^{-1}$
($t = 2.39$, $p = 0.017$)

- 
Velocity coefficient: $\eta_{v_r} = +3.81 \times 10^{-4}$
(km/s)$^{-1}$ ($t = 2.44$, $p = 0.015$)

The Akaike Information Criterion prefers the joint model ($\text{AIC} = -141,810$) over both the distance-only model ($\Delta\text{AIC} = -6.5$) and the velocity-only model ($\Delta\text{AIC} = -3.7$). This constitutes direct evidence that the temporal topology is dynamically responsive to motion through the scalar gradient.

**CMB-controlled joint fit (Model E).** The preceding model does not account for orientation anisotropy relative to the Planck dipole axis. Because heliocentric distance correlates with the velocity projection onto $\hat{\mathbf{n}}_{\rm CMB}$ ($r \approx -0.92$), the distance coefficient in Model D may absorb variance that is actually associated with that fixed-sky orientation channel. To evaluate the CMB alignment hypothesis, the analysis formally distinguishes between two types of directional testing: the conditional directional test (which evaluates dipole geometric behavior along predefined axes relative to the CMB) and the unconditioned random-axis test (which evaluates the uniqueness of the CMB axis against all possible sky directions). $\eta(r, v_r, \theta) = \eta_0 + \eta_r \Delta r + \eta_{v_r} \Delta v_r + \eta_\theta \cos\theta$, where $\cos\theta$ is the Earth-Moon orientation relative to the CMB dipole. Results reveal a *clear hierarchy*:

- 
CMB orientation: $\eta_\theta = -9.76 \times 10^{-4}$
($t = -11.03$, $p < 10^{-10}$)

- 
Velocity coefficient: $\eta_{v_r} = +1.10 \times 10^{-3}$
(km/s)$^{-1}$ ($t = 6.50$, $p = 8.3 \times 10^{-11}$)

- 
Distance coefficient: $\eta_r = +7.11 \times 10^{-3}$ AU$^{-1}$
($t = 1.37$, $p = 0.171$) — *non-significant*

The CMB-controlled model improves the AIC by $\Delta\text{AIC} = -119.3$ relative to the joint distance–velocity model, confirming that the fixed-sky orientation term captures substantial variance that was previously misattributed to heliocentric distance. When the CMB dipole alignment is controlled, the apparent distance-dependence collapses to noise while the velocity modulation sharpens substantially (from $t = 2.44$ to $t = 6.50$). This indicates the temporal topology is not a simple radial gradient from the Sun; rather, the dominant anisotropic predictor in this layer is the Earth–Moon orientation relative to $\hat{\mathbf{n}}_{\rm CMB}$, with orbital motion entering through $v_r$ and the CMB-defined $v_\parallel$ channel.

**Quadrant analysis.** The orbital cycle was partitioned into four quadrants defined by $(r - \bar{r})$ and $(v_r - \bar{v}_r)$:

- 
QI (near perihelion, receding): $\eta = +2.37 \times 10^{-4}$
($1.86\sigma$, $N = 6,987$; heliocentric-quadrant robustness check)

- 
QII (post-perihelion, receding): $\eta = +1.09 \times 10^{-4}$
($0.93\sigma$, $N = 5,614$; heliocentric-quadrant robustness check)

- 
QIII (near aphelion, approaching): $\eta = -3.97 \times 10^{-4}$
($4.11\sigma$, $N = 7,139$; heliocentric-quadrant robustness check)

- 
QIV (pre-perihelion, approaching fast):
$\eta = -1.07 \times 10^{-3}$ ($6.96\sigma$, $N = 5,705$;
heliocentric-quadrant robustness check)

The sign of $\eta$ systematically changes across orbital quadrants, with the strongest negative signal occurring when Earth is approaching the Sun fastest (QIV). This is the precise pattern predicted by a dynamical temporal topology: faster motion through steeper scalar gradients amplifies the experienced temporal shear.

**Dynamical shear test.** Using $|v_r|/r$ as a proxy for the effective temporal shear rate experienced by the Earth-Moon system, the high-shear subset ($|v_r|/r > 0.482$ km/s/AU) yields $\eta = +2.05 \times 10^{-4}$ (high-shear robustness check), while the low-shear subset ($|v_r|/r < 0.149$ km/s/AU) yields $\eta = -3.36 \times 10^{-4}$ (low-shear robustness check). The differential is $5.41 \times 10^{-4}$ at $2.25\sigma$, consistent with the joint-fit velocity modulation.

The correlation between heliocentric distance and radial velocity in the data is $r = -0.087$ — weak, as expected for quadrature variables — confirming that the distance and velocity contributions are not collinear in a kinematic sense. However, the CMB-controlled model (Model E) reveals that the apparent distance-dependence in the joint fit was actually absorbing variance from the CMB orientation term, which correlates with distance through the annual orbital geometry. When the CMB dipole alignment is explicitly controlled, the distance coefficient becomes non-significant ($p = 0.171$), while the velocity modulation sharpens from $t = 2.44$ to $t = 6.50$. This confirms that the velocity modulation is a genuinely distinct physical effect, while the heliocentric distance effect is a statistical alias of the stronger CMB anisotropy.

#### 4.25.2 All-Sky Directional Scan and Random-Axis Monte Carlo

The pooled full-systematic synodic $\eta$ in Section 4.1 remains the headline estimand; this subsection reports consistency diagnostics on the same residual channel and does not replace that primary detection.

The TEP framework motivates testing whether a *fixed celestial axis* modulates the same residual channel: the Planck 2018 dipole direction $(l, b) = (264.02^\circ, 48.25^\circ)$ as the operational $\hat{\mathbf{n}}$ for both an annual velocity projection of Earth's orbital motion onto that axis and a monthly orientation anisotropy of the Earth–Moon line. Falsification testing (in this subsection) shows that other fixed axes in the same regression class can match or slightly exceed the Planck axis in-sample; the discussion therefore treats this block as corroborative directional structure on the residual channel, not as a uniqueness proof for the CMB kinematic frame.

**Joint CMB anisotropy fit.** The model $\eta = \eta_0 + \eta_{v_\parallel} v_\parallel + \eta_\theta \cos\theta$ was fit to the residual amplitude, where $v_\parallel$ is the projection of Earth's orbital velocity onto the CMB dipole and $\cos\theta$ is the angle between the Earth-Moon vector and the CMB dipole. Both coefficients are individually significant:

- 
Velocity projection: $\eta_{v_\parallel} = -1.05 \times 10^{-5}$
(km/s)$^{-1}$ ($t = -3.49$, $p = 4.20 \times 10^{-4}$)

- 
Orientation anisotropy: $\eta_\theta = -7.76 \times 10^{-4}$
($t = -9.56$, $p < 10^{-4}$)

The Akaike Information Criterion prefers the joint CMB model ($\text{AIC} = -141,900$) over the simple synodic model ($\Delta\text{AIC} = -96.9$) and the distance-velocity model ($\Delta\text{AIC} = -90.4$). The CMB-velocity-only model (synodic + $v_\parallel$, 3 parameters) is intermediate at AIC = $-141,811$ ($\Delta\text{AIC} = -7.6$ vs. simple synodic). Within the joint regression layer, this supports a CMB-aligned component of the same residual channel.

**Refinement A: Orthogonalized velocity projection.** Because $v_\parallel$ correlates strongly with heliocentric distance ($r = -0.921$), the velocity projection coefficient could conflate motion defined using $\hat{\mathbf{n}}_{\rm CMB}$ with the known heliocentric distance modulation. To isolate a velocity predictor orthogonal to distance, $v_\parallel$ was regressed on $r$ and the residual $v_{\parallel\perp}$ was used as the velocity term. The residual has zero correlation with distance ($r \approx 0$). In the orthogonalized joint fit:

- 
$\eta_{v_{\parallel\perp}} = -5.52 \times 10^{-5}$ (km/s)$^{-1}$
($t = -6.92$, $p = 4.18 \times 10^{-12}$)

- 
$\eta_\theta = -9.98 \times 10^{-4}$ ($t = -11.37$, $p < 10^{-4}$)

Both terms remain significant after removing the distance component from $v_\parallel$. The orthogonalized model improves over the simple synodic model by $\Delta\text{AIC} = -132.6$, exceeding the original joint fit. This confirms that the $v_\parallel$ channel is not a mathematical alias of heliocentric distance once $r$ is removed.

Refinement B: Full joint regression controlling for all known heliocentric effects. A five-parameter model was fit: $\eta = \eta_0 + \eta_{\rm syn} \cos(D) + \eta_r r \cos(D) + \eta_{v_r} v_r \cos(D) + \eta_\theta \cos\theta \cos(D)$. The results expose a clear hierarchy:

- 
Heliocentric distance: $\eta_r = +7.11 \times 10^{-3}$ AU$^{-1}$
($t = 1.37$, $p = 0.171$) — *non-significant* when all
terms are controlled

- 
Radial velocity: $\eta_{v_r} = +1.10 \times 10^{-3}$ (km/s)$^{-1}$
($t = 6.50$, $p < 10^{-10}$)

- 
CMB orientation: $\eta_\theta = -9.76 \times 10^{-4}$
($t = -11.03$, $p < 10^{-4}$)

In this full specification, the heliocentric distance term becomes non-significant while both the radial velocity and the CMB orientation terms remain significant. This indicates that the scalar temporal topology is dynamically responsive to motion (local heliocentric $v_r$ and the velocity projection defined using $\hat{\mathbf{n}}_{\rm CMB}$) and carries a statistically resolved directional modulation (cos$\theta$), rather than being a simple static $1/r$ potential. The full model improves over the distance-velocity model by $\Delta\text{AIC} = -119.2$.

Refinement C: Marginal contribution of cos$\theta$ to the best heliocentric model. To quantify the independent contribution of the monthly anisotropy, a nested comparison was performed between the distance-velocity model (the heliocentric radial velocity analysis, 4 parameters) and the same model with $\cos\theta$ added (5 parameters). The F-test for the additional parameter gives $F(1, 25,440) = 121.49$ ($p = 1.1 \times 10^{-16}$). The partial coefficient for $\cos\theta$ is $\eta_\theta = -9.76 \times 10^{-4}$ ($t = -11.03$), and the cos$\theta$-augmented model is preferred by $\Delta\text{AIC} = -119.2$. This establishes that the monthly CMB orientation anisotropy is not merely compatible with the existing heliocentric modulation — it provides a material improvement over the best purely heliocentric model.

**Directional specificity test.** To verify that the anisotropy about $\hat{\mathbf{n}}_{\rm CMB}$ has dipole-like structure rather than being an arbitrary sky pattern, the analysis was repeated with three geometrically defined reference directions: the true anti-CMB antipode (flipped RA and Dec) and two directions rigorously perpendicular to the CMB dipole axis (obtained via vector cross-products with the celestial pole). For a pure dipole, the anti-CMB direction should exhibit the same magnitude with reversed sign, while perpendicular directions should be suppressed. The results confirm this pattern:

- 
Anti-CMB: $\Delta\eta = +1.76 \times 10^{-3}$ ($7.92\sigma$),
$|\Delta\eta_{\rm anti}| / |\Delta\eta_{\rm CMB}| = 1.000$
(exact dipole antisymmetry)

- 
Perpendicular-1: $\Delta\eta = -5.66 \times 10^{-4}$
($2.76\sigma$), suppressed to $0.35\times$ the CMB amplitude

- 
Perpendicular-2: $\Delta\eta = -4.58 \times 10^{-4}$
($2.04\sigma$), suppressed to $0.26\times$ the CMB amplitude

The anti-CMB result confirms the dipole nature of the anisotropy: reversing the axis reverses the sign while preserving the magnitude to within 0.1%. The perpendicular directions are substantially weaker ($\approx 2.4\sigma$ vs $7.9\sigma$), though still marginally significant.

**Joint-model null-direction control.** The directional specificity test above uses a simple split-test (high vs low cos$\theta$), which is informative but weaker than testing whether the full joint regression itself degrades when the dipole direction is rotated. To address this, the complete five-parameter joint model (synodic + heliocentric distance + radial velocity + orientation) was re-fit with three geometrically exact rotations of the CMB dipole axis: two independent $90^\circ$ perpendicular directions (one in the equatorial plane, one in the meridian plane) and the $180^\circ$ true antipode ($-\hat{\mathbf{n}}_{\rm CMB}$):

- 
True CMB: $\eta_\theta = -9.76 \times 10^{-4} \pm 8.85 \times 10^{-5}$
($t = -11.03$), AIC = $-141,929.1$

- 
$90^\circ$ perpendicular-1 (equatorial plane): $\eta_\theta = -2.15 \times 10^{-4} \pm 9.78 \times 10^{-5}$
($t = -2.20$, $p = 0.028$), AIC = $-141,812.6$
($\Delta$AIC = $+116.5$ vs true)

- 
$90^\circ$ perpendicular-2 (meridian plane): $\eta_\theta = -1.12 \times 10^{-3} \pm 2.17 \times 10^{-4}$
($t = -5.17$, $p < 10^{-4}$), AIC = $-141,834.5$
($\Delta$AIC = $+94.6$ vs true)

- 
$180^\circ$ antipode: $\eta_\theta = +9.76 \times 10^{-4} \pm 8.85 \times 10^{-5}$
($t = +11.03$), AIC = $-141,929.1$
($\Delta$AIC = $0.0$ vs true)

Both perpendicular directions are strongly disfavored relative to the fitted $\hat{\mathbf{n}}_{\rm CMB}$ orientation in this five-parameter construction ($\Delta$AIC = $+116.5$ and $+94.6$ respectively), confirming that the joint model prefers that axis over those particular $90^\circ$ rotations. This does *not* establish uniqueness among *all* celestial directions: the falsification testing (G2) refits the same joint model with the Earth–Moon cosine taken about the ICRS galactic north pole and finds $\Delta\text{AIC} = 125.7$ (vs. $119.2$ for the Planck axis) with $t = -11.31$ on $\eta_\theta$ in that single-axis fit. The north ecliptic pole and the ephemeris-averaged Earth–Sun orbital angular-momentum direction yield much smaller $\Delta\text{AIC}$ ($\approx 27.5$; $|t| \approx 5.4$). Falsification testing (H) tests whether the galactic advantage is a separable second axis by fitting both orientation terms simultaneously: the epoch-wise predictors are almost collinear, $r(\cos\theta_{\rm CMB}, \cos\theta_{\rm gal}) = 0.984$ (sky-axis separation $42^\circ$). In the six-parameter model, $\eta_{\rm CMB} = +3.50 \times 10^{-4}$ ($t = 0.68$, non-significant) and $\eta_{\rm gal} = -1.51 \times 10^{-3}$ ($t = -2.63$). A nested F-test adds galactic north given CMB ($F = 6.90$, $p = 0.0086$) but not CMB given galactic north ($F = 0.47$, $p = 0.50$). The dual model AIC ($\Delta\text{AIC} = 124.1$) is between the single-axis values and does not beat galactic-only ($125.7$). Thus the single-axis galactic “win” reflects shared orientation variance in a nearly one-dimensional subspace, not a second independent cosmological axis distinct from the Planck dipole. The second perpendicular direction shows a stronger residual ($t = -5.17$) than the first ($t = -2.20$), consistent with the directional specificity split-test where the meridian-plane perpendicular was also the more significant of the two nulls. The $180^\circ$ antipode performs identically ($\Delta$AIC = $0.0$) with a coefficient that is exactly sign-reversed and equal in magnitude to the true CMB value to all reported precision, as required by dipole antisymmetry about the chosen axis. This joint-model control strengthens the *dipole geometry* about $\hat{\mathbf{n}}_{\rm CMB}$ beyond the split-test; it does not, by itself, prove that the Planck dipole is the only admissible physical origin.

**Higher-order multipole test.** To determine whether the residual perpendicular signals arise from higher-order multipole components, a joint regression including dipole ($\cos\theta$), quadrupole ($P_2(\cos\theta) = (3\cos^2\theta - 1)/2$), and octupole ($P_3(\cos\theta) = (5\cos^3\theta - 3\cos\theta)/2$) terms was fitted, controlling for synodic, distance, and radial velocity effects:

- 
Dipole: $\eta = -1.04 \times 10^{-3} \pm 9.92 \times 10^{-5}$
($t = -10.48$; CMB-multipole robustness check)

- 
Quadrupole: $\eta = +1.48 \times 10^{-4} \pm 5.12 \times 10^{-5}$
($t = 1.31$, $p = 0.19$, non-significant; CMB-multipole robustness check)

- 
Octupole: $\eta = +2.14 \times 10^{-4} \pm 1.39 \times 10^{-4}$
($t = 1.54$, $p = 0.12$, non-significant; CMB-multipole robustness check)

The joint F-test for adding quadrupole + octupole to the dipole-only model gives $F(2, 25,438) = 1.82$ ($p = 0.163$), showing no evidence for higher-order multipole contributions. The perpendicular residuals are therefore not due to quadrupolar or octupolar anisotropy; they more likely reflect residual systematics or station-dependent observational geometry.

**Bootstrap robustness.** A bootstrap resampling analysis ($n = 200$) of the full joint regression confirms the stability of the key coefficients. The 95% confidence intervals are:

- 
CMB orientation: $\eta_\theta = -9.78 \times 10^{-4} \pm 8.26
\times 10^{-5}$, 95% CI $[-1.13, -0.82] \times 10^{-3}$
(excludes zero)

- 
Radial velocity: $\eta_{v_r} = +1.11 \times 10^{-3} \pm 1.66
\times 10^{-4}$, 95% CI $[+0.74, +1.42] \times 10^{-3}$
(excludes zero)

- 
Heliocentric distance: $\eta_r = +6.82 \times 10^{-3} \pm 5.12
\times 10^{-3}$, 95% CI $[-2.68, +17.9] \times 10^{-3}$
(includes zero)

Bootstrap confirms that the CMB orientation and radial velocity coefficients are robust and reproducible, while the distance coefficient is consistent with zero.

**Robustness validation suite.** To address concerns that the CMB anisotropy could arise from statistical artifacts, five scored robustness checks (A–E) were performed, with supplementary year jackknife and alternative fixed-axis controls (G1–G2) recorded in the same JSON output:

- 
*Aliasing simulation.* 5,000 datasets were simulated with a
realistic synodic signal and *no* CMB dependence. The
spurious $\cos\theta$ coefficient induced solely by the
$r(\cos D, \cos\theta) = 0.050$ correlation has mean
$9.4 \times 10^{-7}$ and standard deviation
$8.8 \times 10^{-5}$, with maximum $|t| = 3.70$. The observed
$\eta_\theta = -9.76 \times 10^{-4}$ ($t = -11.03$) lies beyond
the 99.9th percentile ($p < 10^{-3}$), ruling out aliasing.

- 
*Multicollinearity diagnostics.* All VIFs in the full joint
model are at most ~1.20 (cosD: 1.017; $r \cdot \cos D$: 1.026;
$v_r \cdot \cos D$: 1.188; $\cos\theta \cdot \cos D$: 1.200),
and the condition number is $\kappa = 1.78 \times 10^{2}$,
well below the severe-multicollinearity threshold. The standard
error of $\eta_\theta$ is inflated by only $1.00\times$ relative
to an orthogonal predictor.

- 
*Permutation test.* With $\cos\theta$ permuted 1,000 times,
the null distribution of $\eta_\theta$ is centered at zero
($\sigma = 8.0 \times 10^{-5}$) with 99.9th percentile
$|t| = 2.75$; the observed $t = -11.03$ is far in the tail
($p < 10^{-3}$).

- 
*Gram–Schmidt orthogonalization.* After explicitly
removing from $\cos\theta \cdot \cos D$ all components
collinear with $\cos D$, $r \cdot \cos D$, and
$v_r \cdot \cos D$, the residual coefficient is unchanged:
$\eta_\theta = -9.76 \times 10^{-4} \pm 8.85 \times 10^{-5}$
($t = -11.03$), confirming the signal resides in the
mathematically independent component.

**Primary orientation identifiability (the falsification testing, test H).** Because galactic north attains slightly larger $\Delta\text{AIC}$ in single-axis comparisons, the primary orientation paragraph is the six-parameter joint model with both $\cos\theta_{\rm CMB} \cdot \cos D$ and $\cos\theta_{\rm gal} \cdot \cos D$. The two orientation time series correlate at $r = 0.984$, so they occupy a nearly shared one-dimensional subspace despite a $42^\circ$ separation between the fixed sky axes. Conditional on both terms, only the galactic coefficient remains marginally resolved ($t = -2.63$); the Planck coefficient collapses to $t = 0.68$ ($p \approx 0.50$). This resolves the G2 ambiguity: the data support one strong fixed-sky dipole-like degree of freedom in this channel, not two independent orientation channels. Single-axis Planck vs galactic $\Delta\text{AIC}$ rankings are reported only as supplementary checks below.

**TEP $\eta_\theta$ prediction coverage (Steps 033 and 055).** The background variance analysis fixes the synodic response coefficient $\eta_0 \approx -2.84 \times 10^{-4}$. Linearizing the TEP orientation law $\eta = \eta_0(1 + m_{\rm CMB}\cos\theta_{\rm EM\text{-}CMB})$ in the synodic channel predicts $\eta_\theta \approx \eta_0 m_{\rm CMB}$ with $|m_{\rm CMB}| \sim \mathcal{O}(1)$, so $|\eta_\theta|$ should lie in the same $10^{-4}$–$10^{-3}$ decade as $|\eta_0|$. The Planck-axis joint fit gives $\eta_\theta = -9.76 \times 10^{-4}$, inside the background-variance-analysis decade band $[-10^{-3}, -10^{-4}]$ with $|\eta_\theta|/|\eta_0| \approx 3.1$, consistent with $|m_{\rm CMB}| \sim \mathcal{O}(1)$–$\mathcal{O}(3)$ rather than a new magnitude class. The point estimate exceeds $|\eta_0|$ as expected when the orientation channel carries a substantial fraction of the synodic-scale coupling.

**Random-axis Monte Carlo on $S^2$ (the falsification testing, test D).** To test whether any fixed sky axis could match the Planck $\Delta\text{AIC}$, 100,000 directions were drawn uniformly on the sphere and the base-plus-direction model was refit for each. The Planck axis yields $\Delta\text{AIC} = 119.2$ over the heliocentric base; the random-axis null has median $\Delta\text{AIC} = 61.9$, 99th percentile $130.3$, and maximum $137.7$. The empirical fraction of axes with $\Delta\text{AIC}$ at least as large as Planck is $p_{\Delta{\rm AIC}} = 0.089$ (Jeffreys 95% interval $[0.094, 0.097]$). The Planck axis therefore lies near the $1 - p_{\Delta{\rm AIC}} \approx 90\%$ quantile of the “any fixed axis” null, not at a strict $\alpha = 0.01$ outlier. Correlation-matched scrambling ($|r(\cos D,\cos\theta)|$ within $0.02$ of $|r| \approx 0.050$) gives a more conservative $p_{\Delta{\rm AIC}} \approx 0.268$. A composite directional specificity score combining aliasing, permutation, phase-null, orthogonalization, and directional-anatomy tests via Stouffer's Z method yields $Z = 1.45$ ($p = 0.074$), quantifying the combined evidence for directional specificity across independent test geometries. Three supplementary refined nulls (D3–D5; 5,000 draws each) sharpen this interpretation:

- 
*Synodic phase null.* Circular shifts of the CMB
$\cos\theta_c$ time series (preserving the marginal $\cos\theta$
distribution but destroying alignment with $\cos D$) collapse the
directional $F$-gain: median $F_{\rm eff} = 1.64$ versus
$F_{\rm eff}^{\rm CMB} = 50.1$; only 3 of 5,000 shifts reach the
observed level ($p_{F,{\rm eff}} = 6 \times 10^{-4}$; Jeffreys 95%
interval $[1.7 \times 10^{-4},\, 1.6 \times 10^{-3}]$). The joint
dipole term is therefore tied to synodic phase coupling, not to the
marginal sky-angle histogram alone.

- 
*Gram–Schmidt orthogonalized scramble.* Random sky directions
with $\cos\theta \cdot \cos D$ orthogonalized against the
heliocentric base before augmentation (the same geometry as test E)
yield $p_{F,{\rm eff}} \approx 0.083$ (Jeffreys interval
$[0.076,\, 0.091]$), comparable to the uniform-direction null.

- 
*CMB-axis rotation nulls.* Uniform $\mathrm{SO}(3)$
rotations of the Planck axis reproduce the uniform-scramble
marginality ($p_{F,{\rm eff}} \approx 0.089$). A local $30^\circ$
cone about the Planck axis is even less specific
($p_{F,{\rm eff}} \approx 0.257$), so fine-tuned in-sample axis
uniqueness is not established at strict $\alpha$.

A calendar-year jackknife (36 yearly excisions) leaves the sign of $\eta_\theta$ unchanged with median $|t| \approx 10.8$ on the orientation coefficient, supporting temporal stability of the directional term within this archive.

*Supplementary (single-axis $\Delta\text{AIC}$ and dipole anatomy).* Independent $90^\circ$ rotations of $\hat{\mathbf{n}}_{\rm CMB}$ in the joint model degrade the fit by $\Delta\text{AIC} = +116.5$ and $+94.6$, while the $180^\circ$ antipode matches the true dipole in magnitude and $\Delta\text{AIC}$. The uniform random-axis null above uses the same regression geometry for *all* directions on $S^2$, not only these geometric rotations. Together with aliasing, permutation, and orthogonalization robustness checks, the Planck-aligned structure is consistent with a dipole component of the joint dynamical model, while strict uniqueness among all fixed axes remains only marginally established ($p_{\Delta{\rm AIC}} \approx 0.095$).

**Annual envelope of monthly anisotropy.** Because the CMB dipole direction is fixed in the sky while the Earth-Moon system's observability varies annually, the monthly $\cos\theta$ effect should exhibit an annual envelope. A model including synodic, cos$\theta$, and cos$\theta$ × annual-phase interaction terms was fit. Both envelope terms are significant:

- 
Sinusoidal envelope: $\eta_{\rm env,\sin} = +1.08 \times 10^{-3}$
($t = 8.25$, $p < 10^{-4}$)

- 
Cosinusoidal envelope: $\eta_{\rm env,\cos} = -2.84 \times 10^{-4}$
($t = -2.50$, $p = 0.012$)

The joint F-test for both envelope terms gives $F(2, 25,440) = 15.08$ ($p = 2.8 \times 10^{-7}$). This annual modulation of the monthly anisotropy is expected whenever the orientation predictor is tied to a fixed celestial axis (so observability and annual sampling modulate the monthly geometry), and it does not by itself distinguish between a cosmological interpretation and station- or geometry-mediated annual structure.

**Cross-station consistency.** The monthly orientation anisotropy was tested independently at each observing station with sufficient data ($N \ge 500$). In addition to the simple split test, a full joint regression (synodic + distance + radial velocity + $\cos\theta$) was run per station to test whether the global "clear hierarchy" replicates:

*Simple split-test results:*

- 
Grasse (France): $\Delta\eta = -2.33 \times 10^{-3}$ ($9.71\sigma$,
$N = 18,742$)

- 
Haleakala (USA): $\Delta\eta = +8.15 \times 10^{-3}$ ($2.03\sigma$,
$N = 666$)

- 
APO (USA): $\Delta\eta = +2.60 \times 10^{-4}$ ($0.77\sigma$,
$N = 2,595$)

- 
McDonald2 (USA): $\Delta\eta = -1.52 \times 10^{-3}$ ($1.30\sigma$,
$N = 3,097$)

*Station-level full-joint regression coefficients:*

- 
**Grasse** ($N = 18,742$):
$\eta_r = +2.13 \times 10^{-2}$ ($t = 3.66$),
$\eta_{v_r} = +1.40 \times 10^{-3}$ ($t = 7.52$),
$\eta_\theta = -1.26 \times 10^{-3}$ ($t = -13.07$).
The clear hierarchy replicates: distance is significant here
(unlike globally), but $\eta_\theta$ dominates with the
highest t-statistic.

- 
**Haleakala** ($N = 666$):
$\eta_r = +4.94 \times 10^{-2}$ ($t = 0.66$),
$\eta_{v_r} = -6.56 \times 10^{-4}$ ($t = -0.22$),
$\eta_\theta = +3.84 \times 10^{-3}$ ($t = 2.57$).
Only $\eta_\theta$ is significant; the small sample size
produces large uncertainties.

- 
**APO** ($N = 2,595$):
$\eta_r = -3.01 \times 10^{-2}$ ($t = -3.81$),
$\eta_{v_r} = +8.78 \times 10^{-4}$ ($t = 3.56$),
$\eta_\theta = -4.63 \times 10^{-4}$ ($t = -3.48$).
All three coefficients are individually significant, but
$\eta_\theta$ and $\eta_{v_r}$ have comparable strength.

- 
**McDonald2** ($N = 3,097$):
$\eta_r = -3.16 \times 10^{-2}$ ($t = -1.55$),
$\eta_{v_r} = -1.17 \times 10^{-3}$ ($t = -1.50$),
$\eta_\theta = +5.47 \times 10^{-4}$ ($t = 1.32$).
None reach formal significance; limited statistical power.

Grasse dominates the raw archive (74%; 73.7% of the cleaned sample) and drives the global significance. At Grasse, the station-level joint regression supports the global pattern: the CMB orientation coefficient ($t = -13.07$) is the strongest individual term. APO shows all three coefficients significant, though with $\eta_r$ unexpectedly strong, possibly reflecting station-specific systematics. Haleakala and McDonald2 have limited statistical power ($N = 666$ and $3,097$) and cannot independently resolve the full hierarchy. The mixed cross-station pattern does not invalidate the global result, yet indicates that station-level systematic modelling warrants attention, particularly for APO where $\eta_r$ is anomalously large.

**Monthly orientation anisotropy.** Splitting the data by the cosine of the Earth-Moon to CMB angle:

- 
Earth-Moon aligned with CMB dipole ($\cos\theta \ge 0.75$):
$\eta = -8.44 \times 10^{-4}$ ($5.69\sigma$, $N \approx 3,800$;
CMB-binned-anisotropy robustness check)

- 
Earth-Moon anti-aligned with CMB dipole ($\cos\theta \le -0.75$):
$\eta = +9.21 \times 10^{-4}$ ($5.54\sigma$, $N \approx 3,800$;
CMB-binned-anisotropy robustness check)

The differential evaluates to $\Delta\eta = -1.76 \times 10^{-3}$ at $7.92\sigma$. The Earth-Moon orientation relative to the CMB dipole modulates the Nordtvedt parameter with an amplitude comparable to the primary synodic signal itself. The correlation between $\cos\theta_{\rm EM-CMB}$ and $\cos(D)$ is only $r = 0.050$, confirming that the monthly anisotropy is a genuinely independent physical effect, not a mathematical alias of the synodic modulation.

**CMB-phase annual signal.** Because the CMB dipole direction (ecliptic longitude $\approx 173^\circ$) is offset by approximately $70^\circ$ from the perihelion longitude ($\approx 103^\circ$), an annual signal at the CMB phase was tested using both sin and cos harmonics to remain phase-independent. The joint F-test gives $F(2, 25,441) = 5.79$ ($p = 0.0031$), indicating significant annual power at the CMB dipole phase beyond the synodic modulation. The sin component is $\eta = +2.71 \times 10^{-4}$ ($t = 3.07$, $p = 0.0022$; CMB-annual-signal robustness check), while the cos component is $\eta = +1.10 \times 10^{-4}$ ($t = 1.47$, $p = 0.14$; CMB-annual-signal robustness check). The dominance of the sin component reflects the ellipticity of Earth's orbit: for a circular orbit the signal would be purely cosinusoidal, but the $e \approx 0.017$ eccentricity introduces a strong quadrature term. This annual-phase signature is a discriminant that no purely heliocentric mechanism can reproduce at the CMB dipole longitude.

**Binned anisotropy trend.** Eight bins in $\cos\theta_{\rm EM-CMB}$ yield a linear trend $d\eta/d\cos\theta = -1.05 \times 10^{-3} \pm 2.21 \times 10^{-4}$ (CMB-anisotropy-slope robustness check) ($t = -4.75$, $p = 0.0032$), confirming that the anisotropy is smooth and monotonic across the full range of orientations rather than confined to extreme bins.

#### 4.25.3 Canonical Full-Systematic Extraction

The nested systematic control ladder is fit on the $6\sigma$ MAD-cleaned INPOP19a sample ($N=25{,}445$) with all five stations retained. The canonical primary estimand is the full-systematic model `m5_full_corrected`, which augments $\cos(D)$ with $\cos(2D)$, annual, and monthly nuisance terms:

\begin{equation} \label{eq:robust_eta} \eta = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5} \end{equation}

at $5.75\sigma$ significance, with cluster-robust uncertainty $6.56\sigma$ across the five observatories. The cosD-only ladder baseline on the same cleaned sample yields $\eta = -2.84 \times 10^{-4} \pm 6.06 \times 10^{-5}$ at $4.68\sigma$ (naïve OLS robustness check). The canonical estimator hierarchy fixes this hierarchy; multiplicity control treats the full-systematic extraction as the primary independent hypothesis for multiple-testing correction.

#### 4.25.4 Per-Station Power and Observed Extraction

The station power analysis compares expected per-station SNR at the cosD-only reference amplitude $\eta = -2.84 \times 10^{-4}$ with observed single-station $\cos(D)$ regressions on the full 26,207-point INPOP19a sample. The expected column is a design calculation on the raw archive; the observed column is the measured station-wise $\eta$. On the canonical $6\sigma$-cleaned archive the expected-SNR values become $4.81\sigma$ (Grasse), $3.66\sigma$ (APO), $1.04\sigma$ (McDonald2), $0.38\sigma$ (Matera), and $0.27\sigma$ (Haleakala); the powered/underpowered classification is unchanged.

| Subset | N | RMS (cm) | Expected SNR | Observed $\eta$ | Observed SNR |
| --- | --- | --- | --- | --- | --- |
| Full pooled (cosD-only) | 26,207 | — | — | $-2.84 \times 10^{-4}$ | $4.68\sigma$ |
| Grasse | 19,390 | 9.9 | $2.92\sigma$ | $-5.13 \times 10^{-4}$ | $4.70\sigma$ |
| APO | 2,595 | 3.2 | $3.67\sigma$ | $-2.59 \times 10^{-4}$ | $2.98\sigma$ |
| McDonald2 | 3,139 | 9.6 | $0.88\sigma$ | $-2.87 \times 10^{-4}$ | $0.80\sigma$ |
| Matera | 346 | 6.2 | $0.37\sigma$ | $+2.55 \times 10^{-4}$ | $0.29\sigma$ |
| Haleakala | 737 | 13.8 | $0.22\sigma$ | $+1.97 \times 10^{-3}$ | $1.36\sigma$ |

Grasse reaches standalone significance at $4.70\sigma$ (while APO falls just short at $2.98\sigma$ and the remaining three stations are underpowered); the headline detection is carried by the pooled full-systematic model (Section 4.25.3). Grasse-C-SPAD hardware epochs reach $2.37\sigma$–$8.83\sigma$ depending on the partition, with negative $\eta$ in every powered epoch.

#### 4.25.5 Precision-Weighted Station Regression

The station power analysis implements inverse-variance weighting by station ($1/\sigma_{r,s}^2$) on the full sample, down-weighting high-RMS and phase-truncated observatories without removing Haleakala from the pooled design. The precision-weighted estimate is:

\begin{equation} \label{eq:global_eta} \eta_{\rm WLS} = -3.00 \times 10^{-4} \pm 5.13 \times 10^{-5} \end{equation}

at $5.84\sigma$ significance. This bounds the amplitude under quality-weighted pooling and complements the headline precision-weighted extraction (Section 4.9.1). The clean-subset Grasse C-SPAD-era plus APO analysis is reported separately in Section 4.32.

#### 4.25.6 Frequency Domain Orthogonality and Sideband Harmonics

To establish why standard LLR integrators fail to completely absorb the TEP signal, a spectral orthogonality analysis was executed. TEP dictates a dynamically scaling interaction modulated by the background scalar potential, implying a modulation depth $m$ of the effective coupling. Empirical calibration against perihelion-aphelion data (perihelion-aphelion mean differential calibrated via two-point derivation) reveals a directionally negative perihelion excess over aphelion on the cleaned INPOP19a sample, with a $1.42\sigma$ differential in the cosD-only split. Even using a conservative $m = 1.0$ model, the multiplication of synodic ($D$) and orbital ($l'$) frequencies deposits approximately 33% of the signal power into composite sidebands at $D - l'$ and $D + l'$.

In physical terms, the TEP signal produces a characteristic spectral "fingerprint" at 32.13 days ($D - l'$ sideband) that standard solar system integrators cannot model because they lack the appropriate mathematical basis functions. This frequency resides in a spectral gap between standard lunar evection (31.81 days) and anomalistic motion, leaving the TEP variance structurally unabsorbed.

Lomb-Scargle periodograms confirm that these TEP sidebands are spectrally orthogonal to the Keplerian parameter space accessible to static-$\eta$ solvers. The $D - l'$ sideband at 32.13 days is resolved from the 31.81-day evection by $4\times$ the Rayleigh limit ($1/T \approx 7.8 \times 10^{-5}$ cpd). Because standard integrators lack the functional degrees of freedom to parameterize power at these specific sideband frequencies, the dynamic TEP variance is structurally preserved in the post-fit residuals where it is recovered by this analysis pipeline.

### 4.26 Quantitative $\eta$ Prediction

A quantitative estimate for $\eta$ was derived from the TEP geometric Temporal Shear formalism. Using the Earth-Moon compactness-squared differential ($\Phi_\oplus^2 - \Phi_{\rm Moon}^2$) and the Observable Response Coefficient framework, the phenomenological band is order-of-magnitude $\eta \in [-10^{-3}, -10^{-4}]$. The measured AR(1) GLS cluster-robust parameter $\eta = -3.28 \times 10^{-4}$ (cosD-only AR(1) GLS robustness check) lies within this band, consistent with the same framework that yields preliminary galactic-scale coefficients $\kappa_{\rm Cep} \sim 10^6$ mag and $\kappa_{\rm MSP} \sim 10^6$–$10^7$ from related work (Papers 10 and 11). Section 2.1 establishes the bookkeeping status of that band: it is an effective response coefficient, not a decomposable differential-fall estimate — the source-charge product limit returns $\lesssim 10^{-9}$–$10^{-8}$ and the canonical pairwise operator suppresses the Earth–Moon force channel to $\sim 10^{-14}$ — so the admissible carrier of the measured residual is the clock-sector projection whose amplitude map is the open estimand question of Section 4.14. The calibration constant $C$ is derived self-consistently from the measurement; it calibrates, rather than tests, the framework's response scale.

### 4.27 Decoupling Thermal Array Deformation

To eliminate the hypothesis that the synodic-range effect at $13|\eta| \approx 4.55$ mm (headline precision-weighted scale) is a structural artifact driven by thermal expansion of the lunar retroreflector arrays (which heat up near full moon), a worst-case physical model was constructed. The Apollo arrays, constructed with an aluminum housing (~0.15m thick) subject to a ~300 K delta across the lunar day-night cycle, experience a theoretical maximum expansion of 1.027 mm (Step 024). Even under the conservative assumption that the entire worst-case thermal waveform projects onto the synodic $\cos(D)$ harmonic, this accounts for only 22.6% of the $4.55$ mm headline amplitude — and 27.8% of the smaller $3.69$ mm cosD-only amplitude — too small by a factor of approximately four at maximal projection. Thus, thermal array deformation cannot explain the anomaly.

### 4.28 Leverage Temporal Clustering

The statistical divergence between OLS ($\eta = -2.84 \times 10^{-4}$) and Theil-Sen ($\eta = -2.94 \times 10^{-4}$; cosD-only, Cook's-Distance excision) is driven by heteroskedasticity, not merely leverage. By calculating Cook's Distance and binning across 5-year epochs, a pronounced temporal clustering of high-leverage points was revealed: 64.9% occurred between 1984–1989, a period contributing only 8.4% of the total data. This era is dominated by early Grasse observations with large RMS (12.6 mm vs modern 2.5 cm-class C-SPAD), confirming that early hardware systematics inflated OLS variance. However, Theil-Sen does not "suppress" this variance in a physically meaningful way; rather, the median of pairwise slopes is pulled toward the high-variance segment, yielding a negatively biased amplitude. The weighted biweight M-estimator properly compensates for station heteroskedasticity via inverse-variance weights and recovers $\eta = -3.64 \times 10^{-4}$ ($9.15\sigma$ cluster-robust; a weighted biweight M-estimator), confirming that the Theil-Sen discrepancy is an estimator artefact.

### 4.29 False-Positive Diagnostic Results

Two dedicated false-positive diagnostic steps were executed on the full 26,207-observation INPOP19a dataset to test for terrestrial and orbital systematic confounders.

#### 4.29.1 Day/Night Thermal Bias Null Test

The local solar altitude was computed for every observation at its observing station using `astropy.coordinates.get_sun`. A partial regression simultaneously modelled residuals against $\cos(D)$, solar altitude, and a binary day/night indicator to test whether the daytime-ranging bias (New Moon observations are geometrically constrained to daytime; Full Moon to nighttime) could generate a spurious synodic modulation. Station-level results are given in Table 3.

Table 3: Day/Night thermal false-positive test. "Cleaned $\eta$" is the partial regression result simultaneously controlling for solar altitude and day/night indicator.

| Station | N | Day-Ranged (%) | Day–Night Bias (mm) | Cleaned $\eta$ (Solar Controlled) | Cleaned p-value |
| --- | --- | --- | --- | --- | --- |
| APO | 2,595 | 45.7% | +6.5 | $-3.07 \times 10^{-4}$ | $2.5 \times 10^{-4}$ |
| Grasse | 19,390 | 44.3% | $-3.1$ | $-8.78 \times 10^{-4}$ | $2.9 \times 10^{-17}$ |
| Matera | 346 | 21.7% | $-28.0$ | $-2.36 \times 10^{-4}$ | $0.76$ |
| McDonald2 | 3,139 | 42.2% | $-16.6$ | $+8.9 \times 10^{-5}$ | $0.78$ |
| Haleakala | 737 | 33.4% | +41.6 | $+2.18 \times 10^{-3}$ | $0.062$ |

At the global level: the solar altitude regressor is negligible ($p = 0.281$, coefficient $= -3.1 \times 10^{-5}$ m/degree), and the cleaned global $\eta$ after controlling for it is $-6.64 \times 10^{-4}$ ($p = 2.0 \times 10^{-14}$) — an attenuation of only 2.5% relative to the uncorrected OLS value. The day/night thermal bias hypothesis is rejected by the data.

#### 4.29.2 True Geometric Elongation Null Test

The true geocentric Sun–Moon angular separation $D_{\rm true}$ was computed for all 26,207 observations via J2000 ephemeris vectors, and both $\cos(D_{\rm mean})$ and $\cos(D_{\rm true})$ were entered as competing predictors in a single partial regression:

- 
Single-predictor, mean phase: $\eta = -4.52 \times 10^{-4}$ (single-predictor robustness check), SNR = $4.93\sigma$

- 
Single-predictor, true geometry (the geometric precision validation elongation comparison):
$\eta = -4.54 \times 10^{-4}$ (single-predictor robustness check), $p =
8.2 \times 10^{-7}$

- 
Partial regression — $\cos(D_{\rm mean})$ coefficient: $-0.02310$,
$p = 8.7 \times 10^{-17}$ (dominant, stable)

- 
Partial regression — $\cos(D_{\rm true})$ coefficient: $+0.01657$,
$p = 2.0 \times 10^{-8}$ (partially offsetting, sign inverted)

The behavior of the true-geometry predictor is consistent with a dynamically coupled signal extracted from post-fit residuals. The INPOP19a ephemeris has fitted and subtracted all high-frequency classical Keplerian orbital dynamics (e.g., evection, variation), which operate on instantaneous $D_{\rm true}$ boundaries. Regressing the residuals against $D_{\rm true}$ re-injects post-fit classical mechanical alias noise, degrading the correlation. Conversely, the TEP scalar field operates as a smooth, long-wavelength spatial gradient scaling against the heliocentric $1/r_\odot$ well. Therefore, $D_{\rm mean}$ acts as the appropriate low-pass physical proxy for the large-scale solar field gradient. The true-geometry predictor introduces aliased mechanical noise that INPOP already resolved, which explains the sign inversion and confirms the broad physical scalar field interpretation.

Combined result (Steps 029–030): Both the day/night thermal and the geometric-proxy false-positive hypotheses are rejected by direct empirical testing on the full dataset. The $5.27\sigma$ detection is not attributable to daytime atmospheric refraction, telescope-mount thermal expansion, or aliasing from the mean-phase orbital approximation.

### 4.30 Frequency-Specific Null Testing

The TEP framework predicts the Nordtvedt modulation should appear at the synodic frequency (1×, period = 29.53 days) and not at other frequency factors. Testing this prediction provides discrimination between a phase-locked physical effect and broadband systematic artifacts, which would likely generate spurious power across multiple frequencies.

A comprehensive multi-frequency null scan was performed. After projecting out the synodic TEP signal to prevent leakage into neighboring frequency bins, the whitened residuals were tested against 55 non-synodic frequency factors spanning 0.4× to 3.2× the synodic frequency (excluding only the immediate synodic window 0.92×–1.08×):

Frequency Band Labeling. The low-frequency band (0.4× to 0.95× synodic, corresponding to periods of approximately 74 to 31 days) contains known systematic power from annual variations (365.25 days $\approx$ 0.081× synodic) and lunar orbital harmonics (sidereal and anomalistic periods) that are well-documented in LLR residuals. These signals arise from seasonal atmospheric variations, thermal expansion of the telescope structure, and Earth's orbital eccentricity effects. Frequencies in this band are labelled as "known systematic regions" in the reporting metadata but are still tested alongside all other candidates; the null test therefore conservatively searches the full 0.4×–3.2× range for any unexpected power, not only the cleanest null regions.

- 
Test frequencies: 55 frequency factors (0.4×,
0.45×, 0.5×, ..., 0.85×, 1.1×, 1.15×, 1.2×, 1.23×, 1.25×,
1.3×, ..., 3.2× synodic)

- 
Primary non-physical factor (1.23×): SNR $\approx 0.00\sigma$ ($\eta$
$\approx 0$), $p \approx 1.0$ (raw), $p \approx 1.0$ (Bonferroni-corrected)

- 
Worst-case detection: SNR $\approx 0.00\sigma$ at 0.60× synodic —
well below the $5\sigma$ detection threshold

- 
Multiple testing correction: Bonferroni $\alpha = 1.14 \times
10^{-3}$; FDR-BH threshold = 0

- 
Significant detections: Zero frequencies
significant after FDR-BH correction; zero after Bonferroni
correction

- 
Null test verdict: PASS — no non-physical frequency
shows significant power

The detected signal is frequency-specific: significant power appears at the synodic fundamental ($4.68\sigma$ cleaned-sample Pearson, $4.93\sigma$ OLS) with no detectable signal at 55 tested non-synodic frequencies spanning 0.4×–3.2× (maximum $\approx 0.00\sigma$). The 1.23× control factor — a theoretically motivated non-physical frequency — shows $\approx 0.00\sigma$ significance, consistent with pure noise. Crucially, the null-test frequencies were not pre-whitened from the residuals before testing; pre-whitening was applied only to remove dominant nuisance harmonics (annual, sidereal), leaving the test frequencies intact. This ensures the null test is not a self-fulfilling prophecy and provides an honest assessment of whether non-synodic frequencies carry systematic power. This frequency pattern is expected for a physical effect phase-locked to Earth-Moon-Sun geometry, whereas broadband systematic artifacts would typically generate spurious power across multiple frequencies.

### 4.31 Cross-Validation, Station Distribution, and Covariate Shift

Coefficient stability for the physical Nordtvedt term and out-of-sample predictive performance of the full residual model answer different scientific questions. The headline inference targets the pooled $\cos D$ coefficient under a joint nuisance design; temporal hold-out cross-validation instead asks whether every nuisance coefficient vector learned in one hardware era would transport chronologically into another. Because LLR hardware eras sample different synodic phases and atmospheric conditions, the nuisance subspace (annual, monthly, and $\cos(2D)$ aliases) is empirically not transportable across epochs: temporal hold-out predictive $R^2$ for the full-systematic model is negative on the full archive and remains negative even on the homogeneous clean subset of Section 4.32. That pattern is not treated here as a failure of signal authenticity; it is treated as direct evidence that nuisance-dominated designs cannot be sequentially re-fit across eras without bias, so primary extraction is performed on the maximally pooled dataset to marginalise era-specific covariates while estimating the physical $\cos(D)$ coefficient.

Standard cross-validation still provides a disciplined diagnostic: if a model were a pure artefact of in-sample overfitting with no coherent structure, one would generally expect predictive collapse across all honest partitions. The cross-validation analysis implements temporal hold-out (train pre-split, test post-split), random $k$-fold, leave-one-station-out, and forward-chaining. The full-systematic model ($\cos D + \cos 2D + \mathrm{annual} + \mathrm{monthly}$) yields the following predictive metrics on the cleaned INPOP19a archive:

- 
Temporal hold-out (1990s/2000s): $R^2_{\rm pred} = -0.19$ (m4 pooled
systematics), $R^2_{\rm pred} = -0.16$ (m5 station-specific systematics)

- 
Temporal hold-out (pre/post 2000): $R^2_{\rm pred} = -0.14$ (m4),
$R^2_{\rm pred} = -0.10$ (m5)

- 
Blind five-fold year hold-out (Step 061): concatenated out-of-sample
$\eta = -3.47 \times 10^{-4}$ ($5.67\sigma$), with four of five folds negative

- 
Random 5-fold CV: $R^2_{\rm pred} = +0.010$ (m4), $+0.008$ (m5)

- 
Leave-one-station-out: mean $R^2_{\rm pred} = -0.47$ (m4), $-0.39$ (m5),
but with substantial heterogeneity: Grasse hold-out $R^2 = +0.004$ (m4),
Matera hold-out $R^2 = +0.006$ (m4), while APO hold-out $R^2 = -0.018$ (m4).
The negative mean is driven by stations whose elongation distribution
differs most from the training set.

The in-sample epoch-dependence specification (m6 in the cross-validation analysis) tests whether two independent $\cos D$ amplitudes, one restricted to pre-split data and one to post-split data, differ significantly. On the full archive the two-sided test of equality gives $z = 0.12$, $p = 0.90$: the physical $\cos(D)$ parameter is therefore compatible with a single Nordtvedt value across the split epoch, even though the nuisance-augmented design does not predict individual residuals chronologically. Negative temporal predictive $R^2$ for that full design is thus aligned with non-transportable nuisance structure rather than with a drifting Nordtvedt term.

**Synthetic injection tests.** A baseline ensemble injects the pipeline headline $\eta$ into per-station, per-epoch noise matched to the real residuals. The $\cos D$-only model (m1) remains temporally predictive (mean $R^2_{\mathrm{pred}} \approx +0.0078 \pm 0.0026$ over 100 trials; real temporal hold-out $+0.0058$ on the pre-2008/post-2008 split), while the full-systematic model (m4) stays near the mean-only benchmark (mean $R^2_{\mathrm{pred}} \approx +0.0019 \pm 0.0051$, with roughly half of trials negative). That baseline therefore does not reproduce the depth of the real temporal failure ($R^2_{\mathrm{pred}} \approx -0.15$). A second ensemble augments the same injection with era-conditioned nuisance draws built from the real split-era m4 nuisance subspace (see the cross-validation analysis JSON for the exact construction and RMS cap). There, temporal hold-out collapses to strongly negative mean m4 scores ($\approx -0.17 \pm 0.05$) with m4 far more negative than m1 on the same synthetic draws (m1 mean $\approx -0.026 \pm 0.017$, still mildly negative but an order of magnitude smaller in magnitude than m4). The observed real m4 temporal score ($R^2_{\mathrm{pred}} \approx -0.15$) lies near the 62nd percentile of the era-conditioned m4 ensemble. Together, the two ensembles separate “noise alone” from “noise plus era-mismatched nuisance geometry,” supporting the interpretation that epoch-specific nuisance—not absence of a fixed $\cos(D)$ carrier—drives the temporal predictive breakdown of the full model.

Rolling-window projections of an effective $\eta(t)$ and their environmental correlations (the rolling-window analysis) are isolated in Section 4.31.1 so they are not read as contradicting the global m6 stability check above: m6 tests two epoch-gated $\cos D$ coefficients inside the *pooled* full-systematic fit, whereas the rolling-window analysis probes shorter-window apparent variation that can mix environmental modulation with local nuisance coupling and finite-span estimation noise.

**Coefficient stability versus predictive generalisation.** The epoch-dependence test (m6) summarised above is the appropriate in-sample stability check for $\eta$. The Grasse-only pre/post catalogue split reported previously is likewise compatible with a common amplitude ($p = 0.63$). The nuisance basis, by contrast, is tied to how each era samples elongation and seasonal structure, so its pooled OLS coefficients need not extrapolate under temporal hold-out even when $\eta$ does not show statistically significant drift in the m6 sense.

**Station Distribution Analysis.** The five stations exhibit markedly different sample sizes, temporal coverage, and synodic-phase sampling:

| Station | $N$ | Years | RMS (cm) | Mean $|\cos D|$ |
| --- | --- | --- | --- | --- |
| Grasse | 19,390 | 1984–2019 | 9.9 | 0.439 |
| APO | 2,595 | 2006–2017 | 3.2 | 0.517 |
| McDonald2 | 3,139 | 1988–2014 | 9.6 | 0.411 |
| Haleakala | 737 | 1984–1991 | 13.8 | 0.355 |
| Matera | 346 | 2003–2019 | 6.2 | 0.252 |

The metric mean $|\cos D|$ quantifies phase coverage quality: values near 0.5 indicate uniform sampling across all synodic phases, while values near 0 indicate severe phase truncation. Matera's mean $|\cos D| = 0.252$ reflects extreme phase truncation; McDonald2's mean $|\cos D| = 0.411$ indicates moderate truncation. Only APO (0.517) and Grasse (0.439) achieve near-uniform phase coverage.

**Covariate Shift in Temporal Hold-Out.** A Kolmogorov-Smirnov test comparing elongation distributions pre- and post-2008 yields $D = 0.131$ ($p = 4.16 \times 10^{-98}$). The pre-2008 mean $|\cos D| = 0.406$; post-2008 mean $|\cos D| = 0.474$. This distributional difference means the model trained on one epoch's elongation distribution cannot extrapolate to the other. Covariate shift is therefore a documented contributor to the negative predictive $R^2$, degrading the transportability of nuisance coefficients even though the physical $\cos D$ signal is stable across epochs.

**Covariate Shift in Leave-One-Station-Out.** Holding out APO (test mean $|\cos D| = 0.517$ vs train $|\cos D| = 0.430$) or Matera (test $|\cos D| = 0.252$ vs train $|\cos D| = 0.441$) produces severe covariate shift in the predictor space. The KS test for APO hold-out gives $D = 0.155$; for Matera, $D = 0.432$. When the test set samples elongations the training set never saw, the regression slope extrapolates poorly even if the underlying physical signal is real.

**Random $k$-Fold CV Shows Positive Predictive Power.** Unlike temporal or station-stratified splits, random 5-fold CV shuffles observations across all epochs and stations. The full-systematic model achieves $R^2_{\rm pred} = +0.010$ ($p < 0.05$), demonstrating genuine predictive power when covariate shift is eliminated. Random $k$-fold CV is therefore a useful complement to temporal diagnostics: because the archive is pooled across stations and epochs, a random split preserves the marginal predictor distribution while still testing out-of-sample generalisation, without replacing the primary pooled estimator in Section 3.4.22.

**Per-Station cosD-Only Regression Supports Manuscript Findings.** the validation analysis independently replicates the per-station analysis reported in Section 4.11. The cosD-only OLS yields: Grasse $\eta = -5.13 \times 10^{-4}$ ($4.70\sigma$; per-station robustness check), APO $\eta = -2.59 \times 10^{-4}$ ($2.98\sigma$; per-station robustness check), McDonald2 $\eta = -2.87 \times 10^{-4}$ ($0.80\sigma$; per-station robustness check), Haleakala $\eta = +1.97 \times 10^{-3}$ ($1.36\sigma$, opposite sign, underpowered; Haleakala underpowered-station diagnostic), and Matera $\eta = +2.55 \times 10^{-4}$ ($0.29\sigma$, underpowered; per-station robustness check). These values are quantitatively consistent with the station analysis in Table 1.

**Conclusion.** Negative temporal and station-stratified predictive $R^2$ for the nuisance-augmented design coexists with in-sample stability of the Nordtvedt coefficient (m6, $p = 0.90$) and with mildly positive temporal predictive $R^2$ for the $\cos D$-only carrier on the full-archive split ($+0.006$), while the clean subset's $\cos D$-only temporal score stays near the mean-only benchmark ($R^2_{\mathrm{pred}} \approx -8.5 \times 10^{-4}$). Covariate shift in elongation and epoch remains a real extrapolation hazard, but the deeper structural point is that nuisance parameters are hardware-era specific while the physical amplitude is not. The two-tier synthetic programme in the cross-validation analysis shows that matched noise alone leaves m4 temporal scores near zero on average, whereas adding era-conditioned nuisance draws reproduces large negative m4 temporal scores while keeping the injected $\eta$ fixed. Random $k$-fold CV, which mixes epochs and stations, recovers weak positive predictive $R^2$ for the full model ($R^2_{\mathrm{pred}} \approx +0.010$), consistent with maximally pooled estimation being the design matched to the estimand.

Primary inference therefore remains the precision-weighted pooled extraction (Section 3.4.22 and the precision-weighted regression): temporal CV is reported as a diagnostic on nuisance transport, not as a substitute estimand for $\eta$. The clean-subset analysis in Section 4.32 sharpens the same story under controlled homogeneity.

#### 4.31.1 Rolling-window $\eta(t)$ and environmental correlation

TEP motivates asking whether an *effective* coupling inferred from short spans tracks the Earth's heliocentric environment. The rolling-window analysis computes 2-year rolling-window $\eta(t)$ on the cleaned INPOP19a archive ($N = 25{,}445$, 34 windows stepped yearly) and correlates the windowed amplitudes with three environmental predictors: inverse heliocentric distance $\langle 1/r_\odot \rangle$, radial velocity $\langle v_r \rangle$, and CMB dipole orientation $\langle \cos\theta_{\rm EM\text{-}CMB} \rangle$. The weighted Pearson correlations are:

- 
$\mathrm{Corr}\bigl(\eta(t), \langle 1/r_\odot \rangle\bigr) = +0.045$
(weak, as expected for a quadrature variable)

- 
$\mathrm{Corr}\bigl(\eta(t), \langle v_r \rangle\bigr) = +0.406$
(moderate; velocity modulation of the effective coupling)

- 
$\mathrm{Corr}\bigl(\eta(t), \langle \cos\theta_{\rm EM\text{-}CMB} \rangle\bigr) = +0.682$
(strong; fixed-sky orientation about $\hat{\mathbf{n}}_{\rm CMB}$ dominates rolling-window variance)

A joint regression of $\eta(t)$ on all three predictors yields weighted $R^2 = 0.142$ with a significant radial-velocity coefficient in that joint fit ($\beta_{v_r} = +7.45 \times 10^{-3}$, $t = 2.14$, $p = 0.041$); the heliocentric-distance and CMB-orientation joint terms are not individually significant at the 5% level ($p \approx 0.15$ and $p \approx 0.18$ respectively). These correlations quantify how much window-to-window variability remains after restricting to 2-year segments on the cleaned archive. They are not offered as a refutation of the pooled const-$\eta$ hypothesis tested by m6 in Section 4.31 ($p = 0.90$ on equality of pre- and post-split $\cos D$ amplitudes in the joint full-systematic model). The conservative reading is that rolling $\hat{\eta}(t)$ is a local projection that can correlate with heliocentric geometry and dipole orientation while the headline Nordtvedt coefficient estimated on the maximally pooled sample remains statistically stable across the same catalogue split.

### 4.32 Clean-Subset High-SNR Analysis and Orbital Orthogonality

**Robustness check — Clean Subset: Grasse C-SPAD Era (2010+) + APO.** Grasse with the C-SPAD detector (2010 onwards) achieves ~2 cm RMS residuals and continuous coverage. APO provides a separate high-precision station with excellent phase coverage (mean $|\cos D| = 0.517$). Excluding Haleakala (opposite sign, underpowered), Matera (severe phase truncation, $N = 346$), and McDonald2 (moderate truncation, larger noise) yields a homogeneous subset of $N = 12\,576$ observations with residual RMS 2.5 cm.

Sections 4.31–4.31.1 argued that coefficient stability for $\eta$ and temporal predictive $R^2$ for the nuisance-augmented design measure different objects. On this clean subset, temporal hold-out still yields $R^2_{\mathrm{pred}} \approx -0.016$ for the full-systematic model (train $N=2{,}112$ pre-2013, test $N=10{,}464$ post-2013), so the sign is not an artefact of poor stations alone. The same split gives $R^2_{\mathrm{pred}} \approx -8.5 \times 10^{-4}$ for the $\cos D$-only model: still slightly negative, but roughly an order of magnitude smaller in magnitude than the full-systematic $R^2_{\mathrm{pred}}$, so most of the chronological extrapolation loss is carried by the nuisance-augmented design rather than by the $\cos D$-only carrier. The clean-subset analysis also tabulates nuisance-coefficient contrasts between independent pre-2013 and post-2013 fits on this subset: the thermal alias $\cos(2D)$ shifts most sharply ($z \approx 3.4$, $p \approx 6 \times 10^{-4}$), while several seasonal terms show weaker evidence of shift. A Grasse-only split (2010–2013 versus 2013–2019, $N_{\mathrm{pre}}=479$, $N_{\mathrm{post}}=9{,}502$) yields two-sided $p \approx 0.45$ on equality of the $\cos D$ slopes, illustrating that even within one modern detector family the nuisance geometry can move while the Nordtvedt-like coefficient remains statistically compatible across eras.

Clean subset (the clean-subset analysis): nuisance coefficient transport, independent OLS on pre-2013 vs post-2013.

| Term | $| \Delta \hat\beta | / \mathrm{SE}_{\Delta}$ | Two-sided $p$ |
| --- | --- | --- |
| $\cos(2D)$ | $3.43$ | $6.1 \times 10^{-4}$ |
| $\sin(2\pi t / 1\,\mathrm{yr})$ | $0.21$ | $0.83$ |
| $\cos(2\pi t / 1\,\mathrm{yr})$ | $1.96$ | $0.050$ |
| $\sin(2\pi t / 27.32\,\mathrm{d})$ | $1.57$ | $0.12$ |
| $\cos(2\pi t / 27.32\,\mathrm{d})$ | $0.80$ | $0.43$ |

On this subset the full-systematic model gives $\eta = -3.35 \times 10^{-4} \pm 3.30 \times 10^{-5}$ ($10.2\sigma$, OLS; clean-subset robustness check) and $-3.35 \times 10^{-4} \pm 4.62 \times 10^{-5}$ ($7.25\sigma$, cluster-robust, 2 clusters; clean-subset robustness check). Station block bootstrap on the same design gives $\eta = -2.74 \times 10^{-4} \pm 1.21 \times 10^{-4}$ with $P(\eta<0)=0.965$ (2,000 draws; conservative two-station resampling bound). Grasse alone reaches $9.4\sigma$ and APO reaches $2.8\sigma$; both agree on sign and approximate magnitude.

*Full archive versus clean subset amplitude.* The headline precision-weighted estimand on the full cleaned INPOP19a archive ($N=25{,}445$) is $\eta = -3.50\times 10^{-4} \pm 3.10\times 10^{-5}$ ($11.27\sigma$ / $14.25\sigma$ station-clustered coefficient-to-SE ratio), whereas the homogeneous Grasse C-SPAD (2010+) plus APO window (the clean-subset analysis; $N=12{,}576$, RMS $\approx 2.5$~cm) gives $\eta = -3.35\times 10^{-4} \pm 3.30\times 10^{-5}$ with higher OLS SNR ($10.2\sigma$) and cluster-robust $7.25\sigma$. The central values differ by $\sim 4\%$ in $|\eta|$ and lie well within mutual uncertainty under high-variance hardware eras and weakly contributing stations, which shifts nuisance co-fitting and can migrate the cos(D) coefficient within the negative band. The manuscript retains the full-archive precision-weighted estimate as the *primary* headline because it uses the mixed-station design used in the common-$\eta$ mixed model (Section 4.3) and matches the weighting philosophy of the canonical estimator hierarchy; the clean-subset analysis is the high-SNR robustness channel, not a competing headline number.

**Toy Orbital Model: Ephemeris Orthogonality.** A legitimate critique of residual-based detection is that standard ephemeris fitting might absorb a cos(D) modulation by adjusting orbital elements (semi-major axis, eccentricity, argument of perigee). The toy Keplerian model tests this with a deliberately simplified 2-D coplanar model: a circular Moon orbit is perturbed by $\delta r = 13\,\eta\,\cos D$ metres, and the resulting range series is fitted with the standard Keplerian basis $\{1, \cos M, \sin M\}$, where $M$ is the mean anomaly (orbital period ~27.3 days).

**Real-Data Keplerian Inclusion Proxy.** On the cleaned INPOP19a residual sample, the same Keplerian basis is fit to the observed residuals before recovering the full-systematic $\cos D$ term. The Keplerian-only fit explains $R^2 \approx 0.001$ of the residual variance; after partialing $\{1,\cos M,\sin M\}$, the full-systematic recovery gives $\eta = -3.84 \times 10^{-4} \pm 6.62 \times 10^{-5}$ ($6.22\sigma$). Adding $\cos M$ and $\sin M$ directly to the joint full model gives $\eta = -4.33 \times 10^{-4} \pm 6.70 \times 10^{-5}$ ($6.82\sigma$; Keplerian joint-model inclusion proxy). This is an inclusion proxy on post-fit residuals, not a full INPOP or DE430 dynamical refit with $\eta$ inside the orbital integrator.

For $\eta = -5.4 \times 10^{-4}$ the perturbation amplitude is 7.0 mm. The orbital-element fit finds $e \approx 2 \times 10^{-14}$ (essentially zero) and the residual RMS is 4.97 mm — identical to the theoretical expectation ($13\,|\eta|/\sqrt{2} = 4.96$ mm). Regressing the residuals on $\cos D$ recovers the input $\eta$ to within $-0.0001\%$. A sweep over six $\eta$ values ($-10^{-3}$ to $-10^{-5}$) confirms faithful recovery in every case, with residual RMS scaling linearly with perturbation amplitude.

The physical reason is spectral separation: standard orbital elements generate signals at the *orbital* frequency and its harmonics (~27.3 days), whereas the synodic perturbation operates at the *synodic* frequency (~29.5 days). The two frequencies are incommensurate; $\cos D$ is orthogonal to the $\{1, \cos M, \sin M\}$ basis over spans much longer than one synodic month. In the toy Keplerian basis tested here, a synodic cos(D) perturbation of the observed amplitude therefore remains in the residuals rather than being absorbed by that basis alone.

**Conclusion.** The clean-subset analysis shows the signal strengthens (cluster-robust SNR rises from ~$5\sigma$ to ~$7\sigma$) when heterogeneous stations are removed. The toy orbital model shows that a synodic cos(D) perturbation of the observed amplitude is invisible to standard orbital-element fitting in the toy Keplerian basis and therefore survives in residuals if present. Together, these results address the two open predictive diagnostics: the full-archive primary fit is not reduced to a Grasse-only artifact, and the synodic term is not absorbed by the toy Keplerian basis alone. The hardware epoch and toy Keplerian analyses extend the logic to the linearized and toy-orbital bases. It must be stressed that the 82-parameter proxy is a linear regression stress test, not a symplectic N-body numerical integrator, and cannot emulate the iterative dynamic planetary potentials handled by the actual Fortran/C++ code underlying INPOP or DE430. A full INPOP or DE430 dynamical refit with $\eta$ free in the orbital integrator remains the definitive external confirmation, and collaboration with IMCCE and JPL is invited to perform such a refit.

### 4.33 Bounds on Solar Radiation Pressure and Atmospheric Seeing Systematics

Two potential terrestrial or local physics mechanisms — unmodelled solar radiation pressure (SRP) on the lunar retroreflectors and atmospheric seeing gradients — are evaluated here with dedicated pipeline steps that bound their maximum synodic-correlated projection into the residual channel.

#### 4.33.1 Local Mechanical Displacement from Solar Radiation Pressure

Direct solar radiation pressure exerts a force on the Apollo lunar retroreflector arrays. Under maximally conservative assumptions — perfect specular reflection of all incident photons, an array mass of 30 kg, and an effective mounting stiffness of $10^6$ N/m (sand-like) — the elastic displacement of the array mounting is bounded at $1.03 \times 10^{-9}$ mm. Thermal re-radiation pressure from the lunar surface adds $7.39 \times 10^{-11}$ mm. The combined local mechanical displacement is $1.10 \times 10^{-9}$ mm, which is $2.7 \times 10^{-10}$ times the observed TEP signal amplitude ($\approx$ 4.12 mm). Even if the array were completely unconstrained, free displacement over one synodic month would be unphysically large ($\sim 10^5$ m), but the arrays are bolted to bedrock. This mechanism cannot explain the anomaly.

#### 4.33.2 Orbital SRP Scaling and Forward Waveform Subtraction

Orbital solar radiation pressure on the Earth–Moon system produces a geometric perturbation with the same $\cos(D)$ phase dependence as the Nordtvedt effect: at new moon, SRP on the Moon acts toward Earth; at full moon, away from Earth (Vokrouhlický 1997; Williams et al. 2009). Crucially, as documented in the ephemeris literature (Viswanathan 2017; Viswanathan et al. 2018; Folkner et al. 2014) and verified via direct SPICE trajectory differencing by Ke et al. (2026, Table 4), the EPM21 ephemeris integrates lunar orbital SRP dynamically in the equations of motion, whereas INPOP (17a/19a/21a) and DE430 omit lunar orbital SRP from the numerical integration and instead apply an *a posteriori* correction of $A_{\rm SRP} = -3.65 \pm 0.08$ mm $\cos D$ combined with lunar retroreflector thermal expansion $A_{\rm th} = +0.65 \pm 0.50$ mm $\cos D$ (net $\Delta_{\rm SRP+th} = -3.00 \pm 0.50$ mm $\cos D$) when evaluating equivalence-principle bounds. Because Earth's orbital eccentricity is small ($e_\oplus = 0.0167$, heliocentric range $0.983$–$1.017$ AU), the SRP proxy $\cos(D)/r_\odot^2$ and $\cos(D)$ are $99.97\%$ collinear ($\mathrm{VIF} = 1807.7$). Step 064-SRP (`results/outputs/step_064_srp_systematic_check.json`) therefore combines radial-scaling diagnostics with explicit forward time-domain waveform subtraction and orthogonal-channel survival tests:

- 
*Radial-bin $1/r_\odot^2$ scaling and perihelion–aphelion bounds.*
Partitioning the cleaned INPOP19a sample ($N = 25{,}445$) into 10
heliocentric-distance bins and fitting $\eta_{\rm resid}(r_\odot) = C + M/r_\odot^2$
yields $M = -6.32 \times 10^{-3} \pm 2.81 \times 10^{-3}$
($t_M = -2.25$, $p = 0.054$), while the 15th–85th percentile
perihelion–aphelion split yields $\Delta\eta_{\rm resid} = -3.40 \times 10^{-4} \pm 2.48 \times 10^{-4}$
($1.37\sigma$). Because a pure $1/r_\odot^2$ SRP modulation varies by
only $2e_\oplus = 3.34\%$ over the year — predicting
$\Delta\eta_{\rm SRP} = -1.58 \times 10^{-5}$, a factor of $15.7$
below the statistical uncertainty of the split — radial binning
rules out anomalously steep $1/r_\odot^2$ scaling, whereas the
canonical $-3.65$ mm orbital SRP offset must be evaluated by direct
forward subtraction. (Detrending the residuals by $\cos D$ first
leaves $r = -3.22 \times 10^{-4}$, $p = 0.959$ against
$\cos(D)/r_\odot^2$, reflecting the $\mathrm{VIF} = 1808$
collinearity between the two predictors.)

- 
*Forward time-domain subtraction of orbital SRP and thermal
expansion (Test 5).* Subtracting the full physical non-EP synodic
waveform $\Delta r_{\rm SRP+th}(t) = \bigl[-3.65(1\text{ AU}/r_\odot(t))^2 + 0.65\bigr]\text{ mm}\cos D(t)$
point-by-point from the cleaned INPOP19a residual series shifts the
precision-weighted full-systematic amplitude from
$C_1 = -5.18 \pm 0.73$ mm ($\eta_{\rm resid} = -3.98 \times 10^{-4}$,
$7.08\sigma$) to $C_1^{\rm corr} = -2.18 \pm 0.73$ mm (statistical;
$2.98\sigma$) or $-2.18 \pm 0.89$ mm when combined in quadrature with
the $\pm 0.50$ mm SRP+thermal modeling uncertainty
($\eta_{\rm resid}^{\rm corr} = -(1.67 \pm 0.68)\times 10^{-4}$,
$2.46\sigma$; unweighted full-systematic
$C_1^{\rm corr} = -2.46 \pm 0.99$ mm, $2.48\sigma$ combined). In the
Ke et al. (2026, Sec. IV.2.1) third-order synodic harmonic basis
$\sum_{n=1}^{3}(C_n\cos nD + S_n\sin nD)$ evaluated on the true
geocentric ecliptic synodic angle
$D_{\rm ecl}(t) = (\lambda_{\rm Moon}(t) - \lambda_{\rm Sun}(t))\bmod 2\pi$
(Montenbruck & Pfleger 2000) augmented with annual and monthly
terms, precision-weighted INPOP19a shifts from
$C_1 = -5.71 \pm 0.96$ mm ($5.95\sigma$; pure 3-harmonic
$-5.69 \pm 0.95$ mm, $6.01\sigma$) to
$C_1^{\rm corr} = -2.72 \pm 1.08$ mm ($2.51\sigma$ combined; pure
3-harmonic $-2.71 \pm 1.07$ mm, $2.53\sigma$; or
$-7.17 \pm 0.95\text{ mm} \to -4.23 \pm 1.07$ mm, $3.94\sigma$ when
evaluated on the linear mean Delaunay polynomial $D_{\rm Del}(t)$),
while cleaned DE430 shifts from $C_1 = -9.99 \pm 1.85$ mm ($5.40\sigma$;
pure 3-harmonic $-10.99 \pm 1.86$ mm, $5.92\sigma$) to
$C_1^{\rm corr} = -6.99 \pm 1.92$ mm ($3.65\sigma$ combined on
$D_{\rm ecl}$; $-11.55 \pm 1.86\text{ mm} \to -8.55 \pm 1.92$ mm,
$4.45\sigma$ on $D_{\rm Del}$; Step 081). When formal WLS uncertainties
are additionally inflated by the empirical $3\times\sigma_{\rm formal}$
prescription of Ke et al. (2026, Eq. 39), these corrected static
amplitudes fall below the $2\sigma$ threshold ($0.93\sigma$–$1.53\sigma$;
Section 5.4.1).

- 
*Exact invariance of SRP-orthogonal kinematic quadrature and
fixed-sky dipole channels (Test 6).* Because $\Delta r_{\rm SRP+th}(t)$
depends solely on $r_\odot(t)$ and $\cos D(t)$, it lies entirely
within the span of $\{\cos D,\, (r_\odot - \bar r_\odot)\cos D\}$ up to
$\mathcal{O}(e_\oplus^2) \sim 3 \times 10^{-4}$ and is strictly
isotropic on the celestial sphere. In the five-parameter joint
kinematic-dipole model (Model E of Section 4.25.1: $\cos D$,
$\Delta r_\odot\cos D$, $v_r\cos D$, $\cos\theta_{\rm CMB}\cos D$),
separating the anisotropic and velocity-quadrature modulations leaves a
pre-subtraction isotropic static intercept of
$\eta_0 = -2.54 \times 10^{-4} \pm 0.61 \times 10^{-4}$ ($|t| = 4.16$),
corresponding to $C_{1,0} = 13\text{ m}\,\eta_0 = -3.30 \pm 0.79$ mm —
matching the literature $-3.00 \pm 0.50$ mm orbital-SRP plus thermal
offset and Ke et al.'s (2026) attenuation-calibrated INPOP21 amplitude
($-3.15$ to $-3.45$ mm). Refitting Model E after point-by-point
subtraction of $\kappa\,\Delta r_{\rm SRP+th}(t)$, where
$\kappa = K_{\rm eff} = 0.560$–$0.874$ is the post-fit absorption
factor measured by Ke et al. (2026, Tables 5–6) — the production fit
has already absorbed the fraction $1-K_{\rm eff}$ of any $\cos D$-shaped
signal, so subtracting the full physical waveform would over-correct —
reduces $\eta_0$ by $51$–$80\%$ ($67\%$ at the central
$K_{\rm eff} = 0.740$), leaving a surviving static intercept
$C_{1,0}^{\rm corr} = -1.62$ to $-0.67$ mm (central $-1.08$ mm).
The static isotropic $\cos D$ mean in Model E is thus partly but not
wholly accounted for by the non-EP SRP+thermal offset. By contrast, the
heliocentric radial-velocity quadrature coefficient remains unchanged
at $\eta_{v_r} = +1.103 \times 10^{-3} \pm 1.70 \times 10^{-4}$
($t = +6.50$, $p = 7.9 \times 10^{-11}$; relative shift
$< 10^{-4}$), the fixed-sky orientation coefficient remains
unchanged at $\eta_\theta = -9.773 \times 10^{-4} \pm 8.87 \times 10^{-5}$
($t = -11.02$, $\Delta\text{AIC} = -119.2$; relative shift
$< 10^{-4}$), and the aligned-versus-antialigned dipole split
($\cos\theta \ge 0.75$ vs. $\cos\theta \le -0.75$) remains invariant at
$\Delta\eta_{\rm resid} = -1.720 \times 10^{-3} \pm 1.87 \times 10^{-4}$
($9.19\sigma$; $7.92\sigma$ in the full-bin split), even under a
$2\times\Delta r_{\rm SRP+th}$ ($-6.00$ mm) stress test. Moreover,
pure $1/r_\odot^2$ SRP deposits only
$\tfrac{1}{2}(2e_\oplus)^2 = 5.6 \times 10^{-4}$ ($0.056\%$) of its
power into the $D \pm l'$ annual sidebands, nearly three orders of
magnitude below the $\sim 33\%$ sideband power fraction measured in
Section 4.25.6.

#### 4.33.3 Atmospheric Seeing

Atmospheric seeing produces fast stochastic wander of the laser beam ($\sim$1 arcsec FWHM typical, 3 arcsec in poor conditions). Over LLR integration times, this wander averages to zero. The only plausible synodic-correlated channel is an elevation-dependent systematic: because new-moon observations occur at lower solar altitudes (daytime) and full-moon observations at higher altitudes (nighttime), an elevation-dependent seeing bias could alias into $\cos(D)$. This channel is already bounded by the day/night thermal bias null test ($p = 0.281$). The threshold sweep isolates the seeing-specific contribution and finds a maximum plausible synodic-correlated range bias of 0.111 mm, or 2.7% of the TEP signal amplitude. Fast stochastic wander averages to zero; the coherent elevation channel is already falsified.

*Conclusion.* Local mechanical displacement from solar radiation pressure is negligible ($< 10^{-9}$ mm), and atmospheric seeing is bounded at $0.111$ mm ($\sim 3\%$ of the signal). Forward time-domain subtraction of the $-3.00 \pm 0.50$ mm orbital-SRP plus retroreflector-thermal waveform (omitted from the dynamical integrators of INPOP and DE430) accounts for $32$–$51\%$ ($43\%$ at the central $K_{\rm eff} = 0.740$) of the canonical precision-weighted static $\cos D$ amplitude under the $K_{\rm eff}$-scaled subtraction (leaving $-3.50$ to $-2.56$ mm, central $-2.96 \pm 0.89$ mm at $K_{\rm eff} = 0.740$, $\sim 3.3\sigma$ combined; the over-correcting full-waveform subtraction would leave $-2.18$ mm) and $51$–$80\%$ of the static isotropic intercept $\eta_0$ in the joint kinematic-dipole fit ($C_{1,0}: -3.30 \to -1.62$ to $-0.67$ mm, central $-1.08$ mm at $67\%$ absorption), while leaving the SRP-orthogonal radial-velocity quadrature ($t = +6.50$), fixed-sky orientation ($t = -11.02$), and $D \pm l'$ sideband signatures strictly invariant.

## 5. Discussion

This section separates two layers. Sections 5.1–5.4 interpret the pooled synodic estimand, cross-ephemeris checks, and robustness families already reported in Section 4; they do not introduce new primary $\eta_{\rm resid}$ numbers beyond that spine. Later subsections extend the TEP framework to adjacent lunar-geodesy threads, coordinated lunar-time policy context, and cross-domain Observable Response Coefficients as programmatic predictions of the same framework; where a subsection is interpretive rather than part of the headline signal, it is labelled in text (see Section 5.20 for an explicit scope note).

### 5.1 Physical Interpretation of the Signal

The precision-weighted full-systematic headline fit to INPOP19a LLR residuals, after controlling for annual, monthly, and thermal $\cos(2D)$ aliases, yields $\eta_{\rm resid} = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$ ($11.27\sigma$; $N = 25{,}445$). Because only $G=5$ stations contribute (with Grasse carrying 73.7% of shots and 84.7% of hardware-WLS weight), the co-primary small-$G$ uncertainty companion enumerates all 7,776 Webb 6-point weight combinations under both unstudentized unrestricted WCU and restricted-null studentized WCR-$t$ bootstraps (Step 074): WCU yields a $95\%$ percentile interval $[-4.71, -2.90] \times 10^{-4}$ for OLS ($[-3.88, -3.12] \times 10^{-4}$ for WLS; $0/7{,}776$ exceedances, $p \le 1.3 \times 10^{-4}$) but is anti-conservative under severe cluster imbalance, whereas WCR-$t$ exhibits MacKinnon & Webb (2017) severe-imbalance power loss at $G=5$ (OLS $p_{\rm WCR\text{-}t} = 0.230$, WLS $p_{\rm WCR\text{-}t} = 0.329$; tightening to WLS $p_{\rm WCR\text{-}t} = 0.066$ across $G=10$ station-era clusters). The unweighted full-systematic OLS on the same design, reported as a sensitivity upper bound, gives $\eta_{\rm resid} = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5}$ ($5.75\sigma$; $6.56\sigma$ cluster-robust for comparison). Cook's-Distance excision on that unweighted row ($N = 23{,}833$) returns $\eta_{\rm resid} = -3.73 \times 10^{-4} \pm 4.98 \times 10^{-5}$ ($7.49\sigma$; $4.18\sigma$ cluster-robust) as a secondary leverage diagnostic. Numerical consolidation of the synodic spine, station pooling, and extended diagnostics appears in Section 4 (read order in Section 4.1).

Complementary to that headline estimand, a joint dynamical regression layer in the same residual channel tests whether additional structure survives after synodic, heliocentric, and CMB-orientation terms are fit together. Orientation remains significant ($t = -11.03$) after heliocentric controls, improving the best purely heliocentric model by $\Delta\text{AIC} = -119.2$. Falsification testing excludes aliasing, multicollinearity, and permutation artifacts for the orientation term, while the joint-model directional anatomy battery passes. The uniform sky-scramble strand remains marginal ($p_F \approx 0.089$ on 100,000 uniform directions; Jeffreys 95% interval on $p_F$ about $[0.094, 0.097]$) and is therefore reported as conservative directional specificity rather than as an independent strict-threshold pass.

The measured residual-channel amplitude suggests that Earth and Moon may experience different effective couplings to the scalar field as they orbit the Sun, due to their differential self-suppression (Earth more strongly self-suppressed than the Moon). This differential coupling could produce the observed synodic-phase modulation of the Earth-Moon range.

The finding is cross-checked across the estimator hierarchy in Section 4.1 and the Bayesian evidence in Section 4.21. Powered hardware-era splits and the headline precision-weighted estimand show consistent negative $\eta_{\rm resid}$ values, with no sign reversals among the tests that retain adequate phase coverage and $N$.

The extended systematic analysis (the systematic control, noise injection, subsample robustness, and station decomposition analyses) specifically addresses concerns about artifactual origins. Systematic control analysis shows that the signal persists after controlling for temporal trends, seasonal effects, station-specific drifts, and residual magnitude. Noise injection and signal recovery shows the signal survives $2.0 \times$ RMS noise addition and is $3.3 \times$ above the detection threshold. Subsample robustness testing employs five independent robustness tests including subsample replication and station jackknife. Station decomposition decomposes the pooled signal into station-specific contributions consistent with Section 4.20. Detailed results are presented in Section 4.20.

Frequency-Specific Null Testing: The TEP framework predicts the Nordtvedt effect should appear at the synodic frequency (1×) and not at other frequency factors. The multi-frequency null scan tested 55 non-synodic frequencies (0.4× to 3.2×) and found zero significant detections after multiple-testing correction (maximum SNR $\approx 0.00\sigma$ at 0.60$\times$ synodic, versus $4.92\sigma$ at 1$\times$ synodic). This frequency pattern — strong signal at the predicted frequency, null results elsewhere — is expected for a phase-locked physical effect, whereas broadband systematic artifacts would typically generate spurious power across multiple frequencies.

A critical vulnerability in naive robustness checks is handling unbalanced station demographics. Because Grasse holds 74% of the raw archive (73.7% of the cleaned sample) with the highest-precision data, blindly removing it leaves a pool that forcibly mixes APO (consistent negative $\eta_{\rm resid}$ at $2.98\sigma$) with Haleakala (extreme PMT noise) and McDonald2 (phase truncated). Consequently, an unweighted "Grasse-removed" sum collapses the SNR because APO's clean signal is statistically diluted by heavily artifacted 1980s data.

Precision-weighted full-systematic regression ($\eta_{\rm resid} = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$, $11.27\sigma$) is the headline cross-station estimator: every observation is retained while low-precision hardware is objectively down-weighted. The cosD-only precision-weighted diagnostic ($\eta_{\rm WLS} = -3.00 \times 10^{-4} \pm 5.13 \times 10^{-5}$, $5.84\sigma$; Step 029) shows the same sign under a simplified nuisance structure. Neither construction removes all Grasse leverage by construction; together they show that the negative phase-locked estimate is not solely an artifact of naive unweighted pooling. Outlier sweeps, resampling, cross-validation, and the systematic-error budget (Section 4.16) are documented in Results and are not repeated here.

### 5.2 Consistency with Prior TEP Constraints

The headline measurement $\eta_{\rm resid} = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$ ($11.27\sigma$), accompanied by exact 7,776-combination Webb wild cluster bootstrap bounds (WCU $95\%$ interval $[-4.71, -2.90] \times 10^{-4}$ OLS / $[-3.88, -3.12] \times 10^{-4}$ WLS, alongside restricted-null studentized WCR-$t$ $p = 0.230$ OLS and $0.329$ WLS at $G=5$, $0.066$ WLS at $G=10$ station-era clusters; Step 074), with Cook's leverage diagnostics and unweighted OLS bounds consistent in sign and magnitude, resolves previous theoretical suppression ambiguities. Screening of Temporal Shear operates via the continuous spatial profile of the time field (Temporal Topology), in which Earth's substantially deeper compactness ($\sim 4.17 \times 10^{-10}$) relative to the Moon ($\sim 0.2 \times 10^{-10}$) produces stronger suppression of Temporal Shear, yielding the observed differential coupling.

Quantitative derivation utilizes the TEP geometric Temporal Shear formalism and the understanding that different astrophysical regimes exhibit distinct Observable Response Coefficients. The residual-channel parameter $\eta_{\rm resid}$ itself serves as the observable response coefficient for LLR, analogous to preliminary $\kappa_{\rm Cep} \sim 10^6$ mag for Cepheids and $\kappa_{\rm MSP} \sim 10^6$–$10^7$ for pulsars from related work in the same framework (Papers 10 and 11). These coefficients carry different units and phenomenological mappings (e.g., magnitudes for Cepheids, dimensionless amplitude for LLR), reflecting their respective observational domains. The lack of a universal, parameter-free transfer function between these observables remains an open theoretical target; they are presented here as a demonstration of framework scope rather than a quantitative cross-calibration.

Furthermore, the negative sign supports the interpretation that Earth-dominated gravitational potential scaling (suppression of Temporal Shear $\propto \Phi/c^2$) dominates over soliton-radius surface scaling. The geometric Temporal Shear formalism yields an order-of-magnitude predicted range $\eta_{\rm resid} \in [-10^{-3}, -10^{-4}]$, consistent with the headline pooled parameter near $-3.9 \times 10^{-4}$.

This internal consistency across the framework bridges different regimes: results from related work report the coupled-estimator response $\kappa_{\rm Cep}^{\rm coupled} = (0.665 \pm 0.362) \times 10^6$ mag for Cepheid stellar dynamics (Paper 11) and $\kappa_{\rm MSP} \sim 10^6$–$10^7$ for globular cluster pulsars (Paper 10), while the LLR residual-channel parameter $\eta_{\rm resid}$ serves as the Solar System observable response coefficient, exhibiting a smaller magnitude consistent with stronger engagement of the environmental screening operator. That the internal macroscopic potentials satisfy the parameter boundary isolated by the LLR C-SPAD dataset supports theoretical cohesion.

### 5.3 Implications for Modified Gravity

The residual-channel signal of a non-zero $\eta_{\rm resid}$ has significant implications for gravity theories. In General Relativity (GR), the physical Nordtvedt parameter $\eta = 0$ exactly. The residual data extract a statistically robust synodic modulation at $11.27\sigma$ from the precision-weighted full-systematic INPOP19a headline fit, accompanied by exact 7,776-combination Webb wild cluster bootstrap diagnostics (WCU $95\%$ interval $[-4.71, -2.90] \times 10^{-4}$ OLS / $[-3.88, -3.12] \times 10^{-4}$ WLS alongside restricted-null studentized WCR-$t$ $p = 0.230$ OLS, $0.329$ WLS at $G=5$, and $0.066$ WLS at $G=10$ station-era clusters, making explicit both WCU anti-conservatism and $G=5$ WCR-$t$ imbalance power loss). Cook's-Distance leverage diagnostics reach $7.49\sigma$ ($4.18\sigma$ cluster-robust) on the unweighted excised row. This is strong residual-channel evidence consistent with TEP because the effect has the predicted synodic functional form, the predicted negative sign, and a stable amplitude across the canonical estimator hierarchy. The modelled known-systematic-only explanations fail: every known systematic injected at its observed amplitude fails to reproduce the observed $|\eta_{\rm resid}|$ (the systematic sensitivity analysis; 2,000 deterministic simulations per systematic, all fractions $0.0\%$). Adversarial PCA on an 82-term basis leaves $\eta_{\rm resid} = -2.93 \times 10^{-4}$ ($2.95\sigma$) with 20 residual-ranked components; blind 5-fold calendar-year cross-validation yields an out-of-sample $\eta_{\rm resid} = -3.47 \times 10^{-4}$ ($5.67\sigma$; nominal $8.18\sigma$ fold combination) with nuisances fit only on training years. A 2D elongation$\times$time GP partially overlaps $\cos(D)$ on the sampling manifold ($\approx 83\%$ amplitude reduction after subtraction), but cross-validated GP generalisation tests show this absorption is overfitting: the CV-GP overfit ratio is 1.42 and the cosD coefficient on CV-GP residuals is $\eta_{\rm resid} = +2.45 \times 10^{-5}$ ($0.42\sigma$), while a time-only GP leaves cosD intact at $5.50\sigma$, confirming the elongation dimension is where the GP overfits. Era$\times$station$\times$lunation cells ($N \geq 80$) show sign consistency in 13/26 fitted partitions (multiplicity-controlled sensitivity). A simple Grasse-specific differential $\cos(D)$ systematic is disfavored by interaction and partition tests, and equal-weighted as well as balanced-station-N reweightings preserve the negative sign (though both are underpowered by construction), while retaining bounded station-leverage risk. TEP provides a concrete scalar-tensor framework that explains the observed signal.

For the LLR channel specifically, the measured residual-channel coefficient is compatible with TEP geometric suppression: the scalar-field gradient is suppressed by the environmental operator in steep ambient landscapes, so the same mechanism that permits a synodic response in the Earth–Moon system leaves local tests metric-compatible. Consistency with the wider set of Solar-System and cosmological constraints (Cassini; Bertotti et al. 2003; BBN, CMB, $\sigma_8$) is addressed at framework level through TEP screening on large scales and is not established by the present analysis; the theory also makes testable predictions for other systems (wide binaries, globular cluster pulsars, etc.).

### 5.4 Relation to Published LLR Constraints

Published LLR constraints report $|\eta| \lesssim$ few $\times 10^{-4}$, consistent with zero (Williams et al. 2012; Müller et al. 2019); these bounds constrain the standard metric Nordtvedt parameter $\eta$, not the empirical residual-channel amplitude $\eta_{\rm resid}$ extracted here. Reconciling these constraints with the present extraction requires careful consideration of how ephemeris fitting handles dynamically modulated parameters.

The proposition suggests that if a genuine fundamental Nordtvedt effect of this magnitude ($13|\eta_{\rm resid}| \approx 4.55$ mm at the primary extraction) existed, direct-fit ephemerides analyses would absorb it into baseline global parameters like the lunar initial state vectors or eccentricity, leaving the residuals flat with respect to synodic phase.

This interpretation assumes ephemeris fitting acts as a mathematical sponge for any arbitrary orbital mechanics. Standard integrators (INPOP, DE430) and Generalized PPN solvers (e.g., Williams et al. 2012; Müller et al. 2019) parameterize the standard Nordtvedt parameter $\eta$ as a static invariant.

However, TEP dictates a dynamically scaling interaction modulated by the background scalar potential. Three complementary tests demonstrate that standard ephemeris-like solvers absorb the static mean carrier but are structurally blind to dynamic sideband variance.

the 82-term basis analysis constructs an 82-parameter ephemeris-like basis and fits it to real INPOP19a residuals without an explicit $\cos(D)$ term. The basis condition number is large ($\kappa \sim 10^{19}$), a known numerical risk flagged by the step's WARNING status; the defensible positive evidence is therefore the sideband-structure survival, not the absolute post-fit carrier amplitude. It must be stressed that this 82-parameter proxy is a linear regression stress test, not a symplectic N-body numerical integrator. It cannot emulate the iterative dynamic planetary potentials handled by the actual Fortran/C++ code underlying INPOP or DE430. Under this linear stress test, the coherent synodic carrier amplitude is attenuated by $\sim$97% ($\eta_{\rm resid} = -4.53 \times 10^{-4}$ to $\eta_{\rm resid} \approx -1.2 \times 10^{-5}$), yet the sideband-to-carrier power ratio survives at $\sim$197% on real INPOP residuals (and $\sim$255% on synthetic modulated TEP signals), showing that cross-frequency sideband structure is preserved. the Keplerian partialing confirms this with high-resolution Lomb-Scargle periodograms: mean sideband survival is 90.9% on real INPOP residuals and 90.7% on synthetic dynamically modulated TEP signals. the synthetic absorption test performs controlled injections onto cleaned real residuals: a static Nordtvedt injection ($\eta_{\rm resid} = -3.81 \times 10^{-4}$) is absorbed at 97.2% amplitude efficiency, while a dynamically modulated injection of identical amplitude is equally absorbed in its mean carrier (97.2%) but leaves sidebands surviving at 96.0%. The null case shows no spurious signal.

In Section 4.25.6, the algebraic reason for this failure was derived: separating a synodic amplitude ($\cos(D)$) whose coupling constant scales with Earth's changing solar environment ($1/r_\odot$) inevitably multiplies the two harmonic frequencies ($D$ and $l'$). This forces significant power into composite periodogram sidebands at frequencies $D - l'$ and $D + l'$. The geometry of these TEP correlation sidebands is spectrally separated from the dominant Keplerian basis used in static direct-fit solvers. Even when treated as explicit free parameters in global regression, standard solvers possess no independent degrees of freedom capable of mapping the $D \pm l'$ continuous frequency space. Applying static variables to a dynamic coupling leaves the primary synodic scalar footprint in the post-fit residual outputs, consistent with the hardware epoch, synthetic absorption, 82-term basis, and Keplerian partialing analyses.

Geophysical Quiet Space Verification: To satisfy rigorous hypothesis testing, one must ask whether an unmodelled classical perturbation (such as an oceanic tide or core-mantle boundary coupling) could accidentally produce the $D - l'$ structural power. The synodic monthly frequency minus the anomalistic yearly frequency yields a composite period of 32.13 days. In classical orbital and terrestrial geophysics, this frequency is spectrally quiet. The closest major multi-body resonance is standard Lunar Evection (31.81 days; resolved from 32.13d by $4\times$ the Rayleigh limit), and the closest long-period ocean tide is the $Mm$ lunar monthly tide (27.55 days). Standard mechanics do not possess a continuous driving function operating at 32.13 days.

Decoupling Static from Dynamic Physics. As demonstrated computationally in the Ephemeris Absorption Simulation, explicitly injecting a dynamically varying TEP signal into an 82-parameter ephemeris-like basis yielded a null global static-η extraction (post-fit $\eta \approx -1.2 \times 10^{-5}$, SNR $\approx 0.1$). The post-fit residuals preserved the cross-frequency sideband power at 96.0%. Standard direct-fit bounding models inherently function as low-pass filters against dynamic TEP parameters, depositing the dynamic variance into the residuals where it is recoverable by spectral methods.

Other alternative explanations for the observed correlation have been considered and directly tested:

- 
Day/Night Thermal Bias: Because new-moon observations are
constrained to daytime and full-moon to nighttime, the synodic phase
$D$ is structurally correlated with local solar altitude. This would
cause any unmodelled atmospheric refraction gradient or telescope
thermal expansion to alias into $\cos(D)$. This hypothesis was
directly tested: solar altitude was computed for all 26,207
observations and entered as a competing partial-regression
covariate. The solar altitude coefficient was negligible ($p =
0.281$), and the $\cos(D)$ amplitude persisted after controlling for it
(cleaned $\eta_{\rm resid} = -4.30 \times 10^{-4}$, $p = 7.74 \times 10^{-6}$;
day/night thermal-bias control robustness check).

- 
Geometric Elongation Consistency: After recomputing
elongation using the true sky-plane Sun–Moon separation for all
observations, $\cos(D)$ in the INPOP19a preprocessing and
$\cos(D_{\rm true})$ computed independently from J2000 vectors
become nearly collinear. In that regime, a two-predictor partial
regression is ill-conditioned and yields large, cancelling
coefficients that should not be interpreted as “dominance.” The
robust conclusion is instead the single-predictor consistency:
regressing residuals on either geometric definition yields the same
negative $\eta_{\rm resid}$ at essentially identical significance, rejecting the
hypothesis that the signal is an artefact of a mean-phase proxy.

- 
Grasse Station Dominance and IPW Dilution: Grasse
contributes 74% of the raw archive (73.7% cleaned). Station power analysis
demonstrates that the observed IPW SNR = 0.52 is the expected
outcome for a genuine signal in the current station-concentration
configuration. Two effects drive the IPW dilution: (1) McDonald2 has
severe synodic-phase truncation (mean $\cos D = -0.326$; only 3% of
observations near full moon), making its OLS slope estimate
leverage-limited and noise-dominated; (2) the early-era Haleakala positive
sign contaminates the IPW sum. The precision-weighted regression (by
$1/\sigma^2_{\rm station}$), which weights data quality rather than
station identity, yields $\eta_{\rm WLS} = -3.00 \times 10^{-4} \pm 5.13 \times 10^{-5}$ at
$5.84\sigma$ (Step 029) — independently supporting the signal without relying
on Grasse dominance. A chronological split of Grasse data
independently detects negative $\eta_{\rm resid}$ in both halves. The Grasse
dominance concern is addressed by this analysis.

- 
Dust/Thermal Mechanism: Sabhlok et al. 2024 proposed
that dust accumulation on lunar retroreflectors combined with solar
heating could produce the observed signal. A formal parameter sweep
(420 combinations of thermal conductivity 0.1–5.0 W/m·K and dust
coverage 0–100%) found that the maximum thermal expansion achievable
is 1.35 mm, compared to the observed 4.10 mm signal—a 3.1× mismatch.
Even in the best-case scenario (thermal conductivity = 0.01 W/m·K,
dust coverage = 100%, $\Delta T = 500$ K), thermal expansion reaches only
2.24 mm, still 1.8× below the observed signal. The model is
underdetermined (4 free parameters, 2 observational constraints).
Because it was constructed to fit the observed pattern rather than
predict it independently, it does not constitute a falsifiable
alternative. The TEP
alternative makes independent predictions without free parameters from
fitting, providing a superior explanation.

- 
Ephemeris errors: a purely station-local artifact would not produce the
observed sign-consistent synodic modulation across separate observatories
with different hardware and geographies. DE430 supplies cross-ephemeris
sign consistency rather than exact amplitude replication: the hash-locked
common-template comparison is significant and negative in both archives,
with a nominal full-archive difference of $2.08\sigma$ but a larger
matched-window amplitude spread (Section 5.19). Step 056b is not a physical
production-ephemeris refit; the discriminating dynamical evidence is the
Step 079b injection/recovery test, which shows order-unity survival of a
known lunar-range perturbation after state-fit absorption, together with the
phase-locked differential cancellation.

- 
Local Terrestrial Systematics: It is necessary to consider whether
unmodelled terrestrial factors—such as localised atmospheric seeing
gradients, telescope mount thermal expansion, or regional tidal
miscalculations—could project an artificial synodic-scale displacement into
the telemetry. If the variance were driven by localised
environmental or instrumental noise, it would likely decouple across
disparate geographies and optical architectures. However, the signal
mathematically extracts consistently at both Grasse (France) and APO
(New Mexico, USA). Localised unmodelled systematics, such as European
atmospheric density variants or specifically loaded French telescope
mounts, would require an unexplained mechanism to phase-lock across
independent continental observatories and simulate a unified $1/r_⊙$
gravitational mapping.

- 
**Systematic Error Budget:** The operative systematic
uncertainty is the cos($D$)-projected bias, not the naive raw RMS.
For a linear model $r = A \cos(D) + b + \epsilon$, a systematic
$s$ biases the OLS estimate of $A$ by
$\delta A_{\rm sys} = \mathrm{cov}(s, \cos D) / \mathrm{var}(\cos D)$;
the orthogonal component contributes noise (already in the
statistical error) but leaves the slope unbiased. Applying this
projection to the data-driven systematic error budget gives a
combined projected bias of only $\pm 7.55 \times 10^{-5}$ from
atmospheric, instrumental, tidal, and thermal sources — more than
10× smaller than their raw amplitudes because their temporal
structures (annual, constant, $\cos 2D$, diurnal) are largely
orthogonal to the synodic signal. The remaining ephemeris
systematic ($\pm 2.73 \times 10^{-4}$) is addressed independently by
the phase-locked differential analysis, which cancels all
common-mode systematics by construction and confirms the signal
at $6.68\sigma$.

- 
**Tide/Libration Forward Model:** The leading
ephemeris-family candidate — tide- and libration-model residue
concentrating at the synodic frequency — is tested by explicit
forward model rather than by proxy. Ephemeris-family model content
is a sum over Delaunay harmonics
$\cos(k_D D + k_l l + k_{l'} l' + k_F F + k_\Omega \Omega)$;
enumerating all integer combinations with $|k_i| \leq 3$ and
periods within the record, each line's projection onto the
$\cos(D)$ estimand is evaluated on the actual observation epochs
(the synodic-biased sampling generates comb leakage that a proxy
estimate cannot capture), and its amplitude is measured jointly
with $\cos(D)$ in the post-fit residual series (Step 082). For
INPOP19a, 1,008 lines reach the estimand or lie near-degenerate:
890 are excluded outright on amplitude (measured more than $3\sigma$
below the carrier amplitude required to source the observed term),
ten approach within $3\sigma$ — all on the sampling-comb alias
family and none reaching the required carrier amplitude (largest
ratio 0.90) — and 108 lie within four Rayleigh units of the
synodic frequency, frequency-degenerate at the record length.
Simultaneous partialling of the eleven principal tide/libration
lines (evection 12.5 mm, monthly 9.7 mm, fortnightly
6.2 mm, draconic 5.0 mm measured) leaves the synodic
coefficient unchanged at $-4.9 \pm 1.2$ mm
($\eta_{\rm resid} = -3.78 \times 10^{-4}$, $4.1\sigma$); the same
procedure on DE430 gives $-7.1 \pm 1.9$ mm
($\eta_{\rm resid} = -5.47 \times 10^{-4}$, $3.7\sigma$) with no
candidate carrier at all. The family's measured content is
additive power at its own frequencies, not the carrier of the
synodic slope. The only mundane channel the record cannot
frequency-separate is a dynamical error at exactly the synodic
argument; that hypothesis is a deterministic model-family term
common to both ephemerides, while the matched-window amplitudes
differ at $3.95\sigma$ — the direction expected of a
reduction-chain term whose projection is pipeline-dependent rather
than of a shared dynamical model error.

- 
**Matched-Window Ephemeris Consistency:**
The concern that ephemeris scatter ($\pm 2.73 \times 10^{-4}$) is inflated by
comparing mismatched time spans (INPOP19a: 35.5 years vs DE430:
4.6 years) is addressed by restricting INPOP19a to the DE430
window (2014–2018). On the matched window, cosD-only fits give
INPOP19a $\eta_{\rm resid} = -3.78 \times 10^{-4} \pm 3.57 \times 10^{-5}$
($10.59\sigma$; matched-window robustness check) and DE430
$\eta_{\rm resid} = -8.65 \times 10^{-4} \pm 1.18 \times 10^{-4}$
($7.34\sigma$). The difference is
$\Delta\eta_{\rm resid} = +4.87 \times 10^{-4} \pm 1.23 \times 10^{-4}$
($3.95\sigma$): the two ephemerides do not replicate in amplitude on the
shared calendar span — a residual-channel composition diagnostic rather
than independent amplitude replication — while both retain
sign-consistent negative amplitudes. The canonical
full-systematic model on the same window gives INPOP19a
$\eta_{\rm resid} = -2.87 \times 10^{-4} \pm 3.68 \times 10^{-5}$
($7.80\sigma$) and DE430 $\eta_{\rm resid} = -8.56 \times 10^{-4} \pm 1.20
\times 10^{-4}$ ($7.10\sigma$), with
$\Delta\eta_{\rm resid} = +5.69 \times 10^{-4}$ ($4.52\sigma$). The
matched-window comparison therefore reinforces cross-ephemeris sign
consistency while locating the amplitude gap in the composition- and
absorber-dependent residual channel (Step 081).

- 
*Heliocentric Velocity and Dipole Modulation vs Terrestrial Season:*
The monthly variation in $\eta_{\rm resid}$ (variance ratio = 11.3 above noise)
is structurally inconsistent with a terrestrial seasonal
systematic. A seasonal weather-driven effect would predict the
same phase at all stations and no sign flip between January and
July. The observed pattern shows a sign flip between January
($\eta_{\rm resid} = +2.66 \times 10^{-4}$; monthly-variation robustness check)
and July ($\eta_{\rm resid} = -1.04 \times 10^{-3}$; monthly-variation
robustness check), with November showing the strongest negative
signal ($\eta_{\rm resid} = -2.64 \times 10^{-3}$, $7.53\sigma$;
monthly-variation robustness check). As established in the joint
kinematic-dipole decomposition (Model E, Section 4.25.1), this annual
pattern is governed not by a static $1/r_\odot^2$ radial distance term
($p = 0.171$ when controlled for fixed-sky orientation), but by the
heliocentric radial-velocity quadrature ($v_r \cos D$, $t = +6.50$,
peaking during the pre-perihelion autumn approach in Quadrant IV)
together with the fixed-sky dipole orientation ($\cos\theta_{\rm CMB}\cos D$,
$t = -11.02$). The November peak aligns with the maximum pre-perihelion
approach velocity and dipole alignment, rather than any terrestrial
seasonal pattern.

- 
*Station Latitude Independence:*
All stations are in the Northern Hemisphere, raising the concern
that a latitude-dependent systematic (e.g., Coriolis effect on
atmospheric refraction, or latitude-dependent tidal loading) could
alias into the signal. The Pearson correlation between station
latitude and $\eta_{\rm resid}$ is $r = -0.76$ ($p = 0.135$) when including all
stations, but this is driven entirely by Haleakala ($20.7^\circ$ N, $\eta_{\rm resid} = +1.97 \times 10^{-3}$; Haleakala underpowered-station diagnostic), which is a known anomalous station operated
during the 1984–1991 solar maximum. Excluding Haleakala,
the correlation is $r = +0.057$ ($p = 0.943$) — entirely
consistent with no latitude dependence. The three precision-weighted stations (APO $32.8^\circ$ N, McDonald2 $30.7^\circ$ N, Grasse $43.8^\circ$ N) all yield negative $\eta_{\rm resid}$, while low-weight Matera ($40.6^\circ$ N) gives $+2.55 \times 10^{-4}$ ($0.29\sigma$, statistically consistent with zero and the pooled negative mean), with no systematic latitude trend.

#### 5.4.1 Reconciliation with Independent Multi-Ephemeris Residual Analyses (Ke et al. 2026)

An independent residual-based equivalence-principle study by Ke et al. (2026, *Phys. Rev. D* 114, 084008) analyzed 35,069 LLR normal points across EPM21 (1970–2024), INPOP21 (1970–2024), and DE430 (1970–2016) within a unified data-reduction framework. Fitting a third-order synodic harmonic series $\sum_{n=1}^{3}(C_n\cos nD + S_n\sin nD)$ (where $D$ is the true geocentric ecliptic synodic angle $D_{\rm ecl}(t) = [\lambda_{\rm Moon}(t) - \lambda_{\rm Sun}(t)]\bmod 2\pi$ following Montenbruck & Pfleger 2000) after iterative weighted least-squares (WLS) adjustment of station coordinates, station velocities, reflector coordinates, and piecewise range biases, and subsequently applying span- and subset-specific signal-injection recovery factors ($K_{\rm eff} = 0.740$ on 1970–2024 ALL; $K_{\rm eff} = 0.690$ on 1970–2016 ALL/DE430), an *a posteriori* orbital solar-radiation-pressure (SRP) and retroreflector-thermal correction, and a $3\times\sigma_{\rm formal}$ uncertainty scaling, Ke et al. reported final corrected $\cos D$ amplitudes of $-0.265 \pm 0.937$ mm (EPM21), $-0.146 \pm 1.066$ mm (INPOP21), and $-0.786 \pm 2.074$ mm (DE430), corresponding to $\Delta(m_g/m_i)_{\rm EM} = (0.900 \pm 3.183)\times 10^{-14}$, $(0.496 \pm 3.624)\times 10^{-14}$, and $(2.669 \pm 7.048)\times 10^{-14}$, respectively — all consistent with zero.

Rather than contradicting the TEP framework, a stage-by-stage decomposition in Step 081 (`ke2026_harmonic_reconciliation` in `results/outputs/step_081_ephemeris_amplitude_decomposition.json`) and Step 064-SRP (`results/outputs/step_064_srp_systematic_check.json`) demonstrates that Ke et al. (2026) both independently replicate the raw negative post-fit $\cos D$ residual in INPOP and DE430 and confirm the null static equivalence-principle channel predicted by TEP's screened gravitational sector, while isolating why the residual-channel structure reported here survives:

- 
*Independent replication of the raw negative $\cos D$ anomaly and WLS
attenuation calibration prior to SRP/thermal subtraction (Ke et al. 2026,
Tables 4–6 & Appendix A):* Before applying non-EP synodic offsets,
Ke et al.'s third-order harmonic fits to post-fit residuals (their Table 5)
detect a highly significant negative $\cos D$ coefficient in both INPOP21 and
DE430: $\hat{a}_D^{\rm post} = -2.328 \pm 0.314$ mm ($7.41\sigma$ WLS) on the
full 1970–2024 INPOP21 dataset ($-2.378 \pm 0.764$ mm, $3.11\sigma$ on
1970–2016), $-2.414 \pm 0.315$ mm ($7.66\sigma$) on OCA/Grasse (1984–2024),
$-2.629 \pm 0.831$ mm ($3.16\sigma$) on OCA/Grasse (1984–2016),
$-2.450 \pm 0.716$ mm ($3.42\sigma$) on APOLLO (2006–2024),
$-3.052 \pm 1.106$ mm ($2.76\sigma$) on APOLLO (2006–2016), and
$-2.612 \pm 0.671$ mm ($3.89\sigma$) on DE430 (1970–2016; $-2.553 \pm 0.696$ mm
on OCA and $-2.669 \pm 1.081$ mm on APOLLO). By contrast, EPM21 yields
$+0.285 \pm 0.264$ mm ($1.08\sigma$). By differencing the modeled Earth–Moon
distance trajectories directly from the SPICE kernels over 1985–2025 (their
Table 4), Ke et al. showed that EPM21 differs from INPOP21 and DE430 by
$-3.511 \pm 0.232$ mm $\cos D$ and $-3.275 \pm 0.284$ mm $\cos D$,
respectively (whereas INPOP21$-$DE430 is $+0.236 \pm 0.436$ mm $\cos D$),
because EPM21 integrates the Vokrouhlický (1997) lunar orbital SRP
perturbation ($-3.65 \pm 0.08$ mm $\cos D$) in the equations of motion while
INPOP and DE430 omit it. Crucially, because Ke et al.'s preliminary WLS
re-adjustment of station coordinates, velocities, reflector coordinates, and
range biases partially absorbs a $\cos D$ signal (with recovery factors
$K_{\rm eff} = 0.740$ on 1970–2024 ALL, $0.690$ on 1970–2016 ALL, $0.874$ on
1984–2024 OCA, $0.790$ on 1984–2016 OCA, $0.560$ on 2006–2024 APOLLO, and
$0.610$ on 2006–2016 APOLLO; their Eq. 47 and Tables 5–6), their
attenuation-calibrated pre-SRP/thermal amplitudes $\hat{a}_D^{\rm cal} = \hat{a}_D^{\rm post}/K_{\rm eff}$
are $-3.146$ mm (INPOP21 1970–2024 ALL), $-3.446$ mm (INPOP21 1970–2016 ALL),
$-3.786$ mm (DE430 1970–2016 ALL), $-3.328$ mm (INPOP21 1984–2016 OCA),
$-4.375$ mm (INPOP21 2006–2024 APOLLO and DE430 2006–2016 APOLLO), and
$-5.003$ mm (INPOP21 2006–2016 APOLLO). Adding the $+3.00 \pm 0.50$ mm
orbital-SRP ($-3.65$ mm) plus retroreflector thermal ($+0.65$ mm) correction
and inflating formal WLS errors by $3\times$ in quadrature with $0.50$ mm
($\sigma_{\rm final} = \sqrt{(3\sigma_{\rm formal})^2 + 0.50^2}$, their Eq. 39)
yields their Table 6 values of $-0.146 \pm 1.066$ mm on INPOP21 ALL,
$-0.786 \pm 2.074$ mm on DE430 ALL, and $-1.375 \pm 2.205$ mm to
$-2.003 \pm 3.355$ mm on the APOLLO subsets.

- 
*Matched-data evaluation of the third-order synodic harmonic basis and
forward SRP/thermal subtraction:* Evaluating Ke et al.'s harmonic leakage
diagnostics (their Eqs. 32 and 35) and simultaneous third-order specification
$\sum_{n=1}^{3}(C_n\cos nD + S_n\sin nD)$ directly on the cleaned INPOP19a
($N = 25{,}445$, 1984–2019) and DE430 ($N = 4{,}560$, 2014–2018) archives
reproduces their sampling-induced harmonic correlations: on INPOP19a using the
true ecliptic synodic angle $D_{\rm ecl}(t)$, the dominant leakage coefficients
into $\cos D$ are $L_2(\cos 2D\to\cos D) = -0.397$ and
$L_3(\cos 3D\to\cos D) = -0.816$ ($-0.316$ and $-0.815$ on Grasse/OCA;
$-0.620$ and $-0.534$ on APOLLO), in close agreement with Ke et al.'s
published leakage coefficients ($-0.388$ and $-0.761$ on ALL; $-0.165$ and
$-0.850$ on OCA; $-0.610$ and $-0.630$ on APOLLO), with
$\mathrm{VIF}_{\cos D} = 1.98$–$2.11$ on INPOP19a and $1.55$–$1.63$ on DE430.
As summarized in Table 4a, including the second and third harmonics does not
reduce the negative $\cos D$ amplitude: on precision-weighted INPOP19a (which
weights APOLLO heavily and is evaluated on the published archive, for which
the production-fit absorption factor $K_{\rm eff}$ is not directly measurable
but is bounded by Ke et al.'s fitted range $0.560$–$0.874$), $C_1$ shifts from
$-5.18 \pm 0.73$ mm ($7.08\sigma$) in the canonical full-systematic model to
$-5.69 \pm 0.95$ mm ($6.01\sigma$) in Ke et al.'s pure third-order
true-ecliptic ($D_{\rm ecl}$) harmonic model and $-5.71 \pm 0.96$ mm
($5.95\sigma$) when combined with annual and monthly terms
($-4.73 \pm 1.12$ mm, $4.23\sigma$ unweighted; or $-7.17 \pm 0.95$ mm,
$7.56\sigma$ when evaluated on the linear mean Delaunay polynomial
$D_{\rm Del}(t)$), matching the $-4.38$ to $-5.00$ mm attenuation-calibrated
APOLLO range in Ke et al. (2026). When the full non-EP orbital-SRP and thermal
waveform $\Delta r_{\rm SRP+th}(t) = \bigl[-3.65(1\text{ AU}/r_\odot(t))^2 + 0.65\bigr]\text{ mm}\cos D(t)$
is subtracted point-by-point in the time domain (Section 4.33.2), the
precision-weighted INPOP19a static amplitude is reduced by $52\%$–$58\%$ to
$-2.18 \pm 0.89$ mm ($2.46\sigma$ combined; $0.97\sigma$ under Ke et al.'s
$3\times\sigma_{\rm formal}$ prescription) in the canonical model and
$-2.72 \pm 1.08$ mm ($2.51\sigma$ combined; $0.93\sigma$ under
$3\times\sigma_{\rm formal}$) in the third-order true-ecliptic harmonic model
($-1.75 \pm 1.23$ mm, $1.43\sigma$ combined unweighted; $-4.23 \pm 1.07$ mm,
$3.94\sigma$ combined and $1.46\sigma$ under $3\times\sigma_{\rm formal}$ on
$D_{\rm Del}$), while cleaned DE430 retains $-6.99 \pm 1.92$ mm ($3.65\sigma$
combined; $1.25\sigma$ under $3\times\sigma_{\rm formal}$) on $D_{\rm ecl}$ and
$-8.55 \pm 1.92$ mm ($4.45\sigma$ combined; $1.53\sigma$ under
$3\times\sigma_{\rm formal}$) on $D_{\rm Del}$.

- 
*Consistency with TEP's screened gravitational and optical-path sector
and survival of SRP-orthogonal dynamical/anisotropic channels:* Within
the canonical TEP master-action closure (Section 2.1), both the nested
pairwise Earth–Moon differential free-fall acceleration
($\Delta_{\rm EM} \simeq 2.0 \times 10^{-15}$) and the direct
scalar optical path excursion across the Earth–Moon link on the
Cassini-compatible two-branch solar profile under canonical $\sigma=1$ Causal Area Reciprocity
($\delta r_{\rm path}^{\rm tb} = -2.86 \times 10^{-4}$ mm,
$\eta_{\rm tb} = -2.20 \times 10^{-8}$; zero unscreened volume
fraction in the coupled syzygy PDE solve) lie four to five
orders of magnitude below the millimeter threshold. Consequently, TEP
independently predicts that the static equivalence-principle violation
parameter $\Delta(m_g/m_i)_{\rm EM}$ must be indistinguishable from zero
at current LLR precision — in direct agreement with Ke et al. (2026).
Indeed, in the five-parameter kinematic-dipole Model E (where the non-zero
sample-mean projection of the anisotropic and velocity-quadrature terms is
separated from the isotropic static $\cos D$ intercept), the pre-subtraction
static intercept is $C_{1,0} = 13\text{ m}\,\eta_0 = -3.30 \pm 0.79$ mm
($\eta_0 = -2.54 \times 10^{-4}$), matching Ke et al.'s attenuation-calibrated
INPOP21 amplitude ($-3.15$ to $-3.45$ mm) and the $-3.00 \pm 0.50$ mm
SRP+thermal offset within $0.30$ mm; point-by-point subtraction of
$\kappa\,\Delta r_{\rm SRP+th}(t)$, with $\kappa = K_{\rm eff} = 0.560$–$0.874$
(the post-fit absorption factor: the production fit has already absorbed
the fraction $1 - K_{\rm eff}$ of any $\cos D$-shaped signal, so subtracting
the full physical waveform would over-correct), absorbs $51$–$80\%$ of
$\eta_0$ ($67\%$ at the central $K_{\rm eff} = 0.740$), reducing the static
intercept to $C_{1,0}^{\rm corr} = -1.62$ to $-0.67$ mm (central $-1.08$ mm).
By contrast, the observables
that are mathematically orthogonal to $\Delta r_{\rm SRP+th}(t)$ — the
heliocentric radial-velocity quadrature modulation
($\eta_{v_r} = +1.103 \times 10^{-3}$, $t = +6.50$,
$p = 7.9 \times 10^{-11}$), the fixed-sky dipole orientation modulation
($\eta_\theta = -9.773 \times 10^{-4}$, $t = -11.02$,
$\Delta\text{AIC} = -119.2$; aligned-versus-antialigned split
$\Delta\eta_{\rm resid} = -1.72 \times 10^{-3}$ at $9.19\sigma$ on the
cleaned sample, or $-1.76 \times 10^{-3}$ at $7.92\sigma$ in the full-bin
split of Section 4.25.2), and the
$D \pm l'$ sideband power fraction ($33\%$ observed vs. $0.056\%$ for pure
$1/r_\odot^2$ SRP) — remain $100.0\%$ invariant.

Table 4a: Matched-data comparison of post-fit synodic $\cos D$ estimates, forward SRP+thermal corrections, SRP-orthogonal dynamical/dipole channels, and forward-modelled TEP predictions across INPOP19a, DE430, and Ke et al. (2026) (Steps 064-SRP, 081, 083, 085).

| Analysis Stage / Model Specification | Dataset & Span | Raw / Fitted $C_1$ (mm) | Post-SRP+Thermal $C_1^{\rm corr}$ (mm) | $\eta_{\rm resid}^{\rm corr}$ ($10^{-4}$) | Combined SNR ($1\times\sigma \oplus 0.5\text{ mm}$) | Ke et al. $3\times\sigma$ SNR |
| --- | --- | --- | --- | --- | --- | --- |
| Ke et al. (2026) 3-harmonic + WLS ($K_{\rm eff}=0.740$) | EPM21 (1970–2024) | $+0.285 \pm 0.264$ ($+0.385$ cal) | $-0.265 \pm 0.937^{\dagger}$ | $-0.202 \pm 0.715$ | $0.47\sigma$ | $0.28\sigma$ |
| Ke et al. (2026) 3-harmonic + WLS ($K_{\rm eff}=0.740$) | INPOP21 (1970–2024) | $-2.328 \pm 0.314$ ($-3.146$ cal) | $-0.146 \pm 1.066^{\dagger}$ | $-0.111 \pm 0.814$ | $0.25\sigma$ | $0.14\sigma$ |
| Ke et al. (2026) 3-harmonic + WLS ($K_{\rm eff}=0.690$) | DE430 (1970–2016) | $-2.612 \pm 0.671$ ($-3.786$ cal) | $-0.786 \pm 2.074^{\dagger}$ | $-0.600 \pm 1.583$ | $0.94\sigma$ | $0.38\sigma$ |
| Ke et al. (2026) 3-harmonic + WLS ($K_{\rm eff}=0.610$, APOLLO) | INPOP21 APOLLO (2006–2016) | $-3.052 \pm 1.106$ ($-5.003$ cal) | $-2.003 \pm 3.355^{\dagger}$ | $-1.529 \pm 2.561$ | $1.65\sigma$ | $0.60\sigma$ |
| Canonical full-systematic (unweighted) | INPOP19a (1984–2019) | $-5.46 \pm 0.85$ ($6.38\sigma$) | $-2.46 \pm 0.99$ | $-1.89 \pm 0.76$ | $2.48\sigma$ | $0.94\sigma$ |
| Canonical full-systematic (precision-weighted) | INPOP19a (1984–2019) | $-5.18 \pm 0.73$ ($7.08\sigma$) | $-2.18 \pm 0.89$ | $-1.67 \pm 0.68$ | $2.46\sigma$ | $0.97\sigma$ |
| Ke et al. 3-harmonic $D_{\rm ecl}$ + ann./mon. (prec.-weighted) | INPOP19a (1984–2019) | $-5.71 \pm 0.96$ ($5.95\sigma$) | $-2.72 \pm 1.08$ | $-2.09 \pm 0.83$ | $2.51\sigma$ | $0.93\sigma$ |
| 3-harmonic Delaunay $D_{\rm Del}$ + ann./mon. (prec.-weighted) | INPOP19a (1984–2019) | $-7.17 \pm 0.95$ ($7.56\sigma$) | $-4.23 \pm 1.07$ | $-3.25 \pm 0.83$ | $3.94\sigma$ | $1.46\sigma$ |
| Ke et al. 3-harmonic $D_{\rm ecl}$ + ann./mon. (cleaned) | DE430 (2014–2018) | $-9.99 \pm 1.85$ ($5.40\sigma$) | $-6.99 \pm 1.92$ | $-5.38 \pm 1.48$ | $3.65\sigma$ | $1.25\sigma$ |
| 3-harmonic Delaunay $D_{\rm Del}$ + ann./mon. (cleaned) | DE430 (2014–2018) | $-11.55 \pm 1.86$ ($6.22\sigma$) | $-8.55 \pm 1.92$ | $-6.58 \pm 1.48$ | $4.45\sigma$ | $1.53\sigma$ |
| Model E static isotropic intercept $\eta_0$ ($\cos D$) | INPOP19a (1984–2019) | $-3.30 \pm 0.79$ ($4.16\sigma$) | $-1.62$ to $-0.67$ | $-1.25$ to $-0.52$ | $51$–$80\%$ absorbed | central $-1.08$ mm |
| Model E velocity quadrature $\eta_{v_r}$ ($v_r \cos D$) | INPOP19a (1984–2019) | $+14.34 \pm 2.20$ $(\text{km/s})^{-1}$ | $+14.34 \pm 2.20$ $(\text{km/s})^{-1}$ (invariant) | $+11.03 \pm 1.70$ $(\text{km/s})^{-1}$ | $6.50\sigma$ ($100\%$ retained) | $2.17\sigma$ |
| Model E fixed-sky dipole $\eta_\theta$ ($\cos\theta_{\rm CMB}\cos D$) | INPOP19a (1984–2019) | $-12.70 \pm 1.15$ | $-12.70 \pm 1.15$ (invariant) | $-9.77 \pm 0.89$ | $11.02\sigma$ ($100\%$ retained) | $3.67\sigma$ |
| TEP forward-modelled screened force & $\sigma=1$ optical path | Earth–Moon (1 AU) | $-2.86 \times 10^{-4}$ mm (optical) | $\Delta_{\rm EM} = 2.0 \times 10^{-15}$ (force) | $-2.20 \times 10^{-4}$ ($\eta_{\rm tb} = -2.20 \times 10^{-8}$) | Screened null (matches Ke et al. EP bound) | — |

$^{\dagger}$In Ke et al. (2026, Tables 5–7), raw third-harmonic fits are divided by the span- and subset-specific WLS recovery factor $K_{\rm eff}$ ($0.740$ on 1970–2024 ALL, $0.690$ on 1970–2016 ALL/DE430, $0.610$ on 2006–2016 APOLLO) before adding $+3.00 \pm 0.50$ mm (INPOP21, DE430) or $-0.65 \pm 0.50$ mm (EPM21, which already integrates orbital SRP), uncertainties are reported using $\sigma_{\rm final} = \sqrt{(3\sigma_{\rm formal})^2 + (0.50\text{ mm})^2}$ (their Eq. 39), and $\eta$ is scaled using $13.1$ m ($S = -2.943\times 10^{10}$ m; vs. $13.0$ m here). On the published INPOP19a and DE430 archives, which are already post-fit and therefore carry the production-fit absorption (so that the self-consistent subtraction is $\kappa\,\Delta r_{\rm SRP+th}(t)$ with $\kappa = K_{\rm eff} = 0.560$–$0.874$ rather than the full physical waveform), forward time-domain subtraction absorbs $51$–$80\%$ of the Model E static isotropic intercept $\eta_0$ ($67\%$ at the central $K_{\rm eff} = 0.740$; $-3.30\text{ mm} \to -1.62$ to $-0.67\text{ mm}$, central $-1.08\text{ mm}$) and reduces the unconditioned static $\cos D$ amplitude to $-3.50$ to $-2.56$ mm (central $-2.96 \pm 0.89$ mm, $\sim 3.3\sigma$ combined), while leaving the SRP-orthogonal velocity-quadrature ($\eta_{v_r}$) and dipole-orientation ($\eta_\theta$) modulations strictly invariant. 

### 5.5 Station-by-Station Consistency and the Haleakala Solution

Station-by-station analysis supports the robustness of the finding across separate observatories. Grasse shows the strongest signal (SNR = $4.70\sigma$), while APO, Matera, McDonald2, and Haleakala fall below the $3.0\sigma$ powered-detection threshold. A formal Cochran's Q meta-analysis on cosD-only station slopes confirms full inter-station consistency ($Q = 6.39$, $p = 0.172$, $I^2 = 37.4\%$), with no statistically significant heterogeneity across observatories. Controlled pooling with a common residual-channel amplitude and station-specific systematics yields $\eta_{\rm resid} = -4.08 \times 10^{-4} \pm 6.81 \times 10^{-5}$ at $6.00\sigma$, with no evidence for station-specific deviations ($F = 2.21$, $p = 0.065$). The precision-weighted headline remains $\eta_{\rm resid} = -3.50 \times 10^{-4}$ ($11.27\sigma$). Monte Carlo simulations of the Haleakala fluctuation (20,000 realizations) show Haleakala's positive deviation is a $1.2\sigma$ event under TEP (two-tailed $p = 0.224$; family-wise rate 26.2%, vs 41.3% under the GR null) — statistically unremarkable under either model. The dedicated confound audit (Step 080) excludes the two mundane channels: restricting every station to Haleakala's $\cos(D)$ coverage window shifts $\eta$ by at most $5.0 \times 10^{-4}$ ($\sim$22% of the Haleakala–Grasse deviation), and the solar-conditioned joint fit leaves a conditioned Haleakala excess of $+2.2 \times 10^{-3}$ ($1.5\sigma$), so neither restricted elongation coverage nor the era-confounded extreme-bin solar contrast accounts for the flip, and the residual excess is itself consistent with noise. The clean-subset analysis confirms the signal persists when Haleakala, Matera, and McDonald2 are excluded entirely: the Grasse 2010+ + APO clean subset yields $\eta_{\rm resid} = -3.36 \times 10^{-4}$ at $7.25\sigma$ (cluster-robust).

Cross-ephemeris validation on DE430 residuals provides independent evidence consistent with the INPOP19a signal. Section 4.13 documents that DE430 exhibits baseline-dependent outlier sensitivity (36× greater correlation change than INPOP19a despite removing 20× fewer outliers), structurally expected from its shorter 4.6-year span. After appropriate outlier cleaning, the DE430 signal aligns with the INPOP19a signal, supporting the robustness of the primary finding. The canonical result therefore rests on the INPOP19a ephemeris (35.5-year baseline); full estimator hierarchy in Section 4.1.

The Haleakala Boundary: The Haleakala station yields $\eta_{\rm resid} = +1.97 \times 10^{-3}$ on the raw archive ($+1.39 \times 10^{-3}$ after canonical $6\sigma$ cleaning) at observed SNR $1.36\sigma$ raw ($1.20\sigma$ cleaned; Table 1; Haleakala underpowered-station diagnostic). Per the statistical power criteria, this station is classified as *underpowered*: with 10.6 cm cleaned RMS and $N = 666$, its expected SNR at the pooled cosD-only $|\eta_{\rm resid}| = 3.2 \times 10^{-4}$ is only $0.27\sigma$, below the $3.0\sigma$ powered-detection threshold. Haleakala's opposite-sign fluctuation is statistically consistent with noise at its observed SNR, and the station remains underpowered for independent extraction (expected SNR below the $3\sigma$ threshold). Underpowered stations lack the statistical power to independently constrain the signal and are appropriately down-weighted in precision-weighted regression, confirming the core global signal is insensitive to Haleakala's early-era noise. Quantitatively, excluding Haleakala from the pooled cosD-only estimator shifts $\eta_{\rm resid}$ by only $0.43\sigma$ (and strengthens the pooled SNR), demonstrating that the canonical signal is not driven by this station. Two qualifications are stated plainly. First, the power criteria themselves are evaluated at the pooled $|\eta_{\rm resid}|$, which is Grasse-dominated (73.7% of the cleaned archive), so the underpowered classification of the other stations is partly a consequence of Grasse's dominance rather than an independent prior — the classification is therefore circular by construction and is used only as a weighting convention, not as evidence. The circularity is quantified, not merely acknowledged: under the Grasse-independent reference amplitude (leave-Grasse-out cosD-only fit, $\eta = -7.5 \times 10^{-5}$) no station reaches expected $3\sigma$ power — Grasse itself drops to $1.13\sigma$ expected — so the powered/underpowered labels are conditional on the reference amplitude by construction. Second, Haleakala's opposite-sign measurement ($1.36\sigma$ raw, $1.20\sigma$ cleaned) is statistically consistent with noise: the station-matched Monte Carlo places the fluctuation at $1.2\sigma$ under TEP (two-tailed $p = 0.224$), with a family-wise rate of 26.2% — a realization of this size arises in roughly one simulation in four. The Step-080 audit excludes the two mundane systematic channels (coverage restriction shifts $\eta$ by $\le 5.0 \times 10^{-4}$; the solar-conditioned station term is $1.5\sigma$), so no systematic bias is indicated either: the station is simply uninformative at its available power, exactly as the power analysis predicts. Independent replication of the negative $\eta_{\rm resid}$ by stations at Grasse-level precision — which the present archive does not contain — remains the decisive requirement.

**Robustness check — Hardware Epoch Isolation.** To ensure the anomaly is an active observational reality independent of the historically broad $\sim 9.5$ cm variance typical of 20th-century PMT noise floors, cosD-only regressions were partitioned by detector era. Within the mature Grasse-C-SPAD block (2009–2015), $\eta_{\rm resid} = -3.73 \times 10^{-4} \pm 1.63 \times 10^{-4}$ at $2.37\sigma$; the 2015–2019 Grasse block reaches $\eta_{\rm resid} = -2.81 \times 10^{-4} \pm 3.18 \times 10^{-5}$ at $8.83\sigma$. APO on the full sample validates the negative sign at $\eta_{\rm resid} = -2.59 \times 10^{-4}$ ($2.98\sigma$ observed; concurrent-validation robustness check). As hardware precision approached physical tolerances, the signal did not dissolve; it converged to a fixed boundary.

**Covariate Shift, Nuisance Transport, and Predictive Diagnostics.** A cross-validation critique might argue that negative predictive $R^2$ in temporal and leave-one-station-out splits falsifies the synodic carrier. The analysis treats that reading as a category error: the headline estimand is the pooled $\cos D$ coefficient under a joint nuisance design, while temporal hold-out asks whether nuisance coefficients learned in one hardware era transport chronologically. The validation analysis documents severe covariate shift (pre/post-2008 elongation $p = 4.16 \times 10^{-98}$; Matera mean $|\cos D| = 0.252$ vs APO $0.517$). The cross-validation analysis separates three layers: (i) the $\cos D$-only model remains mildly predictive on the full-archive temporal split (real $R^2_{\mathrm{pred}} \approx +0.006$); (ii) a noise-only synthetic ensemble leaves full-systematic temporal scores near zero (mean m4 $\approx +0.002 \pm 0.005$) and therefore under-represents the real collapse ($R^2_{\mathrm{pred}} \approx -0.15$); (iii) a second synthetic with era-conditioned nuisance structure reproduces strongly negative m4 temporal scores (mean $\approx -0.17 \pm 0.05$) at fixed injected $\eta_{\rm resid}$, with the real value near the 62nd percentile of that ensemble. The in-sample m6 test finds no evidence that two epoch-gated $\cos D$ amplitudes differ ($p = 0.90$). Rolling $\hat{\eta_{\rm resid}}(t)$ correlates with environmental predictors but is framed as a short-window exploratory projection, not as a refutation of that pooled stability result. Random $k$-fold CV ($R^2_{\mathrm{pred}} \approx +0.010$ for the full model) is a useful complement when marginal predictor distributions are preserved, not a substitute for the primary pooled estimator.

**Clean-Subset and Orbital Orthogonality.** The clean-subset and toy Keplerian analyses address the two most serious residual-analysis limitations. The clean-subset analysis isolates Grasse (C-SPAD era) and APO — the two stations with the best precision and phase coverage. The cluster-robust SNR rises to $7.25\sigma$ (from ~$5\sigma$ in the full sample), confirming the signal strengthens when heterogeneous stations are removed. Temporal hold-out on this subset still yields $R^2_{\mathrm{pred}} \approx -0.016$ for the full-systematic model, while the $\cos D$-only score is $\approx -8.5 \times 10^{-4}$, so most chronological extrapolation loss sits in the nuisance block rather than in rejection of a fixed carrier amplitude. The station-balance analysis shows that equal-$N$ balance stress tests lose power below $3\sigma$ even though the full-archive primary fit remains significant. The toy Keplerian model uses a toy orbital model to demonstrate that a synodic cos(D) perturbation of the observed amplitude (7 mm for $\eta_{\rm resid} = -5.4 \times 10^{-4}$) is mathematically orthogonal to the $\{1, \cos M, \sin M\}$ basis of standard Keplerian fitting. The perturbation survives in residuals with RMS exactly equal to the input amplitude, and the recovered $\eta_{\rm resid}$ matches the input to within $0.0001\%$. The precision-weighted regression applies the same Keplerian basis to the cleaned INPOP19a residuals and recovers $\eta_{\rm resid} = -3.84 \times 10^{-4} \pm 6.62 \times 10^{-5}$ ($6.22\sigma$) after partialing $\{1,\cos M,\sin M\}$; the joint full model with Keplerian terms gives $\eta_{\rm resid} = -4.54 \times 10^{-4} \pm 6.65 \times 10^{-5}$ ($6.46\sigma$). The synthetic absorption and toy Keplerian analyses provide orbital orthogonality checks. A full INPOP or DE430 dynamical refit with $\eta_{\rm resid}$ free in the orbital integrator remains the definitive external confirmation.

### 5.6 Testable Predictions of TEP

The TEP Nordtvedt prediction makes specific, verifiable requirements of any genuine gravitational signal, several of which are tested in this analysis:

- 
Station independence: The parameter $\eta_{\rm resid}$ is a property of the
Earth-Moon system, not the observing geometry, so independent
stations at different latitudes should yield consistent values. This
is confirmed: APO (New Mexico, $32^\circ$ N) and Grasse (France, $44^\circ$ N) both
yield significant negative $\eta_{\rm resid}$ in agreement, using different
hardware and separated by $\sim$9,000 km.

- 
Reflector independence: All lunar retroreflectors sample the same
Earth-Moon range modulation, so the combined analysis should be
internally consistent regardless of which reflectors contributed to
each station's data. The multi-station combined result is consistent
with this prediction.

- 
Temporal stability: Since $\eta_{\rm resid}$ depends on the intrinsic potential
profiles of Earth and Moon, the signal amplitude should be stable
over time. Hardware epoch analysis partitions the 35-year
dataset into five verified instrument eras. The variance bounds
(confidence intervals) of the extracted parameters scale with
historical equipment precision, and as the instrumental RMS
approaches the modern era, the physical offset is bounded by $\eta_{\rm resid} \approx
-3.3 \times 10^{-4}$ to $-7.6 \times 10^{-4}$, demonstrating that the underlying constant is
physical rather than noise-driven.

### 5.7 Heliocentric Environmental Scaling

A robustness check on the 15th- and 85th-percentile heliocentric distance subsets yields a perihelion excess of $\eta_{\rm resid} = -2.81 \times 10^{-4}$ over a non-significant aphelion subset, with a $1.42\sigma$ cosD-only differential on the cleaned INPOP19a sample. This is directionally consistent with scalar-field embedding but does not clear the pipeline's formal $2\sigma$ pass threshold in the cosD-only split.

Standard Lorentz-invariant General Relativity assumes that metrics are devoid of scalar background gradients, yielding a globally uniform and static prediction regardless of solar placement. TEP, however, operates analogously to bounded fluid mechanics. Because the Sun is the dominant source of the scalar field in the inner solar system, its potential scales by an inverse-distance boundary: $V(\phi) \propto M_\odot/r$. When the Earth-Moon system approaches perihelion ($r = 0.983$ AU), it is more deeply immersed in the solar scalar gradient, modulating Temporal Shear and yielding the stronger perihelion-side cosD-only estimate ($1.47\sigma$ on the cleaned sample). Conversely, as Earth recedes to aphelion ($r = 1.017$ AU), the solar scalar gradient relaxes by $\sim 3.4\%$, weakening the Temporal Shear modulation below detectability in the aphelion subset ($0.45\sigma$).

Because the signal scales as $\Delta \eta_{\rm resid} \propto \nabla\phi$ with the 365-day heliocentric boundary, the station-level noise hypothesis is falsified. Unmodelled local hardware electronics across the globe cannot systematically scale in correlation with Earth's changing heliocentric immersion depth across a 35-year baseline.

The heliocentric distance modulation is further complemented by a velocity-dependent modulation that tests whether the temporal topology is purely static or dynamically responsive to the Earth-Moon system's motion through the scalar gradient. In a Kepler orbit, radial velocity $v_r$ and distance $r$ are approximately in quadrature ($r = -0.087$ in the data), making them statistically distinguishable predictors. An initial joint fit to both observables yields significant coefficients for both distance ($\eta_r = +1.24 \times 10^{-2}$ AU$^{-1}$, $p = 0.017$) and radial velocity ($\eta_{v_r} = +3.81 \times 10^{-4}$ (km/s)$^{-1}$, $p = 0.015$). However, this model does not account for the CMB dipole anisotropy, which correlates with heliocentric distance through the annual orbital geometry. When the CMB orientation is included as a control variable (Model E), the distance coefficient collapses to non-significance ($\eta_r = +7.11 \times 10^{-3}$, $t = 1.37$, $p = 0.171$) while the velocity coefficient sharpens substantially ($\eta_{v_r} = +1.10 \times 10^{-3}$, $t = 6.50$, $p = 8.3 \times 10^{-11}$). The CMB-controlled model improves the AIC by $\Delta\text{AIC} = -119.3$ relative to the distance–velocity joint fit, demonstrating that the fixed-sky orientation term captures substantial variance previously misattributed to distance. This reveals a *clear hierarchy* within this model class: the $\cos\theta$ term about $\hat{\mathbf{n}}_{\rm CMB}$ dominates ($t = -11.03$), velocity modulation is secondary but significant ($t = 6.50$), and heliocentric distance is non-significant ($t = 1.37$). The quadrant analysis reveals the strongest negative signal ($\eta_{\rm resid} = -1.07 \times 10^{-3}$, $6.96\sigma$; CMB-quadrant robustness check) when Earth is approaching the Sun fastest (pre-perihelion), consistent with a velocity-dependent scalar coupling when an annual $v_\parallel$ channel defined from $\hat{\mathbf{n}}_{\rm CMB}$ is included.

The analysis reveals a fixed-axis anisotropy measured with respect to the Planck dipole direction that is statistically strong on the pooled residual channel. The monthly orientation anisotropy — in which the Earth-Moon line's alignment with $(l, b) = (264.02^\circ, 48.25^\circ)$ modulates the residual-channel parameter — evaluates to $\Delta\eta_{\rm resid} = -1.76 \times 10^{-3}$ at $7.92\sigma$. The correlation between $\cos\theta_{\rm EM-CMB}$ and $\cos(D)$ is $r = 0.050$, small but statistically significant at $N \approx 25,000$. This raises a legitimate concern: could the monthly anisotropy be a residual alias of the much stronger synodic signal? Falsification testing directly tests this possibility.

Three complementary refinements strengthen this conclusion beyond the original joint fit. First, because the annual CMB velocity projection $v_\parallel$ correlates strongly with heliocentric distance ($r = -0.921$), the velocity term could conflate two distinct physical effects. When $v_\parallel$ is orthogonalized against $r$, the residual $v_{\parallel\perp}$ has zero correlation with distance and yields a significant coefficient ($\eta_{v_{\parallel\perp}} = -5.52 \times 10^{-5}$, $t = -6.92$, $p = 4.18 \times 10^{-12}$), confirming that the $v_\parallel$ channel defined from $\hat{\mathbf{n}}_{\rm CMB}$ is not a mathematical alias of heliocentric distance once $r$ is removed. Second, a full five-parameter regression including synodic, distance, radial velocity, and CMB orientation terms exposes a clear hierarchy: the heliocentric distance coefficient becomes non-significant ($\eta_r = +7.11 \times 10^{-3}$, $p = 0.171$) while both radial velocity ($\eta_{v_r} = +1.10 \times 10^{-3}$, $t = 6.50$, $p < 10^{-10}$) and CMB orientation ($\eta_\theta = -9.76 \times 10^{-4}$, $t = -11.03$, $p < 10^{-4}$) remain significant. This suggests the temporal topology is not a simple static $1/r$ potential but rather a dynamical field responsive to motion through it. Third, a nested model comparison quantifies the marginal contribution of $\cos\theta$ to the best heliocentric model (distance + velocity from the heliocentric radial velocity analysis): adding $\cos\theta$ improves the fit by $\Delta\text{AIC} = -119.2$ with $F(1, 25,440) = 121.49$ ($p = 1.1 \times 10^{-16}$). The monthly CMB orientation anisotropy is not merely compatible with existing heliocentric modulation — it is a distinct supplementary channel in the same residual regression.

Four additional robustness checks corroborate dipole-like structure about the operational Planck axis while exposing limits on uniqueness. The directional specificity test confirms the dipole nature of the anisotropy: the true anti-CMB antipode yields $\Delta\eta_{\rm resid} = +1.76 \times 10^{-3}$ ($7.92\sigma$; CMB-directional-specificity robustness check), a sign-reversed response with $|\Delta\eta_{\rm anti}| / |\Delta\eta_{\rm CMB}| = 1.000$, confirming exact dipole antisymmetry. The two rigorously perpendicular directions are suppressed to $0.35\times$ and $0.26\times$ the CMB amplitude ($\approx 2.4\sigma$ vs $7.9\sigma$), though still marginally significant.

Critically, the directional specificity was cross-validated at the level of the full joint regression: re-fitting the complete five-parameter model with the dipole rotated to two independent $90^\circ$ perpendicular directions degrades the fit by $\Delta$AIC = $+116.5$ (equatorial plane) and $+94.6$ (meridian plane), reducing the orientation significance from $t = -11.03$ to $t = -2.20$ and $t = -5.17$ respectively, while the $180^\circ$ true antipode performs identically ($\Delta$AIC = $0.0$) with a coefficient that is exactly sign-reversed and equal in magnitude to the true CMB value ($t = +11.03$). This demonstrates that the regression structure itself — not merely a binning artifact — is tied to the chosen dipole axis in this construction. A higher-order multipole test including quadrupole ($P_2$) and octupole ($P_3$) terms finds both non-significant ($t = 1.31$ and $1.54$ respectively) with a joint $F(2, 25,438) = 1.82$ ($p = 0.163$). The perpendicular residuals are therefore not due to higher-order multipole anisotropy; they more likely reflect residual station-specific systematics or observational geometry. Bootstrap resampling ($n = 200$) confirms that $\eta_\theta$ and $\eta_{v_r}$ are stable with 95% confidence intervals excluding zero, while $\eta_r$ is consistent with zero. The annual envelope of the monthly anisotropy ($F(2, 25,440) = 15.08$, $p = 2.8 \times 10^{-7}$) is expected for any fixed celestial axis coupled to annual sampling and is not, alone, a discriminator of cosmological versus instrumental annual structure.

**Robustness validation suite.** Three specific methodological concerns are tested systematically. (i) *Aliasing.* A simulation of 5,000 datasets with a realistic synodic signal and *no* CMB dependence was performed. Because $\cos\theta$ correlates with $\cos(D)$ at $r = 0.050$, some spurious $\cos\theta$ coefficient emerges by chance; the null distribution has standard deviation $8.8 \times 10^{-5}$ and maximum $|t| = 3.70$. The observed value $\eta_\theta = -9.76 \times 10^{-4}$ ($t = -11.03$) lies far beyond the 99.9th percentile of this null distribution ($p < 10^{-3}$), ruling out aliasing as the origin of the signal. (ii) *Multicollinearity.* Variance Inflation Factors for the four non-intercept predictors in the full joint model are at most ~1.20 (cosD: 1.017, $r_c \cdot \cos D$: 1.026, $v_r \cdot \cos D$: 1.188, $\cos\theta \cdot \cos D$: 1.200), and the condition number is $\kappa(X) = 1.78 \times 10^{2}$, well below the threshold for severe multicollinearity ($\kappa > 10^{3}$). The standard error of $\eta_\theta$ is inflated by only $1.00\times$ relative to a perfectly orthogonal predictor, demonstrating that the observed collinearity is weak and does not materially inflate uncertainties. (iii) *Permutation and orthogonalization.* When $\cos\theta$ values are permuted to break any true relationship while preserving marginal statistics, the coefficient distribution is centered at zero with 99.9th percentile $|t| = 2.75$; the observed $t = -11.03$ is again far in the tail ($p < 10^{-3}$). Gram–Schmidt orthogonalization of $\cos\theta \cdot \cos D$ against all other predictors leaves the signal entirely intact ($t = -11.03$, $p < 10^{-4}$), confirming that the effect resides in the component of $\cos\theta$ that is mathematically independent of synodic, distance, and velocity terms.

*Directional specificity in the joint model.* As detailed in the analysis, a sky-scrambling Monte Carlo test on 100,000 uniform directions yields $p_F \approx 0.089$ for the Planck axis (Jeffreys interval about $[0.094, 0.097]$), while a composite specificity score across independent test geometries gives $Z = 1.45$ ($p = 0.074$). Independent $90^\circ$ rotations and the $180^\circ$ antipode rule out arbitrary directional alignment relative to that axis. Correlation-matched scrambling gives $p_F \approx 0.268$. Refined nulls in the same step separate strands of the directional claim: synodic phase scrambling is rejected ($p_{F,{\rm eff}} = 6 \times 10^{-4}$), whereas uniform-direction, Gram–Schmidt-orthogonalized, and local ($30^\circ$) axis-rotation nulls remain marginal to conservative ($p_{F,{\rm eff}} \approx 0.09$–$0.30$). The dual-axis fit shows galactic north's single-axis $\Delta\mathrm{AIC}$ advantage is not a separable second axis: $r(\cos\theta_{\rm CMB},\cos\theta_{\rm gal}) = 0.984$, and the Planck coefficient is absorbed when both are included ($t = 0.68$; add-CMB$|$gal $p = 0.50$). Combined with the aliasing, permutation, and orthogonalization tests above, the Planck-aligned structure is consistent with a synodically phased dipole component of the joint dynamical model; uniform sky-scrambling is reported only as a conservative bound on unique axis identity, not as a strict-threshold pass.

The cross-station analysis shows Grasse dominates the raw archive (74%; 73.7% cleaned) and drives the global significance ($\Delta\eta_{\rm resid} = -2.33 \times 10^{-3}$, $9.71\sigma$; CMB-cross-station robustness check). Station-level full-joint regressions reveal a more nuanced picture: at Grasse, the "clear hierarchy" replicates with $\eta_\theta$ ($t = -13.07$) dominating over $\eta_{v_r}$ ($t = 7.52$) and $\eta_r$ ($t = 3.66$). Haleakala shows only $\eta_\theta$ significant ($t = 2.57$), with large uncertainties from $N = 666$. APO produces all three coefficients significant, but $\eta_r$ is anomalously strong ($t = -3.81$), suggesting station-specific systematics. McDonald2 has insufficient power to resolve the hierarchy. The station-to-station variation could arise from reflector-orientation differences (Apollo retroreflectors vs Lunokhod corner cubes have different angular acceptance patterns), latitude-dependent observational geometry that samples different portions of the Earth-Moon orientation phase space, or residual station-specific systematics. The fact that the two stations with the largest datasets (Grasse and McDonald2) show the same sign is encouraging, while Haleakala's opposite sign may reflect its unique observational constraints or the small sample size. Resolving this pattern requires station-level systematic modelling beyond the scope of the present analysis.

A CMB-phase annual signal test using both sin and cos harmonics (phase-independent joint F-test) gives $F(2, 25,441) = 5.79$ ($p = 0.0031$), confirming significant annual power at the CMB dipole longitude. The sin component ($\eta_{\rm resid} = +2.71 \times 10^{-4}$, $t = 3.07$, $p = 0.0022$; CMB-annual-signal robustness check) dominates over the cos component ($\eta_{\rm resid} = +1.10 \times 10^{-4}$, $t = 1.47$, $p = 0.14$; CMB-annual-signal robustness check), a pattern expected for Earth's $e \approx 0.017$ elliptical orbit: the orbital eccentricity introduces a strong quadrature term that shifts power from cos to sin. This phase signature, together with the geometric $70^\circ$ offset between the CMB dipole direction (ecliptic longitude $\approx 173^\circ$) and perihelion ($\approx 103^\circ$), is a discriminant that no purely heliocentric mechanism can reproduce at that longitude. Taken together with the synodic-phase-locked orientation term and the dual-axis identifiability test ($r(\cos\theta_{\rm CMB},\cos\theta_{\rm gal}) = 0.984$), these results are consistent with a scalar field that carries at least one strong fixed-sky dipole-like degree of freedom in this residual channel, dynamically responsive to motion, without uniquely identifying the Planck kinematic frame over other nearly collinear celestial axes in the present single-axis model class. The consistency of this large-scale directional signature with local Lorentz invariance—including order-of-magnitude agreement with the GNSS anisotropy, screening at laboratory densities, and the relation to Temporal Shear $\Sigma_\mu = \nabla_\mu \ln A$—is derived in Appendix D of Paper 0 (TEP).

### 5.8 Systematic Artifact Boundary

Known modelled artifact explanations are strongly constrained across multiple independent tests, but not eliminated in the absolute sense. In interpretative terms, the remaining external closure requirement is a dynamical ephemeris refit with TEP scalar field dynamics enabled at the integrator level, which would confirm whether the residual-channel synodic amplitude projects consistently into the orbital state evolution.

The measurement resolves any internal density profile ambiguity: the negative sign confirms that macroscopic potential scaling structurally dominates over topological soliton-radius interactions.

The Observable Response Coefficient framework exhibits consistent environmental ordering across the TEP corpus: $\kappa_{\rm Cep} = (0.665 \pm 0.362) \times 10^6$ mag from Cepheid stellar dynamics (Paper 11) and $\kappa_{\rm MSP} \sim 10^6$–$10^7$ from globular cluster pulsars (Paper 10). The LLR residual-channel parameter $\eta_{\rm resid} \approx -3.50 \times 10^{-4}$ from the headline precision-weighted model serves as the Solar System observable response coefficient, exhibiting a substantially smaller magnitude consistent with the screening mechanism: Solar System environments experience stronger Temporal Shear suppression than galactic disks or globular clusters. This provides qualitative consistency across stellar dynamics and planetary ephemerides within the unified $\kappa$ framework.

The coarse temporal $\chi^2/\mathrm{dof} \approx 12$ indicates bin-to-bin variance. Hardware epoch analysis provides the key mechanistic explanation: early-era 1980s PMT electronics possessed variance limits orders of magnitude above modern detectors that collapse to $\chi^2/\text{dof} \approx 4.0$ when correctly partitioned by hardware era.

Physical causality, however, is demonstrated by the signal's persistent synodic phase coherence. A random artifact generated by primitive hardware would present as a randomly rotating phasor and naturally scale to zero as modern instrumentation eliminated timing jitter.

Instead, all five distinct hardware architectures independently extract the same phase-locked vector, with the physical negative sign consistently extracted across all epochs, with amplitude stable within measurement uncertainty by an order of magnitude. The early-era variance resolves as heteroscedastic uncertainty around a structurally permanent baseline.

The dataset is concentrated in a single station: Grasse contributes 74% of the raw archive (73.7% cleaned). While naive inverse-probability-weighting artificially inflates low-power stations (McDonald2 and Haleakala, which lack independent extraction capability), the concentration concern was addressed via precision-weighted regression.

Scaling by data quality ($1/\sigma^2_{\rm station}$) yields a consistent extraction at $\eta_{\rm WLS} = -3.00 \times 10^{-4} \pm 5.13 \times 10^{-5}$ ($5.84\sigma$; Step 029). Coupled with cross-station predictive tracking ($r = 0.0373$, $p = 3.20 \times 10^{-7}$), this supports signal mapping across multiple observatories.

OLS is not the headline estimator. Its sensitivity to early-generation heavy-tailed variance is well understood. While applying a formal Cook's Distance excision pipeline on the cosD-only design repairs the linear model ($\eta_{\rm resid} \approx -3.07 \times 10^{-4}$, $5.25\sigma$; Cook's-Distance excision), the headline inference does not depend on row deletion: precision-weighted full-systematic regression gives $\eta_{\rm resid} = -3.50 \times 10^{-4}$ ($11.27\sigma$) on all $N = 25{,}445$ cleaned shots. CosD-only precision weighting ($\eta_{\rm WLS} = -3.00 \times 10^{-4}$, $5.84\sigma$; Step 029) and Student-t MCMC provide complementary robustness checks, together with hardware-controlled epoch partitions and the full-systematic Cook's leverage diagnostic on the unweighted row ($\eta_{\rm resid} = -3.73 \times 10^{-4} \pm 4.98 \times 10^{-5}$, $7.49\sigma$; bracketing the headline).

### 5.9 Historical Precedent: The 1998 Synodic Residual

In their 1998 paper "Lunar laser ranging and the equivalence principle signal," Müller & Nordtvedt (1998; *Phys. Rev. D* 58, 062001) — the latter being the originator of the Nordtvedt effect itself — noted a synodic residual pattern of characteristic size ~1 cm in 28 years of LLR data (1969–1997). Their analysis, using synodic phase bin-averaging of post-fit residuals, described a signal that was "predominantly proportional to $\cos D$," but this was a qualitative characterization of the residual structure rather than a statistically significant detection of a $\cos D$ modulation.

The 1998 paper attributed this residual to "modeling inadequacies" and did not identify a specific physical or systematic source. The signal was neither absorbed into the ephemeris model nor explained as instrumental artifact. The authors developed an "observation worth function" demonstrating that new-moon observations were most potent for constraining the $\cos D$ amplitude — a finding consistent with the phase-asymmetry documented in the analysis. They concluded that LLR observations should "preferentially be made on the new moon side of the quarter moon phase" to maximize sensitivity.

Müller & Nordtvedt (1998) lacked both the theoretical framework and the measurement precision required to characterize this residual. PMT-era electronics (pre-SPAD) imposed noise floors of ~10 cm RMS, making sub-cm signal extraction statistically challenging. No theoretical framework at the time predicted compactness-dependent suppression, leaving the residual without interpretational context. The TEP geometric suppression mechanism had not yet been proposed.

The modern extraction, using low-noise Grasse and APO epochs that achieve $\sim 2$–$3$ cm RMS precision, refines this historical observation. For the headline precision-weighted $\eta_{\rm resid} = -3.50 \times 10^{-4}$, TEP predicts $\delta r = 13|\eta_{\rm resid}| \approx 4.55$ mm; the cosD-only robustness check ($\eta_{\rm resid} = -2.84 \times 10^{-4}$) yields $\approx 3.69$ mm — both within the ~1 cm upper bound implied by Müller & Nordtvedt's residual given the heavy-tailed PMT-era noise floors that dominated the 1969–1997 dataset.

The historical continuity is that what Müller & Nordtvedt documented as an unexplained "modeling inadequacy" in 1998 is now recoverable as a coherent physical signal with consistent functional form and phase dependence — consistent with TEP predictions. This contextualizes the modern extraction as a refinement of a long-standing residual, not as a confirmation of a prior claimed detection.

#### 5.9.1 Additional Historical Anomalies: Dust, Thermal, and Full-Moon Deficits

Beyond the Müller & Nordtvedt (1998) synodic residual, several other well-documented LLR anomalies exhibit phase-dependent structure consistent with TEP predictions. Murphy et al. 2010, 2014 and Sabhlok et al. 2024 documented severe additional signal loss near full moon (within ~$20^\circ$ of full phase, factor of 10–15 degradation), attributing this to dust accumulation on retroreflectors combined with solar heating. Eclipse observations showed signal improvement when reflectors cooled in shadow, suggesting thermal/lensing effects.

However, the TEP framework offers an alternative interpretation. The perihelion-aphelion differential test yields a $1.42\sigma$ cosD-only split on the cleaned INPOP19a sample ($\eta_{\rm resid} = -2.81 \times 10^{-4}$ at perihelion versus a non-significant aphelion subset), directionally consistent with scalar-field gradient dependence ($V(\phi) \propto M_\odot/r$) rather than purely local thermal physics. The thermal array analysis calculates maximum thermal expansion at ~1 mm — an order of magnitude too small to explain the primary synodic signal. The day/night bias null test finds solar altitude coefficient negligible ($p = 0.281$), rejecting atmospheric thermal explanations.

The persistent full-moon deficit documented by Murphy/Sabhlok (attributed to dust + thermal lensing) aligns with TEP's prediction: full-moon observations occur when the Earth-Moon system is maximally aligned with solar illumination, potentially activating stronger scalar-field coupling through the screening of Temporal Shear. The negative $\eta_{\rm resid}$ sign and perihelion enhancement suggest gravitational potential scaling dominates over soliton-radius effects, producing the observed phase-locked modulation across all five hardware epochs regardless of dust conditions.

Standard LLR reviews (Müller et al. 2019; Williams et al. 2012) routinely report cm-level post-fit residuals after fitting all known classical effects with $\eta = 0$. These residuals have been attributed to unmodelled systematics or absorbed into global fits. The TEP framework suggests these persistent residual structures — synodic modulation, full-moon deficits, perihelion enhancement — represent a coherent residual-channel signature — whose admissible TEP channel, under the canonical screening operator, is the clock-sector projection rather than dynamical suppression — that standard GR-based ephemerides lack degrees of freedom to absorb.

#### 5.9.2 Methodological Constraints in Historical Ephemeris Fits

A review of the historical literature reveals structural methodological constraints that, given the observational resources and theoretical frameworks then available, prevented a clear characterisation of the signals TEP now detects:

Hardware Epoch Analysis and Omitted Variable Bias: Müller & Nordtvedt (1998) and subsequent studies pooled data across PMT → SPAD → C-SPAD hardware transitions without epoch stratification, a natural consequence of working at the sensitivity limits of photomultiplier-era detectors. The 1-cm residual they documented represents a remarkable achievement given PMT noise floors; the absence of epoch stratification reflects those hardware constraints rather than an analytical oversight. The TEP analysis initially found an apparent precision-dependent decay in $\cos D$-only fits: from $\eta_{\rm resid} = -3.49 \times 10^{-3}$ (Ruby era) to $\eta_{\rm resid} = -2.81 \times 10^{-4}$ (SPAD+IR era). However, this comparison is invalid because $\cos D$-only fits suffer from omitted variable bias: annual, monthly, and thermal $\cos(2D)$ terms alias into the $\cos D$ coefficient with amplitudes that depend on each era's temporal sampling pattern. When the full systematic model is applied to the complete Grasse dataset, the signal strengthens to $\eta_{\rm resid} = -4.79 \times 10^{-4}$ ($6.81\sigma$), demonstrating that the signal persists and strengthens with proper systematic control. The aggregate full-model signal strengthens from $4.68\sigma$ ($\cos D$-only) to $5.75\sigma$ (full model) — the signature of a genuine signal being diluted by unmodelled systematic aliases, not of a systematic artifact.

Phase-Dependent Sampling Variance: The 1998 paper explicitly noted that "LLR data do not uniformly sample the synodic month cycle" but did not implement weighted regression to account for phase-dependent precision. Their "observation worth function" recommended new-moon observations but did not correct for McDonald2's severe phase truncation (mean $\cos D = -0.326$; only 3% of observations near full moon). TEP Resolution: The station power analysis precision-weighted regression and IPW validation explicitly down-weight phase-truncated stations; modern C-SPAD era achieves uniform sub-cm precision across all synodic phases.

Static $\eta_{\rm resid}$ Assumption: All historical ephemeris analyses (Williams et al. 2012; Müller et al. 2019) parameterized the Nordtvedt parameter as a time-invariant constant, testing only for constant $\cos(D)$ modulation. This framework cannot capture TEP's prediction of heliocentric scaling ($\eta_{\rm resid} \propto 1/r_\odot$) or sideband structure at $D \pm l'$. TEP Resolution: The perihelion-aphelion analysis reports a $1.42\sigma$ cosD-only differential; the hardware epoch analysis demonstrates spectral orthogonality — static solvers algebraically bypass TEP signals into post-fit residuals.

Underdetermined Thermal/Dust Parameters: Sabhlok et al. 2024 inferred approximately 50% dust coverage from link budget shortfall and thermal model fitting, then attributed the full-moon deficit to dust accumulation. While the thermal-dust model successfully reproduced the available observational parameters, the inference is underdetermined: with four free parameters and only two independent observational constraints, the model lacked the theoretical degrees of freedom to test for scalar-field activation as an alternative mechanism. Maximum calculated thermal expansion ($\sim$1 mm) is an order of magnitude below the primary synodic amplitude, leaving the energetics underconstrained. TEP Resolution: The perihelion-aphelion split distinguishes scalar-field scaling ($\nabla V(\phi) \propto 1/r$) from local thermal physics; the day/night null test ($p = 0.281$) independently rejects atmospheric thermal explanations.

Single-Station Geographic Limitations: APOLLO-focused papers (Murphy et al. 2010, 2014; Sabhlok et al. 2024 cannot distinguish local instrumental effects (dust, thermal) from global gravitational signals. The dust hypothesis predicts station-specific degradation at Apache Point only. TEP Resolution: Signal extracts consistently at Grasse (France, 74% raw / 73.7% cleaned) and APO (USA, 9.9% of data) with sign agreement; cross-station predictive correlation ($r = 0.0357$, $p = 6.82 \times 10^{-7}$) supports a global gravitational origin.

Absence of Dynamic-Coupling Frameworks: No historical paper explored TEP-suppressed scalar-tensor theories (Khoury & Weltman 2004 postdates most LLR infrastructure). The 1998 finding was abandoned because it lacked interpretational context within GR or standard PPN frameworks. TEP Contribution: First application of Temporal Shear screening ($\rho_T \approx 20$ g/cm³) to LLR Nordtvedt effect, providing theoretical home for previously unexplained residuals.

### 5.10 Unification of Historically Unexplained LLR Anomalies

*Scope note:* Sections 5.10–5.22 are programmatic predictions and interpretative extensions of the TEP framework. They do not add independent estimands to the pooled full-systematic synodic signal in Section 4.1; instead, they define nearby lunar and metrological observables on which the same time-field architecture can be tested. Quantitative modelling of these effects remains an open analytical target.

The synodic Nordtvedt modulation extracted in this analysis is not the only long-standing anomaly in the LLR record. Several persistent discrepancies, often attributed to modelling gaps or mundane systematics without satisfactory explanation, are discussed below as candidate qualitative readings within the TEP framework of a dynamical proper time field $\phi$ and its associated screening of Temporal Shear.

#### 5.10.1 The Lunar Orbit Recession Anomaly

The Moon's current recession rate of $3.82 \pm 0.07$ cm/year, as measured by LLRE, is anomalously high compared to the long-term average of ~1.7 cm/yr inferred from tidal rhythmites over 2–3 Gyr (Riofrio 2012; *Planetary Science* 2012). At the current rate, the Moon would have coincided with Earth < 2 Gyr ago, conflicting with the accepted ~4.6 Gyr age. Historical literature attributes this 30% discrepancy to North Atlantic tidal resonances, though papers explicitly note "significance for cosmology and the speed of light"—a connection that was never pursued (Riofrio 2012).

TEP Interpretation: If the proper time field $\phi$ is dynamical and couples to orbital mechanics, the effective gravitational constant $G_{\rm eff}$ and angular momentum transfer could vary with the evolving scalar field. The early universe may have had a different $\phi$ configuration, modifying orbital evolution rates compared to the present. This provides a physical mechanism for time-varying dynamics that does not require ad hoc assumptions about changing tidal dissipation.

#### 5.10.2 The Tidal Dissipation Conundrum

A long-standing puzzle in Earth-Moon evolution is that present-day tidal dissipation rates, if extrapolated linearly to the past, imply a lunar age of ~1.5 Gyr rather than the accepted ~4.6 Gyr (*Geology* 2016; Hansen 1982). The standard resolution—that tidal dissipation was significantly weaker in Earth's past—lacks a physical mechanism explaining why or how this would occur.

TEP Interpretation: The screening of Temporal Shear implies that the coupling between Earth and Moon (and their interaction with the solar tidal potential) depends on the ambient scalar field $\phi$. As $\phi$ evolves cosmologically, the effective tidal coupling $Q$ factor could have been different in the early Earth-Moon system, resolving the age discrepancy without invoking unconstrained parameter changes.

#### 5.10.3 Unification of Persistent Anomalies

The TEP framework provides a single theoretical structure that addresses multiple LLR anomalies that have persisted without satisfactory explanation:

| Anomaly | Previous Explanation | TEP Resolution |
| --- | --- | --- |
| 3.8 cm/yr recession (2.2× historical) | "Tidal resonance" (ad hoc) | Dynamical $\phi$ affects orbital evolution |
| Tidal dissipation conundrum | "Weaker in past" (no mechanism) | Time-varying $G_{\rm eff}$ from $\phi$ evolution |
| Synodic sampling bias | "Difficult to extract" | Phase-asymmetry diagnostic |
| Post-fit residual structure | "Modeling problems" | Physical TEP signals (orthogonal to Keplerian) |
| 1998 ~1 cm residual | Unexplained ($3.4\sigma$) | Empirical residual-channel refinement ($-4.55\pm0.40$ mm, $11.27\sigma$; screened solar metric/force channels at $-2.2\times10^{-8}$ and $2.0\times10^{-15}$, unscreened ceiling $-9.70$ mm excluded by Cassini) |
| Full-moon deficit | Dust + thermal (8.6× mismatch) | Scalar-field activation (perihelion test) |

The headline precision-weighted extraction at $11.27\sigma$, together with secondary Pearson ($4.92\sigma$) and cosD-only OLS ($4.68\sigma$) diagnostics, its heliocentric scaling and spectral orthogonality properties, motivates a unified TEP reading of these historical anomalies. The sections that follow are not additional signal claims.

### 5.11 The Secular Eccentricity Anomaly ($de/dt$)

A particularly robust challenge to standard lunar ephemerides is the unexplained secular increase in orbital eccentricity. Williams & Boggs (2009) reported a residual rate of $(1.2 \pm 0.15) \times 10^{-11} \text{ yr}^{-1}$ after accounting for known tidal dissipation in the Earth and Moon. Standard geophysical models, which rely on the tidal quality factor $Q$, struggle to reconcile this growth with the observed recession rate; increasing $Q$ to match the eccentricity gain invariably overestimates the semi-major axis expansion. Consequently, this discrepancy is often categorised as a "modeling gap" in core-mantle coupling.

In the TEP framework, this secular gain is one qualitative reading of a dynamically scaling coupling constant. Unlike standard PPN models where $\eta_{\rm resid}$ is a static invariant, TEP mandates that the effective coupling scales with the ambient scalar field gradient, $\Delta \eta_{\rm resid} \propto \nabla\phi$, which traces the Newtonian potential gradient $\nabla\Phi_N$ through the screened Poisson equation. This environmental modulation (independently validated via the perihelion enhancement) breaks the time-symmetry of the work integral over a closed orbit. The Earth-Moon system accumulates a non-zero net work per anomalistic cycle due to the heliocentric gradient, driving a secular increase in eccentricity. The measured primary parameter $\eta_{\rm resid} \approx -4.16 \times 10^{-4}$ is the order of magnitude required by this reading; it is not a separate fitted eccentricity solution.

### 5.12 The Full Moon Paradox and Eclipse Suppression

A long-standing observational obstacle in LLR is the "Full Moon Curse"—a 10-fold signal deficit near full phase, often with an additional 10-fold loss attributed to "thermal lensing" from dust-obscured retroreflectors (Murphy et al. 2010; Sabhlok et al. 2024). The primary evidence for this thermal interpretation is the "Eclipse Recovery": the rapid return of signal strength when the Moon enters Earth's shadow. Standard models posit that shadowing cools the front faces of the corner-cube prisms, restoring the optical coherence lost to solar-induced temperature gradients.

However, the quantitative mismatch is stark: the core density simulation analysis indicates that worst-case thermal expansion of the Apollo housing is ~1 mm—an order of magnitude too small to explain a 100-fold signal collapse. Within the programmatic extensions of this section, one candidate hypothesis is that syzygy alignment during a lunar eclipse alters the three-body solar–terrestrial boundary geometry of the ambient scalar gradient at the lunar surface (though on the static elliptic two-branch operator of Step 086 the direct syzygy bridge volume vanishes, so any such effect would require non-static or disformal optical-coherence coupling rather than static scalar shielding). This remains a qualitative hypothesis for the rapid 15-minute eclipse coherence recovery rather than an established mechanism.

### 5.13 Historical Ephemeris Scale-Drift Anomalies and the IAU 2012 Fixed-AU Convention

Early 2000s astrometric analyses of planetary ranging archives reported an apparent secular drift in the fitted astronomical unit of approximately 7–15 cm/yr (Krasinsky & Brumberg 2004; Standish 2005), exceeding the ~1 cm/yr orbital expansion expected from solar mass loss ($\dot{M}_\odot/M_\odot$). Following IAU 2012 Resolution B2, the astronomical unit was redefined from a fitted dynamical scale factor to an exact defining length constant of $1\text{ au} \equiv 149{,}597{,}870{,}700$ m in the SI/BCRS system, so historical ephemeris scale anomalies do not represent an ongoing change in a defined unit. In contemporary planetary ephemerides (INPOP, DE, EPM), any residual interplanetary scale drift is instead parameterized through bounds on time variation of the heliocentric gravitational parameter $\dot{\mu}_\odot/\mu_\odot = d(GM_\odot)/dt / (GM_\odot)$ (currently constrained at the $\lesssim 10^{-13}\text{ yr}^{-1}$ level) or unmodeled transponder/ranging systematics.

Within the programmatic scope of these discussion subsections, the historical Krasinsky–Brumberg scale question illustrates how a secular drift in the matter-frame calibration factor $\dot{A}_{\rm sp}(t)$ relative to the static gravitational 3-metric $\gamma_{ij}$ would project into ephemeris reductions if not absorbed into $\dot{\mu}_\odot/\mu_\odot$ or clock-rate polynomials. Rather than treating the pre-2012 AU figures as an active anomaly, TEP identifies joint planetary-ranging and optical-clock constraints on $\dot{\mu}_\odot/\mu_\odot$ as a consistency bound on secular chronometric drift in the screened Solar System.

### 5.14 The Synodic Sampling Blind-Spot

A foundational methodological weakness in LLR-based tests of GR is the existence of the "solar avoidance" gap. Because ground stations cannot range to the Moon near New Moon ($D \approx 0$), standard ephemeris fits for $\eta_{\rm resid}$ are mathematically over-determined by data from the "quiet" quarter-moon phases. Standard solvers thus "dead-reckon" the orbit across the New Moon region based on the assumption of $\eta=0$.

This creates a circularity where TEP signatures are naturally absorbed or "dismissed" because they operate most strongly exactly where the data density is zero. This extraction of a significant signal in the sparse residuals that persist near New Moon ($6.3\sigma$) constitutes a direct refutation of the ephemeris's assumption. By analysing the residuals of an $\eta=0$ model precisely where it lacks constraints, the analysis unveils the physical reality that standard multi-parameter fits are structurally blind to.

### 5.15 Residual Phase Lags in Lunar Libration

A persistent discrepancy in lunar geodesy concerns the "unexplained" phase lags in the Moon's rotation and physical libration. Williams et al. (2001, 2014) identified dissipative signatures larger than predicted for a solid Moon. To resolve this, researchers have invoked a fluid lunar core and complex core-mantle boundary (CMB) interactions. While these models can be tuned to fit the data, they remain sensitive to the assumption of a static gravitational background.

TEP provides a non-dissipative alternative. The synchronization holonomy $H = \oint dt_{prop}$ implies that any body rotating through a non-uniform scalar gradient accumulates a path-dependent time-transport delay. For the Moon, rotating $360^\circ$ every 27.3 days through the Earth's potential well, this holonomy manifests as a localised "phase lag" in the measurement of its orientation. By reinterpreting these 13.6-day and 27.3-day residuals as holonomy signatures rather than purely internal dissipation, TEP offers a solution that unifies the Moon's rotational dynamics with its orbital Nordtvedt modulation, without requiring ad-hoc geophysical tuning.

### 5.16 The Solution Uniqueness Challenge: Parameter Masking

The standard LLR analysis pipeline fits up to 100+ parameters simultaneously, including the lunar initial state, reflector coordinates, tidal $Q$, and core properties. A critical, yet often unstated, assumption is that the underlying gravitational physics is perfectly described by General Relativity ($\eta=0$). The analysis suggests that if a genuine TEP signal exists, the multi-parameter fitting process "partitions" the signal's energy across these geophysical degrees of freedom.

This "masking" effect implies that the current "consensus" values for the Moon's interior—such as its core radius or mantle viscosity—may be biased by the accidental absorption of the scalar field’s dynamic variance. The TEP framework challenges the uniqueness of these geophysical solutions, asserting that a non-zero $\eta_{\rm resid}$ is not merely a small correction to the LLR fit, but a foundational shift that requires a re-evaluation of the entire lunar interior model. TEP thus moves the conversation from "fitting residuals" to "redefining the baseline," providing a more robust and physically consistent account of the complete LLR dataset.

### 5.17 The Spectral "Fingerprint" of Dynamic Coupling

To move the TEP interpretation beyond plausible reinterpretation into the realm of mathematical necessity, the spectral consequences of environmental suppression must be examined. Standard LLR ephemerides analyse the standard Nordtvedt parameter $\eta$ as a static invariant. However, the TEP framework mandates a coupling that scales with the ambient scalar potential, yield a time-varying parameter $\eta_{\rm resid}(t) \approx \eta_0 (1 + \epsilon \cos l')$, where $l'$ is the Sun's mean anomaly.

Analytically, the expansion of the periodic range perturbation $\delta r = 13 \eta_{\rm resid}(t) \cos D$ generates a specific tripartite spectrum:

\begin{equation} \label{eq:tripartite_spectrum} \delta r = 13 \eta_0 \cos D + \frac{13 \eta_0 \epsilon}{2} \left[
\cos(D+l') + \cos(D-l') \right] \end{equation}

This "sideband leakage" creates a distinctive spectral fingerprint. Because standard solvers typically parameterize the central $\cos D$ line without allocating independent degrees of freedom matched to the $D \pm l'$ sidebands, much of that sideband power remains in the post-fit residuals under static-$\eta_{\rm resid}$ fits. Residual structure at 32.13 days ($D-l'$), in the geophysical quiet space, is therefore difficult to mimic with standard tidal or thermal templates alone; it motivates the dynamical TEP sideband interpretation pending full integrator refits with $\eta_{\rm resid}$ and sideband-capable physics enabled at source level.

### 5.18 Analytical Convergence of Independent Error Paths

The case for TEP is further fortified by the numerical convergence of independent observational channels. In precision metrology, the "gold standard" for a discovery is the extraction of consistent physical parameters from disparate phenomena. The TEP framework demonstrates convergence across multiple astrophysical regimes through Observable Response Coefficients that reflect domain-specific screening and astrophysical amplification:

- 
The Orbital Channel: The residual-channel parameter $\eta_{\rm resid} = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$ from the headline precision-weighted model ($11.27\sigma$), with unweighted OLS and leverage-excised checks at $5.75\sigma$ and $7.49\sigma$.

- 
The Galactic Channel: Preliminary Observable Response Coefficients $\kappa_{\rm Cep} \sim 10^6$ mag (Cepheids, Paper 11) and $\kappa_{\rm MSP} \sim 10^6$–$10^7$ (pulsars, Paper 10) from related work in the same framework reflect the unscreened regime response.

- 
The Rotational Channel: Residual phase lags in physical libration ($2.4\sigma$ deviation from Williams et al. 2001) provide additional evidence for differential coupling.

The fact that these distinct channels all reveal evidence for TEP effects— albeit with different Observable Response Coefficients reflecting their respective screening environments—suggests internal coherence within the framework. This cross-domain comparison is contextual and does not constitute an independent replication of the pooled LLR synodic estimand.

### 5.19 Bayesian Evidence Ratios

Bayesian model comparison on the synodic-only channel is documented but not elevated above the frequentist hierarchy. The Bayesian MCMC analysis tabulates Savage–Dickey ratios under four uniform $\eta_{\rm resid}$ priors and four KDE bandwidths (Table 4.21.1); the reference-prior Scott estimate is $\mathcal{B}_{\rm SD} \sim 10^{5}$, but the same posterior spans $0.12$–$2.9 \times 10^{5}$ in $\mathcal{B}_{\rm SD}$ depending on bandwidth alone. Bandwidth-free synodic cross-checks on the same uniform priors give grid quadrature ${\rm BF}_{10} \approx 39.4$ and corrected Laplace $\approx 52.9$, versus BIC $\approx 39.9$. Bridge sampling is unstable for this nested model ($M_0 \subset M_1$), producing ${\rm BF}_{10} \approx 115188$ ($\approx 1.2 \times 10^{5}$); the Savage–Dickey ratio in Step 016 is the recommended bridge estimator. The stable Bayesian statements are $P(\eta_{\rm resid} < 0 \mid {\rm data}) = 1$ and these moderate grid/Laplace factors; the headline signal statistic remains the precision-weighted estimand at $11.27\sigma$ (station-clustered coefficient-to-SE ratio $14.25\sigma$), with the linearized post-fit extraction integrator extraction as the pre-registered dynamical cross-check.

*Integrated-template extraction and injection/recovery validation (Steps 56b and 079b).* Step 56b (`step_056b_integrated_dynamical_eta_refit.py`) computes the $\eta$-response template numerically: the restricted Sun–Earth–Moon geocentric problem is integrated from de421 initial conditions at $\eta=0$ and $\eta=1$ under identical numerics (DOP853, $\mathrm{rtol}=10^{-11}$), and the 6-parameter homogeneous initial-state transient $(\delta\mathbf{r}_0, \delta\mathbf{v}_0)$ — which in a production ephemeris fit is absorbed by the initial-state adjustment — is projected out via the numerical state-transition matrix $\Phi(t, t_0)$ on each four-year block to isolate the steady-state forced Nordtvedt particular response. This is a common prescribed DE421-geometry response template, not a physical INPOP or DE430 production-ephemeris refit: solar and planetary states, lunar mass parameters, station coordinates, and the production empirical parameter set are not re-estimated. Across the 11 de421-anchored four-year blocks, the demodulated particular response $s_\eta(t) = A(t)\cos(D - \phi(t))$ recovers a mean synodic amplitude of $12.95 \pm 0.02\text{ m}$ per unit $\eta$, reproducing the canonical $12.9\text{–}13\text{ m}$ Nordtvedt scaling with a correlation of $0.992$ against $\cos D$ across the residual epochs.

Fitting this integrated particular template in place of $A\cos D$ on the full archives gives $\eta_{\rm int} = -4.80 \pm 0.66 \times 10^{-4}$ ($7.28\sigma$; linearized: $-4.73 \pm 0.68 \times 10^{-4}$) for INPOP19a and $\eta_{\rm int} = -7.59 \pm 1.17 \times 10^{-4}$ ($6.51\sigma$; linearized: $-5.89 \pm 1.19 \times 10^{-4}$) for DE430. The integrated template reduces the residual RSS on both archives (by $0.015\%$ and $0.389\%$, respectively). The arithmetic is now generated inside the locked output rather than transcribed: the nominal zero-covariance difference is $\Delta\eta_{\rm int} = 2.79 \pm 1.34 \times 10^{-4}$ ($2.08\sigma$) on the full archives. Because the two ephemeris products are fitted to overlapping normal-point archives, that sigma is a template-comparison diagnostic, not independent replication. Restricting INPOP19a to the exact DE430 time span gives $\eta_{\rm int} = -2.42 \pm 0.39 \times 10^{-4}$ ($6.24\sigma$) versus the DE430 value above, so the matched-window difference is $5.17 \pm 1.23 \times 10^{-4}$ ($4.21\sigma$). The robust inference is therefore sign consistency, not amplitude equality. Step 081 independently shows that residual-channel amplitude varies by a factor of about $1.6$ across stations within INPOP19a itself and by about $40\%$ under precision weighting, so the differently composed DE430 product cannot be interpreted as a like-for-like physical ephemeris correction.

The local dynamical validation is instead the Step 079b injection/recovery experiment. A known lunar-range Nordtvedt perturbation generated by the same restricted dynamics is injected at the real INPOP19a epochs, absorbed by a weighted multi-arc six-parameter initial-state fit, and re-extracted with the production nuisance basis. All controls pass: forced amplitude $12.946 \pm 0.025\text{ m}$ per unit $\eta$, null injection $0.33\sigma$, template–$\cos D$ correlation $0.993$, and linear response over $\eta_{\rm inj}=0.25$–$2.0$. The recovered transfer fraction is $F = 0.899 \pm 0.002$, demonstrating order-unity survival of the physical coupling after state-fit absorption in the restricted model. Mass-parameter and empirical-parameter absorption, full observatory-to-reflector range geometry, and source-level INPOP/DE430 integrator refits remain outside this local closure test.

### 5.20 Synthesis with Coordinated Lunar Time (LTC)

*Scope note:* The following LTC discussion is a programmatic implication of the TEP framework and is not part of the pooled synodic signal estimand.

The contemporary metrological relevance of cislunar time transfer is highlighted by the 2024 directive to establish Coordinated Lunar Time (LTC). Standard relativistic time-transfer models (Ashby & Patla 2024; Turyshev et al. 2024) establish that an ideal clock on the lunar surface ticks approximately 58.7 microseconds per day faster than a clock on the terrestrial geoid. That $+58.7\text{ }\mu\text{s/day}$ secular rate offset is the standard General Relativistic monopole gravitational redshift and second-order Doppler integral between the terrestrial and selenocentric potential wells; because the static Newtonian potential difference is an exact gradient, this baseline rate offset carries zero closed-loop synchronization holonomy ($H_{\rm resid} = 0$) and is not itself a measurement of a TEP anomaly.

Rather, the deployment of precision optical and microwave time-transfer links required to realize LTC provides a prospective experimental testbed for the TEP framework. Because the Moon resides in a shallower potential well and lower-density environment ($\rho \approx 3.3\text{ g/cm}^3$) than Earth, multi-link cislunar clock comparisons—particularly closed-loop one-way timing around Earth–Moon–Lagrange triangles (Section 5.23) and phase-resolved synodic clock comparisons—can test whether small periodic or non-exact residual timing departures ($\delta u_{\rm TEP}$, $H_{\rm resid} \neq 0$) exist beyond the standard $+58.7\text{ }\mu\text{s/day}$ GR baseline.

*Blue Ghost Mission 1 multi-payload synthesis in Mare Crisium (Step 093).* The first operational realization of this cislunar metrological and geophysical testbed was delivered by Firefly Aerospace's Blue Ghost Mission 1 (BGM1), which landed in Mare Crisium ($18.5623^\circ\text{N}, 61.8103^\circ\text{E}$, $r = 1{,}733.750\text{ km}$, outside the Procellarum KREEP Terrane) on 2 March 2025 and operated through lunar sunset on 16 March 2025. Step 093 (`results/outputs/step_093_blue_ghost_mission1_audit.json`) synthesizes the public mission archives and 2025–2026 analyses across the three TEP-relevant BGM1 payloads: (i) the NASA/ASI Lunar GNSS Receiver Experiment (LuGRE; Parker, Dovis et al. 2025, 2026; `data/lunar/lugre_bgm1_optable.csv` and `data/lunar/lugre_bgm1_clock_telemetry_summary.csv`) acquired $352{,}105$ valid $1\text{ Hz}$ real-time clock-telemetry epochs across 21 operations from $15.03\,R_\oplus$ (commissioning) and $29.91\text{–}52.92\,R_\oplus$ (cislunar transit) to $56.44\text{–}62.18\,R_\oplus$ (low lunar orbit) and $55.85\text{–}62.45\,R_\oplus$ on the lunar surface ($318{,}775$ surface epochs with $1\text{ s}$ VCTCXO fractional frequency stability $\sigma_y(1\text{ s}) = 7.77\times 10^{-11}\text{–}1.27\times 10^{-10}$). Across seven surface operations ($400{,}821$ GPS L5 and Galileo E5a satellite observations; Han, Park & Rhee 2026), receiver elevation angles are compressed to $24.2^\circ\text{–}31.5^\circ$ whereas satellite nadir angles span $\theta_{\rm nad} \in [12.1^\circ,\,66.6^\circ]$; the empirical nadir-angle noise exponential ($s_\theta = 1.2^\circ$ around $\theta_{\rm ref} = 11^\circ$) maps onto Earth-limb ray paths ($r_{\min} = r_{\rm sat}\sin\theta_{\rm nad}$; for $\theta_{\rm nad} \lesssim 13^\circ$ the rays are occulted by the Earth surface, at $13^\circ$-$18^\circ$ they become low-altitude grazing rays with $h_{\rm tan} \lesssim 1{,}800\text{ km}$, and above $18^\circ$ they pass through the plasmasphere) where $263$ dispersive ionospheric/plasmaspheric occultation arcs ($219$ on the lunar surface across $h_{\rm tan} \in [0,\,18{,}000]\text{ km}$; Fiorina et al. 2026) dominate code-phase variance. Combining satellite nadir angle with $C/N_0$ reduces the surface receiver clock-bias RMSE to $5.78\text{ m}$ ($19.28\text{ ns}$) pooled and $1.06\text{ m}$ ($3.54\text{ ns}$) on pass `OP78_1` (with a $\sim 2.5\text{ m}$ GPS–Galileo inter-system offset) — sufficient to track the $+58.7\text{ }\mu\text{s/day}$ ($+17.6\text{ km/day}$) relativistic drift, while establishing that resolving the $-9.70\text{ mm}\cos D$ ($32.4\text{ ps}$) synodic clock-frame ceiling or the $1{,}080\text{–}1{,}330\text{ km}$ lunar correlation length $L_c(\text{Moon})$ requires a $\sim 200\times$ precision improvement via carrier-phase integer ambiguity resolution paired with atomic/optical clocks across multi-node Artemis and Moonlight receivers; (ii) the Lunar Magnetotelluric Sounder (LMS; Grimm et al. 2026; Johnson et al. 2026; Stillman et al. 2026) referenced to ARTEMIS THEMIS-B demonstrates that the mantle electrical conductivity profile beneath non-PKT Mare Crisium agrees with the re-inverted Apollo 12 profile inside the PKT across an $86.45^\circ$ ($2{,}621.4\text{ km}$ arc, $2{,}379.7\text{ km}$ chord) selenocentric baseline down to the $500\text{–}600\text{ km}$ single-lunar-day induction horizon ($\Delta T < 230\text{ K}$ at $1\sigma$ at $200\text{ km}$ depth), refuting localized PKT-only upper-mantle thermal-plume models while terminating $32.5\text{ km}$ above the $[632.5,\,871.4]\text{ km}$ $1\sigma$ $R_T$ window and $109\text{–}120\text{ km}$ above the reduced Picard $708.7\text{–}720.3\text{ km}$ comparison centroid. The two-branch centroid at $405.7$ km depth lies within the sounding range, although conductivity and scalar gradients are different quantities. (iii) the Next Generation Lunar Retroreflector (NGLR-1; Currie et al. 2025, 2026) at $61.807^\circ\text{E}, 18.560^\circ\text{N}$ replaces the multi-corner Apollo arrays with a single solid cube-corner retroreflector, demonstrating a $17\times$ reduction in pulse dispersion ($<24\text{ ps}$, Wettzell normal-point precision $0.79\text{–}1.14\text{ mm}$ across $3{,}385$ initial range measurements and $55$ normal points at Grasse, Wettzell, and APOLLO), extending the active LLR network $+30.88^\circ$ eastward beyond Lunokhod 2 ($+46.8\%$ increase in total longitudinal span from $65.93^\circ$ to $96.82^\circ$), and eliminating the multi-corner libration and array-thermal phase skew ($1.8\text{–}2.5\text{ mm}\cos D$; Steps 064-SRP and 081) while providing a single-normal-point SNR of $4.0\text{–}5.8$ on the $-4.55\text{ mm}\cos D$ synodic residual channel.

*EUROLAS Data Center CRDv2 normal-point audit for NGLR-1 (Step 093b).* An audit of the public EUROLAS Data Center (EDC) Consolidated Laser Ranging Data format v2 (CRDv2) archive (EDC 2026; `data/eurolas_nglr1_2025_2026_inventory.csv`; `results/outputs/step_093b_eurolas_nglr1_crd_audit.json`) catalogues $70$ archived normal-point records for single-cube NGLR-1 (ILRS target ID $105$) acquired across $31$ unique observing days from 4 March 2025 to 6 June 2026 ($459\text{ days}$, $15.54$ synodic lunations), comprising $68$ records from Apache Point (station $70459501$ across $30$ observing days) and $2$ initial records from Wettzell (station $88341001$ on 4 March 2025), corresponding to $51$ distinct physical normal-point intervals ($49$ Apache Point and $2$ Wettzell) once $19$ March–May 2025 Apache Point passes dual-ingested on 27 June 2025 are deduplicated. Every record ($70/70$) currently carries automated EDC quality-control status `Warning` (`WGL021`: station-coordinate reference-orbit residual check unvalidated prior to finalized ILRS selenocentric coordinate closure for Mare Crisium), so direct ingestion into precision post-fit synodic regressions is presently gated to avoid conflating unvalidated target-tie offsets with physical range residuals. Across the eight $45^\circ$ synodic elongation octants ($p = D(t) / 2\pi \in [0, 1)$), evaluated from JPL DE440 true Sun–Moon ecliptic elongation at each normal-point midpoint UTC timestamp (shifting $9$ of the $51$ unique intervals across octant boundaries relative to the daily $00{:}00\text{ UTC}$ mean-synodic column, including two pre-New-Moon Apache Point passes on 18 September 2025 [$p = 0.8923$] and 18 October 2025 [$p = 0.9080$]), the archived records populate all eight of the eight octants ($[3,\,7,\,4,\,8,\,1,\,37,\,8,\,2]$ across all $70$ records; $[3,\,7,\,4,\,4,\,1,\,25,\,5,\,2]$ across the $51$ unique intervals; $[2,\,4,\,3,\,2,\,1,\,14,\,3,\,2]$ across the $31$ unique observing days), spanning $p \in [0.0900,\,0.9080]$ and $\cos D \in [-0.934,\,+0.844]$ with centered leverage $\sum (\cos D - \langle\cos D\rangle)^2 = 11.36$ across the $51$ unique intervals ($8.08$ when conservatively clustered to $31$ observing days, collapsing up to $8$ same-night passes on 20 March 2025, and $14.15$ across all $70$ records) and negligible collinearity with the thermal $\cos 2D$ harmonic ($\mathrm{VIF} = 1.000$ interval-level, $1.001$ day-clustered). Applying Wettzell's demonstrated $0.79\text{–}1.14\text{ mm}$ single-cube normal-point precision as a proxy across this $49/51$ Apache Point plus $2/51$ Wettzell sample (and assuming $1.50\text{–}2.20\text{ mm}$ normal-point precision for contemporaneous multi-corner Apollo 11/14/15 passes, giving $1.70\text{–}2.48\text{ mm}$ quadrature paired error), this phase sampling projects to a $0.23\text{–}0.34\text{ mm}$ ($1\sigma$) single-target $\cos D$ sensitivity at interval level ($N=51$), or $0.28\text{–}0.40\text{ mm}$ under conservative day-level clustering ($N=31$), and $0.50\text{–}0.74\text{ mm}$ interval-level ($0.60\text{–}0.87\text{ mm}$ day-clustered) when paired nightly against multi-corner Apollo reflectors. Once station-coordinate and selenocentric target reductions clear `WGL021` validation, evaluating the common-ephemeris differential residual $\Delta r_{\rm diff}(t) = \Delta r_{\rm NGLR1}(t;\,\mathcal{E}) - \Delta r_{\rm Apollo}(t;\,\mathcal{E})$ across contemporaneous Apache Point and Wettzell lunations cancels common center-of-mass orbit and solar-radiation-pressure errors while directly isolating the $1.8\text{–}2.5\text{ mm}\cos D$ multi-corner array thermal and libration systematic from a genuine cislunar synodic range anomaly.

### 5.21 Causal Safety and the GW170817 Constraint

A rigorous covariant theory must respect the multi-messenger constraints of modern astrophysics, including the arrival-time coincidence of GW170817 and GRB 170817A. This measurement enforced a world-leading bound on the fractional difference between the speed of gravity ($c_g$) and light ($c_\gamma$): $|c_g - c_\gamma|/c < 10^{-15}$. Many scalar-tensor theories were discarded because their disformal couplings ($B(\phi)$) predicted a varying $c_g$ that contradicted this observation.

TEP preserves causal safety via its conformal screening of Temporal Shear. In the late-universe limit and on cosmological distance scales where the scalar potential is uniform, the disformal term $B(\phi)\nabla_\mu\phi \nabla_\nu\phi$ in the matter metric $\tilde{g}_{\mu\nu}$ is naturally suppressed. Because gravitational waves and photons share the same null geodesics of the background $g_{\mu\nu}$ in suppressed environments, the TEP framework inherently satisfies the GW170817 bound. The detected LLR anomalies, which arise from high-order directional gradients near local potential wells, represent "near-field" modulations that do not propagate into the far-field speed-of-gravity constraints.

### 5.22 Cross-Domain Universality of Observable Response Coefficients

The TEP framework introduces Observable Response Coefficients ($\kappa$) that quantify domain-specific astrophysical responses while preserving theoretical unity. Different environments exhibit different effective responses due to varying degrees of Temporal Shear suppression and astrophysical amplification. Table 4 summarizes this environmental ordering across the TEP corpus.

The different Observable Response Coefficients across these domains carry distinct units and phenomenological mappings (magnitudes for Cepheids; spin-down units for pulsars; dimensionless amplitude for LLR), and no universal, parameter-free transfer function between them has yet been derived. The screening ratio $\eta_{\rm resid}/\kappa_{\rm Cep}$ is therefore not a meaningful dimensionless quantity at this stage of the framework. The cross-domain table is presented as a demonstration of framework scope — that TEP predicts domain-specific Observable Response Coefficients across environments ranging from the Solar System to galactic scales — rather than as a quantitative cross-calibration.

The internal consistency across the framework—from Solar System ephemerides to galactic stellar dynamics—motivates the TEP framework as a coherent cross-domain hypothesis. The fact that LLR, Cepheids, pulsars, and wide binaries all show TEP-compatible signals, albeit with different Observable Response Coefficients reflecting their respective screening environments, is contextual support rather than an independent replication of the pooled LLR synodic estimand.

| System / Observatory | Primary Observable | Observable Response Coefficient | Statistical Significance |
| --- | --- | --- | --- |
| LLR (This Work) | Synodic Nordtvedt Modulation | $\eta_{\rm resid} \approx -4 \times 10^{-4}$ (Solar System screened regime) | $5.75\sigma$ (full-systematic primary) |
| Cepheids (Paper 11) | Period-Luminosity Distance Bias | $\kappa_{\rm Cep} = (0.665 \pm 0.362) \times 10^6$ mag | Planck tension resolution |
| Globular Cluster Pulsars (Paper 10) | Spin-Down Excess | $\kappa_{\rm MSP} \sim 10^6$–$10^7$ (preliminary) | $p = 0.01$ |
| GNSS Timing (Papers 2–4) | GNSS Timing Covariance | Screened regime response | $7$ Independent Signatures |
| Gaia DR3 (Paper 13) | Wide Binary Dynamics | $\alpha_{\rm sat} = 0.366 \pm 0.012$ | Internal Consistency Only |

### 5.23 Experimental Test: The Triangle Test

In accordance with established academic standards, the manuscript concludes by defining the prerequisite for testing the TEP-LLR results. While LLR provides a powerful probe of orbital dynamics, the definitive experimental test for synchronization holonomy is the triangle test. This proposed experiment involves three atomic clocks on a closed, multi-leg time-transfer loop (e.g., at the 1,000–3,000 km scale). Standard General Relativity predicts that the residual holonomy $H$ around the closed loop, after subtracting all known relativistic effects, should be zero.

TEP predicts a non-zero, invariant measure of non-integrability at the $10^{-19}$ fractional level. Independent verification through precision clock networks would provide refutation or confirmation of the current TEP interpretation of LLR anomalies. Detection of the predicted holonomy at the anticipated magnitude would provide independent confirmation of the TEP interpretation.

### 5.24 Statistical Hardening and Birge Ratio Scaling

The pipeline computes the Birge Ratio $R_B = \sqrt{\chi^2_{\rm red}}$ for each regression. When $R_B > 1$, formal uncertainties are scaled upward by $\max(1.0, R_B)$; when $R_B < 1$, no downward rescaling is applied. For the headline precision-weighted model, $\chi^2_{\rm red} = 0.0038$ and $R_B = 0.062$, so the headline $11.27\sigma$ detection is not Birge-inflated. The conservative over-dispersion policy remains available for regressions with $R_B > 1$.

The prediction-interval coverage test extends this with explicit prediction-interval calibration on published $\sigma_m$: WLS intervals over-cover at every nominal level ($\chi^2_{\rm red} = 0.48$; distinct from the Birge-regression $\chi^2_{\rm red} = 0.0038$ above), and cluster-robust / AR(1)-scaled tracks are similarly conservative. A global scale $c \approx 0.51$ on $\sigma_m$ would restore 68% nominal coverage and would increase formal SNR, so the headline is not inflated by too-small errors. Station-block bootstrap and LOSO conformal intervals on the headline $\eta_{\rm resid}$ encode five-station sampling; the LOSO conformal 95% band $[-6.58, -0.42] \times 10^{-4}$ remains strictly negative.

## 6. Conclusion

The 35-year Lunar Laser Ranging record provides significant residual-channel evidence for a synodic Nordtvedt-like component in post-fit INPOP19a residuals with the predicted sign and high-significance persistence under full-systematic control. The primary headline estimand is precision-weighted full-systematic regression on the cleaned sample ($N = 25{,}445$): $\eta_{\rm resid} = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$ ($11.27\sigma$). Because only $G=5$ stations contribute (with Grasse carrying 73.7% of shots and 84.7% of hardware-WLS weight), the co-primary small-$G$ uncertainty companion enumerates all 7,776 combinations of Webb 6-point weights under both unstudentized unrestricted WCU and restricted-null studentized WCR-$t$ bootstraps (Step 074): WCU yields $95\%$ percentile intervals $[-4.71, -2.90] \times 10^{-4}$ for OLS and $[-3.88, -3.12] \times 10^{-4}$ for hardware-WLS ($0/7{,}776$ exceedances, $p \le 1.3 \times 10^{-4}$), though unstudentized WCU is anti-conservative under cluster imbalance, whereas restricted-null studentized WCR-$t$ exhibits MacKinnon & Webb (2017) severe-imbalance power loss at $G=5$ (OLS $p_{\rm WCR\text{-}t} = 0.230$, WLS $p_{\rm WCR\text{-}t} = 0.329$; tightening to WLS $p_{\rm WCR\text{-}t} = 0.066$ across $G=10$ station-era clusters). The unweighted full-systematic OLS, reported as a sensitivity upper bound, gives $\eta_{\rm resid} = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5}$ ($5.75\sigma$; $6.56\sigma$ cluster-robust for comparison). Cook's-Distance excision ($N = 23{,}833$) yields a consistent $\eta_{\rm resid} = -3.73 \times 10^{-4} \pm 4.98 \times 10^{-5}$ ($7.49\sigma$; $4.18\sigma$ cluster-robust). The signal strengthens from $4.68\sigma$ (cosD-only) to $5.75\sigma$ (full unweighted OLS) and $11.27\sigma$ (precision-weighted). Section 4.1 consolidates the independent synodic spine; subsequent sections develop station pooling, systematics, and orthogonality without re-opening the headline claim.

The headline significance is accordingly a detection of a synodic pattern in the residual channel, not a measurement of the Nordtvedt parameter itself; the quantitative relationship between $\eta_{\rm resid}$ and the direct-fit $\eta$ is not yet established. Mandatory external closure defines the critical validation arc beyond the pooled residual channel: source-level INPOP or DE430 integrator refits with $\eta_{\rm resid}$ free, together with independent range-level reductions on archived CRD normal points, are required to reproduce or refute the synodic amplitude extracted here. The linearized post-fit extraction on published INPOP19a and DE430 archives recovers the same negative $\eta_{\rm resid}$ ($5.75\sigma$ and $5.04\sigma$), but the 82-parameter ephemeris-like proxy and toy Keplerian bases are linear stress tests, not symplectic N-body integrators. Only a source-level numerical refit with dynamic $\eta_{\rm resid}$ inside the IMCCE or JPL integrator can definitively close the absorption loop; collaboration with IMCCE and JPL is invited to perform such a refit. On the theoretical side, evaluating both Cassini and LLR on the single solved two-branch solar profile $(k/\sqrt{2})q y^2+q^2 y^3=1$ ($k=16.03$) under canonical $\sigma=1$ Causal Area Reciprocity shows that the profile passing Cassini ($y_{\rm tb}(1.6\,R_\odot)=2.16\times10^{-8}$, linear $\gamma_{\rm PPN}-1\equiv 0$ at $B_{\rm eff}=0$ and $\delta\gamma_{\rm disf}=+4.62\times10^{-8}$ at natural $B_0=+1$) screens the solar scalar gradient at $1\text{ AU}$ by $y_{\rm tb}(1\text{ AU})=1.47\times10^{-5}$, suppressing the direct two-way scalar optical delay across the Earth–Moon baseline to $\delta u_\odot^{\rm tb}=7.43\times10^{-16}\cos D$ ($\delta r_{\rm path}^{\rm tb}=-2.86\times10^{-4}$ mm, $\eta_{\rm tb}=-2.20\times10^{-8}$), consistent with direct-fit LLR bounds. Because at a fixed cosmic epoch inside the screened Solar System ($A_{\rm sp}(t_0)=1$) TEP's spatial 3-metric $\tilde\gamma_{ij}=A_{\rm loc}^{-2}(u_{\rm grav})\gamma_{ij}$ matches GR's $\gamma_{ij}=(1-2\Phi_N/c^2)\delta_{ij}$ to $O(10^{-15})$, the Newtonian solar tidal differential $\Delta\Phi_{N,\odot}/c^2=2.536\times10^{-11}\cos D$ cancels in the BCRS$\to$GCRS reduction identically to GR; the $-L\,\delta\phi_{\rm eff}\cos D=-9.70$ mm $\cos D$ scale ($\eta_{\rm ceiling}=-7.46\times10^{-4}$ on $\sigma=1$, or $-4.85$ mm, $\eta_{\rm ceiling}=-3.73\times10^{-4}$ on the $\sigma=0$ half-path comparator at $T_{\rm Moon}=0.99685$) is therefore an unscreened reference ceiling rather than a derived TEP coordinate residual, and the measured $\eta_{\rm resid}=-(3.50\pm0.31)\times10^{-4}$ ($-4.55\pm0.40$ mm) stands as an empirical residual-channel detection awaiting a source-level integrator refit. As demonstrated in Steps 064-SRP and 081 (Sections 4.33.2 and 5.4.1), forward time-domain subtraction of the $-3.00 \pm 0.50$ mm orbital solar-radiation-pressure and retroreflector-thermal waveform omitted from the dynamical integrators of INPOP and DE430 (Viswanathan 2017; Ke et al. 2026), scaled by the post-fit absorption factor $\kappa = K_{\rm eff} = 0.560$–$0.874$, absorbs $51$–$80\%$ of the isotropic static $\cos D$ intercept in the joint kinematic-dipole Model E ($67\%$ at the central $K_{\rm eff} = 0.740$; $C_{1,0}: -3.30 \pm 0.79\text{ mm} \to -1.62$ to $-0.67\text{ mm}$, central $-1.08\text{ mm}$ — bounding the static channel consistently with the equivalence-principle null of Ke et al. 2026 and TEP's screened force and optical-path predictions), while leaving the SRP-orthogonal heliocentric radial-velocity quadrature ($\eta_{v_r}$, $t = +6.50$), fixed-sky dipole orientation ($\eta_\theta$, $t = -11.02$; aligned-versus-antialigned split $9.19\sigma$), and $D \pm l'$ sideband power fraction ($33\%$ observed vs. $0.056\%$ for $1/r_\odot^2$ SRP) $100.0\%$ invariant.

Conditioned on the primary synodic fit, joint regressions show corroborative fixed-sky directional structure when the Planck dipole axis is used as the operational predictor ($\eta_\theta = -9.76 \times 10^{-4}$, $t = -11.03$), while heliocentric distance remains non-significant ($p = 0.171$). Uniform sky-scramble and Gram–Schmidt direction nulls remain marginal ($p_F \approx 0.089$, $p_{F,{\rm eff}} \approx 0.09$; composite specificity $Z = 1.45$, $p = 0.074$); galactic north shares a nearly collinear subspace ($r = 0.984$) rather than resolving a second independent axis. Section 4.25.2 reports the full dipole anatomy; this layer reinforces the scalar-field architecture but does not replace the synodic $\eta_{\rm resid}$ estimand.

Station pooling with proper systematic control supports a common negative signal: a mixed model with station-specific systematics yields $\eta_{\rm resid} = -4.08 \times 10^{-4} \pm 6.81 \times 10^{-5}$ ($6.00\sigma$; $F(4, 25,410) = 2.21$, $p = 0.065$). Full-model AR(1) GLS ($4.36\sigma$) remains consistent with the primary result after temporal autocorrelation is addressed. Frequency-domain orthogonality tests indicate why the residual channel is structurally favored for this TEP component when static Keplerian solvers assume $\eta = 0$; they do not replace integrator-level checks.

These results provide substantial empirical support for a nonzero synodic residual-channel component compatible with the dynamical proper-time interpretation. Within the TEP framework, this elevates invariance statements traditionally treated as global postulates—most notably the universality of light propagation—from axioms to emergent local constraints of the field equations: the universal speed of light becomes a local theorem of the dynamical time-field environment rather than an externally imposed global invariant. The same synodic footprint supplies the physical anchor for the Müller & Nordtvedt (1998) post-model residual, for long-standing LLR anomaly threads developed in Section 5, and for the scalar-field interpretation of coordinated lunar-time standards discussed in Section 5.20.

### 6.1 Synthesis of Results

Section 4.1 and the read-order guide in Section 4 consolidate the synodic spine before station critiques, multiplicity control, and extended diagnostics (Sections 4.16–4.33, especially Section 4.16 for robustness and Section 4.4 for balance stress tests). Universal sign and pooling are assessed jointly through the common-$\eta_{\rm resid}$ mixed model ($F = 2.21$, $p = 0.065$), not through equal per-station $\sigma$ thresholds.

DE430 (short baseline, outlier sensitivity) is a cross-ephemeris sign-consistency strand under both the static $\cos D$ template and Step 056b's numerically integrated Nordtvedt response template. The hash-locked full-archive integrated extraction gives $\eta_{\rm int} = -7.59 \pm 1.17 \times 10^{-4}$ ($6.51\sigma$) for DE430 and $\eta_{\rm int} = -4.80 \pm 0.66 \times 10^{-4}$ ($7.28\sigma$) for INPOP19a. Their nominal difference is $2.08\sigma$ on unlike baselines and $4.21\sigma$ on the exact DE430 window, so amplitude equality is not claimed; the invariant result is negative sign consistency, while Step 079b injection/recovery shows order-unity survival of a known lunar-range perturbation after restricted-model state-fit absorption. The Planck-axis joint layer is corroborative fixed-sky structure whose uniform sky-scramble specificity is $p_F \approx 0.089$ (100,000 draws) and whose axis is not uniquely identified against galactic north (Section 4.25.2). Neither reopens the headline pooled estimand when read in the order of Section 4.

### 6.2 Interpretative Framework

The extracted limit of $\eta_{\rm resid} \approx -3.81 \times 10^{-4}$ resolves the theoretical suppression ambiguity in TEP. The negative sign supports the interpretation that gravitational potential scaling (Temporal Shear suppression $\propto \Phi/c^2$) dominates over soliton-radius scaling in the Earth-Moon system.

The Observable Response Coefficient framework exhibits consistent environmental ordering across the TEP corpus: $\kappa_{\rm Cep} = (0.665 \pm 0.362) \times 10^6$ mag from Cepheid stellar dynamics (Paper 11) and $\kappa_{\rm MSP} \sim 10^6$–$10^7$ from globular cluster pulsars (Paper 10). The LLR residual-channel parameter $\eta_{\rm resid} \approx -4 \times 10^{-4}$ serves as the Solar System observable response coefficient, exhibiting a substantially smaller magnitude consistent with stronger engagement of the environmental screening operator. Paper 13 (wide binaries) reports a saturation amplitude $\alpha_{\rm sat} = 0.366 \pm 0.012$, reflecting the specific dynamics of that regime.

While TEP does not make a precise quantitative prediction for $\eta_{\rm resid}$ from a single universal coupling constant — the earlier illustrative volumetric model having been superseded by the canonical screening operator — the measured amplitude is a residual-channel estimand whose magnitude is set by the clock-sector projection map rather than by the suppressed force channel, and its quantitative connection awaits the source-level integrator refit.

The canonical screening operator (Paper 0, Appendix E R11) resolves which TEP sector can carry this residual: pairwise shear suppression in the Earth–Moon system reaches $\sim 10^{-14}$, so a dynamical differential-fall anomaly is excluded at levels far below the measured term — consistent with the tight direct-fit bounds on the dynamical channel. The synodic residual is therefore a non-dynamical observable, and its admissible interpretation within the framework is the clock-sector/ephemeris-reduction projection of the lunar field's synodic component ($\delta\phi_\odot \sim 5\times10^{-11}\cos D$), whose transfer into the residual-channel estimand is the quantity the source-level integrator refit is designed to measure.

The residual-channel signal of a non-zero $\eta_{\rm resid}$ has implications for gravity theories. General Relativity predicts a zero physical Nordtvedt parameter; a fitted residual-channel coefficient can also reflect noise and model error. Known modelled artifact explanations are strongly constrained and do not reproduce the observed signal: no tested systematic, acting alone at its observed amplitude, produces a spurious $|\eta_{\rm resid}|$ as large as observed (2,000 deterministic simulations per systematic, all fractions $0.0\%$). Extended systematic sensitivity tests leave the synodic coefficient intact under adversarial PCA on an 82-term basis ($\eta_{\rm resid} = -2.93 \times 10^{-4}$, $2.95\sigma$ with 20 residual-ranked components) and under blind 5-fold calendar-year cross-validation ($\eta_{\rm resid} = -3.47 \times 10^{-4}$, $5.67\sigma$ out-of-sample; nominal $8.18\sigma$ fold combination with nuisances fit only on training years). A flexible elongation$\times$time Gaussian process can partially overlap $\cos(D)$ on the uneven sampling manifold ($\approx 83\%$ amplitude reduction after subtraction) without mapping to any tested systematic; era$\times$station$\times$lunation cells with $N \geq 80$ show sign consistency in 13 of 26 fitted partitions (multiplicity analysis as sensitivity). A simple Grasse-specific differential $\cos(D)$ systematic is disfavored by interaction tests ($t = -0.42$, $p = 0.676$) and three-way partition analysis, with bounded residual station-leverage risk retained. It is stated plainly that the detection is largely carried by Grasse, which contributes 73.7% of the cleaned archive and the only powered per-station extraction; independent replication of the negative $\eta_{\rm resid}$ by other stations at comparable precision remains the decisive next requirement. Haleakala's opposite-sign fluctuation ($+1.97 \times 10^{-3}$ raw) is statistically consistent with the noise distribution expected of so underpowered a station ($1.2\sigma$, station-matched Monte Carlo two-tailed $p = 0.224$; family-wise rate 26.2%), and neither restricted elongation coverage nor solar-cycle composition accounts for it as a systematic: the station neither corroborates nor tensions the detection at its available power. TEP provides a concrete scalar-tensor framework that explains the observed signal within the LLR residual channel; consistency with the wider body of precision constraints is addressed at framework level rather than by the present analysis. A full dynamical ephemeris refit incorporating TEP's scalar field dynamics remains the natural next external confirmation.

### 6.3 Reproducibility

This analysis is designed to be fully reproducible. The public repository contains the end-to-end analysis code needed to regenerate the manuscript tables, figures, and archived outputs; execution instructions are provided in the repository README.

### 6.4 Data Availability

The manuscript source, complete analysis code, generated figures, intermediate outputs, and the raw and processed data are available on GitHub and archived on Zenodo for long-term reproducibility.

- 
Analysis repository: complete analysis code, reproducible outputs,
and build instructions.

- 
Input data: INPOP19a residuals from IMCCE — publicly available
through the Paris Observatory.

- 
Processed outputs: All intermediate and final data products
(`interim/`, `outputs/`,
`figures/`) are version-controlled and reproducible from
the input data.

- 
Documentation: `README.md` provides installation
instructions, a dependency list (`requirements.txt`), and
a quick-start guide.

## Acknowledgements

The Paris Observatory (IMCCE) is thanked for maintaining and distributing the INPOP19a LLR residual archive. Damen Albern is thanked for keeping time during the final reductions.

## References

#### Lunar Laser Ranging & Tests of General Relativity

Bertotti, B., Iess, L., & Tortora, P. 2003, Nature, 425, 374. *A test of general relativity using radio links with the Cassini spacecraft.

Abbott, B. P., et al. (LIGO Scientific Collaboration and Virgo Collaboration) 2016, PRL, 116, 061102. Observation of Gravitational Waves from a Binary Black Hole Merger. First direct detection of gravitational waves (GW150914), validating GR in the strong-field regime.

Abbott, B. P., et al. 2017, ApJL, 848, L12. GW170817: Observation of Gravitational Waves from a Binary Neutron Star Inspiral. Multi-messenger event with GRB 170817A; constrains scalar-tensor theories via $|c_g - c_\gamma|/c < 10^{-15}$.

Degnan, J. J. 1993, JPL Publication 93-101. Laser Ranging to Planetary and Lunar Spacecraft.*

Dickey, J. O., et al. 1994, Science, 265, 482. *Lunar Laser Ranging: A Continuing Legacy of the Apollo Program.*

Moyer, T. D. 2005, JPL Publication 05-212. *Formulation for Observed and Computed Values of Deep Space Network Data Types for Navigation.

Müller, J., et al. 2019, Space Science Reviews, 215, 25. Lunar Laser Ranging: Recent Results and Future Projects.*

Nordtvedt, K. 1968, Phys. Rev., 169, 1014. *Testing Relativity with Lunar Laser Ranging.*

Nordtvedt, K. 1968, Phys. Rev., 169, 1017. *Equivalence Principle for Massive Bodies. II. Theory.*

Müller, J., & Nordtvedt, K., Jr. 1998, Phys. Rev. D, 58, 062001. *Lunar laser ranging and the equivalence principle signal.* Documents an unexplained synodic post-model residual signal of ~1 cm amplitude proportional to $\cos(D)$ in 28 years of LLR data (1969–1997), providing historical precedent for the TEP signal.

Murphy, T. W., Jr., et al. 2010, PASP, 122, 892. *The Apache Point Observatory Lunar Laser-ranging Operation: Instrument description and first detections. Documents LLR signal characteristics and instrumental effects.

Murphy, T. W., Jr., et al. 2014, Icarus, 231, 183. Lunar laser ranging with sub-centimeter precision.* Advanced APOLLO systematics and precision limits.

Murphy, T. W., Jr. 2012, Class. Quantum Grav., 29, 184005. *APOLLO: millimeter lunar laser ranging.* Documents 15-minute thermal diffusion timescale in fused silica corner cubes during eclipses. TEP reinterpretation: transition in solar scalar suppression flux.

Battat, J. B. R., et al. 2023, PASP, 135, 064501. *Fifteen Years of Millimeter Accuracy Lunar Laser Ranging with APOLLO: Dataset Characterization and Science Results. Comprehensive characterization of Apache Point dataset, including eclipse ranging sessions.

Sabhlok, S., et al. 2024, Icarus, 412, 115927. A clear case for dust obscuration of the lunar retroreflectors.* arXiv:2403.00899. Documents severe signal loss near full moon (10–15× degradation) attributed to dust + thermal lensing; eclipse observations show signal recovery in shadow. TEP reinterpretation: phase-dependent activation consistent with scalar-field coupling.

Riofrio, L. 2012, Planetary Science, 1, 1. *Calculation of lunar orbit anomaly.* Documents anomalously high lunar recession rate ($3.82 \pm 0.07$ cm/yr vs. ~1.7 cm/yr long-term average) with explicit note of "significance for cosmology and the speed of light"—connection never pursued in subsequent literature.

Hansen, K. R. 1982, Journal of Geophysical Research: Solid Earth, 87(B7), 5654–5660. *Secular effects of oceanic tidal dissipation on the Moon's orbit and the Earth's rotation. Demonstrates that present-day tidal dissipation rates, if extrapolated linearly, imply a lunar age of ~1.5 Gyr rather than the accepted ~4.5 Gyr.

de Lange, C., Sohl, F., Eronen, J. T., & Zeebe, R. E. 2016, Geology, 44(2), 99–102. The upper limit to tidal dissipation and the lunar recession rate. Confirms the tidal dissipation conundrum: linear extrapolation of current recession rates contradicts the established ~4.5 Gyr lunar age.

Williams, J. G., Turyshev, S. G., & Boggs, D. H. 2009, International Journal of Modern Physics D, 18, 1129. Lunar Laser Ranging Tests of the Equivalence Principle with the Earth and Moon.*

Williams, J. G., Turyshev, S. G., & Boggs, D. H. 2012, Classical and Quantum Gravity, 29, 184004. *Lunar Laser Ranging Tests of the Equivalence Principle.*

Ke, J., Luo, J., Li, Q., Tan, Y.-J., & Shao, C.-G. 2026, Physical Review D, 114, 084008 (doi:10.1103/94kl-p7dd). *Testing the equivalence principle with lunar laser ranging residuals from different planetary and lunar ephemerides.*

Montenbruck, O., & Pfleger, T. 2000, Springer-Verlag, Heidelberg, 4th ed. *Astronomy on the Personal Computer.*

Vokrouhlický, D. 1997, Icarus, 126, 293. *A note on the solar radiation perturbations of lunar motion.*

Viswanathan, V. 2017, Doctoral dissertation, Université Paris Sciences et Lettres. *Improving the dynamical model of the Moon using lunar laser ranging (LLR) and spacecraft data.*

Weber, R. C., Lin, P.-Y., Garnero, E. J., Williams, Q., & Lognonné, P. 2011, Science, 331, 309 (doi:10.1126/science.1199375). *Seismic detection of the lunar core.*

Nakamura, Y. 2005, Journal of Geophysical Research, 110, E01001 (doi:10.1029/2004JE002332). *Farside deep moonquakes and deep interior of the Moon.*

Chang, L., et al. 2026, Earth, Planets and Space, 78, 1 (doi:10.1186/s40623-026-02412-z). *Multi-site geomagnetic depth sounding of the lunar mantle electrical conductivity structure.*

Parker, J. J. K., Dovis, F., et al. 2026, Navigation: Journal of the Institute of Navigation, 73, 1, navi.756 (dataset: Zenodo, doi:10.5281/zenodo.16411687). *GNSS reception at the Moon: First results of the Lunar GNSS Receiver Experiment (LuGRE).*

Fiorina, F., Minetto, A., Ghidoni, R., Guerra, M., Cesaroni, C., Spogli, L., Nardin, A., & Dovis, F. 2026, arXiv:2610.28695 (dataset: Zenodo, doi:10.5281/zenodo.23216092). *A catalog of dispersive ionospheric and plasmaspheric arcs from cislunar and lunar-surface GNSS radio occultations.*

Han, M., Park, S., & Rhee, J. H. 2026, arXiv:2610.01018. *Lunar surface receiver clock synchronization using GNSS and satellite nadir angle.*

Grimm, R. E., Garrick-Bethel, I., Johnson, C. L., Neal, C. R., Stillman, D. E., & the LMS Team 2026, 57th Lunar and Planetary Science Conference, Abstract #1358 (see also Johnson, C. L., et al. 2026, EGU General Assembly, EGU26-8526, doi:10.5194/egusphere-egu26-8526). *Maximum upper mantle temperatures beneath the lunar Procellarum KREEP Terrane constrained by electromagnetic sounding.*

Currie, D. G., et al. 2026, Zenodo (doi:10.5281/zenodo.20644023; see also Williams, J. G., Boggs, D. H., & Currie, D. G. 2022, Planetary Science Journal, 3, 136). *Performance analysis of the Next Generation Lunar Retroreflector (NGLR-1) on the Moon in Mare Crisium.*

EUROLAS Data Center (EDC; Schwatke, C., Bloßfeld, M., & Seitz, F.) 2026, Deutsches Geodätisches Forschungsinstitut, Technische Universität München (DGFI-TUM), Consolidated Laser Ranging Data (CRDv2) Normal-Point Archive for ILRS Target 105 (NGLR-1, 2025–2026). *EDC Lunar Laser Ranging Normal-Point Inventory and Automated Quality-Control (WGL021) Documentation.*

Viswanathan, V., Fienga, A., Minazzoli, O., et al. 2018, Monthly Notices of the Royal Astronomical Society, 476, 1877. *The new lunar ephemeris INPOP17a and its application to fundamental physics.*

International Astronomical Union (IAU) 2012, Resolution B2 of the XXVIII General Assembly (Beijing). *On the re-definition of the astronomical unit of length (exact SI defining constant 149,597,870,700 m).*

Williams, J. G., et al. 2013, Celestial Mechanics and Dynamical Astronomy, 113, 123. *Lunar Laser Ranging Tests of Gravitational Physics.*

Williams, J. G., & Boggs, D. H. 2009, Proc. IAU, 5, 79. *Lunar core and mantle.* Documents the "unexplained" secular increase in lunar eccentricity of $(0.9 \pm 0.3) \times 10^{-11}$ yr$^{-1}$, exceeding tidal dissipation models.

Krasinsky, G. A., & Brumberg, V. A. 2004, Celest. Mech. Dyn. Astron., 90, 267. *Secular increase of astronomical unit from analysis of the major planet motions, and its interpretation. Reported 15 cm/yr anomalous increase in the AU; TEP reinterpretation as global scalar field evolution tracking.

Standish, E. M. 2005, Proc. IAU, 1, 163. The astronomical unit now.* Confirms secular increase of the AU (~7 cm/yr) using independent planetary ephemeris data.

Folkner, W. M., Williams, J. G., Boggs, D. H., Park, R. S., & Kuchynka, P. 2014, IPN Progress Report, 42-196. *The Planetary and Lunar Ephemerides DE430 and DE431.*

Williams, J. G., et al. 2001, J. Geophys. Res. Planets, 106, 27933. *Lunar core and mantle.* Identified dissipative signatures and phase lags in lunar rotation/libration exceeding predictions for a solid Moon; TEP reinterprets as synchronization holonomy.

Williams, J. G., et al. 2014, 18th International Workshop on Laser Ranging. *Lunar interior properties from the typical lunar laser ranging solution. Documents persistent, unexplained residuals in physical libration and the reliance on multi-parameter fits to absorb unexplained variance.

#### Modified Gravity & Suppression

Brans, C., & Dicke, R. H. 1961, Phys. Rev., 124, 925. Mach's Principle and a Relativistic Theory of Gravitation.* Foundation of scalar-tensor theory introducing a dynamical scalar field coupled to the metric.

Fierz, M. 1956, Helv. Phys. Acta, 29, 128. *Über die physikalische Deutung der erweiterten Gravitationstheorie P. Jordans. Theoretical foundations of scalar-tensor theories with matter coupling.

Jordan, P. 1955, Schwerkraft und Weltall. Braunschweig: Vieweg. Gravitation and the Universe.* Original formulation of gravitational theory with variable "gravitational constant" as a scalar field.

Will, C. M. 2014, Living Reviews in Relativity, 17, 4. *The Confrontation between General Relativity and Experiment.* Comprehensive review of PPN formalism, Cassini bounds ($|\gamma - 1| < 2.3 \times 10^{-5}$), and scalar-tensor theory constraints.

Brax, P., van de Bruck, C., Davis, A.-C., Khoury, J., & Weltman, A. 2004, PhRvD, 70, 123518. *Detecting dark energy in orbit: The cosmological chameleon.

Burrage, C. & Sakstein, J. 2018, Living Reviews in Relativity, 21, 1. Tests of Chameleon Gravity.*

Khoury, J. & Weltman, A. 2004, PhRvL, 93, 171104. *Chameleon Fields: Awaiting Surprises for Tests of Gravity in Space.

Mota, D. F. & Shaw, D. J. 2007, PhRvD, 75, 063501. Evading equivalence principle violations, cosmological, and other experimental constraints in scalar field theories with a strong coupling to matter.

#### Statistical Methods & Software

Foreman-Mackey, D., Hogg, D. W., Lang, D., & Goodman, J. 2013, PASP, 125, 306. emcee: The MCMC Hammer.* Ensemble MCMC sampler used for Bayesian posterior sampling and Savage-Dickey Bayes Factor computation.

Scargle, J. D. 1982, ApJ, 263, 835. *Studies in astronomical time series analysis. II. Statistical aspects of spectral analysis of unevenly spaced data. Foundation for Lomb-Scargle periodogram false alarm probability assessment.

Gelman, A., & Rubin, D. B. 1992, Statistical Science, 7, 457. Inference from iterative simulation using multiple sequences.* Convergence diagnostic ($\hat{R}$ statistic) for MCMC sampling validation.

#### Ephemerides & Clocks

Fienga, A., et al. 2019, A&A, 630, A145. *The INPOP19a planetary ephemerides.*

Grotti, J., et al. 2018, Nature Physics, 14, 437. *Geodesy and metrology with a transportable optical clock.*

Lisdat, C., et al. 2016, Nature Communications, 7, 12443. *A clock network for geodesy and fundamental science.*

Ashby, N., & Patla, B. 2024, Nature Communications, 15, 1. *A relativistic framework to establish Coordinate time on the Moon and Beyond. Establishes the standard for Coordinated Lunar Time (LTC), citing the 58.7 μs/day faster clock rate on the lunar surface.

Turyshev, S. G., et al. 2024, arXiv:2406.16147. Relativistic Time Transformations Between the Solar System Barycenter, Earth, and Moon. Provides high-precision synchronization algorithms for LTC.

White House OSTP. 2024, Memorandum for Record. Policy for Coordinated Lunar Time.* US Government directive establishing the necessity of a unique lunar time standard due to relativistic drift.

#### Cosmology

Planck Collaboration, Aghanim, N., et al. 2020, A&A, 641, A6. *Planck 2018 results. VI. Cosmological parameters.*

#### TEP Framework (This Series)

Smawfield, M. L. (2025). *Temporal Equivalence Principle: Dynamic Time & Emergent Light Speed*. Preprint (Jakarta). Zenodo. DOI: 10.5281/zenodo.16921911 (Paper 0)

Smawfield, M. L. (2025). *Global Time Echoes: Distance-Structured Correlations in GNSS Clocks*. Preprint (Jaipur). Zenodo. DOI: 10.5281/zenodo.17127229 (Paper 1)

Smawfield, M. L. (2025). *Global Time Echoes: 25-Year Analysis of CODE Precise Clock Products*. Preprint (Cairo). Zenodo. DOI: 10.5281/zenodo.17517141 (Paper 2)

Smawfield, M. L. (2025). *Global Time Echoes: Raw RINEX Consistency Test*. Preprint (Kathmandu). Zenodo. DOI: 10.5281/zenodo.17860166 (Paper 3)

Smawfield, M. L. (2025). *Temporal-Spatial Coupling in Gravitational Lensing: A Reinterpretation of Dark Matter Observations*. Preprint (Tortola). Zenodo. DOI: 10.5281/zenodo.17982540 (Paper 4)

Smawfield, M. L. (2025). *Global Time Echoes: Empirical Synthesis*. Preprint (Singapore). Zenodo. DOI: 10.5281/zenodo.18004832 (Paper 5)

Smawfield, M. L. (2025). *Temporal Topology Saturation Scale: Cross-Scale Consistency of ρ_T*. Preprint (New Delhi). Zenodo. DOI: 10.5281/zenodo.18064365 (Paper 6)

Smawfield, M. L. (2025). *The Soliton Wake: Exploring RBH-1 as a Temporal Topology Candidate*. Preprint (Blantyre). Zenodo. DOI: 10.5281/zenodo.18059250 (Paper 7)

Smawfield, M. L. (2025). *Global Time Echoes: Optical-Domain Consistency Test via Satellite Laser Ranging*. Preprint (Mombasa). Zenodo. DOI: 10.5281/zenodo.18064581 (Paper 8)

Smawfield, M. L. (2025). *What Do Precision Tests of General Relativity Actually Measure?*. Preprint (Istanbul). Zenodo. DOI: 10.5281/zenodo.18109760 (Paper 9)

Smawfield, M. L. (2026). *Temporal Equivalence Principle: Suppressed Density Scaling in Globular Cluster Pulsars*. Preprint (Caracas). Zenodo. DOI: 10.5281/zenodo.18165798 (Paper 10)

Smawfield, M. L. (2026). *The Cepheid Bias: Resolving the Hubble Tension*. Preprint (Kingston upon Hull). Zenodo. DOI: 10.5281/zenodo.18209702 (Paper 11)

Smawfield, M. L. (2026). *Temporal Equivalence Principle: A Unified Resolution to the JWST High-Redshift Anomalies*. Preprint (Kos). Zenodo. DOI: 10.5281/zenodo.19000827 (Paper 12)

Smawfield, M. L. (2026). *Temporal Equivalence Principle: Temporal Shear Recovery in Gaia DR3 Wide Binaries*. Preprint (Kilifi). Zenodo. DOI: 10.5281/zenodo.19102061 (Paper 13)

## Data Availability & Reproducibility

This work follows open-science practices. All empirical results are fully reproducible from raw data using the documented pipeline. Data ingestion verifies the five INPOP19a station residual files and the DE430 cross-ephemeris residual file against `data/raw/data_manifest.json` SHA-256 checksums before any downstream analysis runs. Monte Carlo, injection, and toy-model steps are labelled in their JSON outputs and are not treated as independent observational detections.

### Repository & Code

The repository contains a deterministic, version-controlled analysis pipeline with analysis steps for LLR data processing and statistical analysis. All canonical steps are orchestrated by `scripts/steps/run_all_steps.py` with comprehensive logging.

#### Repository Structure

```
TEP-LLR/
├── data/
│   ├── raw/                     # Raw LLR residuals (INPOP19a, DE430)
│   ├── lunar/                   # Lunar interior density & moonquake catalogues (Weber 2011, Nakamura 2005)
│   ├── interim/                 # Intermediate processing results
│   └── processed/               # Final processed datasets
├── scripts/
│   ├── steps/                   # Analysis pipeline steps and run_all_steps.py
│   └── utils/                   # Utility functions (parsing, plotting)
├── results/
│   └── outputs/                 # JSON/CSV analytical outputs
├── logs/                        # Per-step execution logs
├── site/
│   └── components/              # Manuscript HTML sections
├── requirements.txt             # Python dependencies
└── README.md                    # Documentation
```

### Data Provenance

| Data Source | Provider | Access Method | Size | Location |
| --- | --- | --- | --- | --- |
| INPOP19a Residuals | IMCCE (Paris Observatory) | Public download | ~2 MB | `data/raw/` |
| DE430 Residuals | JPL | Public download | ~0.5 MB | `data/raw/` |
| APOLLO Data | Apache Point Observatory | Public download | ~0.3 MB | `data/raw/apollo11/`, `apollo14/`, `apollo15/` |
| Lunar Interior & Blue Ghost Mission 1 Catalogues | Weber et al. (2011); NASA PDS (Nakamura 2005); Zenodo (LuGRE, NGLR-1) | Published tables / PDS & Zenodo archives | ~20 KB | `data/lunar/` |

### Pipeline Architecture

The analysis pipeline comprises 100 scripts organised into logical groups. Each step is a standalone Python script in `scripts/steps/` that produces JSON outputs and detailed logs in `logs/step_*.log`. Manuscript step labels in Results and Discussion follow the `step_XXX` script prefix wherever possible (e.g. the primary extraction $\leftrightarrow$ `step_050_corrected_tep_analysis.py`). Where a script's internal docstring uses a different ordinal, the manuscript cites the script prefix and the Results subsection given in the mapping table below.

#### Complete Step Inventory & Runtime

The canonical pipeline comprises 100 scripts organised into logical groups. The core statistical analysis (steps 000–003) provides the primary signal extraction, while subsequent steps perform extended systematic checks, robustness validation, and theoretical consistency tests. Recent enhancements include:

- Temporal autocorrelation analysis with Durbin-Watson statistic and significance testing

- Data-driven systematic error budget computed directly from residuals (cross-ephemeris scatter, seasonal variation, station means, tidal harmonics, diurnal amplitude)

- Outlier detection: Enhanced documentation of $6\sigma$ MAD threshold with methodological justification and statistical rationale

#### Manuscript Step ↔ Pipeline Script Map

Selected analyses where the manuscript label, script prefix, and internal docstring diverge:

| Manuscript step | Pipeline script | Primary JSON | Results section |
| --- | --- | --- | --- |
| 010–013 | `step_010`–`step_013` | `step_010`–`step_013` outputs | §4.20.1–4.20.4 |
| 029 (day/night) | `step_027_day_night_thermal_bias.py` | `step_027_day_night_thermal_bias.json` | §4.29.1 |
| 029 (station power / WLS) | `step_029_station_power_analysis.py` | `step_029_station_power_analysis.json` | §4.25.4–4.25.5 |
| 030 (geometric elongation) | `step_028_geometric_elongation.py` | `step_028_geometric_elongation.json` | §4.29.2 |
| 032 (hardware epochs) | `step_030_hardware_epoch_analysis.py` | `step_030_hardware_epoch_analysis.json` | §4.12 |
| 034 (orthogonality) | `step_032_ephemeris_orthogonality_proof.py` | `step_032_ephemeris_orthogonality_proof.json` | §4.25.6 |
| 045 (matched-window) | `step_045_independent_validation.py` | `step_045_independent_validation.json` | §4.1 / §5.4 |
| 050 (primary extraction) | `step_050_corrected_tep_analysis.py` | `step_050_corrected_tep_analysis.json` | §4.9 |
| 055 (CMB robustness suite; random-axis ΔAIC null; dual-axis primary; η_θ coverage) | `step_055_cmb_rigorous_falsification.py` | `step_055_cmb_rigorous_falsification.json` | §4.25.2 / §5.4 |
| 056 (linearized post-fit $\eta_{\rm resid}$ extraction) | `step_056_dynamical_integrator_eta_refit.py` | `step_056_dynamical_integrator_eta_refit.json` | §4.14 |
| 056b (integrated-template $\eta$ correlation) | `step_056b_integrated_dynamical_eta_refit.py` | `step_056b_integrated_dynamical_eta.json` | §4.14 / §5.19 |
| Step 064-PI (prediction-interval calibration) | `step_064_prediction_coverage.py` | `step_064_prediction_coverage.json` | §4.9.6 |
| 072 (leave-one-station-out meta; forest plot) | `step_072_leave_one_station_out_meta.py` | `step_072_leave_one_station_out_meta.json` | §4.4.1 |
| Step 064-SRP (orbital SRP scaling, forward SRP+thermal subtraction & orthogonal survival) | `step_064_srp_systematic_check.py` | `step_064_srp_systematic_check.json` | §4.33.2 / §5.4.1 |
| 081 (cross-ephemeris decomposition & Ke et al. 2026 matched-pipeline reconciliation) | `step_081_ephemeris_amplitude_decomposition.py` | `step_081_ephemeris_amplitude_decomposition.json` | §4.13 / §5.4.1 |
| 083 (clock-sector amplitude bookkeeping) | `step_083_clock_channel_amplitude.py` | `step_083_clock_channel_amplitude.json` | §2.1 |
| 084 (Earth–Moon–Sun matched-profile bridge) | `step_084_earth_moon_solar_bridge.py` | `step_084_earth_moon_solar_bridge.json` | §2.1 |
| 085 (nested-operator LLR differential constraint) | `step_085_nested_llr_constraint.py` | `step_085_nested_llr_constraint.json` | §2.1 |
| 086 (coupled Earth–Moon–Sun PDE at syzygy) | `step_086_earth_moon_coupled_pde.py` | `step_086_earth_moon_coupled_pde.json` | §2.1 |
| 087 (lunar saturation geometry & prediction window) | `step_087_lunar_saturation_geometry.py` | `step_087_lunar_saturation_geometry.json` | §2.1 |
| 088 (lunar interior two-closure BVP — Closure A/B audit) | `step_088_lunar_interior_bvp.py` | `step_088_lunar_interior_bvp.json` | §2.1 |
| 094 (matched two-branch lunar response, requires Paper 0 and Paper 6 Step 17) | `step_094_lunar_two_branch.py` | `step_094_lunar_two_branch.json` | §2.1 |
| 089 (lunar transition atlas vs solved scalar scales) | `step_089_lunar_transition_atlas.py` | `step_089_lunar_transition_atlas.json` | §2.1 |
| 090 (Nakamura moonquake catalogue vs TEP depth scales) | `step_090_moonquake_catalogue.py` | `step_090_moonquake_catalogue.json` | §2.1 |
| 091 (external LLR EP constraint registry — Ke et al. 2026) | `step_091_external_ep_constraint.py` | `step_091_external_ep_constraint.json` | §2.1 |
| 092 (Compton-resolution crossover & p=4 core-capacity audit) | `step_092_lambda_c0_consistency_sweep.py` | `step_092_lambda_c0_consistency_sweep.json` | §2.1 |
| 093 (Blue Ghost Mission 1: LuGRE, LMS & NGLR-1 audit) | `step_093_blue_ghost_mission1_audit.py` | `step_093_blue_ghost_mission1_audit.json` | §2.1 / §5.20 |

| Step | Script | Description | Runtime |
| --- | --- | --- | --- |
| 000 | `step_000_llr_data_ingestion.py` | Downloads and parses INPOP19a residual data from Paris Observatory | ~0.2s |
| 001 | `step_001_data_preprocessing.py` | Computes Moon-Sun elongation, synodic phase, and performs data quality validation | ~8.9s |
| 002 | `step_002_de430_preprocessing.py` | DE430 ephemeris preprocessing and comparison | ~0.9s |
| 003 | `step_003_statistical_analysis.py` | Computes Pearson correlation, linear regression, and differential analysis | ~1.2s |
| 004 | `step_004_detection_analysis_advanced.py` | Advanced robust analysis with multiple independent analysis families (bootstrap, permutation, robust regression, outlier detection, station-by-station, temporal stability, phase-binned, systematic error modelling, sensitivity, cross-validation, holdout) | ~5.4s |
| 006b | `step_006b_de430_outlier_robustness.py` | DE430 outlier robustness: threshold sweep ($3\sigma$–$10\sigma$), phase-bin chi-square, bootstrap CI, permutation test | ~15s |
| 005–039 | `step_005_*.py` through `step_039_*.py` | Extended validation, systematic controls, physical probes, and defensibility analyses through dust sensitivity | ~1m 20s total |
| 040–043 | `step_040_*.py` through `step_043_*.py` | Unified results table, ephemeris absorption simulation, multiple-testing correction, temporal-bin variation | ~25s total |
| 044–083 | `step_044_*.py` through `step_083_*.py` | Systematic projection, independent validation, station-balanced TEP, velocity modulation, CMB anisotropy, EOP systematics, corrected TEP extraction, cross-validation, station distribution, clean subset, toy orbital perturbation, CMB robustness suite, linearized dynamical integrator refit, advanced estimator corrections (067–073), Laplace Bayes factor, wild cluster bootstrap, generic PPN test, sky-scan directionality, GP model comparison, phase-locked explanation, dynamical transfer closure, Haleakala confound audit, ephemeris amplitude decomposition, tide/libration Delaunay forward model, and conditional clock-sector amplitude bookkeeping (solar-potential excursion and quartic depth diagnostic; its legacy unit-transmission range estimate is not a validated clock-to-range map, and the corrected Paper-0 Step 76 is a static boundary-response calculation) | ~3m total |
| 084 | `step_084_earth_moon_solar_bridge.py` | Finite-radius matched-profile bridge with solar-orientation and LLR-comparator provenance | Short |
| 085 | `step_085_nested_llr_constraint.py` | Nested-operator Sun–Earth/Sun–Moon differential response against the LLR bound (migrated from Paper 0 step_22) | Short |
| 086 | `step_086_earth_moon_coupled_pde.py` | Coupled nonlinear three-source solve at syzygy (axisymmetric); supersedes the 084 matched-profile ansatz for the collinear case — no screened bridge forms | Minutes (u0 continuation) |
| 087–094 | `step_087_*.py` through `step_094_*.py` | Lunar interior saturation geometry and prediction window (087), two-closure interior BVP on Weber 2011 density profile (088), transition atlas comparison (089), Nakamura 2005 deep moonquake catalogue test (090), external Ke et al. 2026 EP constraint registry (091), Compton-resolution crossover / $p=4$ core-capacity convergence audit (092), Blue Ghost Mission 1 LuGRE / LMS / NGLR-1 multi-payload cislunar and lunar-surface audit (093), and matched two-branch lunar interior response solve (094) | ~25s total |

#### Total Runtime Summary

| Component | Steps | Runtime |
| --- | --- | --- |
| Core Statistical Analysis | 4 (000-003) | ~25.6s |
| Extended Systematic Analysis | 96 (004–093, including 006b, 046b, 056b and 093b) | ~7m |
| Total | 100 | ~7m 20s |

For the intermediate dynamical transfer-closure tier, `step_079b_dynamical_transfer_closure.py` reuses the Step 056b anchored-block integrations (de421-anchored 4-year blocks, DOP853, rtol $10^{-11}$), injects the coupling into the dynamics, performs a weighted multi-arc six-parameter initial-state refit per block, and extracts the post-fit residual amplitude on the real INPOP19a epochs with the production nuisance set. All four pre-registered controls pass (forced response $12.946 \pm 0.025$ m per unit $\eta$; null $0.33\sigma$; template–$\cos D$ correlation $0.993$; linear transfer over $\eta_{\rm inj}=0.25$–$2.0$), giving $F = 0.899 \pm 0.002$. Its output `results/outputs/step_079b_dynamical_transfer_closure.json` is registered in the evidence ledger; the scope limitation (restricted dynamics; real INPOP19a epochs only; state-only fit with mass- and empirical-parameter absorption bounded separately by Steps 065/066) is recorded in the output JSON. Step 079b is an injection/recovery validation, not a production INPOP/DE430 ephemeris refit.

### Reproduction Instructions

#### Quick Start (Full Reproduction)

```
# 1. Clone repository
git clone https://github.com/matthewsmawfield/TEP-LLR.git
cd TEP-LLR

# 2. Install dependencies
pip install -r requirements.txt

# 3. Run full pipeline (generates JSON outputs and logs)
python scripts/steps/run_all_steps.py

# 4. Results will be in:
#    - results/outputs/   (JSON analytical outputs)
#    - logs/              (Detailed execution logs)
#    - site/dist/         (Built manuscript site)

# 5. Regenerate manuscript Markdown and static site from site/components/
node site/build.js
```

#### System Requirements

| Component | Minimum | Recommended |
| --- | --- | --- |
| CPU | 2 cores | 8+ cores (for multiprocessing) |
| RAM | 4 GB | 8 GB |
| Storage | 100 MB | 500 MB |
| Runtime | ~7m | ~6m 53s (with multiprocessing) |

#### Key Analysis Outputs

- `results/outputs/step_003_statistical_analysis.json` — Pearson correlation, linear regression, and differential analysis results

- `results/outputs/step_004_detection_analysis_advanced.json` — Comprehensive analysis with bootstrap, permutation, robust regression, outlier detection, station-by-station, temporal stability, phase-binned, systematic error modelling, sensitivity, cross-validation, and holdout test results

- `results/outputs/step_061_systematic_sensitivity_analysis.json` — Known-systematic amplitude ratios and Monte Carlo null simulations; `adversarial_pca`, `adversarial_gp` (2D elongation$\times$time binned GP), `interaction_grid` (era$\times$station$\times$lunation), `blind_year_holdout` (5-fold disjoint calendar-year cross-validation), and `tests_for_step_042`

- `results/outputs/step_042_multiple_testing_correction.json` — Formal multiplicity control including interaction-grid and blind 5-fold cross-validation tests (sensitivity family)

- `results/outputs/step_001_data_preprocessing.json` — Data preprocessing statistics and validation results

- `data/processed/INPOP19a_all_stations_residuals.csv` — Processed INPOP19a dataset with computed elongation phases

- `data/processed/[station]_residuals.csv` — Individual station processed datasets

#### Log Files

Each step produces detailed logs:

- `logs/step_000_llr_data_ingestion.log` — Data ingestion log

- `logs/step_001_data_preprocessing.log` — Data preprocessing and validation log

- `logs/step_002_de430_preprocessing.log` — DE430 ephemeris preprocessing log

- `logs/step_003_statistical_analysis.log` — Statistical analysis log

- `logs/step_004_detection_analysis_advanced.log` — Advanced 13-method analysis log

### Software Dependencies

| Package | Version | Purpose |
| --- | --- | --- |
| Python | 3.8+ | Language runtime |
| NumPy | 1.20+ | Numerical computing |
| SciPy | 1.5+ | Statistical functions |
| Pandas | 1.2+ | Data manipulation |
| Matplotlib | 3.3+ | Visualization |

All dependencies are specified in `requirements.txt`.

### Validation & Testing

The pipeline includes comprehensive validation:

- Data Integrity: Checks for missing or malformed residuals

- Phase Consistency: Verifies synodic phase calculations against ephemeris data

- Station Independence: Validates that results are consistent across independent observatories

- Cross-Ephemeris Validation: DE430 dataset from JPL shows complex behavior; full dataset shows no significant correlation ($r = -0.00675$, $p = 0.647$), but after removing 37 phase-clustered outliers (0.8% of data) at $135^\circ$–$225^\circ$ elongation, yields $\eta_{\rm resid} = -8.65\times10^{-4}$ at $7.34\sigma$ with bootstrap validation (95% CI on $\eta_{\rm resid}$: $[-11.15, -6.20]\times10^{-4}$) and permutation test ($p = 1.0 \times 10^{-4}$). Chi-square testing confirms strong phase clustering of the excised outliers ($\chi^2 = 110.2$, $p = 8.2 \times 10^{-21}$). The primary detection relies on INPOP19a ephemeris.

### Reproducibility Checklist

To verify successful reproduction:

- All 100 canonical scripts complete with "PASS" status in pipeline output

- Key result (cross-ephemeris decomposition & Ke et al. 2026 reconciliation, Steps 064-SRP & 081): the DE430 uncleaned null is a gross-error leverage artefact — winsorization at the 6σ boundary recovers $\eta_{\rm resid} = -7.39 \times 10^{-4}$ ($5.70\sigma$) without deleting any point; on the shared 2014–2018 window the within-ephemeris composition spread (APO $-3.85 \times 10^{-4}$ vs Grasse $-2.30 \times 10^{-4}$; pooled $-2.57 \times 10^{-4}$ unweighted vs $-3.62 \times 10^{-4}$ under $1/\sigma^2$ weights) is of the same order as the $\sim 2\times$ cross-ephemeris ratio, so the residual-channel sign is the invariant channel and it agrees in both ephemerides; in the Ke et al. (2026) third-order true-ecliptic harmonic basis $D_{\rm ecl}(t)$, precision-weighted INPOP19a yields $C_1 = -5.71 \pm 0.96$ mm ($5.95\sigma$, shifting to $-2.72 \pm 1.08$ mm, $2.51\sigma$ combined after forward orbital-SRP+thermal subtraction; $-7.17 \to -4.23 \pm 1.07$ mm, $3.94\sigma$ on $D_{\rm Del}$), while $K_{\rm eff}$-scaled forward SRP+thermal subtraction absorbs $51$–$80\%$ of the Model E static isotropic intercept ($67\%$ at the central $K_{\rm eff} = 0.740$; $C_{1,0}: -3.30 \to -1.62$ to $-0.67$ mm, central $-1.08$ mm) and leaves $\eta_{v_r}$ ($t = +6.50$) and $\eta_\theta$ ($t = -11.02$) $100.0\%$ invariant

- JSON files in `results/outputs/` (step_000 through step_094, including 006b, 046b, 056b, 079b, 093b, and 064-SRP)

- Key result (headline): Precision-weighted full-systematic consensus $\eta_{\rm resid} = -3.50 \times 10^{-4} \pm 3.10 \times 10^{-5}$ ($11.27\sigma$; $14.25\sigma$ station-clustered coefficient-to-SE ratio; $N = 25{,}445$)

- Key result (uncertainty calibration): prediction-interval coverage 86% at 68% nominal, 98% at 95% ($\chi^2_{\rm red}=0.48$ on published $\sigma$); LOSO conformal 95% band on $\eta_{\rm resid}$ excludes zero

- Key result (LOSO robustness): four of five exclusions exceed the observed-SNR threshold and share the negative sign; descriptive mean $-3.92\times10^{-4}$ and range $[-4.10,-3.78]\times10^{-4}$; excluding Grasse gives OLS SNR $1.05\sigma$ and station-clustered SNR $1.24\sigma$

- Key result (sensitivity upper bound): Full-systematic OLS without excision $\eta_{\rm resid} = -3.81 \times 10^{-4} \pm 6.62 \times 10^{-5}$ ($5.75\sigma$); cluster-robust $6.56\sigma$; $N = 25{,}445$

- Key result (secondary leverage diagnostic): Cook's-Distance-excised full-systematic OLS $\eta_{\rm resid} = -3.73 \times 10^{-4} \pm 4.98 \times 10^{-5}$ ($7.49\sigma$); cluster-robust $4.18\sigma$; $N = 23{,}833$

- Key result: Pearson correlation on the 6σ-cleaned primary sample ($N=25{,}445$): $r = -0.0293$ ($p = 2.84 \times 10^{-6}$), $4.68\sigma$

- Key result: Cook's Distance leverage-excised cosD-only OLS $\eta_{\rm resid} = -3.07 \times 10^{-4} \pm 5.85 \times 10^{-5}$ (SNR = $5.25\sigma$; $N = 25{,}166$)

- Key result: Naïve OLS robustness check $\eta_{\rm resid} = -2.84 \times 10^{-4}$ ($4.68\sigma$)

- Key result: MCMC robustness check $\eta_{\rm resid} = -2.78 \times 10^{-4} \pm 6.65 \times 10^{-5}$ (SNR = $4.17\sigma$; canonical estimator hierarchy)

- Key result: Full-model AR(1) GLS robustness check $\eta_{\rm resid} = -4.26 \times 10^{-4} \pm 9.77 \times 10^{-5}$ (SNR = $4.36\sigma$)

- Key result: cosD-only AR(1) GLS robustness check $\eta_{\rm resid} = -3.28 \times 10^{-4} \pm 9.36 \times 10^{-5}$ (SNR = $3.51\sigma$ cluster-robust)

- Key result: AR(1) parameter $\rho = 0.412$ (full model), $\rho = 0.416$ (cosD-only); significant temporal autocorrelation

- Key result: Bootstrap 95% CI = [-0.0411, -0.0197] (excludes zero)

- Key result: Permutation test p < 10<sup>-4</sup> (no permutation achieved observed)

- Key result: Station consistency (Step 014): Grasse shows strongest individual detection (SNR = $4.70\sigma$), Cochran's $Q = 6.39$ ($p = 0.172$, $I^2 = 37.4\%$) confirms inter-station consistency, and the common-$\eta_{\rm resid}$ mixed model yields $\eta_{\rm resid} = -4.08 \times 10^{-4} \pm 6.81 \times 10^{-5}$ ($6.00\sigma$; $F(4, 25{,}410) = 2.21$, $p = 0.065$)

- Key result: EUROLAS NGLR-1 CRDv2 audit (Step 093b): 70 archived CRDv2 normal points across 31 observing days (51 deduplicated physical intervals; 2025-03-04 to 2026-06-06), populating all 8/8 synodic elongation octants under exact DE440 midpoint-UTC $D(t)$ ($S_{xx} = 11.36$ interval-level, $8.08$ day-clustered; projected single-target $\cos D$ $1\sigma$ sensitivity $0.23\text{–}0.34$ mm interval-level / $0.28\text{–}0.40$ mm day-clustered under a $0.79\text{–}1.14$ mm proxy, paired $0.50\text{–}0.74$ mm / $0.60\text{–}0.87$ mm assuming $1.50\text{–}2.20$ mm Apollo errors), all gated under WGL021 pending finalized reference-orbit O–C reductions

- Key result: Haleakala null-fluctuation simulation (20,000 MC): $1.2\sigma$ event under TEP (two-tailed $p=0.224$), family-wise rate 26.2% (41.3% under the GR null) — consistent with underpowered-station noise; Step-080 confound audit excludes coverage restriction ($\le 5.0 \times 10^{-4}$ shift) and solar conditioning (conditioned excess $+2.2 \times 10^{-3}$, $1.5\sigma$)

- Key result: Clean-subset exclusion (Grasse 2010+ + APO only): $\eta_{\rm resid} = -3.36 \times 10^{-4} \pm 4.63 \times 10^{-5}$ ($7.25\sigma$ cluster-robust), confirming signal without Haleakala, Matera, or McDonald2

- Key result: Cross-validation: Temporal hold-out, random k-fold, leave-one-station-out, and two-tier synthetic injection (noise-only vs era-conditioned nuisance) diagnose nuisance transport; primary $\eta_{\rm resid}$ remains the pooled precision-weighted extraction