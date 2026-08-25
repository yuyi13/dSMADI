# Flux-Tower ET/PET Validation: Data and Methods Summary

This note summarises the data sources and processing methods used for the flux-tower evaporative-stress validation developed for the dSMADI revision. The analysis is intended to address the reviewer request for stronger flux-based validation by comparing SMADI and dSMADI against tower-derived ecosystem evaporative stress, expressed primarily as the ratio of actual evapotranspiration to potential evapotranspiration.

## Data Sources

The primary analysis used local OzFlux L3 eddy-covariance data from `/g/data/yx97/FLUXNET/OzFlux/L3`. The OzFlux sites followed the 12 primary study sites listed in `/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv`: Alpine Peatland, Calperum, Cumberland Plain, Gatum Pasture, Gingin, Ridgefield, Samford, Tumbarumba, Warra, Whroo, Wombat State Forest, and Yanco. The workflow also supports three global-extension FLUXNET sites stored under the scratch project directory, but those sites are used as supplementary global-transferability context rather than the primary OzFlux validation.

For the current time-series figure, the analysis was restricted to the four target OzFlux sites used for comparison with Fig. 14: Calperum (CPR), Ridgefield (RIG), Whroo (WHR), and Yanco (YNC). The plotting period was set to 2016-01-01 to 2022-03-31 to match the temporal coverage used in Fig. 14.

The flux pipeline reads OzFlux L3 NetCDF files and maps source variables to a harmonised tower table. Latent heat flux is read mainly from `Fe`, sensible heat flux from `Fh`, net radiation from `Fn`, ground heat flux from `Fg`, air temperature from `Ta`, vapour pressure deficit from `VPD`, air pressure from `ps`, wind speed from `Ws`, and precipitation from `Precip` when available. Wind speed is converted to the FAO-56 2 m reference height when the source metadata provide a measurement height.

SMADI and dSMADI were taken from the existing tower-site extraction products under `/g/data/ym05/agri_drought/4_smadi_extracted/in_situ/extracted`. The column `smadi_5km` represents the coarse 5 km SMADI product, while `smadi_100m` represents the high-resolution dSMADI product. These extracted products are the same data family used in Fig. 14 and related in-situ comparisons.

## Tower AET Derivation

Actual evapotranspiration (AET) was derived from tower latent heat flux. The workflow first calculates a temperature-dependent latent heat of vaporisation:

$$
\lambda(T_a) = \left(2.501 - 0.002361T_a\right) \times 10^6
$$

where \(\lambda(T_a)\) is in J kg\(^{-1}\) and \(T_a\) is air temperature in degrees Celsius. For each tower time step, latent heat flux is converted to water depth as:

$$
\mathrm{AET}_i = \frac{LE_i \Delta t_i}{\lambda(T_{a,i})}
$$

where \(LE_i\) is latent heat flux in W m\(^{-2}\), \(\Delta t_i\) is the time-step length in seconds, and \(1\ \mathrm{kg\ m^{-2}}\) of water is equivalent to \(1\ \mathrm{mm}\) water depth. Daily AET is then calculated as the sum of valid time-step ET values:

$$
\mathrm{AET}_d = \max\left(0,\sum_i \mathrm{AET}_i\right)
$$

The unclipped daily value is retained in the output as a diagnostic, while the primary daily AET is constrained to be non-negative after aggregation.

## PET Derivation

Potential evapotranspiration (PET) was calculated as daily FAO-56 grass-reference evapotranspiration. The calculation uses daily-mean meteorology and radiation derived from the tower data. Daily mean net radiation and ground heat flux in W m\(^{-2}\) are converted to MJ m\(^{-2}\) day\(^{-1}\) as:

$$
R_{\mathrm{MJ}} = \bar{R}_{\mathrm{W\,m^{-2}}} \frac{86400}{10^6}
$$

The FAO-56 Penman-Monteith equation is:

$$
\mathrm{PET}_d =
\frac{
0.408\Delta(R_n - G) + \gamma \frac{900}{T_a + 273}u_2 \mathrm{VPD}
}{
\Delta + \gamma(1 + 0.34u_2)
}
$$

where \(R_n - G\) is daily net available radiation in MJ m\(^{-2}\) day\(^{-1}\), \(T_a\) is daily mean air temperature in degrees Celsius, \(u_2\) is wind speed standardised to 2 m, VPD is vapour pressure deficit in kPa, \(\Delta\) is the slope of the saturation vapour pressure curve, and \(\gamma\) is the psychrometric constant. The psychrometric constant is calculated from air pressure as:

$$
\gamma = 0.000665P
$$

where \(P\) is air pressure in kPa. PET is constrained to be non-negative.

## Flux-Based ESI

The primary flux-based evaporative stress metric is the raw AET/PET ratio:

$$
\mathrm{ESI}_{\mathrm{raw},w}(t) =
\frac{
\sum_{d=t-w+1}^{t} \mathrm{AET}_d
}{
\sum_{d=t-w+1}^{t} \mathrm{PET}_d
}
$$

where \(w\) is the aggregation window in days. The workflow writes 1-, 7-, 14-, and 30-day products using ratios of sums rather than means of daily ratios. This is important because it preserves the water-balance interpretation of the numerator and denominator over the target window.

For the current figure, `window_days = 1` was selected. This means the tower ESI itself is a daily AET/PET ratio. The plotted lines are then converted to weekly median composites only for visual comparability with Fig. 14; the weekly plotting composite should not be interpreted as the ET/PET calculation window.

The workflow also calculates an energy-balance-corrected sensitivity product when corrected latent heat is available or when a daily Bowen-ratio correction can be estimated. The primary figure uses the uncorrected OzFlux L3 latent heat product because this keeps the validation closest to the archived tower product and avoids mixing source-specific correction assumptions into the main comparison.

## Standardised ESI Anomaly

The pipeline additionally calculates a site-specific standardised ESI anomaly:

$$
\mathrm{ESI}_z =
\frac{
\mathrm{ESI}_{\mathrm{raw}} - \mu_{s,w,\mathrm{DOY}}
}{
\sigma_{s,w,\mathrm{DOY}}
}
$$

where \(\mu_{s,w,\mathrm{DOY}}\) and \(\sigma_{s,w,\mathrm{DOY}}\) are the climatological mean and standard deviation for each site \(s\), aggregation window \(w\), and day-of-year neighbourhood. The implemented climatology uses a 31-day circular day-of-year window and requires at least five unique years before assigning a z-score. The current figure uses \(\mathrm{ESI}_{\mathrm{raw}}\), not \(\mathrm{ESI}_z\), because the reviewer request is focused on direct flux-based ET/PET evidence for ecosystem evaporative stress.

## Quality Control

Sub-daily flux and meteorological variables are filtered using broad physical ranges before daily aggregation. Daily AET requires sufficient valid latent heat and air-temperature records, and daily PET requires sufficient valid radiation, ground heat flux, air temperature, VPD, pressure, and wind records. The default completeness threshold is 0.8 for both daily and rolling-window products.

For a windowed ESI value to be retained, valid AET and PET must both be available and the summed PET denominator must be positive. The same completeness threshold is applied when forming multi-day rolling windows. Missing and non-finite values are excluded before matching and correlation analysis.

## Matching With SMADI and dSMADI

Tower ESI was joined to the existing SMADI extraction tables by site name and date. The matched OzFlux table includes the tower ESI fields together with `smadi_5km` and `smadi_100m`, allowing direct comparison between the coarse SMADI product and the high-resolution dSMADI product at the same tower sites.

For the current time-series figure, daily OzFlux ESI values from the 1-day window product were merged with the extracted SMADI and dSMADI records. All three index time series were aggregated to weekly medians before plotting. Agreement was summarised using absolute Spearman correlation:

$$
R_{\mathrm{abs}} = \left|\rho_s(X,Y)\right|
$$

where \(X\) is either weekly SMADI or weekly dSMADI, and \(Y\) is weekly OzFlux ESI. For each site, both SMADI and dSMADI correlations were calculated using the same complete-case weekly sample:

$$
\mathcal{I} =
\left\{
t:
\mathrm{SMADI}_t,\ \mathrm{dSMADI}_t,\ \mathrm{ESI}_t
\ \mathrm{are\ all\ finite}
\right\}
$$

This shared sample ensures that the SMADI and dSMADI correlation values are directly comparable.

## Figure Construction

The current figure script is `/g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_18_smadi_flux_esi_ts.R`. The main output is `/g/data/ym05/agri_drought/figures/smadi_flux_esi_ts.png`, with a separate AET/PET legend at `/g/data/ym05/agri_drought/figures/smadi_flux_esi_aet_pet_legend.png`.

The figure uses the same 1600 by 900 pixel layout, Arial font, four stacked site panels, and general styling as Fig. 14. Colours are assigned from `ggsci::pal_nejm("default", alpha = 0.6)(6)`, with SMADI, dSMADI, OzFlux ESI, AET, and PET assigned to separate colours. SMADI, dSMADI, and OzFlux ESI are plotted as point-line series on the left y-axis from 0 to 1. AET and PET are plotted as stacked bars on the right y-axis in mm day\(^{-1}\), so the AET portion and remaining PET portion can be visually compared. The Black Summer period from 2019-11-01 to 2020-01-31 is highlighted consistently with Fig. 14.

Because raw tower \(\mathrm{AET}/\mathrm{PET}\) can exceed 1, the plotted OzFlux ESI series is visually capped at 1:

$$
\mathrm{ESI}_{\mathrm{plot}} = \min(\mathrm{ESI}_{\mathrm{raw}}, 1)
$$

This cap is applied only for plotting on the shared 0-1 index axis. The raw output table retains the uncapped \(\mathrm{ESI}_{\mathrm{raw}}\) values.

## Interpretation

The flux-based ESI should be described as a tower-derived ecosystem evaporative stress metric rather than direct crop-water-stress ground truth. It reflects total ecosystem water fluxes within the tower footprint, including transpiration, soil evaporation, canopy interception evaporation, atmospheric demand, tower footprint heterogeneity, flux-processing assumptions, and the choice of PET formulation.

Values of \(\mathrm{ESI}_{\mathrm{raw}}\) greater than 1 are not necessarily a coding error. In this workflow, PET is FAO-56 grass-reference ET\(_0\), not an ecosystem-specific potential ET upper bound. AET from a wet, aerodynamically rough, or energy-rich ecosystem can exceed grass-reference ET\(_0\), and flux-processing uncertainty can also contribute. Therefore, \(\mathrm{AET} \leq \mathrm{PET}\) is not guaranteed under this PET definition. The ratio is still useful as a tower-based evaporative-stress indicator, but manuscript wording should avoid implying that it is a physically bounded fraction of ecosystem potential ET.
