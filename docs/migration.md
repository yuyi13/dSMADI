# Path changes of December 2026

In December 2026 the repository moved to the RECAP layout: unnumbered top-level folders, one `pipeline/` folder for the production of the index, one runnable file per figure, and generated files kept out of Git. The last commit with the earlier layout is [`5989f00`](https://github.com/yuyi13/dSMADI/tree/5989f0013479b02a54c163d9531d1f55875ea196); every file named below can still be read there. Earlier scripts that are not listed were superseded or no longer used; they remain in that commit as well.

| Before | Now | Note |
|---|---|---|
| `0_ancillary/au/` | `ancillary/` | Site table unchanged; outlines for the maps and the inputs of the demo added |
| `1_smadi_design/` | `pipeline/README.md` | Equations and stages of the pipelines |
| `2_experimental_scripts/au/analytic_scripts/` | `pipeline/australia/`, `scripts/analysis/` | Production of the index, and its evaluation |
| `2_experimental_scripts/au/flux_esi_pipeline/` | `pipeline/fluxnet/` | Evaporative stress of any FLUXNET or OzFlux site, with a download step and settings in one file |
| `2_experimental_scripts/global_transferability/` | `pipeline/global/` | The index at any site from public archives: one command per site, one script per step, one site table and one file for the paths |
| `3_figure_scripts/au/`, `3_figure_scripts/global_transferability/` | `scripts/figures/` | One runnable script per figure, with its source data |
| – | `demo/` | Two steps: calculate the dSMADI of one week from its daily inputs, and plot the monthly dSMADI of the Coleambally Irrigation Area that is saved in the repository |
| – | `docs/assets/` | RECAP banner and shields, and the images shown in the README |
| `docs/migration/repository-layout.md` | `docs/migration.md` | This file |

Figure numbers follow the revised manuscript. The names of the earlier figure scripts carried the numbers of previous drafts.

## Scripts

### Australian pipeline

| Before | Now, in `pipeline/australia/` |
|---|---|
| `2_experimental_scripts/au/analytic_scripts/0_gen_lst_10am_local.R` | `step2.1_compose_himawari_lst_10am.R` |
| `2_experimental_scripts/au/analytic_scripts/1_crop_himawari_lst.R` | `step2.2_crop_himawari_lst.R` |
| `2_experimental_scripts/au/analytic_scripts/1_crop_nbar_ndvi.R` | `step2.2_crop_modis_ndvi.R` |
| `2_experimental_scripts/au/analytic_scripts/3_data_fusion_lst_h8.R` | `step3.1_fuse_lst_ubestarfm.R` |
| `2_experimental_scripts/au/analytic_scripts/3_data_fusion_ndvi_ub.R` | `step3.2_fuse_ndvi_ubestarfm.R` |
| `2_experimental_scripts/au/analytic_scripts/3_data_fusion_ndvi_nbar.R` | `step3.3_fuse_ndvi_estarfm.R` |
| `2_experimental_scripts/au/analytic_scripts/0_cond_cap_aus_monthly.R` | `step4.1_calculate_bounds_australia.R` |
| `2_experimental_scripts/au/analytic_scripts/4_cond_cap_local_monthly.R` | `step4.1_calculate_bounds_tiles.R` |
| `2_experimental_scripts/au/analytic_scripts/1_calc_multi_ci_aus.R` | `step4.2_calculate_condition_indices_australia.R` |
| `2_experimental_scripts/au/analytic_scripts/4_calc_multi_ci_local.R` | `step4.2_calculate_condition_indices_tiles.R` |
| `2_experimental_scripts/au/analytic_scripts/1_project_ci.R` | `step4.3_regrid_condition_indices_5km.R` |
| `2_experimental_scripts/au/analytic_scripts/1_calc_smadi_aus_logScaling.R` | `step5.1_calculate_smadi_5km.R` |
| `2_experimental_scripts/au/analytic_scripts/4_calc_smadi_local_logScaling.R` | `step5.3_scale_dsmadi_100m.R` |
| `2_experimental_scripts/au/analytic_scripts/1_ci_aus_monthly_comp.R` | `step6.1_composite_australia_monthly.R` |
| `2_experimental_scripts/au/analytic_scripts/1_ci_aus_weekly_comp.R` | `step6.1_composite_australia_weekly.R` |
| `2_experimental_scripts/au/analytic_scripts/4_ci_local_weekly_comp.R` | `step6.1_composite_tiles_weekly.R` |
| `2_experimental_scripts/au/analytic_scripts/4_smadi_local_monthly_comp.R` | `step6.2_composite_dsmadi_monthly.R` |

### Global pipeline

| Before | Now, in `pipeline/global/` |
|---|---|
| `2_experimental_scripts/global_transferability/fusion_common.py` | `functions/fusion_common.py` |
| `2_experimental_scripts/global_transferability/gee_products.py` | `functions/gee_products.py` |
| `2_experimental_scripts/global_transferability/global_common.py` | `functions/global_common.py` |
| `2_experimental_scripts/global_transferability/global_helpers.R` | `functions/global_helpers.R` |
| `2_experimental_scripts/global_transferability/00_validate_metadata.py` | `step1.1_prepare_site_table.py`, which also adds new sites |
| `2_experimental_scripts/global_transferability/01_download_gee.py` | `step1.2_download_satellite_inputs.py` |
| `2_experimental_scripts/global_transferability/02_download_era5_netrad.py` | `step1.3_download_era5_net_radiation.py` |
| `2_experimental_scripts/global_transferability/03_audit_raw.py` | `step2.1_audit_raw_data.py` |
| `2_experimental_scripts/global_transferability/13_audit_landsat_selection.py` | `step2.2_audit_landsat_selection.py` |
| `2_experimental_scripts/global_transferability/04_prepare_fluxnet.py` | `step2.3_prepare_tower_data.py` |
| `2_experimental_scripts/global_transferability/05_prepare_landsat.py` | `step2.4_prepare_landsat.py` |
| `2_experimental_scripts/global_transferability/06_gapfill_fusion_inputs.py` | `step3.1_fill_temporal_gaps.py` |
| `2_experimental_scripts/global_transferability/15_audit_smadi_inputs.py` | `step3.2_audit_index_inputs.py` |
| `2_experimental_scripts/global_transferability/07_fuse.py` | `step4.1_fuse_lst_ndvi.py` |
| `2_experimental_scripts/global_transferability/08_compute_smadi.R` | `step5.1_calculate_smadi.R` |
| `2_experimental_scripts/global_transferability/09_evaluate_transferability.R` | `step6.1_evaluate_at_towers.R` |
| `2_experimental_scripts/global_transferability/10_plot_transferability.R` | `step6.2_plot_evaluation.R` |
| `2_experimental_scripts/global_transferability/11_audit_outputs.py` | `step7.1_audit_outputs.py` |
| `2_experimental_scripts/global_transferability/workflow_config.yaml` | `workflow_config.yaml` |
| `2_experimental_scripts/global_transferability/config/sites_normalized.csv` | `config/sites.csv` |
| `2_experimental_scripts/global_transferability/pbs/*.pbs`, `submit_*.sh` | `run_site.py`, which runs all steps of a site, and `pbs/run_site.pbs`, one template for a cluster |
| `2_experimental_scripts/global_transferability/tests/test_wave2_orchestration.py` | `tests/test_run_site.py` |
| `2_experimental_scripts/global_transferability/tests/test_plot_transferability.R` | `tests/test_plot_evaluation.R`; the other tests keep their names |

### FLUXNET pipeline

| Before | Now, in `pipeline/fluxnet/` |
|---|---|
| `2_experimental_scripts/au/flux_esi_pipeline/config/flux_esi_default.yml` | `config/settings.yaml` |
| `2_experimental_scripts/au/flux_esi_pipeline/scripts/run_flux_esi_pipeline.py` | `step2.1_calculate_tower_esi.py` |
| `2_experimental_scripts/global_transferability/02_download_fluxnet.py` | `step1.1_download_fluxnet.py` |

### Analyses

| Before | Now, in `scripts/analysis/` |
|---|---|
| `2_experimental_scripts/au/functions/rel_imp_deterministic.R` | `functions/rel_imp_deterministic.R` |
| `2_experimental_scripts/au/analytic_scripts/0_emis_lookup.R` | `step1.1_look_up_emissivity.R` |
| `2_experimental_scripts/au/analytic_scripts/4_extract_in_situ_data.R` | `step1.2_extract_tower_series.R` |
| `2_experimental_scripts/au/analytic_scripts/4_extract_smadi_multi_scale.R` | `step1.3_extract_multi_scale_series.R` |
| `2_experimental_scripts/au/analytic_scripts/8_in_situ_norm.R` | `step1.4_normalise_tower_series.R` |
| `2_experimental_scripts/au/analytic_scripts/6_process_esi.R` | `step2.1_process_ecostress_esi.R` |
| `2_experimental_scripts/au/analytic_scripts/6_esi_local_comp.R` | `step2.2_composite_ecostress_esi.R` |
| `2_experimental_scripts/au/analytic_scripts/7_spatial_variability_v3.R` | `step2.3_calculate_spatial_variability.R` |
| `2_experimental_scripts/au/analytic_scripts/7_cor_aus.R` | `step3.1_correlate_smadi_spei.R` |
| `2_experimental_scripts/au/analytic_scripts/5_landsat_multi_ci_Yanco.R` | `step4.1_calculate_yanco_landsat_indices.R` |
| `2_experimental_scripts/au/analytic_scripts/8_landsat8_ndvi_d1650_cia.py` | `step4.2_derive_cia_ndvi_vwi.py` |
| `2_experimental_scripts/au/analytic_scripts/8_relative_imp_aus.R` | `step5.1_decompose_smadi_australia.R` |
| `2_experimental_scripts/au/analytic_scripts/8_relative_imp_local.R` | `step5.2_decompose_dsmadi_tiles.R` |
| `2_experimental_scripts/au/analytic_scripts/1_download_viirs_ndvi_nbar.py` | `step6.1_download_viirs_ndvi.py` |
| `2_experimental_scripts/au/analytic_scripts/8_compare_modis_viirs_ndvi.R` | `step6.2_compare_modis_viirs_ndvi.R` |
| `3_figure_scripts/global_transferability/download_site_worldcover.py` | `step8.1_download_site_worldcover.py` |
| `3_figure_scripts/global_transferability/download_global_true_colour_chips.py` | `step8.1_download_true_colour_chips.py` |
| `3_figure_scripts/global_transferability/download_global_true_colour_full_regions.py` | `step8.1_download_true_colour_regions.py` |
| `3_figure_scripts/global_transferability/select_global_drought_story_windows.R` | `step8.2_select_drought_event_windows.R` |
| `2_experimental_scripts/global_transferability/create_all_study_sites_csv.R` | `step8.4_build_study_site_table.R` |

### Figures

| Before | Now, in `scripts/figures/` |
|---|---|
| `3_figure_scripts/au/fig_1_study_area.R` | `fig01_study_area.R` |
| `3_figure_scripts/au/fig_3_log_illu.R` | `fig03_log_transformation.R` |
| `3_figure_scripts/au/fig_4_aus_pattern.R` | `fig04_monthly_smadi_maps.R` |
| `3_figure_scripts/au/fig_5_cor_aus.R` | `fig05_smadi_spei_correlation_maps.R` |
| `3_figure_scripts/au/fig_9_multi_ci.R` | `fig06_spei_smadi_dsmadi_examples.R` |
| `3_figure_scripts/au/fig_10_cia_plot.R` | `fig07_cia_monthly_components.R` |
| `3_figure_scripts/au/fig_13_spatial_var_vioplot.R` | `fig08_spatial_variability_rainclouds.R` |
| `3_figure_scripts/au/fig_13_spatial_var_v3.R` | `fig09_bivariate_climatology_maps.R` |
| `3_figure_scripts/au/fig_11_esi_compare.R` | `fig10_dsmadi_esi_spring_maps.R` |
| `3_figure_scripts/au/fig_12_spatial_cor.R` | `fig11_spatial_correlation_by_class.R` |
| `3_figure_scripts/au/fig_14_smadi_ts.R` | `fig12_smadi_time_series.R` |
| `3_figure_scripts/au/fig_18_smadi_flux_esi_ts.R` | `fig13_smadi_tower_esi_time_series.R` |
| `3_figure_scripts/au/fig_15.1_relaimpo_plotrgb_custom.R` | `fig14_relative_importance_australia.R` |
| `3_figure_scripts/au/fig_16_relaimpo_scales.R` | `fig15_relative_importance_tiles.R` |
| `3_figure_scripts/au/fig_17_relaimpo_stacked.R` | `fig16_relative_importance_towers.R` |
| `3_figure_scripts/global_transferability/fig_global_smadi_drought_propagation.R` | `fig18_northern_drought_propagation.R` |
| `3_figure_scripts/global_transferability/fig_global_site_subset_context.R` | `figA1_northern_site_context.R` |
| `3_figure_scripts/au/fig_a1_lon_transition.R` | `figB1_lst_local_solar_time.R` |
| `3_figure_scripts/au/fig_a2_cia_ndvi_vwi_plot.R` | `figC1_cia_ndvi_vwi_rgb.R` |
| `3_figure_scripts/au/fig_8_spatial_examples.R` | `figD1_fusion_examples.R` |
| `3_figure_scripts/au/fig_5_cor_aus_unscaled.R` | `figS04_smadi_raw_spei_correlation_maps.R` |
| `3_figure_scripts/au/fig_s4+s5_scatterplots.R` | `figS05_lst_scatterplots.R` |
| `3_figure_scripts/au/fig_a6_modis_viirs_scatterplot.R` | `figS07_modis_viirs_ndvi_scatterplots.R` |
| `3_figure_scripts/au/fig_a7_modis_viirs_annual_difference.R` | `figS08_modis_viirs_annual_difference.R` |
| `3_figure_scripts/au/fig_s8_relaimpo_taylor_aus_weekly_5km.R` | `figS14_relative_importance_australia_maps.R` |
