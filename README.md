MBS-D-26-01519 reproduction script
==================================

File
  MBS_D_26_01519_reproduce.m

Environment
  Base MATLAB R2016a; no additional toolboxes are required.
  Run the script from the folder in which output files should be written.

Usage
  MBS_D_26_01519_reproduce('spectral')
      Computes the certified first-instability results and writes
      first_instability_certification.csv.

  MBS_D_26_01519_reproduce('figures')
      Generates the ten manuscript figures and the three Turing--Hopf
      auxiliary files listed below.

  MBS_D_26_01519_reproduce('all')
      Performs both tasks. This is the default if no argument is supplied.

Default output
  PNG figures are saved in ./figures/ at 600 dpi. Legends have transparent
  backgrounds and no boxes; phase-plane trajectories are black. The figures are:
    Fig01_bistability.png                    Section 5.2
    Fig02_matched_total_ablation.png         Section 5.3
    Fig03_M_scan_stationary.png              Section 5.3
    Fig04_hopf_mechanisms.png                Section 5.3
    Fig05_full_vs_reduced.png                Section 5.4
    Fig06_bistable_branch_spatial_fates.png  Section 5.5
    Fig07_Turing_Hopf_uT_xi.png              Section 5.6
    Fig08_TH_four_regimes_v.png              Section 5.6
    Fig09_convergence_hysteresis.png         Appendix C.3
    Fig10_2D_nonlocal_patterns.png           Appendix C.4

  Auxiliary files are saved in the current working directory:
    first_instability_certification.csv  ('spectral' and 'all')
    TH_Turing_curve.csv                  ('figures' and 'all')
    TH_region_summary.csv                ('figures' and 'all')
    TH_summary.txt                       ('figures' and 'all')

  Thus 'all' produces 10 PNG files and 4 auxiliary files (14 files total),
  'figures' produces 13 files, and 'spectral' produces 1 CSV file.
