% =========================================================================
% Replication of Gertler & Karadi (2015) Figure 2 and three alternative
% identification strategies:
% Alt. 1: Jarociński & Karadi (2020) Sign-Filtered Proxy-SVAR
% Alt. 2: Identification through Heteroskedasticity (Lanne-Lütkepohl 2008)
% Alt. 3: MPI instrument developed by Miranda-Agrippino & Ricco (2021)
%
% Produces seven figures saved to ../output/:
% Figure1_GK_Baseline.pdf
% GK (2015) Figure 2 replication. Per-variable y-axis scale.
% CI: 95% wild bootstrap (naive percentile), 1000 draws.
% Figure2_JK_SignFiltered.pdf
% Alt. 1: JK (2020) sign-restriction filtered proxy-SVAR.
% CI: 95% wild bootstrap (naive percentile), 1000 draws.
% Figure3_Hetero_Baseline.pdf
% Alt. 2: Identification through Heteroskedasticity.
% Great Moderation break (1984:1). No instrument used.
% CI: 95% splitted i.i.d. bootstrap (naive percentile), 1000 draws.
% Figure4_Comparison_GK_Hetero.pdf
% Overlay: GK baseline vs heteroskedasticity, per variable.
% Figure5_Comparison_GK_JK.pdf
% Overlay: GK baseline vs JK sign-filtered, per variable.
% Figure6_MPI_Baseline.pdf
% GK (2015) Figure 2 replication with MPI instead of FF$. Per-variable y-axis scale.
% CI: 95% wild bootstrap (naive percentile), 1000 draws.  
% Figure7_Comparison_GK_MPI.pdf
% Overlay: GK baseline with FF4 instrument vs replication with MPI, per variable.
% =========================================================================

clear all; close all; clc;
addpath(pwd);

%% ── 1. Settings ──────────────────────────────────────────────────────────
nboot  = 1000;
clevel = 95;

%% ── 2. Load data ─────────────────────────────────────────────────────────
Import_Data;
load ../data/DATASET DATASET_VAR DATASET_FACTORS;

%% ── 3. Sample indices ────────────────────────────────────────────────────
years   = DATASET_VAR.TSERIES(:,1);
months  = DATASET_VAR.TSERIES(:,2);
fyears  = DATASET_FACTORS.TSERIES(:,1);
fmonths = DATASET_FACTORS.TSERIES(:,2);

smpl_min_VAR     = find(years==1979  & months==7);
smpl_max_VAR     = find(years==2012  & months==6);
smpl_min_FACTORS = find(fyears==1991 & fmonths==1);
smpl_max_FACTORS = find(fyears==2012 & fmonths==6);

%% ── 4. Shared VAR settings ───────────────────────────────────────────────
% 12 lags follow GK; captures seasonal patterns in monthly data
VAR_base.p                       = 12; 
% 4-year horizon
VAR_base.irhor                   = 48;   
VAR_base.switch_extern           = 0;
VAR_base.switch_exp              = 0;
VAR_base.monpol_FF               = 'no';
VAR_base.fontsize                = 10;
VAR_base.select_vars             = {'GS1','LCPI','LIP','EBP','MORTG_SPREAD','CP3M_SPREAD'};
VAR_base.select_vars_label       = {'1yr rate','CPI','IP','EBP','Mortg. spread','CP spread'};
VAR_base.select_vars_label_short = {'1YR','CPI','IP','EBP','MORTG','CP3M'};
VAR_base.select_factors          = {'FF4_TC'};
% kept from GK code but not used by us 
VAR_base.chol_order              = [2 3 1 4 5 6];  
VAR_base.smpl_min_VAR            = smpl_min_VAR;
VAR_base.smpl_max_VAR            = smpl_max_VAR;
VAR_base.smpl_min_FACTORS        = smpl_min_FACTORS;
VAR_base.smpl_max_FACTORS        = smpl_max_FACTORS;
VAR_base.smpl_max_VAR_factors    = smpl_max_VAR;
VAR_base.term_spreads            = [];
VAR_base.term_spreads_matur      = [12];
VAR_base.term_spreads_init       = [1];
VAR_base.real_rates              = [];
VAR_base.real_rates_matur        = [24];
VAR_base.real_rates_init         = [1];
VAR_base.excess_return           = [];
VAR_base.excess_return_matur     = [];

%% ── 5. GK Baseline ───────────────────────────────────────────────────────
fprintf('\n=== GK Baseline (FF4 instrument) ===\n');
VAR_GK = VAR_base;
[VAR_GK, ~, VARbs_GK, ~] = doVAR(VAR_GK, DATASET_VAR, DATASET_FACTORS, nboot, clevel);
fprintf('  F = %.2f  |  Robust F = %.2f  |  R2 = %.4f\n', ...
        VAR_GK.F_m, VAR_GK.F_m_rob, VAR_GK.R2_m);

%% ── 6. Alt. 1: JK Sign-Filtered Proxy-SVAR ──────────────────────────────
fprintf('\n=== Alt. 1: JK Sign-Restriction Filtered Proxy-SVAR ===\n');
VAR_JK = VAR_base;
[VAR_JK, VARbs_JK] = doProxySVAR_JK( ...
    VAR_JK, DATASET_VAR, DATASET_FACTORS, nboot, clevel);
fprintf('  F = %.2f  |  Robust F = %.2f  |  R2 = %.4f\n', ...
        VAR_JK.F_m, VAR_JK.F_m_rob, VAR_JK.R2_m);
fprintf('  FF4 dates: %d/%d retained (%.0f%% MP, %.0f%% CBI zeroed)\n', ...
        VAR_JK.JK_n_kept, VAR_JK.JK_n_total, ...
        100*VAR_JK.JK_n_kept/VAR_JK.JK_n_total, ...
        100*VAR_JK.JK_n_CBI/VAR_JK.JK_n_total);

%% ── 7. Alt. 3: MPI Proxy-SVAR ───────────────────────────────────────────
% The MPI instrument covers 1991:1-2009:12.VAR coefficients are still
% estimated on the full sample. Identification uses only the overlapping sub-sample 
% as the instrument window. smpl_max_VAR_MPI determines T_m_end = 30 tail months with no instrument.
fprintf('\n=== Alt. 3: MPI Instrument Proxy-SVAR ===\n');
VAR_MPI = VAR_base;
VAR_MPI.select_factors = {'MPI'};
% Re-derive sample indices for the MPI instrument window
smpl_min_MPI_F = find(fyears==1991 & fmonths==1);
smpl_max_MPI_F = find(fyears==2009 & fmonths==12);
smpl_max_VAR_MPI = find(years==2009 & months==12); 
VAR_MPI.smpl_min_FACTORS     = smpl_min_MPI_F;
VAR_MPI.smpl_max_FACTORS     = smpl_max_MPI_F;
% tell doProxySVAR how many tail obs lack instrument
VAR_MPI.smpl_max_VAR_factors = smpl_max_VAR_MPI;  

[VAR_MPI, ~, VARbs_MPI, ~] = doVAR(VAR_MPI, DATASET_VAR, DATASET_FACTORS, nboot, clevel);
fprintf('  F = %.2f  |  Robust F = %.2f  |  R2 = %.4f\n', ...
        VAR_MPI.F_m, VAR_MPI.F_m_rob, VAR_MPI.R2_m);

%% ── 8. Alt. 2: Identification through Heteroskedasticity ─────────────────
fprintf('\n=== Alt. 2: Identification through Heteroskedasticity ===\n');
fprintf('    Regime H: 1980:7-1983:12 (Volcker, high variance)\n');
fprintf('    Regime L: 1984:1-2012:6  (Great Moderation, low variance)\n');
VAR_HT = VAR_base;
[VAR_HT, VARbs_HT] = doHeteroSVAR(VAR_HT, DATASET_VAR, nboot, clevel);
fprintf('  Nearest eigenvalue ratio (separation diagnostic): %.2f\n', VAR_HT.F_m);

%% ── 9. Figures ───────────────────────────────────────────────────────────
fprintf('\n=== Generating figures ===\n');
if ~exist('../output','dir'); mkdir('../output'); end

plot_GK_baseline(VAR_GK, VARbs_GK);
plot_JK_filtered(VAR_JK, VARbs_JK);
plot_hetero_baseline(VAR_HT, VARbs_HT);
plot_comparison_hetero(VAR_GK, VARbs_GK, VAR_HT, VARbs_HT);
plot_comparison(VAR_GK, VARbs_GK, VAR_JK, VARbs_JK);
plot_MPI_baseline(VAR_MPI, VARbs_MPI);
plot_comparison_MPI(VAR_GK, VARbs_GK, VAR_MPI, VARbs_MPI);

fprintf('\n=== All figures saved to ../output/ ===\n');
fprintf('  GK Baseline   : F = %.2f  |  R2 = %.4f\n', VAR_GK.F_m, VAR_GK.R2_m);
fprintf('  JK Filtered   : F = %.2f  |  R2 = %.4f\n', VAR_JK.F_m, VAR_JK.R2_m);
fprintf('  Heteroskedast.: nearest eigenvalue ratio = %.2f\n', VAR_HT.F_m);
fprintf('  MPI Instrument: F = %.2f  |  R2 = %.4f\n', VAR_MPI.F_m, VAR_MPI.R2_m);
