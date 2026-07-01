function [VAR, VARChol, VARbs, VARCholbs] = doVAR(VAR, DATASET_VAR, DATASET_FACTORS, nboot, clevel)
% doVAR  Estimate the GK proxy-SVAR baseline used by Main.m. The original replication package also computed a recursive 
% Cholesky VAR. We dont use those objects, so this project version returns empty placeholders for the Cholesky 
% outputs.

VAR.vars = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
           cell2mat(values(DATASET_VAR.MAP, VAR.select_vars)));
VAR.proxies = DATASET_FACTORS.TSERIES(VAR.smpl_min_FACTORS:VAR.smpl_max_FACTORS, ...
              cell2mat(values(DATASET_FACTORS.MAP, VAR.select_factors)));
VAR.T = length(VAR.vars) - VAR.p;
VAR.n = size(VAR.vars, 2);
[VAR.T_m, VAR.T_n] = size(VAR.proxies);
% T_m_end: tail months in the VAR without instrument coverage.
% For FF4/JK: smpl_max_VAR = smpl_max_VAR_factors => T_m_end = 0.
% For MPI: VAR ends 2012:6, MPI ends 2009:12 => T_m_end = 30.
VAR.T_m_end = VAR.smpl_max_VAR - VAR.smpl_max_VAR_factors;
VAR.year = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
           cell2mat(values(DATASET_VAR.MAP, {'YEAR'})));
VAR.month = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
            cell2mat(values(DATASET_VAR.MAP, {'MONTH'})));

VAR = doProxySVAR_single(VAR);
VARbs = doProxySVARbootstrap_single(VAR, nboot, clevel);

VARChol = [];
VARCholbs = [];
end
