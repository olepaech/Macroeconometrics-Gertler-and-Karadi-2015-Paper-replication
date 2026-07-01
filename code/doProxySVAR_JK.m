function [VAR, VARbs] = doProxySVAR_JK(VAR, DATASET_VAR, DATASET_FACTORS, nboot, clevel)
% doProxySVAR_JK  JK-inspired sign-filtered proxy SVAR.
% Jarocinski and Karadi (2020) show that FOMC surprises can mix a monetary
% policy shock with a central-bank-information shock. Their separation uses
% high-frequency co-movement between an interest-rate surprise and a stock
% market surprise. Our replication data used here do not include the high-frequency stock
% surprise. We therefore implement an explicit approximation and use the same month reduced-form innovation in EBP as a 
% risky-asset proxy. A positive EBP innovation is interpreted as a deterioration in
% financial conditions, similar in sign to a stock-market decline.
% We use the approximate classification:
% sign(FF4) = sign(u_EBP)   -> monetary-policy date, keep FF4
% sign(FF4) ~= sign(u_EBP)  -> information-shock date, set FF4 to zero
% We label this in the paper as a JK-inspired sign filter using EBP residuals, not as an exact replication of Jarocinski-Karadi.

%% Load data into VAR struct
VAR.vars    = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
              cell2mat(values(DATASET_VAR.MAP, VAR.select_vars)));
VAR.proxies = DATASET_FACTORS.TSERIES(VAR.smpl_min_FACTORS:VAR.smpl_max_FACTORS, ...
              cell2mat(values(DATASET_FACTORS.MAP, VAR.select_factors)));
VAR.T       = length(VAR.vars) - VAR.p;
VAR.n       = size(VAR.vars, 2);
[VAR.T_m, VAR.T_n] = size(VAR.proxies);
VAR.T_m_end = VAR.smpl_max_VAR - VAR.smpl_max_VAR_factors;
VAR.year    = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
              cell2mat(values(DATASET_VAR.MAP, {'YEAR'})));
VAR.month   = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
              cell2mat(values(DATASET_VAR.MAP, {'MONTH'})));

%% First-stage OLS to get reduced-form residuals
X = lagmatrix(VAR.vars, 1:VAR.p);
X = X(VAR.p+1:end, :);
Y = VAR.vars(VAR.p+1:end, :);
bet_rf = [X ones(size(X,1),1)] \ Y;
res_rf = Y - [X ones(size(X,1),1)] * bet_rf;

%% Align EBP residuals with the instrument sample
res_in_inst = res_rf(VAR.T - VAR.T_m - VAR.T_m_end + 1 : ...
                     VAR.T - VAR.T_m_end, :);
% column 4 = EBP in select_vars 
u_EBP = res_in_inst(:, 4);  

%% Apply the sign filter to FF4
ff4_raw  = VAR.proxies(:, 1);
ff4_filt = ff4_raw;
active   = (ff4_raw ~= 0);

% Active FOMC dates where FF4 and EBP residual move in opposite directions are treated as information shocks and zeroed out.
% When FF4 rises and EBP falls, markets seem to have anticipated good news, which points to CBI rather than pure MP.
is_CBI = active & (sign(ff4_raw) ~= sign(u_EBP));
ff4_filt(is_CBI) = 0;

VAR.JK_n_total = sum(active);
VAR.JK_n_kept  = sum(active & ~is_CBI);
VAR.JK_n_CBI   = sum(is_CBI);

fprintf('  JK-inspired EBP filter: %d active dates, %d kept (MP), %d zeroed (CBI)\n', ...
        VAR.JK_n_total, VAR.JK_n_kept, VAR.JK_n_CBI);

%% Replace instrument and run proxy-SVAR
VAR.proxies(:, 1) = ff4_filt;
VAR = doProxySVAR_single(VAR);

%% Wild bootstrap with the same approximate filter applied each draw
VARbs = doProxySVARbootstrap_JK(VAR, u_EBP, ff4_raw, nboot, clevel);
end
