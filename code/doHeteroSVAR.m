function [VAR, VARbs] = doHeteroSVAR(VAR, DATASET_VAR, nboot, clevel)
% doHeteroSVAR  Identification through heteroskedasticity.
%
% This implements the Identification of the structual matrix using the idea that reduced-form
% covariance matrices differ across volatility regimes while the structural
% impact matrix is stable: Sigma_H = B * Lambda_H * B' and Sigma_L = B *
% Lambda_L * B'.
%
% The generalized eigenvectors Q from Sigma_H * q = lambda * Sigma_L * q
% are the simultaneous diagonalizer, not the impact matrix itself. With the
% low-volatility regime normalized to unit structural variances, the impact
% matrix is recovered as B = inv(Q') * sqrt(diag(Q' * Sigma_L * Q)).
%
% Eigenvalues are high/low variance ratios. Distinct eigenvalues identify
% the structural shocks up to sign and ordering. The monetary policy shock
% is labelled as the column of B with the largest absolute impact on GS1,
% and its sign is chosen so that GS1 rises on impact.

%% Load data
VAR.vars  = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
            cell2mat(values(DATASET_VAR.MAP, VAR.select_vars)));
VAR.T     = size(VAR.vars,1) - VAR.p;
VAR.n     = size(VAR.vars,2);
VAR.year  = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
            cell2mat(values(DATASET_VAR.MAP, {'YEAR'})));
VAR.month = DATASET_VAR.TSERIES(VAR.smpl_min_VAR:VAR.smpl_max_VAR, ...
            cell2mat(values(DATASET_VAR.MAP, {'MONTH'})));

%% Estimate reduced-form VAR(p)
X       = lagmatrix(VAR.vars, 1:VAR.p);
X       = X(VAR.p+1:end, :);
Y       = VAR.vars(VAR.p+1:end, :);
VAR.bet = [X ones(VAR.T,1)] \ Y;
VAR.res = Y - [X ones(VAR.T,1)] * VAR.bet;

%% Define volatility regimes
% VAR data start: 1979:7. With p=12, residual row 1 is 1980:7. Therefore, high-volatility regime: 1980:7-1983:12. 
% Low-volatility regime: 1984:1-2012:6.
n_H = 42;
n_L = VAR.T - n_H;

fprintf('  [Hetero] Regime H (1980:7-1983:12): %d obs\n', n_H);
fprintf('  [Hetero] Regime L (1984:1-2012:6):  %d obs\n', n_L);

res_H   = VAR.res(1:n_H, :);
res_L   = VAR.res(n_H+1:end, :);
Sigma_H = (res_H'*res_H) / (n_H - 1);
Sigma_L = (res_L'*res_L) / (n_L - 1);

% Center bootstrap innovations within each regime. The covariance matrices above use the 
% fitted VAR residuals directly, but the residual bootstrap should generate zero-mean shocks separately in each 
% volatility regime.
res_H_boot = res_H - mean(res_H, 1);
res_L_boot = res_L - mean(res_L, 1);

%% Identify impact vector
[VAR.b1, VAR.hetero_B, eigvals_sorted, mp_col, diagL_sorted] = ...
    local_hetero_impact(Sigma_H, Sigma_L);

% selected_lambda is the eigenvalue (H/L variance ratio) of the MP shock.
selected_lambda = eigvals_sorted(mp_col);
eig_gaps = abs(eigvals_sorted - selected_lambda);
% exclude the MP shock itself from the gap calculation
eig_gaps(mp_col) = Inf;
% if two eigenvalues are close, the shocks are hard to tell apart.
eig_ratios = max(selected_lambda ./ eigvals_sorted, ...
                 eigvals_sorted ./ selected_lambda);
 % exclude self-comparison
eig_ratios(mp_col) = Inf;

% Store diagnostics for reporting and plotting.
VAR.hetero_eigvals       = eigvals_sorted;
VAR.hetero_mp_col        = mp_col;
VAR.hetero_selected_eval = selected_lambda;
VAR.hetero_diagL         = diagL_sorted;
VAR.hetero_min_abs_gap   = min(eig_gaps);
% main identification quality diagnostic
VAR.hetero_nearest_ratio = min(eig_ratios); 
VAR.hetero_n_H           = n_H;
VAR.hetero_n_L           = n_L;

% Keep these names for compatibility with existing plotting/printing code. This is an eigenvalue-separation diagnostic, 
% not a first-stage F-statistic.
VAR.F_m     = VAR.hetero_nearest_ratio;
VAR.F_m_rob = VAR.F_m;
VAR.R2_m    = NaN;

fprintf('  [Hetero] Eigenvalues (variance ratios H/L): ');
fprintf('%.3f  ', eigvals_sorted);
fprintf('\n');
fprintf('  [Hetero] Selected MP eigenvalue: %.3f (column %d)\n', ...
        selected_lambda, mp_col);
fprintf('  [Hetero] Nearest eigenvalue ratio for selected shock: %.2f\n', ...
        VAR.hetero_nearest_ratio);

%% Impulse responses
buf = max(max(VAR.term_spreads_matur), ...
          max(VAR.real_rates_init + VAR.real_rates_matur - 1));
irh_ext = VAR.irhor + buf;
irs = zeros(VAR.p + irh_ext, VAR.n);
irs(VAR.p+1,:) = VAR.b1';

for jj = 2:irh_ext
    lvars = irs(VAR.p+jj-1:-1:jj, :)';
    irs(VAR.p+jj,:) = lvars(:)' * VAR.bet(1:VAR.p*VAR.n, :);
end
VAR.irs = irs(VAR.p+1:VAR.p+VAR.irhor, :);

%% Split-regime residual bootstrap
% Resample residuals separately within each volatility regime so the bootstrap preserves the heteroskedasticity structure for the identification.
fprintf('  [Hetero] Bootstrap (%d draws, split i.i.d.)...\n', nboot);

all_irs = zeros(VAR.irhor * VAR.n, nboot);
jj = 1;
attempts = 0;
max_attempts = max(100*nboot, nboot + 1000);

while jj <= nboot
    attempts = attempts + 1;
    if attempts > max_attempts
        error('doHeteroSVAR:bootstrapFailed', ...
              'Too many failed heteroskedasticity bootstrap draws.');
    end

 % Draw with replacement separately in each regime, then stack.
    idx_H = randi(n_H, n_H, 1);
    idx_L = randi(n_L, n_L, 1);
    resb  = [res_H_boot(idx_H,:); res_L_boot(idx_L,:)];

% Reconstruct bootstrap data from true VAR coefficients and resampled shocks.
    varsb = zeros(VAR.p + VAR.T, VAR.n);
    varsb(1:VAR.p,:) = VAR.vars(1:VAR.p, :);
    for t = VAR.p+1 : VAR.p+VAR.T
        lvars = varsb(t-1:-1:t-VAR.p, :)';
        varsb(t,:) = lvars(:)'*VAR.bet(1:VAR.p*VAR.n,:) + ...
                     VAR.bet(VAR.p*VAR.n+1:end,:) + resb(t-VAR.p,:);
    end

% Re-estimate the VAR on bootstrap data to get new regime covariances.
    Xb    = lagmatrix(varsb, 1:VAR.p);
    Xb    = Xb(VAR.p+1:end,:);
    Yb    = varsb(VAR.p+1:end,:);
    betb  = [Xb ones(VAR.T,1)] \ Yb;
    resb2 = Yb - [Xb ones(VAR.T,1)] * betb;

    resb_H   = resb2(1:n_H, :);
    resb_L   = resb2(n_H+1:end, :);
    Sigma_Hb = (resb_H'*resb_H) / (n_H - 1);
    Sigma_Lb = (resb_L'*resb_L) / (n_L - 1);

% Re-identify the MP shock on bootstrap covariances and skip degenerate draws where the eigensystem is ill-conditioned.
    try
        b1_b = local_hetero_impact(Sigma_Hb, Sigma_Lb);
    catch
        continue
    end

% Compute bootstrap IRFs using the same companion-form recursion as above.
    irsb = zeros(VAR.p + irh_ext, VAR.n);
    irsb(VAR.p+1,:) = b1_b';
    for t = 2:irh_ext
        lvars = irsb(VAR.p+t-1:-1:t, :)';
        irsb(VAR.p+t,:) = lvars(:)' * betb(1:VAR.p*VAR.n,:);
    end
    irs_b = irsb(VAR.p+1:VAR.p+VAR.irhor, :);

    if any(~isfinite(irs_b(:)))
        continue
    end

    all_irs(:, jj) = irs_b(:);
    jj = jj + 1;
end

% Naive percentile CI across valid draws
VARbs.irs = all_irs;
qL = quantile(all_irs', (1-clevel/100)/2, 1);
qH = quantile(all_irs', 1-(1-clevel/100)/2, 1);
VARbs.irsL = reshape(qL(:), VAR.irhor, VAR.n);
VARbs.irsH = reshape(qH(:), VAR.irhor, VAR.n);

fprintf('  [Hetero] Done. Selected-shock nearest eigenvalue ratio: %.2f\n', ...
        VAR.F_m);
end

function [b1, B, eigvals_sorted, mp_col, diagL_sorted] = ...
    local_hetero_impact(Sigma_H, Sigma_L)

% Recover the impact matrix from the generalized eigenvector diagonalizer.
Sigma_H = (Sigma_H + Sigma_H') / 2;
Sigma_L = (Sigma_L + Sigma_L') / 2;

[Q, D] = eig(Sigma_H, Sigma_L);
eigvals = real(diag(D));
Q = real(Q);

if any(~isfinite(eigvals)) || any(~isfinite(Q(:))) || rcond(Q) < 1e-10
    error('doHeteroSVAR:badEigenSystem', ...
          'Generalized eigensystem is ill-conditioned.');
end

[eigvals_sorted, idx] = sort(eigvals, 'descend');
Q = Q(:, idx);

diagL_sorted = real(diag(Q' * Sigma_L * Q));
if any(diagL_sorted <= 0) || any(~isfinite(diagL_sorted))
    error('doHeteroSVAR:badNormalisation', ...
          'Low-regime covariance is not positive in eigenvector basis.');
end

% Recover impact matrix B = inv(Q') * sqrt(diag(Q'*Sigma_L*Q)) and normalise each column so that low-regime structural variances are 1,
% to make eigenvalues interpretable as variance ratios for each shock
B = (Q') \ diag(sqrt(diagL_sorted));

[~, mp_col] = max(abs(B(1,:)));
b1 = B(:, mp_col);
if b1(1) < 0
    b1 = -b1;
    B(:, mp_col) = -B(:, mp_col);
end

if any(~isfinite(b1))
    error('doHeteroSVAR:badImpactVector', ...
          'Recovered impact vector contains non-finite values.');
end
end
