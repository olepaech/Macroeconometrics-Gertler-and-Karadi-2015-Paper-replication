function VARbs = doProxySVARbootstrap_JK(VAR, u_EBP_orig, ff4_raw, nboot, clevel)
% =========================================================================
% doProxySVARbootstrap_JK.m
% Wild bootstrap for the JK sign-restriction filtered proxy-SVAR.
% In each bootstrap draw:
%   1. Apply Rademacher multipliers to residuals and reconstruct data
%   2. Re-estimate the reduced-form VAR on bootstrap data to get new
%      EBP residuals.
%   3. Apply the JK sign filter using the SAME raw FF4 series multiplied by the SAME Rademacher draw:
%         ff4_b = ff4_raw * rr  Then zero out CBI dates: where sign(ff4_b) ≠ sign(u_EBP_b).
%   4. Run doProxySVAR_single with the filtered bootstrap instrument.
% Then naive percentile CI across draws to match GK's bootstrap convention.
% =========================================================================

jj  = 1;
res = detrend(VAR.res, 'constant');

while jj <= nboot

    % Rademacher draws
    rr    = 1 - 2*(rand(VAR.T, 1) > 0.5);
    resb  = (res .* (rr * ones(1, VAR.n)))';
    % Reconstruct bootstrap data
    varsb = zeros(VAR.p + VAR.T, VAR.n);
    varsb(1:VAR.p, :) = VAR.vars(1:VAR.p, :);
    for j = VAR.p+1 : VAR.p+VAR.T
        lvars = (varsb(j-1:-1:j-VAR.p, :))';
        varsb(j,:) = lvars(:)'*VAR.bet(1:VAR.p*VAR.n,:) + ...
                     VAR.bet(VAR.p*VAR.n+1:end,:) + resb(:,j-VAR.p)';
    end
    % Re-estimate OLS on bootstrap data to get bootstrap EBP residual
    Xb    = lagmatrix(varsb, 1:VAR.p);
    Xb    = Xb(VAR.p+1:end, :);
    Yb    = varsb(VAR.p+1:end, :);
    betb  = [Xb ones(size(Xb,1),1)] \ Yb;
    resb2 = Yb - [Xb ones(size(Xb,1),1)] * betb;
    % Bootstrap EBP residual in instrument sample
    res_inst_b = resb2(VAR.T - VAR.T_m - VAR.T_m_end + 1 : ...
                       VAR.T - VAR.T_m_end, :);
    u_EBP_b    = res_inst_b(:, 4);
    % Bootstrap instrument: multiply by same Rademacher draw
    rr_inst  = rr(VAR.T - VAR.T_m - VAR.T_m_end + 1 : VAR.T - VAR.T_m_end);
    ff4_b    = ff4_raw .* rr_inst;
    % Apply JK filter on bootstrap instrument
    active_b = (ff4_raw ~= 0);
    is_CBI_b = active_b & (sign(ff4_b) ~= sign(u_EBP_b));
    ff4_b(is_CBI_b) = 0;
    % Skip draws where the JK filter zeros out almost everything, with fewer than 5 active dates the first-stage regression is 
    % effectively unidentified.
    if sum(ff4_b ~= 0) < 5
        continue
    end
    % Run proxy-SVAR on bootstrap draw
    VARBS          = VAR;
    VARBS.vars     = varsb;
    VARBS.proxies  = ff4_b;
    VARBS = doProxySVAR_single(VARBS);
    if any(~isfinite(VARBS.irs(:)))
        continue
    end
    VARbs.irs(:, jj, 1) = VARBS.irs(:);
    jj = jj + 1;
end
% Naive percentile CI
qL = quantile(VARbs.irs(:,:,1)', (1-clevel/100)/2, 1);
qH = quantile(VARbs.irs(:,:,1)', 1-(1-clevel/100)/2, 1);
VARbs.irsL(:,:,1) = reshape(qL(:), VAR.irhor, VAR.n);
VARbs.irsH(:,:,1) = reshape(qH(:), VAR.irhor, VAR.n);
end
