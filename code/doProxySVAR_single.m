function VAR = doProxySVAR_single(VAR)
% Proxy-SVAR identification. Estimates the reduced-form VAR on the full sample, then recovers
% monetary policy shock column using the external instrument via TSLS and a covariance-based scale step.
% T_m_end is the number of tail periods in the VAR that have no instrument coverage. 
% For FF4 and JK this is 0 so the instrument runs to the VAR end. For MPI it is 30 because Miranda-Agrippino & Ricco ends at
% 2009:12 while the VAR runs to 2012:6. VAR coefficients are still estimated on the full sample, 
% but identification only uses the 1991:1-2009:12 sub-window.

 X      = lagmatrix(VAR.vars,1:VAR.p);
 X      = X(VAR.p+1:end,:);
 Y      = VAR.vars(VAR.p+1:end,:);
 [VAR.T,VAR.n] = size(Y);
 [VAR.T_m,VAR.n_m] = size(VAR.proxies);
 % switch_extern enables augmenting the VAR with external interest-rate series (term spreads, real rates etc.) as in GKs original code. 
 % Set to 0 in this replication.
 if VAR.switch_extern==1
      VAR.n_e= length(VAR.extern_vars);
      for gg=1:VAR.n_e
        Y_e{1,gg}    = [VAR.vars(VAR.smpl_min_VAR_e(1,gg)-VAR.smpl_min_VAR+VAR.p+1:end,:) VAR.extern{1,gg}(VAR.p+1:end,:)];
        X_e{1,gg}    = lagmatrix([VAR.vars(VAR.smpl_min_VAR_e(1,gg)-VAR.smpl_min_VAR+1:end,:) VAR.extern{1,gg}],1:VAR.p);
        X_e{1,gg}    = X_e{1,gg}(VAR.p+1:end,:);
        VAR.T_e(1,gg)   = size(X_e{1,gg},1);
        VAR.T_m_e(1,gg) = min(VAR.T_m,VAR.T_e(1,gg));
      end;
      VAR.n_e= length(VAR.extern_vars);
      VAR.n_ts  =   length(VAR.term_spreads);
      VAR.n_er  =   length(VAR.excess_return);
      VAR.n_rr  =   length(VAR.real_rates);
      if VAR.switch_exp==1
        VAR.n_exp =   length(VAR.exp_rates);
      end;
 end;
 % number of proxies
 VAR.k  = 1;
 VAR.m  = VAR.proxies(1:end,:);
 
%% Run VAR
% Stack the regressors and a constant column, solve the normal equations. Intercept 
% is the last row of VAR.bet.
VAR.bet=[X ones(length(X),1)]\Y;
VAR.res = Y-[X ones(length(X),1)]*VAR.bet;
        
if VAR.switch_extern==1
    for gg=1:VAR.n_e
        VAR.bet_e{1,gg}=[X_e{1,gg} ones(size(X_e{1,gg},1),1)]\Y_e{1,gg}; 
        VAR.res_e{1,gg}= Y_e{1,gg}-[X_e{1,gg} ones(size(X_e{1,gg},1),1)]*VAR.bet_e{1,gg};
    end;
end;
      
%% Identification step

% Only the instrument sub-sample is used for identification. Rows T-T_m-T_m_end+1 through T-T_m_end select the T_m
% residuals that align with the instrument. When T_m_end > 0 we shift window away from the VAR end to skip the uncovered tail.
% T_m minus the n*p + 1 estimated parameters as denominator.
VAR.Sigma_m = (VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,:)'*VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,:))/(VAR.T_m-VAR.n*VAR.p-1);
if VAR.switch_extern==1
    for gg=1:VAR.n_e
        VAR.Sigma_m_e{1,gg} = (VAR.res_e{1,gg}(VAR.T_e(1,gg)-VAR.T_m_e(1,gg)-VAR.T_m_end+1:VAR.T_e(1,gg)-VAR.T_m_end,:)'*...
            VAR.res_e{1,gg}(VAR.T_e(1,gg)-VAR.T_m_e(1,gg)-VAR.T_m_end+1:VAR.T_e(1,gg)-VAR.T_m_end,:))/(VAR.T_m_e(1,gg)-(VAR.n+1)*VAR.p-1);           
    end;
end;

%% First-stage
% Regress each equation's residual on [1, instrument]. Phib(2,:) contains the slope 
% coefficients. Key for relevance is whether Phib(2,1) != 0. We measure this by F_m and F_m_rob.
Phib = [ones(VAR.T_m,1) VAR.m]\VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,:);
if VAR.switch_extern==1
    for gg=1:VAR.n_e
        Phib_e{1,gg} = [ones(VAR.T_m_e(1,gg),1) VAR.m(VAR.T_m-VAR.T_m_e(1,gg)+1:end,:)]\VAR.res_e{1,gg}(VAR.T_e(1,gg)-VAR.T_m_e(1,gg)-VAR.T_m_end+1:VAR.T_e(1,gg)-VAR.T_m_end,:);
    end;
end;
Res_m = VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,:)-[ones(VAR.T_m,1) VAR.m]*Phib;
% Demean the first equation's residual — used as SST in the classical F-stat.
Res_const   =   VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,1)-ones(VAR.T_m,1)*(ones(VAR.T_m,1)\VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,1));
XX_m    =   [ones(VAR.T_m,1) VAR.m];
% Heteroskedasticity-robust SE for the first-stage coefficient. S accumulates the outer product of 
% scores weighted by squared residuals. Avar = (X'X)^{-1} * S * (X'X)^{-1} is the asymptotic variance matrix.
% RR_m selects only the instrument slope rows. For the robust F we follow Montiel Olea, Stock & Watson (2021) like GK.
SS_m  =   zeros(VAR.n_m+1,VAR.n_m+1);
for ii=1:VAR.T_m
    SS_m  =   SS_m+1/VAR.T_m*XX_m(ii,:)'*XX_m(ii,:)*Res_m(ii,1)^2;
end;
Avarb_m     =   inv(1/VAR.T_m*XX_m'*XX_m)*SS_m*inv(1/VAR.T_m*XX_m'*XX_m);
RR_m     =   [zeros(VAR.n_m,1) eye(VAR.n_m)];  % restriction: picks only instrument slopes
WW_m    =   VAR.T_m*(RR_m*Phib(:,1))'*inv(RR_m*Avarb_m*RR_m')*(RR_m*Phib(:,1));
VAR.F_m_rob     =   WW_m/VAR.n_m;  % divide by n_m to get F-stat (one instrument here)

SST_m = Res_const'*Res_const;
SSE_m = Res_m(:,1)'*Res_m(:,1);
VAR.F_m = ((SST_m-SSE_m)/VAR.n_m)/(SSE_m/(length(VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,1))-(VAR.n_m+1)));
VAR.R2_m = (1-SSE_m/(SST_m));
VAR.R2adj_m = VAR.R2_m-(VAR.n_m/((length(VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,1))-(VAR.n_m+1))))*(1-VAR.R2_m); 

%% TSLS second stage
% Use the uhat1 as the regressor for u2,...,un to get b21/b11. Drop row 1 since its the intercept
% and transpose to put ratios in rows 1..n-1.
uhat1           =   [ones(VAR.T_m,1) VAR.m]*Phib(:,1);
b21ib11_TSLS    =   [ones(VAR.T_m,1) uhat1]\VAR.res(VAR.T-VAR.T_m-VAR.T_m_end+1:VAR.T-VAR.T_m_end,2:end);
b21ib11_TSLS    =   b21ib11_TSLS(2:end,:)';  % (n-1)×1 vector of b_j1/b_11 ratios

b21ib11     =   b21ib11_TSLS;
if VAR.switch_extern==1
    for gg=1:VAR.n_e
           uhat1_temp = [ones(VAR.T_m_e(1,gg),1) VAR.m(VAR.T_m-VAR.T_m_e(1,gg)+1:end,:)]*Phib_e{1,gg}(:,1);
           b21ib11_TSLS_e{1,gg}  =   [ones(VAR.T_m_e(1,gg),1) uhat1_temp]\VAR.res_e{1,gg}(VAR.T_e(1,gg)-VAR.T_m_e(1,gg)-VAR.T_m_end+1:VAR.T_e(1,gg)-VAR.T_m_end,2:end);
           b21ib11_TSLS_e{1,gg}  =   b21ib11_TSLS_e{1,gg}(2:end,:)';
           b21ib11_e{1,gg} = b21ib11_TSLS_e{1,gg};
    end;
end;
% TSLS gives b21/b11 but not the scale. We use the partition of Sigma_m: Sig11 = b11^2 + b12*b12' so b11^2 = Sig11 - b12*b12'
% ZZp is Var(u2 - (b21/b11)*u1), the residual covariance after removing the MP channel
Sig11   = VAR.Sigma_m(1:VAR.k,1:VAR.k);
Sig21   = VAR.Sigma_m(VAR.k+1:VAR.n,1:VAR.k);
Sig22   = VAR.Sigma_m(VAR.k+1:VAR.n,VAR.k+1:VAR.n);
ZZp     = b21ib11*Sig11*b21ib11'-(Sig21*b21ib11'+b21ib11*Sig21')+Sig22;
b12b12p = (Sig21- b21ib11*Sig11)'*(ZZp\(Sig21- b21ib11*Sig11));
b11b11p = Sig11-b12b12p;
% positive root if GS1 > 0 sign normalisation is done upstream
b11 = sqrt(b11b11p); 
% full n×1 impact vector for the MP shock
VAR.b1 = [b11; b21ib11*b11];  
VAR.Phib = Phib;
if VAR.switch_extern==1
    for gg=1:VAR.n_e
            Sig11_temp   = VAR.Sigma_m_e{1,gg}(1:VAR.k,1:VAR.k);
            Sig21_temp   = VAR.Sigma_m_e{1,gg}(VAR.k+1:end,1:VAR.k);
            Sig22_temp   = VAR.Sigma_m_e{1,gg}(VAR.k+1:end,VAR.k+1:end);
            ZZp_temp     = b21ib11_e{1,gg}*Sig11_temp*b21ib11_e{1,gg}'-(Sig21_temp*b21ib11_e{1,gg}'+b21ib11_e{1,gg}*Sig21_temp')+Sig22_temp;
            b12b12p_temp = (Sig21_temp- b21ib11_e{1,gg}*Sig11_temp)'*(ZZp_temp\(Sig21_temp- b21ib11_e{1,gg}*Sig11_temp));
            b11b11p_temp = Sig11_temp-b12b12p_temp;
            b11_e{1,gg} = sqrt(b11b11p_temp);
            VAR.b1_e{1,gg} = [b11_e{1,gg}; b21ib11_e{1,gg}*b11_e{1,gg}];
    end;
end;

%% Impulse Responses
% Row p+1 holds the period-0 impact. Rows 1..p are a zero buffer to provide the lagged values 
% needed to start the recursion.
irs(VAR.p+1,:) = VAR.b1(:,1);

if VAR.switch_extern==1
    for gg=1:VAR.n_e
        irs_e_all{1,gg}(VAR.p+1,:) = VAR.b1_e{1,gg}(:,1);
        irs_e(VAR.p+1,gg) = VAR.b1_e{1,gg}(VAR.n+1,1);
    end;
end;
% Companion-form recursion. lvars stacks the p most recent IRF rows in reverse order, then multiplies by the OLS slope block.
% The +max(...) extension computes extra horizons needed for term-spread and real-rate calculations
for jj=2:VAR.irhor+max(max(VAR.term_spreads_matur),max(VAR.real_rates_init+VAR.real_rates_matur-1))
    lvars = (irs(VAR.p+jj-1:-1:jj,:))';
    irs(VAR.p+jj,:) = lvars(:)'*VAR.bet(1:VAR.p*VAR.n,:);
end
if VAR.switch_extern==1
    for gg=1:VAR.n_e
        for jj=2:VAR.irhor+max(max(VAR.term_spreads_matur),max(VAR.real_rates_init+VAR.real_rates_matur-1))
            lvars_temp = irs_e_all{1,gg}(VAR.p+jj-1:-1:jj,:)';
            irs_e_all{1,gg}(VAR.p+jj,:) = lvars_temp(:)'*VAR.bet_e{1,gg}(1:VAR.p*(VAR.n+1),:);
            irs_e(VAR.p+jj,gg)=irs_e_all{1,gg}(VAR.p+jj,VAR.n+1);
        end;
    end;
end;
VAR.irs   = irs(VAR.p+1:VAR.p+VAR.irhor,:);
if VAR.switch_extern==1
    VAR.irs_e = irs_e(VAR.p+1:VAR.p+VAR.irhor,:);
    for gg=1:VAR.n_e
        VAR.irs_e_all{1,gg}=irs_e_all{1,gg}(VAR.p+1:VAR.p+VAR.irhor,:);
    end;
    
    VAR.irs_e_matur = zeros(VAR.irhor,VAR.n_ts);
    for jj=1:VAR.n_ts
        nn=VAR.term_spreads_matur(1,jj)/12;
%calculates weighting for risk neutral yield estimation, average FF between 1979-2012: 5.67%
        weight_ts_vec=weight_vec(0.0567,nn);  
        for ii=1:VAR.irhor
            if (VAR.term_spreads(1,jj)-VAR.n)>0
                gg=VAR.term_spreads(1,jj)-VAR.n;
                switch VAR.monpol_FF
%if FF is not the the monpolshock, FF is the first external
                    case 'no'    
                        VAR.irs_e_matur(ii,jj) = weight_ts_vec*(irs_e(VAR.p+ii+VAR.term_spreads_init(1,jj)-1:VAR.p+ii+VAR.term_spreads_matur(1,jj)-1,1));
%pick FF from the VAR
                    case 'yes'
                        VAR.irs_e_matur(ii,jj) = weight_ts_vec*(irs_e_all{1,gg}(VAR.p+ii+VAR.term_spreads_init(1,jj)-1:VAR.p+ii+VAR.term_spreads_matur(1,jj)-1,1));
                end;
%term spread from the original VAR
            else 
                switch VAR.monpol_FF
%if FF is not the the monpolshock, FF is the first external
                    case 'no'    
                        VAR.irs_e_matur(ii,jj) = weight_ts_vec*(irs_e(VAR.p+ii+VAR.term_spreads_init(1,jj)-1:VAR.p+ii+VAR.term_spreads_matur(1,jj)-1,1));
                    case 'yes' 
%pick FF from the VAR
                        VAR.irs_e_matur(ii,jj) = weight_ts_vec*(irs(VAR.p+ii+VAR.term_spreads_init(1,jj)-1:VAR.p+ii+VAR.term_spreads_matur(1,jj)-1,1));
                end;
            end;
        end
    end;
%Pick the ones that I want to calculate as a term spread
    irs_all     =   [VAR.irs VAR.irs_e];
    if ~isempty(VAR.term_spreads)
        VAR.irs_ts=irs_all(:,VAR.term_spreads)-VAR.irs_e_matur;
    end;
%Pick the ones to calculate excess premia
    if ~isempty(VAR.term_spreads)
        VAR.irs_er=irs_all(:,VAR.excess_return)+VAR.irs_ts(:,VAR.excess_return_matur);
    end;
    VAR.irs_infl = zeros(VAR.irhor,VAR.n_rr);
%Calculate average expected inflation rates
    for jj=1:VAR.n_rr
        nn=VAR.real_rates_matur(1,jj)/12;
%calculates weighting for risk neutral yield estimation, average infl between 1979-2012
        weight_infl_vec=weight_vec(0.034968,nn);  
        for ii=1:VAR.irhor
            if (VAR.real_rates(1,jj)-VAR.n)>0
                gg=VAR.real_rates(1,jj)-VAR.n;
                VAR.irs_bkeven(ii,jj) = weight_infl_vec*(irs_e_all{1,gg}(VAR.p+ii+VAR.real_rates_init(1,jj):VAR.p+ii+VAR.real_rates_init(1,jj)-1+VAR.real_rates_matur(1,jj),2)-irs_e_all{1,gg}(VAR.p+ii+VAR.real_rates_init(1,jj)-1:VAR.p+ii+VAR.real_rates_init(1,jj)-1+VAR.real_rates_matur(1,jj)-1,2))*12;  %Forward looking Annualized CPI is the second
            else 
%pick infl from the original VAR
                VAR.irs_bkeven(ii,jj) = weight_infl_vec*(irs(VAR.p+ii+VAR.real_rates_init(1,jj):VAR.p+ii+VAR.real_rates_init(1,jj)-1+VAR.real_rates_matur(1,jj),2)-irs(VAR.p+ii+VAR.real_rates_init(1,jj)-1:VAR.p+ii+VAR.real_rates_init(1,jj)-1+VAR.real_rates_matur(1,jj)-1,2))*12;  %Forward looking Annualized CPI is the second
            end;
        end;
    end
%Pick the ones to calculate real rates
    if ~isempty(VAR.real_rates)
        VAR.irs_rr=irs_all(:,VAR.real_rates)-VAR.irs_bkeven;
    end;
    if VAR.switch_exp==1
%Create expectations
    irs_all_ext     =   [irs irs_e];
    VAR.irs_exp = zeros(VAR.irhor,VAR.n_exp);
    for ii=1:VAR.irhor
        for jj=1:VAR.n_exp
             VAR.irs_exp(ii,jj) = mean(irs_all_ext(VAR.p+ii:12:VAR.p+ii+VAR.exp_rates_matur(1,jj)-12,VAR.exp_rates(1,jj)));
        end;
    end
    end;
end;