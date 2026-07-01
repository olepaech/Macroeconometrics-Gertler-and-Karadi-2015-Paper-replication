function plot_GK_baseline(VAR, VARbs)
% plot_GK_baseline  Plot GK proxy-SVAR baseline IRFs.

n = VAR.n;
irh = VAR.irhor;
x = (1:irh)';
labs = VAR.select_vars_label;

col_line = [0 0 0];
col_band = [0.82 0.82 0.82];

fig = figure('Color','w','Position',[100 100 820 460]);
set(fig,'DefaultAxesFontSize',8,'DefaultTextFontSize',8);

for k = 1:n
    ax = subplot(2, 3, k);

    lo = VARbs.irsL(:, k, 1);
    hi = VARbs.irsH(:, k, 1);
    ir = VAR.irs(:, k, 1);

    ylo = min(lo);
    yhi = max(hi);
    mg = 0.05 * max(abs(yhi - ylo), 1e-6);  

% Draw the shaded band first so the IRF line appears on top of it.
    fill([x; flipud(x)], [hi; flipud(lo)], col_band, ...
         'EdgeColor','none','FaceAlpha',1);
    hold on;
    plot(x, hi, '--', 'Color', col_line, 'LineWidth', 0.8);
    plot(x, lo, '--', 'Color', col_line, 'LineWidth', 0.8);
    plot(x, ir, '-', 'Color', col_line, 'LineWidth', 1.8);
    yline(0, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.7);

    ylim([ylo - mg, yhi + mg]);
    xlim([1 irh]);
    title(labs{k}, 'FontWeight','bold','FontSize',9);
    xlabel('Months','FontSize',8);
    ylabel('%','FontSize',8);
    set(ax,'XGrid','on','YGrid','off','Box','on', ...
           'TickDir','out','LineWidth',0.5);
    hold off;
end

sgtitle(sprintf(['GK Baseline: Proxy-SVAR with FF4 Instrument\n' ...
                 'F = %.2f  |  Robust F = %.2f  |  R^2 = %.4f  |  ' ...
                 'Sample: 1979:7-2012:6  |  95%% wild-bootstrap CI'], ...
                VAR.F_m, VAR.F_m_rob, VAR.R2_m), ...
        'FontSize', 8);

savefig_pdf(fig, '../output/Figure1_GK_Baseline');
end
