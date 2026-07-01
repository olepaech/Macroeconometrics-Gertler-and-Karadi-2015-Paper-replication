function plot_hetero_baseline(VAR, VARbs)
% plot_hetero_baseline  Plot heteroskedasticity identification IRFs.

n = VAR.n;
irh = VAR.irhor;
x = (1:irh)';
labs = VAR.select_vars_label;

col_line = [0.65 0.10 0.10];
col_band = [0.95 0.80 0.80];

fig = figure('Color','w','Position',[100 100 820 460]);
set(fig,'DefaultAxesFontSize',8,'DefaultTextFontSize',8);

for k = 1:n
    ax = subplot(2, 3, k);

    lo = VARbs.irsL(:, k);
    hi = VARbs.irsH(:, k);
    ir = VAR.irs(:, k);

    ylo = min(lo);
    yhi = max(hi);
    mg = 0.05 * max(abs(yhi - ylo), 1e-6);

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

sgtitle(sprintf(['Identification through Heteroskedasticity\n' ...
                 'Great Moderation break (1984:1)  |  ' ...
                 'Nearest eigenvalue ratio: %.2f  |  ' ...
                 '95%% split i.i.d. bootstrap CI'], VAR.F_m), ...
        'FontSize', 8);

savefig_pdf(fig, '../output/Figure3_Hetero_Baseline');
end
