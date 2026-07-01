function plot_comparison_hetero(VAR_GK, VARbs_GK, VAR_HT, VARbs_HT)
% plot_comparison_hetero  Overlay GK baseline and heteroskedasticity ID.

n = VAR_GK.n;
irh = VAR_GK.irhor;
x = (1:irh)';
labs = VAR_GK.select_vars_label;

col_gk = [0 0 0];
col_ht = [0.65 0.10 0.10];
band_gk = [0.82 0.82 0.82];
band_ht = [0.95 0.78 0.78];

fig = figure('Color','w','Position',[100 100 820 460]);
set(fig,'DefaultAxesFontSize',8,'DefaultTextFontSize',8);

for k = 1:n
    ax = subplot(2, 3, k);

    lo_gk = VARbs_GK.irsL(:, k, 1);
    hi_gk = VARbs_GK.irsH(:, k, 1);
    lo_ht = VARbs_HT.irsL(:, k);
    hi_ht = VARbs_HT.irsH(:, k);
    ir_gk = VAR_GK.irs(:, k, 1);
    ir_ht = VAR_HT.irs(:, k);

    ylo = min([lo_gk; lo_ht]);
    yhi = max([hi_gk; hi_ht]);
    mg = 0.05 * max(abs(yhi - ylo), 1e-6);

% GK band first, then hetero on top semi-transparent so the overlap region is still readable.
    fill([x; flipud(x)], [hi_gk; flipud(lo_gk)], band_gk, ...
         'EdgeColor','none','FaceAlpha',0.7);
    hold on;
    fill([x; flipud(x)], [hi_ht; flipud(lo_ht)], band_ht, ...
         'EdgeColor','none','FaceAlpha',0.5);

    plot(x, hi_gk, '--', 'Color', col_gk, 'LineWidth', 0.7);
    plot(x, lo_gk, '--', 'Color', col_gk, 'LineWidth', 0.7);
    plot(x, hi_ht, '--', 'Color', col_ht, 'LineWidth', 0.7);
    plot(x, lo_ht, '--', 'Color', col_ht, 'LineWidth', 0.7);

    h_gk = plot(x, ir_gk, '-', 'Color', col_gk, 'LineWidth', 1.8);
    h_ht = plot(x, ir_ht, '-.', 'Color', col_ht, 'LineWidth', 1.8);
    yline(0, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.7);

    ylim([ylo - mg, yhi + mg]);
    xlim([1 irh]);
    title(labs{k}, 'FontWeight','bold','FontSize',9);
    xlabel('Months','FontSize',8);
    ylabel('%','FontSize',8);
    set(ax,'XGrid','on','YGrid','off','Box','on', ...
           'TickDir','out','LineWidth',0.5);

    if k == n
        legend([h_gk, h_ht], ...
               {'GK Baseline (proxy-SVAR, FF4)', ...
                'Heteroskedasticity (Great Moderation break)'}, ...
               'Location','southwest','FontSize',7,'Box','off');
    end
    hold off;
end

sgtitle(sprintf(['GK Baseline vs. Identification through Heteroskedasticity\n' ...
                 'Black = GK (95%% wild-bootstrap CI)  |  ' ...
                 'Red = Hetero (95%% split i.i.d. bootstrap CI)  |  ' ...
                 'Nearest eigenvalue ratio: %.2f'], VAR_HT.F_m), ...
        'FontSize', 7);

savefig_pdf(fig, '../output/Figure4_Comparison_GK_Hetero');
end
