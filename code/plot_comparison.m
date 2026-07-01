function plot_comparison(VAR_GK, VARbs_GK, VAR_JK, VARbs_JK)
% plot_comparison  Overlay GK baseline and JK-inspired proxy-SVAR IRFs.

n = VAR_GK.n;
irh = VAR_GK.irhor;
x = (1:irh)';
labs = VAR_GK.select_vars_label;

col_gk = [0 0 0];
col_jk = [0.10 0.30 0.70];
band_gk = [0.82 0.82 0.82];
band_jk = [0.70 0.82 0.95];

fig = figure('Color','w','Position',[100 100 820 460]);
set(fig,'DefaultAxesFontSize',8,'DefaultTextFontSize',8);

for k = 1:n
    ax = subplot(2, 3, k);

    lo_gk = VARbs_GK.irsL(:, k, 1);
    hi_gk = VARbs_GK.irsH(:, k, 1);
    ir_gk = VAR_GK.irs(:, k, 1);

    lo_jk = VARbs_JK.irsL(:, k, 1);
    hi_jk = VARbs_JK.irsH(:, k, 1);
    ir_jk = VAR_JK.irs(:, k, 1);

    ylo = min([lo_gk; lo_jk]);
    yhi = max([hi_gk; hi_jk]);
    mg = 0.05 * max(abs(yhi - ylo), 1e-6);
% Draw GK band first, then JK on top semi-transparent so both CIs remain visible where they overlap.
    fill([x; flipud(x)], [hi_gk; flipud(lo_gk)], band_gk, ...
         'EdgeColor','none','FaceAlpha',0.65);
    hold on;
    fill([x; flipud(x)], [hi_jk; flipud(lo_jk)], band_jk, ...
         'EdgeColor','none','FaceAlpha',0.50);

    plot(x, hi_gk, '--', 'Color', col_gk, 'LineWidth', 0.7);
    plot(x, lo_gk, '--', 'Color', col_gk, 'LineWidth', 0.7);
    plot(x, hi_jk, '--', 'Color', col_jk, 'LineWidth', 0.7);
    plot(x, lo_jk, '--', 'Color', col_jk, 'LineWidth', 0.7);

    h_gk = plot(x, ir_gk, '-', 'Color', col_gk, 'LineWidth', 1.8);
    h_jk = plot(x, ir_jk, '--', 'Color', col_jk, 'LineWidth', 1.8);
    yline(0, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.7);

    ylim([ylo - mg, yhi + mg]);
    xlim([1 irh]);
    title(labs{k}, 'FontWeight','bold','FontSize',9);
    xlabel('Months','FontSize',8);
    ylabel('%','FontSize',8);
    set(ax,'XGrid','on','YGrid','off','Box','on', ...
           'TickDir','out','LineWidth',0.5);

    if k == 1
        legend([h_gk, h_jk], {'GK Baseline (FF4)', 'EBP-filtered FF4'}, ...
               'Location','northeast','FontSize',7,'Box','off');
    end
    hold off;
end

sgtitle(['GK Baseline vs. JK-Inspired Sign-Filtered Proxy-SVAR' newline ...
         'Black = GK (full FF4)  |  Blue = EBP-filtered FF4  |  ' ...
         'Shading = 95% wild-bootstrap CI'], ...
        'FontSize', 8);

savefig_pdf(fig, '../output/Figure5_Comparison_GK_JK');
end
