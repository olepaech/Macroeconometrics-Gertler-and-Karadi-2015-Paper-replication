function plot_comparison_MPI(VAR_GK, VARbs_GK, VAR_MPI, VARbs_MPI)
% plot_comparison_MPI Overlay GK baseline (FF4) and MPI proxy-SVAR IRFs.

n = VAR_GK.n;
irh = VAR_GK.irhor;
x = (1:irh)';
labs = VAR_GK.select_vars_label;

col_gk  = [0 0 0];
col_mpi = [0.05 0.45 0.05];    
band_gk  = [0.82 0.82 0.82];   
band_mpi = [0.75 0.92 0.75];   

fig = figure('Color','w','Position',[100 100 820 460]);
set(fig,'DefaultAxesFontSize',8,'DefaultTextFontSize',8);

for k = 1:n
    ax = subplot(2, 3, k);

    lo_gk  = VARbs_GK.irsL(:, k, 1);
    hi_gk  = VARbs_GK.irsH(:, k, 1);
    ir_gk  = VAR_GK.irs(:, k, 1);

    lo_mpi = VARbs_MPI.irsL(:, k, 1);
    hi_mpi = VARbs_MPI.irsH(:, k, 1);
    ir_mpi = VAR_MPI.irs(:, k, 1);

    ylo = min([lo_gk; lo_mpi]);
    yhi = max([hi_gk; hi_mpi]);
    mg = 0.05 * max(abs(yhi - ylo), 1e-6);
% GK band drawn first , MPI on top semi-transparent to keep both CI regions visible where they overlap
    fill([x; flipud(x)], [hi_gk; flipud(lo_gk)], band_gk, ...
         'EdgeColor','none','FaceAlpha',0.65);
    hold on;
    fill([x; flipud(x)], [hi_mpi; flipud(lo_mpi)], band_mpi, ...
         'EdgeColor','none','FaceAlpha',0.50);

    plot(x, hi_gk,  '--', 'Color', col_gk,  'LineWidth', 0.7);
    plot(x, lo_gk,  '--', 'Color', col_gk,  'LineWidth', 0.7);
    plot(x, hi_mpi, '--', 'Color', col_mpi, 'LineWidth', 0.7);
    plot(x, lo_mpi, '--', 'Color', col_mpi, 'LineWidth', 0.7);

    h_gk  = plot(x, ir_gk,  '-',  'Color', col_gk,  'LineWidth', 1.8);
    h_mpi = plot(x, ir_mpi, '--', 'Color', col_mpi, 'LineWidth', 1.8);
    yline(0, ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.7);

    ylim([ylo - mg, yhi + mg]);
    xlim([1 irh]);
    title(labs{k}, 'FontWeight','bold','FontSize',9);
    xlabel('Months','FontSize',8);
    ylabel('%','FontSize',8);
    set(ax,'XGrid','on','YGrid','off','Box','on', ...
           'TickDir','out','LineWidth',0.5);

    if k == 1
        legend([h_gk, h_mpi], {'GK Baseline (FF4, 1979:7-2012:6)', ...
                                'MPI Instrument (1991:1-2009:12)'}, ...
               'Location','northeast','FontSize',7,'Box','off');
    end
    hold off;
end

sgtitle(['GK Baseline vs. MPI Instrument Proxy-SVAR' newline ...
         'Black = GK (FF4)  |  Green = MPI  |  ' ...
         'Shading = 95% wild-bootstrap CI'], ...
        'FontSize', 8);

savefig_pdf(fig, '../output/Figure7_Comparison_GK_MPI');
end
