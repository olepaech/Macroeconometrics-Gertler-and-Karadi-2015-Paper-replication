function savefig_pdf(fig, filepath)
% savefig_pdf  Save figure as PDF (vector) and PNG (preview).
% savefig_pdf(fig, filepath)
% filepath should be without extension, e.g. '../output/Figure1_GK'

set(fig, 'PaperPositionMode', 'auto');
set(fig, 'PaperUnits',        'inches');
% landscape-ish proportions to fit 2x3 subplot grid
set(fig, 'PaperSize',         [8.5 4.8]);  
% vector renderer: keeps lines sharp in PDF
set(fig, 'Renderer',          'painters'); 
drawnow;

print(fig, filepath, '-dpdf', '-bestfit', '-painters');
print(fig, filepath, '-dpng', '-r200', '-painters');

fprintf('  Saved: %s.pdf  and  %s.png\n', filepath, filepath);
end
