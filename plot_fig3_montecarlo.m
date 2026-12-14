% PLOT_FIG3_MONTECARLO  Fig. 3 of the paper: Monte Carlo study on the riser slug model.
% Run mc_proposed.m and mc_artref.m first. All settings are fixed to the paper.
% 10 data records x 12 switch-on points = 120 runs per controller and noise level {0, 0.05, 0.2} bar.
% Each run is summarised over its last 40 steps:
%   offset = mean(p) - y_e [bar]  (where the loop comes to rest)       -> top row
%   p std  = std(p)        [bar]  (remaining oscillation / noise)      -> bottom row
% A run counts as settled if p std < 5 % of the limit-cycle amplitude.
% Prints the summary table T and leaves it in the workspace.

%% load results
noises = [0 0.05 0.2];
M = struct('key', {'PROP','AR-LC','AR-OR'}, 'yref', {'','lcmean','true'}, ...
           'lab', {'proposed','art. ref., y^{ref} = LC mean','art. ref., y^{ref} = y_e'}, ...
           'col', {[0 .447 .741],[.494 .184 .556],[.85 .325 .098]});
Rp = load('mc_proposed_out.mat');  Ra = load('mc_artref_out.mat');  LCamp = Rp.LCamp;
D = struct();
for im = 1:numel(M)
    for in = 1:numel(noises)
        if im == 1, sel = Rp.noise == noises(in);                       r = Rp;
        else,       sel = Ra.noise == noises(in) & strcmp(Ra.yref, M(im).yref);  r = Ra; end
        D(im,in).yo = r.yoff(sel);  D(im,in).ys = r.ystd(sel);
    end
end
tol = 0.05*LCamp;

%% summary table
rows = {};
for im = 1:numel(M)
    for in = 1:numel(noises)
        d = D(im,in);
        rows(end+1,:) = {M(im).key, noises(in), numel(d.yo), sum(d.ys < tol), ...
            median(d.yo), min(d.yo), max(d.yo), median(d.ys)};  
    end
end
T = cell2table(rows, 'VariableNames', {'method','noise_bar','runs','settled', ...
    'off_med','off_min','off_max','pstd_med'});
fprintf('LC amplitude %.2f bar, settled if p std < %.3f bar\n', LCamp, tol);
disp(T)

%% figure: offset (top) and p std (bottom), one column per noise level, one dot per run
f  = figure('Color','w');  f.Units = 'centimeters';  f.Position(3:4) = [19 9];    % size in the paper [cm]
tl = tiledlayout(f, 2, numel(noises), 'TileSpacing','compact','Padding','compact');
rs = RandStream('mt19937ar','Seed',1);              % fixed horizontal jitter of the dots
ax = gobjects(2,numel(noises));  h = gobjects(1,numel(M));
for row = 1:2
    for in = 1:numel(noises)
        ax(row,in) = nexttile(tl); hold on; box on; grid on
        for im = 1:numel(M)
            if row == 1, v = D(im,in).yo; else, v = D(im,in).ys; end
            xj = im + 0.18*(2*rand(rs,numel(v),1) - 1);
            h(im) = plot(xj, v, 'o', 'MarkerSize', 3, 'Color', M(im).col, 'MarkerFaceColor', M(im).col);
            plot(im + [-.3 .3], median(v)*[1 1], '-k', 'LineWidth', 1.2);   % median
        end
        if row == 1
            yline(0, '--k');  title(sprintf('noise %.3g bar', noises(in)), 'FontWeight','normal');
        end
        xlim([0.5 numel(M)+0.5]);  set(gca, 'XTick', 1:numel(M), 'XTickLabel', []);
    end
    linkaxes(ax(row,:), 'y');
end
ylabel(ax(1,1), 'p_{r,b} - y_e [bar]');  ylabel(ax(2,1), 'p_{r,b} std [bar]');
lg = legend(ax(1,1), h, {M.lab}, 'Orientation','horizontal', 'NumColumns', numel(M));
lg.Layout.Tile = 'south';
set(findall(f,'-property','FontSize'),'FontSize',8);
