% PLOT_FIG2_TIMESERIES  Fig. 2 of the paper: closed loop of the riser slug model (16) from the
% same point on the limit cycle for the proposed controller and the artificial reference controllers.
% All settings are fixed to the paper.
% Grey before t = 0: open-loop limit cycle at u_ref. Black dashed: y_e(u_ref) (never given to the
% proposed controller). Grey dotted: LC mean. Leaves R (t, p, u and run summary per controller) in the workspace.

%% settings
recSeed = 1;          % data record
clSeed  = 4643;       % switch-on point: rising pressure at 70 % of the limit-cycle range
nsim = 600;  Ts = 60;  Tini = 10;  ustar = 0.4;    % 10 h, sample time [s], u_ref
win  = [-1 3];        % time window [h]

%% controllers (tuning of Table 2 in slug_fn.m / slug_artref_fn.m)
M = struct('yref', {'','none','lcmean','true'}, ...
           'lab', {'proposed','art. ref., no y^{ref}','art. ref., y^{ref} = LC mean','art. ref., y^{ref} = y_e'}, ...
           'col', {[0 .447 .741],[.466 .674 .188],[.494 .184 .556],[.85 .325 .098]}, ...   % line colour [R G B]
           'ls',  {'-',':','-.','--'},  'lw', {1.2, 0.8, 1, 0.8});                       % line style, width

%% closed-loop simulations
R = struct('t',{},'p',{},'u',{},'out',{});
for im = 1:numel(M)
    if im == 1, out = slug_fn(recSeed, 0, clSeed);
    else,       out = slug_artref_fn(recSeed, 0, clSeed, M(im).yref); end
    R(im).out = out;  R(im).t = (1:nsim).'*Ts/3600;  R(im).p = out.Y;  R(im).u = out.U;
    fprintf('%-28s rest p - y_e = %+.3f bar, u = %.4f, p std %.1e\n', M(im).lab, ...
        out.yoff40, mean(out.U(end-39:end)), out.ystd40);
end
yeq = R(1).out.yeq;

%% limit cycle before switch-on
% The run starts at sample j of the stored limit cycle and runs Tini+1 steps at u_ref along it,
% so the controller is switched on at ylc(j+Tini+1). Show the hour before that.
ylc  = R(1).out.ylc;
j    = randi(RandStream('mt19937ar','Seed',clSeed), numel(ylc));
kend = j + Tini + 1;
k0   = max(1, kend - ceil(-win(1)*3600/Ts));
ypre = ylc(k0:kend);  tpre = ((k0:kend).' - kend)*Ts/3600;

%% figure
f  = figure('Color','w');  f.Units = 'centimeters';  f.Position(3:4) = [9 9];     % size in the paper [cm]
tl = tiledlayout(f, 2, 1, 'TileSpacing','compact','Padding','compact');

ax1 = nexttile(tl); hold on; box on; grid on
plot(tpre, ypre, 'Color', [.6 .6 .6], 'LineWidth', 0.8);
h = gobjects(1,numel(M));
for im = 1:numel(M)
    h(im) = plot([0; R(im).t], [ypre(end); R(im).p], M(im).ls, 'Color', M(im).col, 'LineWidth', M(im).lw);
end
uistack(h(1), 'top');                                   % proposed on top
hye = yline(yeq, '--k', 'LineWidth', 0.8);
hlc = yline(mean(ylc), ':', 'Color', [.4 .4 .4], 'LineWidth', 1);
xline(0, '-k');  ylabel('p_{r,b} [bar]');  set(gca, 'XTickLabel', []);
lg = legend([h hye hlc], [{M.lab} {'y_e(u^{ref})','LC mean'}], 'NumColumns', 2);
lg.Layout.Tile = 'south';

ax2 = nexttile(tl); hold on; box on; grid on
plot([win(1) 0], ustar*[1 1], 'Color', [.6 .6 .6], 'LineWidth', 0.8);
hu = gobjects(1,numel(M));
for im = 1:numel(M)
    hu(im) = stairs([0; R(im).t], [R(im).u; R(im).u(end)], M(im).ls, 'Color', M(im).col, 'LineWidth', M(im).lw);
end
uistack(hu(1), 'top');
yline(ustar, '--k', 'LineWidth', 0.8);  xline(0, '-k');
ylabel('choke [-]');  xlabel('time [h]');
yl = ylim;  ylim([yl(1)-0.02 yl(2)+0.02]);

linkaxes([ax1 ax2], 'x');  xlim(ax1, win);
set(findall(f,'-property','FontSize'),'FontSize',8);
