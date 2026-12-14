% MC_AFFINE  Artificial reference controller without output reference (T_y = 0) with the affine
% constraint 1'g = 1 (Berberich et al. 2022) and R_art re-tuned to 1e2 (end of Sec. 5.2).
% Noise-free, 10 data records x 12 switch-on points. A run has converged if the std of the last
% 40 pressure samples is below 5 % of the limit-cycle amplitude (as in Fig. 3).

clSeeds = [50 725 18937 360 6068 3620 2431 3013 6253 3494 663 125];
[rec, clSeed] = ndgrid(1:10, clSeeds);
rec = rec(:);  clSeed = clSeed(:);
n = numel(rec);  yoff = zeros(n,1);  ystd = zeros(n,1);  uoff = zeros(n,1);
parfor i = 1:n
    o = slug_artref_fn(rec(i), 0, clSeed(i), 'none', true);
    yoff(i) = o.yoff40;  ystd(i) = o.ystd40;  uoff(i) = o.uoff40;
end
o  = slug_fn(1, 0);
st = ystd < 0.05*o.LCamp;
fprintf('affine, no y^ref: converged %d/%d | p - y_e: %+.3f .. %+.3f bar (median %+.3f) | choke at rest %.4f .. %.4f\n', ...
    sum(st), n, min(yoff(st)), max(yoff(st)), median(yoff(st)), 0.4+min(uoff(st)), 0.4+max(uoff(st)));
