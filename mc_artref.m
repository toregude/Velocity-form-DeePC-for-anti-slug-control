% MC_ARTREF  Monte Carlo study of the artificial reference controller (15) (Fig. 3) with
% y^ref = LC mean and y^ref = y_e(u_ref): same data records, switch-on points and noise levels as
% mc_proposed.m, 720 closed-loop runs of 600 steps. Saves mc_artref_out.mat.
% Runs in parallel with the Parallel Computing Toolbox, otherwise serially.

clSeeds = [50 725 18937 360 6068 3620 2431 3013 6253 3494 663 125];
refs    = {'lcmean', 'true'};
[noise, rec, clSeed, v] = ndgrid([0 0.05 0.2], 1:10, clSeeds, 1:2);
noise = noise(:);  rec = rec(:);  clSeed = clSeed(:);  yref = refs(v(:)).';
n = numel(noise);  yoff = zeros(n,1);  ystd = zeros(n,1);  fails = zeros(n,1);
parfor i = 1:n
    o = slug_artref_fn(rec(i), noise(i), clSeed(i), yref{i});
    yoff(i) = o.yoff40;  ystd(i) = o.ystd40;  fails(i) = o.fails;
end
save('mc_artref_out.mat', 'noise', 'rec', 'clSeed', 'yref', 'yoff', 'ystd', 'fails');
