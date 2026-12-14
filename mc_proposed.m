% MC_PROPOSED  Monte Carlo study of the proposed controller (Fig. 3): 10 data records x 12 switch-on
% points x noise {0, 0.05, 0.2} bar = 360 closed-loop runs of 600 steps. Saves mc_proposed_out.mat.
% The 12 switch-on points (clSeeds) are evenly spaced over one period of the limit cycle.
% Runs in parallel with the Parallel Computing Toolbox, otherwise serially.

clSeeds = [50 725 18937 360 6068 3620 2431 3013 6253 3494 663 125];
[noise, rec, clSeed] = ndgrid([0 0.05 0.2], 1:10, clSeeds);
noise = noise(:);  rec = rec(:);  clSeed = clSeed(:);
n = numel(noise);  yoff = zeros(n,1);  ystd = zeros(n,1);  fails = zeros(n,1);
parfor i = 1:n
    o = slug_fn(rec(i), noise(i), clSeed(i));
    yoff(i) = o.yoff40;  ystd(i) = o.ystd40;  fails(i) = o.fails;
end
o = slug_fn(1, 0);  LCamp = o.LCamp;      % limit-cycle amplitude (convergence tolerance in Fig. 3)
save('mc_proposed_out.mat', 'noise', 'rec', 'clSeed', 'yoff', 'ystd', 'fails', 'LCamp');
