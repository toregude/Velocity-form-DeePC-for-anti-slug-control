% SLUG_ARTREF_DIMEGLIO  Artificial reference controller (15) (Berberich et al. 2020) on the riser
% slug model (16): one closed-loop simulation from the limit cycle (data record 1, switch-on point of
% Fig. 2), tuning of Table 2. Self-contained, same results as slug_artref_fn.m.
% Variants (set below):  yref = 'lcmean' (Limit cycle mean) | 'true' (y_e(u_ref)) | 'none' (T_y = 0);
%                        affine = true adds 1'g = 1 (Berberich et al. 2022), with yref = 'none'.
% Requires: Optimization Toolbox (quadprog).

%% model (Di Meglio et al. 2010)
P = struct('R',8.314,'g',9.81,'T',363,'L',5200,'A',1.77e-2,'theta',0.78,'rho_l',900,'M',22e-3, ...
           'ps',6.6e5,'wlin',11.75,'wgin',0.82,'Cc',8.32e-2,'ml_still',3.73e4,'Veb',48,'eps',0.78, ...
           'Cg',1e-4,'dt',1);

%% tuning (Table 2) and simulation settings
yref   = 'lcmean';                                           % output reference, yref = 'lcmean' (Limit cycle mean) | 'true' (y_e(u_ref)) | 'none' (T_y = 0)
affine = false;                                              % affine = true adds 1'g = 1 (Berberich et al. 2022), with yref = 'none'
OPT = struct('Ts',60, 'ustar',0.4, 'umin',0.3, 'umax',0.5, ...                % sample time [s], u_ref, input set
             'Tini',10, 'N',30, 'nt',3, 'Qart',10, 'Rart',1e4, 'S',100, 'Ty',10, ...   % windows, weights
             'lam_g',1e2, 'lam_s',1e7, 'svtol',1e-9, 'affine',affine);       % regularization, slack, SVD tol.
if affine, OPT.Rart = 1e2; end                               % re-tuned for the affine constraint
recSeed = 1;  clSeed = 4643;  nsim = 200;                    % data record, switch-on point, steps
noise = 0;                                                   % measurement noise std [bar] (paper: 0, 0.05, 0.2)

%% equilibrium of u_ref (only for comparison, never given to the controller) and limit cycle
xeq = equilibrium(OPT.ustar,P);  yeq = meas(xeq,P);
x = [6500; 350; 5500];  XLC = zeros(6000,3);
for k = 1:6000, x = rk4(x,OPT.ustar,OPT.Ts,P); XLC(k,:) = x.'; end
lc = XLC(3001:end,:);  ylc = measrows(lc,P);                 % after 3000 transient steps
switch yref
    case 'none',   OPT.Ty = 0;  OPT.yT = NaN;
    case 'lcmean', OPT.yT = mean(ylc);
    case 'true',   OPT.yT = yeq;
end

%% data record: 800 samples, blocks of random input in u_ref +- 0.1, starting on the limit cycle
rsD = RandStream('mt19937ar','Seed',recSeed);
Ub  = min(max(blocks(800, OPT.ustar, 0.1, 4, 20, rsD), OPT.umin), OPT.umax);
x   = lc(randi(rsD,size(lc,1)),:).';
Yb  = zeros(801,1);
for k = 1:800
    Yb(k) = meas(x,P) + noise*randn(rsD,1,1);
    x = rk4(x, Ub(k), OPT.Ts, P);
end
Yb(801) = meas(x,P) + noise*randn(rsD,1,1);
[D, Pi_perp] = build_hankel(Ub, Yb, OPT);

%% closed loop: start on the limit cycle, Tini+1 steps at u_ref, then the controller
rs = RandStream('mt19937ar','Seed',clSeed);
x  = lc(randi(rs,size(lc,1)),:).';
upast = repmat(OPT.ustar, OPT.Tini+1, 1);  ypast = zeros(OPT.Tini+1, 1);
for k = 1:OPT.Tini+1
    x = rk4(x, OPT.ustar, OPT.Ts, P);  ypast(k) = meas(x,P) + noise*randn(rs,1,1);
end
uprev = OPT.ustar;  X = zeros(nsim,3);  U = zeros(nsim,1);  fails = 0;
for k = 1:nsim
    [u, ok] = artref(D, OPT, upast, ypast, Pi_perp);
    if ~ok, u = uprev; fails = fails + 1; end
    u = min(max(u,OPT.umin),OPT.umax);
    x = rk4(x, u, OPT.Ts, P);
    upast = [upast(2:end); u];  ypast = [ypast(2:end); meas(x,P) + noise*randn(rs,1,1)];
    uprev = u;  X(k,:) = x.';  U(k) = u;
end

%% results
Y = measrows(X,P);
fprintf('QP failures %d / %d\n', fails, nsim);
fprintf('rest point (mean of last 40 steps): p_r,b = %.3f bar (y_e = %.3f bar, offset %+.3f bar), choke = %.4f (u_ref = %.2f)\n', ...
    mean(Y(end-39:end)), yeq, mean(Y(end-39:end)) - yeq, mean(U(end-39:end)), OPT.ustar);
fprintf('p_r,b std over the last 40 steps = %.1e bar\n', std(Y(end-39:end)));

%% figure: one hour of the limit cycle before switch-on, then the closed loop
j    = randi(RandStream('mt19937ar','Seed',clSeed), size(lc,1));   % same draw as the switch-on
kon  = j + OPT.Tini + 1;                                            % LC sample at switch-on
ypre = ylc(kon-60:kon);  tpre = (-60:0).'*OPT.Ts/3600;  t = (1:nsim).'*OPT.Ts/3600;
figure('Color','w');  tiledlayout(2,1,'TileSpacing','compact');
ax1 = nexttile; hold on; grid on; box on
plot(tpre, ypre, 'Color',[.6 .6 .6]);
plot([0; t], [ypre(end); Y], '-', 'Color',[0 .447 .741], 'LineWidth',1.2);
yline(yeq,'--k');  yline(mean(ylc),':','Color',[.4 .4 .4],'LineWidth',1);  xline(0,'-k');
ylabel('p_{r,b} [bar]');
legend('LC at u^{ref}', 'art. ref.', 'y_e(u^{ref})', 'LC mean', 'Location','southeast');
ax2 = nexttile; hold on; grid on; box on
plot([tpre(1) 0], OPT.ustar*[1 1], 'Color',[.6 .6 .6]);
stairs([0; t], [U; U(end)], '-', 'Color',[0 .447 .741], 'LineWidth',1.2);
yline(OPT.ustar,'--k');  xline(0,'-k');
ylabel('choke [-]');  xlabel('time [h]');
linkaxes([ax1 ax2],'x');  xlim([-1 3]);

%% ===================== controller ===========================================
function [D, Pi_perp] = build_hankel(Ub, Yb, OPT)
% Hankel matrices of the absolute variables (pairing u_k with y_{k+1}), SVD reduction, projection
    Ti = OPT.Tini;  L = Ti + OPT.N;
    U = Ub(2:end);  Y = Yb(3:end);
    nc = numel(U) - L + 1;
    C = zeros(2*L, nc);
    for i = 1:nc, C(:,i) = [U(i:i+L-1); Y(i:i+L-1)]; end
    [~,Sv,Vv] = svd(C,'econ');  sv = diag(Sv);
    V = Vv(:, 1:sum(sv > OPT.svtol*sv(1)));
    D.Up = C(1:Ti,:)*V;      D.Uf = C(Ti+1:L,:)*V;
    D.Yp = C(L+1:L+Ti,:)*V;  D.Yf = C(L+Ti+1:end,:)*V;
    D.one = ones(1,nc)*V;                                     % 1'g in the reduced coordinates
    Z = null([D.Up; D.Yp; D.Uf]);  Pi_perp = Z*Z.';           
end

function [u, ok] = artref(D, OPT, upast, ypast, Pi_perp)
% QP (15), z = [g; u (N); y (N); sigma_y (Tini); us; ys]; returns the first input
    N = OPT.N;  Ti = OPT.Tini;  nt = OPT.nt;
    ng = size(D.Up,2);  iu = ng;  iy = iu + N;  is = iy + N;  ius = is + Ti;  iys = ius + 1;  nz = iys + 1;
    I = @(n) speye(n);  Z = @(a,b) sparse(a,b);
    Sg  = [I(ng), Z(ng,nz-ng)];                               % selection matrices
    Su  = [Z(N,iu), I(N), Z(N,nz-iu-N)];
    Sy  = [Z(N,iy), I(N), Z(N,nz-iy-N)];
    Ss  = [Z(Ti,is), I(Ti), Z(Ti,nz-is-Ti)];
    Sus = [Z(1,ius), 1, Z(1,nz-ius-1)];
    Sys = [Z(1,iys), 1, Z(1,nz-iys-1)];
    Eu = Su - kron(ones(N,1),I(1))*Sus;                       % u_i - us
    Ey = Sy - kron(ones(N,1),I(1))*Sys;                       % y_i - ys
    H = 2*Eu.'*(OPT.Rart*I(N))*Eu + 2*Ey.'*(OPT.Qart*I(N))*Ey + 2*OPT.S*(Sus.'*Sus);
    f = -2*OPT.S*Sus.'*OPT.ustar;
    if OPT.Ty > 0
        H = H + 2*OPT.Ty*(Sys.'*Sys);  f = f - 2*OPT.Ty*Sys.'*OPT.yT;
    end
    H = H + 2*OPT.lam_g*Sg.'*sparse(Pi_perp)*Sg + 2*OPT.lam_s*(Ss.'*Ss);
    H = (H+H.')/2;
    % Hankel rows, affine constraint, terminal equality u = us, y = ys over the last nt steps
    Aeq = [sparse(D.Up)*Sg; sparse(D.Yp)*Sg - Ss; sparse(D.Uf)*Sg - Su; sparse(D.Yf)*Sg - Sy];
    beq = [upast(end-Ti+1:end); ypast(end-Ti+1:end); zeros(2*N,1)];
    if OPT.affine, Aeq = [Aeq; sparse(D.one)*Sg]; beq = [beq; 1]; end
    for i = N-nt+1:N
        Aeq = [Aeq; Eu(i,:); Ey(i,:)];  beq = [beq; 0; 0];   
    end
    % input set U for u and us
    lb = -inf(nz,1);  ub = inf(nz,1);
    lb([iu+1:iu+N, ius+1]) = OPT.umin;  ub([iu+1:iu+N, ius+1]) = OPT.umax;
    opts = optimoptions('quadprog','Display','off','Algorithm','active-set');
    [z,~,flag] = quadprog(full(H), f, [], [], full(Aeq), beq, lb, ub, zeros(nz,1), opts);
    ok = flag > 0 && ~isempty(z);
    u = NaN;  if ok, u = z(iu+1); end
end

%% ===================== data record input ===================================
function U = blocks(T, center, amp, hmin, hmax, rs)
% piecewise-constant input: uniform random level in center +- amp, held hmin..hmax samples
    e = zeros(1,T);  k = 1;
    while k <= T
        h = randi(rs,[hmin hmax]);  v = -1 + 2*rand(rs,1,1);
        k2 = min(k+h-1,T);  e(k:k2) = v;  k = k2 + 1;
    end
    U = center + (amp*e).';
end

%% ===================== riser slug model (16) ===============================
function dx = mgf(x,u,P)
    meb = x(1); mgr = x(2); mlr = x(3);
    Vgr = P.L*P.A - (mlr+P.ml_still)/P.rho_l;
    prt = P.R*P.T/(P.M*Vgr)*mgr;
    prb = prt + P.g*sin(P.theta)/P.A*(mlr+P.ml_still);
    peb = P.R*P.T/(P.M*P.Veb)*meb;
    wgv  = P.Cg*max(0, peb-prb);
    wout = u*P.Cc*sqrt(max(prt-P.ps,0));
    dx = [(1-P.eps)*P.wgin - wgv; P.eps*P.wgin + wgv - mgr/mlr*wout; P.wlin - wout];
end
function x = rk4(x,u,Ts,P)
    n = max(1,ceil(Ts/P.dt));  h = Ts/n;
    for i = 1:n
        k1 = mgf(x,u,P); k2 = mgf(x+h/2*k1,u,P); k3 = mgf(x+h/2*k2,u,P); k4 = mgf(x+h*k3,u,P);
        x = x + h/6*(k1+2*k2+2*k3+k4);
    end
end
function xe = equilibrium(u,P)
    xb  = P.wgin/P.wlin;
    prt = P.ps + (P.wlin/(u*P.Cc))^2;
    ml  = prt*P.M*(P.L*P.A - P.ml_still/P.rho_l)/(P.R*P.T*xb + prt*P.M/P.rho_l);
    mg  = xb*ml;
    prb = prt + P.g*sin(P.theta)/P.A*(ml+P.ml_still);
    peb = prb + (1-P.eps)*P.wgin/P.Cg;
    xe  = [P.M*P.Veb*peb/(P.R*P.T); mg; ml];
end
function y = meas(x,P)                                        
    Vgr = P.L*P.A - (x(3)+P.ml_still)/P.rho_l;
    prt = P.R*P.T/(P.M*Vgr)*x(2);
    y = (prt + P.g*sin(P.theta)/P.A*(x(3)+P.ml_still))/1e5;
end
function y = measrows(X,P)
    y = zeros(size(X,1),1);
    for i = 1:size(X,1), y(i) = meas(X(i,:).',P); end
end
