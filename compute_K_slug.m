% COMPUTE_K_SLUG  Gain K of Proposition 1 for the 30 data records of the riser slug model
% (10 records x noise {0, 0.05, 0.2} bar, proposed tuning of Table 2).
% At a closed-loop steady state (du_ini = dy_ini = 0) with inactive inequality constraints, the QP (6)
% is equality constrained and the first optimal move is du*_k = K e_k, e_k = u_{k-1} - u_ref:
%   min 0.5 z'Hz + e'F'z  s.t.  A z = B e,   z = [g; du; dy; sigma_y]
%   [H A'; A 0] [z; lambda] = [-F; B] e   ->   K = first du of the (minimum-norm) solution.


noises = [0 0.05 0.2];
K = zeros(10, 3);
for in = 1:3
    for s = 1:10
        o = slug_fn(s, noises(in));                           % data record and Hankel matrices
        [H, F, A, B, iu] = qp_mats(o.D, o.OPT, o.Pi_perp);
        na  = size(A,1);
        sol = lsqminnorm(full([H, A.'; A, sparse(na,na)]), full([-F; B]));
        K(s,in) = sol(iu+1);
        fprintf('noise %.2f  record %2d  K = %+.4f\n', noises(in), s, K(s,in));
    end
end
fprintf('K in [%.2f, %.2f]\n', min(K(:)), max(K(:)));

function [H, F, A, B, iu] = qp_mats(D, OPT, Pi_perp)
    % matrices of the QP (6) at du_ini = dy_ini = 0 (as in slug_fn.m), with f = F e and beq = B e
    N = OPT.N;  Ti = OPT.Tini;  nt = OPT.nt;
    ng = size(D.Up,2);  nz = ng + 2*N + Ti;  iu = ng;  iy = ng + N;  is = ng + 2*N;
    S = sparse(tril(ones(N)));
    H = sparse(nz,nz);
    H(1:ng,1:ng)             = 2*OPT.lam_g*sparse(Pi_perp);
    H(iu+1:iu+N,iu+1:iu+N)   = 2*OPT.Qu*(S.'*S) + 2*OPT.R*speye(N);
    H(iy+1:iy+N,iy+1:iy+N)   = 2*OPT.Qy*speye(N);
    H(is+1:is+Ti,is+1:is+Ti) = 2*OPT.lam_s*speye(Ti);
    H = (H+H.')/2;
    F = sparse(nz,1);  F(iu+1:iu+N) = 2*OPT.Qu*S.'*ones(N,1);
    A = [sparse(D.Up), sparse(Ti,2*N+Ti);
         sparse(D.Yp), sparse(Ti,2*N), -speye(Ti);
         sparse(D.Uf), -speye(N), sparse(N,N+Ti);
         sparse(D.Yf), sparse(N,N), -speye(N), sparse(N,Ti)];
    B = sparse(size(A,1),1);
    for i = N-nt+2:N                                              % du = 0
        r = sparse(1,nz);  r(iu+i) = 1;  A = [A; r];  B = [B; 0];   
    end
    r = sparse(1,nz);  r(iu+1:iu+N) = 1;  A = [A; r];  B = [B; -1];   % sum du = u_ref - u_{k-1} = -e
    for i = N-nt+1:N                                              % dy = 0
        r = sparse(1,nz);  r(iy+i) = 1;  A = [A; r];  B = [B; 0];   
    end
end
