%% =========================================================================
%  SCRIPT 2 — Riccati trace: find exact stage where Vxx blows up
%  Answers: Which k* is the origination of the blowup? Is it cost or dynamics?
% =========================================================================
clear; close all;
init_file = 'init_result.mat';

fprintf('Loading: %s\n', init_file);

d = load(init_file);

p     = d.car;
tr_coarse    = d.path;
x0      = d.x0(1:9);
U_fb_coarse    = d.U_fb;          % controls from rollout_controls
X_init_coarse  = d.X_init(1:9,:); % states from rollout_controls

N       = min(9990, size(X_init_coarse, 2) - 1);
nx      = 9;
nu      = 3;
CLAMP   = 5;
REG     = 1e-6;    % Quu regularisation

% Trace arrays
Vxx_maxeig = nan(N+1, 1);
Vx_norm    = nan(N+1, 1);
blowup_k   = [];

% --- Terminal condition ---
% If you have vehicle_cost_final, finite-diff it here.
% Otherwise use stage-cost Hessian at k=N as terminal.
% Replace Script 2 terminal block with the EXACT same logic as combined_dyn_cst:
xN = X_init_coarse(:, N+1);

% Replicate the 4-point cross-difference terminal Hessian:
hx_vec = zeros(nx,1);
hx_vec(1) = 0.5;
for ix = 2:nx
    hx_vec(ix) = max(abs(xN(ix)), 0.01) * 1e-4;
end
hx_vec(2) = max(abs(xN(2)), 0.1)  * 1e-4;
hx_vec(8) = max(abs(xN(8)), 0.1)  * 1e-4;

c0   = vehicle_cost_final(xN, [], p, tr_coarse);
Vxx  = zeros(nx,nx);
Vx   = zeros(nx,1);

% Diagonal
for ix = 1:nx
    dx = zeros(nx,1); dx(ix) = hx_vec(ix);
    cp = vehicle_cost_final(xN+dx, [], p, tr_coarse);
    cm = vehicle_cost_final(xN-dx, [], p, tr_coarse);
    Vx(ix)      = (cp - cm)              / (2*hx_vec(ix));
    Vxx(ix,ix)  = (cp - 2*c0 + cm)       / (hx_vec(ix)^2);
end

% Off-diagonal
for ix = 1:nx
    for jx = ix+1:nx
        di = zeros(nx,1); di(ix) = hx_vec(ix);
        dj = zeros(nx,1); dj(jx) = hx_vec(jx);
        cpp = vehicle_cost_final(xN+di+dj, [], p, tr_coarse);
        cpm = vehicle_cost_final(xN+di-dj, [], p, tr_coarse);
        cmp = vehicle_cost_final(xN-di+dj, [], p, tr_coarse);
        cmm = vehicle_cost_final(xN-di-dj, [], p, tr_coarse);
        val = (cpp - cpm - cmp + cmm) / (4*hx_vec(ix)*hx_vec(jx));
        Vxx(ix,jx) = val;
        Vxx(jx,ix) = val;
    end
end
Vxx = 0.5*(Vxx + Vxx');   % symmetrise

% Verify terminal PD:
ev_term = eig(Vxx);
fprintf('Terminal Vxx: min eig=%.4e, max eig=%.4e, PD=%d\n', ...
    min(real(ev_term)), max(real(ev_term)), all(real(ev_term)>0));


% =========================================================================
% BACKWARD PASS — iLQG / DDP with extended Quu diagnostic
% =========================================================================

% Initialise histories
min_eig_Vxx_history = nan(1, N);
Vxx_maxeig          = nan(1, N);
Vx_norm             = nan(1, N);
blowup_k            = [];

for k = N:-1:1

    % ------------------------------------------------------------------
    % Unpack
    % ------------------------------------------------------------------
    xk = X_init_coarse(:, k);
    uk = U_fb_coarse(:, k);
    sk = tr_coarse.s(k);
    ds = tr_coarse.s(k+1) - tr_coarse.s(k);

    % ------------------------------------------------------------------
    % Linearise dynamics
    % ------------------------------------------------------------------
    Fx_k = compute_Fx_fd(xk, uk, sk, p, tr_coarse, ds);
    Fu_k = compute_Fu_fd(xk, uk, sk, p, tr_coarse, ds);

    if k == 1390
        ev_before = abs(eig(Fx_k));
        fprintf('\n--- Fx eig magnitudes BEFORE clamp at k=1390 ---\n');
        fprintf('  max|eig|  = %.4f\n', max(ev_before));
        fprintf('  min|eig|  = %.4f\n', min(ev_before));
        fprintf('  all|eig| = '); fprintf('%.4f  ', sort(ev_before, 'descend')); fprintf('\n');
    end


    % Clamp unstable eigenvalues of Fx
    [V, D]  = eig(Fx_k);
    d_eig   = diag(D);
    if any(abs(d_eig) > CLAMP) && rcond(V) > 1e-10
        d_eig = min(abs(d_eig), CLAMP) .* exp(1i * angle(d_eig));
        Fx_k  = real(V * diag(d_eig) / V);
    end

    % ------------------------------------------------------------------
    % Cost derivatives
    % ------------------------------------------------------------------
    [~, cx, cxx_k, cu, cuu_k] = cost_derivatives_fd(xk, uk, p, tr_coarse, k);

    % ------------------------------------------------------------------
    % Riccati quantities
    % ------------------------------------------------------------------
    Qxx = cxx_k + Fx_k' * Vxx * Fx_k;
    Quu = cuu_k + Fu_k' * Vxx * Fu_k;
    Qux = Fu_k' * Vxx * Fx_k;

    % ------------------------------------------------------------------
    % Extended Quu PD diagnostic (on raw Quu, before regularisation)
    % ------------------------------------------------------------------
    [~, pd_flag] = chol(Quu);

    if pd_flag > 0

        ev_Quu       = real(eig(Quu));
        ev_Vxx       = real(eig(Vxx));
        contrib_dyn  = Fu_k' * Vxx * Fu_k;   % BUG1 FIX: Fu_k not Fu
        ev_contrib   = real(eig(contrib_dyn));
        Fu_col_norms = vecnorm(Fu_k);          % BUG1 FIX: Fu_k not Fu

        fprintf('\n=== Quu NON-PD at k=%d (s=%.1f m, ux=%.2f) ===\n', ...
            k, sk, xk(1));
        fprintf('  eig(Quu)              : %+.4e  %+.4e  %+.4e\n', ...
            ev_Quu(1), ev_Quu(2), ev_Quu(3));
        fprintf('  min eig(Vxx)          : %+.4e\n', min(ev_Vxx));
        fprintf('  eig(Fu_k''*Vxx*Fu_k)   : %+.4e  %+.4e  %+.4e\n', ...
            ev_contrib(1), ev_contrib(2), ev_contrib(3));
        fprintf('  diag(cuu_k)           : %+.4e  %+.4e  %+.4e\n', ...
            cuu_k(1,1), cuu_k(2,2), cuu_k(3,3));  % BUG3 FIX: cuu_k not cuu
        fprintf('  ||Fu_k col 1,2,3||    : %.4e  %.4e  %.4e\n', ...
            Fu_col_norms(1), Fu_col_norms(2), Fu_col_norms(3));
        fprintf('  REG                   : %.4e\n', REG);  % BUG4 FIX: REG not lambda

        % Root cause attribution
        if min(ev_Vxx) < -1e-6
            fprintf('  ROOT CAUSE : Vxx gone negative — backward pass instability\n');
            fprintf('  FIX        : Set non-zero Vxx_N before loop, increase REG\n');
        elseif max(abs(Fu_col_norms(2:3))) < 1e-6
            fprintf('  ROOT CAUSE : Fu_k cols 2,3 near zero — Fxf/Fxr not coupled into dynamics\n');
            fprintf('  FIX        : Confirm ax_est recomputed from u inside dynamics\n');
            fprintf('               Add friction circle coupling in tire_forces_curv\n');
        elseif min([cuu_k(2,2), cuu_k(3,3)]) < 1e-7
            fprintf('  ROOT CAUSE : cuu diagonal too small — below FD noise floor\n');
            fprintf('  FIX        : Increase w_Fxf and w_Fxr to >= 1e-4\n');
        else
            fprintf('  ROOT CAUSE : Unknown — printing full Quu matrix\n');
            disp(Quu);
        end

        % Record Vxx health at this stage then continue — do NOT break
        % so all failure stages are reported
        min_eig_Vxx_history(k) = min(ev_Vxx);

    end  % end pd_flag diagnostic

    % ------------------------------------------------------------------
    % Regularise Quu and guarantee PD before solve
    % ------------------------------------------------------------------
    Quu_reg  = Quu + REG * eye(nu);
    min_ev   = min(real(eig(Quu_reg)));
    if min_ev < 0
        Quu_reg = Quu_reg + (abs(min_ev) + 1e-6) * eye(nu);
    end

    % ------------------------------------------------------------------
    % Compute gains  (BUG2 FIX: gains now always computed, not skipped by break)
    % ------------------------------------------------------------------
    K    = -Quu_reg \ Qux;
    k_ff = -Quu_reg \ (cu + Fu_k' * Vx);

    K_store(:, :, k)  = K;
    k_ff_store(:, k)  = k_ff;

    % ------------------------------------------------------------------
    % Update value function
    % ------------------------------------------------------------------
    Vxx = Qxx + Qux' * K;
    Vx  = cx  + Fx_k' * Vx + Qux' * k_ff;

    % Symmetrise to prevent numerical drift
    Vxx = 0.5 * (Vxx + Vxx');

    % ------------------------------------------------------------------
    % Vxx blowup detection
    % ------------------------------------------------------------------
    if max(abs(Vxx(:))) > 1e8 && isempty(blowup_k)
        blowup_k = k;
        fprintf('Vxx first exceeds 1e8 at k=%d (s=%.1f m)\n', k, sk);
        fprintf('  ux=%.2f  max|eig(Fx_k)|=%.6f\n', xk(1), max(abs(eig(Fx_k))));
        fprintf('  max(diag(cxx_k))=%.4e  max(diag(cuu_k))=%.4e\n', ...
            max(diag(cxx_k)), max(diag(cuu_k)));
        fprintf('  max|Qxx|=%.4e  max|Quu|=%.4e\n', max(Qxx(:)), max(Quu(:)));
        % Cap to allow backward pass to continue reporting
        Vxx = sign(Vxx) .* min(abs(Vxx), 1e8);
    end

    % ------------------------------------------------------------------
    % Track Vxx health at every stage
    % ------------------------------------------------------------------
    min_eig_Vxx_history(k) = min(real(eig(Vxx)));
    Vxx_maxeig(k)          = max(real(eig(Vxx)));
    Vx_norm(k)             = norm(Vx);

end  % end backward loop


fprintf('\nBlowup originated at k=%d\n', blowup_k);

% --- Plot ---
figure('Name','Script 2: Riccati Trace','Position',[100 100 1200 500]);
subplot(2,1,1);
semilogy(Vxx_maxeig, 'b', 'LineWidth', 1);
hold on;
if ~isempty(blowup_k)
    xline(blowup_k, 'r--', sprintf('blowup k=%d', blowup_k), 'LineWidth', 1.5);
end
xline(1380, 'g:', 'k=1380 (stable)');
xline(1390, 'm:', 'k=1390 (diverges)');
ylabel('max eig(V_{xx})'); xlabel('stage k (backward)');
title('Vxx max eigenvalue — backward sweep'); grid on;

subplot(2,1,2);
semilogy(Vx_norm, 'k', 'LineWidth', 1);
ylabel('||V_x||'); xlabel('stage k'); title('Value gradient norm'); grid on;



figure;
plot(N:-1:1, min_eig_Vxx_history, 'b-', 'LineWidth', 1.5);
yline(0, 'r--', 'Zero');
xlabel('Stage k (backward)'); ylabel('min eig(Vxx)');
title('Minimum eigenvalue of Vxx — backward pass health');
grid on;


xN   = X_init_coarse(:, N+1);
c0   = vehicle_cost_final(xN, [], p, tr_coarse);
state_names = {'ux','uy','r','ax','Fxf','Fxr','delta','ey','epsi'};

fprintf('Terminal cost curvature per state:\n');
hx_vec = [0.5; max(abs(xN(2)),0.1)*1e-4; max(abs(xN(3)),0.01)*1e-4;
          max(abs(xN(4)),0.01)*1e-4; max(abs(xN(5)),0.01)*1e-4;
          max(abs(xN(6)),0.01)*1e-4; max(abs(xN(7)),0.01)*1e-4;
          max(abs(xN(8)),0.1)*1e-4;  max(abs(xN(9)),0.01)*1e-4];

for ix = 1:9
    dx = zeros(9,1); dx(ix) = hx_vec(ix);
    cp = vehicle_cost_final(xN+dx, [], p, tr_coarse);
    cm = vehicle_cost_final(xN-dx, [], p, tr_coarse);
    cxx_ii = (cp - 2*c0 + cm) / hx_vec(ix)^2;
    fprintf('  %s: cxx(%d,%d) = %.4e  hx=%.2e\n', ...
        state_names{ix}, ix, ix, cxx_ii, hx_vec(ix));
end



%% =========================================================================
%  DIAGNOSTIC_HELPERS.m  —  run once before any of the 4 scripts
%  
%  CHANGES FROM ORIGINAL:
%    - compute_Fu_fd : per-control step (100 N min for forces)
%    - compute_Fx_fd : central differences for better accuracy
%    - cost_derivatives_fd : per-control step matching compute_Fu_fd
% =========================================================================

% -------------------------------------------------------------------------
function Fx = compute_Fx_fd(x, u, s, p, tr, ds)
% Central differences for state Jacobian — more accurate than forward diff
    nx  = numel(x);
    hx  = 1e-6;
    Fx  = zeros(nx, nx);
    for i = 1:nx
        xp      = x; xp(i) = xp(i) + hx;
        xm      = x; xm(i) = xm(i) - hx;
        fp      = vehicle_dynamics_ds_curv(xp, u, s, p, tr, ds, 0);
        fm      = vehicle_dynamics_ds_curv(xm, u, s, p, tr, ds, 0);
        Fx(:,i) = (fp - fm) / (2*hx);
    end
end

% -------------------------------------------------------------------------
function Fu = compute_Fu_fd(x, u, s, p, tr, ds)
% Central differences with per-control step sizes
% Forces require large steps to resolve signal above FD noise
    nx  = numel(x);
    nu  = numel(u);

    % Per-control step — scaled to control magnitude
    hu      = zeros(nu, 1);
    hu(1)   = max(abs(u(1)), 1e-3) * 1e-2;   % delta  [rad]: ~1e-5
    hu(2)   = max(abs(u(2)), 100.0);           % Fxf    [N]:   min 100 N
    hu(3)   = max(abs(u(3)), 100.0);           % Fxr    [N]:   min 100 N

    Fu = zeros(nx, nu);
    for i = 1:nu
        up      = u; up(i) = up(i) + hu(i);
        um      = u; um(i) = um(i) - hu(i);
        fp      = vehicle_dynamics_ds_curv(x, up, s, p, tr, ds, 0);
        fm      = vehicle_dynamics_ds_curv(x, um, s, p, tr, ds, 0);
        Fu(:,i) = (fp - fm) / (2*hu(i));
    end
end

% -------------------------------------------------------------------------
function [l0, cx, cxx, cu, cuu] = cost_derivatives_fd(x, u, p_in, tr, k)
% Finite-difference cost derivatives with per-control step sizes.
% State step hx = 1e-5 is fine (states are O(1) scale).
% Control step MUST be large for force channels to resolve w_Fxr * h^2.

    nx  = numel(x);
    nu  = numel(u);

    % Per-state step — uniform, states are all O(1)
    hx  = 1e-5;

    % Per-control step — MUST match compute_Fu_fd
    hu      = zeros(nu, 1);
    hu(1)   = max(abs(u(1)), 1e-3) * 1e-2;   % delta  [rad]
    hu(2)   = max(abs(u(2)), 100.0);           % Fxf    [N]
    hu(3)   = max(abs(u(3)), 100.0);           % Fxr    [N]

    % Base cost
    l0  = vehicle_cost_stage(x, u, u, p_in, tr, k);

    % --- State gradient cx and diagonal Hessian cxx ---
    cx  = zeros(nx, 1);
    cxx = zeros(nx, nx);
    for i = 1:nx
        xp = x; xp(i) = xp(i) + hx;
        xm = x; xm(i) = xm(i) - hx;
        lp = vehicle_cost_stage(xp, u, u, p_in, tr, k);
        lm = vehicle_cost_stage(xm, u, u, p_in, tr, k);
        cx(i)    = (lp - lm)         / (2*hx);
        cxx(i,i) = (lp - 2*l0 + lm)  / hx^2;
    end

    % --- Control gradient cu and diagonal Hessian cuu ---
    cu  = zeros(nu, 1);
    cuu = zeros(nu, nu);
    for i = 1:nu
        hi = hu(i);
        up = u; up(i) = up(i) + hi;
        um = u; um(i) = um(i) - hi;
        lpu = vehicle_cost_stage(x, up, u, p_in, tr, k);
        lmu = vehicle_cost_stage(x, um, u, p_in, tr, k);
        cu(i)    = (lpu - lmu)          / (2*hi);
        cuu(i,i) = (lpu - 2*l0 + lmu)   / hi^2;
    end
end


