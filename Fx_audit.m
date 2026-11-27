
%% =========================================================================
%  SCRIPT 1 — Fx audit: rho before/after clamp, Fx norm, ux profile
%  Answers: Is the clamp actually reducing rho to <1? Where does ||Fx|| spike?
% =========================================================================
clear;
init_file = 'init_result.mat';

fprintf('Loading: %s\n', init_file);

d = load(init_file);

p     = d.car;
tr_coarse    = d.path;
x0      = d.x0(1:9);
U_fb_coarse    = d.U_fb;          % controls from rollout_controls
X_init_coarse  = d.X_init(1:9,:); % states from rollout_controls

N       = min(15000, size(X_init_coarse, 2) - 1);
nx      = 9;
CLAMP   = 5;   % clamp eigenvalues to this magnitude

rho_raw     = nan(1, N);
rho_clamped = nan(1, N);
ux_ws       = nan(1, N);
Fx_fro      = nan(1, N);
clamp_fired = false(1, N);

% After loading warm start, before running iLQG:
rho_scale = 0.85;   % scale forces to 85% of current — brings rho from 1.19 to ~1.01

% Find stages where rho > 0.95 and scale down
% for k = 1:N
%     xk = X_init_coarse(:, k);
%     uk = U_fb_coarse(:, k);
% 
%     ax_est = (uk(2) + uk(3)) / p.m;
%     ay_est = xk(1) * xk(3);
% 
%     Fzf = max(p.Fz0f - p.m * ax_est * p.hcg / p.L, 50);
%     Fzr = max(p.Fz0r + p.m * ax_est * p.hcg / p.L, 50);
% 
%     % Estimate lateral forces from centripetal acceleration
%     Fyf = p.m * ay_est * p.b / p.L;
%     Fyr = p.m * ay_est * p.a / p.L;
% 
%     rho_f = sqrt(uk(2)^2 + Fyf^2) / (p.mu * Fzf + 1e-3);
%     rho_r = sqrt(uk(3)^2 + Fyr^2) / (p.mu * Fzr + 1e-3);
% 
%     if rho_f > rho_scale
%         fprintf('U_fb_coarse(2, k): %s\n', U_fb_coarse(2, k));
%         U_fb_coarse(2, k) = uk(2) * (rho_scale / rho_f);
%         fprintf('U_fb_coarse(2, k): %s\n', U_fb_coarse(2, k));
%     end
%     if rho_r > rho_scale
%         fprintf('U_fb_coarse(3, k): %s\n', U_fb_coarse(3, k));
%         U_fb_coarse(3, k) = uk(3) * (rho_scale / rho_r);
%         fprintf('U_fb_coarse(3, k): %s\n', U_fb_coarse(3, k));
%     end
% end


for k = 1:N
    xk = X_init_coarse(:, k);
    uk = U_fb_coarse(:, k);
    sk = tr_coarse.s(k);
    ds = tr_coarse.s(k+1) - tr_coarse.s(k);

    Fx_k            = compute_Fx_fd(xk, uk, sk, p, tr_coarse, ds);
    ev              = eig(Fx_k);
    rho_raw(k)      = max(abs(ev));
    Fx_fro(k)       = norm(Fx_k, 'fro');
    ux_ws(k)        = xk(1);

    % Apply clamp
    [V, D]   = eig(Fx_k);
    d_eig    = diag(D);
    if any(abs(d_eig) > CLAMP) && rcond(V) > 1e-10
        d_clamped      = min(abs(d_eig), CLAMP) .* exp(1i * angle(d_eig));
        Fx_cl          = real(V * diag(d_clamped) / V);
        clamp_fired(k) = true;
    else
        Fx_cl = Fx_k;
    end
    rho_clamped(k) = max(abs(eig(Fx_cl)));
end

% --- Summary ---
fprintf('Clamp fired at %d / %d stages\n', sum(clamp_fired), N);
still_bad = find(rho_clamped > 1.0);
fprintf('rho_clamped still > 1.0 after clamp: %d stages\n', numel(still_bad));
if ~isempty(still_bad)
    fprintf('  Worst 5: k = %s\n', mat2str(still_bad(end-min(4,end-1):end)));
    fprintf('  rho values: %s\n', mat2str(rho_clamped(still_bad(end-min(4,end-1):end)), 4));
end
[mx, idx] = max(Fx_fro);
fprintf('Peak ||Fx||_F = %.2f at k=%d (s=%.1fm, ux=%.2f m/s)\n', ...
    mx, idx, tr_coarse.s(idx), ux_ws(idx));

% --- Plot ---
figure('Name','Script 1: Fx Audit','Position',[100 100 1200 700]);
subplot(3,1,1);
hold on;
plot(tr_coarse.s(1:N), rho_raw,     'b',  'LineWidth', 1);
plot(tr_coarse.s(1:N), rho_clamped, 'r--','LineWidth', 1.2);
yline(1.0, 'k:', 'LineWidth', 1.5);
legend('rho raw','rho after clamp','rho=1','Location','best');
ylabel('\rho(F_x)'); title('Spectral radius before/after eigenvalue clamp');
grid on;

subplot(3,1,2);
plot(tr_coarse.s(1:N), ux_ws, 'k', 'LineWidth', 1);
ylabel('u_x [m/s]'); title('Warm start longitudinal speed');
grid on;

subplot(3,1,3);
plot(tr_coarse.s(1:N), Fx_fro, 'm', 'LineWidth', 1);
ylabel('||F_x||_F'); xlabel('s [m]');
title('Fx Frobenius norm — spike = problematic stage');
grid on;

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

