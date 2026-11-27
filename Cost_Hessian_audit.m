
%% =========================================================================
%  SCRIPT 3 — Cost Hessian audit: verify cxx(ux,ux) and cuu(Fxr,Fxr)
%  Answers: Is w_vx=100 the source of the large Vxx? Are speed barriers spiking?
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

N   = min(6090, size(X_init_coarse, 2) - 1);
nx  = 9; nu = 3;

cxx_ux  = nan(1,N);    % cxx(1,1)
cuu_Fxr = nan(1,N);    % cuu(3,3)
cuu_Fxf = nan(1,N);    % cuu(2,2)
cuu_del = nan(1,N);    % cuu(1,1)
cost_l  = nan(1,N);    % raw stage cost
cx_ux   = nan(1,N);    % cx(1) — gradient of cost w.r.t. ux

for k = 1:N
    xk = X_init_coarse(:, k);
    uk = U_fb_coarse(:, k);
    [l0, cx, cxx, cu, cuu] = cost_derivatives_fd(xk, uk, p, tr_coarse, k);
    cxx_ux(k)  = cxx(1,1);
    cuu_Fxr(k) = cuu(3,3);
    cuu_Fxf(k) = cuu(2,2);
    cuu_del(k) = cuu(1,1);
    cost_l(k)  = l0;
    cx_ux(k)   = cx(1);
end

fprintf('cxx(ux,ux): min=%.2f  max=%.2f  mean=%.2f\n', ...
    min(cxx_ux), max(cxx_ux), mean(cxx_ux));
fprintf('Expected from w_vx=%.1f: 2*w_vx = %.1f\n', p.w_vx, 2*p.w_vx);
fprintf('cuu(Fxr,Fxr): min=%.4f  max=%.4f\n', min(cuu_Fxr), max(cuu_Fxr));
fprintf('cx(ux): min=%.4f  max=%.4f  (negative = pushes ux UP)\n', ...
    min(cx_ux), max(cx_ux));

[mx_cxx, mk] = max(cxx_ux);
fprintf('\nPeak cxx(ux) = %.2f at k=%d (s=%.1fm, ux=%.2f)\n', ...
    mx_cxx, mk, tr_coarse.s(mk), X_init_coarse(1,mk));

% --- Plot ---
figure('Name','Script 3: Cost Hessians','Position',[100 100 1200 700]);

subplot(3,2,1);
plot(tr_coarse.s(1:N), cxx_ux, 'b'); hold on;
yline(2*p.w_vx,'r--',sprintf('2*w\\_vx=%.0f', 2*p.w_vx));
ylabel('c_{xx}(u_x,u_x)'); xlabel('s [m]');
title('Cost curvature on u_x'); grid on;

subplot(3,2,2);
plot(tr_coarse.s(1:N), cx_ux, 'k');
yline(0,'r:'); ylabel('c_x(u_x)'); xlabel('s [m]');
title('Cost gradient on u_x (negative = accelerate)'); grid on;

subplot(3,2,3);
plot(tr_coarse.s(1:N), cuu_Fxr, 'r');
ylabel('c_{uu}(F_{xr},F_{xr})'); xlabel('s [m]');
title('Control cost curvature on Fxr'); grid on;

subplot(3,2,4);
plot(tr_coarse.s(1:N), cuu_del, 'm');
ylabel('c_{uu}(\delta,\delta)'); xlabel('s [m]');
title('Control cost curvature on \delta (doubled?)'); grid on;

subplot(3,2,5);
plot(tr_coarse.s(1:N), cost_l, 'k');
ylabel('stage cost l'); xlabel('s [m]');
title('Raw stage cost per step'); grid on;

subplot(3,2,6);
plot(tr_coarse.s(1:N), cuu_Fxf, 'g');
ylabel('c_{uu}(F_{xf},F_{xf})'); xlabel('s [m]');
title('Control cost curvature on Fxf'); grid on;

% At k=1390, compare cxx(ux,ux) from both pipelines
k_test = 1390;
xk = X_init_coarse(:, k_test);
uk = U_fb_coarse(:, k_test);
% Pass two columns so N = Nt-1 = 1, loop runs once at k=1
x_pair = [xk, xk];    % nx × 2
u_pair = [uk, uk];    % nu × 2


% Pipeline 1: diagnostic helpers
[~, ~, cxx_diag, ~, ~] = cost_derivatives_fd(xk, uk, p, tr_coarse, k_test);
fprintf('\ncxx(ux,ux) from diagnostic helpers : %.6e\n', cxx_diag(1,1));

% Pipeline 2: combined_dyn_cst
[~, ~, ~, ~, ~, ~, ~, ~, ~, cxx_comb, ~, ~] = ...
    combined_dyn_cst(x_pair, u_pair, 1, p, tr_coarse);

fprintf('cxx(ux,ux) from combined_dyn_cst : %.6e\n', cxx_comb(1,1,1));

% Expected analytical value from 1/ux cost
ux_k = xk(1);
cxx_analytical = 2 * p.w_time / ux_k^3;
fprintf('cxx(ux,ux) analytical (2*w_time/ux^3): %.6e\n', cxx_analytical);

% Manual FD at k=1, ux=15, with LARGE step to force signal above any noise
xk_test = X_init_coarse(:, 1);
uk_test  = U_fb_coarse(:, 1);

h_large = 1.0;   % 1 m/s step — enormous, will show any nonlinearity

xp = xk_test; xp(1) = xp(1) + h_large;
xm = xk_test; xm(1) = xm(1) - h_large;

l0 = vehicle_cost_stage(xk_test, uk_test, [], p, tr_coarse, 1);
lp = vehicle_cost_stage(xp,      uk_test, [], p, tr_coarse, 1);
lm = vehicle_cost_stage(xm,      uk_test, [], p, tr_coarse, 1);

fprintf('l(ux=%.1f) = %.8f\n', xm(1), lm);
fprintf('l(ux=%.1f) = %.8f\n', xk_test(1), l0);
fprintf('l(ux=%.1f) = %.8f\n', xp(1), lp);
fprintf('cxx manual (h=1.0) = %.8e\n', (lp - 2*l0 + lm) / h_large^2);
fprintf('cx  manual (h=1.0) = %.8e\n', (lp - lm) / (2*h_large));


% At a straight stage (e.g. k=100)
k_s = 100;
xk  = X_init_coarse(:, k_s);
uk  = U_fb_coarse(:, k_s);

cx_ux  = -p.w_time / xk(1)^2;           % analytical gradient of 1/ux cost
cu_Fxr = p.w_Fxr * uk(3);               % gradient of Fxr penalty

fprintf('cx(ux)  = %.6e  (wants higher ux)\n', cx_ux);
fprintf('cu(Fxr) = %.6e  (resists more force)\n', cu_Fxr);
fprintf('Ratio cx/cu = %.2f  (should be >> 1 for speed to improve)\n', ...
    abs(cx_ux / max(abs(cu_Fxr), 1e-10)));


% At chicane stage
[~,~,~,~,~,~,~,~,~,~,cxu_k,~] = combined_dyn_cst([xk xk],[uk uk],1,p,tr_coarse);
fprintf('cxu(ey,  delta) = %.4e\n', cxu_k(8,1,1));
fprintf('cxu(epsi,delta) = %.4e\n', cxu_k(9,1,1));

% Print Fu column 1 at chicane
Fu_k = compute_Fu_fd(xk, uk, tr_coarse.s(1390), p, tr_coarse, ...
    tr_coarse.s(1391)-tr_coarse.s(1390));
fprintf('Fu(:,1) = '); fprintf('%.4e  ', Fu_k(:,1)); fprintf('\n');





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

    nx  = numel(x);
    nu  = numel(u);

    % Per-state step
    hx      = zeros(nx, 1);
    hx(1)   = 0.5;                              % ux  [m/s] — LARGE: cost is ~12316, need big h
    hx(2)   = max(abs(x(2)), 0.01)  * 1e-4;    % vy
    hx(3)   = max(abs(x(3)), 0.01)  * 1e-3;    % r
    hx(4)   = max(abs(x(4)), 0.001) * 1e-5;    % phi
    hx(5)   = max(abs(x(5)), 0.001) * 1e-4;    % pdot
    hx(6)   = max(abs(x(6)), 0.001) * 1e-5;    % theta
    hx(7)   = max(abs(x(7)), 0.001) * 1e-4;    % qdot
    hx(8)   = max(abs(x(8)), 0.1)   * 1e-4;    % ey
    hx(9)   = max(abs(x(9)), 0.01)  * 1e-3;    % epsi

    % Per-control step (unchanged)
    hu      = zeros(nu, 1);
    % hu(1)   = max(abs(u(1)), 1e-3) * 1e-2;
    hu(1)   = 0.01;
    hu(2)   = max(abs(u(2)), 100.0);
    hu(3)   = max(abs(u(3)), 100.0);

    % In trajectory_derivatives_spatial, store previous control:
    uk_prev=u;

    l0  = vehicle_cost_stage(x, u, u, p_in, tr, k);

    cx  = zeros(nx, 1);
    cxx = zeros(nx, nx);
    for i = 1:nx
        hi = hx(i);                              % ← use per-state hx(i)
        xp = x; xp(i) = xp(i) + hi;
        xm = x; xm(i) = xm(i) - hi;
        lp = vehicle_cost_stage(xp, u, uk_prev, p_in, tr, k);
        lm = vehicle_cost_stage(xm, u, uk_prev, p_in, tr, k);
        cx(i)    = (lp - lm)         / (2*hi);
        cxx(i,i) = (lp - 2*l0 + lm)  / hi^2;
    end

    cu  = zeros(nu, 1);
    cuu = zeros(nu, nu);
    for i = 1:nu
        hi = hu(i);
        up = u; up(i) = up(i) + hi;
        um = u; um(i) = um(i) - hi;
        lpu = vehicle_cost_stage(x, up, uk_prev, p_in, tr, k);
        lmu = vehicle_cost_stage(x, um, uk_prev, p_in, tr, k);
        cu(i)    = (lpu - lmu)         / (2*hi);
        cuu(i,i) = (lpu - 2*l0 + lmu)  / hi^2;
    end
end


