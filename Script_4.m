

%% =========================================================================
%  SCRIPT 4 — Fu–Fx chain at the braking stage
%  Answers: What is Fu(ux, Fxr)? How large is the Riccati gain applied to ux?
%  Is the spatial scaling 1/ux the amplifier?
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

% Stages to inspect: the braking entry region identified by binary search
k_list = [1385, 1390, 1394, 1400, 1410, 1420, 1445, 1490, 1495, 1555, 1655];

fprintf('%5s %7s %6s %8s %8s %8s %8s %10s %10s\n', ...
    'k','s[m]','ux','Fu(1,3)','Fu(1,2)','Fu(1,1)','rho_Fx','Gain_Fxr','DeltaFxr');
fprintf('%s\n', repmat('-',1,85));

for k = k_list
    if k > size(X_init_coarse,2)-1; continue; end
    xk = X_init_coarse(:, k);
    uk = U_fb_coarse(:, k);
    sk = tr_coarse.s(k);
    ds = tr_coarse.s(k+1) - tr_coarse.s(k);

    Fx_k = compute_Fx_fd(xk, uk, sk, p, tr_coarse, ds);
    Fu_k = compute_Fu_fd(xk, uk, sk, p, tr_coarse, ds);
    rho  = max(abs(eig(Fx_k)));

    % Estimate Riccati gain on Fxr for the ux equation
    % Using steady-state Vxx(1,1) estimate with clamped fx(1,1):
    fx11  = Fx_k(1,1);
    fx11c = min(abs(fx11), 0.990) * sign(fx11);
    [~, ~, cxx_k, ~, cuu_k] = cost_derivatives_fd(xk, uk, p, tr_coarse, k);
    Vxx11_ss = cxx_k(1,1) / max(1 - fx11c^2, 1e-4);

    fu13   = Fu_k(1,3);   % ∂ux_next/∂Fxr
    cuu33  = cuu_k(3,3);
    K_Fxr  = Vxx11_ss * fu13 / (cuu33 + fu13^2 * Vxx11_ss + 1e-8);
    dFxr   = K_Fxr * (xk(1) - p.v_max);

    % fprintf('%5d %7.1f %6.2f %8.4f %8.4f %8.4f %8.4f %10.2f %10.1f\n', ...
    %     k, sk, xk(1), fu13, Fu_k(1,2), Fu_k(1,1), rho, K_Fxr, dFxr);
    fprintf('%5d %7.1f %6.2f %12.6e %12.6e %12.6e %8.4f %10.2f %10.1f\n', ...
    k, sk, xk(1), fu13, Fu_k(1,2), Fu_k(1,1), rho, K_Fxr, dFxr);

end

% --- Spatial scaling check ---
% Fu should scale as 1/ux because spatial model divides by ux
% Plot Fu(1,3) * ux across stages to verify it is constant
N = min(1390, size(X_init_coarse,2)-1);
Fu13_raw    = nan(1,N);
Fu13_scaled = nan(1,N);   % Fu(1,3) * ux — should be ~constant if 1/ux scaling

for k = 1:10:N
    xk = X_init_coarse(:,k);
    uk = U_fb_coarse(:,k);
    sk = tr_coarse.s(k);
    ds = tr_coarse.s(k+1) - tr_coarse.s(k);
    Fu_k = compute_Fu_fd(xk, uk, sk, p, tr_coarse, ds);
    fprintf('Fu at k=1390 (scientific):\n');
    disp(Fu_k)   % MATLAB default uses scientific for small values

    Fu13_raw(k)    = Fu_k(1,3);
    Fu13_scaled(k) = Fu_k(1,3) * xk(1);   % undo spatial scaling
end

figure('Name','Script 4: Fu Spatial Scaling','Position',[100 100 1000 500]);
subplot(2,1,1);
plot(tr_coarse.s(1:N), Fu13_raw, 'b');
ylabel('F_u(u_x, F_{xr})'); xlabel('s [m]');
title('Raw: ∂u_{x,next}/∂F_{xr} — grows as 1/u_x during braking'); grid on;

subplot(2,1,2);
plot(tr_coarse.s(1:N), Fu13_scaled, 'r');
ylabel('F_u(1,3) × u_x'); xlabel('s [m]');
title('Scaled: if constant → spatial 1/u_x amplification confirmed'); grid on;


% At k=1390, check the scale of uk
disp(U_fb_coarse(:, 1390))
% If Fxr ~ O(1000), use eps = 1.0 instead of 1e-6
Fu_check = compute_Fu_fd(xk, uk, sk, p, tr_coarse, ds);
disp(Fu_check)
% where the scaled version uses eps = max(1e-4 * abs(uk(i)), 1e-4)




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

