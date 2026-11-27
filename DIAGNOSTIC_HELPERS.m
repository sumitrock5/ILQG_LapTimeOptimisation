%% =========================================================================
%  DIAGNOSTIC_HELPERS.m  —  run once before any of the 4 scripts
% =========================================================================
function Fx = compute_Fx_fd(x, u, s, p, tr, ds)
    nx    = numel(x);
    eps   = 1e-6;
    f0    = vehicle_dynamics_ds_curv(x, u, s, p, tr, ds, 0);
    Fx    = zeros(nx, nx);
    for i = 1:nx
        xp      = x; xp(i) = xp(i) + eps;
        Fx(:,i) = (vehicle_dynamics_ds_curv(xp, u, s, p, tr, ds, 0) - f0) / eps;
    end
end

function Fu = compute_Fu_fd(x, u, s, p, tr, ds)
    nx    = numel(x);
    nu    = numel(u);
    eps   = 1e-6;
    f0    = vehicle_dynamics_ds_curv(x, u, s, p, tr, ds, 0);
    Fu    = zeros(nx, nu);
    for i = 1:nu
        up      = u; up(i) = up(i) + eps;
        Fu(:,i) = (vehicle_dynamics_ds_curv(x, up, s, p, tr, ds, 0) - f0) / eps;
    end
end

function [l0, cx, cxx, cu, cuu] = cost_derivatives_fd(x, u, p_in, tr, k)
% Finite-difference cost Hessians. Passes u as u_prev to zero ctrl_smooth_cost.
% Also neutralises the hardcoded p.w_speed / p.v_max / p.v_min inside
% vehicle_cost_stage by passing the same p_in — those lines override
% whatever we pass anyway, so we cannot fix them here; just be aware.
    nx   = numel(x);
    nu   = numel(u);
    eps  = 1e-5;
    l0   = vehicle_cost_stage(x, u, u, p_in, tr, k);

    cx   = zeros(nx,1);
    cxx  = zeros(nx,nx);
    for i = 1:nx
        xp = x; xp(i) = xp(i) + eps;
        xm = x; xm(i) = xm(i) - eps;
        lp = vehicle_cost_stage(xp, u, u, p_in, tr, k);
        lm = vehicle_cost_stage(xm, u, u, p_in, tr, k);
        cx(i)     = (lp - lm)         / (2*eps);
        cxx(i,i)  = (lp - 2*l0 + lm)  / eps^2;
    end

    cu   = zeros(nu,1);
    cuu  = zeros(nu,nu);
    for i = 1:nu
        up = u; up(i) = up(i) + eps;
        um = u; um(i) = um(i) - eps;
        lpu = vehicle_cost_stage(x, up, u, p_in, tr, k);
        lmu = vehicle_cost_stage(x, um, u, p_in, tr, k);
        cu(i)    = (lpu - lmu)          / (2*eps);
        cuu(i,i) = (lpu - 2*l0 + lmu)   / eps^2;
    end
end
