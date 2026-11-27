%% diagnose_critical_window.m
% PURPOSE: Exact stage identification within the critical 50-stage window
% INPUT: k_lo, k_hi from Script 2
% OUTPUT: k_crit (exact stage), dominant state direction, recommended fix

init_file = 'init_result.mat';

fprintf('Loading: %s\n', init_file);

d = load(init_file);

car     = d.car;
tr_coarse    = d.path;
x0      = d.x0(1:9);
U_fb_coarse    = d.U_fb;          % controls from rollout_controls
X_init_coarse  = d.X_init(1:9,:); % states from rollout_controls

N       = size(U_fb_coarse, 2);
nx      = 9;

k_start = 1375;
k_end   = 1407;
N_w     = k_end - k_start;
state_names = {'ux','vy','r','phi','pdot','theta','qdot','ey','epsi'};

fprintf('\n=== Detailed diagnostic: stages %d to %d ===\n', k_start, k_end);

% Collect per-stage cxx diagonal and rho
cxx_diag_all = zeros(9, N_w);
rho_all      = zeros(1, N_w);

for ki = 1:N_w
    k  = k_start + ki - 1;
    xk = X_init_coarse(1:9, k);
    uk = U_fb_coarse(:, k);
    sk = tr_coarse.s(k);
    ds = tr_coarse.s(k+1) - tr_coarse.s(k);

    hx = [max(abs(xk(1)),10)*1e-5; max(abs(xk(2)),0.1)*1e-4;
          max(abs(xk(3)),0.01)*1e-4; max(abs(xk(4)),0.01)*1e-4;
          max(abs(xk(5)),0.01)*1e-4; max(abs(xk(6)),0.01)*1e-4;
          max(abs(xk(7)),0.01)*1e-4; max(abs(xk(8)),0.1)*1e-4;
          max(abs(xk(9)),0.01)*1e-4];

    % Fx spectral radius
    Fxk = zeros(9,9);
    for ix = 1:9
        dx = zeros(9,1); dx(ix) = hx(ix);
        xp = vehicle_dynamics_ds_curv(xk+dx, uk, sk, car, tr_coarse, ds, 0);
        xm = vehicle_dynamics_ds_curv(xk-dx, uk, sk, car, tr_coarse, ds, 0);
        Fxk(:,ix) = (xp - xm) / (2*hx(ix));
    end
    rho_all(ki) = max(abs(eig(Fxk)));

    % cxx diagonal
    l0 = vehicle_cost_stage(xk, uk, uk, car, tr_coarse, k);
    for ix = 1:9
        dx = zeros(9,1); dx(ix) = hx(ix);
        lp = vehicle_cost_stage(xk+dx, uk, uk, car, tr_coarse, k);
        lm = vehicle_cost_stage(xk-dx, uk, uk, car, tr_coarse, k);
        cxx_diag_all(ix, ki) = (lp - 2*l0 + lm) / hx(ix)^2;
    end
end

% Print full table
fprintf('\n%-6s %-8s %-8s %-8s  %s\n', 'k', 's[m]', 'kappa', 'rho', ...
    '  ux    vy     r    phi  pdot  theta  qdot   ey  epsi  [cxx diag]');
fprintf('%s\n', repmat('-', 1, 110));
for ki = 1:N_w
    k = k_start + ki - 1;
    flag = '';
    if rho_all(ki) > 1.01, flag = ' RHO'; end
    for ix = 1:9
        if ~isfinite(cxx_diag_all(ix,ki)) || abs(cxx_diag_all(ix,ki)) > 1e5
            flag = [flag sprintf(' CXX_%s_SPIKE', state_names{ix})];
        end
        if cxx_diag_all(ix,ki) < -1e-4
            flag = [flag sprintf(' CXX_%s_NEG', state_names{ix})];
        end
    end
    if ~isempty(flag)
        fprintf('k=%-4d s=%6.1f K=%+.4f rho=%.5f  [', ...
            k, tr_coarse.s(k), tr_coarse.K(k), rho_all(ki));
        fprintf('%6.1f ', cxx_diag_all(:,ki));
        fprintf(']  %s\n', flag);
    end
end

% Summary: which state has the most spikes
fprintf('\n=== State-level summary ===\n');
for ix = 1:9
    n_spike = sum(~isfinite(cxx_diag_all(ix,:)) | abs(cxx_diag_all(ix,:)) > 1e5);
    n_neg   = sum(cxx_diag_all(ix,:) < -1e-4);
    n_zero  = sum(abs(cxx_diag_all(ix,:)) < 1e-10);
    if n_spike > 0 || n_neg > 0 || n_zero > 5
        fprintf('  %s: %d spikes, %d negative, %d zero-curvature stages\n', ...
            state_names{ix}, n_spike, n_neg, n_zero);
    end
end


