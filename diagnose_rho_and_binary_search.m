%% diagnose_rho_and_binary_search.m
% PURPOSE: Binary search to find the exact stage window causing divergence
% ASSUMES: Script 1 returned no spikes (epsi wrapping is clean)
% OUTPUT: k_crit — the first stage where rho(Fx) > 1.01 and Vxx blows up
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

%--- Part A: Spectral radius profile through chicane
k_scan = 1400:5:1700;
fprintf('Spectral radius profile:\n');
fprintf('%-6s %-8s %-8s %-10s\n', 'k', 's[m]', 'kappa', 'rho(Fx)');
fprintf('%s\n', repmat('-', 1, 40));

for k = k_scan
    xk = X_init_coarse(1:9, k);
    uk = U_fb_coarse(:, k);
    sk = tr_coarse.s(k);
    ds = tr_coarse.s(k+1) - tr_coarse.s(k);
    hx = [max(abs(xk(1)),10)*1e-5; max(abs(xk(2)),0.1)*1e-4;
          max(abs(xk(3)),0.01)*1e-4; max(abs(xk(4)),0.01)*1e-4;
          max(abs(xk(5)),0.01)*1e-4; max(abs(xk(6)),0.01)*1e-4;
          max(abs(xk(7)),0.01)*1e-4; max(abs(xk(8)),0.1)*1e-4;
          max(abs(xk(9)),0.01)*1e-4];
    Fxk = zeros(9,9);
    for ix = 1:9
        dx = zeros(9,1); dx(ix) = hx(ix);
        xp = vehicle_dynamics_ds_curv(xk+dx, uk, sk, car, tr_coarse, ds, 0);
        xm = vehicle_dynamics_ds_curv(xk-dx, uk, sk, car, tr_coarse, ds, 0);
        Fxk(:,ix) = (xp - xm) / (2*hx(ix));
    end
    rho = max(abs(eig(Fxk)));
    flag = '';
    if rho > 1.02, flag = '  *** RHO_HIGH'; end
    fprintf('k=%-4d  s=%6.1f  K=%+.4f  rho=%.6f%s\n', ...
        k, sk, tr_coarse.K(k), rho, flag);
end

%--- Part B: Binary search on k_end
fprintf('\n=== Binary search: first k_end that causes blowup ===\n');
k_lo = 1000;   % known good
k_hi = 2000;   % known bad (adjust if needed)

while k_hi - k_lo > 50
    k_mid = round((k_lo + k_hi) / 2);

    % Forward rollout stability check (proxy for optimizer health)
    X_fwd = zeros(9, k_mid+1);
    X_fwd(:,1) = X_init_coarse(:,1);
    diverged = false;
    for k = 1:k_mid
        xn = vehicle_dynamics_ds_curv(X_fwd(:,k), U_fb_coarse(:,k), ...
            tr_coarse.s(k), car, tr_coarse, tr_coarse.s(k+1)-tr_coarse.s(k), 0);
        X_fwd(:,k+1) = xn;
        if max(abs(xn)) > 1e6
            diverged = true;
            fprintf('  Forward rollout diverges at inner stage k=%d\n', k);
            break;
        end
    end

    % cxx(9,9) check over this window
    if ~diverged
        for k = k_lo:k_mid
            xk = X_init_coarse(1:9, k);
            uk = U_fb_coarse(:, k);
            h9 = max(abs(xk(9)), 0.01) * 1e-4;
            l0 = vehicle_cost_stage(xk, uk, uk, car, tr_coarse, k);
            dx = zeros(9,1); dx(9) = h9;
            lp = vehicle_cost_stage(xk+dx, uk, uk, car, tr_coarse, k);
            lm = vehicle_cost_stage(xk-dx, uk, uk, car, tr_coarse, k);
            c99 = (lp - 2*l0 + lm) / h9^2;
            if ~isfinite(c99) || abs(c99) > 1e5
                diverged = true;
                fprintf('  cxx(9,9) spike at k=%d (s=%.1fm): %.3e\n', ...
                    k, tr_coarse.s(k), c99);
                break;
            end
        end
    end

    if diverged
        k_hi = k_mid;
        fprintf('k_end=%4d → DIVERGES  (new range: %d–%d)\n', k_mid, k_lo, k_hi);
    else
        k_lo = k_mid;
        fprintf('k_end=%4d → stable    (new range: %d–%d)\n', k_mid, k_lo, k_hi);
    end
end

fprintf('\n==> Critical window: stages %d to %d  (s=%.1f to %.1fm)\n', ...
    k_lo, k_hi, tr_coarse.s(k_lo), tr_coarse.s(k_hi));
fprintf('==> Proceed to Script 3 for this window.\n');

