%% diagnose_cxx_epsi.m
% PURPOSE: Check if epsi cost Hessian spikes at any chicane stage
% RUN: before any other diagnostic
% INTERPRET: SPIKE = cxx(9,9) > 1e5 → epsi_wrapped discontinuity is the cause

init_file = 'init_result.mat';

fprintf('Loading: %s\n', init_file);

d = load(init_file);

car     = d.car;
path    = d.path;
x0      = d.x0(1:9);
U_fb_coarse    = d.U_fb;          % controls from rollout_controls
X_init_coarse  = d.X_init(1:9,:); % states from rollout_controls

N       = size(U_fb_coarse, 2);
nx      = 9;

k_scan = 1000:2000;   % adjust to your chicane region
fprintf('%-6s %-8s %-10s %-12s %-8s\n', 'k', 's[m]', 'epsi[deg]', 'cxx(9,9)', 'flag');
fprintf('%s\n', repmat('-', 1, 55));

spike_found = false;
for k = k_scan
    xk = X_init_coarse(1:9, k);
    uk = U_fb_coarse(:, k);
    h9 = max(abs(xk(9)), 0.01) * 1e-4;

    l0 = vehicle_cost_stage(xk,       uk, uk, car, tr_coarse, k);
    dx = zeros(9,1); dx(9) = h9;
    lp = vehicle_cost_stage(xk+dx,    uk, uk, car, tr_coarse, k);
    lm = vehicle_cost_stage(xk-dx,    uk, uk, car, tr_coarse, k);
    c99 = (lp - 2*l0 + lm) / h9^2;

    is_spike = ~isfinite(c99) || abs(c99) > 1e5;
    spike_found = spike_found || is_spike;
    if is_spike
        fprintf('k=%-4d s=%6.1f  epsi=%+8.4f deg  cxx99=%.3e  *** SPIKE\n', ...
            k, tr_coarse.s(k), xk(9)*180/pi, c99);
    end
end

if ~spike_found
    fprintf('No spikes found. epsi_wrapped is NOT the cause.\n');
    fprintf('Proceed to Script 2.\n');
else
    fprintf('\n==> CAUSE CONFIRMED: epsi_wrapped discontinuity.\n');
    fprintf('==> Fix: replace mod(epsi+pi,2*pi)-pi with atan2(sin(epsi),cos(epsi)) in vehicle_cost_stage.m\n');
    fprintf('==> Do NOT proceed to Script 2 until fix is applied and re-verified.\n');
end


% At k=1399, print all eigenvalues of Fx — not just the spectral radius
xk = X_init_coarse(1:9, 1399);
uk = U_fb_coarse(:, 1399);
sk = tr_coarse.s(1399);
ds = tr_coarse.s(1400) - sk;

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

ev = eig(Fxk);
fprintf('All eigenvalues at k=1399:\n');
for i = 1:9
    fprintf('  |lambda_%d| = %.6f  (%+.6f %+.6fi)\n', i, abs(ev(i)), real(ev(i)), imag(ev(i)));
end

[V, D] = eig(Fxk);
ev = diag(D);
[~, idx] = max(abs(ev));
v7 = abs(V(:, idx));
v7 = v7 / max(v7);   % normalize
state_names = {'ux','vy','r','phi','pdot','theta','qdot','ey','epsi'};
fprintf('Dominant eigenvector for lambda=%.6f:\n', abs(ev(idx)));
for i = 1:9
    fprintf('  %s : %.6f\n', state_names{i}, v7(i));
end


%% Check warm start state at and around k=1394
fprintf('Warm start state inspection around k=1394:\n');
fprintf('%-6s %-8s %-8s %-8s %-8s %-8s %-8s %-8s %-8s %-8s %-8s\n', ...
    'k', 's[m]', 'ux', 'vy', 'r', 'phi', 'pdot', 'theta', 'qdot', 'ey', 'epsi');
for k = 1388:1400
    xk = X_init_coarse(:,k);
    uk = U_fb_coarse(:,k);
    fprintf('k=%-4d s=%5.1f  ux=%6.2f vy=%7.4f r=%7.4f phi=%8.5f pdot=%7.4f theta=%8.5f qdot=%7.4f ey=%7.4f epsi=%8.5f\n', ...
        k, tr_coarse.s(k), xk(1),xk(2),xk(3),xk(4),xk(5),xk(6),xk(7),xk(8),xk(9));
end

% Also check the actual forward step at k=1394
fprintf('\nForward step test at k=1394:\n');
k = 1394;
xk = X_init_coarse(:,k);
uk = U_fb_coarse(:,k);
ds = tr_coarse.s(k+1) - tr_coarse.s(k);
xn = vehicle_dynamics_ds_curv(xk, uk, tr_coarse.s(k), car, tr_coarse, ds, 0);
fprintf('xk: '); fprintf('%.4f ', xk); fprintf('\n');
fprintf('uk: '); fprintf('%.4f ', uk); fprintf('\n');
fprintf('xn: '); fprintf('%.4f ', xn); fprintf('\n');
fprintf('max(abs(xn)): %.4e\n', max(abs(xn)));
fprintf('ds at k=1394: %.4f m\n', ds);





