%% Run this BEFORE iLQG to check cuu and cxx health
init = load('init_result.mat');

car         = init.car;
path        = init.path;
x0          = init.x0;
u0          = init.u0;
F           = init.F;
U_fb        = init.U_fb;
X_init      = init.X_init;
J_init      = init.J_init;
path_init   = init.path_init;
path_ori    = init.path_ori;

ds=car.ds;

% skip =1;   % ds = 10m, N ≈ 578 stages
% path_coarse.s   = path.s(1:skip:end);
% path_coarse.K   = path.K(1:skip:end);
% path_coarse.w_l = path.w_l(1:skip:end);
% path_coarse.w_r = path.w_r(1:skip:end);
% path_coarse.psi = path.psi(1:skip:end);
% path_coarse.cline = path.cline(:,1:skip:end);
% N_opt = length(path_coarse.s) - 1;
% U_fb_coarse = U_fb(:, 1:skip:end);
% U_fb_coarse(2:3,:) = U_fb_coarse(2:3,:)/10; 



% In your main script — do this instead
skip_base = 1;
fine_indices = 1:skip_base:length(path.s);
if fine_indices(end) ~= length(path.s)
    fine_indices(end+1) = length(path.s);
end

% Build a "pre-coarse" path struct at skip=20
path_precoarse.s     = path.s(fine_indices);
path_precoarse.K     = path.K(fine_indices);
path_precoarse.w_l   = path.w_l(fine_indices);
path_precoarse.w_r   = path.w_r(fine_indices);
path_precoarse.psi   = path.psi(fine_indices);
path_precoarse.cline = path.cline(:,fine_indices);
% ... copy all other fields similarly

X_init_precoarse = X_init(:, fine_indices);
U_init_precoarse = U_fb(:, fine_indices(1:end-1));

% NOW run adaptive path on the pre-coarse grid
% ds_fine here = 20 * original_ds ≈ 10 m
% At ux=10 m/s, max_dt=0.08 → skip_k = floor(0.08*10/10) = floor(0.8) = 0
% So clamp skip_k = max(1, ...) keeps skip=1 at low speed
% At ux=30 m/s → skip_k = floor(0.08*30/10) = 2 → keeps every 2nd coarse point
max_dt    = 0.02;
tr_coarse = build_adaptive_path(path_precoarse, X_init_precoarse, max_dt);

X_init_coarse = X_init_precoarse(:, 1:tr_coarse.N);
U_fb_coarse   = U_init_precoarse(:, 1:tr_coarse.N-1);
path_coarse   = tr_coarse;

% U_fb_coarse(3,1) = 1000;

% Check eigenvectors — which state direction is unstable?
xk = X_init_coarse(1:9, 1);
uk = U_fb_coarse(:, 1);
s  = path_coarse.s(1);
ds = path_coarse.s(2) - path_coarse.s(1);

hx_vec = [max(abs(xk(1)),10)*1e-5; max(abs(xk(2)),0.1)*1e-4;
          max(abs(xk(3)),0.01)*1e-4; max(abs(xk(4)),0.01)*1e-4;
          max(abs(xk(5)),0.01)*1e-4; max(abs(xk(6)),0.01)*1e-4;
          max(abs(xk(7)),0.01)*1e-4; max(abs(xk(8)),0.1)*1e-4;
          max(abs(xk(9)),0.01)*1e-4];

Fx = zeros(9,9);
for ix = 1:9
    dx = zeros(9,1); dx(ix) = hx_vec(ix);
    xp = vehicle_dynamics_ds_curv(xk+dx, uk, s, car, path_coarse, ds, 0);
    xm = vehicle_dynamics_ds_curv(xk-dx, uk, s, car, path_coarse, ds, 0);
    Fx(:,ix) = (xp - xm) / (2*hx_vec(ix));
end

state_names = {'ux','vy','r','phi','pdot','theta','qdot','ey','epsi'};
[V, D] = eig(Fx);
[~, idx] = max(abs(diag(D)));
fprintf('Dominant eigenvector (real part):\n');
for i = 1:9
    fprintf('  %s: %.4f\n', state_names{i}, real(V(i,idx)));
end

% Also print full Fx matrix row/col norms
fprintf('\nFx column norms (sensitivity to each state perturbation):\n');
for i = 1:9
    fprintf('  d/d(%s): norm=%.4f\n', state_names{i}, norm(Fx(:,i)));
end

fprintf('soft_alpha = %.4f\n', car.soft_alpha);
k_max = find(abs(X_init_coarse(8,:)) == max(abs(X_init_coarse(8,:))), 1);
ey_max = X_init_coarse(8, k_max);
fprintf('Max ey = %.4f at k=%d, w_l=%.4f, w_r=%.4f\n', ...
        ey_max, k_max, path_coarse.w_l(k_max), path_coarse.w_r(k_max));
arg = car.soft_alpha * (ey_max - path_coarse.w_l(k_max));
fprintf('softplus argument = %.4f, exp(arg) = %.4e\n', arg, exp(arg));



% Check what the initial states and controls look like
fprintf('=== Initial state x0 ===\n');
fprintf('ux    = %.4f m/s\n',  X_init_coarse(1,1));
fprintf('vy    = %.4f m/s\n',  X_init_coarse(2,1));
fprintf('r     = %.4f rad/s\n', X_init_coarse(3,1));
fprintf('phi   = %.4f rad\n',  X_init_coarse(4,1));
fprintf('pdot  = %.4f rad/s\n', X_init_coarse(5,1));
fprintf('theta = %.4f rad\n',  X_init_coarse(6,1));
fprintf('qdot  = %.4f rad/s\n', X_init_coarse(7,1));
fprintf('ey    = %.4f m\n',    X_init_coarse(8,1));
fprintf('epsi  = %.4f rad\n',  X_init_coarse(9,1));

fprintf('\n=== Initial controls U_fb_coarse(:,1) ===\n');
fprintf('delta = %.6f rad\n',  U_fb_coarse(1,1));
fprintf('Fxf   = %.2f N\n',    U_fb_coarse(2,1));
fprintf('Fxr   = %.2f N\n',    U_fb_coarse(3,1));

%% Targeted chicane diagnostic — run after building path_coarse

k_chicane = find(tr_coarse.s >= 950, 1, 'first');
fprintf('\n=== Chicane Diagnostic (s≈950m, k=%d) ===\n', k_chicane);

% Check spectral radius over ±50 stages around chicane
fprintf('\nSpectral radius around chicane:\n');
for k = k_chicane-10 : 5 : k_chicane+10
    k = max(1, min(k, tr_coarse.N-1));
    xk = X_init_coarse(1:9, k);
    uk = U_fb_coarse(:, k);
    s  = tr_coarse.s(k);
    ds = tr_coarse.s(k+1) - tr_coarse.s(k);
    
    hx = [max(abs(xk(1)),10)*1e-5; max(abs(xk(2)),0.1)*1e-4;
          max(abs(xk(3)),0.01)*1e-4; max(abs(xk(4)),0.01)*1e-4;
          max(abs(xk(5)),0.01)*1e-4; max(abs(xk(6)),0.01)*1e-4;
          max(abs(xk(7)),0.01)*1e-4; max(abs(xk(8)),0.1)*1e-4;
          max(abs(xk(9)),0.01)*1e-4];
    
    Fxk = zeros(9,9);
    for ix = 1:9
        dx = zeros(9,1); dx(ix) = hx(ix);
        xp = vehicle_dynamics_ds_curv(xk+dx, uk, s, car, tr_coarse, ds, 0);
        xm = vehicle_dynamics_ds_curv(xk-dx, uk, s, car, tr_coarse, ds, 0);
        Fxk(:,ix) = (xp - xm) / (2*hx(ix));
    end
    
    rho = max(abs(eig(Fxk)));
    fprintf('  k=%4d  s=%6.1fm  kappa=%+.4f  ux=%.1f  rho=%.6f\n', ...
            k, s, tr_coarse.K(k), xk(1), rho);
end

% Check cuu and cxx specifically at chicane stages
fprintf('\ncuu/cxx at chicane:\n');
[~,~,~,~,~,~,~,~,~,cxx_c,~,cuu_c] = ...
    combined_dyn_cst(X_init_coarse(1:9,:), U_fb_coarse, 1, car, tr_coarse);

for k = k_chicane-5 : 5 : k_chicane+5
    k = max(1, min(k, tr_coarse.N-1));
    ev_uu = eig(cuu_c(:,:,k));
    ev_xx = eig(cxx_c(:,:,k));
    fprintf('  k=%4d  s=%6.1fm  min_cuu=%.2e  min_cxx=%.2e\n', ...
            k, tr_coarse.s(k), min(ev_uu), min(ev_xx));
end

% Print kappa and kappa_dot profile through chicane
fprintf('\nKappa profile through chicane:\n');
for k = k_chicane-10 : 2 : k_chicane+10
    k = max(1, min(k, tr_coarse.N-1));
    kd = (tr_coarse.K(min(k+1,end)) - tr_coarse.K(k)) / ...
         (tr_coarse.s(min(k+1,end)) - tr_coarse.s(k));
    fprintf('  k=%4d  s=%6.1fm  kappa=%+.5f  kappa_dot=%+.5f  ux=%.1f\n', ...
            k, tr_coarse.s(k), tr_coarse.K(k), kd, X_init_coarse(1,k));
end


% Pinpoint rho=1.455 at k=1201
k_bad = 1201;
xk = X_init_coarse(1:9, k_bad);
uk = U_fb_coarse(:, k_bad);
s  = tr_coarse.s(k_bad);
ds = tr_coarse.s(k_bad+1) - tr_coarse.s(k_bad);

fprintf('State at k=%d:\n', k_bad);
state_names = {'ux','vy','r','phi','pdot','theta','qdot','ey','epsi'};
for i = 1:9
    fprintf('  %s = %.6f\n', state_names{i}, xk(i));
end
fprintf('  ds = %.4f m\n', ds);
fprintf('  kappa = %.5f\n', tr_coarse.K(k_bad));

% Full Fx at this stage
hx = [max(abs(xk(1)),10)*1e-5; max(abs(xk(2)),0.1)*1e-4;
      max(abs(xk(3)),0.01)*1e-4; max(abs(xk(4)),0.01)*1e-4;
      max(abs(xk(5)),0.01)*1e-4; max(abs(xk(6)),0.01)*1e-4;
      max(abs(xk(7)),0.01)*1e-4; max(abs(xk(8)),0.1)*1e-4;
      max(abs(xk(9)),0.01)*1e-4];

Fxk = zeros(9,9);
for ix = 1:9
    dx = zeros(9,1); dx(ix) = hx(ix);
    xp = vehicle_dynamics_ds_curv(xk+dx, uk, s, car, tr_coarse, ds, 0);
    xm = vehicle_dynamics_ds_curv(xk-dx, uk, s, car, tr_coarse, ds, 0);
    Fxk(:,ix) = (xp - xm) / (2*hx(ix));
end

% Print full Fx
fprintf('\nFx at k=%d:\n', k_bad);
for i = 1:9
    fprintf('  ');
    for j = 1:9
        fprintf('%+8.4f ', Fxk(i,j));
    end
    fprintf('\n');
end

% Dominant eigenvector
[V,D] = eig(Fxk);
ev = abs(diag(D));
[~, idx] = max(ev);
fprintf('\nDominant eigenvalue: %.6f%+.6fi\n', real(D(idx,idx)), imag(D(idx,idx)));
fprintf('Dominant eigenvector:\n');
for i = 1:9
    fprintf('  %s: %+.4f\n', state_names{i}, real(V(i,idx)));
end

% Column norms — which state sensitivity is causing rho>1
fprintf('\nFx column norms at k=%d:\n', k_bad);
for i = 1:9
    fprintf('  d/d(%s): %.4f\n', state_names{i}, norm(Fxk(:,i)));
end




% Also check spectral radius at stage 1 vs stage 20 vs stage 50
fprintf('\n=== Spectral radius by stage ===\n');
for k = [1 2 3 4 5 10 20 30 50]
    xk = X_init_coarse(1:9, k);
    uk = U_fb_coarse(:, k);
    s  = path_coarse.s(k);
    ds = path_coarse.s(min(k+1,end)) - path_coarse.s(k);
    x0n = vehicle_dynamics_ds_curv(xk, uk, s, car, path_coarse, ds, 0);
    Fx = zeros(9,9);
    hx_vec(1) = max(abs(xk(1)),10.0)*1e-5;
    hx_vec(2) = max(abs(xk(2)),0.1)*1e-4;
    hx_vec(3) = max(abs(xk(3)),0.01)*1e-4;
    hx_vec(4) = max(abs(xk(4)),0.01)*1e-4;
    hx_vec(5) = max(abs(xk(5)),0.01)*1e-4;
    hx_vec(6) = max(abs(xk(6)),0.01)*1e-4;
    hx_vec(7) = max(abs(xk(7)),0.01)*1e-4;
    hx_vec(8) = max(abs(xk(8)),0.1)*1e-4;
    hx_vec(9) = max(abs(xk(9)),0.01)*1e-4;
    for ix = 1:9
        dx = zeros(9,1); dx(ix) = hx_vec(ix);
        xp = vehicle_dynamics_ds_curv(xk+dx, uk, s, car, path_coarse, ds, 0);
        xm = vehicle_dynamics_ds_curv(xk-dx, uk, s, car, path_coarse, ds, 0);
        Fx(:,ix) = (xp - xm) / (2*hx_vec(ix));
    end
    [V,D] = eig(Fx);
    ev = abs(diag(D));
    [sr, idx] = max(ev);
    fprintf('Stage %3d (s=%.1fm): rho=%.6f  dominant eig=[%.4f%+.4fi]\n', ...
        k, s, sr, real(D(idx,idx)), imag(D(idx,idx)));
end


% Call combined_dyn_cst in derivative mode at the initial trajectory
[~, ~, ~, ~, ~, ~, ~, ~, ~, cxx_test, ~, cuu_test] = ...
    combined_dyn_cst(X_init_coarse(1:9,:), U_fb_coarse, 1, car, path_coarse);

% Check cuu at a few stages
fprintf('=== cuu eigenvalue check ===\n');
for k = [1, 10, 50, 100]
    ev = eig(cuu_test(:,:,k));
    fprintf('Stage %3d: cuu eigs = [%+.4e, %+.4e, %+.4e]  PD=%d\n', ...
        k, ev(1), ev(2), ev(3), all(ev > 0));
end

% Check cxx at a few stages
fprintf('\n=== cxx eigenvalue check ===\n');
for k = [1, 10, 50, 100]
    ev = eig(cxx_test(:,:,k));
    fprintf('Stage %3d: min cxx eig = %+.4e  PD=%d\n', ...
        k, min(ev), all(ev > 0));
end

s100 = path_coarse.s(100);
ey100 = X_init_coarse(8, 100);
wl100 = path_coarse.w_l(100);
wr100 = path_coarse.w_r(100);
fprintf('s=%.1fm  ey=%.3fm  w_l=%.3fm  w_r=%.3fm\n', s100, ey100, wl100, wr100);

for k = 90:110
    ev = eig(cxx_test(:,:,k));
    if min(ev) < -1e-3
        fprintf('Stage %d (s=%.1fm): min cxx eig = %.4e\n', k, path_coarse.s(k), min(ev));
    end
end

% Add this to your diagnostic for stage 100
k_check = 100;
[~, ~, ~, ~, ~, ~, ~, ~, ~, cxx_test, ~, ~] = ...
    combined_dyn_cst(X_init_coarse(1:9,:), U_fb_coarse, 1, car, path_coarse);

C = cxx_test(:,:,k_check);
[V, D] = eig(C);
[min_ev, idx] = min(diag(D));
fprintf('Min eigenvalue: %.4f\n', min_ev);
fprintf('Eigenvector (most negative direction):\n');
state_names = {'ux','vy','r','phi','pdot','theta','qdot','ey','epsi'};
for i = 1:9
    fprintf('  %s: %.4f\n', state_names{i}, V(i,idx));
end

% Also print the full cxx matrix at this stage
fprintf('\ncxx matrix at stage %d:\n', k_check);
for i = 1:9
    fprintf('  ');
    for j = 1:9
        fprintf('%+8.2f ', C(i,j));
    end
    fprintf('\n');
end


% Check Fx spectral radius
fprintf('\n=== Fx spectral radius check ===\n');
[~, ~, fx_test, ~] = combined_dyn_cst(X_init_coarse(1:9,:), U_fb_coarse, 1, car, path_coarse);
for k = [1, 10, 50, 100]
    sr = max(abs(eig(fx_test(:,:,k))));
    fprintf('Stage %3d: spectral_radius(Fx) = %.8f\n', k, sr);
end

% Check the continuous-time Jacobian A = df/dx at stage 1
% This tells you if the CT model itself is unstable
xk_10 = [xk(1:9); path_coarse.s(1)];  % 10-state CT form
A_ct = zeros(9,9);
for ix = 1:9
    dx = zeros(10,1); dx(ix) = hx_vec(ix);
    xdot_p = vehicle_dynamics_ct_curv(xk_10+dx, uk, car, path_coarse.K(1));
    xdot_m = vehicle_dynamics_ct_curv(xk_10-dx, uk, car, path_coarse.K(1));
    A_ct(:,ix) = (xdot_p(1:9) - xdot_m(1:9)) / (2*hx_vec(ix));
end
ev_ct = eig(A_ct);
fprintf('CT eigenvalues (real parts):\n');
fprintf('  %.4f %+.4fi\n', [real(ev_ct)'; imag(ev_ct)']);







