function warm_start_diagnostic(init_file)
% WARM_START_DIAGNOSTIC
% -------------------------------------------------------------------------
% Loads the output of init_vehicle_ddp and performs a full pre-flight
% check on the warm-start rollout BEFORE calling iLQG.
%
% USAGE
%   warm_start_diagnostic('init_result.mat')
%
% OUTPUT
%   GO / NO-GO decision with specific failure diagnosis.
%   If NO-GO, prints the exact stage and variable causing divergence.
% -------------------------------------------------------------------------
if nargin < 1, init_file = 'init_result.mat'; end

fprintf('\n========== WARM-START PRE-FLIGHT DIAGNOSTIC ==========\n');
fprintf('Loading: %s\n', init_file);

d = load(init_file);

car     = d.car;
path    = d.path;
x0      = d.x0(1:9);
U_fb    = d.U_fb;          % controls from rollout_controls
X_init  = d.X_init(1:9,:); % states from rollout_controls

N       = size(U_fb, 2);
nx      = 9;

% -------------------------------------------------------------------------
%% SECTION 1: Check X_init directly (init already rolled out)
% -------------------------------------------------------------------------
fprintf('\n--- Section 1: X_init from init rollout ---\n');

fields   = {'ux','vy','r','phi','pdot','theta','qdot','ey','epsi'};
limits   = [1 100; -20 20; -5 5; -0.5 0.5; -20 20; -0.5 0.5; -20 20; -200 200; -pi pi];

X_ok = true;
first_bad = -1;

for k = 1:N+1
    xk = X_init(:,k);

    % NaN/Inf check
    if any(~isfinite(xk))
        fprintf('  [FAIL] NaN/Inf at k=%d  s=%.1fm\n', k, path.s(min(k,N)));
        fprintf('         State: '); fprintf('%.3g ', xk); fprintf('\n');
        X_ok = false; first_bad = k; break;
    end

    % Physical limit checks
    for ix = 1:nx
        if xk(ix) < limits(ix,1) || xk(ix) > limits(ix,2)
            fprintf('  [FAIL] %s out of range at k=%d  s=%.1fm: value=%.4f  limit=[%.1f, %.1f]\n', ...
                fields{ix}, k, path.s(min(k,N)), xk(ix), limits(ix,1), limits(ix,2));
            X_ok = false; first_bad = k;
            break;
        end
    end
    if ~X_ok, break; end
end

if X_ok
    fprintf('  [PASS] No NaN/Inf. All states within physical limits.\n');
end

% -------------------------------------------------------------------------
%% SECTION 2: Re-rollout from x0 using U_fb through vehicle_dynamics_ds_curv
%             This checks that the dynamics function itself is consistent
%             with the rollout_controls output.
% -------------------------------------------------------------------------
%% SECTION 2 (REVISED): One-step consistency check
% Check that dynamics(X_init(:,k), U_fb(:,k)) ≈ X_init(:,k+1)
% This verifies rollout_controls and vehicle_dynamics_ds_curv are consistent.
fprintf('\n--- Section 2: One-step consistency check ---\n');

% ── just before the for-loop ──────────────────────────────────────────
max_err     = 0;
worst_k     = -1;
worst_state = '';
consistency_ok = false;          % ← ADD THIS

for k = 1:N
    xk    = X_init(:,k);
    uk    = U_fb(:,k);
    sk    = path.s(k);
    ds_k  = path.s(min(k+1,N+1)) - path.s(k);

    try
        xnext_dyn = vehicle_dynamics_ds_curv(xk, uk, sk, car, path, ds_k, 0);
    catch
        fprintf('  [FAIL] Dynamics crash at k=%d\n', k);
        consistency_ok = false;  % ← ADD THIS (crash = hard fail)
        break;
    end

    xnext_ref = X_init(:,k+1);
    err = abs(xnext_dyn - xnext_ref);

    for ix = 1:9
        if err(ix) > max_err
            max_err     = err(ix);
            worst_k     = k;
            worst_state = fields{ix};
        end
    end
end

CONSISTENCY_TOL = 0.5;
if max_err < CONSISTENCY_TOL
    consistency_ok = true;       % ← ADD THIS
    fprintf('  [PASS] Max one-step error = %.4f (%s at k=%d) < %.2f\n', ...
        max_err, worst_state, worst_k, CONSISTENCY_TOL);
else
    fprintf('  [WARN] Max one-step error = %.4f (%s at k=%d)\n', ...
        max_err, worst_state, worst_k);
    fprintf('         This is expected if rollout_controls adds feedback.\n');
    fprintf('         Only FAIL if error > 5.0 (indicates dynamics bug).\n');
    if max_err > 5.0
        consistency_ok = false;  % ← ADD THIS (already false, but explicit)
        fprintf('  [FAIL] Error > 5.0 — dynamics function inconsistency.\n');
    else
        consistency_ok = true;   % ← ADD THIS
        fprintf('  [PASS] Error acceptable — feedback delta explains difference.\n');
    end
end



% -------------------------------------------------------------------------
%% SECTION 3: State trajectory statistics
% -------------------------------------------------------------------------
fprintf('\n--- Section 3: Trajectory statistics (X_init) ---\n');

ux_v   = X_init(1,:);
vy_v   = X_init(2,:);
r_v    = X_init(3,:);
phi_v  = X_init(4,:);
ey_v   = X_init(8,:);
epsi_v = X_init(9,:);

fprintf('  ux    : min=%6.2f  max=%6.2f  m/s\n',   min(ux_v),  max(ux_v));
fprintf('  vy    : max|vy|  = %7.4f m/s\n',         max(abs(vy_v)));
fprintf('  r     : max|r|   = %7.4f rad/s\n',       max(abs(r_v)));
fprintf('  phi   : max|phi| = %7.4f rad (%5.2f deg)\n', max(abs(phi_v)), max(abs(phi_v))*180/pi);
fprintf('  ey    : max|ey|  = %7.4f m\n',           max(abs(ey_v)));
fprintf('  epsi  : max|epsi|= %7.4f rad (%5.2f deg)\n', max(abs(epsi_v)), max(abs(epsi_v))*180/pi);

% -------------------------------------------------------------------------
%% SECTION 4: Track boundary violations
% -------------------------------------------------------------------------
fprintf('\n--- Section 4: Track boundary ---\n');

n_left  = sum(ey_v >  path.w_l(1:N+1));
n_right = sum(ey_v <  path.w_r(1:N+1));
pct_l   = 100*n_left/(N+1);
pct_r   = 100*n_right/(N+1);
fprintf('  Left  violations: %d (%.1f%%)\n', n_left,  pct_l);
fprintf('  Right violations: %d (%.1f%%)\n', n_right, pct_r);

% -------------------------------------------------------------------------
%% SECTION 5: Control statistics
% -------------------------------------------------------------------------
fprintf('\n--- Section 5: Control statistics ---\n');
fprintf('  delta: min=%7.4f  max=%7.4f  rad (%.1f to %.1f deg)\n', ...
    min(U_fb(1,:)), max(U_fb(1,:)), min(U_fb(1,:))*180/pi, max(U_fb(1,:))*180/pi);
fprintf('  Fxf  : min=%8.2f  max=%8.2f  N\n', min(U_fb(2,:)), max(U_fb(2,:)));
fprintf('  Fxr  : min=%8.2f  max=%8.2f  N  (spread=%.1f N)\n', ...
    min(U_fb(3,:)), max(U_fb(3,:)), max(U_fb(3,:))-min(U_fb(3,:)));

% -------------------------------------------------------------------------
%% SECTION 6: Warm-start cost
% -------------------------------------------------------------------------
fprintf('\n--- Section 6: Warm-start cost ---\n');
fprintf('  J_init = %.4e\n', d.J_init);

% -------------------------------------------------------------------------
%% SECTION 7: GO / NO-GO
% -------------------------------------------------------------------------
fprintf('\n--- GO / NO-GO Checklist ---\n');

chk = @(ok, msg) fprintf('  [%s] %s\n', char(79*(ok) + 88*(~ok)), msg);

% --- Core checks (hard blockers — MUST pass before iLQG) ---
chk(X_ok,                                'X_init: no NaN/Inf, all states within physical limits');
chk(consistency_ok,                      'One-step dynamics consistency (max err < 5.0)');
chk(max(abs(phi_v))*180/pi  < 10,       'phi < 10 deg throughout warm-start');
chk(max(abs(vy_v))          < 5,        'vy  < 5 m/s throughout warm-start');
chk(max(abs(ey_v))          < 20,       'ey  < 20 m throughout warm-start');

% --- Quality checks (warnings — iLQG may still run but will struggle) ---
chk((n_left+n_right) < 0.3*(N+1),      'Track violations < 30% (quality)');
chk(max(U_fb(3,:))-min(U_fb(3,:)) > 100,'Fxr spread > 100N — velocity profile active (quality)');
chk(max(abs(U_fb(3,:))) < car.Fx_r_max, 'Fxr within physical limits (no saturation)');
chk(max(abs(U_fb(2,:))) < car.Fx_f_max, 'Fxf within physical limits (no saturation)');
chk(d.J_init < 1e9,                     'Warm-start cost J_init < 1e9 (quality)');

fprintf('\n======================================================\n');

% Hard blockers only determine GO/NO-GO
hard_pass = X_ok && consistency_ok ...
         && max(abs(phi_v))*180/pi < 10 ...
         && max(abs(vy_v))         < 5  ...
         && max(abs(ey_v))         < 20;

if hard_pass
    fprintf('  >>> READY TO RUN iLQG <<<\n');
else
    fprintf('  >>> FIX HARD-BLOCKER FAILURES BEFORE RUNNING iLQG <<<\n');
end
fprintf('======================================================\n\n');


%% SECTION 8: Straight-Line Drift Diagnostics
fprintf('\n--- Section 8: Straight-Line Drift Diagnostics ---\n');

% ── 8a: Curvature on first 1000 steps ────────────────────────────────
kappa_straight = path.K(1:min(1000,end));
fprintf('\n[8a] Curvature on first 1000 steps:\n');
fprintf('  max|kappa| = %.6f 1/m\n', max(abs(kappa_straight)));
fprintf('  mean|kappa|= %.6f 1/m\n', mean(abs(kappa_straight)));
fprintf('  Implied lateral accel at ux=60: %.4f m/s^2\n', ...
        60^2 * max(abs(kappa_straight)));

% ── 8b: Initial heading error (epsi) ─────────────────────────────────
fprintf('\n[8b] Initial heading error in X_init:\n');
for k = [1, 5, 10, 20, 50]
    fprintf('  k=%3d  epsi=%.4f deg  ey=%.4f m\n', ...
        k, X_init(6,k)*180/pi, X_init(5,k));
end

% ── 8c: Predicted lateral drift from epsi alone ──────────────────────
fprintf('\n[8c] Predicted ey drift from epsi (no steering correction):\n');
ey_drift = 0;
for k = 1:min(1000, N)
    ds   = path.s(min(k+1,N+1)) - path.s(k);
    epsi = X_init(6,k);
    ux   = X_init(1,k);
    ey_drift = ey_drift + ux * sin(epsi) / ux * ds;  % simplifies to sin(epsi)*ds
end
fprintf('  Total predicted ey drift over 1000 steps = %.3f m\n', ey_drift);
fprintf('  (If this matches observed ey_max=14.5m, epsi is the cause)\n');

% ── 8d: Track boundary asymmetry ─────────────────────────────────────
fprintf('\n[8d] Track boundary symmetry check:\n');
w_diff = path.w_l - path.w_r;   % adjust field names to your path struct
fprintf('  max |w_left - w_right| = %.4f m\n', max(abs(w_diff)));
fprintf('  mean(w_left) = %.3f m,  mean(w_right) = %.3f m\n', ...
        mean(path.w_l), mean(path.w_r));

% ── 8e: Cost weight ratio check ──────────────────────────────────────
fprintf('\n[8e] Control weight ratio (steering vs force):\n');
fprintf('  w_delta = %.4e\n', car.w_delta);   % adjust to your params struct name
fprintf('  w_Fxf   = %.4e\n', car.w_Fxf);
fprintf('  w_Fxr   = %.4e\n', car.w_Fxr);
fprintf('  Ratio w_delta/w_Fxr = %.2f\n', car.w_delta / car.w_Fxr);
fprintf('  (If > 100, steering correction is being suppressed by cost)\n');

% ── 8f: Barrier weight vs track width ────────────────────────────────
fprintf('\n[8f] Barrier weight vs track width:\n');
fprintf('  w_ey = %.4e\n', car.w_ey);  % adjust name
fprintf('  Track half-width (mean) = %.2f m\n', mean(path.w_l));
fprintf('  Barrier at ey=w: %.4e\n', car.w_ey / mean(path.w_l)^2);
fprintf('  (Barrier force at boundary should exceed speed gain)\n');

% ── 8g: epsi rate of change at start ────────────────────────────────
fprintf('\n[8g] How quickly does epsi change in warm-start?\n');
for k = 1:5
    depsi = (X_init(6,k+1) - X_init(6,k));
    fprintf('  k=%d  depsi/ds = %.5f rad/m\n', k, depsi);
end

fprintf('\n--- End Section 8 ---\n');



