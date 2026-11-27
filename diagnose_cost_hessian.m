%% =========================================================================
%  diagnose_cost_hessian.m
%  Exhaustive diagnostic for vehicle_cost_stage Hessian correctness
%  Run after loading init_result.mat into workspace
% =========================================================================

clear all; clc;
fprintf('=================================================================\n');
fprintf('  COST HESSIAN DIAGNOSTIC SCRIPT\n');
fprintf('=================================================================\n\n');

%% --- 0. LOAD DATA --------------------------------------------------------
data   = load('init_result.mat');
p      = data.car;
tr     = data.path;
X      = data.X_init;
U      = data.U_fb;
N      = size(U, 2)-5000;
nx     = size(X, 1);
nu     = size(U, 1);

% Pick a mid-trajectory stage for testing
k_test = round(N/2);
xk     = X(:, k_test);
uk     = U(:, k_test);
uk_prev = (k_test > 1) * U(:, k_test-1);  % zero if k=1

fprintf('[INFO] Loaded data: N=%d stages, nx=%d, nu=%d\n', N, nx, nu);
fprintf('[INFO] Diagnostic stage: k = %d\n\n', k_test);

%% --- 1. PARAMETER INVENTORY ---------------------------------------------
fprintf('-----------------------------------------------------------------\n');
fprintf('SECTION 1: PARAMETER INVENTORY\n');
fprintf('-----------------------------------------------------------------\n');

state_fields  = {'w_vy','w_r','w_phi','w_p','w_theta','w_q','w_ey','w_epsi'};
state_labels  = {'vy','r','phi','p_roll','theta','q_pitch','ey','epsi'};
control_fields = {'w_u','w_du'};
norm_fields    = {'omega_n_roll','omega_n_pitch','phi_max','theta_max', ...
                  'ey_max','epsi_max','vy_max','r_max','p_max','q_max'};
phys_fields    = {'m','Ix','Iy','Iz','lf','lr','h_cg'};

fprintf('\n  State Weights:\n');
for i = 1:numel(state_fields)
    f = state_fields{i};
    if isfield(p, f)
        fprintf('    p.%-15s = %12.6f\n', f, p.(f));
    else
        fprintf('    p.%-15s = [NOT FOUND]\n', f);
    end
end

fprintf('\n  Control Weights:\n');
for i = 1:numel(control_fields)
    f = control_fields{i};
    if isfield(p, f)
        fprintf('    p.%-15s = %12.6f\n', f, p.(f));
    else
        fprintf('    p.%-15s = [NOT FOUND]\n', f);
    end
end

fprintf('\n  Normalization / Natural Frequency Fields:\n');
for i = 1:numel(norm_fields)
    f = norm_fields{i};
    if isfield(p, f)
        fprintf('    p.%-20s = %12.6f\n', f, p.(f));
    else
        fprintf('    p.%-20s = [NOT FOUND]\n', f);
    end
end

fprintf('\n  Physical Parameters:\n');
for i = 1:numel(phys_fields)
    f = phys_fields{i};
    if isfield(p, f)
        fprintf('    p.%-10s = %12.4f\n', f, p.(f));
    end
end

%% --- 2. NATURAL FREQUENCY BACK-CALCULATION -------------------------------
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 2: NATURAL FREQUENCY BACK-CALCULATION\n');
fprintf('-----------------------------------------------------------------\n');

% Roll
if isfield(p,'kphi_f') && isfield(p,'kphi_r') && isfield(p,'Ix')
    omega_roll_calc = sqrt((p.kphi_f + p.kphi_r) / p.Ix);
    fprintf('  Computed omega_n_roll  = sqrt((kphi_f+kphi_r)/Ix) = %.4f rad/s\n', omega_roll_calc);
end
if isfield(p,'omega_n_roll')
    fprintf('  Stored  p.omega_n_roll                             = %.4f rad/s\n', p.omega_n_roll);
    if exist('omega_roll_calc','var')
        fprintf('  Match: %s\n', ternary(abs(omega_roll_calc - p.omega_n_roll) < 1e-3, 'YES', 'NO — MISMATCH'));
    end
end

% Pitch
if isfield(p,'ktheta') && isfield(p,'Iy')
    omega_pitch_calc = sqrt(p.ktheta / p.Iy);
    fprintf('  Computed omega_n_pitch = sqrt(ktheta/Iy)           = %.4f rad/s\n', omega_pitch_calc);
end
if isfield(p,'omega_n_pitch')
    fprintf('  Stored  p.omega_n_pitch                            = %.4f rad/s\n', p.omega_n_pitch);
    if exist('omega_pitch_calc','var')
        fprintf('  Match: %s\n', ternary(abs(omega_pitch_calc - p.omega_n_pitch) < 1e-3, 'YES', 'NO — MISMATCH'));
    end
end

%% --- 3. ISOLATED FD HESSIAN VS EXPECTED -----------------------------------
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 3: ISOLATED FD HESSIAN vs EXPECTED (per state)\n');
fprintf('-----------------------------------------------------------------\n');

hx_sweep = [1e-3, 1e-4, 1e-5, 1e-6];
state_names = {'vx','vy','r','phi','p_roll','theta','q_pitch','ey','epsi'};
% Map state indices to weight fields
state_weight_map = {[], 'w_vy','w_r','w_phi','w_p','w_theta','w_q','w_ey','w_epsi'};

fprintf('  %-10s | %-8s | %-12s | %-12s | %-10s | %s\n', ...
    'State','Index','cxx_FD(h=1e-4)','2*weight','Ratio','Status');
fprintf('  %s\n', repmat('-',1,75));

for ix = 1:nx-1
    ei = zeros(nx,1); ei(ix) = 1;
    hx = 1e-4;

    try
        c0 = vehicle_cost_stage(xk,        uk, uk_prev, p, tr, k_test);
        cp = vehicle_cost_stage(xk+hx*ei,  uk, uk_prev, p, tr, k_test);
        cm = vehicle_cost_stage(xk-hx*ei,  uk, uk_prev, p, tr, k_test);
        cxx_fd = (cp - 2*c0 + cm) / hx^2;

        % Expected value
        if ix <= numel(state_weight_map) && ~isempty(state_weight_map{ix}) && isfield(p, state_weight_map{ix})
            w_expected = p.(state_weight_map{ix});
            expected   = 2 * w_expected;
            ratio      = cxx_fd / expected;
            if abs(ratio - 1.0) < 0.05
                status = 'OK';
            elseif abs(ratio - 0.5) < 0.05
                status = 'HALF — check normalization (div by sqrt(2)?)';
            elseif ratio < 0.01
                status = 'NEAR ZERO — normalized by large freq^2';
            elseif ratio > 1.5
                status = 'INFLATED — double counting suspected';
            else
                status = sprintf('RATIO=%.3f — investigate', ratio);
            end
            fprintf('  %-10s | %5d   | %12.4f | %12.4f | %10.4f | %s\n', ...
                state_names{ix}, ix, cxx_fd, expected, ratio, status);
        else
            fprintf('  %-10s | %5d   | %12.4f | %12s | %10s | no weight defined\n', ...
                state_names{ix}, ix, cxx_fd, 'N/A', 'N/A');
        end
    catch ME
        fprintf('  %-10s | %5d   | ERROR: %s\n', state_names{ix}, ix, ME.message);
    end
end

%% --- 4. FD STEP SIZE SENSITIVITY (for phi and ey only) -------------------
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 4: FD STEP SIZE SENSITIVITY (phi index=4, ey index=8)\n');
fprintf('-----------------------------------------------------------------\n');

for ix = [4, 8]  % phi and ey
    fprintf('\n  State index %d (%s):\n', ix, state_names{ix});
    fprintf('  %-12s | %-14s\n', 'h', 'cxx_FD');
    fprintf('  %s\n', repmat('-', 1, 30));
    ei = zeros(nx,1); ei(ix) = 1;
    for hx = hx_sweep
        try
            c0 = vehicle_cost_stage(xk,       uk, uk_prev, p, tr, k_test);
            cp = vehicle_cost_stage(xk+hx*ei, uk, uk_prev, p, tr, k_test);
            cm = vehicle_cost_stage(xk-hx*ei, uk, uk_prev, p, tr, k_test);
            fprintf('  %-12.0e | %-14.6f\n', hx, (cp-2*c0+cm)/hx^2);
        catch
            fprintf('  %-12.0e | ERROR\n', hx);
        end
    end
end

%% --- 5. NORMALIZATION FACTOR BACK-CALCULATION ----------------------------
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 5: IMPLIED NORMALIZATION FACTORS FROM RATIOS\n');
fprintf('-----------------------------------------------------------------\n');

ratios_observed = [1.0000; 1.0004; 0.5000; 0.0005; 0.5000; 0.0023; 1.0000; 1.0000];
labels_obs      = {'vy','r','phi','p_roll','theta','q_pitch','ey','epsi'};

fprintf('  %-10s | %-10s | %-20s | %s\n', 'State','Ratio','Implied norm factor','Explanation');
fprintf('  %s\n', repmat('-',1,70));
for i = 1:numel(ratios_observed)
    r = ratios_observed(i);
    if r > 0.01
        norm_f = sqrt(1/r);
        fprintf('  %-10s | %-10.4f | %-20.4f | cost uses (x / %.4f)^2\n', ...
            labels_obs{i}, r, norm_f, norm_f);
    else
        norm_f = sqrt(1/r);
        fprintf('  %-10s | %-10.4f | %-20.4f | normalized by large freq (omega~%.1f)\n', ...
            labels_obs{i}, r, norm_f, norm_f);
    end
end

%% --- 6. ISOLATED WEIGHT TEST (zero all other weights) --------------------
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 6: ISOLATED WEIGHT TEST (zero all others)\n');
fprintf('-----------------------------------------------------------------\n');

hx = 1e-4;
for iw = 1:numel(state_fields)
    f = state_fields{iw};
    if ~isfield(p, f); continue; end
    p_iso = p;
    for jw = 1:numel(state_fields)
        if ~strcmp(state_fields{jw}, f) && isfield(p_iso, state_fields{jw})
            p_iso.(state_fields{jw}) = 0;
        end
    end
    if isfield(p_iso,'w_u');  p_iso.w_u  = 0; end
    if isfield(p_iso,'w_du'); p_iso.w_du = 0; end

    ix = iw + 1;  % state index offset (assumes vx=1, vy=2, ...)
    ei = zeros(nx,1); ei(ix) = 1;
    try
        c0 = vehicle_cost_stage(xk,       uk, uk_prev, p_iso, tr, k_test);
        cp = vehicle_cost_stage(xk+hx*ei, uk, uk_prev, p_iso, tr, k_test);
        cm = vehicle_cost_stage(xk-hx*ei, uk, uk_prev, p_iso, tr, k_test);
        cxx_iso = (cp - 2*c0 + cm) / hx^2;
        expected = 2 * p.(f);
        ratio    = cxx_iso / expected;
        fprintf('  Isolated %-10s: cxx=%-10.4f  2*w=%-10.4f  ratio=%.4f  %s\n', ...
            f, cxx_iso, expected, ratio, ternary(abs(ratio-1)<0.05,'OK','CHECK'));
    catch ME
        fprintf('  Isolated %-10s: ERROR — %s\n', f, ME.message);
    end
end

%% --- 7. uk_prev SENSITIVITY (does state perturbation change uk_prev?) ----
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 7: uk_prev CONSTANCY CHECK\n');
fprintf('-----------------------------------------------------------------\n');

% Run combined_dyn_cst for one stage and check that uk_prev is same
% for centre and perturbed states — indirect check via cost continuity
hx = 1e-4;
ei  = zeros(nx,1); ei(4) = 1;  % phi direction
try
    c0  = vehicle_cost_stage(xk,       uk, uk_prev, p, tr, k_test);
    cp  = vehicle_cost_stage(xk+hx*ei, uk, uk_prev, p, tr, k_test);
    cm  = vehicle_cost_stage(xk-hx*ei, uk, uk_prev, p, tr, k_test);
    sym = abs((cp - c0) + (cm - c0));  % should be ≈ 0 for symmetric cost
    fprintf('  Asymmetry of cost around centre (phi dir): %.2e\n', sym);
    fprintf('  %s\n', ternary(sym < 1e-8, 'OK — uk_prev does not depend on state', ...
        'WARNING — cost is asymmetric, possible state-dependent uk_prev'));
catch ME
    fprintf('  ERROR: %s\n', ME.message);
end

%% --- 8. CONTROL HESSIAN CHECK --------------------------------------------
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 8: CONTROL HESSIAN cuu CHECK\n');
fprintf('-----------------------------------------------------------------\n');

hu = 1e-4;
for iu = 1:nu
    ei_u = zeros(nu,1); ei_u(iu) = 1;
    try
        c0  = vehicle_cost_stage(xk, uk,          uk_prev, p, tr, k_test);
        cp  = vehicle_cost_stage(xk, uk+hu*ei_u,  uk_prev, p, tr, k_test);
        cm  = vehicle_cost_stage(xk, uk-hu*ei_u,  uk_prev, p, tr, k_test);
        cuu_fd = (cp - 2*c0 + cm) / hu^2;
        fprintf('  cuu(%d,%d) FD = %.4f\n', iu, iu, cuu_fd);
    catch ME
        fprintf('  cuu(%d,%d): ERROR — %s\n', iu, iu, ME.message);
    end
end

% Print actual scalar vs vector nature:
% fprintf('w_u  = '); disp(p.w_u);    % scalar or 3-vector?
fprintf('w_du = '); disp(p.w_du);   % scalar or 3-vector?

% Then manually verify:
% cuu(1,1) should be: 2*w_u(1) + 2*w_du(1) = 2*0.01 + 2*1.0 = 2.02
% But you get 4.0 → implies effective w_du = 1.99, or w_du is applied twice



%% --- 9. CROSS HESSIAN cux (phi x controls) --------------------------------
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 9: CROSS HESSIAN cux (phi row)\n');
fprintf('-----------------------------------------------------------------\n');

ix_phi = 4; hx = 1e-4; hu = 1e-4;
ei_x = zeros(nx,1); ei_x(ix_phi) = 1;
for iu = 1:nu
    ei_u = zeros(nu,1); ei_u(iu) = 1;
    try
        cpp = vehicle_cost_stage(xk+hx*ei_x, uk+hu*ei_u, uk_prev, p, tr, k_test);
        cpm = vehicle_cost_stage(xk+hx*ei_x, uk-hu*ei_u, uk_prev, p, tr, k_test);
        cmp = vehicle_cost_stage(xk-hx*ei_x, uk+hu*ei_u, uk_prev, p, tr, k_test);
        cmm = vehicle_cost_stage(xk-hx*ei_x, uk-hu*ei_u, uk_prev, p, tr, k_test);
        cux_fd = (cpp - cpm - cmp + cmm) / (4*hx*hu);
        fprintf('  cux(u%d, phi) = %.6f  %s\n', iu, cux_fd, ...
            ternary(abs(cux_fd) < 1e-4, '(near zero, OK)', '(nonzero — cross coupling!)'));
    catch ME
        fprintf('  cux(u%d, phi): ERROR — %s\n', iu, ME.message);
    end
end

fprintf('Track at horizon boundary (k=3988 to 3991):\n');
for k = 3988:3991
    fprintf('  k=%d | kappa=%.5f | s=%.1f m | vx_init=%.2f m/s\n', ...
        k, tr.K(k), tr.s(k), X(1,k));
end

% %% Call with full trajectory matrices
% fprintf('Computing derivatives...\n');
% [~,~,FX,FU,~,~,~,cx,cu,CXX,cxu,CUU] = combined_dyn_cst(X(1:9,:), U, [], p, tr);
% fprintf('Derivatives done.\n');
% 
% % Now extract stage k=1988
% k = 1988;
% fxk  = FX(:,:,k);
% fuk  = FU(:,:,k);
% cxx_k = CXX(:,:,k);
% cuu_k = CUU(:,:,k);
% 
% fprintf('fu at k=%d:\n', k);
% fprintf('  %-8s  %12s  %12s  %12s\n', 'state', 'd/d(delta)', 'd/d(Fxf)', 'd/d(Fxr)');
% sn = {'vx','vy','r','phi','p','theta','q','ey','epsi','vx2'};
% for i = 1:size(fuk,1)
%     fprintf('  %-8s  %12.4e  %12.4e  %12.4e\n', sn{i}, fuk(i,1), fuk(i,2), fuk(i,3));
% end
% 
% fprintf('\nfx at k=%d:\n', k);
% fprintf('  %-8s', '');
% for j=1:length(sn), fprintf('  %-10s',sn{j}); end; fprintf('\n');
% for i=1:size(fxk,1)
%     fprintf('  %-8s', sn{i});
%     fprintf('  %10.3e', fxk(i,:));
%     fprintf('\n');
% end
% 
% fprintf('\ncxx diagonal: '); fprintf('%8.2e ', diag(cxx_k)); fprintf('\n');
% fprintf('cuu diagonal: '); fprintf('%8.2e ', diag(cuu_k)); fprintf('\n');
% fprintf('\n||fx||=%.4e | max|eig(fx)|=%.4f | ||fu||=%.4e\n',...
%     norm(fxk), max(abs(eig(fxk))), norm(fuk));
% 
% 
% %% Standalone backward sweep to get Vxx at every stage
% 
% 
% Vxx_diag = zeros(nx-1, N);   % store only diagonal for memory efficiency
% 
% % Terminal condition
% Vxx_k = CXX(:,:,N);
% Vxx_diag(:,N) = diag(Vxx_k);
% 
% % Backward sweep
% for k = N-1:-1:1
%     fxk   = FX(:,:,k);
%     fuk   = FU(:,:,k);
%     cxx_k = CXX(:,:,k);
%     cuu_k = CUU(:,:,k);
% 
%     Quu = cuu_k + fuk' * Vxx_k * fuk;
%     Qux = fuk' * Vxx_k * fxk;
%     Qxx = cxx_k + fxk' * Vxx_k * fxk;
% 
%     % Regularize
%     Quu_reg = Quu + 1e2 * eye(nu);
%     K_k     = Quu_reg \ Qux;
% 
%     % Riccati update
%     Vxx_k = Qxx - K_k' * Quu_reg * K_k;
% 
%     % Symmetrize
%     Vxx_k = 0.5 * (Vxx_k + Vxx_k');
% 
%     Vxx_diag(:,k) = diag(Vxx_k);
% 
%     % Save full Vxx at stage 1988 for the detailed diagnostic
%     if k == 1988
%         Vxx_1988     = Vxx_k;
%         Vxx_1989     = Vxx_k;  % this is Vxx at k+1 when k=1988
%     end
%     if k == 1987
%         Vxx_at_1988_input = Vxx_k;  % Vxx(k+1) when processing k=1987
%     end
% end
% 
% %% Plot Vxx diagonal evolution
% figure;
% semilogy(1:N, Vxx_diag');
% legend({'vx','vy','r','phi','p','theta','q','ey','epsi'}, 'Location','best');
% title('Vxx diagonal per state across horizon');
% xlabel('k'); ylabel('Vxx(i,i)'); grid on;
% saveas(gcf,'Vxx_diagonal_evolution.png');
% 
% %% Detailed diagnostic at k=1988
% k = 1988;
% fxk   = FX(:,:,k);
% fuk   = FU(:,:,k);
% cuu_k = CUU(:,:,k);
% 
% Quu = cuu_k + fuk' * Vxx_1989 * fuk;
% Qux = fuk' * Vxx_1989 * fxk;
% Quu_reg = Quu + 1e2*eye(nu);
% K   = Quu_reg \ Qux;
% 
% sn = {'vx','vy','r','phi','p','theta','q','ey','epsi'};
% fprintf('\nVxx diagonal at k+1=1989:\n');
% for i=1:nx-1, fprintf('  Vxx(%s,%s) = %.4e\n', sn{i}, sn{i}, Vxx_1989(i,i)); end
% 
% T2 = fxk' * Vxx_1989 * fxk;
% fprintf('\nT2=fx*Vxx*fx diagonal:\n');
% for i=1:nx-1, fprintf('  T2(%s,%s) = %.4e\n', sn{i}, sn{i}, T2(i,i)); end
% 
% fprintf('\ncond(Quu) = %.4e\n', cond(Quu_reg));
% fprintf('||K||_F   = %.4e\n', norm(K,'fro'));
% fprintf('\nK matrix:\n');
% fprintf('  %-8s  ', '');
% fprintf('%-12s ', sn{:}); fprintf('\n');
% in = {'delta','Fxf','Fxr'};
% for i=1:nu
%     fprintf('  %-8s  ', in{i});
%     fprintf('%12.4e ', K(i,:));
%     fprintf('\n');
% end
% 
% 
% k = 1988;
% fxk = FX(:,:,k);
% Vxx_k1 = Vxx_1989;
% 
% % The amplification term
% T2 = fxk' * Vxx_k1 * fxk;
% 
% fprintf('max|Vxx(k+1)|  = %.4e\n', max(abs(Vxx_k1(:))));
% fprintf('max|T2|        = %.4e\n', max(abs(T2(:))));
% fprintf('\nVxx(k+1) diagonal:\n');
% sn = {'vx','vy','r','phi','p','theta','q','ey','epsi'};
% for i=1:9, fprintf('  Vxx(%s,%s) = %.4e\n', sn{i}, sn{i}, Vxx_k1(i,i)); end
% 
% % Which Vxx entry combined with fx is blowing up?
% fprintf('\nT2 diagonal:\n');
% for i=1:9, fprintf('  T2(%s,%s) = %.4e\n', sn{i}, sn{i}, T2(i,i)); end
% 
% % Quu at this stage
% fuk = FU(:,:,k);
% cuu_k = CUU(:,:,k);
% Quu = cuu_k + fuk' * Vxx_k1 * fuk;
% Qux = fuk' * Vxx_k1 * fxk;
% fprintf('\ncond(Quu) = %.4e\n', cond(Quu));
% fprintf('Quu:\n'); disp(Quu);
% fprintf('Qux (rows=inputs, cols=states):\n'); disp(Qux);
% K = Quu \ Qux;
% fprintf('K (gains):\n'); disp(K);
% fprintf('||K||_F = %.4e\n', norm(K,'fro'));


% Compute actual RMS of each state over the init trajectory
state_names = {'vx','vy','r','phi','p','theta','q','ey','epsi'};
fprintf('State RMS values from X_init:\n');
for i = 1:9
    rms_val = sqrt(mean(X(i,:).^2));
    fprintf('  x(%d) %-8s  RMS = %.4f\n', i, state_names{i}, rms_val);
end

% And control RMS
input_names = {'delta','Fxf','Fxr'};
fprintf('Control RMS values from U_init:\n');
for i = 1:3
    rms_val = sqrt(mean(U(i,:).^2));
    fprintf('  u(%d) %-8s  RMS = %.4f\n', i, input_names{i}, rms_val);
end

%% === DYNAMICS CONSISTENCY CHECK ===
x_check        = zeros(9, N+1);
x_check(:, 1)  = X(1:9, 1);
p.k_terminal = N;
for k = 1:N
    [xnext, ~] = combined_dyn_cst(x_check(:,k), U(:,k), k, p, tr);
    x_check(:, k+1) = xnext;
end

% Compare against X_init (stages 1..N+1)
diff_norm = vecnorm(x_check - X(1:9, 1:N+1), 2, 1);

figure;
semilogy(1:N+1, diff_norm);
xlabel('k'); ylabel('||x_{check} - x_{init}||');
title('Dynamics consistency: combined\_dyn\_cst vs X\_init');
grid on;
[max_dev, max_k] = max(diff_norm);
fprintf('Max deviation: %.4e at k=%d (s=%.1f m)\n', max_dev, max_k, tr.s(min(max_k,end)));
fprintf('Mean deviation: %.4e\n', mean(diff_norm));

%% Per-state breakdown
state_names = {'vx','vy','r','phi','p','theta','q','ey','epsi'};
fprintf('\nPer-state mean absolute deviation:\n');
for i = 1:9
    dev = mean(abs(x_check(i,:) - X(i, 1:N+1)));
    fprintf('  x(%d) %-6s  mean|dev| = %.4e\n', i, state_names{i}, dev);
end

figure('Name','Per-state consistency check');
for i = 1:9
    subplot(3,3,i);
    plot(abs(x_check(i,:) - X(i, 1:N+1)));
    title(state_names{i}); xlabel('k'); grid on;
    ylabel('|dev|');
end
sgtitle('|x\_check - X\_init| per state');

% Single-step comparison at k=1
xk  = X(1:9, 5000);
uk  = U(:, 5000);
s1  = tr.s(5000);
ds1 = tr.s(5001) - tr.s(5000);

% rollout_controls style:
[x_roll, ~, ~, ~, ~] = vehicle_dynamics_ds_curv(xk, uk, s1, p, tr, ds1, tr.psi(1));

% combined_dyn_cst style:
[x_comb, ~, ~, ~, ~] = vehicle_dynamics_ds_curv(xk, uk, s1, p,   tr,          ds1, 0);

fprintf('Single step diff:\n');
snames = {'vx','vy','r','phi','p','theta','q','ey','epsi'};
for i = 1:9
    fprintf('  x(%d) %-6s: roll=%.6f  comb=%.6f  diff=%.2e\n', ...
        i, snames{i}, x_roll(i), x_comb(i), abs(x_roll(i)-x_comb(i)));
end

%% === OVERLAY PLOT: x_check vs X_init per state ===
state_names = {'vx [m/s]','vy [m/s]','r [rad/s]','phi [rad]', ...
               'pRoll [rad/s]','theta [rad]','qPitch [rad/s]','ey [m]','epsi [rad]'};
k_vec = 1:N+1;

figure('Name','State overlay: x\_check vs X\_init','Position',[50 50 1400 900]);
for i = 1:9
    subplot(3,3,i);
    plot(k_vec, X(i, 1:N+1),     'b-', 'LineWidth', 1.2, 'DisplayName', 'X\_init'); hold on;
    plot(k_vec, x_check(i, :),   'r--','LineWidth', 1.0, 'DisplayName', 'x\_check');
    title(state_names{i}); xlabel('k'); grid on;
    legend('Location','best','FontSize',7);
    % Mark where deviation first exceeds 1% of range:
    rng = max(abs(X(i,1:N+1))) + 1e-6;
    dev = abs(x_check(i,:) - X(i,1:N+1));
    first_bad = find(dev > 0.01*rng, 1);
    if ~isempty(first_bad)
        xline(first_bad, 'k:', 'LineWidth', 1);
    end
end
sgtitle('Blue = X\_init (rollout\_controls) | Red = x\_check (combined\_dyn\_cst) | Dotted = diverge point');

%% === ZOOM: ey and epsi only ===
figure('Name','ey and epsi overlay','Position',[50 50 1000 400]);
subplot(1,2,1);
plot(k_vec, X(8,1:N+1), 'b-', 'LineWidth',1.5); hold on;
plot(k_vec, x_check(8,:), 'r--', 'LineWidth',1.0);
ylabel('ey [m]'); xlabel('k'); grid on; legend('X\_init','x\_check');
title('ey overlay');

subplot(1,2,2);
plot(k_vec, X(9,1:N+1), 'b-', 'LineWidth',1.5); hold on;
plot(k_vec, x_check(9,:), 'r--', 'LineWidth',1.0);
ylabel('epsi [rad]'); xlabel('k'); grid on; legend('X\_init','x\_check');
title('epsi overlay');
sgtitle('Blue = X\_init | Red = x\_check (combined\_dyn\_cst open-loop)');

%% === Find exact divergence stage ===
ey_dev = abs(x_check(8,:) - X(8,1:N+1));
epsi_dev = abs(x_check(9,:) - X(9,1:N+1));
[~, k_ey]   = max(ey_dev);
[~, k_epsi] = max(epsi_dev);
first_1m = find(ey_dev > 1.0, 1);
fprintf('\ney   max dev at k=%d (s=%.1f m)\n', k_ey,   tr.s(min(k_ey,end)));
fprintf('epsi max dev at k=%d (s=%.1f m)\n', k_epsi, tr.s(min(k_epsi,end)));
if ~isempty(first_1m)
    fprintf('ey first exceeds 1m deviation at k=%d (s=%.1f m)\n', ...
        first_1m, tr.s(min(first_1m,end)));
end
fprintf('\nX_init ey range:   [%.4f, %.4f] m\n',   min(X(8,:)), max(X(8,:)));
fprintf('x_check ey range:  [%.4f, %.4f] m\n',   min(x_check(8,:)), max(x_check(8,:)));
fprintf('X_init epsi range: [%.4f, %.4f] rad\n', min(X(9,:)), max(X(9,:)));
fprintf('x_check epsi range:[%.4f, %.4f] rad\n', min(x_check(9,:)), max(x_check(9,:)));





%% --- 10. TERMINAL COST CHECK ----------------------------------------------
fprintf('\n-----------------------------------------------------------------\n');
fprintf('SECTION 10: TERMINAL COST Hessian (if applicable)\n');
fprintf('-----------------------------------------------------------------\n');

try
    xN = X(:, end);
    hx = 1e-4;
    ei = zeros(nx,1); ei(4) = 1;  % phi
    lN0 = vehicle_cost_final(xN,       p, tr, N);
    lNp = vehicle_cost_final(xN+hx*ei, p, tr, N);
    lNm = vehicle_cost_final(xN-hx*ei, p, tr, N);
    cxx_term_phi = (lNp - 2*lN0 + lNm) / hx^2;
    fprintf('  Terminal Hessian cxx(phi,phi) = %.4f\n', cxx_term_phi);
    if isfield(p,'w_phi_f')
        fprintf('  2 * p.w_phi_f = %.4f\n', 2*p.w_phi_f);
    end
catch
    fprintf('  vehicle_cost_final not found or not applicable — skipping\n');
end

fprintf('\n=================================================================\n');
fprintf('  DIAGNOSTIC COMPLETE\n');
fprintf('=================================================================\n');

%% Helper
function s = ternary(cond, a, b)
    if cond; s = a; else; s = b; end
end

