%% =========================================================================
%  SCRIPT 4 — Backward pass oscillation diagnostic (REVISED)
%  Fixes: (1) terminal Vxx uses full dense FD of vehicle_cost_final
%         (2) K gain formula corrected
%         (3) semilogy guards against negative values
%         (4) blowup detection with clean stop
% =========================================================================
clear all; close all;
d  = load('init_result.mat');
p  = d.car;  tr = d.path;
X  = d.X_init(1:9,:);
U  = d.U_fb;
N  = min(8000, size(X,2)-1);
nx = 9; nu = 3;

fprintf('tr.w_l(2073) = %.4f m\n', tr.w_l(2073));
fprintf('tr.w_r(2073) = %.4f m\n', tr.w_r(2073));
fprintf('ey_lim_r     = %.4f m\n', -tr.w_r(2073));


%% ---- Step 1: Derivatives from combined_dyn_cst ----
fprintf('Computing derivatives...\n');
[~,~,Fx,Fu,~,~,~,cx,cu,cxx,cxu,cuu] = combined_dyn_cst(X, U, [], p, tr);
fprintf('Derivatives done.\n');

%% ---- Step 1b: Verify cxx matches expected weights ----
omega_roll  = sqrt((p.kphi_f + p.kphi_r) / p.Ix);
omega_pitch = sqrt(p.ktheta / p.Iy);
k_check = 2073;


fprintf('\n--- cxx verification at stage %d ---\n', k_check);
fprintf('cxx(phi,phi)     = %.4e  expected = %.4e\n', cxx(4,4,k_check), 2*p.w_phi);
fprintf('cxx(pRoll,pRoll) = %.4e  expected = %.4e\n', cxx(5,5,k_check), 2*p.w_p);
fprintf('cxx(theta,theta) = %.4e  expected = %.4e\n', cxx(6,6,k_check), 2*p.w_theta);
fprintf('cxx(qPitch,qPitch)=%.4e  expected = %.4e\n', cxx(7,7,k_check), 2*p.w_q);

% If cxx does NOT match, override it manually before the backward pass:
% Build correct cxx from scratch with proper weights
fprintf('\nOverriding cxx with analytically correct values...\n');
for kk = 1:N
    cxx(4,4,kk) = 2*p.w_phi;
    cxx(5,5,kk) = 2*p.w_p  ;
    cxx(6,6,kk) = 2*p.w_theta;
    cxx(7,7,kk) = 2*p.w_q  ;
    % Zero off-diagonal for phi/pRoll/theta/qPitch (decoupled in cost):
    cxx(4,5,kk) = 0;  cxx(5,4,kk) = 0;
    cxx(6,7,kk) = 0;  cxx(7,6,kk) = 0;
end
fprintf('cxx override done.\n');

% Check ratio of cxx diagonal to expected weights
weights = [p.w_vx, p.w_vy, p.w_r, p.w_phi, p.w_p, p.w_theta, p.w_q, p.w_ey, p.w_epsi];
cxx_diag = diag(cxx(:,:,k_check));  % at any stage k
ratios = cxx_diag ./ (2 * weights)';  % expected cxx(i,i) = 2*w for quadratic cost
disp(ratios)  % should all be ~1.0 if doubling is uniform


k_test = 2073;
xk = X(:, k_test);
uk = U(:, k_test);
fprintf('ey at k=2073: %.4f m\n', xk(8));
fprintf('ey_lim_l at k=2073: %.4f m\n', tr.w_l(k_test) - p.car_half_width);
fprintf('ey/ey_lim = %.4f\n', xk(8) / (tr.w_l(k_test) - p.car_half_width));
fprintf('barrier value: %.4e\n', ...
    p.w_track * exp(p.soft_alpha * (abs(xk(8))/(tr.w_l(k_test)-p.car_half_width) - 1)));


k_test = 2073;
xk     = X(:, k_test);
uk     = U(:, k_test);
uprev  = U(:, k_test-1);

fprintf('=== State at k=2073 ===\n');
snames = {'ux','vy','r','phi','pRoll','theta','qPitch','ey','epsi'};
for i=1:9, fprintf('  x(%d) %s = %.6e\n',i,snames{i},xk(i)); end

fprintf('\n=== Control at k=2073 ===\n');
fprintf('  u(1) delta = %.6e\n', uk(1));
fprintf('  u(2) Fxf   = %.6e\n', uk(2));
fprintf('  u(3) Fxr   = %.6e\n', uk(3));

fprintf('\n=== uk_prev ===\n');
fprintf('  uprev(1) = %.6e\n', uprev(1));
fprintf('  uprev(2) = %.6e\n', uprev(2));
fprintf('  uprev(3) = %.6e\n', uprev(3));

fprintf('\n=== Cost terms ===\n');
vx=xk(1); vy=xk(2); r=xk(3); phi=xk(4); p_=xk(5);
theta=xk(6); q=xk(7); ey=xk(8); epsi=xk(9);
delta=uk(1); Fxf=uk(2); Fxr=uk(3);
du = uk - uprev;

vx_safe = max(vx, 3.0);
fprintf('cost_time    = %.6e\n', p.w_time / vx_safe);

cost_state = p.w_phi*phi^2 + p.w_p*p_^2 + p.w_theta*theta^2 + p.w_q*q^2;
fprintf('cost_state   = %.6e\n', cost_state);

cost_ctrl = p.w_delta*delta^2 + p.w_Fxf*Fxf^2 + p.w_Fxr*Fxr^2;
fprintf('cost_ctrl    = %.6e\n', cost_ctrl);

fprintf('du           = [%.4e, %.4e, %.4e]\n', du(1),du(2),du(3));
cost_rate = du' * diag(p.w_du) * du;
fprintf('cost_rate    = %.6e\n', cost_rate);

ey_lim_l =  tr.w_l(k_test);
ey_lim_r = -tr.w_r(k_test);
left_exp  =  p.soft_alpha * ( ey/ey_lim_l - 1);
right_exp = p.soft_alpha * (-ey/ey_lim_r - 1);
fprintf('left  barrier exp = %.4f → val = %.6e\n', left_exp,  p.w_track_out*exp(left_exp));
fprintf('right barrier exp = %.4f → val = %.6e\n', right_exp, p.w_track_in *exp(right_exp));

ay_est  = vx * r;
mu_util = (Fxf/p.Fx_f_max)^2 + (Fxr/p.Fx_r_max)^2 + (ay_est/p.ay_max)^2;
fprintf('mu_util      = %.6f\n', mu_util);
fprintf('cost_friction= %.6e\n', p.w_friction*max(0,mu_util-1)^2);

fprintf('\ntotal cost = %.6e\n', ...
    vehicle_cost_stage(xk, uk, uprev, p, tr, k_test));




%% ---- Step 2: Terminal Vxx — full dense FD of vehicle_cost_final ----
xN  = X(:, N+1);
c0  = vehicle_cost_final(xN, [], p, tr);
Vxx_N = zeros(nx,nx);
Vx_N  = zeros(nx,1);
hx    = [0.5; 1e-3; 1e-3; 1e-3; 1e-2; 1e-3; 1e-2; 1e-3; 1e-3];

for ix = 1:nx
    dx = zeros(nx,1); dx(ix) = hx(ix);
    cp = vehicle_cost_final(xN+dx,[],p,tr);
    cm = vehicle_cost_final(xN-dx,[],p,tr);
    Vx_N(ix)        = (cp - cm) / (2*hx(ix));
    Vxx_N(ix,ix)    = (cp - 2*c0 + cm) / hx(ix)^2;
end
for ix = 1:nx
    for jx = ix+1:nx
        di = zeros(nx,1); di(ix) = hx(ix);
        dj = zeros(nx,1); dj(jx) = hx(jx);
        cpp = vehicle_cost_final(xN+di+dj,[],p,tr);
        cpm = vehicle_cost_final(xN+di-dj,[],p,tr);
        cmp = vehicle_cost_final(xN-di+dj,[],p,tr);
        cmm = vehicle_cost_final(xN-di-dj,[],p,tr);
        val = (cpp-cpm-cmp+cmm)/(4*hx(ix)*hx(jx));
        Vxx_N(ix,jx) = val;  Vxx_N(jx,ix) = val;
    end
end
Vxx_N = 0.5*(Vxx_N + Vxx_N');

ev_term = real(eig(Vxx_N));
fprintf('Terminal Vxx: min=%.3e  max=%.3e  PD=%d\n', ...
    min(ev_term), max(ev_term), all(ev_term>0));
if ~all(ev_term > 0)
    fprintf('WARNING: Terminal Vxx not PD — adding 1e-4*I floor\n');
    Vxx_N = Vxx_N + 1e-4*eye(nx);
end

%% ---- Step 3: Backward pass ----
Vxx_arr    = zeros(nx,nx,N+1);
Vx_arr     = zeros(nx,N+1);
Quu_diag   = zeros(nu,N);
Quu_cost   = zeros(nu,N);
Quu_dyn    = zeros(nu,N);
lambda     = zeros(1,N);
blowup_k   = [];

Vxx_arr(:,:,N+1) = Vxx_N;
Vx_arr(:,N+1)    = Vx_N;

for k = N:-1:1
    Vxx_next = Vxx_arr(:,:,k+1);
    Vx_next  = Vx_arr(:,k+1);
    fk = Fx(:,:,k);
    gk = Fu(:,:,k);

    Qxx = cxx(:,:,k) + fk'*Vxx_next*fk;
    Quu_k = cuu(:,:,k) + gk'*Vxx_next*gk;
    Qxu   = cxu(:,:,k) + fk'*Vxx_next*gk;
    Qx    = cx(:,k)    + fk'*Vx_next;
    Qu    = cu(:,k)    + gk'*Vx_next;

    % Store diagonal decomposition
    for iu = 1:nu
        Quu_cost(iu,k) = cuu(iu,iu,k);
        Quu_dyn(iu,k)  = gk(:,iu)'*Vxx_next*gk(:,iu);
        Quu_diag(iu,k) = Quu_k(iu,iu);
    end

    % PD check
    [~, pd] = chol(Quu_k);
    if pd > 0
        ev = real(eig(Quu_k));
        lambda(k) = max(0, -min(ev)) + 1e-6;
    end

    % Regularise
    Quu_reg = Quu_k + lambda(k)*eye(nu);

    % BUG FIX: correct gain formula
    K    = -(Quu_reg \ Qxu');          % [nu x nx]
    k_ff = -(Quu_reg \ Qu);            % [nu x 1]

    % Vxx update
    Vxx_arr(:,:,k) = Qxx + Qxu*K;     % = Qxx - Qxu*inv(Quu)*Qxu'
    Vx_arr(:,k)    = Qx  + Qxu*k_ff;
    Vxx_arr(:,:,k) = 0.5*(Vxx_arr(:,:,k) + Vxx_arr(:,:,k)');

    % Blowup detection — stop early, report stage
        % Blowup detection
    Vxx_k_check = Vxx_arr(:,:,k);
    if any(~isfinite(Vxx_k_check(:))) || max(abs(Vxx_k_check(:))) > 1e10
        if isempty(blowup_k), blowup_k = k; end
        fprintf('Vxx blowup at k=%d (s=%.1fm), stopping backward pass\n', k, tr.s(k));
        Vxx_arr(:,:,1:k-1) = NaN;
        Vx_arr(:,1:k-1)    = NaN;
        break;
    end
end

%% ---- Step 4: Summary ----
nonPD = find(lambda > 0);
fprintf('\nNon-PD Quu at %d/%d stages\n', numel(nonPD), N);
if ~isempty(nonPD)
    [~,mi] = max(lambda);
    fprintf('Worst stage: k=%d, s=%.1fm, lambda=%.4e\n', mi, tr.s(mi), lambda(mi));
    k_worst = mi;
else
    k_worst = [];
    fprintf('All Quu PD — backward pass clean\n');
end
if ~isempty(blowup_k)
    fprintf('Vxx blowup originated at k=%d (s=%.1fm)\n', blowup_k, tr.s(blowup_k));
end

%% ---- Step 5: Plots ----
figure('Name','Script 4: Backward Pass Oscillation','Position',[50 50 1400 900]);
snames = {'ux','vy','r','\phi','\dot{p}','\theta','\dot{q}','ey','\psi'};

% --- Quu decomposition ---
titles_quu = {'Q_{uu}(\delta,\delta)','Q_{uu}(F_{xf},F_{xf})','Q_{uu}(F_{xr},F_{xr})'};
for iu = 1:nu
    subplot(3,3,iu);
    valid = Quu_diag(iu,:) > 0;
    semilogy(tr.s(valid), Quu_diag(iu,valid), 'b', 'LineWidth',1.2); hold on;
    semilogy(tr.s(1:N), max(Quu_cost(iu,:),1e-20), 'r--');
    semilogy(tr.s(1:N), max(Quu_dyn(iu,:), 1e-20), 'g--');
    % Mark negative Quu stages
    neg_stages = find(Quu_diag(iu,:) < 0);
    if ~isempty(neg_stages)
        plot(tr.s(neg_stages), abs(Quu_diag(iu,neg_stages)), 'rx', 'MarkerSize',8);
    end
    legend('Q_{uu} total (pos)','c_{uu}','F_u''V_{xx}F_u','Q_{uu}<0');
    xlabel('s [m]'); title(titles_quu{iu}); grid on;
end

% --- Vxx diagonal ---
subplot(3,3,4);
Vxx_diag_arr = zeros(nx, N+1);
for i = 1:nx
    Vxx_diag_arr(i,:) = reshape(Vxx_arr(i,i,:), 1, N+1);  % safer
end
for i = 1:nx
    plot(tr.s(1:N+1), Vxx_diag_arr(i,:)); hold on;
end
legend(snames); xlabel('s [m]');
title('V_{xx} diagonal'); grid on; ylabel('V_{xx}(i,i)');

% --- Lambda (non-PD stages) ---
subplot(3,3,5);
if ~isempty(nonPD)
    stem(tr.s(nonPD), lambda(nonPD), 'r', 'MarkerSize', 3);
end
xlabel('s [m]'); title('\lambda needed (Q_{uu} non-PD stages)');
grid on; ylabel('\lambda');

% --- Vxx bar at worst stage ---
subplot(3,3,6);
if ~isempty(k_worst)
    bar(diag(Vxx_arr(:,:,k_worst+1)));
    set(gca,'XTickLabel',snames,'XTick',1:nx);
    title(sprintf('V_{xx} diagonal at worst k=%d (s=%.0fm)', k_worst, tr.s(k_worst)));
else
    text(0.3,0.5,'No non-PD stages','Units','normalized');
end
grid on;

% --- Fu column norms ---
subplot(3,3,7);
Fu_norms = zeros(nu, N);
for k = 1:N
    for iu = 1:nu
        Fu_norms(iu,k) = norm(Fu(:,iu,k));
    end
end
plot(tr.s(1:N), Fu_norms(1,:), 'b'); hold on;
plot(tr.s(1:N), Fu_norms(2,:), 'r');
plot(tr.s(1:N), Fu_norms(3,:), 'g');
legend('||\cdot||Fu(\delta)','||Fu(F_{xf})||','||Fu(F_{xr})||');
xlabel('s [m]'); title('Fu column norms'); grid on;

% --- Fu*Vxx*Fu / cuu ratio ---
subplot(3,3,8);
ratio_del = Quu_dyn(1,:) ./ max(Quu_cost(1,:), 1e-10);
valid_r   = isfinite(ratio_del) & ratio_del > 0;
semilogy(tr.s(valid_r), ratio_del(valid_r), 'b');
yline(1,'r--','ratio=1');
xlabel('s [m]');
title('F_u''V_{xx}F_u / c_{uu}(\delta) — >1 means V_{xx} dominates');
grid on;

% --- cx gradient norms ---
subplot(3,3,9);
for i = 1:nx
    plot(tr.s(1:N), abs(cx(i,1:N))); hold on;
end
legend(snames); xlabel('s [m]');
title('|c_x(i)| — cost gradient per state'); grid on;

% Print all roll-related parameters:
fnames = fieldnames(p);
for i = 1:length(fnames)
    fn = fnames{i};
    val = p.(fn);
    if isscalar(val) && isnumeric(val)
        if ~isempty(regexpi(fn, 'roll|phi|Ixx|kphi|Kphi|croll|stiff|spring'))
            fprintf('p.%s = %.6e\n', fn, val);
        end
    end
end

% Check roll subsystem 2x2 eigenvalues:
% [phi; pRoll] subsystem from Fx rows 4-5, cols 4-5:
Fx_roll = [-8.295, 0.2934; 0.9027, 0.0116];   % from your output — note: rows=pRoll,phi order
% Actually from Fx output: row4=phi, row5=pRoll
Fx_roll_correct = [0.9027, 0.0116; -8.295, 0.2934];
ev_roll = eig(Fx_roll_correct);
fprintf('\nRoll subsystem eigenvalues:\n');
fprintf('  |eig_1| = %.6f\n', abs(ev_roll(1)));
fprintf('  |eig_2| = %.6f\n', abs(ev_roll(2)));
fprintf('  Spectral radius of roll block: %.6f\n', max(abs(ev_roll)));



%% PHI_DIAG.m

k_bad = 1688;
xk = X(:, k_bad);
uk = U(:, k_bad);
sk = tr.s(k_bad);
ds_k = tr.s(k_bad+1) - tr.s(k_bad);

% Compute Fx via central FD
nx = 9; h = 1e-6;
f0 = vehicle_dynamics_ds_curv(xk, uk, sk, p, tr, ds_k, 0);
Fx = zeros(nx,nx);
for ix = 1:nx
    dxi = zeros(nx,1); dxi(ix) = h;
    fp  = vehicle_dynamics_ds_curv(xk+dxi, uk, sk, p, tr, ds_k, 0);
    fm  = vehicle_dynamics_ds_curv(xk-dxi, uk, sk, p, tr, ds_k, 0);
    Fx(:,ix) = (fp - fm)/(2*h);
end

snames = {'ux','vy','r','phi','pRoll','theta','qPitch','ey','epsi'};
fprintf('\nFx at k=%d (s=%.1fm):\n', k_bad, sk);
fprintf('%-10s', '');
fprintf('%-9s', snames{:}); fprintf('\n');
for i = 1:nx
    fprintf('%-10s', snames{i});
    fprintf('%9.4f', Fx(i,:));
    fprintf('\n');
end

% Specifically: which states does phi couple into?
fprintf('\nFx row for phi (row 4) — what does phi affect?\n');
for j = 1:nx
    if abs(Fx(4,j)) > 0.01
        fprintf('  Fx(%s, %s) = %.4f\n', snames{4}, snames{j}, Fx(4,j));
    end
end
fprintf('\nFx col for phi (col 4) — what affects phi?\n');
for i = 1:nx
    if abs(Fx(i,4)) > 0.01
        fprintf('  Fx(%s, %s) = %.4f\n', snames{i}, snames{4}, Fx(i,4));
    end
end

fprintf('\nSpectral radius: %.6f\n', max(abs(eig(Fx))));



%% ---- Step 6: Key numbers ----
if ~isempty(k_worst)
    fprintf('\n=== Key numbers at worst stage k=%d (s=%.1fm) ===\n', ...
        k_worst, tr.s(k_worst));
    fprintf('  Quu(1,1) total    : %.4e\n', Quu_diag(1,k_worst));
    fprintf('  cuu(delta,delta)  : %.4e\n', Quu_cost(1,k_worst));
    fprintf('  Fu*Vxx*Fu (delta) : %.4e\n', Quu_dyn(1,k_worst));
    Vxx_w = Vxx_arr(:,:,k_worst+1);
    [mv, mi] = max(diag(Vxx_w));
    fprintf('  Dominant Vxx diag : state %d (%s) = %.4e\n', mi, snames{mi}, mv);
    [mv2, mi2] = min(diag(Vxx_w));
    fprintf('  Most negative Vxx : state %d (%s) = %.4e\n', mi2, snames{mi2}, mv2);
    fprintf('  min eig(Vxx)      : %.4e\n', min(real(eig(Vxx_w))));
end


