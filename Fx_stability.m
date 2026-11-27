%% =========================================================================
%  SCRIPT 4b — Fx stability diagnostic  (run BEFORE full backward pass)
% =========================================================================
clear; close all;
d = load('init_result.mat');
p = d.car; tr = d.path;
X = d.X_init(1:9,:); U = d.U_fb;
N = min(1790, size(X,2)-1);

[~,~,Fx,Fu,~,~,~,cx,cu,cxx,cxu,cuu] = combined_dyn_cst(X, U, [], p, tr);

% ---- Fx eigenvalue envelope ----
fx_maxeig  = zeros(1,N);
fx_sprad   = zeros(1,N);   % spectral radius

for k = 1:N
    ev = eig(Fx(:,:,k));
    fx_maxeig(k) = max(real(ev));
    fx_sprad(k)  = max(abs(ev));
end

fprintf('tr.s spacing around k=1561:\n');
disp(diff(tr.s(1558:1565))');   % should all be 1.0 if uniform
fprintf('ux at k=1561: %.4f\n', X(1, 1561));
fprintf('Actual dt_eff: %.4f s\n', (tr.s(1562)-tr.s(1561)) / X(1,1561));

k_bad = 1561;
xk = X(:, k_bad);
uk = U(:, k_bad);
sk = tr.s(k_bad);
ds_k = tr.s(k_bad+1) - tr.s(k_bad);

fprintf('ds_k=%.4f, ux=%.3f, dt_eff=%.4f\n', ds_k, xk(1), ds_k/xk(1));

nx = length(xk); nu = length(uk);
h  = 1e-6;
f0 = vehicle_dynamics_ds_curv(xk, uk, sk, p, tr, ds_k, 0);
Fx_dash = zeros(nx,nx);
for ix = 1:nx
    dxi = zeros(nx,1); dxi(ix) = h;
    fp  = vehicle_dynamics_ds_curv(xk+dxi, uk, sk, p, tr, ds_k, 0);
    Fx_dash(:,ix) = (fp - f0) / h;
end

% Print full Fx with state labels
state_names = {'ux','uy','r','ax','Fxf','Fxr','delta','ey','epsi'};
fprintf('\nFx matrix (rows=next state, cols=current state):\n');
fprintf('%-8s', '', state_names{:}); fprintf('\n');
for i = 1:nx
    fprintf('%-8s', state_names{i});
    fprintf('%8.4f', Fx_dash(i,:));
    fprintf('\n');
end

[V,D] = eig(Fx_dash);
[ev_sorted, idx] = sort(abs(diag(D)), 'descend');
fprintf('\nTop 3 eigenvalues by magnitude:\n');
for i = 1:3
    fprintf('  |eig_%d| = %.4f, dominant state: %s\n', ...
        i, ev_sorted(i), state_names{abs(V(:,idx(i)))==max(abs(V(:,idx(i))))});
end



fprintf('Fx spectral radius: min=%.4f  max=%.4f  mean=%.4f\n', ...
    min(fx_sprad), max(fx_sprad), mean(fx_sprad));
fprintf('Stages with |eig(Fx)| > 1: %d/%d\n', sum(fx_sprad > 1.0), N);
fprintf('Stages with |eig(Fx)| > 1.01: %d/%d\n', sum(fx_sprad > 1.01), N);

[~, k_worst] = max(fx_sprad);
ev_worst = eig(Fx(:,:,k_worst));
fprintf('\nWorst Fx at k=%d (s=%.1fm):\n', k_worst, tr.s(k_worst));
fprintf('  Eigenvalues: '); fprintf('%.4f  ', sort(abs(ev_worst),'descend')); fprintf('\n');
fprintf('  ux=%.2f  ey=%.3f  ds=%.4f\n', X(1,k_worst), X(8,k_worst), ...
    tr.s(min(k_worst+1,end))-tr.s(k_worst));

figure('Position',[50 50 1200 500]);
subplot(1,2,1);
plot(tr.s(1:N), fx_sprad, 'b'); hold on;
yline(1.0,'r--','|eig|=1'); yline(1.05,'r:','|eig|=1.05');
xlabel('s [m]'); ylabel('spectral radius of Fx');
title('Fx spectral radius — must be \leq 1 for stable backward pass'); grid on;

subplot(1,2,2);
plot(tr.s(1:N), fx_maxeig, 'b'); hold on;
yline(1.0,'r--');
xlabel('s [m]'); ylabel('max real eigenvalue of Fx');
title('Fx max real eigenvalue'); grid on;


