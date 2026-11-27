%% ========= COST DIAGNOSTIC — run before iLQG =========
load('init_result.mat');
J_prog   = 0;
J_ctrl   = 0;
J_track  = 0;
J_state  = 0;
J_speed  = 0;
J_unload = 0;

N = size(U_fb, 2);

for k = 1:N
    xk   = X_init(1:9, k);
    uk   = U_fb(:, k);

    ux   = xk(1);
    vy   = xk(2);
    r    = xk(3);
    ey   = xk(8);
    epsi = xk(9);

    % Progress reward
    J_prog = J_prog - car.w_prog * max(ux*cos(epsi) - vy*sin(epsi), 0);

    % Control cost
    J_ctrl = J_ctrl + car.w_u * (uk.'*uk);

    % Track violation
    sv_l = log1p(exp(car.soft_alpha*(ey  - path.w_l(k)))) / car.soft_alpha;
    sv_r = log1p(exp(car.soft_alpha*(path.w_r(k) - ey))) / car.soft_alpha;
    J_track = J_track + car.w_track * (sv_l^2 + sv_r^2);

    % State regulation
    J_state = J_state + ...
        car.w_vx  * (ux - car.v_max)^2 + ...
        car.w_vy  * vy^2 + ...
        car.w_r   * r^2  + ...
        car.w_ey  * ey^2 + ...
        car.w_epsi * epsi^2;

    % Speed cap violation
    sv_spd = log1p(exp(car.soft_alpha*(ux - car.v_max))) / car.soft_alpha;
    J_speed = J_speed + car.w_speed * sv_spd^2;
end

fprintf('\n====== Cost Diagnostic (Init Trajectory) ======\n');
fprintf('J_prog   : %+.4e   (progress reward — should be large negative)\n', J_prog);
fprintf('J_ctrl   : %+.4e   (control effort  — should be small positive)\n', J_ctrl);
fprintf('J_track  : %+.4e   (track violation — should be ~0)\n',             J_track);
fprintf('J_state  : %+.4e   (state shaping   — should be moderate positive)\n', J_state);
fprintf('J_speed  : %+.4e   (speed cap       — should be ~0 if ux < v_max)\n',  J_speed);
fprintf('------------------------------------------------\n');
fprintf('J_total  : %+.4e\n', J_prog + J_ctrl + J_track + J_state + J_speed);
fprintf('\n--- State ranges ---\n');
fprintf('ux   : [%.2f, %.2f] m/s\n',  min(X_init(1,:)), max(X_init(1,:)));
fprintf('vy   : [%.4f, %.4f] m/s\n',  min(X_init(2,:)), max(X_init(2,:)));
fprintf('r    : [%.4f, %.4f] rad/s\n', min(X_init(3,:)), max(X_init(3,:)));
fprintf('ey   : [%.4f, %.4f] m\n',    min(X_init(8,:)), max(X_init(8,:)));
fprintf('epsi : [%.4f, %.4f] rad\n',  min(X_init(9,:)), max(X_init(9,:)));
fprintf('================================================\n');


