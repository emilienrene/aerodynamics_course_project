%% NACA0018 curve fitting from 3D to 2D, everything runs on computation/main.m 

clc;
clear;
close all;

projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(projectRoot));
run(fullfile(projectRoot, 'config', 'variables.m'));

if ~exist('c', 'var'), c = 0.15; end
if ~exist('u_infinity', 'var'), u_infinity = 1.0; end

eq = equations();

data = readtable(fullfile(projectRoot, 'data', 'data4group20.dat'), 'FileType', 'text');
data.Cl_2D   = eq.cl2D(data.alpha);
data.alpha_i = eq.inducedAngle(data.alpha, data.CL);
data.w       = eq.downwash(data.alpha_i, u_infinity);
data.cdi     = eq.cdi(data.CL, data.alpha_i);
data.LD      = data.CL ./ data.cdi;

%% 1. Fit (AR, h) in the attached-flow regime (-5 to 10 deg)
linIdx    = data.alpha >= -5 & data.alpha <= 10;
alpha_fit = data.alpha(linIdx);
CL_fit    = data.CL(linIdx);

N_modes = 15;
lossFn  = @(p) lossCoupled(p, eq, alpha_fit, CL_fit, c, u_infinity, N_modes);

p0    = [4.0, 0.10];    % Initial guess: [AR, h (m)]
opts  = optimset('Display', 'off');
p_opt = fminsearch(lossFn, p0, opts);

AR_opt = p_opt(1);
h_opt  = p_opt(2);
fprintf('Fitted effective AR = %.3f, h = %.4f m (h/c = %.2f)\n', ...
    AR_opt, h_opt, h_opt / c);

%% 2. Evaluate fitted curve and spanwise distributions at a chosen alpha
data.CL_coupled = eq.coupledLLT_GE(data.alpha, AR_opt, h_opt, c, u_infinity, N_modes);

alpha_plot = 8; % Angle of attack [deg] for spanwise distribution plots
[~, dist] = eq.coupledLLT_GE(alpha_plot, AR_opt, h_opt, c, u_infinity, N_modes);

%% 3. Plots
p = plot_data();
p.lift(data);
p.moment(data);
p.comparison(data, AR_opt, h_opt);
p.ld(data);

%% 4. Wing Shape Optimization (Minimize C_Di under constraints)
fprintf('\n================== WING SHAPE OPTIMIZATION ==================\n');

% Baseline: rectangular untwisted wing at initial cruise point
% x = [b, c_root, lambda, delta_twist (rad), alpha_root (rad)]
b_init      = 0.60;
c_root_init = c;
lambda_init = 1.0;
twist_init  = 0.0;
alpha_init  = deg2rad(initial_alpha);

x0 = [b_init, c_root_init, lambda_init, twist_init, alpha_init];

% Check if commercial Optimization Toolbox (fmincon) is available
hasOptToolbox = ~isempty(which('fmincon')) && ~isempty(which('optimoptions'));

if hasOptToolbox
    fprintf('Optimization Toolbox detected. Running fmincon (SQP)...\n');
    lb = [0.20, 0.05, 0.10, deg2rad(-10), deg2rad(0)];
    ub = [0.60, 0.50, 1.00, deg2rad(5),   deg2rad(14)];
    objFun = @(x) eq.computeLoss(x, 15);
    conFun = @(x) eq.wingConstraints(x, initial_C_L, 15);
    opt_settings = optimoptions('fmincon', ...
        'Algorithm', 'sqp', ...
        'Display', 'iter', ...
        'MaxFunctionEvaluations', 2000, ...
        'OptimalityTolerance', 1e-6, ...
        'ConstraintTolerance', 1e-6);
    [x_opt, fval, exitflag, output] = fmincon(objFun, x0, [], [], [], [], lb, ub, conFun, opt_settings);
else
    fprintf('Running Base MATLAB fminsearch with exterior penalty function...\n');
    penObj = @(x) eq.penalizedLoss(x, initial_C_L, 15);
    opt_settings = optimset('Display', 'iter', 'MaxFunEvals', 5000, 'MaxIter', 2000);
    [x_opt, fval, exitflag, output] = fminsearch(penObj, x0, opt_settings);
end

% Post-process and print results
b_opt        = x_opt(1);
c_root_opt   = x_opt(2);
lambda_opt   = x_opt(3);
c_tip_opt    = lambda_opt * c_root_opt;
twist_opt    = rad2deg(x_opt(4));
alpha_rt_opt = rad2deg(x_opt(5));
S_opt        = 0.5 * c_root_opt * (1 + lambda_opt) * b_opt;
AR_opt_wing  = b_opt^2 / S_opt;

[CDi_opt, CL_opt, alpha_eff_opt]    = eq.computeLoss(x_opt, 15);
[CDi_init, CL_init, alpha_eff_init] = eq.computeLoss(x0, 15);

fprintf('\n--- Optimization Results ---\n');
fprintf('Exit Flag           : %d (%s)\n', exitflag, output.message);
fprintf('Wingspan b          : %.4f m (limit <= 0.60 m)\n', b_opt);
fprintf('Root Chord c_root   : %.4f m\n', c_root_opt);
fprintf('Tip Chord c_tip     : %.4f m (limit >= 0.05 m)\n', c_tip_opt);
fprintf('Taper Ratio lambda  : %.4f\n', lambda_opt);
fprintf('Washout Twist       : %.2f deg\n', twist_opt);
fprintf('Root AoA            : %.2f deg\n', alpha_rt_opt);
fprintf('Tip AoA             : %.2f deg\n', alpha_rt_opt + twist_opt);
fprintf('Planform Area S     : %.4f m^2 (limit <= 0.18 m^2)\n', S_opt);
fprintf('Aspect Ratio AR     : %.2f\n', AR_opt_wing);
fprintf('Target Lift C_L     : %.4f (Achieved: %.4f)\n', 1.1 * initial_C_L, CL_opt);
fprintf('Max Effective AoA   : %.2f deg (limit <= 14.0 deg)\n', max(alpha_eff_opt));
fprintf('Baseline C_Di       : %.5f (at C_L = %.4f)\n', CDi_init, CL_init);
fprintf('Optimized C_Di      : %.5f (at C_L = %.4f)\n', CDi_opt, CL_opt);

% Fair Comparison: Evaluate Baseline Rectangular Wing at the EXACT SAME target C_L
CL_target = 1.1 * initial_C_L;
alpha_base_matched = deg2rad(initial_alpha) * (CL_target / CL_init);
x0_matched = [b_init, c_root_init, 1.0, 0.0, alpha_base_matched];
[CDi_base_matched, CL_base_matched, aeff_base_matched] = eq.computeLoss(x0_matched, 15);

fprintf('\n>>> Baseline Rectangular Wing at MATCHED Target C_L (%.4f):\n', CL_target);
fprintf('    Angle of Attack : %.2f deg\n', rad2deg(alpha_base_matched));
fprintf('    Baseline C_Di   : %.5f (apples-to-apples drag comparison)\n', CDi_base_matched);

%% 5. Study 2: Fixed Area (S = S_factor * S_orig) & Root-First Stall (Washout >= 2 deg)
if ~exist('S_factor', 'var')
    S_factor = 0.9;
end
S_orig = b_init * c_root_init; % 0.09 m^2
S_target_s2 = S_factor * S_orig;

fprintf('\n================== STUDY 2: TUNABLE AREA & ROOT-FIRST STALL ==================\n');
fprintf('Knob S_factor = %.2f -> Area S = %.4f m^2 (AR = %.2f)\n', ...
    S_factor, S_target_s2, b_init^2 / S_target_s2);
fprintf('Enforcing at least 2° washout for guaranteed root-first stall...\n');

% Optimize 3 variables: [lambda, delta_twist, alpha_root]
p0_s2 = [0.50, deg2rad(-2.0), deg2rad(initial_alpha)];

penObj_s2 = @(p) eq.penalizedLossFixedArea(p, initial_C_L, 15, S_target_s2);
opt_settings_s2 = optimset('Display', 'iter', 'MaxFunEvals', 5000, 'MaxIter', 2000);

[p_opt2, fval2, exitflag2, output2] = fminsearch(penObj_s2, p0_s2, opt_settings_s2);

% Reconstruct full vector: [b, c_root, lambda, delta_twist, alpha_root]
lambda_opt2   = p_opt2(1);
twist_opt2    = rad2deg(p_opt2(2));
alpha_rt_opt2 = rad2deg(p_opt2(3));

b_opt2        = b_init;
c_root_opt2   = 2 * S_target_s2 / (b_opt2 * (1 + lambda_opt2));
c_tip_opt2    = lambda_opt2 * c_root_opt2;
S_opt2        = 0.5 * c_root_opt2 * (1 + lambda_opt2) * b_opt2;
AR_opt_wing2  = b_opt2^2 / S_opt2;

x_opt2 = [b_opt2, c_root_opt2, lambda_opt2, p_opt2(2), p_opt2(3)];
[CDi_opt2, CL_opt2, alpha_eff_opt2] = eq.computeLoss(x_opt2, 15);

fprintf('\n--- Study 2 Results (S = %.4f m^2, Root-First Stall) ---\n', S_target_s2);
fprintf('Wingspan b          : %.4f m (fixed)\n', b_opt2);
fprintf('Planform Area S     : %.4f m^2 (S_factor = %.2f)\n', S_opt2, S_factor);
fprintf('Aspect Ratio AR     : %.2f\n', AR_opt_wing2);
fprintf('Root Chord c_root   : %.4f m\n', c_root_opt2);
fprintf('Tip Chord c_tip     : %.4f m (limit >= 0.05 m)\n', c_tip_opt2);
fprintf('Taper Ratio lambda  : %.4f\n', lambda_opt2);
fprintf('Washout Twist       : %.2f deg (Root AoA is >= 2.0° higher than Tip!)\n', twist_opt2);
fprintf('Root AoA            : %.2f deg\n', alpha_rt_opt2);
fprintf('Tip AoA             : %.2f deg\n', alpha_rt_opt2 + twist_opt2);
fprintf('Target Lift C_L     : %.4f (Achieved: %.4f)\n', CL_target, CL_opt2);
fprintf('Root Effective AoA  : %.2f deg\n', alpha_eff_opt2(end));
fprintf('Tip Effective AoA   : %.2f deg\n', alpha_eff_opt2(1));
fprintf('Max Effective AoA   : %.2f deg (limit <= 14.0 deg)\n', max(alpha_eff_opt2));
fprintf('Baseline C_Di @ C_L : %.5f (same lift)\n', CDi_base_matched);
fprintf('Optimized C_Di      : %.5f (same lift)\n', CDi_opt2);
fprintf('Drag Reduction vs Baseline at SAME C_L: %.1f%%\n', ...
    (CDi_base_matched - CDi_opt2) / CDi_base_matched * 100);

% Plot comparison of Baseline vs Opt 1 (High AR) vs Opt 2 (Enhanced)
p.optimizedWing(x0, x_opt, x_opt2, eq, x0_matched);
p.render3D(x0, x_opt, x_opt2);
% Plot 2: Spanwise alpha_eff(y) and Gamma(y) distributions
figure;
subplot(2, 1, 1); hold on; grid on;
plot(dist.y, dist.alpha_eff, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 4);
yline(alpha_plot, '--k', sprintf('Geometric \\alpha = %g^\\circ', alpha_plot));
xlabel('Spanwise position y [m]');
ylabel('\alpha_{eff} [deg]');
title(sprintf('Spanwise Distributions at \\alpha = %g^\\circ (AR = %.2f, h/c = %.2f)', ...
    alpha_plot, AR_opt, h_opt/c));

subplot(2, 1, 2); hold on; grid on;
plot(dist.y, dist.Gamma, 'r-o', 'LineWidth', 1.5, 'MarkerSize', 4);
xlabel('Spanwise position y [m]');
ylabel('\Gamma(y) [m^2/s]');

%% Local helper function for bounded least squares

%% Center of pressure estimation (x_cp / c)
valid_cp = abs(data.CL) > 0.05;             % Avoid division by ~0 near alpha = 0

data.xcp = NaN(height(data), 1);
data.xcp(valid_cp) = eq.xcp(data.CL(valid_cp), data.CM_LE(valid_cp));

% Propagated uncertainty from CLstd and CM_LEstd
data.xcp_std = NaN(height(data), 1);
data.xcp_std(valid_cp) = (1 ./ abs(data.CL(valid_cp))) .* sqrt( ...
    data.CM_LEstd(valid_cp).^2 + ...
    (data.xcp(valid_cp) .* data.CLstd(valid_cp)).^2 );

% Mean x_cp / c in the attached regime (excluding |alpha| < 1 deg)
att_idx = valid_cp & data.alpha >= -5 & data.alpha <= 10;
fprintf('Mean experimental x_cp/c (attached): %.3f +/- %.3f (Theory: 0.250)\n', ...
    mean(data.xcp(att_idx)), std(data.xcp(att_idx)));

% Plot 3: Center of pressure vs angle of attack
figure; hold on; grid on;
errorbar(data.alpha, data.xcp, data.xcp_std, 'ko', 'DisplayName', 'Experiment x_{cp}/c');
yline(0.25, 'r--', 'LineWidth', 1.6, 'DisplayName', 'Theory (c/4 = 0.25)');
xlabel('\alpha [deg]');
ylabel('x_{cp} / c');
title('Center of Pressure Location vs. Angle of Attack');
xlim([-6 21]); ylim([0.15 0.45]);
legend('Location', 'northwest');

function err = lossCoupled(p, eq, alpha_fit, CL_fit, c, U_inf, N)
    AR = p(1);
    h  = p(2);
    if AR < 0.5 || AR > 20 || h < 0.1*c || h > 5*c
        err = 1e9;
        return;
    end
    CL_pred = eq.coupledLLT_GE(alpha_fit, AR, h, c, U_inf, N);
    err = sum((CL_pred - CL_fit).^2);
end
