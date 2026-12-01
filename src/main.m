%% 1. Initialization & Configuration
clc;
clear;

projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(projectRoot));

run(fullfile(projectRoot, 'config', 'parameters.m'));
if exist(fullfile(projectRoot, 'config', 'methodology.m'), 'file')
    run(fullfile(projectRoot, 'config', 'methodology.m'));
elseif exist(fullfile(projectRoot, 'config', 'methods.m'), 'file')
    run(fullfile(projectRoot, 'config', 'methods.m'));
end

if ~exist('c', 'var')
    c = 0.15;
end
if ~exist('u_infinity', 'var')
    u_infinity = 1.0;
end
if ~exist('ge_method', 'var')
    ge_method = 'linear';
end
if ~exist('opt_case', 'var')
    opt_case = 'enhanced';
end

eq = equations();


%% 2. Experimental Data Processing
data_file    = fullfile(projectRoot, 'data', 'data4group20.dat');
data         = readtable(data_file, 'FileType', 'text');
data.Cl_2D   = eq.cl2D(data.alpha);
data.alpha_i = eq.inducedAngle(data.alpha, data.CL);
data.w       = eq.downwash(data.alpha_i, u_infinity);
data.cdi     = eq.cdi(data.CL, data.alpha_i);
data.LD      = data.CL ./ data.cdi;


%% 3. Lifting-Line & Ground-Effect Calibration
alpha_lin_min = -5;
alpha_lin_max = 10;

lin_idx   = (data.alpha >= alpha_lin_min) & (data.alpha <= alpha_lin_max);
alpha_fit = data.alpha(lin_idx);
CL_fit    = data.CL(lin_idx);

% Estimate and remove small experimental zero-lift offset alpha_0
lin_poly = polyfit(alpha_fit, CL_fit, 1);
alpha_0  = -lin_poly(2) / lin_poly(1);      % [deg], ~ -0.12 deg
fprintf('Estimated experimental zero-lift offset: alpha_0 = %.3f deg\n', alpha_0);

% Physical UNFOLD water-channel bounds (0.6 m x 0.6 m test section, splitter plate)
AR_bounds = [1.0, 8.0];                     % b_geom < 0.6 m -> AR_eff < 2*(0.6/c) = 8
h_bounds  = [0.1 * c, 0.30];                % Wall distance cannot exceed half channel width

opts       = optimset('Display', 'off');
alpha_plot = 8;

% Build a coarse physical grid first (avoids bad local minima and feeds contour plot)
AR_grid   = linspace(AR_bounds(1), AR_bounds(2), 35);
h_grid    = linspace(h_bounds(1),  h_bounds(2),  35);
RMSE_grid = zeros(numel(h_grid), numel(AR_grid));

switch lower(string(ge_method))
    case "linear"
        N_modes  = 20;
        model_fn = @(a, AR, h) eq.liftingLineGE(a, AR, h, c, N_modes);
    case "coupled"
        N_modes  = 15;
        model_fn = @(a, AR, h) eq.coupledLLT_GE(a, AR, h, c, u_infinity, N_modes);
    otherwise
        error('Unknown ge_method "%s". Use ''linear'' or ''coupled''.', ...
            string(ge_method));
end

% Grid search over physical (AR, h) space
for ih = 1:numel(h_grid)
    for iAR = 1:numel(AR_grid)
        CL_try = model_fn(alpha_fit - alpha_0, AR_grid(iAR), h_grid(ih));
        RMSE_grid(ih, iAR) = sqrt(mean((CL_try - CL_fit).^2));
    end
end

[~, min_idx]     = min(RMSE_grid(:));
[ih_min, iAR_min] = ind2sub(size(RMSE_grid), min_idx);
p0 = [AR_grid(iAR_min), h_grid(ih_min)];

% Polish with bounded fminsearch
loss_fn = @(p) lossGE(p, model_fn, alpha_fit - alpha_0, CL_fit, AR_bounds, h_bounds);
p_opt   = fminsearch(loss_fn, p0, opts);

AR_opt = p_opt(1);
h_opt  = p_opt(2);

% Evaluate calibrated model on full dataset and extract spanwise distribution
if lower(string(ge_method)) == "linear"
    data.CL_LLT_GE = eq.liftingLineGE(data.alpha - alpha_0, AR_opt, h_opt, c, N_modes);
    data.CL_2D_GE  = eq.lumpedVortex2D(data.alpha - alpha_0, h_opt, c);
    [~, ~, ~, ~, dist] = eq.liftingLineGE( ...
        alpha_plot - alpha_0, AR_opt, h_opt, c, N_modes, u_infinity);
else
    data.CL_coupled = eq.coupledLLT_GE( ...
        data.alpha - alpha_0, AR_opt, h_opt, c, u_infinity, N_modes);
    [~, dist] = eq.coupledLLT_GE( ...
        alpha_plot - alpha_0, AR_opt, h_opt, c, u_infinity, N_modes);
end

fprintf('[%s] Fitted effective AR = %.3f, h = %.4f m (h/c = %.2f)\n', ...
    char(ge_method), AR_opt, h_opt, h_opt / c);

p = plot_data();
p.closeAll();
p.lift(data);
p.moment(data);
p.comparison(data, AR_opt, h_opt);
p.calibrationMap(AR_grid, h_grid, RMSE_grid, AR_opt, h_opt, c, ge_method);
p.ld(data);

%% 4. Wing Shape Optimization (Selected Case Study)
N_modes_opt = 15;
b_init      = 0.60;
c_root_init = c;
lambda_init = 1.0;
twist_init  = 0.0;
alpha_init  = deg2rad(initial_alpha);
lift_gain   = 1.1;
CL_target   = lift_gain * initial_C_L;

x0 = [b_init, c_root_init, lambda_init, twist_init, alpha_init];
[CDi_init, CL_init, ~] = eq.computeLoss(x0, N_modes_opt);

% Matched-lift baseline wing for apples-to-apples drag comparison
alpha_base_matched           = deg2rad(initial_alpha) * (CL_target / CL_init);
x0_matched                   = [b_init, c_root_init, 1.0, 0.0, ...
                                alpha_base_matched];
[CDi_base_matched, CL_bm, ~] = eq.computeLoss(x0_matched, N_modes_opt);

has_opt_toolbox = ~isempty(which('fmincon')) && ...
                  ~isempty(which('optimoptions'));
opt_case_key    = lower(string(opt_case));

switch opt_case_key
    case "original"
        opt_label = 'Original Constraints';
        if has_opt_toolbox
            solver_name  = 'fmincon (SQP)';
            lb           = [0.20, 0.05, 0.10, deg2rad(-10), deg2rad(0)];
            ub           = [0.60, 0.50, 1.00, deg2rad(5),   deg2rad(14)];
            obj_fun      = @(x) eq.computeLoss(x, N_modes_opt);
            con_fun      = @(x) eq.wingConstraints(x, initial_C_L, N_modes_opt);
            opt_settings = optimoptions('fmincon', ...
                'Algorithm', 'sqp', ...
                'Display', 'iter', ...
                'MaxFunctionEvaluations', 2000, ...
                'OptimalityTolerance', 1e-6, ...
                'ConstraintTolerance', 1e-6);
            solver_log = evalc( ...
                '[x_opt, ~, exitflag, output] = fmincon(obj_fun, x0, [], [], [], [], lb, ub, con_fun, opt_settings);');
        else
            solver_name  = 'fminsearch (exterior penalty)';
            pen_obj      = @(x) eq.penalizedLoss(x, initial_C_L, N_modes_opt);
            opt_settings = optimset( ...
                'Display', 'iter', 'MaxFunEvals', 5000, 'MaxIter', 2000);
            solver_log = evalc( ...
                '[x_opt, ~, exitflag, output] = fminsearch(pen_obj, x0, opt_settings);');
        end

    case "enhanced"
        opt_label   = 'Enhanced Constraints';
        solver_name = 'fminsearch (exterior penalty)';
        if ~exist('S_factor', 'var')
            S_factor = 0.9;
        end
        S_orig      = b_init * c_root_init;
        S_target_s2 = S_factor * S_orig;

        p0_s2           = [0.50, deg2rad(-2.0), deg2rad(initial_alpha)];
        pen_obj_s2      = @(p) eq.penalizedLossFixedArea( ...
            p, initial_C_L, N_modes_opt, S_target_s2);
        opt_settings_s2 = optimset( ...
            'Display', 'iter', 'MaxFunEvals', 5000, 'MaxIter', 2000);
        solver_log = evalc( ...
            '[p_opt2, ~, exitflag, output] = fminsearch(pen_obj_s2, p0_s2, opt_settings_s2);');

        lambda_opt2 = p_opt2(1);
        c_root_opt2 = 2 * S_target_s2 / (b_init * (1 + lambda_opt2));
        x_opt       = [b_init, c_root_opt2, lambda_opt2, p_opt2(2), p_opt2(3)];

    otherwise
        error('Unknown opt_case "%s". Use ''original'' or ''enhanced''.', ...
            string(opt_case));
end

log_dir = fullfile(projectRoot, 'logs');
if ~exist(log_dir, 'dir')
    mkdir(log_dir);
end
log_path = fullfile(log_dir, 'optimization.log');
fid      = fopen(log_path, 'w');
if fid ~= -1
    fprintf(fid, 'Wing Shape Optimization Log (%s)\n', ...
        datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    fprintf(fid, 'Case Study : %s (%s)\n', char(opt_case_key), opt_label);
    fprintf(fid, 'Solver     : %s\n', solver_name);
    if opt_case_key == "enhanced"
        fprintf(fid, 'Area Knob  : S_factor = %.3f (S_target = %.4f m^2)\n', ...
            S_factor, S_target_s2);
    end
    fprintf(fid, 'Exit Flag  : %d\n', exitflag);
    fprintf(fid, 'Message    : %s\n', output.message);
    fprintf(fid, '\n--- Solver Iteration Trace ---\n%s\n', solver_log);
    fclose(fid);
end

b_opt        = x_opt(1);
c_root_opt   = x_opt(2);
lambda_opt   = x_opt(3);
c_tip_opt    = lambda_opt * c_root_opt;
twist_opt    = rad2deg(x_opt(4));
alpha_rt_opt = rad2deg(x_opt(5));
S_opt        = 0.5 * c_root_opt * (1 + lambda_opt) * b_opt;
AR_opt_wing  = b_opt^2 / S_opt;

[CDi_opt, CL_opt, alpha_eff_opt] = eq.computeLoss(x_opt, N_modes_opt);

fprintf('\n=== WING OPTIMIZATION RESULTS (%s) ===\n', upper(opt_label));
fprintf('Baseline (Initial)  : b=%.2fm, c=%.2fm, AR=4.00, C_L=%.4f, C_Di=%.5f\n', ...
    b_init, c_root_init, CL_init, CDi_init);
fprintf('Baseline (Matched)  : AoA=%.2f deg, C_L=%.4f, C_Di=%.5f\n', ...
    rad2deg(alpha_base_matched), CL_bm, CDi_base_matched);
fprintf('Optimized Geometry  : b=%.4fm, c_root=%.4fm, c_tip=%.4fm, lambda=%.4f\n', ...
    b_opt, c_root_opt, c_tip_opt, lambda_opt);
fprintf('                      S=%.4fm^2, AR=%.2f, Twist=%.2f deg\n', ...
    S_opt, AR_opt_wing, twist_opt);
fprintf('Incidence & Stall   : Root AoA=%.2f deg, Tip AoA=%.2f deg\n', ...
    alpha_rt_opt, alpha_rt_opt + twist_opt);
fprintf('                      Root a_eff=%.2f deg, Tip a_eff=%.2f deg, Max a_eff=%.2f deg (limit <= 14.0 deg)\n', ...
    alpha_eff_opt(end), alpha_eff_opt(1), max(alpha_eff_opt));
fprintf('Aerodynamics        : Target C_L=%.4f, Achieved C_L=%.4f, C_Di=%.5f\n', ...
    CL_target, CL_opt, CDi_opt);
fprintf('Drag Reduction      : %.1f%% vs Baseline at matched C_L\n', ...
    (CDi_base_matched - CDi_opt) / CDi_base_matched * 100);
fprintf('Solver log written  : %s\n', log_path);

p.optimizedWing(x0, x_opt, eq, x0_matched, opt_label);
p.render3D(x0, x_opt, opt_label);
p.spanwise(dist, alpha_plot, AR_opt, h_opt, c);


%% 5. Center of Pressure Analysis
cp_lift_thresh = 0.05;
valid_cp       = abs(data.CL) > cp_lift_thresh;

data.xcp           = NaN(height(data), 1);
data.xcp(valid_cp) = eq.xcp(data.CL(valid_cp), data.CM_LE(valid_cp));

data.xcp_std           = NaN(height(data), 1);
data.xcp_std(valid_cp) = (1 ./ abs(data.CL(valid_cp))) .* sqrt( ...
    data.CM_LEstd(valid_cp).^2 + ...
    (data.xcp(valid_cp) .* data.CLstd(valid_cp)).^2);

att_idx = valid_cp & ...
          (data.alpha >= alpha_lin_min) & ...
          (data.alpha <= alpha_lin_max);

fprintf(['Mean experimental x_cp/c (attached): %.3f +/- %.3f ', ...
         '(Theory: 0.250)\n'], ...
    mean(data.xcp(att_idx)), std(data.xcp(att_idx)));

p.centerOfPressure(data);



%% Local Helper Functions
function err = lossGE(p, model_fn, alpha_shifted, CL_fit, AR_bounds, h_bounds)
    % LOSSGE Return squared lift-fit error inside physical channel bounds.

    AR = p(1);
    h  = p(2);

    if (AR < AR_bounds(1)) || (AR > AR_bounds(2)) || ...
       (h  < h_bounds(1))  || (h  > h_bounds(2))
        err = 1e9;
        return;
    end

    CL_pred = model_fn(alpha_shifted, AR, h);
    err     = sum((CL_pred - CL_fit).^2);
end
