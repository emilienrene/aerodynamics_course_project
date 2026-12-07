function p = plot_data()
    % PLOT_DATA Return handles for all project plotting operations.
    % p = plot_data() exposes closeAll, lift, moment, comparison, ld,
    % optimizedWing, render3D, spanwise, and calibrationMap.
    % Plot functions create figures and return no values.

    p.closeAll      = @closePlots;
    p.spanwise      = @plotSpanwise;
    p.lift          = @plotLift;
    p.moment        = @plotMoment;
    p.comparison    = @plotComparison;
    p.ld            = @plotLD;
    p.optimizedWing = @plotOptimizedWing;
    p.render3D      = @plotWing3D;
    p.calibrationMap = @plotCalibrationMap;
end


function plotLift(data)
    % PLOTLIFT Plot measured and ideal two-dimensional lift.
    % plotLift(data) requires table columns alpha in degrees, CL,
    % and Cl_2D.

    figure;
    theme("light");
    plot(data.alpha, data.CL, 'o-', ...
         data.alpha, data.Cl_2D, 'o-');
    xlabel('\alpha (°)');
    ylabel('C_L');
    title('Lift coefficient versus angle of attack');
    legend('3D', '2D', 'Location', 'best');
    grid on;
end


function plotMoment(data)
    % PLOTMOMENT Plot leading-edge moment against incidence.
    % plotMoment(data) requires table columns alpha in degrees
    % and CM_LE.

    figure;
    theme("light");
    plot(data.alpha, data.CM_LE, 'o-');
    xlabel('\alpha (°)');
    ylabel('C_{M,LE}');
    title('Moment coefficient versus angle of attack');
    grid on;
end


function plotComparison(data, AR_opt, h_opt)
    % PLOTCOMPARISON Compare measured lift with ground-effect fits.
    % plotComparison(data, AR_opt, h_opt) requires alpha in degrees,
    % CL, CLstd, Cl_2D, and CL_LLT_GE (or CL_coupled). When CL_2D_GE is
    % present it is overlaid. Optional AR_opt and h_opt (height in m)
    % annotate the legend.

    figure;
    theme("light");
    hold on;
    grid on;

    errorbar(data.alpha, data.CL, data.CLstd, 'ko', ...
        'DisplayName', 'Experiment');
    plot(data.alpha, data.Cl_2D, '--', ...
        'DisplayName', '2D Thin Airfoil');

    if ismember('CL_LLT_GE', data.Properties.VariableNames)
        cl_3d      = data.CL_LLT_GE;
        model_name = '3D LLT + GE';
    else
        cl_3d      = data.CL_coupled;
        model_name = 'Coupled LLT + GE';
    end

    if (nargin >= 3) && ~isempty(AR_opt) && ~isempty(h_opt)
        legend_llt = sprintf('%s (AR=%.2f, h=%.3fm)', model_name, AR_opt, h_opt);
    else
        legend_llt = model_name;
    end
    plot(data.alpha, cl_3d, 'r-', 'LineWidth', 1.8, ...
        'DisplayName', legend_llt);
    %{ 
    Not used anymore 
    if ismember('CL_2D_GE', data.Properties.VariableNames)
        plot(data.alpha, data.CL_2D_GE, 'b-.', 'LineWidth', 1.2, ...
            'DisplayName', '2D Lumped Vortex + GE');
    end
    %}
    xlabel('\alpha [deg]');
    ylabel('C_L');
    title('Lift coefficient comparison with Ground Effect');
    xlim([-6, 16]);
    ylim([-0.5, 1.5]);
    legend('Location', 'northwest');
end


function plotLD(data)
    % PLOTLD Plot lift-to-induced-drag ratio for 0 < alpha <= 14 deg.
    % plotLD(data) uses alpha and LD, or computes CL./cdi when LD
    % is absent.

    figure;
    theme("light");
    hold on;
    grid on;

    valid_idx = (data.alpha > 0) & (data.alpha <= 14);
    if ismember('LD', data.Properties.VariableNames)
        ld_vals = data.LD(valid_idx);
    else
        ld_vals = data.CL(valid_idx) ./ data.cdi(valid_idx);
    end

    plot(data.alpha(valid_idx), ld_vals, 'b-o', 'LineWidth', 1.5, ...
        'DisplayName', 'Experiment (C_L / C_{D,i})');
    xlabel('\alpha (°)');
    ylabel('L/D = C_L / C_{D,i}');
    title('Lift-to-Induced-Drag Ratio versus Angle of Attack');
    xlim([0, 15]);
    legend('Location', 'northeast');
end


function plotOptimizedWing(x0, x_opt, eq, x0_matched, opt_label)
    % PLOTOPTIMIZEDWING Compare baseline and selected optimized wing.
    % plotOptimizedWing(x0, x_opt, eq, x0_matched, opt_label) accepts
    % design vectors [span, rootChord, taperRatio, tipTwist,
    % rootIncidence] with lengths in metres and angles in radians;
    % eq comes from equations(). x0_matched and opt_label are optional.
    % Aerodynamics use 15 Fourier modes.

    if nargin < 4
        x0_matched = [];
    end
    if (nargin < 5) || isempty(opt_label)
        opt_label = 'Optimized';
    end

    n_modes     = 15;
    stall_limit = 14;

    figure('Name', 'Wing Optimization Planform & Aerodynamics', ...
        'Position', [100, 100, 1000, 600]);
    theme("light");

    theta = (1:n_modes)' * (pi / (2*n_modes));
    eta   = cos(theta);

    [~, ~, aeff0]   = eq.computeLoss(x0, n_modes);
    [~, ~, aeff_op] = eq.computeLoss(x_opt, n_modes);

    b0      = x0(1);
    c0      = x0(2);
    lam0    = x0(3);
    c_dist0 = c0 * (1 - (1 - lam0)*eta);
    y0      = (b0/2) * eta;

    b1      = x_opt(1);
    c1      = x_opt(2);
    lam1    = x_opt(3);
    c_dist1 = c1 * (1 - (1 - lam1)*eta);
    y1      = (b1/2) * eta;

    subplot(2, 1, 1);
    hold on;
    grid on;

    plot(y0,  c_dist0/2, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Baseline');
    plot(y0, -c_dist0/2, 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    plot(y1,  c_dist1/2, 'b-',  'LineWidth', 1.8, 'DisplayName', opt_label);
    plot(y1, -c_dist1/2, 'b-',  'LineWidth', 1.8, 'HandleVisibility', 'off');

    xlabel('Spanwise coordinate y [m]');
    ylabel('Chord extent [m]');
    title('Half-Span Wing Planform Comparison');
    axis equal;
    legend('Location', 'northeast');

    subplot(2, 1, 2);
    hold on;
    grid on;

    plot(eta, aeff0, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Baseline');

    if ~isempty(x0_matched)
        [~, ~, aeff_bm] = eq.computeLoss(x0_matched, n_modes);
        plot(eta, aeff_bm, 'k-o', 'LineWidth', 1.4, ...
            'DisplayName', 'Baseline (Matched C_L)');
    end

    plot(eta, aeff_op, 'b-s', 'LineWidth', 1.6, 'DisplayName', opt_label);
    yline(stall_limit, 'r-.', 'LineWidth', 1.5, 'DisplayName', 'Stall Limit');
    xlabel('Normalized Semi-Span \eta = 2y/b');
    ylabel('\alpha_{eff} [deg]');
    title('Effective Angle of Attack Distribution');
    ylim([0, 16]);
    legend('Location', 'northwest');
end


function plotWing3D(x0, x_opt, opt_label)
    % PLOTWING3D Render baseline and selected optimized NACA 0018 wings.
    % plotWing3D(x0, x_opt, opt_label) takes design vectors
    % [span, rootChord, taperRatio, tipTwist, rootIncidence], with
    % lengths in metres and angles in radians. opt_label is optional.

    if (nargin < 3) || isempty(opt_label)
        opt_label = 'Optimized';
    end

    figure('Name', '3D Wing Geometry Rendering Comparison', ...
        'Position', [50, 100, 1050, 480]);
    theme("light");

    [X0, Y0, Z0] = generateWingMesh(x0);
    [X1, Y1, Z1] = generateWingMesh(x_opt);

    % Share the chordwise scale so a short tip chord cannot crowd the ticks.
    x_extent = [X0(:); X1(:)];
    x_limits = [min(0, min(x_extent)), max(0.20, max(x_extent))];
    tiledlayout(1, 2, 'Padding', 'loose', 'TileSpacing', 'loose');

    nexttile;
    surf(X0, Y0, Z0, ...
        'FaceColor', [0.75, 0.78, 0.82], ...
        'EdgeColor', [0.35, 0.40, 0.45], ...
        'EdgeAlpha', 0.25, ...
        'FaceAlpha', 0.95);
    format3DAxes(x_limits);
    title('Baseline Wing', 'FontSize', 11);

    nexttile;
    surf(X1, Y1, Z1, Z1, ...
        'EdgeColor', [0.15, 0.25, 0.45], ...
        'EdgeAlpha', 0.25, ...
        'FaceAlpha', 0.95);
    colormap(gca, 'parula');
    format3DAxes(x_limits);
    title(opt_label, 'FontSize', 11);
end


function format3DAxes(x_limits)
    % FORMAT3DAXES Apply common view, lighting, and labels to 3D plots.

    axis equal;
    grid on;
    box on;
    view(-45, 25);
    xlim(x_limits);
    xticks(0:0.10:x_limits(2));
    xtickformat('%.1f');
    camlight('headlight');
    lighting gouraud;
    xlabel('X [m]');
    ylabel('Y [m]');
    zlabel('Z [m]');
    zlim([-0.1, 0.1]);
end


function [X, Y, Z] = generateWingMesh(x_params)
    % GENERATEWINGMESH Build a twisted, tapered NACA 0018 surface.
    % [X, Y, Z] = generateWingMesh(x_params) uses
    % x_params = [span, rootChord, taperRatio, tipTwist,
    % rootIncidence], with lengths in metres and angles in radians.
    % Outputs are matching 79-by-51 surface coordinate arrays in m.

    b        = x_params(1);
    c_root   = x_params(2);
    lambda   = x_params(3);
    delta_tw = x_params(4);
    alpha_rt = x_params(5);

    t_naca  = 0.18;
    beta    = linspace(0, pi, 40);
    xc_half = 0.5 * (1 - cos(beta));

    yt = 5 * t_naca * (0.2969*sqrt(xc_half) - 0.1260*xc_half ...
        - 0.3516*(xc_half.^2) + 0.2843*(xc_half.^3) ...
        - 0.1036*(xc_half.^4));

    xc      = [fliplr(xc_half), xc_half(2:end)];
    zc      = [-fliplr(yt), yt(2:end)];
    n_chord = length(xc);

    n_span     = 51;
    y_stations = linspace(-b/2, b/2, n_span);

    X = zeros(n_chord, n_span);
    Y = zeros(n_chord, n_span);
    Z = zeros(n_chord, n_span);

    for j = 1:n_span
        y_val = y_stations(j);
        eta   = 2 * abs(y_val) / b;

        local_chord = c_root * (1 - (1 - lambda)*eta);
        local_alpha = alpha_rt + delta_tw*eta;

        x_le  = 0.25 * (c_root - local_chord);
        x_raw = x_le + xc * local_chord;
        z_raw = zc * local_chord;
        x_qc  = x_le + 0.25 * local_chord;

        dx      = x_raw - x_qc;
        X(:, j) = x_qc + dx*cos(local_alpha) + z_raw*sin(local_alpha);
        Y(:, j) = y_val;
        Z(:, j) = -dx*sin(local_alpha) + z_raw*cos(local_alpha);
    end
end


function closePlots()
    % CLOSEPLOTS Close the figures from the previous analysis run.
    % closePlots() calls close all and returns no values.

    close all;
end


function plotSpanwise(dist0, dist_opt, x0, x_opt, opt_label)
    % PLOTSPANWISE Compare spanwise incidence and circulation distributions.
    % plotSpanwise(dist0, dist_opt, x0, x_opt, opt_label) plots the
    % pre-optimization wing (left) at its initial AoA and C_L against
    % the optimized wing (right) at its cruise AoA and enhanced C_L.
    % dist0 and dist_opt are returned by computeLoss.

    if (nargin < 5) || isempty(opt_label)
        opt_label = 'Optimized';
    end

    y_half_max = 0.5 * max(x0(1), x_opt(1));
    y_lim      = [-y_half_max, y_half_max];
    a_min      = min([0; dist0.alpha_eff; dist_opt.alpha_eff]);
    a_max      = max([dist0.alpha_geom; dist0.alpha_eff; ...
                      dist_opt.alpha_geom; dist_opt.alpha_eff]);
    a_lim      = [a_min, a_max * 1.12];
    g_lim      = [0, max([dist0.Gamma; dist_opt.Gamma]) * 1.12];

    figure('Name', 'Spanwise Distributions: Pre-Opt vs Optimized', ...
        'Position', [80, 80, 1050, 620]);
    theme("light");

    subplot(2, 2, 1);
    hold on;
    grid on;
    plot(dist0.y_int, dist0.alpha_eff, 'k-o', ...
        'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', '\alpha_{eff}(y)');
    plot(dist0.y_int, dist0.alpha_geom, 'k--', ...
        'LineWidth', 1.1, 'DisplayName', 'Geometric \alpha(y)');
    ylabel('\alpha_{eff} [deg]');
    xlim(y_lim);
    ylim(a_lim);
    title(sprintf('Pre-Optimization (\\alpha = %.1f^\\circ, C_L = %.3f)', ...
        rad2deg(x0(5)), dist0.CL));
    legend('Location', 'best');

    subplot(2, 2, 2);
    hold on;
    grid on;
    plot(dist_opt.y_int, dist_opt.alpha_eff, 'b-s', ...
        'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', '\alpha_{eff}(y)');
    plot(dist_opt.y_int, dist_opt.alpha_geom, 'k--', ...
        'LineWidth', 1.1, 'DisplayName', 'Geometric \alpha(y)');
    ylabel('\alpha_{eff} [deg]');
    xlim(y_lim);
    ylim(a_lim);
    title(sprintf('%s (\\alpha_{root} = %.1f^\\circ, C_L = %.3f)', ...
        opt_label, rad2deg(x_opt(5)), dist_opt.CL));
    legend('Location', 'best');

    subplot(2, 2, 3);
    hold on;
    grid on;
    plot(dist0.y, dist0.Gamma, 'r-o', ...
        'LineWidth', 1.5, 'MarkerSize', 4);
    xlabel('Spanwise position y [m]');
    ylabel('\Gamma(y) [m^2/s]');
    xlim(y_lim);
    ylim(g_lim);

    subplot(2, 2, 4);
    hold on;
    grid on;
    plot(dist_opt.y, dist_opt.Gamma, 'r-s', ...
        'LineWidth', 1.5, 'MarkerSize', 4);
    xlabel('Spanwise position y [m]');
    ylabel('\Gamma(y) [m^2/s]');
    xlim(y_lim);
    ylim(g_lim);

    sgtitle('Spanwise Distributions (Note: different \alpha and C_L)');
end

function plotCalibrationMap(AR_grid, h_grid, RMSE_grid, AR_opt, h_opt, c, ge_method)
    % PLOTCALIBRATIONMAP Plot log-scale RMSE contour over physical (AR, h/c) space.

    figure;
    theme("light");
    hold on;

    % Floor at a tiny positive value to avoid log10(0)
    Z = max(RMSE_grid, 1e-6);
    levels = logspace(log10(min(Z(:))), log10(max(Z(:))), 30);

    contourf(AR_grid, h_grid / c, Z, levels, 'LineColor', 'none');
    contour(AR_grid, h_grid / c, Z, [1 1] * 1.5 * min(Z(:)), ...
        'w--', 'LineWidth', 1.5, 'DisplayName', '1.5\times Min RMSE');
    set(gca, 'ColorScale', 'log');
    colormap('parula');

    cb = colorbar;
    cb.Label.String = 'RMSE in C_L (log scale)';

    plot(AR_opt, h_opt / c, 'rp', 'MarkerSize', 12, ...
        'MarkerFaceColor', 'r', ...
        'DisplayName', sprintf('Fit (AR=%.2f, h/c=%.2f)', AR_opt, h_opt / c));

    xlabel('Effective Aspect Ratio, AR');
    ylabel('Normalized Ground Clearance, h / c');
    title(sprintf('(%s) Calibration Error Map in Physical Channel Bounds', ...
        char(ge_method)));
    legend('Location', 'northeast');
    grid on;
end
