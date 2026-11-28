function p = plot_data()
p.lift = @plotLift;
p.moment = @plotMoment;
p.comparison = @plotComparison;
p.ld = @plotLD;
p.optimizedWing = @plotOptimizedWing;
p.render3D = @plotWing3D;
end

function plotLift(data)
figure; theme("light");
plot(data.alpha, data.CL, 'o-', ...
    data.alpha, data.Cl_2D, 'o-');
xlabel('\alpha (°)');
ylabel('C_L');
title('Lift coefficient versus angle of attack');
legend('3D', '2D', 'Location', 'best');
grid on;
end

function plotMoment(data)
figure; theme("light");
plot(data.alpha, data.CM_LE, 'o-');
xlabel('\alpha (°)');
ylabel('C_{M,LE}');
title('Moment coefficient versus angle of attack');
grid on;
end

function plotComparison(data, AR_opt, h_opt)
figure; theme("light"); hold on; grid on;
errorbar(data.alpha, data.CL, data.CLstd, 'ko', 'DisplayName', 'Experiment');
plot(data.alpha, data.Cl_2D, '--', 'DisplayName', '2D Thin Airfoil');

if nargin >= 3 && ~isempty(AR_opt) && ~isempty(h_opt)
    legend_llt = sprintf('3D LLT + GE (AR=%.2f, h=%.3fm)', AR_opt, h_opt);
else
    legend_llt = '3D LLT + GE';
end

plot(data.alpha, data.CL_LLT_GE, 'r-', 'LineWidth', 1.8, ...
    'DisplayName', legend_llt);
plot(data.alpha, data.CL_2D_GE, 'b-.', 'LineWidth', 1.2, ...
    'DisplayName', '2D Lumped Vortex + GE');
xlabel('\alpha [deg]');
ylabel('C_L');
title('Lift coefficient comparison with Ground Effect');
xlim([-6 16]);
ylim([-0.5 1.5]);
legend('Location', 'northwest');
end

function plotLD(data)
figure; theme("light"); hold on; grid on;
% Filter to positive lift region to avoid dividing by ~0 around alpha = 0
validIdx = data.alpha > 0 & data.alpha <= 14;
if ismember('LD', data.Properties.VariableNames)
    ld_vals = data.LD(validIdx);
else
    ld_vals = data.CL(validIdx) ./ data.cdi(validIdx);
end
plot(data.alpha(validIdx), ld_vals, 'b-o', 'LineWidth', 1.5, ...
    'DisplayName', 'Experiment (C_L / C_{D,i})');
xlabel('\alpha (°)');
ylabel('L/D = C_L / C_{D,i}');
title('Lift-to-Induced-Drag Ratio versus Angle of Attack');
xlim([0 15]);
legend('Location', 'northeast');
end

function plotOptimizedWing(x0, x_opt1, x_opt2, eq, x0_matched)
if nargin < 4
    eq = x_opt2;
    x_opt2 = [];
end
if nargin < 5
    x0_matched = [];
end

figure('Name', 'Wing Optimization Planform & Aerodynamics', 'Position', [100, 100, 1000, 600]);
theme("light");
theta = (1:15)' * (pi / (2*15));
eta = cos(theta); % 2y/b

% Evaluate baseline and opt1
[CDi0, CL0, aeff0] = eq.computeLoss(x0, 15);
[CDi1, CL1, aeff1] = eq.computeLoss(x_opt1, 15);

b0 = x0(1); c0 = x0(2); lam0 = x0(3);
b1 = x_opt1(1); c1 = x_opt1(2); lam1 = x_opt1(3);
c_dist0 = c0 * (1 - (1 - lam0)*eta);
c_dist1 = c1 * (1 - (1 - lam1)*eta);
y0 = (b0/2) * eta;
y1 = (b1/2) * eta;

% 1. Planform half-span geometry
subplot(2, 1, 1); hold on; grid on;
plot(y0,  c_dist0/2, 'k--', y0, -c_dist0/2, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Baseline Rectangular (AR=4.0)');
plot(y1,  c_dist1/2, 'b-',  y1, -c_dist1/2, 'b-',  'LineWidth', 1.8, ...
    'DisplayName', sprintf('Opt 1: Original Constraints (AR=%.1f, \\lambda=%.2f)', b1^2/(0.5*c1*(1+lam1)*b1), lam1));

if ~isempty(x_opt2)
    [CDi2, CL2, aeff2] = eq.computeLoss(x_opt2, 15);
    b2 = x_opt2(1); c2 = x_opt2(2); lam2 = x_opt2(3);
    c_dist2 = c2 * (1 - (1 - lam2)*eta);
    y2 = (b2/2) * eta;
    S2 = 0.5 * c2 * (1 + lam2) * b2;
    plot(y2,  c_dist2/2, 'm-',  y2, -c_dist2/2, 'm-',  'LineWidth', 1.8, ...
        'DisplayName', sprintf('Opt 2: Enhanced Constraints (S=%.3fm^2, \\lambda=%.2f, Twist=%.1f°)', S2, lam2, rad2deg(x_opt2(4))));
end
xlabel('Spanwise coordinate y [m]');
ylabel('Chord extent [m]');
title('Half-Span Wing Planform Comparison');
axis equal;
legend('Location', 'northeast');

% 2. Effective Angle of Attack Distribution
subplot(2, 1, 2); hold on; grid on;
plot(eta, aeff0, 'k--', 'LineWidth', 1.2, 'DisplayName', sprintf('Baseline \\alpha_{eff} (C_L=%.3f, C_{Di}=%.4f)', CL0, CDi0));

if ~isempty(x0_matched)
    [CDi_bm, CL_bm, aeff_bm] = eq.computeLoss(x0_matched, 15);
    plot(eta, aeff_bm, 'k-o', 'LineWidth', 1.4, 'DisplayName', sprintf('Baseline @ matched C_L (C_L=%.3f, C_{Di}=%.4f)', CL_bm, CDi_bm));
end

plot(eta, aeff1, 'b-s',  'LineWidth', 1.5, 'DisplayName', sprintf('Opt 1 \\alpha_{eff} (C_L=%.3f, C_{Di}=%.4f)', CL1, CDi1));

if ~isempty(x_opt2)
    plot(eta, aeff2, 'm-^',  'LineWidth', 1.8, 'DisplayName', sprintf('Opt 2 \\alpha_{eff} (C_L=%.3f, C_{Di}=%.4f)', CL2, CDi2));
end

yline(14, 'r-.', 'Stall Limit (14°)', 'LineWidth', 1.5);
xlabel('Normalized Semi-Span \eta = 2y/b');
ylabel('\alpha_{eff} [deg]');
title('Effective Angle of Attack Distribution (Stall Margin)');
ylim([0 16]);
legend('Location', 'northwest');
end

function plotWing3D(x0, x_opt1, x_opt2)
if nargin >= 3 && ~isempty(x_opt2)
    n_plots = 3;
    fig_w = 1400;
else
    n_plots = 2;
    fig_w = 1000;
end

figure('Name', '3D Wing Geometry Rendering Comparison', 'Position', [50, 100, fig_w, 480]);
theme("light");

[X0, Y0, Z0] = generateWingMesh(x0);
[X1, Y1, Z1] = generateWingMesh(x_opt1);

% 1. Baseline Wing
subplot(1, n_plots, 1);
surf(X0, Y0, Z0, 'FaceColor', [0.75, 0.78, 0.82], 'EdgeColor', [0.35, 0.4, 0.45], ...
    'EdgeAlpha', 0.25, 'FaceAlpha', 0.95);
axis equal; grid on; box on; view(-45, 25);
camlight('headlight'); lighting gouraud;
xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');
title(sprintf('Baseline Rectangular\nb=%.2fm, c=%.2fm, AR=4.0\nUntwisted', x0(1), x0(2)), 'FontSize', 10);
zlim([-0.1 0.1]);

% 2. Opt 1: Original Constraints (High AR)
subplot(1, n_plots, 2);
surf(X1, Y1, Z1, Z1, 'EdgeColor', [0.15, 0.25, 0.45], ...
    'EdgeAlpha', 0.25, 'FaceAlpha', 0.95);
colormap(gca, 'parula');
axis equal; grid on; box on; view(-45, 25);
camlight('headlight'); lighting gouraud;
xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');
S1 = 0.5 * x_opt1(2) * (1 + x_opt1(3)) * x_opt1(1);
AR1 = x_opt1(1)^2 / S1;
title(sprintf('Opt 1: Original (High AR)\nb=%.2fm, AR=%.1f\nc_{root}=%.3fm, \\lambda=%.2f', ...
    x_opt1(1), AR1, x_opt1(2), x_opt1(3)), 'FontSize', 10);
zlim([-0.1 0.1]);

% 3. Opt 2: Enhanced Constraints (Fixed Area & Root-First Stall)
if n_plots == 3
    [X2, Y2, Z2] = generateWingMesh(x_opt2);
    subplot(1, 3, 3);
    surf(X2, Y2, Z2, Z2, 'EdgeColor', [0.3, 0.15, 0.4], ...
        'EdgeAlpha', 0.25, 'FaceAlpha', 0.95);
    colormap(gca, 'spring');
    axis equal; grid on; box on; view(-45, 25);
    camlight('headlight'); lighting gouraud;
    xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');
    S2 = 0.5 * x_opt2(2) * (1 + x_opt2(3)) * x_opt2(1);
    AR2 = x_opt2(1)^2 / S2;
    title(sprintf('Opt 2: Enhanced Constraints\nFixed S=0.09m^2, AR=%.1f\n\\lambda=%.2f, Twist=%.1f° (Washout)', ...
        AR2, x_opt2(3), rad2deg(x_opt2(4))), 'FontSize', 10);
    zlim([-0.1 0.1]);
end
end

function [X, Y, Z] = generateWingMesh(x_params)
b        = x_params(1);
c_root   = x_params(2);
lambda   = x_params(3);
delta_tw = x_params(4);
alpha_rt = x_params(5);

% NACA 0018 coordinates
t_naca = 0.18;
beta = linspace(0, pi, 40);
xc_half = 0.5 * (1 - cos(beta)); % 0 to 1 with cosine spacing

yt = 5 * t_naca * (0.2969*sqrt(xc_half) - 0.1260*xc_half ...
    - 0.3516*(xc_half.^2) + 0.2843*(xc_half.^3) - 0.1036*(xc_half.^4));

xc = [fliplr(xc_half), xc_half(2:end)];
zc = [-fliplr(yt), yt(2:end)];
n_chord = length(xc);

% Spanwise stations across full span [-b/2 to +b/2]
n_span = 51;
y_stations = linspace(-b/2, b/2, n_span);

X = zeros(n_chord, n_span);
Y = zeros(n_chord, n_span);
Z = zeros(n_chord, n_span);

for j = 1:n_span
    y_val = y_stations(j);
    eta = 2 * abs(y_val) / b; % 0 at root, 1 at tip
    
    local_chord = c_root * (1 - (1 - lambda) * eta);
    local_alpha = alpha_rt + delta_tw * eta;
    
    % Keep quarter-chord line straight (unswept aerodynamic axis)
    x_le = 0.25 * (c_root - local_chord);
    x_raw = x_le + xc * local_chord;
    z_raw = zc * local_chord;
    
    % Rotate around local quarter-chord
    x_qc = x_le + 0.25 * local_chord;
    
    X(:, j) = x_qc + (x_raw - x_qc)*cos(local_alpha) + z_raw*sin(local_alpha);
    Y(:, j) = y_val;
    Z(:, j) = -(x_raw - x_qc)*sin(local_alpha) + z_raw*cos(local_alpha);
end
end
