function eq = equations()

    eq.cl2D = @(alpha) 2*pi .* deg2rad(alpha);
    
    eq.inducedAngle = @(alpha, CL) alpha - rad2deg(CL ./ (2*pi));
    
    eq.downwash = @(alpha_i, U) U .* deg2rad(alpha_i);

    eq.cdi = @(CL, alpha_i) CL .* deg2rad(alpha_i);

    eq.dw = @(dgamma, y, y0, h) -(dgamma ./ (4*pi)) .* ( ...
        1 ./ (y - y0) - ...
        (y - y0) ./ ((y - y0).^2 + (2*h).^2));

    eq.liftingLineGE = @solveLiftingLineGE;

    eq.liftingLineLLT_GE = @ solveCoupledLLT_GE;

    eq.lumpedVortex2D = @solveLumpedVortex2D;

    eq.prandtlCoeff = @solvePrandtlCoeff;

    eq.computeLoss   = @computeLoss;

    eq.wingConstraints = @wingConstraints;

    eq.penalizedLoss = @penalizedObjective;

    eq.penalizedLossFixedArea = @penalizedObjectiveFixedArea;

end

function [CL, a3D, A_unit, theta] = solveLiftingLineGE(alpha_deg, AR, h, c, N)
    % Solves Prandtl's lifting-line equation with image trailing vortices
    % Inputs:
    %   alpha_deg : angle of attack vector [deg]
    %   AR        : effective aspect ratio (b / c for rectangular wing)
    %   h         : ground clearance [m]
    %   c         : chord length [m]
    %   N         : number of odd Fourier terms / collocation points (e.g. 15)

    if nargin < 5, N = 15; end

    b = AR * c;
    a_inf = 2 * pi;                         % 2D thin-airfoil lift slope
    n = 1:2:(2*N - 1);                      % Odd harmonics (symmetric wing)

    % Collocation points on half-span: theta in (0, pi/2]
    theta = (1:N)' * (pi / (2*N));          % N x 1

    % Midpoint quadrature grid for smooth image integral over [0, pi]
    M_quad = 200;
    dtheta = pi / M_quad;
    theta_q = ((1:M_quad) - 0.5) * dtheta;  % 1 x M_quad

    % Image kernel K(j, m) and cosine basis C(m, k)
    diff_cos = cos(theta_q) - cos(theta);   % N x M_quad (implicit expansion)
    K = diff_cos ./ (diff_cos.^2 + (4*h / b)^2);
    C = cos(theta_q' * n);                  % M_quad x N

    % Image integral matrix I(j, k)
    I_img = (dtheta / pi) * (K * C);        % N x N

    % Assemble linear system M * A = 1 (for unit alpha = 1 rad)
    sin_nt = sin(theta * n);                % N x N
    M_mat = (4*b / (a_inf * c)) .* sin_nt ...
          + (sin_nt ./ sin(theta) - I_img) .* n;

    % Solve for Fourier coefficients per radian of alpha
    A_unit = M_mat \ ones(N, 1);

    % 3D lift slope and lift coefficient
    a3D = pi * AR * A_unit(1);
    CL = a3D .* deg2rad(alpha_deg);
end

function CL = solveLumpedVortex2D(alpha_deg, h, c)
    % 2D flat plate in ground effect via lumped vortex (Katz & Plotkin Sec. 5.5)
    a = deg2rad(alpha_deg);
    gamma_hat = pi .* sin(a) .* ...
        (1 - (c ./ (2*h)) .* sin(a) + (c.^2 ./ (16*h.^2))) ./ ...
        (1 - (c ./ (4*h)) .* sin(a));       % Gamma / (Q_inf * c)
    CL = 2 .* gamma_hat .* (1 - (c ./ (4*pi*h)) .* gamma_hat);
end

function CL = solveCoupledLLT_GE(alpha_deg, AR, h, c, N)
    % Coupled 3D Prandtl Lifting-Line + 2D Lumped-Vortex Ground Effect (Newton solver)
    if nargin < 5, N = 15; end

    b = AR * c;
    beta = c / h;
    n = 1:2:(2*N - 1);
    theta = (1:N)' * (pi / (2*N));

    % Precompute downwash matrix W_mat (alpha_i = W_mat * A)
    M_quad = 200;
    dtheta = pi / M_quad;
    theta_q = ((1:M_quad) - 0.5) * dtheta;

    diff_cos = cos(theta_q) - cos(theta);
    K = diff_cos ./ (diff_cos.^2 + (4*h / b)^2);
    I_img = (dtheta / pi) * (K * cos(theta_q' * n));

    sin_nt = sin(theta * n);
    W_mat  = (sin_nt ./ sin(theta) - I_img) .* n;
    M_lin  = (2*AR / pi) .* sin_nt + W_mat;

    % Half-span quadrature grid [0, pi/2] for CL integration
    dth_h = (pi/2) / 100;
    th_h  = ((1:100) - 0.5)' * dth_h;
    sin_nt_h = sin(th_h * n);

    CL = zeros(size(alpha_deg));

    for idx = 1:numel(alpha_deg)
        a_rad = deg2rad(alpha_deg(idx));

        % Initial guess from linear 3D LLT + GE
        A = M_lin \ (a_rad * ones(N, 1));

        % Newton-Raphson iterations
        for iter = 1:20
            alpha_eff = a_rad - W_mat * A;
            s = sin(alpha_eff);
            u = cos(alpha_eff);

            % 2D lumped-vortex circulation and its derivative w.r.t. alpha_eff
            num  = (1 + beta^2/16) .* s - (beta/2) .* s.^2;
            den  = 1 - (beta/4) .* s;
            dnum = (1 + beta^2/16) - beta .* s;
            dden = -beta/4;

            gamma_2D  = pi .* (num ./ den);
            dgamma_da = pi .* ((dnum .* den - num .* dden) ./ (den.^2)) .* u;

            % Residual and Jacobian
            R = 2*AR * (sin_nt * A) - gamma_2D;
            J = 2*AR * sin_nt + (dgamma_da .* W_mat);

            dA = -J \ R;
            A  = A + dA;

            if norm(dA) < 1e-10
                break;
            end
        end

        % Integrate nonlinear sectional lift (Eq. 5.107) over half-span
        gamma_hat_h = 2 * AR * (sin_nt_h * A);
        CL(idx) = 2 * sum(gamma_hat_h .* (1 - (beta/(4*pi)) .* gamma_hat_h) ...
                          .* sin(th_h)) * dth_h;
    end
end

function [CDi, CL, alpha_eff] = computeLoss(x, N)
    if nargin < 2, N = 15; end
    
    % Unpack design variables
    b        = x(1);
    c_root   = x(2);
    lambda   = x(3);
    delta_tw = x(4);
    alpha_rt = x(5);
    
    % Geometry
    AR = 2 * b / (c_root * (1 + lambda));
    a_inf = 2 * pi;
    
    n = 1:2:(2*N - 1);                      % 1 x N
    theta = (1:N)' * (pi / (2*N));          % N x 1
    
    c_dist = c_root * (1 - (1 - lambda) * cos(theta)); % N x 1
    alpha_dist = alpha_rt + delta_tw * cos(theta);     % N x 1
    
    % Downwash matrix: W = (sin(n*theta) / sin(theta)) .* n
    sin_nt = sin(theta * n);                % N x N
    W_mat = (sin_nt ./ sin(theta)) .* n;
    
    % Matrix M
    M = (4*b ./ (a_inf * c_dist)) .* sin_nt + W_mat;
    
    % Solve Fourier coefficients
    A = M \ alpha_dist;                     % N x 1
    
    % Outputs
    CL  = pi * AR * A(1);
    CDi = pi * AR * sum(n' .* (A.^2));
    
    % Effective angle of attack across span [deg]
    alpha_i = W_mat * A;                       % downwash angle [rad]
    alpha_eff = rad2deg(alpha_dist - alpha_i); % effective AoA [deg]
end

function A = solvePrandtlCoeff(mu, alpha_net, theta, n_modes)
% Solves for Fourier coefficients [A1, A3, A5, A7, ...] using Prandtl's integral formula
% Inputs:
%   mu        : Dimensionless chord mu(theta) = c(theta)*a_inf / (4*b) (vector or function handle)
%   alpha_net : Net geometric incidence [rad] (alpha(theta) - alpha_0) (vector or scalar)
%   theta     : Collocation angles on half-span [0, pi/2] (vector)
%   n_modes   : Odd harmonic numbers (default: [1, 3, 5, 7])

if nargin < 4, n_modes = [1, 3, 5, 7]; end

    % Ensure column vectors
    theta = theta(:);
    if isa(mu, 'function_handle')
        mu = mu(theta);
    end
    mu = mu(:);
    
    if isscalar(alpha_net)
        alpha_net = alpha_net * ones(size(theta));
    else
        alpha_net = alpha_net(:);
    end
    
    % Left-hand side: mu(theta) * (alpha - alpha0) * sin(theta)
    b_vec = mu .* alpha_net .* sin(theta);
    
    % Right-hand side matrix: sin(n*theta) * (sin(theta) + n*mu(theta))
    M_mat = zeros(length(theta), length(n_modes));
    for k = 1:length(n_modes)
        n = n_modes(k);
        M_mat(:, k) = sin(n * theta) .* (sin(theta) + n * mu);
    end
    
    % Linear least-squares solve: M_mat * A = b_vec
    A = M_mat \ b_vec;

end

function [c_ineq, c_eq] = wingConstraints(x, initial_C_L, N)
    if nargin < 2 || isempty(initial_C_L), initial_C_L = 0.582; end
    if nargin < 3 || isempty(N), N = 15; end

    % Unpack design variables
    b      = x(1);
    c_root = x(2);
    lambda = x(3);

    % Forward solver
    [~, CL, alpha_eff] = computeLoss(x, N);

    % 1. Target lift constraint (+10% of initial C_L)
    CL_target = 1.1 * initial_C_L;
    c_eq = CL - CL_target;

    % 2. Inequality constraints [c_ineq <= 0]
    S = 0.5 * c_root * (1 + lambda) * b;    % Planform area
    c_tip = lambda * c_root;                 % Tip chord

    c_ineq = [
        S - 0.18;                           % Area <= 0.18 m^2
        0.05 - c_tip;                       % Tip chord >= 0.05 m
        max(alpha_eff) - 14.0               % Effective AoA <= 14 deg (anti-stall)
    ];
end

function cost = penalizedObjective(x, initial_C_L, N)
    if nargin < 2 || isempty(initial_C_L), initial_C_L = 0.582; end
    if nargin < 3 || isempty(N), N = 15; end

    b        = x(1);
    c_root   = x(2);
    lambda   = x(3);
    delta_tw = x(4);
    alpha_rt = x(5);

    % Guard against unphysical negative/zero dimensions
    if b <= 0.05 || c_root <= 0.01 || lambda <= 0.01
        cost = 1e6;
        return;
    end

    [CDi, ~, ~] = computeLoss(x, N);
    [c_ineq, c_eq] = wingConstraints(x, initial_C_L, N);

    % Penalty weights
    w_eq   = 500.0;
    w_ineq = 5000.0;
    w_bnd  = 5000.0;

    pen_eq = w_eq * (c_eq^2);
    pen_ineq = w_ineq * sum(max(0, c_ineq).^2);

    % Box bounds penalties
    pen_bounds = 0;
    pen_bounds = pen_bounds + w_bnd * (max(0, b - 0.60)^2 + max(0, 0.20 - b)^2);
    pen_bounds = pen_bounds + w_bnd * (max(0, c_root - 0.50)^2 + max(0, 0.05 - c_root)^2);
    pen_bounds = pen_bounds + w_bnd * (max(0, lambda - 1.00)^2 + max(0, 0.10 - lambda)^2);
    pen_bounds = pen_bounds + w_bnd * (max(0, delta_tw - deg2rad(5))^2 + max(0, deg2rad(-10) - delta_tw)^2);
    pen_bounds = pen_bounds + w_bnd * (max(0, alpha_rt - deg2rad(14))^2 + max(0, -alpha_rt)^2);

    cost = CDi + pen_eq + pen_ineq + pen_bounds;
end

function cost = penalizedObjectiveFixedArea(p, initial_C_L, N, S_target)
    if nargin < 2 || isempty(initial_C_L), initial_C_L = 0.582; end
    if nargin < 3 || isempty(N), N = 15; end
    if nargin < 4 || isempty(S_target), S_target = 0.09; end

    lambda   = p(1);
    delta_tw = p(2);
    alpha_rt = p(3);

    % Fixed geometry: b = 0.60 m, area = S_target
    b = 0.60;
    
    if lambda <= 0.05 || lambda > 1.2
        cost = 1e6;
        return;
    end

    c_root = 2 * S_target / (b * (1 + lambda));
    c_tip = lambda * c_root;

    x = [b, c_root, lambda, delta_tw, alpha_rt];
    [CDi, CL, alpha_eff] = computeLoss(x, N);

    CL_target = 1.1 * initial_C_L;

    % Weights
    w_eq = 2000.0;
    w_ineq = 5000.0;

    pen = 0;
    % Equality: Target lift
    pen = pen + w_eq * (CL - CL_target)^2;

    % Inequality 1: Tip chord >= 0.05 m
    if c_tip < 0.05
        pen = pen + w_ineq * (0.05 - c_tip)^2;
    end

    % Inequality 2: Max stall limit <= 14 deg
    if max(alpha_eff) > 14.0
        pen = pen + w_ineq * (max(alpha_eff) - 14.0)^2;
    end

    % Inequality 3: Root-first stall margin (Washout >= 2 deg, i.e., delta_tw <= -2 deg)
    tw_deg = rad2deg(delta_tw);
    if tw_deg > -2.0
        pen = pen + w_ineq * (tw_deg - (-2.0))^2;
    end

    % Taper bounds [0.20, 1.00]
    if lambda > 1.00
        pen = pen + w_ineq * (lambda - 1.00)^2;
    elseif lambda < 0.20
        pen = pen + w_ineq * (0.20 - lambda)^2;
    end

    % Alpha_root bounds [0, 14 deg]
    if alpha_rt < 0
        pen = pen + w_ineq * (-alpha_rt)^2;
    elseif alpha_rt > deg2rad(14)
        pen = pen + w_ineq * (alpha_rt - deg2rad(14))^2;
    end

    cost = CDi + pen;
end
