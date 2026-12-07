function eq = equations()
    % EQUATIONS Return function handles for aerodynamic models and objectives.
    % eq = equations() provides cl2D, inducedAngle, downwash, cdi, dw,
    % liftingLineGE, lumpedVortex2D, coupledLLT_GE, prandtlCoeff,
    % computeLoss, wingConstraints, penalizedLoss, and penalizedLossFixedArea.
    % cl2D and inducedAngle use degrees; downwash uses matching velocity
    % units. dw takes a circulation increment and spanwise coordinates
    % and height in consistent units; its kernel is singular at y = y0.

    eq.cl2D                   = @(alpha) 2*pi .* deg2rad(alpha);
    eq.inducedAngle           = @(alpha, CL) ...
                                alpha - rad2deg(CL ./ (2*pi));
    eq.downwash               = @(alpha_i, U) U .* deg2rad(alpha_i);
    eq.cdi                    = @(CL, alpha_i) ...
                                CL .* deg2rad(alpha_i);
    eq.dw                     = @(dgamma, y, y0, h) ...
                                -(dgamma ./ (4*pi)) .* ( ...
                                    1 ./ (y - y0) - ...
                                    (y - y0) ./ ((y - y0).^2 + (2*h).^2));

    eq.liftingLineGE          = @solveLiftingLineGE;
    eq.lumpedVortex2D         = @solveLumpedVortex2D;
    eq.coupledLLT_GE          = @solveCoupledLLT_GE;
    eq.prandtlCoeff           = @solvePrandtlCoeff;
    eq.computeLoss            = @computeLoss;
    eq.wingConstraints        = @wingConstraints;
    eq.penalizedLoss          = @penalizedObjective;
    eq.penalizedLossFixedArea = @penalizedObjectiveFixedArea;
end


function [CL, a3D, A_unit, theta, dist] = solveLiftingLineGE( ...
        alpha_deg, AR, h, c, N, U_inf)
    % SOLVELIFTINGLINEGE Solve linear lifting-line equations in ground effect.
    % [CL, a3D, A_unit, theta, dist] = solveLiftingLineGE(alpha_deg, AR, h, c, N, U_inf)
    % takes incidence in degrees, aspect ratio, height and chord in metres,
    % odd Fourier mode count N (default 15), and speed U_inf in m/s
    % (default 1). Returns lift coefficients CL, 3D lift slope a3D (1/rad),
    % unit-alpha Fourier modes A_unit, half-span angles theta, and optional
    % spanwise distribution struct dist for the last entry of alpha_deg.

    if (nargin < 5) || isempty(N)
        N = 15;
    end
    if (nargin < 6) || isempty(U_inf)
        U_inf = 1.0;
    end

    n_quad = 200;
    a_inf  = 2 * pi;

    b     = AR * c;
    n     = 1:2:(2*N - 1);
    theta = (1:N)' * (pi / (2*N));

    % Quadrature for ground-effect image vortex influence
    dtheta   = pi / n_quad;
    theta_q  = ((1:n_quad) - 0.5) * dtheta;
    diff_cos = cos(theta_q) - cos(theta);
    K        = diff_cos ./ (diff_cos.^2 + (4*h / b)^2);
    I_img    = (dtheta / pi) * (K * cos(theta_q' * n));

    sin_nt = sin(theta * n);
    W_mat  = (sin_nt ./ sin(theta) - I_img) .* n;
    M_mat  = (4*b / (a_inf * c)) .* sin_nt + W_mat;

    A_unit = M_mat \ ones(N, 1);

    a3D = pi * AR * A_unit(1);
    CL  = a3D .* deg2rad(alpha_deg);

    if (nargout > 4) && ~isempty(alpha_deg)
        a_rad         = deg2rad(alpha_deg(end));
        A             = A_unit * a_rad;
        y_half        = (b / 2) * cos(theta);
        Gamma_half    = 2 * b * U_inf * (sin_nt * A);
        alpha_eff_deg = rad2deg(a_rad - W_mat * A);

        dist.y         = [-b/2; -y_half; flipud(y_half(1:end-1)); b/2];
        dist.Gamma     = [0; Gamma_half; flipud(Gamma_half(1:end-1)); 0];
        dist.alpha_eff = [0; alpha_eff_deg; ...
                          flipud(alpha_eff_deg(1:end-1)); 0];
    end
end


function CL = solveLumpedVortex2D(alpha_deg, h, c)
    % SOLVELUMPEDVORTEX2D Evaluate 2D flat plate in ground effect (Katz & Plotkin).
    % CL = solveLumpedVortex2D(alpha_deg, h, c) takes incidence in degrees
    % and height h and chord c in metres.

    a         = deg2rad(alpha_deg);
    beta      = c ./ h;
    gamma_hat = pi .* sin(a) .* ...
        (1 - (beta ./ 2) .* sin(a) + (beta.^2 ./ 16)) ./ ...
        (1 - (beta ./ 4) .* sin(a));
    CL        = 2 .* gamma_hat .* (1 - (beta ./ (4*pi)) .* gamma_hat);
end


function [CL, dist] = solveCoupledLLT_GE(alpha_deg, AR, h, c, U_inf, N)
    % SOLVECOUPLEDLLT_GE Couple lifting-line and ground-effect models.
    % [CL, dist] = solveCoupledLLT_GE(alpha_deg, AR, h, c, U_inf, N)
    % takes incidence in degrees, aspect ratio, height and chord in
    % metres, speed in m/s, and the number of odd Fourier modes.
    % U_inf defaults to 1 and N to 15. CL matches alpha_deg size.
    % dist describes the last angle: y [m], Gamma [m^2/s], and
    % alpha_eff [deg], with tip entries padded to zero.

    if (nargin < 5) || isempty(U_inf)
        U_inf = 1.0;
    end
    if (nargin < 6) || isempty(N)
        N = 15;
    end

    n_quad   = 200;
    n_int    = 100;
    max_iter = 20;
    tol      = 1e-10;

    b     = AR * c;
    beta  = c / h;
    n     = 1:2:(2*N - 1);
    theta = (1:N)' * (pi / (2*N));

    % Quadrature for ground-effect image vortex influence
    dtheta   = pi / n_quad;
    theta_q  = ((1:n_quad) - 0.5) * dtheta;
    diff_cos = cos(theta_q) - cos(theta);
    K        = diff_cos ./ (diff_cos.^2 + (4*h / b)^2);
    I_img    = (dtheta / pi) * (K * cos(theta_q' * n));

    sin_nt = sin(theta * n);
    W_mat  = (sin_nt ./ sin(theta) - I_img) .* n;
    M_lin  = (2*AR / pi) .* sin_nt + W_mat;

    dth_h    = (pi / 2) / n_int;
    th_h     = ((1:n_int) - 0.5)' * dth_h;
    sin_nt_h = sin(th_h * n);

    CL = zeros(size(alpha_deg));

    for idx = 1:numel(alpha_deg)
        a_rad = deg2rad(alpha_deg(idx));
        A     = M_lin \ (a_rad * ones(N, 1));

        % Nonlinear Newton-Raphson solver for coupled 2D section lift
        for iter = 1:max_iter
            alpha_eff = a_rad - W_mat * A;
            s         = sin(alpha_eff);
            u         = cos(alpha_eff);

            num  = (1 + beta^2/16) .* s - (beta/2) .* s.^2;
            den  = 1 - (beta/4) .* s;
            dnum = (1 + beta^2/16) - beta .* s;
            dden = -beta / 4;

            gamma_2D  = pi .* (num ./ den);
            dgamma_da = pi .* ((dnum.*den - num.*dden) ./ (den.^2)) .* u;

            R = 2*AR * (sin_nt * A) - gamma_2D;
            J = 2*AR * sin_nt + (dgamma_da .* W_mat);

            dA = -J \ R;
            A  = A + dA;

            if norm(dA) < tol
                break;
            end
        end

        gamma_hat_h = 2 * AR * (sin_nt_h * A);
        integrand   = gamma_hat_h .* (1 - (beta/(4*pi)) .* gamma_hat_h);
        CL(idx)     = 2 * sum(integrand .* sin(th_h)) * dth_h;
    end

    if nargout > 1
        y_half        = (b / 2) * cos(theta);
        Gamma_half    = 2 * b * U_inf * (sin_nt * A);
        alpha_eff_deg = rad2deg(a_rad - W_mat * A);

        dist.y         = [-b/2; -y_half; flipud(y_half(1:end-1)); b/2];
        dist.Gamma     = [0; Gamma_half; flipud(Gamma_half(1:end-1)); 0];
        dist.alpha_eff = [0; alpha_eff_deg; ...
                          flipud(alpha_eff_deg(1:end-1)); 0];
    end
end


function [CDi, CL, alpha_eff, dist] = computeLoss(x, N, U_inf)
    % COMPUTELOSS Evaluate induced drag, lift, and effective incidence.
    % [CDi, CL, alpha_eff, dist] = computeLoss(x, N, U_inf) uses
    % x = [span, rootChord, taperRatio, tipTwist, rootIncidence],
    % with lengths in metres, angles in radians, N (default 15), and
    % speed U_inf in m/s (default 1). CDi and CL are scalar coefficients;
    % alpha_eff is an N-element column in degrees from tip to root.
    % Optional dist contains full-span y, Gamma, alpha_eff, and geometry.

    if (nargin < 2) || isempty(N)
        N = 15;
    end
    if (nargin < 3) || isempty(U_inf)
        U_inf = 1.0;
    end

    b        = x(1);
    c_root   = x(2);
    lambda   = x(3);
    delta_tw = x(4);
    alpha_rt = x(5);

    AR    = 2 * b / (c_root * (1 + lambda));
    a_inf = 2 * pi;

    n     = 1:2:(2*N - 1);
    theta = (1:N)' * (pi / (2*N));

    c_dist     = c_root * (1 - (1 - lambda)*cos(theta));
    alpha_dist = alpha_rt + delta_tw*cos(theta);

    sin_nt = sin(theta * n);
    W_mat  = (sin_nt ./ sin(theta)) .* n;
    M      = (4*b ./ (a_inf * c_dist)) .* sin_nt + W_mat;

    A = M \ alpha_dist;

    CL  = pi * AR * A(1);
    CDi = pi * AR * sum(n' .* (A.^2));

    alpha_i   = W_mat * A;
    alpha_eff = rad2deg(alpha_dist - alpha_i);

    if nargout > 3
        y_half     = (b / 2) * cos(theta);
        Gamma_half = 2 * b * U_inf * (sin_nt * A);
        alpha_g    = rad2deg(alpha_dist);

        dist.y          = [-b/2; -y_half; flipud(y_half(1:end-1)); b/2];
        dist.Gamma      = [0; Gamma_half; flipud(Gamma_half(1:end-1)); 0];
        dist.y_int      = [-y_half; flipud(y_half(1:end-1))];
        dist.alpha_eff  = [alpha_eff; flipud(alpha_eff(1:end-1))];
        dist.alpha_geom = [alpha_g; flipud(alpha_g(1:end-1))];
        dist.CL         = CL;
    end
end


function A = solvePrandtlCoeff(mu, alpha_net, theta, n_modes)
    % SOLVEPRANDTLCOEFF Solve the Fourier lifting-line system.
    % A = solvePrandtlCoeff(mu, alpha_net, theta, n_modes) accepts
    % dimensionless mu = chord*a_inf/(4*span) as a scalar, vector, or
    % function of theta. alpha_net is scalar or vector incidence in radians.
    % theta contains half-span collocation angles in radians.
    % n_modes defaults to [1, 3, 5, 7]; A contains the fitted coefficients.

    if (nargin < 4) || isempty(n_modes)
        n_modes = [1, 3, 5, 7];
    end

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

    b_vec = mu .* alpha_net .* sin(theta);

    M_mat = zeros(length(theta), length(n_modes));
    for k = 1:length(n_modes)
        n           = n_modes(k);
        M_mat(:, k) = sin(n * theta) .* (sin(theta) + n * mu);
    end

    A = M_mat \ b_vec;
end


function [c_ineq, c_eq] = wingConstraints(x, initial_C_L, N)
    % WINGCONSTRAINTS Return wing-design inequality and equality errors.
    % [c_ineq, c_eq] = wingConstraints(x, initial_C_L, N) uses the
    % design vector and units of computeLoss. Defaults are
    % initial_C_L = 0.582 and N = 15. Feasibility requires c_ineq <= 0
    % and c_eq = 0.

    if (nargin < 2) || isempty(initial_C_L)
        initial_C_L = 0.582;
    end
    if (nargin < 3) || isempty(N)
        N = 15;
    end

    S_max         = 0.18;
    c_tip_min     = 0.05;
    alpha_max_deg = 14.0;
    lift_gain     = 1.1;

    b      = x(1);
    c_root = x(2);
    lambda = x(3);

    [~, CL, alpha_eff] = computeLoss(x, N);

    CL_target = lift_gain * initial_C_L;
    c_eq      = CL - CL_target;

    S      = 0.5 * c_root * (1 + lambda) * b;
    c_tip  = lambda * c_root;
    c_ineq = [
        S - S_max;
        c_tip_min - c_tip;
        max(alpha_eff) - alpha_max_deg
    ];
end


function cost = penalizedObjective(x, initial_C_L, N)
    % PENALIZEDOBJECTIVE Add constraint penalties to induced drag.
    % cost = penalizedObjective(x, initial_C_L, N) uses the design
    % vector and units of computeLoss, wingConstraints, and box-bound
    % penalties. initial_C_L defaults to 0.582 and N to 15.

    if (nargin < 2) || isempty(initial_C_L)
        initial_C_L = 0.582;
    end
    if (nargin < 3) || isempty(N)
        N = 15;
    end

    b        = x(1);
    c_root   = x(2);
    lambda   = x(3);
    delta_tw = x(4);
    alpha_rt = x(5);

    if (b <= 0.05) || (c_root <= 0.01) || (lambda <= 0.01)
        cost = 1e6;
        return;
    end

    % Box bounds and penalty weights
    b_bounds     = [0.20, 0.60];
    c_bounds     = [0.05, 0.50];
    lam_bounds   = [0.10, 1.00];
    twist_bounds = [deg2rad(-10), deg2rad(5)];
    alpha_bounds = [0.0, deg2rad(14)];

    w_eq   = 500.0;
    w_ineq = 5000.0;
    w_bnd  = 5000.0;

    [CDi, ~, ~]    = computeLoss(x, N);
    [c_ineq, c_eq] = wingConstraints(x, initial_C_L, N);

    pen_eq   = w_eq * (c_eq^2);
    pen_ineq = w_ineq * sum(max(0, c_ineq).^2);

    pen_bnd = w_bnd * ( ...
        boxPenalty(b, b_bounds) + ...
        boxPenalty(c_root, c_bounds) + ...
        boxPenalty(lambda, lam_bounds) + ...
        boxPenalty(delta_tw, twist_bounds) + ...
        boxPenalty(alpha_rt, alpha_bounds));

    cost = CDi + pen_eq + pen_ineq + pen_bnd;
end


function cost = penalizedObjectiveFixedArea(p, initial_C_L, N, S_target, washout_min_deg)
    % PENALIZEDOBJECTIVEFIXEDAREA Evaluate fixed-area wing objective.
    % p = [taperRatio, tipTwist, rootIncidence] with angles in radians.
    % washout_min_deg is the minimum root minus tip incidence in degrees.
    % Span is fixed at 0.60 m; S_target is area in m^2. Defaults are
    % initial_C_L = 0.582, N = 15, and S_target = 0.09.

    if (nargin < 2) || isempty(initial_C_L)
        initial_C_L = 0.582;
    end
    if (nargin < 3) || isempty(N)
        N = 15;
    end
    if (nargin < 4) || isempty(S_target)
        S_target = 0.09;
    end
    if (nargin < 5) || isempty(washout_min_deg)
        washout_min_deg = 2.0;
    end

    lambda   = p(1);
    delta_tw = p(2);
    alpha_rt = p(3);

    b_fixed = 0.60;

    if (lambda <= 0.05) || (lambda > 1.2)
        cost = 1e6;
        return;
    end

    c_root = 2 * S_target / (b_fixed * (1 + lambda));
    c_tip  = lambda * c_root;

    x = [b_fixed, c_root, lambda, delta_tw, alpha_rt];
    [CDi, CL, alpha_eff] = computeLoss(x, N);

    CL_target     = 1.1 * initial_C_L;
    c_tip_min     = 0.05;
    alpha_max_deg = 14.0;

    w_eq   = 2000.0;
    w_ineq = 5000.0;

    pen = w_eq * (CL - CL_target)^2;

    if c_tip < c_tip_min
        pen = pen + w_ineq * (c_tip_min - c_tip)^2;
    end
    if max(alpha_eff) > alpha_max_deg
        pen = pen + w_ineq * (max(alpha_eff) - alpha_max_deg)^2;
    end

    washout_deg = -rad2deg(delta_tw);
    pen = pen + w_ineq * max(0, washout_min_deg - washout_deg)^2;

    pen = pen + w_ineq * ( ...
        boxPenalty(lambda, [0.20, 1.00]) + ...
        boxPenalty(alpha_rt, [0.0, deg2rad(14)]));

    cost = CDi + pen;
end


function val = boxPenalty(var, bounds)
    % BOXPENALTY Return squared violation outside [bounds(1), bounds(2)].

    val = max(0, var - bounds(2))^2 + max(0, bounds(1) - var)^2;
end
