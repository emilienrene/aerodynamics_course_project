% Ground-effect fit method: 'linear' (3D LLT + GE) or 'coupled' (3D LLT +
% 2D lumped vortex). We suggest using the simplified 'linear' approach.
ge_method = 'linear';

% Selected wing optimization case study: 'original' or 'enhanced'. Enhanced
% simply adds a constraint on wing surface S = original_surface
% and uses washout_min_deg from parameters.m to encourage root-first stall.
opt_case = 'enhanced';

% Set to true to close previous figures and generate all project plots.
enable_plots = true;
