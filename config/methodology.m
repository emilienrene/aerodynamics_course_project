% Ground-effect fit method: 'linear' (3D LLT + GE) or 'coupled' (3D LLT +
% 2D lumped vortex). We suggest using 'linear'.
ge_method = 'coupled';

% Selected wing optimization case study: 'original' or 'enhanced'. Enhanced
% simply adds a constraint on wing surface S = S_factor * original_surface
% and enforces a minimal washout of 2 degrees for root-first stall.
opt_case = 'enhanced';
