ME-445 Aerodynamics | Group 20

File guide
----------
group20_main.m
    Top-level entry point. Locates and runs src/main.m.

config/methodology.m
    Selects the ground-effect model (linear or coupled), the optimisation
    case (original or enhanced) and whether to generate plots.

config/parameters.m
    Sets the free-stream speed, baseline chord, cruise lift coefficient
    and incidence. S_factor sets the target area relative to the baseline.
    washout_min_deg sets the minimum washout in degrees for the enhanced case.

data/data4group20.dat
    Water-channel measurements for Group 20. Each row gives the angle of
    attack in degrees, mean lift coefficient, its standard deviation, mean
    leading-edge pitching moment coefficient and its standard deviation.

src/main.m
    Loads the settings and measurements, fits the effective aspect ratio
    and ground clearance, then optimises the wing for a 10% increase in
    cruise lift coefficient. Compares induced drag at matched lift coefficient.

src/equations.m
    Implements the aerodynamic models, the lifting-line calculations for
    tapered and twisted wings, and the optimisation objectives and constraints.

src/plot_data.m
    Plots the measurements, model comparisons, calibration error, wing
    geometry, effective incidence and spanwise circulation.

logs/optimization.log
    Records the selected optimisation case, solver, iteration history and
    termination status for the most recent run.

docs/optimization_documentation.pdf
    Explains the whole storyline and reasoning w.r.t. optimization as told 
    during the presentation.

docs/presentation.pdf
    Slides used in our presentation.

.gitattributes
    Defines how Git handles line endings and binary files.

.gitignore
    Lists temporary files, caches and generated MATLAB files that Git ignores.


--> AI tools were used to generate functional blocks of code, draft 
the slides' template, and provide further technical explanation to help us
understand the theory deeper.