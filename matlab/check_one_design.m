%CHECK_ONE_DESIGN  FEA (PDE Toolbox) vs beam theory for the baseline design.
%   Expected (Python/scikit-fem reference, results/summary.txt):
%   F = 1.0304 N, sigma_root = 494.6 MPa; beam theory 1.0312 N, 495.0 MPa.
clear; clc;
mat = material_cusn6();
L = 5.0; h = 0.25; b = 1.0; delta = 0.30;          % mm

[Fb, sb] = beam_theory(L, h, b, delta, mat.E);
r = fea_pde(L, h, b, delta, mat);
fprintf('beam theory : F = %.4f N, sigma_root = %.1f MPa\n', Fb, sb);
fprintf('FEA (PDE)   : F = %.4f N, sigma_root = %.1f MPa  (%d nodes)\n', ...
        r.F, r.sigma_root, r.nodes);
fprintf('difference  : %+.2f %% force, %+.2f %% stress\n', ...
        100*(r.F-Fb)/Fb, 100*(r.sigma_root-sb)/sb);
