%RUN_SWEEP  Automated design study in MATLAB (PDE Toolbox version).
%   Sweeps length L and thickness h, one FEA per design at unit deflection
%   (linear model: results scale with delta), checks the requirements with
%   deflection tolerance, writes a CSV and draws the design map.
%   Python reference: ../python/run_all.py (produced the README results).
clear; clc;
mat = material_cusn6();
b = 1.0;                                    % mm, width
d_nom = 0.30; d_tol = 0.05;                 % mm, pin deflection
d_min = d_nom - d_tol;  d_max = d_nom + d_tol;
F_min = 0.5;                                % N, required contact force
SF = 1.25;  S_allow = mat.Sy / SF;          % MPa

Lg = 3.0:0.25:7.0;                          % mm
hg = 0.15:0.01:0.40;                        % mm
[LL, HH] = meshgrid(Lg, hg);
F_lo = zeros(size(LL));  s_hi = zeros(size(LL));

tic;
for k = 1:numel(LL)
    r = fea_pde(LL(k), HH(k), b, 1.0, mat);   % unit deflection
    F_lo(k) = r.F * d_min;
    s_hi(k) = r.sigma_root * d_max;
end
fprintf('%d FEA runs in %.1f s\n', numel(LL), toc);

margin = min(F_lo / F_min, S_allow ./ s_hi);
ok = margin >= 1;
[mbest, ib] = max(margin(:) .* ok(:));
fprintf('feasible: %d / %d\n', nnz(ok), numel(ok));
fprintf('selected: L = %.2f mm, h = %.2f mm (worst-case margin %.2f)\n', ...
        LL(ib), HH(ib), mbest);

T = table(LL(:), HH(:), F_lo(:), s_hi(:), ok(:), margin(:), 'VariableNames', ...
    {'L_mm','h_mm','F_at_dmin_N','sigma_at_dmax_MPa','feasible','min_margin'});
outdir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
writetable(T, fullfile(outdir, 'design_sweep_matlab.csv'));

figure('Color', 'w'); hold on; box on; grid on;
contourf(LL, HH, double(ok), [0.5 0.5], 'LineStyle', 'none');
colormap([1 1 1; 0.78 0.91 0.75]);
[c1, h1] = contour(LL, HH, F_lo, [0.25 0.5 1 2], 'b');      clabel(c1, h1);
[c2, h2] = contour(LL, HH, s_hi, [300 S_allow 700], 'r--'); clabel(c2, h2);
plot(LL(ib), HH(ib), 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'k');
xlabel('spring length L [mm]'); ylabel('thickness h [mm]');
title(sprintf('Feasible: F \\geq %.1f N at \\delta_{min}, \\sigma \\leq %.0f MPa at \\delta_{max}', ...
      F_min, S_allow));
