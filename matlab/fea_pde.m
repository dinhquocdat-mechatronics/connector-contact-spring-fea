function out = fea_pde(L, h, b, delta, mat)
%FEA_PDE  Plane-stress FEA of the contact spring with the PDE Toolbox.
%   out = fea_pde(L, h, b, delta, mat)   (units: mm, N, MPa)
%   Clamp at x = 0, vertical displacement -delta on the tip edge x = L.
%   out.F          : tip reaction force [N]
%   out.sigma_root : root stress, top fibre, extrapolated from x in [h, 3h]
%   Requires Partial Differential Equation Toolbox (createpde, R2018a+).

model = createpde("structural", "static-planestress");

% rectangle (0,0)-(L,h); find edge IDs from the decomposed geometry
gd = [3; 4; 0; L; L; 0; 0; 0; h; h];
g  = decsg(gd);
geometryFromEdges(model, g);
left  = find(abs(g(2,:)) < 1e-12 & abs(g(3,:)) < 1e-12);
right = find(abs(g(2,:) - L) < 1e-12 & abs(g(3,:) - L) < 1e-12);

structuralProperties(model, "YoungsModulus", mat.E, "PoissonsRatio", mat.nu);
structuralBC(model, "Edge", left,  "Constraint", "fixed");
structuralBC(model, "Edge", right, "YDisplacement", -delta);

generateMesh(model, "Hmax", h/6, "GeometricOrder", "quadratic");
R = solve(model);

% 2-D plane stress works per unit width: scale by b
reac  = evaluateReaction(R, "Edge", right);
out.F = -reac.Fy * b;

% top-fibre stress away from the clamp singularity, extrapolated to x = 0
xq = linspace(h, 3*h, 9);
yq = (h - 1e-6*h) * ones(size(xq));
s  = interpolateStress(R, xq, yq);
p  = polyfit(xq, s.sxx(:)', 1);
out.sigma_root = polyval(p, 0);
out.nodes = size(R.Mesh.Nodes, 2);
end
