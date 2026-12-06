function [F, sigma_root] = beam_theory(L, h, b, delta, E)
%BEAM_THEORY  Euler-Bernoulli cantilever with a prescribed tip deflection.
%   [F, sigma_root] = beam_theory(L, h, b, delta, E)
%   Units: mm, N, MPa.  F = 3*E*I*delta/L^3,  I = b*h^3/12,
%   sigma_root = 6*F*L/(b*h^2)  (top fibre at the clamp).
I = b .* h.^3 / 12;
F = 3 * E .* I .* delta ./ L.^3;
sigma_root = 6 * F .* L ./ (b .* h.^2);
end
