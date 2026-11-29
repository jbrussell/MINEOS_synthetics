function [Phi, Psi, Psit] = spec_basis(w, K, Ka, Kt)
% SPEC_BASIS  Frequency bases for event_G_spec.
%   Phi  : Nf x K hat functions, uniform in log(w), summing to 1, for the
%          spectral correction B_n(w). K = 1 gives the scalar b_n.
%   Psi  : Nf x Ka Legendre polynomials in xi = normalized log(w) on [-1, 1]
%          for the arrival angle dth_n(w): Ka = 1 constant, Ka = 2 adds a
%          term linear in log frequency, Ka = 3 a quadratic.
%   Psit : Nf x Kt Legendre polynomials (as Psi) for the time shift
%          tau_n(w) (OPTIONAL, default Kt = 1: a constant time shift). Any order:
%          Kt = 5 adds a quartic term, etc.
if nargin < 4, Kt = 1; end
x = log(w(:)); xn = linspace(min(x), max(x), max(K, 2));
Phi = ones(numel(x), 1);
if K > 1
    Phi = zeros(numel(x), K);
    for k = 1:K, Phi(:, k) = max(0, 1 - abs(x - xn(k)) / (xn(2) - xn(1))); end
end
xi = 2*(x - min(x)) / (max(x) - min(x)) - 1;
% Legendre polynomials P_0..P_{n-1} by the recursion (k+1) P_{k+1} = (2k+1) xi P_k - k P_{k-1}
n = max([Ka, Kt, 2]); P = ones(numel(xi), n); P(:, 2) = xi;
for k = 2:n-1, P(:, k+1) = ((2*k - 1)*xi.*P(:, k) - (k - 1)*P(:, k-1)) / k; end
Psi = P(:, 1:Ka);
Psit = P(:, 1:Kt);
end
