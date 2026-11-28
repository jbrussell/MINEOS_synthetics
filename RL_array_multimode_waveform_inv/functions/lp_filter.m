function Y = lp_filter(X, idx, N, Nst, LP)
% Y = lp_filter(X, idx, N, Nst, LP)
%
% Columns of X: samples at idx of [N x Nst] traces (the windowed record
% layout of rec.d / event_G_spec.m) -> put back on the time grid (zero
% outside the windows), zero-phase filtered with LP ([N x 1], on the FFT
% frequency grid) and sampled at idx again, so data and predictions see the
% same filter and the same window edges.
Y = zeros(size(X)); Z = zeros(N, Nst);
for c = 1:size(X, 2)
    Z(:) = 0; Z(idx) = X(:, c);
    W = real(ifft(fft(Z) .* LP));
    Y(:, c) = W(idx);
end
end
