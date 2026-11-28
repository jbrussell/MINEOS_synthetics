function q = band_sig_ratio(recA, recB)
% q = band_sig_ratio(recA, recB)
%
% Frequency continuation (D3 opt.fcont_burn): noise-level multiplier [1 x 4]
% (slots L, L, R, R) for states moving from the band of recA to that of recB
% (same records, data filtered differently): rms(recB.d)/rms(recA.d) per wave
% type, so the sampled sigma starts on the right scale in the new band.
q = ones(1, 4); wave = [recA.wave];
for wv = 1:2
    r = find(wave == wv); if isempty(r), continue; end
    a = cell2mat(arrayfun(@(i) recA(i).d(:), r(:), 'UniformOutput', false));
    b = cell2mat(arrayfun(@(i) recB(i).d(:), r(:), 'UniformOutput', false));
    if norm(a) > 0, q(2*wv-1:2*wv) = norm(b)/norm(a); end
end
end
