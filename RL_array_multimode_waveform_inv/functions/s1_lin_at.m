function [lin, cR, card, cL] = s1_lin_at(mdir, card, cardid, qmodid, periods, maxF, zw, zmin, zmax, love)
% [lin, cR, card, cL] = s1_lin_at(mdir, card, cardid, qmodid, periods, maxF, zw, zmin, zmax, love)
%
% Linearized MINEOS dispersion (fundamental mode) about a card, for the
% step-1 inversions (D1_step1_Bayesian_disp.m, D1_step1_Bayesian_waveform.m):
% writes the card to <mdir>/CARDS/<cardid>.card (with a copy of
% <qmodid>.qmod), runs MINEOS for the spheroidal (and, with love = true,
% toroidal) branch-0 phase velocities and kernels at the periods
% (mineos_modes.m; the mode tables reach 1.05/min(periods) Hz if that is
% above maxF, e.g. for 5 s ambient-noise periods) and builds the
% linearization between zmin and zmax km below the seafloor
% (mineos_lin_setup.m; zw = water depth, km).
%
% love : false (default): Rayleigh only; the Love fields of lin are copies
%        of the Rayleigh ones (Love data not used). true: also Love
%        (D1_step1_Bayesian_disp.m with opt.s1b_love).
% lin  : linearization struct (mineos_lin_setup.m)
% cR   : [Nper x 1] branch-0 Rayleigh phase velocities of the card (km/s,
%        elastic; NaN where the branch does not exist)
% card : the card as read back from the file (read_model_card.m)
% cL   : [Nper x 1] branch-0 Love phase velocities (love = true; else = cR)
if nargin < 10 || isempty(love), love = false; end
maxF = max(maxF, ceil(1050/min(periods)));       % mHz
write_MINEOS_mod(card, fullfile(mdir, 'CARDS', [cardid '.card']));
qsrc = fullfile(mdir, 'CARDS', [qmodid '.qmod']); qdst = fullfile(mdir, 'CARDS', [cardid '.qmod']);
if ~strcmp(qsrc, qdst), copyfile(qsrc, qdst); end
card = read_model_card(fullfile(mdir, 'CARDS', [cardid '.card']));
mineos_lock(mdir, 'acquire');                    % (shared MINEOS scratch files: mineos_lock.m)
try
    o = mineos_modes(mdir, cardid, 'S', 1, maxF, periods(:), 0);
    if love, oL = mineos_modes(mdir, cardid, 'T', 1, maxF, periods(:), 0); end
catch err
    mineos_lock(mdir, 'release'); rethrow(err);
end
mineos_lock(mdir, 'release');
cR = o.phv(:, 1);
if love
    cL = oL.phv(:, 1);
    lin = mineos_lin_setup(card, oL.K, o.K, cL, cR, zw, zmin, zmax);
else
    cL = cR;
    lin = mineos_lin_setup(card, o.K, o.K, cR, cR, zw, zmin, zmax);
end
end
