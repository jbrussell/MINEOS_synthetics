function [lin, cR, card, cL] = s1_lin_at(mdir, card, cardid, qmodid, periods, maxF, zw, zmin, zmax, love, rbr)
% [lin, cR, card, cL] = s1_lin_at(mdir, card, cardid, qmodid, periods, maxF, zw, zmin, zmax, love, rbr)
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
% rbr  : Rayleigh mode branch of each column (data set) of the
%        linearization (default 0: one column, branch 0). E.g. [0 1 0]: the
%        array data (branch 0), ambient-noise first overtone (branch 1) and
%        ambient-noise fundamental mode (branch 0, own column, so periods
%        may repeat between sets). The Love part is branch 0; its columns
%        all copy branch 0 (Love data only in column 1).
% lin  : linearization struct (mineos_lin_setup.m), numel(rbr) columns
% cR   : [Nper x numel(rbr)] Rayleigh phase velocities of the branches rbr
%        of the card (km/s, elastic; NaN where the branch does not exist)
% card : the card as read back from the file (read_model_card.m)
% cL   : [Nper x numel(rbr)] branch-0 Love phase velocities (love = true;
%        else = cR), the same in every column
if nargin < 10 || isempty(love), love = false; end
if nargin < 11 || isempty(rbr), rbr = 0; end
rbr = rbr(:)'; nb = max(rbr) + 1;
maxF = max(maxF, ceil(1050/min(periods)));       % mHz
write_MINEOS_mod(card, fullfile(mdir, 'CARDS', [cardid '.card']));
qsrc = fullfile(mdir, 'CARDS', [qmodid '.qmod']); qdst = fullfile(mdir, 'CARDS', [cardid '.qmod']);
if ~strcmp(qsrc, qdst), copyfile(qsrc, qdst); end
card = read_model_card(fullfile(mdir, 'CARDS', [cardid '.card']));
mineos_lock(mdir, 'acquire');                    % (shared MINEOS scratch files: mineos_lock.m)
try
    o = mineos_modes(mdir, cardid, 'S', nb, maxF, periods(:), 0:nb-1);
    if love, oL = mineos_modes(mdir, cardid, 'T', 1, maxF, periods(:), 0); end
catch err
    mineos_lock(mdir, 'release'); rethrow(err);
end
mineos_lock(mdir, 'release');
cR = o.phv(:, rbr + 1); KS = o.K(rbr + 1);
if love
    cL = repmat(oL.phv(:, 1), 1, numel(rbr)); KT = repmat(oL.K(1), 1, numel(rbr));
else
    cL = cR; KT = KS;
end
lin = mineos_lin_setup(card, KT, KS, cL, cR, zw, zmin, zmax);
end
