function phv = s1_phv_locked(mdir, cardid, wavetype, periods, branch)
% phv = s1_phv_locked(mdir, cardid, wavetype, periods, branch)
%
% Phase velocities (km/s, elastic) of <mdir>/CARDS/<cardid>.card at the
% periods, serialized with the other MINEOS runs of mdir (mineos_lock.m),
% so several step-1 runs can share run_MINEOS. wavetype 'R' or 'L'.
% branch: mode branch (default 0: run_mineos_phv_kernels.m, no kernels;
% > 0: mineos_modes.m with a mode table up to 1.05/min(periods) Hz).
if nargin < 5 || isempty(branch), branch = 0; end
here = pwd; mineos_lock(mdir, 'acquire');
try
    if branch == 0
        cd(mdir); phv = run_mineos_phv_kernels(cardid, wavetype, periods, 0, 0); cd(here);
    else
        TY = 'S'; if upper(wavetype(1)) == 'L' || upper(wavetype(1)) == 'T', TY = 'T'; end
        o = mineos_modes(mdir, cardid, TY, branch + 1, ceil(1050/min(periods)), periods(:), []);
        phv = o.phv(:, branch + 1); cd(here);
    end
catch err
    cd(here); mineos_lock(mdir, 'release'); rethrow(err);
end
mineos_lock(mdir, 'release');
end
