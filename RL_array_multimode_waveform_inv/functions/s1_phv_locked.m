function phv = s1_phv_locked(mdir, cardid, wavetype, periods)
% phv = s1_phv_locked(mdir, cardid, wavetype, periods)
%
% Branch-0 phase velocities (km/s, elastic) of <mdir>/CARDS/<cardid>.card
% at the periods (run_mineos_phv_kernels.m, no kernels), serialized with
% the other MINEOS runs of mdir (mineos_lock.m), so several step-1 runs
% can share run_MINEOS. wavetype 'R' or 'L'.
here = pwd; mineos_lock(mdir, 'acquire');
try
    cd(mdir); phv = run_mineos_phv_kernels(cardid, wavetype, periods, 0, 0); cd(here);
catch err
    cd(here); mineos_lock(mdir, 'release'); rethrow(err);
end
mineos_lock(mdir, 'release');
end
