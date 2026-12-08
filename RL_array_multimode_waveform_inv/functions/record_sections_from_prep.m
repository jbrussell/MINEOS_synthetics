function record_sections_from_prep(opt, P, outdir)
% record_sections_from_prep(opt, P, outdir)
%
% Record sections of a run's data with its reference model (D2; also for
% redrawing them for an archived run): P is the step-2 prep structure
% (prep_mineos_idagrn.m) of the run's reference, opt its options. The data
% come from the event files of opt.aswms_dir (opt.data_source 'aswms'; with
% other sources the prep's own true synthetics are drawn), with the
% automatic windows of A3 where picked. Figures in outdir
% (plot_record_sections.m): record_section_all_<T|Z>.png and
% record_section_events_<T|Z>.png.
Pp = P;
win_ = {{}, {}};                            % automatic windows of A3 (event.winpara), if picked yet
ty_ = 'TS';
for wv = 1:2
    for e = 1:numel(P.ev)
        Dd = [];
        if strcmp(opt.data_source, 'aswms') || exist(fullfile(opt.aswms_dir, 'eventmat'), 'dir') == 7
            Dd = read_event_data(opt, P.ev(e), P.sta.name, opt.aswms_components{wv}, P.t);
        end
        if strcmp(opt.data_source, 'aswms')
            if isempty(Dd), u = zeros(numel(P.t), numel(P.sta.name)); else, u = Dd.U; u(~isfinite(u)) = 0; end
            Pp.(['u_true_' ty_(wv)]){e} = u;
        end
        if ~isempty(Dd) && ~isempty(Dd.winpara)
            win_{wv}{e} = struct('winpara', Dd.winpara, 'dist', Dd.dist, 'toff', Dd.toff);
        else
            win_{wv}{e} = [];
        end
    end
end
plot_record_sections(Pp, outdir, optget(opt, 'fc', []), win_);
fprintf('record sections in %s/\n', outdir);
end
