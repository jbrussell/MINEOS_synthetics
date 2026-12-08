% Redraw the D2 record sections of one archived run (tag in the environment variable RTAG) into recsec/<tag>/; run from the work directory:
%   RTAG=<tag> octave --eval redraw_record_sections_script
tag = getenv('RTAG');
addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot');
addpath('functions'); opt = load_project(tag, false, 'results');
parameters_RL;
o = opt;
if ~isfield(opt, 'ref_card_id') || isempty(opt.ref_card_id)
    S1 = load(opt.s1_file, 'card_final'); o.ref_card = S1.card_final; o.refid = opt.s1_final;
else
    o.ref_card = opt.ref_card_id; o.refid = opt.ref_card_id;
end
P = prep_mineos_idagrn(o);
record_sections_from_prep(opt, P, fullfile('recsec', tag));
