function card = s1_card_from_vsv(card_ref, idx, vsv, xi)
% card = s1_card_from_vsv(card_ref, idx, vsv)
% card = s1_card_from_vsv(card_ref, idx, vsv, xi)
%
% Card of a step-1 model: Vsv (km/s) at the card nodes idx (the inversion
% nodes, lin.idx of mineos_lin_setup.m) replaced by vsv, and Vsh, Vpv, Vph
% and density scaled with it so that the reference card's xi = (Vsh/Vsv)^2,
% Vpv/Vsv, Vph/Vsh and rho/Vsv are kept exactly; eta, Q and every other
% node unchanged. With xi (same size as vsv; D1_step1_Bayesian_disp.m with
% Love data, opt.s1b_love): Vsh = Vsv*sqrt(xi) at those nodes instead, Vph
% scaled with Vsh (Vph/Vsh of the reference kept).
card = card_ref; i = idx(:); v = 1000*vsv(:);         % card units (m/s)
card.vsv(i) = v;
if nargin < 4 || isempty(xi)
    card.vsh(i) = v .* card_ref.vsh(i) ./ card_ref.vsv(i);
else
    card.vsh(i) = v .* sqrt(xi(:));
end
card.vpv(i) = v .* card_ref.vpv(i) ./ card_ref.vsv(i);
card.vph(i) = card.vsh(i) .* card_ref.vph(i) ./ card_ref.vsh(i);
card.rho(i) = v .* card_ref.rho(i) ./ card_ref.vsv(i);
end
