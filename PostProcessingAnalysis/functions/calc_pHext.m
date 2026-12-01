function [pHext_tot, pHext_free] = calc_pHext(Vext, TC, sal, k0, k2)
%CALC_PHEXT  Forward Nernst-equation pH for a Durafet ISFET pH sensor with
% external Cl--selective reference electrode, from Bresnahan et al.
% (2014, Methods in Oceanography), following Martz et al. (2010).
%
%   [pHext_tot, pHext_free] = calc_pHext(Vext, TC, sal, k0, k2)
%
% This is the algebraic inverse of calc_k0_ext.m (same file, same
% references) -- calc_k0_ext.m solves for k0 given a known/reference pH;
% calc_pHext.m solves for pH given a known k0 (typically the mean of many
% calc_k0_ext.m calibration points). It was referenced (but missing from
% the repo) as a dependency of underway_ph_calibration_dic_ta.m; written
% here by inverting calc_k0_ext.m's forward chain step for step -- every
% intermediate quantity below (Z, SO4_tot, cCl, mCl, K_HSO4, DHconst,
% log10gamma_HCl) is computed identically to calc_k0_ext.m since those
% depend only on TC/sal, not on pH or k0, and the remaining steps are each
% inverted in the reverse order they were applied there.
%
%   Vext       external reference electrode voltage
%   TC         temperature [degC]
%   sal        salinity [PSU]
%   k0         sensor calibration offset (from calc_k0_ext.m, typically a
%              single mean value applied across the whole record)
%   k2         temperature-dependence coefficient (Nernst slope drift).
%              Defaults to -0.001048 (Martz et al. 2010) if omitted,
%              matching calc_k0_ext.m's own default; this repo's callers
%              use k2 = -0.00107 ("k2 for MFET 005") explicitly instead.
%
% Returns pHext_tot (Total scale, in-situ T) and pHext_free (Free scale,
% in-situ T) -- the same two outputs underway_ph_calibration_dic_ta.m
% expects: [pHext_tot_ph_calc, pHext_free_ph_calc] = calc_pHext(...).
%
% Dickson et al. (2007) for ionic strength/bisulfate equilibrium; Khoo et
% al. (1977) for the Debye-Huckel HCl activity coefficient -- same
% references as calc_k0_ext.m.

if nargin < 5 || isempty(k2)
    k2 = -0.001048;
end

R = 8.3145;    % universal gas constant [J/mol/K]
F = 96487;     % Faraday constant [C/mol]

TK = TC + 273.15;                       % degC -> K
S_T = (R.*TK)./F.*log(10);              % Nernst temperature dependence

Z = 19.924.*sal ./ (1000 - 1.005 .* sal);              % ionic strength, Dickson et al. 2007
SO4_tot = (0.14 ./ 96.062) .* (sal ./ 1.80655);        % total conservative sulfate
cCl = 0.99889 ./ 35.453 .* sal ./ 1.80655;             % conservative chloride
mCl = cCl .* 1000 ./ (1000 - sal.*35.165 ./ 35);       % mol/kg-H2O

K_HSO4 = exp(-4276.1 ./ TK + 141.328 - 23.093 .* log(TK) ...
      + (-13856 ./ TK + 324.57 - 47.986 .* log(TK)) .* Z.^0.5 ...
      + (35474./TK - 771.54 + 114.723.*log(TK)).*Z - 2698./TK.*Z.^1.5 ...
      + 1776./TK.*Z.^2 + log(1-0.001005.*sal));        % bisulfate equilibrium const., Dickson et al. 2007

DHconst = 0.00000343.*TC.^2 + 0.00067524.*TC + 0.49172143;   % Debye-Huckel, Khoo et al. 1977
log10gamma_HCl = 2.*(-DHconst.*sqrt(Z)./(1 + 1.394.*sqrt(Z)) + (0.08885-0.000111.*TC).*Z);

% ── Invert calc_k0_ext.m's forward chain, step by step, in reverse ──────
Eo_ext_insitu   = k0 + k2.*TC;                          % inverse of: k0 = Eo_ext_insitu - k2.*TC
log10_aHfree_aCl = (Eo_ext_insitu - Vext) ./ S_T;        % inverse of: Eo_ext_insitu = Vext + S_T.*log10(aHfree_aCl)
aHfree_aCl      = 10.^log10_aHfree_aCl;
mHfree          = aHfree_aCl ./ (mCl .* 10.^log10gamma_HCl);   % inverse of: aHfree_aCl = mHfree.*mCl.*10.^(log10gamma_HCl)
pHint_free_molal = -log10(mHfree);                       % inverse of: mHfree = 10.^(-pHint_free_molal)
pHint_free      = pHint_free_molal - log10((1000 - sal.*35.165/35)./1000);  % inverse of: pHint_free_molal = pHint_free + log10(...)

pHext_free = pHint_free;
pHext_tot  = pHint_free - log10(1 + SO4_tot./K_HSO4);    % inverse of: pHint_free = pH_insitu + log10(1 + SO4_tot./K_HSO4)

end
