function [k0, Eo_ext_insitu] = calc_k0_ext(Vext, TC, sal, pH_insitu, k2)
%CALC_K0_EXT Calibration coefficient (k0) for a Durafet ISFET pH sensor
% with external Cl--selective reference electrode, from Bresnahan et al.
% (2014, Methods in Oceanography), following Martz et al. (2010).
%
%   [k0, Eo_ext_insitu] = calc_k0_ext(Vext, TC, sal, pH_insitu, k2)
%
% Direct line-for-line MATLAB port of the Python `calc_k0_ext` function in
% "UW Basic plots.ipynb" (J. Rheuban) -- ported to let this repo's MATLAB
% pipelines reproduce the same underway mFET calibration used to build
% pHext_tot_ph_calc / pHext_tot_spec_ph in the underway CSV, and to supply
% the calc_k0_ext.m referenced (but previously absent) from mFET_corr.m.
%
%   Vext       external reference electrode voltage
%   TC         temperature [degC]
%   sal        salinity [PSU]
%   pH_insitu  known/reference pH (Total scale) at in-situ T -- this is
%              the "truth" the calibration is fit against, e.g. Spec pH
%              converted to in-situ T, or a DIC/TA-calculated pH.
%   k2         temperature-dependence coefficient (Nernst slope drift).
%              Not fit here -- supplied as a fixed literature/manufacturer
%              value. Defaults to -0.001048 (Martz et al. 2010) if omitted,
%              matching the Python function's default; this repo's callers
%              use k2 = -0.00107 ("k2 for MFET 005") explicitly instead.
%
% Returns k0 (the sensor calibration offset used by calc_pHext.m) and
% Eo_ext_insitu (intermediate standard potential), same as the Python
% version's two return values.
%
% Dickson et al. (2007) for ionic strength/bisulfate equilibrium; Khoo et
% al. (1977) for the Debye-Huckel HCl activity coefficient -- same
% references as the Python source.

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

pHint_free = pH_insitu + log10(1 + SO4_tot./K_HSO4);
cHfree = 10.^(-pHint_free); %#ok<NASGU> % mol/kg-sw -- computed, unused downstream (kept for parity with the Python source)
pHint_free_molal = pHint_free + log10((1000 - sal.*35.165/35)./1000);
mHfree = 10.^(-pHint_free_molal);       % mol/kg-H2O

DHconst = 0.00000343.*TC.^2 + 0.00067524.*TC + 0.49172143;   % Debye-Huckel, Khoo et al. 1977
log10gamma_HCl = 2.*(-DHconst.*sqrt(Z)./(1 + 1.394.*sqrt(Z)) + (0.08885-0.000111.*TC).*Z);
aHfree_aCl = mHfree.*mCl.*10.^(log10gamma_HCl);

Eo_ext_insitu = Vext + S_T.*log10(aHfree_aCl);
k0 = Eo_ext_insitu - k2.*TC;

end
