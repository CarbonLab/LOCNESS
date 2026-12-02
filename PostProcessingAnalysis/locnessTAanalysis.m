%% locnessTAanalysis.m  --  rhodamine-based added-TA and DIC analysis for the LOC-02 AUVs
% Rebuild of the "calculate carbon chemistry" section of locnessDataAnalysis.m
% (TA_added = TA_background + ratio * rhodamine; DIC/pCO2 from CO2SYS(TA_added, pH)).
% QC, pH drift correction, lag correction and intercalibration are NOT repeated:
% corrected pH and lag-aligned rhodamine are taken as stored in the input files.
%
% Inputs (data/):
%   2507020902_LocNESS.mat (sp209), 2508021001_LocNESS.mat (sp210)  -> data.ph.pH_corrected,
%       data.opt.fl (rhodamine; 10 s lag and Amanda's calibration already applied, README 20 Aug 2026)
%       interpolated onto data.ph.time with no extra lag, data.carb.TA (LIAR background, ascent only).
%       data.ph.rhodamine is NOT used: it was built with an extra 12 s shift (glider_carbonate_pipeline.m, now fixed).
%   25706901_LocNESS.mat (sp069)  -> rhodamine only (no pH, so no DIC)
%   lrauv_corrpH_27Oct26.mat      -> lrauv_raw: ph_adjusted, rhodamine_adjusted, oxumolkg_corr
%   rhodamine_ta_slope.mat        -> rho_ta_slope (derive_rhodamine_ta_slope.m, underway fit)
% Requires CO2SYSv3 and LIARv2 on the path (LIAR only for the LRAUV background TA).
% A Python port of this script was run on 1 Dec 2026; outputs in TA_rhodamine_1Dec/.

D   = '/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data';
OUT = fullfile(fileparts(D), 'TA_rhodamine_1Dec'); if ~exist(OUT,'dir'), mkdir(OUT); end

T0        = datenum(2025,8,13,13,13,0);   % release start (UTC)
ZMAX_FIT  = 15;                           % m, depth range for DIC-rhodamine fits
LIAR_BIAS = 4.373;                        % umol/kg, from bottle comparison (Table 2.4a)
S = load(fullfile(D,'rhodamine_ta_slope.mat')); RATIO = S.rho_ta_slope;   % 6.0666 on 1 Dec 2026
% old hard-coded value in locnessDataAnalysis.m: 1000/165 = 6.06 umol/kg per ppb


nut = @(a,tau,z) a.*(1-exp(-z./tau));     % nutrient depth fits (glider_carbonate_pipeline.m)

%% ---- assemble per-sample vectors -------------------------------------------------------
P = struct();
gl = {'sp209','2507020902'; 'sp210','2508021001'};
for g = 1:2
    tmp = load(fullfile(D,[gl{g,2} '_LocNESS.mat']),'data'); dat = tmp.data;
    t=[];z=[];T=[];Sa=[];pH=[];rho=[];TAbg=[];sig=[];
    for i = 1:numel(dat.ph.time)
        tt = dat.ph.time{i}; if numel(tt) < 2, continue, end
        a  = dat.ph.phase{i} == 0;                               % ascent, matches data.carb
        if numel(dat.carb.TA{i}) ~= sum(a), continue, end
        t0 = dat.time(i,1)/86400 + datenum(1970,1,1);            % dive start (unix s -> datenum)
        t   = [t;   t0 + tt(a)/86400];
        z   = [z;   dat.ph.depth{i}(a)];   T   = [T;   dat.ph.t{i}(a)];   Sa = [Sa; dat.ph.s{i}(a)];
        pH  = [pH;  dat.ph.pH_corrected{i}(a)];  rho = [rho; flOnPh(dat.opt.time{i}, dat.opt.fl{i}, tt(a))];
        TAbg= [TAbg; dat.carb.TA{i}(:)];   sig = [sig; dat.ph.sigma0{i}(a)];
    end
    P.(gl{g,1}) = struct('t',t,'z',z,'T',T,'S',Sa,'pH',pH,'rho',rho,'TAbg',TAbg);
end

tmp = load(fullfile(D,'lrauv_corrpH_27Oct26.mat')); L = tmp.lrauv_raw;
TAl = LIAR([L.lon L.lat L.depth], [L.s L.oxumolkg_corr L.t], [1 6 7]) + LIAR_BIAS;
P.LRAUV = struct('t',L.dn,'z',L.depth,'T',L.t,'S',L.s,'pH',L.ph_adjusted, ...
                 'rho',L.rhodamine_adjusted,'TAbg',TAl);

%% ---- added TA, DIC, pCO2 -------------------------------------------------------------
names = fieldnames(P); slopes = [];
for k = 1:numel(names)
    p = P.(names{k});
    rpos = max(p.rho,0);
    p.TA_added = p.TAbg + RATIO .* rpos;
    ok = isfinite(p.TA_added) & isfinite(p.pH) & isfinite(p.T) & isfinite(p.S) & p.z <= 20;
    p.DIC = nan(size(p.t)); p.pCO2 = p.DIC;
    [DATA,HD] = CO2SYSv3(p.TA_added(ok), p.pH(ok), 1, 3, p.S(ok), p.T(ok), p.T(ok), p.z(ok), p.z(ok), ...
        nut(22.2876,169.08,p.z(ok)), nut(1.5289,83.57,p.z(ok)), 0, 0, 1, 10, 1, 2, 2);
    DATA(DATA==-999) = NaN;
    p.DIC(ok)  = DATA(:, find(strcmpi(HD,'TCO2'),1));
    p.pCO2(ok) = DATA(:, find(strcmpi(HD,'pCO2in'),1));
    P.(names{k}) = p;

    % daily DIC-rhodamine slopes (0-15 m), with and without salinity covariate
    day = floor(p.t - T0);
    for d = 0:5
        s = day==d & p.z<=ZMAX_FIT & isfinite(p.DIC) & isfinite(p.rho);
        if sum(s) < 30, continue, end
        X1 = [ones(sum(s),1) p.rho(s)];          [b1,se1] = olsSE(X1, p.DIC(s));
        X2 = [X1 p.S(s)];                         [b2,se2] = olsSE(X2, p.DIC(s));
        slopes = [slopes; {names{k}, d, sum(s), sum(p.rho(s)>0.3), max(p.rho(s)), b1(2), se1(2), b2(2), se2(2)}]; %#ok<AGROW>
    end
end
Tsl = cell2table(slopes,'VariableNames',{'platform','day','n','n_rho_gt_0p3','max_rho','slope','se','slope_Scov','se_Scov'});
disp(Tsl); writetable(Tsl, fullfile(OUT,'DIC_rho_daily_slopes_matlab.csv'));
% NOTE: SEs treat samples as independent; they understate uncertainty (autocorrelation).

%% ---- figure (as in locnessDataAnalysis.m, all platforms) ------------------------------
figure(5); clf
pl = {'sp209','sp210','LRAUV'};
for k = 1:3
    p = P.(pl{k}); f = p.t > datenum(2025,8,14) & p.z <= ZMAX_FIT;
    subplot(1,3,k); scatter(p.rho(f), p.DIC(f), 56, p.t(f)-T0, 'filled'); grid on
    title(pl{k}); xlabel('Rhodamine [ppb]'); if k==1, ylabel('DIC [\mumol kg^{-1}], 0-15 m'); end
    caxis([0.5 5])
end
cb = colorbar; ylabel(cb,'Days since release start')

%% ---- sp069: rhodamine-only added TA (no pH -> no DIC) ---------------------------------
% sp069 carries no pH sensor. TA_added can be computed from rhodamine and a background TA
% (e.g., LIAR from S,T only), but no carbonate-system calculation is possible.

%% ---- local functions ------------------------------------------------------------------
function r = flOnPh(topt, fl, tph)
% opt.fl onto pH times; lags already applied in *_LocNESS.mat, so no shift and no extrapolation
[tu,iu] = unique(double(topt(:))); v = double(fl(iu)); ok = isfinite(tu) & isfinite(v);
if sum(ok) < 2, r = nan(size(tph(:))); return, end
r = interp1(tu(ok), v(ok), double(tph(:)), 'linear', NaN);
end

function [b,se] = olsSE(X,y)
b  = X\y; e = y - X*b;
se = sqrt(diag(inv(X'*X)) * (e'*e)/(numel(y)-size(X,2)));
end
