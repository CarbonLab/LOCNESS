% code to explore bottle data

load('./data/bottles.mat') % from '20260605_LOC02_Bottles_Combined_with_lisst(in)'
load('./data/underwayData.mat') % from '20260816_underway_phcorr'
underway = data ;

% Apply QA/QC flags
bottles.Spec_pH(bottles.Spec_pH_Flag ~=2) = NaN;
bottles.TA(bottles.TA_Flag ~=2) = NaN;
bottles.DIC(bottles.DIC_Flag ~=2) = NaN;

bottles.sal = bottles.CTDSAL;
bottles.temp = bottles.CTDTEMP_ITS90;
bottles.doxy = bottles.CTDOXY;
bottles.pres = bottles.CTDPRES;

% convert spec pH to in situ
run specpH_to_insitu.m

%% First, interpolate silicate and phosphate for bottles if needed
casts = unique(bottles.Cast_number);
silicate_interp = nan(height(bottles), 1);
phosphate_interp = nan(height(bottles), 1);

for i = 1:length(casts)
    currentProf = bottles.Cast_number == casts(i);
    
    % Extract data for current profile
    sio4 = bottles.Silicate(currentProf);
    po4 = bottles.Phosphate(currentProf);  % Note: typo in original
    depth = bottles.Depth(currentProf);
    
    % Find valid (non-NaN) values for interpolation
    valid_sio4 = ~isnan(sio4);
    valid_po4 = ~isnan(po4);
    
    % Interpolate silicate
    if sum(valid_sio4) >= 2
        silicate_interp(currentProf) = interp1(depth(valid_sio4), sio4(valid_sio4), ...
                                                depth, 'linear', 'extrap');
    else
        silicate_interp(currentProf) = mean(sio4, 'omitnan');
    end
    
    % Interpolate phosphate
    if sum(valid_po4) >= 2
        phosphate_interp(currentProf) = interp1(depth(valid_po4), po4(valid_po4), ...
                                                 depth, 'linear', 'extrap');
    else
        phosphate_interp(currentProf) = mean(po4, 'omitnan');
    end
end

% Add to bottles table
bottles.silicate_interp = silicate_interp;
bottles.phosphate_interp = phosphate_interp;
%% Calc pH from DIC and TA
% Prepare inputs for CO2SYS
% Input types: 1=TA, 1=pH (total)
d = ~isnan(bottles.TA) & ~isnan(bottles.DIC);

PAR1 = bottles.TA(d) ;  % Total Alkalinity (μmol/kg)
PAR2 = bottles.DIC(d) ;             % DIC
PAR1TYPE = 1;                       % TA
PAR2TYPE = 2;                       % DIC

% K1K2 constants: 10 = Lueker et al. (2000) - recommended for seawater
% KSO4 constant: 1 = Dickson (1990)
% pH scale: 4 = Total scale
[DATA, ~, ~] = CO2SYSv3(PAR1, PAR2, PAR1TYPE, PAR2TYPE, ...
                       bottles.sal(d), ...
                       bottles.temp(d), ...
                       bottles.temp(d), ...      % temp out = temp in
                       bottles.Depth(d), ...
                       bottles.Depth(d), ...     % depth out = depth in
                       silicate_interp(d), ...   % Now using interpolated values
                       phosphate_interp(d), ...  % Now using interpolated values
                       0, 0, 1, 10, 1, 2, 2);             % NH4, H2S, pH scale, K1K2, KSO4

calculated_pH = DATA(:,3);
calculated_pH(calculated_pH < 0) = NaN;
bottles.calculated_pH = NaN(size(bottles.DIC));
bottles.calculated_pH(d) = calculated_pH;

% same for underway
d = ~isnan(underway.ta_discrete) & ~isnan(underway.dic_discrete);

% get silicate and phosphate
e = bottles.Depth <= 5 ;
uw_silicate = nanmean(bottles.Silicate(e));
uw_phosphate = nanmean(bottles.Phosphate(e));

PAR1 = underway.ta_discrete(d) ;  % Total Alkalinity (μmol/kg)
PAR2 = underway.dic_discrete(d) ;             % DIC
PAR1TYPE = 1;                       % TA
PAR2TYPE = 2;                       % DIC

% K1K2 constants: 10 = Lueker et al. (2000) - recommended for seawater
% KSO4 constant: 1 = Dickson (1990)
% pH scale: 4 = Total scale
[DATA, ~, ~] = CO2SYSv3(PAR1, PAR2, PAR1TYPE, PAR2TYPE, ...
                       underway.salinity(d), ...
                       underway.temperature(d), ...
                       25*ones(size(underway.temperature(d),1),1), ...      % temp out = 25
                       0, ...
                       0, ...     % depth out = depth in
                       0, ...   % Now using interpolated values
                       0, ...  % Now using interpolated values
                       0, 0, 1, 10, 1, 2, 2);             % NH4, H2S, pH scale, K1K2, KSO4

calculated_pH = DATA(:,3);
calculated_pH(calculated_pH < 0) = NaN;
underway.calculated_pH = NaN(size(underway.dic_discrete));
underway.calculated_pH(d) = calculated_pH;
%% calibrate underway pH data with UW discretes
figure(2343); clf
plot(7.9:.1:8.3, 7.9:.1:8.3, 'b--','HandleVisibility','off')
hold on
scatter(underway.ph, underway.Spec_ph_insituT,45,'k')
scatter(underway.ph, underway.calculated_pH,45,'k^')
%scatter(underway.ph, underway.pHext_tot_ph_calc,45,'r')

% d = ~isnan(underway.Spec_ph_insituT) ;
% % uncomment to use UW vals
% Vrs = underway.vrse(d) ;
% Press = ones(size(underway.datetime_utc(d))) ;
% Temp = underway.temperature(d) ;
% Salt = underway.salinity(d) ;
% k2 = -0.0010700 ; % MFET 005
% specpH_insitu = underway.Spec_ph_insituT(d) ;
% dt = underway.datetime_utc(d) ;
% [k0, ~] = calc_k0_ext(Vrs, Temp, Salt, specpH_insitu, k2);

d = ~isnan(underway.calculated_pH) ;
% uncomment to use CALCULATED UW vals
Vrs = underway.vrse(d) ;
Press = ones(size(underway.datetime_utc(d))) ;
Temp = underway.temperature(d) ;
Salt = underway.salinity(d) ;
k2 = -0.0010700 ; % MFET 005
specpH_insitu = underway.calculated_pH(d) ;
dt = underway.datetime_utc(d) ;
[k0, ~] = calc_k0_ext(Vrs, Temp, Salt, specpH_insitu, k2);

%% calibrate underway pH data
d = bottles.Depth <= 5 ;
calcpH = bottles.calculated_pH(d);

% Find nearest underway timestep for each shallow bottle sample
bottle_times = bottles.Datetime_UTC(d);
[~, idx] = min(abs(underway.datetime_utc - bottle_times'), [], 1);

figure(2343); 
plot(7.9:.1:8.3, 7.9:.1:8.3, 'b--','HandleVisibility','off')
hold on
scatter(underway.ph_corrected(idx), bottles.pH_insitu(d),45,'r')
scatter(underway.ph_corrected(idx), bottles.calculated_pH(d),45,'r^')

% % uncomment to use CTD vals
% Vrs = underway.vrse(idx) ;
% Press = ones(size(underway.datetime_utc(idx))) ;
% Temp = underway.temperature(idx) ;
% Salt = underway.salinity(idx) ;
% k2 = -0.0010700 ; % MFET 005
% specpH_insitu = bottles.pH_insitu(d) ;
% dt = bottles.Datetime_UTC(d);
% [k0, ~] = calc_k0_ext(Vrs, Temp, Salt, specpH_insitu, k2);
%% evaluate k0s
figure(234); clf
plot(underway.datetime_utc, underway.vrse,'.-k')
ylim([-0.92 -0.91])
hold on
yyaxis right
plot(dt, specpH_insitu,'.c', 'MarkerSize',20)
% uw discrete #15 is maybe bad too
% % plot bad (idx 42)
% plot(datetime('08/14/2025 14:13'), specpH_insitu(42),'ro')
%%
[underway.pHext_tot, underway.pHext_free] = calc_pHext(underway.vrse, underway.temperature, underway.salinity, nanmean(k0), k2);

underway.pHext_tot(underway.ph_flag ~=2) = NaN;
underway.pHext_free(underway.ph_flag ~=2) = NaN;

%%
figure
subplot 211
plot(underway.datetime_utc, underway.pHext_tot_ph_calc,'.k')
hold on
plot(underway.datetime_utc, underway.pHext_tot,'.c')
ylim([7.9 9.2])
grid on
legend('WHOI','shawnee')
ylabel('pH')
subplot 212
ylabel('\DeltapH')
grid on
hold on
plot(underway.datetime_utc, underway.pHext_tot_ph_calc - underway.pHext_tot,'.r')

%%
figure(2343); hold on
scatter(underway.pHext_tot(idx), bottles.pH_insitu(d),45,'filled','MarkerFaceColor','k','Marker','^')
scatter(underway.pHext_tot(idx), bottles.calculated_pH(d),45,'filled','Marker','^','MarkerFaceColor','r')

grid on
ylabel('Discrete pH (Total)')
xlabel('mFET pH (Total)')
legend('Spec pH/mFET orig','Calc pH (DIC/TA)/mFET orig','Spec pH/mFET recalc','Calc pH/mFET recalc','location','NW')

xlim([7.9 8.3])
ylim([7.9 8.3])
% 
% data.pH_tot_recalc = underway.pHext_tot;
% writetable(data,'underwayData.csv')
%% plot some stuff
figure(3223);clf
hold on
sgtitle('CTD pH Calibration','fontsize',22)

subplot 121
plot(bottles.pH_sensor_total .* p(1) + p(2), bottles.Depth,'.')
hold on; grid on
plot(bottles.pH_insitu, bottles.Depth,'o')
axis ij 
ylabel('Depth [m]')
xlabel('pH')
legend('Electrode', 'Spec pH','location','SE')

subplot 122
hold on; grid on
   f = ~isnan(bottles.pH_sensor_total) & ~isnan(bottles.pH_insitu) & bottles.Depth > 50;
    X = bottles.pH_sensor_total(f);
    y = bottles.pH_insitu(f);
    [p, stats] = polyfit(X,y, 1);  % Fit a linear model (ax + b)
    xfit = [(min(X)-.1):.1:(max(X)+.1)] ;
    yfit = polyval(p, xfit);  % Get correction values at each temperature

    plot(X,y, 'o')
    plot(xfit,yfit,'--','LineWidth',1,'LineWidth',1,'HandleVisibility','off');
text(7.5,7.8, sprintf('y = %.2fx+%.2f \nR^2 = %.2f', p(1), p(2),stats.rsquared),'fontsize',16)
ylabel('Spec pH')
xlabel('Sensor pH')

bottles.ph = bottles.pH_sensor_total .* p(1) + p(2) ;

%% Find TA/sal relationship
    f = ~isnan(bottles.CTDSAL) & ~isnan(bottles.TA) & bottles.Rhodamine <= 0.14 ;
    X = bottles.CTDSAL(f);
    y = bottles.TA(f);
    [p, stats] = polyfit(X,y, 1);  % Fit a linear model (ax + b)
    xfit = [(min(X)-.1):.1:(max(X)+.1)] ;
    yfit = polyval(p, xfit);  % Get correction values at each temperature

figure(7); clf; hold on; grid on
    scatter(X,y, 45,bottles.CTDTEMP_ITS90(f),'filled')
    c=colorbar;
    c.Label.String = 'Temperature [^oC]';
    plot(xfit,yfit,'--','LineWidth',1)
text(31.65,2268, sprintf('TA = %.2fSAL+%.2f \nR^2 = %.2f', p(1), p(2),stats.rsquared),'fontsize',16)
ylabel('Bottle TALK [\mumol kg^{-1}')
xlabel('Salinity [PSU]')
title('CTD - Below Rho Threshold')
cmocean('haline')

%% calculate LIAR ALK
opts.silicate = bottles.Silicate;  % μmol/kg
opts.phosphate = bottles.Phosphate;  % μmol/kg
opts.verbose = true;  % Print progress
% save ph variable separately 
bottles.ph_sensor_corr = bottles.ph ;
bottles.ph = bottles.pH_insitu;
results = estimate_carbonate_chemistry(bottles, opts);
bottles = results;

%% Plot ALK
figure(3223);clf
hold on
sgtitle('CTD TALK Calibration','fontsize',22)

subplot 121
plot(bottles.TA_estimated, bottles.Depth,'.')
hold on; grid on
plot(bottles.TA, bottles.Depth,'o')
axis ij 
ylabel('Depth [m]')
xlabel('TALK')
legend('LIAR', 'Bottle TA','location','SW')

subplot 122
hold on; grid on
   f = ~isnan(bottles.TA_estimated) & ~isnan(bottles.TA) & bottles.Rhodamine <= 0.14 ;
    X = bottles.TA_estimated(f);
    y = bottles.TA(f);
    [p, stats] = polyfit(X,y, 1);  % Fit a linear model (ax + b)
    xfit = [(min(X)-.1):.1:(max(X)+.1)] ;
    yfit = polyval(p, xfit);  % Get correction values at each temperature

    plot(X,y, 'o')
    plot(xfit,yfit,'--','LineWidth',1,'LineWidth',1,'HandleVisibility','off');
text(2185,2260, sprintf('y = %.4fx+%.4f \nR^2 = %.2f', p(1), p(2),stats.rsquared),'fontsize',16)
ylabel('Bottle TALK')
xlabel('LIAR TA')

LIAR_coeffs = p ;
bottles.TA_estimated_corr = bottles.TA_estimated .* p(1) + p(2);
%% Calculate DIC using corrected LIAR values
% Interpolate silicate and phosphate for each profile
casts = unique(bottles.Cast_number);

% Preallocate arrays for interpolated values
silicate_interp = nan(height(bottles), 1);
phosphate_interp = nan(height(bottles), 1);

for i = 1:length(casts)
    currentProf = bottles.Cast_number == casts(i);
    
    % Extract data for current profile
    sio4 = bottles.Silicate(currentProf);
    po4 = bottles.Phosphate(currentProf);  % Note: typo in original - "Phosphate"
    depth = bottles.Depth(currentProf);
    
    % Find valid (non-NaN) values for interpolation
    valid_sio4 = ~isnan(sio4);
    valid_po4 = ~isnan(po4);
    
    % Interpolate silicate if there are enough valid points
    if sum(valid_sio4) >= 2
        silicate_interp(currentProf) = interp1(depth(valid_sio4), sio4(valid_sio4), ...
                                                depth, 'linear', 'extrap');
    else
        % If not enough points, use mean or fill with NaN
        silicate_interp(currentProf) = mean(sio4, 'omitnan');
    end
    
    % Interpolate phosphate if there are enough valid points
    if sum(valid_po4) >= 2
        phosphate_interp(currentProf) = interp1(depth(valid_po4), po4(valid_po4), ...
                                                 depth, 'linear', 'extrap');
    else
        % If not enough points, use mean or fill with NaN
        phosphate_interp(currentProf) = mean(po4, 'omitnan');
    end
end

% Prepare inputs for CO2SYS
% Input types: 1=TA, 3=pH (NBS scale)
PAR1 = bottles.TA_estimated_corr;  % Total Alkalinity (μmol/kg)
PAR2 = bottles.ph;                  % pH (total scale)
PAR1TYPE = 1;                       % TA
PAR2TYPE = 3;                       % pH

% K1K2 constants: 10 = Lueker et al. (2000) - recommended for seawater
% KSO4 constant: 1 = Dickson (1990)
% pH scale: 4 = Total scale
[DATA, ~, ~] = CO2SYS(PAR1, PAR2, PAR1TYPE, PAR2TYPE, ...
                       bottles.sal, ...
                       bottles.temp, ...
                       bottles.temp, ...      % temp out = temp in
                       bottles.Depth, ...
                       bottles.Depth, ...     % depth out = depth in
                       silicate_interp, ...   % Now using interpolated values
                       phosphate_interp, ...  % Now using interpolated values
                       4, 10, 1);             % pH scale, K1K2, KSO4

% Extract DIC (column 2) and pCO2 (column 4)
bottles.DIC_calculated = DATA(:, 2);
bottles.pCO2_calculated = DATA(:, 4);

        
%% Plot DIC
figure(3223);clf
hold on
sgtitle('CTD DIC Calibration','fontsize',22)

subplot 121
plot(bottles.DIC_calculated, bottles.Depth,'.')
hold on; grid on
plot(bottles.DIC, bottles.Depth,'o')
axis ij 
ylabel('Depth [m]')
xlabel('DIC')
legend('LIAR/CO2SYS', 'Bottle DIC','location','SW')

subplot 122
hold on; grid on
   f = ~isnan(bottles.DIC_calculated) & ~isnan(bottles.DIC) & bottles.Rhodamine <= 0.14 ;
    X = bottles.DIC_calculated(f);
    y = bottles.DIC(f);
    [p, stats] = polyfit(X,y, 1);  % Fit a linear model (ax + b)
    xfit = [(min(X)-.1):.1:(max(X)+.1)] ;
    yfit = polyval(p, xfit);  % Get correction values at each temperature

    plot(X,y, 'o')
    plot(xfit,yfit,'--','LineWidth',1,'LineWidth',1,'HandleVisibility','off');
text(2075,2120, sprintf('y = %.4fx%.4f \nR^2 = %.2f', p(1), p(2),stats.rsquared),'fontsize',16)
ylabel('Bottle DIC')
xlabel('LIAR_{corr} + CO2SYS')

DIC_coeffs = p ;

%% How does CO2SYS perform with the measured variables?

% Prepare inputs for CO2SYS
% Input types: 1=TA, 3=pH (NBS scale)
PAR1 = bottles.TA;  % Total Alkalinity (μmol/kg)
PAR2 = bottles.pH_insitu;                  % pH (total scale)
PAR1TYPE = 1;                       % TA
PAR2TYPE = 3;                       % pH

% K1K2 constants: 10 = Lueker et al. (2000) - recommended for seawater
% KSO4 constant: 1 = Dickson (1990)
% pH scale: 4 = Total scale
[DATA, ~, ~] = CO2SYS(PAR1, PAR2, PAR1TYPE, PAR2TYPE, ...
                       bottles.sal, ...
                       bottles.temp, ...
                       bottles.temp, ...      % temp out = temp in
                       bottles.Depth, ...
                       bottles.Depth, ...     % depth out = depth in
                       bottles.Silicate, ...   % Now using interpolated values
                       bottles.Phosphate, ...  % Now using interpolated values
                       4, 13, 1);             % pH scale, K1K2, KSO4

% Extract DIC (column 2) and pCO2 (column 4)
DIC_calculated = DATA(:, 2);
pCO2_calculated = DATA(:, 4);

figure(3223);clf
hold on
sgtitle('DIC from Bottle TA and Spec pH','fontsize',22)

subplot 121
plot(DIC_calculated, bottles.Depth,'.')
hold on; grid on
plot(bottles.DIC, bottles.Depth,'o')
axis ij 
ylabel('Depth [m]')
xlabel('DIC')
legend('LIAR/CO2SYS', 'Bottle DIC','location','SW')

subplot 122
hold on; grid on
   f = ~isnan(DIC_calculated) & ~isnan(bottles.DIC) & bottles.Rhodamine <= 0.14 ;
    X = DIC_calculated(f);
    y = bottles.DIC(f);
    [p, stats] = polyfit(X,y, 1);  % Fit a linear model (ax + b)
    xfit = [(min(X)-.1):.1:(max(X)+.1)] ;
    yfit = polyval(p, xfit);  % Get correction values at each temperature

    plot(X,y, 'o')
    plot(xfit,yfit,'--','LineWidth',1,'LineWidth',1,'HandleVisibility','off');
text(2075,2120, sprintf('y = %.4fx%.4f \nR^2 = %.2f', p(1), p(2),stats.rsquared),'fontsize',16)
ylabel('Bottle DIC')
xlabel('Calculated DIC')
