function bottles = read_bottle_csv(bottle_file)
%READ_BOTTLE_CSV  Load the LOC02 bottle-cast CSV with explicit column typing.
%   BOTTLES = READ_BOTTLE_CSV(BOTTLE_FILE) reads
%   20260605_LOC02_Bottles_Combined_with_lisst(in).csv (or the same schema)
%   using the same explicit delimitedTextImportOptions as
%   compare_esper_s209.m — detectImportOptions mis-parses this file (blank/
%   duplicate headers, trailing numeric-named LISST columns), so names and
%   types are specified by hand instead.
%
%   Adds/derives:
%     time            - datetime (UTC), from Datetime_UTC
%     Spec_pH_insitu  - Spec_pH (25°C lab value) converted to in-situ T/P
%                       via CO2SYSv3, NaN'd out unless Spec_pH_Flag == 2
%     SA, CT, sigma0  - GSW potential density anomaly from CTD T/S/P, for
%                       isopycnal-based comparisons
%
%   NOTE: ph_ship_calibration.m appends a 115th column, pHext_tot_ph_calc
%   (the all-depth DIC/TA-calculated bottle pH), onto the end of the raw
%   CSV in place. This loader's opts used to hardcode NumVariables=114
%   with ExtraColumnsRule="ignore", which silently DROPPED that column on
%   every read -- confirmed directly: the CSV really has it (115 columns,
%   header position 115) but nothing using read_bottle_csv.m ever saw it.
%   Fixed by declaring the 115th column explicitly below.
%
%   CO2SYSv3 must be on path.

opts = delimitedTextImportOptions("NumVariables", 115, "Encoding", "UTF-8");
opts.DataLines = [2, Inf];
opts.Delimiter = ",";
opts.VariableNames = ["VarName1", "Cast_number", "Rosette_position", "Date", "Time_UTC", "Longitude", "Latitude", "DIC_TA_num", "DIC_TA_rep_num", "pH_num", "Nutrients_num", "Nutrients_rep_num", "FCM_num", "FloCam_num", "Sytox_num", "Chla_num", "PIC_num", "Bsi_num", "Ohmics_num", "Ohmics_num1", "Ohmics_num2", "Metabolites_num", "CTDTEMP_ITS90", "Depth", "CTDSAL", "CTDOXY", "CTDPRES", "Rhodamine", "Chl_a_sensor", "Turbidity", "LISST_MD_Raw", "LISST_MD_Raw_Flag", "LISST_TVC_Raw", "LISST_TVC_Raw_Flag", "pH_NBS_measuredElectrode", "timeS", "Conductivity", "Scan", "Nitrate_and_Nitrite", "Ammonium", "Phosphate", "Silicate", "Nutrients_Flag", "Particulate_Inorganic_Carbon", "PIC_Flag", "Particulate_Total_Carbon", "TC_Flag", "TC_13CVPDB", "TC_13CVPDB_Flag", "bSi", "bSi_Flag", "DIC", "DIC_StdDev", "DIC_Flag", "Delta_C13_DIC", "Delta_C13_DIC_StdDev", "Delta_C13_DIC_Flag", "TA", "TA_stdDev", "TA_Flag", "Spec_pH", "Spec_pH_Flag", "Sytox_Cells", "Sytox_percent_pos", "Datetime_UTC", "Flocam_diatom", "Flocam_dino", "Flocam_particles", "Total_Chlorophyll_ug_L", "Total_Chlorophyll_Flag", "Total_Phaeopigment_ug_L", "Total_Phaeopigment_Flag", "depth_bin", "UpcastDowncastcast", "VarName75", "VarName76", "VarName77", "VarName78", "VarName79", "VarName80", "VarName81", "VarName82", "VarName83", "VarName84", "VarName85", "VarName86", "VarName87", "VarName88", "VarName89", "VarName90", "VarName91", "VarName92", "VarName93", "VarName94", "VarName95", "VarName96", "VarName97", "VarName98", "VarName99", "VarName100", "VarName101", "VarName102", "VarName103", "VarName104", "VarName105", "VarName106", "VarName107", "VarName108", "VarName109", "VarName110", "lisst_depth", "lisst_size", "lisst_ppm", "count", "pHext_tot_ph_calc"];
opts.VariableTypes = ["double", "double", "double", "datetime", "datetime", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "datetime", "double", "double", "double", "double", "double", "double", "double", "double", "categorical", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double"];
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";
opts = setvaropts(opts, "UpcastDowncastcast", "EmptyFieldRule", "auto");
opts = setvaropts(opts, "Date", "InputFormat", "MM/dd/yyyy", "DatetimeFormat", "preserveinput");
opts = setvaropts(opts, "Time_UTC", "InputFormat", "HH:mm:ss", "DatetimeFormat", "preserveinput");
opts = setvaropts(opts, "Datetime_UTC", "InputFormat", "MM/dd/yyyy HH:mm", "DatetimeFormat", "preserveinput");

bottles = readtable(bottle_file, opts);
bottles.Spec_pH(bottles.Spec_pH_Flag ~= 2) = NaN;   % NaN ~= 2 is true, so blanks drop out too
bottles.time = bottles.Datetime_UTC;
bottles.time.TimeZone = 'UTC';

% Spec_pH is measured at 25°C in the lab — convert to in-situ T/P via
% CO2SYSv3 before comparing against the gliders/LRAUV (already in-situ).
bottles.Silicate  = double(bottles.Silicate);
bottles.Phosphate = double(bottles.Phosphate);
trex = CO2SYSv3(bottles.TA, bottles.Spec_pH, 1, 3, bottles.CTDSAL, ...
                25, bottles.CTDTEMP_ITS90, 0, bottles.CTDPRES, ...
                bottles.Silicate, bottles.Phosphate, 0, 0, 1, 10, 1, 2, 2);
trex = standardizeMissing(trex, -999);
bottles.Spec_pH_insitu = trex(:, 21);

% sigma0 from CTD T/S/P, for isopycnal-based comparisons
bottles.SA     = gsw_SA_from_SP(bottles.CTDSAL, bottles.CTDPRES, bottles.Longitude, bottles.Latitude);
bottles.CT     = gsw_CT_from_t(bottles.SA, bottles.CTDTEMP_ITS90, bottles.CTDPRES);
bottles.sigma0 = gsw_sigma0(bottles.SA, bottles.CT);

end
