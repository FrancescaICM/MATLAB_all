close all; clear all;


load('/network/iss/cenir/analyse/irm/users/francesca.ravera/SVS/allResultsSVS_diff_new.mat');

% 
% for s = 1:numel(allValues_SVS_diff_new)
%     subName = allValues_SVS_diff_new(s).subName;
%     mets    = allValues_SVS_diff_new(s).metabolites;
% 
%     % Find Cth
%     idxCth = strcmp(mets.Met, "Cth");
%     if any(idxCth)
%         CthConc = mets.Conc(idxCth);
%         CthSD   = mets.SD(idxCth);
%         CthDetected = CthSD < 20;   % detection criterion
%     else
%         CthConc = NaN;
%         CthSD   = NaN;
%     end
% 
%     % Find 2HG
%     idx2HG = strcmp(mets.Met, "2HG");
%     if any(idx2HG)
%         HGConc = mets.Conc(idx2HG);
%         HGSD   = mets.SD(idx2HG);
%         detected = HGSD < 20;   % detection criterion
%     else
%         HGConc = NaN;
%         HGSD   = NaN;
%         detected = false;
%     end
% 
%     % Print results
%     fprintf('\nSubject: %s\n', subName);
%     fprintf('  Cth: Conc = %.3f, CRLB = %.1f%% -> %s\n', ...
%             CthConc, CthSD, ternary(CthDetected, 'DETECTED', 'NOT detected'));
%     fprintf('  2HG: Conc = %.3f, CRLB = %.1f%% -> %s\n', ...
%             HGConc, HGSD, ternary(detected, 'DETECTED', 'NOT detected'));
% end



% ---- Define whitelist prefixes ----
whitelist = { ...
'2023_03_20_GLIOMRS_01_RC_POP1'
'2023_04_13_GLIOMRS_04_PM_V1'
'2023_04_24_GLIOMRS_05_CM_V1'
'2023_05_15_GLIOMRS_03_YY_V1'
'2023_06_20_GLIOMRS_07_DM_V1'
'2023_06_27_GLIOMRS_08_MQ_V1'
'2023_07_13_GLIOMRS_09_SR_V1_POP2'
'2023_08_09_GLIOMRS_11_TY_V1'
'2023_09_05_GLIOMRS_14_ST_V1'
'2023_09_18_GLIOMRS_15_PG_V1'
'2023_09_26_GLIOMRS_16_EA_V1'
'2023_10_26_GLIOMRS_17_MS_V1'
'2023_10_30_GLIOMRS_18_TB_V1'
'2023_11_13_GLIOMRS_20_DC_V1'
'2023_11_14_GLIOMRS_21_LD_V1'
'2023_12_04_GLIOMRS_23_GV_POP1'
'2023_12_19_GLIOMRS_25_BV_V1'
'2023_12_19_GLIOMRS_26_MD_V1'
'2024_01_17_GLIOMRS_30_WY_POP1_V1'
'2024_01_23_GLIOMRS_29_SJ_V1'
'2024_04_15_GLIOMRS_36_PV_V1'
'2024_06_10_GLIOMRS_40_LR_V1_POP2'
'2024_09_30_GLIOMRS_42_TC_V1'
'2025_01_16_GLIOMRS_46_PA_V1'
'2025_02_10_GLIOMRS_49_HT_V1'
'2025_02_13_GLIOMRS_50_RC_V1'
'2025_02_26_GLIOMRS_51_BA_V1_POP2'
'2025_03_10_GLIOMRS_54_SF_V1'
'2025_03_20_GLIOMRS_56_MR_V1_POP2'
'2025_03_27_GLIOMRS_57_CC_V1'
'2025_03_31_GLIOMRS_60_MM_V1_POP2'
'2025_04_03_GLIOMRS_56_MR_V2_POP2'
'2025_04_09_GLIOMRS_64_PU_V1'
'2025_04_15_GLIOMRS_60_MM_V2_POP2'
'2025_04_16_GLIOMRS_65_LJ_V1_POP2'
'2025_04_17_GLIOMRS_61_SM_V2_POP2'
'2025_04_22_GLIOMRS_66_IA_V1'};

% ---- Filter allValues_SVS_diff_new by prefix match ----
allNames = string({allValues_SVS_diff_new.subName});
keepMask = false(size(allNames));

for w = 1:numel(whitelist)
    keepMask = keepMask | startsWith(allNames, whitelist{w});
end

filteredResults = allValues_SVS_diff_new(keepMask);
FWHM_avg = [];

% ---- Preallocate arrays ----
nSub = numel(filteredResults);
subjectNames   = strings(nSub,1);
subjectNumber   = strings(nSub,1);
Cth_detected   = false(nSub,1);
HG2_detected   = false(nSub,1);

for s = 1:nSub
    subjectNames(s) = filteredResults(s).subName;
    subjectNumber(s) = filteredResults(s).patientNumber;
    mets = filteredResults(s).metabolites;
    FWHM_svs = filteredResults(s).FWHM;
    % ---- Cth ----
    idxCth = strcmp(mets.Met, "Cth");
    if any(idxCth) && FWHM_svs<0.1
        Cth_detected(s) = mets.SD(idxCth) < 20;
    end

    % ---- 2HG ----
    idx2HG = strcmp(mets.Met, "2HG");
    if any(idx2HG) && FWHM_svs<0.1
        HG2_detected(s) = mets.SD(idx2HG) < 20;

    end

    if  FWHM_svs<0.1 && FWHM_svs~=0
        FWHM_avg(s) = FWHM_svs;
    end
end

% ---- Build summary table ----
summaryTable = table(subjectNumber, Cth_detected, HG2_detected);

% ---- Display ----
disp(summaryTable);
writetable(summaryTable, 'SVS_2HG_Cth_detection_lw_new.csv');
avf_fwhm=mean(nonzeros(FWHM_avg))

%% Helper inline ternary operator
function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
