%% --- Setup ---
close all; clear all;

%% Load data
%load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/allValuesSVS_off_POP1.mat');
%load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/Treviso_allResultsSVS_off.mat');
%load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/Babinski_allResultsSVS_off_WS.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/IDASPE_allResultsSVS_off.mat');

% patientNumber = string({ ...
% 'GLIOMRS_01'
% 'GLIOMRS_02'
% 'GLIOMRS_03'
% 'GLIOMRS_04'
% 'GLIOMRS_05'
% 'GLIOMRS_06'
% 'GLIOMRS_07'
% 'GLIOMRS_08'GLIOMRS_POP1_with_metadata.mat
% 'GLIOMRS_11'
% 'GLIOMRS_12'
% 'GLIOMRS_13'
% 'GLIOMRS_14'
% 'GLIOMRS_15'
% 'GLIOMRS_16'
% 'GLIOMRS_17'
% 'GLIOMRS_18'
% 'GLIOMRS_19'
% 'GLIOMRS_21'
% 'GLIOMRS_22'
% 'GLIOMRS_23'
% 'GLIOMRS_24'
% 'GLIOMRS_25'GLIOMRS_POP1_with_metadata.mat
% 'GLIOMRS_26'
% 'GLIOMRS_27'
% 'GLIOMRS_28'
% 'GLIOMRS_29'
% 'GLIOMRS_30'
% 'GLIOMRS_31'
% 'GLIOMRS_33'
% 'GLIOMRS_34'
% 'GLIOMRS_35'
% 'GLIOMRS_36'
% 'GLIOMRS_37'
% 'GLIOMRS_42'
% 'GLIOMRS_43'
% 'GLIOMRS_45'
% 'GLIOMRS_46'
% 'GLIOMRS_50'
% 'GLIOMRS_52'
% 'GLIOMRS_54'
% 'GLIOMRS_57'
% 'GLIOMRS_59'
% 'GLIOMRS_64'
% 'GLIOMRS_66'patientNumber
% 'GLIOMRS_67'
% 'GLIOMRS_68'
% 'GLIOMRS_71'
% }');
% 
% Codelation = [1;0;0;0;0;0;1;1;0;0;0GLIOMRS_POP1_with_metadata.mat;1;1;0;1;0;1;1;1;0;1;1;0;0;1;0;1;0;1;1;1;0;0;1;0;1;1;0;0;0;1;0;1;0;0;0;0];
% 
% Age = [ ...
% 56;27;57;31;26;46;48;31;38;74;57;25;32;34;44;53;NaN;49;48;58;72;31;48;37;33;49;46;51;34;49;32;65;30;44;57;46;39;41;66;66;53;19;29;74;NaN;56;87];
% 
% Sex = string({ ...
% 'M'
% 'F'patientNumber
% 'M'
% 'M'
% 'M'
% 'F'
% 'M'
% 'M'
% 'M'
% 'F'
% 'M'
% 'M'patientNumber
% 'F'
% 'M'
% 'M'
% 'M'
% 'NaN'
% 'M'
% 'M'
% 'M'
% 'M'
% 'M'
% 'F'
% 'F'
% 'F'
% 'F'patientNumber
% 'F'
% 'M'
% 'M'
% 'M'
% 'M'
% 'F' '
% 'F'
% 'M'
% 'F'GLIOMRS_POP1_with_metadata.mat
% 'M'
% 'F'patientNumber
% 'M'
% 'M'
% 'M'
% 'F' '
% 'F'
% 'M'patientNumber
% 'M'
% 'NaN'
% 'M'
% 'F'
% });
% % Convert to column vectors (N×1)
% patientNumber = patientNumber(:);
% Codelation    = Codelation(:);
% Age           = Age(:);
% Sex           = Sex(:);
% 
% % Now create the table safely
% GLIOMRS = table(patientNumber, Codelation, Age, Sex);
% 
% 
% 
% %% SAFE COPY
% GLIOMRS_POP1_metadata = allValues_SVS_off_POP1;
%  '
% %% Add metadata to GLIOMRS_POP1_metadata using patientNumber '
% for i = 1:numel(GLIOMRS_POP1_metadata)
%     id = string(GLIOMRS_POP1_metadata(i).patientNumber);
%     idx = find(GLIOMRS.patientNumber == id);
% 
%     if isempty(idx)
%         % Subject not in GLIOMRS metadata
%         GLIOMRS_POP1_metadata(i).Codelation = NaN;
%         GLIOMRS_POP1_metadata(i).Age        = NaN;
%         GLIOMRS_POP1_metadata(i).Sex        = "";
%     else
%         % Assign metadata
%         GLIOMRS_POP1_metadata(i).Codelation = GLIOMRS.Codelation(idx);
%         GLIOMRS_POP1_metadata(i).Age        = GLIOMRS.Age(idx);
%         GLIOMRS_POP1_metadata(i).Sex        = GLIOMRS.Sex(idx);
%     end
% end
% 
% % Example path (replace with your desired folder and filename)
% savePath = '/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/GLIOMRS_POP1_with_metadata.mat';
% 
% % Save the table
% save(savePath, 'GLIOMRS_POP1_metadata');


%% BAB

% patientNumber = string({ ...
% 'BAB_02'; 'BAB_03'; 'BAB_04'; 'BAB_06'; 'BAB_07'; 'BAB_09'; 'BAB_13'; 'BAB_17'; ...
%     'BAB_18'; 'BAB_19'; 'BAB_20'; 'BAB_21'; 'BAB_22'; 'BAB_24'; 'BAB_29'; 'BAB_30' ...
% }');
% 
% Codelation = [0;1;0;0;1;0;1;1;0;1;0;1;0;0;1;0];
% 
% Age = [ ...
% 26;46;37;48;43;51;29;23;42;39;53;25;36;56;20;83];
% 
% Sex = string({ ...
% 'F'; 'M'; 'M'; 'M'; 'M'; 'F'; 'F'; 'F'; 'M'; 'F'; 'F'; 'M'; 'F'; 'F'; 'M'; 'M' ...
% });
% % Convert to column vectors (N×1)
% patientNumber = patientNumber(:);
% Codelation    = Codelation(:);
% Age           = Age(:);
% Sex           = Sex(:);
% 
% % Now create the table safely '
% BABINSKI = table(patientNumber, Codelation, Age, Sex);
% 
% 
% 
% %% SAFE COPY
% BABINSKI_with_metadata = BAB_allValues_SVS_off_ws;
%  '
% %% Add metadata to GLIOMRS_POP1_metadata using patientNumber
% for i = 1:numel(BABINSKI_with_metadata)
%     id = string(BABINSKI_with_metadata(i).patientNumber);
%     idx = find(BABINSKI.patientNumber == id);
% BABINSKI
%     if isempty(idx)
%         % Subject not in GLIOMRS metadata
%         BABINSKI_with_metadata(i).Codelation = NaN;
%         BABINSKI_with_metadata(i).Age        = NaN; '
%         BABINSKI_with_metadata(i).Sex        = "";
%     else '
%         % Assign metadata
%         BABINSKI_with_metadata(i).Codelation = BABINSKI.Codelation(idx);
%         BABINSKI_with_metadata(i).Age        = BABINSKI.Age( 'idx);
%         BABINSKI_with_metadata(i).Sex        = BABINSKI.Sex(idx);
%     end
% end
% 
% % Example path (replace with your desired folder and filename)
% savePath = '/network/iss/cenir/analyse/irm/users/francesca. 'ravera/molecular_GBM/BABINSKI_with_metadata_ws.mat';
% 
% % Save the table
% save(savePath, 'BABINSKI_with_metada 'ta');
% 

%% IDASPE
patientNumber = [...
    "IDASPE_PA03_MLBM", ...
    "IDASPE_PA04_LC", ...
    "IDASPE_PA05_VS", ...
    "IDASPE_PA06_VP", ...
    "IDASPE_PA09_ZA", ...
    "IDASPE_PA10_RV", ...
    "IDASPE_PA19_LO", ...
    "IDASPE_PA21_HC", ...
    "IDASPE_PA24_DL", ...
    "IDASPE_PA25_TA", ...
    "IDASPE_PA26_JD", ...
    "IDASPE_PA27_JR", ...
    "IDASPE_PA29_MS", ...
    "IDASPE_PA30_LGS", ...
    "IDASPE_PA32_SR", ...
    "IDASPE_PA33_AC", ...
    "IDASPE_PA34_BL", ...
    "IDASPE_PA34_IDH1", ...
    "IDASPE_PA35_BG", ...
    "IDASPE_PA35_SP", ...
    "IDASPE_PA36_MC", ...
    "IDASPE_PA40_ME", ...
    "IDASPE_PA42_DE", ...
    "IDASPE_PA42_TS" ...
];


Codelation = [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, ...
    1, 1, 0, 0, 0, 1, 0, 0, 0, 0, ...
    0, 0, 1, 1];

Age = [ 49, 32, 45, 39, 32, 25, 47, 45, 55, 29, ...
    31, 53, 27, 30, 33, 38, 64, 21, 33, 47, ...
    31, 40, 49, 51 ...
];

Sex = string({'F', 'F', 'M', 'M', 'M', 'F', 'M', 'F', 'M', 'F', ...
    'M', 'NaN', 'F', 'M', 'M', 'F', 'F', 'M', 'M', 'F', ...
    'F', 'M', 'M', 'F' ...
});
% Convert to column vectors (N×1)
patientNumber = patientNumber(:);
Codelation    = Codelation(:);
Age           = Age(:);
Sex           = Sex(:);

% Now create the table safely
IDASPE = table(patientNumber, Codelation, Age, Sex);



%% SAFE COPY
IDASPE_with_metadata = allValues_SVS_IDASPE;


%% Add metadata to GLIOMRS_POP1_metadata using patientNumber
for i = 1:numel(IDASPE_with_metadata)
    id = string(IDASPE_with_metadata(i).patientNumber);
    idx = find(strcmp(IDASPE.patientNumber, id));

    if isempty(idx)
        % Subject not in GLIOMRS metadata
        IDASPE_with_metadata(i).Codelation = NaN;
        IDASPE_with_metadata(i).Age        = NaN;
        IDASPE_with_metadata(i).Sex        = "";
    else
        % Assign metadata
        IDASPE_with_metadata(i).Codelation = IDASPE.Codelation(idx);
        IDASPE_with_metadata(i).Age        = IDASPE.Age(idx);
        IDASPE_with_metadata(i).Sex        = IDASPE.Sex(idx);
    end
end

% Example path (replace with your desired folder and filename)
% savePath = '/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/IDASPE_with_metadata.mat';
% 
% % Save the table
% save(savePath, 'IDASPE_with_metadata');
