%% --- Setup ---
close all; clear all;

%% Load data (from organise_dataset.m and SVS_READ_COORD.mat)
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/GLIOMRS_POP1_with_metadata.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/TREVISO_with_metadata.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/BABINSKI_with_metadata_ws.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/IDASPE_with_metadata.mat');


use_all = 0;

if use_all
    combinedStruct = [GLIOMRS_POP1_metadata, TREVISO_with_metadata, BABINSKI_with_metadata, IDASPE_with_metadata];

    molecular_GBM = {'GLIOMRS_12', 'GLIOMRS_18','GLIOMRS_23','GLIOMRS_26','GLIOMRS_36','GLIOMRS_54','GLIOMRS_71','GLIOMRS_68', 'BAB_06', 'BAB_20', 'BAB_24', 'BAB_30', 'IDASPE_PA19_LO', 'IDASPE_PA34_BL'};
    std_GBM       = {'GLIOMRS_06', 'GLIOMRS_66', 'TREVISO_07', 'TREVISO_11', 'TREVISO_13', 'TREVISO_17', 'TREVISO_18', 'TREVISO_19', 'TREVISO_20','TREVISO_05', 'IDASPE_PA40_ME'};
else 
    combinedStruct = GLIOMRS_POP1_metadata;
    molecular_GBM = {'GLIOMRS_excludedSubs12', 'GLIOMRS_18','GLIOMRS_23','GLIOMRS_26','GLIOMRS_36','GLIOMRS_54','GLIOMRS_71','GLIOMRS_68'};
    std_GBM       = {'GLIOMRS_06', 'GLIOMRS_66'};
end



excludedSubs = { 'TREVISO_08',excludedSubs 'GLIOMRS_19', 'GLIOMRS_67', 'TREVISO_05' , 'IDASPE_PA34_IDH1' };  


outFolder = '/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/PLOT_ML_model';
if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

fprintf('Total subjects: %d\n', length(combinedStruct));

%% --- Define groups ---
allPatientNumbers = {combinedStruct.patientNumber};

groupIndices{1} = find(ismember(allPatientNumbers, molecular_GBM)); % Molecular GBM
groupIndices{2} = find(ismember(allPatientNumbers, std_GBM));       % Standard GBM
groupIndices{3} = find(~ismember(allPatientNumbers, [molecular_GBM, std_GBM, excludedSubs])); % Others

fprintf('Number of subjects in each group:\n');
fprintf(' - Molecular GBM: %d\n', numel(groupIndices{1}));
fprintf(' - Standard GBM:  %d\n', numel(groupIndices{2}));
fprintf(' - IDH mutant:        %d\n', numel(groupIndices{3}));


% --- Metabolites to use ---
metList = {'Cr+PCr','Ins','Glu+Gln','NAA+NAAG','Lip13a','PCho+GPC', '2HG'};
topMetIdx = [1 2 3]; % indices of top 3 metabolites

% --- QC threshold ---
fwhm_threshold = 0.0651;

%% --- Step 1: Select subjects for binary classification ---
% 1=Mol-GBM;     2=Histo-GBM;   3=IDH-mutant
group_A = 1;
group_B = 3;
binaryGroups = [group_A, group_B]; 
groupNames = ["Mol-GBM", "Histo-GBM", "IDH-mutant"];

X = [];
validSubjects = [];

for i = 1:numel(combinedStruct)
    sub = combinedStruct(i);
    
    % Skip manual exclusions
    if ismember(sub.patientNumber, excludedSubs)
        continue;
    end
    
    % Skip if FWHM too high
    if ~isfield(sub,'FWHM') || sub.FWHM > fwhm_threshold
        disp('skip');
        continue;
    end
    
    % Determine subject group
    subGroup = 0;
    for g = 1:numel(groupIndices)
        if ismember(sub.patientNumber, allPatientNumbers(groupIndices{g}))
            subGroup = g;
            break;
        end
    end
    
    % Skip if not in binary groups
    if ~ismember(subGroup, binaryGroups)
        continue;
    end
    
    validSubjects = [validSubjects; i];
    
    % --- Basic features ---
    row = zeros(1, 2 + numel(metList));
    row(1) = sub.Age;
    row(2) = double(sub.Sex == "M");
   % row(3) = sub.Codelation;
    
    % --- Metabolite concentrations ---
    for m = 1:numel(metList)
        metName = metList{m};
        
        denNames = {};
        metTable = sub.metabolites;
        
        idxNum = strcmp(metTable.Met, metName);
        numConc = NaN;
        if any(idxNum)
            numConc = metTable.Conc(idxNum);
            crlb_met = metTable.SD(idxNum);
        end
        if strcmp(metName, {'2HG'})
            conc = crlb_met;
        else
            conc = numConc;
        end
        row(2 + m) = conc;
    end
    
    X = [X; row];
end

fprintf('Number of subjects after QC and manual exclusions: %d\n', numel(validSubjects));

%% --- Step 2: Build binary labels ---
Y = zeros(numel(validSubjects),1); 
for i = 1:numel(validSubjects)
    subID = validSubjects(i);
    if ismember(subID, groupIndices{group_A})  % Molecular GBM
        Y(i) = 1;
    else
        Y(i) = 0;
    end
end

%% --- Step 3: Impute missing values ---
for j = 1:size(X,2)
    X(isnan(X(:,j)), j) = nanmean(X(:,j));
end

%% --- Step 4: Standardize features ---

%featureNames = [{'Age','Sex','Codeletion'}, metList];
featureNames = [{'Age','Sex'}, metList];

%% --- Step 5: Random Forest for feature importance ---
numTrees = 500;
rfModel_bin = TreeBagger(numTrees, X, Y, ...
    'Method','classification', ...
    'OOBPrediction','On', ...
    'OOBPredictorImportance','On');

imp_bin = rfModel_bin.OOBPermutedPredictorDeltaError;

% Print sorted feature importance
[imp_sorted, idx] = sort(imp_bin,'descend');
fprintf('\nFeature importance (descending):\n');
for i = 1:length(imp_sorted)
    fprintf('%s: %.4f\n', featureNames{idx(i)}, imp_sorted(i));
end

% Plot
figure; 
bar(imp_sorted);
xticks(1:length(imp_sorted));
xticklabels(featureNames(idx));
xtickangle(45);
ylabel('Predictor Importance (OOB Permuted Delta Error)');
title('Feature Importance - Binary Random Forest (molGBM vs IDH-mutant)');



%% ===============================
%% Elastic-Net Feature Relevance (GBM vs IDH-mutant)
%% ===============================


Y_bin = Y;                     
alpha_value = 0.5;             % Elastic-Net mixing (0=ridge, 1=lasso)


X_std = zscore(X);

% --- Step : Fit Elastic-Net with CV ---
[B, FitInfo] = lassoglm(X_std, Y_bin, 'binomial', ...
                        'Alpha', alpha_value, ...
                        'CV', 10, ...           % 10-fold CV
                        'Standardize', false);   % already standardized

% --- Step : Select lambda_min ---
if isfield(FitInfo,'IndexMinDeviance')
    idxLambda = FitInfo.IndexMinDeviance;
elseif isfield(FitInfo,'Deviance')
    [~, idxLambda] = min(FitInfo.Deviance);
elseif isfield(FitInfo,'MSE')
    [~, idxLambda] = min(FitInfo.MSE);
else
    error('Cannot find CV error field in FitInfo');
end

coef = B(:, idxLambda);                 % feature coefficients
intercept = FitInfo.Intercept(idxLambda);

% --- Step : Display non-zero coefficients ---
fprintf('\n=== Elastic-Net Selected Features (λ_min) ===\n');
for i = 1:length(featureNames)
    if coef(i) ~= 0
        fprintf('%-12s : %+0.4f\n', featureNames{i}, coef(i));
    end
end

% --- Step : Sort coefficients by absolute value for plotting ---
[~, idxSort] = sort(abs(coef), 'descend');
coef_sorted = coef(idxSort);
features_sorted = featureNames(idxSort);

% --- Step 6: Bar plot (positive vs negative color) ---
figure('Color','w');
hold on;
% --- Dummy bars for legend ---
hPos = bar(nan, nan, 'FaceColor', [0.2 0.6 0.8]); % positive = blue
hNeg = bar(nan, nan, 'FaceColor', [0.8 0.3 0.3]); % negative = red

for i = 1:length(coef_sorted)
    if coef_sorted(i) >= 0
        bar(i, coef_sorted(i), 'FaceColor', [0.2 0.6 0.8]);  % positive
    else
        bar(i, coef_sorted(i), 'FaceColor', [0.8 0.3 0.3]);  % negative
    end
end
hold off;
xticks(1:length(features_sorted));
xticklabels(features_sorted);
xtickangle(45);
ylabel('Elastic-Net Coefficient');
title(sprintf('Elastic-Net Feature Importance: %s vs %s ', ...
    groupNames{group_A}, groupNames{group_B}));

% --- Legend for which group is positive ---
if group_A == 1
    legendText = 'Positive = Mol-GBM';
elseif group_A == 2
    legendText = 'Positive = Histo-GBM';
elseif group_A == 3
    legendText = 'Positive = IDH-mutant';
end


legend( ...
    [hPos hNeg], ...
    { ...
        sprintf('%s (positive coefficients)', groupNames{group_A}), ...
        sprintf('%s (negative coefficients)', groupNames{group_B}) ...
    }, ...
    'Location', 'best' ...
);

hold off;

pdfName = sprintf('%s/elasticnet_%s_vs_%s.pdf', ...
    outFolder, groupNames{group_A}, groupNames{group_B});

%saveas(gcf, pdfName);


%% --- Step 7: Histograms of top features ---
% Take top 3 features by absolute coefficient
topN = 3;
topFeatures = features_sorted(1:topN);

figure('Color','w');
for i = 1:topN
    subplot(1, topN, i);
    idxFeature = find(strcmp(featureNames, topFeatures{i}));
    histogram(X_std(Y_bin==0, idxFeature), 'FaceColor', [0.2 0.6 0.8], 'EdgeColor','k'); hold on;
    histogram(X_std(Y_bin==1, idxFeature), 'FaceColor', [0.8 0.3 0.3], 'EdgeColor','k');
    xlabel(topFeatures{i});
    ylabel('Count');
    legend({'IDH-mutant','Mol-GBM'}, 'Location','Best');
    title(sprintf('Distribution of %s', topFeatures{i}));
    grid on;
end
sgtitle('Top Elastic-Net Features by Class');

%% CRLB
% % --- Step 0: Setup ---
% metList = "Cr+PCr";
% groupNames = {"Mol-GBM", "Histo-GBM", "IDH-mutant"};
% 
% % Initialize CRLB storage per group
% CRLB_all = cell(numel(groupNames), 1);
% for g = 1:numel(groupNames)
%     CRLB_all{g} = nan(0, numel(metList));  % rows=subjects, cols=metabolites
% end
% 
% % --- Step 1: Collect CRLB for each subject ---
% for i = 1:numel(combinedStruct)
%     sub = combinedStruct(i);
%     
%     % Skip manual exclusions
%     if ismember(sub.patientNumber, excludedSubs)
%          fprintf('skipping %s',sub.patientNumber )
%         continue;
%     end
%     
%     % Skip if FWHM too high
%     if ~isfield(sub,'FWHM') || sub.FWHM > fwhm_threshold
%        
%         continue;
%     end
%     
%     % Determine subject group
%     subGroup = 0;
%     for g = 1:numel(groupIndices)
%         if ismember(sub.patientNumber, allPatientNumbers(groupIndices{g}))
%             subGroup = g;  % 1=Mol, 2=Histo, 3=IDH-mut
%             break;
%         end
%     end
%     if subGroup == 0
%         continue;  % skip if not in any group
%     end
%     
%     % --- Extract CRLB for metabolites ---
%     crlb_row = nan(1, numel(metList));
%     metTable = sub.metabolites;
%     
%     for m = 1:numel(metList)
%         metName = metList{m};
%         idxNum = strcmp(metTable.Met, metName);
%         if any(idxNum)
%             crlb_met = metTable.SD(idxNum);
%         else
%             crlb_met = NaN;
%         end
%         crlb_row(m) = crlb_met;   % use CRLB for all
%     end
%     
%     CRLB_all{subGroup} = [CRLB_all{subGroup}; crlb_row];
% end




%% --- Step 3: Print mean and median for each metabolite and each group ---
% fprintf('\n===== CRLB STATISTICS PER GROUP =====\n\n');
% 
% for g = 1:numel(groupNames)
%     fprintf('--- %s ---\n', groupNames{g});
%     data = CRLB_all{g};
% 
%     for m = 1:numel(metList)
%         values = data(:,m);
%         values = values(~isnan(values));  % remove NaN
%         
%         if isempty(values)
%             fprintf('%-12s : No data\n', metList{m});
%         else
%             mean_val = mean(values);
%             median_val = median(values);
%             min_val = min(values);
%             max_val = max(values);
%             fprintf('%-12s | mean = %7.2f | min = %7.2f | max = %7.2f | median = %7.2f | n = %3d\n', ...
%         metList{m}, mean_val, min_val, max_val, median_val, numel(values));
% 
%         end
%     end
%     fprintf('\n');
% end
% 

