%% --- Setup ---
close all; clear all;

%% Load data
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/GLIOMRS_POP1_with_metadata.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/TREVISO_with_metadata.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/BABINSKI_with_metadata_ws.mat');

use_Treviso_and_bab = true;

if use_Treviso_and_bab
    combinedStruct = [GLIOMRS_POP1_metadata, TREVISO_with_metadata, BABINSKI_with_metadata];

    molecular_GBM = {'GLIOMRS_12', 'GLIOMRS_18','GLIOMRS_23','GLIOMRS_26','GLIOMRS_36','GLIOMRS_54','GLIOMRS_71','GLIOMRS_68', 'BAB_06', 'BAB_20', 'BAB_24', 'BAB_30'};
    std_GBM       = {'GLIOMRS_06', 'GLIOMRS_66', 'TREVISO_07', 'TREVISO_11', 'TREVISO_13', 'TREVISO_17', 'TREVISO_18', 'TREVISO_19', 'TREVISO_20','TREVISO_05'};
else 
    combinedStruct = allValues_SVS_off_POP1;
    molecular_GBM = {'GLIOMRS_12', 'GLIOMRS_18','GLIOMRS_23','GLIOMRS_26','GLIOMRS_36','GLIOMRS_54','GLIOMRS_71','GLIOMRS_68'};
    std_GBM       = {'GLIOMRS_06', 'GLIOMRS_66'};
end

excludedSubs = { 'TREVISO_08', 'GLIOMRS_19', 'GLIOMRS_67' };   %should be mutant
 metList = {'NAA+NAAG','PCho+GPC','Cr+PCr','Glu+Gln','Ins', 'Lip13a','Lip13b'};
% 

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


metName_plot = metList; % optional names for plotting

% QC threshold
fwhm_threshold = 0.065;

%% --- Step 1: Filter subjects for binary classification ---
%% --- Step 1: Select subjects for binary classification ---
binaryGroups = [1, 3]; % 1=Molecular GBM, 3=IDH mutant

X = [];
validSubjects = [];

% allPatientNumbers assumed already defined
for i = 1:numel(combinedStruct)
    sub = combinedStruct(i);
    
    % Skip manual exclusions
    if ismember(sub.patientNumber, excludedSubs)
        continue;
    end
    
    % Skip if FWHM too high
    if ~isfield(sub,'FWHM') || sub.FWHM > fwhm_threshold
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
    row = zeros(1, 3 + numel(metList));
    row(1) = sub.Age;
    row(2) = double(sub.Sex == "M");
    row(3) = sub.Codelation;
    
    % --- Metabolite concentrations ---
    for m = 1:numel(metList)
        metName = metList{m};
        
        % Check if ratio
        if contains(metName, '/')
            parts = split(metName, '/');
            numName = strtrim(parts{1});
            denNames = strtrim(parts(2:end));
            isRatio = true;
        else
            numName = metName;
            denNames = {};
            isRatio = false;
        end
        
        metTable = sub.metabolites;
        
        % Numerator
        idxNum = strcmp(metTable.Met, numName);
        numConc = NaN;
        if any(idxNum)
            numConc = metTable.Conc(idxNum);
        end
        
        % Denominator(s) for ratio
        if isRatio
            conc = numConc;
            for d = 1:numel(denNames)
                idxDen = strcmp(metTable.Met, denNames{d});
                denConc = NaN;
                if any(idxDen)
                    denConc = metTable.Conc(idxDen);
                end
                conc = conc / denConc;
            end
        else
            conc = numConc;
        end
        
        row(3 + m) = conc;
    end
    
    X = [X; row];
end

fprintf('Number of subjects after QC and manual exclusions: %d\n', numel(validSubjects));

%% --- Step 2: Build binary labels ---
Y = zeros(numel(validSubjects),1); % 0=IDH mutant, 1=Molecular GBM
for i = 1:numel(validSubjects)
    subID = validSubjects(i);
    if ismember(subID, groupIndices{1})  % Molecular GBM
        Y(i) = 1;
    else
        Y(i) = 0;  % IDH mutant
    end
end

%% --- Step 3: Impute missing values ---
for j = 1:size(X,2)
    X(isnan(X(:,j)), j) = nanmean(X(:,j));
end

%% --- Step 4: Standardize features ---
X_std = zscore(X);

% Feature names for plotting
featureNames = [{'Age','Sex','Codelation'}, metList];

%% --- Step 6: Random Forest for binary classification ---
numTrees = 500;

rfModel_bin = TreeBagger(numTrees, X_std, Y, ...
    'Method','classification', ...
    'OOBPrediction','On', ...
    'OOBPredictorImportance','On');

% Out-of-bag error
figure; 
plot(oobError(rfModel_bin));
xlabel('Number of Trees'); ylabel('OOB Classification Error');
title('Binary Random Forest: Molecular GBM vs IDH mutant');

% Get feature importance
imp_bin = rfModel_bin.OOBPermutedPredictorDeltaError;

% Print in descending order
[imp_sorted, idx] = sort(imp_bin,'descend');

fprintf('\nFeature importance (descending):\n');
for i = 1:length(imp_sorted)
    fprintf('%s: %.4f\n', featureNames{idx(i)}, imp_sorted(i));
end

% Optional: bar plot (same as before)
figure; 
bar(imp_sorted);
xticks(1:length(imp_sorted));
xticklabels(featureNames(idx));
xtickangle(45);
ylabel('Predictor Importance (OOB Permuted Delta Error)');
title('Feature Importance - Binary Random Forest');

topFeatures = {'Cr+PCr','Ins','Glu+Gln'};

topIdx = find(ismember(featureNames, topFeatures));
corrMatrix = corr(X(:,topIdx));
disp(corrMatrix);

%% PCA
[coeff, score, ~, ~, explained] = pca(X(:,topIdx));
disp('Variance explained by PCs:');
disp(explained(1:2));

gscatter(score(:,1), score(:,2), Y, 'rb', 'ox');
xlabel('PC1'); ylabel('PC2');
title('PCA of top metabolites');
legend('IDH mutant','Molecular GBM');

%% --- Step 7: Histograms of metabolite concentrations ---

% 
% 
% % Example list of metabolites

% 
% %% --- Step 0: Setup ---
% numSubjects = numel(combinedStruct);
% 
% 
% % Optional names for plotting
% metName_plot = metList; 
%  
% 
% X = [];
% Y = [];
% validSubjects = [];
% 
% %% --- Step 1: Build feature matrix ---
% for i = 1:numSubjects
%     sub = combinedStruct(i);
%     
%     % Skip manually excluded subjects
%     if ismember(sub.patientNumber, excludedSubs)
%         continue;
%     end
%     
%     % Skip if FWHM too high
%     if ~isfield(sub, 'FWHM') || sub.FWHM > 0.065
%         continue;
%     end
%     
%     validSubjects = [validSubjects; i];
%     
%     % --- Basic features ---
%     row = zeros(1, 3 + 2*numel(metList)); % 3 basic + conc + CRLB
%     row(1) = sub.Age;
%     row(2) = double(sub.Sex == "M");
%     row(3) = sub.Codelation;
%     
%     % --- Metabolites ---
%     for m = 1:numel(metList)
%         metName = metList{m};
%         
%         % Check for ratio
%         if contains(metName, '/')
%             parts = split(metName, '/');
%             numName = strtrim(parts{1});
%             denNames = strtrim(parts(2:end));
%             isRatio = true;
%         else
%             numName = metName;
%             denNames = {};
%             isRatio = false;
%         end
%         
%         metTable = sub.metabolites;
%         
%         % Numerator
%         idxNum = strcmp(metTable.Met, numName);
%         numConc = NaN; crlb = NaN;
%         if any(idxNum)
%             numConc = metTable.Conc(idxNum);
%             crlb = metTable.SD(idxNum);
%         end
%         
%         % Denominator(s)
%         if isRatio
%             conc = numConc;
%             crlb_ratio = crlb; % simple approach: numerator CRLB
%             for d = 1:numel(denNames)
%                 idxDen = strcmp(metTable.Met, denNames{d});
%                 denConc = NaN;
%                 if any(idxDen)
%                     denConc = metTable.Conc(idxDen);
%                     crlb_den = metTable.SD(idxDen);
%                 else
%                     crlb_den = NaN;
%                 end
%                 conc = conc / denConc;
%                 % Optional: propagate CRLB for ratio (here just keep numerator)
%             end
%         else
%             conc = numConc;
%             crlb_ratio = crlb;
%         end
%         
%         % Store concentration and CRLB
%         row(3 + m) = conc;
%         row(3 + numel(metList) + m) = crlb_ratio;
%     end
%     
%     X = [X; row];
% end
% 
% %% --- Step 2: Build labels ---
% Y = zeros(length(validSubjects),1);
% Y(ismember(validSubjects, groupIndices{1})) = 1; % Molecular GBM
% Y(ismember(validSubjects, groupIndices{2})) = 2; % Standard GBM
% Y(ismember(validSubjects, groupIndices{3})) = 3; % Others
% 
% %% --- Step 3: Impute missing values ---
% for j = 1:size(X,2)
%     X(isnan(X(:,j)), j) = nanmean(X(:,j));
% end
% 
% fprintf('Number of subjects after QC and manual exclusion: %d\n', length(validSubjects));
% 
% %% --- Step 4: Standardize features ---
% X_std = zscore(X);
% 
% %% --- Step 5: Multinomial Logistic Regression ---
% Y_cat = categorical(Y);
% mdl_log = mnrfit(X_std, Y_cat);
% probabilities = mnrval(mdl_log, X_std);
% [~, Y_pred_log] = max(probabilities, [], 2);
% 
% fprintf('\n--- Multinomial Logistic Regression ---\n');
% disp('Confusion matrix:');
% disp(confusionmat(Y, Y_pred_log));
% acc_log = sum(Y_pred_log == Y) / length(Y);
% fprintf('Overall accuracy: %.2f%%\n', acc_log*100);
% 
% %% --- Step 6: Multi-class SVM ---
% mdl_svm = fitcecoc(X_std, Y);
% cvmdl = crossval(mdl_svm, 'KFold', 5);
% cvLoss = kfoldLoss(cvmdl);
% fprintf('\n--- SVM 5-fold cross-validation ---\n');
% fprintf('Cross-validated classification loss: %.3f\n', cvLoss);
% 
% Y_pred_svm = predict(mdl_svm, X_std);
% disp('Confusion matrix:');
% disp(confusionmat(Y, Y_pred_svm));
% acc_svm = sum(Y_pred_svm == Y) / length(Y);
% fprintf('Overall training accuracy: %.2f%%\n', acc_svm*100);
% 
% % X_std: standardized feature matrix (age, sex, codelation, metabolite conc)
% % Y: labels (1,2,3)
% 
% % Fit Random Forest (TreeBagger)
% numTrees = 500;
% rfModel = TreeBagger(numTrees, X_std, Y, ...
%     'OOBPrediction','On', 'Method','classification','OOBPredictorImportance','On');
% 
% % Out-of-bag error
% figure; plot(oobError(rfModel));
% xlabel('Number of Trees'); ylabel('OOB Classification Error');
% 
% % Get predictor importance
% imp = rfModel.OOBPermutedPredictorDeltaError;
% 
% % Bar plot
% figure; 
% bar(imp);
% xticks(1:length(imp));
% xticklabels([{'Age','Sex','Codelation'}, metList]); % only your selected features
% xtickangle(45);
% ylabel('Predictor Importance (OOB Permuted Delta Error)');
% title('Feature Importance - Random Forest');
