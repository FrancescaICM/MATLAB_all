clear all; close all;

%% SET HERE %% false for cest and true for diffusion
diffusion = 0;
p=0.0002;

%%
% 1. Read Excel data
if diffusion
    filename = '/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/diffusion_data_capu_GBM_till_P42/transformed_with_pdf.xlsx';
else
   % filename = '/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/diffusion_data_capu_GBM_till_P42/transformed_with_pdf_CEST_HEALTHY.xlsx';
    filename = '/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/diffusion_data_capu_GBM_till_P42/transformed_with_pdf_CEST.xlsx';
    load 'wideData_HC.mat'
end

dat = readtable(filename);


% 2. Remove patients 19, 20, 67
dat = dat(~ismember(dat.PatientID, [19, 20, 67]), :);


% 3. Create 'group2' variable
dat.group2 = strcat(dat.WHO_2021, '_', string(dat.Grade), '_', dat.Molecular_GBM);


% 4. Compute weighted median per patient × parameter
% We'll define a weighted median function
weightedMedian = @(x, w) ...
    x(find(cumsum(w) >= sum(w)/2, 1, 'first'));

patients = unique(dat.PatientID);
parameters = unique(dat.Parameter);

weightedMedianData = table();

for i = 1:length(patients)
    pid = patients(i);
    pidData = dat(dat.PatientID == pid, :);
    groups = unique(pidData.group2);
    
    for g = 1:length(groups)
        grp = groups(g);
        grpData = pidData(pidData.group2 == grp, :);
        
        for p = 1:length(parameters)
            param = parameters{p}; 
            paramData = grpData(strcmp(grpData.Parameter, param), :);
            
            if ~isempty(paramData)
                % Sort by bin
                paramData = sortrows(paramData, 'bin');
                % Compute weighted median
                wm = weightedMedian(paramData.parameter_value, paramData.nb_of_pixel);
                
                % Append to result table (convert grp and param to string)
                newRow = table(pid, string(grp), string(param), wm, ...
                               'VariableNames', {'PatientID', 'group2', 'Parameter', 'median_value'});
                weightedMedianData = [weightedMedianData; newRow];
            end
        end
    end
end

if diffusion
    %Pivot to wide format (Patient × Parameter)
    wideData = unstack(weightedMedianData, 'median_value', 'Parameter');
    %save('wideData_Tumor.mat','wideData_Tumor');
else
    wideData_tumor = unstack(weightedMedianData, 'median_value', 'Parameter');
        % --- Define common columns ---
    commonCols = {'APTw','APTw_FC','APTw_FMC','APTw_FMCT1',...
                  'NOEw','NOEw_FMC','NOEw_FMCT1'};
    
    % --- Check columns exist in both ---
    cols1 = ismember(commonCols, wideData_tumor.Properties.VariableNames);
    cols2 = ismember(commonCols, wideData_HC.Properties.VariableNames);
    
    if ~all(cols1) || ~all(cols2)
        error('Some common columns are missing in one of the tables.');
    end
    
    % --- Extract matching columns ---
    A = wideData_tumor(:, commonCols);
    B = wideData_HC(:, commonCols);
    
    % --- Compute differences ---
    Diff = A;   % same structure
    
    for c = 1:numel(commonCols)
        Diff.(commonCols{c}) = A.(commonCols{c}) - B.(commonCols{c});
    end
    
    % Rename columns to indicate difference
    for c = 1:numel(commonCols)
        Diff.Properties.VariableNames{c} = [commonCols{c}];
    end
    
    % --- Extract non-common columns from T1 ---
    nonCommonCols = wideData_tumor.Properties.VariableNames(~ismember(wideData_tumor.Properties.VariableNames, commonCols));
    T1_rest = wideData_tumor(:, nonCommonCols);
    
    % --- Build final table FOR TUMOR NORMALISED---
    wideData = [T1_rest Diff];    
end


%%  Create 3-category variable 
wideData.Glioma3 = strings(height(wideData),1);
mutant = ismember(wideData.group2, {'oligo_2_No','oligo_3_No','astro_2_No','astro_3_No','astro_4_No'});
%mutant = ismember(wideData.group2, {'astro_2_No','astro_3_No','astro_4_No'});  %% no oligo
molGBM = ismember(wideData.group2, {'gbm_4_Yes','astro_4_Yes'});
stdGBM = ismember(wideData.group2, {'gbm_4_No'});

wideData.Glioma3(mutant) = "IDH Mutant";
wideData.Glioma3(molGBM) = "Molecular GBM";
wideData.Glioma3(stdGBM) = "Standard GBM";

glioma3Colors = containers.Map({'IDH Mutant','Molecular GBM','Standard GBM'}, ...
                               {'forestgreen','red','darkorange'});
% Keep ONLY rows belonging to these 3 groups
useRows = mutant | molGBM | stdGBM;
wideData = wideData(useRows, :);

%% Parameters
if diffusion
    parameters = {'FA','MD','uFA','MKa','MKi','MKt'}; % for diffusion
else
    parameters = {'APTw', 'APTw_FC', 'APTw_FMC',  'APTw_FMCT1','NOEw','NOEw_FMC', 'NOEw_FMCT1','AACID'}; % for CEST
end
glioma3Colors = containers.Map({'IDH Mutant','Molecular GBM','Standard GBM'}, ...
                               {[0,0.5,0],[1,0,0],[1,0.55,0]}); % RGB colors

dim_plot=ceil(length(parameters)/2);
 %Create figure
figure('Position',[100 100 1200 800]);
tiledlayout(dim_plot, 2,'TileSpacing','Compact','Padding','Compact');

% Loop through parameters
for i = 1:length(parameters)
 param = parameters{i};
    
    % Create a new axes in the tiled layout
    ax = nexttile;
    
    % Extract data
    yData = wideData.(param);
    groups = wideData.Glioma3;
    % Remove empty labels (rows that are not mutant/molecularGBM/standardGBM)
    validIdx = wideData.Glioma3 ~= "";
    yData = yData(validIdx);
    groups = groups(validIdx);

    
    % Boxplot inside this axes
    boxplot(ax, yData, groups, 'Colors', [0 0 0], 'Widths', 0.3, 'Symbol','');
    
    % Rest of your plotting code (scatter, medians, etc.)
    hold(ax,'on');
    
    % Jittered points
    groupNames = unique(groups,'stable');
    xPos = zeros(height(wideData),1);
    for g = 1:length(groupNames)
        idx = groups == groupNames(g);
        n = sum(idx);
        jitter = (rand(n,1)-0.5)*0.2;
        xPos(idx) = g + jitter;
    end
    for g = 1:length(groupNames)
        idx = groups == groupNames(g);
        scatter(ax, xPos(idx), yData(idx), 50, 'filled', 'MarkerFaceColor', glioma3Colors(groupNames{g}), 'MarkerFaceAlpha',0.6)
    end
    
    % Medians
    for g = 1:length(groupNames)
        idx = groups == groupNames(g);
        medVal = median(yData(idx), 'omitnan');
        plot(ax, [g-0.15, g+0.15],[medVal medVal],'k','LineWidth',2)
    end
    
    xticks(ax, 1:length(groupNames))
    xticklabels(ax, groupNames)
    xtickangle(ax,45)
    ylabel(ax, param)
    title(ax, param)
    
    hold(ax,'off');
    
    % 3. Report stats
    fprintf('Parameter: %s\n', param);
    for g = 1:length(groupNames)
        idx = groups == groupNames(g);
        medVal = median(yData(idx), 'omitnan');
        iqrVal = iqr(yData(idx));
        fprintf('  %s: median = %.3f, IQR = %.3f, n = %d\n', groupNames{g}, medVal, iqrVal, sum(idx));
    end
    fprintf('\n');
    
    % 4. Kruskal-Wallis test
    [p, tbl, stats] = kruskalwallis(yData, groups, 'off'); % 'off' suppresses figure
    fprintf('  Kruskal-Wallis p-value: %.4f\n', p);
    
    % Optional: post-hoc pairwise comparisons
    if p < 0.05
        c = multcompare(stats, 'Display','off'); % columns: group1, group2, lower, upper, p, etc.
        fprintf('  Pairwise comparisons (p-values):\n');
        for k = 1:size(c,1)
            fprintf('    %s vs %s: p = %.4f\n', groupNames{c(k,1)}, groupNames{c(k,2)}, c(k,6));
        end
    end
    fprintf('\n');
    
    hold off
end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% correlation with MRS 
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/GLIOMRS_POP1_with_metadata.mat');

combinedStruct = GLIOMRS_POP1_metadata;
N = length(combinedStruct);

%  3. Build spectroscopy table

spectroTbl = table();
spectroTbl.PatientID_full = string({combinedStruct.patientNumber})';

% ---- Robust numeric PatientID extraction ----
spectroTbl.PatientID = cellfun(@(s) ...
    str2double(regexp(s,'(\d+)$','match','once')), ...
    {combinedStruct.patientNumber}');


% List of target metabolites (these must match exactly what is in Met)
targetMets = ["Ins","Cr+PCr","Glu+Gln","NAA+NAAG", "PCho+GPC", "NAA", "NAAG"];  % modify as needed

% Initialize columns in spectroTbl
for t = 1:length(targetMets)
    colName = matlab.lang.makeValidName(targetMets{t});
    spectroTbl.(colName) = nan(N,1);
end

% Loop over patients
for i = 1:N
    
    mets = combinedStruct(i).metabolites;
    metNames = string(mets.Met(:));
    conc     = mets.Conc(:)';

    % Loop over all target metabolites
    for t = 1:length(targetMets)
        metabolite = targetMets{t};
        colName = matlab.lang.makeValidName(metabolite); % safe field name

        idx = strcmpi(metNames, metabolite);  % exact match
        if any(idx)
            spectroTbl.(colName)(i) = conc(idx);  % sum if multiple entries
        end
    end
end

%  4. Merge diffusion × spectroscopy

dataMerged = innerjoin(wideData, spectroTbl, ...
    'LeftKeys','PatientID', ...
    'RightKeys','PatientID');

fprintf('\nMerged dataset includes %d patients.\n', height(dataMerged));




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% ------------------------------
%Diffusion ↔ MRS Correlations
% ------------------------------

% Parameters
if diffusion
diffParams = {'FA','MD','uFA'}; % diffusion
else
diffParams = {'APTw','APTw_FMC','NOEw'}; % CEST
end

mrsParams  = {'Ins','Cr_PCr', 'PCho_GPC', 'NAA_NAAG', 'NAA', 'NAAG' };
% Remove +, -, spaces, etc. (keep only letters and numbers)
cleanName_mrs = regexprep(mrsParams, '[^A-Za-z0-9]', '+');


% Define colors for each Glioma3 group
groupNames  = {'IDH Mutant','Molecular GBM','Standard GBM'};
groupColors = {[0 0.5 0], [0.85 0.2 0.2], [0.9 0.5 0]}; % green, red, orange

% Initialize figure
figure('Position',[200 50 1400 800]);
tiledlayout(length(diffParams), length(mrsParams), "TileSpacing","compact");

for p = 1:length(diffParams)
    for m = 1:length(mrsParams)

        nexttile; hold on;

        x = dataMerged.(diffParams{p});
        y = dataMerged.(mrsParams{m});

        % --- Scatter points by group ---
        for g = 1:length(groupNames)
            idx = strcmp(dataMerged.Glioma3, groupNames{g});
            scatter(x(idx), y(idx), 60, groupColors{g}, 'filled');
        end

        xlabel(diffParams{p}, 'FontSize',12);
        ylabel(mrsParams{m}, 'FontSize',12);
        grid on;

       % --- Linear fit for all patients ---
try
    mdl = fitlm(x, y);
    xx = linspace(min(x), max(x), 100)';
    yy = predict(mdl, xx);
    plot(xx, yy, 'k', 'LineWidth', 1.5);

    % --- Compute R (Pearson) and R² ---
    [R_all, p_all] = corr(x, y, 'Type', 'Pearson', 'Rows','complete');
    R2_all = mdl.Rsquared.Ordinary;

    % Add text to the plot
    txt = sprintf('R = %.2f | p = %.3g\nR^2 = %.2f', R_all, p_all, R2_all);
    text(0.05, 0.95, txt, ...
         'Units','normalized', ...
         'VerticalAlignment','top', ...
         'FontSize',10, ...
         'BackgroundColor',[1 1 1 0.6]);
catch
end

        % --- Group-specific Spearman correlations ---
        corrText = '';
        for g = 1:length(groupNames)
            idx = strcmp(dataMerged.Glioma3, groupNames{g});
            xg = x(idx);
            yg = y(idx);
            if sum(~isnan(xg) & ~isnan(yg)) < 2
                rho = NaN; pval = NaN;
            else
                [rho,pval] = corr(xg, yg, 'Type','Spearman', 'Rows','complete');
            end
            corrText = sprintf('%s%s:ρ=%.2f,p=%.3g  ', corrText, groupNames{g}, rho, pval);
        end

        title(sprintf('%s vs %s\n%s', diffParams{p}, cleanName_mrs{m}, corrText), 'FontSize',10);
        legend(groupNames, 'Location','best');
    end
end
if diffusion
    sgtitle('Diffusion ↔ MRS Correlation - no oligo ', 'FontSize',16);
else
    sgtitle('CEST ↔ MRS Correlation ', 'FontSize',16);    
end


%% ------------------------------
%  Diffusion × MRS (Molecular GBM vs IDH-mutant)


selectedGroups = {'Molecular GBM','IDH Mutant'};
colors = {[0.85 0.2 0.2],[0 0.5 0]}; % red=MolGBM, green=IDH


%mrsParams  = {'Ins','Cr_PCr', 'Glu_Gln', 'NAA_NAAG'};

% Subset data
idxSelected = ismember(dataMerged.Glioma3, selectedGroups);
dataSub = dataMerged(idxSelected,:);

% Initialize figure
figure('Position',[200 50 1400 800]);
tiledlayout(length(diffParams), length(mrsParams), "TileSpacing","compact");


for p = 1:length(diffParams)
    for m = 1:length(mrsParams)
        nexttile; hold on;

        x = dataSub.(diffParams{p});
        y = dataSub.(mrsParams{m});

        hGroup = gobjects(length(selectedGroups),1); % store handles for legend

        for g = 1:length(selectedGroups)
            idx = strcmp(dataSub.Glioma3, selectedGroups{g});

            % Scatter points
            hGroup(g) = scatter(x(idx), y(idx), 60, colors{g}, 'filled');

            % Regression line
            mdl = fitlm(x(idx), y(idx));
            xx = linspace(min(x(idx)), max(x(idx)), 100)';
            yy = predict(mdl, xx);
            plot(xx, yy, 'Color', colors{g}, 'LineWidth', 2);

            % --- Correlations for this group ---
            valid = ~isnan(x(idx)) & ~isnan(y(idx));
            xg = x(idx);   yg = y(idx);
            xg = xg(valid); yg = yg(valid);
            
            % Skip if <2 points
            if numel(xg) < 2
                continue;
            end
            
            % Spearman
            [rho_s, p_s] = corr(xg, yg, 'Type','Spearman');
            
            % Pearson
            [R, p_R] = corr(xg, yg, 'Type','Pearson');
            
            % R² from the linear model
            R2 = mdl.Rsquared.Ordinary;
            
            % Print to command window
            fprintf('%s - %s vs %s: Spearman rho=%.2f (p=%.3g), Pearson R=%.2f (p=%.3g), R²=%.2f\n', ...
                selectedGroups{g}, diffParams{p}, cleanName_mrs{m}, rho_s, p_s, R, p_R, R2);
            
            % --- Add text to the plot near each regression line ---
            txt = sprintf('%s\nR = %.2f (p=%.3g)\nR^2 = %.2f', ...
                selectedGroups{g}, R, p_R, R2);
            
            % Position the text slightly above the last predicted point
            xpos = xx(end);
            ypos = yy(end);
            
            text(xpos, ypos, txt, ...
                 'Color', colors{g}, ...
                 'FontSize', 9, ...
                 'VerticalAlignment','bottom');

        end

        xlabel(diffParams{p},'FontSize',12);
        ylabel(mrsParams{m},'FontSize',12);
        grid on;

        title(sprintf('%s vs %s', diffParams{p}, cleanName_mrs{m}),'FontSize',11);

        % Add legend once per figure
        if p==1 && m==1
            legend(hGroup, selectedGroups,'Location','best');
        end
    end
end
if diffusion
   sgtitle('Diffusion ↔ MRS Correlation (Molecular GBM vs IDH-mutant) without oligo','FontSize',16);
else
  sgtitle('CEST ↔ MRS Correlation (Molecular GBM vs IDH-mutant)','FontSize',16);  
end 

