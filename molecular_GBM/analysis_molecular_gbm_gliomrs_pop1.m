%% --- Setup ---
close all; clear all;

%% Load data (from organise_dataset.m and SVS_READ_COORD.mat)
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/GLIOMRS_POP1_with_metadata.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/TREVISO_with_metadata.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/BABINSKI_with_metadata_ws.mat');
load('/network/iss/cenir/analyse/irm/users/francesca.ravera/molecular_GBM/IDASPE_with_metadata.mat');


use_all = 1;

if use_all
    combinedStruct = [GLIOMRS_POP1_metadata, TREVISO_with_metadata, BABINSKI_with_metadata, IDASPE_with_metadata];

    molecular_GBM = {'GLIOMRS_12', 'GLIOMRS_18','GLIOMRS_23','GLIOMRS_26','GLIOMRS_36','GLIOMRS_54','GLIOMRS_71','GLIOMRS_68', 'BAB_06', 'BAB_20', 'BAB_24', 'BAB_30', 'IDASPE_PA19_LO', 'IDASPE_PA34_BL'};
    std_GBM       = {'GLIOMRS_06', 'GLIOMRS_66', 'TREVISO_07', 'TREVISO_11', 'TREVISO_13', 'TREVISO_17', 'TREVISO_18', 'TREVISO_19', 'TREVISO_20','TREVISO_05', 'IDASPE_PA40_ME'};
else 
    combinedStruct = GLIOMRS_POP1_metadata;
    molecular_GBM = {'GLIOMRS_12', 'GLIOMRS_18','GLIOMRS_23','GLIOMRS_26','GLIOMRS_36','GLIOMRS_54','GLIOMRS_71','GLIOMRS_68'};
    std_GBM       = {'GLIOMRS_06', 'GLIOMRS_66'};
end

excludedSubs = { 'TREVISO_08', 'IDASPE_PA34_IDH1' ,'GLIOMRS_19','GLIOMRS_67'};   %should be mutant

% --- Metabolites to analyze ---
metList = {'Cr+PCr','Ins','PCho+GPC','NAA+NAAG',  'Glu+Gln', 'Cr+PCr/PCho+GPC' };

metName_plot = {'tCr','Ins','tCho','tNAA',  'Glu+Gln', 'tCr/tCho'};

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


colors = [0.35 0.55 0.8; 0.9 0.5 0.2; 0.4 0.7 0.4];

figure('Name','Metabolite Analysis','Color','w','Position',[100 100 1100 850]);

all_pPostHoc = [];
posthoc_map = [];
effectSizes_all = [];

pairLabels = {'MolGBM vs StdGBM','MolGBM vs mutant','StdGBM vs mutant'};
pairs = {[1 2],[1 3],[2 3]};
included = 0;
%% --- Loop over metabolites ---
for i = 1:numel(metList)
    metName = metList{i};
    metList_plot = metName_plot{i};
    concData = cell(3,1); % data for each group

% Determine if it's a (possibly multi-level) ratio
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


    % --- Extract data for each subject ---
    for g = 1:3
        idxs = groupIndices{g};
        for s = 1:numel(idxs)
            sub = combinedStruct(idxs(s));
            metTable = sub.metabolites;

            % Numerator
            idxNum = strcmp(metTable.Met, numName);
            numConc = NaN;
            if any(idxNum)
                numConc = metTable.Conc(idxNum); 
                crbl = metTable.SD(idxNum);
                fwhm=sub.FWHM;
            end

            if isRatio
                conc = numConc;
                for d = 1:numel(denNames)
                    idxDen = strcmp(metTable.Met, denNames{d});
                    denConc = NaN;
                    if any(idxDen), denConc = metTable.Conc(idxDen); end
                    conc = conc / denConc;
                end
            else
                conc = numConc;
            end

            if fwhm<=0.065
                concData{g}(end+1) = conc;
                
            else
                concData{g}(end+1) = NaN;
                fprintf('sub %s excluded for linewidth\n', sub.patientNumber);
               
            end

        end
    end
    
    % Remove NaNs
    for g = 1:3, concData{g} = concData{g}(~isnan(concData{g})); end

    % --- Kruskal-Wallis test ---
    allConc = [concData{1}, concData{2}, concData{3}];
    groupLabelsNumeric = [ones(1,numel(concData{1})), 2*ones(1,numel(concData{2})), 3*ones(1,numel(concData{3}))];
    [pKW, ~, ~] = kruskalwallis(allConc, groupLabelsNumeric, 'off');
    fprintf('\n%s - Kruskal-Wallis p = %.8f\n', metName, pKW);

    % --- Post-hoc Wilcoxon tests ---
    pPostHoc = NaN(3,1); effectSize = NaN(3,1);
    if pKW < 0.1
        for k = 1:3
            g1 = pairs{k}(1);
            g2 = pairs{k}(2);
            if ~isempty(concData{g1}) && ~isempty(concData{g2})
                pPostHoc(k) = ranksum(concData{g1}, concData{g2});
                n1 = numel(concData{g1}); n2 = numel(concData{g2});
                U = sum(sum(bsxfun(@gt, concData{g1}', concData{g2}))) + ...
                    0.5*sum(sum(bsxfun(@eq, concData{g1}', concData{g2})));
                effectSize(k) = 1 - 2*U/(n1*n2);

                all_pPostHoc = [all_pPostHoc; pPostHoc(k)];
                posthoc_map = [posthoc_map; [i, k]];
                effectSizes_all = [effectSizes_all; effectSize(k)];
            end
        end
    end

    posthoc_info{i,1} = pPostHoc;
    posthoc_info{i,2} = effectSize;

    % --- Plot ---
    subplot(ceil(numel(metList)/2),2,i)
    hold on

    % Boxplot
    groupNames = [repmat({'Molecular GBM'},1,numel(concData{1})), ...
                  repmat({'Histological GBM'},1,numel(concData{2})), ...
                  repmat({'IDH-mutant'},1,numel(concData{3}))];

    b = boxplot(allConc, groupNames, 'Widths',0.5,'Symbol','','Colors','k','MedianStyle','line');
    set(b, {'LineWidth'}, {1.2});

    % Fill boxes
    h = findobj(gca,'Tag','Box');
    for j = 1:length(h)
        patch(get(h(j),'XData'), get(h(j),'YData'), colors(end-j+1,:), ...
              'FaceAlpha',0.4,'EdgeColor','none');
    end

    % Scatter points with patient numbers
    positions = [1,2,3];
    for g = 1:3
        x = ones(size(concData{g}))*positions(g);
        y = concData{g};
        scatter(x, y, 30, colors(g,:), 'filled', 'MarkerFaceAlpha',0.3,'MarkerEdgeColor','k');

%         % Label points
        idxs = groupIndices{g};
        for sIdx = 1:length(y)
            text(x(sIdx)+0.05, y(sIdx), combinedStruct(idxs(sIdx)).patientNumber, ...
                'FontSize',8, 'Rotation',45, 'Color', colors(g,:));
        end
    end

    % Axis labels
    if isRatio
        ylabel('Ratio');
    else
        ylabel('Concentration (mM)');
    end
    title(metList_plot,'Interpreter','none','FontWeight','bold','FontSize',13);
    set(gca,'FontSize',11,'LineWidth',1);
    box on; 
    ax = gca; ax.GridLineStyle = ':'; ax.GridAlpha = 0.2;
    
% --- Adjust x-axis for centering and spacing ---
ax.XTick = positions; 
ax.XTickLabel = {'Mol-GBM', 'Histo-GBM', 'IDH-mutant'};
ax.XLim = [0.5, 3.5];  %  centers the 3 boxes 
ax.TickLabelInterpreter = 'none';
    
    % --- Add vertical space for significance bars ---
yLimits = ylim;
ylim([yLimits(1), yLimits(2) + 0.25*(yLimits(2) - yLimits(1))]); % add 15% extra space on top


    hold off
    
end

% --- Save the entire figure with all subplots ---


set(gcf, 'Units', 'centimeters', 'Position', [5 5 20 25]);  % [x y width height]

% Match on-screen size to export size
set(gcf, 'PaperUnits', 'centimeters');
set(gcf, 'PaperSize', [20 25]);     % same as figure dimensions
set(gcf, 'PaperPosition', [0 0 20 25]);

% Ensure fonts scale properly
set(findall(gcf,'-property','FontSize'),'FontSize',8);
print(gcf, 'AllMetabolites_boxplots_hd', '-dpdf', '-vector');

%% --- FDR correction for post-hoc tests ---
if ~isempty(all_pPostHoc)
    pFDR = mafdr(all_pPostHoc, 'BHFDR', true);
    fprintf('\nPost-hoc Wilcoxon tests (FDR corrected):\n');
    for idx = 1:numel(all_pPostHoc)
        i = posthoc_map(idx,1);
        k = posthoc_map(idx,2);
        rawP = all_pPostHoc(idx);
        corrP = pFDR(idx);
        eff = effectSizes_all(idx);
        sigMark = '';
        if corrP < 0.001
            sigMark = '***';
        elseif corrP < 0.01
            sigMark = '**';
        elseif corrP < 0.05
            sigMark = '*';
        end

        fprintf('%s - %s: raw p=%.4g, FDR p=%.4g %s, effect size=%.2f\n', ...
            metList{i}, pairLabels{k}, rawP, corrP, sigMark, eff);
    end
end
