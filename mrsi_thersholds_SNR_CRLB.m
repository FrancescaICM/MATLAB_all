clear all; close all;

% === USER PARAMETERS ===
tableFolder = '/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/OUTPUT_test_patients_10/2023_09_18_GLIOMRS_15_PG_V1_off/spectra'; % folder containing .table files
snrThreshold = 5;
crlbThreshold = 30; % percent

% === INITIALISE ===
files = dir(fullfile(tableFolder, '*.table'));
results = [];

% Initialize counters before the loop
count_snr_less5 = 0;
count_snr_5_10 = 0;
count_snr_10plus = 0;

% Metabolites of interest & their valid field names
metabolites_list = {'NAA', 'PCho+GPC', 'Cr+PCr'};
valid_metabolites = cellfun(@matlab.lang.makeValidName, metabolites_list, 'UniformOutput', false);

% === LOOP THROUGH FILES ===
for i = 1:length(files)
    filename = files(i).name;
    filepath = fullfile(files(i).folder, filename);
    fid = fopen(filepath);

    % === Get voxel coordinates from filename ===
    tokens = regexp(filename, 'x(\d+)_y(\d+)_z(\d+)', 'tokens');
    coords = str2double(tokens{1});
    
    snr = NaN;
    inside_conc = false;
    metabolites = struct();

    % === PARSE FILE ===
    while ~feof(fid)
        line = fgetl(fid);

        % Parse SNR from $$MISC
        if contains(line, '$$MISC')
            for j = 1:6
                line = fgetl(fid);
                if contains(line, 'S/N =')
                    % Extract SNR value reliably:
                    snr_val = regexp(line, 'S/N\s*=\s*([\d\.]+)', 'tokens');
                    if ~isempty(snr_val)
                        snr = str2double(snr_val{1}{1});
                    end
                end
            end
        end

        % Start parsing CONC section
        if contains(line, '$$CONC')
            inside_conc = true;
            % skip header line
            fgetl(fid);
            continue;
        end

        if contains(line, '$$MISC') && inside_conc
            inside_conc = false;
        end

        % Parse concentrations
        if inside_conc && ~isempty(strtrim(line))
            tokens = regexp(strtrim(line), '([\d.Ee+-]+)\s+(\d+)%\s+[\d.Ee+-]+\s+(.+)', 'tokens');
            if ~isempty(tokens)
                t = tokens{1};
                conc = str2double(t{1});
                crlb = str2double(t{2});
                name_raw = strtrim(t{3});
                name = matlab.lang.makeValidName(name_raw);

                metabolites.(name) = [conc, crlb];
            end
        end
    end
    fclose(fid);

    % === FILTER AND STORE ===
% 1) Count all voxels by SNR category (no thresholds here)
if ~isnan(snr)
    if snr < 5
        count_snr_less5 = count_snr_less5 + 1;
    elseif snr < 10
        count_snr_5_10 = count_snr_5_10 + 1;
    else
        count_snr_10plus = count_snr_10plus + 1;
    end
end

% 2) Now apply SNR threshold and then CRLB filtering to build your results table
if ~isnan(snr) && snr > snrThreshold
    % extract and filter metabolites
    row = [coords, snr];

    for m = 1:length(valid_metabolites)
        vn = valid_metabolites{m};
        if isfield(metabolites, vn)
            val = metabolites.(vn);
            if val(2) < crlbThreshold
                row = [row, val]; % [conc, crlb]
            else
                row = [row, NaN, NaN];
            end
        else
            row = [row, NaN, NaN];
        end
    end
    results = [results; row];
end
end
% After loop ends:
fprintf('Total voxels with SNR < 5: %d\n', count_snr_less5);
fprintf('Total voxels with 5 <= SNR < 10: %d\n', count_snr_5_10);
fprintf('Total voxels with SNR >= 10: %d\n', count_snr_10plus);
fprintf('Total voxels with SNR > %.1f: %d\n', snrThreshold, size(results,1));

% === OUTPUT TABLE ===
headers = {'x','y','z','SNR', ...
           'NAA_conc','NAA_CRLB', ...
           'PChoGPC_conc','PChoGPC_CRLB', ...
           'CrPCr_conc','CrPCr_CRLB'};

T = array2table(results, 'VariableNames', headers);

disp(T);
