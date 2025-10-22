
clear all; close all;

% === USER PARAMETERS ===
rootFolder = '/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/OUTPUT_test_patients_10_baseline_5/';
snrThreshold = 5;
crlbThreshold = 30; % percent
valid_metabolites = {'NAA', 'PCho+GPC', 'Cr+PCr'};

% === Prepare results ===
summaryTable = [];

% === Get top-level patient folders ===
topLevelPatients = dir(fullfile(rootFolder, '*'));
topLevelPatients = topLevelPatients([topLevelPatients.isdir]);
topLevelPatients = topLevelPatients(~ismember({topLevelPatients.name}, {'.', '..'}));  % remove . and ..

for p = 1:length(topLevelPatients)
    patientName = topLevelPatients(p).name;
    patientRoot = fullfile(rootFolder, patientName);

    % Look for *_diff and *_off subfolders
    subFolders = dir(fullfile(patientRoot, '*_off'));
    subFolders = [subFolders; dir(fullfile(patientRoot, '*_diff'))];
    subFolders = subFolders([subFolders.isdir]);

    for s = 1:length(subFolders)
        subName = subFolders(s).name;
        subPath = fullfile(patientRoot, subName);
        tableFolder = fullfile(subPath, 'spectra');

        if ~isfolder(tableFolder)
            fprintf('Skipping %s: spectra folder not found.\n', subName);
            continue;
        end

        files = dir(fullfile(tableFolder, '*.table'));
        if isempty(files)
            fprintf('No text files found in %s.\n', tableFolder);
            continue;
        end

        % Initialise counters
        count_snr_less5 = 0;
        count_snr_5_10 = 0;
        count_snr_10plus = 0;

        results = [];

        for i = 1:length(files)
            filename = files(i).name;
            filepath = fullfile(files(i).folder, filename);
            fid = fopen(filepath);

            % === Get voxel coordinates from filename ===
            tokens = regexp(filename, 'x(\d+)_y(\d+)_z(\d+)', 'tokens');
            if isempty(tokens)
                fclose(fid);
                continue;
            end
            coords = str2double(tokens{1});

            snr = NaN;
            inside_conc = false;
            metabolites = struct();

            while ~feof(fid)
                line = fgetl(fid);

                % Parse SNR from $$MISC
                if contains(line, '$$MISC')
                    for j = 1:6
                        line = fgetl(fid);
                        if contains(line, 'S/N =')
                            snr = sscanf(line, ' FWHM = %f ppm    S/N = %f');
                            snr = snr(end);
                        end
                    end
                end

                % Start parsing $$CONC section
                if contains(line, '$$CONC')
                    inside_conc = true;
                    fgetl(fid); % skip header
                    continue;
                end

                if contains(line, '$$MISC')
                    inside_conc = false;
                end

                % Parse metabolite lines
                if inside_conc && ~isempty(strtrim(line))
                    tokens = regexp(strtrim(line), '([\d.Ee+-]+)\s+(\d+)%\s+[\d.Ee+-]+\s+(.+)', 'tokens');
                    if ~isempty(tokens)
                        t = tokens{1};
                        conc = str2double(t{1});
                        crlb = str2double(t{2});
                        name = matlab.lang.makeValidName(strtrim(t{3}));
                        metabolites.(name) = [conc, crlb];
                    end
                end
            end
            fclose(fid);

            % Count SNR bins
            if ~isnan(snr)
                if snr < 5
                    count_snr_less5 = count_snr_less5 + 1;
                elseif snr < 10
                    count_snr_5_10 = count_snr_5_10 + 1;
                else
                    count_snr_10plus = count_snr_10plus + 1;
                end
            end

            count_snr_more_5 = count_snr_5_10 + count_snr_10plus;

            % Filter and collect data if above thresholds
            if ~isnan(snr) && snr > snrThreshold
                row = [coords, snr];
                for m = 1:length(valid_metabolites)
                    vn = matlab.lang.makeValidName(valid_metabolites{m});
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

        

        % Save SNR summary for this subfolder
        summaryTable = [summaryTable; { subName, count_snr_less5, count_snr_5_10, count_snr_10plus, count_snr_more_5}];

        % Optional: display subfolder result
        fprintf('\n--- %s / %s ---\n', patientName, subName);
        fprintf('SNR < 5       : %d\n', count_snr_less5);
        fprintf('5 <= SNR < 10 : %d\n', count_snr_5_10);
        fprintf('SNR >= 10     : %d\n', count_snr_10plus);
        fprintf('Voxels kept   : %d\n', count_snr_more_5);
    end
end

% === SAVE SUMMARY CSV ===
summaryHeaders = {'Patient', 'SNR_<5', 'SNR_5to10', 'SNR_>10', 'SNR>5'};
summaryT = cell2table(summaryTable, 'VariableNames', summaryHeaders);
csv_output_path = fullfile(rootFolder, 'snr_summary.csv');
writetable(summaryT, csv_output_path);

disp(summaryT);
