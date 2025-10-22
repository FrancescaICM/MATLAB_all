clear all;
close all;

rootDir = '/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/FIT_all_patients_23July';
maskFolder = '/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/tumour_masks/resampled_masks_nifti2';
use_the_tumour_mask = true;
SNR_threshold = 1;
SD_threshold = 400;
metabolite = '2HG';

%%
subjects = dir(rootDir);
subjects = subjects([subjects.isdir] & ~ismember({subjects.name}, {'.', '..'}));
nSubjects = length(subjects);
allCoordData = struct();  % container to hold data per subject

for s = 1:1  % change to 1:nSubjects to process all subjects
    subName = subjects(s).name;
    subPath = fullfile(rootDir, subName);
    fprintf('\n=== Subject: %s ===\n', subName);

    coordDataList = [];  % Will hold structs with voxel info
    
    % Extract patient number for mask matching
    patientNumber = regexp(subName, 'GLIOMRS_(\d+)', 'tokens', 'once');
    if isempty(patientNumber)
        fprintf('     Could not extract patient number for subject %s. Skipping.\n', subName);
        continue;
    end
    patientNumber = patientNumber{1};

    % Load tumour mask
    hasMask = false;
    coordStrings = {};
    if use_the_tumour_mask
        maskPattern = fullfile(maskFolder, sprintf('GLIOMRS_%s_*.nii', patientNumber));
        maskFiles = dir(maskPattern);
        if ~isempty(maskFiles)
            maskFilename = fullfile(maskFolder, maskFiles(1).name);
            maskVol = logical(niftiread(maskFilename));

            [maskX, maskY, maskZ] = ind2sub(size(maskVol), find(maskVol > 0));
            fprintf('Mask voxels > 0 for subject %s (total %d):\n', subName, length(maskX));

            % Save voxel coordinate strings for filtering later
            maskCoordsZeroBased = [maskX, maskY, maskZ];
            coordStrings = cell(size(maskCoordsZeroBased,1), 1);
            for i = 1:size(maskCoordsZeroBased,1)
                coord = maskCoordsZeroBased(i,:);
                coordStrings{i} = sprintf('x%02d_y%02d_z%02d', coord(1), coord(2), coord(3));
                fprintf('  LCModel voxel: %s\n', coordStrings{i});
            end
            hasMask = true;
        else
            fprintf('     No mask file found for subject %s.\n', subName);
        end
    end

    % Load coord files
    coordFolder_off = fullfile(subPath, [subName '_diff'], 'CoordFiles');
    coordOFF = dir(fullfile(coordFolder_off, '*.coord'));

    for f = 1:length(coordOFF)
        fname = coordOFF(f).name;
        fpath = fullfile(coordOFF(f).folder, fname);

        % Extract coordinate string from filename
        tokens = regexp(fname, 'x(\d+)_y(\d+)_z(\d+)', 'tokens');
        if isempty(tokens)
            fprintf('     Skipping file %s: no coordinates found in name.\n', fname);
            continue;
        end
        coordStr = sprintf('x%s_y%s_z%s', tokens{1}{1}, tokens{1}{2}, tokens{1}{3});

        % Only process voxels inside the mask
        if hasMask && ~ismember(coordStr, coordStrings)
            continue;
        end

        coords = str2double(tokens{1});
        fprintf('  Voxel inside mask at coordinates: x=%d, y=%d, z=%d\n', coords);

                % === Skip small or empty coord files (<15 kB) ===
        fileInfo = dir(fpath);
        if fileInfo.bytes < 15 * 1024
            fprintf('     Skipping file %s: too small (%d bytes).\n', fname, fileInfo.bytes);
            continue;
        end

        coord_fit_data = readcoord(fpath);  % Your function to read .coord data



        % Store voxel data
        entry = struct();
        entry.coords = coords;
        entry.filename = fname;
        entry.lcmodelresults = coord_fit_data;
        coordDataList = [coordDataList; entry];
    end

    validSubName = makeValidFieldName(subName);
    allCoordData.(validSubName).coordDataList = coordDataList;

    % === Filter voxels by SNR and average spectra ===
    spectra_weighted_sum = [];
    weights = [];

    for iVoxel = 1:length(coordDataList)
        fitRes = coordDataList(iVoxel).lcmodelresults;
    
        % Step 1: Check SNR
        
        if ~isfield(fitRes, 'SN') || fitRes.SN < SNR_threshold
            continue;
        end
    
        % Step 2: Check 2HG SD
        if isfield(fitRes, 'metabconc') && ~isempty(fitRes.metabconc)
            metabNames = {fitRes.metabconc.name};
            idx2HG = find(strcmpi(metabNames, metabolite));
    
            if ~isempty(idx2HG)
                sd_2hg = fitRes.metabconc(idx2HG).SD;
    
                if isnan(sd_2hg) || sd_2hg >= SD_threshold
                    continue;
                end
            else
                continue;
            end
        else
            continue;
        end
    
        % Passed filters -> include
        thisSpectrum = fitRes.spectrumdata(:)' - fitRes.spectrumbasl(:)';  % ensure row vector
    
        % === Define weight ===
        % Option 1: SNR as weight
        w = fitRes.SN;
    
        % Option 2 (alternative): inverse variance of 2HG
        % w = 1 / (sd_2hg^2);
    
        % Option 3 (combined): SNR² / SD²
        % w = fitRes.SN^2 / (sd_2hg^2);
    
        % Accumulate weighted sum
        if isempty(spectra_weighted_sum)
            spectra_weighted_sum = w * thisSpectrum;
        else
            spectra_weighted_sum = spectra_weighted_sum + w * thisSpectrum;
        end
    
        weights = [weights, w];
    end
    
    % Final weighted average
    if ~isempty(weights)
        avgSpectrum = spectra_weighted_sum / sum(weights);
        fprintf('Subject %s: Weighted average from %d voxels.\n', ...
                subName, length(weights));
        allCoordData.(validSubName).avgSpectrum = avgSpectrum;
        allCoordData.(validSubName).ppm = coordDataList(1).lcmodelresults.spectrumppm;
    else
        fprintf('Subject %s: No voxels passed SNR and 2HG SD filtering.\n', subName);
        allCoordData.(validSubName).avgSpectrum = [];
        allCoordData.(validSubName).ppm = [];
    end
   

end


% === Plot average spectra ===
subjectNames = fieldnames(allCoordData);

for i = 1:numel(subjectNames)
    sub = subjectNames{i};
    avgSpec = allCoordData.(sub).avgSpectrum;
    ppm = allCoordData.(sub).ppm;
    
  
    if ~isempty(avgSpec) && ~isempty(ppm)
        % Write LCModel raw
        write_lcmodel_raw(avgSpec,sub);

        % Plot
        figure;
        plot(ppm, avgSpec, 'LineWidth', 1.5);
        set(gca, 'XDir','reverse');
        xlabel('Chemical Shift (ppm)');
        ylabel('Signal Intensity');
        title(sprintf('Average Spectrum for %s', strrep(sub, '_', '\_')), 'Interpreter', 'tex');
        grid on;
    else
        fprintf('No average spectrum to plot for subject %s\n', sub);
    end
end

%% Helper function
function validName = makeValidFieldName(name)
    validName = regexprep(name, '[^a-zA-Z0-9]', '_');
    if ~isempty(validName) && isstrprop(validName(1), 'digit')
        validName = ['s_' validName];
    end
end


function write_lcmodel_raw(avgSpectrum, subName)
    % This version assumes avgSpectrum is cropped & frequency-domain
    % Converts it to FID and writes LCModel .RAW file
    
    % Parameters
    hzpppm = 123.1713;
    dwelltime = 8e-4;  % seconds
    nunfil = 244;      % number of points
    ppm_start = 4.2;
    ppm_end = 1.8;

    % Flip spectrum for correct orientation (ppm descends left to right)
    avgSpectrum = flip(avgSpectrum);

    % Zero-padding if needed
    if length(avgSpectrum) < nunfil
        pad_size = nunfil - length(avgSpectrum);
        avgSpectrum = padarray(avgSpectrum, [0 pad_size], 0, 'post');
    elseif length(avgSpectrum) > nunfil
        avgSpectrum = avgSpectrum(1:nunfil);
    end

    % Convert to FID
    fidData = ifft(ifftshift(avgSpectrum));

    % Create output path
    outputFolder = '/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/raw_averages';
    if ~exist(outputFolder, 'dir'), mkdir(outputFolder); end
    rawFileName = fullfile(outputFolder, [subName '_avg.RAW']);

    % Write RAW file
    fid = fopen(rawFileName, 'wt');
    fprintf(fid, ' $SEQPAR\n');
    fprintf(fid, ' FMTDAT=''(2E15.6)'',\n');
    fprintf(fid, ' HZPPPM=%.6f,\n', hzpppm);
    fprintf(fid, ' NUNFIL=%d,\n', nunfil);
    fprintf(fid, ' DELTAT=%.8f,\n', dwelltime);
    fprintf(fid, ' PPMST=%.2f,\n', ppm_start);
    fprintf(fid, ' PPMEND=%.2f,\n', ppm_end);
    fprintf(fid, ' VENDOR=''SIEMENS'',\n');
    fprintf(fid, ' $END\n');

    for i = 1:nunfil
        fprintf(fid, ' %15.6e %15.6e\n', real(fidData(i)), imag(fidData(i)));
    end

    fclose(fid);
    fprintf('RAW file written: %s\n', rawFileName);
end
