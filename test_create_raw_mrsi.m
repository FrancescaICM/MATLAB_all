clear all; close all;

% Parameters
spectrometer_freq = 123170802;     % Hz (3T Siemens Prisma)
spectral_width = 1250;              % Hz
dwell_time = 1 / spectral_width;    % seconds
n_points = 512;                     % FID length
ppm_center = 4.7;                   % Water resonance ppm

% Add NIfTI toolbox path (adjust to your actual folder)
addpath(genpath('~/Desktop/dicm2nii-master'));

% Load NIfTI MRSI data
nii = nii_tool('load', '~/Desktop/test_MRSI_raw/P20_raw_nifti.nii'); % replace with your filename
data = double(nii.img);  % size: [X Y Z time]

% Select voxel coordinates (example)
x = 10; y = 10; z = 8;

% Extract time-domain FID for voxel
fid = squeeze(data(x,y,z,:));

% --- Plot time-domain FID (real part) ---
figure;
plot(real(fid), 'LineWidth', 1.5);
xlabel('Time points');
ylabel('Signal amplitude');
title(sprintf('Voxel (%d, %d, %d) Time-domain FID (real part)', x, y, z));
grid on;

% Compute frequency-domain spectrum
spectrum = fftshift(fft(fid));

% Frequency vector (Hz) before fftshift
f = (0:n_points-1)*(spectral_width/n_points);  % 0 to sw
f_shifted = f - spectral_width/2;              % shift zero freq center

% Convert frequency to ppm, flip sign so ppm decreases left to right
ppm_axis = ppm_center - (f_shifted / spectrometer_freq) * 1e6;

% Select ppm range between 1 and 4.3 to exclude water peak
min_ppm = 1;
max_ppm = 4.3;
idx = ppm_axis >= min_ppm & ppm_axis <= max_ppm;

% Plot magnitude spectrum in metabolite range only
figure;
plot(ppm_axis(idx), abs(spectrum(idx)), 'LineWidth', 1.5);
set(gca, 'XDir', 'reverse'); % Flip ppm axis to traditional MRS style
xlabel('ppm');
ylabel('Magnitude');
title(sprintf('Voxel (%d, %d, %d) Metabolite Spectrum (1-4.3 ppm)', x, y, z));
grid on;

% ----------------------------------------
% Prepare fids struct for write_fid_to_lcRAW
% ----------------------------------------

fids = struct();

fids(1).fid = fid;                       % complex FID (n_points x 1)
fids(1).spectrum.cenfreq = spectrometer_freq; % center frequency in Hz
fids(1).spectrum.np = n_points;          % number of points
fids(1).spectrum.dw = dwell_time;         % dwell time in seconds
fids(1).seqname = '';                     % no MEGA editing here, set as needed
fids(1).sujet_name = 'TestSubject';      % set subject name
fids(1).SubjectID = 'TS01';               % subject ID
fids(1).SerDescr = 'TestSeries';          % series description
fids(1).Pos.VoiFOV = [20 20 20];          % optional voxel volume info

% ----------------------------------------
% Parameters for your function
% ----------------------------------------

par = struct();
par.root_dir = '~/Desktop/test_MRSI_raw/fit'; % output folder (adjust)
par.subdir = 0;       % do not create subdirectories
par.gessfile = 1;     % use naming inside the function
par.water_ref = 0;    % no water reference file here
par.filename = '';    % unused with gessfile=1
par.mega_type = 'diff'; % set MEGA processing type if needed
par.TRAMP = 1;        % amplitude correction
par.write_volume = 0; % volume not used in naming

% Create output directory if missing
if ~exist(par.root_dir, 'dir')
    mkdir(par.root_dir);
end

for k = 1:length(fids)
    fids(k).Serie_description = fids(k).SerDescr;
end


% Call your provided function to write .RAW file
write_fid_to_lcRAW(fids, par);

disp('LCModel .RAW file written successfully.');
