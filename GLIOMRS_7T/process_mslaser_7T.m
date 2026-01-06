% =========================================================================
%                MRS Data Preprocessing Script
% =========================================================================
% This script processes Magnetic Resonance Spectroscopy (MRS) data,
% performing eddy current correction, phase and frequency corrections, 
% and exporting the processed data for further analysis.
% 
% Author: Francesca Ravera
% Code adapted from: Francesca Branzoli
% Date: 25 March 2025
% Institute: ICM
% =========================================================================

clear; close all;                                  % Clear workspace, command window, and close figures

%% -------------------------------
%  Step 1: Define Paths (Modify Here)
% ---------------------------------
base_dir = '/network/iss/cenir/analyse/irm/users/francesca.ravera/GLIOMRS_7T/';


% Add here the name of the folder of the patient you want to process

session_name = 'secondary/2025_11_07_GLIOMRS_77_SG_V1_Pilote7T/';
data_dir = fullfile(base_dir, session_name);

cd(data_dir);  % change to the path where the data are

%% -------------------------------
%  Step 2: Select and Load Data
% ---------------------------------
disp('Please select the dataset (_RES file)...');
f=explore_spectro_data;                                  % select one or more datasets (_RES)

disp('Please select the water reference dataset...');
fw=explore_spectro_data; 
%
%fo=f;
fo = concatenate_fid_FR(f(1:3));                             % 1:2 if you chose 2 datasets   - to concatenate several acquisitions

pp=plot_spectrum;
pp.mean_line_broadening = 1;
pp.display_var=1;      % to visualize single averages use 1, if you want the single average use 0
plot_spectrum(fo, pp);

%% -------------------------------
%  Step 3: Eddy Current Correction
% ---------------------------------
fecc=eddycorrection(fo,fw)
fwecc=eddycorrection(fw,fw)
         
%plot_spectrum(fecc, pp);

%STOP

%%%%%%%%%%% manual corrections
% plot_adjust_phase_lb3_press(fo)      % to change the phase manually
% 
% fph=change_phase(fecc, -93);       % to apply those changes
% 
% plot_spectrum(fph, pp);
% fecc=fph;

%%%%%%%%%%%% to perform corrections based on the water peak %%%%%%%%%%%% 

% Set processing parameters
par = processing_spec

par.method = 'correlation';
par.METAB_inf=3.10;par.METAB_sup = 3.30;par.METAB_ref = 3.20;par.ref_metab='USER';     %% choline
%par.METAB_inf=4.3;par.METAB_sup = 5.0;par.METAB_ref = 4.7;par.ref_metab='USER';       %% water 


%%%%%% PHASE CORRECTIONS %%%%%%
% Initial phase correction parameters
% 
par.mean_line_broadening = 3;  % Smoother phase correction
par.do_phase_cor = 1;          % Enable phase correction
par.do_freq_cor = 0;           % Disable frequency correction initially
par.correct_freq_mod = 'real'; % Phase correction based on real component

% Process the first phase correction
f1=processing_spec(fecc,par);

% Plot the spectrum after phase correction
pp.display_var = 1;
%plot_spectrum(f1, pp);


%%%%%% FREQUENCY CORRECTIONS %%%%%%
% Update parameters for frequency correction

par.mean_line_broadening = 6;  % Stronger smoothing for frequency correction
par.do_phase_cor = 0;          % Disable phase correction
par.do_freq_cor = 1;           % Enable frequency correction
par.correct_freq_mod = 'real';  % Frequency correction based on absolute values

% Process the second step: frequency correction

f2 = processing_spec(f1,par);

% Plot frequency corrected
plot_spectrum(f2, pp);

% 
% %%%%%%%% alternative method for corrections %%%%%%%%
% par.method = 'correlation';
% %par.correlation_bound = [0 4.2];
% par.correlation_bound = [4 6];
% par.correct_freq_mod = 'abs';
% 
% fcorr=processing_spec(fo,par);

%%%% SAVE THE RESULTS %%%

% output_dir='/network/iss/cenir/analyse/irm/users/francesca.ravera/GLIOMRS_7T/Results_preprocessing/Processed'; 
% rr.root_dir = fullfile(output_dir, session_name);
% 
% if ~exist(fullfile(output_dir, session_name), 'dir')
%     mkdir(fullfile(output_dir, session_name));
% end
% 
% write_fid_to_lcRAW(f3,rr, fwecc);
% 
% concat_dir='/network/iss/cenir/analyse/irm/users/francesca.ravera/GLIOMRS_7T/Results_preprocessing/Concat'; 
% rr.root_dir = fullfile(concat_dir, session_name);
% 
% if ~exist(fullfile(concat_dir, session_name), 'dir')
%     mkdir(fullfile(concat_dir, session_name));
% end
% 
% write_fid_to_lcRAW(fo,rr);


function [info_o] = concatenate_fid_FR(info,str_concat)

if nargin==1
    str_concat=''; %concatexam
end
if strfind('subject',str_concat)
    concat_OK=1;
else
    concat_OK=0;
end
    

correct_center_freq = 0;
io=1;

while length(info)>1
    
    info_o(io) = info(1);
    
    info(1) = [];
    
    ind_to_remove=[];
    for nf = 1:length(info)
        if (compare_pos(info_o(io).Pos,info(nf).Pos) & compare_ws(info_o(io),info(nf))) | concat_OK
            
            fprintf('Concatanate %s with %s \n',info(nf).Serie_description,info_o(io).Serie_description);
            
            if (info_o(io).spectrum.cenfreq ~= info(nf).spectrum.cenfreq) & correct_center_freq
                delta_nu =(info(nf).spectrum.cenfreq - info_o(io).spectrum.cenfreq)*1e6;
                delta_nu = delta_nu/2;
                %	delta_nu = -delta_nu;
                
                pas_temps=info(nf).spectrum.dw;
                k = 1:1:info(nf).spectrum.np;
                correction=exp(-2*pi*1i*delta_nu*(k-1)*pas_temps);
                correction=transpose(correction);
                for kk=1:size( info(nf).fid,2)
                    info(nf).fid(:,kk) = info(nf).fid(:,kk) .* correction;
                end
                fprintf('frequency corection of %f\n',delta_nu);
                keyboard
            end
            
           
        if contains(info_o(io).seqname, {'mega','msl'}, 'IgnoreCase', true)
	    info_o(io).fid = cat_mega_fid(info_o(io).fid, info(nf).fid);
	else
	    info_o(io).fid = cat(2, info_o(io).fid, info(nf).fid);
	end

           
                
            
            
            %      info_o(io).Serie_description = [info_o(io).Serie_description ,' & ',info(nf).Serie_description ];
            
            
            info_o(io).Nex = info_o(io).Nex + info(nf).Nex ;
            info_o(io).Number_of_spec = info_o(io).Number_of_spec + info(nf).Number_of_spec ;
            info_o(io).Serie_description = [info(1).Serie_description '_' num2str(info_o(io).Nex)];
            
            
            if strcmp(str_concat,'concatexam')
                info_o(io).examnumber = [info_o(io).examnumber info(nf).examnumber];
            end
            
            ind_to_remove = [ind_to_remove , nf];
        end
    end
    
    info(ind_to_remove)=[];
    
    io=io+1;
end

if length(info)==1
    info_o(io) = info(1);
end
end
%_______________________________________________________________________________________________
function fo = cat_mega_fid(f1,f2)

s1 = size(f1,2)/2;
s2 = size(f2,2)/2;

f1_1 = f1(:,1:s1);
f1_2 = f1(:,s1+1:end);

f2_1 = f2(:,1:s2);
f2_2 = f2(:,s2+1:end);


fo = cat(2,f1_1,f2_1,f1_2,f2_2);

end
%_______________________________________________________________________________________________

function ok = compare_pos(p1,p2)

ok = all(p1.VoiFOV==p2.VoiFOV) & all(p1.VoiOrientation==p2.VoiOrientation) %& compare_pos(p1.VoiPosition==p2.VoiPosition) ;
end
%_______________________________________________________________________________________________
function ok = compare_ws(i1,i2)

ok= (i1.mega_ws == i2.mega_ws) & (i1.vapor_ws==i2.vapor_ws);
end
