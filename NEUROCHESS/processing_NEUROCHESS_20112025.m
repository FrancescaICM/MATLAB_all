

% suj = get_subdir_regex; % manual selection
% dicom_dir = get_subdir_regex(suj,'mpress 32av_RES$', 'secondary');
% dicom_dir_ref = get_subdir_regex(suj,'mpress REF$', 'secondary');
% dicom_dir_refst = get_subdir_regex(suj,'steam_TE6_REF$', 'secondary');
% %%se ci sono due o piu' file uguali, selezionali prima
% P = char(dicom_dir)
% Pw = char(dicom_dir_ref)
% Pwst = char(dicom_dir_ref)
% 
% f = explore_spectro_data(P);
% fw = explore_spectro_data(Pw);
% fwst= explore_spectro_data(Pwst);

% %%%%%%%%% megaslaser %%%%%%%trevis1%%%
f = explore_spectro_data; 
fw= explore_spectro_data;

fecc=eddycorrection(f,fw);
fwecc=eddycorrection(fw,fw);

par= processing_MEGA;
par.mean_line_broadening=4;

%par.mega_separate_edit = 0;
par.mega_separate_edit = 1;
par.correct_freq_mod = 'abs'

par.ref_metab = 'USER';

%par.method = 'correlation';
par.method = 'max';

par.METAB_inf=1.92;par.METAB_sup = 2.12;par.METAB_ref = 2.02;par.ref_metab='USER';
%par.METAB_inf=3.15;par.METAB_sup = 3.30;par.METAB_ref = 3.22;par.ref_metab='USER';

par.do_phase_cor=0;
par.do_freq_cor=1;

%par.correlation_bound = [0 4];
%par.correlation_bound = [2.5 4];
par.correlation_bound = [];

fcorr=processing_MEGA(fecc,par);

plot_adjust_phase_lb3(fcorr);
plot_adjust_phase_lb3_update(fcorr); % adapted for Ottawa data

% Apply phi to fid 
fcorr_ph = change_phase(fcorr, -13);

pp=plot_spectrum;
pp.mean_line_broadening = 3;
pp.display_var=1;

plot_spectrum(fcorr,pp)
plot_spectrum(fcor_ph,pp)
pp.display_var=0;
plot_spectrum(fcorr,pp)


%%%%%%%%% ShortTE STEAM %%%%%%%%%%
f = explore_spectro_data; 
fw= explore_spectro_data;
 
fecc=eddycorrection(f,fw);
fwecc=eddycorrection(fw,fw);

par= processing_spec;
par.mean_line_broadening=4;

par.correct_freq_mod = 'abs'
par.ref_metab = 'USER';
par.method = 'correlation';
par.METAB_inf=1.92;par.METAB_sup = 2.12;par.METAB_ref = 2.02;par.ref_metab='USER';
% par.METAB_inf=3.15;par.METAB_sup = 3.30;par.METAB_ref = 3.22;par.ref_metab='USER';

par.do_phase_cor=1;
par.do_freq_cor=1;

par.correlation_bound = [];

f2ecc = processing_spec(fecc,par); %for short TE
%f2=processing_spec(f,par); for long TE

pp=plot_spectrum;
pp.mean_line_broadening = 1;
pp.display_var=1;

plot_spectrum(f2ecc,pp)
%plot_spectrum(f2,pp)

pp.display_var=0;
plot_spectrum(f2ecc,pp)
%plot_spectrum(f2,pp)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%% STEAM 7T %%%%%%%%%%
rr.root_dir='/network/iss/cenir/analyse/irm/users/francesca.branzoli/data_image5/7T_TERRA-X/NEUROCHESS/lcmodel/STEAM_8ms/'; 
write_fid_to_lcRAW(f2ecc,rr, fwecc);
%write_fid_to_lcRAW(fcorr,rr, fwecc);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
par.method = 'max';
par.METAB_inf=1.92;par.METAB_sup = 2.12;par.METAB_ref = 2.02;par.ref_metab='USER';
%par.METAB_inf=3.15;par.METAB_sup = 3.30;par.METAB_ref = 3.22;par.ref_metab='USER';
%par.METAB_inf=2.93;par.METAB_sup = 3.10;par.METAB_ref = 3.03;par.ref_metab='USER';

par.do_phase_cor=1;
par.do_freq_cor=0;

f1=processing_MEGA(fecc,par);
%f2ecc = processing_spec(fecc,par); %for short TE

par.do_phase_cor=0;
par.do_freq_cor=1;

f2m=processing_MEGA(f1,par);
%f2m = processing_spec(f,par);
%f2m = processing_spec(fecc,par);

%par.correct_freq_mod = 'real' --> not to use
plot_spectrum(f2m,pp)





% %%%%%%%% sLASER 7T %%%%%%%%%%
% rr.root_dir='/network/iss/cenir/analyse/irm/users/francesca.branzoli/data_image5/7T_TERRA-X/lcmodel/mslaser_longTE/'; 
% %write_fid_to_lcRAW(fcorr,rr);
% write_fid_to_lcRAW(f2ecc,rr, fwecc);






%find /network/iss/cenir/analyse/irm/users/capucine.cadin/GLIOMRS/PRISMA_GLIOMRS/output_data_GLIOMRS -type f -name "*.PS" -exec sh -c 'ps2pdf "$0" "${0%.PS}.pdf"' {} \;

%to get the results

% d=get_subdir_regex; %choose lcmodel dir result containing .PS files
% c=get_result(d)
% write_res_to_csv(c,'toto.csv') %set current folder where the folder with PS files is
% 
% %report value to the ed_NAA ratio
% cc=correct_result_ration(c,'','ed_NAA',11)
% %remove big SD
%  cc=remove_big_SD(c,50)
%  
% %if you use this you get the correlation coefficien
% write_conc_res_to_csv(c,'tt.csv')
