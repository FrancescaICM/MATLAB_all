root_dir_res = '/home/francesca.ravera/Desktop/sam_frontal_voxel';
ouput_dir = '/home/francesca.ravera/Desktop/sam_frontal_voxel';


cd(root_dir_res);  % change to the path where the data are


pwd = [root_dir_res '_voxel_tumor'];
f=explore_spectro_data; 

write_fid_to_nii_fb(f,ouput_dir,pwd);

info=niftiinfo('/network/iss/cenir/analyse/irm/users/francesca.ravera/Sam_T1_7T_17112025/2025_11_18_DEV2_422_01_NEUROCHESS_E2/scans/8-anat_T1W_acq_mprage_0_8mm_CSptx_NEW/resources/NIFTI/files/v_DEV2_422_01_NEUROCHESS_E2_S8_anat-T1W_acq_mprage_0.8mm_CSptx-NEW.nii');
ROI=niftiread('/home/francesca.ravera/Desktop/sam_frontal_voxel/sam_frontal_voxel_Ee72ab8d6_ffd4_4a_steam_VM_TRUEFORM_32AV_RES.nii');
niftiwrite(ROI, 'sam_matlab_voxel.nii.gz', info)