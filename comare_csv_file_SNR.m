% sam comment edit
clear all; close all;

opts1 = detectImportOptions('/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/OUTPUT_test_patients_10_baseline_02/snr_summary_baseline02.csv', 'Delimiter', ',');
opts2 = detectImportOptions('/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/OUTPUT_test_patients_10_baseline_5/snr_summary_baseline5.csv', 'Delimiter', ',');

file1 = readtable('/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/OUTPUT_test_patients_10_baseline_02/snr_summary_baseline02.csv', opts1);
file2 = readtable('/network/iss/cenir/analyse/irm/users/francesca.ravera/MRSI/OUTPUT_test_patients_10_baseline_5/snr_summary_baseline5.csv', opts2);

patientIDs = file1.Patient;
colName = 'SNR_5';

val1 = file1.(colName);
val2 = file2.(colName);

count_file1 = 0;
count_file2 = 0;
count_equal = 0;

fprintf('%-40s %-15s %-15s %-10s %-10s\n', 'Patient', [colName '_file1'], [colName '_file2'], 'BiggerFile', 'BiggerValue');
fprintf('%s\n', repmat('-',1,95));

for i = 1:length(patientIDs)
    id = patientIDs{i};
    v1 = val1(i);
    v2 = val2(i);

    if isnan(v1) || isnan(v2)
        biggerFile = 'NaN';
        biggerValue = NaN;
        fprintf('%-40s %-15s %-15s %-10s %-10s\n', id, 'NaN', 'NaN', biggerFile, 'NaN');
    else
        if v1 > v2
            biggerFile = 'file1';
            biggerValue = v1;
            count_file1 = count_file1 + 1;
        elseif v2 > v1
            biggerFile = 'file2';
            biggerValue = v2;
            count_file2 = count_file2 + 1;
        else
            biggerFile = 'Equal';
            biggerValue = v1;
            count_equal = count_equal + 1;
        end
        fprintf('%-40s %-15.0f %-15.0f %-10s %-10.0f\n', id, v1, v2, biggerFile, biggerValue);
    end
end

fprintf('\nSummary:\n');
fprintf('File1 bigger count: %d\n', count_file1);
fprintf('File2 bigger count: %d\n', count_file2);
fprintf('Equal values count: %d\n', count_equal);
