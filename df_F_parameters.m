clear; clc
%% =========================
% 1. USER SETTINGS
% =========================
% Put all settings at the top so you only need to edit one place

path = 'C:\YES\Other\MC\Raw\2nd Batch_2\WT';
% Folder containing the Doric/raw CSV files

name_file = 'WT9_ACx_D14_2_0006';
% Base file name for this recording
% Expected files:
%   [name_file '_0001.csv'] -> isosbestic/reference channel (405 nm)
%   [name_file '_0000.csv'] -> calcium channel (465 nm)

name_st = '_newC';
% Suffix used when saving processed files

excel_path = 'C:\YES\Other\MC\Raw';
excel_name = 'WT_try';
excel_file = fullfile(excel_path, [excel_name '.xlsx']);
% Output Excel file for summary traces / max / AUC

win = 60;
% Window length in seconds for moving median baseline correction

lowpass_hz = 3;
% Low-pass cutoff for bleaching/background modeling
% This keeps slow baseline drift and removes faster components

percentile_window = 75;
percentile_value = 75;
% Settings for percentile smoothing
% Often used to estimate a slow baseline robustly

trial_n = 30;
time_duration = 180;
stim_duration = 10;
start_stoptime = 180;
pre_define = 120;
post_time = 10;
% Trial/event settings:
% trial_n         = number of trials expected
% time_duration   = interval between trial starts (s)
% stim_duration   = stimulation duration (s)
% start_stoptime  = stimulation timing anchor (s)
% pre_define      = time before stimulus to include (s)
% post_time       = time after stimulus to include (s)

apply_final_smoothing = true;
% Optional smoothing after dF/F processing
% Better than using "if length(name_st) > 1", which is indirect and unclear

%% =========================
% 2. LOAD RAW FILES
% =========================
file_iso  = fullfile(path, [name_file '_0001.csv']);
file_real = fullfile(path, [name_file '_0000.csv']);
% fullfile is safer than manually writing '\' because it handles paths cleanly

iso_data  = readmatrix(file_iso,  'NumHeaderLines', 1);
real_data = readmatrix(file_real, 'NumHeaderLines', 1);
% readmatrix imports numeric data from CSV
% NumHeaderLines = 1 skips the text header row

iso_signal  = iso_data(:,1);
real_signal = real_data(:,1);
time        = real_data(:,2);
% Assumption:
% column 1 = signal
% column 2 = time in seconds
% time is taken from the real/calcium file as the shared time axis

%% =========================
% 3. SELECT TIME RANGE
% =========================
% This block allows you to crop only the time range you want to analyze

h_start = 0;
m_start = 0;

h_end = time(end) / 3600;
m_end = 0;
% Here you are effectively using the whole recording
% because h_end is set from the last timestamp

start_sec = h_start * 3600 + m_start * 60;
end_sec   = h_end   * 3600 + m_end   * 60;
% Convert hour/min values into seconds

start_idx = find(time >= start_sec, 1, 'first');
end_idx   = find(time <= end_sec,   1, 'last');
% Find the first and last data points inside the requested time range

time = time(start_idx:end_idx);
time = time - start_sec;
% Crop time and re-zero so selected segment starts at t = 0

iso_signal  = iso_signal(start_idx:end_idx);
real_signal = real_signal(start_idx:end_idx);
% Apply the same crop to both channels

fs = 1 / mean(diff(time));
% Sampling rate estimated from the time vector
% This is usually better than hard-coding fs unless acquisition is guaranteed fixed

%% =========================
% 4. LOW-PASS FILTERING
% =========================
% Purpose:
% Keep slow baseline/bleaching trend
% Remove faster fluctuations before baseline fitting

[b, a] = butter(4, lowpass_hz/(fs/2), 'low');
% 4th-order Butterworth low-pass filter
% Normalized cutoff = cutoff / Nyquist = lowpass_hz / (fs/2)

signal_smooth    = filtfilt(b, a, real_signal);
reference_smooth = filtfilt(b, a, iso_signal);
% filtfilt applies the filter forward and backward
% Advantage: zero phase shift, so timing of signal is preserved

%% =========================
% 5. PERCENTILE SMOOTHING
% =========================
% Your custom percentile_smooth() is used to estimate a robust slow baseline
% This helps reduce influence of transients when fitting channels

smoothed_iso  = percentile_smooth(reference_smooth, percentile_window, percentile_value);
smoothed_real = percentile_smooth(signal_smooth,    percentile_window, percentile_value);

%% =========================
% 6. FIT 405 TO 465 AND COMPUTE dF/F
% =========================
% The idea:
% 405 nm reference captures motion / bleaching / non-calcium artifact
% Fit it to the 465 nm channel, then remove the fitted baseline

p = polyfit(smoothed_iso, smoothed_real, 1);
% Linear regression:
% smoothed_real ≈ p(1)*smoothed_iso + p(2)

fitted_baseline = polyval(p, smoothed_iso);
% Predicted baseline in the 465 channel based on 405 channel

deltaF = (smoothed_real - fitted_baseline) ./ fitted_baseline;
% Standard dF/F-style normalization:
% (signal - fitted baseline) / fitted baseline

window_pts = round(win * fs);
F0 = movmedian(deltaF, window_pts);
% Additional baseline estimate using moving median over "win" seconds

dF_F = deltaF - F0;
% Final baseline-corrected signal
% It is more like baseline-subtracted deltaF/F after a slow median correction.

%% =========================
% 7. SAVE PROCESSED TRACE
% =========================
save(fullfile(path, [name_file name_st '.mat']), 'time', 'dF_F');
% Save processed signal for later trial-based analysis

figure;
plot(time, dF_F);
xlim([0 500]);
xlabel('Time (s)');
ylabel('dF/F');
title('Processed trace');
grid on;
% Quick visual inspection to make sure preprocessing looks reasonable

%% =========================
% 8. CLEAN FILE NAME FOR EXPORT
% =========================
clean_name = name_file;
% We make a cleaned name so Excel sheets are shorter and more consistent

clean_name = regexprep(clean_name, '_00\d{2}$', '');
% Removes trailing patterns like:
% WT9_ACx_D14_2_0006  -> WT9_ACx_D14_2
% Meaning:
% _00\d{2}$ = underscore + 00 + any 2 digits at end of string

clean_name = regexprep(clean_name, '_New$', '');
% Removes trailing "_New" if present

name_file_ad = [clean_name name_st];
mat_file = fullfile(path, [name_file name_st '.mat']);

%% =========================
% 9. LOAD PROCESSED DATA
% =========================
load(mat_file, 'time', 'dF_F');
% Load the saved preprocessed trace
% Separating preprocessing and event analysis can be useful for debugging

if apply_final_smoothing
    dF_F = smoothdata(dF_F, 'gaussian', 20);
end
% Optional final smoothing for display / event averaging
% Gaussian smoothing is common, but keep in mind it can slightly blur fast events

DATA = dF_F(:);
DATA_t = time(:);
% Force column vectors for safer indexing and averaging

fs = 1 / mean(diff(DATA_t));
% Recalculate fs from loaded time vector
% In your original code you overwrote this with fs = 60;
% Avoid that unless you intentionally want to force a fixed sampling rate

%% =========================
% 10. EXTRACT EVENT-ALIGNED TRIALS
% =========================
% We create peri-event windows around each expected stimulation time

start_stoptime = start_stoptime - pre_define;
% Shift anchor so extraction starts pre_define seconds before the event

trialstart = 1;
Subtract_var = 0;
% Kept from your original logic
% If unused in practice, you can delete or rename more clearly later

npts = fs * (stim_duration + pre_define + post_time) + 1;
% Number of samples in each extracted peri-event segment

for f1 = trialstart:trial_n
    target_time = time_duration * (f1 - 1) - Subtract_var + start_stoptime;
    % Expected event-aligned start time for this trial

    [~, idx_st] = min(abs(DATA_t - target_time));
    % Find actual sample closest to the desired start time
    % This is safer than exact equality comparisons with floating-point time

    idx_end = idx_st + npts - 1;

    if idx_end <= length(DATA)
        Data_points(:, f1) = DATA(idx_st:idx_end);
    else
        % If the final trial goes beyond recording length,
        % store what is available and leave the rest as NaN
        temp = DATA(idx_st:end);
        Data_points(1:length(temp), f1) = temp;
    end
end

%% =========================
% 11. BUILD RELATIVE TIME AXIS
% =========================
a = (0:(1/fs):(stim_duration + post_time + pre_define))' - pre_define;
% Example:
% if pre_define = 120, then time vector starts at -120 s
% stimulus onset is at 0 s

[~, idx0] = min(abs(a));
% idx0 = sample closest to time zero (stim onset)

%% =========================
% 12. REMOVE BAD TRIALS
% =========================
Data_mean_overtime = mean(Data_points, 1, 'omitnan');
% One value per trial:
% the average signal amplitude across the whole peri-event window

is_bad = isoutlier(Data_mean_overtime, 'quartiles');
% Marks trials considered outliers using IQR-based method
% Good simple choice for rejecting abnormal epochs

Data_clean = Data_points(:, ~is_bad);
% Keep only non-outlier trials

Data_clean_mean = mean(Data_clean, 2, 'omitnan');
Data_clean_mean_Basecorrect = Data_clean_mean - mean(Data_clean_mean(1:idx0), 'omitnan');
% Data_clean_mean_zero      = baseline-subtracted using pre-stim mean
% Data_clean_mean_stim_zero = shifted so value at stim onset is exactly zero

%% =========================
% 13. COMPUTE PEAK VALUES
% =========================
stim_end_idx = idx0 + fs * stim_duration;
% Last sample of the stimulation period
Data_clean_mean_BC_max = max(Data_clean_mean_Basecorrect(idx0:stim_end_idx));
% These give the maximum response during the stimulation window

%% =========================
% 14. COMPUTE AUC
% =========================
auc_start_idx = find(a >= 0, 1, 'first');
auc_end_idx   = find(a <= stim_duration, 1, 'last');
% Integrate only from stimulus onset (0 s) to stimulus end
Data_clean_mean_BC_auc = trapz(a(auc_start_idx:auc_end_idx), Data_clean_mean_Basecorrect(auc_start_idx:auc_end_idx));
% trapz = trapezoidal numerical integration
% AUC captures total response magnitude across time, not just the peak

%% =========================
% 15. ORGANIZE DATA FOR EXPORT
% =========================
trace_names = {'Time_s', 'Clean_BCscore'};

all_traces_with_time = [a(:), Data_clean_mean_Basecorrect(:)];
% Column 1: time vector (a) 
% Column 2: your signal trace

max_trace_names = {'Clean_BCscore_Max'};

all_max_traces = [Data_clean_mean_BC_max];

auc_trace_names = {'Clean_BCscore_AUC'};

all_auc_traces = [Data_clean_mean_BC_auc];
%% =========================
% 16. EXPORT FULL TRACES TO EXCEL
% =========================
trace_table = array2table(all_traces_with_time, 'VariableNames', trace_names);
writetable(trace_table, excel_file, 'Sheet', name_file_ad);
% Writes the full peri-event traces into one sheet
% Each column is one type of summary trace

%% =========================
% 17. BUILD SHEET NAME FOR APPENDED SUMMARY DATA
% =========================
max_sheet_name = name_file_ad;

if length(max_sheet_name) >= 5
    prefix = max_sheet_name(1:2);
    mid    = regexprep(max_sheet_name(3:5), '\d+', '');
    suffix = max_sheet_name(6:end);
    max_sheet_name = [prefix mid suffix];
end
% This removes digits from a small part of the file name

%% =========================
% 18. APPEND MAX VALUES TO EXCEL
% =========================
new_max_table = table({name_file_ad}, 'VariableNames', {'Filename'});
new_max_table = [new_max_table array2table(all_max_traces, 'VariableNames', max_trace_names)];
% Create one-row table with file name + summary max metrics

if ismember(max_sheet_name, sheetnames(excel_file))
    existing_table = readtable(excel_file, 'Sheet', max_sheet_name);

    if ~ismember('Filename', existing_table.Properties.VariableNames)
        existing_table.Filename = repmat({''}, height(existing_table), 1);
    end

    existing_table = existing_table(:, [{'Filename'} max_trace_names]);
    new_max_table  = new_max_table(:,  [{'Filename'} max_trace_names]);

    combined_table = [existing_table; new_max_table];
    writetable(combined_table, excel_file, 'Sheet', max_sheet_name);
else
    writetable(new_max_table, excel_file, 'Sheet', max_sheet_name);
end
% Logic:
% if sheet exists -> read old table, append new row, write back
% if sheet does not exist -> create it

%% =========================
% 19. APPEND AUC VALUES TO EXCEL
% =========================
auc_sheet_name = [max_sheet_name '_AUC'];

new_auc_table = table({name_file_ad}, 'VariableNames', {'Filename'});
new_auc_table = [new_auc_table array2table(all_auc_traces, 'VariableNames', auc_trace_names)];

if ismember(auc_sheet_name, sheetnames(excel_file))
    existing_table = readtable(excel_file, 'Sheet', auc_sheet_name);

    if ~ismember('Filename', existing_table.Properties.VariableNames)
        existing_table.Filename = repmat({''}, height(existing_table), 1);
    end

    existing_table = existing_table(:, [{'Filename'} auc_trace_names]);
    new_auc_table  = new_auc_table(:,  [{'Filename'} auc_trace_names]);

    combined_table = [existing_table; new_auc_table];
    writetable(combined_table, excel_file, 'Sheet', auc_sheet_name);
else
    writetable(new_auc_table, excel_file, 'Sheet', auc_sheet_name);
end

fprintf('Data exported to %s\n', excel_file);
fprintf('Trace sheet: %s\n', name_file_ad);
fprintf('Max sheet:   %s\n', max_sheet_name);
fprintf('AUC sheet:   %s\n', auc_sheet_name);