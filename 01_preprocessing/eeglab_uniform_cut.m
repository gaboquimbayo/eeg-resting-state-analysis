% =========================================================================
% Objective: EEGLAB preprocessing and epoch quality control.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Epoch the data into trials and remove blinks
close all; clear all; clc;
addpath '/Users/user/Documents/MATLAB/eeglab2023.1';
addpath '/Users/user/Desktop/EEG Resting State Analysis';
closed = load('EC_epochs_8SD.mat'); % eyes_closed_epochs output of the previous script
open = load('EO_epochs_8SD.mat'); % eyes_open_epochs output of the previous script

closed.eyes_closed_epochs(closed.eyes_closed_epochs == 0) = NaN;
open.eyes_open_epochs(open.eyes_open_epochs == 0) = NaN;

Cmin = min(closed.eyes_closed_epochs);
Omin = min(open.eyes_open_epochs);

if Cmin<Omin
    overall_min = Cmin;
else
    overall_min = Omin;
end
for cond = 1:2
%% Load Data Files
if (cond == 1)
    P = '/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Separated/AUTRS_Eyes_Closed';
else
    P = '/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Separated/AUTRS_Eyes_Open';
end

S = dir(fullfile(P,'*.set'));

%% Initialize configurations
counter = [1:20 22:37 39:76 906];
%counter = 38;
for k = 1:numel(S)
    subid = counter(k);
    filename = S(k).name;

[ALLEEG EEG CURRENTSET ALLCOM] = eeglab;
EEG = pop_loadset('filename',filename ,'filepath',P);
[ALLEEG, EEG, CURRENTSET] = eeg_store( ALLEEG, EEG, 0 );
%EEG = eeg_checkset( EEG );

EEG.data = EEG.data(:,:,1:overall_min);
EEG.event = EEG.event(1:overall_min);
EEG.epoch = EEG.event(1:overall_min);

%% SAVE FILE
    if subid < 10
        if cond == 1
        %Change path accordingly
        savefilename = ['/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Uniform/AUTRS_Eyes_Closed/AUTRS_00' num2str(subid) '_U_EC'];
        else
         %Change path accordingly
        savefilename = ['/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Uniform/AUTRS_Eyes_Open/AUTRS_00' num2str(subid) '_U_EO'];
        end    
    elseif subid < 77
        if cond == 1
        %Change path accordingly
        savefilename = ['/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Uniform/AUTRS_Eyes_Closed/AUTRS_0' num2str(subid) '_U_EC'];
        else
        %Change path accordingly
        savefilename = ['/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Uniform/AUTRS_Eyes_Open/AUTRS_0' num2str(subid) '_U_EO'];
        end
    else
        if cond == 1
        %Change path accordingly
        savefilename = ['/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Uniform/AUTRS_Eyes_Closed/AUTRS_' num2str(subid) '_U_EC'];
        else
        %Change path accordingly
        savefilename = ['/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Uniform/AUTRS_Eyes_Open/AUTRS_' num2str(subid) '_U_EO'];
        end
    end

[ALLEEG EEG CURRENTSET] = pop_newset(ALLEEG, EEG, 2,'savenew',savefilename,'gui','off'); 
%EEG = eeg_checkset( EEG );

eeglab redraw;

end

end

