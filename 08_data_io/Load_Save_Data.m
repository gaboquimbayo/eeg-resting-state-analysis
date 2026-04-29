% =========================================================================
% Objective: Data loading, export, and intermediate file handling.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Alpha-Power Analysis on Preprocesed Resting-State Data
close all; clear all; clc;
addpath '/Users/user/Documents/MATLAB/eeglab2023.1';
addpath '/Users/user/Desktop/EEG AUTRS Uniform/AUTRS_Eyes_Closed';
addpath '/Users/user/Desktop/EEG AUTRS Uniform/AUTRS_Eyes_Open';
addpath '/Users/user/Desktop/EEG Resting State Analysis';

%% Store values in Struct
Data = struct([]);

e = 1;
    %% Load Data Files
    if e==1 
    cond = "Eyes Closed";
    P = '/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Uniform/AUTRS_Eyes_Closed';
    else 
    cond = "Eyes Open";
    P = '/Users/user/Desktop/AUTRS 1000ms 8std/EEG AUTRS Uniform/AUTRS_Eyes_Open';
    end

    S = dir(fullfile(P,'*.set'));
    
    %% Initialize configurations
counter = [1:20 22:37 39:76 906];

for k = 1:length(counter)
        subid = counter(k);
        filename = S(k).name;

    [ALLEEG EEG CURRENTSET ALLCOM] = eeglab;
    EEG = pop_loadset('filename',filename ,'filepath',P);
    
    %Reshape the data to the format (nchan x frames*timepoints)
    nchan = size(EEG.data,1);
    frames = size(EEG.data,2);
    epochs = size(EEG.data,3);
    
    dataNEW = reshape(EEG.data, nchan, frames*epochs);
    Data(k).subid = subid;
    Data(k).data = dataNEW;

end % Save the output 'Data' for each condition. They will be used in the next step.
