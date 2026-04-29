% =========================================================================
% Objective: Frequency-domain processing and spectral estimates.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all, close all, clc
%%
%Addpaths to access Fieldtrio, CSDtoolbox and the file directory
addpath '\Users\gabri\OneDrive\Documents\MATLAB\fieldtrip-20250114';
addpath '\Users\gabri\OneDrive\Documents\MATLAB\CSDtoolbox\func';
addpath '\Users\gabri\OneDrive\Documents\MATLAB\CSDtoolbox\resource'
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\Scripts';
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\AUTRS 1000ms 8std\EEG AUTRS Uniform\AUTRS_Eyes_Closed\'

ft_defaults;

input_folder    = 'EEG\AUTRS 1000ms 8std\EEG AUTRS Uniform\AUTRS_Eyes_Closed\';
output_folder   = '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\Freq_Analysis\Alpha6\';

subject_list = [1:2 5:6 8:15 17:18 20 22:25 27:28 30:37 39:40 43:44 47:49 51 53:76 906];

for iSub = 1:length(subject_list)
    subject = subject_list(iSub);
    
    if subject < 10
        filenameSET = sprintf('AUTRS_00%d_U_EC.set', subject);
    elseif subject < 77
        filenameSET = sprintf('AUTRS_0%d_U_EC.set', subject);
    else
        filenameSET = sprintf('AUTRS_%d_U_EC.set', subject);
    end

    fullFileSET = fullfile(input_folder, filenameSET);

    %% Import files .set to FieldTrip

    cfg         = [];
    cfg.dataset = fullFileSET;
    data        = ft_preprocessing(cfg);

    cfg         = [];
    cfg.channel = setdiff(data.label, 'VEOG');  % exclude VEOG channel
    data        = ft_selectdata(cfg, data);

    %% Calculate CSD (Current-Source Density)
    
    % Specifying an EEG Montage
    E = data.label;

    %  Extraction of the 32-channel EEG montage to an array structure M
    M = ExtractMontage('10-5-System_Mastoids_EGI129.csd', E); 
    % MapMontage(M) % To verify the integrity of the EEG montage
    
    % Generate Transformation Matrices G and H
    % GetGH.m allows the specification of the so-called m-constant, which affects the flexibility of the spherical splines
    % Valid values for m are 2 to 10. The default, m = 4, causes a rigid spline interpolation
    % m = 3 (medium) and m = 2 (most) yield more flexible splines
    % Using values of m > 4 will result in increasingly stiff spline interpolations, thereby changing the spatial filter properties
    [G,H] = GetGH(M);

    % Prepare the input data
    D = cat(3, data.trial{:});  % convert to [32 x 249 x 111] array

    % Apply the CSD transformation
    X = CSD(D, G, H);

    % Convert to Fieldtrip struct to apply FFT
    nTrials  = size(X,3);
    nSamples = size(X,2);

    data_ft = [];
    data_ft.label = data.label;
    data_ft.fsample = data.fsample;
    data_ft.sampleinfo = data.sampleinfo;
    data_ft.trial = cell(1,nTrials);
    data_ft.time  = cell(1,nTrials);
    
    for i = 1:nTrials
        data_ft.trial{i} = X(:,:,i);                          
        data_ft.time{i}  = (0:(nSamples-1)) / data.fsample; 
    end

    %% Apply FFT
    cfg            = [];
    cfg.method     = 'mtmfft';      % analyses an entire spectrum for the entire data length (multitaper frequency transformation)
    cfg.output     = 'fourier';     % fourier spectrum
    cfg.channel    = 'all';         % all channels
    cfg.trials     = 'all';         % all trials
    cfg.taper      = 'hanning';     % multiple taper
    cfg.pad        = 'nextpow2';    % padding for FFT
    cfg.foilim     = [10 13];    % frequency alphax
    cfg.keeptrials = 'yes';         % conserve all trials
    cfg.outputfile = fullfile(output_folder, sprintf('subject_%d_freq.mat', subject));
    freq           = ft_freqanalysis(cfg, data_ft);

end