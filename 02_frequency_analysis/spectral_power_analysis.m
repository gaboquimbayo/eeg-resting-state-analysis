% =========================================================================
% Objective: Frequency-domain processing and spectral estimates.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Alpha-Power Analysis on Preprocesed Resting-State Data
close all; clear all; clc;

%Addpaths for EEGLAB and the file directory
addpath '/Users/user/Documents/MATLAB/eeglab2023.1';
%%Change the path accordingly
addpath '/Users/user/Desktop/EEG Resting State Analysis';

load('channel_labels.mat');

%% Store values in Struct
num_powers = 11; %number of avr power ranges we calculate
nchan = 32; %number of channels
nsub = 75; %number of subjects
srate = 250; %sampling rate
results = zeros(num_powers*nsub, nchan+1);

e=1; %Calculate eyes-closed and open separately (e=1:Eyes Closed, e=2:Eyes Open)
%% Load Data Files
if e==1 
filename = 'Eyes_Closed_1sec_8std.mat';
else 
filename = 'Eyes_Open_1sec_8std.mat';
end

load(filename, '-mat');

%% ALPHA POWER ANALYSIS 
counter = [1:20 22:37 39:76 906];

for k = 1:length(counter)
    subid = counter(k);
    dataset = Data(k).data;
    results((k-1)*num_powers+1:k*num_powers, 1) = subid;
    for ch=1:size(dataset,1)-1
        %%Method 1: pwelch
        NOVERLAP = 0;
        NFFT = srate;
        WINDOW = srate;
        [spectra,freqs] = pwelch(dataset(ch,:),WINDOW*2,[], NFFT, srate);
    
%         % Set the following frequency bands: delta=1-4, theta=4-8, lowAlpha=7-10, highAlpha=10-13, beta=13-30, gamma=30-80.
        deltaIdx   = find(freqs>1 & freqs<4);
        thetaIdx   = find(freqs>=4 & freqs<8);            
        lowAlphaIdx  = find(freqs>=7 & freqs<10);  
        highAlphaIdx = find(freqs>10 & freqs<=13);
        betaIdx  = find(freqs>13 & freqs<30);
        gammaIdx = find(freqs>30 & freqs<80);

        % Set the following frequency bands: Alpha1=8-13, Alpha2=7.5-12.5, Alpha3=7.5-10, Alpha4=10-12.5, Alpha5=7-13
        Alpha1Idx   = find(freqs>=8 & freqs<=13);
        Alpha2Idx   = find(freqs>=7.5 & freqs<=12.5);            
        Alpha3Idx  = find(freqs>=7.5 & freqs<=10);  
        Alpha4Idx = find(freqs>=10 & freqs<=12.5);
        Alpha5Idx = find(freqs>=7 & freqs<=13); 

%         % Compute absolute power.
        deltaPower = mean(10.^(spectra(deltaIdx)/10));
        thetaPower = mean(10.^(spectra(thetaIdx)/10));
        lowAlphaPower = mean(10.^(spectra(lowAlphaIdx)/10));
        highAlphaPower = mean(10.^(spectra(highAlphaIdx)/10));
        betaPower  = mean(10.^(spectra(betaIdx)/10));
        gammaPower = mean(10.^(spectra(gammaIdx)/10));

        % Compute absolute power.
         Alpha1Power = mean(10.^(spectra(Alpha1Idx)/10));
         Alpha2Power = mean(10.^(spectra(Alpha2Idx)/10));
         Alpha3Power = mean(10.^(spectra(Alpha3Idx)/10));
         Alpha4Power = mean(10.^(spectra(Alpha4Idx)/10));
         Alpha5Power = mean(10.^(spectra(Alpha5Idx)/10));

        total_powers = [Alpha1Power; Alpha2Power; Alpha3Power; Alpha4Power; Alpha5Power;deltaPower;thetaPower;lowAlphaPower;highAlphaPower;betaPower;gammaPower];
        results((k-1)*num_powers+1:k*num_powers, ch+1) = total_powers;
    end
end

% Turn it into a table, name the columns and export to excel
for i = 1:height(labels1)
    chan_labels(i) = string(labels1{i});
end
chan_labels = chan_labels(1:end-1);

freq_names = ["Alpha1","Alpha2","Alpha3","Alpha4","Alpha5","Delta","Theta","lowAlpha","highAlpha","Beta","Gamma"];
freq_names = repmat(freq_names,1,nsub);
freq_names = freq_names';

freq_ranges = ["8-13","7.5-12.5", "7.5-10","10-12.5","7-13","1-4", "4-8", "7-10", "10-13", "13-30", "30-80"];
freq_ranges = repmat(freq_ranges,1,nsub);
freq_ranges = freq_ranges';

if e==1
    Eyes_Closed_Power_1sec = array2table(results, 'VariableNames',["subid",chan_labels]);
    Eyes_Closed_Power_1sec.Freq_Range = freq_ranges;
    Eyes_Closed_Power_1sec = movevars(Eyes_Closed_Power_1sec,"Freq_Range","before","subid");
    
    Eyes_Closed_Power_1sec.Freq_Names = freq_names;
    Eyes_Closed_Power_1sec = movevars(Eyes_Closed_Power_1sec,"Freq_Names","before","Freq_Range");
    writetable(Eyes_Closed_Power_1sec, 'Eyes_Closed_Power_1sec_8std.xlsx');
else
    Eyes_Open_Power_1sec = array2table(results, 'VariableNames',["subid",chan_labels]);
    Eyes_Open_Power_1sec.Freq_Range = freq_ranges;
    Eyes_Open_Power_1sec = movevars(Eyes_Open_Power_1sec,"Freq_Range","before","subid");
    
    Eyes_Open_Power_1sec.Freq_Names = freq_names;
    Eyes_Open_Power_1sec = movevars(Eyes_Open_Power_1sec,"Freq_Names","before","Freq_Range");
    writetable(Eyes_Open_Power_1sec, 'Eyes_Open_Power_1sec_8std.xlsx');
end