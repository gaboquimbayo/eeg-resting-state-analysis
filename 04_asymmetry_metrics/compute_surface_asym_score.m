% =========================================================================
% Objective: Computation of cortical/intracranial asymmetry metrics.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Limpieza inicial
clear all; close all; clc

%% —————— Parámetros dinámicos ——————
band          = 'Alpha4';        
electrodePair = 'F4F3';          % 'F4F3', 'F8F7', 'Fp2Fp1' o 'Frontal'
metricName    = 'All';       % 'Intention' or 'Creativity' or EI_Creativity

%% —————— Rutas ——————
rootDir         = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
scriptsDir      = fullfile(rootDir, 'Scripts');
freqDir         = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Freq_Analysis',       band);
surfaceAsymDir  = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Surface_Asym_Scores', band);

addpath(scriptsDir);
addpath(freqDir);
addpath(surfaceAsymDir);
ft_defaults;

freq_input_folder = freqDir;
output_folder     = surfaceAsymDir;

%% —————— Lista de sujetos ——————
tbl = readtable(fullfile(rootDir,'FinalData','FinalDataEyesClosed.xlsx'), 'VariableNamingRule','preserve');
allSubjects = tbl.Subject;

% switch metricName
%     case 'EI_Creativity'
%         % 1) Filtrar por EI alto/bajo
%         EI_vals = tbl.MeanEntIntention;
%         mean_EI = mean(EI_vals);
%         std_EI = std(EI_vals);
%         mask_EI = (EI_vals > mean_EI + 0.25*std_EI) | (EI_vals < mean_EI - 0.25*std_EI);
%         EI_Subjects = allSubjects(mask_EI);
%         EI_Table    = tbl(mask_EI, :);
% 
%         % 2) Creativity en el subconjunto
%         metric_Field   = 'MeanEntCreativity';
%         Creativity_values = EI_Table.(metric_Field);
%         mean_Creativity = mean(Creativity_values);
%         std_Creativity = std(Creativity_values);
%         maskCreativity = (Creativity_values > mean_Creativity + 0.25*std_Creativity) | (Creativity_values < mean_Creativity - 0.25*std_Creativity);
%         subject_list = EI_Subjects(maskCreativity);
%     otherwise
%         % 'Creativity' o 'Intention'
%         metric_Field   = ['MeanEnt' metricName];
%         Creativity_values = tbl.(metric_Field);
% 
%         m = mean(Creativity_values);
%         s = std(Creativity_values);
% 
%         mask_metric = (Creativity_values > m + 0.25*s) | (Creativity_values < m - 0.25*s);
%         subject_list = allSubjects(mask_metric);
% end

subject_list = allSubjects;
vector_asym_scores  = nan(numel(subject_list),1);

%% —————— Bucle de cálculo ——————
for iSub = 1:numel(subject_list)
    subj = subject_list(iSub);

    % --- Carga de datos freq ---
    freq_file = fullfile(freq_input_folder, sprintf('subject_%d_freq.mat', subj));
    Fdata     = load(freq_file).freq;

    % --- Cálculo de log-power por canal ---
    F          = Fdata.fourierspctrm;      
    pow_spctrm = abs(F).^2;                                 % [trials x chans x freqs]
    pow_spctrm = squeeze(median(pow_spctrm,1));             % [1 x chans x freqs] → [chans x freqs]
    pow_spctrm = log(mean(pow_spctrm,2));                   % promedio en freq + log → [chans x 1]

    % --- Preparar índices frontales promedio ---
    left_avg_elec  = {'Fp1','F3','F7'};
    right_avg_elec = {'Fp2','F4','F8'};
    [~,idxLavg]    = ismember(left_avg_elec,  Fdata.label);
    [~,idxRavg]    = ismember(right_avg_elec, Fdata.label);
    meanL = mean(pow_spctrm(idxLavg));
    meanR = mean(pow_spctrm(idxRavg));

    % --- Elegir par de electrodos y calcular asimetría ---
    switch electrodePair
        case 'Frontal'
            asym_score = meanR - meanL;

        otherwise
            % definir canales según par
            switch electrodePair
                case 'F4F3'
                    chR = 'F4'; chL = 'F3';
                case 'F8F7'
                    chR = 'F8'; chL = 'F7';
                case 'Fp2Fp1'
                    chR = 'Fp2'; chL = 'Fp1';
                otherwise
                    error('electrodePair inválido.');
            end
            idxL = find(strcmp(Fdata.label, chL));
            idxR = find(strcmp(Fdata.label, chR));
            asym_score = pow_spctrm(idxR) - pow_spctrm(idxL);
    end

    vector_asym_scores(iSub) = asym_score;
end

%% —————— Guardar resultados ——————
outName    = sprintf('%s_asym_scores_%s.mat', electrodePair, metricName);
outputFile = fullfile(output_folder, outName);
save(outputFile, 'vector_asym_scores');

fprintf('Surface asymmetry scores saved to:\n%s\n', outputFile);
