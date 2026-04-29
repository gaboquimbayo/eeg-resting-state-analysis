% =========================================================================
% Objective: FieldTrip source modeling and group aggregation.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all; close all; clc

% Parámetros
band       = 'Alpha4_10';                
metricName = 'EI_Creativity';            % 'Creativity', 'Intention', o 'EI_Creativity'

% Directorios
rootDir             = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
sourceAnalysisDir   = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Source_Analysis', band);
grandAverageDir     = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','GrandAverage',    band);

% Add paths
addpath(fullfile(rootDir, 'FinalData'));
addpath(fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114'));
addpath(fullfile(rootDir, 'Scripts'));
addpath(sourceAnalysisDir);
addpath(grandAverageDir);
ft_defaults;

input_folder  = sourceAnalysisDir;
output_folder = grandAverageDir;

% Leer tabla de métricas
tbl = readtable(fullfile(rootDir,'FinalData','FinalDataEyesClosed.xlsx'), 'VariableNamingRule','preserve');
allSubjects = tbl.Subject;

% Selección de sujetos y métrica según metricName
switch metricName
    case 'EI_Creativity'
        % 1) Filtrar por EI alto/bajo
        EIvals = tbl.MeanEntIntention;
        mEI = mean(EIvals);
        sEI = std(EIvals);
        maskEI = (EIvals > mEI + 0.25*sEI) | (EIvals < mEI - 0.25*sEI);
        selSubjects = allSubjects(maskEI);
        selTable    = tbl(maskEI, :);
        % 2) Ahora usar Creativity en el subconjunto
        metricField   = 'MeanEntCreativity';
        metric_values = selTable.(metricField);
        subjects_list = selSubjects;
    otherwise
        % 'Creativity' o 'Intention'
        metricField   = ['MeanEnt' metricName];
        metric_values = tbl.(metricField);
        subjects_list = allSubjects;
end

% Calcular umbral
m = mean(metric_values);
s = std(metric_values);

% Definir grupos alto/bajo
high_metric = subjects_list(metric_values > m + 0.25*s);
low_metric  = subjects_list(metric_values < m - 0.25*s);

% Mostrar resultados
fprintf('Metric: %s\n', metricName);
fprintf('Total subjects: %d\n', numel(subjects_list));
fprintf('High group: %d subjects\n', numel(high_metric));
fprintf('Low group:  %d subjects\n', numel(low_metric));

sourceAll    = cell(length(subjects_list), 1);
sourcelow    = cell(length(low_metric), 1);
sourcehigh   = cell(length(high_metric), 1);

count_high = 0;
count_low = 0;

for iSub = 1:length(subjects_list)
    subject = subjects_list(iSub);

    fullFileSET = fullfile(input_folder, sprintf('subject_%d_freq_source.mat', subject));
    source      = load(fullFileSET).source;
    source.pow  = source.avg.pow;        
    
    if ismember(subject, high_metric)
        count_high = count_high + 1;
        sourcehigh{count_high} = source;
    elseif ismember(subject, low_metric)
        count_low = count_low + 1;
        sourcelow{count_low} = source;
    end

    sourceAll{iSub} = source;

end

cfg = [];
cfg.parameter       = 'pow';
cfg.keepindividual  = 'no';
cfg.outputfile      = fullfile(output_folder, sprintf('source_grandavg_%s.mat', metricName));
sourceGrandAvg      = ft_sourcegrandaverage(cfg, sourceAll{:});

cfg = [];
cfg.parameter       = 'pow';
cfg.keepindividual  = 'no';
cfg.outputfile      = fullfile(output_folder, sprintf('source_grandavg_low_%s.mat', metricName));
sourceGrandAvgLow   = ft_sourcegrandaverage(cfg, sourcelow{:});

cfg = [];
cfg.parameter       = 'pow';
cfg.keepindividual  = 'no';
cfg.outputfile      = fullfile(output_folder, sprintf('source_grandavg_high_%s.mat', metricName));
sourceGrandAvgHigh  = ft_sourcegrandaverage(cfg, sourcehigh{:});
