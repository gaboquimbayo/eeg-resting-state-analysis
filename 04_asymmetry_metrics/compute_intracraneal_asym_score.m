% =========================================================================
% Objective: Computation of cortical/intracranial asymmetry metrics.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all; close all; clc

%% —————— Parameters ——————
band   = 'Alpha4';    
metricName = 'All';            % 'Intention' or 'Creativity'or 'EI_Creativity' or All

%% —————— Rutas ——————
rootDir     = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
scriptsDir  = fullfile(rootDir, 'Scripts');
srcDir      = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Source_Analysis',    band);
outDir      = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','IC_Asym_Scores',      band);

addpath(scriptsDir);
addpath(srcDir);
addpath(outDir);

source_input_folder = srcDir;
output_folder       = outDir;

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
%         metric_values = tbl.(metric_Field);
% 
%         m = mean(metric_values);
%         s = std(metric_values);
% 
%         mask_metric = (metric_values > m + 0.25*s) | (metric_values < m - 0.25*s);
%         subject_list = allSubjects(mask_metric);
% end

subject_list = allSubjects;
list_asym_scores = cell(length(subject_list), 1);

%% —————— Cálculo de IC Asymmetry ——————
for iSub = 1:numel(subject_list)
    subjID = subject_list(iSub);

    % Cargar fuente para este sujeto
    src_file = fullfile(source_input_folder, sprintf('subject_%d_freq_source.mat', subjID));
    S        = load(src_file);
    source   = S.source;

    % Extraer y normalizar pow dentro de 'inside'
    pow         = source.avg.pow;
    insideMask  = source.inside;
    pow_in      = pow(insideMask);
    pow_norm    = pow_in ./ sum(pow_in);
    log_pow     = log(pow_norm);
    source.pow          = nan(numel(pow), 1);
    source.pow(insideMask) = log_pow;

    % Coordenadas y valores
    posInside = source.pos(insideMask, :);
    valInside = source.pow(insideMask);

    % Índices hemisferios
    leftIdx  = find(posInside(:,1) < 0);
    rightIdx = find(posInside(:,1) > 0);

    % Calcular asimetría voxel a voxel
    nL = numel(leftIdx);
    asymAll = nan(nL,1);
    for k = 1:nL
        Lcoord = posInside(leftIdx(k), :);
        mirror = [-Lcoord(1), Lcoord(2), Lcoord(3)];
        dists  = sqrt(sum((posInside(rightIdx,:) - mirror).^2, 2));
        [~, idxMin]    = min(dists);
        bestR         = rightIdx(idxMin);
        asymAll(k)    = valInside(bestR) - valInside(leftIdx(k));
    end

    list_asym_scores{iSub} = asymAll;
end

%% —————— Construir matriz y guardar ——————
matrix_asym_scores = cell2mat(list_asym_scores')';

% Nombre de salida incluye la métrica
outName    = sprintf('IC_asym_scores_%s.mat', metricName);
outputFile = fullfile(output_folder, outName);
save(outputFile, 'matrix_asym_scores');

fprintf('IC asymmetry scores saved to:\n%s\n', outputFile);


%%
% newInside = false(size(source.inside)); 
% insideIdx = find(source.inside);
% newInside(insideIdx(leftIdx)) = true;
% 
% dim = source.dim;
% 
% mask = false(dim(1), dim(2), dim(3));
% mask(newInside) = true;
% 
% save('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\MASK.mat', ...
%     'mask')
% 
% elecpos = source.pos;
% save('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\elecpos.mat', ...
%     'elecpos')
