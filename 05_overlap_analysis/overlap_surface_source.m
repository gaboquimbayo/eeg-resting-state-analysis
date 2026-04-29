% =========================================================================
% Objective: Overlap analyses across metrics and modalities.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Limpieza inicial
clear all; clc

%% —————— Parámetros dinámicos ——————
band            = 'Alpha2';    % p.ej. 'Alpha3', 'Alpha4_10', etc.
metricName1      = 'Creativity';           % 'Intention' or 'Creativity' or 'EI_Creativity'
metricName2      = 'Intention';
electrodePair   = 'F4F3';        % p.ej. 'F4F3', 'F8F7', 'Fp2Fp1', 'frontal'
correctionType  = 'uncorrected';  % 'uncorrected' o 'corrected'

%% —————— Rutas ——————
rootDir        = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
ftPath         = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114');
scriptsDir     = fullfile(rootDir, 'Scripts');
finalDataDir   = fullfile(rootDir, 'FinalData');
corrDir        = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Source_Correlation', band);
overlapDir     = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Source_Overlap',     band);
outputDir      = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Overlap_Between_Metrics', band);

% Agregar paths
addpath(ftPath);
addpath(scriptsDir);
addpath(finalDataDir);
addpath(corrDir);
addpath(overlapDir);
addpath(outputDir)
ft_defaults;

%% —————— Cargar estructuras ——————
input_folder     = corrDir;
input_folder_IC  = overlapDir;

% Archivo de correlación
corr_file = fullfile(input_folder, sprintf('%s_%s.mat', electrodePair, metricName1));
source_corr      = load(corr_file).sourcePlot;
source_corr.stat(source_corr.stat==0) = NaN;
voxels_corr      = find(~isnan(source_corr.stat));

% Archivo de solapamiento IC
corr_file2 = fullfile(input_folder, sprintf('%s_%s.mat', electrodePair, metricName2));
source_corr2      = load(corr_file2).sourcePlot;
source_corr2.stat(source_corr2.stat==0) = NaN;
voxels_corr2      = find(~isnan(source_corr2.stat));

% Intersecciones
intersect_voxels    = intersect(voxels_corr, voxels_corr2);
only_corr           = setdiff(voxels_corr, intersect_voxels);
only_corr2          = setdiff(voxels_corr2, intersect_voxels);

% Construir estructura de solapamiento
source_overlap          = [];
source_overlap.dim      = source_corr.dim;
source_overlap.inside   = source_corr.inside;
source_overlap.pos      = source_corr.pos;
source_overlap.stat     = nan(size(source_corr.pos,1),1);
source_overlap.stat(only_corr)        = 0;
source_overlap.stat(intersect_voxels) = 2;
source_overlap.stat(only_corr2)   = -2;

% —————— Guardar la estructura source_overlap ——————
% outFile = fullfile(outputDir, sprintf('source_overlap_%s_%s_%s.mat', electrodePair, metricName, correctionType));

% Guarda la variable source_overlap en ese .mat
% save(outFile, 'source_overlap');
% fprintf('source overlap saved to:\n%s\n', outFile);

%% —————— Visualización ——————
cfg = [];
cfg.method       = 'surface';
cfg.funparameter = 'stat';
cfg.funcolormap  = 'parula';
cfg.colorbar     = 'no';

ft_path = fileparts(which('ft_defaults'));  
cfg.surffile    = fullfile(ft_path,'template','anatomy','surface_pial_left.mat');

ft_sourceplot(cfg, source_overlap);
view([-90 0]);
clim([-2, 2]);

camlight;
lighting gouraud;

% % Título dinámico
% titleStr = sprintf('Overlap between voxels associated with %s asymmetry\nand voxels associated with EI-Creativity (%s)', ...
%                    electrodePair, correctionType);
% title(titleStr, ...
%       'FontSize', 18, ...       
%       'FontName', 'Times New Roman', ...  
%       'FontWeight', 'bold', ...  
%       'Interpreter', 'latex');
