% =========================================================================
% Objective: Overlap analyses across metrics and modalities.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Limpieza inicial
clear all; close all; clc

%% —————— Parámetros dinámicos ——————
band            = 'Alpha2';    % p.ej. 'Alpha3', 'Alpha4_10', etc.
metricName1     = 'Creativity';           % 'Intention' or 'Creativity' or 'EI_Creativity'
metricName2     = 'Intention';           % 'Intention' or 'Creativity' or 'EI_Creativity'
electrodePair   = 'F4F3';        % p.ej. 'F4F3', 'F8F7', 'Fp2Fp1', 'frontal'
correctionType  = 'uncorrected';  % 'uncorrected' o 'corrected'

%% —————— Rutas ——————
rootDir        = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
ftPath         = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114');
scriptsDir     = fullfile(rootDir, 'Scripts');
finalDataDir   = fullfile(rootDir, 'FinalData');
input_folder   = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Overlap_Between_Metrics', band);

% Agregar paths
addpath(ftPath);
addpath(scriptsDir);
addpath(finalDataDir);
addpath(input_folder);
ft_defaults;

%% Carga ambos archivos
S1_file = fullfile(input_folder, sprintf('source_overlap_%s_%s_%s.mat', electrodePair, metricName1, correctionType));
S2_file = fullfile(input_folder, sprintf('source_overlap_%s_%s_%s.mat', electrodePair, metricName2, correctionType));

S1 = load(S1_file);
S2 = load(S2_file);

mask1 = S1.source_overlap.stat == 2;
mask2 = S2.source_overlap.stat == 2;

%% Construir estructura combinada
comb          = S1.source_overlap;          % hereda dim, pos, inside…
comb.stat     = nan(size(comb.stat));       % arranca vacía
comb.stat(mask1)                 = 0.4;       % voxeles solo en S1
comb.stat(mask2)                 = -2;       % voxeles solo en S2 (siempre pisa el 1 donde haya intersección)
comb.stat(mask1 & mask2)         = 2;       % voxeles en ambos

%% Visualización
cfg = [];
cfg.method       = 'surface';
cfg.funparameter = 'stat';
cfg.funcolormap  = 'parula';
cfg.colorbar     = 'no';
figure;
ft_sourceplot(cfg, comb);
view([-90 0]); clim([-2 2]);
camlight; lighting gouraud;

titleStr = sprintf([
    'Superposition of overlaps between voxels associated\n with %s asymmetry' ...
    ' and (%s & %s)'], ...
    electrodePair, metricName1, metricName2);

% y luego:
h = title(titleStr, ...
    'FontSize', 18, ...          % o el tamaño que prefieras
  'FontWeight', 'normal', ...  % peso normal en vez de bold
  'FontName', 'Times New Roman'...
);

% Intention Azul Oscuro
% Creativity Verde
% Overlap Amarillo