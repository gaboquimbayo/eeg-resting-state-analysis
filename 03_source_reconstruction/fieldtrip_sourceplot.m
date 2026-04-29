% =========================================================================
% Objective: FieldTrip source modeling and group aggregation.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Limpieza inicial
clear all; clc

%% —————— Parámetros dinámicos ——————
band   = 'Alpha2';    
level  = 'low';               % low or high or in blanck (for all subjects)
metric = 'EI';        % 'EI' or 'Creativity' or EI_Creativity

%% —————— Rutas ——————
rootDir     = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
ftPath      = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114');
scriptsDir  = fullfile(rootDir, 'Scripts');
grandAvgDir = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','GrandAverage', band);

addpath(ftPath);
addpath(scriptsDir);
addpath(grandAvgDir);
ft_defaults;

%% —————— Carga de la fuente grand average ——————
% sprintf('source_grandavg_%s_%s.mat', level, metric); sprintf('source_grandavg_%s.mat', metric);
GA_filename = sprintf('source_grandavg_%s_%s.mat', level, metric);
GA_path     = fullfile(grandAvgDir, GA_filename);

S            = load(GA_path);
GA_source    = S.grandavg;

%% —————— Normalización y log-transform ——————
pow           = GA_source.pow;
inside        = GA_source.inside;
pow_inside    = pow(inside);                % tomamos solo los valores dentro
pow_norm      = pow_inside ./ sum(pow_inside);
log_pow_norm  = log(pow_norm);

% Volvemos a llenar el vector completo
GA_source.pow          = nan(numel(GA_source.pow), 1);
GA_source.pow(inside)  = log_pow_norm;

%% —————— Plot en superficie ——————
cfg               = [];
cfg.method        = 'surface';
cfg.funparameter  = 'pow';
cfg.maskparameter = 'pow';
cfg.opacitylim    = 'minzero';
cfg.opacitymap    = 'rampdown';
cfg.funcolormap   = 'parula';
cfg.colorbar      = 'yes';
% 
ft_path = fileparts(which('ft_defaults'));  
cfg.surffile    = fullfile(ft_path,'template','anatomy','surface_pial_left.mat');

ft_sourceplot(cfg, GA_source);

% Ajuste de la escala de colores
clim([-13, -8]);
c = colorbar;
c.TickLabelInterpreter = 'latex';
c.Ticks               = [-12.5, -8.5];
c.FontSize            = 13;
c.Label.Interpreter   = 'latex';
c.Label.String        = 'More $\alpha \rightarrow$';
c.Label.FontSize      = 20;
c.Label.HorizontalAlignment = 'center';

view([-90 0]);
camlight;
lighting gouraud;

% —————— Title with band, level & metric ——————
% levelLabel = [upper(level(1)), level(2:end)];  
% titleStr   = sprintf('%s power (%s %s-%s)', band(1:6), levelLabel, metric(1:2), metric(4:end));
% 
% annotation('textbox', [0.2, 0.9, 0.6, 0.1], ...
%     'String', titleStr, ...
%     'FontSize', 16, ...
%     'FontName', 'Times New Roman', ...
%     'FontWeight', 'bold', ...
%     'Interpreter', 'latex', ...
%     'EdgeColor', 'none', ...
%     'HorizontalAlignment', 'center');
