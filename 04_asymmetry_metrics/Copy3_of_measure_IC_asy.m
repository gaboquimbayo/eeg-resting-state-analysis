% =========================================================================
% Objective: Computation of cortical/intracranial asymmetry metrics.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Limpieza inicial
clear all; clc;

%% —————— Parámetros ——————
band            = 'Alpha2';

%% —————— Rutas ——————
rootDir       = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
ftPath        = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114');
scriptsDir    = fullfile(rootDir, 'Scripts');
finalDataDir  = fullfile(rootDir, 'FinalData');
reconDir      = fullfile(rootDir, 'EEG','EEG_SourceReconstruction');
inputICDir    = fullfile(reconDir, 'IC_Asym_Scores', band);
outputfolder  = fullfile(reconDir, 'Source_Overlap', band);
addpath(ftPath);
addpath(scriptsDir);
addpath(finalDataDir);
addpath(reconDir);
addpath(inputICDir);
ft_defaults;

%% —————— Cargar datos necesarios ——————
maskFile    = fullfile(reconDir, 'MASK.mat');
mask3D      = load(maskFile).mask;
tbl         = readtable(fullfile(rootDir,'FinalData','FinalDataEyesClosed.xlsx'), 'VariableNamingRule','preserve');

% Cargar scores de asimetría y lista de sujetos
icFileMaster = 'IC_asym_scores_ALL.mat'; 
dataLoaded = load(fullfile(inputICDir, icFileMaster));
faa_roi_scores = dataLoaded.matrix_asym_scores;
subject_list_ALL       = [1:2 5:6 8:15 17:18 20 22:25 27:28 30:37 39:40 43:44 47:49 51 53:76 906];

%% —————— PASO 2: Seleccionar sujetos con ALTA CREATIVIDAD ——————
creativity_all = tbl.MeanEntCreativity;

% rangos
% std_threshold   = 0;
% m_creat = mean(creativity_all);
% s_creat = std(creativity_all);
% is_high_terc = creativity_all > m_creat + std_threshold * s_creat;
% is_mid_terc  = creativity_all > m_creat - std_threshold*s_creat & creativity_all <= m_creat + std_threshold*s_creat;
% is_low_terc  = creativity_all <= m_creat - std_threshold*s_creat;
%-------------------------------------


%  terciles (3 grups: “low”, “mid”, “high”)
edges_terc = prctile(creativity_all, [33.33, 66.67]);

is_low_terc    = creativity_all <= edges_terc(1);
is_mid_terc    = creativity_all >  edges_terc(1) & creativity_all <= edges_terc(2);
is_high_terc   = creativity_all >  edges_terc(2);
%------------------------------------


% Obtener la tabla y los IDs de los sujetos creativos
tbl_high_creative = tbl(is_high_terc, :);
tbl_mid_creative = tbl(is_mid_terc, :);
tbl_low_creative = tbl(is_low_terc, :);

subs_high_creative = tbl_high_creative.Subject;
subs_mid_creative = tbl_mid_creative.Subject;
subs_low_creative = tbl_low_creative.Subject;

fprintf('Se encontraron %d sujetos con alta creatividad.\n', length(subs_high_creative));
fprintf('Se encontraron %d sujetos con media creatividad.\n', length(subs_mid_creative));
fprintf('Se encontraron %d sujetos con baja creatividad.\n', length(subs_low_creative));

%% —————— PASO 3: Dividir a los creativos por su score de FAA (Median Split) ——————
% Encontrar los scores de FAA solo para el subgrupo de creativos
[~, creative_indices_in_all] = ismember(subs_high_creative, subject_list_ALL);

FAA = tbl.Alpha2F4F3(creative_indices_in_all);
% FAA = faa_roi_scores(creative_indices_in_all);

% rango
% median_faa = median(faa_scores_creative_subgroup);
% std_faa = std(faa_scores_creative_subgroup);
% 
% high_faa = faa_scores_creative_subgroup > median_faa + std_threshold*std_faa;
% mid_faa  = faa_scores_creative_subgroup > median_faa - std_threshold*std_faa & faa_scores_creative_subgroup <= median_faa + std_threshold*std_faa;
% low_faa  = faa_scores_creative_subgroup <= median_faa - std_threshold*std_faa;
%--------------------------------------------------------------------------------------


% terciles
edges_terc_faa = prctile(FAA, [33.33, 66.67]);

low_faa    = FAA <= edges_terc_faa(1);
mid_faa    = FAA >  edges_terc_faa(1) & FAA <= edges_terc_faa(2);
high_faa   = FAA >  edges_terc_faa(2);
%--------------------------------------------------------------------------------------


subs_high_faa = tbl_high_creative.Subject(high_faa);
subs_mid_faa  = tbl_high_creative.Subject(mid_faa);
subs_low_faa  = tbl_high_creative.Subject(low_faa);

fprintf('Grupo 1 (Alta Creatividad, Alto FAA): %d sujetos.\n', numel(subs_high_faa));
fprintf('Grupo 2 (Alta Creatividad, Media FAA): %d sujetos.\n', numel(subs_mid_faa));
fprintf('Grupo 3 (Alta Creatividad, Bajo FAA): %d sujetos.\n', numel(subs_low_faa));
%%
% intention_all = tbl.MeanEntIntention;
% 
% %  terciles (3 grups: “low”, “mid”, “high”)
% edges_ei = prctile(intention_all, [33.33, 66.67]);
% 
% is_low_ei    = intention_all <= edges_ei(1);
% is_mid_ei    = intention_all >  edges_ei(1) & intention_all <= edges_ei(2);
% is_high_ei   = intention_all >  edges_ei(2);
% %------------------------------------
% 
% tbl_high_ei = tbl(is_high_ei, :);
% tbl_low_ei  = tbl(is_low_ei, :);
% 
% subs_high_ei = tbl_high_ei.Subject;
% subs_low_ei  = tbl_low_ei.Subject;
% 
% common_subs_high = intersect(subs_high_ei, subs_high_faa); 
% common_subs_low  = intersect(subs_low_ei, subs_low_faa); 
% 
% asym_high_intent    = faa_roi_scores(ismember(subject_list_ALL, common_subs_high), :);
% asym_low_intent     = faa_roi_scores(ismember(subject_list_ALL, common_subs_low), :);

%% —————— PASO 4: Comparar la INTENCIÓN EMPRENDEDORA entre los grupos ——————

idx_high_intent = ismember(subject_list_ALL, subs_high_faa);
idx_low_intent  = ismember(subject_list_ALL, subs_low_faa);

% Seleccionar los scores de asimetría para nuestros dos grupos finales
asym_high_intent = faa_roi_scores(idx_high_intent, :);
asym_low_intent  = faa_roi_scores(idx_low_intent,  :);


%% —————— Estadística no corregida ——————
nVox = size(faa_roi_scores, 2);
pVals = nan(1, nVox);
Zvals = nan(1, nVox);
for v = 1:nVox
    % Se añade 'method', 'approximate' para asegurar que siempre se calcule st.zval
    [p, ~, st]   = ranksum(asym_high_intent(:,v), asym_low_intent(:,v), 'method', 'approximate');
    pVals(v)     = p;
    Zvals(v)     = st.zval;
end

threshMask      = pVals < 0.05;
Z3D             = zeros(size(mask3D));
Z3D(mask3D)     = Zvals;
thresh3D        = zeros(size(mask3D));
thresh3D(mask3D)= threshMask;
CC              = bwconncomp(thresh3D, 6);
clusterMass     = cellfun(@(pix) sum(abs(Z3D(pix))), CC.PixelIdxList);
sigIdx_un       = find(clusterMass > 0);
voxIdx_un       = vertcat(CC.PixelIdxList{sigIdx_un});

%% —————— Selección según correctionType ——————
voxToPlot = voxIdx_un;

%% —————— Preparar estructura para plot ——————
% —————— Cargar máscara y posiciones ——————
reconDir    = fullfile(rootDir, 'EEG','EEG_SourceReconstruction');
maskFile    = fullfile(reconDir, 'MASK.mat');
mask3D      = load(maskFile).mask;
elecFile    = fullfile(reconDir, 'elecpos.mat');
elecpos     = load(elecFile).elecpos;

source_metric          = [];
source_metric.dim      = size(mask3D);
source_metric.inside   = mask3D(:);
source_metric.pos      = elecpos;
source_metric.unit     = 'mm';
source_metric.stat     = nan(size(elecpos,1),1);

if ~isempty(voxToPlot)
    source_metric.stat(voxToPlot) = Z3D(voxToPlot);
end

%% —————— Plot con FT ——————
cfg                = [];
cfg.method         = 'surface';
cfg.funparameter   = 'stat';
cfg.maskparameter  = 'stat';
cfg.opacitymap     = 'vdown';
cfg.opacitylim     = 'maxabs';
cfg.funcolormap    = 'coolwarm';
cfg.colorbar       = 'yes';

ft_path = fileparts(which('ft_defaults'));  
cfg.surffile    = fullfile(ft_path,'template','anatomy','surface_pial_left.mat');

ft_sourceplot(cfg, source_metric);
view([-90 0]);
clim([-4, 4]);
c = colorbar; c.Direction = 'reverse';
c.TickLabelInterpreter = 'latex'; 
c.Ticks = [-3 0 3]; 
c.FontSize = 13;
c.Label.Interpreter = 'latex';
c.Label.String = '(\textit{Z}) Less activity $\rightarrow$';
c.Label.HorizontalAlignment = 'center';
c.Label.FontSize = 17;

titleStr = 'High vs Low';
title(titleStr, 'FontSize', 18, 'FontName', 'Times New Roman', ...
      'FontWeight', 'bold', 'Interpreter', 'latex');

camlight; lighting gouraud;