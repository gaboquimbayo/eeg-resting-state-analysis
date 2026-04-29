% =========================================================================
% Objective: Computation of cortical/intracranial asymmetry metrics.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Limpieza inicial
clear all; clc;

%% —————— Parámetros ——————
band            = 'Alpha2';
correctionType  = 'uncorrected';           % 'uncorrected' o 'corrected'
std_threshold   = 0;                  % Umbral en desviaciones estándar para definir "alto" y "bajo"

%% —————— Rutas ——————
rootDir       = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
ftPath        = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114');
% ... (El resto de tus rutas permanece igual)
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

%% —————— Cargar máscara y posiciones ——————
maskFile    = fullfile(reconDir, 'MASK.mat');
mask3D      = load(maskFile).mask;
elecFile    = fullfile(reconDir, 'elecpos.mat');
elecpos     = load(elecFile).elecpos;

%% —————— Definir Grupos para Hipótesis Fisiológica ——————
% Este bloque implementa la nueva lógica recomendada.

% 1) Cargar todos los datos de comportamiento
tbl = readtable(fullfile(rootDir,'FinalData','FinalDataEyesClosed.xlsx'), 'VariableNamingRule','preserve');

% 2) PASO 1: Seleccionar a todos los sujetos con ALTA CREATIVIDAD
creativity_all = tbl.MeanEntCreativity;
m_creat = mean(creativity_all);
s_creat = std(creativity_all);
is_high_creative = creativity_all > m_creat + std_threshold * s_creat;

% Crear una tabla solo con los sujetos altamente creativos
tbl_high_creative = tbl(is_high_creative, :);
fprintf('Se encontraron %d sujetos con alta creatividad.\n', height(tbl_high_creative));
%%
% 3) PASO 2: Dentro del subgrupo de creativos, dividirlos por INTENCIÓN
intention_subgroup = tbl_high_creative.MeanEntIntention;
m_intent_subgroup = mean(intention_subgroup);
s_intent_subgroup = std(intention_subgroup);

% Identificar sujetos con alta y baja intención DENTRO del subgrupo
high_intent_mask = intention_subgroup > m_intent_subgroup + std_threshold * s_intent_subgroup;
low_intent_mask  = intention_subgroup < m_intent_subgroup - std_threshold * s_intent_subgroup;

% Obtener las listas de sujetos para cada grupo final
subs_high_intent = tbl_high_creative.Subject(high_intent_mask);
subs_low_intent  = tbl_high_creative.Subject(low_intent_mask);

fprintf('Grupo 1 (Alta Creatividad, Alta Intención): %d sujetos.\n', numel(subs_high_intent));
fprintf('Grupo 2 (Alta Creatividad, Baja Intención): %d sujetos.\n', numel(subs_low_intent));


%% —————— Cargar TODOS los scores de asimetría y seleccionar ——————
% --- IMPORTANTE ---
% Se asume que tienes un archivo con los scores de todos los sujetos.
% Reemplaza 'IC_asym_scores_ALL.mat' con el nombre de tu archivo.
icFile   = sprintf('IC_asym_scores_%s.mat', 'ALL');
load(fullfile(inputICDir, icFile), 'matrix_asym_scores');

allSubjects = [1:2 5:6 8:15 17:18 20 22:25 27:28 30:37 39:40 43:44 47:49 51 53:76 906];

% Encontrar los índices de nuestros sujetos de interés en la matriz general
idx_high_intent = ismember(allSubjects, subs_high_intent);
idx_low_intent  = ismember(allSubjects, subs_low_intent);

% Seleccionar los scores de asimetría para nuestros dos grupos finales
asym_high_intent = matrix_asym_scores(idx_high_intent, :);
asym_low_intent  = matrix_asym_scores(idx_low_intent,  :);

%% —————— Estadística no corregida ——————
nVox = size(matrix_asym_scores, 2);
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

%% —————— Permutaciones para corregido ——————
if strcmp(correctionType, 'corrected')
    nPerm     = 500;
    alfa      = 0.05;
    nHigh     = size(asym_high_intent, 1);
    nLow      = size(asym_low_intent, 1);
    allData   = [asym_high_intent; asym_low_intent];
    maxMassNull = zeros(1, nPerm);
    
    fprintf('Iniciando %d permutaciones...\n', nPerm);
    parfor pi = 1:nPerm % Se puede usar parfor si tienes el Parallel Computing Toolbox para acelerar
        rp          = randperm(nHigh + nLow);
        permHigh    = allData(rp(1:nHigh), :);
        permLow     = allData(rp(nHigh+1:end), :);
        
        pP = nan(1, nVox);
        zP = nan(1, nVox);
        for v = 1:nVox
            [pTemp, ~, sTemp] = ranksum(permHigh(:,v), permLow(:,v));
            pP(v)             = pTemp;
            zP(v)             = sTemp.zval;
        end
        
        thMaskP         = pP < alfa;
        ZmapP3D         = zeros(size(mask3D));
        ZmapP3D(mask3D) = zP;
        thr3D_P         = zeros(size(mask3D));
        thr3D_P(mask3D) = thMaskP;
        CCp             = bwconncomp(thr3D_P, 6);
        massP           = cellfun(@(pix) sum(abs(ZmapP3D(pix))), CCp.PixelIdxList);
        maxMassNull(pi) = max([0, massP]);
    end
    
    % --- CORRECCIÓN IMPORTANTE ---
    % Se usa el percentil 95 para un alfa de 0.05, no el 30.
    clusterThresh = prctile(maxMassNull, 95); 
    
    sigIdx_corr  = find(clusterMass > clusterThresh);
    voxIdx_corr  = vertcat(CC.PixelIdxList{sigIdx_corr});
    
    % Reportar resultados
    fprintf('Número total de clústeres encontrados (p < %.2f sin corregir): %d\n', alfa, CC.NumObjects);
    fprintf('Umbral de cluster mass (alpha=0.05 corregido): %.3f\n', clusterThresh);
    fprintf('Número de clústeres significativos tras corrección: %d\n', length(sigIdx_corr));
    if ~isempty(voxIdx_corr)
        fprintf('Número de voxeles en clúster significativo: %d\n', length(voxIdx_corr));
    end
end

% ... (El resto del código para seleccionar y plotear permanece igual) ...

%% —————— Selección según correctionType ——————
switch correctionType
    case 'uncorrected'
        voxToPlot = voxIdx_un;
    case 'corrected'
        voxToPlot = voxIdx_corr;
    otherwise
        error('correctionType debe ser ''uncorrected'' o ''corrected''');
end
%% —————— Preparar estructura para plot ——————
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
clim([-3, 3]);
c = colorbar; c.Direction = 'reverse';
c.TickLabelInterpreter = 'latex'; c.Ticks = [-2 0 2]; c.FontSize = 13;
c.Label.Interpreter = 'latex';
c.Label.String = '(\textit{Z}) Less activity $\rightarrow$';
c.Label.HorizontalAlignment = 'center';
c.Label.FontSize = 17;

camlight; lighting gouraud;