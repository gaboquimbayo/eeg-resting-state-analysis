% =========================================================================
% Objective: Computation of cortical/intracranial asymmetry metrics.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

%% Limpieza inicial
clear all; clc

%% —————— Parámetros ——————
band                 = 'Alpha2';                
metricName           = 'Creativity';           % 'Intention' or 'Creativity' or EI_Creativity
correctionType       = 'uncorrected';           % 'uncorrected' o 'corrected'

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

%% —————— Cargar máscara y posiciones ——————
maskFile    = fullfile(reconDir, 'MASK.mat');
mask3D      = load(maskFile).mask;
elecFile    = fullfile(reconDir, 'elecpos.mat');
elecpos     = load(elecFile).elecpos;

%% —————— Cargar métrica y sujetos ——————
tbl = readtable(fullfile(rootDir,'FinalData','FinalDataEyesClosed.xlsx'), 'VariableNamingRule','preserve');
allSubjects = tbl.Subject;

switch metricName
    case 'EI_Creativity'
        % 1) Filtrar por EI alto/bajo
        EI_vals = tbl.MeanEntIntention;
        mean_EI = mean(EI_vals);
        std_EI = std(EI_vals);
        mask_EI = (EI_vals > mean_EI + 0.25*std_EI) | (EI_vals < mean_EI - 0.25*std_EI);
        EI_Subjects = allSubjects(mask_EI);
        EI_Table    = tbl(mask_EI, :);

        % 2) Creativity en el subconjunto
        Creativity_values = EI_Table.MeanEntCreativity;
        mean_Creativity = mean(Creativity_values);
        std_Creativity = std(Creativity_values);
        high_subs = EI_Subjects(Creativity_values > mean_Creativity + 0.25*std_Creativity);
        low_subs = EI_Subjects(Creativity_values < mean_Creativity - 0.25*std_Creativity);

        mask_metric = (Creativity_values > mean_Creativity + 0.25*std_Creativity) | (Creativity_values < mean_Creativity - 0.25*std_Creativity);
        subject_list = EI_Subjects(mask_metric);
        
    otherwise
        % 'Creativity' o 'Intention'
        metric_Field   = ['MeanEnt' metricName];
        metric_values = tbl.(metric_Field);

        m = mean(metric_values);
        s = std(metric_values);

        high_subs = allSubjects(metric_values > m + 0.25*s);
        low_subs = allSubjects(metric_values < m - 0.25*s);

        mask_metric = (metric_values > m + 0.25*s) | (metric_values < m - 0.25*s);
        subject_list = allSubjects(mask_metric);

end


%% —————— Cargar IC asimetría ——————
icFile   = sprintf('IC_asym_scores_%s.mat', metricName);
load(fullfile(inputICDir, icFile), 'matrix_asym_scores');
IC_scores = matrix_asym_scores;

%% —————— Separar altos/bajos por métrica ——————
idxHigh = ismember(subject_list, high_subs);
idxLow  = ismember(subject_list, low_subs);
asym_high = IC_scores(idxHigh, :);
asym_low  = IC_scores(idxLow,  :);

%% —————— Estadística no corregida ——————
nVox = size(IC_scores,2);
pVals = nan(1,nVox);
Zvals = nan(1,nVox);
for v = 1:nVox
    [p,~,st]       = ranksum(asym_high(:,v), asym_low(:,v));
    pVals(v)       = p;
    Zvals(v)       = st.zval;
end

threshMask      = pVals < 0.05;
Z3D             = zeros(size(mask3D));
Z3D(mask3D)     = Zvals;
thresh3D        = zeros(size(mask3D));
thresh3D(mask3D)= threshMask;
CC              = bwconncomp(thresh3D, 6);
clusterMass     = cellfun(@(pix) sum(abs(Z3D(pix))), CC.PixelIdxList);
sigIdx_un       = find(clusterMass>0);
voxIdx_un       = vertcat(CC.PixelIdxList{sigIdx_un});

%% —————— Permutaciones para corregido ——————
if strcmp(correctionType, 'corrected')
    nPerm     = 500;
    alfa      = 0.05;
    nHigh     = size(asym_high,1);
    nLow      = size(asym_low,1);
    allData   = [asym_high; asym_low];
    maxMassNull = zeros(1,nPerm);
    for pi = 1:nPerm
        rp          = randperm(nHigh+nLow);
        permHigh    = allData(rp(1:nHigh),:);
        permLow     = allData(rp(nHigh+1:end),:);
        pP          = nan(1,nVox);
        zP          = nan(1,nVox);
        for v = 1:nVox
            [pTemp,~,sTemp] = ranksum(permHigh(:,v), permLow(:,v));
            pP(v)           = pTemp;
            zP(v)           = sTemp.zval;
        end
        thMaskP      = pP < alfa;
        ZmapP3D      = zeros(size(mask3D));
        ZmapP3D(mask3D) = zP;
        thr3D_P      = zeros(size(mask3D));
        thr3D_P(mask3D) = thMaskP;
        CCp          = bwconncomp(thr3D_P,6);
        massP        = cellfun(@(pix) sum(abs(ZmapP3D(pix))), CCp.PixelIdxList);
        maxMassNull(pi) = max([0, massP]);
    end
    clusterThresh = prctile(maxMassNull,30);
    sigIdx_corr  = find(clusterMass > clusterThresh);
    voxIdx_corr  = vertcat(CC.PixelIdxList{sigIdx_corr});
    
    % Reportar resultados
    fprintf('Número total de clústeres encontrados (p < %.2f sin corregir): %d\n', alfa, CC.NumObjects);
    fprintf('Umbral de cluster mass (alpha=0.05): %.3f\n', clusterThresh);
    fprintf('Número de clústeres significativos tras corrección: %d\n', length(sigIdx_corr));
    fprintf('Número de voxeles en cluster significativo: %d\n', length(voxIdx_corr));
end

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
source_metric.stat(voxToPlot) = Z3D(voxToPlot);

% outName    = sprintf('source_overlap_%s_%s.mat', metricName, correctionType);
% outputFile = fullfile(outputfolder, outName);
% save(outputFile, 'source_metric');
% fprintf('source overlap saved to:\n%s\n', outputFile);

%% —————— Plot con FT ——————
cfg                = [];
cfg.method         = 'ortho';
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

% Título dinámico
% titleStr = sprintf('%s (%s)', [upper(correctionType(1)), correctionType(2:end)], metricName);
% title(titleStr, 'FontSize', 18, 'FontName', 'Times New Roman', ...
%       'FontWeight', 'bold', 'Interpreter', 'latex');

camlight; lighting gouraud;
