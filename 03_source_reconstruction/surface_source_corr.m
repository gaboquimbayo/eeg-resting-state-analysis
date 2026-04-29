% =========================================================================
% Objective: FieldTrip source modeling and group aggregation.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all, close all, clc
%%
alpha         = 'Alpha2';
electrodePair = 'F4F3';      % 'F4F3', 'F8F7', 'Fp2Fp1' o 'Frontal'
metric        = 'All';   % 'Intention' or 'Creativity' or EI_Creativity All

addpath '\Users\gabri\OneDrive\Documents\MATLAB\fieldtrip-20250114';
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\Scripts';
addpath(fullfile('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\IC_Asym_Scores', alpha));
addpath(fullfile('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\Surface_Asym_Scores', alpha(1:6)));

input_folder = fullfile('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\');
input_folder_surface = fullfile('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\Surface_Asym_Scores\', alpha(1:6));
input_folder_metric = fullfile('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\IC_Asym_Scores\', alpha);

output_folder = fullfile('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\Source_Correlation\', alpha);

vector_file = fullfile(input_folder_surface, sprintf('%s_asym_scores_%s.mat', electrodePair, metric));
surfaceAsym = load(vector_file).vector_asym_scores;

matrix_file = fullfile(input_folder_metric, sprintf('IC_asym_scores_%s.mat', metric));
sourceAsym = load(matrix_file).matrix_asym_scores;

mask_file = fullfile(input_folder, sprintf('MASK.mat'));
mask3D = load(mask_file).mask;

elecpos_file = fullfile(input_folder, sprintf('elecpos.mat'));
elecpos = load(elecpos_file).elecpos;

voxelPthresh   = 0.05;  % umbral a nivel de vóxel (sin corregir)
alphaCluster   = 0.05;  % nivel de significancia final para clúster
nPermutations  = 500;

[N , V] = size(sourceAsym);

pVals = zeros(1, V); 
rhoVals = zeros(1, V);

for vox = 1:V
    [rho, p] = corr(surfaceAsym, sourceAsym(:,vox), 'Type','Spearman');
    rhoVals(vox) = rho;
    pVals(vox) = p;
end

threshMask = pVals < voxelPthresh;

rho3D = zeros(size(mask3D));
rho3D(mask3D) = rhoVals;  

thresh3D = zeros(size(mask3D));
thresh3D(mask3D) = threshMask;

CC = bwconncomp(thresh3D, 6);
clusterMass_real = zeros(1, CC.NumObjects);

for cIdx = 1:CC.NumObjects
    theseVox = CC.PixelIdxList{cIdx};
    % Suma de la magnitud de la correlación
    clusterMass_real(cIdx) = sum(abs(rho3D(theseVox)));
end

%%

maxClusterMass_null = zeros(1, nPermutations);

for perm = 1:nPermutations
    % 1) mezclar (shuffle) surfaceAsym
    idxShuffle = randperm(N);
    surfaceAsym_shuffled = surfaceAsym(idxShuffle);
    
    % 2) recalcular correlación voxel a voxel
    perm_pVals   = nan(1, V);
    perm_rhoVals = nan(1, V);

    for vox = 1:V
        [rhoP, pP] = corr(surfaceAsym_shuffled, sourceAsym(:, vox), 'Type', 'Spearman');
        perm_rhoVals(vox) = rhoP;
        perm_pVals(vox)   = pP;
    end

    % 3) threshold
    threshMask_perm = perm_pVals < voxelPthresh;

    % 4) hacer un map 3D para rho
    perm_rho3D = zeros(size(mask3D));
    perm_rho3D(mask3D) = perm_rhoVals;

     % 5) encontrar clusters
    perm_thresh3D = zeros(size(mask3D));
    perm_thresh3D(mask3D) = threshMask_perm;

    CC_perm = bwconncomp(perm_thresh3D, 6);

    % 6) calcular su masa y quedarnos con la máxima
    clusterMass_perm = zeros(1, CC_perm.NumObjects);
    for cIdx = 1:CC_perm.NumObjects
        theseVox = CC_perm.PixelIdxList{cIdx};
        clusterMass_perm(cIdx) = sum(abs(perm_rho3D(theseVox)));
    end
    maxClusterMass_null(perm) = max([0, clusterMass_perm]);

end

%% a) Calcular el umbral basado en el percentil 95 (alpha=0.05)
clusterMassThreshold = prctile(maxClusterMass_null, 95);

% b) Identificar qué clústeres exceden el umbral
sigClusterIdx = find(clusterMass_real > clusterMassThreshold);

% c) Identificar voxeles en clúster objetivo
if isempty(sigClusterIdx)
    voxelIdxInCluster = [];
else
    voxelIdxInCluster = vertcat(CC.PixelIdxList{sigClusterIdx});
end

% d) Reportar resultados
fprintf('Número total de clústeres encontrados (p < %.2f sin corregir): %d\n', ...
    voxelPthresh, CC.NumObjects);
fprintf('Umbral de cluster mass (alpha=%.2f): %.3f\n', alphaCluster, clusterMassThreshold);
fprintf('Número de clústeres significativos tras corrección: %d\n', length(sigClusterIdx));
fprintf('Número de voxeles en cluster: %d\n', length(voxelIdxInCluster));

%%

% [x, y, z] = ind2sub(size(mask3D), voxelIdxInCluster);

% mri = ft_read_mri('standard_mri.mat');  % FieldTrip MRI template en MNI
% T   = mri.transform;   % matriz 4x4
% 
% % Crear una matriz Nx4
% nVox = length(voxelIdxInCluster);
% vox_hom = [x y z ones(nVox,1)]';   % 4 x nVox
% 
% xyz_mm  = T * vox_hom;            % 4 x nVox
% xyz_mm  = xyz_mm(1:3,:)';         % nVox x 3, descartar la última fila homogénea

%%

sourcePlot          = [];
sourcePlot.dim      = size(thresh3D);
sourcePlot.inside   = mask3D(:);
sourcePlot.pos      = elecpos;
sourcePlot.stat     = nan(size(sourcePlot.inside));
sourcePlot.stat(voxelIdxInCluster) = rho3D(voxelIdxInCluster);

%%

% output_file = fullfile(output_folder, sprintf('%s_%s.mat', electrodePair, metric));
% save(output_file, 'sourcePlot');

%%

cfg = [];
cfg.method        = 'ortho';      % Visualización en superficie 
cfg.funparameter  = 'stat';         % Usar el campo 'stat' del source
cfg.maskparameter = 'stat';         % Enmascara según los mismos valores
cfg.opacitylim    = 'zeromax';      % Rango de opacidad basado en los valores
cfg.opacitymap    = 'rampup';       % Mapeo de opacidad: más transparente para valores bajos
cfg.funcolormap   = 'plasma';       % Colormap
cfg.colorbar      = 'yes';          % Mostrar la barra de color

ft_path = fileparts(which('ft_defaults'));  
cfg.surffile    = fullfile(ft_path,'template','anatomy','surface_pial_left.mat');

ft_sourceplot(cfg, sourcePlot);
view([-90 0]);

clim([-0.4, 0.6]);

h = colorbar; 

h.TickLabelInterpreter = 'latex';
h.Ticks = [-0.3 0 0.5];
h.FontSize = 13;

h.Label.Interpreter = 'latex';
h.Label.String = '\textit{r}';
h.Label.HorizontalAlignment = 'center';
h.Label.FontSize = 20;

% title(sprintf('Surface-source correlation (%s)', electrodePair), ...
%     'FontSize', 16, ...       
%     'FontName', 'Times New Roman', ...  
%     'FontWeight', 'bold', ...  
%     'Interpreter', 'latex');  

camlight;
lighting gouraud;

%%
%% -------- 1)  Asegúrate de tener la matriz de transformación ------------
% Cargamos el template MRI de FieldTrip para tomar su transform (MNI)
ft_path = fileparts(which('ft_defaults'));
tmplMRI = ft_read_mri(fullfile(ft_path,'template','headmodel','standard_mri.mat'));

%% -------- 2)  Prepara el “source” que vas a grabar ----------------------
% Ejemplo A: solo el clúster significativo
sourceNI           = [];
sourceNI.dim       = size(mask3D);         % [X Y Z]
sourceNI.inside    = mask3D(:);            % vector lógico
sourceNI.transform = tmplMRI.transform;    % <‑‑ matriz 4×4 a MNI
sourceNI.coordsys  = 'mni';                % opcional pero aconsejable
sourceNI.stat      = nan(numel(mask3D),1); % inicializa
sourceNI.stat(voxelIdxInCluster) = rho3D(voxelIdxInCluster);

%% -------- 3)  Escribe a disco en NIfTI ---------------------------------
cfg            = [];
cfg.filetype   = 'nifti';
cfg.parameter  = 'stat';    % campo que acabas de crear
cfg.filename   = fullfile(output_folder, ...
                 sprintf('%s_%s_cluster', electrodePair, metric)); % sin .nii
ft_volumewrite(cfg, sourceNI);

fprintf('NIfTI guardado en: %s.nii\n', cfg.filename);
