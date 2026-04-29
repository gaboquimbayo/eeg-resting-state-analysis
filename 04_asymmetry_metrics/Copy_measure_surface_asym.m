% =========================================================================
% Objective: Computation of cortical/intracranial asymmetry metrics.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all, close all, clc

addpath '\Users\gabri\OneDrive\Documents\MATLAB\fieldtrip-20250114';
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\Scripts';
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\FinalData';
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction'
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\Freq_Analysis\Alpha2'

freq_input_folder = 'EEG\EEG_SourceReconstruction\Freq_Analysis\Alpha4';

path_EI = '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\FinalData\FinalDataEyesClosed.xlsx';
T = readtable(path_EI, 'VariableNamingRule', 'preserve');

subjects_list = T.Subject;

high_EI = subjects_list;

nChannels = 32;
pow_alpha2_EI_high = nan(length(high_EI), nChannels);

count_high = 0;
count_low = 0;

for iSub = 1:length(subjects_list)
    subject = subjects_list(iSub);
    
    freq_file = fullfile(freq_input_folder, sprintf('subject_%d_freq.mat', subject));
    freq = load(freq_file).freq;

    F          = freq.fourierspctrm;    % amplitude and phase
    pow_spctrm = abs(F).^2;             % spectrum power (magnitude squared)    [nTrials x nChannels x nFreqs]
    pow_spctrm = median(pow_spctrm, 1); % spectrum power was averaged on Trials [1 x nChannels x nFreqs]
    pow_spctrm = squeeze(pow_spctrm);   % delete dims 1                         [nChannels x nFreqs]
    pow_spctrm = mean(pow_spctrm, 2);   % [nChannels x 1]
    
    if ismember(subject, high_EI)
        count_high = count_high + 1;
        pow_alpha2_EI_high(count_high, :) = pow_spctrm;
    end

end

%%

channel_labels = freq.label;
left_electrodes  = {'Fp1', 'F3', 'F7', 'FC1', 'FC5', 'FT9', 'C3', 'T7', 'CP1', 'CP5', 'TP9', 'P3', 'P7', 'O1'};
right_electrodes = {'Fp2', 'F4', 'F8', 'FC2', 'FC6', 'FT10', 'C4', 'T8', 'CP2', 'CP6', 'TP10', 'P4', 'P8', 'O2'};


% all electrodes
[found_left, idx_left] = ismember(channel_labels, left_electrodes); %left_electrodes
[found_right, idx_right] = ismember(channel_labels, right_electrodes); %right_electrodes

asym_scores_EI_high = log(pow_alpha2_EI_high(:, found_right)) - log(pow_alpha2_EI_high(:, found_left));

mean_asym_scores_EI_high = mean(asym_scores_EI_high);

%%
headmodel = ft_read_headmodel(['\Users\gabri\OneDrive\Documents\MATLAB\fieldtrip-20250114\' ...
    'template\headmodel\skin\standard_skin_5054.vol']);
headmodel.coordsys = 'ctf';

leftIdx = find(headmodel.bnd(1).pos(:,1) < 0);
insideMask = false(size(headmodel.bnd(1).pos,1),1);
insideMask(leftIdx) = true;

elec = load('elec_aligned.mat').elec_aligned;
elec.label = elec.label(found_left);
elec.elecpos = elec.elecpos(found_left, :);
elec.chanpos = elec.chanpos(found_left, :);
elec.chantype = elec.chantype(found_left, :);
elec.chanunit = elec.chanunit (found_left, :);

functional            = [];
functional.pos        = elec.elecpos; 
functional.inside     = true(14,1);
functional.unit       = 'mm';               
functional.coordsys   = 'ctf';
functional.pow        = mean_asym_scores_EI_high';

anatomical           = [];
anatomical.pos       = headmodel.bnd(1).pos;  % Nx3
anatomical.tri       = headmodel.bnd(1).tri;  % Mx3
anatomical.inside    = insideMask;
anatomical.unit      = 'mm';
anatomical.coordsys  = 'ctf'; 

cfg                  = [];
cfg.parameter        = 'pow';       
cfg.interpmethod     = 'sphere_weighteddistance'; 
cfg.sphereradius     = 40;          % radio en mm 

interp = ft_sourceinterpolate(cfg, functional, anatomical);

%%

figure; 
hold on;

% Dibujar la cabeza
ft_plot_headmodel(headmodel, 'facecolor', 'skin_light', 'edgecolor', 'k', 'edgealpha', 0.0);

% Dibujar los electrodos
ft_plot_sens(elec, 'elecshape', 'sphere', 'elecsize', 20, 'facecolor', 'k', 'facealpha', 0.75);

% Dibujar el mapa de asimetría
ft_plot_mesh(interp, 'vertexcolor', interp.pow, 'edgecolor', 'none'); 

% Configurar la barra de color
clim([-2.5, 2.5]); % clim([-2.5, 2.5]) for EI; clim([-2.5, 3.5]) 
c = colorbar;
c.TickLabelInterpreter = 'latex';
c.Ticks = [-2, 0, 2]; % c.Ticks = [-2 0 3]; [-2, 0, 2]
c.FontSize = 13;
c.Label.Interpreter = 'latex';
c.Label.String = 'Asymmetry score';     
c.Label.FontSize = 16;
c.Label.HorizontalAlignment = 'center';

view([-120 10]);
% Configuración de iluminación y cámara
camlight left;
camlight right;
lighting gouraud;

set(gca, 'Layer', 'top'); % Asegura que el título no quede tapado
