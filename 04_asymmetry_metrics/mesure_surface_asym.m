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

freq_input_folder = 'EEG\EEG_SourceReconstruction\Freq_Analysis\Alpha2';

path_EI = '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\FinalData\FinalDataEyesClosed.xlsx';
T = readtable(path_EI, 'VariableNamingRule', 'preserve');

subjects_list = T.Subject;

EI_values = T.MeanEntIntention; % MeanEntIntention MeanEntCreativity
mean_EI = mean(EI_values);
std_EI = std(EI_values);

high_EI = subjects_list(EI_values > (mean_EI + 0.25*std_EI));
low_EI  = subjects_list(EI_values < (mean_EI - 0.25*std_EI));

nChannels = 32;
pow_alpha2_EI_high = nan(length(high_EI), nChannels);
pow_alpha2_EI_low = nan(length(low_EI), nChannels);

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
    elseif ismember(subject, low_EI)
        count_low = count_low + 1;
        pow_alpha2_EI_low(count_low, :) = pow_spctrm;
    end

end

%%

channel_labels = freq.label;
left_electrodes  = {'Fp1', 'F3', 'F7', 'FC1', 'FC5', 'FT9', 'C3', 'T7', 'CP1', 'CP5', 'TP9', 'P3', 'P7', 'O1'};
right_electrodes = {'Fp2', 'F4', 'F8', 'FC2', 'FC6', 'FT10', 'C4', 'T8', 'CP2', 'CP6', 'TP10', 'P4', 'P8', 'O2'};

% avg frontal electrodes
% left_avg_electrodes  = {'Fp1', 'F3', 'F7'};
% right_avg_electrodes = {'Fp2', 'F4', 'F8'};
% 
% [~, idx_left_avg] = ismember(left_avg_electrodes, channel_labels);
% [~, idx_right_avg] = ismember(right_avg_electrodes, channel_labels);
% 
% mean_left_EI_low  = mean(pow_alpha2_EI_low(:, idx_left_avg), 2);
% mean_right_EI_low = mean(pow_alpha2_EI_low(:, idx_right_avg), 2);
% 
% mean_left_EI_high  = mean(pow_alpha2_EI_high(:, idx_left_avg), 2);
% mean_right_EI_high = mean(pow_alpha2_EI_high(:, idx_right_avg), 2);
% 
% asym_mean_EI_low  = log(mean_right_EI_low) - log(mean_left_EI_low);
% asym_mean_EI_high = log(mean_right_EI_high) - log(mean_left_EI_high);
% 
% [p_mean, ~, stats_mean] = ranksum(asym_mean_EI_high, asym_mean_EI_low);

% all electrodes
[found_left, idx_left] = ismember(channel_labels, left_electrodes); %left_electrodes
[found_right, idx_right] = ismember(channel_labels, right_electrodes); %right_electrodes

asym_scores_EI_low = log(pow_alpha2_EI_low(:, found_right)) - log(pow_alpha2_EI_low(:, found_left));
asym_scores_EI_high = log(pow_alpha2_EI_high(:, found_right)) - log(pow_alpha2_EI_high(:, found_left));

mean_asym_scores_EI_low = mean(asym_scores_EI_low);
mean_asym_scores_EI_high = mean(asym_scores_EI_high);

%%

% z-scores
num_medidas = length(left_electrodes);

% Wilcoxon rank sum test test
p_values = zeros(1, num_medidas);
z_values = zeros(1, num_medidas);

for i = 1:num_medidas
    [p, ~, stats] = ranksum(asym_scores_EI_high(:, i), asym_scores_EI_low(:, i));
    p_values(i) = p;            
    z_values(i) = stats.zval; 
end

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
functional.pow        = z_values'; % mean_asym_scores_EI_low or mean_asym_scores_EI_high, or z_values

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
clim([-2.5, 3.5]); % clim([-2.5, 2.5]) for EI; clim([-2.5, 3.5]) 
c = colorbar;
c.TickLabelInterpreter = 'latex';
c.Ticks = [-2, 0, 2]; % c.Ticks = [-2 0 3]; [-2, 0, 2]
c.FontSize = 13;
c.Label.Interpreter = 'latex';
c.Label.String = 'Difference (\textit{Z})';        % 'Difference (\textit{Z})' Asymmetry score; Low EI and IC
c.Label.FontSize = 16;
c.Label.HorizontalAlignment = 'center';

% 🔹 Agregar el título después de todo el trazado
text(0, 0, max(get(gca, 'ZLim')), 'Difference EI', ... %High Creativity and Surface asymmetry
    'FontSize', 18, ...
    'FontName', 'Times New Roman', ...
    'FontWeight', 'bold', ...
    'Interpreter', 'latex', ...
    'HorizontalAlignment', 'center');

view([-120 10]);
% Configuración de iluminación y cámara
camlight left;
camlight right;
lighting gouraud;

set(gca, 'Layer', 'top'); % Asegura que el título no quede tapado
