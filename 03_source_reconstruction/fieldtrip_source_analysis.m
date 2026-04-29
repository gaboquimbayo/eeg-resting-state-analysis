% =========================================================================
% Objective: FieldTrip source modeling and group aggregation.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all, close all, clc

%Addpaths to access Fieldtrio, CSDtoolbox and the file directory
addpath '\Users\gabri\OneDrive\Documents\MATLAB\fieldtrip-20250114';
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\Scripts';
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction'
addpath '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\AUTRS 1000ms 8std\EEG AUTRS Uniform\AUTRS_Eyes_Closed\'

ft_defaults;

input_folder      = 'EEG\AUTRS 1000ms 8std\EEG AUTRS Uniform\AUTRS_Eyes_Closed\';
freq_input_folder = '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\Freq_Analysis\Alpha4';
output_folder     = '\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\Source_Analysis\Alpha4_10';

subject_list = [1:2 5:6 8:15 17:18 20 22:25 27:28 30:37 39:40 43:44 47:49 51 53:76 906];

headmodel = ft_read_headmodel('standard_bem.mat'); % load headmodel
headmodel.coordsys = 'ctf'; % set up same coordsys as data
%%
% function for semi-automatic electrode adjustment
function T = apply_transformations(rotate, scale, translate)
    % Define the identity matrix
    T = eye(4);
    
    % ========== 1) ROTATION ==========
    % Define rotation matrices (assuming the convention Rx * Ry * Rz)
    Rx = eye(4);
    Ry = eye(4);
    Rz = eye(4);
    
    % Rotate around X axis
    thetaX = deg2rad(rotate(1));  % Convert degrees to radians
    Rx(2,2) = cos(thetaX);
    Rx(2,3) = -sin(thetaX);
    Rx(3,2) = sin(thetaX);
    Rx(3,3) = cos(thetaX);
    
    % Rotate around Y axis
    thetaY = deg2rad(rotate(2));  % Convert degrees to radians
    Ry(1,1) = cos(thetaY);
    Ry(1,3) = sin(thetaY);
    Ry(3,1) = -sin(thetaY);
    Ry(3,3) = cos(thetaY);
    
    % Rotate around Z axis
    thetaZ = deg2rad(rotate(3));  % Convert degrees to radians
    Rz(1,1) = cos(thetaZ);
    Rz(1,2) = -sin(thetaZ);
    Rz(2,1) = sin(thetaZ);
    Rz(2,2) = cos(thetaZ);
    
    % Combine rotations (order of rotations: Z -> Y -> X)
    Trot = Rz * Ry * Rx;
    T = Trot * T;
    
    % ========== 2) SCALING ==========
    % Diagonal matrix with scale values for X, Y, Z
    Tscale = eye(4);
    Tscale(1,1) = scale(1);  % Scale along X
    Tscale(2,2) = scale(2);  % Scale along Y
    Tscale(3,3) = scale(3);  % Scale along Z
    
    T = Tscale * T;
    
    % ========== 3) TRANSLATION ==========
    % Translation matrix
    Ttrans = eye(4);
    Ttrans(1,4) = translate(1);  % Translate along X
    Ttrans(2,4) = translate(2);  % Translate along Y
    Ttrans(3,4) = translate(3);  % Translate along Z
    
    T = Ttrans * T;
end

for iSub = 1:length(subject_list)
    subject = subject_list(iSub);
    
    if subject < 10
        filenameSET = sprintf('AUTRS_00%d_U_EC.set', subject);
    elseif subject < 77
        filenameSET = sprintf('AUTRS_0%d_U_EC.set', subject);
    else
        filenameSET = sprintf('AUTRS_%d_U_EC.set', subject);
    end

    fullFileSET = fullfile(input_folder, filenameSET);

    %% Import files .set to FieldTrip

    cfg         = [];
    cfg.dataset = fullFileSET;
    data        = ft_preprocessing(cfg);

    cfg         = [];
    cfg.channel = setdiff(data.label, 'VEOG');  % exclude VEOG channel
    data        = ft_selectdata(cfg, data);
    
    %% Align elec positions on headmodel

    % These parameters were adjusted based on prior inspection
    rotate      = [0 0 90];       % Rotation in degrees about [x y z]
    scale       = [0.88 1.05 1];  % Scaling factors for [x y z]
    translate   = [0 -15 0];      % Translation in mm

    T           = apply_transformations(rotate, scale, translate); % call the function to get the transformation matrix
    data.elec   = ft_convert_units(data.elec, 'mm');               % convert elec unit to mm (headmodel)
    elec_aligned= ft_transform_geometry(T, data.elec);
    
    %% Create a 3D grid inside the headmodel
    cfg = [];
    cfg.method      = 'basedonresolution'; % restricted to gray matter?
    cfg.resolution  = 5;                   % Grid resolution in mm
    cfg.unit        = 'mm';
    cfg.headmodel   = headmodel;
    cfg.elec        = elec_aligned;        % Use the aligned electrode positions
    sourcemodel     = ft_prepare_sourcemodel(cfg);

    %% Compute the leadfield to adjust the grid with the electrodes
    cfg = [];
    cfg.headmodel   = headmodel;
    cfg.sourcemodel = sourcemodel;
    cfg.channel     = 'all';
    cfg.elec        = elec_aligned;
    cfg.reducerank  = 3;
    sourcemodel     = ft_prepare_leadfield(cfg, []);

    %% Apply source reconstruction (eLORETA)

    cfg = [];
    cfg.inputfile       = fullfile(freq_input_folder, sprintf('subject_%d_freq.mat', subject));
    cfg.method          = 'eloreta';
    cfg.channel         = 'all';
    cfg.frequency       = 10;               % central frequency in alphax (a b)  (b-a)/2 
    cfg.sourcemodel     = sourcemodel;
    cfg.headmodel       = headmodel;
    cfg.keeptrials      = 'yes';
    cfg.eloreta.lambda  = [];               % default value 
    cfg.outputfile      = fullfile(output_folder, sprintf('subject_%d_freq_source.mat', subject));
    source              = ft_sourceanalysis(cfg);

end

% save('\Users\gabri\OneDrive\Desktop\EEG Resting State Analysis\EEG\EEG_SourceReconstruction\elec_aligned.mat', 'elec_aligned');
