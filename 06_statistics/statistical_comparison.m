% =========================================================================
% Objective: Statistical comparison between subject groups/metrics.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all; close all; clc

% Base directories and paths
rootDir     = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
ftPath      = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114');
grandAvgDir = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','GrandAverage', 'Alpha2');

% Add necessary paths
addpath(ftPath);
addpath(fullfile(rootDir, 'Scripts'));
addpath(grandAvgDir);
ft_defaults;

% Define the metrics to be analyzed
metrics = {'EI', 'Creativity'};

fprintf('--- Starting Statistical Analysis for Alpha Power ---\n');

for i = 1:length(metrics)
    metric = metrics{i};
    fprintf('\n--- Processing Metric: %s ---\n', metric);

    % --- Load 'high' and 'low' data for the current metric ---
    
    % Load HIGH level data
    GA_filename_high = sprintf('source_grandavg_high_%s.mat', metric);
    GA_path_high     = fullfile(grandAvgDir, GA_filename_high);
    S_high           = load(GA_path_high);
    GA_source_high   = S_high.grandavg;
    
    % Load LOW level data
    GA_filename_low  = sprintf('source_grandavg_low_%s.mat', metric);
    GA_path_low      = fullfile(grandAvgDir, GA_filename_low);
    S_low            = load(GA_path_low);
    GA_source_low    = S_low.grandavg;

    % --- Extract alpha power values from within the brain ---
    pow_high = GA_source_high.pow(GA_source_high.inside);
    pow_low  = GA_source_low.pow(GA_source_low.inside);

    % --- Perform a one-tailed independent samples t-test ---
    % H1: The mean of the 'low' group is GREATER than the mean of the 'high' group.
    % The 'tail' option 'right' tests if the first input (pow_low) is greater than the second (pow_high).
    [h, p, ci, stats] = ttest2(pow_low, pow_high, 'Tail', 'right');
    
    % --- Display the results ---
    fprintf('Statistical Test: Low %s > High %s\n', metric, metric);
    fprintf('T-statistic: %.4f\n', stats.tstat);
    fprintf('Degrees of Freedom (df): %f\n', stats.df);  % <-- AÑADE ESTA LÍNEA
    fprintf('P-value: %.4f\n', p);
    
    if h
        fprintf('Result: The null hypothesis is rejected (p < 0.05).\n');
        fprintf('Conclusion: There is significant evidence that the LOW %s group has greater alpha power than the HIGH %s group.\n', metric, metric);
    else
        fprintf('Result: The null hypothesis is not rejected (p >= 0.05).\n');
        fprintf('Conclusion: There is no significant evidence that the LOW %s group has greater alpha power than the HIGH %s group.\n', metric, metric);
    end
end

fprintf('\n--- Analysis Complete ---\n');