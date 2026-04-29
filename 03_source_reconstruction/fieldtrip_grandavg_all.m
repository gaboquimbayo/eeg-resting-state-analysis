% =========================================================================
% Objective: FieldTrip source modeling and group aggregation.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all; close all; clc

% Builds source_grandavg_All.mat for FAA/Low FAA/High FAA variants.
% Mapping used in manuscript:
%   FAA      -> Alpha2
%   Low FAA  -> Alpha3
%   High FAA -> Alpha4

variantBands = {'Alpha2','Alpha3','Alpha4'};
overwriteExisting = false;

rootDir = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
ftPath  = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114');

addpath(ftPath);
addpath(fullfile(rootDir, 'Scripts'));
ft_defaults;

for iBand = 1:numel(variantBands)
    band = variantBands{iBand};

    sourceAnalysisDir = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Source_Analysis', band);
    grandAverageDir   = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','GrandAverage',    band);

    if ~exist(sourceAnalysisDir, 'dir')
        warning('Source_Analysis folder not found for %s: %s', band, sourceAnalysisDir);
        continue
    end

    if ~exist(grandAverageDir, 'dir')
        mkdir(grandAverageDir);
    end

    outFile = fullfile(grandAverageDir, 'source_grandavg_All.mat');
    if exist(outFile, 'file') && ~overwriteExisting
        fprintf('[%s] source_grandavg_All.mat already exists, skipping (overwriteExisting=false)\n', band);
        continue
    end

    files = dir(fullfile(sourceAnalysisDir, 'subject_*_freq_source.mat'));
    if isempty(files)
        warning('No subject source files found for %s in %s', band, sourceAnalysisDir);
        continue
    end

    sourceAll = cell(numel(files), 1);
    nLoaded = 0;

    for k = 1:numel(files)
        fPath = fullfile(files(k).folder, files(k).name);
        try
            S = load(fPath);
        catch ME
            warning('Skipping unreadable file %s (%s)', files(k).name, ME.message);
            continue
        end
        if ~isfield(S, 'source')
            warning('Skipping file without "source": %s', files(k).name);
            continue
        end

        source = S.source;
        if isfield(source, 'avg') && isfield(source.avg, 'pow')
            source.pow = source.avg.pow;
        end

        nLoaded = nLoaded + 1;
        sourceAll{nLoaded} = source;
    end

    if nLoaded == 0
        warning('No valid source structs loaded for %s', band);
        continue
    end

    sourceAll = sourceAll(1:nLoaded);

    cfg = [];
    cfg.parameter      = 'pow';
    cfg.keepindividual = 'no';
    cfg.outputfile     = outFile;

    ft_sourcegrandaverage(cfg, sourceAll{:});

    fprintf('[%s] source_grandavg_All.mat created with %d subjects\n', band, nLoaded);
end
