% =========================================================================
% Objective: Figure generation and topographic/source visualization.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all; close all; clc

% Topographic alpha power maps (Eyes Closed, All subjects)
% Variant mapping:
%   FAA      -> Alpha2
%   Low FAA  -> Alpha3
%   High FAA -> Alpha4

variantNames = {'FAA','Low FAA','High FAA'};
bandNames    = {'Alpha2','Alpha3','Alpha4'};

rootDir   = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
eeglabDir = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','eeglab2024.0');

powerFile = fullfile(rootDir, 'EEG','EEG Resting State Analysis','1000ms Subepoch','Processed Powers', ...
    'Eyes_Closed_Power_1sec_8std.xlsx');

templateSetPath = fullfile(rootDir, 'EEG','AUTRS 1000ms 5std','EEG AUTRS Separated','AUTRS_Eyes_Closed');
templateSetFile = 'AUTRS_001_TR_EC.set';

outDir = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Figures','AlphaPower_All');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

addpath(eeglabDir);
[~, EEG, ~, ~] = eeglab('nogui'); %#ok<ASGLU>

% Load template chanlocs (contains coordinates)
EEG = pop_loadset('filename', templateSetFile, 'filepath', templateSetPath);
chanlocsAll = EEG.chanlocs;

% Remove VEOG from plotting montage
isVEOG = strcmpi({chanlocsAll.labels}, 'VEOG');
chanlocs = chanlocsAll(~isVEOG);

% Read eyes-closed powers
T = readtable(powerFile, 'VariableNamingRule', 'preserve');
allCols = string(T.Properties.VariableNames);
channelCols = allCols(4:end); % after Freq_Names, Freq_Range, subid

topoData = zeros(numel(variantNames), numel(chanlocs));

for iVar = 1:numel(variantNames)
    idxBand = strcmp(T.Freq_Names, bandNames{iVar});
    if ~any(idxBand)
        error('Band %s not found in %s', bandNames{iVar}, powerFile);
    end

    Tband = T(idxBand, :);

    vals = nan(1, numel(chanlocs));
    for c = 1:numel(chanlocs)
        lbl = string(chanlocs(c).labels);
        colIdx = find(channelCols == lbl, 1);
        if ~isempty(colIdx)
            colName = channelCols(colIdx);
            raw = Tband.(colName);
            raw = raw(raw > 0 & isfinite(raw));
            if ~isempty(raw)
                vals(c) = median(10*log10(raw), 'omitnan');
            end
        end
    end

    topoData(iVar, :) = vals;
end

% Shared color scale across variants
allVals = topoData(:);
allVals = allVals(~isnan(allVals));
clow = prctile(allVals, 5);
chigh = prctile(allVals, 95);

% Plot 1x3 topographic figure
fig = figure('Color', 'w', 'Position', [100 100 1400 420]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for iVar = 1:numel(variantNames)
    nexttile;
    topoplot(topoData(iVar, :), chanlocs, ...
        'electrodes', 'on', ...
        'whitebk', 'on', ...
        'interplimits', 'head', ...
        'conv', 'on', ...
        'maplimits', [clow chigh], ...
        'numcontour', 6, ...
        'style', 'both');
    title(sprintf('%s (%s)', variantNames{iVar}, bandNames{iVar}), ...
        'FontWeight', 'bold', 'FontSize', 16, 'Color', [0 0 0]);
end

colormap(parula(256));
cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = 'Median alpha power (dB)';

pngOut = fullfile(outDir, 'topoplot_alpha_3variants_All_EC.png');
figOut = fullfile(outDir, 'topoplot_alpha_3variants_All_EC.fig');

exportgraphics(fig, pngOut, 'Resolution', 300);
savefig(fig, figOut);

fprintf('Topography saved to:\n%s\n', pngOut);
fprintf('Color limits used: [%.4f, %.4f]\n', clow, chigh);
