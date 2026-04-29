% =========================================================================
% Objective: FieldTrip source modeling and group aggregation.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all; clc

% Plots alpha power for three manuscript variants from source_grandavg_All.mat
% Mapping used in manuscript:
%   FAA      -> Alpha2
%   Low FAA  -> Alpha3
%   High FAA -> Alpha4

variantNames = {'FAA','LowFAA','HighFAA'};
variantBands = {'Alpha2','Alpha3','Alpha4'};

rootDir    = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
ftPath     = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','fieldtrip-20250114');
scriptsDir = fullfile(rootDir, 'Scripts');
figOutDir  = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Figures','AlphaPower_All');

if ~exist(figOutDir, 'dir')
    mkdir(figOutDir);
end

addpath(ftPath);
addpath(scriptsDir);
ft_defaults;

nVar = numel(variantNames);
GA = cell(nVar,1);
allInsideVals = [];

% -------- Load + normalize/log each variant --------
for iVar = 1:nVar
    band = variantBands{iVar};
    gaPath = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','GrandAverage', band, 'source_grandavg_All.mat');

    if ~exist(gaPath, 'file')
        error('Grand average file not found: %s', gaPath);
    end

    S = load(gaPath);
    if ~isfield(S, 'grandavg')
        error('File does not contain "grandavg": %s', gaPath);
    end

    G = S.grandavg;

    if isfield(G, 'avg') && isfield(G.avg, 'pow')
        G.pow = G.avg.pow;
    end

    pow = G.pow;
    inside = G.inside;
    powInside = pow(inside);
    powNorm = powInside ./ sum(powInside);
    logPowNorm = log(powNorm);

    G.pow = nan(numel(pow), 1);
    G.pow(inside) = logPowNorm;

    GA{iVar} = G;
    allInsideVals = [allInsideVals; logPowNorm(:)]; %#ok<AGROW>
end

% Common color scale across all three variants
clow = prctile(allInsideVals, 5);
chigh = prctile(allInsideVals, 95);

% -------- Plot + save one image per variant --------
for iVar = 1:nVar
    G = GA{iVar};
    vName = variantNames{iVar};

    figure('Color','w');

    cfg = [];
    cfg.method        = 'surface';
    cfg.funparameter  = 'pow';
    cfg.maskparameter = 'pow';
    cfg.opacitylim    = 'minzero';
    cfg.opacitymap    = 'rampdown';
    cfg.funcolormap   = 'parula';
    cfg.colorbar      = 'yes';

    ft_path = fileparts(which('ft_defaults'));
    cfg.surffile = fullfile(ft_path,'template','anatomy','surface_pial_left.mat');

    ft_sourceplot(cfg, G);
    clim([clow, chigh]);

    c = colorbar;
    c.TickLabelInterpreter = 'latex';
    c.FontSize = 12;
    c.Label.Interpreter = 'latex';
    c.Label.String = 'More $\alpha \rightarrow$';
    c.Label.FontSize = 16;
    c.Label.HorizontalAlignment = 'center';

    view([-90 0]);
    camlight;
    lighting gouraud;

    pngPath = fullfile(figOutDir, sprintf('alpha_power_%s_All.png', vName));
    figPath = fullfile(figOutDir, sprintf('alpha_power_%s_All.fig', vName));

    hFig = gcf;
    try
        exportgraphics(hFig, pngPath, 'Resolution', 300);
    catch
        try
            saveas(hFig, pngPath);
        catch
            warning('Could not save PNG for %s', vName);
        end
    end

    if isgraphics(hFig, 'figure')
        try
            savefig(hFig, figPath);
        catch
            warning('Could not save FIG for %s', vName);
        end
        close(hFig);
    else
        warning('Figure handle was not valid after plotting %s', vName);
    end

    fprintf('[%s] figure saved: %s\n', vName, pngPath);
end

fprintf('Common color limits used across variants: [%.4f, %.4f]\n', clow, chigh);
