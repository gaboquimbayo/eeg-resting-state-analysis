% =========================================================================
% Objective: Figure generation and topographic/source visualization.
% Developed by Gabriel Quimbayo
% Reviewed by Dr. Leidy Cubillos-Pinilla
% =========================================================================

clear all; close all; clc

% Final paper-style QC figure
% A: scalp topographies (shared short colorbar)
% B: source alpha power maps (shared colorbar, no per-image bars)

set(groot, 'defaultFigureColor', 'w');
set(groot, 'defaultAxesColor', 'w');

rootDir    = fullfile('C:','Users','gabri','OneDrive','Desktop','EEG Resting State Analysis');
eeglabDir  = fullfile('C:','Users','gabri','OneDrive','Documents','MATLAB','eeglab2024.0');

variantNames = {['FAA' newline '(7.5 Hz - 12.5 Hz)'], ...
    ['low FAA' newline '(7.5 Hz - 10 Hz)'], ...
    ['high FAA' newline '(10 Hz - 12.5 Hz)']};
bandNames    = {'Alpha2','Alpha3','Alpha4'};

% -------------------------
% Panel A data (topographies)
% -------------------------
powerFile = fullfile(rootDir, 'EEG','EEG Resting State Analysis','1000ms Subepoch','Processed Powers', ...
    'Eyes_Closed_Power_1sec_8std.xlsx');
templateSetPath = fullfile(rootDir, 'EEG','AUTRS 1000ms 5std','EEG AUTRS Separated','AUTRS_Eyes_Closed');
templateSetFile = 'AUTRS_001_TR_EC.set';

addpath(eeglabDir);
[~, EEG, ~, ~] = eeglab('nogui'); %#ok<ASGLU>
EEG = pop_loadset('filename', templateSetFile, 'filepath', templateSetPath);

chanlocsAll = EEG.chanlocs;
isVEOG = strcmpi({chanlocsAll.labels}, 'VEOG');
chanlocs = chanlocsAll(~isVEOG);

T = readtable(powerFile, 'VariableNamingRule', 'preserve');
allCols = string(T.Properties.VariableNames);
channelCols = allCols(4:end);

topoData = zeros(3, numel(chanlocs));
for iVar = 1:3
    idxBand = strcmp(T.Freq_Names, bandNames{iVar});
    Tband = T(idxBand, :);
    vals = nan(1, numel(chanlocs));

    for c = 1:numel(chanlocs)
        lbl = string(chanlocs(c).labels);
        colIdx = find(channelCols == lbl, 1);
        if ~isempty(colIdx)
            raw = Tband.(channelCols(colIdx));
            raw = raw(raw > 0 & isfinite(raw));
            if ~isempty(raw)
                vals(c) = median(10*log10(raw), 'omitnan');
            end
        end
    end

    topoData(iVar,:) = vals;
end

vA = topoData(:);
vA = vA(~isnan(vA));
climA = [prctile(vA,5), prctile(vA,95)];

% -------------------------
% Panel B images (pre-rendered source maps)
% -------------------------
figDir = fullfile(rootDir, 'EEG','EEG_SourceReconstruction','Figures','AlphaPower_All');
src1 = imread(fullfile(figDir, 'alpha_power_FAA_All.png'));
src2 = imread(fullfile(figDir, 'alpha_power_LowFAA_All.png'));
src3 = imread(fullfile(figDir, 'alpha_power_HighFAA_All.png'));

% Remove white margins and remove right colorbars from ALL three
src1 = crop_nonwhite(src1);
src2 = crop_nonwhite(src2);
src3 = crop_nonwhite(src3);

src1 = strip_right(src1, 0.18);
src2 = strip_right(src2, 0.18);
src3 = strip_right(src3, 0.18);

% Unify same display size
targetH = min([size(src1,1), size(src2,1), size(src3,1)]);
src1 = imresize(src1, [targetH NaN]);
src2 = imresize(src2, [targetH NaN]);
src3 = imresize(src3, [targetH NaN]);
targetW = min([size(src1,2), size(src2,2), size(src3,2)]);
src1 = imresize(src1, [targetH targetW]);
src2 = imresize(src2, [targetH targetW]);
src3 = imresize(src3, [targetH targetW]);

% Shared color scale for panel B from source script output
climB = [-11.4292, -8.5486];

% -------------------------
% Compose figure
% -------------------------
fig = figure('Color','w', 'Units','normalized', 'Position',[0.02 0.03 0.96 0.92]);

% Layout coordinates
x1 = 0.05; x2 = 0.34; x3 = 0.63;
w  = 0.25;
yA = 0.57; hA = 0.33;
yB = 0.10; hB = 0.34;
xcb = 0.915; cbw = 0.012;

% --- Panel A
for i = 1:3
    ax = axes('Position', [x1 + (i-1)*(x2-x1), yA, w, hA], 'Color','w');
    axes(ax); %#ok<LAXES>
    topoplot(topoData(i,:), chanlocs, ...
        'electrodes','on', ...
        'whitebk','on', ...
        'interplimits','head', ...
        'conv','on', ...
        'numcontour', 6, ...
        'style','both', ...
        'maplimits', climA);
    title(variantNames{i}, 'FontWeight','bold', 'FontSize',20, 'Color','k', 'FontName','Times New Roman');
end
colormap(fig, parula(256));

% Short colorbar for A with ticks/label on right side
axCbA = axes('Position', [xcb, yA+0.08, cbw, hA-0.16]);
gradA = linspace(climA(1), climA(2), 256)';
imagesc([0 1], [climA(1) climA(2)], repmat(gradA,1,2));
set(axCbA, 'XTick', [], 'YTick', linspace(climA(1),climA(2),5), ...
    'YAxisLocation','right', 'FontSize',12, 'YColor','k', 'Color','w', 'YDir','normal');
colormap(axCbA, parula(256));
ylim(climA);
set(axCbA, 'YTickLabel', compose('%.1f', get(axCbA, 'YTick')));
ylabel(axCbA, 'Median alpha power (dB)', 'FontSize',15, 'Color','k');

% --- Panel B (images)
for i = 1:3
    ax = axes('Position', [x1 + (i-1)*(x2-x1), yB, w, hB], 'Color','w');
    if i == 1
        image(src1);
    elseif i == 2
        image(src2);
    else
        image(src3);
    end
    axis off image
    set(ax, 'Visible', 'off');
end

% Shared colorbar for B
axCbB = axes('Position', [xcb, yB+0.03, cbw, hB-0.06]);
grad = linspace(climB(1), climB(2), 256)';
imagesc([0 1], [climB(1) climB(2)], repmat(grad,1,2));
set(axCbB, 'XTick', [], 'YTick', linspace(climB(1),climB(2),6), ...
    'YAxisLocation','right', 'FontSize',12, 'YColor','k', 'Color','w', 'YDir','normal');
colormap(axCbB, parula(256));
ylim(climB);
yTickFormat = compose('%.1f', get(axCbB, 'YTick'));
set(axCbB, 'YTickLabel', yTickFormat);
ylabel(axCbB, 'More \alpha \rightarrow', 'FontSize',18, 'Color','k');

% Panel letters
annotation(fig, 'textbox', [0.01 0.92 0.03 0.05], 'String','A', ...
    'LineStyle','none', 'FontWeight','bold', 'FontSize',20, 'Color','k');
annotation(fig, 'textbox', [0.01 0.43 0.03 0.05], 'String','B', ...
    'LineStyle','none', 'FontWeight','bold', 'FontSize',20, 'Color','k');

outPng = fullfile(figDir, 'Figure_QC_alpha_A_B_matlab.png');
outTif = fullfile(figDir, 'Figure_QC_alpha_A_B_matlab.tif');
outPdf = fullfile(figDir, 'Figure_QC_alpha_A_B_matlab.pdf');
exportgraphics(fig, outPng, 'Resolution', 300, 'BackgroundColor', 'white');
exportgraphics(fig, outTif, 'Resolution', 600, 'BackgroundColor', 'white');
exportgraphics(fig, outPdf, 'ContentType', 'vector', 'BackgroundColor', 'white');

fprintf('Saved: %s\n', outPng);
fprintf('Saved: %s\n', outTif);
fprintf('Saved: %s\n', outPdf);


function out = crop_nonwhite(img)
    if ~isa(img, 'uint8')
        img = im2uint8(img);
    end
    if size(img,3) == 1
        mask = img < 245;
    else
        mask = ~(img(:,:,1) > 245 & img(:,:,2) > 245 & img(:,:,3) > 245);
    end
    [r, c] = find(mask);
    if isempty(r)
        out = img;
        return
    end
    pad = 2;
    r0 = max(1, min(r)-pad); r1 = min(size(img,1), max(r)+pad);
    c0 = max(1, min(c)-pad); c1 = min(size(img,2), max(c)+pad);
    out = img(r0:r1, c0:c1, :);
end


function out = strip_right(img, frac)
    w = size(img,2);
    cut = round(w * frac);
    keep = max(2, w - cut);
    out = img(:, 1:keep, :);
end
