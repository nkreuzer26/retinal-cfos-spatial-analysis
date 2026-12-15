%% Spatial pattern of c-fos labeled cells in the retina
% Nate Kreuzer-Batioja
% Written November 2025 for Programming for Biologists (BSCI 3271,
% Vanderbilt University). Revised December 2026.
%
% Goal: measure the c-fos brightness of every cell in a retinal image, then
% ask whether the brightest 10% sit closer together than expected by chance.
%
% Needs data/cfosRetina.tif and data/cfosRetina_cp_masks.png.
% No toolboxes required.

clear; close all;
rng(1);               % same random samples every run

%% Folders
% Data and figures sit next to this script, whatever the current folder is
scriptFolder = fileparts(mfilename('fullpath'));
if isempty(scriptFolder), scriptFolder = pwd; end
dataFolder   = fullfile(scriptFolder, 'data');
figureFolder = fullfile(scriptFolder, 'figures');

%% Settings
imageWidth    = 762.18;        % micrometers
topFraction   = 0.10;          % brightest cells to compare
nShuffles     = 5000;          % random samples to draw
blurWidths    = [15 30 60];    % pixels, for the background check
topColor      = [0.84 0.37 0.00];
randomColor   = [0.00 0.45 0.70];

%% Load images
rawImage = double(imread(fullfile(dataFolder, 'cfosRetina.tif')));
mask     = double(imread(fullfile(dataFolder, 'cfosRetina_cp_masks.png')));
umPerPixel = imageWidth / size(rawImage, 2);

%% Measure each cell
% In the mask, every pixel of cell k has the value k and background is 0.
% accumarray groups pixels by cell number and averages each group.
inCell     = mask > 0;
cellNumber = mask(inCell);
[row, col] = find(inCell);
centers    = [accumarray(cellNumber, col, [], @mean), ...
              accumarray(cellNumber, row, [], @mean)] * umPerPixel;   % micrometers
brightness = accumarray(cellNumber, rawImage(inCell), [], @mean);
nCells     = numel(brightness);
nTop       = round(topFraction * nCells);

[~, order] = sort(brightness, 'descend');
isTop      = false(nCells, 1);
isTop(order(1:nTop)) = true;

%% Nearest-neighbor distances
% Distance between every pair of cells. The diagonal is set to Inf so a cell
% cannot be its own nearest neighbor.
distances = sqrt((centers(:,1) - centers(:,1)').^2 + (centers(:,2) - centers(:,2)').^2);
distances(1:nCells+1:end) = Inf;

nearestAll = min(distances, [], 2);
nearestTop = min(distances(isTop, isTop), [], 2);

%% Compare with random cells
% Each shuffle picks the same number of cells at random from all the cells
% in the image and finds their mean nearest-neighbor distance.
shuffleMeans = zeros(nShuffles, 1);
for s = 1:nShuffles
    pick = randperm(nCells, nTop);
    nearestRandom = min(distances(pick, pick), [], 2);
    shuffleMeans(s) = mean(nearestRandom);
end
fractionCloser = mean(shuffleMeans <= mean(nearestTop));

%% Check: could uneven background explain the result?
% Estimate the background around each cell by blurring the pixels outside
% cells, subtract it, pick the brightest 10% again, and repeat the comparison.
outside       = double(~inCell);
checkDistance = zeros(size(blurWidths));
checkFraction = zeros(size(blurWidths));
for b = 1:numel(blurWidths)
    % Gaussian blur. Dividing by the blurred "outside" map averages only over
    % pixels that are outside cells and inside the image.
    reach      = 2 * blurWidths(b);
    weights    = exp(-(-reach:reach).^2 / (2 * blurWidths(b)^2));
    background = conv2(weights, weights, rawImage .* outside, 'same') ./ ...
                 conv2(weights, weights, outside, 'same');
    corrected  = rawImage - background;
    [~, order] = sort(accumarray(cellNumber, corrected(inCell), [], @mean), 'descend');
    pick       = order(1:nTop);
    checkDistance(b) = mean(min(distances(pick, pick), [], 2));
    checkFraction(b) = mean(shuffleMeans <= checkDistance(b));
end

%% Figure 1: image and cell mask
position    = ([1 size(rawImage, 2)] - 0.5) * umPerPixel;
sortedPixel = sort(rawImage(:));
mixedLabels = [0 randperm(nCells)];            % so neighbors differ in color

fig1 = figure('Color', 'w', 'Position', [100 100 1100 500]);
ax1 = subplot(1, 2, 1);
imagesc(position, position, rawImage);
caxis([0 sortedPixel(round(0.995 * end))]);    % brightest 0.5% shown as white
colormap(ax1, gray);
axis image;
xlabel('\mum'); ylabel('\mum');
title('c-fos fluorescence');

ax2 = subplot(1, 2, 2);
imagesc(position, position, mixedLabels(mask + 1));
colormap(ax2, [0 0 0; jet(255)]);
axis image;
xlabel('\mum'); ylabel('\mum');
title(sprintf('Mask: %d cells', nCells));

%% Figure 2: brightness of every cell
fig2 = figure('Color', 'w', 'Position', [100 100 800 420]);
binEdges = 0:500:ceil(max(brightness) / 500) * 500;
histogram(brightness(~isTop), binEdges, 'FaceColor', [0.6 0.6 0.6], 'EdgeColor', 'none');
hold on;
histogram(brightness(isTop), binEdges, 'FaceColor', topColor, 'EdgeColor', 'none');
xlabel('Mean c-fos fluorescence (arbitrary units)');
ylabel('Number of cells');
legend({'Other cells', 'Brightest 10%'}, 'Location', 'northeast');

%% Figure 3: brightest cells compared with random cells
fig3 = figure('Color', 'w', 'Position', [100 100 1000 900]);
pick = randperm(nCells, nTop);                 % one random sample to show
nearestRandom = min(distances(pick, pick), [], 2);
groups      = {find(isTop), pick};
groupColors = {topColor, randomColor};
groupNames  = {sprintf('Brightest 10%% (%d cells)', nTop), 'Random sample, same size'};
for g = 1:2
    subplot(2, 2, g);
    plot(centers(:,1), centers(:,2), '.', 'Color', [0.85 0.85 0.85], 'MarkerSize', 4);
    hold on;
    plot(centers(groups{g},1), centers(groups{g},2), '.', 'Color', groupColors{g}, 'MarkerSize', 12);
    axis ij; axis equal;
    xlim([0 imageWidth]); ylim([0 imageWidth]);
    xlabel('\mum'); ylabel('\mum');
    title(groupNames{g});
end

subplot(2, 2, 3);
binEdges = 0:5:ceil(max([nearestTop; nearestRandom]) / 5) * 5;
centersOfBins = binEdges(1:end-1) + 2.5;
plot(centersOfBins, histcounts(nearestTop, binEdges), '-o', 'Color', topColor, ...
    'LineWidth', 1.5, 'MarkerFaceColor', topColor);
hold on;
plot(centersOfBins, histcounts(nearestRandom, binEdges), '-o', 'Color', randomColor, ...
    'LineWidth', 1.5, 'MarkerFaceColor', randomColor);
xlabel('Distance to nearest cell in group (\mum)');
ylabel('Number of cells');
legend({'Brightest 10%', 'Random sample'}, 'Location', 'northeast');
title('Nearest-neighbor distances');

subplot(2, 2, 4);
histogram(shuffleMeans, 30, 'FaceColor', randomColor, 'EdgeColor', 'none');
hold on;
limits = [0 1.35 * max(ylim)];                 % room for the legend
plot(mean(nearestTop) * [1 1], limits, 'Color', topColor, 'LineWidth', 2.5);
ylim(limits);
xlabel('Mean nearest-neighbor distance (\mum)');
ylabel('Number of random samples');
legend({sprintf('%d random samples', nShuffles), 'Brightest 10%'}, 'Location', 'northeast');
title('Is the difference more than chance?');

%% Save figures and print results
if ~isfolder(figureFolder), mkdir(figureFolder); end
exportgraphics(fig1, fullfile(figureFolder, 'image_and_mask.png'), 'Resolution', 200);
exportgraphics(fig2, fullfile(figureFolder, 'cell_brightness.png'), 'Resolution', 200);
exportgraphics(fig3, fullfile(figureFolder, 'spatial_comparison.png'), 'Resolution', 200);

fprintf('Cells: %d (brightest 10%%: %d)\n', nCells, nTop);
fprintf('Mean nearest-neighbor distance (um)\n');
fprintf('  All cells:          %.1f\n', mean(nearestAll));
fprintf('  Brightest 10%%:      %.1f\n', mean(nearestTop));
fprintf('  Random samples:     %.1f\n', mean(shuffleMeans));
fprintf('Random samples at least as close: %.2f%%\n', 100 * fractionCloser);
fprintf('After subtracting local background\n');
for b = 1:numel(blurWidths)
    fprintf('  Blur %2d px:         %.1f um, %.1f%% of random samples as close\n', ...
        blurWidths(b), checkDistance(b), 100 * checkFraction(b));
end
