%tifFile = 'D:\2025-07-10_brd4_IF_spotiflow_test\brd4_00_0-1.tif';
%csvFile = 'D:\2025-07-10_brd4_IF_spotiflow_test\Spotiflow_result_3D\brd4_00_0-1_selectSpots_3D.csv';

%spots = readtable(csvFile, 'Delimiter',',');

%% --- SCRIPT CONFIGURATION ---

clear; clc; close all; % Start with a clean workspace

% Define the names of your input files
imageFileName = 'D:\2025-07-10_brd4_IF_spotiflow_test\brd4_00_0-1.tif';
csvFileName   = 'D:\2025-07-10_brd4_IF_spotiflow_test\Spotiflow_result_3D\brd4_00_0-1_selectSpots_3D.csv';

% --- Visualization Parameters ---
spotMarker = '+';       % Marker style for spots (e.g., '+', 'o', '*')
spotColor = 'r';        % Marker color (e.g., 'r' for red, 'g' for green, 'y' for yellow)
spotSize = 2;          % Marker size for the scatter plot
pauseTime = 5;        % Seconds to pause between frames in the slice-by-slice movie

%% --- 1. LOAD DATA ---

% --- Load the 3D TIF Image Stack ---
fprintf('Loading image: %s\n', imageFileName);

% Use Tiff class for robust reading of multi-page TIFFs (Z-stacks)
try
    tiffInfo = imfinfo(imageFileName);
    numSlices = numel(tiffInfo);
    % Pre-allocate memory for the image stack
    image_stack = zeros(tiffInfo(1).Height, tiffInfo(1).Width, numSlices, 'uint16'); % Assuming 16-bit image

    for z = 1:numSlices
        image_stack(:, :, z) = imread(imageFileName, z);
    end
    [height, width, depth] = size(image_stack);
    fprintf('Image loaded successfully. Shape (Y, X, Z): %d x %d x %d\n', height, width, depth);
catch ME
    error('Could not read the TIF file. Error: %s', ME.message);
end


% --- Load the CSV Spot Data ---
fprintf('Loading spot  %s\n', csvFileName);
try
    % readtable is the best way to load CSVs with headers
    spotTable = readtable(csvFileName,"Delimiter",",");
    fprintf('%d total spots loaded from CSV.\n', size(spotTable));
catch ME
    error('Could not read the CSV file. Make sure it exists and is formatted correctly. Error: %s', ME.message);
end

%% --- 2. PROCESS AND FILTER DATA ---

% The user prompt asks to only consider frame 0
targetFrame = 0;
spotsInFrame = spotTable(spotTable.frame == targetFrame, :);

if isempty(spotsInFrame)
    error('No spots found for frame %d. Please check your CSV file.', targetFrame);
end

fprintf('%d spots found for frame %d.\n', size(spotsInFrame), targetFrame);

% Extract coordinates.
% NOTE: CSV coordinates from Python are often 0-based. MATLAB plotting
% functions handle this correctly, but if you were to index the image
% matrix directly, you would need to add 1 (e.g., round(y)+1).
spotsX = spotsInFrame.locusX+1;
spotsY = spotsInFrame.locusY+1;
spotsZ = spotsInFrame.locusZ+1; % This is the slice index

%% --- 3. VISUALIZATION ---


% --- Method 2: Slice-by-Slice "Movie" ---
% This loops through each Z-slice and shows only the spots on that slice.

fprintf('\nStarting slice-by-slice visualization...\n');

% Create a new figure for the movie
figure('Name', 'Slice-by-Slice View', 'NumberTitle', 'off');

for z_slice = 1:depth
    % Display the current Z-slice
    imshow(image_stack(400:500, 400:500, z_slice), [100,3000]);
    hold on;

    % Find which spots belong to this slice.
    % We round the Z coordinate to match it to the integer slice number.
    spotsOnThisSlice = (round(spotsZ) + 1 == z_slice); % Add 1 because MATLAB is 1-based

    if any(spotsOnThisSlice)
        % If there are spots on this slice, plot them
        scatter(spotsX(spotsOnThisSlice), spotsY(spotsOnThisSlice), ...
                spotSize, spotColor, spotMarker, 'LineWidth', 1.5);
    end

    % Add a title to indicate the current slice
    title(sprintf('Slice %d / %d', z_slice, depth));
    drawnow; % Force MATLAB to update the plot
    hold off;

    % Pause briefly to create the movie effect
    pause;
end

fprintf('\nVisualization complete.\n');