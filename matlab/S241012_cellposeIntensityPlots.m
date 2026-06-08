folderPath = 'E:\2024-10-23_cellpose_test\6\AnalysisQuick'
combinedTable = '\Combined_RegionProps.csv';
minNumCells = 40;
bg = 110; %background intensity
% Get a list of all CSV files in the folder
csvFiles = dir(fullfile(folderPath, '*.csv'));

% Check if there are any CSV files in the folder
if isempty(csvFiles)
    error('No CSV files found in the specified folder.');
end

% Initialize an empty table, checks for concatenated csv first
%bigTable = table();

%{
% Loop through each CSV file and concatenate its contents
for i = 1:length(csvFiles)
    % Read the current CSV file as a table
    filePath = fullfile(folderPath, csvFiles(i).name);
    %fprintf('Reading %s...\n', csvFiles(i).name);
    currentTable = readtable(filePath);

    % Concatenate the current table with the big table
    bigTable = [bigTable; currentTable]; %#ok<AGROW>
end
%}

bigTable = readtable([folderPath combinedTable]);
% Extract the unique FOV values in the order they appear
[uniqueFOVs, ~, groupIndices] = unique(bigTable.FoV, 'stable');
numUniqueFOVs = length(uniqueFOVs);

% Initialize a cell array to store grouped tables
groupedTables = {};

% Loop over unique FOVs in chunks of 4
groupIndex = 1;
for i = 1:4:numUniqueFOVs
    % Determine the end index for the current group of unique FOVs
    endIndex = min(i + 3, numUniqueFOVs);  % Ensure we don't exceed bounds
    currentFOVs = uniqueFOVs(i:endIndex); % Get the current group of 4 unique FOVs

    % Extract all rows matching the current group of FOVs
    rowsInGroup = ismember(bigTable.FoV, currentFOVs);
    groupedTables{groupIndex} = bigTable(rowsInGroup, :);  % Store in the cell array
    groupIndex = groupIndex + 1;
end

%Eliminates clones with less than minNumCells present.
groupedTables = groupedTables(cellfun(@(tbl) height(tbl) >= minNumCells, groupedTables));

% Initialize arrays to store the metrics
numCells = zeros(length(groupedTables), 1);
avgCh1 = zeros(length(groupedTables), 1);
avgCh2 = zeros(length(groupedTables), 1);
covCh1 = zeros(length(groupedTables), 1);
covCh2 = zeros(length(groupedTables), 1);

% Iterate over the grouped tables to compute the required statistics
for i = 1:length(groupedTables)
    tbl = groupedTables{i};  % Current table

    % Calculate metrics for the current group adjusted for background
    numCells(i) = height(tbl);
    avgCh1(i) = mean(tbl.intensity_mean_0)-bg;
    avgCh2(i) = mean(tbl.intensity_mean_1)-bg;
    covCh1(i) = std(tbl.intensity_mean_0) / (mean(tbl.intensity_mean_0)-bg); % Coefficient of variation
    covCh2(i) = std(tbl.intensity_mean_1) / (mean(tbl.intensity_mean_1)-bg); % Coefficient of variation
end


C14 = readtable('E:\2024-10-23_cellpose_test\C14\MAX_E9_0001_Composite_regionProps.csv');
numCells_C14 = height(C14);
avgCh1_C14 = mean(C14.intensity_mean_0)-bg;
avgCh2_C14 = mean(C14.intensity_mean_1)-bg;
covCh1_C14 = std(C14.intensity_mean_0) / (mean(C14.intensity_mean_0)-bg);
covCh2_C14 = std(C14.intensity_mean_1) / (mean(C14.intensity_mean_1)-bg);
numCells = [numCells; numCells_C14];
avgCh1 = [avgCh1; avgCh1_C14];
avgCh2 = [avgCh2; avgCh2_C14];
covCh1 = [covCh1; covCh1_C14];
covCh2 = [covCh2; covCh2_C14];

% Create a summary table with the computed metrics
summaryTable = table(numCells, avgCh1, avgCh2, covCh1, covCh2, ...
    'VariableNames', {'numCells', 'avgCh1', 'avgCh2', 'covCh1', 'covCh2'});

lr = fitlm(summaryTable.avgCh1, summaryTable.avgCh2); %linear regression to see correlation between two channels, there doesn't seem to be one.

%%Plotting
figure(99); clf;

covColors = [1-summaryTable.covCh1 1-summaryTable.covCh2 zeros(height(summaryTable),1)];
s = scatter(summaryTable.avgCh1,summaryTable.avgCh2,20, covColors, 'filled');
xlabel('CymR-HaloTag (A.U.)');
ylabel('rTetR-StayGold (A.U)');
xlim([0 max(summaryTable.avgCh1)*1.1]);
ylim([0 max(summaryTable.avgCh2)*1.1]);

%This is the clone used to generate TRACK-IT lines



%%this is just to make a heatmap legend
% Define the resolution of the grid
n = 100; % Higher value for smoother gradients

% Generate x and y coordinates ranging from 0 to 1
[x, y] = meshgrid(linspace(0, 1, n), linspace(0, 1, n));

% Create the RGB color map where red = 1-x, green = 1-y, blue = 0
R = 1 - x;    % Red channel
G = 1 - y;    % Green channel
B = zeros(size(x));  % Blue channel (always 0)

% Combine R, G, and B into an RGB image
RGB = cat(3, R, G, B);

% Display the gradient-filled plot using imagesc
figure(100); clf;
imagesc([0 1], [0 1], RGB);
set(gca, 'YDir', 'normal');  % Ensure y-axis is in the correct direction

% Set axis labels and title
xlabel('CV HaloTag');
ylabel('CV StayGold');

% Adjust axis limits and aspect ratio
axis equal tight;
