dataFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\';
outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell77_filtered\\';

maskFile = 'D:\2025-07-05_pol2_brd4_sc-35_IF_perturbations\cellposeTestImgs\MAX_DAPI_00_0-1_cellpose.tif_cp_masks.tif';
brd4Img = 'D:\2025-07-05_pol2_brd4_sc-35_IF_perturbations\cellposeTestImgs\brd4_00_0-1.tif';
dapiImg = 'D:\2025-07-05_pol2_brd4_sc-35_IF_perturbations\cellposeTestImgs\DAPI_00_0-1.tif';
sc35Img = 'D:\2025-07-05_pol2_brd4_sc-35_IF_perturbations\cellposeTestImgs\sc35_00_0-1.tif';
pol2Img = 'D:\2025-07-05_pol2_brd4_sc-35_IF_perturbations\cellposeTestImgs\pol2_00_0-1.tif';

brd4 = loadtiff(brd4Img);
dapi = loadtiff(dapiImg);
sc35 = loadtiff(sc35Img);
pol2 = loadtiff(pol2Img);
mask = imread(maskFile);

%% brd4 testing

brd4Bkg = quantile(brd4(:,:,1), 0.01, 'all');
brd4 = brd4-brd4Bkg;

brd4_mip = max(brd4, [], 3);

imshow(brd4_mip, [100, 3000]);

hold on;
[B, L] = bwboundaries(mask, 'noholes');

for k = 1:length(B)
    boundary = B{k};
    % plot uses (X,Y) coordinates, which are (column, row) in image terms
    plot(boundary(:,2), boundary(:,1), 'g', 'LineWidth', 2);
end

% good the chromatic aberration is negligible for the masks.

cellNum = 77;
outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell77_brd4_filtered\\';


threshold = 12
for threshold = 10:2:20
    %brd4Densities = findDensities(brd4, mask==cellNum, 'threshold',threshold/10, 'minSize',5 ,'maxSize',1000000);
    %brd4Densities_distance = findDensities(brd4, mask==cellNum, 'threshold',threshold/10, 'watershed', true, 'watershed_method', 'distance', 'minSize',5 ,'maxSize',1000000);
    brd4Densities_intensity = findDensities(brd4, mask==cellNum, 'threshold',threshold/10, 'watershed', true, 'watershed_method', 'intensity','minSize',5 ,'maxSize',1000000);

    disp(threshold/10);
    %disp(['simple thresholding:',int2str(numel(brd4Densities))]);
    disp(['intensity watersheding:',int2str(numel(brd4Densities_intensity))]);
    disp(numel(brd4Densities_intensity));


    %brd4Output = createLabelMaskFromRegions(brd4Densities, size(brd4));
    %brd4Output_distance = createLabelMaskFromRegions(brd4Densities_distance, size(brd4));
    brd4Output_intensity = createLabelMaskFromRegions(brd4Densities_intensity, size(brd4));

    options.overwrite = true;
    %brd4OutFile = sprintf([outFolder,'brd4_00_0-1_thresholded_%02d.tif'], threshold);
    %brd4OutFile_distance = sprintf([outFolder,'brd4_00_0-1_thresholded_%02d_distance.tif'], threshold);
    brd4OutFile_intensity = sprintf([outFolder,'brd4_00_0-1_thresholded_%02d_intensity.tif'], threshold);
    %saveastiff(brd4Output,  [outFolder,brd4OutFile], options);
    %saveastiff(brd4Output_distance, [dataFolder, brd4OutFile_distance], options);
    saveastiff(brd4Output_intensity, brd4OutFile_intensity, options);
end


imshow(brd4_mip, [0, 3000]);
hold on;
for d = 1:numel(brd4Densities_intensity)
    %[y, x, ~] = ind2sub(size(brd4), brd4Densities_intensity{d}.CenterOfMass)
    %plot(x, y, '.');
    plot(brd4Densities_intensity{d}.CenterOfMass(2),brd4Densities_intensity{d}.CenterOfMass(1),'.');
end

[maskRows, maskCols] = find(mask==cellNum);
minRow = min(maskRows);
maxRow = max(maskRows);
minCol = min(maskCols);
maxCol = max(maskCols);

xlim([minCol, maxCol]);
ylim([minRow, maxRow]);

avgIntensity = zeros(numel(brd4Densities_intensity),1);
avgSize = zeros(numel(brd4Densities_intensity),1);
for i = 1: numel(brd4Densities_intensity)
    avgIntensity(i,1) = brd4Densities_intensity{i}.TotalIntensity;
    avgSize(i,1) = brd4Densities_intensity{i}.Area;
end

figure(5);
histogram(avgIntensity);
figure(6);
histogram(avgSize);


%let's try filtering the img, appears cut the number of spots by about
%half?
cellNum = 77;
gaussian = 1;

filtbrd4 = zeros(size(brd4));
for i = 1:size(brd4,3)
    filtbrd4(:, :, i) = imgaussfilt(brd4(:, :, i), gaussian);
end

filtbrd4 = uint16(filtbrd4);

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

for threshold = 10:2:20
    %brd4Densities = findDensities(brd4, mask==cellNum, 'threshold',threshold/10, 'minSize',5 ,'maxSize',1000000);
    %brd4Densities_distance = findDensities(brd4, mask==cellNum, 'threshold',threshold/10, 'watershed', true, 'watershed_method', 'distance', 'minSize',5 ,'maxSize',1000000);
    brd4Densities_intensity = findDensities(filtbrd4, mask==cellNum, 'threshold',threshold/10, 'watershed', true, 'watershed_method', 'intensity','minSize',5 ,'maxSize',1000000);

    disp(threshold/10);
    %disp(['simple thresholding:',int2str(numel(brd4Densities))]);
    disp(['intensity watersheding:',int2str(numel(brd4Densities_intensity))]);


    %brd4Output = createLabelMaskFromRegions(brd4Densities, size(brd4));
    %brd4Output_distance = createLabelMaskFromRegions(brd4Densities_distance, size(brd4));
    brd4Output_intensity = createLabelMaskFromRegions(brd4Densities_intensity, size(brd4));

    options.overwrite = true;
    %brd4OutFile = sprintf([dataFolder,'brd4_00_0-1_thresholded_%02d.tif'], threshold);
    %brd4OutFile_distance = sprintf([dataFolder,'brd4_00_0-1_thresholded_%02d_distance.tif'], threshold);
    brd4OutFile_intensity = sprintf([outFolder,'brd4_00_0-1_thresholded_%02d_intensity.tif'], threshold);
    %saveastiff(brd4Output,  [dataFolder,brd4OutFile], options);
    %saveastiff(brd4Output_distance, [dataFolder, brd4OutFile_distance], options);
    saveastiff(brd4Output_intensity, brd4OutFile_intensity, options);
end

saveastiff(filtbrd4, [outFolder, 'brd4_00_0-1_filtered.tif'],options)

%% pol2


%subtract background
pol2Bkg = quantile(pol2(:,:,1), 0.01, 'all');
pol2 = pol2-109;

cellNum = 59;

outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell59_pol2\\';

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end
%1~2 is more or less the entire cell, which is expected?
for threshold = 30:2:40
    pol2Densities = findDensities(pol2, mask==cellNum, 'threshold',threshold/10, 'minSize',5 ,'maxSize',1000);
    
    disp(threshold/10);
    pol2Output = createLabelMaskFromRegions(pol2Densities, size(pol2));

    options.overwrite = true;

    pol2OutFile = sprintf([outFolder,'pol2_00_0-1_thresholded_%02d.tif'], threshold);

    saveastiff(pol2Output, pol2OutFile, options);
end

% checking the imgs, 3.6 seems decent
% trying another cell
pol2Bkg = quantile(pol2(:,:,1), 0.01, 'all');
pol2 = pol2-109;
cellNum = 77;

outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell77_pol2\\';

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

%subtract background



for threshold = 30:2:40
    pol2Densities = findDensities(pol2, mask==cellNum, 'threshold',threshold/10, 'minSize',5 ,'maxSize',1000);
    
    disp(threshold/10);
    pol2Output = createLabelMaskFromRegions(pol2Densities, size(pol2));

    options.overwrite = true;

    pol2OutFile = sprintf([outFolder,'pol2_00_0-1_thresholded_%02d.tif'], threshold);

    saveastiff(pol2Output, pol2OutFile, options);
end

% 3.6 looks sad, perhaps I should filter the img?

% Apply Gaussian filtering to the pol2 image
pol2 = loadtiff(pol2Img);
pol2 = pol2-109;
gaussian = 1;
filtPol2 = imgaussfilt(pol2, gaussian);

outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell77_pol2_filtered\\';

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end
cellNum = 77;
for threshold = 20:2:40
    pol2Densities = findDensities(filtPol2, mask==cellNum, 'threshold',threshold/10,'watershed', true, 'watershed_method', 'intensity', 'minSize',5 ,'maxSize',100000);
    
    disp(threshold/10);
    disp(numel(pol2Densities));
    pol2Output = createLabelMaskFromRegions(pol2Densities, size(pol2));

    options.overwrite = true;

    pol2OutFile = sprintf([outFolder,'pol2_00_0-1_thresholded_%02d.tif'], threshold);

    saveastiff(pol2Output, pol2OutFile, options);
end

% trying cell 59 with the filter on again

cellNum = 59;

outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell59_pol2_filtered\\';

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

for threshold = 20:2:40
    pol2Densities = findDensities(filtPol2, mask==cellNum, 'threshold',threshold/10,'watershed', true, 'watershed_method', 'intensity', 'minSize',5 ,'maxSize',100000);
    
    disp(threshold/10);
    disp(numel(pol2Densities));
    pol2Output = createLabelMaskFromRegions(pol2Densities, size(pol2));

    options.overwrite = true;

    pol2OutFile = sprintf([outFolder,'pol2_00_0-1_thresholded_%02d.tif'], threshold);

    saveastiff(pol2Output, pol2OutFile, options);
end


saveastiff(filtPol2, [outFolder, 'pol2_00_0-1_filtered.tif'],options)

% let's try watershedding on cell 77

cellNum = 77;

outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell77_pol2_filtered\\';

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end


if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

for threshold = 36
    pol2Densities = findDensities(filtPol2, mask==cellNum, 'threshold',threshold/10, 'watershed', true, 'watershed_method', 'intensity','minSize',5 ,'maxSize',1000);
    
    disp(threshold/10);
    pol2Output = createLabelMaskFromRegions(pol2Densities, size(pol2));

    options.overwrite = true;

    pol2OutFile = sprintf([outFolder,'pol2_00_0-1_thresholded_intensity%02d.tif'], threshold);

    saveastiff(pol2Output, pol2OutFile, options);
end


%plot across fov
% --- Configuration ---
outFolder = 'D:\2025-07-05_pol2_brd4_sc-35_IF_perturbations\cellposeTestImgs\pol2_fov_threshold_32\';

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end


% Parameters for density finding and plotting
density_threshold = 3.2; % Clarified what value is actually used (36/10)
min_density_size = 5;
max_density_size = 1000;
padding = 10; % Pixels to show around the cell
display_range = [0, 300]; % For imshow

% --- Pre-computation ---
% Create the 2D Maximum Intensity Projection for display
pol2_mip = max(pol2, [], 3);
imSize = size(pol2); % Get 3D image size once

% Get bounding boxes for ALL cells in a single, efficient call
all_stats = regionprops(mask, 'BoundingBox');
num_cells = numel(all_stats); % More robust way to get cell count than max(mask,[],'all')

% --- Main Loop ---
% Loop through each detected cell
for c = 1:num_cells
    % Skip if the regionprops for this label is empty for some reason
    if isempty(all_stats(c).BoundingBox)
        continue;
    end
    
    % Find densities for the current cell 'c'
    % NOTE: Assumes 'filtPol2' is a pre-filtered 3D version of 'pol2'
    pol2Densities = findDensities(filtPol2, mask==c, 'threshold', density_threshold, ...
                                  'watershed', true, 'watershed_method', 'intensity', ...
                                  'minSize', min_density_size, 'maxSize', max_density_size);

    % --- Plotting ---
    % Get the bounding box for the current cell from the pre-computed stats
    bbox = all_stats(c).BoundingBox;
    
    % Define the zoomed-in axis limits
    x_lim = [bbox(1) - padding, bbox(1) + bbox(3) + padding];
    y_lim = [bbox(2) - padding, bbox(2) + bbox(4) + padding];
    
    % Create a new, invisible figure for saving. This is better for loops.
    fig = figure('Visible', 'off');
    
    % Display the 2D MIP image
    imshow(pol2_mip, display_range);
    hold on;

    % Plot densities found within the cell mask
    if ~isempty(pol2Densities)
        for d = 1:numel(pol2Densities)
            % Convert linear 3D indices to [row, col] subscripts for plotting on 2D
            [y, x, ~] = ind2sub(imSize, pol2Densities{d}.PixelIdxList);
            plot(x, y, '.'); % Made points green and larger for visibility
        end
    end
    
    % Apply zoom and turn off hold
    xlim(x_lim);
    ylim(y_lim);
    title(['Cell ID: ', num2str(c)]); % Add a title for clarity
    hold off;
    
    % Save the figure
    outputFigName = sprintf('pol2_cell_%03d.png', c);
    outputFigPath = fullfile(outFolder, outputFigName); % Robust file path
    saveas(fig, outputFigPath);
    
    % Close the figure to free memory
    close(fig);
end

disp('Finished saving all cell images.');

%% speckle (sc35)
%preprocessing
sc35Bkg = 109;
sc35 = sc35-sc35Bkg;

%filtered img
gaussian = 1;
filtSc35 = zeros(size(brd4));
for i = 1:size(sc35,3)
    filtSc35(:, :, i) = imgaussfilt(sc35(:, :, i), gaussian);
end

cellNum = 77;

outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell77_sc35_filtered\\';

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end


if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

for threshold = 40:2:80
    sc35Densities = findDensities(filtSc35, mask==cellNum, 'threshold',threshold/10, 'watershed', true, 'watershed_method', 'intensity','minSize',100 ,'maxSize',10000);
    
    disp(threshold/10);
    disp(numel(sc35Densities));
    sc35Output = createLabelMaskFromRegions(sc35Densities, size(sc35));

    options.overwrite = true;

    sc35OutFile = sprintf([outFolder,'sc35_00_0-1_thresholded_intensity%02d.tif'], threshold);

    saveastiff(sc35Output,sc35OutFile, options);
end

% 3.2 seems okay, now doing it across a fov

% Plot SC35 densities for each cell across the field of view (FOV)

% --- Configuration ---
% Updated output folder for SC35 results
outFolder = 'D:\2025-07-05_pol2_brd4_sc-35_IF_perturbations\cellposeTestImgs\sc35_fov_threshold_36_minSize_25\';

% Create the directory if it doesn't exist
if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

% Parameters for density finding and plotting
density_threshold = 3.6;
min_density_size = 25;
max_density_size = 1000;
padding = 10; % Pixels to show around the cell
display_range = [0, 1200]; % For imshow

% --- Pre-computation ---
% Create the 2D Maximum Intensity Projection for display from the sc35 stack
sc35_mip = max(sc35, [], 3);
imSize = size(sc35); % Get 3D image size once

% Get bounding boxes for ALL cells in a single, efficient call
all_stats = regionprops(mask, 'BoundingBox');
num_cells = numel(all_stats); % More robust way to get cell count

% --- Main Loop ---
% Loop through each detected cell
for c = 1:num_cells
    % Skip if the regionprops for this label is empty for some reason
    if isempty(all_stats(c).BoundingBox)
        continue;
    end
    
    % Find densities for the current cell 'c' using the filtered SC35 image
    % NOTE: Assumes 'filtSc35' is a pre-filtered 3D version of 'sc35'
    sc35Densities = findDensities(filtSc35, mask==c, 'threshold', density_threshold, ...
                                  'watershed', true, 'watershed_method', 'intensity', ...
                                  'minSize', min_density_size, 'maxSize', max_density_size);

    % --- Plotting ---
    % Get the bounding box for the current cell from the pre-computed stats
    bbox = all_stats(c).BoundingBox;
    
    % Define the zoomed-in axis limits
    x_lim = [bbox(1) - padding, bbox(1) + bbox(3) + padding];
    y_lim = [bbox(2) - padding, bbox(2) + bbox(4) + padding];
    
    % Create a new, invisible figure for saving. This is better for loops.
    fig = figure('Visible', 'off');
    
    % Display the 2D SC35 MIP image
    imshow(sc35_mip, display_range);
    hold on;

    % Plot densities found within the cell mask
    if ~isempty(sc35Densities)
        for d = 1:numel(sc35Densities)
            % Convert linear 3D indices to [row, col] subscripts for plotting on 2D
            [y, x, ~] = ind2sub(imSize, sc35Densities{d}.PixelIdxList);
            plot(x, y, '.'); 
        end
    end
    
    % Apply zoom and turn off hold
    xlim(x_lim);
    ylim(y_lim);
    title(['Cell ID: ', num2str(c)]); % Add a title for clarity
    hold off;
    
    % Save the figure with an updated naming convention
    outputFigName = sprintf('sc35_cell_%03d.png', c);
    outputFigPath = fullfile(outFolder, outputFigName); % Robust file path
    saveas(fig, outputFigPath);
    
    % Close the figure to free memory
    close(fig);
end

disp('Finished saving all SC35 cell images.');

%increasd minSize helps filter out small stuff (I'm not sure if this is
%functionally important but at least people like the big boys

%% chromocenters (DAPI)

%preprocessing
% NOTE: Assumes your DAPI data is in a variable named 'DAPI'
dapiBkg = quantile(dapi(:,:,1), 0.01, 'all');
dapi = dapi - 109;

%filtered img
gaussian = 1;
% Initializing with size(brd4) as in the original code.
% This assumes 'brd4' and 'DAPI' have the same XY dimensions.
filtDAPI = zeros(size(dapi));
for i = 1:size(dapi,3)
    % FIXED: Now filters the background-subtracted image 'DAPI2'
    filtDAPI(:, :, i) = imgaussfilt(dapi(:, :, i), gaussian);
end

cellNum = 77;

outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\cellposeTestImgs\\cell77_dapi_filtered\\';

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end


if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

for threshold = 20:2:40
    dapiDensities = findDensities(filtDAPI, mask==cellNum, 'threshold',threshold/10, 'watershed', true, 'watershed_method', 'intensity','minSize',25 ,'maxSize',100000); %bigger min size?
    
    disp(threshold/10);
    dapiOutput = createLabelMaskFromRegions(dapiDensities, size(dapi));

    options.overwrite = true;

    dapiOutFile = sprintf([outFolder,'dapi_00_0-1_thresholded_intensity%02d.tif'], threshold);

    % FIXED: Casts the output to an integer type for saving with saveastiff
    saveastiff(uint16(dapiOutput), dapiOutFile, options);
end

% 2.0 threshdoling seems okay, but watershedding isn't too useful here.


for threshold = 40:2:50
    dapiDensities = findDensities(filtDAPI, mask==cellNum, 'threshold',threshold/10, 'watershed', false, 'watershed_method', 'intensity','minSize',100 ,'maxSize',100000); %bigger min size?
    
    disp(threshold/10);
    dapiOutput = createLabelMaskFromRegions(dapiDensities, size(dapi));

    options.overwrite = true;

    dapiOutFile = sprintf([outFolder,'dapi_00_0-1_thresholded%02d_minSize100.tif'], threshold);

    % FIXED: Casts the output to an integer type for saving with saveastiff
    saveastiff(uint16(dapiOutput), dapiOutFile, options);
end
