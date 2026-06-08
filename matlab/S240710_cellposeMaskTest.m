% --- Configuration ---
imgFile = 'D:\2025-06-24_20kb_snap-53bp_test\sample_0_C3.dax';
maskFile = 'D:\2025-06-24_20kb_snap-53bp_test\C3_MAX\output\MAX_sample_0_C3_cellpose_cp_masks.tif';
bkg = 109;
spotThreshold = 2.0;
start_slice = 1;
end_slice = 5;

%%% --- MODIFICATION 1: Anisotropy Configuration --- %%%
% Define the physical size of your pixels.
pixel_size_xy_nm = 108; % Size of one pixel in X and Y (in nanometers)
pixel_size_z_nm  = 750;  % Size of one pixel in Z (in nanometers)
fprintf('Anisotropy correction enabled: XY=%.1f nm/px, Z=%.1f nm/px\n', ...
        pixel_size_xy_nm, pixel_size_z_nm);
%%% --- END OF MODIFICATION --- %%%


%% --- 2. GLOBAL PRE-PROCESSING (ONCE FOR THE WHOLE STACK) ---
% (This section remains the same as the previous script)

fprintf('Loading data and performing global pre-processing...\n');
img_original_stack = ReadDax(imgFile, 'startFrame', start_slice, 'endFrame', end_slice);
[height, width, numSlices] = size(img_original_stack);
mask_2D = imread(maskFile, 1);
img_stack = double(img_original_stack) - bkg;

fprintf('Applying 2D Gaussian filter to each XY slice...\n');
sigma_xy = 1;
filtImg_stack = zeros(height, width, numSlices, 'like', img_stack);
for z = 1:numSlices
    filtImg_stack(:, :, z) = imgaussfilt(img_stack(:, :, z), sigma_xy);
end
fprintf('Slice-by-slice filtering complete.\n');

fprintf('Analyzing 2D mask to define cell regions...\n');
all_stats_2D = regionprops(mask_2D, 'BoundingBox', 'Centroid');
cellLabels = unique(mask_2D);
cellLabels = cellLabels(cellLabels > 0);
numCells = numel(cellLabels);
fprintf('Found %d cells. Analyzing each cell''s 3D volume within its bounding box.\n', numCells);


%% --- 3. PROCESS EACH CELL's 3D VOLUME ---
all_spot_results = table();
figure('Name', '3D Spot Analysis (MIP View)', 'NumberTitle', 'off');
img_mip = max(img_original_stack, [], 3);
imshow(img_mip, []); hold on; title('3D Spots Projected onto 2D MIP');

for i = 1:numCells
    currentLabel = cellLabels(i);
    stats_2D = all_stats_2D(currentLabel);
    fprintf('\n--- Processing Cell ID: %d ---\n', currentLabel);

    bbox_2D = stats_2D.BoundingBox;
    
    % --- ROBUST CROPPING: Define rows and columns safely ---
    % This prevents indices from going outside the image (e.g., < 1 or > height)
    rows = round(bbox_2D(2)) : round(bbox_2D(2) + bbox_2D(4) - 1);
    cols = round(bbox_2D(1)) : round(bbox_2D(1) + bbox_2D(3) - 1);
    rows = max(1, rows); rows = min(height, rows);
    cols = max(1, cols); cols = min(width, cols);

    % --- CROP ALL DATA USING THE SAME INDICES ---
    cropped_filtImg_stack = filtImg_stack(rows, cols, :);
    
    %%% --- Crop the mask using the same indices as the image.
    cropped_mask_2D = mask_2D(rows, cols);

    % Now, cropped_filtImg_stack and cropped_mask_2D are GUARANTEED to have the same XY dimensions.

    local_cell_mask_2D = (cropped_mask_2D == currentLabel);
    local_cell_mask_3D = repmat(local_cell_mask_2D, 1, 1, size(cropped_filtImg_stack, 3));
    
    % --- The line that previously failed will now work ---
    median_intensity_in_cell = median(cropped_filtImg_stack(local_cell_mask_3D));
    
    % The rest of the script continues as before...
    spotsBinary_local_3D = cropped_filtImg_stack > (median_intensity_in_cell * spotThreshold);
    spotsBinary_local_3D = spotsBinary_local_3D & local_cell_mask_3D;
    
    cc_local_3D = bwconncomp(spotsBinary_local_3D, 26);
    if cc_local_3D.NumObjects == 0
        fprintf('  No 3D spots found in cell %d.\n', currentLabel);
        continue;
    else
        fprintf('  Found %d 3D spots in cell %d.\n', cc_local_3D.NumObjects, currentLabel);
    end
    
    % (The rest of your analysis loop for spots and distances is correct and remains unchanged)
    spot_stats_local_3D = regionprops(cc_local_3D, 'Centroid');
    ref_centroid_2D_global = stats_2D.Centroid;
    mid_z_slice = round(numSlices / 2);
    ref_centroid_3D_global = [ref_centroid_2D_global, mid_z_slice];

    for j = 1:cc_local_3D.NumObjects
        spot_centroid_local = spot_stats_local_3D(j).Centroid;
        bbox_origin_2D = [cols(1), rows(1)]; % Note: origin is (x,y)
        spot_centroid_global = [spot_centroid_local(1:2) + bbox_origin_2D - 1, spot_centroid_local(3)];
        
        delta_coords_pixels = spot_centroid_global - ref_centroid_3D_global;
        distance_nm = sqrt((delta_coords_pixels(1) * pixel_size_xy_nm)^2 + (delta_coords_pixels(2) * pixel_size_xy_nm)^2 + (delta_coords_pixels(3) * pixel_size_z_nm)^2 );
        
        spot_result.CellID = currentLabel; spot_result.SpotID = j;
        spot_result.Spot_Global_X = spot_centroid_global(1); spot_result.Spot_Global_Y = spot_centroid_global(2); spot_result.Spot_Global_Z = spot_centroid_global(3);
        spot_result.DistanceToCellCentroid_nm = distance_nm;
        all_spot_results = [all_spot_results; struct2table(spot_result)];

        z_color = cool(numSlices);
        plot(spot_centroid_global(1), spot_centroid_global(2), 'o', 'MarkerEdgeColor', 'w', 'MarkerFaceColor', z_color(round(spot_centroid_global(3)), :), 'MarkerSize', 8);
    end
    plot(ref_centroid_2D_global(1), ref_centroid_2D_global(2), 'g+', 'MarkerSize', 15, 'LineWidth', 2);
end

% ... (The final part of the script is unchanged) ...
hold off;
colorbar('Ticks', linspace(0, 1, numSlices), 'TickLabels', 1:numSlices, 'Label', 'Z-Slice');
colormap(cool(numSlices));
fprintf('\n\n--- FINAL 3D RESULTS (Anisotropically Corrected) ---\n');
if isempty(all_spot_results)
    disp('No 3D spots were detected in any cells.');
else
    disp(all_spot_results);
    writetable(all_spot_results, 'spot_distance_analysis_3D_anisotropic.csv');
    fprintf('\nResults saved to spot_distance_analysis_3D_anisotropic.csv\n');
end