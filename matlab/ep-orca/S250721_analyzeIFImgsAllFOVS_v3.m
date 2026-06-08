%% Analyzing all the IF images under perturbation
% v5 saves the PixelIndexList separately from the rest of the data
%clc; clear; startup;
%dataFolder = '\\171.65.20.231\judedata01\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\';
%outFolder = '\\171.65.20.231\judedata01\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\fovAnalysis_v3\\';
dataFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\';
outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\fovAnalysis_v5\\';
masksFolder = [dataFolder, 'dapiMasks_excludeEdge\\']; % new masks with exclude cells on edges
fovMasks = FindFiles([masksFolder, '*cp_masks.tif']);


%\\171.65.20.231\judedata01\Matlab\analysis\ep-orca

% ignoring frames
startZ = 15;
endZ = 40;

% some numbers
npp = 108;
npz = 250;
padding = 10;
bkg=109; % measured on empty imgs
tic;


parfor (fov = 1:numel(fovMasks), 10)
    % assign img files
    brd4 = ReadDax(fullfile(dataFolder, sprintf('brd4_%02d_0.dax', fov-1)), 'startFrame', startZ, 'endFrame', endZ);
    pol2 = ReadDax(fullfile(dataFolder, sprintf('pol2_%02d_0.dax', fov-1)), 'startFrame', startZ, 'endFrame', endZ);
    sc35 = ReadDax(fullfile(dataFolder, sprintf('sc35_%02d_0.dax', fov-1)), 'startFrame', startZ, 'endFrame', endZ);
    dapi = ReadDax(fullfile(dataFolder, sprintf('DAPI_%02d_0.dax', fov-1)), 'startFrame', startZ, 'endFrame', endZ);
    mask = imread(fovMasks{fov});

    %{
    %  subtract background (95th percentile)
    brd4Bg = quantile(brd4(:,:,1), 0.05, 'all');
    pol2Bg = quantile(pol2(:,:,1), 0.05, 'all');
    sc35Bg = quantile(sc35(:,:,1), 0.05, 'all');
    dapiBg = quantile(dapi(:,:,1), 0.05, 'all');
    %}

    % seems to work better with hardcoded background ~109
    brd4 = brd4 - bkg;
    pol2 = pol2 - bkg;
    sc35 = sc35 - bkg;
    dapi = dapi - bkg;

    % apply filter (except for brd4)
    gaussian = 1;
    pol2Filt = imgaussfilt(pol2, gaussian);
    sc35Filt = imgaussfilt(sc35, gaussian);
    dapiFilt = imgaussfilt(dapi, gaussian);

    %initialize data to be saved
    cellBox = regionprops(mask, 'BoundingBox');
    numCell = numel(cellBox); % More robust way to get cell count than max(mask,[],'all')
    imSize = size(dapi); % image size is same for all
    if mod(fov,10) == 1 % make max intensity projections for saving imgs for each perturb
        brd4_mip = max(brd4, [], 3);
        pol2_mip = max(pol2, [], 3);
        sc35_mip = max(sc35, [], 3);
        dapi_mip = max(dapi, [], 3);
    end

    % Initialize collectors for all densities in this FOV ---
    fovBrd4Densities = {};
    fovPol2Densities = {};
    fovSc35Densities = {};
    fovDapiDensities = {};
    %{
    for i =1 % for collapsing
        brd4Intensity = zeros(numCell, 1);
        brd4Area = zeros(numCell, 1);
        brd4Number = zeros(numCell,1);
        pol2Intensity = zeros(numCell, 1);
        pol2Area = zeros(numCell, 1);
        pol2Number = zeros(numCell,1);
        sc35Intensity = zeros(numCell, 1);
        sc35Area = zeros(numCell, 1);
        sc35Number = zeros(numCell,1);
        dapiIntensity = zeros(numCell, 1);
        dapiArea = zeros(numCell, 1);
        dapiNumber = zeros(numCell,1);
    end
    %}


    for cell = 1:numCell
        brd4Densities = findDensities(brd4, mask==cell, 'threshold', 0.5, ...
            'watershed', true, 'watershed_method', 'intensity', ...
            'minSize', 8, 'maxSize', 1000);
        pol2Densities = findDensities(pol2Filt, mask==cell, 'threshold', 1.7, ...
            'watershed', true, 'watershed_method', 'intensity', ...
            'minSize', 8, 'maxSize', 2000);
        sc35Densities = findDensities(sc35Filt, mask==cell, 'threshold', 2.0, ...
            'watershed', true, 'watershed_method', 'intensity', ...
            'minSize', 25, 'maxSize', 10000);
        dapiDensities = findDensities(dapiFilt, mask==cell, 'threshold', 1.3, ...
            'watershed', false, 'watershed_method', 'intensity', ...
            'minSize', 100, 'maxSize', 30000);

        % Store the computed densities and areas for each cell
        %{
        brd4Intensity(cell) = median(brd4Densities.TotalIntensity);
        brd4Area(cell) = median(brd4Densities.Area);
        brd4Number(cell) = numel(brd4Densities);
        pol2Intensity(cell) = median(pol2Densities.TotalIntensity);
        pol2Area(cell) = median(pol2Densities.Area);
        pol2Number(cell) = numel(pol2Densities);
        sc35Intensity(cell) = median(sc35Densities.TotalIntensity);
        sc35Area(cell) = median(sc35Densities.Area);
        sc35Number(cell) = numel(sc35Densities);
        dapiIntensity(cell) = median(dapiDensities.TotalIntensity);
        dapiArea(cell) = median(dapiDensities.Area);
        dapiNumber(cell) = numel(dapiDensities);
        %}

        % instead let's save as a table
        if ~isempty(brd4Densities)
            for k = 1:numel(brd4Densities)
                brd4Densities{k}.CellIdx = cell;
            end
            fovBrd4Densities = vertcat(fovBrd4Densities, brd4Densities);
        end

        if ~isempty(pol2Densities)
            for k = 1:numel(pol2Densities)
                pol2Densities{k}.CellIdx = cell;
            end
            fovPol2Densities = vertcat(fovPol2Densities, pol2Densities);
        end

        if ~isempty(sc35Densities)
            for k = 1:numel(sc35Densities)
                sc35Densities{k}.CellIdx = cell;
            end
            fovSc35Densities = vertcat(fovSc35Densities, sc35Densities);
        end

        if ~isempty(dapiDensities)
            for k = 1:numel(dapiDensities)
                dapiDensities{k}.CellIdx = cell;
            end
            fovDapiDensities = vertcat(fovDapiDensities, dapiDensities);
        end


        % plot results for 1 fov for each perturbations
        if false %mod(fov,10) == 1
            for drawFigs = 1
                figFolder = sprintf([outFolder,'figs%02d\\'],fov-1);
                if ~exist(figFolder, 'dir')
                    mkdir(figFolder);
                end

                % Define the zoomed-in axis limits
                bbox = cellBox(cell).BoundingBox;
                x_lim = [bbox(1) - padding, bbox(1) + bbox(3) + padding];
                y_lim = [bbox(2) - padding, bbox(2) + bbox(4) + padding];

                for pol2Fig = 1
                    display_range = [0, 400]; % For imshow
                    fig = figure('Visible', 'off');
                    imshow(pol2_mip, display_range);
                    hold on;

                    if ~isempty(pol2Densities)
                        for d = 1:numel(pol2Densities)

                            % 1. Create a full 3D logical mask using the 3D imSize.
                            regionMask3D = false(imSize);
                            regionMask3D(pol2Densities{d}.PixelIdxList) = true;

                            % 2. Project the 3D mask to 2D. 'any' along the 3rd dimension
                            % effectively creates a Maximum Intensity Projection of the mask.
                            regionMask2D = any(regionMask3D, 3);

                            % 3. Find boundaries on the resulting 2D mask.
                            boundaries = bwboundaries(regionMask2D, 'noholes');

                            for k = 1:length(boundaries)
                                boundary = boundaries{k};
                                plot(boundary(:,2), boundary(:,1), '-', 'LineWidth', 1);
                            end
                        end
                    end

                    xlim(x_lim);
                    ylim(y_lim);
                    title(['Pol2 Cell ID: ', num2str(cell), ' #Densities: ', num2str(numel(pol2Densities))]);
                    hold off;

                    outputFigName = sprintf('pol2_cell_%03d.png', cell);
                    outputFigPath = fullfile(figFolder, outputFigName);
                    saveas(fig, outputFigPath);
                    close(fig);
                end

                for brd4Fig = 1
                    display_range = [0, 3000];
                    fig = figure('Visible', 'off');
                    imshow(brd4_mip, display_range);
                    hold on;

                    if ~isempty(brd4Densities)
                        for d = 1:numel(brd4Densities)
                            plot(brd4Densities{d}.CenterOfMass(2),brd4Densities{d}.CenterOfMass(1),'.');
                        end
                    end

                    xlim(x_lim);
                    ylim(y_lim);
                    title(['Brd4 Cell ID: ', num2str(cell), ' #Densities: ', num2str(numel(brd4Densities))]);
                    hold off;

                    outputFigName = sprintf('brd4_cell_%03d.png', cell);
                    outputFigPath = fullfile(figFolder, outputFigName);
                    saveas(fig, outputFigPath);
                    close(fig);
                end

                for sc35Fig = 1
                    display_range = [0, 1200];
                    fig = figure('Visible', 'off');
                    imshow(sc35_mip, display_range);
                    hold on;

                    if ~isempty(sc35Densities)
                        for d = 1:numel(sc35Densities)

                            % 1. Create a full 3D logical mask using the 3D imSize.
                            regionMask3D = false(imSize);
                            regionMask3D(sc35Densities{d}.PixelIdxList) = true;

                            % 2. Project the 3D mask to 2D. 'any' along the 3rd dimension
                            % effectively creates a Maximum Intensity Projection of the mask.
                            regionMask2D = any(regionMask3D, 3);

                            % 3. Find boundaries on the resulting 2D mask.
                            boundaries = bwboundaries(regionMask2D, 'noholes');

                            for k = 1:length(boundaries)
                                boundary = boundaries{k};
                                plot(boundary(:,2), boundary(:,1), '-', 'LineWidth', 1);
                            end
                        end
                    end

                    xlim(x_lim);
                    ylim(y_lim);
                    title(['SC35 Cell ID: ', num2str(cell), ' #Densities: ', num2str(numel(sc35Densities))]);
                    hold off;

                    outputFigName = sprintf('sc35_cell_%03d.png', cell);
                    outputFigPath = fullfile(figFolder, outputFigName);
                    saveas(fig, outputFigPath);
                    close(fig);
                end
                for dapiFig = 1
                    display_range = [0, 300];
                    fig = figure('Visible', 'off');
                    imshow(dapi_mip, display_range);
                    hold on;

                    if ~isempty(dapiDensities)
                        for d = 1:numel(dapiDensities)

                            % 1. Create a full 3D logical mask using the 3D imSize.
                            regionMask3D = false(imSize);
                            regionMask3D(dapiDensities{d}.PixelIdxList) = true;

                            % 2. Project the 3D mask to 2D. 'any' along the 3rd dimension
                            % effectively creates a Maximum Intensity Projection of the mask.
                            regionMask2D = any(regionMask3D, 3);

                            % 3. Find boundaries on the resulting 2D mask.
                            boundaries = bwboundaries(regionMask2D, 'noholes');

                            for k = 1:length(boundaries)
                                boundary = boundaries{k};
                                plot(boundary(:,2), boundary(:,1), '-', 'LineWidth',1);
                            end
                        end
                    end

                    xlim(x_lim);
                    ylim(y_lim);
                    title(['DAPI Cell ID: ', num2str(cell), ' #Densities: ', num2str(numel(dapiDensities))]);
                    hold off;

                    outputFigName = sprintf('dapi_cell_%03d.png', cell);
                    outputFigPath = fullfile(figFolder, outputFigName);
                    saveas(fig, outputFigPath);
                    close(fig);
                end
            end
        end
    end

    % After looping through all cells, save the aggregated densities for this FOV ---
    if ~exist(outFolder, 'dir')
        mkdir(outFolder);
    end

    if ~isempty(fovBrd4Densities)
        finalBrd4Table = struct2table([fovBrd4Densities{:}]);
        DensityIdx = 1:size(finalBrd4Table,1);
        finalBrd4Table = addvars(finalBrd4Table, DensityIdx', 'NewVariableNames','DensityIdx');
        finalBrd4PixelIdx = cell2table(finalBrd4Table.PixelIdxList, 'VariableNames',{'PxlIndexList'});
        finalBrd4Table = removevars(finalBrd4Table, 'PixelIdxList');
        finalBrd4Table = movevars(finalBrd4Table, 'CellIdx', 'Before', 'CenterOfMass');
        finalBrd4Table = movevars(finalBrd4Table, 'DensityIdx', 'Before', 'CenterOfMass');
        tableName = sprintf('densities_brd4_fov%02d.csv', fov-1); 
        writetable(finalBrd4Table, fullfile(outFolder, tableName));
        pxlIdxName = sprintf('pxlIdx_brd4_fov%02d.csv', fov-1);
        writetable(finalBrd4PixelIdx, fullfile(outFolder, pxlIdxName));
    end
    if ~isempty(fovPol2Densities)
        finalPol2Table = struct2table([fovPol2Densities{:}]);
        DensityIdx = 1:size(finalPol2Table,1);
        finalPol2Table = addvars(finalPol2Table, DensityIdx', 'NewVariableNames','DensityIdx');
        finalPol2PixelIdx = cell2table(finalPol2Table.PixelIdxList, 'VariableNames',{'PxlIndexList'});
        finalPol2Table = removevars(finalPol2Table, 'PixelIdxList');
        finalPol2Table = movevars(finalPol2Table, 'CellIdx', 'Before', 'CenterOfMass');
        finalPol2Table = movevars(finalPol2Table, 'DensityIdx', 'Before', 'CenterOfMass');
        tableName = sprintf('densities_pol2_fov%02d.csv', fov-1); 
        writetable(finalPol2Table, fullfile(outFolder, tableName));
        pxlIdxName = sprintf('pxlIdx_pol2_fov%02d.csv', fov-1);
        writetable(finalPol2PixelIdx, fullfile(outFolder, pxlIdxName));
    end

    if ~isempty(fovSc35Densities)
        finalSc35Table = struct2table([fovSc35Densities{:}]);
        DensityIdx = 1:size(finalSc35Table,1);
        finalSc35Table = addvars(finalSc35Table, DensityIdx', 'NewVariableNames','DensityIdx');
        finalSc35PixelIdx = cell2table(finalSc35Table.PixelIdxList, 'VariableNames',{'PxlIndexList'});
        finalSc35Table = removevars(finalSc35Table, 'PixelIdxList');
        finalSc35Table = movevars(finalSc35Table, 'CellIdx', 'Before', 'CenterOfMass');
        finalSc35Table = movevars(finalSc35Table, 'DensityIdx', 'Before', 'CenterOfMass');
        tableName = sprintf('densities_sc35_fov%02d.csv', fov-1); 
        writetable(finalSc35Table, fullfile(outFolder, tableName));
        pxlIdxName = sprintf('pxlIdx_sc35_fov%02d.csv', fov-1);
        writetable(finalSc35PixelIdx, fullfile(outFolder, pxlIdxName));
    end

    if ~isempty(fovDapiDensities)
        finalDapiTable = struct2table([fovDapiDensities{:}]);
        DensityIdx = 1:size(finalDapiTable,1);
        finalDapiTable = addvars(finalDapiTable, DensityIdx', 'NewVariableNames','DensityIdx');
        finalDapiPixelIdx = cell2table(finalDapiTable.PixelIdxList, 'VariableNames',{'PxlIndexList'});
        finalDapiTable = removevars(finalDapiTable, 'PixelIdxList');
        finalDapiTable = movevars(finalDapiTable, 'CellIdx', 'Before', 'CenterOfMass');
        finalDapiTable = movevars(finalDapiTable, 'DensityIdx', 'Before', 'CenterOfMass');
        tableName = sprintf('densities_dapi_fov%02d.csv', fov-1); 
        writetable(finalDapiTable, fullfile(outFolder, tableName));
        pxlIdxName = sprintf('pxlIdx_dapi_fov%02d.csv', fov-1);
        writetable(finalDapiPixelIdx, fullfile(outFolder, pxlIdxName));
    end
end

toc;