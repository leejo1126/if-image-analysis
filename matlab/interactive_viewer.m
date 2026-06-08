function interactive_viewer()
% Creates a scrollable viewer for a 3D TIF stack with overlaid spots from a CSV file.
%
% HOW TO USE:
% 1. Place this .m file, your .tif file, and your .csv file in the same folder.
% 2. Update the file names in the "SCRIPT CONFIGURATION" section below.
% 3. Run the script from the MATLAB command window by typing: interactive_viewer



% Define the names of your input files
imageFileName = 'D:\2025-07-10_brd4_IF_spotiflow_test\brd4_00_0-1.tif';
csvFileName   = 'D:\2025-07-10_brd4_IF_spotiflow_test\Spotiflow_result_3D\brd4_00_0-1_selectSpots_3D.csv';

% --- Visualization Parameters ---
spotMarker = '+';       % Marker style for spots (e.g., '+', 'o', '*')
spotColor = 'r';        % Marker color (e.g., 'r' for red, 'g' for green, 'y' for yellow)
spotSize = 50;          % Marker size for the scatter plot
lineWidth = 1.5;        % Line width for the marker

%% --- 1. LOAD DATA ---

% --- Load the 3D TIF Image Stack ---
fprintf('Loading image: %s\n', imageFileName);
try
    tiffInfo = imfinfo(imageFileName);
    numSlices = numel(tiffInfo);
    % Pre-allocate memory for the image stack
    image_stack = zeros(tiffInfo(1).Height, tiffInfo(1).Width, numSlices, 'uint16'); % Assuming 16-bit
    for z = 1:numSlices
        image_stack(:, :, z) = imread(imageFileName, z);
    end
    [height, width, depth] = size(image_stack);
    fprintf('Image loaded. Shape (Y, X, Z): %d x %d x %d\n', height, width, depth);
catch ME
    error('Could not read the TIF file. Error: %s', ME.message);
end

% --- Load and Filter the CSV Spot Data ---
fprintf('Loading spot  %s\n', csvFileName);
try
    spotTable = readtable(csvFileName);
    % Filter for spots in frame 0, as requested
    spotsInFrame = spotTable(spotTable.frame == 0, :);
    if isempty(spotsInFrame)
        error('No spots found for frame 0. Check your CSV file.');
    end
    fprintf('%d spots found for frame 0.\n', size(spotsInFrame));
catch ME
    error('Could not read the CSV file. Error: %s', ME.message);
end

% Extract coordinates. Note: We will add 1 to Z later for 1-based indexing.
spotsX = spotsInFrame.locusX;
spotsY = spotsInFrame.locusY;
spotsZ = spotsInFrame.locusZ;

%% --- 2. CREATE THE GUI ---

% Create the main figure window
fig = figure('Name', 'Interactive Slice Viewer', ...
             'NumberTitle', 'off', ...
             'Position', [100, 100, width*1.2, height*1.2],...
             'Toolbar', 'none', 'MenuBar', 'none'); % Clean interface

% Create the axes where the image will be displayed
ax = axes('Parent', fig, 'Position', [0.05 0.15 0.9 0.8]);

% Create the slider for Z-slice control
slider = uicontrol('Parent', fig, 'Style', 'slider', ...
    'Position', [width*0.15, 20, width*0.9, 20], ...
    'Value', 1, 'Min', 1, 'Max', depth, ...
    'SliderStep', [1/(depth-1), 5/(depth-1)]); % Step 1 slice for arrow, 5 for trough

% Add a text label for the slider
uicontrol('Parent', fig, 'Style', 'text', ...
    'Position', [20, 20, width*0.1, 20], ...
    'String', 'Z-Slice:');

% Set the callback function for the slider.
% This links the slider's movement to the 'update_slice' function.
% We use an anonymous function to pass the axes handle 'ax' as an argument.
slider.Callback = @(src, event) update_slice(src, ax);

% --- Initial Display ---
% Call the update function once to show the first slice when the GUI opens
update_slice(slider, ax);

% Make all GUI elements visible
fig.Visible = 'on';
fprintf('\nGUI created. Use the slider to scroll through Z-slices.\n');


%% --- 3. THE CALLBACK FUNCTION (Nested Function) ---
% This function is called every time the slider value changes.
% It has access to variables from the main function (image_stack, spotsX, etc.)

    function update_slice(slider_handle, axes_handle)
        % Get the current slice index from the slider
        % Round the value to ensure it's an integer
        z_slice = round(get(slider_handle, 'Value'));

        % --- Update the Image ---
        % Display the selected slice on the specified axes
        imshow(image_stack(:, :, z_slice), [], 'Parent', axes_handle);
        
        % Hold the axes to overlay spots
        hold(axes_handle, 'on');

        % --- Find and Plot Spots for the Current Slice ---
        % Find which spots belong to this slice.
        % Round the Z coordinate and add 1 to convert from 0-based to 1-based.
        spotsOnThisSlice = (round(spotsZ) + 1 == z_slice);

        if any(spotsOnThisSlice)
            % If there are spots, plot them using scatter
            scatter(axes_handle, spotsX(spotsOnThisSlice), spotsY(spotsOnThisSlice), ...
                    spotSize, spotColor, spotMarker, 'LineWidth', lineWidth);
        end
        
        % --- Update the Title ---
        title(axes_handle, sprintf('Slice %d / %d', z_slice, depth));
        
        % Release the hold
        hold(axes_handle, 'off');
    end

end