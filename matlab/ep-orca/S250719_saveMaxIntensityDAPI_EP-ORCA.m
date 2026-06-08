folder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\';
outFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\dapiMasks\\';
startZ= 15;
endZ = 40;

dapiImgs = FindFiles([folder,'dapi*.dax']);

options.overwrite = true;

for i = 1:numel(dapiImgs)
    img = ReadDax(dapiImgs{i}, 'startFrame',startZ, 'endFrame', endZ); % Assuming LoadDAX is a function to load .dax files
    maxImg = max(img, [], 3);
    dapiOutFile = sprintf([outFolder,'MAX_dapi_%02d_0.tif'], i-1);
    saveastiff(uint16(maxImg), dapiOutFile, options);
end
