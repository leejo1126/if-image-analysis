%% let's analyze some of the IF images + perturbations

dataFolder = 'D:\\2025-07-05_pol2_brd4_sc-35_IF_perturbations\\fovAnalysis_v5\\';

conditions = {'ctrl', 'IAA', 'JQ1', 'TRP', 'DRB',...
    'SGC30', 'EED226', 'TSA'};
numFOVperCnd = 10;

% --- Setup ---
% Define your conditions and experiment parameters
brd4Data = FindFiles([dataFolder, 'densities_brd4*.csv']);
pol2Data = FindFiles([dataFolder, 'densities_pol2*.csv']);
sc35Data = FindFiles([dataFolder, 'densities_sc35*.csv']);
dapiData = FindFiles([dataFolder, 'densities_dapi*.csv']);

% load data
brd4DataCompiled = loadIFDataset(brd4Data, conditions, numFOVperCnd);
pol2DataCompiled = loadIFDataset(pol2Data, conditions, numFOVperCnd);
sc35DataCompiled = loadIFDataset(sc35Data, conditions, numFOVperCnd);
dapiDataCompiled = loadIFDataset(dapiData, conditions, numFOVperCnd);

% let's try some pol2 data plots
pol2NumberData = {pol2DataCompiled.ctrl.Number, pol2DataCompiled.IAA.Number,...
    pol2DataCompiled.JQ1.Number, pol2DataCompiled.TRP.Number,...
    pol2DataCompiled.DRB.Number, pol2DataCompiled.SGC30.Number,...
    pol2DataCompiled.EED226.Number, pol2DataCompiled.TSA.Number};
[pol2Numbers, pol2NumbersLabel] = createGroupedData(pol2NumberData, conditions);
figure(1); clf;
boxplot(pol2Numbers, pol2NumbersLabel)

pol2AreaData = {pol2DataCompiled.ctrl.Area, pol2DataCompiled.IAA.Area,...
    pol2DataCompiled.JQ1.Area, pol2DataCompiled.TRP.Area,...
    pol2DataCompiled.DRB.Area, pol2DataCompiled.SGC30.Area,...
    pol2DataCompiled.EED226.Area, pol2DataCompiled.TSA.Area};
[pol2Areas, pol2AreasLabel] = createGroupedData(pol2AreaData, conditions);

figure(2); clf;
boxplot(pol2Areas, pol2AreasLabel)

pol2IntensityData = {pol2DataCompiled.ctrl.TotalIntensity, pol2DataCompiled.IAA.TotalIntensity,...
    pol2DataCompiled.JQ1.TotalIntensity, pol2DataCompiled.TRP.TotalIntensity,...
    pol2DataCompiled.DRB.TotalIntensity, pol2DataCompiled.SGC30.TotalIntensity,...
    pol2DataCompiled.EED226.TotalIntensity, pol2DataCompiled.TSA.TotalIntensity};
[pol2Intensities, pol2IntensitiesLabel] = createGroupedData(pol2IntensityData, conditions);

figure(3); clf;
boxplot(pol2Intensities, pol2IntensitiesLabel)
hold on;
yscale('log');
