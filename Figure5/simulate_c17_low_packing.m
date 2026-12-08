%% C17_LOW_PACKING_SIMULATION
% Multi-particle extension of the Morse/contact collision model.
% Runs the original c17 composition at lower nominal Morse-effective packing.
% Run this script in MATLAB, then analyze trajectories_c17_rep*.mat with
% analyze_circular_local_motion.py using this script's output directory.
%
% Important interpretation:
%   alignmentStrengthByType = [0;0;0] preserves the original no-Vicsek model.
%   In that mode, composition can alter aggregation/contact mechanics, but
%   persistent global polarization is not expected by construction.

clear; close all; clc;
rng(20260910,'twister');

%% =========================== USER SETTINGS ============================
typeName  = ["Red","Green","Uncolored"];
typeColor = [0.95 0.55 0.55;    % Red
             0.50 0.825 0.95;   % Green
             0.56 0.56 0.56];   % Uncolored

% pRedWithinRG is Red/(Red+Green), not Red/total population.
pRedWithinRGList = (0:0.1:1)';
uncoloredFractionList = [0; 0.30];
makeLegacyPlots = false; % enable original many-composition figures if wanted
validateattributes(pRedWithinRGList,{'numeric'}, ...
    {'vector','nonempty','finite','>=',0,'<=',1});
validateattributes(uncoloredFractionList,{'numeric'}, ...
    {'vector','nonempty','finite','>=',0,'<',1});
nConditions = numel(pRedWithinRGList)*numel(uncoloredFractionList);
compositionNames = strings(nConditions,1);
compositionFractions = zeros(nConditions,3); % [Red Green Uncolored]
requestedRedWithinRG = zeros(nConditions,1);
requestedUncolored = zeros(nConditions,1);
sweepSeries = strings(nConditions,1);
c = 0;
for iu = 1:numel(uncoloredFractionList)
    fU = uncoloredFractionList(iu);
    for ip = 1:numel(pRedWithinRGList)
        c = c+1;
        pRG = pRedWithinRGList(ip);
        compositionFractions(c,:) = [(1-fU)*pRG, (1-fU)*(1-pRG), fU];
        requestedRedWithinRG(c) = pRG;
        requestedUncolored(c) = fU;
        sweepSeries(c) = sprintf('Uncolored %.0f%%',100*fU);
        compositionNames(c) = sprintf('U%.3f_RwithinRG%.3f',fU,pRG);
    end
end
if numel(unique(compositionNames))~=nConditions
    error('Composition names are not unique. Use coarser or nonduplicate fractions.');
end

% Retain the original sweep index for filenames and random seeds.
sourceCompositionID = 17; % Red 35%, Green 35%, Uncolored 30%
compositionNames = compositionNames(sourceCompositionID);
compositionFractions = compositionFractions(sourceCompositionID,:);
requestedRedWithinRG = requestedRedWithinRG(sourceCompositionID);
requestedUncolored = requestedUncolored(sourceCompositionID);
sweepSeries = sweepSeries(sourceCompositionID);

nParticles       = 400;
packingFraction  = 0.90; % original c17 was 1.10; edit only this to change the target
% Effective diameter = min(self-type Morse zero-force distance, cutoff).
% This sets composition-specific arena size, not the mechanical particle radius.
nReplicates      = 10; % original replicate IDs and seed schedule
particleRadius   = 1.0;

% Same type-specific Morse traits as the pair-collision code.
D_rep_by_type = [0.25;0.5;0.05];
D_att_by_type = [0.3;0.03;0.05];
r0_by_type       = [2.00; 2.00; 2.00];
morseCut_by_type = [2.5; 2.5; 2.5];
morseWidth       = 2.20;
maxPairForce     = 10.0;

gammaContact     = 0.2;
contactRadius    = 2.5;

v0               = 1.0;
tauSpeed         = 3.0;
% Independent-polarity active-force relaxation time.  tauSpeed is retained
% unchanged above for comparison with the earlier speed-relaxation version,
% but the active-force dynamics in this version use tauActive.
tauActive         = 6.0;
maxSpeed         = 2.0;
effectiveRotationalDiffusion = 0.05;
ouCorrelationTime = 1.0;

% Optional directional alignment. Keep all zeros for a strict extension of
% the original model. Example mechanistic test: [0.8;0.3;0.15].
alignmentStrengthByType = [0.0; 0.0; 0.0];
alignmentRadiusByType   = [3.2; 3.2; 3.2];

dt               = 0.01;
maxSteps         = 20000;
saveEvery        = 20;
% Soft wall: allow penetration so the restoring acceleration can act.
wallStiffness = 50.0;
wallCorrectionThreshold = 0.5; % penetration before mild position correction
wallCorrectionStep = 0.2;      % inward displacement per integration step
% CorrectionStep is per step, matching the reference wall implementation.
initialMinSpacing = 1.2*particleRadius;

makeVideos       = false;
videoFrameStride = 2;
showProgress     = true;
packingTag = strrep(sprintf('%.12g',packingFraction),'.','p');
outputDir = fullfile(pwd,sprintf('c%02d_packing_%s',sourceCompositionID,packingTag));

% Velocity snapshots: backward net displacement over integration steps / time.
% This includes actual position changes from the soft-wall correction.
arrowSettings.enabled = true;
arrowSettings.velocityLagSteps = 50; % INTEGRATION steps, not saved frames
validateattributes(arrowSettings.velocityLagSteps,{'numeric'}, ...
    {'scalar','integer','positive','<=',maxSteps});
arrowSettings.times = [];              % e.g. [20 50 100 150 200]; [] uses fractions
arrowSettings.timeFractions = 0:0.2:1; % default: six snapshots across each run
% Display-only nonlinear length mapping; raw velocities/CSV stay unchanged.
arrowSettings.minArrowLength = 0.4;   % simulation length units
arrowSettings.maxArrowLength = 2.0;
arrowSettings.referenceSpeed = 0.1;  % speeds >= this use maxArrowLength
arrowSettings.lengthExponent = 0.5;  % 0.5 = sqrt compression; 1 = linear before clipping
arrowSettings.arrowColor = [0 0 0];
arrowSettings.shaftWidthFraction = 0.10; % shaft width / full arrow length
arrowSettings.headLengthFraction = 0.30; % triangle length / full arrow length
arrowSettings.headWidthRatio = 0.80;     % triangle width / triangle length
arrowSettings.useHalo = true;
arrowSettings.haloColor = [0 0 0]; % black arrow outline
arrowSettings.haloScale = 1.15; % outline scales with the entire arrow
arrowSettings.dpi = 300;
arrowSettings.savePDF = false;         % true also exports editable vector PDFs
arrowSettings.saveParticleCSV = true; % x,y,vx,vy,speed for each selected frame
arrowSettings.typeColors = typeColor;   % rows: Red, Green, Uncolored
arrowSettings.typeNames = typeName;
arrowSettings.particleMarkerSize = 120;  % scatter area in points squared


% Analysis only: displacement windows in simulation-time units.
% These values do not alter the simulation or particle dynamics.
migrationLagTimes = [0.5 1 5 10];

% Net-displacement orientational correlation (analysis only).
correlationSettings.lagTimes = [0.5 1 5 10];
correlationSettings.startStrideSavedFrames = 5;
correlationSettings.binWidth = 1.0;       % simulation length units
correlationSettings.maxDistance = [];   % [] = smallest accessible radius across compositions
correlationSettings.minNetDisplacement = 0.05*particleRadius;
correlationSettings.minPairsPerBin = 30; % pair-window observations
correlationSettings.minWindowsPerBin = 5;
correlationSettings.minBinsForXi = 3;
% Raw direction correlation: no subtraction of collective translation.
% Xi is the first downward crossing of the ABSOLUTE threshold 1/e.
% No extrapolation or forced exponential fit is used.


%% ============================= VALIDATE ===============================
if size(compositionFractions,2)~=3
    error('compositionFractions must have columns [Red Green Black].');
end
if numel(compositionNames)~=size(compositionFractions,1)
    error('compositionNames and compositionFractions must have equal rows.');
end
if any(compositionFractions(:)<0) || any(sum(compositionFractions,2)<=0)
    error('Composition fractions must be nonnegative with positive row sums.');
end
compositionFractions = compositionFractions./sum(compositionFractions,2);
if contactRadius<2*particleRadius
    error('contactRadius must be at least one particle diameter.');
end
validateattributes(nParticles,{'numeric'},{'scalar','integer','positive'});
validateattributes(packingFraction,{'numeric'},{'scalar','positive','finite','<',1.5});
validateattributes(D_rep_by_type,{'numeric'},{'column','numel',3,'positive','finite'});
validateattributes(D_att_by_type,{'numeric'},{'column','numel',3,'positive','finite'});
validateattributes(r0_by_type,{'numeric'},{'column','numel',3,'positive','finite'});
validateattributes(morseCut_by_type,{'numeric'},{'column','numel',3,'positive','finite'});
validateattributes(morseWidth,{'numeric'},{'scalar','positive','finite'});
if ~exist(outputDir,'dir'), mkdir(outputDir); end

% This is a nominal effective-area convention, not a measured jamming fraction.
equilibriumDiameterByType = r0_by_type + ...
    log(D_rep_by_type./D_att_by_type)/morseWidth;
effectiveDiameterByType = min(equilibriumDiameterByType,morseCut_by_type);
if any(effectiveDiameterByType<=0)
    error('Morse effective diameters must be positive. Check Morse parameters.');
end
effectiveRadiusByType = effectiveDiameterByType/2;
equilibriumInsideCutoff = equilibriumDiameterByType<morseCut_by_type;

% Use actual integer type counts, including rounding of requested fractions.
nCompositions = size(compositionFractions,1);
compositionCounts = zeros(nCompositions,3);
for c = 1:nCompositions
    exampleTypes = assign_types_exact(nParticles,compositionFractions(c,:),1);
    compositionCounts(c,:) = accumarray(exampleTypes,1,[3 1])';
end
effectiveAreaByComposition = compositionCounts*(pi*effectiveRadiusByType.^2);
accessibleRadiusByComposition = sqrt(effectiveAreaByComposition/(pi*packingFraction));
% Keep the original wall geometry convention and mechanical particle radius.
arenaRadiusByComposition = accessibleRadiusByComposition+particleRadius;
mechanicalPackingFraction = nParticles*particleRadius^2 ./ ...
    accessibleRadiusByComposition.^2;
geometryTable = table(compositionNames,compositionCounts(:,1), ...
    compositionCounts(:,2),compositionCounts(:,3), ...
    effectiveAreaByComposition,accessibleRadiusByComposition, ...
    arenaRadiusByComposition,repmat(packingFraction,nCompositions,1), ...
    mechanicalPackingFraction,'VariableNames',{'composition','n_red', ...
    'n_green','n_uncolor','total_effective_area','accessible_radius', ...
    'arena_radius','target_effective_packing_fraction', ...
    'nominal_mechanical_packing_fraction'});
geometryTable.composition_id = repmat(sourceCompositionID,nCompositions,1);
geometryTable.series = sweepSeries;
geometryTable.requested_red_within_RG = requestedRedWithinRG;
geometryTable.requested_uncolored_fraction = requestedUncolored;
geometryTable.actual_red_fraction = compositionCounts(:,1)/nParticles;
geometryTable.actual_green_fraction = compositionCounts(:,2)/nParticles;
geometryTable.actual_uncolored_fraction = compositionCounts(:,3)/nParticles;
geometryTable.actual_red_within_RG = compositionCounts(:,1)./ ...
    (compositionCounts(:,1)+compositionCounts(:,2));
writetable(geometryTable,fullfile(outputDir,'composition_arena_geometry.csv'));
if isempty(correlationSettings.maxDistance)
    % Same physical distance range for every composition, despite different arenas.
    correlationSettings.maxDistance = min(accessibleRadiusByComposition);
end
validateattributes(correlationSettings.lagTimes,{'numeric'}, ...
    {'vector','positive','finite','nonempty'});
validateattributes(correlationSettings.startStrideSavedFrames,{'numeric'}, ...
    {'scalar','integer','positive'});
validateattributes(correlationSettings.binWidth,{'numeric'}, ...
    {'scalar','positive','finite'});
validateattributes(correlationSettings.maxDistance,{'numeric'}, ...
    {'scalar','positive','finite'});
validateattributes(correlationSettings.minNetDisplacement,{'numeric'}, ...
    {'scalar','nonnegative','finite'});
validateattributes(correlationSettings.minPairsPerBin,{'numeric'}, ...
    {'scalar','integer','positive'});
validateattributes(correlationSettings.minWindowsPerBin,{'numeric'}, ...
    {'scalar','integer','positive'});
validateattributes(correlationSettings.minBinsForXi,{'numeric'}, ...
    {'scalar','integer','>=',2});
nCompositions = size(compositionFractions,1);
nSaved = floor(maxSteps/saveEvery)+1;
nRuns = nCompositions*nReplicates;
nMetricRows = nRuns*nSaved;
nMigrationRows = nRuns*numel(migrationLagTimes);

params = struct;
params.nParticles = nParticles;
params.particleRadius = particleRadius;
% Geometry is assigned separately for every composition in runParams.
params.packingFraction = packingFraction;
params.effectiveDiameterByType = effectiveDiameterByType;
params.effectiveRadiusByType = effectiveRadiusByType;
params.D_rep_by_type = D_rep_by_type;
params.D_att_by_type = D_att_by_type;
params.r0_by_type = r0_by_type;
params.morseCut_by_type = morseCut_by_type;
params.morseWidth = morseWidth;
params.maxPairForce = maxPairForce;
params.gammaContact = gammaContact;
params.contactRadius = contactRadius;
params.v0 = v0;
params.tauSpeed = tauSpeed;
params.tauActive = tauActive;
params.maxSpeed = maxSpeed;
params.effectiveRotationalDiffusion = effectiveRotationalDiffusion;
params.ouCorrelationTime = ouCorrelationTime;
params.alignmentStrengthByType = alignmentStrengthByType;
params.alignmentRadiusByType = alignmentRadiusByType;
params.dt = dt;
params.maxSteps = maxSteps;
params.saveEvery = saveEvery;
params.wallStiffness = wallStiffness;
params.wallCorrectionThreshold = wallCorrectionThreshold;
params.wallCorrectionStep = wallCorrectionStep;
params.initialMinSpacing = initialMinSpacing;

%% ============================= BUFFERS ================================
metricComposition = strings(nMetricRows,1);
metricReplicate = zeros(nMetricRows,1);
metricTime = zeros(nMetricRows,1);
metricPolarization = nan(nMetricRows,1);
metricRotation = nan(nMetricRows,1);
metricSignedRotation = nan(nMetricRows,1);
metricMeanSpeed = nan(nMetricRows,1);
metricLargestCluster = nan(nMetricRows,1);
metricVelocityCorrelation = nan(nMetricRows,1);
metricSameColorContact = nan(nMetricRows,1);
metricMeanRadius = nan(nMetricRows,1);

summaryComposition = strings(nRuns,1);
summaryReplicate = zeros(nRuns,1);
summaryPolarization = nan(nRuns,1);
summaryRotation = nan(nRuns,1);
summaryMeanSpeed = nan(nRuns,1);
summaryLargestCluster = nan(nRuns,1);
summaryVelocityCorrelation = nan(nRuns,1);
summarySameColorContact = nan(nRuns,1);
summaryMeanRadius = nan(nRuns,1);

% Long-interval migration analysis. This separates net migration from
% mechanically induced path length and short-time back-and-forth motion.
migrationComposition = strings(nMigrationRows,1);
migrationReplicate = zeros(nMigrationRows,1);
migrationRequestedLag = nan(nMigrationRows,1);
migrationActualLag = nan(nMigrationRows,1);
migrationLagFrames = nan(nMigrationRows,1);
migrationMeanNetSpeedAll = nan(nMigrationRows,1);
migrationMeanPathSpeedAll = nan(nMigrationRows,1);
migrationMeanPersistenceAll = nan(nMigrationRows,1);
migrationMSDAll = nan(nMigrationRows,1);
migrationCOMNetSpeedAll = nan(nMigrationRows,1);
migrationInternalRearrangementAll = nan(nMigrationRows,1);
migrationMeanNetSpeedLate = nan(nMigrationRows,1);
migrationMeanPathSpeedLate = nan(nMigrationRows,1);
migrationMeanPersistenceLate = nan(nMigrationRows,1);
migrationMSDLate = nan(nMigrationRows,1);
migrationCOMNetSpeedLate = nan(nMigrationRows,1);
migrationInternalRearrangementLate = nan(nMigrationRows,1);

correlationCurveParts = cell(nRuns,1);
correlationXiParts = cell(nRuns,1);
representative = cell(nCompositions,1);
metricRow = 0;
runRow = 0;
migrationRow = 0;

%% ============================ SIMULATE ================================
for c = 1:nCompositions
    if showProgress
        fprintf('\nc%02d | [Red Green Uncolored] = [%.2f %.2f %.2f] | packing = %.3f | wall radius = %.3f\n', ...
            sourceCompositionID,compositionFractions(c,:),packingFraction,accessibleRadiusByComposition(c));
    end

    for rep = 1:nReplicates
        runRow = runRow+1;
        seed = 150345*sourceCompositionID+rep;
        cellType = assign_types_exact(nParticles,compositionFractions(c,:),seed);
        runParams = params;
        runParams.compositionID = sourceCompositionID;
        runParams.seed = seed;
        runParams.velocityLagSteps = arrowSettings.velocityLagSteps;
        runParams.accessibleRadius = accessibleRadiusByComposition(c);
        runParams.arenaRadius = arenaRadiusByComposition(c);
        result = simulate_population(cellType,seed,runParams);

        % Save the raw trajectory before running summary analyses.
        trajectoryName = sprintf('trajectories_c%02d_rep%02d.mat',sourceCompositionID,rep);
        save(fullfile(outputDir,trajectoryName), ...
            'result','runParams','correlationSettings','arrowSettings');
        [correlationCurveParts{runRow},correlationXiParts{runRow}] = ...
            analyze_displacement_correlation(result.posHistory,result.time, ...
            correlationSettings,compositionNames(c),rep);
        if arrowSettings.enabled
            save_velocity_snapshots(result,compositionNames(c),sourceCompositionID,rep, ...
                arrowSettings,outputDir);
        end

        migrationResult = analyze_long_interval_migration( ...
            result.posHistory,result.time,migrationLagTimes);
        migrationRows = migrationRow+(1:numel(migrationLagTimes));
        migrationRow = migrationRow+numel(migrationLagTimes);
        migrationComposition(migrationRows) = compositionNames(c);
        migrationReplicate(migrationRows) = rep;
        migrationRequestedLag(migrationRows) = migrationResult.requestedLag;
        migrationActualLag(migrationRows) = migrationResult.actualLag;
        migrationLagFrames(migrationRows) = migrationResult.lagFrames;
        migrationMeanNetSpeedAll(migrationRows) = migrationResult.meanNetSpeedAll;
        migrationMeanPathSpeedAll(migrationRows) = migrationResult.meanPathSpeedAll;
        migrationMeanPersistenceAll(migrationRows) = migrationResult.meanPersistenceAll;
        migrationMSDAll(migrationRows) = migrationResult.msdAll;
        migrationCOMNetSpeedAll(migrationRows) = migrationResult.comNetSpeedAll;
        migrationInternalRearrangementAll(migrationRows) = ...
            migrationResult.internalRearrangementAll;
        migrationMeanNetSpeedLate(migrationRows) = migrationResult.meanNetSpeedLate;
        migrationMeanPathSpeedLate(migrationRows) = migrationResult.meanPathSpeedLate;
        migrationMeanPersistenceLate(migrationRows) = migrationResult.meanPersistenceLate;
        migrationMSDLate(migrationRows) = migrationResult.msdLate;
        migrationCOMNetSpeedLate(migrationRows) = migrationResult.comNetSpeedLate;
        migrationInternalRearrangementLate(migrationRows) = ...
            migrationResult.internalRearrangementLate;

        rows = metricRow+(1:nSaved);
        metricRow = metricRow+nSaved;
        metricComposition(rows) = compositionNames(c);
        metricReplicate(rows) = rep;
        metricTime(rows) = result.time;
        metricPolarization(rows) = result.polarization;
        metricRotation(rows) = result.rotation;
        metricSignedRotation(rows) = result.signedRotation;
        metricMeanSpeed(rows) = result.meanSpeed;
        metricLargestCluster(rows) = result.largestCluster;
        metricVelocityCorrelation(rows) = result.velocityCorrelation;
        metricSameColorContact(rows) = result.sameColorContact;
        metricMeanRadius(rows) = result.meanRadius;

        late = result.time>=0.5*result.time(end);
        summaryComposition(runRow) = compositionNames(c);
        summaryReplicate(runRow) = rep;
        summaryPolarization(runRow) = mean(result.polarization(late),'omitnan');
        summaryRotation(runRow) = mean(result.rotation(late),'omitnan');
        summaryMeanSpeed(runRow) = mean(result.meanSpeed(late),'omitnan');
        summaryLargestCluster(runRow) = mean(result.largestCluster(late),'omitnan');
        summaryVelocityCorrelation(runRow) = ...
            mean(result.velocityCorrelation(late),'omitnan');
        summarySameColorContact(runRow) = ...
            mean(result.sameColorContact(late),'omitnan');
        summaryMeanRadius(runRow) = mean(result.meanRadius(late),'omitnan');

        if rep==1
            representative{c} = result;
        end
        if showProgress
            fprintf('  replicate %d/%d | late P=%.3f | rotation=%.3f | cluster=%.3f\n', ...
                rep,nReplicates,summaryPolarization(runRow), ...
                summaryRotation(runRow),summaryLargestCluster(runRow));
        end
    end
end

metricTable = table(metricComposition,metricReplicate,metricTime, ...
    metricPolarization,metricRotation,metricSignedRotation,metricMeanSpeed, ...
    metricLargestCluster,metricVelocityCorrelation,metricSameColorContact, ...
    metricMeanRadius,'VariableNames',{'composition','replicate','time', ...
    'polarization','absolute_rotation','signed_rotation','mean_speed', ...
    'largest_cluster_fraction','neighbor_velocity_correlation', ...
    'same_color_contact_fraction','mean_normalized_radius'});

summaryTable = table(summaryComposition,summaryReplicate,summaryPolarization, ...
    summaryRotation,summaryMeanSpeed,summaryLargestCluster, ...
    summaryVelocityCorrelation,summarySameColorContact,summaryMeanRadius, ...
    'VariableNames',{'composition','replicate','late_polarization', ...
    'late_absolute_rotation','late_mean_speed','late_largest_cluster_fraction', ...
    'late_neighbor_velocity_correlation','late_same_color_contact_fraction', ...
    'late_mean_normalized_radius'});

longIntervalMigrationTable = table(migrationComposition,migrationReplicate, ...
    migrationRequestedLag,migrationActualLag,migrationLagFrames, ...
    migrationMeanNetSpeedAll,migrationMeanPathSpeedAll, ...
    migrationMeanPersistenceAll,migrationMSDAll,migrationCOMNetSpeedAll, ...
    migrationInternalRearrangementAll,migrationMeanNetSpeedLate, ...
    migrationMeanPathSpeedLate,migrationMeanPersistenceLate,migrationMSDLate, ...
    migrationCOMNetSpeedLate,migrationInternalRearrangementLate, ...
    'VariableNames',{'composition','replicate','requested_lag_time', ...
    'actual_lag_time','lag_saved_frames','mean_net_speed_all', ...
    'mean_path_speed_all','mean_persistence_ratio_all','msd_all', ...
    'com_net_speed_all','internal_rearrangement_speed_all', ...
    'mean_net_speed_late','mean_path_speed_late', ...
    'mean_persistence_ratio_late','msd_late','com_net_speed_late', ...
    'internal_rearrangement_speed_late'});

writetable(metricTable,fullfile(outputDir,'collective_metrics_timecourse.csv'));
writetable(summaryTable,fullfile(outputDir,'collective_metrics_late_summary.csv'));
writetable(longIntervalMigrationTable, ...
    fullfile(outputDir,'long_interval_migration_by_lag.csv'));

displacementCorrelationCurves = vertcat(correlationCurveParts{:});
displacementCorrelationXi = vertcat(correlationXiParts{:});
writetable(displacementCorrelationCurves, ...
    fullfile(outputDir,'displacement_correlation_curves.csv'));
writetable(displacementCorrelationXi, ...
    fullfile(outputDir,'displacement_correlation_length_by_lag.csv'));
sweepScatterTable = build_sweep_scatter_table( ...
    displacementCorrelationXi,summaryTable,geometryTable);
writetable(sweepScatterTable,fullfile(outputDir,'speed_xi_scatter_per_run.csv'));
plot_sweep_scatter(sweepScatterTable,correlationSettings,outputDir);
if makeLegacyPlots
    plot_displacement_correlation(displacementCorrelationCurves, ...
        displacementCorrelationXi,compositionNames,correlationSettings,outputDir);
end

%% ========================== TIME-COURSE PLOTS =========================
if makeLegacyPlots
metricNames = {'polarization','absolute_rotation','mean_speed', ...
    'largest_cluster_fraction','neighbor_velocity_correlation', ...
    'mean_normalized_radius'};
metricLabels = {'Polarization','Absolute rotation','Mean speed', ...
    'Largest cluster fraction','Neighbor velocity correlation', ...
    'Mean normalized radius'};
plotColors = lines(nCompositions);

figTime = figure('Color','w','Position',[40 40 1350 780]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for m = 1:numel(metricNames)
    nexttile; hold on;
    for c = 1:nCompositions
        sub = metricTable(metricTable.composition==compositionNames(c),:);
        times = unique(sub.time);
        mu = nan(size(times));
        se = nan(size(times));
        for k = 1:numel(times)
            values = sub.(metricNames{m})(sub.time==times(k));
            values = values(isfinite(values));
            if ~isempty(values)
                mu(k) = mean(values);
                se(k) = std(values)/sqrt(numel(values));
            end
        end
        fill([times;flipud(times)],[mu-se;flipud(mu+se)],plotColors(c,:), ...
            'FaceAlpha',0.10,'EdgeColor','none','HandleVisibility','off');
        plot(times,mu,'LineWidth',1.5,'Color',plotColors(c,:), ...
            'DisplayName',compositionNames(c));
    end
    xlabel('Time'); ylabel(metricLabels{m}); box off;
    if m==1, legend('Location','eastoutside'); end
end
title(tl,sprintf('Circular population dynamics | N=%d | Morse-effective packing fraction=%.2f', ...
    nParticles,packingFraction));
safe_export(figTime,fullfile(outputDir,'collective_metrics_timecourse.png'));

%% ========================== SUMMARY PLOTS =============================
figSummary = figure('Color','w','Position',[60 60 1350 780]);
tl2 = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
summaryNames = {'late_polarization','late_absolute_rotation','late_mean_speed', ...
    'late_largest_cluster_fraction','late_neighbor_velocity_correlation', ...
    'late_mean_normalized_radius'};
for m = 1:numel(summaryNames)
    nexttile; hold on;
    mu = nan(nCompositions,1); se = mu;
    for c = 1:nCompositions
        y = summaryTable.(summaryNames{m})( ...
            summaryTable.composition==compositionNames(c));
        y = y(isfinite(y));
        if ~isempty(y)
            mu(c)=mean(y); se(c)=std(y)/sqrt(numel(y));
            xj = c+linspace(-0.08,0.08,numel(y))';
            scatter(xj,y,28,plotColors(c,:),'filled');
        end
    end
    bar(1:nCompositions,mu,0.72,'FaceColor',[0.80 0.80 0.80], ...
        'EdgeColor','none','FaceAlpha',0.45);
    errorbar(1:nCompositions,mu,se,'k.','LineWidth',1.2);
    xticks(1:nCompositions); xticklabels(compositionNames); xtickangle(35);
    ylabel(metricLabels{m}); box off;
end
title(tl2,'Late-time mean (second half of each simulation)');
safe_export(figSummary,fullfile(outputDir,'collective_metrics_summary.png'));

%% ================= LONG-INTERVAL MIGRATION PLOTS =====================
% Late-half values are emphasized here so that initial aggregation does not
% dominate the interpretation of sustained migration.
longMetricNames = {'mean_net_speed_late','mean_path_speed_late', ...
    'mean_persistence_ratio_late','msd_late','com_net_speed_late', ...
    'internal_rearrangement_speed_late'};
longMetricLabels = {'Net speed','Path speed','Persistence ratio','MSD', ...
    'COM net speed','Internal rearrangement speed'};

figLong = figure('Color','w','Position',[70 70 1350 780]);
tlLong = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for m = 1:numel(longMetricNames)
    nexttile; hold on;
    for c = 1:nCompositions
        sub = longIntervalMigrationTable( ...
            longIntervalMigrationTable.composition==compositionNames(c),:);
        lagValues = unique(sub.actual_lag_time);
        mu = nan(size(lagValues));
        se = nan(size(lagValues));
        for k = 1:numel(lagValues)
            values = sub.(longMetricNames{m})( ...
                sub.actual_lag_time==lagValues(k));
            values = values(isfinite(values));
            if ~isempty(values)
                mu(k) = mean(values);
                se(k) = std(values)/sqrt(numel(values));
            end
        end
        errorbar(lagValues,mu,se,'-o','LineWidth',1.3, ...
            'MarkerSize',4,'Color',plotColors(c,:), ...
            'DisplayName',compositionNames(c));
    end
    xlabel('Lag time'); ylabel(longMetricLabels{m}); box off;
    if m==1, legend('Location','eastoutside'); end
end
title(tlLong,'Long-interval migration metrics (second half of simulation)');
safe_export(figLong,fullfile(outputDir,'long_interval_migration_by_lag.png'));

%% ===================== REPRESENTATIVE TRAJECTORIES ===================
figTraj = figure('Color','w','Position',[40 40 1350 900]);
nCols = 3; nRows = ceil(nCompositions/nCols);
tl3 = tiledlayout(nRows,nCols,'TileSpacing','compact','Padding','compact');
ang = linspace(0,2*pi,400);
for c = 1:nCompositions
    nexttile; hold on;
    r = representative{c};
    arenaRadius = r.arenaRadius;
    firstID = max(1,size(r.posHistory,1)-80);
    for i = 1:nParticles
        col = typeColor(r.cellType(i),:);
        xy = squeeze(r.posHistory(firstID:end,i,:));
        trailColor = 0.55*col+0.45*[1 1 1];
        plot(xy(:,1),xy(:,2),'-','Color',trailColor,'LineWidth',0.7);
        plot(xy(end,1),xy(end,2),'o','MarkerSize',4, ...
            'MarkerFaceColor',col,'MarkerEdgeColor','none');
    end
    plot(arenaRadius*cos(ang),arenaRadius*sin(ang),'k-','LineWidth',1.2);
    axis equal; xlim(1.05*arenaRadius*[-1 1]); ylim(1.05*arenaRadius*[-1 1]);
    axis off; title(compositionNames(c));
end
title(tl3,'Representative trajectories during the final saved window');
safe_export(figTraj,fullfile(outputDir,'representative_collective_trajectories.png'));

end % makeLegacyPlots

if makeVideos
    for c = 1:nCompositions
        make_population_video(representative{c},typeColor,representative{c}.arenaRadius, ...
            compositionNames(c),videoFrameStride,outputDir);
    end
end

parameterTable = table(typeName',D_rep_by_type,D_att_by_type,r0_by_type, ...
    morseCut_by_type,alignmentStrengthByType,alignmentRadiusByType, ...
    equilibriumDiameterByType,effectiveDiameterByType,effectiveRadiusByType, ...
    equilibriumInsideCutoff, ...
    'VariableNames',{'type','D_rep','D_att','r0','morse_cutoff', ...
    'alignment_strength','alignment_radius','morse_zero_force_distance', ...
    'effective_diameter','effective_radius','equilibrium_inside_cutoff'});
writetable(parameterTable,fullfile(outputDir,'particle_type_parameters.csv'));
save(fullfile(outputDir,'circular_collective_results.mat'),'metricTable', ...
    'summaryTable','longIntervalMigrationTable','migrationLagTimes', ...
    'displacementCorrelationCurves','displacementCorrelationXi', ...
    'correlationSettings','parameterTable','compositionNames','compositionFractions', ...
    'representative','params','geometryTable','sweepScatterTable', ...
    'sourceCompositionID','pRedWithinRGList','uncoloredFractionList','effectiveDiameterByType', ...
    'effectiveRadiusByType','typeName','typeColor','arrowSettings');

fprintf('\nCompleted %d simulations. Results saved in:\n%s\n',nRuns,outputDir);

%% =========================== LOCAL FUNCTIONS =========================
function cellType = assign_types_exact(n,fractions,seed)
    stream = RandStream('mt19937ar','Seed',seed+7919);
    raw = n*fractions(:);
    counts = floor(raw);
    remainder = n-sum(counts);
    [~,order] = sort(raw-counts,'descend');
    counts(order(1:remainder)) = counts(order(1:remainder))+1;
    cellType = repelem((1:3)',counts);
    cellType = cellType(randperm(stream,n));
end

function result = simulate_population(cellType,seed,p)
    rng(seed,'twister');
    n = numel(cellType);
    pos = initialize_positions(n,p.accessibleRadius,p.initialMinSpacing);

    % Every particle receives an independent uniform initial heading.
    theta = 2*pi*rand(n,1);
    vel = p.v0*[cos(theta),sin(theta)];

    sigmaOmega = sqrt(p.effectiveRotationalDiffusion/p.ouCorrelationTime);
    omega = sigmaOmega*randn(n,1);
    rhoOU = exp(-p.dt/p.ouCorrelationTime);
    innovationStd = sigmaOmega*sqrt(1-rhoOU^2);

    nSaved = floor(p.maxSteps/p.saveEvery)+1;
    time = (0:nSaved-1)'*(p.saveEvery*p.dt);
    posHistory = nan(nSaved,n,2);
    velHistory = nan(nSaved,n,2);
    displacementVelHistory = nan(nSaved,n,2);
    velocityLagSteps = p.velocityLagSteps;
    velocityLagTime = velocityLagSteps*p.dt;
    % Ring buffer retains exact integration-step positions even when the lag
    % is not divisible by saveEvery (50 steps versus saving every 20 steps).
    positionBuffer = nan(velocityLagSteps+1,n,2);
    positionBuffer(1,:,:) = reshape(pos,1,n,2);
    polarization = nan(nSaved,1);
    rotation = nan(nSaved,1);
    signedRotation = nan(nSaved,1);
    meanSpeed = nan(nSaved,1);
    largestCluster = nan(nSaved,1);
    velocityCorrelation = nan(nSaved,1);
    sameColorContact = nan(nSaved,1);
    meanRadius = nan(nSaved,1);

    saveID = 1;
    posHistory(saveID,:,:) = reshape(pos,1,n,2);
    velHistory(saveID,:,:) = reshape(vel,1,n,2);
    [polarization(saveID),rotation(saveID),signedRotation(saveID), ...
        meanSpeed(saveID),largestCluster(saveID), ...
        velocityCorrelation(saveID),sameColorContact(saveID), ...
        meanRadius(saveID)] = population_metrics(pos,vel,cellType,p);

    for step = 1:p.maxSteps
        omega = rhoOU*omega+innovationStd*randn(n,1);

        % Keep polarity independent from the mechanically realized velocity.
        % In particular, do not overwrite theta with atan2(vel), because that
        % would create hidden velocity-mediated alignment inside cohesive packs.
        alignTorque = alignment_torque(pos,theta,cellType,p);
        theta = theta+(omega+alignTorque)*p.dt;

        % Vector active force with an independent polarity.  For an isolated
        % particle, this term relaxes vel toward v0*polarity and therefore
        % maintains the free-cell steady speed at v0 without enslaving theta
        % to the mechanically realized velocity.
        polarity = [cos(theta),sin(theta)];
        activeAcceleration = (p.v0*polarity-vel)/p.tauActive;
        pairAcceleration = pair_acceleration(pos,vel,cellType,p);
        wallAcceleration = soft_wall_acceleration(pos,p);
        totalAcceleration = activeAcceleration+pairAcceleration+wallAcceleration;

        vel = vel+p.dt*totalAcceleration;
        vel = cap_rows(vel,p.maxSpeed);
        pos = pos+p.dt*vel;
        pos = mild_wall_position_correction(pos,p);
        currentSlot = mod(step,velocityLagSteps+1)+1;
        positionBuffer(currentSlot,:,:) = reshape(pos,1,n,2);

        if mod(step,p.saveEvery)==0
            saveID = saveID+1;
            posHistory(saveID,:,:) = reshape(pos,1,n,2);
            velHistory(saveID,:,:) = reshape(vel,1,n,2);
            if step>=velocityLagSteps
                startSlot = mod(step-velocityLagSteps,velocityLagSteps+1)+1;
                oldPos = reshape(positionBuffer(startSlot,:,:),n,2);
                displacementVelHistory(saveID,:,:) = ...
                    reshape((pos-oldPos)/velocityLagTime,1,n,2);
            end
            [polarization(saveID),rotation(saveID),signedRotation(saveID), ...
                meanSpeed(saveID),largestCluster(saveID), ...
                velocityCorrelation(saveID),sameColorContact(saveID), ...
                meanRadius(saveID)] = population_metrics(pos,vel,cellType,p);
        end
    end

    result = struct('time',time,'posHistory',posHistory,'velHistory',velHistory, ...
        'displacementVelHistory',displacementVelHistory, ...
        'velocityLagSteps',velocityLagSteps,'velocityLagTime',velocityLagTime, ...
        'cellType',cellType, ...
        'accessibleRadius',p.accessibleRadius,'arenaRadius',p.arenaRadius, ...
        'polarization',polarization,'rotation',rotation, ...
        'signedRotation',signedRotation,'meanSpeed',meanSpeed, ...
        'largestCluster',largestCluster, ...
        'velocityCorrelation',velocityCorrelation, ...
        'sameColorContact',sameColorContact,'meanRadius',meanRadius);
end

function pos = initialize_positions(n,accessibleRadius,minSpacing)
    pos = nan(n,2);
    maxAttempts = 2e6;
    attempts = 0;
    placed = 0;
    while placed<n && attempts<maxAttempts
        attempts = attempts+1;
        radius = accessibleRadius*sqrt(rand);
        angle = 2*pi*rand;
        candidate = radius*[cos(angle),sin(angle)];
        if placed==0 || all(vecnorm(pos(1:placed,:)-candidate,2,2)>=minSpacing)
            placed = placed+1;
            pos(placed,:) = candidate;
        end
    end
    if placed<n
        error(['Could place only %d/%d particles. Reduce packingFraction ', ...
            'or initialMinSpacing.'],placed,n);
    end
end

function torque = alignment_torque(pos,theta,cellType,p)
    n = size(pos,1);
    if all(p.alignmentStrengthByType==0)
        torque = zeros(n,1);
        return;
    end
    dx = pos(:,1)-pos(:,1)';
    dy = pos(:,2)-pos(:,2)';
    distance = hypot(dx,dy);
    receiverRadius = p.alignmentRadiusByType(cellType);
    neighbors = distance<receiverRadius & distance>0;
    angleDifference = theta'-theta;
    neighborCount = sum(neighbors,2);
    meanSine = sum(neighbors.*sin(angleDifference),2)./max(neighborCount,1);
    torque = p.alignmentStrengthByType(cellType).*meanSine;
end

function acc = pair_acceleration(pos,vel,cellType,p)
    n = size(pos,1);
    dx = pos(:,1)-pos(:,1)';
    dy = pos(:,2)-pos(:,2)';
    distance = hypot(dx,dy);
    distance(1:n+1:end) = Inf;

    % Build explicit N-by-N pair-parameter matrices. Directly indexing a
    % column parameter vector with row/column type arrays can preserve the
    % parameter vector's shape in MATLAB and incorrectly return N-by-1.
    repByCell = p.D_rep_by_type(cellType(:));
    attByCell = p.D_att_by_type(cellType(:));
    r0ByCell = p.r0_by_type(cellType(:));
    cutoffByCell = p.morseCut_by_type(cellType(:));

    repulsion = sqrt(repByCell*repByCell');
    attraction = sqrt(attByCell*attByCell');
    r0 = 0.5*(r0ByCell+r0ByCell');
    cutoff = 0.5*(cutoffByCell+cutoffByCell');

    active = distance<cutoff;
    z = zeros(n);
    z(active) = exp(-p.morseWidth*(distance(active)-r0(active)));
    force = 2*p.morseWidth*(repulsion.*z.^2-attraction.*z);

    taperRegion = active & distance>r0;
    phase = zeros(n);
    phase(taperRegion) = (distance(taperRegion)-r0(taperRegion))./ ...
        max(cutoff(taperRegion)-r0(taperRegion),eps);
    taper = ones(n);
    taper(taperRegion) = 0.5*(1+cos(pi*min(max(phase(taperRegion),0),1)));
    force = force.*taper;
    force(~active) = 0;
    force = max(-p.maxPairForce,min(p.maxPairForce,force));

    invDistance = zeros(n);
    finitePair = isfinite(distance) & distance>1e-12;
    invDistance(finitePair) = 1./distance(finitePair);
    acc = [sum(force.*dx.*invDistance,2),sum(force.*dy.*invDistance,2)];

    contact = distance<p.contactRadius;
    weight = zeros(n);
    overlap = contact & distance<=2*p.particleRadius;
    shell = contact & distance>2*p.particleRadius;
    weight(overlap) = 1;
    weight(shell) = (p.contactRadius-distance(shell))/ ...
        max(p.contactRadius-2*p.particleRadius,eps);
    dvx = vel(:,1)-vel(:,1)';
    dvy = vel(:,2)-vel(:,2)';
    acc = acc-p.gammaContact*[sum(weight.*dvx,2),sum(weight.*dvy,2)];
end

function acc = soft_wall_acceleration(pos,p)
    radius = vecnorm(pos,2,2);
    penetration = max(0,radius-p.accessibleRadius);
    normal = pos./max(radius,eps);
    acc = -p.wallStiffness*penetration.*normal;
end

function pos = mild_wall_position_correction(pos,p)
    % Keep penetration available for soft_wall_acceleration at the next step.
    % No projection onto the boundary and no velocity reflection/removal.
    radius = vecnorm(pos,2,2);
    outside = radius > p.accessibleRadius+p.wallCorrectionThreshold;
    if any(outside)
        inward = -pos(outside,:)./max(radius(outside),eps);
        pos(outside,:) = pos(outside,:)+p.wallCorrectionStep*inward;
    end
end

function [P,Rabs,Rsigned,meanV,largestCluster,velocityCorr, ...
        sameColorFraction,meanNormalizedRadius] = ...
        population_metrics(pos,vel,cellType,p)
    n = size(pos,1);
    speed = vecnorm(vel,2,2);
    unitVelocity = vel./max(speed,eps);
    P = norm(mean(unitVelocity,1));
    meanV = mean(speed);

    radius = vecnorm(pos,2,2);
    radialUnit = pos./max(radius,eps);
    tangentialProjection = radialUnit(:,1).*unitVelocity(:,2)- ...
        radialUnit(:,2).*unitVelocity(:,1);
    Rsigned = mean(tangentialProjection);
    Rabs = abs(Rsigned);
    meanNormalizedRadius = mean(radius/p.accessibleRadius);

    dx = pos(:,1)-pos(:,1)';
    dy = pos(:,2)-pos(:,2)';
    distance = hypot(dx,dy);
    contact = distance<=p.contactRadius;
    contact(1:n+1:end) = false;
    upperContact = triu(contact,1);

    G = graph(upperContact,'upper');
    bins = conncomp(G);
    clusterSizes = accumarray(bins(:),1);
    largestCluster = max(clusterSizes)/n;

    [ii,jj] = find(upperContact);
    if isempty(ii)
        velocityCorr = NaN;
        sameColorFraction = NaN;
    else
        pairDot = sum(unitVelocity(ii,:).*unitVelocity(jj,:),2);
        velocityCorr = mean(pairDot);
        sameColorFraction = mean(cellType(ii)==cellType(jj));
    end
end

function values = cap_rows(values,maxMagnitude)
    magnitude = vecnorm(values,2,2);
    scale = min(1,maxMagnitude./max(magnitude,eps));
    values = values.*scale;
end

function result = analyze_long_interval_migration(posHistory,time,requestedLags)
    % Calculates displacement-based migration metrics from saved positions.
    % Net speed suppresses back-and-forth motion; path speed retains it.
    nFrames = size(posHistory,1);
    nCells = size(posHistory,2);
    requestedLags = requestedLags(:);
    nLags = numel(requestedLags);

    if nFrames<2
        error('Long-interval analysis requires at least two saved frames.');
    end
    savedDt = median(diff(time));
    lateStart = find(time>=0.5*time(end),1,'first');

    fieldNames = {'requestedLag','actualLag','lagFrames', ...
        'meanNetSpeedAll','meanPathSpeedAll','meanPersistenceAll','msdAll', ...
        'comNetSpeedAll','internalRearrangementAll','meanNetSpeedLate', ...
        'meanPathSpeedLate','meanPersistenceLate','msdLate', ...
        'comNetSpeedLate','internalRearrangementLate'};
    for f = 1:numel(fieldNames)
        result.(fieldNames{f}) = nan(nLags,1);
    end
    result.requestedLag = requestedLags;

    centerHistory = mean(posHistory,2);
    relativeHistory = posHistory-centerHistory;

    for q = 1:nLags
        lagFrames = max(1,round(requestedLags(q)/savedDt));
        if lagFrames>=nFrames
            warning('Requested lag %.3g exceeds the available trajectory duration.', ...
                requestedLags(q));
            continue;
        end
        actualLag = time(1+lagFrames)-time(1);
        result.actualLag(q) = actualLag;
        result.lagFrames(q) = lagFrames;

        allStarts = (1:nFrames-lagFrames)';
        lateStarts = allStarts(allStarts>=lateStart & ...
            allStarts+lagFrames<=nFrames);

        allStats = migration_window_statistics(posHistory,centerHistory, ...
            relativeHistory,allStarts,lagFrames,actualLag,nCells);
        lateStats = migration_window_statistics(posHistory,centerHistory, ...
            relativeHistory,lateStarts,lagFrames,actualLag,nCells);

        result.meanNetSpeedAll(q) = allStats.meanNetSpeed;
        result.meanPathSpeedAll(q) = allStats.meanPathSpeed;
        result.meanPersistenceAll(q) = allStats.meanPersistence;
        result.msdAll(q) = allStats.msd;
        result.comNetSpeedAll(q) = allStats.comNetSpeed;
        result.internalRearrangementAll(q) = allStats.internalRearrangement;
        result.meanNetSpeedLate(q) = lateStats.meanNetSpeed;
        result.meanPathSpeedLate(q) = lateStats.meanPathSpeed;
        result.meanPersistenceLate(q) = lateStats.meanPersistence;
        result.msdLate(q) = lateStats.msd;
        result.comNetSpeedLate(q) = lateStats.comNetSpeed;
        result.internalRearrangementLate(q) = lateStats.internalRearrangement;
    end
end

function stats = migration_window_statistics(posHistory,centerHistory, ...
        relativeHistory,startFrames,lagFrames,actualLag,nCells)
    stats = struct('meanNetSpeed',NaN,'meanPathSpeed',NaN, ...
        'meanPersistence',NaN,'msd',NaN,'comNetSpeed',NaN, ...
        'internalRearrangement',NaN);
    if isempty(startFrames), return; end

    nWindows = numel(startFrames);
    netDistance = nan(nWindows,nCells);
    pathDistance = nan(nWindows,nCells);
    relativeDistance = nan(nWindows,nCells);
    comDistance = nan(nWindows,1);

    for w = 1:nWindows
        firstFrame = startFrames(w);
        lastFrame = firstFrame+lagFrames;
        displacement = squeeze(posHistory(lastFrame,:,:)- ...
            posHistory(firstFrame,:,:));
        netDistance(w,:) = vecnorm(displacement,2,2)';

        segment = posHistory(firstFrame:lastFrame,:,:);
        steps = diff(segment,1,1);
        stepLength = sqrt(sum(steps.^2,3));
        pathDistance(w,:) = sum(stepLength,1);

        relativeDisplacement = squeeze(relativeHistory(lastFrame,:,:)- ...
            relativeHistory(firstFrame,:,:));
        relativeDistance(w,:) = vecnorm(relativeDisplacement,2,2)';

        comDisplacement = squeeze(centerHistory(lastFrame,:,:)- ...
            centerHistory(firstFrame,:,:));
        comDistance(w) = norm(comDisplacement);
    end

    persistence = netDistance./max(pathDistance,eps);
    stats.meanNetSpeed = mean(netDistance(:),'omitnan')/actualLag;
    stats.meanPathSpeed = mean(pathDistance(:),'omitnan')/actualLag;
    stats.meanPersistence = mean(persistence(:),'omitnan');
    stats.msd = mean(netDistance(:).^2,'omitnan');
    stats.comNetSpeed = mean(comDistance,'omitnan')/actualLag;
    stats.internalRearrangement = mean(relativeDistance(:),'omitnan')/actualLag;
end


function [curveTable,xiTable] = analyze_displacement_correlation( ...
        posHistory,time,cfg,composition,replicate)
    % Pair distance is measured at the START of each displacement interval.
    % All unique pairs are eligible, not only pairs in physical contact.
    % Curves pool pair-window observations within each replicate. Replicates
    % retain separate curves and are equally weighted in composition plots.
    nFrames = size(posHistory,1);
    nCells = size(posHistory,2);
    savedDt = median(diff(time));
    edges = (0:cfg.binWidth:cfg.maxDistance)';
    if edges(end)<cfg.maxDistance, edges(end+1)=cfg.maxDistance; end
    centers = (edges(1:end-1)+edges(2:end))/2;
    nBins = numel(centers);
    [ii,jj] = find(triu(true(nCells),1));
    nLags = numel(cfg.lagTimes);
    curveParts = cell(2*nLags,1);
    xiParts = cell(2*nLags,1);
    periods = ["all","late"];
    row = 0;
    for q = 1:nLags
        lag = max(1,round(cfg.lagTimes(q)/savedDt));
        actualLag = lag*savedDt;
        starts = (1:cfg.startStrideSavedFrames:nFrames-lag)';
        sums = zeros(nBins,2);
        counts = zeros(nBins,2);
        windowCounts = zeros(nBins,2);
        validCellSum = zeros(1,2);
        nWindows = zeros(1,2);
        for w = 1:numel(starts)
            a = starts(w); b = a+lag;
            xy = reshape(posHistory(a,:,:),nCells,2);
            d = reshape(posHistory(b,:,:)-posHistory(a,:,:),nCells,2);
            mag = vecnorm(d,2,2);
            valid = all(isfinite(d),2) & all(isfinite(xy),2) & ...
                mag>cfg.minNetDisplacement;
            u = d./max(mag,eps);
            dist = vecnorm(xy(ii,:)-xy(jj,:),2,2);
            dots = sum(u(ii,:).*u(jj,:),2);
            bin = discretize(dist,edges);
            keep = valid(ii) & valid(jj) & isfinite(bin) & isfinite(dots);
            bins = bin(keep);
            vals = max(-1,min(1,dots(keep)));
            nc = accumarray(bins,ones(size(bins)),[nBins 1],@sum,0);
            sc = accumarray(bins,vals,[nBins 1],@sum,0);
            selected = 1;
            % The entire displacement interval must lie in the late half.
            if time(a)>=0.5*time(end), selected=[1 2]; end
            for p = selected
                sums(:,p)=sums(:,p)+sc;
                counts(:,p)=counts(:,p)+nc;
                windowCounts(:,p)=windowCounts(:,p)+(nc>0);
                validCellSum(p)=validCellSum(p)+sum(valid);
                nWindows(p)=nWindows(p)+1;
            end
        end
        for p = 1:2
            row=row+1;
            C = sums(:,p)./max(counts(:,p),1);
            supported = counts(:,p)>=cfg.minPairsPerBin & ...
                windowCounts(:,p)>=cfg.minWindowsPerBin;
            C(~supported)=NaN;
            [xi,lower,upper,status] = correlation_crossing( ...
                centers,C,cfg.minBinsForXi);
            if lag>=nFrames, status="lag_exceeds_duration"; end
            validFraction = validCellSum(p)/max(nCells*nWindows(p),1);
            if nWindows(p)==0, validFraction=NaN; end
            curveParts{row}=table(repmat(string(composition),nBins,1), ...
                repmat(replicate,nBins,1),repmat(periods(p),nBins,1), ...
                repmat(cfg.lagTimes(q),nBins,1),repmat(actualLag,nBins,1), ...
                repmat(lag,nBins,1),edges(1:end-1),edges(2:end),centers, ...
                C,counts(:,p),windowCounts(:,p),supported, ...
                'VariableNames',{'composition','replicate','period', ...
                'requested_lag_time','actual_lag_time','lag_saved_frames', ...
                'r_bin_left','r_bin_right','r','direction_correlation', ...
                'pair_window_count','contributing_windows','supported'});
            xiParts{row}=table(string(composition),replicate,periods(p), ...
                cfg.lagTimes(q),actualLag,lag,xi,lower,upper,status, ...
                nWindows(p),validFraction, ...
                'VariableNames',{'composition','replicate','period', ...
                'requested_lag_time','actual_lag_time','lag_saved_frames', ...
                'xi','xi_lower_bound','xi_upper_bound','xi_status', ...
                'n_windows','mean_valid_cell_fraction'});
        end
    end
    curveTable=vertcat(curveParts{:});
    xiTable=vertcat(xiParts{:});
end

function [xi,lower,upper,status] = correlation_crossing(r,C,minBins)
    % Bounds describe threshold censoring, NOT confidence intervals.
    % Never interpolate across an unsupported bin. Search only the first
    % contiguous block of supported bins; later blocks are not bridged.
    xi=NaN; lower=NaN; upper=NaN; status="insufficient_data";
    ids=find(isfinite(C));
    if isempty(ids), return; end
    first=ids(1);
    tail=find(~isfinite(C(first:end)),1,'first');
    if isempty(tail), last=numel(C); else, last=first+tail-2; end
    if last-first+1<minBins, return; end
    threshold=exp(-1);
    if C(first)<threshold
        lower=0; upper=r(first); status="left_censored"; return;
    end
    k=find(C(first:last)<=threshold,1,'first');
    if ~isempty(k)
        k=first+k-1;
        if k==first
            xi=r(k);
        else
            xi=r(k-1)+(threshold-C(k-1))*(r(k)-r(k-1))/(C(k)-C(k-1));
        end
        lower=xi; upper=xi; status="crossed";
    else
        lower=r(last); upper=Inf;
        if last<numel(C)
            status="gap_limited";
        else
            status="right_censored";
        end
    end
end

function plot_displacement_correlation(curves,xis,names,cfg,outputDir)
    colors=lines(numel(names));
    fig=figure('Color','w','Position',[80 80 1200 800]);
    tl=tiledlayout(ceil(numel(cfg.lagTimes)/2),2, ...
        'TileSpacing','compact','Padding','compact');
    for q=1:numel(cfg.lagTimes)
        nexttile; hold on;
        for c=1:numel(names)
            sub=curves(curves.composition==names(c) & curves.period=="late" & ...
                curves.requested_lag_time==cfg.lagTimes(q),:);
            r=unique(sub.r); mu=nan(size(r)); se=mu;
            for b=1:numel(r)
                y=sub.direction_correlation(sub.r==r(b));
                y=y(isfinite(y));
                if ~isempty(y), mu(b)=mean(y); end
                if numel(y)>1, se(b)=std(y)/sqrt(numel(y)); end
            end
            errorbar(r,mu,se,'-','Color',colors(c,:),'LineWidth',1.2, ...
                'DisplayName',names(c));
        end
        yline(exp(-1),'k--','1/e','HandleVisibility','off');
        yline(0,':','HandleVisibility','off');
        ylim([-1 1]); xlim([0 cfg.maxDistance]);
        xlabel('Start-of-interval pair distance (simulation units)');
        ylabel('Direction correlation');
        title(sprintf('Requested displacement lag = %g',cfg.lagTimes(q)));
        box off;
        if q==1, legend('Location','best','FontSize',8); end
    end
    title(tl,'Net-displacement correlation | late half | mean +/- SEM across replicates');
    safe_export(fig,fullfile(outputDir,'displacement_correlation_curves_late.png'));

    fig=figure('Color','w','Position',[90 90 1250 850]);
    tl=tiledlayout(ceil(numel(names)/3),3, ...
        'TileSpacing','compact','Padding','compact');
    for c=1:numel(names)
        nexttile; hold on;
        sub=xis(xis.composition==names(c) & xis.period=="late",:);
        reps=unique(sub.replicate);
        offsets=linspace(-0.10,0.10,max(2,numel(reps)));
        for q=1:numel(cfg.lagTimes)
            for j=1:numel(reps)
                v=sub(sub.requested_lag_time==cfg.lagTimes(q) & ...
                    sub.replicate==reps(j),:);
                if isempty(v), continue; end
                x=q+offsets(j);
                if v.xi_status=="crossed"
                    plot(x,v.xi,'o','Color',colors(c,:), ...
                        'MarkerFaceColor',colors(c,:));
                elseif v.xi_status=="right_censored" || v.xi_status=="gap_limited"
                    plot(x,v.xi_lower_bound,'^','Color',colors(c,:));
                elseif v.xi_status=="left_censored"
                    plot(x,v.xi_upper_bound,'v','Color',colors(c,:));
                end
            end
        end
        xticks(1:numel(cfg.lagTimes)); xticklabels(string(cfg.lagTimes));
        xlim([0.5 numel(cfg.lagTimes)+0.5]); ylim([0 cfg.maxDistance]);
        xlabel('Requested displacement lag'); ylabel('Xi (simulation length units)');
        title(names(c)); box off;
    end
    title(tl,{'Late-half xi per replicate: circles = measured crossing', ...
        'Up triangles = lower bounds; down triangles = upper bounds (not confidence intervals)'});
    safe_export(fig,fullfile(outputDir,'displacement_correlation_length_by_lag.png'));
end


function T = build_sweep_scatter_table(xis,summaryTable,geometryTable)
    % One row = one composition x replicate x displacement lag (late half).
    % Speed is the mean instantaneous speed of ALL particles in the late half.
    % It is not net displacement / lag; it is therefore repeated across lags.
    T=xis(xis.period=="late",:);
    T.mean_speed=nan(height(T),1);
    T.series=strings(height(T),1);
    fields={'requested_red_within_RG','requested_uncolored_fraction', ...
        'actual_red_fraction','actual_green_fraction','actual_uncolored_fraction', ...
        'actual_red_within_RG','n_red','n_green','n_uncolor', ...
        'accessible_radius','target_effective_packing_fraction'};
    for k=1:numel(fields), T.(fields{k})=nan(height(T),1); end
    for row=1:height(T)
        a=find(summaryTable.composition==T.composition(row) & ...
            summaryTable.replicate==T.replicate(row));
        g=find(geometryTable.composition==T.composition(row));
        if numel(a)~=1 || numel(g)~=1
            error('Nonunique or missing run/geometry match.');
        end
        T.mean_speed(row)=summaryTable.late_mean_speed(a);
        T.series(row)=geometryTable.series(g);
        for k=1:numel(fields)
            T.(fields{k})(row)=geometryTable.(fields{k})(g);
        end
    end
end

function plot_sweep_scatter(T,cfg,outputDir)
    series=unique(T.series,'stable');
    lags=cfg.lagTimes(:);
    nS=numel(series); nL=numel(lags);
    x=T.mean_speed(isfinite(T.mean_speed));
    if isempty(x), xmax=1; else, xmax=max(1e-6,max(x))*1.08; end
    fig=figure('Color','w','Position',[40 60 max(950,380*nL) 350*nS+120]);
    tl=tiledlayout(nS,nL,'TileSpacing','compact','Padding','compact');
    for s=1:nS
        for q=1:nL
            ax=nexttile; hold(ax,'on');
            sub=T(T.series==series(s) & T.requested_lag_time==lags(q),:);
            draw_sweep_points(sub,'mean_speed');
            xlim([0 xmax]); ylim([0 cfg.maxDistance*1.03]); caxis([0 1]);
            xlabel('Mean instantaneous speed (simulation units)');
            ylabel('Direction correlation length (simulation units)');
            title(sprintf('%s | displacement lag = %g',series(s),lags(q)));
            box off;
        end
    end
    colormap(fig,parula(256));
    cb=colorbar; cb.Layout.Tile='east';
    cb.Label.String='Actual Red / (Red + Green)';
    title(tl,{'Each point = one independent simulation, late half', ...
        'Filled circle: measured xi; open up/down triangles: lower/upper bounds'});
    safe_export(fig,fullfile(outputDir,'mean_speed_vs_correlation_length.png'));
    export_sweep_pdf(fig,fullfile(outputDir,'mean_speed_vs_correlation_length.pdf'));

    % Direct speed-composition plot: select one lag to avoid counting each run
    % repeatedly. Mean +/- SEM is over independent runs, not particles/frames.
    figSpeed=figure('Color','w','Position',[80 80 850 520]); hold on;
    colors=[0.00 0.45 0.70; 0.80 0.40 0.00; 0.35 0.35 0.35];
    for s=1:nS
        sub=T(T.series==series(s) & T.requested_lag_time==lags(1),:);
        ratios=unique(sub.requested_red_within_RG);
        mu=nan(size(ratios)); se=mu;
        color=colors(1+mod(s-1,size(colors,1)),:);
        for j=1:numel(ratios)
            rows=sub.requested_red_within_RG==ratios(j);
            y=sub.mean_speed(rows); y=y(isfinite(y));
            scatter(sub.actual_red_within_RG(rows),sub.mean_speed(rows), ...
                18,color,'filled','MarkerFaceAlpha',0.25,'HandleVisibility','off');
            if ~isempty(y), mu(j)=mean(y); end
            if numel(y)>1, se(j)=std(y)/sqrt(numel(y)); end
        end
        errorbar(ratios,mu,se,'-o','Color',color,'LineWidth',1.3, ...
            'DisplayName',series(s));
    end
    xlabel('Requested Red / (Red + Green)');
    ylabel('Mean instantaneous speed (simulation units)'); xlim([-0.03 1.03]);
    title('Late-half mean speed | mean +/- SEM over independent runs');
    legend('Location','best'); box off;
    safe_export(figSpeed,fullfile(outputDir,'mean_speed_vs_red_fraction.png'));
    export_sweep_pdf(figSpeed,fullfile(outputDir,'mean_speed_vs_red_fraction.pdf'));

    figXi=figure('Color','w','Position',[50 80 max(950,380*nL) 350*nS+120]);
    tl=tiledlayout(nS,nL,'TileSpacing','compact','Padding','compact');
    for s=1:nS
        for q=1:nL
            nexttile; hold on;
            sub=T(T.series==series(s) & T.requested_lag_time==lags(q),:);
            draw_sweep_points(sub,'actual_red_within_RG');
            xlim([-0.03 1.03]); ylim([0 cfg.maxDistance*1.03]); caxis([0 1]);
            xlabel('Actual Red / (Red + Green)'); ylabel('Direction correlation length');
            title(sprintf('%s | lag = %g',series(s),lags(q))); box off;
        end
    end
    colormap(figXi,parula(256));
    cb=colorbar; cb.Layout.Tile='east'; cb.Label.String='Actual Red / (Red + Green)';
    title(tl,'Late-half xi per run | triangles denote bounds, not exact xi');
    safe_export(figXi,fullfile(outputDir,'correlation_length_vs_red_fraction.png'));
    export_sweep_pdf(figXi,fullfile(outputDir,'correlation_length_vs_red_fraction.pdf'));
end

function draw_sweep_points(T,xfield)
    valid=isfinite(T.(xfield));
    hit=valid & T.xi_status=="crossed" & isfinite(T.xi);
    lo=valid & (T.xi_status=="right_censored" | T.xi_status=="gap_limited") & ...
        isfinite(T.xi_lower_bound);
    hi=valid & T.xi_status=="left_censored" & isfinite(T.xi_upper_bound);
    scatter(T.(xfield)(hit),T.xi(hit),32,T.actual_red_within_RG(hit), ...
        'o','filled','MarkerEdgeColor',[0 0 0],'LineWidth',0.3);
    scatter(T.(xfield)(lo),T.xi_lower_bound(lo),45, ...
        T.actual_red_within_RG(lo),'^','LineWidth',1.1);
    scatter(T.(xfield)(hi),T.xi_upper_bound(hi),45, ...
        T.actual_red_within_RG(hi),'v','LineWidth',1.1);
    missing=sum(~hit & ~lo & ~hi);
    if missing>0
        text(0.03,0.96,sprintf('%d runs without estimable xi',missing), ...
            'Units','normalized','VerticalAlignment','top','FontSize',8);
    end
end

function export_sweep_pdf(fig,path)
    try
        exportgraphics(fig,path,'ContentType','vector');
    catch
        set(fig,'PaperPositionMode','auto');
        print(fig,path,'-dpdf','-bestfit');
    end
end

function make_population_video(result,typeColor,arenaRadius,name,frameStride,outputDir)
    safeName = regexprep(char(name),'[^a-zA-Z0-9]','_');
    videoPath = fullfile(outputDir,['population_' safeName '.mp4']);
    writer = VideoWriter(videoPath,'MPEG-4');
    writer.FrameRate = 20;
    open(writer);
    fig = figure('Color','w','Position',[100 100 650 650]);
    cleaner = onCleanup(@() close_video_objects(writer,fig));
    angle = linspace(0,2*pi,400);
    for k = 1:frameStride:size(result.posHistory,1)
        clf(fig); hold on;
        pos = squeeze(result.posHistory(k,:,:));
        for type = 1:3
            ids = result.cellType==type;
            scatter(pos(ids,1),pos(ids,2),34,typeColor(type,:),'filled');
        end
        plot(arenaRadius*cos(angle),arenaRadius*sin(angle),'k-','LineWidth',1.3);
        axis equal; xlim(1.05*arenaRadius*[-1 1]); ylim(1.05*arenaRadius*[-1 1]);
        box on; title(sprintf('%s | t = %.2f',name,result.time(k)));
        drawnow;
        writeVideo(writer,getframe(fig));
    end
    close(writer); close(fig); clear cleaner;
end

function close_video_objects(writer,fig)
    try, close(writer); catch, end
    if isgraphics(fig), close(fig); end
end

function safe_export(fig,path)
    try
        exportgraphics(fig,path,'Resolution',220);
    catch
        saveas(fig,path);
    end
end


function save_velocity_snapshots(result,composition,c,rep,cfg,outputDir)
    validateattributes(cfg.minArrowLength,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.maxArrowLength,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.referenceSpeed,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.lengthExponent,{'numeric'},{'scalar','positive','finite'});
    if cfg.maxArrowLength<cfg.minArrowLength
        error('maxArrowLength must be >= minArrowLength.');
    end
    validateattributes(cfg.headLengthFraction,{'numeric'}, ...
        {'scalar','finite','>',0,'<',1});
    validateattributes(cfg.headWidthRatio,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.shaftWidthFraction,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.haloScale,{'numeric'},{'scalar','finite','>=',1});
    if cfg.shaftWidthFraction>=cfg.headWidthRatio*cfg.headLengthFraction
        error('Shaft width must be smaller than arrowhead width.');
    end
    validateattributes(cfg.particleMarkerSize,{'numeric'},{'scalar','positive','finite'});
    t=result.time(:);
    if isempty(cfg.times)
        validateattributes(cfg.timeFractions,{'numeric'}, ...
            {'vector','nonempty','finite','>=',0,'<=',1});
        requested=t(1)+cfg.timeFractions(:)*(t(end)-t(1));
    else
        validateattributes(cfg.times,{'numeric'},{'vector','nonempty','finite'});
        requested=cfg.times(:);
    end
    inside=requested>=t(1) & requested<=t(end);
    if any(~inside), warning('Snapshot times outside this run were skipped.'); end
    requested=requested(inside);
    if isempty(requested), return; end
    ids=zeros(numel(requested),1);
    for k=1:numel(requested), [~,ids(k)]=min(abs(t-requested(k))); end
    [ids,first]=unique(ids,'stable'); requested=requested(first);
    validFrames=false(numel(ids),1);
    for k=1:numel(ids)
        vv=reshape(result.displacementVelHistory(ids(k),:,:),[],2);
        validFrames(k)=all(isfinite(vv(:)));
    end
    if any(~validFrames)
        warning('Snapshots lacking %d preceding integration steps were skipped.', ...
            result.velocityLagSteps);
    end
    ids=ids(validFrames); requested=requested(validFrames);
    if isempty(ids), return; end
    folder=fullfile(outputDir,'velocity_overlay_snapshots',sprintf('c%02d_rep%02d',c,rep));
    if ~exist(folder,'dir'), mkdir(folder); end
    % Fixed limits throughout this run; include the longest selected arrow.
    rr=sqrt(sum(result.posHistory.^2,3));
    maxArrow=cfg.maxArrowLength;
    plotRadius=max(result.arenaRadius,max(rr(:)))+cfg.haloScale*maxArrow+1;
    fig=figure('Visible','off','Color','w','Position',[100 100 850 760]);
    cleanup=onCleanup(@() close(fig)); %#ok<NASGU>
    pngFiles=strings(numel(ids),1);
    for k=1:numel(ids)
        frame=ids(k);
        xy=reshape(result.posHistory(frame,:,:),[],2);
        vv=reshape(result.displacementVelHistory(frame,:,:),[],2);
        speed=vecnorm(vv,2,2);
        finite=all(isfinite(xy),2) & all(isfinite(vv),2);
        moving=finite & speed>1e-12;
        clf(fig); ax=axes('Parent',fig); hold(ax,'on');
        phi=linspace(0,2*pi,361);
        plot(ax,result.accessibleRadius*cos(phi),result.accessibleRadius*sin(phi), ...
            '--','Color',[0.35 0.35 0.35],'LineWidth',1,'HandleVisibility','off');
        % Draw type-colored particles first, then the arrows on top.
        for type=1:size(cfg.typeColors,1)
            selected=result.cellType(:)==type & all(isfinite(xy),2);
            if ~any(selected), continue; end
            scatter(ax,xy(selected,1),xy(selected,2),cfg.particleMarkerSize, ...
                cfg.typeColors(type,:),'filled','MarkerEdgeColor',[0 0 0], ...
                'LineWidth',0.3,'DisplayName',char(cfg.typeNames(type)));
        end
        if any(moving)
            tail=xy(moving,:);
            u=vv(moving,:)./speed(moving);
            % Keep actual direction; compress and bound DISPLAY length only.
            normalized=min(1,speed(moving)/cfg.referenceSpeed);
            L=cfg.maxArrowLength*normalized.^cfg.lengthExponent;
            L=max(cfg.minArrowLength,min(cfg.maxArrowLength,L));
            delta=L.*u;
            normal=[-u(:,2),u(:,1)];
            tip=tail+delta;
            neck=tip-cfg.headLengthFraction*L.*u;
            shaftHalf=0.5*cfg.shaftWidthFraction*L;
            headHalf=0.5*cfg.headWidthRatio*cfg.headLengthFraction*L;
            % One seven-vertex filled arrow: every dimension is in data units.
            % Every arrow retains the same shape at its bounded display length.
            n=size(tail,1);
            vertices=[tail+shaftHalf.*normal; ...
                neck+shaftHalf.*normal; ...
                neck+headHalf.*normal; ...
                tip; ...
                neck-headHalf.*normal; ...
                neck-shaftHalf.*normal; ...
                tail-shaftHalf.*normal];
            faces=(1:n)'+(0:6)*n;
            if cfg.useHalo
                center=tail+0.5*delta;
                centers=repmat(center,7,1);
                haloVertices=centers+cfg.haloScale*(vertices-centers);
                patch('Parent',ax,'Vertices',haloVertices,'Faces',faces, ...
                    'FaceColor',cfg.haloColor,'EdgeColor','none','HandleVisibility','off');
            end
            patch('Parent',ax,'Vertices',vertices,'Faces',faces, ...
                'FaceColor',cfg.arrowColor,'EdgeColor','none','HandleVisibility','off');
        end
        axis(ax,'equal'); xlim(ax,[-plotRadius plotRadius]); ylim(ax,[-plotRadius plotRadius]);
        xlabel(ax,'x (simulation units)'); ylabel(ax,'y (simulation units)'); box(ax,'off');
        legend(ax,'show','Location','eastoutside','Interpreter','none');
        title(ax,{sprintf('%s | t = %.3g',char(composition),t(frame)), ...
            sprintf('%d-step net velocity | nonlinear length, clipped to [%g, %g]', ...
                result.velocityLagSteps,cfg.minArrowLength,cfg.maxArrowLength)},'Interpreter','none');
        stem=sprintf('overlay_c%02d_rep%02d_frame%05d',c,rep,frame);
        pngFiles(k)=string([stem '.png']);
        exportgraphics(fig,fullfile(folder,char(pngFiles(k))),'Resolution',cfg.dpi);
        if cfg.savePDF
            exportgraphics(fig,fullfile(folder,[stem '.pdf']),'ContentType','vector');
        end
        if cfg.saveParticleCSV
            N=size(xy,1);
            particles=table((1:N)',result.cellType(:),xy(:,1),xy(:,2), ...
                vv(:,1),vv(:,2),speed,repmat(frame,N,1),repmat(t(frame),N,1), ...
                repmat(t(frame)-result.velocityLagTime,N,1), ...
                repmat(result.velocityLagSteps,N,1),repmat(result.velocityLagTime,N,1), ...
                'VariableNames',{'particle_id','type_id','x','y','vx','vy','speed', ...
                'saved_frame','time','window_start_time','lag_steps','lag_time'});
            writetable(particles,fullfile(folder,[stem '.csv']));
        end

    end
    index=table(requested,t(ids),ids,pngFiles,'VariableNames', ...
        {'requested_time','actual_time','saved_frame','png_file'});
    writetable(index,fullfile(folder,'snapshot_index.csv'));
end
