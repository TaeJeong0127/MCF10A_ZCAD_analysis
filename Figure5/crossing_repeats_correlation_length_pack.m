%% Crossing streams: measure spatial pack size
% Uses the original 30-particle crossing and six composition fractions.
% The random seed is set by the composition index and replicate.
% Particle motion and interactions use the original model parameters.

clear; close all; clc;
rng(20260910,'twister');

%% =========================== USER SETTINGS ============================
typeName  = ["Red","Green","Black"];
typeColor = [0.90 0.10 0.10;
             0.00 0.65 0.90;
             0.12 0.12 0.12];

geometryNames="Crossing streams";
geometryModes="crossing";

compositionNames = ["Red only";"Green only";"Black only"; ...
    "Red+Black";"Green+Black";"Equal mix"];
compositionFractions = [1 0 0; 0 1 0; 0 0 1; 1/2 0 1/2; 0 1/2 1/2; 1/3 1/3 1/3];

nParticles = 30;
nReplicates = 30; % per composition
initialHeadingJitterDeg = 5;
layoutSpacing = 2.20;

particleRadius = 1.0;
D_rep_by_type    = [0.25; 0.50; 0.05];
D_att_by_type    = [0.30; 0.03; 0.05];
r0_by_type       = [2.00;2.00;2.00];
morseCut_by_type = [2.5;2.5;2.5];
morseWidth = 2.20;
maxPairForce = 10.0;
gammaContact = 0.2;
contactRadius = 2.5;
packCutoffR = contactRadius/particleRadius; % center-to-center neighbor cutoff in particle radii
runCorrelationAnalysis = false; % set true to also export the earlier correlation and speed analyses

v0 = 1.0;
tauActive = 6.0;
maxSpeed = 2.0;
effectiveRotationalDiffusion = 0.05;
ouCorrelationTime = 1.0;

% Keep zero for a strict no-Vicsek test.
alignmentStrengthByType = [0.0;0.0;0.0];
alignmentRadiusByType = [3.2;3.2;3.2];

dt = 0.01;
maxSteps = 4000;
saveEvery = 20;

representativeComposition = "Equal mix";

% Geometry-wide snapshots: all particles, not selected collision pairs.
snapshotBeforeOffset = 5;    % saved frames before first new contact
snapshotAfterOffset  = 15;   % saved frames after first new contact
snapshotVectorLag    = 2;    % displacement direction over +/- saved frames
snapshotArrowLength  = 1.4;  % arrows normalized to constant length
correlationDisplacementTime = 1.0; % duration of each displacement vector
correlationWindow = 20.0;       % maximum time on each side of first contact
lastSavedTime=floor(maxSteps/saveEvery)*(dt*saveEvery);
lateCorrelationRange=[0.5 1]*lastSavedTime; % absolute time, default [20 40]
correlationEdgesR = 0:1:30;    % center-to-center distance in particle radii
integratedRangeR = [2 8];      % same r/R range for all compositions and phases
minIntegratedSamplesPerBin = 5; % displacement samples containing at least one pair
integratedProfilesCSV = "";    % set to an existing profile CSV to skip simulation
makeVideos = false;
videoFrameStride = 1;
showProgress = true;
outputDir = fullfile(pwd,'crossing_repeats_pack_output');
if runCorrelationAnalysis
    outputDir = fullfile(pwd,'crossing_repeats_correlation_output');
end

assert(isnumeric(integratedRangeR) && numel(integratedRangeR)==2 ...
    && all(isfinite(integratedRangeR)) && integratedRangeR(1)>=0 ...
    && integratedRangeR(2)>integratedRangeR(1), 'Use an increasing integration range in r/R.');
assert(isscalar(minIntegratedSamplesPerBin) && isfinite(minIntegratedSamplesPerBin) ...
    && minIntegratedSamplesPerBin>=1 && minIntegratedSamplesPerBin==fix(minIntegratedSamplesPerBin), ...
    'Minimum bin support must be a positive integer.');
if strlength(integratedProfilesCSV)>0
    correlationProfiles=readtable(integratedProfilesCSV,'TextType','string');
    existingOutputDir=fileparts(char(integratedProfilesCSV));
    if isempty(existingOutputDir), existingOutputDir=pwd; end
    integratedCorrelation=integrate_directional_correlation(correlationProfiles, ...
        integratedRangeR,minIntegratedSamplesPerBin,existingOutputDir);
    lengthsFile=fullfile(existingOutputDir,'crossing_correlation_length.csv');
    speedsFile=fullfile(existingOutputDir,'crossing_temporal_replicate_summary.csv');
    lengths=table(); speeds=table();
    if isfile(lengthsFile), lengths=readtable(lengthsFile,'TextType','string'); end
    if isfile(speedsFile), speeds=readtable(speedsFile,'TextType','string'); end
    plot_phase_comparisons(lengths,speeds,unique(string(correlationProfiles.composition),'stable'), ...
        existingOutputDir);
    if isempty(lengths) || isempty(speeds)
        fprintf('Run the simulation to create any missing phase-summary source CSV files.\n');
    end
    fprintf('Phase comparison plots saved in %s\n',existingOutputDir);
    return;
end

%% ============================= VALIDATE ===============================
if numel(geometryNames)~=numel(geometryModes)
    error('geometryNames and geometryModes must have equal length.');
end
if size(compositionFractions,1)~=numel(compositionNames) || ...
        size(compositionFractions,2)~=3
    error('Composition rows must match names and use columns [R G B].');
end
if any(compositionFractions(:)<0) || any(sum(compositionFractions,2)<=0)
    error('Composition fractions must be nonnegative with positive row sums.');
end
compositionFractions=compositionFractions./sum(compositionFractions,2);
assert(particleRadius>0);
assert(isscalar(packCutoffR) && isfinite(packCutoffR) && packCutoffR>0, ...
    'The pack neighbor cutoff must be positive.');
assert(nParticles==30,'The original crossing has two groups of 15 particles.');
assert(isscalar(nReplicates) && nReplicates>=1 && nReplicates==fix(nReplicates));
assert(isscalar(correlationDisplacementTime) && isfinite(correlationDisplacementTime) ...
    && correlationDisplacementTime>0 && correlationDisplacementTime<=lastSavedTime, ...
    'Use a positive displacement duration within the saved simulation time.');
assert(isscalar(correlationWindow) && isfinite(correlationWindow) ...
    && correlationWindow>=dt*saveEvery);
assert(numel(lateCorrelationRange)==2 && all(isfinite(lateCorrelationRange)) ...
    && lateCorrelationRange(1)>=0 && lateCorrelationRange(2)<=lastSavedTime+1e-10 ...
    && diff(lateCorrelationRange)>=dt*saveEvery-1e-10, ...
    'Use a late correlation range within the saved time with at least one frame interval.');
assert(isvector(correlationEdgesR) && numel(correlationEdgesR)>=2 ...
    && all(isfinite(correlationEdgesR)) && correlationEdgesR(1)>=0 ...
    && all(diff(correlationEdgesR)>0), 'Use increasing nonnegative distance edges.');
assert(integratedRangeR(1)>=correlationEdgesR(1) && integratedRangeR(2)<=correlationEdgesR(end), ...
    'The distance bins must cover the integration range.');
if contactRadius<2*particleRadius
    error('contactRadius must be at least one particle diameter.');
end
if tauActive<=0
    error('tauActive must be positive.');
end
if ~any(compositionNames==representativeComposition)
    error('representativeComposition must match one composition name.');
end
if ~exist(outputDir,'dir'), mkdir(outputDir); end

nGeometries=numel(geometryNames);
nCompositions=numel(compositionNames);
nSaved=floor(maxSteps/saveEvery)+1;
nRuns=nGeometries*nCompositions*nReplicates;
nMetricRows=nRuns*nSaved;

p=struct;
p.nParticles=nParticles;
p.initialHeadingJitterDeg=initialHeadingJitterDeg;
p.layoutSpacing=layoutSpacing;
p.particleRadius=particleRadius;
p.D_rep_by_type=D_rep_by_type; p.D_att_by_type=D_att_by_type;
p.r0_by_type=r0_by_type; p.morseCut_by_type=morseCut_by_type;
p.morseWidth=morseWidth; p.maxPairForce=maxPairForce;
p.gammaContact=gammaContact; p.contactRadius=contactRadius;
p.packCutoffR=packCutoffR;
p.v0=v0; p.tauActive=tauActive; p.maxSpeed=maxSpeed;
p.effectiveRotationalDiffusion=effectiveRotationalDiffusion;
p.ouCorrelationTime=ouCorrelationTime;
p.alignmentStrengthByType=alignmentStrengthByType;
p.alignmentRadiusByType=alignmentRadiusByType;
p.dt=dt; p.maxSteps=maxSteps; p.saveEvery=saveEvery;
p.correlationWindow=correlationWindow;
p.correlationDisplacementTime=correlationDisplacementTime;
p.lateCorrelationRange=lateCorrelationRange(:)';
p.correlationEdgesR=correlationEdgesR;

%% ============================= BUFFERS ================================
metricGeometry=strings(nMetricRows,1);
metricComposition=strings(nMetricRows,1);
metricReplicate=zeros(nMetricRows,1);
metricTime=zeros(nMetricRows,1);
metricPolarization=nan(nMetricRows,1);
metricMeanSpeed=nan(nMetricRows,1);
metricLargestCluster=nan(nMetricRows,1);
metricRadiusGyration=nan(nMetricRows,1);
metricMeanRadius=nan(nMetricRows,1);
metricDirectionRetention=nan(nMetricRows,1);
metricVelocityCorrelation=nan(nMetricRows,1);
metricSourceMixing=nan(nMetricRows,1);

summaryGeometry=strings(nRuns,1);
summaryComposition=strings(nRuns,1);
summaryReplicate=zeros(nRuns,1);
summaryLatePolarization=nan(nRuns,1);
summaryLateSpeed=nan(nRuns,1);
summaryPeakCluster=nan(nRuns,1);
summaryMinimumRadius=nan(nRuns,1);
summaryFinalRgRatio=nan(nRuns,1);
summaryLateDirectionRetention=nan(nRuns,1);
summaryLateVelocityCorrelation=nan(nRuns,1);
summaryLateSourceMixing=nan(nRuns,1);

representative=cell(nGeometries,nCompositions);
packFrameTables=cell(nRuns,1);
packPhaseTables=cell(nRuns,1);
profileTables=cell(nRuns,1);
lengthTables=cell(nRuns,1);
temporalTables=cell(nRuns,1);
temporalPairTables=cell(nRuns,1);
metricRow=0; runRow=0;

%% ============================== RUN ===================================
for g=1:nGeometries
    for c=1:nCompositions
        if showProgress
            fprintf('\nGeometry %d/%d: %s | composition: %s\n', ...
                g,nGeometries,geometryNames(g),compositionNames(c));
        end
        for rep=1:nReplicates
            runRow=runRow+1;
            seed=400000+1000*c+rep; % crossing was geometry 4 in the original
            cellType=assign_types_exact(nParticles,compositionFractions(c,:),seed+73);
            result=simulate_scenario(cellType,seed,p);
            [packFrameTables{runRow},packPhaseTables{runRow}]=measure_pack_size( ...
                result,compositionNames(c),rep,seed,p);
            if runCorrelationAnalysis
                [profileTables{runRow},lengthTables{runRow}]=measure_correlation_length( ...
                    result,compositionNames(c),rep,seed,p);
                [temporalTables{runRow},temporalPairTables{runRow}]=measure_temporal_metrics( ...
                    result,compositionNames(c),rep,seed,p,integratedRangeR);
            end

            rows=metricRow+(1:nSaved); metricRow=metricRow+nSaved;
            metricGeometry(rows)=geometryNames(g);
            metricComposition(rows)=compositionNames(c);
            metricReplicate(rows)=rep; metricTime(rows)=result.time;
            metricPolarization(rows)=result.polarization;
            metricMeanSpeed(rows)=result.meanSpeed;
            metricLargestCluster(rows)=result.largestCluster;
            metricRadiusGyration(rows)=result.radiusGyration;
            metricMeanRadius(rows)=result.meanRadius;
            metricDirectionRetention(rows)=result.directionRetention;
            metricVelocityCorrelation(rows)=result.velocityCorrelation;
            metricSourceMixing(rows)=result.sourceMixing;

            late=result.time>=0.5*result.time(end);
            summaryGeometry(runRow)=geometryNames(g);
            summaryComposition(runRow)=compositionNames(c);
            summaryReplicate(runRow)=rep;
            summaryLatePolarization(runRow)=mean(result.polarization(late),'omitnan');
            summaryLateSpeed(runRow)=mean(result.meanSpeed(late),'omitnan');
            summaryPeakCluster(runRow)=max(result.largestCluster,[],'omitnan');
            summaryMinimumRadius(runRow)=min(result.meanRadius,[],'omitnan');
            summaryFinalRgRatio(runRow)=result.radiusGyration(end)/ ...
                max(result.radiusGyration(1),eps);
            summaryLateDirectionRetention(runRow)= ...
                mean(result.directionRetention(late),'omitnan');
            summaryLateVelocityCorrelation(runRow)= ...
                mean(result.velocityCorrelation(late),'omitnan');
            summaryLateSourceMixing(runRow)=mean(result.sourceMixing(late),'omitnan');

            if rep==1, representative{g,c}=result; end
            if showProgress
                summary=packPhaseTables{runRow};
                latePack=summary.mean_pack_size(summary.phase=="Late");
                fprintf('  rep %d/%d | late mean pack size=%.2f\n',rep,nReplicates,latePack);
            end
        end
    end
end

metricTable=table(metricGeometry,metricComposition,metricReplicate,metricTime, ...
    metricPolarization,metricMeanSpeed,metricLargestCluster,metricRadiusGyration, ...
    metricMeanRadius,metricDirectionRetention,metricVelocityCorrelation, ...
    metricSourceMixing,'VariableNames',{'geometry','composition','replicate', ...
    'time','polarization','mean_speed','largest_cluster_fraction', ...
    'radius_of_gyration','mean_distance_from_origin','direction_retention', ...
    'neighbor_velocity_correlation','different_source_neighbor_fraction'});

summaryTable=table(summaryGeometry,summaryComposition,summaryReplicate, ...
    summaryLatePolarization,summaryLateSpeed,summaryPeakCluster, ...
    summaryMinimumRadius,summaryFinalRgRatio,summaryLateDirectionRetention, ...
    summaryLateVelocityCorrelation,summaryLateSourceMixing, ...
    'VariableNames',{'geometry','composition','replicate','late_polarization', ...
    'late_mean_speed','peak_cluster_fraction','minimum_mean_radius', ...
    'final_initial_Rg_ratio','late_direction_retention', ...
    'late_neighbor_velocity_correlation','late_source_mixing'});

writetable(metricTable,fullfile(outputDir,'geometry_color_timecourse.csv'));
writetable(summaryTable,fullfile(outputDir,'geometry_color_summary.csv'));

%% Pack size per frame and per replicate
packTimecourse=vertcat(packFrameTables{:});
packSummary=vertcat(packPhaseTables{:});
writetable(packTimecourse,fullfile(outputDir,'crossing_pack_timecourse.csv'));
writetable(packSummary,fullfile(outputDir,'crossing_pack_size_by_phase.csv'));
plot_phase_scatter(packSummary,compositionNames,["Before","After","Late"],"mean_pack_size", ...
    'Mean pack size (particles)',sprintf('Neighbor cutoff: %g R | valid / total replicates',packCutoffR), ...
    fullfile(outputDir,'crossing_pack_size_by_phase.png'));

%% Optional correlation and speed analyses
if runCorrelationAnalysis
    %% Correlation length and radial profiles
    correlationProfiles=vertcat(profileTables{:});
    correlationLengths=vertcat(lengthTables{:});
    writetable(correlationProfiles,fullfile(outputDir,'crossing_correlation_profiles.csv'));
    writetable(correlationLengths,fullfile(outputDir,'crossing_correlation_length.csv'));
    integratedCorrelation=integrate_directional_correlation(correlationProfiles, ...
        integratedRangeR,minIntegratedSamplesPerBin,outputDir);
    plot_correlation(correlationProfiles,correlationLengths,compositionNames,p,outputDir);

    %% Time-resolved speed, correlation and replicate-level statistics
    temporalMetrics=vertcat(temporalTables{:});
    temporalPairSpeed=vertcat(temporalPairTables{:});
    temporalReplicateSummary=summarize_temporal_replicates(temporalMetrics,temporalPairSpeed);
    writetable(temporalMetrics,fullfile(outputDir,'crossing_temporal_metrics.csv'));
    writetable(temporalPairSpeed,fullfile(outputDir,'crossing_temporal_pair_speed.csv'));
    writetable(temporalReplicateSummary,fullfile(outputDir,'crossing_temporal_replicate_summary.csv'));
    plot_phase_comparisons(correlationLengths,temporalReplicateSummary,compositionNames,outputDir);
    plot_temporal_comparison(temporalMetrics,temporalPairSpeed,compositionNames, ...
        p.correlationDisplacementTime,integratedRangeR,outputDir);
end

%% Representative trajectories and quiver snapshots for all compositions
allLimit=0;
for c=1:nCompositions
    coords=representative{1,c}.posHistory;
    allLimit=max(allLimit,max(abs(coords(:))));
end
allLimit=max(16,1.05*allLimit);
figTraj=figure('Color','w','Position',[30 30 280*nCompositions 350]);
tlTraj=tiledlayout(figTraj,1,nCompositions,'TileSpacing','compact','Padding','compact');
for c=1:nCompositions
    ax=nexttile(tlTraj); hold(ax,'on');
    r=representative{1,c};
    for i=1:nParticles
        xy=squeeze(r.posHistory(:,i,:)); col=typeColor(r.cellType(i),:);
        plot(ax,xy(:,1),xy(:,2),'-','Color',0.60*col+0.40,'LineWidth',0.7);
        plot(ax,xy(end,1),xy(end,2),'o','MarkerSize',4, ...
            'MarkerFaceColor',col,'MarkerEdgeColor','none');
    end
    axis(ax,'equal'); box(ax,'on');
    xlim(ax,allLimit*[-1 1]); ylim(ax,allLimit*[-1 1]);
    title(ax,compositionNames(c)); xlabel(ax,'x'); ylabel(ax,'y');
end
title(tlTraj,'Crossing trajectories | replicate 1');
safe_export(figTraj,fullfile(outputDir,'crossing_trajectories.png'));

stages=["Initial","Before first contact","After first contact"];
snapshotFrames=nan(nCompositions,numel(stages));
snapshotLimit=16;
for c=1:nCompositions
    r=representative{1,c};
    snapshotFrames(c,1)=1;
    first=find(r.time>=r.firstContactTime-1e-10,1,'first');
    if ~isempty(first)
        candidates=[first-snapshotBeforeOffset,first+snapshotAfterOffset];
        inRange=candidates>=1 & candidates<=numel(r.time);
        snapshotFrames(c,find(inRange)+1)=candidates(inRange);
    end
    frames=snapshotFrames(c,isfinite(snapshotFrames(c,:)));
    coords=r.posHistory(frames,:,:);
    snapshotLimit=max(snapshotLimit,1.10*max(abs(coords(:)))+snapshotArrowLength);
end
figSnap=figure('Color','w','Position',[30 30 280*nCompositions 785]);
tlSnap=tiledlayout(figSnap,numel(stages),nCompositions,'TileSpacing','compact','Padding','compact');
for stage=1:numel(stages)
    for c=1:nCompositions
        ax=nexttile(tlSnap); hold(ax,'on');
        r=representative{1,c};
        frame=snapshotFrames(c,stage);
        if ~isfinite(frame)
            axis(ax,'off');
            text(ax,0.5,0.5,'Snapshot unavailable','Units','normalized', ...
                'HorizontalAlignment','center');
        else
            pos=squeeze(r.posHistory(frame,:,:));
            if stage==1
                direction=[cos(r.initialTheta),sin(r.initialTheta)];
            else
                first=max(1,frame-snapshotVectorLag);
                last=min(numel(r.time),frame+snapshotVectorLag);
                direction=squeeze(r.posHistory(last,:,:)-r.posHistory(first,:,:));
                direction=direction./max(vecnorm(direction,2,2),eps);
            end
            for type=1:3
                ids=r.cellType==type;
                scatter(ax,pos(ids,1),pos(ids,2),30,typeColor(type,:),'filled');
            end
            quiver(ax,pos(:,1),pos(:,2),snapshotArrowLength*direction(:,1), ...
                snapshotArrowLength*direction(:,2),0,'k','LineWidth',0.8,'MaxHeadSize',0.8);
            axis(ax,'equal'); box(ax,'on');
            xlim(ax,snapshotLimit*[-1 1]); ylim(ax,snapshotLimit*[-1 1]);
            if stage>1
                subtitle(ax,sprintf('t - t_c = %+.2f',r.time(frame)-r.firstContactTime), ...
                    'Interpreter','none');
            end
        end
        title(ax,sprintf('%s | %s',compositionNames(c),stages(stage)));
    end
end
title(tlSnap,'Crossing snapshots | replicate 1');
safe_export(figSnap,fullfile(outputDir,'crossing_snapshots.png'));

if makeVideos
    for g=1:nGeometries
        make_video(representative{g,representativeC},typeColor,allLimit, ...
            geometryNames(g),videoFrameStride,outputDir);
    end
end

parameterTable=table(typeName',D_rep_by_type,D_att_by_type,r0_by_type, ...
    morseCut_by_type,alignmentStrengthByType,alignmentRadiusByType, ...
    'VariableNames',{'type','D_rep','D_att','r0','morse_cutoff', ...
    'alignment_strength','alignment_radius'});
writetable(parameterTable,fullfile(outputDir,'particle_type_parameters.csv'));
resultsFile=fullfile(outputDir,'crossing_results.mat');
if ~runCorrelationAnalysis
    resultsFile=fullfile(outputDir,'crossing_pack_results.mat');
end
save(resultsFile,'metricTable','summaryTable','packTimecourse','packSummary','representative', ...
    'parameterTable','p','geometryNames','geometryModes','compositionNames', ...
    'compositionFractions','typeName','typeColor');
if runCorrelationAnalysis
    save(resultsFile,'correlationProfiles','correlationLengths','integratedCorrelation', ...
        'temporalMetrics','temporalPairSpeed','temporalReplicateSummary','-append');
end
fprintf('\nCompleted %d simulations. Results saved in:\n%s\n',nRuns,outputDir);

%% =========================== LOCAL FUNCTIONS =========================
function result=simulate_scenario(cellType,seed,p)
    rng(seed,'twister');
    [pos,theta,sourceID]=make_crossing_geometry(p);
    crossSource=sourceID~=sourceID';
    firstContactTime=NaN;
    initialTheta=theta;
    initialDirection=[cos(theta),sin(theta)];
    vel=p.v0*initialDirection;
    pairParams=prepare_pair_parameters(cellType,p);

    sigma=sqrt(p.effectiveRotationalDiffusion/p.ouCorrelationTime);
    omega=sigma*randn(p.nParticles,1);
    rho=exp(-p.dt/p.ouCorrelationTime);
    innovationStd=sigma*sqrt(1-rho^2);
    nSaved=floor(p.maxSteps/p.saveEvery)+1;
    time=(0:nSaved-1)'*(p.dt*p.saveEvery);
    posHistory=nan(nSaved,p.nParticles,2);
    velHistory=nan(size(posHistory));
    velHistory(1,:,:)=reshape(vel,1,p.nParticles,2);
    polarization=nan(nSaved,1); meanSpeed=polarization;
    largestCluster=polarization; radiusGyration=polarization;
    meanRadius=polarization; directionRetention=polarization;
    velocityCorrelation=polarization; sourceMixing=polarization;

    saveID=1;
    [posHistory,polarization,meanSpeed,largestCluster,radiusGyration, ...
        meanRadius,directionRetention,velocityCorrelation,sourceMixing]= ...
        save_metrics(saveID,pos,vel,initialDirection,sourceID,posHistory, ...
        polarization,meanSpeed,largestCluster,radiusGyration,meanRadius, ...
        directionRetention,velocityCorrelation,sourceMixing,p);

    for step=1:p.maxSteps
        omega=rho*omega+innovationStd*randn(p.nParticles,1);

        % Polarity remains independent of the mechanically realized velocity.
        % Do not reset theta using atan2(vel), because that would convert every
        % mechanical deflection into an instantaneous polarity change.
        theta=theta+(omega+alignment_torque(pos,theta,cellType,p))*p.dt;

        polarity=[cos(theta),sin(theta)];
        activeAcceleration=(p.v0*polarity-vel)/p.tauActive;
        [pairAcceleration,distance]=pair_acceleration(pos,vel,p,pairParams);
        if isnan(firstContactTime) && any(distance(crossSource)<=p.contactRadius)
            firstContactTime=(step-1)*p.dt;
        end
        vel=vel+p.dt*(activeAcceleration+pairAcceleration);
        vel=cap_rows(vel,p.maxSpeed); pos=pos+p.dt*vel;
        if mod(step,p.saveEvery)==0
            saveID=saveID+1;
            velHistory(saveID,:,:)=reshape(vel,1,p.nParticles,2);
            [posHistory,polarization,meanSpeed,largestCluster,radiusGyration, ...
                meanRadius,directionRetention,velocityCorrelation,sourceMixing]= ...
                save_metrics(saveID,pos,vel,initialDirection,sourceID,posHistory, ...
                polarization,meanSpeed,largestCluster,radiusGyration,meanRadius, ...
                directionRetention,velocityCorrelation,sourceMixing,p);
        end
    end

    if isnan(firstContactTime)
        distance=hypot(pos(:,1)-pos(:,1)',pos(:,2)-pos(:,2)');
        if any(distance(crossSource)<=p.contactRadius)
            firstContactTime=p.maxSteps*p.dt;
        end
    end
    result=struct('time',time,'posHistory',posHistory,'velHistory',velHistory, ...
        'firstContactTime',firstContactTime,'cellType',cellType, ...
        'sourceID',sourceID,'initialTheta',initialTheta, ...
        'polarization',polarization,'meanSpeed',meanSpeed, ...
        'largestCluster',largestCluster,'radiusGyration',radiusGyration, ...
        'meanRadius',meanRadius,'directionRetention',directionRetention, ...
        'velocityCorrelation',velocityCorrelation,'sourceMixing',sourceMixing);
end

function [pos,theta,sourceID]=make_crossing_geometry(p)
    jitter=deg2rad(p.initialHeadingJitterDeg)*randn(p.nParticles,1);
    horizontal=make_grid(5,3,p.layoutSpacing)+[-8 4];
    vertical=make_grid(3,5,p.layoutSpacing)+[4 -8];
    pos=[horizontal;vertical];
    theta=[zeros(15,1);(pi/2)*ones(15,1)]+jitter;
    sourceID=[ones(15,1);2*ones(15,1)];
end

function grid=make_grid(nColumns,nRows,spacing)
    [x,y]=meshgrid(0:nColumns-1,0:nRows-1);
    x=x(:)-(nColumns-1)/2; y=y(:)-(nRows-1)/2;
    grid=spacing*[x y];
end

function cellType=assign_types_exact(n,fractions,seed)
    stream=RandStream('mt19937ar','Seed',seed);
    raw=n*fractions(:); counts=floor(raw); remainder=n-sum(counts);
    [~,order]=sort(raw-counts,'descend');
    counts(order(1:remainder))=counts(order(1:remainder))+1;
    cellType=repelem((1:3)',counts);
    cellType=cellType(randperm(stream,n));
end

function pair=prepare_pair_parameters(cellType,p)
    rep=p.D_rep_by_type(cellType(:)); att=p.D_att_by_type(cellType(:));
    r0=p.r0_by_type(cellType(:)); cutoff=p.morseCut_by_type(cellType(:));
    pair.repulsion=sqrt(rep*rep'); pair.attraction=sqrt(att*att');
    pair.r0=0.5*(r0+r0'); pair.cutoff=0.5*(cutoff+cutoff');
end

function [acc,distance]=pair_acceleration(pos,vel,p,pair)
    n=size(pos,1); dx=pos(:,1)-pos(:,1)'; dy=pos(:,2)-pos(:,2)';
    distance=hypot(dx,dy); distance(1:n+1:end)=Inf;
    active=distance<pair.cutoff; z=zeros(n);
    z(active)=exp(-p.morseWidth*(distance(active)-pair.r0(active)));
    force=2*p.morseWidth*(pair.repulsion.*z.^2-pair.attraction.*z);
    taperRegion=active & distance>pair.r0; phase=zeros(n); taper=ones(n);
    phase(taperRegion)=(distance(taperRegion)-pair.r0(taperRegion))./ ...
        max(pair.cutoff(taperRegion)-pair.r0(taperRegion),eps);
    taper(taperRegion)=0.5*(1+cos(pi*min(max(phase(taperRegion),0),1)));
    force=force.*taper; force(~active)=0;
    force=max(-p.maxPairForce,min(p.maxPairForce,force));
    invD=zeros(n); use=isfinite(distance)&distance>1e-12; invD(use)=1./distance(use);
    acc=[sum(force.*dx.*invD,2),sum(force.*dy.*invD,2)];
    contact=distance<p.contactRadius; weight=zeros(n);
    overlap=contact & distance<=2*p.particleRadius;
    shell=contact & distance>2*p.particleRadius;
    weight(overlap)=1;
    weight(shell)=(p.contactRadius-distance(shell))/ ...
        max(p.contactRadius-2*p.particleRadius,eps);
    acc=acc-p.gammaContact*[sum(weight.*(vel(:,1)-vel(:,1)'),2), ...
        sum(weight.*(vel(:,2)-vel(:,2)'),2)];
end

function torque=alignment_torque(pos,theta,cellType,p)
    n=size(pos,1);
    if all(p.alignmentStrengthByType==0), torque=zeros(n,1); return; end
    distance=hypot(pos(:,1)-pos(:,1)',pos(:,2)-pos(:,2)');
    radius=p.alignmentRadiusByType(cellType(:)); neighbor=distance<radius & distance>0;
    torque=p.alignmentStrengthByType(cellType(:)).* ...
        sum(neighbor.*sin(theta'-theta),2)./max(sum(neighbor,2),1);
end

function [posH,P,V,C,Rg,R,D,Vcorr,SM]=save_metrics(k,pos,vel,preferred, ...
        sourceID,posH,P,V,C,Rg,R,D,Vcorr,SM,p)
    n=size(pos,1); posH(k,:,:)=reshape(pos,1,n,2);
    speed=vecnorm(vel,2,2); unitV=vel./max(speed,eps);
    P(k)=norm(mean(unitV,1)); V(k)=mean(speed);
    center=mean(pos,1); Rg(k)=sqrt(mean(sum((pos-center).^2,2)));
    R(k)=mean(vecnorm(pos,2,2)); D(k)=mean(sum(unitV.*preferred,2));
    distance=hypot(pos(:,1)-pos(:,1)',pos(:,2)-pos(:,2)');
    contact=distance<=p.contactRadius; contact(1:n+1:end)=false;
    G=graph(triu(contact,1),'upper'); bins=conncomp(G);
    C(k)=max(accumarray(bins(:),1))/n;
    [ii,jj]=find(triu(contact,1));
    if isempty(ii)
        Vcorr(k)=NaN; SM(k)=NaN;
    else
        Vcorr(k)=mean(sum(unitV(ii,:).*unitV(jj,:),2));
        SM(k)=mean(sourceID(ii)~=sourceID(jj));
    end
end

function values=cap_rows(values,maxMagnitude)
    magnitude=vecnorm(values,2,2);
    values=values.*min(1,maxMagnitude./max(magnitude,eps));
end

function make_video(result,typeColor,plotLimit,name,stride,outputDir)
    safeName=regexprep(char(name),'[^a-zA-Z0-9]','_');
    writer=VideoWriter(fullfile(outputDir,['scenario_' safeName '.mp4']),'MPEG-4');
    writer.FrameRate=20; open(writer);
    fig=figure('Color','w','Position',[100 100 650 650]);
    cleaner=onCleanup(@() close_video(writer,fig));
    for k=1:stride:size(result.posHistory,1)
        clf(fig); hold on; pos=squeeze(result.posHistory(k,:,:));
        for type=1:3
            ids=result.cellType==type;
            scatter(pos(ids,1),pos(ids,2),42,typeColor(type,:),'filled');
        end
        axis equal; xlim(plotLimit*[-1 1]); ylim(plotLimit*[-1 1]); box on;
        title(sprintf('%s | t=%.2f',name,result.time(k))); drawnow;
        writeVideo(writer,getframe(fig));
    end
    close(writer); close(fig); clear cleaner;
end

function close_video(writer,fig)
    try, close(writer); catch, end
    if isgraphics(fig), close(fig); end
end

function safe_export(fig,path)
    try, exportgraphics(fig,path,'Resolution',220); catch, saveas(fig,path); end
end

function [profileTable,lengthTable]=measure_correlation_length(r,composition,rep,seed,p)
    edges=p.correlationEdgesR(:);
    centers=(edges(1:end-1)+edges(2:end))/2;
    nBins=numel(centers);
    phases=["Before";"After";"Late"];
    relativeBounds=[p.correlationWindow*[-1 0; 0 1]; NaN NaN];
    absoluteBounds=relativeBounds+r.firstContactTime;
    absoluteBounds(3,:)=p.lateCorrelationRange;
    rows=cell(numel(phases),1);
    lengths=nan(numel(phases),1);
    brackets=nan(numel(phases),2);
    status=repmat("no_frames_in_window",numel(phases),1);
    sampledBounds=nan(numel(phases),2);
    sampledFrames=zeros(numel(phases),1);
    windowClipped=false(numel(phases),1);
    [i,j]=find(triu(true(p.nParticles),1));
    tol=1e-10;
    duration=p.correlationDisplacementTime;
    starts=find(r.time+duration<=r.time(end)+tol);
    startTimes=r.time(starts);
    endTimes=min(startTimes+duration,r.time(end));
    midTimes=(startTimes+endTimes)/2;

    % Each row is a trajectory sample. Saved positions provide exact start
    % points and endpoints at the default cadence. For other cadences,
    % interpolate to evaluate the same displacement duration.
    positions=reshape(r.posHistory,numel(r.time),2*p.nParticles);
    endPositions=interp1(r.time,positions,endTimes,'linear');
    midPositions=interp1(r.time,positions,midTimes,'linear');
    displacements=endPositions-positions(starts,:);

    for phase=1:numel(phases)
        lo=absoluteBounds(phase,1);
        hi=absoluteBounds(phase,2);
        % Use only displacements fully contained in the phase window.
        frames=find(startTimes>=lo-tol & endTimes<=hi+tol);
        sampledFrames(phase)=numel(frames);
        windowClipped(phase)=isfinite(lo) && ...
            (lo<r.time(1)-tol || hi>r.time(end)+tol);
        if ~isempty(frames)
            sampledBounds(phase,:)=[midTimes(frames(1)) midTimes(frames(end))];
        end
        frameCorr=nan(numel(frames),nBins);
        pairCount=zeros(nBins,1);

        for f=1:numel(frames)
            pos=reshape(midPositions(frames(f),:),p.nParticles,2);
            displacement=reshape(displacements(frames(f),:),p.nParticles,2);
            [curveAtTime,counts]=radial_direction_sample(pos,displacement,i,j,p);
            frameCorr(f,:)=curveAtTime';
            pairCount=pairCount+counts;
        end

        % Average C(r) across displacement samples in a replicate, then find xi
        % from that replicate's curve. Unobserved bins remain NaN.
        curve=mean(frameCorr,1,'omitnan')';
        nFrames=sum(isfinite(frameCorr),1)';
        if ~isempty(frames)
            [lengths(phase),brackets(phase,:),status(phase)]=first_decay_crossing(centers,curve);
        elseif isnan(r.firstContactTime) && phases(phase)~="Late"
            status(phase)="no_contact";
        end
        rows{phase}=table(repmat(composition,nBins,1),repmat(rep,nBins,1), ...
            repmat(phases(phase),nBins,1),edges(1:end-1),edges(2:end),centers, ...
            curve,nFrames,pairCount,repmat(duration,nBins,1), ...
            'VariableNames',{'composition','replicate','phase','r_over_R_low', ...
            'r_over_R_high','r_over_R','direction_correlation','n_frames_with_pairs', ...
            'n_pair_frame_observations','displacement_duration'});
    end
    profileTable=vertcat(rows{:});
    lengthTable=table(repmat(composition,numel(phases),1),repmat(rep,numel(phases),1), ...
        repmat(seed,numel(phases),1),phases,repmat(r.firstContactTime,numel(phases),1), ...
        relativeBounds(:,1),relativeBounds(:,2),lengths,lengths*p.particleRadius, ...
        brackets(:,1),brackets(:,2),status,absoluteBounds(:,1),absoluteBounds(:,2), ...
        sampledBounds(:,1),sampledBounds(:,2),sampledFrames,windowClipped, ...
        repmat(duration,numel(phases),1), ...
        'VariableNames',{'composition','replicate','seed','phase','first_contact_time', ...
        'relative_window_start','relative_window_end','xi_over_R','xi_simulation_units', ...
        'bracket_low_r_over_R','bracket_high_r_over_R','status', ...
        'absolute_window_start','absolute_window_end','sampled_time_start', ...
        'sampled_time_end','n_saved_frames','window_clipped','displacement_duration'});
end

function [xi,bracket,status]=first_decay_crossing(r,curve)
    observed=isfinite(curve);
    r=r(observed);
    curve=curve(observed);
    threshold=exp(-1);
    xi=NaN;
    bracket=[NaN NaN];
    if isempty(curve)
        status="no_pairs";
        return;
    end
    if curve(1)<threshold
        status="below_threshold_at_first_bin";
        return;
    end
    k=find(curve<=threshold,1,'first');
    if isempty(k)
        status="no_crossing_in_range";
        return;
    end
    if curve(k)==threshold
        xi=r(k);
        bracket=[r(k) r(k)];
    else
        bracket=r([k-1 k])';
        fraction=(curve(k-1)-threshold)/(curve(k-1)-curve(k));
        xi=bracket(1)+fraction*diff(bracket);
    end
    status="resolved";
end

function plot_correlation(profiles,lengths,compositionNames,p,outputDir)
    nComp=numel(compositionNames);
    colors=lines(nComp);
    phases=["Before","After","Late"];
    phaseTitles=["Before first contact","After first contact", ...
        string(sprintf('Late | t = %g to %g',p.lateCorrelationRange))];
    x=unique(profiles.r_over_R);
    fig=figure('Color','w','Position',[30 30 1050 780]);
    tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

    for phase=1:numel(phases)
        ax=nexttile(tl); hold(ax,'on');
        yline(ax,exp(-1),'--','1/e','Color',[0.4 0.4 0.4],'HandleVisibility','off');
        for c=1:nComp
            use=profiles.phase==phases(phase) & profiles.composition==compositionNames(c);
            data=profiles(use,:);
            avg=nan(size(x)); sem=avg;
            for b=1:numel(x)
                y=data.direction_correlation(data.r_over_R==x(b));
                y=y(isfinite(y));
                if ~isempty(y), avg(b)=mean(y); end
                if numel(y)>1, sem(b)=std(y)/sqrt(numel(y)); end
            end
            plot(ax,x,avg,'o-','Color',colors(c,:),'MarkerSize',3,'LineWidth',1.2, ...
                'DisplayName',compositionNames(c));
            errorbar(ax,x,avg,sem,'LineStyle','none','Color',colors(c,:),'HandleVisibility','off');
        end
        xlim(ax,[min(p.correlationEdgesR) max(p.correlationEdgesR)]);
        ylim(ax,[-1.05 1.05]); box(ax,'off');
        xlabel(ax,'Center-to-center distance r/R'); ylabel(ax,'Direction correlation');
        title(ax,phaseTitles(phase));
        if phase==1, legend(ax,'Location','southwest'); end
    end

    ax=nexttile(tl); hold(ax,'on');
    phaseColors=[0.45 0.49 0.56; 0.18 0.49 0.72; 0.62 0.30 0.10];
    offsets=[-0.23 0 0.23];
    for phase=1:numel(phases)
        plot(ax,NaN,NaN,'o','MarkerFaceColor',phaseColors(phase,:), ...
            'MarkerEdgeColor','none','DisplayName',phases(phase));
        for c=1:nComp
            use=lengths.phase==phases(phase) & lengths.composition==compositionNames(c);
            y=lengths.xi_over_R(use);
            y=y(isfinite(y));
            if isempty(y), continue; end
            jitter=zeros(size(y));
            if numel(y)>1, jitter=linspace(-0.07,0.07,numel(y))'; end
            center=c+offsets(phase);
            scatter(ax,center+jitter,y,18,phaseColors(phase,:),'filled','HandleVisibility','off');
            plot(ax,center+[-0.09 0.09],repmat(mean(y),1,2),'-', ...
                'Color',phaseColors(phase,:),'LineWidth',1.8,'HandleVisibility','off');
        end
    end
    xlim(ax,[0.5 nComp+0.5]); xticks(ax,1:nComp); xticklabels(ax,compositionNames);
    xtickangle(ax,30); ylabel(ax,'Correlation length \xi/R'); box(ax,'off');
    nResolved=nnz(isfinite(lengths.xi_over_R));
    title(ax,sprintf('Resolved lengths (%d/%d windows)',nResolved,height(lengths)));
    legend(ax,'Location','best');
    title(tl,sprintf('Original crossing | %d particles | displacement duration: %g time units', ...
        p.nParticles,p.correlationDisplacementTime));
    safe_export(fig,fullfile(outputDir,'crossing_correlation_length.png'));
end

function T=integrate_directional_correlation(profiles,rangeR,minSamples,outputDir)
    required={'composition','replicate','phase','r_over_R_low','r_over_R_high', ...
        'direction_correlation','n_frames_with_pairs'};
    assert(all(ismember(required,profiles.Properties.VariableNames)) && height(profiles)>0, ...
        'Use a nonempty crossing_correlation_profiles.csv with distance bins and support counts.');

    [groups,composition,replicate,phase]=findgroups(string(profiles.composition), ...
        profiles.replicate,string(profiles.phase));
    nGroups=numel(replicate);
    area=nan(nGroups,1);
    status=repmat("incomplete_distance_range",nGroups,1);
    nBins=zeros(nGroups,1);
    nSupportedBins=zeros(nGroups,1);
    minObserved=nan(nGroups,1);
    duration=nan(nGroups,1);
    hasDuration=ismember('displacement_duration',profiles.Properties.VariableNames);
    tol=1e-10;

    for g=1:nGroups
        bins=sortrows(profiles(groups==g,:),'r_over_R_low');
        if hasDuration, duration(g)=bins.displacement_duration(1); end
        % Approximate C as constant in its reported bin and use only the
        % portion of each bin inside the fixed integration range.
        low=max(bins.r_over_R_low,rangeR(1));
        high=min(bins.r_over_R_high,rangeR(2));
        keep=high>low+tol;
        low=low(keep); high=high(keep);
        y=bins.direction_correlation(keep);
        n=bins.n_frames_with_pairs(keep);
        supported=isfinite(y) & n>=minSamples;
        nBins(g)=numel(y);
        nSupportedBins(g)=nnz(supported);
        if isempty(y), continue; end
        minObserved(g)=min(n);
        coversRange=abs(low(1)-rangeR(1))<=tol && abs(high(end)-rangeR(2))<=tol ...
            && all(abs(low(2:end)-high(1:end-1))<=tol);
        if ~coversRange, continue; end
        if ~all(supported)
            status(g)="insufficient_bin_support";
            continue;
        end
        area(g)=sum(y.*(high-low));
        status(g)="resolved";
    end

    T=table(composition,replicate,phase,area, ...
        repmat(rangeR(1),nGroups,1),repmat(rangeR(2),nGroups,1), ...
        nBins,nSupportedBins,minObserved,repmat(minSamples,nGroups,1),duration,status, ...
        'VariableNames',{'composition','replicate','phase','integrated_directional_correlation_over_R', ...
        'r_over_R_low','r_over_R_high','n_bins','n_supported_bins','minimum_samples_observed', ...
        'minimum_samples_required','displacement_duration','status'});
    writetable(T,fullfile(outputDir,'crossing_integrated_directional_correlation.csv'));
    heading=sprintf('Common separation range: %g-%g R | valid / total replicates | %d samples per bin minimum', ...
        rangeR,minSamples);
    plot_phase_scatter(T,unique(string(profiles.composition),'stable'), ...
        unique(string(profiles.phase),'stable'),"integrated_directional_correlation_over_R", ...
        'Integrated directional correlation, L_{int}/R',heading, ...
        fullfile(outputDir,'crossing_integrated_directional_correlation.png'));
end

function plot_phase_comparisons(lengths,speeds,compositions,outputDir)
    phases=["Before","After","Late"];
    if ~isempty(lengths)
        plot_phase_scatter(lengths,compositions,phases,"xi_over_R", ...
            'Correlation length \xi/R','1/e crossing of the phase-averaged correlation | valid / total replicates', ...
            fullfile(outputDir,'crossing_correlation_length_by_phase.png'));
    end
    if ~isempty(speeds)
        allPairs=speeds(string(speeds.pair_type)=="All pairs",:);
        plot_phase_scatter(allPairs,compositions,phases,"mean_pair_speed", ...
            'Mean speed (simulation length / time)', ...
            'Mean speed across all particles | valid / total replicates', ...
            fullfile(outputDir,'crossing_speed_by_phase.png'));
    end
end

function plot_phase_scatter(T,compositions,phases,metric,yLabel,heading,path)
    fig=figure('Color','w','Position',[30 30 1380 460]);
    tl=tiledlayout(fig,1,numel(phases),'TileSpacing','compact','Padding','compact');
    colors=lines(numel(compositions));
    score=T.(metric);
    rowPhases=string(T.phase);
    rowCompositions=string(T.composition);
    finiteScores=score(isfinite(score));
    limits=[min([0;finiteScores]) max([0;finiteScores])];
    padding=max(diff(limits)*0.08,0.15);
    for phase=1:numel(phases)
        ax=nexttile(tl); hold(ax,'on');
        yline(ax,0,':','Color',[0.6 0.6 0.6],'HandleVisibility','off');
        labels=strings(size(compositions));
        for c=1:numel(compositions)
            use=rowPhases==phases(phase) & rowCompositions==compositions(c);
            y=score(use & isfinite(score));
            labels(c)=sprintf('%s (%d/%d)',compositions(c),numel(y),nnz(use));
            if isempty(y), continue; end
            offset=zeros(size(y));
            if numel(y)>1, offset=linspace(-0.18,0.18,numel(y))'; end
            scatter(ax,c+offset,y,24,colors(c,:),'filled');
            plot(ax,c+[-0.24 0.24],repmat(mean(y),1,2),'-','Color',colors(c,:), ...
                'LineWidth',1.8);
        end
        title(ax,phases(phase)); box(ax,'off');
        xlim(ax,[0.5 numel(compositions)+0.5]);
        ylim(ax,limits+[-padding padding]);
        xticks(ax,1:numel(compositions)); xticklabels(ax,labels); xtickangle(ax,30);
        ylabel(ax,yLabel);
    end
    title(tl,heading);
    safe_export(fig,path);
end

function [metrics,speeds]=measure_temporal_metrics(r,composition,rep,seed,p,rangeR)
    duration=p.correlationDisplacementTime;
    tol=1e-10;
    [t0,t1,dp,xy]=sample_displacement_windows(r,p);
    tm=(t0+t1)/2;
    n=numel(t0);
    [i,j]=find(triu(true(p.nParticles),1));
    pairTypes=["All pairs";"Red-Red";"Red-Green";"Red-Black"; ...
        "Green-Green";"Green-Black";"Black-Black"];
    typePairs=[1 1;1 2;1 3;2 2;2 3;3 3];
    cellType=r.cellType(:);
    types=sort([cellType(i),cellType(j)],2);
    inGroup=[true(numel(i),1),all(reshape(types,[],1,2)==reshape(typePairs,1,[],2),3)];
    edges=p.correlationEdgesR(:);
    centers=(edges(1:end-1)+edges(2:end))/2;
    weights=max(0,min(edges(2:end),rangeR(2))-max(edges(1:end-1),rangeR(1)));
    useBin=weights>0;
    nTypes=numel(pairTypes);
    speed=nan(n,nTypes); speedRange=speed;
    pairCount=zeros(n,nTypes); rangeCount=pairCount;
    xi=nan(n,1); bracket=nan(n,2); status=strings(n,1);
    area=nan(n,1); support=zeros(n,1); directionPairs=zeros(n,1);

    for k=1:n
        pos=reshape(xy(k,:),p.nParticles,2);
        displacement=reshape(dp(k,:),p.nParticles,2);
        [curve,counts,distance,d]=radial_direction_sample(pos,displacement,i,j,p);
        occupied=counts>0;
        [xi(k),bracket(k,:),status(k)]=first_decay_crossing(centers,curve);
        support(k)=nnz(occupied(useBin));
        directionPairs(k)=sum(counts(useBin));
        if all(occupied(useBin)), area(k)=sum(curve(useBin).*weights(useBin)); end

        pairSpeed=(d(i)+d(j))/(2*duration);
        inRange=distance>=rangeR(1) & distance<=rangeR(2);
        for q=1:nTypes
            take=inGroup(:,q);
            rangeTake=take & inRange;
            speed(k,q)=mean(pairSpeed(take));
            speedRange(k,q)=mean(pairSpeed(rangeTake));
            pairCount(k,q)=nnz(take);
            rangeCount(k,q)=nnz(rangeTake);
        end
    end

    tc=r.firstContactTime;
    before=t0>=tc-p.correlationWindow-tol & t1<=tc+tol;
    after=t0>=tc-tol & t1<=tc+p.correlationWindow+tol;
    late=t0>=p.lateCorrelationRange(1)-tol & t1<=p.lateCorrelationRange(2)+tol;
    keys=table(repmat(composition,n,1),repmat(rep,n,1),repmat(seed,n,1), ...
        (1:n)',t0,t1,tm,tm-tc,repmat(tc,n,1),before,after,late, ...
        'VariableNames',{'composition','replicate','seed','window_id','time_start', ...
        'time_end','time_mid','time_from_first_contact','first_contact_time', ...
        'in_before','in_after','in_late'});
    metrics=[keys table(speed(:,1),speedRange(:,1),xi,status,bracket(:,1),bracket(:,2), ...
        area,support,repmat(nnz(useBin),n,1),directionPairs, ...
        repmat(rangeR(1),n,1),repmat(rangeR(2),n,1), ...
        'VariableNames',{'mean_pair_speed','mean_pair_speed_in_range','xi_over_R','xi_status', ...
        'bracket_low_r_over_R','bracket_high_r_over_R','integrated_directional_correlation_over_R', ...
        'n_supported_bins','n_integration_bins','n_pairs_with_valid_direction_in_range', ...
        'r_over_R_low','r_over_R_high'})];
    speeds=repmat(keys,nTypes,1);
    speeds.pair_type=repelem(pairTypes,n);
    speeds.mean_pair_speed=speed(:);
    speeds.mean_pair_speed_in_range=speedRange(:);
    speeds.n_pairs=pairCount(:);
    speeds.n_pairs_in_range=rangeCount(:);
    speeds.r_over_R_low=repmat(rangeR(1),height(speeds),1);
    speeds.r_over_R_high=repmat(rangeR(2),height(speeds),1);
end

function T=summarize_temporal_replicates(metrics,speeds)
    names=["Before","After","Late"];
    flags=["in_before","in_after","in_late"];
    pairTypes=unique(speeds.pair_type,'stable');
    [groups,composition,replicate,seed]=findgroups(metrics.composition,metrics.replicate,metrics.seed);
    rows=cell(numel(seed),numel(names),numel(pairTypes));
    for g=1:numel(seed)
        run=metrics(groups==g,:);
        pairRun=speeds(speeds.seed==seed(g) & speeds.composition==composition(g) ...
            & speeds.replicate==replicate(g),:);
        for phase=1:numel(names)
            windows=run.(flags(phase));
            S=run(windows,:);
            for q=1:numel(pairTypes)
                P=pairRun(pairRun.(flags(phase)) & pairRun.pair_type==pairTypes(q),:);
                xi=NaN; area=NaN; nXi=NaN; nArea=NaN;
                if pairTypes(q)=="All pairs"
                    xi=mean(S.xi_over_R,'omitnan');
                    area=mean(S.integrated_directional_correlation_over_R,'omitnan');
                    nXi=nnz(isfinite(S.xi_over_R));
                    nArea=nnz(isfinite(S.integrated_directional_correlation_over_R));
                end
                rows{g,phase,q}=table(composition(g),replicate(g),seed(g),names(phase),pairTypes(q), ...
                    mean(P.mean_pair_speed,'omitnan'),mean(P.mean_pair_speed_in_range,'omitnan'), ...
                    xi,area,nnz(windows),nnz(isfinite(P.mean_pair_speed)), ...
                    nnz(isfinite(P.mean_pair_speed_in_range)),nXi,nArea, ...
                    'VariableNames',{'composition','replicate','seed','phase','pair_type', ...
                    'mean_pair_speed','mean_pair_speed_in_range','mean_xi_over_R', ...
                    'mean_integrated_directional_correlation_over_R','n_windows', ...
                    'n_windows_with_speed','n_windows_with_speed_in_range','n_windows_with_xi', ...
                    'n_windows_with_integrated_correlation'});
            end
        end
    end
    T=vertcat(rows{:});
end

function plot_temporal_comparison(metrics,speeds,compositions,duration,rangeR,outputDir)
    colors=lines(numel(compositions));
    pairTypes=unique(speeds.pair_type,'stable');
    fig=figure('Color','w','Position',[30 30 1400 840]);
    tl=tiledlayout(fig,3,3,'TileSpacing','compact','Padding','compact');
    for q=1:numel(pairTypes)
        ax=nexttile(tl);
        plot_temporal_series(ax,speeds(speeds.pair_type==pairTypes(q),:), ...
            compositions,colors,"mean_pair_speed_in_range");
        title(ax,pairTypes(q)); ylabel(ax,'Mean pair speed');
        if q==1
            lg=legend(ax,'Orientation','horizontal');
            lg.Layout.Tile='north';
        end
    end
    title(tl,sprintf('Pair speed | %g time unit displacement | separations %g-%g R',duration,rangeR));
    safe_export(fig,fullfile(outputDir,'crossing_temporal_pair_speed.png'));

    fig=figure('Color','w','Position',[30 30 1100 430]);
    tl=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
    ax=nexttile(tl);
    plot_temporal_series(ax,metrics,compositions,colors,"xi_over_R");
    ylabel(ax,'Correlation length \xi/R'); title(ax,'1/e crossing');
    lg=legend(ax,'Orientation','horizontal');
    lg.Layout.Tile='north';
    ax=nexttile(tl);
    plot_temporal_series(ax,metrics,compositions,colors,"integrated_directional_correlation_over_R");
    ylabel(ax,'Integrated directional correlation, L_{int}/R');
    title(ax,sprintf('Fixed range %g-%g R',rangeR));
    title(tl,sprintf('Direction correlation over time | %g time unit displacement',duration));
    safe_export(fig,fullfile(outputDir,'crossing_temporal_correlation.png'));
end

function plot_temporal_series(ax,T,compositions,colors,variable)
    hold(ax,'on');
    times=unique(T.time_mid);
    for c=1:numel(compositions)
        S=T(T.composition==compositions(c),:);
        values=S.(variable);
        avg=nan(size(times)); sem=avg;
        for k=1:numel(times)
            y=values(S.time_mid==times(k));
            y=y(isfinite(y));
            if ~isempty(y), avg(k)=mean(y); end
            if numel(y)>1, sem(k)=std(y)/sqrt(numel(y)); end
        end
        plot(ax,times,avg,'o-','Color',colors(c,:),'LineWidth',1.15,'MarkerSize',3, ...
            'DisplayName',compositions(c));
        errorbar(ax,times,avg,sem,'LineStyle','none','Color',colors(c,:), ...
            'HandleVisibility','off','CapSize',2);
    end
    xlabel(ax,'Simulation time (window midpoint)'); box(ax,'off');
end


function [curve,counts,distance,magnitude]=radial_direction_sample(pos,displacement,i,j,p)
    magnitude=vecnorm(displacement,2,2);
    unitDirection=displacement./max(magnitude,eps);
    distance=vecnorm(pos(i,:)-pos(j,:),2,2)/p.particleRadius;
    edges=p.correlationEdgesR(:);
    nBins=numel(edges)-1;
    bin=discretize(distance,edges);
    dotProduct=sum(unitDirection(i,:).*unitDirection(j,:),2);
    use=isfinite(bin) & magnitude(i)>1e-12 & magnitude(j)>1e-12;
    counts=accumarray(bin(use),ones(nnz(use),1),[nBins 1]);
    sums=accumarray(bin(use),dotProduct(use),[nBins 1]);
    occupied=counts>0;
    curve=nan(nBins,1);
    curve(occupied)=sums(occupied)./counts(occupied);
end

function [frames,summary]=measure_pack_size(r,composition,rep,seed,p)
    n=numel(r.time);
    nPacks=zeros(n,1);
    meanSize=nan(n,1);
    largest=zeros(n,1);
    inPacks=zeros(n,1);
    cutoff=p.packCutoffR*p.particleRadius;

    for k=1:n
        pos=reshape(r.posHistory(k,:,:),p.nParticles,2);
        distance=hypot(pos(:,1)-pos(:,1)',pos(:,2)-pos(:,2)');
        neighbors=triu(distance<=cutoff,1);
        membership=conncomp(graph(neighbors,'upper'));
        sizes=accumarray(membership(:),1);
        sizes=sizes(sizes>=2);
        nPacks(k)=numel(sizes);
        inPacks(k)=sum(sizes);
        if ~isempty(sizes)
            meanSize(k)=mean(sizes);
            largest(k)=max(sizes);
        end
    end

    tc=r.firstContactTime;
    fraction=inPacks/p.nParticles;
    frames=table(repmat(composition,n,1),repmat(rep,n,1),repmat(seed,n,1), ...
        r.time,r.time-tc,nPacks,meanSize,largest,inPacks,fraction,repmat(p.packCutoffR,n,1), ...
        'VariableNames',{'composition','replicate','seed','time','time_from_first_contact', ...
        'n_packs','mean_pack_size','largest_pack_size','n_particles_in_packs', ...
        'fraction_in_packs','neighbor_cutoff_over_R'});

    phases=["Before";"After";"Late"];
    bounds=[tc-p.correlationWindow tc; tc tc+p.correlationWindow; p.lateCorrelationRange];
    [speedStart,speedEnd,displacements]=sample_displacement_windows(r,p);
    nParticles=p.nParticles;
    particleSpeed=hypot(displacements(:,1:nParticles),displacements(:,nParticles+1:end)) ...
        /p.correlationDisplacementTime;
    windowMeanSpeed=mean(particleSpeed,2);
    avgSize=nan(numel(phases),1);
    avgSpeed=avgSize;
    nSpeedWindows=zeros(numel(phases),1);
    avgPackCount=avgSize;
    avgFraction=avgSize;
    sampledStart=avgSize;
    sampledEnd=avgSize;
    nFrames=zeros(numel(phases),1);
    nFramesWithPacks=nFrames;
    tol=1e-10;
    for q=1:numel(phases)
        speedUse=speedStart>=bounds(q,1)-tol & speedEnd<=bounds(q,2)+tol;
        nSpeedWindows(q)=nnz(speedUse);
        avgSpeed(q)=mean(windowMeanSpeed(speedUse));
        use=r.time>=bounds(q,1)-tol & r.time<=bounds(q,2)+tol;
        if phases(q)=="Before", use=use & r.time<tc-tol; end
        times=r.time(use);
        nFrames(q)=numel(times);
        nFramesWithPacks(q)=nnz(nPacks(use)>0);
        if isempty(times), continue; end
        avgSize(q)=mean(meanSize(use),'omitnan');
        avgPackCount(q)=mean(nPacks(use));
        avgFraction(q)=mean(fraction(use));
        sampledStart(q)=times(1);
        sampledEnd(q)=times(end);
    end
    nPhases=numel(phases);
    summary=table(repmat(composition,nPhases,1),repmat(rep,nPhases,1),repmat(seed,nPhases,1), ...
        phases,repmat(tc,nPhases,1),sampledStart,sampledEnd,avgSize,avgPackCount,avgFraction, ...
        nFrames,nFramesWithPacks,repmat(p.packCutoffR,nPhases,1), ...
        avgSpeed,nSpeedWindows,repmat(p.correlationDisplacementTime,nPhases,1), ...
        'VariableNames',{'composition','replicate','seed','phase','first_contact_time', ...
        'sampled_time_start','sampled_time_end','mean_pack_size','mean_n_packs', ...
        'mean_fraction_in_packs','n_frames','n_frames_with_packs','neighbor_cutoff_over_R', ...
        'mean_speed','n_speed_windows','speed_displacement_duration'});
end

function [startTimes,endTimes,displacement,midpointPositions]=sample_displacement_windows(r,p)
    duration=p.correlationDisplacementTime;
    startTimes=(0:floor(r.time(end)-duration+1e-10))';
    endTimes=min(startTimes+duration,r.time(end));
    positions=reshape(r.posHistory,numel(r.time),2*p.nParticles);
    displacement=interp1(r.time,positions,endTimes,'linear') ...
        -interp1(r.time,positions,startTimes,'linear');
    if nargout>=4
        midpointPositions=interp1(r.time,positions,(startTimes+endTimes)/2,'linear');
    end
end
