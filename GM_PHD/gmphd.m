close all; 
clear all;
clc;

%% Load input data

load(['..\data\simulation_detect_result.mat']);
addpath('..\')
% Use target_loc and target_num as measurement inputs.
measure_loc = target_loc;

%% Configure the filter and tracker
% GM-PHD parameters
params.Ps = 0.99;
params.Pd = 0.95;
params.clutter_intensity = 1e-4;
params.w_birth = 0.6;
params.mergeThreshold = 4;
params.pruneThreshold = 1e-4;
params.maxComponents = 500;
params.extractWeightTh = 0.3;
params.dt = 8e-3;
% Constant-velocity motion model
F = [1 0 params.dt 0;
     0 1 0 params.dt;
     0 0 1 0;
     0 0 0 1];
Q = diag([0.01,0.01,0.05,0.05]);
% Measurement model
H = [1 0 0 0; 0 1 0 0];
R = diag([0.05, 0.05]);

% Track management parameters
track_params.new_track_confirm_frames = 6;
track_params.max_missed_frames = 20;
track_params.init_P = diag([1,1,1,1]);
track_params.min_track_length = 15;
cm = 1;

% Merge and extraction settings
extract_spatial_gate = 1.0;

% Visualization settings
display_on = true;

%% Initialize the filter and tracks

gm_components = {};
nextTrackID = 1;

% Track records store state, covariance, visibility, and history.
% id, state (4x1), P (4x4), history (2 x nFrames), lastVisibleFrame, consecutiveInvisible, totalVisibleCount, confirmed(boolean)
tracks = [];

nFrames = size(measure_loc,2);


history_location = cell(0);

%% Run GM-PHD frame by frame
for k = 1:nFrames


    % Read the current frame's measurements as rows of [x, y].
    Z = [];
    if exist('target_num','var') && ~isempty(target_num)
        Nm = target_num(k);
    else
        Nm = 0;
    end
    for m = 1:Nm
        if isempty(measure_loc{m,k}), continue; end
        z = measure_loc{m,k}(:)';
        Z = [Z; z]; %#ok<AGROW>
    end
    gm_components = gmphd_predict_and_birth(gm_components, Z, F, Q, params);
    gm_components = gmphd_update(gm_components, Z, H, R, params);
    [gm_components, meas_extract] = gmphd_reduce_and_extract(gm_components, params);
    [tracks, nextTrackID] = gmphd_manage_tracks(tracks, nextTrackID, ...
        meas_extract, F, Q, H, R, track_params, extract_spatial_gate, nFrames, k);


    % Display the current frame and record track snapshots.
    if display_on
        figure(1); clf;
        set(gcf,'Name','track_result','Color','w');

        if exist('PCF','var')
            imagesc(image_x, image_y, abs(PCF(:,:,min(k,end)))/max(max(abs(PCF(:,:,1)))));
        else
            imagesc(zeros(100)); set(gca,'YDir','normal');
        end
        hold on;
        colormap(jet); axis normal; 
        set(gca,'YDir','normal','fontsize',16,'fontname','Times New Roman');
        xlabel('\itx\rm/m','fontsize',16,'fontname','Times New Roman'); 
        ylabel('\ity\rm/m','fontsize',16,'fontname','Times New Roman');
    
        colors = lines(max(1,length(tracks)));
        for ti = 1:length(tracks)
            hist = tracks(ti).history;
            if isempty(hist), continue; end
            valid = ~isnan(hist(1,:));
            plot(hist(1,valid), hist(2,valid), '-', 'Color', colors(mod(ti-1,size(colors,1))+1,:), 'LineWidth', 1.2);

            plot(tracks(ti).state(1), tracks(ti).state(2), 's', 'MarkerFaceColor', colors(mod(ti-1,size(colors,1))+1,:), 'MarkerEdgeColor','k');
            trace_save(cm).position = tracks(ti).history; cm = cm+1;
        end

    end

end % end for each frame


%% Remove redundant track snapshots
seen = containers.Map('KeyType', 'double', 'ValueType', 'logical');
keep = true(size(trace_save));
for i = numel(trace_save):-1:1
    pos = trace_save(i).position;

    first_val = pos(find(~isnan(pos), 1, 'first'));
    
    if isempty(first_val) || isKey(seen, first_val)
        keep(i) = false;
    else
        seen(first_val) = true;
    end
end

trace = trace_save(keep);

%% Compute tracking metrics

gt_trajs = target1;
est_trajs = {};


for i = 1:length(trace)
    est_trajs{end+1} = trace(i).position;
end


metrics = compute_tracking_metrics(gt_trajs, est_trajs, ...
    'Alpha', 0.5, ...
    'AlphaRange', 0.1:0.1:1.0, ...
    'OSPA_c', 1.5, ...
    'OSPA_p', 2);

