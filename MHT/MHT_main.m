close all; 
clear all;
clc;

% Data loading (original input file)
load(['..\data\simulation_detect_result.mat']);
addpath('..\')

measure_loc = target_loc;   % Keep the original variable name.
% target_num assumed available as in original workspace
% target_loc_pred not used until we compute predictions from track states

% MHT parameters
params.maxHypotheses = 50;      % Maximum number of retained global hypotheses
params.kBest = 3;               % Top candidates per track, including missed detections
params.gateThreshold = 9;       % Mahalanobis gate (chi-square threshold near 9, about 3 sigma squared)
params.Pd = 0.95;               % Probability of detection for scoring detections and misses
params.R = diag([0.05,0.05]);   % Measurement noise covariance
params.F = eye(6);              % Placeholder; the prediction step constructs its own transition matrix
params.Q = diag([0.01,0.01,0.01,0.01,0.01,0.01]); % Example process noise covariance
params.P0_pos = 1.0;            % Initial position covariance for new tracks
params.P0_vel = 1.0;            % Initial velocity covariance for new tracks
dt = 8e-3; % if you know actual dt, set it
cm = 1;

% Track management thresholds
pause_threshold = 20;   % Original comment: delete when if_pause > 10.
confirm_threshold = 6; % Original comment: delete when if_begin < 10 and if_pause > 0.

% Initialize MHT tracks from the first-frame measurements
% data frames
nFrames = size(measure_loc,2);

% Hypothesis struct:
% hypothesis.tracks = array of track structs
% hypothesis.logWeight = log weight (score)
% track struct fields: id, x (6x1 state), P (6x6 cov), history (2 x T), if_pause, if_begin, start_frame
hypotheses = {};  % start with empty until frame1 init

nextTrackID = 1;
history_location = {}; % collect histories for plotting later

% helper matrices
H = [1 0 0 0 0 0; 0 1 0 0 0 0];

% ---------------- main frame loop ----------------
for t = 1:nFrames
    % collect measurements at frame t: measure_loc is cell {m,frame} => vector [x;y]
    measList = {};
    for m = 1:target_num(t)
        % safety check
        if isempty(measure_loc{m,t}), continue; end
        measList{end+1} = measure_loc{m,t}(:); % 2x1
    end
    M = numel(measList);

    if t == 1
        % initialize one hypothesis with tracks created from all measurements
        hyp.tracks = [];
        hyp.logWeight = 0;
        for i = 1:M
            z = measList{i};
            tr.id = nextTrackID; nextTrackID = nextTrackID + 1;
            % initialize 6D state: [x; y; vx; vy; 0; 0] (last two kept zero if unused)
            tr.x = zeros(6,1);
            tr.x(1:2) = z;
            tr.P = diag([params.P0_pos, params.P0_pos, params.P0_vel, params.P0_vel, 1, 1]);
            tr.history = nan(2, nFrames);
            tr.history(:,t) = z;
            tr.if_pause = 0;
            tr.if_begin = 1;
            tr.start_frame = t;
            tr.alive = true;
            hyp.tracks = [hyp.tracks; tr];
        end
        hypotheses = {hyp};
        continue;
    end

    % For t>1: expand each hypothesis
    newHyps = {};
    for hidx = 1:length(hypotheses)
        parent = hypotheses{hidx};
        tracks = parent.tracks;
        % For each track compute gating and candidate list (measurement indices + missed)
        Tn = length(tracks);
        candidates = cell(Tn,1); % each cell: struct array {measIdx, loglike, isMissed}
        [tracks, candidates] = mht_track_candidates(tracks, measList, M, Tn, dt, H, params);
        partials = mht_build_assignments(parent, candidates, M, Tn, params);
        [newHyps, nextTrackID] = mht_update_hypotheses(newHyps, nextTrackID, ...
            partials, tracks, measList, M, Tn, H, params, t, nFrames, pause_threshold, confirm_threshold);
    end % parent hypotheses

    % If no hypothesis was created (edge case), keep previous hypotheses (avoid empty)
    if isempty(newHyps)
        newHyps = hypotheses;
    end

    % merge hypotheses with same (or very similar) track sets might be beneficial, but skip for simplicity
    % prune newHyps to top params.maxHypotheses by logWeight
    weights = cellfun(@(hh) hh.logWeight, newHyps);
    [~, ord] = sort(weights, 'descend');
    keepN = min(params.maxHypotheses, numel(newHyps));
    hypotheses = newHyps(ord(1:keepN));

    % choose MAP hypothesis as working hypothesis for outputs
    [~, bestIdx] = max(cellfun(@(hh) hh.logWeight, hypotheses));
    bestHyp = hypotheses{bestIdx};

    % produce location and target_loc_pred and history to match original expected outputs
    [location, target_loc_pred, P_out, history_location] = mht_output_tracks(bestHyp, dt, H, params);

    % Optional: display frame result (you can copy original plotting code here if desired)
    % For speed avoid plotting in this core loop.
    figure(129);
    set(gcf,'Name','track_result','Color','w');
    imagesc(image_x,image_y,(abs(PCF(:,:,t))));
    colormap(jet); axis normal; 
    set(gca,'YDir','normal','fontsize',16,'fontname','Times New Roman');
    xlabel('\itx\rm/m','fontsize',16,'fontname','Times New Roman'); 
    ylabel('\ity\rm/m','fontsize',16,'fontname','Times New Roman');
    hold on;
    for i_loc = 1:length(history_location) 
        if length(find(~isnan(history_location{i_loc}(1,:)))) < 10
            continue
        end
        
        trace(cm).position = history_location{i_loc}(1:2,:); cm = cm+1;
        seen = containers.Map('KeyType', 'double', 'ValueType', 'logical');
        keep = true(size(trace));
        for i = numel(trace):-1:1
            pos = trace(i).position;
            % Find the first non-NaN value.
            first_val = pos(find(~isnan(pos), 1, 'first'));
            
            if isempty(first_val) || isKey(seen, first_val)
                keep(i) = false;  % Discard all-NaN or previously seen entries.
            else
                seen(first_val) = true;
            end
        end
    
        trace = trace(keep);
        for iii = 1:length(trace)
        plot(trace(iii).position(1,2:end),trace(iii).position(2,2:end),'LineWidth',1);
        end
    end
    hold off;

end % frame loop

%% Remove redundant tracks
seen = containers.Map('KeyType', 'double', 'ValueType', 'logical');
keep = true(size(trace));
for i = numel(trace):-1:1
    pos = trace(i).position;
    % Find the first non-NaN value.
    first_val = pos(find(~isnan(pos), 1, 'first'));
    
    if isempty(first_val) || isKey(seen, first_val)
        keep(i) = false;  % Discard all-NaN or previously seen entries.
    else
        seen(first_val) = true;
    end
end

trace = trace(keep);

%% Compute tracking metrics
% Read the ground-truth trajectories.
gt_trajs = target1;  % Use target1 as the ground truth.
est_trajs = {};

% Collect estimated trajectories.
for i = 1:length(trace)
    est_trajs{end+1} = trace(i).position;
end

% Compute all metrics.
metrics = compute_tracking_metrics(gt_trajs, est_trajs, ...
    'Alpha', 0.5, ...
    'AlphaRange', 0.1:0.1:1.0, ...
    'OSPA_c', 1.5, ...
    'OSPA_p', 2);