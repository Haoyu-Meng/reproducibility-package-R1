clc;
close all;
clear all;

load(['..\data\simulation_detect_result.mat']);
addpath('..\')

radar_image = PCF;

% RKCF parameters and original defaults
params.padding = 1.6;               % Padding around the target
params.output_sigma_factor = 1/10;  % Spatial bandwidth relative to target size
params.sigma = 0.2;                 % Gaussian kernel bandwidth
params.lambda = 1.4e-2;             % Regularization parameter
params.interp_factor = 0.0016;      % Model interpolation factor
params.area_sz = [100,100];         % Window size in pixels
params.expand_attempts = 1;         % Maximum number of bounding-box expansion attempts
params.visualize = true;            % Enable plotting

% Initialize tracking
Resolution = image_x(2) - image_x(1);
frame = size(radar_image, 3);

ttt = zeros(target_num(1),2);
for ii = 1:target_num(1)
    ttt(ii,1) = round((target_loc{ii,1}(1)-image_x(1))/(image_x(2)-image_x(1)));
    ttt(ii,2) = round((target_loc{ii,1}(2)-image_y(1))/(image_y(2)-image_y(1)));
end
params.initial_positions = ttt;

Nt = size(params.initial_positions,1); % Number of initial targets
% Allocate the track structure.
for tt = 1:Nt
    trace(tt).id = tt;
    trace(tt).position = nan(frame,2);
end




for tt = 1:Nt

% Allocate the original result arrays.
positions = nan(frame, 2, 3);           % third dim used by original code as indices [,:,2] used
rect_position_save = nan(frame, 4, 3);
theta_degree = nan(frame,1);
theta_rotation = nan(frame,1);

% diagnostics
diagnostics.params = params;
diagnostics.positions = [];
diagnostics.rects = [];
diagnostics.theta_degree = [];
diagnostics.theta_rotation = [];

% Start timing.
time = 0;
tic();

% RKCF tracking loop
for K = 1:frame

    % Initialize on the first frame.
    if K == 1
        [pos, target_sz, sz, yf, cos_window] = sakcf_initialize( ...
            params, tt, image_x, image_y, radar_image);
        alphaf = [];
        model_x = [];
    end
    theta_degree(K) = sakcf_shape_angle(radar_image, K, pos, params, image_x, image_y);
    [pos, alphaf, model_x, theta_rotation(K)] = sakcf_update( ...
        radar_image, K, pos, sz, cos_window, yf, alphaf, model_x, ...
        theta_degree(K), theta_degree(max(1,K-1)), params, image_x, image_y);


    % Save the position in the original result layout.
    positions(K,:,2) = [image_x(pos(1)), image_y(pos(2))];

    % Convert the plotting rectangle to image coordinates.
    rect_position = [(pos([1,2]) - target_sz([1,2])/2), target_sz([1,2])];
    rect_position(1) = max(1, rect_position(1));
    rect_position(2) = max(1, rect_position(2));
    rect_position_save(K,:,2) = [image_x(round(rect_position(1))), image_y(round(rect_position(2))), rect_position(3) * Resolution, rect_position(4) * Resolution];

    % Record diagnostics.
    diagnostics.positions = [diagnostics.positions; positions(K,:,2)];
    diagnostics.rects = [diagnostics.rects; rect_position_save(K,:,2)];
    diagnostics.theta_degree = [diagnostics.theta_degree; theta_degree(K)];
    diagnostics.theta_rotation = [diagnostics.theta_rotation; theta_rotation(K)];

    % Plot the tracking result.
    if params.visualize
        figure(1);
        imagesc(image_x, image_y, abs(radar_image(:,:,K)) / max(max(abs(radar_image(:,:,K)))));
        hold on;
        rect_handle = rectangle('Position', rect_position_save(K,:,2), 'EdgeColor', 'r', 'LineWidth', 1);
        plot(positions(1:K,1,2), positions(1:K,2,2));
        xlabel('X/m', 'FontSize', 16); ylabel('Y/m', 'FontSize', 16);
        set(gca, 'YDir', 'normal', 'FontSize', 16);
        txt = ['Frame ' num2str(K)];
        text(2, 17.5, txt, 'color', 'w', 'FontSize', 20);
        hold off;
        drawnow;
    end

end % for K

time = time + toc();

% Store the trajectory and diagnostics.
trace(tt).position = positions(:,:,2)';
trace(tt).diagnostics = diagnostics;

end

%% Compute tracking metrics
% Read the ground-truth trajectories.
gt_trajs = target1;  % Use target1 as ground truth.
est_trajs = {};

% Collect the estimated trajectories.
for i = 1:length(trace)
    est_trajs{end+1} = trace(i).position;
end

% Compute the evaluation metrics.
metrics = compute_tracking_metrics(gt_trajs, est_trajs, ...
    'Alpha', 0.5, ...
    'AlphaRange', 0.1:0.1:1.0, ...
    'OSPA_c', 1.5, ...
    'OSPA_p', 2);

