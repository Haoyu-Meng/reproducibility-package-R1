close all;
clear all;
clc;
c = 3e8;
load('..\data\simulation_detect_result.mat');
addpath('..\')

%% parameters
global f0 B lambda d_an xa ya
f0 = 1.9e9;
B = 0.512e9;
lambda = c/(f0+B/2);
d_an = 0.71;
xa = image_x;
ya = image_y;

%% tracking setting
num_PRT = size(target_loc,2);

% Initialize tracks
ini_trace = struct('trace_id',0, ...  1. Identification：id
               'begin_prt',0, ...  1. Identification：begin
               'total_prt',0, ...  1. Identification：total
               'end_prt',0, ...  1. Identification：end
               'success_association_num',0, ...  2. Tracking quality：SA
               'consecutive_loss_num',0, ...  2. Tracking quality：CU
               'lifetime',0, ...  2. Tracking quality：lifetime
               'KCF_model',[], ...  3. Image：TA
               'KCF_alpha',[], ...  3. Image：FP
               'now_state','initial', ...  4. States：IS
               'relation_other',0, ... 4. States：IR
               'position',[]); % 4. States: position   

trace = ini_trace;

for i_prt = 1:num_PRT

%% 1. detection result
if target_num(i_prt) == 0
    measure = [];
else
    measure = target_loc(1:target_num(i_prt),i_prt);
end
image = squeeze(PCF(:,:,i_prt)); image = abs(mat2gray(abs(image))-1)*255;

%% 2. data association
association_martix = data_association(measure,trace,image);
if trace(end).trace_id == 0
    index_trace = [];
else 
    index_trace = 1:length(trace);
end
if isempty(measure)
    index_measure = [];
else
    index_measure = 1:length(measure);
end

%% 3. intersection trajectory
for i_t = 1:length(trace)
    if ~strcmpi(trace(i_t).now_state,'IS')
        continue;
    end
    if ~ismember(i_t,index_trace)
        continue;
    end

    % find trajectory
    trace1 = trace(i_t);
    trace2 = trace(trace1.relation_other);

    % find measurement
    if ~isempty(measure)
        [~,target11] = find(association_martix(i_t,:));
        [~,target2] = find(association_martix(trace1.relation_other,:));
        target = union(target11,target2);
    else
        target = [];
    end

    index_trace = setdiff(index_trace,[i_t,trace1.relation_other]);
    index_measure = setdiff(index_measure,target);

    if length(target) <= 1
        % 3.1 The number of targets matched by the two trajectories is ≤ 1, indicating that the two trajectories are still intersection
        trace1 = KCF_track(trace1,image,measure(target));
        trace2 = KCF_track(trace2,image,measure(target));

        if trace1.total_prt >= trace2.total_prt
            trace1.total_prt = trace1.total_prt+1;
            trace1.success_association_num = trace1.success_association_num+1;
            trace1.consecutive_loss_num = 0;
            trace1.end_prt = i_prt;

            trace2.total_prt = trace2.total_prt+1;
            trace2.consecutive_loss_num = trace2.consecutive_loss_num+1;
            trace2.end_prt = i_prt;
            if trace2.consecutive_loss_num > 50
                trace2.now_state = 'END';
                trace2.position = trace2.position(:,1:end-50);
                trace1.now_state = 'RUN';
            end
        else
            trace2.total_prt = trace2.total_prt+1;
            trace2.success_association_num = trace2.success_association_num+1;
            trace2.consecutive_loss_num = 0;
            trace2.end_prt = i_prt;

            trace1.total_prt = trace1.total_prt+1;
            trace1.consecutive_loss_num = trace1.consecutive_loss_num+1;
            trace1.end_prt = i_prt;
            if trace1.consecutive_loss_num > 50
                trace1.now_state = 'END';
                trace1.position = trace1.position(:,1:end-50);
                trace2.now_state = 'RUN';
            end
        end

    else   
        % seperation
        [prediction_trace1,fit1] = bezier_prediction(trace1.position);
        [prediction_trace2,fit2] = bezier_prediction(trace2.position);
        [trace1_match,trace2_match] = data_reassociation(target,measure,prediction_trace1,prediction_trace2);
        trace1 = KCF_track(trace1,image,measure(target(trace1_match)));
        trace2 = KCF_track(trace2,image,measure(target(trace2_match)));

        % update trajectory 1
        trace1.total_prt = trace1.total_prt+1;
        trace1.success_association_num = trace1.success_association_num+1;
        trace1.consecutive_loss_num = 0;
        trace1.end_prt = i_prt;
        if trace1.total_prt > 30
            temp = 30;
        else
            temp = trace(i_t).total_prt;
        end
        trace1.lifetime = (temp-trace1.consecutive_loss_num)/30;
        trace1.now_state = 'RUN';
        trace1.relation_other = 0;

        % update trajectory 2
        trace2.total_prt = trace2.total_prt+1;
        trace2.success_association_num = trace2.success_association_num+1;
        trace2.consecutive_loss_num = 0;
        trace2.end_prt = i_prt;
        if trace2.total_prt > 30
            temp = 30;
        else
            temp = trace(i_t).total_prt;
        end
        trace2.lifetime = (temp-trace2.consecutive_loss_num)/30;
        trace2.now_state = 'RUN';
        trace2.relation_other = 0;
    end

trace(trace(i_t).relation_other) = trace2;
trace(i_t) = trace1;

end

%% 4. normal trajectory
[t1,t2] = find(association_martix & (sum(association_martix,2) == 1) & (sum(association_martix,1) == 1));
for i_up = 1:length(t1)
    i_t = t1(i_up);  
    i_m = t2(i_up);  
    if ~ismember(i_t,index_trace) || ~ismember(i_m,index_measure)
        continue;
    end
    index_trace = setdiff(index_trace,i_t);
    index_measure = setdiff(index_measure,i_m);

    % updata
    trace(i_t).success_association_num = trace(i_t).success_association_num+1;
    trace(i_t).consecutive_loss_num = 0;
    trace(i_t).total_prt = trace(i_t).total_prt+1;
    trace(i_t).end_prt = i_prt;
    if trace(i_t).total_prt > 30
        temp = 30;
    else
        temp = trace(i_t).total_prt;
    end
    trace(i_t).lifetime = (temp-trace(i_t).consecutive_loss_num)/30;
    if trace(i_t).lifetime > 0.3
        trace(i_t).now_state = 'RUN';
    end

    trace(i_t) = KCF_track(trace(i_t),image,measure(i_m));

end

%% 5. intersection generate
inter_target = find( sum(association_martix,1) > 1 );
for i_im = 1:length(inter_target)
if ~ismember(inter_target(i_im),index_measure)
        continue;
end
index_measure = setdiff(index_measure,inter_target(i_im));
inter_trace = find(association_martix(:,inter_target(i_im)));

UB_trace = [];
for i_it = 1:length(inter_trace)
    if ~ismember(inter_trace(i_it),index_trace)
        inter_trace = setdiff(inter_trace,inter_trace(i_it));
        continue;
    end
    index_trace = setdiff(index_trace,inter_trace(i_it));
    if strcmpi(trace(inter_trace(i_it)).now_state,'UB')
        UB_trace = [UB_trace inter_trace(i_it)];
    end
end
if length(UB_trace) ~= length(inter_trace) && ~isempty(UB_trace)
    trace(UB_trace).now_state = 'END';
    inter_trace = setdiff(inter_trace,UB_trace);
elseif length(UB_trace) == length(inter_trace)
    index_temp = 1; lifetime = trace(UB_trace(1)).lifetime;
    for i_ub = 2:length(UB_trace)
        if lifetime < trace(UB_trace(i_ub)).lifetime
            trace(UB_trace(index_temp)).now_state = 'END';
            index_temp = i_ub; lifetime = trace(UB_trace(i_ub)).lifetime;
        else
            trace(UB_trace(i_ub)).now_state = 'END';
        end
    end
    inter_trace = UB_trace(index_temp);
end

if length(inter_trace) == 1
    trace(inter_trace) = KCF_track(trace(inter_trace),image,measure(inter_target(i_im)));
    trace(inter_trace).success_association_num = trace(inter_trace).success_association_num+1;
    trace(inter_trace).consecutive_loss_num = 0;
    trace(inter_trace).total_prt = trace(inter_trace).total_prt+1;
    trace(inter_trace).end_prt = i_prt;
    if trace(inter_trace).total_prt > 30
        temp = 30;
    else
        temp = trace(inter_trace).total_prt;
    end
    trace(inter_trace).lifetime = (temp-trace(inter_trace).consecutive_loss_num)/30;
elseif length(inter_trace) > 1
    for i_it = 1:length(inter_trace)
        index_inter_trace = inter_trace(i_it);
        trace(index_inter_trace) = KCF_track(trace(index_inter_trace),image,measure(inter_target(i_im)));
        trace(index_inter_trace).success_association_num = trace(index_inter_trace).success_association_num+1;
        trace(index_inter_trace).consecutive_loss_num = 0;
        trace(index_inter_trace).total_prt = trace(index_inter_trace).total_prt+1;
        trace(index_inter_trace).end_prt = i_prt;
        if trace(index_inter_trace).total_prt > 30
            temp = 30;
        else
            temp = trace(index_inter_trace).total_prt;
        end
        trace(index_inter_trace).lifetime = (temp-trace(index_inter_trace).consecutive_loss_num)/30;
        trace(index_inter_trace).now_state = 'IS';
        trace(index_inter_trace).relation_other = setdiff(inter_trace,index_inter_trace);
    end
end

end

%% 6. unassociated trajectory update
for i_dt = 1:length(index_trace)
    if strcmpi(trace(index_trace(i_dt)).now_state,'UB')
        trace(index_trace(i_dt)).now_state = 'END';
        continue;
    end
    if strcmpi(trace(index_trace(i_dt)).now_state,'END')
        continue;
    end
    
    trace(index_trace(i_dt)) = KCF_track(trace(index_trace(i_dt)),image,[]);

    trace(index_trace(i_dt)).consecutive_loss_num = ...
                trace(index_trace(i_dt)).consecutive_loss_num+1;
    trace(index_trace(i_dt)).total_prt = trace(index_trace(i_dt)).total_prt+1;
    trace(index_trace(i_dt)).end_prt = i_prt;
    if trace(index_trace(i_dt)).total_prt > 30
        temp = 30;
    else
        temp = trace(index_trace(i_dt)).total_prt;
    end
    trace(index_trace(i_dt)).lifetime = (temp-trace(index_trace(i_dt)).consecutive_loss_num)/30;

    if trace(index_trace(i_dt)).consecutive_loss_num > 5
        trace(index_trace(i_dt)).now_state = 'END';
        trace(index_trace(i_dt)).position = trace(index_trace(i_dt)).position(:,1:end-5);
    end
end

%% 7. new trajectory generated
for i_dm = 1:length(index_measure) 
    miss_measure = measure{index_measure(i_dm)};
    association_martix(:,index_measure(i_dm)) = 0;

    if trace(end).trace_id ~= 0
        trace(length(trace)+1) = ini_trace;
    end
    trace(end).trace_id = length(trace);
    trace(end).begin_prt = i_prt;
    trace(end).total_prt = 1;
    trace(end).end_prt = i_prt;

    trace(end).success_association_num = 1;
    trace(end).lifetime = 1/30;

    trace(end).now_state = 'UB';
    trace(end).relation_other = 0;
    trace(end).position = miss_measure';

    trace = new_trace(miss_measure,trace,image);
end

%% 8. figure
figure(20251117); 
set(gcf,'Name','track_result','Color','w');
imagesc(image_x,image_y,(abs(PCF(:,:,i_prt))));title(['prt = ' num2str(i_prt)]);
colormap(jet); axis normal; 
set(gca,'YDir','normal','fontsize',16,'fontname','Times New Roman');
xlabel('azimuth/m','fontsize',16,'fontname','Times New Roman'); 
ylabel('range/m','fontsize',16,'fontname','Times New Roman');

hold on;
for i_t = 1:length(trace)
    condition1 = strcmpi(trace(i_t).now_state,'RUN') && trace(i_t).lifetime > 0.66;
    condition2 = strcmpi(trace(i_t).now_state,'IS');
    if condition1 || condition2
        plot(trace(i_t).position(1,:),trace(i_t).position(2,:),...
             'LineWidth',1);
        plot(trace(i_t).position(1,end),trace(i_t).position(2,end),...
             'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'red');
    end
end
hold off;

end

%% metrics calculated
gt_trajs = target1;
est_trajs = {};

for i = 1:length(trace)
    if trace(i).success_association_num > 15
        est_trajs{end+1} = trace(i).position;
    end
end

metrics = compute_tracking_metrics(gt_trajs, est_trajs, ...
    'Alpha', 0.5, ...
    'AlphaRange', 0.1:0.1:1.0, ...
    'OSPA_c', 1.5, ...
    'OSPA_p', 2);

