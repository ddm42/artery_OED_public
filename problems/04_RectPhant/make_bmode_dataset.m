x% Making bmode dataset

clc; clear;


% Macbook Air
addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

data_folder_MC = fullfile(data_folder,"VerasonicsCode_MayoInternData","a");
data_folder_MC = string(data_folder_MC{1}(1:end-1));

% Figure saving setup
problem_filename = "RectPhant";
figure_folder = fullfile(data_folder,problem_filename,"make_bmode_dataset");
[status,msg,msgID] = mkdir(figure_folder);

f1 = "IQDataSW20250616T103209.mat";
f2 = "IQDataSW20250616T112030.mat";
f3 = "IQDataSW20250617T145335.mat";
f4 = "IQDataSW20250617T152624.mat";

f1s = load(fullfile(data_folder_MC,f1));
f2s = load(fullfile(data_folder_MC,f2));
f3s = load(fullfile(data_folder_MC,f3));
f4s = load(fullfile(data_folder_MC,f4));

IQ = f1s.IQDataS(:,:,end);
IQ(:,:,2) = f2s.IQDataS(:,:,end);
IQ(:,:,3) = f3s.IQDataS(:,:,end);
IQ(:,:,4) = f4s.IQDataS(:,:,end);

% compute image dimensions
[NS,NL,~] = size(IQ);
c = 1540; % m/s
fdem = 5e6; % Hz
lambda = c/fdem;
dx = 0.5*lambda;
dz = 0.5*lambda;
x = 0:dx:dx*(NL-1);
x = x-mean(x);
z = dz:dz:dz*NS;

% save(fullfile(data_folder,"MayoDataOED","IQDataset"),"IQ","x","z")

%% Plot four consecutive images
bmode_images = abs(IQ); % Convert IQ to magnitude for display

% Calculate global colorbar range for the four images
global_min = inf;
global_max = -inf;
for i = 1:4
    img_data = bmode_images(:,:,i);
    global_min = min(global_min, min(img_data(:)));
    global_max = max(global_max, max(img_data(:)));
end

% Create figure with four horizontal tiles
figure(1);
for i = 1:4
    subplot(1, 4, i);
    imagesc(x*1000, z*1000, bmode_images(:,:,i));
    colorbar;
    xlabel('Lateral (mm)');
    ylabel('Axial (mm)');
    title(sprintf('B-mode Image %d',i));
    axis ij;
    
    % Set consistent colorbar range
    clim([global_min, global_max]);
end
sgtitle(sprintf('Original Four B-mode Images'));

% Save figure 1
saveas(gcf,fullfile(figure_folder,'original_bmode_images.png'))

%% Filter IQ images to z_range=[5,42]mm
z_range = [0.005, 0.042]; % Convert mm to m
z_indices = find(z >= z_range(1) & z <= z_range(2));

% Filter IQ data and z vector
IQ = IQ(z_indices, :, :);
z = z(z_indices);

% Update dimensions
[NS, NL, ~] = size(IQ);

%% Repeat Figure 1 with red rectangle showing kept depths
% Use original IQ data before filtering for display
original_IQ = f1s.IQDataS(:,:,end);
original_IQ(:,:,2) = f2s.IQDataS(:,:,end);
original_IQ(:,:,3) = f3s.IQDataS(:,:,end);
original_IQ(:,:,4) = f4s.IQDataS(:,:,end);

original_bmode_images = abs(original_IQ);
original_z = dz:dz:dz*size(original_IQ,1);

% Calculate global colorbar range for the four original images
global_min = inf;
global_max = -inf;
for i = 1:4
    img_data = original_bmode_images(:,:,i);
    global_min = min(global_min, min(img_data(:)));
    global_max = max(global_max, max(img_data(:)));
end

% Create figure with four horizontal tiles and red rectangles
figure(3);
for i = 1:4
    subplot(1, 4, i);
    imagesc(x*1000, original_z*1000, original_bmode_images(:,:,i));
    colorbar;
    xlabel('Lateral (mm)');
    ylabel('Axial (mm)');
    title(sprintf('B-mode Image %d with Kept Region',i));
    axis ij;
    
    % Set consistent colorbar range
    clim([global_min, global_max]);
    
    % Add red rectangle around kept depth range
    hold on;
    x_rect = [min(x*1000), max(x*1000), max(x*1000), min(x*1000), min(x*1000)];
    y_rect = [z_range(1)*1000, z_range(1)*1000, z_range(2)*1000, z_range(2)*1000, z_range(1)*1000];
    plot(x_rect, y_rect, 'r-', 'LineWidth', 2);
    hold off;
end
sgtitle(sprintf('Original Four B-mode Images with Kept Depth Range (%.1f-%.1f mm)', z_range(1)*1000, z_range(2)*1000));

% Save figure 3
saveas(gcf,fullfile(figure_folder,'original_bmode_with_kept_region.png'))

%% making more samples by splitting each image
IQ_split = [];
num_splits = floor(NS/8);

for img_idx = 1:size(IQ,3)
    for split_idx = 1:num_splits
        start_row = (split_idx-1)*8 + 1;
        end_row = split_idx*8;
        IQ_chunk = IQ(start_row:end_row, :, img_idx);
        IQ_split = cat(3, IQ_split, IQ_chunk);
    end
end

z = .025+ (0:dz:7*dz);
[NS_new, NL_new, N_images_new] = size(IQ_split);


IQ = IQ_split;
save(fullfile(data_folder,"MayoDataOED","IQDataset"),"IQ","x","z")

%% Plot four images
image_iv = [1,10,20,30]; % Starting image index
bmode_images = abs(IQ); % Convert IQ to magnitude for display

% Calculate global colorbar range for the four images
global_min = inf;
global_max = -inf;
for i = image_iv
    img_data = bmode_images(:,:,i);
    global_min = min(global_min, min(img_data(:)));
    global_max = max(global_max, max(img_data(:)));
end

% Create figure with four horizontal tiles
figure(2);
for i = 1:length(image_iv)
    subplot(1, 4, i);
    imagesc(x*1000, z*1000, bmode_images(:,:,image_iv(i)));
    colorbar;
    xlabel('Lateral (mm)');
    ylabel('Axial (mm)');
    title(sprintf('B-mode Image %d', image_iv(i)));
    axis ij;
    
    % Set consistent colorbar range
    clim([global_min, global_max]);
end
sgtitle(sprintf('Four B-mode Images'));

% Save figure 2
saveas(gcf,fullfile(figure_folder,'split_bmode_images.png'))

%% Figure 4: Split Comparison Demonstration
% TOGGLE: Set which split to demonstrate (1 to num_splits)
demo_split_number = round(num_splits/2)+12;  % Default: middle split

% Get original full image (always use first image)
original_full_bmode = abs(original_IQ(:, :, 1));
original_z_full = dz:dz:dz*size(original_IQ,1);

% Calculate split parameters
split_start_idx_in_filtered = (demo_split_number-1)*8 + 1;
split_end_idx_in_filtered = split_start_idx_in_filtered + 7;

% Map to original image indices
filtered_start_idx = z_indices(1);
split_start_idx_in_original = filtered_start_idx + split_start_idx_in_filtered - 1;
split_end_idx_in_original = filtered_start_idx + split_end_idx_in_filtered - 1;

% Get split image and depths
split_bmode = abs(IQ_split(:, :, demo_split_number));
split_start_depth = original_z_full(split_start_idx_in_original);
split_end_depth = original_z_full(split_end_idx_in_original);

% Verification
original_region = original_full_bmode(split_start_idx_in_original:split_end_idx_in_original, :);
data_match = isequal(split_bmode, original_region);
max_diff = max(abs(split_bmode(:) - original_region(:)));

fprintf('\n=== SPLIT COMPARISON VERIFICATION ===\n');
fprintf('Demo split number: %d/%d\n', demo_split_number, num_splits);
fprintf('Split depth range: %.1f - %.1f mm\n', split_start_depth*1000, split_end_depth*1000);
fprintf('Data match: %s (max diff: %.6f)\n', string(data_match), max_diff);

% Create figure
figure(4);

% Left: Original full image with red rectangle
subplot(1, 2, 1);
imagesc(x*1000, original_z_full*1000, original_full_bmode);
colorbar;
xlabel('Lateral (mm)');
ylabel('Axial (mm)');
title('Original Full Image');
axis ij;

% Add red rectangle
hold on;
x_rect = [min(x*1000), max(x*1000), max(x*1000), min(x*1000), min(x*1000)];
y_rect = [split_start_depth*1000, split_start_depth*1000, split_end_depth*1000, split_end_depth*1000, split_start_depth*1000];
plot(x_rect, y_rect, 'r-', 'LineWidth', 2);
hold off;

% Right: Split image at correct depth position
subplot(1, 2, 2);
imagesc(x*1000, [split_start_depth, split_end_depth]*1000, split_bmode);
colorbar;
xlabel('Lateral (mm)');
ylabel('Axial (mm)');
title(sprintf('Split %d (%.1f-%.1f mm)', demo_split_number, split_start_depth*1000, split_end_depth*1000));
axis ij;

% Consistent colorbars
cmin = min([min(original_full_bmode(:)), min(split_bmode(:))]);
cmax = max([max(original_full_bmode(:)), max(split_bmode(:))]);
subplot(1, 2, 1); clim([cmin, cmax]);
subplot(1, 2, 2); clim([cmin, cmax]);

sgtitle('Image Splitting Demonstration');
saveas(gcf,fullfile(figure_folder,'image_splitting_comparison.png'))
