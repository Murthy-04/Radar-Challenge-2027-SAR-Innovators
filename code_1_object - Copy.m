%Prasanna Kumar
%WSI
% Constants
c = physconst('LightSpeed'); % Speed of light

% Defining Object Parameters
max_range = 100; % Maximum range
object_range = 50; % Object range
range_resolution = 1; % Range resolution
refractive_index_1 = 1; % Refractive index for first object
refractive_index_2 = 0.8; % Refractive index for second object
refractive_index_3 = 0.5; % Refractive index for third object
refractive_index_4 = 0.3; % Refractive index for fourth object
background_refractive_index = 0;

% Radar Derived parameters
fc = 25e9; % Carrier frequency
B = c / (2 * range_resolution); % Chirp bandwidth
Tchirp = 5.5 * 2 * (max_range / c); % Chirp time
slope = B / Tchirp; % Chirp slope

% Settings of Grid Parameters
Nd = 101; % Number of range bins
Nr = 101; % Number of Doppler bins

grid_size = Nd; % Total grid size
%SYNRF
t = linspace(0, Nd * Tchirp, grid_size);
step_sizex = 0.4; % Step size along X-axis
step_sizey = 0.1; % Step size along Y-axis
grid_centerx = 0; % X-coordinate of grid center
grid_centery = 0; % Y-coordinate of grid center

% Initialize arrays for scanning areas
scanning_areas = cell(1, 2);
for i = 1:2
    scanning_areas{i} = zeros(grid_size, grid_size);
end
%SYNRF
% Create four objects
object1_shape = [20, 20]; % Object 1 shape (width, height)
object2_shape = [20, 20]; % Object 2 shape (width, height)
object3_shape = [20, 20]; % Object 3 shape (width, height)
object4_shape = [20, 20]; % Object 4 shape (width, height)

% Set the positions of objects in each scanning area
object1_posx = 20; % Position for object 1
object1_posy = 20; % Position for object 1
object2_posx = 20; % Position for object 2
object2_posy = 60; % Position for object 2
object3_posx = 50; % Position for object 3
object3_posy = 20; % Position for object 3
object4_posx = 50; % Position for object 4
object4_posy = 60; % Position for object 4

% Place objects in scanning areas
for j = 1:2
    % Object 1
    if object1_posx + object1_shape(1) - 1 <= grid_size && ...
       object1_posy + object1_shape(2) - 1 <= grid_size && ...
       object1_posx >= 1 && object1_posy >= 1
        scanning_areas{j}(object1_posx:object1_posx+object1_shape(1)-1, ...
            object1_posy:object1_posy+object1_shape(2)-1) = refractive_index_1;
    else
        disp('Object 1 exceeds scanning area boundary.');
    end

    % Object 2
    if object2_posx + object2_shape(1) - 1 <= grid_size && ...
       object2_posy + object2_shape(2) - 1 <= grid_size && ...
       object2_posx >= 1 && object2_posy >= 1
        scanning_areas{j}(object2_posx:object2_posx+object2_shape(1)-1, ...
            object2_posy:object2_posy+object2_shape(2)-1) = refractive_index_2;
    else
        disp('Object 2 exceeds scanning area boundary.');
    end

    % Object 3
    if object3_posx + object3_shape(1) - 1 <= grid_size && ...
       object3_posy + object3_shape(2) - 1 <= grid_size && ...
       object3_posx >= 1 && object3_posy >= 1
        scanning_areas{j}(object3_posx:object3_posx+object3_shape(1)-1, ...
            object3_posy:object3_posy+object3_shape(2)-1) = refractive_index_3;
    else
        disp('Object 3 exceeds scanning area boundary.');
    end
%SYNRF
    % Object 4
    if object4_posx + object4_shape(1) - 1 <= grid_size && ...
       object4_posy + object4_shape(2) - 1 <= grid_size && ...
       object4_posx >= 1 && object4_posy >= 1
        scanning_areas{j}(object4_posx:object4_posx+object4_shape(1)-1, ...
            object4_posy:object4_posy+object4_shape(2)-1) = refractive_index_4;
    else
        disp('Object 4 exceeds scanning area boundary.');
    end
end
%wsi
% Plot scanning areas
figure;
for i = 1:2
    subplot(2, 1, i);
    set(gcf, 'Color', 'w'); % Set figure background color to white
    imagesc(scanning_areas{i});
    title(['Scanning Area ', num2str(i)]);
    xlabel('X-axis');
    ylabel('Y-axis');
    colorbar;
end

% Initialize combined object shapes
combined_objects = zeros(grid_size, grid_size);

% Add objects from each scanning area to combined object shapes
for i = 1:2
    combined_objects = combined_objects + scanning_areas{i};
end
%Murthy
% Normalize combined object shapes
combined_objects = combined_objects / max(combined_objects(:));

% Display combined object shapes
figure;
set(gcf, 'Color', 'w'); % Set figure background color to white
imagesc(combined_objects);
title('Combined Object Shapes');
xlabel('X-axis');
ylabel('Y-axis');
colorbar;

% Initialize final images for reconstruction
final_images = zeros(2, grid_size, grid_size);
%wsi
% Reconstruction for each scanning area
for k = 1:2
    Mix = zeros(grid_size, grid_size);
    for x = 1:grid_size
        for y = 1:grid_size
            R = sqrt((x - grid_centerx)^2 + (y - grid_centery)^2 + object_range^2);

            Tx = exp(1j * (2 * pi * (fc * t(y) + (slope * t(y)^2) / 2) * R));
            Rx = exp(1j * (2 * pi * (fc * (t(y) - 2 * max_range / c) + (slope * (t(y) - 2 * max_range / c)^2) / 2) * R));

            % Calculate Mix for current frequency
            Mix(x, y) = Mix(x, y) + scanning_areas{k}(x, y) * Tx * Rx;
        end
    end

    % Calculate 2D FFT
    S = fft2(Mix);
    final_images(k, :, :) = abs(ifft2(S ./ fft2(exp(1j * 2 * pi * fc * t))));
end
%Murthy
% Normalize final images
final_images = final_images / max(final_images(:));

% Display final images
figure;
for k = 1:2
    set(gcf, 'Color', 'w'); % Set figure background color to white
    subplot(2, 1, k);
    imagesc(squeeze(final_images(k, :, :)));
    title(['Reconstructed Image for Scanning Area ', num2str(k)]);
    xlabel('X-axis');
    ylabel('Y-axis');
    colorbar;
end

% Combined reconstructed image
combined_image = sum(final_images, 1);
combined_image = squeeze(combined_image);

% Normalize combined image
combined_image = combined_image / max(combined_image(:));
%SYNRF
% Display combined image
figure;
set(gcf, 'Color', 'w'); % Set figure background color to white
imagesc(combined_image);
title('Combined Reconstructed Image');
xlabel('X-axis');
ylabel('Y-axis');
colorbar;
%wsi
% Display combined object shapes and reconstructed image
figure;
subplot(1, 2, 1);
set(gcf, 'Color', 'w'); % Set figure background color to white
imagesc(combined_objects);
title('Combined Object Shapes');
xlabel('X-axis');
ylabel('Y-axis');
colorbar;
%SYNRF
subplot(1, 2, 2);
set(gcf, 'Color', 'w'); % Set figure background color to white
imagesc(combined_image);
title('Combined Reconstructed Image');
xlabel('X-axis');
ylabel('Y-axis');
colorbar;
