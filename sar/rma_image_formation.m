% Range Migration Algorithm (RMA) image formation.
%
% Consumes sif.mat written by sar_preprocess.m and renders the focused 2D
% SAR image. The chain is: range window -> cross-range FFT -> matched
% filter -> Stolt interpolation -> 2D inverse FFT.
%
% RMA reference: Carrara, Goodman & Majewski, "Spotlight Synthetic Aperture
% Radar Signal Processing Algorithms", ch. 10. Adapted from the MIT IAP 2011
% radar course (G. L. Charvat).

scene   = load('sif.mat');
sif     = scene.sif;
delta_x = scene.delta_x;
Rs      = scene.Rs;
Kr      = scene.Kr;
kstart  = scene.kstart;
kstop   = scene.kstop;

fprintf('kstart = %.4f, kstop = %.4f, Rs = %.2f m\n', kstart, kstop, Rs);
set(0, 'defaultaxesfontsize', 13);

c        = 3E8;
FT_PER_M = 1 / 0.3048;
zpad     = 2048;    % cross-range FFT length after zero padding
n_stolt  = 1024;    % uniform Ky grid points

cr_ft = [-80, 80];                     % crossrange extent to display
dr_ft = [1 + Rs * FT_PER_M, 200];      % downrange extent to display

%% Range window ----------------------------------------------------------
% Taper along fast time so the finite sweep does not ring out into range
% sidelobes.
n_range = size(sif, 2);
sif = sif .* (0.5 + 0.5 * cos(2 * pi * ((1:n_range) - n_range/2) / n_range));

%% Cross-range FFT -------------------------------------------------------
% Zero pad the aperture, centred, to interpolate the cross-range spectrum
% onto a finer Kx grid than 20 physical positions would otherwise give.
padded = zeros(zpad, n_range);
offset = round((zpad - size(sif, 1)) / 2);
padded(offset + 1:offset + size(sif, 1), :) = sif;

S  = fftshift(fft(padded, [], 1), 1);
Kx = linspace(-pi/delta_x, pi/delta_x, zpad);

%% Matched filter --------------------------------------------------------
% Removes the range curvature of a point scatterer at the scene centre, so
% targets near Rs collapse to a point. Where Kr^2 < Kx^2 the wave is
% evanescent and contributes no phase.
fprintf('Matched filter...\n');
phi_mf = Rs * sqrt(max(Kr.^2 - (Kx.').^2, 0));
S_mf   = S .* exp(1j * phi_mf);
clear S phi_mf padded;

%% Stolt interpolation ---------------------------------------------------
% Resamples the (Kx, Kr) data onto a uniform (Kx, Ky) grid so that a plain
% 2D inverse FFT focuses the image. This is what makes RMA exact rather
% than approximate over a wide aperture.
fprintf('Stolt interpolation onto %d uniform Ky points...\n', n_stolt);
Ky_even = linspace(kstart, kstop, n_stolt);
S_st    = zeros(zpad, n_stolt);
for ii = 1:zpad
    Ky_row      = sqrt(max(Kr.^2 - Kx(ii)^2, 0));
    S_st(ii, :) = interp1(Ky_row, S_mf(ii, :), Ky_even, 'linear', 0);
end
S_st(isnan(S_st)) = 1E-30;
clear S_mf;

S_st = S_st .* (0.5 + 0.5 * cos(2 * pi * ((1:n_stolt) - n_stolt/2) / n_stolt));

%% Inverse FFT to image space --------------------------------------------
fprintf('2D inverse FFT...\n');
v = ifft2(S_st, size(S_st, 1) * 4, size(S_st, 2) * 4);

bw        = c * (kstop - kstart) / (4 * pi);
max_range = (c * n_stolt / (2 * bw)) * FT_PER_M;
fprintf('Max unambiguous range: %.1f ft\n', max_range);

S_image = fliplr(rot90(v));

%% Crop to the display window --------------------------------------------
aperture_ft = zpad * delta_x * FT_PER_M;
dr_idx = round((dr_ft / max_range) * size(S_image, 1));
cr_idx = round(((cr_ft + aperture_ft/2) / aperture_ft) * size(S_image, 2));
dr_idx = max(1, min(dr_idx, size(S_image, 1)));
cr_idx = max(1, min(cr_idx, size(S_image, 2)));

image_crop = S_image(dr_idx(1):dr_idx(2), cr_idx(1):cr_idx(2));
crossrange = linspace(cr_ft(1), cr_ft(2), size(image_crop, 2));

% Downrange axis is referenced to the radar, so shift by Rs to put the
% antenna at 0 ft.
downrange = linspace(-dr_ft(1), -dr_ft(2), size(image_crop, 1)) + Rs * FT_PER_M;

% Compensate the R^(3/2) two-way spreading loss so distant returns are not
% swamped by near ones.
image_crop = image_crop .* (abs(downrange(:) * 0.3048) .^ (3/2));
image_db   = 20 * log10(abs(image_crop) + 1e-30);

%% Display ---------------------------------------------------------------
figure(1);
imagesc(crossrange, downrange, image_db, ...
        [max(image_db(:)) - 40, max(image_db(:))]);
colormap('default');
title('SAR Image');
xlabel('Crossrange (ft)');
ylabel('Downrange (ft)');
axis equal;
cbar = colorbar;
set(get(cbar, 'Title'), 'String', 'dB', 'fontsize', 13);
print(gcf, '-djpeg100', 'sar_image.jpg');
