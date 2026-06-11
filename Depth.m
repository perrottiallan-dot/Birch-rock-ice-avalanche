%% 1. Environment initialization and parameter settings
clc; clear; close all;
warning off;

% ---------------------- File Path ----------------------
excel_filename = 'G:\Birch Glacier\data\Lake_Bathymetry.xlsx';
shp_filename   = 'G:\Birch Glacier\data\Barrier_Lake.shp';

% ---------------------- Figure Standard Parameters ----------------------
fig_w_cm = 6.5; 
fig_h_cm = 5.5;    
fs_all = 8; 
font_name = 'Arial';
a4_size = [21.0, 29.7]; 

%% 2. Data processing and gridding
data = readmatrix(excel_filename, 'NumHeaderLines', 1); 
idx_valid = data(:,3) <= 0;
x = data(idx_valid, 1); 
y = data(idx_valid, 2); 
z = data(idx_valid, 3);

res = 400; 
xi = linspace(min(x), max(x), res); 
yi = linspace(min(y), max(y), res);
[X, Y] = meshgrid(xi, yi); 
Z = griddata(x, y, z, X, Y, 'natural');

% Read shapefile or generate boundary
try
    S = shaperead(shp_filename); 
    shp_x = [S.X]; 
    shp_y = [S.Y];
catch
    k = boundary(x, y, 0.8); 
    shp_x = x(k); 
    shp_y = y(k); 
end

% Mask area outside the boundary
in = inpolygon(X, Y, shp_x, shp_y); 
Z(~in) = NaN;

%% 3. Create figure and plot
fig = figure('Color', 'w', 'Units', 'centimeters');
fig.Position = [5, 5, fig_w_cm * 2, fig_h_cm * 2]; 

hold on;
h_img = imagesc(xi, yi, Z); 
set(h_img, 'AlphaData', ~isnan(Z));
set(gca, 'YDir', 'normal', 'Color', 'w');
shading interp; 
colormap(jet); 

z_limit = [floor(min(z)), 0];
caxis(z_limit);

% Dashed grid lines
grid on; 
set(gca, 'GridLineStyle', '--', 'GridColor', [0.3 0.3 0.3], 'GridAlpha', 0.2);

% Contour lines and labels
contour_interval = 10;
[C, h_c] = contour(X, Y, Z, 0:-contour_interval:min(z), ...
    'LineColor', [0.15 0.15 0.15], 'LineWidth', 0.4);
clabel(C, h_c, 'FontSize', 6, 'FontName', font_name, ...
    'Color', [0.1 0.1 0.1], 'LabelSpacing', 200);

% Plot boundary outline
plot(shp_x, shp_y, 'Color', 'k', 'LineWidth', 0.8);

%% 4. Layout optimization
axis image;
set(gca, 'XTick', linspace(min(xi), max(xi), 5), ...
    'YTick', linspace(min(yi), max(yi), 5), ...
    'XTickLabel', [], 'YTickLabel', [], ...
    'LineWidth', 0.8, 'Box', 'on', 'TickDir', 'in');

% Maximize axis within figure
set(gca, 'Position', [0.015, 0.015, 0.97, 0.97]); 

% Horizontal colorbar at bottom
cb = colorbar('Location', 'southoutside'); 
set(cb, 'Units', 'normalized', 'Position', [0.65, 0.18, 0.28, 0.022]); 
cb.FontSize = 6;
cb.FontName = font_name;
cb.TickDirection = 'in';
cb.Box = 'on';
set(cb, 'Ticks', z_limit, 'TickLabels', {num2str(z_limit(1)), '0 m'});

%% 5. North arrow and scale bar
% North arrow (top-right)
nx = xi(1) + (xi(end)-xi(1)) * 0.95; 
ny = yi(1) + (yi(end)-yi(1)) * 0.72; 
as = (yi(end)-yi(1)) * 0.07;
plot([nx, nx], [ny-as, ny], 'k', 'LineWidth', 1);
fill([nx-as*0.2, nx+as*0.2, nx], [ny-as*0.3, ny-as*0.3, ny], 'k');
text(nx, ny-as*1.3, 'N', 'FontSize', 7, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'FontName', font_name);

% Scale bar (bottom-right, 50 m)
deg_dist = 111.32 * cosd(mean(y)); 
sl_deg = 0.05 / deg_dist;

sx = xi(1) + (xi(end)-xi(1)) * 0.80; 
sy = yi(1) + (yi(end)-yi(1)) * 0.18;

plot([sx, sx + sl_deg], [sy, sy], 'k', 'LineWidth', 1);
plot([sx, sx], [sy, sy + as*0.2], 'k', 'LineWidth', 1);
plot([sx + sl_deg, sx + sl_deg], [sy, sy + as*0.2], 'k', 'LineWidth', 1);

text(sx + sl_deg/2, sy + as*0.6, '50 m', 'FontSize', 6, ...
    'HorizontalAlignment', 'center', 'FontName', font_name);

%% 6. Export figure to PDF (vector format)
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', a4_size);
set(fig, 'PaperPosition', [(a4_size(1)-fig_w_cm)/2, ...
    (a4_size(2)-fig_h_cm)/2, fig_w_cm, fig_h_cm]);
exportgraphics(fig, 'Barrier_Lake_Bathymetry.pdf', 'ContentType', 'vector');

fprintf('Processing completed. Figure exported successfully.\n');