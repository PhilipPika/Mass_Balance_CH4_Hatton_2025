%% 
% Results might vary from the published figure, as the boudnary conditions are set
% to vary randomly each time the script is run. A seed number for the published figure
% was not saved. 

clc; clear;close all
rng(33)
addpath(genpath('~/Documents/SurfDrive/30-39_Research/35_MATLAB/Add-Ons/colormaps'))
% Define input arrays
OCt4000 = 0.6;
a_grid = 1;
nu_grid = 1;
area_total = 1; % in km^2
depth = 1; % in m
% area_array = 1; % Different ages to evaluate
age_past = 4200;

% Define the vectors
n_combi = 55;
vec1(:,1) = logspace(-3, 3, n_combi );       % a_grid
vec2(:,1) = logspace(-3, 0, n_combi );       % nu_grid
vec3(:,1) = logspace(log10(0.001), log10(.1), n_combi );      % area_total (million km^2)
vec4(:,1) = linspace(1*6e6,100*600e6, n_combi );        % depth (m)

% Shuffle each vector
randIdx1 = randperm(length(vec1));
randIdx2 = randperm(length(vec2));
randIdx3 = randperm(length(vec3));
randIdx4 = randperm(length(vec4));
inputTable = array2table([vec1(randIdx1), vec2(randIdx2), vec3(randIdx3), vec4(randIdx4)], ...
    'VariableNames', ...
    {'a_grid', 'nu_grid', 'cOM', 'volume'});

inputTable.nu_grid(1:5)
% Define the function call for each row
CH4_flux = rowfun(@(cOM, a_grid, nu_grid, volume) ...
      fcalc_CH4(OCt4000, a_grid, nu_grid, volume), ...
      inputTable, ...
      'InputVariables', {'cOM', 'a_grid', 'nu_grid', 'volume'}, ...
      'OutputVariableName', 'CH4_flux');

% Combine results into the original table
resultTable = [inputTable, CH4_flux];
resultTable.k = resultTable.nu_grid./resultTable.a_grid;
resultTable.volume = resultTable.volume * 1e-9;
% Display the result
disp(resultTable);

% myFigure;
bubblechart(resultTable,...
    'k','CH4_flux','cOM','volume',...
    'MarkerEdgeColor',[.5 .5 .5])
hc = colorbar;colormap(cmocean('deep'))
hc.Label.String = 'Catchment sediment volume [km^3]';
% clim([1 100])

bubblelegend('OM concentration [wt%]','Location','southeast','Style','telescopic')
bubblesize([9 40]); %bubblelim([1 600])
set(gca,'xScale','log'); set(gca,'yScale','log')

xlabel('OM reactivity [yr^{-1}]');
ylabel('Potenital lateral CH_4 export [t yr^{-1}]')
axis tight
line([min(xlim) max(xlim)],[6.3 6.3],'Color','k','LineWidth',2)
line([min(xlim) max(xlim)],[2.78 2.78],'Color',[.5 .5 .5],'LineWidth',2)
line([min(xlim) max(xlim)],[9.3 9.3],'Color',[.5 .5 .5],'LineWidth',2)

grid on; grid minor; box on

set(gcf,'Position', [575 338 989 572])
hold on
% GLG2019
y_shade = [2.78 2.78 9.3 9.3]; % Y coordinates for the shaded area
xlims = get(gca, 'XLim'); % Get the current x-axis limits
x_shade_y = [xlims(1) xlims(2) xlims(2) xlims(1)]; % X coordinates spanning the entire x-axis
% Plot the shaded area for the y-direction
fill(x_shade_y, y_shade, [1 0.9 0.9], 'EdgeColor', 'none', 'FaceAlpha', 0.5);

bubblechart(resultTable,...
    'k','CH4_flux','cOM','volume',...
    'MarkerEdgeColor',[.5 .5 .5])

hold off
hl=legend('','','','','Lamarche-Gagnon et al., 2019',...
    '','','Location','southwest');title(hl,'Lateral CH_4 export range')
% dockAllFigures
exportgraphics(gcf, 'Future_CH4_Flux_bubbles_May2025_OMvar.png');
exportgraphics(gcf, 'Future_CH4_Flux_bubbles_May2025_OMvar.pdf');

%%
function CH4_t4000_t_per_year = fcalc_CH4(cOM_today_in, a_grid, nu_grid, volume_sed)
% Inputs
% OCt4000 :: OM content today [wt%]
% a_grid :: RCM a [yrs]
% nu_grid :: RCM nu [-]
% age_past :: [yrs]
% volume :: catchment area [m3]

% Constants
sediment_density = 2.0; % g/cm^3
porosity = 0.6; % [-]
mol_weight_OC = 12; % g/mol
age_today = 4000; % years
age_future = 4200;

% Derived parameters
% area_total_m = area_total_km * 1e6;   % m^2
% volume_sed = depth .* area_total_m';  % Layer volume [m^3]

% Calculating today
cOM_today = cOM_today_in / 100 * sediment_density / ...
    mol_weight_OC * 1e6 * (1 - porosity); % [mol/m^3]

% Calculating past
rcm_for_past = ((a_grid ./ (a_grid + age_today)).^nu_grid); % [-]
cOM_past = cOM_today ./ rcm_for_past; % [mol/m^3]

% Calculating future
k_future = nu_grid ./ (a_grid + age_future); % [1/yr]
cOM_future = cOM_past * ((a_grid ./ (a_grid + age_future)).^nu_grid);

% Future Methane generation
dCH4_dt = 1/2 .* cOM_future *  k_future; % CH4 production rate [mol/m^3/yr]

% CH4 flux calculation
CH4_t4000_per_year = volume_sed .* dCH4_dt; % [mol/yr]
CH4_t4000_t_per_year = CH4_t4000_per_year * 16 / 1e6; % [t CH4/yr]
% CH4_t4000_t_per_year = 0.1 * CH4_t4000_t_per_year;

% % dOMdt = k_future .* cOM_past; % [mol/m^3/yr]
% % cOM_future = cOM_past - (dOMdt * age_future); % [mol/m^3]

end
