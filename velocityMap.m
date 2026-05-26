%% Model Changes in GNSS Velocities
%
% velocityMap.m models GNSS position time series as a superposition of
% different types of signal following Equation (1) in the main text 
%
% -------------------------------------------------------------------------
% 
% %% Required INPUT %%
% stations: Database for Cascadia stations, Coordinates, ENU position,
% sigma_ENU
% steps: Potential step info (collected from NGL) including some additional
% inputs
% EQinfo: Earthquake history of the area (collected from USGS Earthquake
% Catalog
%
% -------------------------------------------------------------------------
% 
% Angikar Roy
% KU Geology
% May 2024
%
% -------------------------------------------------------------------------

close all
clear all

% Set directory
% cd '/Users/aroy_a/Library/CloudStorage/OneDrive-UniversityofKansas/Research/S Cascadia'
% addpath('2014 M6.8/', 'loads/')

% Load the database
load Cascadia_info_May25

% Erase stations of disinterest
stations_org = stations;

% Remove stations likely to be affected by volcanic tremor
load Cascade_volcanoes_coordinates

coordinates_stn = [stations.Lat; stations.Lon]';

% Stations within 15 kms radius
remove_stn = DeleteStation(coordinates_stn,coordinates_vol,15);
stations(remove_stn) = [];


%% Crop time series

% Set the time boundary
lowerT = SCascEQ.year(16); % Jan 2010
upperT = SCascEQ.year(32); % June 2019
%upperT = SCascEQ.year(30); % Jan 2018

% Shortlist stations by geographical and time boundary
limits = [39 43; -126 -121; lowerT upperT]; %[lat lon time]
lengthFrac = [0.8; 4]; %Data gap

stations = ShortlistStation(stations, limits, lengthFrac);


% Crop the time series 
if isfield(stations, 'E') == 0
    for i=1:length(stations)
        stations(i).E = stations(i).data(:,1);
        stations(i).N = stations(i).data(:,2);
        stations(i).U = stations(i).data(:,3);
    end
end

if isfield(stations, 'E') == 1
    for i=1:length(stations)
        cropT = find(stations(i).year>lowerT & stations(i).year<upperT);
        stations(i).year = stations(i).year(cropT);
        stations(i).E = stations(i).E(cropT);
        stations(i).N = stations(i).N(cropT);
        stations(i).U = stations(i).U(cropT);
    end
end


%% Fit the time series

% EQ indices for confirmed velocity change
%ind_eq = [24 28];  % 2014 & 2016 events
ind_eq = [20 24 28];  % 2012, 2014 & 2016 events
SCascEQ.select_eq = ind_eq;

% Choose a model
% model1: initial+velocity+seasonal+offsets
% model2: initial+velocity+seasonal+offsets+velocityChange
% model5: initial+velocity+seasonal+EQ&AOoffsets+ETSoffsets+velocityChange
% model5A: initial+velocity+seasonal+EQ&AOoffsets+ETSoffsets

% ------ Choose the model ------
stations_fit = [];
steps.model_type = 'model2';
stations_fit = fit_trajectoryModel(stations,steps,SCascEQ);


%% Store the results
% Last 3 columns of G correspond to the heaviside ramp function added for
% 2012, 2014 & 2016 events respectively (see imagesc(G) for cross-check)

cont = 1; % for 2014 event
for stn=1:length(stations_fit)
    Stn_name(stn,:) = stations_fit(stn).name;
    lats(stn,:) = stations(stn).Lat;
    lons(stn,:) = stations(stn).Lon;
    del_VE(stn,:) = stations_fit(stn).modelE(end-cont);
    del_VN(stn,:) = stations_fit(stn).modelN(end-cont);
end


% Blacklist Stations for misbehaving
% P158 P168 P316 PSPT => strong N-S component
% P208 P272 => outside Gorda southern terminus
ind_blk = [14 24 37 39 44 86];  % [P158 P168 P208 P272 P316 PSPT]
Stn_name(ind_blk,:) = [];
lats(ind_blk) = [];
lons(ind_blk) = [];
del_VE(ind_blk) = [];
del_VN(ind_blk) = [];


%% Select stations to highlight
% 1.5mm velocity cahnge in north comp for 2014 event
red_stn = find(abs(del_VN)>=2.0e-03);
%red_stn = find(del_VN_2014>=2.0e-03 & del_VE_2016<=-1.5e-03);
l = numel(red_stn);
sprintf('%s stations showing significant velocity change for both events',string(l))

% Stations applied for ETS offset correction
%red_stn = ind_ETS;


%% Make velocity map
load topo_bathy_light.mat

figure; hold on
m_proj('lambert','lons',[-126.4 -121.0],'lat',[5]);
[elevations,lat,lon]=mygrid_sand2([-126.4 -121.0 38.9 43.4]);
m_contourf(lon-360,lat,elevations, -5000:100:5000, 'edgecolor', 'none');

m_quiver([lons; -125.8],[lats; 39.5],[del_VE; 2/1000],[del_VN; 0], 1.2, 'linewidth', 2, 'color', 'blue')
% m_quiver([lons(red_stn)], [lats(red_stn)], [del_VE(red_stn)],[del_VN(red_stn)], ...
%     1, 'linewidth', 2.5, 'color', 'red');
m_text(-125.8, 39.38, '2 mm/yr', 'fontsize', 16);

% Select the earthquakes to plot
ind_eq = [24];
coordinates_EQ = [SCascEQ.Lat(ind_eq) SCascEQ.Lon(ind_eq)];
m_scatter(coordinates_EQ(:,2), coordinates_EQ(:,1), 250, 'blue', 'pentagram', 'filled');
%m_text(coordinates_EQ(:,2)-0.7, coordinates_EQ(:,1)-0.1, ({' 2014'; 'M_{w}6.8'}), 'fontsize', 16, 'color', 'b')


% %add red_stn corresponding to it's plot
% for j=1:length(red_stn)
%     m_text(lons(red_stn(j)), lats(red_stn(j))-0.05, Stn_name(red_stn(j),1:4), 'fontsize', 10)
% end

% %add all stations corresponding to it's plot
% for j=1:length(Stn_name)
%     m_text(lons(j), lats(j)-0.05, Stn_name(j,1:4), 'fontsize', 10)
% end


colormap(topo_bathy_light);
caxis([-2000 4000])
colorbar
m_gshhs_i('color', 'black');
m_grid('box','fancy','tickdir','in','fontsize',18);
set(gcf, 'Renderer', 'painters')   % ensures vector consistency


