%% Estimate Change in Slip Rate
%
% slip_rate_inversion.m inverts GNSS velocity changes to estimate change in
% slip rate on plate interface
% 
% -------------------------------------------------------------------------
% 
% %% Required INPUT %%
% stations: Database for Cascadia stations ID, Coordinates, Velocity change
% data for horizontal components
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
cd '/Users/aroy_a/Documents/Research/cascadia/raw'
addpath('2014 M6.8')

%load PANGA_sta_info_May22
% load Green's function
load GFs_Casc_Charles

% Figure out the components constituting Green's function
% G1_py - strike slip disp, G2_py-dip slip disp,
% nd_ll - coordinates of nodes of triangle with depth(?) (lat-lon space),
% el - selecting the rows(nodes)
% Lap - Laplacian factor for smoothing 

%load velocity changes vectors with station IDs
%load delV_2014_c.mat  % desired changes made (manual ETS + blacklist stn)
load delV_2014_cNew.mat  % further desired changes made (Model 2 + blacklist stn)


%% Compare ID_G variables

% ID_G needs to contain the names of all your GNSS stations. It will be
% compared against stations for which we have Green's Functions which are
% in the variable ID_G_Charles

% Do you want to use all the stations?  West of 120 can save some time
ind_GPS=find(lons<-120);


% Are you using Charles' GFs?  If so compare ID_G variables, reorder

ID_G2=ID_G(ind_GPS, :);

ind_Charles=[];
ind_Kern=[];
tot=0;
ind_GPS2=[];
indii=[];
for mo=1:length(ID_G2)
    c=GetIndex(ID_G_Charles, ID_G2(mo, :));
    c=c(1);
    if(c>0) %station found in Charles GFs

        ind_Kern=[ind_Kern; c*3-2; c*3-1];
        %disp(c)
        tot=tot+1;
        
        ind_GPS2=[ind_GPS2; ind_GPS(mo)];
        indii=[indii; mo];
        
    end
    
end

ind_GPS=ind_GPS2;
Nsites=size(G1_py, 1)/3;

G1=G1_py;
G2=G2_py;


%% Build data vector and Kernel

% Here the data that is being inverted is assumed to be in the variables
% del_VE & del_VN. These must be in the same order as ID_G.
% Uncertainties are assumed to be stores in del_VE_sigma, del_VN_sigma,
% Code can be changed to remove uncertainty weighting or set all sig values
% to 1 for unweighted least squares. 

d=[];
sig=[];
%ind_GPS=find(lons<-110);
for i = 1:length(ind_GPS)
    d=[d; del_VE(ind_GPS(i)); del_VN(ind_GPS(i))];
    %d=[d; eV2(i)-eV1(i); nV2(i)-nV1(i); uV2(i)-uV1(i)];
    %sig=[sig; sig_Ev_SSE(ind_GPS(i)); sig_Nv_SSE(ind_GPS(i))];
end



%% Modify Green's function (Kernel) using Euler pole calculation

Pole =[-31.96, 68.30];
% Euler pole for JdF-NA motion from MORVEL 56 (2010), Table 3 (more precise value in MORVEL calculator)

% Possible pole of rotation with forearc (Oregon block) from McCaffrey et al.(2007), section 5.7
% near 249.9E, 12.3N, w = 0.55°/Myr  % Juan de Fuca-Oregon block Euler pole

% To get pole of rotation on Gorda plate, flip the coordinates 180° apart:
% -12.3S, 69.9E

Pole2 = [-12.3, 69.9]; % pole from McCaffrey et al. 2007 section 5.7 (flipped)
rot_rate = 0.55; % deg / Mya
Pole = Pole2;

Dist_pole=zeros(length(el), 1);
Az=zeros(length(el), 1);
trilon=zeros(length(el), 1);
trilat=zeros(length(el), 1);
tridepth=zeros(length(el), 1);
rake=zeros(length(el), 1);


% --------- Gorda modifications turn on and off ---------
gorda_mods = 0; % 0 = no mods, 1 = yes mods


% ----------- no gorda modifications -----------
if gorda_mods == 0

for ii=1:length(el)
    trilon(ii)=mean(nd_ll(el(ii, :), 1));
    trilat(ii)=mean(nd_ll(el(ii, :), 2));
    tridepth(ii)=mean(nd_ll(el(ii, :), 3));
    [Dist_pole(ii), Az(ii)]=distance(trilat(ii), trilon(ii)+360, Pole(1), Pole(2));
    
    % Degrees clockwise(CW) from north
    rake(ii)=90-(360-Az(ii));  % direction of slip on triangles

end
rake=rake';

% Solve for strike and dip of each element
for i = 1:size(el,1)
    norm_vec = getnormal(nd(el(i,1),:),nd(el(i,2),:),nd(el(i,3),:));
    [dip(i),strike(i)] = normal2dipstrike(norm_vec);
end

% This is CW from north, just like the rake
dip_dir = strike-90;
strike = strike-180;
alpha = strike-rake;
ss_fact = -cosd(alpha);
ds_fact = -sind(alpha);

% Modify Green's Function
Kern_GPS = G1_py.*repmat(ss_fact, Nsites*3, 1) + G2_py.*repmat(ds_fact, Nsites*3, 1);

end                                                                                                                                                                                                                                                                                                           


% Crop GF mesh at the north
ind_lat = find(trilat<43.0);
%fix directions
Kern=Kern_GPS(ind_Kern, ind_lat);                                                                                                                                                                                                                                                                                                           


% Print the GF modifications applied
if gorda_mods == 0
    sprintf('NO Gorda Mod.')
elseif gorda_mods == 1 & Gorda_cont == 0
    sprintf('YES Gorda Mod.')
    sprintf('rigid gorda w. transition zone')
else
    sprintf('YES Gorda Mod.')
    sprintf('continuously deforming gorda')
end
sprintf('Gorda Rake = %.0f', GordaS_rake)


%% Weighting, Smoothing & Inversion
% Save Data and Kern before weighting
d_plot = d;
Kern_org = Kern;

% Weight all components equally
sig_w=ones(size(d));
d=d./sig_w;

%Kern_w=repmat(sig_w, 1, size(Kern, 2)); %weighting by data uncertainties
Kern_w=ones(size(Kern)); %no weighting
Kern=Kern./Kern_w;

% Trim the Laplacian factor
Lap = Lap(ind_lat, ind_lat);


% Do the inversion
d = -d;  %if coupling increase suspected

% L-curve analysis
gamma_tot=[3.12*1e-2 6.25*1e-2 0.125 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512];
%gamma_tot=[32, 64, 128, 256, 512, 1024, 2048, 4096, 8192];

for n=1:length(gamma_tot)

    disp('start')
    disp(n)
    gamma=gamma_tot(n);
    % Single slip direction, GF weighted smoothing
    % Zero-th Order Tikhonov Regularization
    % I = eye(length(ind_lat));
    % slip_rate(:, n)=lsqnonneg([Kern; gamma*I], [d; zeros(length(ind_lat), 1)]);

    % Second Order Tikhonov Regularization
    slip_rate(:, n)=lsqnonneg([Kern; gamma*Lap], [d; zeros(length(Lap), 1)]);

    %Lap_tot(n)=norm(I*slip_rate(:, n));
    Lap_tot(n)=norm(Lap*slip_rate(:, n));
    norm_tot(n)=norm(d-Kern*slip_rate(:, n));

    disp('finished')
    disp(n)
end


figure;
loglog(norm_tot,Lap_tot,'-o', 'MarkerSize', 10)

for i=1:length(gamma_tot)
text(norm_tot(i)+0.0001, Lap_tot(i), num2str(gamma_tot(i)), 'fontsize', 16)
end

xlabel('Residual norm', 'FontSize', 18)
ylabel('Solution norm', 'FontSize', 18)
title('L-curve Analysis (2014 Inversion)', 'FontSize', 18)

set(gcf, 'Renderer', 'painters')   % ensures vector consistency


%%

% Choose smoothing parameter from L-curve
% i.e. gamma = 8;
gam = 8;
slip_rate2 = slip_rate(:,gam);
sprintf('Smoothing Parameter = %.0f', gamma_tot(gam))


%% RMS Error calculation

% Calculate RMS for the stations within a frame
frame_lim = [39.8 41.2; -124.6 -122.4]; %[lats; lons]

% Create the logical mask (true where stations are inside the box)
mask = (lats >= frame_lim(1,1) & lats <= frame_lim(1,2)) & ...
       (lons >= frame_lim(2,1) & lons <= frame_lim(2,2));

% Get the indices of the 'true' values
sta_ind = find(mask);

% Calculate d_predicted
d_pre = Kern*slip_rate2;

RMS_Error = rms(d(sta_ind)-d_pre(sta_ind)); %weighted RMS error


% If coupling increase suspected (for plotting)
slip_rate2 = -slip_rate2;
%d_plot = -d_plot;


%% Plot inversion result with full mesh
%load pos_map 
load blue2red

% Two components
comps = Kern*slip_rate2;
Ecomp = comps(1:2:end);
Ncomp = comps(2:2:end);
%Ucomp=comps(3:3:end);


figure; hold on
trisurf(el(ind_lat,:),nd_ll(:,1),nd_ll(:,2),nd_ll(:,3),slip_rate2, 'EdgeAlpha', 0.1);
%trisurf(el(ind_lat),nd_ll(:,1),nd_ll(:,2),nd_ll(:,3),slip_rate, 'EdgeAlpha', 0.1);

plot(lands(4).Lon, lands(4).Lat, 'k', 'Linewidth', 2)
%fill(lands(4).Lon(1:end-1), lands(4).Lat(1:end-1), 'g')

sc=100;
quiver([lons(ind_GPS)', -126.0], [lats(ind_GPS)', 39.8],...
    sc*[d_plot(1:2:end)', 0.002], sc*[d_plot(2:2:end)', 0], 0, 'k', 'linewidth', 2)
text(-126.0, 39.65, '2 mm/yr', 'fontsize', 16, 'color', 'k');

quiver([lons(ind_GPS)', -126.0], [lats(ind_GPS)', 39.4],...
    sc*[Ecomp', 0.002], sc*[Ncomp', 0], 0, 'r', 'linewidth', 2);
text(-126.0, 39.25, '2 mm/yr', 'fontsize', 16, 'color', 'r');


load Casc_depth_contours
gColor = [0.55 0.1 0.1];
plot(cont.casc10(:,1),cont.casc10(:,2), 'color', gColor, 'LineWidth', 1.5)
text(cont.casc10(80,1)-0.2,cont.casc10(80,2),'-10 km', 'fontsize', 14, 'color', gColor, 'FontWeight', 'bold')
plot(cont.casc30(:,1),cont.casc30(:,2), 'color', gColor, 'LineWidth', 1.5)
text(cont.casc30(100,1)-0.2,cont.casc30(100,2),'-30 km', 'fontsize', 14, 'color', gColor, 'FontWeight', 'bold')
plot(cont.casc50(:,1),cont.casc50(:,2), 'color', gColor, 'LineWidth', 1.5)
text(cont.casc50(140,1)-0.2,cont.casc50(140,2),'-50 km', 'fontsize', 14, 'color', gColor, 'FontWeight', 'bold')
plot(cont.casc70(:,1),cont.casc70(:,2), 'color', gColor, 'LineWidth', 1.5)
text(cont.casc70(145,1)-0.2,cont.casc70(145,2),'-70 km', 'fontsize', 14, 'color', gColor, 'FontWeight', 'bold')


% Add RMS value & boxed region
f_points = [frame_lim(1,1) frame_lim(2,1); frame_lim(1,2) frame_lim(2,1);...
     frame_lim(1,2) frame_lim(2,2); frame_lim(1,1) frame_lim(2,2); frame_lim(1,1) frame_lim(2,1)];
pRMS = plot(f_points(:,2), f_points(:,1), '-');

text(-126.2, 42.0, sprintf('RMS = %.2f mm', RMS_Error*1e3), 'FontSize', 14,...
    'Color', pRMS.Color, 'FontWeight', 'bold');


view(2)
colormap(blue2red)
caxis([-0.02 0.02])
h = colorbar;
ylabel(h, 'Change in slip rate (m/yr)')
daspect([1/cosd(abs(41)),1,110]);


% Mark the EQ epicenter on map
EQ_coord = [-125.1338 40.8286]; % March 2014 EQ
plot(EQ_coord(1),EQ_coord(2),'marker','pentagram','Color','b','MarkerSize',20)
text(EQ_coord(1)-0.6,EQ_coord(2),({'2014'; 'M_{w}6.8'}),'fontsize',14,'color','b')

% Axes limit
xlim([-126.5 -121.5])
ylim([39.0 43.0])

% Title
if gorda_mods == 0
    title('NO Gorda Mod.','fontsize',18)
elseif gorda_mods == 1 & Gorda_cont == 0
    title({'YES Gorda Mod.','rigid gorda w. transition zone'},'fontsize',18)
else
    title({'YES Gorda Mod.','continuously deforming gorda'},'fontsize',18)
end

box on;
set(gca, 'fontsize', 18);
set(gca, 'LineWidth', 2);
set(gcf, 'Renderer', 'painters');   % ensures vector consistency


%% Design cropped mesh

tri = el(ind_lat,:);   % 1038x3

lon_nodes = nd_ll(tri,1);
lat_nodes = nd_ll(tri,2);

% Reshape into triangle rows
lon_nodes = reshape(lon_nodes, size(tri));
lat_nodes = reshape(lat_nodes, size(tri));

% Triangle centroids
lon_tri = mean(lon_nodes, 2);
lat_tri = mean(lat_nodes, 2);
%lon_tri(i), lat_tri(i) = centroid of triangle i

load meshCrop.mat
% Interpolate crop boundaries
lat_north = interp1(northbound(:,1), northbound(:,2), ...
                    lon_tri, 'linear', 'extrap');

lon_east = interp1(eastbound(:,2), eastbound(:,1), ...
                   lat_tri, 'linear', 'extrap');

% Force column vectors
lat_north = lat_north(:);
lon_east  = lon_east(:);

% Mark triangles whose centroids lie inside desired region
keep_north = lat_tri <= lat_north;
keep_east  = lon_tri <= lon_east;

keep_tri = keep_north & keep_east;

% Crop triangles
tri_crop  = tri(keep_tri,:);
slip_crop = slip_rate2(keep_tri);


%% Plot inversion result with cropped mesh
%load pos_map 
load blue2red

% Two components
comps = Kern*slip_rate2;
Ecomp = comps(1:2:end);
Ncomp = comps(2:2:end);
%Ucomp=comps(3:3:end);


figure; hold on
trisurf(tri_crop,nd_ll(:,1),nd_ll(:,2),nd_ll(:,3),slip_crop, 'EdgeAlpha', 0.1);

plot(lands(4).Lon, lands(4).Lat, 'k', 'Linewidth', 0.5)
%fill(lands(4).Lon(1:end-1), lands(4).Lat(1:end-1), 'g')

% Plot the vectors (GNSS Velocity Change)
sc=100;
quiver([lons(ind_GPS)', -126.0], [lats(ind_GPS)', 39.8],...
    sc*[d_plot(1:2:end)', 0.002], sc*[d_plot(2:2:end)', 0], 0, 'k', 'linewidth', 2)
text(-126.0, 39.65, '2 mm/yr', 'fontsize', 16, 'color', 'k');

quiver([lons(ind_GPS)', -126.0], [lats(ind_GPS)', 39.4],...
    sc*[Ecomp', 0.002], sc*[Ncomp', 0], 0, 'r', 'linewidth', 2);
text(-126.0, 39.25, '2 mm/yr', 'fontsize', 16, 'color', 'r');


load Casc_depth_contours.mat
gColor = [0.6 0.0 0.2]';
plot(cont.casc10(:,1),cont.casc10(:,2), 'color', gColor, 'Linestyle', ':', 'LineWidth', 1.5)
%text(con.casc10(80,1)-0.2,con.casc10(80,2),'-10 km', 'fontsize', 14, 'color', gColor, 'FontWeight', 'bold')
plot(cont.casc20(:,1),cont.casc20(:,2), 'color', gColor, 'Linestyle', ':', 'LineWidth', 1.5)
plot(cont.casc30(:,1),cont.casc30(:,2), 'color', gColor, 'Linestyle', ':', 'LineWidth', 1.5)
plot(cont.casc40(:,1),cont.casc40(:,2), 'color', gColor, 'Linestyle', ':', 'LineWidth', 1.5)


view(2)
colormap(blue2red)
caxis([-0.02 0.02])
h = colorbar;
ylabel(h, 'Change in slip rate (m/yr)')
daspect([1/cosd(abs(41)),1,110]);

% Mark the EQ epicenter on map
EQ_coord = [-125.1338 40.8286]; % March 2014 EQ
plot(EQ_coord(1),EQ_coord(2),'marker','pentagram','Color','b','MarkerSize',18)
text(EQ_coord(1)-0.7,EQ_coord(2),({' 2014'; 'M_{w}6.8'}),'fontsize',16,'color','b')

% Axes limit
xlim([-126.5 -122.0])
ylim([39.0 42.5])

% % Hide axes ticks if desired
% set(gca, 'XTick', []);  % Hide X-axis ticks
% set(gca, 'YTick', []);  % Hide Y-axis ticks

% Ref circle for superposition
%scatter(-122.5, 42.5, 250, 'red', 'Marker', 'o', 'MarkerFaceColor', 'red')

set(gca, 'fontsize', 18);
set(gcf, 'Renderer', 'painters');   % ensures vector consistency
box on;


