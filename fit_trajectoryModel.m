function stations_updated = fit_trajectoryModel(stations,steps,EQinfo)

% fit_trajectoryModel.m takes as input the stations details, steps and 
% earthquake info, and fits multiple types of trajectory models made of a
% linear trend, seasonal terms(with annual and semi-annual periods). It also
% correct for potential instrumental and earthquakes offsets if they are
% listed in the steps. The original formula suggested by NGL determine the
% threshold distance for which a given earthquake is potentially
% introducing an offset as 10^(0.5*Mw-0.8). 
%
% Once the list of potential offsets from earthquake is ready, the function
% takes only the largest earthquake and try to fit the data adding also a
% step and an exponential decay function of the form:
% A_post*(1-exp(-(t-t_eq)/tau_post))*H(t-t_eq)
% 
% -------------------------------------------------------------------------
% INPUT
% stations: Database for Cascadia stations, Coordinates, ENU position,
% sigma_ENU
% steps: Potential step info (collected from NGL) including some additional
% inputs
% EQinfo: Earthquake history of the area (collected from USGS Earthquake
% Catalog
%
% -------------------------------------------------------------------------
% Define Model Type
% model0: initial+velocity+seasonal
% model1: initial+velocity+seasonal+offsets
% model2: initial+velocity+seasonal+offsets+velocityChange
% model2A: initial+velocity+seasonal+offsets+postseismic(onlylog_decay)
% model3: initial+velocity+seasonal+offsets+velocityChange+postseismic(onlylog_decay)
% model4: offsets+velocityChange+postseismic(onlylog_decay)
% model5: initial+velocity+seasonal+EQ&AOoffsets+ETSoffsets+velocityChange
% model5A: initial+velocity+seasonal+EQ&AOoffsets+ETSoffsets
% model6: initial+velocity+seasonal+offsets+velocityChange+postseismic(log_decay+viscoelastic)
%
% -------------------------------------------------------------------------
% OUTPUT
% stations_updated: stations details with model parameters and predicted
% position time series
% -------------------------------------------------------------------------
% 
% Angikar Roy
% KU Geology
% May 2024
%
% -------------------------------------------------------------------------
% close all
% clear all

stations_updated = [];

if isfield(stations, 'E') == 0
    for i=1:length(stations)
        stations(i).E = stations(i).data(:,1);
        stations(i).N = stations(i).data(:,2);
        stations(i).U = stations(i).data(:,3);
    end
end

%try

for i=1:length(stations)

    stations_updated(i).name = stations(i).name;
    stations_updated(i).year = stations(i).year;

    %i=34;
    l=length(stations(i).year);
    
    %find steps pertaining to individual station(i)
    ind_offset=find(strcmp(stations(i).name, string(steps.names)));
    
    % %identify possible earthquake step with magnitude>5.0
    % ind_BigEq=find(steps.eqMag(ind_offset)>5.0);

    switch steps.model_type
        case 'model0'
            %Generating the G matrix for stations(i)
            G=zeros(l, 3);
            
            G(:, 1)=ones(l,1);
            G(:, 2)=stations(i).year;
            
            %seasonal change
            G(:, 3)=sin(4*pi*stations(i).year);
            G(:, 4)=cos(4*pi*stations(i).year);
            G(:, 5)=sin(2*pi*stations(i).year);
            G(:, 6)=cos(2*pi*stations(i).year);

        case 'model1'
            %Generating the G matrix for stations(i)
            G=zeros(l, 3);
            
            G(:, 1)=ones(l,1);
            G(:, 2)=stations(i).year;
            
            %seasonal change
            G(:, 3)=sin(4*pi*stations(i).year);
            G(:, 4)=cos(4*pi*stations(i).year);
            G(:, 5)=sin(2*pi*stations(i).year);
            G(:, 6)=cos(2*pi*stations(i).year);
            
            %offsets for equipment change or earthquake
            %if ind_offset>16232, then it's earthquake offset
            %display(steps.deciyear(ind_offset))
            for offset=1:length(ind_offset)
                t_ind = find(stations(i).year>steps.deciyear(ind_offset(offset)));
                if length(t_ind)>0
                    G(:, 6+offset)=zeros(l,1);
                    G(t_ind(1):end, 6+offset)=ones(length(t_ind),1);
                end
            end
        
            %identify pivot columns of G matrix
            [newG,pivotC]=rref(G);
            G=G(:, pivotC);

        case 'model2'
            %Generating the G matrix for stations(i)
            G=zeros(l, 3);
            
            G(:, 1)=ones(l,1);
            G(:, 2)=stations(i).year;
            
            %seasonal change
            G(:, 3)=sin(4*pi*stations(i).year);
            G(:, 4)=cos(4*pi*stations(i).year);
            G(:, 5)=sin(2*pi*stations(i).year);
            G(:, 6)=cos(2*pi*stations(i).year);
            
            %offsets for equipment change or earthquake
            for offset=1:length(ind_offset)
                t_ind = find(stations(i).year>steps.deciyear(ind_offset(offset)));
                if length(t_ind)>0
                    G(:, 6+offset)=zeros(l,1);
                    G(t_ind(1):end, 6+offset)=ones(length(t_ind),1);
                end
            end

            %identify pivot columns of G matrix
            [newG,pivotC]=rref(G);
            G=G(:, pivotC);
        
            %heaviside steps for EQs
            for onset=1:length(EQinfo.select_eq)
                t_big = find(stations(i).year>EQinfo.year(EQinfo.select_eq(onset)));
                if length(t_big)>0
                    time = stations(i).year(t_big)-EQinfo.year(EQinfo.select_eq(onset));
                    G(:, length(pivotC)+onset) = zeros(l,1);
                    G(t_big(1):end, length(pivotC)+onset) = time;
                end
            end


        case 'model2A'
            %Generating the G matrix for stations(i)
            G=zeros(l, 3);
            
            G(:, 1)=ones(l,1);
            G(:, 2)=stations(i).year-stations(i).year(1);
            
            %seasonal change
            G(:, 3)=sin(4*pi*stations(i).year);
            G(:, 4)=cos(4*pi*stations(i).year);
            G(:, 5)=sin(2*pi*stations(i).year);
            G(:, 6)=cos(2*pi*stations(i).year);

            %offsets for equipment change or earthquake
            %if ind_offset>16232, then it's earthquake offset
            %display(steps.deciyear(ind_offset))
            for offset=1:length(ind_offset)
                stepC = length(ind_offset);
                t_ind = find(stations(i).year>steps.deciyear(ind_offset(offset)));
                if length(t_ind)>0
                    G(:, 6+offset)=zeros(l,1);
                    G(t_ind(1):end, 6+offset)=ones(length(t_ind),1);
                end
            end
    
            %identify pivot columns of G matrix
            [newG,pivotC]=rref(G);
            G=G(:, pivotC);
            pC = length(pivotC);
        
            % Select the earthquake(s) with postseismic transients
            post_eq = EQinfo.post_eq;
            % Decay time info
            tau = EQinfo.tau;
        
            %cycle through offsets for log decay function
            for offset=1:length(post_eq)
                time_eq = EQinfo.year(post_eq(offset));
                t3_ind = find(stations(i).year>time_eq);
                time=stations(i).year(t3_ind)-time_eq;
                G(:, pC+offset)=zeros(l,1);
                G(t3_ind(1):t3_ind(end), pC+offset)=log(1+time/tau(offset));
            end
            

        case 'model3'
            %Generating the G matrix for stations(i)
            G=zeros(l, 3);
            
            G(:, 1)=ones(l,1);
            G(:, 2)=stations(i).year-stations(i).year(1);
            
            %seasonal change
            G(:, 3)=sin(4*pi*stations(i).year);
            G(:, 4)=cos(4*pi*stations(i).year);
            G(:, 5)=sin(2*pi*stations(i).year);
            G(:, 6)=cos(2*pi*stations(i).year);

            % %in case you want to skip offset correction for any seismic event(s)
            % skip_eve = EQinfo.skip_eq;
            % offset_ind = find(round(steps.deciyear(ind_offset),2)==...
            %     round(EQinfo.year(skip_eve),2));
            % 
            % ind_offset(offset_ind) = [];
            
            %offsets for equipment change or earthquake
            %display(steps.deciyear(ind_offset(1)))
            for offset=1:length(ind_offset)
                stepC = length(ind_offset);
                t_ind = find(stations(i).year>steps.deciyear(ind_offset(offset)));
                if length(t_ind)>0
                    G(:, 6+offset)=zeros(l,1);
                    G(t_ind(1):end, 6+offset)=ones(length(t_ind),1);
                end
            end
    
            %identify pivot columns of G matrix
            [newG,pivotC]=rref(G);
            G=G(:, pivotC);
            pC = length(pivotC);
        
            %heaviside steps for EQs
            if ~isempty(EQinfo.select_eq) && all(EQinfo.select_eq < 1990)
                for onset=1:length(EQinfo.select_eq)
                    rampC = length(EQinfo.select_eq);
                    t2_ind = find(stations(i).year>EQinfo.year(EQinfo.select_eq(onset)));
                    if length(t2_ind)>0
                        time = stations(i).year(t2_ind)-EQinfo.year(EQinfo.select_eq(onset));
                        G(:, pC+onset) = zeros(l,1);
                        G(t2_ind(1):end, pC+onset) = time;
                    end
                end

            else t2_ind = find(stations(i).year>EQinfo.select_eq);
                rampC = 1;
                if length(t2_ind)>0
                    time = stations(i).year(t2_ind)-EQinfo.select_eq;
                    G(:, pC+rampC) = zeros(l,1);
                    G(t2_ind(1):end, pC+rampC) = time;
                end
                    
            end
            
            % Select the earthquake(s) with postseismic transients
            post_eq = EQinfo.post_eq;
            % Decay time info
            tau = EQinfo.tau;
        
            %cycle through offsets for log decay funtion
            for offset=1:length(post_eq)
                time_eq = EQinfo.year(post_eq(offset));
                t3_ind = find(stations(i).year>time_eq);
                time=stations(i).year(t3_ind)-time_eq;
                G(:, pC+rampC+offset)=zeros(l,1);
                G(t3_ind(1):t3_ind(end), pC+rampC+offset)=log(1+time/tau(offset));
            end
            
       
        case 'model4'
            %Generating the G matrix for stations(i)
            G=zeros(l, 3);

            %in case you want to skip offset correction for any seismic event(s)
            skip_eve = EQinfo.skip_eq;
            offset_ind = find(round(steps.deciyear(ind_offset),2)==...
                round(EQinfo.year(skip_eve),2));

            ind_offset(offset_ind) = [];
            
            for offset=1:length(ind_offset)
                stepC = length(ind_offset);
                t_ind = find(stations(i).year>steps.deciyear(ind_offset(offset)));
                if length(t_ind)>0
                    G(:, offset)=zeros(l,1);
                    G(t_ind(1):end, offset)=ones(length(t_ind),1);
                end
            end
    
            %identify pivot columns of G matrix
            % [newG,pivotC]=rref(G);
            % G=G(:, pivotC);
        
            %heaviside steps for EQs
            for onset=1:length(steps.select_eq)
                rampC = length(steps.select_eq);
                t2_ind = find(stations(i).year>SCascEQ.year(steps.select_eq(onset)));
                if length(t2_ind)>0
                    time = stations(i).year(t2_ind)-SCascEQ.year(steps.select_eq(onset));
                    G(:, stepC+onset) = zeros(l,1);
                    G(t2_ind(1):end, stepC+onset) = time;
                end
            end
            
            % Select the earthquakes followed by postseismic transients
            post_eq = EQinfo.post_eq;
            time_eq = EQinfo.year(post_eq);
            % Decay time info taken from Klein et al., (2019) - section 4.2
            long = 240/365.25;
            tau = 43/365.25;
        
            %cycle through offsets for log decay funtion
            %for offset=1:length(ind_BigEq)
                t3_ind = find(stations(i).year>time_eq & stations(i).year<time_eq+long);
                time=stations(i).year(t3_ind)-time_eq;
                G(:, stepC+rampC+1)=zeros(l,1);
                G(t3_ind(1):t3_ind(end), stepC+rampC+1)=log(1+time/tau);
            %end
            
            %identify pivot columns of G matrix
            [newG,pivotD]=rref(G);
            G=G(:, pivotD);


        case 'model5'
            %Generating the G matrix for stations(i)
            G=zeros(l, 3);
            
            G(:, 1)=ones(l,1);
            G(:, 2)=stations(i).year;
            
            %seasonal change
            G(:, 3)=sin(4*pi*stations(i).year);
            G(:, 4)=cos(4*pi*stations(i).year);
            G(:, 5)=sin(2*pi*stations(i).year);
            G(:, 6)=cos(2*pi*stations(i).year);
            
            %offsets for equipment change or earthquake
            for offset=1:length(ind_offset)
                stepC = length(ind_offset);
                t_ind = find(stations(i).year>steps.deciyear(ind_offset(offset)));
                if length(t_ind)>0
                    G(:, 6+offset)=zeros(l,1);
                    G(t_ind(1):end, 6+offset)=ones(length(t_ind),1);
                end
            end

            % ETS offset correction 
            if ismember(i, EQinfo.select_stn)
                for t=1:length(EQinfo.ets_prd)
                    ets_year = [EQinfo.ets_prd(t,1) EQinfo.ets_prd(t,2)];
                    ets_ind = find(stations(i).year>ets_year(1) & stations(i).year<ets_year(2));
                    AP = linspace(0, 1, length(ets_ind));
            
                    if length(ets_ind)>0
                        %time = stations(i).year(ets_ind)-ets_year(1);
                        G(:, 6+stepC+t) = zeros(l,1);
                        G(ets_ind(1):ets_ind(end), 6+stepC+t) = AP;
                        G(ets_ind(end)+1:end, 6+stepC+t) = ones(l-ets_ind(end),1);
    
                    else ets_ind = find(stations(i).year>mean(ets_year));
                        G(:, 6+stepC+t)=zeros(l,1);
                        G(ets_ind(1):end, 6+stepC+t)=ones(length(ets_ind),1);
                    end
                end
            end

            %identify pivot columns of G matrix
            [newG,pivotC]=rref(G);
            G=G(:, pivotC);
        
            %heaviside steps for EQs
            for onset=1:length(EQinfo.select_eq)
                t_big = find(stations(i).year>EQinfo.year(EQinfo.select_eq(onset)));
                if length(t_big)>0
                    time = stations(i).year(t_big)-EQinfo.year(EQinfo.select_eq(onset));
                    G(:, length(pivotC)+onset) = zeros(l,1);
                    G(t_big(1):end, length(pivotC)+onset) = time;
                end
            end


        case 'model5A'
            %Generating the G matrix for stations(i)
            G=zeros(l, 3);
            
            G(:, 1)=ones(l,1);
            G(:, 2)=stations(i).year;
            
            %seasonal change
            G(:, 3)=sin(4*pi*stations(i).year);
            G(:, 4)=cos(4*pi*stations(i).year);
            G(:, 5)=sin(2*pi*stations(i).year);
            G(:, 6)=cos(2*pi*stations(i).year);
            
            %offsets for equipment change or earthquake
            for offset=1:length(ind_offset)
                stepC = length(ind_offset);
                t_ind = find(stations(i).year>steps.deciyear(ind_offset(offset)));
                if length(t_ind)>0
                    G(:, 6+offset)=zeros(l,1);
                    G(t_ind(1):end, 6+offset)=ones(length(t_ind),1);
                end
            end

            % ETS offset correction 
            if ismember(i, EQinfo.select_stn)
                for t=1:length(EQinfo.ets_prd)
                    ets_year = [EQinfo.ets_prd(t,1) EQinfo.ets_prd(t,2)];
                    ets_ind = find(stations(i).year>ets_year(1) & stations(i).year<ets_year(2));
                    AP = linspace(0, 1, length(ets_ind));
            
                    if length(ets_ind)>0
                        %time = stations(i).year(ets_ind)-ets_year(1);
                        % fitting ets_offset as a ramp
                        G(:, 6+stepC+t) = zeros(l,1);
                        G(ets_ind(1):ets_ind(end), 6+stepC+t) = AP;
                        G(ets_ind(end)+1:end, 6+stepC+t) = ones(l-ets_ind(end),1);
    
                    else ets_ind = find(stations(i).year>mean(ets_year));
                        % fitting ets_offset as a step
                        G(:, 6+stepC+t)=zeros(l,1);
                        G(ets_ind(1):end, 6+stepC+t)=ones(length(ets_ind),1);
                    end
                end
            end

            % identify pivot columns of G matrix
            [newG,pivotC]=rref(G);
            G=G(:, pivotC);

            % Save no. of ETS events
            etsC = find(pivotC > 6+stepC);
            stations_updated(i).etsC = length(etsC);


    end



    % Observed data for east component of stations(i)
    dEast = stations(i).E;
    % Observed data for north component of stations(i)
    dNorth = stations(i).N;
    % Observed data for vertical component of stations(i)
    dUp = stations(i).U;

    
    % Save the size of G matrix
    stations_updated(i).wG = width(G);

    % Make least square inversion to estimate model vectors
    stations_updated(i).modelE = G\dEast;
    stations_updated(i).modelN = G\dNorth;
    stations_updated(i).modelU = G\dUp;
    
    % Predicted data for each component of stations(i)
    stations_updated(i).East = G*stations_updated(i).modelE;
    stations_updated(i).North = G*stations_updated(i).modelN;
    stations_updated(i).Up = G*stations_updated(i).modelU;
    
    % Calculate residual time series
    stations_updated(i).residualE = dEast - stations_updated(i).East;
    stations_updated(i).residualN = dNorth - stations_updated(i).North;
    stations_updated(i).residualU = dUp - stations_updated(i).Up;

end

%result = myFunction(x);

% catch ME
%     fprintf('Error in station: %s\n', stations(i).name);
% end


