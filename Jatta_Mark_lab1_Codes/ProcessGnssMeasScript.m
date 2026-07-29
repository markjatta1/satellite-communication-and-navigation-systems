close all
clear all
clc

addpath(genpath('utils'));
param.llaTrueDegDegM = [];

%% data
%To add your own data:
%save data from GnssLogger App, and edit dirName and prFileName appropriately
dirName = 'demoFiles';
prFileName = 'gnss_log_2023_06_29_14_05_10_Exercise.txt';


%% Set the data filter and Read log file
dataFilter = SetDataFilter;
[gnssRaw,gnssAnalysis] = ReadGnssLogger(dirName,prFileName,dataFilter);
gnssRaw.Svid = gnssRaw.Svid + 100*gnssRaw.ConstellationType;

fctSeconds = 1e-3*double(gnssRaw.allRxMillis(end));
utcTime = Gps2Utc([],fctSeconds);

% Read the Rinex file
eph = readRinexNav('.\demoFiles\BRDC00WRD_R_20231800000_01D_EN.rnx');


%% process raw measurements, compute pseudoranges:
[gnssMeas] = ProcessGnssMeas(gnssRaw);

% This gnssMeas is the starting point of the lab. It contains
% gnssMeas.FctSeconds = Nx1 Full cycle time tag of M batched measurements.
%         .Svid       = 1xM all svIds found in gnssRaw. 
%         .tRxSeconds = NxM time of reception, seconds of gps week
%         .tTxSeconds = NxM time of transmission, seconds of gps week
%         .PrM        = NxM pseudoranges in metres, row i corresponds to FctSeconds(i)
%         .PrSigmaM   = NxM pseudorange error estimate 
%         .DelPrM     = NxM change in pr while clock continuous
%         .PrrMps     = NxM pseudorange rate
%         .PrrSigmaMps= NxM Pseudorange rate uncertainty in MetersPerSecond
%         .Cn0DbHz    = NxM C/N0





%% STEP 1

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% TODO: 
% 1) plot pseudoranges vs elapsed time, one curve for each satellite in view.
% 2) plot estimated pseudorange rates (from the derivate of the
%    pseudorange) vs elapsed time, , one curve for each satellite in view.
%    In the same figure, plot the available value of PrrMps vs elapsed
%    time, one dashed line for each satellite in view.
% 3) plot c/N0 vs elapsed time, one curve for each satellite in view.
%
% HINT: elapsed time is FctSeconds(i)-FctSeconds(1), referred to the i-th
% sample
%
% gnssMeas.FctSeconds = Nx1 vector. Rx time tag of measurements.
%         .Svid       = 1xM vector of all svIds found in gnssRaw.
%         .PrM        = NxM matrix, row i corresponds to FctSeconds(i)
%         .PrrMps     = NxM pseudorange rate 
%         .Cn0DbHz    = NxM C/N0 values
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Elapsed time
tElapsed = gnssMeas.FctSeconds - gnssMeas.FctSeconds(1);

% Number of epochs and satellites
[N, M] = size(gnssMeas.PrM);

figure;
hold on; grid on;
for k = 1:M
    validIdx = ~isnan(gnssMeas.PrM(:,k));
    if any(validIdx)
        plot(tElapsed(validIdx), gnssMeas.PrM(validIdx,k), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('SV %d', gnssMeas.Svid(k)));
    end
end

xlabel('Elapsed time [s]');
ylabel('Pseudorange [m]');
title('Pseudoranges vs Elapsed Time');
legend('show', 'Location', 'bestoutside');



% ---------------------------------------------------------
% 2) Estimated pseudorange rates and measured PrrMps
% ---------------------------------------------------------
prRateEst = nan(N,M);

for k = 1:M
    validIdx = ~isnan(gnssMeas.PrM(:,k));
    if sum(validIdx) >= 2
        tValid = tElapsed(validIdx);
        prValid = gnssMeas.PrM(validIdx,k);
        prRateEst(validIdx,k) = gradient(prValid, tValid);
    end
end

figure;
hold on; grid on;
for k = 1:M
    validEst = ~isnan(prRateEst(:,k));
    if any(validEst)
        plot(tElapsed(validEst), prRateEst(validEst,k), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('Estimated SV %d', gnssMeas.Svid(k)));
    end

    validMeas = ~isnan(gnssMeas.PrrMps(:,k));
    if any(validMeas)
        plot(tElapsed(validMeas), gnssMeas.PrrMps(validMeas,k), '--', 'LineWidth', 1.2, ...
            'DisplayName', sprintf('Measured SV %d', gnssMeas.Svid(k)));
    end
end
xlabel('Elapsed time [s]');
ylabel('Pseudorange rate [m/s]');
title('Estimated and Measured Pseudorange Rates vs Elapsed Time');
legend('show', 'Location', 'bestoutside');

% -------------------------
% 3) C/N0 vs elapsed time
% -------------------------
figure;
hold on; grid on;
for k = 1:M
    validIdx = ~isnan(gnssMeas.Cn0DbHz(:,k));
    if any(validIdx)
        plot(tElapsed(validIdx), gnssMeas.Cn0DbHz(validIdx,k), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('SV %d', gnssMeas.Svid(k)));
    end
end
xlabel('Elapsed time [s]');
ylabel('C/N0 [dB-Hz]');
title('C/N0 vs Elapsed Time');
legend('show', 'Location', 'bestoutside');


%% STEP 2

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% TODO: compute the receiver position and velocity with a WLS algorithm
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


gpsPvt = getPVT(gnssMeas,eph);





%% STEP 3

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% TO DO: Plot PVT results:
% 1) position estimated in the EN plane (one PVT every second)
% 2) speed vs time
% 3) PDOP vs time
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% -------------------------
% Extract LLA / XYZ / time
% -------------------------
if isfield(gpsPvt,'allLlaDegDegM')
    lla = gpsPvt.allLlaDegDegM;
elseif isfield(gpsPvt,'llaDegDegM')
    lla = gpsPvt.llaDegDegM;
elseif isfield(gpsPvt,'LlaDegDegM')
    lla = gpsPvt.LlaDegDegM;
else
    error('Could not find LLA field in gpsPvt.');
end

if isfield(gpsPvt,'FctSeconds')
    pvtTime = gpsPvt.FctSeconds;
elseif isfield(gpsPvt,'fctSeconds')
    pvtTime = gpsPvt.fctSeconds;
else
    pvtTime = (0:size(lla,1)-1).';
end

if isfield(gpsPvt,'allVelMps')
    vel = gpsPvt.allVelMps;
elseif isfield(gpsPvt,'velMps')
    vel = gpsPvt.velMps;
elseif isfield(gpsPvt,'vMps')
    vel = gpsPvt.vMps;
else
    vel = [];
end

if isfield(gpsPvt,'allPdop')
    pdop = gpsPvt.allPdop;
elseif isfield(gpsPvt,'Pdop')
    pdop = gpsPvt.Pdop;
elseif isfield(gpsPvt,'pdop')
    pdop = gpsPvt.pdop;
else
    pdop = [];
end

% Ensure LLA is Nx3
if size(lla,2) ~= 3 && size(lla,1) == 3
    lla = lla.';
end

% -------------------------------
% 1) Position estimated in EN plane
% -------------------------------
lat0 = median(lla(:,1),'omitnan');
lon0 = median(lla(:,2),'omitnan');
h0   = median(lla(:,3),'omitnan');

% Simple local tangent plane approximation
dLat = deg2rad(lla(:,1) - lat0);
dLon = deg2rad(lla(:,2) - lon0);

R_E = 6378137; % Earth radius approximation [m]
east  = R_E * cosd(lat0) .* dLon;
north = R_E * dLat;

figure;
plot(east, north, 'x');
grid on;
axis equal;
xlabel('East [m]');
ylabel('North [m]');
title('Receiver Estimated Position in EN Plane');

% Show median position
hold on;
plot(median(east,'omitnan'), median(north,'omitnan'), 'ro', 'MarkerSize', 8, 'LineWidth', 2);
legend('PVT estimates', 'Median');

% ----------------
% 2) Speed vs time
% ----------------
if ~isempty(vel)
    if size(vel,2) == 3
        speed = sqrt(sum(vel.^2,2));
    elseif size(vel,1) == 3
        vel = vel.';
        speed = sqrt(sum(vel.^2,2));
    else
        speed = abs(vel(:));
    end

    figure;
    plot(pvtTime - pvtTime(1), speed, 'LineWidth', 1.5);
    grid on;
    xlabel('Elapsed time [s]');
    ylabel('Speed [m/s]');
    title('Receiver Speed vs Time');
else
    warning('Velocity field not found in gpsPvt, so speed plot was skipped.');
end

% --------------
% 3) PDOP vs time
% --------------
if ~isempty(pdop)
    figure;
    plot(pvtTime - pvtTime(1), pdop, 'LineWidth', 1.5);
    grid on;
    xlabel('Elapsed time [s]');
    ylabel('PDOP');
    title('PDOP vs Time');
else
    warning('PDOP field not found in gpsPvt, so PDOP plot was skipped.');
end

% -----------------------
% Final LLH coordinates
% -----------------------
latEst = median(lla(:,1),'omitnan');
lonEst = median(lla(:,2),'omitnan');
hEst   = median(lla(:,3),'omitnan');

fprintf('\nEstimated LLH coordinates (median):\n');
fprintf('Latitude  = %.8f deg\n', latEst);
fprintf('Longitude = %.8f deg\n', lonEst);
fprintf('Height    = %.3f m\n', hEst);

