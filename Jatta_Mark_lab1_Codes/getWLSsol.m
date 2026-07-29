function [xHat,H] = getWLSsol(obs,gpsEph,x0)
% calculate a weighted least squares PVT solution, xHat
% given pseudoranges, pr rates, and initial state
%
% Inputs: 
%  obs: observations matrix: it is the matrix of raw pseudoranges, and pr rates, each row of the form:
%  [trxWeek,trxSeconds,sv,prMeters,prSigmaMeters,prrMps,prrSigmaMps] 
%   trxWeek, trxSeconds: Rx time of measurement 
%      where trxSeconds = seconds in the current GPS week
%   sv: satellite id number
%   prMeters, prSigmaMeters: pseudorange and standard deviation (meters)
%   prrMps, prrSigmaMps: pseudorange rate and standard deviation (m/s)
%   gpsEph: matching vector of GPS ephemeris struct, defined in ReadRinexNav
%   x0: initial (previous) state, [x,y,z,bc,xDot,yDot,xDot,bcDot]'
%       in ECEF coordinates(meters and m/s)
%
% Outputs: xHat: estimate of state update
%          H: observation matrix 
%
% The PVT solution = xo + xHat, in ECEF coordinates
% For unweighted solution you can choose as weight matrices the identity
% matrix



jWk=1; jSec=2; jSv=3; jPr=4; jPrSig=5; jPrr=6; jPrrSig=7; %index of columns in prs

xHat = []; 
H    = [];
xyz0 =x0(1:3); % select the portion of xo that is refereed to xyz coordinates
bc   = x0(4); % select the portion of xo that is refereed to receiver clock bias 

numVal=size(obs,1);  
if numVal<4
  return
end

ttxWeek = obs(:,jWk); 
ttxSeconds =  obs(:,jSec) - obs(:,jPr)/GpsConstants.LIGHTSPEED; %ttx by sv clock 
% this is accurate satellite time of tx, because we use actual pseudo-ranges 
% here, not corrected ranges.

% To get precise GPS time subtract the satellite clock error from sv time:
dtsv = GpsEph2Dtsv(gpsEph,ttxSeconds);
dtsv = dtsv(:); %make into a column for compatibility with other time vectors
ttx = ttxSeconds - dtsv; %subtract dtsv from sv time to get true gps time

%calculate satellite position at ttx
[svXyzTtx,dtsv,svXyzDot,dtsvDot] = GpsEph2Pvt(gpsEph,[ttxWeek,ttx]);



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% TO DO: compute weight matrices and LS solution xhat
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Compute weights ---------------------------------------------------
Wpr =diag(1 ./ (obs(:,jPrSig).^2));  % for pseudoranges
Wrr =diag(1 ./ (obs(:,jPrrSig).^2)); % for pseudorage rates


xHat=zeros(4,1);
iterCount = 0;
MAXiter =10; % MAX number of iterations 

% iterate on this next part till the LS agorithm converges or the
% MAX number of iteration is reached.
% HINT: use the value GnssThresholds.MAXDELPOSFORNAVM to verify convergence
%while ... % set while loop

    while iterCount < MAXiter

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % TO DO: compute xHat update dx (xHat=xHat+dx)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    xyz = xyz0 + xHat(1:3);
    b   = bc   + xHat(4);

    diff = svXyzTtx - xyz';
    rho  = sqrt(sum(diff.^2,2));
    u    = diff ./ rho;

    prHat = rho + b - GpsConstants.LIGHTSPEED*dtsv;
    dz    = obs(:,jPr) - prHat;

    H = [-u, ones(numVal,1)];

    dx = (H' * Wpr * H) \ (H' * Wpr * dz);

    xHat = xHat + dx;
    iterCount = iterCount + 1;

    if norm(dx(1:3)) < GnssThresholds.MAXDELPOSFORNAVM
        break;
    end


    end

% Compute velocities ---------------------------------------------------------

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% TO DO: compute velocty vHat  
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

xyz = xyz0 + xHat(1:3);

diff = svXyzTtx - xyz';
rho  = sqrt(sum(diff.^2,2));
u    = diff ./ rho;

v0     = x0(5:7);
bcDot0 = x0(8);

Hrr = [-u, ones(numVal,1)];
dzrr = obs(:,jPrr) - (sum(u .* svXyzDot,2) + bcDot0 - GpsConstants.LIGHTSPEED*dtsvDot);
vHat = (Hrr' * Wrr * Hrr) \ (Hrr' * Wrr * dzrr);

% output:
xHat = [xHat;vHat]; 
 
end
