function p = getPVT(gnssMeas,eph)
%compute PVT from gnssMeas
% Input: gnssMeas, structure of all measures from ProcessGnssMeas
%        eph, structure with satellites ephemeris
% Output: p is a structure, it can contain all the informations you need
% (check step 3)

weekNum     = floor(gnssMeas.FctSeconds/GpsConstants.WEEKSEC);

x0 = zeros(8,1);%initial state: [center of the Earth coordinates (xyz), bc=0, velocities = 0]'

N = length(gnssMeas.FctSeconds);
for i=1:N
    iValid = find(isfinite(gnssMeas.PrM(i,:))); %index into valid svid
    svid    = gnssMeas.Svid(iValid)';
    [gpsEph,iSv] = ClosestGpsEph(eph,svid,gnssMeas.FctSeconds(i));
    svid = svid(iSv); %svid for which we have ephemeris
    numSvs = length(svid); 
    if numSvs<4
        continue; %skip to next epoch
    end

    % WLS PVT -----------------------------------------------------------------
    %for those svIds with valid ephemeris, pack obs matrix for WLS function
    prM         = gnssMeas.PrM(i,iValid(iSv))';
    prSigmaM    = gnssMeas.PrSigmaM(i,iValid(iSv))';
    prrMps      = gnssMeas.PrrMps(i,iValid(iSv))';
    prrSigmaMps = gnssMeas.PrrSigmaMps(i,iValid(iSv))';

    tRx = [ones(numSvs,1)*weekNum(i),gnssMeas.tRxSeconds(i,iValid(iSv))'];

    obs = [tRx, svid, prM, prSigmaM, prrMps, prrSigmaMps];

    
    [xHat, H] = getWLSsol(obs,gpsEph,x0); %compute WLS solution
    x0 = x0 + xHat;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % TO DO: save the values you want to return in the structure p
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

     p.xHat(:,i) = x0;
     p.H{i} = H;
     p.FctSeconds(i,1) = gnssMeas.FctSeconds(i);
     p.allXyzM(i,:) = x0(1:3)';
     p.allVelMps(i,:) = x0(5:7)';
     p.allLlaDegDegM(i,:) = Xyz2Lla(x0(1:3)')';
     p.allPdop(i,1) = sqrt(trace(inv(H(:,1:4)'*H(:,1:4))));
end

end 

