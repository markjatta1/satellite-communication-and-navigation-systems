% Lucas Ward
% ASEN 5090
% Read the RINEX navigation file.  The header is skipped because
% information in it (a0, a1, iono alpha and beta parameters) is not
% currently needed for orbit computation.  This can be easily amended to
% include navigation header information by adding lines in the 'while' loop
% where the header is currently skipped.
%
% Input:        - filename - enter the filename to be read.  If filename
%                            exists, the orbit will be calculated.
%
% Output:       - ephemeris - Output is a matrix with rows for each PRN and
%                             columns as follows:
%
%                  col  1:    PRN    ....... satellite PRN
%                  col  2:    M0     ....... mean anomaly at reference time
%                  col  3:    delta_n  ..... mean motion difference
%                  col  4:    e      ....... eccentricity
%                  col  5:    sqrt(A)  ..... where A is semimajor axis
%                  col  6:    OMEGA  ....... LoAN at weekly epoch
%                  col  7:    i0     ....... inclination at reference time
%                  col  8:    omega  ....... argument of perigee
%                  col  9:    OMEGA_dot  ... rate of right ascension
%                  col 10:    i_dot  ....... rate of inclination angle
%                  col 11:    Cuc    ....... cosine term, arg. of latitude
%                  col 12:    Cus    ....... sine term, arg. of latitude
%                  col 13:    Crc    ....... cosine term, radius
%                  col 14:    Crs    ....... sine term, radius
%                  col 15:    Cic    ....... cosine term, inclination
%                  col 16:    Cis    ....... sine term, inclination
%                  col 17:    toe    ....... time of ephemeris
%                  col 18:    IODE   ....... Issue of Data Ephemeris
%                  col 19:    GPS_wk ....... GPS week
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function ephemeris_out = readRinexNav( filename )
fid = fopen(filename);
if fid == -1
    errordlg(['The file ''' filename ''' does not exist.']);
    return;
end
% skip through header
end_of_header = 0;
while end_of_header == 0
    current_line = fgetl(fid);
    if strfind(current_line,'END OF HEADER')
        end_of_header=1;
    end
end
j = 0;
while feof(fid) ~= 1
    j = j+1;

    current_line = fgetl(fid);
    % parse epoch line (ignores SV clock bias, drift, and drift rate)
    [GNSS, PRN, Y, M, D, H, min, sec,af0,af1,af2] = parsef(current_line, {'C1' 'I2' 'I5' 'I3' 'I3' 'I3' 'I3' ...
                                                  'I3','D19.12','D19.12','D19.12'});
%                                                    'I3','D19.12','D19.12','D19.12'});
    % Broadcast orbit line 1
    current_line = fgetl(fid);
    [IODE Crs delta_n M0] = parsef(current_line, {'D23.12' 'D19.12' 'D19.12' 'D19.12'});
%     [IODE Crs delta_n M0] = parsef(current_line, {'D22.12' 'D19.12' 'D19.12' 'D19.12'});
    % Broadcast orbit line 2
    current_line = fgetl(fid);
    [Cuc e Cus sqrtA] = parsef(current_line, {'D23.12' 'D19.12' 'D19.12' 'D19.12'});
    % Broadcast orbit line 3
    current_line = fgetl(fid);
    [toe Cic OMEGA Cis] = parsef(current_line, {'D23.12' 'D19.12' 'D19.12' 'D19.12' 'D19.12'});
    % Broadcast orbit line 4
    current_line = fgetl(fid);
    [i0 Crc omega OMEGA_dot] = parsef(current_line, {'D23.12' 'D19.12' 'D19.12' 'D19.12' 'D19.12'});
    % Broadcast orbit line 5
    current_line = fgetl(fid);
    [i_dot L2_codes GPS_wk L2_dataflag ] = parsef(current_line, {'D23.12' 'D19.12' 'D19.12' 'D19.12' 'D19.12'});
    % Broadcast orbit line 6
    current_line = fgetl(fid);
    [SV_acc SV_health TGD IODC] = parsef(current_line, {'D23.12' 'D19.12' 'D19.12' 'D19.12' 'D19.12'});
    % Broadcast orbit line 7
    current_line = fgetl(fid);
    [msg_trans_t fit_int ] = parsef(current_line, {'D23.12' 'D19.12' 'D19.12'});

    varargin=[Y,M,D,H,min,sec];

    [ gps_week, toc ] = cal2gpstime(varargin);

    switch GNSS
      case 'G'
        GNSS_ID = 1;
      case 'S'
        GNSS_ID = 2;
      case 'R'
        GNSS_ID = 3;
      case 'E'
        GNSS_ID = 6;
      case 'C'
        GNSS_ID = 5;
      case 'J'
        GNSS_ID = 8;
      case 'I'
        GNSS_ID = 9;
    end

    % gpsEph(i).PRN     % SV PRN number
% gpsEph(i).Toc     % Time of clock (seconds)
% gpsEph(i).af0     % SV clock bias (seconds)
% gpsEph(i).af1     % SV clock drift (sec/sec)
% gpsEph(i).af2     % SV clock drift rate (sec/sec2)
% gpsEph(i).IODE    % Issue of data, ephemeris
% gpsEph(i).Crs     % Sine harmonic correction to orbit radius (meters)
% gpsEph(i).Delta_n % Mean motion difference from computed value (radians/sec)
% gpsEph(i).M0      % Mean anomaly at reference time (radians)
% gpsEph(i).Cuc     % Cosine harmonic correction to argument of lat (radians)
% gpsEph(i).e       % Eccentricity (dimensionless)
% gpsEph(i).Cus     % Sine harmonic correction to argument of latitude (radians)
% gpsEph(i).Asqrt   % Square root of semi-major axis (meters^1/2)
% gpsEph(i).Toe     % Reference time of ephemeris (seconds)
% gpsEph(i).Cic     % Cosine harmonic correction to angle of inclination (radians)
% gpsEph(i).OMEGA   % Longitude of ascending node at weekly epoch (radians)
% gpsEph(i).Cis     % Sine harmonic correction to angle of inclination (radians)
% gpsEph(i).i0      % Inclination angle at reference time (radians)
% gpsEph(i).Crc	    % Cosine harmonic correction to the orbit radius (meters)
% gpsEph(i).omega	% Argument of perigee (radians)
% gpsEph(i).OMEGA_DOT% Rate of right ascension (radians/sec)
% gpsEph(i).IDOT	% Rate of inclination angle (radians/sec)
% gpsEph(i).codeL2  % codes on L2 channel
% gpsEph(i).GPS_Week % GPS week (to go with Toe), (NOT Mod 1024)
% gpsEph(i).L2Pdata % L2 P data flag
% gpsEph(i).accuracy % SV user range accuracy (meters)
% gpsEph(i).health  % Satellite health
% gpsEph(i).TGD     % Group delay (seconds)
% gpsEph(i).IODC    % Issue of Data, Clock
% gpsEph(i).ttx	    % Transmission time of message (seconds)
% gpsEph(i).Fit_interval %fit interval (hours), zero if not known



    ephemeris(j,:) = [GNSS_ID, PRN, M0, delta_n, e, sqrtA, OMEGA, i0, omega, OMEGA_dot, i_dot, Cuc, Cus, Crc, Crs, Cic, Cis, toe, IODE, GPS_wk,toc,af0,af1,af2,TGD];
    ephemeris_out(j).PRN = 100*GNSS_ID + PRN;
    ephemeris_out(j).Toc = toc;
    ephemeris_out(j).af0 = af0;
    ephemeris_out(j).af1 = af1;
    ephemeris_out(j).af2 = af2;
    ephemeris_out(j).IODE = IODE;
    ephemeris_out(j).Crs = Crs;
    ephemeris_out(j).Delta_n = delta_n;
    ephemeris_out(j).M0      = M0;
    ephemeris_out(j).Cuc     = Cuc;
    ephemeris_out(j).e       = e;
    ephemeris_out(j).Cus     = Cus;
    ephemeris_out(j).Asqrt   = sqrtA;
    ephemeris_out(j).Toe     = toe;
    ephemeris_out(j).Cic     = Cic;
    ephemeris_out(j).OMEGA   = OMEGA;
    ephemeris_out(j).Cis     = Cis;
    ephemeris_out(j).i0      = i0;
    ephemeris_out(j).Crc	   = Crc;
    ephemeris_out(j).omega	 = omega;
    ephemeris_out(j).OMEGA_DOT = OMEGA_dot;
    ephemeris_out(j).IDOT	     = i_dot;
    ephemeris_out(j).codeL2  = L2_codes;
    ephemeris_out(j).GPS_Week = GPS_wk;
    ephemeris_out(j).L2Pdata  = L2_dataflag;
    ephemeris_out(j).accuracy = SV_acc;
    ephemeris_out(j).health  = SV_health;
    ephemeris_out(j).TGD     = TGD;
    ephemeris_out(j).IODC    = IODC;
    ephemeris_out(j).ttx	   = msg_trans_t;
    ephemeris_out(j).Fit_interval = fit_int;
end
