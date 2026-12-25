function Tab = buildTable(res, Rp, dtC)


% Function to build and print the table of optimal transfer solutions  
%
% PROTOTYPE
%   Tab = buildTable(res, Rp, dtC)
% 
% INPUT
% res   [N x 8 or N x 9]    Results matrix, one solution per row. Columns:
%                           [Cycle] dv_tot  dv_dep  dv_ga   dv_arr  rp  tdep_mjd2000
%                           tof1_d  tof2_d
%                           ([Cycle] column is optional)
% Rp    [1]                 Radius of the flyby planet [km]
% dtC   [1]                 Time step for the search grid [days]
%
% OUTPUT
% Tab   [table]             Full table with all variables, including
%                           derived quantities as altitude, dates, total
%                           TOF
% CONTRIBUTORS:
% Group 2603
%
% Version
% 20 - 12 - 2026: First version


% Variables names depend on whether [Cycle] column is present 
if size(res, 2) == 9
    names = {'Cycle', 'dv_tot','dv_dep','dv_ga','dv_arr','rp', ...
        'tdep_mjd2000','tof1_d','tof2_d'};
else 
    names = {'dv_tot','dv_dep','dv_ga','dv_arr','rp', ...
        'tdep_mjd2000','tof1_d','tof2_d'};
end

% Rows containing NaN are discarded (failed or unfeasible solutions)
res = res(~any(isnan(res),2), :);

% Conversion of the matrix into a table
T = array2table(res, 'VariableNames', names);

% Dates and altitude of the flyby (derived quantities)
T.altitude_km = T.rp - Rp;
T.tga_mjd2000   = T.tdep_mjd2000 + T.tof1_d;
T.tarr_mjd2000  = T.tga_mjd2000  + T.tof2_d;
T.TOF_tot_d    = T.tof1_d + T.tof2_d;

% Readable dates (year, month, day, hour, minutes, seconds)
for c = 1:height(T)
    T.data_dep(c,:) = mjd20002date(T.tdep_mjd2000(c));
    T.data_ga(c,:)  = mjd20002date(T.tga_mjd2000(c));
    T.data_arr(c,:) = mjd20002date(T.tarr_mjd2000(c));
end

% Subset of columns to print
Tout = T(:, {'data_dep','data_ga','data_arr', ...
    'dv_dep','dv_ga','dv_arr','dv_tot','rp','tof1_d','tof2_d'});

% Prints
fprintf('\n%-26s %-26s %-26s | %8s %8s %8s %8s | %8s | %7s %7s\n', ...
    'Departure','Powered Gravity Assist','Arrival','dv_dep','dv_ga','dv_arr','dv_tot','rp','TOF1','TOF2');
fprintf('%-26s %-26s %-26s | %8s %8s %8s %8s | %8s | %7s %7s\n', ...
    '[y m d h min s]','[y m d h min s]','[y m d h min s]','[km/s]','[km/s]','[km/s]','[km/s]','[km]','[days]','[days]');
fprintf('%s\n', repmat('-',1,170));

for c = 1:height(Tout)
    fprintf(' %4d %2d %2d %2d %2d %6.2f   %4d %2d %2d %2d %2d %6.2f   %4d %2d %2d %2d %2d %6.2f     | %8.3f %8.3f %8.3f %8.3f | %8.1f | %7.0f %7.0f\n', ...
        Tout.data_dep(c,:), Tout.data_ga(c,:), Tout.data_arr(c,:), ...
        Tout.dv_dep(c), Tout.dv_ga(c), Tout.dv_arr(c), Tout.dv_tot(c), ...
        Tout.rp(c), Tout.tof1_d(c), Tout.tof2_d(c));
end

% Return the full table (not only the subset of columns that is printed)
Tab = T;
fprintf('Table with time step: %.2f days\n\n', dtC)

end