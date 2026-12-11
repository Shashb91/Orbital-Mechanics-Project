function Time1 = refine_time(Time, step_dep)
%REFINE_TIME Finer time grids centred on the best solution of a previous pass
%
%   Builds new departure / time-of-flight / flyby grids around the best
%   triple (Time.dep, Time.fb, Time.arr) found on the grids of Time. Each
%   new window spans +/- one old grid step around the best point, so the
%   optimum of the old grid (if it is not on the edge) is bracketed.
%   The flyby grid is built so that the coupling used in the search loop
%   still holds:  Time1.tdep2_vec(i + j - 1) = Time1.tdep1_vec(i) + Time1.tof1_vec(j)
%
% PROTOTYPE:
%   Time1 = refine_time(Time, step_dep)
%
% INPUT:
%   Time      [struct] Time grids of the previous pass, with fields:
%               .tdep1_vec [1xN]  departure epochs                [MJD2000 days]
%               .tof1_vec  [1xM]  leg 1 times of flight           [days]
%               .tof2_vec  [1xK]  leg 2 times of flight           [days]
%               .dep, .fb, .arr [1] best departure, flyby and
%                                   arrival epochs                [MJD2000 days]
%   step_dep  [1]      New (finer) grid step, smaller than the old
%                      one                                         [days]
%
% OUTPUT:
%   Time1     [struct] Copy of Time with refined grids:
%               .tdep1_vec [1xN1]       departure epochs          [MJD2000 days]
%               .tof1_vec  [1xM1]       leg 1 times of flight     [days]
%               .tof2_vec  [1xK1]       leg 2 times of flight     [days]
%               .tdep2_vec [1x(N1+M1-1)] flyby epochs             [MJD2000 days]
%               .step      [1]          grid step used            [days]
%             The fields .dep, .fb, .arr are removed: they must be
%             recomputed by the search on the new grids.
%
% CONTRIBUTORS:
%   Group 2603
%
% VERSIONS:
%   2026-12-11: First version

% Old grid step and best times of flight
step_old = Time.tdep1_vec(2) - Time.tdep1_vec(1);      % [days]
tof1_best = Time.fb  - Time.dep;                        % [days]
tof2_best = Time.arr - Time.fb;                         % [days]

if step_dep >= step_old
    error('refine_time: new step (%g d) must be smaller than the old one (%g d)', ...
        step_dep, step_old);
end

% Number of new steps covering one old step on each side
n = round(step_old / step_dep);
offsets = (-n:n) * step_dep;                            % [days], symmetric, 0 included

Time1 = Time;

Time1.tdep1_vec = Time.dep + offsets;
Time1.tof1_vec  = tof1_best + offsets;
Time1.tof2_vec  = tof2_best + offsets;

Time1.tof1_vec = Time1.tof1_vec(Time1.tof1_vec > 0);
Time1.tof2_vec = Time1.tof2_vec(Time1.tof2_vec > 0);

nFb = numel(Time1.tdep1_vec) + numel(Time1.tof1_vec) - 1;
Time1.tdep2_vec = Time1.tdep1_vec(1) + Time1.tof1_vec(1) + (0:nFb-1) * step_dep;

Time1.step = step_dep;
Time1 = rmfield(Time1, intersect(fieldnames(Time1), {'dep', 'fb', 'arr'}));
end
