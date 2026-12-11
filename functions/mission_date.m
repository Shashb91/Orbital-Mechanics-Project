function [Time, Velocity, idx_best, rp] = mission_date(Time, Velocity, Mar)
%Add to Time and Velocity struct the optimum dates and velocities
R_Mars = astroConstants(24); muSun = astroConstants(4);
rp_min = R_Mars + 200;
r_SOI = Mar.kep(1) * (Mar.mu/muSun)^(2/5);
best = Inf;best_dv_ga = 0; best_rp = 0;

for i = 1:numel(Time.tdep1_vec)
    for j = 1:numel(Time.tof1_vec)
        m = i + j - 1;
        for k = 1:numel(Time.tof2_vec)
            base = Velocity.dep1(j,i) + Velocity.arr2(k,m); 
            if base >= best
                continue 
            end

            [dv_ga, rp] = powered_ga(Velocity.vinf_m(:,j,i), Velocity.vinf_p(:,k,m), Mar.mu, r_SOI);
            if ~(rp >= rp_min)
                continue
            end

            dv_tot = base + dv_ga;
            if dv_tot < best
                best_dv_ga = dv_ga;
                best_rp = rp;
                best = dv_tot;
                idx_best = [i j k];
            end
        end
    end
end

if ~isinf(best)
i = idx_best(1); j = idx_best(2); k = idx_best(3);
Time.dep = Time.tdep1_vec(i);              % [MJD2000 days]
Time.fb = Time.dep + Time.tof1_vec(j);
Time.arr = Time.fb  + Time.tof2_vec(k);

Velocity.dv_tot = best; Velocity.dv_ga = best_dv_ga; rp = best_rp;

else
idx_best = NaN;
end

end