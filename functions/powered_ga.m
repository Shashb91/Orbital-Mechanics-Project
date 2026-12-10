function [dv_ga, rp, delta] = powered_ga(vinf_m, vinf_p, mu, rp_max)
delta = acos(dot(vinf_m,vinf_p)/(norm(vinf_m)*norm(vinf_p)));

func = @(rp, v) 2*asin(1./(1 + rp*norm(v)^2/mu)); 
func2 = @(rp) 0.5*(func(rp, vinf_m) + func(rp,vinf_p)) - delta;

if func2(rp_max) < 0
rp = fzero(func2, [0 rp_max]);
vp = @(v) sqrt(norm(v)^2 + 2*mu/rp);
dv_ga = abs(vp(vinf_m) - vp(vinf_p));
else
rp = NaN; dv_ga= NaN;
end
end