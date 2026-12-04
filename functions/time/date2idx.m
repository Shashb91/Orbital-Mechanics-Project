function idx = date2idx(date, t_inter)
t0 = date2mjd2000([2030 1 1 0 0 0]); dt  = t_inter(2) - t_inter(1);
ts = (date2mjd2000(date) - t0) * 86400;       % [s] since t0
if ts < t_inter(1) || ts > t_inter(end)
     error('date2idx: date outside the time grid');
end
idx = round((ts - t_inter(1)) / dt) + 1;
end