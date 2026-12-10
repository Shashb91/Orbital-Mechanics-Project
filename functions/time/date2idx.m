function idx = date2idx(date, t_inter)
dt  = t_inter(2) - t_inter(1);
ts = date2mjd2000(date);       % [s] since t0
if ts < t_inter(1) || ts > t_inter(end)
     error('date2idx: date outside the time grid');
end
idx = round((ts - t_inter(1)) / dt) + 1;
end