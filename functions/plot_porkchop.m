function plot_porkchop(Time, Velocity)
%+20 in clim for readability of the minimum
%Leg 1
x1 = datenum(2000,1,1,0,0,0) + Time.tdep1_vec;

figure('Name','Leg 1');
subplot(2,1,1);
contourf(x1, Time.tof1_vec, Velocity.dep1, 30, 'LineColor','none');
datetick('x', 'dd mmm yyyy', 'keeplimits');xtickangle(30);
clim([min(Velocity.dep1(:)), min(Velocity.dep1(:)) + 20]);colorbar;
title('Leg 1: \Delta v_{dep} at asteroid [km/s]'); ylabel('ToF [days]');

subplot(2,1,2);
contourf(x1, Time.tof1_vec, Velocity.arr1, 30, 'LineColor','none');
datetick('x', 'dd mmm yyyy', 'keeplimits');xtickangle(30);
clim([min(Velocity.arr1(:)), min(Velocity.arr1(:)) + 20]);colorbar;
title('Leg 1: v_\infty^- at Mars [km/s]'); ylabel('ToF [days]');
xlabel('Departure date');

%Leg 2
x2 = datenum(2000,1,1,0,0,0) + Time.tdep2_vec;

figure('Name','Leg 2');
subplot(2,1,1);
contourf(x2, Time.tof2_vec, Velocity.dep2, 30, 'LineColor','none');
datetick('x', 'dd mmm yyyy', 'keeplimits');xtickangle(30);
clim([min(Velocity.dep2(:)), min(Velocity.dep2(:)) + 20]);colorbar;
title('Leg 2: v_\infty^+ at Mars [km/s]'); ylabel('ToF [days]');

subplot(2,1,2);
contourf(x2, Time.tof2_vec, Velocity.arr2, 30, 'LineColor','none');
datetick('x', 'dd mmm yyyy', 'keeplimits');xtickangle(30);
clim([min(Velocity.arr2(:)), min(Velocity.arr2(:)) + 20]);colorbar;
title('Leg 2: \Delta v_{arr} at Mercury'); ylabel('ToF [days]');
xlabel('Fly-by date');
end