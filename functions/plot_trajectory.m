function plot_trajectory(Ast, Mar, Mer, Time, Velocity)


textureImage = imread('SunTexture.jpg');
au = astroConstants(2); 
scale = 50;
R_Sun = 695700/au; %Sun Radius in AU
[XS, YS, ZS] = sphere(50);
XS = scale * XS * R_Sun;
YS = scale * YS * R_Sun;
ZS = scale * ZS * -R_Sun;

figure("Name","Orbit of the three bodies, during 1 period of " + int2str(Ast.id))
surf(XS, YS, ZS, 'FaceColor', 'texturemap', 'CData', textureImage, ...
    'EdgeColor', 'none', "DisplayName","Sun");
hold on
plot3(Ast.r(1,:)./au, Ast.r(2,:)./au, Ast.r(3,:)./au, 'b-',"LineWidth",2, ...
    "DisplayName","Asteroid "+int2str(Ast.id));
plot3(Mar.r(1,:)./au, Mar.r(2,:)./au, Mar.r(3,:)./au, 'r-',"LineWidth",2, ...
    "DisplayName","Mars");
plot3(Mer.r(1,:)./au, Mer.r(2,:)./au, Mer.r(3,:)./au, 'y-',"LineWidth",2, ...
    "DisplayName","Mercury");

%postion at tt
plot3(Ast.r(1,tt)./au, Ast.r(2,tt)./au, Ast.r(3,tt)./au,"o","MarkerSize",6, ...
"Color","blue","MarkerFaceColor","blue","HandleVisibility","off");
plot3(Mar.r(1,tt)./au, Mar.r(2,tt)./au, Mar.r(3,tt)./au,"o","MarkerSize",10, ...
"Color","red","MarkerFaceColor","red","HandleVisibility","off");
plot3(Mer.r(1,tt)./au, Mer.r(2,tt)./au, Mer.r(3,tt)./au,"o","MarkerSize",10, ...
"Color","yellow","MarkerFaceColor","yellow","HandleVisibility","off");
hold off

legend(Location="best");
xlabel('X [in AU]'); ylabel('Y [in AU]'); zlabel('Z [in AU]');
title('Mission Evolution during one Asteorid Orbit');
axis equal;
grid on;
end






end