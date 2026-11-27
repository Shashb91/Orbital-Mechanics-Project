function plotOrbit(Y)
textureImage = imread('SunTexture.jpg');
au = astroConstants(2);
scale = 50;
R_Sun = 695700/au; %Sun Radius in AU

[XS, YS, ZS] = sphere(50);
XS = scale * XS * R_Sun;
YS = scale * YS * R_Sun;
ZS = scale * ZS * -R_Sun;

figure()
plot3( Y(:,1)./au, Y(:,2)./au, Y(:,3)./au, 'r-',"LineWidth",2)
hold on
surf( XS, YS, ZS, 'FaceColor', 'texturemap', 'CData', textureImage, ...
    'EdgeColor', 'none' );
hold off

xlabel('X [in AU]'); ylabel('Y [in AU]'); zlabel('Z [in AU]');
title('Asreroid orbit');
axis equal;
grid on;

end