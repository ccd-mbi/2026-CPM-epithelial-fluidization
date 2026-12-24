%% -- Interpolation -- %%
function [Zq, xq, yq] = Get2DInterpolation(Z, xvals, yvals, nx, ny)

[X, Y] = meshgrid(xvals, yvals);   % original (non-uniform) grid

xq = linspace(min(xvals), max(xvals), nx);   % uniform x
yq = linspace(min(yvals), max(yvals), ny);   % uniform y

[Xq, Yq] = meshgrid(xq, yq);                 % query grid

Zq = interp2(X, Y, Z, Xq, Yq, 'linear');   % or 'spline', 'makima', 'linear', 'cubic'

end