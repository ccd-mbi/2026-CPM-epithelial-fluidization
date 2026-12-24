% Quantify one CPM simulation run from raw polarity_axis outputs.
%
% Input:
%   A simulation run folder containing polarity_axis/pol_axis*.dat files.
%   Each polarity file has one row per cell:
%     center_x, center_y, polarity_vector_x, polarity_vector_y
%
% Output:
%   Output.dat with rows:
%     1: first saved frame used for analysis
%     2: last saved frame used for analysis
%     3: mean speed
%     4: directional order parameter
%     5: MSD exponent
%     6: spatial correlation length

clear all
close all

IMAGE_SAVE = 0;

msd_start = 700;
msd_end = msd_start + 150;

mcs_itvl = 5; % MCS between saved frames
xmin = 0; ymin = 0;
xmax = 319; ymax = 319;
cutoff = (xmax - xmin) * 0.25;

cnt = 1;
for mcs = 5:5:5710
    filename = ['polarity_axis/pol_axis', num2str(mcs), '.dat'];
    if ~isfile(filename)
        fprintf('File not found: %s\n', filename);
        break
    end
    data(:, :, cnt) = readmatrix(filename);
    cnt = cnt + 1;
end

xpos(:, :) = data(:, 1, :);
ypos(:, :) = data(:, 2, :);

u = xpos(:, 2:end) - xpos(:, 1:end-1);
v = ypos(:, 2:end) - ypos(:, 1:end-1);

% Correct periodic boundary crossings in x and y.
[r1, c1] = find(u > cutoff);
for i = 1:length(r1)
    tmp = xpos(r1(i), c1(i)+1) - xmax;
    u(r1(i), c1(i)) = tmp - xpos(r1(i), c1(i));
end

[r2, c2] = find(u < -cutoff);
for i = 1:length(r2)
    tmp = xpos(r2(i), c2(i)+1) + xmax;
    u(r2(i), c2(i)) = tmp - xpos(r2(i), c2(i));
end

[r3, c3] = find(v > cutoff);
for i = 1:length(r3)
    tmp = ypos(r3(i), c3(i)+1) - ymax;
    v(r3(i), c3(i)) = tmp - ypos(r3(i), c3(i));
end

[r4, c4] = find(v < -cutoff);
for i = 1:length(r4)
    tmp = ypos(r4(i), c4(i)+1) + ymax;
    v(r4(i), c4(i)) = tmp - ypos(r4(i), c4(i));
end

% Remove cells with unresolved y-boundary artifacts.
range = (max(u(:)) - min(u(:))) / 2;
[r5, c5] = find(abs(v) > range);
for i = 1:length(r5)
    xpos(r5(i), c5(i)+1:end) = NaN;
    ypos(r5(i), c5(i)+1:end) = NaN;
    u(r5(i), c5(i):end) = NaN;
    v(r5(i), c5(i):end) = NaN;
end

speed = sqrt(u .* u + v .* v) / mcs_itvl;

[r, ~] = find(isnan(speed));
cellid_remove = unique(r);
xpos(cellid_remove, :) = [];
ypos(cellid_remove, :) = [];
u(cellid_remove, :) = [];
v(cellid_remove, :) = [];
speed(cellid_remove, :) = [];

m_speed = median(speed);
sm_speed = smooth(m_speed, 10);
s_speed = std(speed);
ss_speed = smooth(s_speed, 10);

figure
hold on
plot(m_speed)
plot(sm_speed)
plot(s_speed)
plot(ss_speed)
hold off
title('Speed, median+std')
saveas(gcf, 'Speed.png')
close(gcf)

% Directional order parameter.
uu = u ./ speed / mcs_itvl;
vv = v ./ speed / mcs_itvl;
m_uu = nanmean(uu);
m_vv = nanmean(vv);
S = sqrt(m_uu .* m_uu + m_vv .* m_vv);
sS = smooth(S, 10);

figure
plot(S)
hold on
plot(sS)
hold off
title('Directional order parameter')
saveas(gcf, 'DirectionalOrderPrm.png')
close(gcf)

% MSD exponent.
mcs = 5:5:(msd_end - msd_start) * 5;
msd_xpos = cumsum(u, 2);
msd_ypos = cumsum(v, 2);

for t = 1:msd_end-msd_start
    tmp = (msd_xpos(:, msd_start+t:msd_end) - msd_xpos(:, msd_start:msd_end-t)).^2 ...
        + (msd_ypos(:, msd_start+t:msd_end) - msd_ypos(:, msd_start:msd_end-t)).^2;
    msd(t, :) = mean(tmp, 2);
end
msd2 = mean(msd, 2);

figure
loglog(mcs, msd2)
hold on
loglog(10:5:100, (10:5:100) * 100)
hold off
title('loglog msd')
saveas(gcf, 'msd_loglog.png')
close(gcf)

coefs = polyfit(log(mcs), log(msd2), 1);

% Spatial correlation length.
averaging_radius = 20;
mcs_max = size(u, 2);

lat_u(1:100, 1:100, 1:mcs_max) = NaN;
lat_v(1:100, 1:100, 1:mcs_max) = NaN;
lat_speed(1:100, 1:100, 1:mcs_max) = NaN;

xy_itvl = xmax / 100;
disp('Coarse-graining velocity vectors to a 100 x 100 lattice')
for mcs = msd_start:msd_end
    if mod(mcs, 20) == 0
        disp(mcs)
    end
    for i = 1:100
        for j = 1:100
            tmpx = xy_itvl * (i - 0.5);
            tmpy = xy_itvl * (j - 0.5);

            xx = xpos(:, mcs);
            yy = ypos(:, mcs);

            dist = sqrt((tmpx - xx).^2 + (tmpy - yy).^2);
            lst = find(dist < averaging_radius);
            lat_u(j, i, mcs) = mean(u(lst, mcs));
            lat_v(j, i, mcs) = mean(v(lst, mcs));
        end
    end
    lat_speed(:, :, mcs) = sqrt(lat_u(:, :, mcs).^2 + lat_v(:, :, mcs).^2) / mcs_itvl;
end

if IMAGE_SAVE == 1
    [X, Y] = meshgrid(1:100, 1:100);
    foldername = datestr(datetime);
    mkdir(foldername)
    for mcs = msd_start:msd_end
        uu = lat_u(:, :, mcs) ./ lat_speed(:, :, mcs);
        vv = lat_v(:, :, mcs) ./ lat_speed(:, :, mcs);
        figure(3)
        quiver(X(1:2:end, 1:2:end), Y(1:2:end, 1:2:end), ...
            uu(1:2:end, 1:2:end), vv(1:2:end, 1:2:end), ...
            'AutoScale', 'on', 'Color', 'k');
        xlim([0 100])
        ylim([0 100])
        daspect([1 1 1])
        saveas(gcf, [foldername, '/', 'quiver', num2str(mcs), '.png'])
    end
end

xy_interval = 800 / 100; % micrometers per coarse grid point
disp('Calculating spatial velocity correlation')
t = 0;
for mcs = msd_start:msd_end
    t = t + 1;
    if mod(mcs, 20) == 0
        disp(mcs)
    end

    tmp_x = lat_u(:, :, mcs) / mcs_itvl;
    tmp_y = lat_v(:, :, mcs) / mcs_itvl;

    numer = xcorr2(tmp_x) + xcorr2(tmp_y);
    denom = sum(tmp_x(:) .* tmp_x(:)) + sum(tmp_y(:) .* tmp_y(:));
    spatialcorr = numer / denom;

    x = ((1:199) - 100) * xy_interval;
    y = ((1:199) - 100) * xy_interval;
    [X, Y] = meshgrid(x, y);
    r = sqrt(X .* X + Y .* Y);

    tmp_r = r;
    cnt = 1;
    corr_func = [];
    for i = 1:100
        for j = 1:100
            tmp = tmp_r(i, j);
            if ~isnan(tmp)
                [m, n] = find(tmp == tmp_r);
                tmp_corr = [];
                for l = 1:length(m)
                    tmp_corr(l) = spatialcorr(m(l), n(l));
                    tmp_r(m(l), n(l)) = NaN;
                end
                corr_func(cnt, 1) = tmp;
                corr_func(cnt, 2) = mean(tmp_corr);
                cnt = cnt + 1;
            end
        end
    end

    corr_func = sortrows(corr_func, 1);
    indx = min(find(corr_func(:, 2) < 0.5 == 1));
    corr_length(t) = corr_func(indx, 1);
end

scorr_length = smooth(corr_length, 10);
figure
plot(scorr_length)
title('Spatial correlation length')
saveas(gcf, 'SpatialCorrelationLength.png')
close(gcf)

speed_mean = mean(sm_speed(msd_start+5:msd_end-5));
ord_mean = mean(sS(msd_start+5:msd_end-5));
corr_mean = mean(scorr_length(5:end-5));

output = [msd_start, msd_end, speed_mean, ord_mean, coefs(1), corr_mean]';
writematrix(output, 'Output.dat');
