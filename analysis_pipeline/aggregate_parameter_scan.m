% Aggregate Output.dat files from a parameter-scan directory.
%
% Run this script from a condition directory such as:
%   Protrusion/
%   Contraction/
%
% Expected folder layout:
%   Protrusion_P32_V0p25/2026-.../Output.dat
%   Protrusion_P32_V0p50/2026-.../Output.dat
%   ...
%
% Each Output.dat contains:
%   1 msd_start
%   2 msd_end
%   3 mean speed
%   4 directional order
%   5 MSD exponent
%   6 spatial correlation length

clear all
close all

baseDir1 = pwd;
entries1 = dir('*_P32_V*');
dirs1 = entries1([entries1.isdir]);
[~, idx] = sort({dirs1.name});
dirs1 = dirs1(idx);

for i = 1:numel(dirs1)
    subName = dirs1(i).name;
    subDir = fullfile(baseDir1, subName);
    fprintf('--- Entering %s ---\n', subDir);
    cd(subDir);

    baseDir2 = pwd;
    entries2 = dir('2026*');
    dirs2 = entries2([entries2.isdir]);

    if isempty(dirs2)
        warning('No replicate folders found in %s', baseDir2)
        cd(baseDir1)
        continue
    end

    dt = datetime({dirs2.name}, 'InputFormat', 'yyyy-M-d_H-m-s');
    [~, idx2] = sort(dt);
    dirs2 = dirs2(idx2);

    for j = 1:numel(dirs2)
        subName2 = dirs2(j).name;
        subDir2 = fullfile(baseDir2, subName2);
        fprintf('--- Reading %s ---\n', subDir2);
        cd(subDir2);
        data(:, i, j) = readmatrix('Output.dat');
        cd(baseDir2);
    end

    cd(baseDir1);
end

% The original figure converted speed using 20/8 micrometers per pixel.
speed(:, :) = data(3, :, :) * 20 / 8;
order(:, :) = data(4, :, :);
msd(:, :) = data(5, :, :);
corr(:, :) = data(6, :, :);

writematrix(speed, 'speed.dat', 'Delimiter', 'tab')
writematrix(order, 'order.dat', 'Delimiter', 'tab')
writematrix(msd, 'msd.dat', 'Delimiter', 'tab')
writematrix(corr, 'corr.dat', 'Delimiter', 'tab')
