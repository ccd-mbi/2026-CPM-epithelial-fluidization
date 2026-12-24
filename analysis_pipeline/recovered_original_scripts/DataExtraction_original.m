clear all
close all

baseDir1 = pwd;
% 1) Get only entries whose names start with "2026"
entries1 = dir('Contraction*');
% 2) Keep only directories (ignore files)
isDir1 = [entries1.isdir];
dirs1 = entries1(isDir1);
% Optional: sort by name (just to be consistent)
[~, idx] = sort({dirs1.name});
dirs1 = dirs1(idx);

% 3) Loop over each folder
for i = 1:numel(dirs1)

    display(i)

    subName = dirs1(i).name;
    subDir  = fullfile(baseDir1, subName);

    fprintf('--- Entering %s ---\n', subDir);
    cd(subDir);


    %% Start!

    baseDir2 = pwd;
    % 1) Get only entries whose names start with "2026"
    entries2 = dir('2026*');
    % 2) Keep only directories (ignore files)
    isDir2 = [entries2.isdir];
    dirs2 = entries2(isDir2);

    % Convert folder names to datetime
    dt = datetime({dirs2.name}, 'InputFormat', 'yyyy-M-d_H-m-s');
    
    % Optional: sort by name (just to be consistent)
    [~, idx2] = sort(dt);
    dirs2 = dirs2(idx2);

    % 3) Loop over each folder
    for j = 1:numel(dirs2)

        subName2 = dirs2(j).name;
        subDir2  = fullfile(baseDir2, subName2);

        fprintf('--- Entering %s ---\n', subDir2);
        cd(subDir2);

        data(:,i,j)=readmatrix('Output.dat');

        cd(baseDir2);
       
    end

    cd(baseDir1);
end


speed(:,:)=data(3,:,:)*20/8; % unit: µm/pixel
order(:,:)=data(4,:,:);
msd(:,:)=data(5,:,:);
corr(:,:)=data(6,:,:);

writematrix(speed,'speed.dat','Delimiter','tab')
writematrix(order,'order.dat','Delimiter','tab')
writematrix(msd,'msd.dat','Delimiter','tab')
writematrix(corr,'corr.dat','Delimiter','tab')

