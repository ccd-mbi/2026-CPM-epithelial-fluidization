clear all
close all

baseDir = pwd;
% 1) Get only entries whose names start with "2026"
entries = dir('2026*');
% 2) Keep only directories (ignore files)
isDir = [entries.isdir];
dirs = entries(isDir);
% Optional: sort by name (just to be consistent)
[~, idx] = sort({dirs.name});
dirs = dirs(idx);

% 3) Loop over each folder
for k = 1:numel(dirs)
    
    display(k)

    clearvars -except k dirs baseDir
    close all


    subName = dirs(k).name;
    subDir  = fullfile(baseDir, subName);

    fprintf('--- Entering %s ---\n', subDir);
    cd(subDir);


    %% Start!


    %%
    IMAGE_SAVE = 0;

    msd_start=700;
    msd_end=msd_start+150;

    mcs_itvl=5; %[mcs]
    xmin=0; ymin=0;
    xmax=319; ymax=319;
    cutoff = (xmax-xmin)*0.25; % cutt off value to handle with bc effects.

    %%
    cnt=1;
    for mcs=5:5:5710 %2290
        filename = ['polarity_axis/pol_axis',num2str(mcs),'.dat'];
        if ~isfile(filename)
            fprintf('File not found: %s\n', filename);
            break;   % stop the loop
        end
        data(:,:,cnt)=readmatrix(filename);
        cnt=cnt+1;
    end

    xpos(:,:)=data(:,1,:);
    ypos(:,:)=data(:,2,:);

    % Note: the following u and v contain wrong info with periodic bc.
    u = xpos(:,2:end) - xpos(:,1:end-1);
    v = ypos(:,2:end) - ypos(:,1:end-1);

    [r1 c1]=find(u > cutoff);
    for i=1:length(r1)
        tmp = xpos(r1(i),c1(i)+1) - xmax;
        u(r1(i),c1(i)) = tmp - xpos(r1(i),c1(i));
    end

    [r2 c2]=find(u < -cutoff);
    for i=1:length(r2)
        tmp = xpos(r2(i),c2(i)+1) + xmax;
        u(r2(i),c2(i)) = tmp - xpos(r2(i),c2(i));
    end

    [r3 c3]=find(v > cutoff);
    for i=1:length(r3)
        tmp = ypos(r3(i),c3(i)+1) - ymax;
        v(r3(i),c3(i)) = tmp - ypos(r3(i),c3(i));
    end

    [r4 c4]=find(v < -cutoff);
    for i=1:length(r4)
        tmp = ypos(r4(i),c4(i)+1) + ymax;
        v(r4(i),c4(i)) = tmp - ypos(r4(i),c4(i));
    end


    %% Note: something is wrong in v. y-position around the boundary
    range = (max(u(:))-min(u(:)))/2;

    [r5 c5] = find(abs(v) > range);
    for i=1:length(r5)
        xpos(r5(i),c5(i)+1:end)=NaN;
        ypos(r5(i),c5(i)+1:end)=NaN;
        u(r5(i),c5(i):end)=NaN;
        v(r5(i),c5(i):end)=NaN;
    end

    %figure, histogram(u(:)); figure, histogram(v(:)); %for check

    %%
    speed = sqrt(u.*u + v.*v)/mcs_itvl;
    %figure, histogram(speed(:))

    %% Update
    [r c]=find(isnan(speed));
    cellid_remove = unique(r);

    xpos(cellid_remove,:)=[];
    ypos(cellid_remove,:)=[];
    u(cellid_remove,:)=[];
    v(cellid_remove,:)=[];
    speed(cellid_remove,:)=[];

    %% test
    %{
[r c] = find(speed>2)

i=8;
[r(i), c(i), speed(r(i),c(i))]
[xpos(r(i),c(i)-1), ypos(r(i),c(i)-1)]
[xpos(r(i),c(i)), ypos(r(i),c(i))]
[xpos(r(i),c(i)+1), ypos(r(i),c(i)+1)]
[xpos(r(i),c(i)+2), ypos(r(i),c(i)+2)]

    %}

    m_speed = median(speed);
    sm_speed = smooth(m_speed,10);
    s_speed = std(speed);
    ss_speed = smooth(s_speed,10);

    figure, hold on; plot(m_speed); plot(sm_speed); plot(s_speed); plot(ss_speed); hold off;
    title('Speed, median+std')
    saveas(gcf, 'Speed.png')

    %% Directional order parameter
    uu = u./speed/mcs_itvl;
    vv = v./speed/mcs_itvl;
    m_uu = nanmean(uu);
    m_vv = nanmean(vv);
    S = sqrt(m_uu.*m_uu + m_vv.*m_vv);
    sS = smooth(S,10);

    figure, plot(S); hold on; plot(sS); hold off;
    title('Directional order parameter')
    saveas(gcf, 'DirectionalOrderPrm.png')


    %% MSD %%
    mcs=[1*5:5:(msd_end-msd_start)*5];

    msd_xpos = cumsum(u,2);
    msd_ypos = cumsum(v,2);

    for t = 1 : msd_end-msd_start
        tmp=(msd_xpos(:,msd_start+t:msd_end)-msd_xpos(:,msd_start:msd_end-t)).^2 + (msd_ypos(:,msd_start+t:msd_end)-msd_ypos(:,msd_start:msd_end-t)).^2;
        msd(t,:)=mean(tmp,2);
    end
    msd2=mean(msd,2);
    %figure, plot(mcs, msd2)

    tmp_t = [10:5:100];
    tmp_y = [10:5:100]*100;

    figure,
    loglog(mcs, msd2)
    hold on
    loglog(tmp_t,tmp_y)
    hold off
    title('loglog msd')
    saveas(gcf, 'msd_loglog.png')

    % fitting with linear line to get the slope

    coefs = polyfit(log(mcs), log(msd2), 1);

    %% Spatial Correlation Analysis
    range = 20; %(Range to take average of vectors)

    mcs_max=size(u,2);

    lat_u(1:100,1:100,1:mcs_max)=NaN;
    lat_v(1:100,1:100,1:mcs_max)=NaN;
    lat_speed(1:100,1:100,1:mcs_max)=NaN;

    xy_itvl = xmax/100;
    display('To lattice')
    for mcs=msd_start:msd_end
        if mod(mcs,20)==0
            display(mcs)
        end
        for i=1:100
            for j=1:100
                tmpx = xy_itvl*(i-0.5);
                tmpy = xy_itvl*(j-0.5);

                xx = xpos(:,mcs);
                yy = ypos(:,mcs);

                dist = sqrt((tmpx-xx).^2 + (tmpy-yy).^2);
                lst = find(dist<range);
                if isempty(lst)
                    display('empty lattice!')
                end

                lat_u(j,i,mcs)=mean(u(lst,mcs));
                lat_v(j,i,mcs)=mean(v(lst,mcs));
            end
        end

        lat_speed(:,:,mcs) = sqrt(lat_u(:,:,mcs).^2 + lat_v(:,:,mcs).^2)/mcs_itvl;
    end


    if IMAGE_SAVE==1

        [X,Y] = meshgrid(1:100,1:100);

        global r_max r_min intensity_max intensity_min;
        r_max=1; % fixed
        r_min=0; % fixed

        intensity_max=0.2;
        intensity_min=0.01;

        foldername=[datestr(datetime)];
        mkdir(foldername)

        for mcs=msd_start:msd_end
            if mod(mcs,20)==0
                display(mcs)
            end

            uu=lat_u(:,:,mcs)./lat_speed(:,:,mcs);
            vv=lat_v(:,:,mcs)./lat_speed(:,:,mcs);

            % Foreground image
            ori=(atan2(vv,uu)+pi)/(2*pi);
            cmap=Imd_Lut(hsv,16,16);

            [lut_img,~] = DataConversion_IMD(cmap, ori, lat_speed(:,:,mcs), 16, 16);
            lut_img = reshape(lut_img, [100,100]);

            figure(1)
            h2=axes;
            p2=pcolor(lut_img);
            p2.EdgeColor='none';
            set(h2,'color','none','visible','off')
            caxis(h2,[1 256])
            colormap(h2,cmap);
            set(h2,'ydir','normal');
            daspect(h2, [1 1 1])

            drawnow

            filename=[foldername, '/', 'opticflow',num2str(mcs),'.png'];
            saveas(gcf, filename);

            % ----- Top axes: transparent quiver -----

            % Draw quiver *on* the transparent axes
            figure(3)
            h3 = axes;
            quiver(h3, X(1:2:end,1:2:end), Y(1:2:end,1:2:end), ...
                uu(1:2:end,1:2:end), vv(1:2:end,1:2:end), ...
                'AutoScale', 'on', 'Color', 'k');          % default black arrows
            xlim([0 100]); ylim([0 100]);
            daspect(h3, [1 1 1]);

            drawnow

            filename=[foldername, '/', 'quiver',num2str(mcs),'.png'];
            saveas(gcf, filename);

        end

    end

    %% Spatial Correlation
    xy_interval = 800/100; %Unit: µm/pixel, [1 cell = 20 µm]
    display('Calculation of Spatial Correlation')
    t=0;
    for mcs=msd_start:msd_end
        t = t+1;
        if mod(mcs,20)==0
            display(mcs)
        end

        tmp_x = lat_u(:,:,mcs)/mcs_itvl;
        tmp_y = lat_v(:,:,mcs)/mcs_itvl;

        ave_x=mean(tmp_x(:));
        ave_y=mean(tmp_y(:));

        %    dlt_x = tmp_x-ave_x;
        %    dlt_y = tmp_y-ave_y;

        dlt_x = tmp_x;
        dlt_y = tmp_y;


        % Numerator
        numer = xcorr2(dlt_x)+xcorr2(dlt_y);

        % Denominator
        tmp1=dlt_x.*dlt_x;
        tmp2=dlt_y.*dlt_y;
        denom = sum(tmp1(:))+sum(tmp2(:));

        % Spatial Correlation Function of Velocity
        spatialcorr = numer/denom;
        %    figure, surf(spatialcorr)

        %%
        x = ([1:199] -100)*xy_interval;
        y = ([1:199] -100)*xy_interval;
        [X,Y] = meshgrid(x,y);
        r = sqrt(X.*X + Y.*Y); % unit is now micron
        %    figure, surf(r)

        tmp_r=r;
        cnt=1;
        for i=1:100
            for j=1:100
                tmp_corr=[];

                tmp = tmp_r(i,j);

                if ~isnan(tmp)
                    [m,n] = find(tmp == tmp_r);

                    for l=1:length(m)
                        tmp_corr(l)=spatialcorr(m(l),n(l));
                        tmp_r(m(l),n(l))=nan;
                    end

                    corr_func(cnt,1) = tmp;
                    corr_func(cnt,2) = mean(tmp_corr);

                    cnt = cnt+1;

                end
            end
        end

        corr_func = sortrows(corr_func,1);

        %   plot(corr_func(:,1),corr_func(:,2),'.')
        %    pause (0.5)

        %    figure, plot(corr_func(:,1))

        indx = min(find(corr_func(:,2)<0.5==1));
        corr_length(t) = corr_func(indx,1);

        bin_len = 5; % [µm]
        edges = 0:bin_len:max(corr_func(:,1));      % Bin edges
        binIdx = discretize(corr_func(:,1), edges); % Assign each x to a bin
        T = groupsummary(corr_func(:,2), binIdx, "mean");

        %{
    plot(edges, T)
    xlim([0 450])
    pause (0.5)
        %}

    end

    scorr_length=smooth(corr_length,10);
    figure, plot(scorr_length)
    title('Spatial correlation length')
    saveas(gcf, 'SpatialCorrelationLength.png')

    %% Output
    speed_mean = mean(sm_speed(msd_start+5:msd_end-5));
    ord_mean = mean(sS(msd_start+5:msd_end-5));
    corr_mean = mean(scorr_length(5:end-5));

    output=[msd_start, msd_end, speed_mean, ord_mean, coefs(1), corr_mean]'
    writematrix(output, 'Output.dat');



    % Go back to the original folder
    cd(baseDir);
    fprintf('--- Back to %s ---\n', baseDir);

end

