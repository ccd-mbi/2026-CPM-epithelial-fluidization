clear all
close all
%%

t_start=1;
t_end=11;
row_len=731;
col_len=731;

%% Input Parameters
%trackmate_filename='track/export.csv';
trackmate_filename='export.csv';
time_itvl=1; %[timeframe] input time inverval of TrackMate
time_itvl_real=5; % [mcs] input time intervals of your time-lapse images
pixlen=1; % [ƒÊm/pixel] % Apply if trackmate data is of a unit "micron". If the unit is pixel, the value should be 1.

%% Data import -- Trackmates
A = readmatrix(trackmate_filename);
data = double(A);

% Added on 240221 due to the change to readmatrix
data(:,1)=[];

% sometime I found Nan in TrackID column. So the following is a process to
% remove Nan row
data(find(isnan(data(:,2))),:)=[];

%% Structure in "data" - Read from ID columns
% col:2 -> Track_ID
% col:4 -> positon_x
% col:5 -> position_y
% col:7 -> time (mcs)
% col:8 -> timeframe
% col:24 -> elipse theta
% col:25 -> elipse aspect ratio
% col:26 -> area
% col:28 -> circularity

%% elipse theta celibration [-pi/2,pi] -> [-pi/2,pi/2]
list=find(data(:,24)>pi*0.5);
data(list,24) = data(list,24) - pi;

%% Data ROI_Rearrangement
id_max=max(data(:,2));

position=NaN(id_max+1, 2, t_end -t_start +1); % (cell_id, coordinate(x,y), time), trackmate‚Ìid‚Í0‚©‚ç‚Í‚¶‚Ü‚éBMatlab‚Å‚Í+1‚µ‚Ä‚¨‚­B
velocity=NaN(id_max+1, 3, t_end -t_start);
theta=NaN(id_max+1, t_end -t_start);
ar=NaN(id_max+1, t_end -t_start);

%% Create Position Matrix
position=GetPositionMatrix_TrackMate(t_start, t_end,time_itvl, data, position);

%% Caluculation of velocity
velocity=Velocity_TrackMate(time_itvl_real, t_start, t_end, position);

unit_u(:,:)=velocity(:,1,:)./velocity(:,3,:);
unit_v(:,:)=velocity(:,2,:)./velocity(:,3,:);
angle=atan2(unit_v, unit_u);
speed(:,:)=velocity(:,3,:);

%%
for t=1:t_end-t_start
    tt = (t-1)*time_itvl; % Interval of Time Frame on csv sheet
    list=find(data(:,8)==tt); % Timeframe
    indx=data(list,2)+1; %
    theta(indx,t)=data(list,24); % Cellpose elipse angle
    ar(indx,t)=data(list,25); % Cellpose elipse aspect ratio
end

%% Selection %%
cnt=1;
for i=1:id_max+1
    if sum(isnan(theta(i,:)))==0 && sum(isnan(unit_u(i,:)))==0
        unit_u2(cnt,:)=unit_u(i,:);
        unit_v2(cnt,:)=unit_v(i,:);
        angle2(cnt,:)=angle(i,:);
        speed2(cnt,:)=speed(i,:);
        theta2(cnt,:)=theta(i,:);
        ar2(cnt,:)=ar(i,:);

        cnt=cnt+1;
    end
end

figure, histogram(speed2)
saveas(gcf,'speed.png')
writematrix(speed2(:),'speed.dat');


figure, histogram(ar2)
saveas(gcf,'ar.png')
writematrix(ar2(:),'ar.dat');

x_theta2=cos(theta2);
y_theta2=sin(theta2);

%figure, histogram(angle2,100)
%figure, histogram(theta2,100)
%figure, histogram(atan2(y_theta,x_theta),100)

ord1 = unit_u2.*x_theta2 + unit_v2.*y_theta2;
ord1=abs(ord1);

%figure, plot(ord1(1,:))

%list=find(speed2>1); figure, histogram(ord1(list))

ord2 = ord1(:);
list = find(isnan(ord2));
ord2(list)=[];

figure, h = histogram(ord2,20,'Normalization','probability')
saveas(gcf, 'ord.png')
writematrix(h.Values','pdf.dat');

%figure, scatter(ar2(:),ord2,'.')
