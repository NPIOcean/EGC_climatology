
# Deal with matlab structrue CTD data
# load all data
```matlab

clear
close all

% load all data
d1 = load('HistHyd_NordicSeas_1980_1999.mat');
d2 = load('HistHyd_NordicSeas_2000_2019.mat');

% and stack them
dall = [d1.mat';d2.mat'];

n = numel(dall);
lat_all   = zeros(n,1);
lon_all   = zeros(n,1);

for i = 1:n
    all_lat(i)   = dall(i).lat;
    all_lon(i)   = dall(i).lon;
end

```
# Thorbjørns ROI definitions for refrence
```matlab

% For 1-til-1 validering av transect:  71 N, fra -25 Ø til -5 Ø.
 
% Overflatefelt/integrert til 200m bruker jeg:
 
% E: -30 E til 15 E
% N: 65 N til 80 N

% Define bounding box [minLat maxLat minLon maxLon]
% bbox = [65 80 -30 15];
bbox = [70 72 -25 -5];

% Find points within bounding box
inBox = find(all_lat >= bbox(1) & all_lat <= bbox(2) & all_lon >= bbox(3) & all_lon <= bbox(4));

% for larger boxes, split data into time slices to not run out-of-memory
% when unpacktin the structures

figure;
plot(all_lon, all_lat, '.');
xlabel('Longitude');
ylabel('Latitude');
title('Station Locations');

% Add bounding box to the figure
hold on;
rectangle('Position', [bbox(3), bbox(1), bbox(4) - bbox(3), bbox(2) - bbox(1)], ...
          'EdgeColor', 'r', 'LineWidth', 1.5, 'LineStyle', '--');
hold off;
grid on;
axis equal;
```

![figure_0.png](./climatology_media/figure_0.png)
# Filter for data in bounding box
```matlab

n = numel(inBox);

% Preallocate (if you want to store profiles)
press = cell(n,1);
temp  = cell(n,1);
sal  = cell(n,1);
source  = cell(n,1);
num = zeros(n,1);
lat   = zeros(n,1);
lon   = zeros(n,1);

for i = 1:numel(inBox)
    press{i} = dall(inBox(i)).press;
    temp{i}  = dall(inBox(i)).temp;
    sal{i}  = dall(inBox(i)).sal;
    source{i}  = dall(inBox(i)).source;
    lat(i)   = dall(inBox(i)).lat;
    lon(i)   = dall(inBox(i)).lon;
    num(i)   = dall(inBox(i)).time;
end

% cool jalb functions for unpack structures: https://jmlilly.net/code.html
p = cell2col(press);
t = cell2col(temp);
s = cell2col(sal);

p = col2mat(p)';
t = col2mat(t)';
s = col2mat(s)';

```
# Save as .mat (v7.3) and read with h5py or scipy.io
```matlab

% Save the variables in v7.3 format
save('./EGC_section.mat', 'p', 't', 's', 'lat', 'lon', 'num', 'source', '-v7.3');

% read in python
%
% with hdf5 library:
%
% import h5py
%
% with h5py.File('EGC_section.mat', 'r') as f:
%    p = f['p'][:]
%    t = f['t'][:]
%    s = f['s'][:]
%    lat = f['lat'][:]
%    lon = f['lon'][:]
%    num = f['num'][:]
%    source = f['source'][:]
%
% or scipy:
%
% from scipy.io import loadmat
%
% data = loadmat('EGC_section.mat')
% p = data['p']
% t = data['t']
% s = data['s']
% lat = data['lat']
% lon = data['lon']
% num = data['num']
% source = data['source']
% Also, to make sense of the matlab datenum format:
%
% from datetime import datetime, timedelta
% 
% matlab_datenum = 738885.75  # example (corresponds to 2022-05-15 18:00:00)
% 
% python_datetime = datetime.fromordinal(int(matlab_datenum)) \
%     + timedelta(days=matlab_datenum % 1) \
%     - timedelta(days=366)
% 
% print(python_datetime)
```
# Construct section and plot it
```matlab

i = find(isfinite(t.*s.*p));
lonbins = [-25:0.5:-5];
pbins = [0:10:2000];
lonmat = repmat(lon,[1,size(p,2)]);

% again, use jalb for fast 2D binning here: https://jmlilly.net/code.html
[tbin, lonmid, pmid] = twodstats(lonmat(i),p(i),t(i),lonbins,pbins);

figure;
pcolor(lonmid,-pmid,tbin); shading flat
colorbar
```

![figure_1.png](./climatology_media/figure_1.png)

```matlab
%% Adjust color range to focus on EGC
figure;
pcolor(lonmid,-pmid,tbin); shading flat
clim([-1.8 2])
colorbar
```

![figure_2.png](./climatology_media/figure_2.png)
# TS\-Diagram of EGC (lon <= \-17)
```matlab

figure;
hold on;
lonmat = repmat(lon,[1,size(p,2)]);
% plot(s',t', 'Color', 0.6*[1 1 1])
i = find(isfinite(t.*s.*p) & lonmat<=-17);
scatter(s(i),t(i), 2, p(i))

xlabel('Salinity (PSU)');
ylabel('Temperature (°C)');
title('Salinity vs. Temperature for Filtered Profiles');
xlim([34.5 35.2])
ylim([-1.2 3.5])
clim([0 800])
denscont(0)
colorbar
```

![figure_3.png](./climatology_media/figure_3.png)
