% ========== Coordinated Evolution Index + DTW Distance Calculation ==========
clear; clc;

% Step 1: Load original data from Excel
data = readtable('xlsx');

% Ensure correct column names
data.Properties.VariableNames(1:4) = {'Year','Region','PM25','CO2'};

% Step 2: Sort data for sliding window DTW
data = sortrows(data, {'Region', 'Year'});
regions = unique(data.Region);
window = 5;  % sliding window length，
dtwResults = {};

for i = 1:length(regions)
    region = regions(i);
    regionData = data(strcmp(data.Region, region), :);

    years = regionData.Year;
    pm25 = regionData.PM25;
    co2 = regionData.CO2;

    for j = 1:(length(years) - window + 1)
        % 
        y_segment = years(j + window - 1);
        pm25_segment = pm25(j : j + window - 1);
        co2_segment = co2(j : j + window - 1);

        % 
        co2_segment(co2_segment < 0) = 0;

        % DTW 
        dtw_dist = dtw_distance(pm25_segment, co2_segment);

        % 
        dtwResults(end+1,:) = {y_segment, region, dtw_dist}; %#ok<SAGROW>
    end
end

% Step 3: Output result to Excel
dtwTable = cell2table(dtwResults, 'VariableNames', {'Year','Region','DTW'});
writetable(dtwTable, 'DTW_Result_Per_Region_Year.xlsx');

disp('✅ DTW distance calculation completed and saved.');

% ======= DTW Distance Function =========
function d = dtw_distance(s, t)
    ns = length(s); nt = length(t);
    D = inf(ns+1, nt+1);
    D(1,1) = 0;
    for i = 2:ns+1
        for j = 2:nt+1
            cost = abs(s(i-1) - t(j-1));
            D(i,j) = cost + min([D(i-1,j), D(i,j-1), D(i-1,j-1)]);
        end
    end
    d = D(end,end);
end