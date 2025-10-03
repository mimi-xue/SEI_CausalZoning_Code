clear; clc;

%% Step 1: Load Data
dtwTable = readtable('DTW_Result_Per_Region_Year.xlsx');
coordTable = readtable('Coordinated_Evolution_Results.xlsx');

coordTable.Properties.VariableNames(1:6) = {'Year','Region','Score','Coupling','Level','Coordination'};
dtwTable.Properties.VariableNames = {'Year','Region','DTW'};

%% Step 2: Merge & Normalize
T = outerjoin(coordTable, dtwTable, 'Keys', {'Year','Region'}, 'MergeKeys', true);
T.DTW_Norm = 1 - (T.DTW - min(T.DTW)) / (max(T.DTW) - min(T.DTW));  
T.Coord_Norm = (T.Coordination - min(T.Coordination)) / (max(T.Coordination) - min(T.Coordination));

%% Step 3: Calculate SEI & Level
alpha = 0.5;
T.SEI = alpha * T.DTW_Norm + (1 - alpha) * T.Coord_Norm;

T.Coordination_Level = strings(height(T),1);

for i = 1:height(T)
    D = T.Coordination(i);
    if D <= 0.1
        T.Coordination_Level(i) = "";
    elseif D <= 0.2
        T.Coordination_Level(i) = "";
    elseif D <= 0.3
        T.Coordination_Level(i) = "";
    elseif D <= 0.4
        T.Coordination_Level(i) = "";
    elseif D <= 0.5
        T.Coordination_Level(i) = "";
    elseif D <= 0.6
        T.Coordination_Level(i) = "";
    elseif D <= 0.7
        T.Coordination_Level(i) = "";
    elseif D <= 0.8
        T.Coordination_Level(i) = "";
    elseif D <= 0.9
        T.Coordination_Level(i) = "";
    else
        T.Coordination_Level(i) = "";
    end
end

%% Step 4: Export Enhanced Table
writetable(T, 'SEI_Enhanced_Results.xlsx');
disp('✅ Enhanced SEI table exported.');

%% Step 5: Visualizations

figure;
g = findgroups(T.Region);
gscatter(T.Year, T.SEI, g);
xlabel('Year'); ylabel('SEI Index'); grid on;
title('📈 Year-SEI Trend by Region');
saveas(gcf, 'SEI_Line_Trend.png');

figure;
boxchart(categorical(T.Year), T.SEI);
xlabel('Year'); ylabel('SEI Index');
title('📊 SEI Distribution Across Regions by Year');
saveas(gcf, 'SEI_Boxplot.png');


pivot = unstack(T(:,{'Year','Region','SEI'}), 'SEI','Year');
M = table2array(pivot(:,2:end));
figure;
imagesc(M); colormap(parula); colorbar;
xticks(1:length(pivot.Properties.VariableNames(2:end)));
xticklabels(pivot.Properties.VariableNames(2:end));
yticks(1:height(pivot));
yticklabels(pivot.Region);
title('🌡️ SEI Regional Heatmap');
saveas(gcf, 'SEI_Heatmap.png');

% 📊 
% 1. 
levels = ["","","","","", ...
          "","","","",""];

% 2.  ordinal categorical
T.Coordination_Level = categorical(T.Coordination_Level, levels, 'Ordinal', true);

% 3.  countcats 
levelCounts = countcats(T.Coordination_Level);

% 4. 
figure;
bar(levelCounts);
set(gca, 'XTickLabel', levels);  % 
xlabel('');
ylabel('');
title('');
grid on;
saveas(gcf, 'SEI_10_Level_Distribution.png');