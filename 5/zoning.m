%% xiugai4_K4.m — Force 4 zones and export Table 6 (tables only)
clear; clc; close all;

in_path  = 'SEI_GIS_Data.xlsx';
out6     = 'Table6_Zone_Summary.xlsx';

assert(exist(in_path,'file')==2, 'Input not found: %s', in_path);
T = readtable(in_path, 'VariableNamingRule','preserve');
vars = T.Properties.VariableNames;

%% ----- Resolve columns (robust aliases) -----
region_alias = {'Region','region','','','','City','County','Name'};
sei_alias    = {'SEI','sei','Synergy','SynergisticEvolutionIndex','',''};
zone_alias   = {'GovernanceZone','Zone','Cluster','',''};

rCol = find_first_col(vars, region_alias);
sCol = find_first_col(vars, sei_alias);
zCol = find_first_col(vars, zone_alias); % optional

assert(~isempty(rCol) && ~isempty(sCol), ...
  'Need columns for Region and SEI. Tried aliases: Region=%s ; SEI=%s', ...
  strjoin(region_alias,','), strjoin(sei_alias,','));

Region = T{:, rCol};
if iscell(Region) || isstring(Region)
    Region = string(Region);
else
    Region = string(num2str(Region));
end

SEI = to_double(T{:, sCol});
ok = ~isnan(SEI);
Region = Region(ok);
SEI    = SEI(ok);
n      = numel(SEI);
assert(n>=10,'Too few valid rows for analysis (n=%d).', n);

%% ----- Zones: prefer existing 4-class label; else force K=4 k-means -----
use_existing = false; Z = [];
if ~isempty(zCol)
    Zraw = T{ok, zCol};
    Ztmp = to_double(Zraw);
    if any(isnan(Ztmp))
        [~,~,Ztmp] = unique(string(Zraw)); % string/cell fallback
    end
    u = unique(Ztmp);
    if numel(u) == 4
        Z = Ztmp; use_existing = true;
    end
end

if ~use_existing
    % Force K=4 on 1D SEI, multiple restarts; ensure each cluster >=2 obs
    rng(2025);
    K = 4;
    X = SEI(:);
    Z = [];
    for tries = 1:200
        Zk = kmeans_1d(X, K, 30, 2000);
        % 
        ok_sizes = all(arrayfun(@(kk) sum(Zk==kk)>=2, 1:K));
        if ok_sizes, Z = Zk; break; end
    end
    if isempty(Z)
        %  >=2
        Z = kmeans_1d(X, K, 60, 3000);
        cnt = arrayfun(@(kk) sum(Z==kk), 1:K);
        while any(cnt<2)
            [~, smallK] = min(cnt);
            cents = arrayfun(@(kk) mean(X(Z==kk),'omitnan'), 1:K);
            d = abs(cents - cents(smallK)); d(smallK) = inf;
            [~, nearK] = min(d);
            Z(Z==smallK) = nearK;
            % 压缩并按质心排序重编号
            uniq = unique(Z);
            cents2 = zeros(numel(uniq),1);
            for ii=1:numel(uniq), cents2(ii)=mean(X(Z==uniq(ii)),'omitnan'); end
            [~, ord] = sort(cents2); Z2 = zeros(size(Z));
            for ii=1:numel(uniq), Z2(Z==uniq(ord(ii))) = ii; end
            Z = Z2;
            cnt = arrayfun(@(kk) sum(Z==kk), 1:numel(unique(Z)));
            % <4，K=4
            if numel(unique(Z)) < 4
                Z = kmeans_1d(X, K, 80, 5000);
                cnt = arrayfun(@(kk) sum(Z==kk), 1:K);
            end
        end
    end
end

%  Zone 1..4
K = 4;
means_tmp = arrayfun(@(k) mean(SEI(Z==k),'omitnan'), 1:K);
[~, ord] = sort(means_tmp, 'ascend');
Z_ordered = zeros(size(Z));
for k=1:K, Z_ordered(Z==ord(k)) = k; end
Z = Z_ordered;

%% ----- Quality metrics -----
sil = silhouette_1d(SEI, Z);           % per-point silhouette ( 1D)
DB_overall = davies_bouldin_1d(SEI, Z);% overall DB index

%% ----- ANOVA (try toolbox; else manual) -----
try
    [p_anova, ~, ~] = anova1(SEI, Z, 'off');
catch
    [p_anova, ~] = anova1_manual(SEI, Z);
end
if p_anova < 0.001, anova_txt = 'p < 0.001';
else, anova_txt = sprintf('p = %.3f', p_anova); end

%% ----- Build Table 6 (all columns as K×1) -----
zones = (1:4).';
ZoneID   = zones;
N        = arrayfun(@(k) sum(Z==k), zones).';
MeanSEI  = arrayfun(@(k) mean(SEI(Z==k),'omitnan'), zones).';
StdSEI   = arrayfun(@(k)  std(SEI(Z==k),0,'omitnan'), zones).';
CVpct    = 100 * (StdSEI ./ max(abs(MeanSEI), eps));
Sil_zone = arrayfun(@(k) mean(sil(Z==k),'omitnan'), zones).';
DBrep    = repmat(DB_overall, 4, 1);
ANOVA_p  = repmat({anova_txt}, 4, 1);

Tab6 = table(ZoneID(:), N(:), MeanSEI(:), StdSEI(:), CVpct(:), Sil_zone(:), DBrep(:), ANOVA_p(:), ...
    'VariableNames', {'ZoneID','N','MeanSEI','Std','CV_pct','Silhouette','DB_Index','ANOVA_p'});

if exist(out6,'file'), delete(out6); end
writetable(Tab6, out6);
disp('✅ Exported Table 6: Table6_Zone_Summary.xlsx');

%  micro-cluster
small = find(N<3);
if ~isempty(small)
    fprintf('ℹ️ Note: Zone(s) %s have very small N; discuss as micro-clusters.\n', mat2str(small));
end

%% ================= Helper functions =================
function idx = find_first_col(vars, aliases)
    idx = [];
    for k = 1:numel(aliases)
        hit = find(strcmpi(vars, aliases{k}), 1);
        if ~isempty(hit), idx = hit; return; end
    end
end

function x = to_double(v)
    if iscell(v) || isstring(v)
        x = str2double(v);
    else
        x = double(v);
    end
end

function Z = kmeans_1d(x, K, reps, maxiter)
    % 
    x = x(:); n = numel(x);
    bestSSE = inf; Zbest = [];
    if nargin<3, reps=20; end
    if nargin<4, maxiter=1000; end
    for r = 1:reps
        qs = linspace(0,1,K+2); qs = qs(2:end-1);
        cent = quantile(x, qs) + 1e-6*randn(1,K);
        for it = 1:maxiter
            d = abs(x - cent);
            [~, Z] = min(d, [], 2);
            cent_new = cent;
            for k = 1:K
                if any(Z==k), cent_new(k) = mean(x(Z==k)); end
            end
            if max(abs(cent_new - cent)) < 1e-9, break; end
            cent = cent_new;
        end
        sse = 0;
        for k = 1:K
            sse = sse + sum( (x(Z==k) - cent(k)).^2 );
        end
        if sse < bestSSE, bestSSE = sse; Zbest = Z; end
    end
    % 
    cent = zeros(K,1);
    for k=1:K, cent(k)=mean(x(Zbest==k)); end
    [~, ord] = sort(cent);
    Z2 = zeros(size(Zbest));
    for k=1:K, Z2(Zbest==ord(k)) = k; end
    Z = Z2;
end

function s = silhouette_1d(x, z)
    %  silhouette
    x = x(:); z = z(:); n = numel(x);
    s = zeros(n,1); groups = unique(z(:).');
    for i = 1:n
        zi = z(i); Xi = x(i);
        same = (z==zi);
        if sum(same) <= 1, ai = 0;
        else, ai = mean(abs(Xi - x(same & (1:n)'~=i)), 'omitnan'); end
        bj = inf;
        for g = groups
            if g==zi, continue; end
            idx = (z==g);
            if any(idx)
                dj = mean(abs(Xi - x(idx)), 'omitnan');
                if dj < bj, bj = dj; end
            end
        end
        if isinf(bj), bj = 0; end
        denom = max(ai, bj);
        if denom==0, s(i) = 0; else, s(i) = (bj - ai) / denom; end
    end
end

function DB = davies_bouldin_1d(x, z)
    % 
    x = x(:); z = z(:);
    groups = unique(z(:).'); K = numel(groups);
    cent = zeros(K,1); Sw = zeros(K,1);
    for i=1:K
        idx = (z==groups(i));
        cent(i) = mean(x(idx),'omitnan');
        Sw(i)   = mean(abs(x(idx) - cent(i)),'omitnan');
    end
    Rmax = zeros(K,1);
    for i=1:K
        Rij_max = -inf;
        for j=1:K
            if i==j, continue; end
            d = abs(cent(i) - cent(j)); if d==0, d = eps; end
            Rij = (Sw(i) + Sw(j)) / d;
            if Rij > Rij_max, Rij_max = Rij; end
        end
        Rmax(i) = Rij_max;
    end
    DB = mean(Rmax,'omitnan');
end

function [p, stats] = anova1_manual(x, z)
    %  ANOVA
    x = x(:); z = z(:);
    groups = unique(z(:).'); K = numel(groups);
    grand = mean(x,'omitnan');
    SSB = 0; SSW = 0; df_between = K-1; df_within = 0;
    for i=1:K
        idx = (z==groups(i));
        ni = sum(idx);
        mui = mean(x(idx),'omitnan');
        SSB = SSB + ni * (mui - grand)^2;
        SSW = SSW + sum( (x(idx) - mui).^2, 'omitnan' );
        df_within = df_within + (ni - 1);
    end
    MSB = SSB / max(df_between,1);
    MSW = SSW / max(df_within,1);
    F = MSB / max(MSW, eps);
    try
        p = 1 - fcdf(F, df_between, df_within);
    catch
        xF = (df_between*F) / (df_between*F + df_within);
        p = 1 - betainc(xF, df_between/2, df_within/2);
    end
    stats = struct('MS_within', MSW, 'df_within', df_within); %
end
