%% Bayesian_SEI_Model_Full.m 
clear; clc; close all;
disp('✅ ');

%% 1. 
% 
tbl = readtable('Bayesian_Modeling_Data.xlsx','VariableNamingRule','preserve');
vars = tbl.Properties.VariableNames;

% 
idxC = find(contains(vars,'Carbon') & contains(vars,'Emiss'),1);
idxA = find(contains(vars,'Pollut')|contains(vars,'Air'),1);
idxS = find(strcmp(vars,'SEI'),1);
assert(~isempty(idxC)&&~isempty(idxA)&&~isempty(idxS),'');

% 
X_C = tbl{:,idxC};
X_A = tbl{:,idxA};
X_S_raw = tbl{:,idxS};  % SEI 0~1

% === SEI 
X_S = zeros(size(X_S_raw));
X_S(X_S_raw<=0.3)                = 1;
X_S(X_S_raw>0.3 & X_S_raw<=0.5)  = 2;
X_S(X_S_raw>0.5 & X_S_raw<=0.7)  = 3;
X_S(X_S_raw>0.7)                 = 4;

% 
nbinsC = 4; nbinsA = 5; nbinsS = 4;

% 
edgesC = unique(quantile(X_C,linspace(0,1,nbinsC+1)));
edgesA = unique(quantile(X_A,linspace(0,1,nbinsA+1)));
[~,~,Ci] = histcounts(X_C,edgesC);
[~,~,Ai] = histcounts(X_A,edgesA);
Ci(Ci==0)=nbinsC; Ai(Ai==0)=nbinsA;
Si = X_S;  % SEI

% 
n_samples = min([numel(Ci),numel(Ai),numel(Si)]);
Ci=Ci(1:n_samples); Ai=Ai(1:n_samples); Si=Si(1:n_samples);

disp('🔄 ');

%% 2. DAG
disp('🔧 DAG');
nodeNames={'Landuse Carbon Emissions','Air Pollution','SEI'};
dag=[0 1 1;0 0 1;0 0 0];

%% 3. 
disp('🔧 CPD');
ts=[nbinsC;nbinsA;nbinsS];
bnet=mk_bnet(dag,ts,'discrete',1:3);

% P(C) Laplace
alpha=1;
countsC=histcounts(Ci,1:ts(1)+1)+alpha;
bnet.CPD{1}=struct('type','tabular','node',1,'parents',[],'CPT',countsC/sum(countsC));
% P(A) Laplace
countsA=histcounts(Ai,1:ts(2)+1)+alpha;
bnet.CPD{2}=struct('type','tabular','node',2,'parents',[],'CPT',countsA/sum(countsA));
% P(S|C,A) Laplace
counts3=zeros(ts(1),ts(2),ts(3));
for t=1:n_samples
    counts3(Ci(t),Ai(t),Si(t))=counts3(Ci(t),Ai(t),Si(t))+1;
end
CPT3=zeros(size(counts3));
for c=1:ts(1)
 for a=1:ts(2)
  tmp=squeeze(counts3(c,a,:))+alpha;
  CPT3(c,a,:)=tmp/sum(tmp);
 end
end
bnet.CPD{3}=struct('type','tabular','node',3,'parents',[1 2],'CPT',CPT3);
disp('✅ CPD');

%% 4. 
disp('🔎 ');
pu=bnet.CPD{1}.CPT; pa=bnet.CPD{2}.CPT;
% 
m0=zeros(ts(3),1);
for c=1:ts(1) for a=1:ts(2)
    m0=m0+pu(c)*pa(a)*squeeze(CPT3(c,a,:));
end,end
disp(' P(SEI)=');disp(m0');
% 
mL=squeeze(CPT3(1,1,:));fprintf('P(SEI|C=1,A=1)= ');disp(mL');
mH=squeeze(CPT3(ts(1),ts(2),:));fprintf('P(SEI|C=max,A=max)= ');disp(mH');
disp('✅ ');

%% 5. 
disp('📊 ');
figure;hold on;
plot(1:ts(3),m0,'-o','LineWidth',2);
plot(1:ts(3),mL,'-s','LineWidth',2);
plot(1:ts(3),mH,'-d','LineWidth',2);
legend('Unconditional','Low','High','Location','best');xlabel('SEI');ylabel('');grid on;

disp('✅ ');

%% 6+. 

disp('📊 ');

% 初始化
doC1 = zeros(ts(3),1);  % 
doCmax = zeros(ts(3),1); % 
doA1 = zeros(ts(3),1);  % 
doAmax = zeros(ts(3),1); % 
doBoth1 = squeeze(CPT3(1,1,:));         % C=1, A=1
doBothMax = squeeze(CPT3(ts(1),ts(2),:)); % C=max, A=max

% 
for a=1:ts(2)
    doC1 = doC1 + pa(a)*squeeze(CPT3(1,a,:));
    doCmax = doCmax + pa(a)*squeeze(CPT3(ts(1),a,:));
end
for c=1:ts(1)
    doA1 = doA1 + pu(c)*squeeze(CPT3(c,1,:));
    doAmax = doAmax + pu(c)*squeeze(CPT3(c,ts(2),:));
end

% 绘制
figure('Name','Intervention Effects - All','NumberTitle','off');
hold on;
plot(1:ts(3), doC1,'-o','LineWidth',2);
plot(1:ts(3), doCmax,'-s','LineWidth',2);
plot(1:ts(3), doA1,'-^','LineWidth',2);
plot(1:ts(3), doAmax,'-d','LineWidth',2);
plot(1:ts(3), doBoth1,'--p','LineWidth',2);
plot(1:ts(3), doBothMax,'--h','LineWidth',2);
legend({'Low Carbon','High Carbon','Low Pollution','High Pollution','Low Carbon+Low Pollution','High Carbon+High Pollution'},'Location','best');
xlabel('SEI');
ylabel('');
title('Intervention Effects (Carbon / Pollution / Combined)');
grid on;

disp('✅ ');

%% 7. 
disp('📊 ');
% 
E = @(d) sum((1:ts(3))'.*d);
TE = E(do2) - E(do1);
DE = 0;
for a=1:ts(2)
    DE = DE + pa(a)*(E(squeeze(CPT3(ts(1),a,:))) - E(squeeze(CPT3(1,a,:))));
end
IE = TE - DE;

% 1) 
effects = [DE, IE, TE];
figure('Name','Path Decomposition - Grouped','NumberTitle','off');
b = bar(effects,'FaceColor','flat');
cmap = [0.2 0.6 0.8; 0.8 0.4 0.4; 0 0 0];
b.CData = cmap;
set(gca,'XTickLabel',{'Direct','Indirect','Total'});
ylabel('Effect on E[SEI]');
title('Path Decomposition (Grouped Bar)');
grid on;
% 
top = effects + 0.005;
for i = 1:3
    text(i, top(i), sprintf('%.3f',effects(i)), 'HorizontalAlignment','center');
end

% 2) 
figure('Name','Path Decomposition - Pie','NumberTitle','off');
pieData = [DE, IE];
pie(pieData, {'Direct','Indirect'});
title('Proportion of Direct vs Indirect Effects');

disp('✅ ');
%% 8. 
disp('🔍 ');
figure;hold on;
alphas=[0 .5 1 2 5 10];mr={'-o','-s','-^','-d','-v','-p'};
for k=1:numel(alphas)
    a=alphas(k);
    tmpCPT=zeros(size(counts3));
    for c=1:ts(1) for a2=1:ts(2)
        tt=squeeze(counts3(c,a2,:))+a; tmpCPT(c,a2,:)=tt/sum(tt);
    end,end
    plot(1:ts(3),squeeze(tmpCPT(1,1,:)),mr{k},'LineWidth',1.5);
end
legend(arrayfun(@(x)sprintf('α=%.1f',x),alphas,'UniformOutput',false),'Location','best');
xlabel('SEI');ylabel('');title('Sensitivity');grid on;

disp('✅ ');