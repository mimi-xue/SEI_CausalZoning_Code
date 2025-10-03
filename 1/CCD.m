clear, clc;

% 
X = [1,2,2,3
    2,4,5,7
    3,7,8,5
    9,10,11,12];
% 
Z = normalizeData(X, [1, 3]); % 
X_norm = 0.99 * Z + 0.01; 

% 
W = entropy_weight(X_norm);

% 

U = sum(W .* X_norm, 2);

% 
     [a, b] = size(U);

    C = zeros(a, 1); 
    T = zeros(a, 1);
    D = zeros(a, 1);
    
for i = 1:a
   
    % 计算耦合度C
    C(i) = calculateC(U(i, :)); 
     
% T
    T(i) = 1/b * sum(U(i, :),2);
    
    % D
    D(i) = sqrt(C(i) * T(i));

end
%% 
function X_norm = normalizeData(X, negative_indices)
    [n, m] = size(X);
    X_norm = zeros(n, m);

    if nargin < 2
        negative_indices = []; 
    end

    for j = 1:m
        min_val = min(X(:,j));
        max_val = max(X(:,j));

        if max_val == min_val
            X_norm(:,j) = 0; 
        else
            if ismember(j, negative_indices)
                X_norm(:,j) = (max_val - X(:,j)) / (max_val - min_val); % 
            else
                X_norm(:,j) = (X(:,j) - min_val) / (max_val - min_val); % 
            end
        end
    end
end

function W = entropy_weight(X)
[n, m] = size(X);
E = zeros(1, m);
for j = 1:m
    q = X(:, j) / sum(X(:, j));
    E(j) = (-1/log(n))*sum(q .* log(q));
end
W = (1 - E) / sum(1 - E);
end

function C = calculateC(U)
    n = numel(U);  % 
    
    product = 1;  % 
    sumU = 0;  % 
    
    for i = 1:n
        product = product * U(i);  % 
        sumU = sumU + U(i);  % 
    end
    
    meanU = sumU / n;  % 
    
    C = (product / (meanU)^n)^(1/n);  % 
    
end