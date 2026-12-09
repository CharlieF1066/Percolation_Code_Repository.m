%% Parameters
L = 200;                               
N = 100;                                
p_values = linspace(0.45, 0.56, 12);    
pc = 0.592746;                          

result = cell(length(p_values), 1);

%% Find cluster number density
for k = 1:length(p_values)
    p = p_values(k);
    trial_counts = zeros(L^2, N);       
    
    for i = 1:N
        grid = generate_grid(L, p);
        n_s = cluster_distribution(grid); 
        trial_counts(:, i) = n_s(:);   
    end
    
    result{k} = mean(trial_counts, 2) / (L^2);
    fprintf('Completed p = %.4f (%d/%d)\n', p, k, length(p_values));
end

%% Find max cluster 
max_cluster = 1;
for k = 1:length(p_values)
    last_idx = find(result{k} > 0, 1, 'last');
    if ~isempty(last_idx) && last_idx > max_cluster
        max_cluster = last_idx;
    end
end

%% Use this to make the logbins
a = 1.2;                                
logmax = ceil(log(max_cluster) / log(a));
logbins = a.^(0:logmax);

width = diff(logbins);
midpoint = 0.5 * (logbins(1:end-1) + logbins(2:end));
s_all = (1:L^2)';

binned_density = cell(length(p_values), 1);

figure('Color', 'w');
hold on;
for k = 1:length(p_values)
    n_binned = zeros(size(width));
    
    % Sum number densities falling into each logarithmic bin and divide by bin width
    for b = 1:length(width)
        in_bin = (s_all >= logbins(b)) & (s_all < logbins(b+1));
        n_binned(b) = sum(result{k}(in_bin)) / width(b);
    end
    
    binned_density{k} = n_binned;
    
    valid = n_binned > 0;
    loglog(midpoint(valid), n_binned(valid), 'o-', 'LineWidth', 1.2, 'MarkerSize', 5);
end



%% Model: log(n(s,p)) = log(A) - tau * log(s) - s / s_xi
tau = zeros(size(p_values));
tau_2 = zeros(size(p_values));
cutoff = zeros(size(p_values));
cutoff_exact = zeros(size(p_values));
for k = 1:length(p_values)
    s_b = midpoint(:);
    n_b = binned_density{k}(:);
    
    % Filter out small lattices (s > 4) and empty/noisy tail bins
    % Minimum density threshold corresponds to ~3 total clusters observed in that bin
    min_dens = 3 / (N * L^2);
    valid = (s_b > 4) & (n_b > min_dens);
   
    
    s_v = s_b(valid);
    y_v = log(n_b(valid));
    
    %Linear least-squares design matrix: [1, log(s), s]
    X = [ones(size(s_v)), log(s_v), s_v];
    coeffs = X \ y_v;
    
    tau(k) = -coeffs(2);
    cutoff(k) = -1 / coeffs(3);
    
    fprintf('p = %.4f | M1 Estimated tau = %.4f | Estimated cutoff s_xi = %.2f\n', ...
            p_values(k), tau(k), cutoff(k));



end

%% Extract Sigma via Log-Log Regression
valid_cut = ~isnan(cutoff) & (cutoff > 0);

log_dp = log(abs(p_values(valid_cut) - pc));
log_sxi = log(cutoff(valid_cut));

coeffs_sigma = polyfit(log_dp, log_sxi, 1);
sigma = -1 / coeffs_sigma(1);

fprintf('Estimated sigma = %.4f (Exact 2D value: 0.3956)\n', sigma);




function n_s = cluster_distribution(grid)
L = size(grid,1);
cluster = grid(grid > 0);
cluster_sizes = accumarray(cluster,1);
cluster_sizes = cluster_sizes(cluster_sizes>0);
n_s = accumarray(cluster_sizes,1,[L^2,1]);
end

function grid = generate_grid(L,p)

%generate occupied sites and unoccpied sites 
occupied = rand(L,L) < p;
grid = zeros(L,L);
cluster = 0;

for i = 1:L
    for j = i:L
        %this means is the site is empty, leave it as zero if it is
        %occupied and the site next to it is occupied label it as the same
        %cluster
        if occupied(i,j)
            if j > 1 && occupied(i,j-1)
                grid(i,j) = grid(i,j-1);
                %create a new cluster 
            else 
                cluster = cluster + 1;
                grid(i,j) = cluster;
            end 
        end 
    end 
end 

%Check if each square is connected to the cluster below it
for i = 2:L
    for j = 1:L
        if occupied(i,j)&& occupied(i-1,j) && grid(i-1,j)~=grid(i,j)
            new_cluster = grid(i-1,j);
            old_cluster = grid(i,j);
            grid(grid == old_cluster) = new_cluster;
        end 
    end 
end 
end 
