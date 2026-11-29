function n_s = cluster_distribution(grid)
L = size(grid,1);
cluster = grid(grid > 0);
cluster_sizes = accumarray(cluster,1);
cluster_sizes = cluster_sizes(cluster_sizes>0);
n_s = accumarray(cluster_sizes,1,[L^2,1]);
%convert to number density
n_s = n_s/L^2;
end 
