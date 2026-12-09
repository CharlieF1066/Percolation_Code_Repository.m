function cluster_sizes = cluster_distribution(grid)
cluster = grid(grid>0);
cluster_sizes = accumarray(cluster,1);
cluster_sizes = cluster_sizes(cluster_sizes > 0);
end 
