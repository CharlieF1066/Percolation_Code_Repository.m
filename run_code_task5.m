L = 200;
%How many times the code is ran 
N = 100;
%varying the value of p
p_values = [0.55,0.56,0.57,0.58,0.59,0.59275,0.6];



result = cell(length(p_values),1);

for k = 1:length(p_values)
    p = p_values(k);
    clust_dist = [];
    for i = 1:N
        grid = generate_grid(L,p);
        n_s = cluster_distribution(grid);
        clust_dist = [clust_dist;n_s];
    end 
    %This avergaes the cluster distibution 
    result{k} = clust_dist;

end 

max_cluster = 0;

for k = 1:length(p_values)
    max_cluster = max(max_cluster,max(result{k}));
end 


a = 1.2
logmax = ceil(log(max_cluster)/log(a));
logbins = a.^(0:logmax);
%this calcualtes the width of the bin and the midpoint
ds = diff(logbins);
mp = 0.5*(logbins(1:end-1) + logbins(2:end));


figure ;
hold on;

for k = 1:length(p_values)
    clust_dist = result{k};

    n = histcounts(clust_dist,logbins);

    %number density - equation 4.4 in the book
    nd = n./(N*L^2*ds);

    valid = nd>0;

    loglog(mp(valid),nd(valid),'o');
end



set(gca,'XScale','log','YScale','log')
xlabel('Cluster size, s')
ylabel('Number density, n(s,p)')
legend(compose('p = %.3f', p_values));
fontsize(gcf, 18, "points")

hold off;

pc = 0.59275;
[~,k] = min(abs(p_values-pc));

clus_dist = result{k};

%calulate number density
n = histcounts(clust_dist,logbins);

nd = n./(N*L^2*ds);

valid = nd>0;
figure;
loglog(mp(valid),nd(valid),'o')
xlabel('Cluster Size, s')
ylabel('n(s,p_c')
title('Estimating tau')


coefficients = polyfit(log(mp(valid)),log(nd(valid)),1);

% tau = - gradient 
tau  = - coefficients(1)
fprintf('Estimated tau = %.4f\n', tau)


