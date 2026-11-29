L = 200;
%How many times the code is ran 
N = 100;
%varying the value of p
p_values = [0.55,0.56,0.57,0.58,0.59,0.59275,0.6];



result = zeros(L^2,length(p_values));

for k = 1:length(p_values)
    p = p_values(k);
    clust_dist = zeros(L^2,1);
    for i = 1:N
        grid = generate_grid(L,p);
        n_s = cluster_distribution(grid);
        clust_dist(1:length(n_s)) = clust_dist(1:length(n_s)) + n_s;
    end 
    %This avergaes the cluster distibution 
    average = clust_dist/N;
    result(:,k) = average;
end 

figure ;
hold on;

for k = 1:length(p_values)
    average = result(:,k);
    s = (1:length(average))';
    %loglog plots must have all inputs >0
    valid = average > 0;
    loglog(s(valid),average(valid));
    %,'DisplayName'; sprintf('p = %.5f',p_values(k));
end 


set(gca,'XScale','log','YScale','log')
xlabel('Cluster size')
ylabel('Number density n(s,p)')
legend(compose('p = %.5g', p_values));
fontsize(gcf, 18, "points")

hold off;
   


average = result(:,6);
s = (1:length(average))';
valid = average > 0;
s = s(valid);
n = average(valid);
coefficients = polyfit(log(s),log(n),1);

tau = -coefficients(1);
fprintf('Estimatation for tau = %.4f/n',tau);
