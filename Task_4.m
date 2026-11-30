
clear;
clc;
close all;

%% Parameters
p_values = [0.50 0.54 0.58];
L_values = [16 32 64 128];
a_values = [1.5 2 3];

nsamp = 50;

%% Loop over occupation probabilities
for ip = 1:length(p_values)

    p = p_values(ip);

    figure;
    tiledlayout(2,2);

    %% Loop over system sizes
    for iL = 1:length(L_values)

        L = L_values(iL);

        % Stores the number of clusters of each size
        cluster_counts = zeros(L^2,1);

        %% Run simulations
        for sample = 1:nsamp

            % Calls the group's generate_grid function
            grid = generate_grid(L,p);

            % Count the number of sites in each cluster
            cluster_sizes = accumarray(grid(:),1);

            % Count how many clusters have each size
            counts = accumarray(cluster_sizes(:),1,[L^2,1]);

            cluster_counts = cluster_counts + counts;

        end

        % Calculate cluster number density n(s,p;L)
        n = cluster_counts/(nsamp*L^2);

        %% Plot different logarithmic binning parameters
        nexttile;
        hold on;

        for ia = 1:length(a_values)

            a = a_values(ia);

            [s_bin,n_bin] = log_bin_density(n,a);

            valid = n_bin > 0;

            loglog(s_bin(valid),n_bin(valid),'-o', ...
                'LineWidth',2, ...
                'MarkerSize',6, ...
                'DisplayName',['a = ' num2str(a)]);

        end

        xlabel('Cluster size, s');
        ylabel('n(s,p;L)');

        title(['L = ' num2str(L)]);

        xlim([1 20]);
        ylim([0 0.1]);

        legend('Location','best');
        grid on;
        hold off;
        fontsize(gcf, 18, "points")

    end

    sgtitle(['Cluster number density for p = ' num2str(p)]);
    fontsize(gcf, 18, "points")

end
