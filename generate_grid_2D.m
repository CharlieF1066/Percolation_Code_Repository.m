function grid = generate_grid(L,p)
    grid = zeros(L,L);
    label = 1;
    % check if each site is active
    for i = 1:L
        
        for j = 1:L
            x = rand;
            if x < p
                grid(i,j) = label;
                label = label + 1;
            end
        end
            label = label + 1;
    end
    %Check if two sites are horizontally connected
    for j = 2:L
        for i = 1:L
            if grid(i,j) ~= 0 && grid(i,j-1) ~= 0 && grid(i,j) ~= grid(i,j-1)
                new_label = grid(i,j-1);
                grid(i,j) = new_label;
            end
        end
    end
    %Check if each cluster is connected to the cluster below it
    for i = 2:L
        for j =1:L
            if grid(i,j) ~= 0 && grid(i-1,j) ~= 0 && grid(i-1,j) ~= grid(i,j) 
                %If the two sites are already in the same cluster, 
                % we do not have to change the labels
                % Otherwise, the cluster below is relabeled to match the cluster above,
                % becoming one cluster
                new_label = grid(i-1,j);
                old_label = grid(i,j);
                grid(grid == old_label) = new_label;
            end
        end
    end
    %Relabel every cluster so it is 1,2,...,n
    cluster_labels = unique(grid);
    %Remove the zero label
    if cluster_labels(1) == 0
        cluster_labels(1) = [];
    end
    n = length(cluster_labels);
    %Shuffling the order of the new labels will make distinguishing the
    %clusters easier on a color map
    cluster_labels = cluster_labels(randperm(n));
    for i = 1:n
        grid(grid == cluster_labels(i)) = i + 0.5;
    end
    grid = floor(grid);
    % The 0.5 is used to prevent the new labels overlapping with the old
    % labels and connecting two clusters which should not be joined




end
