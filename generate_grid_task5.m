function grid = generate_grid(L,p)

%generate occupied sites and unoccpied sites 
occupied = rand(L,L) < p;
grid = zeros(L,L)
cluster = 0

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
