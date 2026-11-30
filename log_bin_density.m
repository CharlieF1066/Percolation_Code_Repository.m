
function [s_bin,n_bin] = log_bin_density(n,a)

s_max = length(n);

% Generate logarithmically spaced bin edges
edges = 1;

while edges(end) <= s_max
    edges(end+1) = edges(end)*a;
end

s_bin = [];
n_bin = [];

% Calculate the average density in each bin
for k = 1:length(edges)-1

    lower = edges(k);
    upper = edges(k+1);

    sizes = find((1:s_max) >= lower & ...
        (1:s_max) < upper);

    if ~isempty(sizes)

        % Geometric midpoint of the bin
        s_bin(end+1) = sqrt(lower*upper);

        % Average cluster number density in the bin
        n_bin(end+1) = mean(n(sizes));

    end

end

end
