%assign the different dimensions of the lattices to investigate
L = 2;
nSims = [10,50,100,500];
P = zeros(length(nSims), 100);
Pi = zeros(length(nSims), 100);
 %generates 100 equally spaced values of p between 0 and 1
p_values = linspace(0,1,100);
%initialises a zero array to store the spanning cluster density for each
%value of p


%loops through each value of p
for i = 1:length(p_values)
    p = p_values(i);
    for k = 1:length(nSims)
        N = nSims(k);
        spanningCount = 0;
        for m = 1:N 
            %generates a matrix of size L x L with random numbers between 0 and 1 
            r = rand(L,L);
            %defines that site is occupied if the random number<p and it is empty if
            %random number>p
            z = r<p;
            %labels each connected cluster 
            lw = bwlabel(z,4);
            %extracts the properties of each labelled cluster
            props = regionprops(lw);
            %initialises area to 0
            area = 0;
            %creates assumption that no spanning cluster exists
            spanning = false;
            %loops through each connected cluster
            for j = 1:length(props)
                %extracts the bounding box of the current cluster(bounding box is
                %the smallest rectangle enclosing the sites in that cluster)
                bbox = props(j).BoundingBox;

                %checks if the cluster spans the lattice
                if or(bbox(3) == L, bbox(4) == L)
                    %gives the number of occupied sites in the spanning cluster
                    area = area + props(j).Area;
                    %sets spanning to true
                    spanning=true;
                end 
            end
            if spanning
                spanningCount = spanningCount +1;

            end
            %calculates density of the spanning cluster
            P(k,i) = P(k,i) + area / L^2;
        end
        P(k,i) = P(k,i) / N;
        Pi(k,i) = spanningCount/N;
    end 
end
%Calculate exact values 
exact_values_pi = p_values.^4 - 4*p_values.^3 + 4*p_values.^2;
exact_values_p  = 2*p_values.^2 - p_values.^3;

figure;
hold on;
plot(p_values,exact_values_pi)
for i = 1:length(nSims)
    plot(p_values, Pi(i,:));
end 
xlabel("Occupation probability p");
ylabel("Spanning probability \Pi(p,l)");
title("Probability of a Spanning Cluster against occupation probability");
legend("Exact", "n = 10", "n=50", "n=100", "n=500", Location = "northwest");
hold off;

figure;
hold on;
plot(p_values,exact_values_p)
for i=1:length(nSims)
    plot(p_values,P(i,:));
end 
xlabel("Occupation probability p");
ylabel("Spanning cluster density P(p,L)");
title("Spanning Cluster Density against Occupation probability");
legend("Exact", "n = 10", "n=50", "n=100", "n=500", Location = "northwest");
hold off;


errors_p = zeros(length(nSims),100);
errors_pi = zeros(length(nSims),100);
RMS_error_p = zeros(length(nSims),1);
RMS_error_pi = zeros(length(nSims),1);
for i = 1:length(nSims)
    errors_p(i,:) =  P(i,:)-exact_values_p;
    errors_pi(i,:) =  Pi(i,:)-exact_values_pi;
    RMS_error_p(i) = sqrt(trapz(errors_p(i,:).^2));
    RMS_error_pi(i) = sqrt(trapz(errors_pi(i,:).^2));
end

figure;
hold on;
plot(nSims,RMS_error_pi)
plot(nSims,RMS_error_p)
xlabel("Total Number of Simulations");
ylabel("Root Mean Squared Error Between Observed and Actual Values");
title("Error of Spanning Cluster Density and Percolation Probability against Total Number of Simulations");
legend("Percolation Probability","Spanning Cluster Density", Location = "best");
hold off;

%Calculate scaling exponent
p_values(1:60) = [];
exact_values_p(1:60) = [];
coeffs_exact = polyfit(log(p_values),log(exact_values_p),1);
beta_exact = coeffs_exact(1);
v = P(length(nSims),:);
v(1:60) = [];
coeffs_estimate = polyfit(log(p_values),log(v),1);
beta_estimate = coeffs_estimate(1);
fprintf('Exact beta = %.4f\n', beta_exact)
fprintf('Estimated beta = %.4f\n', beta_estimate)
%Neither of these values are very close to the desired result, 1.43
