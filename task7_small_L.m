%assign the different dimensions of the lattices to investigate
set(groot, 'defaultLineLineWidth', 2)
L = 2;
nSims = [10,50,100,250,500,1000];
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

%assign the different dimensions of the lattices to investigate
L_3 = 3;
nSims_3 = [250];
P_3 = zeros(length(nSims_3), 100);
Pi_3 = zeros(length(nSims_3), 100);
%generates 100 equally spaced values of p between 0 and 1
p_values = linspace(0,1,100);
%initialises a zero array to store the spanning cluster density for each
%value of p


%loops through each value of p
for i = 1:length(p_values)
    p = p_values(i);
    for k = 1:length(nSims_3)
        N = nSims_3(k);
        spanningCount = 0;
        for m = 1:N 
            %generates a matrix of size L x L with random numbers between 0 and 1 
            r = rand(L_3,L_3);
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
                if or(bbox(3) == L_3, bbox(4) == L_3)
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
            P_3(k,i) = P_3(k,i) + area / L_3^2;
        end
        P_3(k,i) = P_3(k,i) / N;
        Pi_3(k,i) = spanningCount/N;
    end 
end
%Calculate exact values 
exact_values_pi_3 = 6*p_values.^3.*(1-p_values).^6+44*p_values.^4.*(1-p_values).^5+...
    93*p_values.^5.*(1-p_values).^4+82*p_values.^6.*(1-p_values).^3+...
    36*p_values.^7.*(1-p_values).^2+9*p_values.^8.*(1-p_values).^1+p_values.^9;

exact_values_p_3  = 2*p_values.^3.*(1-p_values).^6+(158/9)*p_values.^4.*(1-p_values).^5+...
    (409/9)*p_values.^5.*(1-p_values).^4+(448/9)*p_values.^6.*(1-p_values).^3+...
    (248/9)*p_values.^7.*(1-p_values).^2+8*p_values.^8.*(1-p_values).^1+p_values.^9;


figure;
hold on;
plot(p_values,exact_values_pi,'b--', LineWidth=1.5)
plot(p_values,exact_values_pi_3,'r--',LineWidth=1.5)
plot(p_values, Pi(1,:));
plot(p_values, Pi(4,:),'g');
plot(p_values, Pi_3(1,:),'c');
xlabel("Occupation Probability p");
ylabel("Spanning Probability \Pi(p,l)");
title("Probability of a Spanning Cluster Against occupation probability");
legend("Exact for L=2", "Exact for L=3", "Poor Estimate for L=2","Good Estimate for L=2", "Estimate for L=3", Location = "northwest");
hold off;
fontsize(gcf,22, "points")

figure;
hold on;
plot(p_values,exact_values_p,'b--', LineWidth=1.5)
plot(p_values,exact_values_p_3,'r--',LineWidth=1.5)
plot(p_values, P(1,:));
plot(p_values, P(4,:),'g');
plot(p_values, P_3(1,:),'c');
xlabel("Occupation Probability p");
ylabel("Spanning Cluster Density P(p,L)");
title("Spanning Cluster Density Against Occupation Probability");
legend("Exact for L=2", "Exact for L=3", "Poor Estimate for L=2","Good Estimate for L=2", "Estimate for L=3", Location = "northwest");
hold off;
fontsize(gcf,22, "points")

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
plot(log(nSims),log(RMS_error_pi))
plot(log(nSims),log(RMS_error_p))
xlabel("log(N)");
ylabel("log(RMS Error)");
title("Root Mean Squared Error for Probabilities Against Simulation Count for L=2");
legend("Percolation Probability","Spanning Cluster Density", Location = "best");
hold off;
fontsize(gcf,22, "points")

%Calculate scaling exponent
v = P(length(nSims),:);
valid = p_values > 0.59275; 
coeffs_exact = polyfit(log(p_values(valid)-0.59275),log(exact_values_p(valid)),1);
beta_exact = coeffs_exact(1);
coeffs_estimate = polyfit(log(p_values(valid)-0.59275),log(v(valid)),1);
beta_estimate = coeffs_estimate(1);
fprintf('Exact beta, for L=2, = %.4f\n', beta_exact)
fprintf('Estimated beta, for L=2, = %.4f\n', beta_estimate)

%Calculate Scaling exponent, beta
valid = p_values > 0.59275; 
coeffs = polyfit(log(p_values(valid)-0.59275),log(exact_values_p_3(valid)),1);
beta_exact_3 = coeffs(1);
coeffs = polyfit(log(p_values(valid)-0.59275),P_3(valid),1);
beta_estimate_3 = coeffs(1);
fprintf('Exact beta, for L=3, = %.4f\n', beta_exact_3)
fprintf('Estimated beta, for L=3, = %.4f\n', beta_estimate_3)
