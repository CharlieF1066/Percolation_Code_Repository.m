%assign the different dimensions of the lattices to investigate 
L_values = [8,16,32,64,128,256];
nSims = 100;
P = zeros(length(L_values), 100);
Pi = zeros(length(L_values), 100);
%loops through each value of L
for k = 1:length(L_values)
    L = L_values(k);
    %generates 100 equally spaced values of p between 0 and 1
    p_values = linspace(0,1,100);
    %initialises a zero array to store the spanning cluster density for each
    %value of p


    %loops through each value of p
    for i = 1:length(p_values)
        disp(i)
        disp(L)
        p = p_values(i);
        spanningCount = 0;
        for m = 1:nSims 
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
        P(k,i) = P(k,i) / nSims;
        Pi(k,i) = spanningCount/nSims;
    end
end 

figure;
hold on;
for i = 1:length(L_values)
    plot(p_values, Pi(i,:),"LineWidth",2);
end 
xlabel("Occupation probability p","FontSize",32);
ylabel("Spanning probability \Pi(p,l)","FontSize",32);
lgd1 = legend("L=8", "L=16", "L=32", "L=64", "L=128", "L=256");
lgd1.FontSize = 32;
hold off;

figure;
hold on;
for i=1:length(L_values)
    plot(p_values,P(i,:),"LineWidth",2);
end 
xlabel("Occupation probability p","FontSize",32);
ylabel("Spanning cluster density P(p,L)","FontSize",32);
lgd2 = legend("L=8", "L=16", "L=32", "L=64", "L=128", "L=256", Location = "northwest");
lgd2.FontSize = 32;
hold off;



%% Estimate critical exponent, beta
%Choose highest L for best estimate
k = length(L_values);

%Restrict values of p to avoid transition
valid = p_values < 0.68 & p_values > 0.61;
v = P(k,:);
coeffs = polyfit(log(p_values(valid)-0.59275),log(v(valid)),1);
beta = coeffs(1);
fprintf('Estimated beta = %.4f\n', beta)
