%Kamand Ghasemi
%403134056
%Porous Media Project
% Plot dimensionless pressure vs. dimensionless time for various well radius using Stehfest algorithm(based on radial flow equations for finite-radius wells).

function plotFiniteWellStehfest()

laplaceTransform = @(s, radius) besselk(0, radius * sqrt(s)) ./ (s .* sqrt(s) .* besselk(1, sqrt(s)));

N = 8; 
radiusValues = [1, 1.1, 1.2, 1.4, 1.7, 3, 20]; 
timeRange = logspace(-2, 4, 100);

figure;
hold on;

for radius = radiusValues
    pressureValues = zeros(size(timeRange)); 
    
    for idx = 1:length(timeRange)
        timeValue = timeRange(idx) * radius^2; 
        pressureValues(idx) = stehfestInverse(@(s) laplaceTransform(s, radius), timeValue, N);
    end
    
    plot(log10(timeRange), log10(pressureValues), '-o', ...
        'DisplayName', sprintf('r_D = %.1f', radius));
end

xlabel('log(t_D / r_D^2) (Dimensionless Time)');
ylabel('log(P_D) (Dimensionless Pressure)');
title('Stehfest Algorithm: Finite Radius Well');
legend show;
grid on;
ylim([-3, inf]); 
hold off;
end

function pressureTime = stehfestInverse(laplaceFunction, time, numTerms)

if mod(numTerms, 2) ~= 0
    error('Number of terms must be an even number.');
end

weights = zeros(1, numTerms);
for i = 1:numTerms
    tempSum = 0;
    for k = floor((i + 1) / 2):min(i, numTerms / 2)
        tempSum = tempSum + (k^(numTerms / 2) * factorial(2 * k)) / ...
            (factorial(numTerms / 2 - k) * factorial(k) * factorial(k - 1) * ...
            factorial(i - k) * factorial(2 * k - i));
    end
    weights(i) = (-1)^(i + numTerms / 2) * tempSum;
end

ln2DividedByTime = log(2) / time;
pressureTime = 0;
for i = 1:numTerms
    sValue = i * ln2DividedByTime;
    pressureTime = pressureTime + weights(i) * laplaceFunction(sValue);
end

pressureTime = ln2DividedByTime * pressureTime;
end
