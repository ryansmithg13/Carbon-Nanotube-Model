function [atoms, radius, bondDistance] = nanotubeWithEndcaps(n, m, bondDistance, tubeLength)
%NANOTUBEWITHENDCAPS (n,m) nanotube cylinder plus both endcaps.
%   [ATOMS, RADIUS, BONDDISTANCE] = NANOTUBEWITHENDCAPS(N, M, BONDDISTANCE)
%   rolls a graphene sheet of bond length BONDDISTANCE into one translational
%   period of an (N,M) tube along z, then appends both caps from
%   endcapPositions. RADIUS is |C_h| / (2*pi), the same radius the endcap
%   function uses. Pass TUBELENGTH to override the default period length.

    if nargin < 3 || isempty(bondDistance)
        bondDistance = 1.42;
    end
    if ~isscalar(n) || ~isscalar(m) || n < 0 || m < 0 || (n + m) <= 0
        error('nanotubeWithEndcaps:InvalidChirality', ...
            'Chirality (n,m) must be nonnegative with n + m > 0.');
    end

    a = bondDistance * sqrt(3);
    a1 = [a, 0];
    a2 = [a / 2, a * sqrt(3) / 2];
    chiral = n * a1 + m * a2;
    circumference = norm(chiral);
    radius = circumference / (2 * pi);

    axisHat = [-chiral(2), chiral(1)] / circumference;
    dR = gcd(2 * m + n, 2 * n + m);
    translation = ((2 * m + n) / dR) * a1 + ((-(2 * n + m)) / dR) * a2;
    if dot(translation, axisHat) < 0
        axisHat = -axisHat;
    end
    if nargin < 4 || isempty(tubeLength)
        tubeLength = norm(translation);
    end

    chiralHat = chiral / circumference;
    basis = [0, 0; (a1 + a2) / 3];
    span = ceil((tubeLength + circumference) / bondDistance) + 8;
    atoms = zeros(0, 3);
    for i = -span:span
        for j = -span:span
            for b = 1:2
                point = i * a1 + j * a2 + basis(b, :);
                along = dot(point, chiralHat);
                height = dot(point, axisHat);
                if along >= -1e-8 && along < circumference - 1e-6 && ...
                        height >= -1e-8 && height < tubeLength - 1e-6
                    theta = 2 * pi * along / circumference;
                    atoms(end + 1, :) = [radius * cos(theta), ...
                                         radius * sin(theta), ...
                                         height]; %#ok<AGROW>
                end
            end
        end
    end
    atoms = unique(round(atoms * 1e6) / 1e6, 'rows');
    caps = endcapPositions(atoms, bondDistance, radius);
    atoms = [atoms; caps];
end
