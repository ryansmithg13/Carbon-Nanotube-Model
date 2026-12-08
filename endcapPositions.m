function capAtoms = endcapPositions(tubeAtoms, bondDistance, radius)
%ENDCAPPOSITIONS Hemispherical endcap atom positions for a nanotube.
%   CAPATOMS = ENDCAPPOSITIONS(TUBEATOMS, BONDDISTANCE, RADIUS) builds new
%   atom positions that close both ends of a z-aligned nanotube cylinder.
%
%   TUBEATOMS is an N-by-3 array of cylinder coordinates. BONDDISTANCE and
%   RADIUS are the carbon-carbon bond length and cylinder radius already
%   used by the generator, in the same units as TUBEATOMS. RADIUS is the
%   cylinder radius R = |C_h| / (2*pi), not the diameter.
%
%   Ring count (only whole rings that lie on the hemisphere):
%       nRings = floor(R / b)
%   Ring k = 1..nRings is a concentric circle, one further bond length out
%   from the cylinder end along the axis, on the hemisphere of radius R
%   centered at that end:
%       z_k   = z_end + s * k * b
%       rho_k = sqrt(R^2 - (k*b)^2)
%       n_k = floor(pi / asin(b / (2*rho)))
%   using the radius rho where that ring meets the previous shell at
%   distance b. That is the largest count whose chord is still at least b
%   after the ring relaxes outward. A latitude that cannot hold two atoms
%   that far apart, or that never gets within 1.25*b of the previous
%   shell, is dropped.
%   s is +1 at the high-z end and -1 at the low-z end. Atoms on ring k are
%   spaced by 2*pi/n_k. Each new ring is tried at both half-step rotations
%   (right-handed and left-handed about the outward axis). Both candidates
%   are relaxed and the one with the smaller total bond distortion
%   sum |r_ij - b| is kept. If the last ring is more than b from the
%   hemisphere apex, an atom is added there.
%
%   Those positions are then relaxed on that hemisphere. The Lagrangian is
%       L = T - V - sum_i lambda_i * ((x_i-c)^2 + (y_i-c)^2 + (z_i-z_end)^2 - R^2)
%       V = (1/2) * sum_{neighbors} (|r_i - r_j| - b)^2
%   V is repulsive when a bond is shorter than b (the force pushes the pair
%   apart) and attractive when the bond is longer. Rim atoms stay fixed.
%   Cap atoms stay on the outward hemisphere, so the repulsion cannot be
%   spent by collapsing the cap toward the tube axis or the end plane.
%   The overdamped Euler-Lagrange equation is integrated by backtracking
%   descent of the force tangent to the hemisphere.

    if nargin < 3
        error('endcapPositions:NotEnoughInputs', ...
            'Usage: endcapPositions(tubeAtoms, bondDistance, radius).');
    end
    tubeAtoms = normalizeCoordinates(tubeAtoms);
    if ~isscalar(bondDistance) || ~isscalar(radius) || ...
            ~isfinite(bondDistance) || ~isfinite(radius) || ...
            bondDistance <= 0 || radius <= 0
        error('endcapPositions:InvalidGeometry', ...
            'Bond distance and radius must be positive finite scalars.');
    end

    capAtoms = zeros(0, 3);
    for direction = [1, -1]
        capAtoms = [capAtoms; endcapOneEnd(tubeAtoms, bondDistance, radius, direction)]; %#ok<AGROW>
    end
end

function tubeAtoms = normalizeCoordinates(tubeAtoms)
    if ~isnumeric(tubeAtoms) || ndims(tubeAtoms) ~= 2
        error('endcapPositions:InvalidCoordinates', ...
            'Tube atoms must be a numeric N-by-3 array.');
    end
    if size(tubeAtoms, 2) ~= 3
        if size(tubeAtoms, 1) == 3 && size(tubeAtoms, 2) > 3
            tubeAtoms = tubeAtoms.';
        else
            error('endcapPositions:InvalidCoordinates', ...
                'Tube atoms must be a numeric N-by-3 array.');
        end
    end
    if ~isempty(tubeAtoms) && any(~isfinite(tubeAtoms(:)))
        error('endcapPositions:InvalidCoordinates', ...
            'Tube atom coordinates must be finite.');
    end
end

function cap = endcapOneEnd(tubeAtoms, bondDistance, radius, direction)
    rim = cylinderRim(tubeAtoms, bondDistance, direction);
    if isempty(rim)
        cap = zeros(0, 3);
        return
    end
    if direction > 0
        zEnd = max(rim(:, 3));
    else
        zEnd = min(rim(:, 3));
    end
    cap = buildEndcap(rim, bondDistance, radius, direction, zEnd);
end

function rim = cylinderRim(tubeAtoms, bondDistance, direction)
% Open-end atoms: under-coordinated sites within a few bonds of this end.
    if isempty(tubeAtoms)
        rim = zeros(0, 3);
        return
    end

    z = tubeAtoms(:, 3);
    zMin = min(z);
    zMax = max(z);
    mid = 0.5 * (zMin + zMax);
    window = 3 * bondDistance;
    if direction > 0
        band = (z >= zMax - window) & (z >= mid);
    else
        band = (z <= zMin + window) & (z < mid);
    end

    candidates = find(band);
    cutoff2 = (1.25 * bondDistance) ^ 2;
    keep = false(numel(candidates), 1);
    for t = 1:numel(candidates)
        delta = tubeAtoms - tubeAtoms(candidates(t), :);
        degree = sum(sum(delta .* delta, 2) < cutoff2) - 1;
        keep(t) = degree < 3;
    end
    rim = tubeAtoms(candidates(keep), :);
end

function cap = buildEndcap(rim, bondDistance, radius, direction, zEnd)
% Place rings one at a time. Each ring is tried right-handed and
% left-handed by half its angular step; the relaxed cap with less total
% bond distortion is kept. An apex atom is added when the last ring is
% farther than b from the pole.
    centerX = mean(rim(:, 1));
    centerY = mean(rim(:, 2));
    phi0 = openingAngle(rim, centerX, centerY);
    [axials, rhos, ns] = planCapRings(radius, bondDistance);
    nRings = numel(ns);
    useApex = false;
    apexDist = 0;
    if nRings > 0
        apexDist = hypot(rhos(end), radius - axials(end));
        useApex = apexDist > bondDistance;
    end

    chosen = ones(1, nRings);
    cap = zeros(0, 3);
    labels = cell(1, nRings);
    for k = 1:nRings
        bestDistortion = inf;
        bestSign = 1;
        bestCap = zeros(0, 3);
        for sign = [1, -1]
            trial = chosen;
            trial(k) = sign;
            includeApex = useApex && (k == nRings);
            [cap0, counts] = placeSignedRings(centerX, centerY, zEnd, ...
                direction, phi0, axials, rhos, ns, trial(1:k), includeApex, radius);
            [capR, distortion] = relaxCap(rim, cap0, counts, bondDistance, ...
                radius, zEnd, direction);
            if distortion < bestDistortion
                bestDistortion = distortion;
                bestSign = sign;
                bestCap = capR;
            end
        end
        chosen(k) = bestSign;
        cap = bestCap;
        if bestSign > 0
            labels{k} = 'right';
        else
            labels{k} = 'left';
        end
    end
    if nRings == 0
        cap = zeros(0, 3);
    end
    fprintf('endcap direction=%+d apex=%d apexDist=%.4f rings=%d choice=%s\n', ...
        direction, useApex, apexDist, nRings, strjoin(labels, ','));
end

function [axials, rhos, ns] = planCapRings(radius, bondDistance)
    nPlan = floor(radius / bondDistance + 1e-10);
    axials = zeros(1, 0);
    rhos = zeros(1, 0);
    ns = zeros(1, 0);
    prevRho = radius;
    prevAxial = 0;
    for k = 1:nPlan
        axial = k * bondDistance;
        rho2 = radius ^ 2 - axial ^ 2;
        if rho2 <= 0
            rho = 0;
        else
            rho = sqrt(rho2);
        end
        nRing = ringAtomCount(rho, axial, prevRho, prevAxial, radius, bondDistance);
        if nRing < 2
            continue
        end
        axials(end + 1) = axial; %#ok<AGROW>
        rhos(end + 1) = rho; %#ok<AGROW>
        ns(end + 1) = nRing; %#ok<AGROW>
        prevRho = rho;
        prevAxial = axial;
    end
end

function [cap, counts] = placeSignedRings(centerX, centerY, zEnd, direction, ...
        phi0, axials, rhos, ns, signs, useApex, radius)
    prevPhi = phi0;
    cap = zeros(0, 3);
    counts = zeros(1, 0);
    for k = 1:numel(signs)
        halfStep = pi / ns(k);
        % +1 is right-handed about the outward tube axis.
        delta = signs(k) * direction * halfStep;
        phi = prevPhi + delta;
        z = zEnd + direction * axials(k);
        ring = zeros(ns(k), 3);
        for j = 1:ns(k)
            ang = phi + (2 * pi * (j - 1)) / ns(k);
            ring(j, :) = [centerX + rhos(k) * cos(ang), ...
                          centerY + rhos(k) * sin(ang), ...
                          z];
        end
        cap = [cap; ring]; %#ok<AGROW>
        counts(end + 1) = ns(k); %#ok<AGROW>
        prevPhi = phi;
    end
    if useApex
        cap(end + 1, :) = [centerX, centerY, zEnd + direction * radius]; %#ok<AGROW>
        counts(end + 1) = 1; %#ok<AGROW>
    end
end

function nRing = ringAtomCount(rho, axial, prevRho, prevAxial, radius, bondDistance)
% Atom count for one cap ring. The ring is pulled toward the previous shell
% until that link is about b, which increases its radius. n is the largest
% integer whose chord at that expanded radius is still at least b, so
% repulsion is not asked to hold an overpacked ring. Return 0 to drop it.
    rhoCount = rho;
    gap = hypot(rho - prevRho, axial - prevAxial);
    % Only retarget rings that start much farther than b from the previous
    % shell. A modest gap is already near the bond length; moving those
    % rings and adding atoms crowds the contacts below b.
    if gap > 1.5 * bondDistance
        bestGap = gap;
        for step = 1:40
            height = axial + (prevAxial - axial) * step / 40;
            rhoH = sqrt(max(radius ^ 2 - height ^ 2, 0));
            gapH = hypot(rhoH - prevRho, height - prevAxial);
            if gapH <= bondDistance
                rhoCount = rhoH;
                bestGap = gapH;
                break
            end
            if gapH < bestGap
                bestGap = gapH;
                rhoCount = rhoH;
            end
        end
        if bestGap > 1.25 * bondDistance
            nRing = 0;
            return
        end
    end
    if rhoCount <= bondDistance / 2
        nRing = 0;
        return
    end
    ratio = bondDistance / (2 * rhoCount);
    if ratio >= 1
        nRing = 0;
        return
    end
    nRing = floor(pi / asin(ratio));
    if nRing < 2
        nRing = 0;
    end
end

function phi0 = openingAngle(points, centerX, centerY)
    angles = atan2(points(:, 2) - centerY, points(:, 1) - centerX);
    [~, order] = sort(angles);
    phi0 = angles(order(1));
end

function [cap, distortion] = relaxCap(rim, cap, counts, bondDistance, radius, zEnd, direction)
% Overdamped relaxation on the outward hemisphere. Rim rows stay fixed.
% distortion is the total bond distortion sum |r_ij - b| after relaxation.
    distortion = 0;
    if isempty(cap)
        return
    end

    nRim = size(rim, 1);
    center = [mean(rim(:, 1)), mean(rim(:, 2)), zEnd];
    pos = [rim; cap];
    phi0 = openingAngle(rim, center(1), center(2));
    bonds = neighborBonds(pos, nRim, counts, center(1), center(2), phi0);

    mobile = false(size(pos, 1), 1);
    mobile(nRim + 1:end) = true;
    pos = projectOntoHemisphere(pos, mobile, center, radius, direction);
    step = 0.15;
    gradientTol = 1e-6;
    for iteration = 1:5000
        [V, grad] = bondStretchEnergy(pos, bonds, bondDistance);
        grad(~mobile, :) = 0;
        grad = removeRadialForce(grad, pos, mobile, center);
        if sqrt(sum(grad(:) .^ 2)) < gradientTol
            break
        end

        trialStep = step;
        accepted = false;
        for backtrack = 1:30
            trial = pos - trialStep * grad;
            trial(1:nRim, :) = rim;
            trial = projectOntoHemisphere(trial, mobile, center, radius, direction);
            Vt = bondStretchEnergy(trial, bonds, bondDistance);
            if Vt < V
                pos = trial;
                step = min(0.5, trialStep * 1.2);
                accepted = true;
                break
            end
            trialStep = trialStep * 0.5;
        end
        if ~accepted
            break
        end
    end
    cap = pos(nRim + 1:end, :);
    distortion = totalBondDistortion(pos, bonds, bondDistance);
end

function distortion = totalBondDistortion(pos, bonds, bondDistance)
    if isempty(bonds)
        distortion = 0;
        return
    end
    delta = pos(bonds(:, 1), :) - pos(bonds(:, 2), :);
    dist = sqrt(sum(delta .* delta, 2));
    distortion = sum(abs(dist - bondDistance));
end

function pos = projectOntoHemisphere(pos, mobile, center, radius, direction)
% Lagrange constraint: cap atoms lie on the outward hemisphere of radius R.
    offset = pos(mobile, :) - center;
    inward = direction * offset(:, 3) < 0;
    offset(inward, 3) = -offset(inward, 3);
    radial = sqrt(sum(offset .* offset, 2));
    radial(radial < 1e-12) = 1;
    pos(mobile, :) = center + offset .* (radius ./ radial);
end

function grad = removeRadialForce(grad, pos, mobile, center)
% Keep only the force tangent to the hemisphere. The radial part is the
% constraint force from the Lagrange multiplier.
    offset = pos(mobile, :) - center;
    radial = sqrt(sum(offset .* offset, 2));
    radial(radial < 1e-12) = 1;
    normal = offset ./ radial;
    radialForce = sum(grad(mobile, :) .* normal, 2);
    grad(mobile, :) = grad(mobile, :) - normal .* radialForce;
end

function bonds = neighborBonds(pos, nRim, counts, centerX, centerY, phi0)
% Same-ring neighbors, plus each atom's nearest atom on the previous ring.
% A one-atom ring attaches to up to six evenly spaced atoms on that ring.
    nCap = sum(counts);
    % Circumferential pairs plus, for a one-atom ring, up to six attachments.
    bonds = zeros(2 * nCap + 6 * numel(counts) + 2, 2);
    nBonds = 0;
    prev = (1:nRim).';
    offset = nRim;
    for ring = 1:numel(counts)
        nThis = counts(ring);
        this = offset + (1:nThis).';
        if nThis >= 2
            for t = 1:nThis
                nxt = this(mod(t, nThis) + 1);
                nBonds = nBonds + 1;
                pair = sort([this(t), nxt]);
                bonds(nBonds, :) = pair;
            end
        end
        if nThis == 1
            nAttach = min(6, numel(prev));
            rel = atan2(pos(prev, 2) - centerY, pos(prev, 1) - centerX);
            used = false(numel(prev), 1);
            for s = 0:(nAttach - 1)
                target = phi0 + (2 * pi * s) / nAttach;
                delta = atan2(sin(rel - target), cos(rel - target));
                delta(used) = inf;
                [~, pick] = min(abs(delta));
                used(pick) = true;
                nBonds = nBonds + 1;
                bonds(nBonds, :) = sort([this(1), prev(pick)]);
            end
        else
            for t = 1:nThis
                delta = pos(prev, :) - pos(this(t), :);
                [~, pick] = min(sum(delta .* delta, 2));
                nBonds = nBonds + 1;
                bonds(nBonds, :) = sort([this(t), prev(pick)]);
            end
        end
        prev = this;
        offset = offset + nThis;
    end
    bonds = unique(bonds(1:nBonds, :), 'rows');
end

function [V, grad] = bondStretchEnergy(pos, bonds, bondDistance)
% V = (1/2) * sum (r_ij - b)^2.
% stretch = r_ij - b. Descent along grad shortens a long bond. When
% stretch is negative the bond is shorter than b, grad reverses, and
% descent pushes the two atoms apart (repulsion).
    if isempty(bonds)
        V = 0;
        grad = zeros(size(pos));
        return
    end

    delta = pos(bonds(:, 1), :) - pos(bonds(:, 2), :);
    dist = sqrt(sum(delta .* delta, 2));
    dist = max(dist, 1e-12);
    stretch = dist - bondDistance;
    V = 0.5 * sum(stretch .* stretch);

    if nargout < 2
        return
    end
    % Unit vector from j to i, signed by (r - b). Negative stretch is repulsion.
    weighted = delta .* (stretch ./ dist);
    grad = zeros(size(pos));
    nAtoms = size(pos, 1);
    for axis = 1:3
        grad(:, axis) = accumarray(bonds(:, 1), weighted(:, axis), [nAtoms, 1]) ...
            - accumarray(bonds(:, 2), weighted(:, axis), [nAtoms, 1]);
    end
end
