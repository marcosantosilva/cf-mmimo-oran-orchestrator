function [RULocations, RUmapping, DULocations] = generateRUDUPositions(gridSize, totalDUs, RUDURatio, totalRUs)
% GENERATERUDUPOSITIONS  Build a planar O-RAN topology of DUs and RUs.
%
%   [RULocations, RUmapping, DULocations] = GENERATERUDUPOSITIONS(gridSize,
%   totalDUs, RUDURatio, totalRUs) places sqrt(totalDUs) x sqrt(totalDUs)
%   DUs on a regular grid and drops RUDURatio RUs at random offsets inside
%   each DU's square. All positions are returned as complex numbers.
%
%   Inputs:
%     gridSize  - side length of the full deployment area (m)
%     totalDUs  - total number of DUs (must be a perfect square)
%     RUDURatio - number of RUs per DU
%     totalRUs  - total number of RUs (must equal totalDUs * RUDURatio)
%
%   Outputs:
%     RULocations - totalRUs x 1 complex vector of RU positions (m)
%     RUmapping   - totalRUs x 1 vector mapping each RU to its DU index
%     DULocations - totalDUs x 1 complex vector of DU positions (m)
%
%   See also: runULCellFreeSINRaware

    %% DUs are placed on a regular grid, splitting the area into nbDUs squares
    %gridSquareSize = 3*gridSize/sqrt(totalDUs);
    gridSquareSize = gridSize/sqrt(totalDUs);

    RULocations = gridSquareSize*((rand(RUDURatio, totalDUs) - 0.5) + 1i*(rand(RUDURatio, totalDUs) - 0.5));


    %% Generate Grid with the DU locations at the centers
    DULocations = zeros(sqrt(totalDUs), sqrt(totalDUs));
    for row = 1:sqrt(totalDUs)
        for column = 1:sqrt(totalDUs)
            DULocations(row, column) = (row-1)*gridSquareSize + 1i*(column-1)*gridSquareSize;
        end
    end

    % In RUmapping, the entry index matches the RU index used to address
    % the subsequent tensors (channels, beta, etc.).
    RUmapping = zeros(totalRUs, 1);

    DULocations = DULocations - (1+1i)*gridSquareSize*(sqrt(totalDUs)/2 - 1/2)*ones(sqrt(totalDUs));
    for row = 1:sqrt(totalDUs)
        for column = 1:sqrt(totalDUs)
            currentDU = row + sqrt(totalDUs)*(column-1);
            RULocations(:, currentDU) = RULocations(:, currentDU) + DULocations(row, column);
            RUmapping(1+(currentDU-1)*RUDURatio:currentDU*RUDURatio) = currentDU;
        end
    end
    RULocations = RULocations(:);
    DULocations = DULocations(:);
end

