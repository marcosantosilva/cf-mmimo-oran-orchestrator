function pow = dB2Pow(db)
% DB2POW  Convert a value (or array) from decibels to linear power.
%
%   pow = DB2POW(db) returns 10.^(db/10).
%
%   Inputs:
%     db  - scalar, vector or matrix of values in dB
%
%   Outputs:
%     pow - same size as `db`, in linear (power) units
    pow = 10.^(db/10);
end
