function [P, E] = generate_phantom(N, phantom_type)
%GENERATE_PHANTOM Generates the Shepp-Logan phantom with a single function call.
    if nargin < 1 || isempty(N)
        N = 256;
    end
    if nargin < 2 || isempty(phantom_type)
        phantom_type = 'Modified Shepp-Logan';
    end

    [P, E] = phantom(phantom_type, N);
    P = double(P);

    max_val = max(P(:));
    min_val = min(P(:));
    if max_val > min_val
        P = (P - min_val) / (max_val - min_val);
    else
        P = zeros(size(P));
    end
end
