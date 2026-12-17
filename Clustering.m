function [centroid, result] = Clustering(data, method, varargin)
% K-means dispatch used by SFSDAFv2.
% Original dispatcher: https://github.com/AaronX121/Clustering
if ~strcmp(method, 'kmeans')
    error('Unknown method!')
end
if numel(varargin) ~= 2
    error('The value of K should be predefined when using k-means.')
end
[centroid, result] = Kmeans(data, varargin{1}, varargin{2});
end