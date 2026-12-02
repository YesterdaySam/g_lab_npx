function [fhandle,frMapSort,sortInd] = plot_unitWaterfall(frMapRaw,binedges,useSort,plotflag,cbarF,normDat)
%% Plots the avg binned firing rate of all units in frMapRaw
%
% Inputs:
%   frMapRaw = MxN matrix of M unit avg. firing rates in N bins
%   binedges = 1xN+1 array of binedges in cm used to creat frMapRaw
%   useSort = Mx1 array of indices from previous sort to use instead of
%       default sorting based on max bin position
%   plotflag = binary of whether to plot the output
%   cbarF = binary, whether to add cbar to figure
%   normDat = binary, whether to normalize to each cell's peak, or Mx1
%   vector to normalize each row of frMapRaw
%
% Outputs:
%   fhandle = handle to figure
%   frMapSort = sorted, normalized heatmap, MxN
%   sortInd = index of sorted positions
%
% Created 7/14/25 LKW; Grienberger Lab; Brandeis University
%--------------------------------------------------------------------------

arguments
    frMapRaw        % Matrix of binned FR (Hz)
    binedges
    useSort = 0
    plotflag = 1    % binary
    cbarF = 1
    normDat = 1
end

nBins = size(frMapRaw,2);
nUnits = size(frMapRaw,1);

if normDat == 1 % Normalize firing 0-1 on a cell by cell basis
    unitMax = max(frMapRaw,[],2);
    frMap = frMapRaw ./ repmat(unitMax,[1, nBins]);
elseif length(normDat) > 1  % Use another vector to normalize
    frMap = frMapRaw ./ repmat(normDat,[1, nBins]);
else
    frMap = frMapRaw; % Use raw rate map
end

% Find peak for each cell (normalized or raw) if not using another sort
if length(useSort) ~= 1
    sortInd = useSort;
elseif normDat == 1
    for i = 1:nUnits
        tmpbns = find(frMap(i,:) == 1); % In case of multiple peak normalized bins
        maxBin(i) = tmpbns(1);
    end
    [~,sortInd] = sort(maxBin);
else
    for i = 1:nUnits
        [~,tmpMax] = max(abs(frMap(i,:)));
        maxBin(i) = tmpMax(1);
    end
    [~,sortInd] = sort(maxBin);
end

frMapSort = frMap(sortInd,:);

if plotflag
    fhandle = figure; hold on;
    set(gcf,'units','normalized','position',[0.4 0.35 0.2 0.36])
    set(gca,'Position',[0.13 0.11 0.75 0.815])
    imagesc(frMapSort,[prctile(frMapSort,1,'all'), prctile(frMapSort,98,'all')]);
    % plot([0 nBins+1],[0 nUnits+1],'k--','LineWidth',2)
    colormap("parula")
    if cbarF
        if normDat > 0
            cbar = colorbar('Ticks',[0 1]);
            clim([0 1]);
        else
            % cbar = colorbar('Ticks',[0 max(frMapSort,[],'all')]);
            cbar = colorbar;
        end
        ylabel(cbar,'FR (Normalized)','FontSize',12,'Rotation',-90)
        set(cbar,'Position',[cbar.Position(1)+0.1, cbar.Position(2), 0.05, 0.25])
        ylabel('Unit');
    else
        set(gcf,'units','normalized','position',[0.4 0.35 0.20 0.36])
        set(gca,'Position',[0.11 0.11 0.8 0.815])
    end
    fhandle = fixRatio(fhandle);
    nEdges = nBins +1; 
    xticks([1, round(nEdges/2), nEdges])
    xticklabels([binedges(1), binedges(round(nEdges/2)), binedges(end)]*100)
    xlim([0.15 nEdges+0.85]); ylim([0.15 nUnits+0.85])
    yticks([1,nUnits]);
    set(gca,'FontSize',12,'FontName','Arial','YDir','normal')
end
