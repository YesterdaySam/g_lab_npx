function [] = combine_rzShiftDat(datT,fname,sdir,sessType,handT,overwrite)
%%
% Inputs:
%   datT = a table organizing sessions by mouse and recording day
%   fname = name of the file containing data variables
%   sdir = location to save combined data variables
%   sessType = 1 = Fixed RZ; 2 = RZ Shift; 3 = RZ Rand
%   overwrite = binary, whether to overwrite or use previously saved vars
%
% Outputs:
%   None (variables saved in-function)
%
% Updated 5/5/26 LKW; Grienberger Lab; Brandeis University
%--------------------------------------------------------------------------

arguments
    datT
    fname
    sdir
    sessType
    handT = 0;
    overwrite = 0;
end

medVSplit = 0; % 0 = No split, -1 = low vel, 1 = hi vel

recID = [];     % [mouseID, recDay, recUnit ID, dist2center, dist2border]
useCC = [];     % Outcome of useUnits (in-layer, >0.1Hz, putative Pyr)
rgDat = [];     % [recording region for each unit 1 = ca1; 2 = sub; 0 = other
lcDat = [];     % [frstHalf.si_p, frstHalf.si, frstHalf.pkFR, frstHalf.pkLoc, lastHalf.si_p, lastHalf.si, lastHalf.pkFR, lastHalf.pkLoc]
lcMap = [];     % [frstHalf.posfr, lastHalf.posfr];
rpDat = [];     % [frstHalf.ripParticip, frstHalf.ripModBin, lastHalf.ripParticip, lastHalf.ripModBin]
rpRat = [];     % [frstHalf.ripRate, frstHalf.uRipDur, frstHalf.pLongSWR, lastHalf.ripRate, lastHalf.uRipDur, lastHalf.pLongSWR];
rpMap = [];     % [frstHalf.swrfr, lastHalf.swrfr];
rpMapZ = [];    % [frstHalf.swrz, lastHalf.swrz];
% rpMod = [];     % [frstHalf.ripModBins, lastHalf.ripModBins];
pvStr = [];     % [frstHalf.pvXlap, lastHalf.pvXlap] Struc containing PVC data per lap
frDat = [];     % [frstHalf.standFR, frstHalf.runFR, lastHalf.standFR, lastHalf.runFR]
bsDat = [];     % [frstHalf.burstIndex, burstISI, burstLen, lastHalf.burstIndex, burstISI, burstLen];
dcDat = [];     % [fxfDecode_errLoc nxnDecode_errLoc nxfDecode_errLoc fxfDecode_errAvg nxnDecode_errAvg nxfDecode_errAvg]
vlDat = [];     % [frstHalf sig., frstHalf slope, frstHalf R, lastHalf sig., lastHalf slope, lastHalf R]

% siStr = [];     % Struc containing binned SI data per 10 laps
% thDat = [];     % [frstHalf.p, frstHalf.mrl, frstHalf.ang, lastHalf.p, lastHalf.mrl, lastHalf.ang]
% thMap = [];     % [frstHalf.thetafr, lastHalf.thetafr];
% rpMod = [];     % [frstHalf.ripModBins, lastHalf.ripModBins];

% Load in previously saved data if crashed in midst of run
if overwrite == 0
    try
        cd(sdir)
        physfile = dir(['*' fname '.mat']);
        load(physfile.name) % saved with ct value
    catch
        ct = 1;
    end
else
    ct    = 1;
end

for i = ct:height(datT)

    % === Load data ===
    cd(datT.fpath{i})
    [root,sess] = get_rootSessDat(datT.fpath{i},1,1,0);

    epochfile = dir("*_dat50.mat");
    load(epochfile.name)

    nShanks = numel(unique(root.info.shankID));

    % % === Assign regions for each unit ===
    roiUnits = zeros(height(root.info),1);
    for j = 1:nShanks
        tmpUnits = root.info.shankID == j-1;
        if datT{i,6+j}{1} == 'ca1'
            roiUnits(tmpUnits) = 1;
        elseif datT{i,6+j}{1} == 'sub'
            roiUnits(tmpUnits) = 2;
        end
    end
    rgDat = [rgDat; roiUnits(root.goodind)];

    % % Check for Z-score drifts at population level
    % if str2num(datT.mouse{i}(end-2:end)) == 99
    %     [frShift,ps,frViol,crossLap,shiftF] = get_frshift(root,sess,[70]);
    % else
    %     [frShift,ps,frViol,crossLap,shiftF] = get_frshift(root,sess,sessFrst.nlaps+1);
    % end
    % fsave(shiftF,[root.name,'_zrangeMap'],1,0);
    % save([root.name, '_frshiftvars'],'frShift','ps','frViol','crossLap')
    % shiftViols = sum(frShift,2) > 0;
    % frstHalf.shiftViols = root.good(shiftViols);
    % lastHalf.shiftViols = root.good(shiftViols);
    % disp(['Units flagged for shift violation: ' num2str(frstHalf.shiftViols')])

    % Check for hand-removed units
    if istable(handT)
        tInds = handT.Subject == str2num(datT.mouse{i}(end-2:end));
        rmCCs  = handT.unit(tInds);
        rmInds = false(height(root.info),1);
        for j = 1:length(rmCCs)
            rmInds(root.info.cluster_id == rmCCs(j)) = true;
        end
    end

    % Pick units to use
    pkExclude = frstHalf.truePk < 1 & lastHalf.truePk < 1;
    [~,pkExclInd] = ismember(root.good(pkExclude),root.info.cluster_id);
    rmInds(pkExclInd) = true;
    ca1Exclude = roiUnits == 1 & root.info.fr > 10;
    % disp(['CA1 units flagged for FR violation: ' num2str(root.good(ca1Exclude(root.goodind))')])
    useUnits = root.info.lyrID(root.goodind) == 1 & root.info.fr(root.goodind) > 0.1 ...
        & root.info.uType(root.goodind) & ~pkExclude & ~rmInds(root.goodind) & ~ca1Exclude(root.goodind);
    nCCs = length(root.good);

    useCA1 = useUnits & roiUnits(root.goodind) == 1;
    useSub = useUnits & roiUnits(root.goodind) == 2;

    % === Send units to Aanchal === 
    % vaca1CCs = roiUnits == 1 & root.info.uType == true & root.info.lyrID == 1 & root.info.fr > 0.1 & root.goodind & ~rmInds & ~ca1Exclude;
    % subCCs = roiUnits == 2 & root.info.uType == true & root.info.lyrID == 1 & root.info.fr > 0.1 & root.goodind & ~rmInds;
    % 
    % ca1SpkMat = binarizeUnits(root,root.info.cluster_id(ca1CCs),sess);
    % subSpkMat = binarizeUnits(root,root.info.cluster_id(subCCs),sess);
    % 
    % root.regionID = roiUnits;
    % root.ca1CCs   = root.info.cluster_id(ca1CCs);
    % root.subCCs   = root.info.cluster_id(subCCs);
    % root.rzloc    = [datT.rzloc1(i) datT.rzloc2(i)];
    % 
    % % Save to Z drive
    % saveRoot(root);
    % save([root.name '_spkMat_ca1_pyrs'],'ca1SpkMat')
    % save([root.name '_spkMat_sub_pyrs'],'subSpkMat')

    % === Concatenate recording data ===
    useCC = logical([useCC; useUnits]);
    recID = [recID; str2num(datT.mouse{i}(end-2:end))*ones(nCCs,1), ...
        datT.session(i)*ones(nCCs,1), root.good]; %, frstHalf.d2cs, frstHalf.d2bs];

    % === Concatenate burst data ===
    if ~isfield(frstHalf,'burstIndex')
        for j = 1:nCCs
            cc = root.good(j);
            [frstHalf.burstIndex(j),frstHalf.burstISI(j),frstHalf.burstLen(j)] = get_burstIndex(rootFrst,sessFrst,cc);
            [lastHalf.burstIndex(j),lastHalf.burstISI(j),lastHalf.burstLen(j)] = get_burstIndex(rootLast,sessLast,cc);
        end
    end
    bsDat = [bsDat; frstHalf.burstIndex',frstHalf.burstISI',frstHalf.burstLen', ...
        lastHalf.burstIndex',lastHalf.burstISI',lastHalf.burstLen'];
    % bstFig = plot_burstMetrics(root,sess,useUnits,roiUnits);

    % % === Concatenate Velocity-FR data ===
    velStats = [];
    for j = 1:nCCs
        velStats(j,:) = [frstHalf.trueVelMdl(j).p, frstHalf.trueVelMdl(j).b, frstHalf.trueVelMdl(j).r, ...
            lastHalf.trueVelMdl(j).p, lastHalf.trueVelMdl(j).b, lastHalf.trueVelMdl(j).r];
    end
    vlDat = [vlDat; velStats];

    % === Concatenate FR data ===
    if ~isfield(frstHalf,'frStandRun')
        for j = 1:nCCs
            cc = root.good(j);
            frstHalf.frStandRun(j,:) = get_frStandVRun(rootFrst,cc,sessFrst);
            lastHalf.frStandRun(j,:) = get_frStandVRun(rootLast,cc,sessLast);
        end
    end
    frDat = [frDat; frstHalf.frStandRun, lastHalf.frStandRun];

    % % === Concatenate Theta Modulation data ===
    % [thAng1, thMRL1, thP1] = get_thAng(frstHalf.thetastats);
    % [thAng2, thMRL2, thP2] = get_thAng(lastHalf.thetastats);
    % thDat = [thDat; thP1', thMRL1', thAng1', thP2', thMRL2', thAng2'];
    % thMap = [thMap; frstHalf.thetafr lastHalf.thetafr];

    % === Concatenate SI and Peak data ===
    try
        lcDat = [lcDat; frstHalf.sigSI, frstHalf.trueSI, frstHalf.truePk, frstHalf.trueLc, ...
            lastHalf.sigSI, lastHalf.trueSI, lastHalf.truePk, lastHalf.trueLc];
    catch
        lcDat = [lcDat; frstHalf.sig, frstHalf.trueSI, frstHalf.truePk, frstHalf.trueLc, ...
            lastHalf.sig, lastHalf.trueSI, lastHalf.truePk, lastHalf.trueLc];
    end
    lcMap = [lcMap; frstHalf.posfr, lastHalf.posfr];    

    % === Concatenate SPWR Modulation data ===
    if ~isfield(lastHalf,'uRipDur')
        wlen = 125;
        % % [sessFrst, sessLast, rootFrst, rootLast] = splitRec(sess,root,datT.splitLap(i)-1);
        % % 
        % % if isfield(frstHalf,'shufSPWR')
        % % if size(frstHalf.shufSPWR,3) == 60
        % %     frstHalf = rmfield(frstHalf,{'shufSPWR'});
        % %     lastHalf = rmfield(lastHalf,{'shufSPWR'});
        % % 
        % %     frstHalf = get_shufParams(rootFrst,rootFrst.good,sessFrst,frstHalf,250,false,true,false,[],5,wlen);
        % %     lastHalf = get_shufParams(rootLast,rootLast.good,sessLast,lastHalf,250,false,true,false,[],5,wlen);
        % % end
        % % try
        % %     frstHalf = rmfield(frstHalf,{'swrz'});
        % %     lastHalf = rmfield(lastHalf,{'swrz'});
        % % catch
        % % end
        % % try
        % %     frstHalf = rmfield(frstHalf,{'swrfr'});
        % %     lastHalf = rmfield(lastHalf,{'swrfr'});
        % % catch
        % % end
        % % try
        % %     frstHalf = rmfield(frstHalf,{'ripModBins'});
        % %     lastHalf = rmfield(lastHalf,{'ripModBins'});
        % % catch
        % % end
        % % end
        % 
        % frstHalf = get_unitParams(rootFrst,rootFrst.good,sessFrst,frstHalf,false,false,false,true,false,[],false,0.05,wlen,5);
        % lastHalf = get_unitParams(rootLast,rootLast.good,sessLast,lastHalf,false,false,false,true,false,[],false,0.05,wlen,5);
        % frstHalf = get_shufParams(rootFrst,rootFrst.good,sessFrst,frstHalf,250,false,true,false,[],5,wlen);
        % lastHalf = get_shufParams(rootLast,rootLast.good,sessLast,lastHalf,250,false,true,false,[],5,wlen);

        for j = 1:nCCs
            cc = root.good(j);
            frstHalf.ripParticipation(j) = get_RipParticipation(rootFrst,cc,sessFrst,root.ripRef,wlen);
            lastHalf.ripParticipation(j) = get_RipParticipation(rootLast,cc,sessLast,root.ripRef,wlen);
            % [~,~,frstHalf.swrz(j,:)] = plot_frXripple(rootFrst,cc,sessFrst,root.ripRef,wlen,5,0);
            % [~,~,lastHalf.swrz(j,:)] = plot_frXripple(rootLast,cc,sessLast,root.ripRef,wlen,5,0);
            frstHalf.ripModBins(j,:) = get_confband(squeeze(frstHalf.shufSPWR(:,j,:)),frstHalf.swrfr(j,:));
            lastHalf.ripModBins(j,:) = get_confband(squeeze(lastHalf.shufSPWR(:,j,:)),lastHalf.swrfr(j,:));
            frstHalf.ripModBinCt(j) = sum(frstHalf.ripModBins(j,:));
            lastHalf.ripModBinCt(j) = sum(lastHalf.ripModBins(j,:));
        end
        rlenFrst = (rootFrst.ripStruc(rootFrst.ripRef).ripples(:,3) - rootFrst.ripStruc(rootFrst.ripRef).ripples(:,1)) / rootFrst.fs_lfp *1000;
        rlenLast = (rootLast.ripStruc(rootLast.ripRef).ripples(:,3) - rootLast.ripStruc(rootLast.ripRef).ripples(:,1)) / rootLast.fs_lfp *1000;
        frstHalf.pLongSWR = sum(rlenFrst > 100) / length(rlenFrst);
        lastHalf.pLongSWR = sum(rlenLast > 100) / length(rlenLast);
        frstHalf.uRipDur = mean(rlenFrst);
        lastHalf.uRipDur = mean(rlenLast);
    end

    rpDat = [rpDat; frstHalf.ripParticipation', frstHalf.ripModBinCt', ...
        lastHalf.ripParticipation', lastHalf.ripModBinCt'];
    rpRat = [rpRat; frstHalf.ripRate, frstHalf.uRipDur, frstHalf.pLongSWR, ...
        lastHalf.ripRate, lastHalf.uRipDur, lastHalf.pLongSWR];
    % rpMap = [rpMap; frstHalf.swrfr, lastHalf.swrfr];
    if size(frstHalf.swrz) ~= 50
        frstHalf.swrz = nan(length(root.good),50);
    end
    % rpMapZ = [rpMapZ; frstHalf.swrz lastHalf.swrz];
    % rpMod = [rpMod; frstHalf.ripModBins lastHalf.ripModBins];

    % Spatial SPWRs
    rpMapZ = [rpMapZ; get_spatialSPWRs(rootFrst,sessFrst,frstHalf,datT.rzloc1(i)), get_spatialSPWRs(rootLast,sessLast,lastHalf,datT.rzloc2(i))];

    % % === Concatenate PV data ===
    useCA1SI = useCA1 & (lastHalf.sigSI <= 0.05 & frstHalf.sigSI <= 0.05);
    useSubSI = useSub & (lastHalf.sigSI <= 0.05 & frstHalf.sigSI <= 0.05);
    snameCA1 = [rootFrst.name '_pvc_bothsi_ca1'];
    if medVSplit == 0
        snameSub = [rootFrst.name '_pvc_bothsi'];
    elseif medVSplit == 1
        splitVSI = prctile(abs(velStats(useSubSI,2)),50);
        useSubSI = useSubSI & abs(velStats(:,2)) >= splitVSI;
        snameSub = [rootFrst.name '_pvc_velhi'];
    elseif medVSplit == -1
        splitVSI = prctile(abs(velStats(useSubSI,2)),50);
        useSubSI = useSubSI & abs(velStats(:,2)) < splitVSI;
        snameSub = [rootFrst.name '_pvc_vello'];
    end

    % Plot individual waterfall
    try [wflSubF, ~, sortF] = plot_unitWaterfall(frstHalf.posfr(useSubSI,:),frstHalf.binedges,0,1,0,1); end
    try [wflSubN] = plot_unitWaterfall(lastHalf.posfr(useSubSI,:),lastHalf.binedges,sortF,1,0,1); end
    try [wflCA1F, ~, sortF] = plot_unitWaterfall(frstHalf.posfr(useCA1SI,:),frstHalf.binedges,0,1,0,1); end
    try [wflCA1N] = plot_unitWaterfall(lastHalf.posfr(useCA1SI,:),lastHalf.binedges,sortF,1,0,1); end
    try fsave(wflSubF,[rootFrst.name '_wflSubF'],1,1); end
    try fsave(wflSubN,[rootFrst.name '_wflSubN'],1,1); end
    try fsave(wflCA1F,[rootFrst.name '_wflCA1F'],1,1); end
    try fsave(wflCA1N,[rootFrst.name '_wflCA1N'],1,1); end

    % try
    %     bothSIUnits = useUnits & (lastHalf.sigSI <= 0.05 & frstHalf.sigSI <= 0.05);
    % catch
    %     bothSIUnits = useUnits & (lastHalf.sig <= 0.05 & frstHalf.sig <= 0.05);
    % end
    % useCA1SI = bothSIUnits & roiUnits(root.goodind) == 1;
    % useSubSI = bothSIUnits & roiUnits(root.goodind) == 2;

    idMat = logical(eye(length(frstHalf.binpos)));
    % idMat = logical(spdiags(ones(1,13),-6:6,37,37));
    % dgMat = logical(spdiags([1 1],[-round(nBins/2) round(nBins/2)],nBins,nBins));
    % dgMat = logical(spdiags(ones(1,13),round(37/2)-6:round(37/2)+6,nBins,nBins) + spdiags(ones(1,13),-round(37/2)-6:-round(37/2)+6,nBins,nBins));

    if sum(useCA1SI) > 1
        frstHalf.pvOddca1 = (squeeze(mean(frstHalf.frMap(1:2:end,:,useCA1SI),1,"omitnan")) ./ max(squeeze(mean(frstHalf.frMap(1:2:end,:,useCA1SI),1,"omitnan")),[],1))';
        frstHalf.pvEvnca1 = (squeeze(mean(frstHalf.frMap(2:2:end,:,useCA1SI),1,"omitnan")) ./ max(squeeze(mean(frstHalf.frMap(2:2:end,:,useCA1SI),1,"omitnan")),[],1))';
        lastHalf.pvOddca1 = (squeeze(mean(lastHalf.frMap(1:2:end,:,useCA1SI),1,"omitnan")) ./ max(squeeze(mean(lastHalf.frMap(1:2:end,:,useCA1SI),1,"omitnan")),[],1))';
        lastHalf.pvEvnca1 = (squeeze(mean(lastHalf.frMap(2:2:end,:,useCA1SI),1,"omitnan")) ./ max(squeeze(mean(lastHalf.frMap(2:2:end,:,useCA1SI),1,"omitnan")),[],1))';
        uPVPrePreCA1 = get_pvXtime(frstHalf.posfr,frstHalf.frMap,useCA1SI,idMat);
        uPVPrePstCA1 = get_pvXtime(lastHalf.posfr,frstHalf.frMap,useCA1SI,idMat);
        uPVPstPreCA1 = get_pvXtime(frstHalf.posfr,lastHalf.frMap,useCA1SI,idMat);
        uPVPstPstCA1 = get_pvXtime(lastHalf.posfr,lastHalf.frMap,useCA1SI,idMat);
        frstHalf.pvXlapca1 = [uPVPrePreCA1, uPVPrePstCA1];
        lastHalf.pvXlapca1 = [uPVPstPreCA1, uPVPstPstCA1];

        posNormPre = frstHalf.posfr(useCA1SI,:) ./ max(frstHalf.posfr(useCA1SI,:),[],2);
        posNormPst = lastHalf.posfr(useCA1SI,:) ./ max(lastHalf.posfr(useCA1SI,:),[],2);
        pvPrePst = corr(posNormPst,posNormPre);
        pvPrePstF = plot_pvcorr(pvPrePst);
        fsave(pvPrePstF,snameCA1,1,0);
        close(pvPrePstF)
    end

    if sum(useSubSI) > 1
        frstHalf.pvOddsub = (squeeze(mean(frstHalf.frMap(1:2:end,:,useSubSI),1,"omitnan")) ./ max(squeeze(mean(frstHalf.frMap(1:2:end,:,useSubSI),1,"omitnan")),[],1))';
        frstHalf.pvEvnsub = (squeeze(mean(frstHalf.frMap(2:2:end,:,useSubSI),1,"omitnan")) ./ max(squeeze(mean(frstHalf.frMap(2:2:end,:,useSubSI),1,"omitnan")),[],1))';
        lastHalf.pvOddsub = (squeeze(mean(lastHalf.frMap(1:2:end,:,useSubSI),1,"omitnan")) ./ max(squeeze(mean(lastHalf.frMap(1:2:end,:,useSubSI),1,"omitnan")),[],1))';
        lastHalf.pvEvnsub = (squeeze(mean(lastHalf.frMap(2:2:end,:,useSubSI),1,"omitnan")) ./ max(squeeze(mean(lastHalf.frMap(2:2:end,:,useSubSI),1,"omitnan")),[],1))';
        uPVPrePreSub = get_pvXtime(frstHalf.posfr,frstHalf.frMap,useSubSI,idMat);
        uPVPrePstSub = get_pvXtime(lastHalf.posfr,frstHalf.frMap,useSubSI,idMat);
        uPVPstPreSub = get_pvXtime(frstHalf.posfr,lastHalf.frMap,useSubSI,idMat);
        uPVPstPstSub = get_pvXtime(lastHalf.posfr,lastHalf.frMap,useSubSI,idMat);
        frstHalf.pvXlapsub = [uPVPrePreSub, uPVPrePstSub];
        lastHalf.pvXlapsub = [uPVPstPreSub, uPVPstPstSub];

        posNormPre = frstHalf.posfr(useSubSI,:) ./ max(frstHalf.posfr(useSubSI,:),[],2);
        posNormPst = lastHalf.posfr(useSubSI,:) ./ max(lastHalf.posfr(useSubSI,:),[],2);
        pvPrePst = corr(posNormPst,posNormPre);
        pvPrePstF = plot_pvcorr(pvPrePst);
        fsave(pvPrePstF,snameSub,1,0);
        close(pvPrePstF)
    end

    if sessType == 2
        if sum(useCA1SI) > 1
            pvStr(ct).preBlockPVca1 = frstHalf.pvXlapca1;
            pvStr(ct).pstBlockPVca1 = lastHalf.pvXlapca1;
            pvStr(ct).preEvnca1     = frstHalf.pvEvnca1; % Not actually the pvc, just the frmap used to make it
            pvStr(ct).preOddca1     = frstHalf.pvOddca1;
            pvStr(ct).pstEvnca1     = lastHalf.pvEvnca1;
            pvStr(ct).pstOddca1     = lastHalf.pvOddca1;
            pvStr(ct).preLapMapca1  = frstHalf.frMap(:,:,useCA1SI);
            pvStr(ct).pstLapMapca1  = lastHalf.frMap(:,:,useCA1SI);
        end
        if sum(useSubSI) > 1
            pvStr(ct).preBlockPVsub = frstHalf.pvXlapsub;
            pvStr(ct).pstBlockPVsub = lastHalf.pvXlapsub;
            pvStr(ct).preEvnsub     = frstHalf.pvEvnsub; % Not actually the pvc, just the frmap used to make it
            pvStr(ct).preOddsub     = frstHalf.pvOddsub;
            pvStr(ct).pstEvnsub     = lastHalf.pvEvnsub;
            pvStr(ct).pstOddsub     = lastHalf.pvOddsub;
            pvStr(ct).preLapMapsub  = frstHalf.frMap(:,:,useSubSI);
            pvStr(ct).pstLapMapsub  = lastHalf.frMap(:,:,useSubSI);
        end
    elseif sessType == 3
        pvStr(ct).preBlockPV = frstHalf.pvXlapRR;
        pvStr(ct).pstBlockPV = lastHalf.pvXlapRR;
        pvStr(ct).preEvn     = frstHalf.pvEvnRR; % Not actually the pvc, just the frmap used to make it
        pvStr(ct).preOdd     = frstHalf.pvOddRR;
        pvStr(ct).pstEvn     = lastHalf.pvEvnRR;
        pvStr(ct).pstOdd     = lastHalf.pvOddRR;
    end

    % Decoding
    snameCA1 = [rootFrst.name '_CA1decoders'];
    if medVSplit == 0
        snameSub = [rootFrst.name '_Subdecoders'];
    elseif medVSplit == 1
        splitSlopeSub = prctile(abs(velStats(useSub,2)),50);
        snameSub = [rootFrst.name '_Subdecoders_velHi'];
        useSub = useSub & abs(velStats(:,2)) >= splitSlopeSub;
    elseif medVSplit == -1
        splitSlopeSub = prctile(abs(velStats(useSub,2)),50);
        snameSub = [rootFrst.name '_Subdecoders_velLo'];
        useSub = useSub & abs(velStats(:,2)) < splitSlopeSub;
    end

    dcDat(ct).nCA1 = sum(useCA1);
    dcDat(ct).nSub = sum(useSub);

    try
        decodefile = dir([snameSub '.mat']);
        load(decodefile.name)
        [errLocsSub, errMeansSub] = plot_bayesErrHisto(0:0.05:0.95,fxfDecode,nxnDecode,nxfDecode);
        [fxfSubShufErr, fxfSubShufLoc] = shufDecodeErr(fxfDecode,1000,sess.maxPos);
        [nxnSubShufErr, nxnSubShufLoc] = shufDecodeErr(nxnDecode,1000,sess.maxPos);
        [nxfSubShufErr, nxfSubShufLoc] = shufDecodeErr(nxfDecode,1000,sess.maxPos);
    catch
        try
            disp('Decoding in sub)')
            [errLocsSub, errMeansSub] = decodeRZPlot(useSub,snameSub,rootFrst,rootLast,sessFrst,sessLast,frstHalf,lastHalf);
        catch
            errLocsSub = nan(1,3); errMeansSub = nan(1,3);
            fxfSubShufErr = nan(2,1); fxfSubShufLoc = nan(2,1);
            nxnSubShufErr = nan(2,1); nxnSubShufLoc = nan(2,1);
            nxfSubShufErr = nan(2,1); nxfSubShufLoc = nan(2,1);
        end
    end

    try
        decodefile = dir([snameCA1 '.mat']);
        load(decodefile.name)
        [errLocsCA1, errMeansCA1] = plot_bayesErrHisto(0:0.05:0.95,fxfDecode,nxnDecode,nxfDecode);
        [fxfCA1ShufErr, fxfCA1ShufLoc] = shufDecodeErr(fxfDecode,1000,sess.maxPos);
        [nxnCA1ShufErr, nxnCA1ShufLoc] = shufDecodeErr(nxnDecode,1000,sess.maxPos);
        [nxfCA1ShufErr, nxfCA1ShufLoc] = shufDecodeErr(nxfDecode,1000,sess.maxPos);
    catch
        try
            disp('Decoding in ca1)')
            [errLocsCA1, errMeansCA1] = decodeRZPlot(useCA1,snameCA1,rootFrst,rootLast,sessFrst,sessLast,frstHalf,lastHalf);
        catch
            errLocsCA1 = nan(1,3); errMeansCA1 = nan(1,3);
            fxfCA1ShufErr = nan(2,1); fxfCA1ShufLoc = nan(2,1);
            nxnCA1ShufErr = nan(2,1); nxnCA1ShufLoc = nan(2,1);
            nxfCA1ShufErr = nan(2,1); nxfCA1ShufLoc = nan(2,1);
        end
    end

    try
        decodefile = dir([snameCA1 '.mat']);
        load(decodefile.name)
        [dcDat(ct).ca1_fxf_lapAbsErr,dcDat(ct).ca1_fxf_lapPPost,dcDat(ct).ca1_fxf_lapErrLoc] = get_decodeErrXlaps(fxfDecode,sessFrst);
        [dcDat(ct).ca1_nxn_lapAbsErr,dcDat(ct).ca1_nxn_lapPPost,dcDat(ct).ca1_nxn_lapErrLoc] = get_decodeErrXlaps(nxnDecode,sessLast);
        [dcDat(ct).ca1_nxf_lapAbsErr,dcDat(ct).ca1_nxf_lapPPost,dcDat(ct).ca1_nxf_lapErrLoc] = get_decodeErrXlaps(nxfDecode,sessLast);

        errXlapF = figure; hold on;
        plot(1:sessFrst.nlaps, dcDat(ct).ca1_fxf_lapAbsErr,'k')
        plot((1:sessLast.nlaps) + sessFrst.nlaps, dcDat(ct).ca1_nxn_lapAbsErr,'r')
        plot((1:sessLast.nlaps) + sessFrst.nlaps, dcDat(ct).ca1_nxf_lapAbsErr,'c')
        ylabel('Abs Error (m)'); xlabel('Lap #');
        set(gca,'FontSize',12,'FontName','Arial')
        fsave(errXlapF,[root.name '_ca1decodeErrXLap'],1,0);
    catch
        dcDat(ct).ca1_fxf_lapAbsErr = nan(sessFrst.nlaps,1);
        dcDat(ct).ca1_fxf_lapPPost  = nan(sessFrst.nlaps,1);
        dcDat(ct).ca1_fxf_lapErrLoc = nan(sessFrst.nlaps,1);
        dcDat(ct).ca1_nxn_lapAbsErr = nan(sessLast.nlaps,1);
        dcDat(ct).ca1_nxn_lapPPost  = nan(sessLast.nlaps,1);
        dcDat(ct).ca1_nxn_lapErrLoc = nan(sessLast.nlaps,1);
        dcDat(ct).ca1_nxf_lapAbsErr = nan(sessLast.nlaps,1);
        dcDat(ct).ca1_nxf_lapPPost  = nan(sessLast.nlaps,1);
        dcDat(ct).ca1_nxf_lapErrLoc = nan(sessLast.nlaps,1);
    end

    try
        decodefile = dir([snameSub '.mat']);
        load(decodefile.name)
        [dcDat(ct).sub_fxf_lapAbsErr,dcDat(ct).sub_fxf_lapPPost,dcDat(ct).sub_fxf_lapErrLoc] = get_decodeErrXlaps(fxfDecode,sessFrst);
        [dcDat(ct).sub_nxn_lapAbsErr,dcDat(ct).sub_nxn_lapPPost,dcDat(ct).sub_nxn_lapErrLoc] = get_decodeErrXlaps(nxnDecode,sessLast);
        [dcDat(ct).sub_nxf_lapAbsErr,dcDat(ct).sub_nxf_lapPPost,dcDat(ct).sub_nxf_lapErrLoc] = get_decodeErrXlaps(nxfDecode,sessLast);

        errXlapF = figure; hold on;
        plot(1:sessFrst.nlaps, dcDat(ct).sub_fxf_lapAbsErr,'k')
        plot((1:sessLast.nlaps) + sessFrst.nlaps, dcDat(ct).sub_nxn_lapAbsErr,'r')
        plot((1:sessLast.nlaps) + sessFrst.nlaps, dcDat(ct).sub_nxf_lapAbsErr,'c')
        ylabel('Abs Error (m)'); xlabel('Lap #');
        set(gca,'FontSize',12,'FontName','Arial')
        fsave(errXlapF,[root.name '_subdecodeErrXLap'],1,0);
    catch
        dcDat(ct).sub_fxf_lapAbsErr = nan(sessFrst.nlaps,1);
        dcDat(ct).sub_fxf_lapPPost  = nan(sessFrst.nlaps,1);
        dcDat(ct).sub_fxf_lapErrLoc = nan(sessFrst.nlaps,1);
        dcDat(ct).sub_nxn_lapAbsErr = nan(sessLast.nlaps,1);
        dcDat(ct).sub_nxn_lapPPost  = nan(sessLast.nlaps,1);
        dcDat(ct).sub_nxn_lapErrLoc = nan(sessLast.nlaps,1);
        dcDat(ct).sub_nxf_lapAbsErr = nan(sessLast.nlaps,1);
        dcDat(ct).sub_nxf_lapPPost  = nan(sessLast.nlaps,1);
        dcDat(ct).sub_nxf_lapErrLoc = nan(sessLast.nlaps,1);
    end

    close all

    dcDat(ct).errLocsCA1 = errLocsCA1;
    dcDat(ct).errMeansCA1 = errMeansCA1;
    dcDat(ct).errLocsSub = errLocsSub;
    dcDat(ct).errMeansSub = errMeansSub;
    dcDat(ct).errMeansCA1shuf = mean([fxfCA1ShufErr nxnCA1ShufErr nxfCA1ShufErr]);
    dcDat(ct).errLocsCA1shuf = mean([fxfCA1ShufLoc nxnCA1ShufLoc nxfCA1ShufLoc]);
    dcDat(ct).errMeansSubshuf = mean([fxfSubShufErr nxnSubShufErr nxfSubShufErr]);
    dcDat(ct).errLocsSubshuf = mean([fxfSubShufLoc nxnSubShufLoc nxfSubShufLoc]);

    ct = ct + 1;

    if medVSplit == 0
        datSname = [rootFrst.name '_dat'];
    elseif medVSplit == 1
        datSname = [rootFrst.name '_dat_velhi'];
    elseif medVSplit == -1
        datSname = [rootFrst.name '_dat_vello'];
    end

    % save(datSname,'frstHalf','lastHalf','rootFrst','sessFrst','rootLast','sessLast')
    cd(sdir)
    save(fname,'recID','useCC','rgDat','lcDat','lcMap','rpDat','rpRat','rpMap','rpMapZ','pvStr','frDat','bsDat','dcDat','vlDat','ct')
end

cd(sdir)

end