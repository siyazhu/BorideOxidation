%% Fixed-composition boride control phase maps
% This is a control calculation for the variable-composition boride model.
% For each initial x, only one boride phase is included:
%     M1_x M2_(1-x) B2
% Its energy is still evaluated from the RK + ideal configurational entropy
% model at that same x, but the boride composition cannot change during
% oxidation. The only optimization variables are therefore phase amounts.

clear; clc;

% Run both systems by default. Edit these blocks for a finer or wider scan.
systems = struct([]);

systems(1).tag = "movb";
systems(1).M1 = "Mo";
systems(1).M2 = "V";
systems(1).borideLabel = "MoVB2";
systems(1).yColumn = "y_Mo_metal_site";
systems(1).phaseTable = "movb_phase_table.csv";
systems(1).boridePoints = "movb_boride_energy_points.csv";
systems(1).rkCoefficients = "movb_boride_rk_coefficients.csv";
systems(1).flexibleSummary = "movb_muO_x_phase_map_summary.csv";
systems(1).TValue = 700;
systems(1).xValues = 0:0.01:1;
systems(1).muOValues = -8.80:0.005:-8;

systems(2).tag = "hfzrb";
systems(2).M1 = "Hf";
systems(2).M2 = "Zr";
systems(2).borideLabel = "HfZrB2";
systems(2).yColumn = "y_Hf_metal_site";
systems(2).phaseTable = "hfzrb_phase_table.csv";
systems(2).boridePoints = "hfzrb_boride_energy_points.csv";
systems(2).rkCoefficients = "hfzrb_boride_rk_coefficients.csv";
systems(2).flexibleSummary = "hfzrb_muO_x_phase_map_summary.csv";
systems(2).TValue = 700;
systems(2).xValues = 0:0.01:1;
systems(2).muOValues = -9.0:0.005:-8.5;

activeThreshold = 1e-9;
oxidationThreshold = 1e-8;
regionLabelMode = "id";
regionLabelFontSize = 16;
boundaryLineWidth = 1.5;
makePlots = true;
writeWideCsv = false;
requireLinprogForGrid = true;

thisFile = mfilename('fullpath');
projectRoot = fileparts(fileparts(thisFile));

for iSystem = 1:numel(systems)
    runOneFixedBorideSystem(systems(iSystem), projectRoot, activeThreshold, ...
        oxidationThreshold, regionLabelMode, regionLabelFontSize, ...
        boundaryLineWidth, makePlots, writeWideCsv, requireLinprogForGrid);
end

fprintf("Fixed-composition boride control scans finished.\n");

%% Local functions
function runOneFixedBorideSystem(sys, projectRoot, activeThreshold, oxidationThreshold, ...
    regionLabelMode, regionLabelFontSize, boundaryLineWidth, makePlots, ...
    writeWideCsv, requireLinprogForGrid)

    kB = 8.617333262145e-5; % eV/K

    M1 = sys.M1;
    M2 = sys.M2;
    M1Name = char(M1);
    M2Name = char(M2);
    yColumnName = char(sys.yColumn);
    TValue = sys.TValue;
    xValues = sys.xValues;
    muOValues = sys.muOValues;

    phaseTableFile = fullfile(projectRoot, "tables", sys.phaseTable);
    boridePointsFile = fullfile(projectRoot, "tables", sys.boridePoints);
    rkCoefficientsFile = fullfile(projectRoot, "tables", sys.rkCoefficients);

    outputPrefix = fullfile(projectRoot, "tables", sys.tag + "_fixed_boride_muO_x_phase_map");
    plotOutputDir = fullfile(projectRoot, "figures", sys.tag + "_fixed_boride_muO_x_phase_map");

    phaseTbl = readtable(phaseTableFile);
    borideTbl = readtable(boridePointsFile);
    rkTbl = readtable(rkCoefficientsFile);

    requiredPhaseColumns = [M1, M2, "B", "O", "energy_eV_per_atom"];
    for col = requiredPhaseColumns
        if ~ismember(col, string(phaseTbl.Properties.VariableNames))
            error("Missing required column '%s' in %s.", col, phaseTableFile);
        end
    end
    if ~ismember(sys.yColumn, string(borideTbl.Properties.VariableNames))
        error("Missing required column '%s' in %s.", sys.yColumn, boridePointsFile);
    end

    fixedPhaseIds = string(phaseTbl.phase_id);
    fixedKind = repmat("fixed", height(phaseTbl), 1);
    fixedM1 = toNumericVector(phaseTbl.(M1Name));
    fixedM2 = toNumericVector(phaseTbl.(M2Name));
    fixedB = toNumericVector(phaseTbl.B);
    fixedO = toNumericVector(phaseTbl.O);
    fixedAtoms = fixedM1 + fixedM2 + fixedB + fixedO;
    fixedEnergyFormula = toNumericVector(phaseTbl.energy_eV_per_atom) .* fixedAtoms;

    borideYData = toNumericVector(borideTbl.(yColumnName));
    borideEnergyFormula = toNumericVector(borideTbl.energy_eV_per_formula);
    hM2B2 = borideEnergyFormula(abs(borideYData - 0) < 1e-12);
    hM1B2 = borideEnergyFormula(abs(borideYData - 1) < 1e-12);
    if isempty(hM2B2) || isempty(hM1B2)
        error("Boride points must contain y=0 and y=1 endpoints.");
    end
    hM2B2 = hM2B2(1);
    hM1B2 = hM1B2(1);
    rkCoeffs = toNumericVector(rkTbl.value_eV_per_formula);

    useLinprog = exist("linprog", "file") == 2;
    if requireLinprogForGrid && ~useLinprog
        error("linprog was not found. Install Optimization Toolbox or set requireLinprogForGrid=false.");
    end
    if useLinprog
        try
            lpOptions = optimoptions("linprog", "Display", "none", "Algorithm", "dual-simplex");
        catch
            try
                lpOptions = optimoptions("linprog", "Display", "none");
            catch
                lpOptions = optimset("Display", "off");
            end
        end
    else
        lpOptions = [];
        fprintf("linprog not found; using built-in vertex enumeration fallback.\n");
    end

    nMu = numel(muOValues);
    nX = numel(xValues);
    nStates = nMu * nX;
    nFixed = height(phaseTbl);
    nPhases = nFixed + 1;

    wideFractions = zeros(nStates, nPhases);
    omegaValues = nan(nStates, 1);
    absorbedOValues = nan(nStates, 1);
    borideAmountValues = nan(nStates, 1);
    borideFractionValues = nan(nStates, 1);
    borideYValues = nan(nStates, 1);
    exactLabels = strings(nStates, 1);
    familyLabels = strings(nStates, 1);

    fprintf("Solving fixed-boride %s grid: %d points (%d x values x %d muO) at T=%g K...\n", ...
        sys.tag, nStates, nX, nMu, TValue);

    for iX = 1:nX
        x = xValues(iX);
        if x < -1e-12 || x > 1 + 1e-12
            error("xValues must be between 0 and 1.");
        end

        borideH0 = rkEnergy(x, hM2B2, hM1B2, rkCoeffs);
        borideG = borideH0 + kB * TValue * idealMixingShape(x);

        boridePhaseId = sprintf("%s_fixed_x=%.4f", sys.borideLabel, x);
        phaseIds = [fixedPhaseIds; string(boridePhaseId)];
        phaseKinds = [fixedKind; "boride"];
        phaseY = [nan(nFixed, 1); x];
        phaseM1 = [fixedM1; x];
        phaseM2 = [fixedM2; 1 - x];
        phaseB = [fixedB; 2];
        phaseO = [fixedO; 0];

        Aeq = [phaseM1.'; phaseM2.'; phaseB.'];
        beq = [x; 1 - x; 2];

        for iMu = 1:nMu
            muO = muOValues(iMu);
            row = gridRow(iX, iMu, nMu);

            fixedGrand = fixedEnergyFormula - fixedO .* muO;
            grand = [fixedGrand; borideG];

            [amounts, omega, exitflag] = solveGrandLp(Aeq, beq, grand, useLinprog, lpOptions);
            if exitflag <= 0
                warning("No feasible solution for %s at x=%g, T=%g K, muO=%g eV/O.", sys.tag, x, TValue, muO);
                amounts = nan(nPhases, 1);
                omega = nan;
            end

            totalAmount = sumNoNan(amounts);
            fractions = amounts ./ totalAmount;
            fractions(abs(fractions) < activeThreshold) = 0;
            wideFractions(row, :) = fractions(:).';

            omegaValues(row) = omega;
            absorbedOValues(row) = sumNoNan(amounts .* phaseO);
            borideAmountValues(row) = sumNoNan(amounts(end));
            borideFractionValues(row) = fractions(end);
            if borideAmountValues(row) > activeThreshold
                borideYValues(row) = x;
            end

            [exactLabels(row), familyLabels(row)] = buildAssemblageLabels( ...
                phaseIds, phaseKinds, fractions, activeThreshold, sys.borideLabel);
        end

        if mod(iX, max(1, round(nX / 10))) == 0 || iX == nX
            fprintf("  %s finished %d / %d x values\n", sys.tag, iX, nX);
        end
    end

    stateMu = repmat(muOValues(:), nX, 1);
    stateX = repelem(xValues(:), nMu, 1);
    stateT = repmat(TValue, nStates, 1);

    summaryTbl = table( ...
        stateX, stateT, stateMu, omegaValues, absorbedOValues, ...
        borideAmountValues, borideFractionValues, borideYValues, ...
        exactLabels, familyLabels, ...
        'VariableNames', cellstr(["x_" + M1, "T_K", "muO_eV_per_O", ...
        "Omega_eV_per_initial_formula", "absorbed_O_atoms", ...
        "boride_amount_formula_units", "boride_phase_fraction", ...
        "fixed_boride_y_" + M1, "assemblage_exact", "assemblage_family"]));

    [regionIds, regionLabels] = assignRegionIds(familyLabels);
    regionIdGrid = reshape(regionIds, [nMu, nX]).';
    regionCounts = zeros(numel(regionLabels), 1);
    for i = 1:numel(regionLabels)
        regionCounts(i) = sum(regionIds == i);
    end
    regionLegendTbl = table((1:numel(regionLabels)).', regionLabels, regionCounts, ...
        'VariableNames', {'region_id', 'assemblage_family', 'grid_point_count'});

    phaseIdsForWide = [fixedPhaseIds; string(sys.borideLabel + "_fixed_to_initial_x")];
    phaseVarNames = matlab.lang.makeValidName(cellstr(phaseIdsForWide));
    phaseVarNames = matlab.lang.makeUniqueStrings(phaseVarNames);
    wideTbl = [summaryTbl(:, 1:3), array2table(wideFractions, 'VariableNames', phaseVarNames)];

    summaryFile = outputPrefix + "_summary.csv";
    regionLegendFile = outputPrefix + "_region_legend.csv";
    wideFile = outputPrefix + "_phase_fractions_wide.csv";
    matFile = outputPrefix + "_results.mat";
    onsetFile = outputPrefix + "_oxidation_onset.csv";
    comparisonFile = outputPrefix + "_onset_vs_flexible.csv";

    writetable(summaryTbl, summaryFile);
    writetable(regionLegendTbl, regionLegendFile);
    if writeWideCsv
        writetable(wideTbl, wideFile);
    end

    onsetTbl = computeOxidationOnset(summaryTbl, "x_" + M1, oxidationThreshold);
    writetable(onsetTbl, onsetFile);

    flexibleSummaryFile = fullfile(projectRoot, "tables", sys.flexibleSummary);
    comparisonTbl = table();
    if exist(flexibleSummaryFile, 'file')
        flexibleTbl = readtable(flexibleSummaryFile);
        flexibleOnsetTbl = computeOxidationOnset(flexibleTbl, "x_" + M1, oxidationThreshold);
        comparisonTbl = compareCommonOnsets(onsetTbl, flexibleOnsetTbl, "x_" + M1);
        if ~isempty(comparisonTbl)
            writetable(comparisonTbl, comparisonFile);
        else
            warning("No common x values found between fixed-boride and flexible-boride onset tables for %s.", sys.tag);
        end
    end

    save(matFile, "summaryTbl", "regionLegendTbl", "wideTbl", "comparisonTbl", ...
        "regionIdGrid", "regionLabels", "muOValues", "xValues", "TValue", ...
        "M1", "M2", "sys");

    if makePlots
        if ~exist(plotOutputDir, 'dir')
            mkdir(plotOutputDir);
        end

        plotRegionMap(muOValues, xValues, regionIdGrid, regionLabels, TValue, ...
            M1, M2, plotOutputDir, regionLabelMode, regionLabelFontSize, ...
            boundaryLineWidth, true);

        if ~isempty(comparisonTbl)
            plotOnsetComparison(comparisonTbl, "x_" + M1, M1, M2, TValue, plotOutputDir);
        end
    end

    fprintf("Done with %s fixed-boride scan. Wrote:\n", sys.tag);
    fprintf("  %s\n", summaryFile);
    fprintf("  %s\n", regionLegendFile);
    fprintf("  %s\n", onsetFile);
    if exist(flexibleSummaryFile, 'file')
        fprintf("  %s\n", comparisonFile);
    end
    if makePlots
        fprintf("  figures in %s\n", plotOutputDir);
    end
end

function row = gridRow(iX, iMu, nMu)
    row = (iX - 1) * nMu + iMu;
end

function h = rkEnergy(y, hM2B2, hM1B2, coeffs)
    z = 2 .* y - 1;
    poly = zeros(size(y));
    zPower = ones(size(y));
    for k = 1:numel(coeffs)
        poly = poly + coeffs(k) .* zPower;
        zPower = zPower .* z;
    end
    h = (1 - y) .* hM2B2 + y .* hM1B2 + y .* (1 - y) .* poly;
end

function s = idealMixingShape(y)
    s = zeros(size(y));
    mask = y > 0 & y < 1;
    s(mask) = y(mask) .* log(y(mask)) + (1 - y(mask)) .* log(1 - y(mask));
end

function [amounts, objective, exitflag] = solveGrandLp(Aeq, beq, grand, useLinprog, lpOptions)
    n = numel(grand);
    if useLinprog
        lb = zeros(n, 1);
        try
            [amounts, objective, exitflag] = linprog(grand, [], [], Aeq, beq, lb, [], lpOptions);
        catch
            [amounts, objective, exitflag] = linprog(grand, [], [], Aeq, beq, lb, []);
        end
        if exitflag > 0
            amounts(abs(amounts) < 1e-10) = 0;
        end
        return
    end
    [amounts, objective, exitflag] = solveByVertexEnumeration(Aeq, beq, grand);
end

function value = sumNoNan(x)
    x = x(~isnan(x));
    if isempty(x)
        value = 0;
    else
        value = sum(x);
    end
end

function [exactLabel, familyLabel] = buildAssemblageLabels(phaseIds, phaseKinds, fractions, threshold, borideLabel)
    activeMask = fractions > threshold;
    activeIds = phaseIds(activeMask);
    activeKinds = phaseKinds(activeMask);

    if isempty(activeIds)
        exactLabel = "no feasible assemblage";
        familyLabel = "no feasible assemblage";
        return
    end

    exactParts = strings(numel(activeIds), 1);
    familyParts = strings(0, 1);
    nActiveBoride = sum(activeKinds == "boride");

    for i = 1:numel(activeIds)
        if activeKinds(i) == "boride"
            exactParts(i) = activeIds(i);
        else
            exactParts(i) = shortPhaseLabel(activeIds(i));
            familyParts(end + 1, 1) = shortPhaseLabel(activeIds(i)); %#ok<AGROW>
        end
    end

    if nActiveBoride > 0
        familyParts(end + 1, 1) = borideLabel;
    end

    exactLabel = strjoin(exactParts.', " + ");
    familyLabel = strjoin(familyParts.', " + ");
end

function label = shortPhaseLabel(phaseId)
    pieces = split(string(phaseId), "_");
    label = pieces(end);
end

function [ids, labels] = assignRegionIds(familyLabels)
    ids = zeros(numel(familyLabels), 1);
    labels = strings(0, 1);
    for i = 1:numel(familyLabels)
        idx = find(labels == familyLabels(i), 1);
        if isempty(idx)
            labels(end + 1, 1) = familyLabels(i); %#ok<AGROW>
            idx = numel(labels);
        end
        ids(i) = idx;
    end
end

function onsetTbl = computeOxidationOnset(summaryTbl, xColumn, oxidationThreshold)
    xColumnName = char(xColumn);
    xAll = toNumericVector(summaryTbl.(xColumnName));
    muAll = toNumericVector(summaryTbl.muO_eV_per_O);
    absorbedAll = toNumericVector(summaryTbl.absorbed_O_atoms);

    xValues = unique(xAll);
    onsetMu = nan(numel(xValues), 1);
    onsetAbsorbedO = nan(numel(xValues), 1);
    onsetAssemblage = strings(numel(xValues), 1);

    for i = 1:numel(xValues)
        mask = abs(xAll - xValues(i)) < 1e-12;
        [muSorted, order] = sort(muAll(mask));
        absorbedSorted = absorbedAll(mask);
        absorbedSorted = absorbedSorted(order);
        assemblage = string(summaryTbl.assemblage_family(mask));
        assemblage = assemblage(order);

        idx = find(absorbedSorted > oxidationThreshold, 1, 'first');
        if ~isempty(idx)
            onsetMu(i) = muSorted(idx);
            onsetAbsorbedO(i) = absorbedSorted(idx);
            onsetAssemblage(i) = assemblage(idx);
        else
            onsetAssemblage(i) = "not reached in scan";
        end
    end

    onsetTbl = table(xValues, onsetMu, onsetAbsorbedO, onsetAssemblage, ...
        'VariableNames', {xColumnName, 'onset_muO_eV_per_O', ...
        'absorbed_O_atoms_at_onset', 'assemblage_at_onset'});
end

function comparisonTbl = compareCommonOnsets(fixedOnsetTbl, flexibleOnsetTbl, xColumn)
    xColumnName = char(xColumn);
    xFixed = toNumericVector(fixedOnsetTbl.(xColumnName));
    xFlexible = toNumericVector(flexibleOnsetTbl.(xColumnName));
    fixedOnset = toNumericVector(fixedOnsetTbl.onset_muO_eV_per_O);
    flexibleOnset = toNumericVector(flexibleOnsetTbl.onset_muO_eV_per_O);

    xCommon = [];
    fixedCommon = [];
    flexibleCommon = [];
    tolerance = 1e-8;

    for i = 1:numel(xFixed)
        if isempty(xFlexible)
            continue
        end
        [distance, idx] = min(abs(xFlexible - xFixed(i)));
        if distance <= tolerance
            xCommon(end + 1, 1) = xFixed(i); %#ok<AGROW>
            fixedCommon(end + 1, 1) = fixedOnset(i); %#ok<AGROW>
            flexibleCommon(end + 1, 1) = flexibleOnset(idx); %#ok<AGROW>
        end
    end

    shift = fixedCommon - flexibleCommon;
    comparisonTbl = table(xCommon, fixedCommon, flexibleCommon, shift, ...
        'VariableNames', {xColumnName, 'fixed_onset_muO_eV_per_O', ...
        'flexible_onset_muO_eV_per_O', 'shift_fixed_minus_flexible_eV'});
end

function plotRegionMap(muOValues, xValues, regionIdGrid, regionLabels, TValue, M1, M2, plotOutputDir, regionLabelMode, regionLabelFontSize, boundaryLineWidth, closeFigure)
    nRegions = numel(regionLabels);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 1100, 760]);
    ax = axes(fig);
    hold(ax, 'on');
    set(ax, 'Color', 'w');
    xEdges = gridEdges(muOValues);
    yEdges = gridEdges(xValues);

    for r = 1:size(regionIdGrid, 1)
        for c = 1:(size(regionIdGrid, 2) - 1)
            if regionIdGrid(r, c) ~= regionIdGrid(r, c + 1)
                xb = xEdges(c + 1);
                plot(ax, [xb xb], [yEdges(r) yEdges(r + 1)], 'k-', 'LineWidth', boundaryLineWidth);
            end
        end
    end

    for r = 1:(size(regionIdGrid, 1) - 1)
        for c = 1:size(regionIdGrid, 2)
            if regionIdGrid(r, c) ~= regionIdGrid(r + 1, c)
                yb = yEdges(r + 1);
                plot(ax, [xEdges(c) xEdges(c + 1)], [yb yb], 'k-', 'LineWidth', boundaryLineWidth);
            end
        end
    end

    plot(ax, [min(muOValues) max(muOValues) max(muOValues) min(muOValues) min(muOValues)], ...
        [min(xValues) min(xValues) max(xValues) max(xValues) min(xValues)], ...
        'k-', 'LineWidth', boundaryLineWidth);
    xlabel(ax, '\mu_O (eV per O atom)', 'FontSize', 14);
    ylabel(ax, sprintf('initial x_{%s}', char(M1)), 'FontSize', 14);
    title(ax, sprintf('%s-%s-B fixed-boride assemblage boundaries, T=%g K', char(M1), char(M2), TValue), ...
        'Interpreter', 'tex', 'FontSize', 15);
    set(ax, 'FontSize', 13);
    xlim(ax, [min(muOValues), max(muOValues)]);
    ylim(ax, [min(xValues), max(xValues)]);
    grid(ax, 'off');
    box(ax, 'on');

    for id = 1:nRegions
        mask = regionIdGrid == id;
        if ~any(mask(:))
            continue
        end
        [rr, cc] = find(mask);
        r = max(1, min(numel(xValues), round(median(rr))));
        c = max(1, min(numel(muOValues), round(median(cc))));
        if regionLabelMode == "full"
            txt = sprintf('%d: %s', id, char(regionLabels(id)));
        else
            txt = sprintf('%d', id);
        end
        text(ax, muOValues(c), xValues(r), txt, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', regionLabelFontSize, 'FontWeight', 'bold', ...
            'Color', 'k', 'BackgroundColor', [1 1 1], 'Margin', 2, ...
            'Interpreter', 'none');
    end
    hold(ax, 'off');

    saveas(fig, fullfile(plotOutputDir, 'assemblage_region_map.png'));
    savefig(fig, fullfile(plotOutputDir, 'assemblage_region_map.fig'));
    if closeFigure
        close(fig);
    end
end

function plotOnsetComparison(comparisonTbl, xColumn, M1, M2, TValue, plotOutputDir)
    xColumnName = char(xColumn);
    x = toNumericVector(comparisonTbl.(xColumnName));
    fixedOnset = toNumericVector(comparisonTbl.fixed_onset_muO_eV_per_O);
    flexibleOnset = toNumericVector(comparisonTbl.flexible_onset_muO_eV_per_O);

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 900, 600]);
    ax = axes(fig);
    hold(ax, 'on');
    plot(ax, x, flexibleOnset, 'k-', 'LineWidth', 2.0, 'DisplayName', 'variable boride composition');
    plot(ax, x, fixedOnset, 'r--', 'LineWidth', 2.0, 'DisplayName', 'fixed boride composition');
    hold(ax, 'off');
    xlabel(ax, sprintf('initial x_{%s}', char(M1)), 'FontSize', 13);
    ylabel(ax, 'oxidation onset \mu_O (eV per O atom)', 'FontSize', 13);
    title(ax, sprintf('%s-%s-B oxidation onset comparison, T=%g K', char(M1), char(M2), TValue), ...
        'Interpreter', 'tex', 'FontSize', 14);
    set(ax, 'FontSize', 12);
    grid(ax, 'on');
    box(ax, 'on');
    legend(ax, 'Location', 'best');
    saveas(fig, fullfile(plotOutputDir, 'oxidation_onset_comparison.png'));
    savefig(fig, fullfile(plotOutputDir, 'oxidation_onset_comparison.fig'));
    close(fig);
end

function edges = gridEdges(values)
    values = values(:).';
    if numel(values) == 1
        edges = [values(1) - 0.5, values(1) + 0.5];
        return
    end
    mids = 0.5 .* (values(1:end-1) + values(2:end));
    edges = [values(1) - 0.5 * (values(2) - values(1)), mids, values(end) + 0.5 * (values(end) - values(end-1))];
end

function x = toNumericVector(value)
    if isnumeric(value)
        x = double(value(:));
        return
    end
    if iscell(value)
        x = zeros(numel(value), 1);
        for i = 1:numel(value)
            item = value{i};
            if isnumeric(item)
                x(i) = double(item);
            else
                x(i) = str2double(strrep(char(item), '"', ''));
            end
        end
        return
    end
    if isstring(value)
        x = str2double(erase(value(:), '"'));
        return
    end
    if ischar(value)
        x = str2double(strrep(cellstr(value), '"', ''));
        x = x(:);
        return
    end
    error("Unsupported numeric column type: %s", class(value));
end

function [bestAmounts, bestObjective, exitflag] = solveByVertexEnumeration(Aeq, beq, grand)
    n = numel(grand);
    bestObjective = inf;
    bestAmounts = zeros(n, 1);
    tol = 1e-8;

    for k = 1:3
        combos = nchoosek(1:n, k);
        for i = 1:size(combos, 1)
            idx = combos(i, :);
            Ak = Aeq(:, idx);
            if rank(Ak, tol) < k
                continue
            end
            candidate = Ak \ beq;
            if any(candidate < -tol)
                continue
            end
            if norm(Ak * candidate - beq, inf) > 1e-7
                continue
            end
            candidate(candidate < 0) = 0;
            objective = grand(idx).' * candidate;
            if objective < bestObjective
                bestObjective = objective;
                bestAmounts = zeros(n, 1);
                bestAmounts(idx) = candidate;
            end
        end
    end

    if isfinite(bestObjective)
        exitflag = 1;
    else
        exitflag = -1;
        bestObjective = nan;
        bestAmounts(:) = nan;
    end
end
