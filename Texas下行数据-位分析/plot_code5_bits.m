function [fig, filteredFig, matchedFrames, xorFig, rateFig, matchFig, xorMatchFig, xorRateFig] = ...
        plot_code5_bits(frameIds, bitColumns, binDir, condition, plotIds)
%PLOT_CODE5_BITS 直接读取 Code 5 的逐帧 .bin，打开交互式比特图。
%   plot_code5_bits                       % 所有 1009 帧、位索引 104:219
%   plot_code5_bits([0 1 8], 0:255)        % 指定帧与位索引
%   plot_code5_bits([0 8], "all")          % 指定帧的所有位
%   plot_code5_bits(0:1008, "all", binDir) % 指定 .bin 目录
%   plot_code5_bits(0:1008, "all", @(bit) bit(49)==1 && bit(64)==0)
%   plot_code5_bits(0:1008, "all", binDir, @(bit) bit(21)==0 || bit(22)==0)
%   plot_code5_bits(0:1008, 104:219, [], @(bit) bit(107)==0, [1 2 7])
%   第五个参数是要画的图号列表。省略时使用下方的默认列表。
%   第四个参数显式传 [] 时，跳过图 2。第三个参数为 [] 时使用默认 .bin 目录。
%   condition 读取整帧的位，与图中选了哪些列无关。越界位返回 NaN。
%   图 3–5 使用第一幅图所选的帧和位，重复帧号只统计一次。
%   图 3 仅比较帧号连续的帧，图 4 和图 5 忽略缺失的位。
%   图 6 比较图 3 各列的异或值，统计翻转状态相同的有效帧对数。
%   图 7 统计图 3 各列中 0（未翻转）和 1（翻转）的次数和比例。
%   帧号、位索引都从 0 开始。一个字节存放一个 0 或 1。
%   将鼠标移到格子上，图上方显示帧号、位索引和比特值。
    clc;
    close all

    if nargin < 1
        frameIds = 0:1008;
    end
    if nargin < 2
        bitColumns = 0:2047;
    end
    if nargin < 4
        condition = @(bit) bit(107)==0;
    end
    if nargin < 5
        plotIds = [1 2 3 4 5 6 7]; % 直接运行时要画的图，例如 [1 2 7]。
    end
    if nargin == 3 && isa(binDir, 'function_handle')
        condition = binDir;
        binDir = [];
    end
    if nargin < 3 || isempty(binDir)
        binDir = fullfile(fileparts(mfilename('fullpath')), '每一帧的MSG1译码');
    end
    if ~isempty(condition) && ~isa(condition, 'function_handle')
        error('筛选条件应为函数句柄，例如 @(bit) bit(49)==1 && bit(64)==0。');
    end
    if ~isempty(plotIds)
        validateattributes(plotIds, {'numeric'}, {'vector', 'integer', '>=', 1, '<=', 7});
    end
    draw = ismember(1:7, plotIds);
    validateattributes(frameIds, {'numeric'}, ...
        {'vector', 'nonempty', 'integer', 'nonnegative', 'finite'});
    frameIds = double(frameIds(:).');
    allColumns = isequal(bitColumns, "all") || isequal(bitColumns, 'all');
    if ~allColumns
        validateattributes(bitColumns, {'numeric'}, ...
            {'vector', 'nonempty', 'integer', 'nonnegative', 'finite'});
        bitColumns = bitColumns(:).';
    end

    frameBits = cell(numel(frameIds), 1);
    for row = 1:numel(frameIds)
        path = fullfile(binDir, sprintf('frame_%04d.bin', frameIds(row)));
        frameBits{row} = readBits(path);
    end
    maxBits = max(cellfun(@numel, frameBits));
    if allColumns
        if maxBits == 0
            error('所选帧的 .bin 均为空，没有可绘制的位。');
        end
        bitColumns = 0:maxBits-1;
    end

    % 2 表示该帧缺少这一位，显示为白色。
    values = repmat(uint8(2), numel(frameIds), numel(bitColumns));
    for row = 1:numel(frameIds)
        bits = frameBits{row};
        inside = bitColumns < numel(bits);
        values(row, inside) = bits(bitColumns(inside) + 1);
    end

    [fig, filteredFig, xorFig, rateFig, matchFig, xorMatchFig, xorRateFig] = deal([]);
    matchedFrames = [];
    if ~isempty(condition)
        matches = false(size(frameIds));
        for row = 1:numel(frameIds)
            bits = frameBits{row};
            result = condition(@(indices) readSelectedBits(bits, indices));
            if ~islogical(result) || ~isscalar(result)
                error('筛选条件必须为每帧返回一个 true 或 false。');
            end
            matches(row) = result;
        end
        matchedFrames = frameIds(matches);
    end

    if draw(1)
        fig = drawBitFigure(values, frameIds, bitColumns, "图 1 | Code 5 译码后比特");
    end
    if draw(2) && ~isempty(condition)
        heading = sprintf('图 2 | Code 5 筛选结果（%d / %d 帧）', ...
            numel(matchedFrames), numel(frameIds));
        filteredFig = drawBitFigure(values(matches, :), matchedFrames, bitColumns, heading);
    end

    if any(draw(3:7))
        [statFrames, statRows] = unique(frameIds, 'stable');
        statValues = values(statRows, :);
    end
    if any(draw([3 6 7]))
        [hasPrevious, previousRow] = ismember(statFrames - 1, statFrames);
        later = statValues(hasPrevious, :);
        earlier = statValues(previousRow(hasPrevious), :);
        differences = bitxor(earlier, later);
        differences(earlier == 2 | later == 2) = 2;
    end
    if draw(3)
        laterFrames = statFrames(hasPrevious);
        pairLabels = string(laterFrames - 1) + " → " + string(laterFrames);
        xorFig = drawBitFigure(differences, pairLabels, bitColumns, ...
            "图 3 | 相邻帧逐位异或", "帧对（前 → 后）", "所选帧中没有连续帧对");
    end
    if draw(4)
        rateFig = drawRates(statValues, bitColumns, ...
            "图 4 | 各位的 0／1 出现率", ["0", "1"], "帧");
    end
    if draw(5)
        matchFig = drawMatches(statValues, bitColumns, ...
            "图 5 | 位对取值相同的帧数（零时延）", "帧");
    end
    if draw(6)
        xorMatchFig = drawMatches(differences, bitColumns, ...
            "图 6 | 位对翻转状态相同的帧对数（零时延）", "帧对");
    end
    if draw(7)
        xorRateFig = drawRates(differences, bitColumns, ...
            "图 7 | 异或后各位的 0／1 出现率", ["0（未翻转）", "1（翻转）"], "帧对");
    end
end

function selected = readSelectedBits(bits, indices)
    validateattributes(indices, {'numeric'}, {'integer', 'nonnegative', 'finite'});
    selected = nan(size(indices));
    inside = indices < numel(bits);
    selected(inside) = bits(indices(inside) + 1);
end

function fig = drawBitFigure(values, frameIds, bitColumns, heading, rowLabel, emptyMessage)
    if nargin < 5
        rowLabel = "帧号";
        emptyMessage = "没有帧满足筛选条件";
    end
    heading = string(heading);
    fig = figure('Name', heading, 'NumberTitle', 'off', ...
        'Color', 'w', 'ToolBar', 'figure', 'WindowStyle', 'normal');
    ax = axes('Parent', fig);
    if isempty(frameIds)
        text(ax, 0.5, 0.5, emptyMessage, ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        axis(ax, 'off');
        title(ax, heading);
        return
    end
    imagesc(ax, values, [-0.5 2.5]);
    colormap(ax, [141, 91, 86;44, 63, 80; 255 255 255] / 255);
    legendBar = colorbar(ax);
    legendBar.Ticks = [0 1 2];
    legendBar.TickLabels = {'0', '1', '无比特'};
    xlim(ax, [0.5 numel(bitColumns) + 0.5]);
    ylim(ax, [0.5 numel(frameIds) + 0.5]);
    xlabel(ax, '信息位索引（从 0 开始）');
    ylabel(ax, rowLabel);
    status = title(ax, [heading; " "]);

    refreshTicks = @(~, ~) labelVisibleCells(ax, frameIds, bitColumns);
    labelVisibleCells(ax, frameIds, bitColumns);
    xListener = addlistener(ax, 'XLim', 'PostSet', refreshTicks);
    yListener = addlistener(ax, 'YLim', 'PostSet', refreshTicks);
    setappdata(ax, 'Code5LimitListeners', [xListener yListener]);

    cursor = datacursormode(fig);
    cursor.UpdateFcn = @(~, event) bitTip(event.Position, frameIds, bitColumns, values);
    fig.WindowButtonMotionFcn = @(~, ~) updateHover(ax, status, heading, ...
        frameIds, bitColumns, values);
end

function fig = drawRates(values, bitColumns, heading, labels, sampleUnit)
    fig = figure('Name', heading, 'NumberTitle', 'off', 'WindowStyle', 'normal');
    ax = axes('Parent', fig);
    if size(values, 1) == 0
        text(ax, 0.5, 0.5, '所选帧中没有连续帧对', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        axis(ax, 'off');
        title(ax, heading);
        return
    end
    counts = [sum(values == 0, 1).', sum(values == 1, 1).'];
    validCounts = sum(counts, 2);
    rates = 100 * counts ./ validCounts;
    if numel(bitColumns) == 1
        rates(2, :) = NaN; % 保持两组堆叠系列，第二行在坐标范围外。
    end
    bars = bar(ax, 1:size(rates, 1), rates, 1, 'stacked', 'EdgeColor', 'none');
    bars(1).FaceColor = [141 91 86] / 255;
    bars(2).FaceColor = [44 63 80] / 255;
    legend(ax, bars, cellstr(labels), 'Location', 'eastoutside');
    xlim(ax, [0.5 numel(bitColumns) + 0.5]);
    ylim(ax, [0 100]);
    xlabel(ax, '信息位索引（从 0 开始）');
    ylabel(ax, '出现率 (%)');
    status = title(ax, [heading; " "]);
    labelColumns(ax, bitColumns);
    listener = addlistener(ax, 'XLim', 'PostSet', @(~, ~) labelColumns(ax, bitColumns));
    setappdata(ax, 'Code5LimitListeners', listener);
    fig.WindowButtonMotionFcn = @(~, ~) statHover(ax, status, heading, ...
        @(column, ~) rateText(column, bitColumns, counts, validCounts, labels, sampleUnit));
end

function fig = drawMatches(values, bitColumns, heading, sampleUnit)
    fig = figure('Name', heading, 'NumberTitle', 'off', 'WindowStyle', 'normal');
    ax = axes('Parent', fig);
    if size(values, 1) == 0
        text(ax, 0.5, 0.5, '所选帧中没有连续帧对', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        axis(ax, 'off');
        title(ax, heading);
        return
    end
    n = numel(bitColumns);
    zerosAt = single(values == 0);
    onesAt = single(values == 1);
    % 分批做矩阵乘法，避免为全宽选择同时创建多个全尺寸浮点矩阵。
    equalCounts = zeros(n, n, 'uint32');
    for first = 1:256:n
        columns = first:min(first + 255, n);
        equalCounts(:, columns) = uint32(zerosAt.' * zerosAt(:, columns) + ...
                                        onesAt.' * onesAt(:, columns));
    end

    imagesc(ax, equalCounts, [0 size(values, 1)]);
    scale = colorbar(ax);
    scale.Label.String = "相同" + sampleUnit + "数";
    axis(ax, 'square');
    xlim(ax, [0.5 n + 0.5]);
    ylim(ax, [0.5 n + 0.5]);
    xlabel(ax, '信息位索引（从 0 开始）');
    ylabel(ax, '信息位索引（从 0 开始）');
    status = title(ax, [heading; " "]);
    labelVisibleCells(ax, bitColumns, bitColumns);
    refreshTicks = @(~, ~) labelVisibleCells(ax, bitColumns, bitColumns);
    xListener = addlistener(ax, 'XLim', 'PostSet', refreshTicks);
    yListener = addlistener(ax, 'YLim', 'PostSet', refreshTicks);
    setappdata(ax, 'Code5LimitListeners', [xListener yListener]);
    fig.WindowButtonMotionFcn = @(~, ~) statHover(ax, status, heading, ...
        @(column, row) matchText(column, row, bitColumns, values, equalCounts, sampleUnit));
end

function labelColumns(ax, bitColumns)
    ticks = visibleTicks(ax.XLim, numel(bitColumns), 12);
    xticks(ax, ticks);
    xticklabels(ax, string(bitColumns(ticks)));
end

function statHover(ax, status, heading, describe)
    point = ax.CurrentPoint(1, 1:2);
    message = " ";
    if point(1) >= ax.XLim(1) && point(1) < ax.XLim(2) && ...
            point(2) >= ax.YLim(1) && point(2) < ax.YLim(2)
        message = describe(round(point(1)), round(point(2)));
    end
    lines = [heading; string(message)];
    if ~isequal(string(status.String(:)), lines)
        status.String = lines;
    end
end

function message = rateText(column, bitColumns, counts, validCounts, labels, sampleUnit)
    if column < 1 || column > numel(bitColumns)
        message = " ";
        return
    end
    valid = validCounts(column);
    if valid == 0
        message = sprintf('位 %d    无有效%s', bitColumns(column), sampleUnit);
    else
        message = sprintf('位 %d    %s：%d/%d (%.2f%%)    %s：%d/%d (%.2f%%)', ...
            bitColumns(column), labels(1), counts(column, 1), valid, 100 * counts(column, 1) / valid, ...
            labels(2), counts(column, 2), valid, 100 * counts(column, 2) / valid);
    end
end

function message = matchText(column, row, bitColumns, values, equalCounts, sampleUnit)
    n = numel(bitColumns);
    if column < 1 || column > n || row < 1 || row > n
        message = " ";
        return
    end
    valid = nnz(values(:, column) < 2 & values(:, row) < 2);
    same = equalCounts(row, column);
    if valid == 0
        message = sprintf('位 %d 与位 %d    无共同有效%s', ...
            bitColumns(row), bitColumns(column), sampleUnit);
    else
        message = sprintf('位 %d 与位 %d    相同 %d/%d %s (%.2f%%)', ...
            bitColumns(row), bitColumns(column), same, valid, sampleUnit, ...
            100 * double(same) / valid);
    end
end

function bits = readBits(path)
    [fid, message] = fopen(path, 'rb');
    if fid < 0
        error('无法打开 %s（%s）', path, message);
    end
    cleanup = onCleanup(@() fclose(fid));
    bits = fread(fid, Inf, '*uint8').';
    if any(bits > 1)
        error('%s 含有 0 或 1 之外的字节。', path);
    end
end

function labelVisibleCells(ax, frameIds, bitColumns)
    x = visibleTicks(ax.XLim, numel(bitColumns), 12);
    y = visibleTicks(ax.YLim, numel(frameIds), 16);
    xticks(ax, x);
    yticks(ax, y);
    xticklabels(ax, string(bitColumns(x)));
    yticklabels(ax, string(frameIds(y)));
end

function ticks = visibleTicks(limits, count, maxTicks)
    first = max(1, ceil(limits(1)));
    last = min(count, floor(limits(2)));
    ticks = round(linspace(first, last, max(0, min(maxTicks, last-first+1))));
end

function updateHover(ax, status, heading, frameIds, bitColumns, values)
    position = ax.CurrentPoint(1, 1:2);
    x = position(1);
    y = position(2);
    xLimits = ax.XLim;
    yLimits = ax.YLim;
    message = " ";
    if x >= xLimits(1) && x <= xLimits(2) && ...
            y >= yLimits(1) && y <= yLimits(2) && ...
            x >= 0.5 && x < numel(bitColumns) + 0.5 && ...
            y >= 0.5 && y < numel(frameIds) + 0.5
        tip = bitTip(position, frameIds, bitColumns, values);
        message = "横坐标（" + tip(2) + "）    纵坐标（" + tip(1) + "）    " + tip(3);
    end
    lines = [heading; message];
    if ~isequal(string(status.String(:)), lines)
        status.String = lines;
    end
end

function tip = bitTip(position, frameIds, bitColumns, values)
    column = max(1, min(numel(bitColumns), round(position(1))));
    row = max(1, min(numel(frameIds), round(position(2))));
    value = string(values(row, column));
    if values(row, column) == 2
        value = "无比特";
    end
    tip = ["帧 " + frameIds(row); "位 " + bitColumns(column); "值 " + value];
end
