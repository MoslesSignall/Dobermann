%% 读取所有 Code 5 译码后的 .bin 文件
clear;
clc;
close all;

binDir = '每一帧的MSG1译码';
files = dir(fullfile(binDir, 'frame_*.bin'));

if isempty(files)
    error('目录中没有找到逐帧 .bin 文件：%s', binDir);
end

% 提取帧号，按帧号从小到大排列
frameIds = arrayfun(@(f) sscanf(f.name, 'frame_%d.bin'), files);
[frameIds, order] = sort(frameIds);
files = files(order);

% 每个字节存储一个比特，因此文件字节数就是比特数
bitCounts = [files.bytes].';
code5Bits = nan(numel(files), max(bitCounts));

for row = 1:numel(files)
    filePath = fullfile(binDir, files(row).name);
    [fid, msg] = fopen(filePath, 'rb');
    if fid < 0
        error('无法打开 %s：%s', filePath, msg);
    end

    bits = fread(fid, Inf, '*uint8').';
    fclose(fid);

    code5Bits(row, 1:numel(bits)) = bits;
end
bits=7;
a=zeros(1,2^bits);
b=zeros(2^bits,2^bits);
begin1=132;
begin2=152;
lab1=num2str(begin1)+"~"+num2str(begin1+bits-1);
lab2=num2str(begin2)+"~"+num2str(begin2+bits-1);

for i=1:1009
    cache1=0;
    cache2=0;
    for j=0:bits-1
        cache1=cache1+code5Bits(i,j+1+begin1)*(2^j);
        cache2=cache2+code5Bits(i,j+1+begin2)*(2^j);
    end
    b(cache1+1,cache2+1)=b(cache1+1,cache2+1)+1;
    a(cache1+1)=a(cache1+1)+1;
end
figure();
bar(0:(2^bits-1),a);

figure;
imagesc(b);
axis image;

% 1. 获取当前的 colormap 并加上白色（放在第一位）
cmap = turbo(256);
cmap(1, :) = [1 1 1];  % 把 colormap 的第一行颜色改成白色 [R G B]
colormap(cmap);

% 2. 关键：设置颜色范围（clim/caxis），让 0 正好落在白色那一层
max_val = max(b(:));
clim([0, max_val]);    % R2022a 之后用 clim，以前版本用 caxis([0, max_val])
colorbar;

n = size(b,1);
ticks = 1:16:n;
tickLabels = ticks - 1;
set(gca, 'XTick', ticks, 'XTickLabel', tickLabels);
set(gca, 'YTick', ticks, 'YTickLabel', tickLabels);
xlabel(lab2); % cache2
ylabel(lab1); % cache1
set(gca, 'Color', 'w');
set(gca, 'YDir', 'normal');