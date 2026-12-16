function [corrected, motion] = dce_motion_correct(dce, voxelSize, tumour, nBaseline, varargin)
%DCE_MOTION_CORRECT  Correct patient motion in a DCE-MRI series (groupwise, rigid, elastix).
%
%   [corrected, motion] = dce_motion_correct(dce, voxelSize, tumour, nBaseline)
%   [corrected, motion] = dce_motion_correct(..., 'BoxSize', [160 90], 'Threads', 4)
%
%   dce        DCE series, [rows cols slices frames], frames in time order.
%   voxelSize  [x y z] voxel size in mm: x = between columns, y = between rows,
%              z = between slices.
%   tumour     tumour outline, [rows cols slices], 0/1, on the same grid as the DCE.
%   nBaseline  number of frames before the contrast arrives.
%
%   All frames are registered together (no reference frame), with one rigid movement
%   (shift and rotation) per frame. The movement is measured in a box around the tumour,
%   using only tissue that takes up little contrast: the tumour (plus 10 voxels in-plane
%   and 1 slice) and strongly enhancing tissue (more than 100 % above baseline) are left
%   out, so contrast uptake is not mistaken for movement. Frames rotate about the tumour
%   centre, so the shift of a frame is the movement of the tumour. The movement found
%   in the box is then applied to the whole series.
%
%   corrected  motion-corrected series, single, same size as dce.
%   motion     table, one row per frame:
%                Shift_mm                          distance of the tumour from its average position
%                ShiftX_mm, ShiftY_mm, ShiftZ_mm   the same along columns, rows and slices
%                RotX_deg, RotY_deg, RotZ_deg      rotation about the tumour centre
%
%   Options
%     'BoxSize'     [across, head-foot] size of the box in mm, centred on the tumour
%                   (default [160 90]; cut at the image edge)
%     'Threads'     number of CPU threads for elastix (default: elastix decides)
%     'ElastixDir'  folder with elastix and transformix (default: env ELASTIX_DIR, else PATH)
%     'KeepFiles'   keep the elastix files and print their folder (default false)

p = inputParser;
p.addParameter('BoxSize', [160 90]);
p.addParameter('Threads', []);
p.addParameter('ElastixDir', getenv('ELASTIX_DIR'));
p.addParameter('KeepFiles', false);
p.parse(varargin{:}); o = p.Results;

assert(ndims(dce) == 4, 'dce must be [rows cols slices frames].');
[nr, nc, ns, nf] = size(dce);
sp = double(voxelSize(:))';
tumour = logical(tumour);
assert(numel(sp) == 3, 'voxelSize must be [x y z] in mm.');
assert(isequal(size(tumour), [nr nc ns]) && any(tumour(:)), 'tumour must be a 0/1 outline the size of one frame.');
assert(nBaseline >= 1 && nBaseline <= nf - 2, 'nBaseline must be between 1 and the number of frames - 2.');
ext = ''; if ispc, ext = '.exe'; end
elastix = fullfile(o.ElastixDir, ['elastix' ext]);
transformix = fullfile(o.ElastixDir, ['transformix' ext]);
paramFile = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'parameters', 'dce_groupwise_rigid.txt');
work = tempname; mkdir(work);

% Box around the tumour centre
[r, c, s] = ind2sub([nr nc ns], find(tumour));
cen = [mean(r) mean(c) mean(s)];                          % tumour centre [row col slice]
c0 = round(cen);
h = round(o.BoxSize(1) / 2 ./ sp([2 1]));                 % half box in rows and columns
hz = round(o.BoxSize(2) / 2 / sp(3));                     % half box in slices
rr = max(1, c0(1) - h(1)):min(nr, c0(1) + h(1) - 1);
cc = max(1, c0(2) - h(2)):min(nc, c0(2) + h(2) - 1);
ss = max(1, c0(3) - hz):min(ns, c0(3) + hz);

% Which voxels may measure the movement
A = single(dce(rr, cc, ss, :));
M = vote_mask(A, nBaseline, tumour(rr, cc, ss));
if mean(M(:)) < 0.10
    warning('Only %.0f%% of the box can be used to measure the movement. Check the outline and nBaseline.', ...
        100 * mean(M(:)));
end

% elastix on the box: the box keeps its position in mm, so the result applies to the whole series
org = ([cc(1) rr(1) ss(1)] - 1) .* sp;                   % box origin in mm (whole series starts at 0)
cor = [cen(2) - cc(1), cen(1) - rr(1), cen(3) - ss(1)];  % tumour centre as a 0-based [x y z] box index
write_mhd(fullfile(work, 'box.mhd'), A, sp, org);
write_mhd(fullfile(work, 'mask.mhd'), uint8(repmat(M, 1, 1, 1, nf)), sp, org);
clear A
write_text(fullfile(work, 'param.txt'), [fileread(paramFile) sprintf('\n(CenterOfRotation %.3f %.3f %.3f)\n', cor)]);
cmd = sprintf('"%s" -f "%s" -m "%s" -fMask "%s" -p "%s" -out "%s"', elastix, fullfile(work, 'box.mhd'), ...
    fullfile(work, 'box.mhd'), fullfile(work, 'mask.mhd'), fullfile(work, 'param.txt'), work);
if ~isempty(o.Threads), cmd = sprintf('%s -threads %d', cmd, o.Threads); end
run(cmd, work);

% Movement per frame: [rx ry rz (radians) tx ty tz (mm)]
tp = fileread(fullfile(work, 'TransformParameters.0.txt'));
t = regexp(tp, '\(TransformParameters ([^\)]+)\)', 'tokens', 'once');
T = reshape(sscanf(t{1}, '%f'), 6, [])';
motion = table((1:nf)', vecnorm(T(:, 4:6), 2, 2), T(:, 4), T(:, 5), T(:, 6), ...
    rad2deg(T(:, 1)), rad2deg(T(:, 2)), rad2deg(T(:, 3)), 'VariableNames', ...
    {'Frame', 'Shift_mm', 'ShiftX_mm', 'ShiftY_mm', 'ShiftZ_mm', 'RotX_deg', 'RotY_deg', 'RotZ_deg'});

% Apply to the whole series (same mm positions; only the image size and origin change)
tp = regexprep(tp, '\(Size [^\)]+\)', sprintf('(Size %d %d %d %d)', nc, nr, ns, nf));
tp = regexprep(tp, '\(Index [^\)]+\)', '(Index 0 0 0 0)');
tp = regexprep(tp, '\(Origin [^\)]+\)', '(Origin 0 0 0 0)');
write_text(fullfile(work, 'transform_whole.txt'), tp);
write_mhd(fullfile(work, 'dce.mhd'), single(dce), sp, [0 0 0]);
run(sprintf('"%s" -in "%s" -tp "%s" -out "%s"', transformix, fullfile(work, 'dce.mhd'), ...
    fullfile(work, 'transform_whole.txt'), work), work);
corrected = read_mhd(fullfile(work, 'result.mhd'));

if o.KeepFiles, fprintf('elastix files kept in %s\n', work); else, rmdir(work, 's'); end
end


function M = vote_mask(A, nb, tum)
% Tissue (no air) that does not enhance strongly, outside the tumour and its margin.
As = A;
for f = 1:size(A, 4), As(:, :, :, f) = imgaussfilt3(A(:, :, :, f), [1 1 0.3]); end
S0s = mean(As(:, :, :, 1:nb), 4);
E = mean(As(:, :, :, nb + 2:end), 4) ./ max(S0s, eps) - 1;   % enhancement after the contrast arrives
S0 = mean(A(:, :, :, 1:nb), 4);
tissue = S0 > 0.15 * prctile(S0(:), 99.5);
strong = imdilate(E > 1.0, ones(5, 5, 1));
M = tissue & ~strong & ~imdilate(tum, ones(21, 21, 3));
end

function run(cmd, work)
if ispc, cmd = ['call ' cmd]; end      % Windows: stops cmd.exe from removing the first and last quote
[st, msg] = system(cmd);               % output is captured in msg, not printed
if st ~= 0, error('elastix failed (%d). Files kept in %s\n%s', st, work, msg); end
end

function write_mhd(f, X, sp, org)
% 4D MetaImage, x (columns) fastest
types = struct('single', 'MET_FLOAT', 'uint8', 'MET_UCHAR');
[d, n] = fileparts(f);
fid = fopen(fullfile(d, [n '.raw']), 'w'); fwrite(fid, permute(X, [2 1 3 4]), class(X)); fclose(fid);
sz = size(X, 1:4);
fid = fopen(f, 'w');
fprintf(fid, 'ObjectType = Image\nNDims = 4\nBinaryData = True\nBinaryDataByteOrderMSB = False\nCompressedData = False\n');
fprintf(fid, 'TransformMatrix = 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1\nOffset = %.6f %.6f %.6f 0\nCenterOfRotation = 0 0 0 0\n', org);
fprintf(fid, 'ElementSpacing = %.6f %.6f %.6f 1\nDimSize = %d %d %d %d\nElementType = %s\nElementDataFile = %s\n', ...
    sp, sz([2 1 3 4]), types.(class(X)), [n '.raw']);
fclose(fid);
end

function X = read_mhd(f)
% 4D float MetaImage (transformix result) back to [rows cols slices frames]
h = fileread(f);
dim = regexp(h, 'DimSize = ([\d ]+)', 'tokens', 'once'); sz = sscanf(dim{1}, '%d')';
raw = regexp(h, 'ElementDataFile = (\S+)', 'tokens', 'once');
fid = fopen(fullfile(fileparts(f), raw{1}), 'r'); X = fread(fid, prod(sz), 'single=>single'); fclose(fid);
X = permute(reshape(X, sz), [2 1 3 4]);
end

function write_text(f, txt)
fid = fopen(f, 'w'); fwrite(fid, txt); fclose(fid);
end
