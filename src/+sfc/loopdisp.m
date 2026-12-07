function loopdisp(cellstr, c, t0)
% print the progress and estimate time for a loop
% put it at the end of the loop
% INPUT
% cellstr: cell array of strings, each string is the name of current loop
% -if cellstr is a number, generate a cell array of the same length
% c: current loop index
% t0 = tic; put it before the loop

if iscell(cellstr)
    n = length(cellstr);
elseif isnumeric(cellstr)
    n = cellstr;
    cellstr = cell(1, n);
    for i = 1:n
        cellstr{i} = ['loop' num2str(i)];
    end
end

if nargin < 2
    c = 1;
end

if nargin < 1
    cellstr = {'loopdisp'};
end

% estimate time
t1 = toc(t0);
t2 = t1 / c * (n - c);
t3 = t1 / c;

% smartly choose unit based on time per iteration
if t3 >= 3600 || t2 >= 3600
    t1 = t1 / 3600;
    t2 = t2 / 3600;
    t3 = t3 / 3600;
    unit = 'hrs';
    
elseif t3 >= 90 || t2 >= 90
    t1 = t1 / 60;
    t2 = t2 / 60;
    t3 = t3 / 60;
    unit = 'min';
    
else
    unit = 'sec';
end

fprintf('=== finished %s (%d/%d) [%.1f<%.1f, %.1f%s/it] === \n', cellstr{c}, c, n, t1, t2, t3, unit);

end
