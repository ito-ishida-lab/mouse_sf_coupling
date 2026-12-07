function cbH = cb(cm,ops,args)
% plot a colorbar
%
% --- Syntax
% cbH = plt.cb(cm,*ops,*args)
% cm, colormap of the color bar
% ops, a struct with options (optional)
% args, name-value paired arguments (optional)
%
% --- Example ---
% cbH = plt.cb(turbo(256),'ori','h','ticks',0:2:10);
%
% --- Revision History ---
% May, 2023, written by R.Li
% Aug, 2025, updated by R.Li
% Oct, 2025, updated by R.Li

arguments
    cm (:,3) {mustBeColor}
    ops struct = struct()
    args.ticks = [0,1] % ticks on the color bar
    args.ori {mustBeMember(args.ori, {'h', 'v'})} = 'v' % orientation of the color bar
    args.title = '' % title of the color bar
    args.clim = [] % limits of the color bar
    args.tag = 'cb';
end

ops = applyOps(ops,args);

if strcmpi(ops.ori,'h')
    ori = 'southoutside';
    hf = figure('Position',[100,100,300,200]);
    hf.Units = 'normalized';
    hf.NumberTitle = 'off';
    hf.Name = args.tag;
    hf.Tag = args.tag;
end

if strcmpi(ops.ori,'v')
    ori = 'eastoutside';
    hf = figure('Position',[100,100,200,400]);
    hf.Units = 'normalized';
    hf.NumberTitle = 'off';
    hf.Name = ops.tag;
    hf.Tag = ops.tag;
end


set(gca,'Visible',false)
cb2 = colorbar(ori);
clim(gca,[ops.ticks(1), ops.ticks(end)]);

if ~isempty(ops.clim)
    cb2.Limits = ops.clim;
end

cb2.Ticks = ops.ticks;
cb2.FontSize = 14;
colormap(cm);
axis off;

if strcmpi(ori,'southoutside')
    hf.Position(4) = 0.1000;
    hf.Position(3) = 0.1800;
    cb2.Position = [0.15 0.41 0.7 0.2];
end

if strcmpi(ori,'eastoutside')
    cb2.Position = [0.53 0.15 0.12 0.7];
    hf.Position(3) = 0.1000;
    hf.Position(4) = 0.3000;
end

cb2.Box = "off";
cb2.TickDirection = 'out';
cb2.TickLength = 0.015;

if ~isempty(ops.title)
    cb2.Label.String = ops.title;
    cb2.Label.FontSize = 17;
    
end

if nargout > 0; cbH = cb2; end
end