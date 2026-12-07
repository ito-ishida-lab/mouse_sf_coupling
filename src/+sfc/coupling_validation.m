function varargout = coupling_validation(action,varargin)
% Isolated primitives for local coupling validation. No implicit paths/I/O.
switch action
    case 'fit', varargout{1}=fit_line(varargin{:});
    case 'predict', m=varargin{1}; varargout{1}=m.beta(1)+m.beta(2)*varargin{2};
    case 'profiles'
        x=varargin{1}; y=varargin{2};
        assert(isequal(size(x),size(y)) && isreal(x) && isreal(y));
        varargout{1}=struct('source',profile_columns(x',y'), ...
            'target',profile_columns(x,y));
    case 'score', varargout{1}=score(varargin{:});
    case 'partitions', varargout{1}=partitions(varargin{:});
    case 'mean', varargout{1}=mean(varargin{1}(:,:,varargin{2}),3,'omitnan');
    case 'map'
        im=nan(varargin{3}); im(varargin{2})=varargin{1}; varargout{1}=rot90(im,-1);
    case 'hash', varargout{1}=file_hash(varargin{1});
    otherwise, error('Unknown validation action: %s',action);
end
end

function m=fit_line(x,y)
assert(isequal(size(x),size(y)) && isreal(x) && isreal(y));
valid=isfinite(x)&isfinite(y); x=x(valid); y=y(valid);
assert(numel(x)>2,'Too few finite pairs');
mx=mean(x); my=mean(y); dx=x-mx;
den=sum(dx.^2); assert(den>0,'Constant predictor');
b=sum(dx.*(y-my))/den;
m=struct('beta',[my-b*mx;b],'n',numel(x),'training_mean',my);
end

function out=profile_columns(x,y)
% Columns are profiles. Rank only matched finite pairs; retain all counts.
nProfile=size(x,2);
names={'rho','pearson','adjusted_r2','slope','n'};
for k=1:numel(names), out.(names{k})=nan(nProfile,1); end
for first=1:128:nProfile
    ix=first:min(first+127,nProfile); a=x(:,ix); b=y(:,ix);
    ok=isfinite(a)&isfinite(b); a(~ok)=NaN; b(~ok)=NaN;
    n=sum(ok,1); da=a-mean(a,1,'omitnan'); db=b-mean(b,1,'omitnan');
    xx=sum(da.^2,1,'omitnan'); yy=sum(db.^2,1,'omitnan');
    cross=sum(da.*db,1,'omitnan');
    pearson=cross./sqrt(xx.*yy);
    ra=tiedrank(a); rb=tiedrank(b);
    ra=ra-mean(ra,1,'omitnan'); rb=rb-mean(rb,1,'omitnan');
    rho=sum(ra.*rb,1,'omitnan')./sqrt(sum(ra.^2,1,'omitnan').*sum(rb.^2,1,'omitnan'));
    adj=1-(1-pearson.^2).*(n-1)./(n-2);
    invalid=n<3 | xx==0 | yy==0;
    adj(invalid)=NaN; pearson(n<2)=NaN; rho(n<2)=NaN;
    slope=cross./xx; slope(n<2 | xx==0)=NaN;
    out.rho(ix)=rho; out.pearson(ix)=pearson;
    out.adjusted_r2(ix)=adj; out.slope(ix)=slope; out.n(ix)=n;
end
end

function s=score(y,p,train_map,train_scalar)
assert(isequal(size(y),size(p),size(train_map)) && isreal(y) && isreal(p));
ok=isfinite(y)&isfinite(p)&isfinite(train_map)&isfinite(train_scalar);
y=y(ok); p=p(ok); t=train_map(ok);
s=struct('n',numel(y),'r2',NaN,'rmse',NaN,'pearson',NaN, ...
    'sse',NaN,'sst',NaN,'constant_sse',NaN,'train_map_sse',NaN, ...
    'constant_r2',NaN,'train_map_r2',NaN);
if isempty(y), return; end
s.sse=sum((y-p).^2); s.sst=sum((y-mean(y)).^2);
s.constant_sse=sum((y-train_scalar).^2); s.train_map_sse=sum((y-t).^2);
s.rmse=sqrt(s.sse/s.n);
if s.sst>0
    s.r2=1-s.sse/s.sst;
    s.constant_r2=1-s.constant_sse/s.sst;
    s.train_map_r2=1-s.train_map_sse/s.sst;
end
if numel(y)>1 && any(p~=p(1)) && s.sst>0, s.pearson=corr(y(:),p(:)); end
end

function sets=partitions(n,k,seed)
assert(mod(n,2)==0 && k<=nchoosek(n,n/2)/2);
state=rng; cleanup=onCleanup(@()rng(state)); %#ok<NASGU>
rng(seed,'twister'); sets=false(0,n);
while size(sets,1)<k
    row=false(1,n); row(randperm(n,n/2))=true;
    if ~row(1), row=~row; end % canonicalize complementary partitions
    if ~ismember(row,sets,'rows'), sets(end+1,:)=row; end %#ok<AGROW>
end
end

function hash=file_hash(path)
fid=fopen(path,'rb'); assert(fid~=-1,'Cannot hash %s',path);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid)
    bytes=fread(fid,8*1024*1024,'*uint8'); md.update(typecast(bytes,'int8'));
end
hash=upper(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
