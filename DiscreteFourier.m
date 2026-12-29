function [a,steps,r]=DiscreteFourier(mode,varargin)
%DISCRETEFOURIER  Finite sequences in the shared Math3 window. Symbolic Math Toolbox.
% [X,steps,r]=DiscreteFourier('dft','[1, j, 2, -j]',[0 1],'fs=80')
% [x,steps,r]=DiscreteFourier('idft',X,1,'1/80','j')
% [X,steps,r]=DiscreteFourier('dft','2*cos(4*pi*t)',1,'1/12','',6)
% [Y,steps,r]=DiscreteFourier('fft',[0 2 -1 4])
% [y,steps,r]=DiscreteFourier('ifft',Y)
% Arguments: samples/spectrum, zero-based indices, seconds or fs=Hz,
% optional answer, optional sample count (only for a formula in t).
% a is the whole row. r.commands reproduces the chosen calculation.
% dft/idft retain the selected sums in r.exact. fft/ifft are numerical
% and skip those sums. For both, r.numeric holds the numerical transform.
% For numerical data with N>12 a is numeric, r.exact stays symbolic.
% The first sample is at t=0. No causality or band limit is inferred.
a=[];steps={};r=[];
if nargin==0,Math3('FT',@DiscreteFourier);return;end
names={'DFT from samples','Inverse DFT from spectrum'};
if ischar(mode)||isstring(mode)
    switch lower(strtrim(char(mode)))
        case '@modes',a=names;return
        case '@form',a=formDF(varargin{1});return
        case '@preview',a=solveDF(varargin{1},varargin{2},[],true);return
        case '@solve',a=solveDF(varargin{1},varargin{2});return
        case {'dft','dft from samples'},mode=1;
        case {'idft','inverse dft from spectrum'},mode=2;
        case {'fft','ifft'}
            mode=1+strcmpi(strtrim(char(mode)),'ifft');
            r=solveDF(mode,varargin,true);a=r.result;steps=r.working;return
        otherwise,error('DF:Mode','Choose dft, idft, fft or ifft.')
    end
end
r=solveDF(mode,varargin);a=r.result;steps=r.working;
end

function s=formDF(mode)
s.lecture='FT7';
s.canPreview=true;
s.hint='Index from 0. Preview checks grouping. Solve shows the result and MATLAB code.';
s.heights=[60 36 36 45];s.pairs=2;
if isequal(mode,1)
    options={'DFT by definition + FFT check','FFT - MATLAB fft(x)'};
    s.labels={'Samples x[n] or formula in t','Show k (optional)','T (s) or fs=Hz','Your X[k] (optional)','N only for a formula in t'};
    s.heights(5)=36;
    s.demo={'[3, 0, -2, 1]','','','',''};
    s.presets={'DFT - complex samples','Sampling - cosine','Sampling - time pieces'};
    s.examples={{'[1+j, 2, -j]','0,1','','',''},...
        {'cos(2*pi*3*t)','1','fs=24','','8'},...
        {sprintf('t+2, -1 <= t < 1\n3, 1 <= t < 2'),'0','1/2','','5'}};
    extra='For t enter T and N. Use t+2, -2 <= t < 1 or t+2 | -2 | 1 or 1, abs(t) <= 1. Gaps are zero.';
elseif isequal(mode,2)
    options={'IDFT by definition + IFFT check','IFFT - MATLAB ifft(X)'};
    s.labels={'Spectrum X[k] in raw FFT order','Show n (optional)','T (s) or fs=Hz','Your x[n] (optional)'};
    s.demo={'[6, 2+j, -2, 2-j]','','',''};
    s.presets={'Inverse DFT - exponentials','Inverse DFT - complex output'};
    s.examples={{'[2, exp(j*pi/3), exp(-j*pi/3)]','0,2','',''},...
        {'[0, 4*j, 0, 0]','1','1/80',''}};
    extra='Enter the DC bin first, then positive and wrapped negative frequencies. Use raw values, with no T factor.';
else
    error('DF:Mode','Choose mode 1 or 2.')
end
s.methodIndex=numel(s.labels)+1;
s.labels{end+1}='Method';s.heights(end+1)=32;
s.choices{s.methodIndex}=options;
s.demo{end+1}=options{1};
for b=1:numel(s.examples),s.examples{b}{end+1}=options{1};end
s.note=['Separate values with commas. Leave Show blank for the default or enter e.g. 0,1. ' ...
    'Spacing is optional for vectors. ' extra];
end

function r=solveDF(mode,v,fast,preview)
if nargin<4,preview=false;end
spec=formDF(mode);rev=mode==2;
if ~iscell(v)||isempty(v)||numel(v)>numel(spec.labels) || ...
        (nargin==3 && numel(v)>=spec.methodIndex)
    error('DF:Input','Enter a nonempty vector and optional fields in the displayed order.')
end
options=spec.choices{spec.methodIndex};
if nargin<3 || isempty(fast)
    fast=false;
    if numel(v)==spec.methodIndex
        method=v{end};v(end)=[];
        if ~isempty(method)
            if ~any(strcmp(method,options)),error('DF:Method','Choose a method from the list.');end
            fast=strcmp(method,options{2});
        end
    end
end
v(end+1:5)={''};
[T,clockInput]=readClock(v{3});description={};written={};
if ~isempty(v{5})
    if isempty(T),error('DF:Time','A time formula needs T in seconds or fs in Hz.');end
    N=readInteger(v{5});[u,description]=sampleDF(v{1},T,N);
else
    [u,written]=readVector(v{1},'Input');
    N=numel(u);
end
ix=readIndices(v{2},N,fast);
cand=[];if ~isempty(v{4}),[cand,proposal]=readVector(v{4},'Your answer');end
if ~isempty(cand)&&~ismember(numel(cand),[numel(ix) N])
    error('DF:Answer','Enter %d selected values in order or the entire row of %d values.',numel(ix),N)
end
isparam=~isempty(symvar(u));
if fast && isparam
    error('DF:Parameters','FFT and IFFT need numerical values. Choose the definition to keep symbolic parameters, or give them values.')
end
if isparam && N>32,error('DF:Symbolic','Use numeric entries above 32 samples for the complete FFT.');end
if rev
    src='X';dst='x';q='n';p='k';sgn=1;den=N;cmd='ifft';
    def='x[n]=\frac{1}{N}\sum_{k=0}^{N-1} X[k]e^{+j2\pi kn/N}';
    why='!Each bin adds its rotating component. Divide their sum by N to recover one time sample.';
else
    src='x';dst='X';q='k';p='n';sgn=-1;den=1;cmd='fft';
    def='X[k]=\sum_{n=0}^{N-1} x[n]e^{-j2\pi kn/N}';
    why='!Multiply by the opposite rotation. A matching component adds in phase. Sum without dividing by N.';
end
% Preview and Solve share the same validation, grouping and index mapping.
idText=strjoin(cellstr(string(ix)),', ');
readback=[{'#What MATLAB read',sprintf('N=%d,\\quad %s=%s',N,q,idText)} description];
if ~isempty(T)
    if ~isempty(clockInput),readback{end+1}=clockInput;end
    readback{end+1}=['T=' tex(T) '\ \mathrm{s},\quad f_s=' tex(1/T) '\ \mathrm{Hz},\quad t_0=0'];
end
readback=[readback valueRows(src,u,0:N-1,false,written)];
if ~isempty(cand)
    ids=ix;if numel(cand)==N,ids=0:N-1;end
    readback=[readback {'#Your proposed answer'} valueRows(dst,cand,ids,false,proposal)];
end
if preview
    r.preview=readback;r.input=u;r.status='Preview';r.answer={};r.commands={};
    r.working={};r.checks={};r.graphs={};r.plot=[];return
end
% The fast path does not construct symbolic roots or evaluate direct sums.
numeric=[];raw=[];
if ~isparam
    raw=double(u);
    if any(~isfinite(raw)),error('DF:Finite','Check the samples. They must be finite at every sample time.');end
    if rev,numeric=ifft(raw);else,numeric=fft(raw);end
    if any(~isfinite(numeric)),error('DF:Range','The FFT overflowed. Scale the input down.');end
end
fullExact=~fast && (N<=12 || isparam);
exact=[];out=numeric;
if ~fast
    if fullExact,rows=0:N-1;else,rows=ix;end
    [z,rotations]=directDF(u,rows,sgn,den);
    [~,loc]=ismember(ix,rows);
    exact=z(loc);roots=rotations(loc);
    if fullExact,out=z;end
end
if rev,x=out;X=u;else,x=u;X=out;end
r.input=u;r.indices=ix;r.exact=exact;r.result=out;r.numeric=numeric;r.T=T;r.N=N;
r.method=options{1+fast};
r.commands=commandsDF(u,raw,ix,rev,fast,fullExact,~isempty(v{5}));
r.preview=readback;
selected=exact;
if fast,selected=numeric(ix+1);end
shown=selected;
if N>32,shown=numeric(ix+1);end
if fast
    titleLine=['#MATLAB ' cmd '(' src ')  /  numerical result'];
else
    titleLine=['#' specName(rev) ' by definition'];
end
r.answer=[{titleLine} valueRows(dst,shown,ix,false)];
if ~fast && N>32,r.answer{end+1}='!Exact finite sums are in Working. Values here are rounded.';end
if numel(ix)<N
    r.answer{end+1}='!Working includes the complete row. Copy result transfers it in index order.';
end
r.reuse={'Spectrum X[k]',X;'Samples x[n]',x};
if isscalar(ix),r.reuse(end+1,:)={sprintf('%s[%d]',dst,ix),selected};end
if fast
    r.working={['#MATLAB ' upper(cmd)],['!' dst ' = ' cmd '(' src ')'],...
        sprintf('!The first value is %s[0]. MATLAB position = %s + 1. Choose the definition for exact steps.',dst,q)};
    if rev,r.working{end+1}='!ifft already divides by N. No additional division is needed.';end
else
    r.working={'#Definition',def,why,sprintf('N=%d,\\quad W_{%d}=e^{-j2\\pi/%d}',N,N,N),...
        sprintf('!Fix %s. Let %s run from 0 to %d. Reduce the product modulo %d. MATLAB position = index + 1.',q,p,N-1,N)};
    if rev,r.working{end+1}='!Use inverse powers of W for the positive sign.';end
    for h=1:numel(ix)
        m=ix(h);
        part=cell(1,4+min(N,32));part{1}=sprintf('#%s[%d]  /  MATLAB position %d',dst,m,m+1);
        if rev,fac=['\frac{1}{' num2str(N) '}'];signstr='+';else,fac='';signstr='-';end
        part{2}=[dst '[' num2str(m) ']=' fac '\sum_{' p '=0}^{' num2str(N-1) '}' src '[' p ']e^{' signstr 'j2\pi(' num2str(m) ')' p '/' num2str(N) '}'];
        if N<=32
            for b=1:N
                power=mod(m*(b-1),N);
                co=tex(u(b));rot=tex(roots{h}(b));
                part{b+2}=['a_{' num2str(b-1) '}=(' co ')e^{' signstr 'j2\pi(' num2str(power) ')/' num2str(N) '}=(' co ')\cdot(' rot ')'];
            end
        else
            part{3}='!The finite definition above uses the full input row. The symbolic sum is returned in r.exact.';
        end
        if N<=32
            part{end-1}=[dst '[' num2str(m) ']=' fac '\sum_{' p '=0}^{' num2str(N-1) '}a_{' p '}=' fac '\left(' tex(exact(h)*den) '\right)'];
            part{end}=[dst '[' num2str(m) ']=' tex(exact(h))];
        else
            part(end)=valueRows(dst,numeric(m+1),m,false);
        end
        r.working=[r.working part(~cellfun(@isempty,part))];
    end
end
rowName=['#Full row / ' cmd];
if fullExact,rowName='#Full row / definition';end
r.working=[r.working {rowName} valueRows(dst,out,0:N-1,true)];
if N>64,r.working=[r.working {'#Input row'} valueRows(src,u,0:N-1,true)];end
if numel(cand)>64,r.working=[r.working {'#Your proposed row'} valueRows(dst,cand,0:N-1,true)];end
if ~fullExact && ~fast,r.working{end+1}='!The full numerical row is rounded for display. Request any index for the exact sum.';end
r.checks={'#Independent check',sprintf('!%s(%s) uses the same convention. Compare position %s+1 with your result.',cmd,src,q)};
r.graphs={};r.plot=[];r.status='Exact definition';
if isparam
    r.checks{end+1}='!Symbolic parameters retained. Supply numbers for FFT, phase and graphs. No numerical check was made.';
else
    tol=512*eps(max(1,sum(abs(raw))))*max(1,log2(N));
    if fast
        if rev,back=fft(numeric);other='fft';else,back=ifft(numeric);other='ifft';end
        err=max(abs(back-raw));
        r.status=[upper(cmd) ' / round trip OK'];
        if ~isfinite(err) || err>tol,r.status='Round trip mismatch';end
        r.checks={'#Round trip',sprintf('!%s(%s(%s)) compared with %s. Largest difference %.3g, tolerance %.3g.',other,cmd,src,src,err,tol)};
    else
        err=max(abs(double(exact)-numeric(ix+1)));
        if isfinite(err) && err<=tol,r.status='Numerical agreement';else,r.status='Check mismatch';end
        r.checks=[r.checks valueRows(dst,numeric(ix+1),ix,true) ...
            {sprintf('!%s. Largest difference %.3g, tolerance %.3g. This checks the selected entries numerically.',r.status,err,tol)}];
    end
    xx=double(x);XX=double(X);
    if rev,xx=numeric;else,XX=numeric;end
    r.checks=[r.checks {'#DC, energy and symmetry','X[0]=\sum_n x[n],\quad \bar{x}=X[0]/N',...
        '\sum_n |x[n]|^2=\frac{1}{N}\sum_k |X[k]|^2',...
        sprintf('!DC residual %.3g. Energy %.8g in time and %.8g from the spectrum.',abs(sum(xx)-XX(1)),sum(abs(xx).^2),sum(abs(XX).^2)/N)}];
    if isreal(xx) || (rev && max(abs(imag(xx)))<=tol)
        r.checks{end+1}=sprintf('!Time samples are real to tolerance. Largest conjugate-pair difference %.3g. DC and any Nyquist bin are self-paired.',max(abs(XX-conj(XX([1 N:-1:2])))));
    else
        r.checks{end+1}='!Complex time samples. Do not infer the other half of the spectrum by conjugation.';
    end
    r.graphs={'Samples','DFT magnitude and DTFT','Phase (rad)'};
    r.plot=@(ax,page,scale)drawDF(ax,page,scale,xx,XX,T);
end
if ~isempty(cand)
    if numel(cand)==N,target=out;else,target=selected;end
    [verdict,detail]=compareDF(target,cand);
    r.checks=[{'#Your proposed answer',['!' verdict '. ' detail]} r.checks];
    if ~contains(r.status,'mismatch'),r.status=verdict;end
end
r.checks=[r.checks {'#Physical meaning','!A bin is a complex weight. Phase is undefined at zero. The inverse recovers the finite row, not a unique continuous waveform.'}];
if isempty(T)
    r.checks{end+1}='!Without sample spacing the frequency is 2*pi*k/N rad/sample. Enter T or fs to label the axes in physical units.';
else
    [timing,r.grid]=clockDF(T,N,ix,rev);
    r.working=[r.working timing];
    r.reuse(end+1,:)={'Bin step (Hz)',1/(N*T)};
    if ~rev
        if fast,r.grid.estimate=double(T)*selected;else,r.grid.estimate=T*exact;end
        if N<=32
            r.working=[r.working {'!Scaled rectangle sums at the selected bins, in signal units times seconds.'} ...
                valueRows('F_{\mathrm{est}}',r.grid.estimate,ix,true)];
        end
        r.reuse(end+1,:)={'T X (selected)',r.grid.estimate};
    end
    r.checks{end+1}='!Working gives the frequency grid. Sampling repeats the spectrum every fs. Distinct analog tones can agree at all sample times.';
end
end

function [z,rotations]=directDF(u,rows,sgn,den)
% One row of roots at a time, even for long records.
N=numel(u);z=sym(zeros(1,numel(rows)));
rotations=cell(1,numel(rows));I=sym(1i);piS=sym(pi);
for h=1:numel(rows)
    residues=mod(rows(h)*(0:N-1),N);
    theta=sgn*2*piS*sym(residues)/N;
    if N<=32
        rotations{h}=cos(theta)+I*sin(theta);
    else
        rotations{h}=exp(I*theta);
    end
    z(h)=sum(u.*rotations{h})/den;
    if N<=12,z(h)=simplify(z(h),'Steps',12);end
end
end

function lines=commandsDF(u,raw,ix,rev,fast,fullExact,sampled)
% Generate standalone MATLAB from parsed values, never from unparsed text.
% The calculator does not execute this display string.
if rev
    src='X';dst='x';cmd='ifft';sgn='+';fac='/N';p='k';q='n';
else
    src='x';dst='X';cmd='fft';sgn='-';fac='';p='n';q='k';
end
N=numel(u);
if fast
    lines={[src ' = ' mat2str(raw,17) ';'],[dst ' = ' cmd '(' src ')']};
else
    terms=arrayfun(@char,u,'UniformOutput',false);
    values=strrep(strjoin(terms,', '),'''','''''');
    lines={sprintf('%s = str2sym(''[%s]'');',src,values),...
        ['N = numel(' src '); ' p ' = 0:N-1;']};
    if fullExact
        which='0:N-1';target=dst;
    else
        which=mat2str(ix);target=[dst '_selected'];
    end
    lines{end+1}=[q ' = ' which ';'];
    lines{end+1}=['theta = 2*sym(pi)*mod(' p '.''*' q ',N)/N;'];
    if N<=32
        kernel=['(cos(theta) ' sgn ' 1i*sin(theta))'];
    else
        kernel=['exp(' sgn '1i*theta)'];
    end
    expr=[src ' * ' kernel fac];
    if N<=12,expr=['simplify(' expr ')'];end
    lines{end+1}=[target ' = ' expr];
    if ~isempty(raw)
        if fullExact,target=[dst '_check'];else,target=dst;end
        lines{end+1}=[target ' = ' cmd '(double(' src '))  % numerical check'];
    end
end
if ~isequal(ix,0:N-1) && (fast || fullExact)
    lines{end+1}=[dst '(' mat2str(ix) ' + 1)  % selected entries'];
end
if sampled,lines=[{'% x contains the samples at t = 0, T, ..., (N-1)*T.'} lines];end
end

function s=specName(rev)
if rev,s='Inverse DFT / time samples';else,s='DFT / complex bins';end
end

function [u,parts]=readVector(v,label)
% Keep the validated entries for display. str2sym can evaluate exp(j*pi/3)
% immediately, so the symbolic values alone cannot recover the input.
parts={};
if isa(v,'sym') || isnumeric(v)
    if ~isvector(v)||isempty(v),error('DF:Vector','%s needs a nonempty row or column.',label);end
    u=reshape(sym(v),1,[]);
else
    if ~(ischar(v)||(isstring(v)&&isscalar(v))),error('DF:Vector','Use a row of numbers or expressions.');end
    raw=strtrim(char(v));raw=strrep(strrep(raw,char(8722),'-'),char(960),'pi');
    raw=regexprep(raw,'^[xXfF]\s*(?:\[[kn]\]|\([kn]\))?\s*=\s*','');
    bracketed=startsWith(raw,'[')&&endsWith(raw,']');
    if bracketed,raw=strtrim(raw(2:end-1));end
    if isempty(raw)||contains(raw,{'[',']','='}),error('DF:Vector','%s needs one vector, e.g. [1, 2+j, -3].',label);end
    if contains(raw,{';',newline}) && contains(raw,',')
        error('DF:Vector','Use one row with commas or a column with one entry per line.')
    end
    raw=strrep(raw,sprintf('\r\n'),newline);
    if bracketed && ~contains(raw,{',',';',newline}) && ~isempty(regexp(raw,'\s','once'))
        parts=regexp(raw,'\s+','split');
        if any(ismember(parts,{'+','-','*','/','^'})) || ~isempty(regexp(raw,'\([^)]*\s','once'))
            error('DF:Syntax','Use commas between entries with spaces, e.g. [1 + j, 2]. For a single expression omit brackets.')
        end
    else
        parts=regexp(raw,'[,;\n]','split');
    end
    u=sym(zeros(1,numel(parts)));
    for b=1:numel(parts)
        [u(b),parts{b}]=scalarDF(parts{b},sprintf('%s entry %d',label,b-1));
    end
end
if ~isempty(regexp(char(u),'\<(Inf|NaN|undefined|infinity|zoo)\>','once')) || ...
        (isempty(symvar(u)) && any(~isfinite(double(u))))
    error('DF:Finite','%s has an undefined or nonfinite entry.',label)
end
end

function [a,s]=scalarDF(s,label)
s=strtrim(s);
s=regexprep(s,'\<e\s*\^\s*\(','exp(');
s=regexprep(s,'(?<=[0-9])([ij])\>','*$1');
s=regexprep(s,'\<[ij]\>','(1i)');
if isempty(s)||~isempty(regexp(s,'[^A-Za-z0-9.+*/()^ \t_-]','once'))||...
        ~isempty(regexp(s,'\d\s+\d','once'))
    error('DF:Syntax','%s needs a scalar expression. Use commas between values.',label)
end
calls=regexp(s,'([a-zA-Z]\w*)\s*\(','tokens');
for b=1:numel(calls)
    if ~ismember(calls{b}{1},{'exp','sin','cos','tan','sqrt','abs','conj','real','imag','log'})
        error('DF:Function','%s contains an unsupported function. Use exp, sqrt, sin or cos.',label)
    end
end
if ~isempty(regexp(s,'\<(Inf|NaN|infinity|undefined|true|false)\>','once'))
    error('DF:Finite','%s must be finite.',label)
end
try
    a=str2sym(s);
    if ~isscalar(a)||~isa(a,'sym'),error('DF:Shape','Expected a scalar.');end
catch
    error('DF:Syntax','Check %s. Use * for products and exp(j*pi/3) for a phasor.',label)
end
vars=arrayfun(@char,symvar(a),'UniformOutput',false);
if any(~ismember(vars,{'a','b','c','d','A','B','C','D','K','L','T','alpha','beta','phi','tau','w0'}))
    error('DF:Symbol','%s has an unknown symbol. Use A, a or phi for parameters. For a time signal enter T and N.',label)
end
end

function [T,readback]=readClock(v)
T=[];readback='';if isempty(v),return;end
rate=false;
if ischar(v)||isstring(v)
    v=strtrim(char(v));rate=~isempty(regexpi(v,'^f_?s\s*=','once'));
    v=regexprep(v,'^(?:[fF]_?[sS]|T_?s?)\s*=\s*','');
end
[a,parts]=readVector(v,'Sample spacing or rate');
if numel(a)~=1||~isempty(symvar(a))||~isreal(double(a))||double(a)<=0||~isfinite(1/double(a))
    error('DF:Clock','Use a positive numerical T in seconds or fs=100 in Hz.')
end
if rate,T=1/a;else,T=a;end
if ~isempty(parts) && ~isempty(regexp(parts{1},'[+*/^()-]','once'))
    [math,verified]=inputTex(parts{1},a);
    if ~verified
        readback='!Sample clock grouping could not be verified. Showing the calculated values.';
    elseif ~strcmp(math,tex(a))
        if rate,readback=['f_s=' math];else,readback=['T=' math];end
    end
end
end

function n=readInteger(v)
if ischar(v)||isstring(v),v=regexprep(char(v),'^\s*N\s*=\s*','');end
n=str2double(string(v));
if ~isscalar(n)||~isreal(n)||~isfinite(n)||n~=fix(n)||n<1||n>4096
    error('DF:Count','For a formula use an integer sample count N from 1 to 4096. Leave N blank for a vector.')
end
end

function ix=readIndices(v,N,fast)
if isempty(v)
    if fast
        if N<=32,ix=0:N-1;else,ix=0:7;end
    elseif N<=8
        ix=0:N-1;
    else
        ix=0:1;
    end
    return
end
if ischar(v)||isstring(v)
    s=regexprep(strtrim(char(v)),'^[nk]\s*=\s*','');
    if strcmpi(s,'all'),ix=0:N-1;
    else
        s=regexprep(s,'^\[(.*)\]$','$1');
        ix=str2double(regexp(strtrim(s),'\s*,\s*|\s+','split'));
    end
else
    ix=double(v);
end
if ~isvector(ix)||isempty(ix)||~isreal(ix)||any(~isfinite(ix)|ix<0|ix>=N|ix~=fix(ix))||numel(unique(ix))~=numel(ix)
    error('DF:Index','Use distinct integer indices from 0 to %d. MATLAB positions run from 1 to %d.',N-1,N)
end
if numel(ix)>32,error('DF:Index','Select up to 32 entries at a time. Working lists the whole row.');end
ix=reshape(ix,1,[]);
end

function [u,desc]=sampleDF(v,T,N)
if ~(ischar(v)||isstring(v))||~isempty(regexpi(char(v),'delta|dirac|δ|\[|\]','once'))
    error('DF:Samples','Enter an ordinary formula in t. Leave N blank for an existing sequence. Impulses have no point samples.')
end
[intervals,defs,bodies]=FourierTransform('@timeintervals',char(v));
u=sym(zeros(1,N));t=sym('t');times=(0:N-1)*T;used=false(1,N);
desc={'x[n]=f(nT),\quad 0\leq n<N'};
for h=1:numel(defs)
    d=defs(h);
    [formula,verified]=inputTex(bodies{h},d.f);
    if ~verified,desc{end+1}=sprintf('!Piece %d shows the simplified form. Original grouping could not be verified.',h);end %#ok<AGROW>
    desc{end+1}=['f(t)=' formula ',\quad ' intervals{h}]; %#ok<AGROW>
    if ~isempty(symvar([d.lo,d.hi])),error('DF:Bounds','Enter numeric time boundaries for point sampling.');end
    if d.other
        mask=~used;
    else
        if d.lc,left=isAlways(times>=d.lo);else,left=isAlways(times>d.lo);end
        if d.rc,right=isAlways(times<=d.hi);else,right=isAlways(times<d.hi);end
        mask=~used & left & right;
    end
    if any(mask)
        u(mask)=subs(d.f,t,times(mask));used(mask)=true;
    end
end
if ~all(used),desc{end+1}='!Unlisted times are zero.';end
if any(contains(char(u),{'NaN','Inf','undefined'})),error('DF:Samples','At least one sample is undefined. Check the boundaries and the formula.');end
end

function [status,detail]=compareDF(target,cand)
if isa(target,'sym')
    diff=simplify(target-cand);
    if all(isAlways(diff==0,'Unknown','false'))
        status='Correct';detail='Exact symbolic equality at every requested entry.';return
    end
    if ~isempty(symvar(diff))
        if any(isAlways(diff~=0,'Unknown','false'))
            status='Incorrect';detail='At least one entry is provably different.';
        else
            status='Inconclusive';detail='The answer may depend on the parameters. Check by substitution.';
        end
        return
    end
    delta=max(abs(double(diff)));
else
    if ~isempty(symvar(cand)),status='Inconclusive';detail='Use numerical values for a full FFT check.';return;end
    delta=max(abs(target-double(cand)));
end
if ~isfinite(delta)
    status='Inconclusive';detail='The difference cannot be evaluated.';
elseif delta<=1e-9*max(1,max(abs(double(cand))))
    status='Numerical agreement';detail=sprintf('Difference %.3g within tolerance. Equality was not proved.',delta);
elseif isa(target,'sym') && any(isAlways(diff~=0,'Unknown','false'))
    status='Incorrect';detail='An exact difference was established. Check signs and normalization.';
else
    status='Numerical mismatch';detail=sprintf('Largest numerical difference %.4g. Recheck rounding and scaling.',delta);
end
end

function [math,verified]=inputTex(source,value)
% Integer entries need no grouping check. Use their parsed value directly.
if ~isempty(regexp(source,'^[+-]?\d+$','once'))
    math=tex(value);verified=true;return
end
form=Math3InputTex(source,value);
verified=~isempty(form);
if verified,math=form{1};else,math=tex(value);end
end

function rows=valueRows(name,x,ids,pages,parts)
typed=nargin>=5 && ~isempty(parts);
rows={};line='';
if numel(x)>64 && ~pages
    rows={sprintf('!%d values. The first eight follow. Working lists the complete input and output.',numel(x))};
    x=x(1:8);ids=ids(1:8);
end
for n=1:numel(x)
    if pages && numel(x)>12 && mod(n-1,12)==0
        if ~isempty(line),rows{end+1}=line;line='';end %#ok<AGROW>
        rows{end+1}=sprintf('#%s entries %d to %d',name,ids(n),ids(min(n+11,end))); %#ok<AGROW>
    end
    if typed
        [val,verified]=inputTex(parts{n},x(n));eq='=';
        if ~verified
            if ~isempty(line),rows{end+1}=line;line='';end %#ok<AGROW>
            rows{end+1}=sprintf('!%s[%d] shows the simplified form. Original grouping could not be verified.',name,ids(n)); %#ok<AGROW>
        end
    elseif isa(x,'sym')
        val=tex(x(n));eq='=';
    else
        val=num2str(x(n),9);val=strrep(val,'i','j');eq='\approx ';
    end
    item=[name '[' num2str(ids(n)) ']' eq val];
    if ~isempty(line) && numel([line item])>48
        rows{end+1}=line;line=''; %#ok<AGROW>
    end
    if ~isempty(line),line=[line ',\quad '];end %#ok<AGROW>
    line=[line item]; %#ok<AGROW>
end
if ~isempty(line),rows{end+1}=line;end
end

function s=tex(a)
s=latex(a);
s=strrep(s,'\mathrm{1i}','j');s=strrep(s,'\mathrm{i}','j');
s=regexprep(s,'(?<![a-zA-Z\\])i(?![a-zA-Z])','j');
s=regexprep(s,'(?<![\d.])1\{\}j','j');
s=strrep(s,'{}j','j');
end

function [rows,g]=clockDF(T,N,ix,rev)
idx=0:N-1;idx(idx>N/2)=idx(idx>N/2)-N;
g.df=1/(N*T);g.dw=2*sym(pi)*g.df;g.fs=1/T;g.duration=N*T;
g.hz=idx*g.df;g.omega=idx*g.dw;
rows={'#Sampling and bin spacing',...
    ['T=' tex(T) '\ \mathrm{s},\quad f_s=1/T=' tex(g.fs) '\ \mathrm{Hz}'],...
    ['NT=' tex(N*T) '\ \mathrm{s},\quad t_{N-1}=' tex((N-1)*T) '\ \mathrm{s}'],...
    ['\Delta f=\frac{1}{NT}=' tex(g.df) '\ \mathrm{Hz}'],...
    ['\Delta\omega=2\pi\Delta f=' tex(g.dw) '\ \mathrm{rad/s}'],...
    '\Delta\omega T=2\pi/N',...
    '!Bins above N/2 wrap to k-N. For even N the Nyquist bin represents both signs.',...
    '#Physical coordinates'};
if rev
    rows=[rows valueRows('t',ix*T,ix,true) {'!Sample times in seconds. The spectrum starts with DC.'}];
else
    rows=[rows valueRows('f',g.hz(ix+1),ix,true) valueRows('\omega',g.omega(ix+1),ix,true) ...
        {'!Signed frequencies in Hz and angular frequencies in rad/s.'}];
end
rows=[rows {'#Continuous FT estimate',...
    'F(\omega_k)\approx T\sum_{n=0}^{N-1}x[n]e^{-j\omega_k nT}=T X[k]',...
    '!This is a rectangle sum starting at zero. It needs adequate sampling and negligible missing signal outside the record. The raw DFT has no T multiplier.',...
    '!Frequencies separated by fs give the same sampled rotation. A finite record alone cannot prove absence of aliasing.'}];
end

function drawDF(ax,page,scale,x,X,T)
N=numel(x);n=0:N-1;idx=n;idx(idx>N/2)=idx(idx>N/2)-N;
[bin,order]=sort(idx);X=X(order);
c=[.02 .39 .38];d=[.76 .26 .08];navy=[.09 .18 .27];
if isempty(T)
    dt=1;period=2*pi;time='Sample index n';freq='Angle (rad/sample)';
else
    dt=double(T);period=1/dt;time='Time (s)';freq='Signed frequency (Hz)';
end
pos=period*bin/N;
hold(ax,'on')
switch page
    case 1
        stem(ax,n*dt,real(x),'filled','Color',c,'LineWidth',1.25,'DisplayName','Real');
        if any(imag(x)~=0)
            stem(ax,n*dt,imag(x),'d','Color',d,'LineWidth',1.05,'DisplayName','Imaginary');
            legend(ax,'show','Location','best')
        end
        xlabel(ax,time);ylabel(ax,'Sample value');title(ax,'Time samples');
        xlim(ax,dt*[-.6 N-.4]);padDF(ax,[real(x) imag(x)])
    case 2
        L=max(1024,2^nextpow2(N*4));curve=abs(fftshift(fft(x,L)));
        plot(ax,(-L/2:L/2)*period/L,[curve curve(1)],'Color',c,'LineWidth',1.5,'DisplayName','Finite DTFT');
        stem(ax,pos,abs(X),'filled','Color',d,'LineWidth',1.2,'DisplayName','DFT');
        title(ax,'DFT bins on the finite-record DTFT');xlabel(ax,freq);ylabel(ax,'Magnitude (raw)');
        xlim(ax,[-.54 .54]*period);padDF(ax,[abs(X),curve]);legend(ax,'show','Location','best')
    case 3
        use=abs(X)>64*eps(max(abs(X)));
        stem(ax,pos(use),angle(X(use)),'filled','Color',c,'LineWidth',1.25);
        title(ax,'Phase at nonzero bins');xlabel(ax,freq);ylabel(ax,'Phase (rad)');
        xlim(ax,[-.54 .54]*period);ylim(ax,[-3.65 3.65]);
        if ~any(use)
            text(ax,0,.5,'No phase at zero magnitude','HorizontalAlignment','center',...
                'Color',navy,'FontSize',round(14*scale),'BackgroundColor','white','Margin',6);
        end
end
hold(ax,'off');grid(ax,'on');ax.FontSize=round(13*scale);ax.XColor=navy;ax.YColor=navy;
ax.Color=[1 1 1];ax.Title.Color=navy;ax.GridColor=navy;ax.GridAlpha=.14;
if ~isempty(ax.Legend)
    ax.Legend.TextColor=navy;ax.Legend.Color=[1 1 1];ax.Legend.EdgeColor=[.8 .84 .86];
end
drawnow
end

function padDF(ax,y)
lo=min([0 y]);hi=max([0 y]);p=(hi-lo)*.15;if p==0,p=1;end
ylim(ax,[lo-p hi+p])
end
