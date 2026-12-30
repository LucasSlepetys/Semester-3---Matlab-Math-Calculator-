function [a,steps,r]=DiscreteFourier(mode,varargin)
%DISCRETEFOURIER  Finite sequences in the shared Math3 window. Symbolic Math Toolbox.
% [X,steps,r]=DiscreteFourier('dft','[1, j, 2, -j]',[0 1],'fs=80')
% [x,steps,r]=DiscreteFourier('idft',X,1,'1/80','j')
% [X,steps,r]=DiscreteFourier('dft','2*cos(4*pi*t)',1,'1/12','',6)
% [Y,steps,r]=DiscreteFourier('fft',[0 2 -1 4])
% [y,steps,r]=DiscreteFourier('ifft',Y)
% [a,steps,r]=DiscreteFourier('nyquist','18','50','13')
% [F,steps,r]=DiscreteFourier('estimate','3*exp(-4*t), t>=0','1','1/20','3/(4+j*w)',8)
% Estimate fields: x[n] or f(t), k, T or fs, reference F(w), N, method,
% proposed T X. r.omega is the raw grid. r.grid.omega is the signed grid.
% Arguments: samples/spectrum, zero-based indices, seconds or fs=Hz,
% optional answer, optional sample count (only for a formula in t).
% a is the whole row. r.commands reproduces the chosen calculation.
% dft/idft retain the selected sums in r.exact. fft/ifft are numerical
% and skip those sums. For both, r.numeric holds the numerical transform.
% For numerical data with N>12 a is numeric, r.exact stays symbolic.
% The first sample is at t=0. No causality or band limit is inferred.
a=[];steps={};r=[];
if nargin==0,Math3('FT',@DiscreteFourier);return;end
names={'DFT from samples','Inverse DFT from spectrum','Nyquist and aliasing','Estimate and compare F(w)'};
if ischar(mode)||isstring(mode)
    switch lower(strtrim(char(mode)))
        case '@modes',a=names;return
        case '@form',a=formDF(varargin{1});return
        case {'@preview','@solve'},a=taskDF(varargin{1},varargin{2},strcmpi(mode,'@preview'));return
        case {'dft','dft from samples'},mode=1;
        case {'idft','inverse dft from spectrum'},mode=2;
        case {'nyquist','aliasing','nyquist and aliasing'},mode=3;
        case {'estimate','estimate and compare f(w)'},mode=4;
        case {'fft','ifft'}
            mode=1+strcmpi(strtrim(char(mode)),'ifft');
            r=solveDF(mode,varargin,true);a=r.result;steps=r.working;return
        otherwise,error('DF:Mode','Choose dft, idft, fft, ifft, nyquist or estimate.')
    end
end
r=taskDF(mode,varargin,false);a=r.result;steps=r.working;
end

function r=taskDF(mode,v,preview)
switch mode
    case {1,2},r=solveDF(mode,v,[],preview);
    case 3,r=nyquistDF(v,preview);
    case 4,r=estimateDF(v,preview);
    otherwise,error('DF:Mode','Choose a Discrete Fourier task.')
end
end

function s=formDF(mode)
if isequal(mode,3),s=nyquistFormDF();return;end
if isequal(mode,4),s=estimateFormDF();return;end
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
r.answer=[{titleLine} valueRows(dst,shown,ix,false,[],~isparam)];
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
% In this course H(0)=1. Scope that convention to point sampling only.
raw=regexprep(char(v),'\<u\s*\(','H(');
steps=~isempty(regexp(raw,'\<(H|heaviside)\s*\(','once'));
if steps
    prior=sympref('HeavisideAtOrigin');
    restoreStep=onCleanup(@()sympref('HeavisideAtOrigin',prior));
    sympref('HeavisideAtOrigin',1);
end
[intervals,defs,bodies]=FourierTransform('@timeintervals',raw);
u=sym(zeros(1,N));t=sym('t');times=(0:N-1)*T;used=false(1,N);
desc={'x[n]=f(nT),\quad 0\leq n<N'};
if steps,desc{end+1}='!Point samples use the course convention u(0) = H(0) = 1.';end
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
        hasSinc=~isempty(regexp(bodies{h},'\<sinc\s*\(','once'));
        if hasSinc
            desc{end+1}='\mathrm{sinc}(z)=\sin(z)/z,\quad\mathrm{sinc}(0)=1'; %#ok<AGROW>
        end
        try
            u(mask)=subs(d.f,t,times(mask));
            if hasSinc && contains(char(u(mask)),'NaN'),error('DF:Hole','Check sinc at zero.');end
        catch
            if ~hasSinc
                error('DF:Samples','Cannot evaluate piece %d at its sample times. Check for poles and interval endpoints.',h)
            end
            % The FT reader expands sinc(z) into sin(z)/z. Evaluate any
            % missing points by continuity, without changing ordinary rows.
            for idx=find(mask)
                try
                    value=subs(d.f,t,times(idx));
                catch
                    value=sym(NaN);
                end
                if contains(char(value),'NaN')
                    value=limit(d.f,t,times(idx));
                    desc{end+1}=['!Used a continuous limit for the sinc expression at t = ' char(times(idx)) ' s.']; %#ok<AGROW>
                end
                u(idx)=value;
            end
        end
        used(mask)=true;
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

function rows=valueRows(name,x,ids,pages,parts,withDecimal)
typed=nargin>=5 && ~isempty(parts);
% Pair only exact Answer entries with decimals. Keep input and working intact.
pair=nargin>=6 && withDecimal && isa(x,'sym');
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
    label=[name '[' num2str(ids(n)) ']'];
    item=[label eq val];
    if pair && ~isempty(regexp(val,'[^0-9 .+j-]','once'))
        z=double(x(n));
        if isfinite(z)
            if ~isempty(line),rows{end+1}=line;line='';end %#ok<AGROW>
            rows{end+1}=item; %#ok<AGROW>
            rows{end+1}=[label '\approx ' strrep(num2str(z,9),'i','j')]; %#ok<AGROW>
            continue
        end
    end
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
[bin,order]=sort(idx);
if page~=1,X=X(order);end
c=[.02 .39 .38];d=[.76 .26 .08];navy=[.09 .18 .27];
if isempty(T)
    dt=1;period=2*pi;time='Sample index n';freq='Angle (rad/sample)';
else
    dt=double(T);period=1/dt;time='Time  t_n = nT  (s)';freq='Signed frequency (Hz)';
end
pos=period*bin/N;
hold(ax,'on')
switch page
    case 1
        sampleName='Samples   x[n]';
        if ~isempty(T),sampleName='Samples   x[n] = f(t_n)';end
        hasImag=any(imag(x)~=0);
        if hasImag,sampleName='Real part   Re(x[n])';end
        stem(ax,n*dt,real(x),'filled','Color',c,'LineWidth',1.25,'DisplayName',sampleName);
        if hasImag
            stem(ax,n*dt,imag(x),'d','Color',d,'LineWidth',1.05,'DisplayName','Imaginary part   Im(x[n])');
        end
        legend(ax,'show','Location','northoutside','Orientation','horizontal','Interpreter','tex')
        xlabel(ax,time,'Interpreter','tex');ylabel(ax,'Sample value  x[n]');title(ax,'Time samples');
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
finishAxesDF(ax,scale)
end

function finishAxesDF(ax,scale)
navy=[.09 .18 .27];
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


function s=nyquistFormDF()
s.lecture='FT8';s.canPreview=true;
s.hint='Choose units below. Enter a band edge to find the required rate, or a tone and clock to see folding.';
s.labels={'Band edge (or Inf)','Sampling rate or T','Tone (optional)','Your alias (optional)','Edge, tone and alias','Sampling input'};
s.heights=[36 36 36 36 34 34];s.pairs=[1 3 5];
s.choices={[],[],[],[],{'Hz','rad/s'},{'Rate (Hz)','Interval (s)','Rate (rad/s)'}};
s.demo={'18','50','13','','Hz','Rate (Hz)'};
s.presets={'Aliasing - folded tone','Nyquist - boundary'};
s.examples={{'34','40','33','','Hz','Rate (Hz)'},{'12*pi','1/12','','','rad/s','Interval (s)'}};
s.note=['Use the highest absolute frequency. Blank means unknown, Inf means no finite limit. ' ...
    'The tone is a separate test. Your alias is its nonnegative cosine frequency.'];
end

function r=nyquistDF(v,preview)
if nargin<2,preview=false;end
s=nyquistFormDF();
if ~iscell(v)||numel(v)>6,error('DF:Input','Use the fields in the displayed order.');end
v(end+1:6)={''};
for k=1:6
    if ischar(v{k})||isstring(v{k}),v{k}=strtrim(char(v{k}));end
end
for k=5:6
    if isempty(v{k}),v{k}=s.demo{k};end
    if ~any(strcmp(v{k},s.choices{k})),error('DF:Units','Choose units from the list.');end
end
if isempty(v{1})&&isempty(v{2}),error('DF:Input','Enter a band edge or sampling clock.');end
if ~isempty(v{3})&&isempty(v{2}),error('DF:Clock','Folding a tone needs a sampling rate or interval.');end
if ~isempty(v{4})&&isempty(v{3}),error('DF:Tone','Enter the tone to check your alias.');end
p=2*sym(pi);hz='\ \mathrm{Hz}';rad='\ \mathrm{rad/s}';sec='\ \mathrm{s}';
names={'f_m','f_s','f','f_{\mathrm{proposed}}'};units={hz,hz,hz,hz};
angular=strcmp(v{5},'rad/s');
if angular
    names([1 3 4])={'\omega_m','\omega','\omega_{\mathrm{proposed}}'};
    units([1 3 4])={rad,rad,rad};
end
switch v{6}
    case 'Interval (s)',names{2}='T';units{2}=sec;
    case 'Rate (rad/s)',names{2}='\omega_0';units{2}=rad;
end
% Keep the parsed drawing beside its scalar before changing any units.
raw=cell(1,4);conditional=false;
unbounded=(ischar(v{1})&&strcmpi(v{1},'Inf'))||isequal(v{1},Inf)||(isa(v{1},'sym')&&isequal(v{1},sym(Inf)));
r.preview={'#What MATLAB read'};
for k=1:4
    if k==1&&unbounded
        raw{1}=sym(Inf);r.preview{end+1}='!No finite band edge.';continue
    elseif isempty(v{k})
        if k==1,r.preview{end+1}='!Band edge unknown.';end
        continue
    end
    [a,parts]=readVector(v{k},s.labels{k});
    if ~isscalar(a)||isAlways(imag(a)~=0,'Unknown','false')
        error('DF:Scalar','%s needs a single real value.',s.labels{k})
    end
    if (k<=2&&isAlways(real(a)<=0,'Unknown','false')) || (k==4&&isAlways(real(a)<0,'Unknown','false'))
        error('DF:Range','Use a positive edge and clock. The proposed cosine frequency must be nonnegative.')
    end
    raw{k}=a;conditional=conditional||~isempty(symvar(a));
    if k==4,r.preview{end+1}='#Your proposed cosine frequency';end
    verified=true;
    if isempty(parts),drawing=tex(a);else,[drawing,verified]=inputTex(parts{1},a);end
    r.preview{end+1}=[names{k} '=' drawing units{k}];
    if ~verified,r.preview{end+1}='!Simplified value shown. Original grouping could not be verified.';end
end
if conditional,r.preview{end+1}='!Assume real inputs, positive edge and clock, and a nonnegative proposal.';end
r.input=raw;r.status='Preview';r.answer={};r.working={};r.commands={};
r.checks={};r.graphs={};r.plot=[];r.reuse=cell(0,2);
if preview,return;end
% Hz internally. The lecture calls the angular repetition rate omega_0.
fm=raw{1};fs=raw{2};tone=raw{3};proposal=raw{4};
if angular
    if ~isempty(fm)&&~unbounded,fm=fm/p;end
    if ~isempty(tone),tone=tone/p;end
    if ~isempty(proposal),proposal=proposal/p;end
end
T=[];ws=[];fn=[];wm=[];rate=[];limit=[];gap=[];fold=[];fa=[];
clock=~isempty(fs);band=~isempty(fm)&&~unbounded;
if clock
    switch v{6}
        case 'Interval (s)',fs=1/fs;
        case 'Rate (rad/s)',fs=fs/p;
    end
    T=1/fs;ws=p*fs;fn=fs/2;
    r.answer={['T=' tex(T) sec ',\quad f_s=' tex(fs) hz],...
        ['f_{\mathrm{Nyquist}}=' tex(fn) hz ',\quad \omega_0/2=' tex(ws/2) rad]};
    r.reuse={'T (s)',T;'Rate (Hz)',fs;'Nyquist frequency (Hz)',fn;'Copy period (rad/s)',ws};
end
r.working={'#Clock and band edge','f_s=1/T,\qquad \omega_0=2\pi f_s,\qquad \omega_m=2\pi f_m',...
    '!The clock sets the Nyquist frequency fs/2. The signal sets the Nyquist rate 2fm.'};
if clock
    r.working{end+1}=['\omega_0=' tex(ws) rad ',\quad \pi/T=' tex(ws/2) rad];
end
r.checks={'#Sampling condition','f_s>2f_m\quad\Longleftrightarrow\quad\omega_0>2\omega_m\quad\Longleftrightarrow\quad T<T_{\mathrm{critical}}'};
if unbounded
    regime='Unbounded';wm=sym(Inf);rate=sym(Inf);limit=sym(0);
    note='No finite rate meets the theorem. Filtering before sampling can limit the band but changes the signal.';
elseif ~band
    regime='Unknown';note='A clock alone cannot establish the signal bandwidth. Aliasing is undetermined.';
else
    wm=p*fm;rate=2*fm;limit=1/rate;
    r.answer=[r.answer {['f_s>' tex(rate) hz ',\quad T<' tex(limit) sec]}];
    r.reuse(end+1:end+2,:)={'Nyquist rate (Hz)',rate;'Critical T (s)',limit};
    r.working=[r.working {['f_m=' tex(fm) hz ',\quad \omega_m=' tex(wm) rad],...
        ['\omega_0>2\omega_m=' tex(2*wm) rad],...
        ['T_{\mathrm{critical}}=\frac{\pi}{\omega_m}=\frac{1}{2f_m}=' tex(limit) sec]}];
    if ~clock
        regime='Threshold only';note='Use a rate strictly above this threshold, or a shorter interval.';
    else
        gap=simplify(fs-rate);
        r.checks=[r.checks {['f_s-2f_m=' tex(gap) hz],...
            ['T_{\mathrm{critical}}-T=' tex(simplify(limit-T)) sec],...
            '!Positive means separated, zero means touching, negative means overlapping band intervals.'}];
        if ~isempty(symvar(fm))||~isempty(symvar(fs))
            regime='Conditional';note='Substitute the parameters. The theorem requires a strictly positive gap.';
        elseif isAlways(gap>0,'Unknown','false')
            regime='Separated';note='The copies are separated. Ideal recovery is possible for the stated band and a complete sample sequence.';
        elseif isAlways(gap==0,'Unknown','false')
            regime='Touching';note='Copies touch. The strict test fails. An edge sine can sample to zero, though the edge may be empty.';
            r.checks{end+1}='\sin(2\pi(f_s/2)nT)=\sin(\pi n)=0';
        elseif isAlways(gap<0,'Unknown','false')
            regime='Overlapping';note='The possible bands overlap. Aliasing depends on which frequencies actually carry energy.';
        else
            regime='Conditional';note='The sign of the gap could not be established.';
        end
    end
end
r.status=regime;r.answer=[{['#' regime],['!' note]} r.answer];
r.working=[r.working {'#A/D and spectral copies',...
    '!A/D measures the continuous signal every T seconds. An analog low-pass filter can suppress high frequencies before measurement.',...
    't_n=nT,\quad x[n]=x(nT),\quad x_s(t)=\sum_{n=-\infty}^{\infty}x[n]\delta(t-nT)',...
    'F_s(\omega)=\frac{1}{T}\sum_{k=-\infty}^{\infty}F(\omega-k\omega_0)',...
    '!Sampling repeats the spectrum every fs Hz. Where copies overlap, their complex values add. Different analog frequencies can give the same samples. This is aliasing.'}];
if clock
    r.working{end+1}=['1/T=' tex(fs) ',\qquad \omega_0=' tex(ws) rad];
end
if clock&&band
    r.working=[r.working {'!The central band ends at fm. Its right neighbour starts at fs - fm.',...
        ['f_s-f_m=' tex(fs-fm) hz ',\quad f_m=' tex(fm) hz]}];
    if isempty(symvar(fs))&&isempty(symvar(fm)),r.graphs={'Spectral copies'};end
end
r.working=[r.working {'#D/A and ideal recovery',...
    '!D/A turns the sequence into a continuous signal. If the copies are separated, an ideal low-pass filter selects the central copy and gain T undoes the factor 1/T.',...
    'F(\omega)=T F_s(\omega),\quad |\omega|\leq\omega_m,\quad \omega_0>2\omega_m',...
    '!This assumes all integer samples of a band-limited signal. A finite DFT alone cannot guarantee exact recovery or undo aliasing.'}];
if ~isempty(tone)
    m=floor(tone/fs+sym(1)/2);fold=simplify(tone-m*fs);fa=abs(fold);
    r.answer=[r.answer {'#Independent tone test',...
        ['f_{\mathrm{signed}}=' tex(fold) hz ',\quad f_{\mathrm{cos}}=' tex(fa) hz],...
        ['\omega_{\mathrm{cos}}=' tex(p*fa) rad]}];
    r.reuse(end+1:end+2,:)={'Signed alias (Hz)',fold;'Cosine alias (Hz)',fa};
    r.working=[r.working {'#Folding a tone',...
        ['m=\left\lfloor f/f_s+1/2\right\rfloor=' tex(m)],...
        ['f_{\mathrm{signed}}=f-mf_s=' tex(fold) hz],...
        '-f_s/2\leq f_{\mathrm{signed}}<f_s/2,\quad f_{\mathrm{cos}}=|f_{\mathrm{signed}}|',...
        '!Each whole sampling rate adds an integer number of turns per sample. For a cosine with zero phase the sign is invisible. Negate the phase when reversing frequency.'}];
    r.checks=[r.checks {'#Same rotation at every sample',...
        'e^{j2\pi fnT}=e^{j2\pi f_{\mathrm{signed}}nT}e^{j2\pi mn}',...
        'e^{j2\pi mn}=1,\quad m,n\in\mathbb{Z}',...
        '!The samples alone cannot identify which continuous tone produced them.'}];
    if isempty(symvar(tone))&&isempty(symvar(fs))
        if abs(double(tone/fs))<=100
            r.graphs{end+1}='Sampled cosines';
        else
            r.checks{end+1}='!The original tone exceeds 100 cycles per sample. The time plot is omitted to avoid drawing a false frequency.';
        end
    end
    if ~isempty(proposal)
        [r.status,detail]=compareDF(fa,proposal);
        r.checks=[{'#Your cosine frequency',['!' r.status '. ' detail]} r.checks];
    end
end
r.result=struct('fm',fm,'fs',fs,'T',T,'wm',wm,'ws',ws,'Tmax',limit,...
    'nyquistRate',rate,'nyquistFrequency',fn,'gap',gap,'tone',tone,...
    'alias',fa,'signedAlias',fold,'regime',regime);
if ~isempty(r.graphs)
    result=r.result;graphs=r.graphs;
    r.plot=@(ax,page,scale)drawNy(ax,graphs{page},scale,result);
end
end

function drawNy(ax,which,scale,z)
fs=double(z.fs);teal=[.02 .39 .38];orange=[.76 .26 .08];navy=[.09 .18 .27];
hold(ax,'on')
if strcmp(which,'Spectral copies')
    edge=double(z.fm);
    for k=[-1 1 0]
        color=orange;if k==0,color=teal;end
        patch(ax,k*fs+edge*[-1 0 1],[0 1 0],color,'FaceAlpha',.17,'EdgeColor',color,'LineWidth',1.6);
    end
    for side=[-1 1]
        xline(ax,side*fs/2,'--','Color',navy,'LineWidth',1.1);
    end
    title(ax,['Three copies (schematic) - ' z.regime]);ylabel(ax,'Illustrative shape');
    xlabel(ax,'Frequency (Hz)    |    Dashed lines at +/- fs/2');
    xlim(ax,1.05*(fs+edge)*[-1 1]);ylim(ax,[0 1.12]);ax.YTick=[];
else
    f=double(z.tone);fa=double(z.alias);n=0:8;
    t=linspace(0,8/fs,max(800,ceil(256*abs(f/fs))+1));
    plot(ax,t,cos(2*pi*f*t),'Color',teal,'LineWidth',1.5,'DisplayName',sprintf('Tone %.6g Hz',f));
    plot(ax,t,cos(2*pi*fa*t),'--','Color',orange,'LineWidth',1.8,'DisplayName',sprintf('Folded %.6g Hz',fa));
    plot(ax,n/fs,cos(2*pi*fa*n/fs),'o','Color',navy,'MarkerFaceColor',navy,'DisplayName','Samples');
    title(ax,'Zero-phase cosines sampled at the dots');ylabel(ax,'Amplitude');xlabel(ax,'Time (s)');
    xlim(ax,[-.12 8.12]/fs);ylim(ax,[-1.2 1.2]);legend(ax,'show','Location','best')
end
finishAxesDF(ax,scale)
end



function s=estimateFormDF()
s.lecture='FT8';s.canPreview=true;
s.hint='Estimate a continuous FT from time samples, or scale a raw DFT. Add F(w) to compare.';
s.labels={'Samples x[n], formula in t or raw X[k]','Show k (optional)','T (s) or fs=Hz',...
    'Known F(w), w in rad/s (optional)','N only for a formula in t','Method','Your T X[k] (optional)'};
s.methodIndex=6;s.pairs=2;s.heights=[62 35 35 45 34 32 40];
base=formDF(1);choices=[base.choices{end} {'Use given raw DFT X[k]'}];
s.choices={[],[],[],[],[],choices,[]};
s.presets={'Sampling - damped pulse','Sampling - finite gate'};
s.examples={{'3*exp(-4*t), t >= 0','0,1','1/20','3/(4+j*w)','8',choices{1},''},...
           {'2, 0 <= t < 1','0,2','1/4','2*exp(-j*w/2)*sinc(w/2)','8',choices{1},''}};
s.demo=s.examples{1};
s.note=['Start at t = 0. Use t+2, -2 <= t < 1 or t+2 | -2 | 1 or 1, abs(t) <= 1. ' ...
    'Presets give time signals for DFT or FFT. For given X paste the full row from DC, leave N blank.'];
end

function r=estimateDF(v,preview)
s=estimateFormDF();
if ~iscell(v)||isempty(v)||numel(v)>7,error('DF:Fields','Use the fields of Estimate and compare F(w).');end
v(end+1:7)={''};
if isempty(v{6}),v{6}=s.demo{6};end
method=find(strcmp(v{6},s.choices{6}),1);
if isempty(method),error('DF:Method','Choose a method from the menu.');end
if isempty(v{3}),error('DF:Clock','An FT estimate needs T in seconds or fs in Hz.');end
given=method==3;
if given
    if ~isempty(v{5}),error('DF:Raw','For a time formula select DFT or FFT. For a given DFT enter the raw row and leave N blank.');end
    [X,parts]=readVector(v{1},'Raw DFT');N=numel(X);
    [T,readback]=readClock(v{3});ix=readIndices(v{2},N,true);
    r.input=X;r.preview={'#What MATLAB read',sprintf('N=%d,\\quad k=%s',N,strjoin(cellstr(string(ix)),', ')),...
        '!Given raw DFT in increasing index order. No transform applied.'};
    if ~isempty(readback),r.preview{end+1}=readback;end
    r.preview=[r.preview {['T=' tex(T) '\ \mathrm{s},\quad f_s=' tex(1/T) '\ \mathrm{Hz}']} valueRows('X',X,0:N-1,false,parts)];
else
    % Use the FT7 reader, selected calculation, checks and copyable commands.
    b=solveDF(1,{v{1},v{2},v{3},'',v{5},v{6}},[],preview);
    r.input=b.input;r.preview=b.preview;N=numel(b.input);
    if preview
        T=readClock(v{3});ix=readIndices(v{2},N,method==2);
    else
        T=b.T;ix=b.indices;X=b.result;
    end
end
F=[];proposal=[];
if ~isempty(v{4})
    [F,math]=referenceInputDF(v{4});
    r.preview=[r.preview {'#Reference in rad/s'} math];
end
if ~isempty(v{7})
    [proposal,parts]=readVector(v{7},'Your FT estimate');
    ids=ix;if numel(proposal)==N,ids=0:N-1;end
    if numel(proposal)~=numel(ids),error('DF:Answer','Enter one T X per selected k, in order, or the complete row.');end
    r.preview=[r.preview {'#Your proposed FT estimate'} valueRows('F_{\mathrm{est}}',proposal,ids,false,parts)];
end
r.status='Preview';r.answer={};r.working={};r.checks={};r.commands={};r.graphs={};r.plot=[];
if preview,return;end
r.indices=ix;r.N=N;r.T=T;r.method=v{6};r.reference=[];r.F=F;
if given
    [timing,r.grid]=clockDF(T,N,ix,false);
    r.working=[{'#Provided DFT','!Assume unnormalised forward coefficients with the negative sign. No values can be checked against the missing time record.'} timing];
    if N>64,r.working=[r.working {'#Given spectrum'} valueRows('X',X,0:N-1,true)];end
    r.reuse={'Spectrum X[k]',X};r.status='Scaled given DFT';
    items=arrayfun(@char,X,'UniformOutput',false);
    r.commands={['X = str2sym(''[' strjoin(items,', ') ']'');']};
    x=[];
else
    r.grid=b.grid;r.reuse=b.reuse;r.commands=b.commands;r.working=b.working;
    r.checks=b.checks;r.status=b.status;x=b.input;
    if strcmp(r.status,'Numerical agreement'),r.status='DFT matches FFT';end
end
r.omega=(0:N-1)*r.grid.dw;
if isa(X,'sym'),r.result=T*X;else,r.result=double(T)*X;end
selected=r.result(ix+1);
if method==1,selected=T*b.exact;end
r.grid.estimate=selected;
numeric=~isa(X,'sym') || isempty(symvar(X));
if ~numeric && ~isempty(F)
    error('DF:Reference','Give the sample parameters numerical values for a comparison, or clear F(w) for a symbolic estimate.')
end
r.answer={'#Continuous FT estimate on the lecture grid',...
    ['\Delta\omega=\frac{2\pi}{NT}=' tex(r.grid.dw) '\ \mathrm{rad/s},\quad\Delta f=' tex(r.grid.df) '\ \mathrm{Hz}'],...
    ['\widehat{F}(\omega_k)=T X[k],\quad \omega_k=k\Delta\omega,\quad T=' tex(T) '\ \mathrm{s}']};
shown=selected;
if numeric && (N>8 || numel(ix)>5 || (isa(selected,'sym') && length(char(selected))>110)),shown=double(selected);end
r.answer=[r.answer valueRows('\widehat{F}',shown,ix,false,[],numeric)];
if isempty(F)
    r.answer{end+1}='!No reference supplied. Enter a known F(w) or copy it from Transform by intervals for an error comparison.';
else
    r.answer{end+1}='!Working compares every bin. Graphs show the lecture order and the signed frequency view.';
end
r.reuse(end+1:end+2,:)={'FT estimate T X (all)',r.result;'Raw omega (rad/s)',r.omega};
r.commands=[r.commands {['T = str2sym(''' char(T) ''');'],...
    'N = numel(X); k = 0:N-1;','omega = 2*sym(pi)*k/(N*T);'}];
if isa(X,'sym'),r.commands{end+1}='Fest = T*X';else,r.commands{end+1}='Fest = double(T)*X';end
intro={'#From samples to F(w)',...
    'F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    ['t_n=nT,\quad n=0,\ldots,' num2str(N-1) ',\quad t_{N-1}=' tex((N-1)*T) '\ \mathrm{s}'],...
    ['NT=' tex(N*T) '\ \mathrm{s},\quad\Delta f=\frac{1}{NT}=' tex(r.grid.df) '\ \mathrm{Hz}'],...
    ['\omega_k=\frac{2\pi k}{NT},\quad\Delta\omega=' tex(r.grid.dw) '\ \mathrm{rad/s}'],...
    '\omega_k nT=2\pi kn/N',...
    'F(\omega_k)\approx T\sum_{n=0}^{N-1}x[n]e^{-j2\pi kn/N}=T X[k]',...
    '!Each term represents a time strip of width T. The approximation has units of signal times seconds. No extra division by N.'};
if ~given
    intro=[intro {'#Time record','!Start at n = 0. The value in MATLAB position n+1 is x[n].'} valueRows('x',x,0:N-1,true)];
end
for h=1:min(3,numel(ix))
    k=ix(h);val=X(k+1);if method==1,val=b.exact(h);end
    intro{end+1}=sprintf('#Scale k = %d / MATLAB %d',k,k+1); %#ok<AGROW>
    intro{end+1}=['\omega_{' num2str(k) '}=' num2str(k) '\cdot(' tex(r.grid.dw) ')=' tex(r.omega(k+1)) '\ \mathrm{rad/s}']; %#ok<AGROW>
    if isa(val,'sym') && (~numeric || length(char(val))<105)
        line=['(' tex(T) ')\cdot(' tex(val) ')=' tex(selected(h))];
    else
        line=['(' tex(T) ')\cdot(' complexTextDF(double(val)) ')\approx ' complexTextDF(double(selected(h)))];
    end
    intro{end+1}=['\widehat{F}(\omega_{' num2str(k) '})=' line]; %#ok<AGROW>
end
notes={'#What can be recovered?',...
    'F_s(\omega)=\frac{1}{T}\sum_{m=-\infty}^{\infty}F(\omega-m\omega_0),\quad\omega_0=\frac{2\pi}{T}',...
    '!For the infinite impulse train and an isolated copy, F = T times the sampled spectrum inside the original band.',...
    '!A finite record can omit tails. Increasing N at fixed T refines the grid without separating overlapping copies.',...
    '!Above N/2 the lecture grid still uses k. The signed view uses k-N. The DFT repeats, but an analog reference generally does not.',...
    '!A small error at selected bins does not prove a band limit or exact recovery.'};
r.checks=[notes r.checks];
if ~isempty(proposal)
    if numel(proposal)==N,target=r.result;else,target=selected;end
    [verdict,detail]=compareDF(target,proposal);
    r.checks=[{'#Your estimate',['!' verdict '. ' detail]} r.checks];
    if ~contains(r.status,'mismatch'),r.status=verdict;end
end
if ~numeric
    r.working=[intro {'#All scaled bins'} valueRows('\widehat{F}',r.result,0:N-1,true) r.working];
    r.checks{end+1}='!No numerical plot for symbolic samples.';return
end
est=double(r.result);
if any(~isfinite(est)) || ~isfinite(double(r.grid.dw)) || double(r.grid.dw)<=0
    error('DF:Scale','Sampling interval or coefficients are outside the numerical range.');
end
signed=[];
if ~isempty(F)
    [r.reference,nfix]=evaluateReferenceDF(F,r.omega);
    [signed,~]=evaluateReferenceDF(F,r.grid.omega);
    r.reuse(end+1,:)={'F(w) reference',F};
    r.commands=[r.commands {['F = str2sym(''' char(F) '''); w = sym(''w'');'],...
        'Fref = zeros(1,N);','for m = 1:N',...
        '    try, z = double(subs(F,w,omega(m))); catch, z = NaN; end',...
        '    if ~isfinite(z), z = double(limit(F,w,omega(m))); end',...
        '    Fref(m) = z;','end',...
        'plot(k,abs(Fref),''o-'',k,abs(double(Fest)),''x'');',...
        'xlabel(''Bin k   (\omega_k = k\Delta\omega)''); ylabel(''Magnitude'');',...
        'legend(''Reference   |F(\omega_k)|'',''DFT estimate   T|X[k]|'', ...',...
        '    ''Location'',''northoutside'',''Orientation'',''horizontal'');'}];
    r.checks=[{'#Compare on the same axis',...
        '\epsilon_k=|\widehat{F}_k-F(\omega_k)|,\quad d_k=\big||\widehat{F}_k|-|F(\omega_k)|\big|',...
        '!The table uses complex absolute error and relative magnitude error. Relative error is undefined at a zero reference.',...
        sprintf('!%d lecture bins filled by a finite continuous limit. The supplied reference is assumed to describe the signal.',nfix)} r.checks];
    for h=1:min(3,numel(ix))
        k=ix(h);
        r.answer{end+1}=sprintf('!k = %d    |T X| = %.7g    |F| = %.7g    complex error = %.4g',k,abs(est(k+1)),abs(r.reference(k+1)),abs(est(k+1)-r.reference(k+1)));
    end
end
r.working=[intro comparisonRowsDF(double(X),est,double(r.omega),r.reference) r.working];
r.graphs={'Magnitude by k','Magnitude by signed frequency','Phase by k'};
if ~given,r.graphs{end+1}='Samples';end
wSigned=double(r.grid.omega);ref=r.reference;
r.plot=@(ax,page,scale)estimatePlotDF(ax,page,scale,est,ref,wSigned,signed,double(x),T);
end

function [F,lines]=referenceInputDF(raw)
% Reuse the validated scalar reader and the course sinc convention.
raw=strtrim(char(string(raw)));
raw=regexprep(raw,'^[Ff]\s*\(\s*[wω]\s*\)\s*=\s*','');
if isempty(raw) || contains(raw,'='),error('DF:Reference','Use one continuous F(w), for example 3/(4+j*w).');end
try
    parsed=Math3Algebra('@preview',1,{['F(w)=' raw]});
catch err
    error('DF:Reference','Known F(w). %s',err.message)
end
if ~isfield(parsed,'input')||~isscalar(parsed.input)||~isa(parsed.input{1},'sym')||~isscalar(parsed.input{1})
    error('DF:Reference','Use one ordinary scalar spectrum in w.');
end
F=parsed.input{1};
if ~isempty(setdiff(arrayfun(@char,symvar(F),'UniformOutput',false),{'w'})) || ~isempty(findSymType(F,'dirac'))
    error('DF:Reference','Use w in rad/s. Replace other parameters with numbers. Impulses are not point values.');
end
lines=parsed.preview(2:end);
if contains(raw,'sinc'),lines{end+1}='!Course sinc(z) = sin(z)/z. The normalized MATLAB argument shown includes division by pi.';end
end

function [z,nfix]=evaluateReferenceDF(F,omega)
w=sym('w');nfix=0;
if isempty(symvar(F)),z=double(F)+zeros(size(omega));return;end
try
    z=double(subs(F,w,omega));
    if numel(z)~=numel(omega),error('DF:Shape','One value per bin required.');end
catch
    z=nan(size(omega));
    for n=1:numel(z)
        try
            z(n)=double(subs(F,w,omega(n)));
        catch
            z(n)=NaN;
        end
    end
end
for n=find(~isfinite(z))
    try
        z(n)=double(limit(F,w,omega(n)));
    catch
        z(n)=NaN;
    end
    if ~isfinite(z(n))
        error('DF:Reference','No finite reference at w = %s rad/s. Check the spectrum and its domain.',char(omega(n)))
    end
    nfix=nfix+1;
end
end

function t=complexTextDF(x)
t=strrep(num2str(x,8),'i','j');
end

function rows=comparisonRowsDF(X,Y,w,F)
rows={};N=numel(Y);
for n=1:N
    if mod(n-1,8)==0
        rows{end+1}=sprintf('#Lecture bins %d to %d',n-1,min(n+6,N-1)); %#ok<AGROW>
    end
    rows{end+1}=sprintf('!k = %d    w = %.7g rad/s    X = %s    T X = %s',n-1,w(n),complexTextDF(X(n)),complexTextDF(Y(n))); %#ok<AGROW>
    if ~isempty(F)
        ref=abs(F(n));d=abs(abs(Y(n))-ref);relative='undefined';
        if ref>0,relative=sprintf('%.5g%%',100*d/ref);end
        rows{end+1}=sprintf('!F = %s    |F| = %.7g    |T X| = %.7g    error = %.5g    magnitude error = %s',complexTextDF(F(n)),ref,abs(Y(n)),abs(Y(n)-F(n)),relative); %#ok<AGROW>
    end
end
end

function estimatePlotDF(ax,page,scale,est,ref,w,signed,x,T)
if page==4,drawDF(ax,1,scale,x,[],T);return;end
c=[.02 .39 .38];d=[.76 .26 .08];k=0:numel(est)-1;
if page==2
    [pos,order]=sort(w);est=est(order);ref=signed;
    if ~isempty(ref),ref=ref(order);end
    unit='Signed angular frequency  \omega_k  (rad/s)';
    heading='Magnitude at signed frequencies';
    if numel(k)>2
        unit={unit,'For k > N/2,  \omega_k = (k - N)\Delta\omega'};
    end
else
    pos=k;unit='Bin k   (\omega_k = k\Delta\omega)';heading='Magnitude in lecture order';
end
hold(ax,'on');
if page==3
    a=angle(est);a(abs(est)<=64*eps(max(abs(est))))=NaN;
    if ~isempty(ref)
        b=angle(ref);b(abs(ref)<=64*eps(max(abs(ref))))=NaN;
        plot(ax,pos,b,'o','Color',c,'LineWidth',1.4,'DisplayName','Reference   arg F(\omega_k)');
    end
    plot(ax,pos,a,'x','Color',d,'LineWidth',1.5,'DisplayName','DFT estimate   arg(T X[k])');
    ylim(ax,[-3.65 3.65]);ylabel(ax,'Phase (rad)');heading='Phase at nonzero bins';
else
    if ~isempty(ref)
        plot(ax,pos,abs(ref),'o-','Color',c,'LineWidth',1.25,'DisplayName','Reference   |F(\omega_k)|');
    end
    stem(ax,pos,abs(est),'filled','Color',d,'LineWidth',1.1,'DisplayName','DFT estimate   T|X[k]|');
    padDF(ax,abs([est ref]));ylabel(ax,'Magnitude (signal units times s)');
end
span=pos(end)-pos(1);if ~span,span=1;end
xlim(ax,[pos(1)-.06*span,pos(end)+.06*span]);xlabel(ax,unit,'Interpreter','tex');title(ax,heading);
legend(ax,'show','Location','northoutside','Orientation','horizontal','Interpreter','tex');
finishAxesDF(ax,scale)
end

