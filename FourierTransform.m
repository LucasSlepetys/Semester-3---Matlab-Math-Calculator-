function [a,steps,r]=FourierTransform(mode,varargin)
%FOURIERTRANSFORM  Continuous Fourier transforms for the Math3 window.
% Run without arguments for the app. Requires Symbolic Math Toolbox.
% [F,steps,r]=FourierTransform('intervals','3*t+2 | -2 | 4','5*pi','')
% [xy,steps,r]=FourierTransform('cartesian','3/(4-j*w)',8,'','')
% [polar,steps,r]=FourierTransform('polar','5/(2+j*w)',9,'','')
% [F,steps,r]=FourierTransform('linearity','3*exp(-4*t)*H(t)-2*(H(t+1)-H(t-1))',10)
% Linearity accepts a whole sum or one term per line. Legacy rows still work.
% polar = [magnitude phase] where F is nonzero. Use r.dc at w=0 and
% r.phase0 for its angle. Optional magnitude, phase (rad) after plot limit.
% Linearity rows: scale | right, left, both or box | rate or half-width.
% Overlaps add. Optional F(w) follows the plot limit.
% [G,steps,r]=FourierTransform('properties','2/(3+j*w)','f(t)*cos(6*t)',12)
% [G,steps,r]=FourierTransform('properties','2*exp(-3*t)*H(t)','f(t-4)',10)
% Older '3 | both | 4','dual; cos 5' inputs remain available.
% [g,steps,r]=FourierTransform('inverse','6*exp(-3*j*w)/(2+j*w)',10,'','auto')
% [H,steps,r]=FourierTransform('ode',"2y'(t)+7y(t)=3u(t)",12)
% [H,steps,r]=FourierTransform('ode','1 4 8','2 3',12)
% Modes 1 to 7 also accepted. Use w in rad/s, j or i, sinc(x)=sin(x)/x.
% Pass rows as formula | lower | upper, separated by ; or newlines.
% All intervals are zero outside. Endpoint conventions do not affect F.
% Each piece is a real polynomial of degree <=2 times exp(b*t), b real.
% Nonzero infinite tails must decay. Symbols a, T, alpha positive, A real.
% After the rows: optional low-pass cutoff (default Inf), optional F(w).
% After a spectrum: optional plot limit (default 10), optional Re, Im.
% F is generic in w. Use r.dc at zero frequency, r.re, r.im for parts.
% xy=[r.re r.im]. r.preview, r.working, r.checks are the app's typeset rows.
a=[];steps={};r=[];
if nargin==0,Math3('FT',@FourierTransform);return;end
names={'Transform by intervals','Cartesian spectrum','Polar spectrum','Linearity','Apply properties','Inverse by shifts','ODE by differentiation'};
if ischar(mode) || (isstring(mode) && isscalar(mode))
    switch lower(strtrim(char(mode)))
        case '@modes',a=names;return
        case '@form',a=ftForm(varargin{1});return
        case '@solve',a=ftReport(varargin{1},varargin{2});return
        case {'intervals','transform by intervals'},mode=1;
        case {'cartesian','cartesian spectrum'},mode=2;
        case {'polar','polar spectrum'},mode=3;
        case 'linearity',mode=4;
        case {'properties','apply properties'},mode=5;
        case {'inverse','inverse by shifts'},mode=6;
        case {'ode','ode by differentiation'},mode=7;
        otherwise,error('FT:Task','Choose a task from FourierTransform(''@modes'').');
    end
end
% Full equation callers may omit the legacy second coefficient field.
if isequal(mode,7) && ismember(numel(varargin),[2 3]) && ...
        (ischar(varargin{1}) || isstring(varargin{1})) && contains(varargin{1},'=') && ~isempty(varargin{2})
    varargin=[varargin(1) {''} varargin(2:end)];
end
r=ftReport(mode,varargin);
switch mode
    case 2,a=[r.re r.im];
    case 3,a=[r.magnitude r.phase];
    case 6,a=r.g;
    otherwise,a=r.F;
end
steps=r.working;
end

function s=ftForm(k)
s.lecture='FT1';
s.note='Type w and j or i. Here sinc(x) = sin(x)/x. A real, a, alpha and T positive. Graphs use 1 for symbols.';
switch k
    case 1
        s.labels={'f(t) | lower | upper  (s)','Inverse cutoff (rad/s) or Inf','Your F(w)  (optional)'};
        s.heights=[83 36 53];
        s.hint='One row per interval, in time order. Zero elsewhere. Split at every change. Use -Inf or Inf for tails.';
        s.demo={'2-t | -1 | 2','Inf',''};
        s.presets={'Left tail','Two different slopes','Displaced pulse','Decaying product'};
        s.examples={{'4*exp(3*t) | -Inf | 0','Inf',''},...
            {sprintf('t+2 | -2 | 0\n2-t/2 | 0 | 4'),'3*pi',''},...
            {'A | 1 | 1+2*T','Inf',''},{'(t+2)*exp(-a*t) | 0 | Inf','Inf',''}};
        s.note=['Quadratic or lower, optionally times exp(b*t). ' s.note];
    case 2
        s.labels={'Given F(w)','Plot to +/- (rad/s)','Your Re F  (optional)','Your Im F  (optional)'};
        s.heights=[64 36 44 44];
        s.hint='Enter a spectrum using w, exp, sin, cos or sinc. Enter the imaginary coefficient without j.';
        s.demo={'4/(3-j*w)','10','',''};
        s.presets={'Complex delay','Real lobes','Imaginary spectrum'};
        s.examples={{'2*exp(-j*w/2)','4*pi','',''},{'3*sinc(2*w)','8','',''},...
            {'j*w/(4+w^2)','10','',''}};
    case 3
        s.lecture='FT2';
        s.labels={'Given F(w)','Plot to +/- (rad/s)','Your magnitude  (optional)','Your phase in rad  (optional)'};
        s.heights=[54 36 42 42];
        s.hint='Enter a complex spectrum. For a check, use abs, sqrt, atan, atan2(y,x) or sign. Phase is compared modulo 2*pi.';
        s.demo={'5/(2+j*w)','12','',''};
        s.presets={'Changing sign','Squared sinc','Negative real part','Imaginary spectrum'};
        s.examples={{'3*sinc(w/2)','8*pi','',''},{'4*sinc(3*w/2)^2','4*pi','',''},...
            {'(-3+j*w)/(4+w^2)','8','',''},{'-j*w/(9+w^2)','12','',''}};
    case 4
        s.lecture='FT2';
        s.labels={'Signal f(t) =','Plot to +/- (rad/s)','Your F(w)  (optional)'};
        s.heights=[92 36 52];
        s.hint=['Type the whole sum or one term per line. Use H(t) for a step, H(-t) for a step to the left, ' ...
            'and abs(t) for absolute value.'];
        s.demo={'4*exp(-5*t)*H(t) + 3*exp(2*t)*H(-t)','12',''};
        s.presets={'Sum of two decaying signals?','One signal on each side of zero?',...
            'Exponential on both sides?','Centred rectangular pulse?','Exponential plus a pulse?'};
        s.examples={{'5*exp(-3*t)*H(t)-2*exp(-4*t)*H(t)','12',''},s.demo,...
            {'4*exp(-3*abs(t))','10',''},{'-3*(H(t+5)-H(t-5))','2*pi',''},...
            {'5*exp(-2*abs(t))+3*(H(t+1)-H(t-1))','12',''}};
        s.note=['Up to 16 decaying exponentials and centred pulses. Put the difference of two steps in parentheses. ' ...
            'For other piecewise signals use Transform by intervals.'];
    case 5
        s.lecture='FT3';
        s.labels={'1. Given F(w) or f(t)','2. Find the FT of g(t) =','Graph range +/- (rad/s)','Your G(w)  (optional)'};
        s.heights=[52 52 35 42];
        s.hint=['Pick a property first, then edit the example. In box 2, f(t) is the original signal. ' ...
            'F(t) is the spectrum F(w) with w replaced by t.'];
        % Keep each menu label with its editable inputs. No solver depends on the order.
        choices={...
            '1st shift · cosine, given F(w)', {'2/(3+j*w)','f(t)*cos(6*t)','12',''};...
            '1st shift · cosine, given f(t)', {'2*exp(-3*t)*H(t)','f(t)*cos(6*t)','12',''};...
            '1st shift · sine, f(t) sin(bt)', {'3/(5-j*w)','f(t)*sin(3*t)','10',''};...
            '1st shift · multiply by exp(jbt)', {'4/(2+j*w)','exp(-4*j*t)*f(t)','12',''};...
            '2nd shift · delay, f(t-d)', {'3/(4+j*w)','f(t-2)','10',''};...
            '2nd shift · advance, f(t+d)', {'3/(4+j*w)','f(t+2)','10',''};...
            '2nd shift · delay a pulse', {'5*(H(t+1/2)-H(t-1/2))','f(t-3)','15',''};...
            '2nd shift · symbolic delay', {'F','f(t-d)','10',''};...
            '2nd shift + linearity · two copies', {'2*(H(t+T)-H(t-T))','f(t-3)+f(t+3)','12',''};...
            '2nd + 1st shift · delay and cosine', {'F','f(t-2)*cos(3*t)','10',''};...
            'Duality · F(t) from an exponential', {'2*exp(3*t)*H(-t)','F(t)','6',''};...
            'Duality · F(t) from a pulse', {'A*(H(t+a)-H(t-a))','F(t)','4',''};...
            'Duality + linearity · F(t)/C', {'exp(-3*abs(t))','F(t)/6','12',''};...
            'Duality + 1st shift · F(t) cos(bt)/C', {'exp(-3*abs(t))','F(t)*cos(5*t)/6','12',''};...
            'Differentiation · first, f''(t)', {'4*exp(-3*t)*H(t)','f''(t)','12',''};...
            'Differentiation · second, f''''(t)', {'2/(5+j*w)','f''''(t)','10',''};...
            'Linearity · change height, C f(t)', {'5/(7-j*w)','(-2/3)*f(t)','10',''};...
            'Time scaling · change time, f(Ct)', {'3/(2+j*w)','f(-2*t)','10',''}};
        s.presets=choices(:,1).';
        s.examples=choices(:,2).';
        s.demo=s.examples{1};
        s.note=sprintf(['1   Enter the given F(w) or f(t). Use F alone for a general result. H(t) is the step.\n' ...
            '2   Match the signal you need to transform. Duality uses capital F(t). Keep any factor outside it.']);
    case 6
        s.lecture='FT3';
        s.labels={'Given G(w)','Plot to +/- (rad/s)','Your g(t)  (optional)','Required shift property'};
        s.heights=[60 36 50 34];
        s.hint='Enter the whole spectrum and press Solve. Auto identifies the shift. Choose first (frequency) or second (time) only if required.';
        s.choices={[],[],[],{'auto','first','second','both'}};
        s.demo={'6*exp(-j*3*w)/(2+j*w)','10','','auto'};
        s.presets={'First shift / frequency','Second shift / time','Both shifts','Advance'};
        s.examples={{'4*sinc(2*(w+5))','12','','first'},{'6*exp(-j*w/2)*sinc(3*w)','10','','second'},...
            {'2*exp(-2*j*w)/(3+j*(w-4))','12','','both'},{'4*exp(2*j*w)/(5-j*w)','10','','auto'}};
        s.note='One shifted sinc or exponential pair. Use H(t) for a step in your answer. Here sinc(x) = sin(x)/x.';
    case 7
        s.lecture='FT3';
        s.labels={'Full equation in y and u','u list (blank for equations)','Plot to +/- (rad/s)','Your H(w)  (optional)'};
        s.heights=[62 35 36 48];
        s.hint=['Type the equation in the first box and leave the next one blank. ' ...
            'Write y'' for the first derivative and y'''' for the second. Skip missing terms.'];
        s.demo={'2y''(t) + 7y(t) = 3u(t)','','12',''};
        s.presets={'First order, find H(w)?','Missing term, find H(w)?','Both y and u differentiated?','Third order, find H(w)?'};
        s.examples={s.demo,{'2y'''' + 7y = 3u','','8',''},...
            {'y'''' + 4y'' + 8y = 2u'' + 3u','','12',''},{'y'''''' + 7y'''' + 15y'' + 9y = 2u'''' + u','','12',''}};
        s.note=['Put y on the left and u on the right. Real constant coefficients, up to order 6. ' ...
            'No initial values. For old lists only, enter y then u coefficients, highest order first.'];
    otherwise,error('FT:Task','Choose task 1 to 7.');
end
end

function r=ftReport(k,v)
counts=[3 4 4 3 4 4 4];
if ~isnumeric(k) || ~isscalar(k) || ~ismember(k,1:7) || ~iscell(v) || isempty(v) || numel(v)>counts(k)
    error('FT:Fields','Choose a task and supply its fields in order.');
end
v(end+1:counts(k))={''};
for n=1:numel(v)
    if isempty(v{n}),v{n}='';end
    if isnumeric(v{n}) && isscalar(v{n}),v{n}=num2str(v{n},16);end
    if isa(v{n},'sym') || (isstring(v{n}) && isscalar(v{n})),v{n}=char(v{n});end
    if ~ischar(v{n}),error('FT:Fields','Field %d needs a formula or number.',n);end
    v{n}=strtrim(v{n});
end
t=sym('t','real');w=sym('w','real');
if k>=5,r=propertyReportFT(k,v,t,w);return;end
if isempty(v{2})
    if k==1,v{2}='Inf';else,v{2}='10';end
end
if k==1 && strcmpi(v{2},'inf')
    W=sym(Inf);
else
    W=readFT(v{2},'number','Frequency limit');
    if ~isempty(symvar(W)) || ~isAlways(W>0,'Unknown','false') || ~isfinite(double(W))
        error('FT:Width','Frequency limit must be a positive number in rad/s. Use Inf only for the full inverse.');
    end
end
r.status='Calculated';
r.graphs={'Real part','Imaginary part','Magnitude','Phase'};
rows=[];Fname='F(\omega)';
if k==1
    [rows,F,dc,work,preview]=integrateFT(v{1},t,w);
    if isinf(double(W))
        preview{end+1}='!Full inverse over all angular frequencies.';
    else
        preview{end+1}=['-\Omega\leq\omega\leq\Omega,\quad\Omega=' tx(W) '\ \mathrm{rad/s}'];
    end
    r.graphs=[{'Signal'} r.graphs];
    targets={F};labels={'F'};
    r.answer={['F(\omega)=' tx(F)],['F(0)=' tx(dc)]};
    if isinf(double(W))
        bounds='_{-\infty}^{\infty}';output='f(t)';
        invNote='!Full inverse. At jumps use the midpoint of the two one-sided limits.';
    else
        bounds=['_{' tx(-W) '}^{' tx(W) '}'];output='g(t)';
        invNote='!Keep both signs of frequency up to the cutoff. The plot shows F within that band.';
    end
    % Keep the differential and both limits attached when the spectrum is long.
    invWork={'#Inverse integral',[output '=\frac{1}{2\pi}\int' bounds ' F(\omega)e^{j\omega t}\;d\omega']};
    if length(tx(F))<=55
        invWork{end+1}=[output '=\frac{1}{2\pi}\int' bounds '\left(' tx(F) '\right)e^{j\omega t}\;d\omega'];
    else
        invWork{end+1}=['F(\omega)=' tx(F)];
    end
    invWork{end+1}=invNote;
elseif k==4
    [F,dc,work,preview]=linearFT(v{1},t,w);
    preview{end+1}=['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}'];
    targets={F};labels={'F'};
    r.answer={['F(\omega)=' tx(F)],['F(0)=' tx(dc)]};
    invWork={};
else
    F=readFT(v{1},'w','Given F(w)');
    preview={'#What MATLAB read',[Fname '=' tx(F)],['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}']};
    work={};invWork={};
    try
        dc=limit(F,w,0);
        if ~isempty(regexp(char(dc),'Inf|NaN|limit|undefined','once')),dc=[];end
    catch
        dc=[];
    end
end
[re,im]=cartFT(F);
if k==2
    targets={re,im};labels={'Re','Im'};
    r.answer={['\mathrm{Re}\,F=' tx(re)],['\mathrm{Im}\,F=' tx(im)]};
end
preview=[preview {'!t in s, w in rad/s. A real, a, T and alpha positive. F has signal units times seconds.'}];
cart={'#Cartesian spectrum','F=R+jI,\quad R=\mathrm{Re}\,F,\quad I=\mathrm{Im}\,F'};
[num,den]=numden(F);
if ~isequal(den,sym(1)) && ~isequal(imag(den),sym(0)) && length(char(F))<85
    cart=[cart {'!Multiply top and bottom by the conjugate of the denominator.',...
        ['F=\frac{\left(' tx(num) '\right)\left(' tx(conj(den)) '\right)}{' tx(simplify(den*conj(den))) '}']}];
else
    cart=[cart {'R=\frac{F+\overline{F}}{2},\qquad I=\frac{F-\overline{F}}{2j}',...
        ['F=' tx(F)],['\overline{F}=' tx(conj(F))]}];
end
cart=[cart {['R=' tx(re)],['I=' tx(im)]}];
r.working=[work cart invWork];
r.checks=parityChecks(k,re,im,w,dc);
if k==3
    if isempty(dc),error('FT:Origin','Given F(w) needs a finite two-sided limit at zero. Poles and impulses are unsupported.');end
    [r,status,extra,proposed]=polarFT(r,F,re,im,w,dc,v(3:4));
else
    [status,extra,proposed]=compareFT(targets,labels,v(3:end),w);
end
r.zeroStep=[];
if any(k==[1 3 4]) && ~isempty(dc)
    [r.zeroStep,marks]=axisFT(F,w,dc);
    r.checks=[marks r.checks];
end
if ~isempty(status),r.status=status;end
r.preview=[preview proposed];
r.checks=[extra r.checks {'#Conventions and graph checks',...
    'F(\omega)=\int_{-\infty}^{\infty} f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '\mathrm{sinc}(x)=\frac{\sin x}{x},\quad\mathrm{sinc}(0)=1',...
    '!Use sinc(x/pi) in ordinary MATLAB. The app already uses the course definition.',...
    '|F|=\sqrt{R^2+I^2},\quad\arg F=\mathrm{atan2}(I,R)',...
    '!Phase is undefined at zeros. Graphs use 1 for any symbolic parameter. Continuous angular frequency, no sampling or DFT scaling.'}];
r.F=F;r.re=re;r.im=im;r.dc=dc;r.rows=rows;r.W=W;
data=struct('k',k,'F',F,'W',W,'dc',dc,'rows',{rows},'zeroStep',r.zeroStep);
r.plot=@(ax,n,scale)drawFT(ax,n,scale,data);
end

function [rows,F,dc,work,preview]=integrateFT(body,t,w)
pieces=regexp(body,'[;\r\n]+','split');
pieces=pieces(~cellfun(@(x)isempty(strtrim(x)),pieces));
N=numel(pieces);
if N<1 || N>16,error('FT:Rows','Give 1 to 16 intervals, one formula | lower | upper per line.');end
rows=repmat(struct('lo',[],'hi',[],'f',[],'b',[]),1,N);
preview={'#What MATLAB read'};
work={'#Definition and support','F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    '!Split the integral wherever the formula changes. Zero outside the entered intervals adds nothing.'};
terms=sym(zeros(1,N));areas=terms;
for n=1:N
    ix=num2str(n);tag=['Row ' ix];p=strsplit(pieces{n},'|','CollapseDelimiters',false);
    if numel(p)~=3,error('FT:Row','%s needs three entries. Use formula | lower | upper.',tag);end
    f=readFT(p{1},'t',[tag ' signal']);
    lo=readFT(p{2},'bound',[tag ' lower bound']);
    hi=readFT(p{3},'bound',[tag ' upper bound']);
    if ~isAlways(lo<hi,'Unknown','false')
        error('FT:Order','%s needs lower < upper for all parameter values. Check the bounds.',tag);
    end
    if n>1 && ~isAlways(rows(n-1).hi<=lo,'Unknown','false')
        error('FT:Overlap','%s overlaps an earlier row or its order is unclear. Sort by start time.',tag);
    end
    [P,b]=decomposeFT(f,t,tag);
    rows(n)=struct('lo',lo,'hi',hi,'f',f,'b',b);
    left=isequal(lo,sym(-Inf));right=isequal(hi,sym(Inf));
    if ~isequal(P,sym(0)) && ((left && ~isAlways(b>0,'Unknown','false')) || ...
            (right && ~isAlways(b<0,'Unknown','false')))
        error('FT:Decay','%s must decay at its infinite end. Check the exponential sign or use finite limits.',tag);
    end
    preview{end+1}=['f_{' ix '}(t)=' tx(f) ',\quad ' tx(lo) '<t<' tx(hi)]; %#ok<AGROW>
    q=b-1i*w;
    B=P/q-diff(P,t)/q^2+diff(P,t,2)/q^3;
    U=exp(q*t)*B;
    high=edgeFT(U,t,hi,right);low=edgeFT(U,t,lo,left);
    terms(n)=simplify(high-low,'Steps',12);
    if isequal(b,sym(0))
        c0=subs(P,t,0);c1=subs(diff(P,t),t,0);c2=diff(P,t,2)/2;
        primitive=c0*t+c1*t^2/2+c2*t^3/3;
        areas(n)=edgeFT(primitive,t,hi,right)-edgeFT(primitive,t,lo,left);
    else
        areas(n)=subs(terms(n),w,0);
    end
    symbol=['F_{' ix '}'];bounds=['_{' tx(lo) '}^{' tx(hi) '}'];
    block={['#Interval ' ix],...
        [symbol '=\int' bounds '\left(' tx(f) '\right)e^{-j\omega t}\,dt'],...
        ['q=' tx(q) ',\quad P(t)=' tx(P)],...
        [symbol '=\int' bounds 'P(t)e^{qt}\,dt']};
    if has(P,t)
        block=[block {'!Integrate by parts until the remaining derivative vanishes.',...
            '\int P e^{qt}\;dt=e^{qt}\left(\frac{P}{q}-\frac{P''}{q^2}+\frac{P''''}{q^3}\right)'}]; %#ok<AGROW>
    end
    block{end+1}=[symbol '=\left[e^{qt}\left(' tx(subs(B,w,1i*(sym('q')-b))) '\right)\right]' bounds]; %#ok<AGROW>
    if left || right
        block{end+1}='!The exponential decays faster than any polynomial at the infinite endpoint.'; %#ok<AGROW>
    end
    work=[work block {[symbol '=\left(' tx(high) '\right)-\left(' tx(low) '\right)'],...
        [symbol '=' tx(terms(n))]}]; %#ok<AGROW>
end
preview{end+1}='!Zero elsewhere. Endpoint values do not change the integral.';
dc=simplify(sum(areas));
F=sum(terms);
if N<=3,F=simplify(F,'Steps',25);end
ids=arrayfun(@(n)sprintf('F_{%d}',n),1:N,'UniformOutput',false);
work=[work {'#Combine the intervals',['F(\omega)=' strjoin(ids,'+')]}];
if N==1 && ~has(rows(1).f,t) && ~left && ~right
    d=(hi-lo)/2;c=(hi+lo)/2;
    F=simplify(2*f*sin(w*d)*exp(-1i*c*w)/w);
    work=[work {['d=\frac{u-l}{2}=' tx(d) ',\qquad c=\frac{u+l}{2}=' tx(c)],...
        '!Here l and u are the lower and upper limits. Combine the two endpoint exponentials.',...
        'e^{jx}-e^{-jx}=2j\sin x',...
        ['F(\omega)=\left(' tx(2*f*d) '\right)e^{' tx(-1i*c*w) '}\,\mathrm{sinc}\left(' tx(w*d) '\right)']}];
elseif N<=3
    [R,I]=cartFT(F);
    if isequal(I,sym(0)),F=R;elseif isequal(R,sym(0)),F=1i*I;end
end
work=[work {['F(\omega)=' tx(F)],'!At zero frequency the exponential is 1. Use the signed area even if the formula gives 0/0.',...
    ['F(0)=\int_{-\infty}^{\infty} f(t)\,dt=' tx(dc)]}];
end

function [P,b]=decomposeFT(f,t,tag)
b=sym(0);
ex=findSymType(f,'exp');
for i=1:numel(ex)
    if has(ex(i),t)
        b=simplify(diff(ex(i),t)/ex(i));
        break
    end
end
P=simplify(f*exp(-b*t));
if has(b,t) || ~isequal(simplify(diff(P,t,3)),sym(0))
    error('FT:Shape','%s supports one real polynomial through degree 2 times one exponential exp(b*t). Split at any corner.',tag);
end
end

function y=edgeFT(g,t,x,infinite)
if infinite,y=sym(0);else,y=subs(g,t,x);end
end

function [re,im]=cartFT(F)
re=real(F);im=imag(F);
if length(char(F))<=110
    re=simplify(re,'Steps',20);im=simplify(im,'Steps',20);
end
end

function lines=parityChecks(k,re,im,w,dc)
zr=isequal(re,sym(0));zi=isequal(im,sym(0));
lines={'#Symmetry'};
if k==1
    lines{end+1}='!The signal is real. Cosine is even and sine is odd, so opposite times can cancel.';
    lines{end+1}='F(-\omega)=\overline{F(\omega)}';
    if zr && zi
        lines{end+1}='!Zero signal. Both even and odd.';
    elseif zi
        lines{end+1}='!Even signal. Real, even spectrum. The sine integral vanishes.';
        lines{end+1}='F=2\int_0^\infty f(t)\cos(\omega t)\,dt';
    elseif zr
        lines{end+1}='!Odd signal. Imaginary, odd spectrum. The cosine integral vanishes.';
        lines{end+1}='F=-2j\int_0^\infty f(t)\sin(\omega t)\,dt';
    else
        lines{end+1}='!Both parts remain. If neither vanishes identically, the signal is neither even nor odd.';
    end
else
    evenR=zeroFT(subs(re,w,-w)-re);oddI=zeroFT(subs(im,w,-w)+im);
    if evenR && oddI
        lines{end+1}='F(-\omega)=\overline{F(\omega)}';
        if zr && zi
            lines{end+1}='!Zero spectrum. Both even and odd.';
        elseif zi
            lines{end+1}='!Real, even spectrum. Its inverse is real and even when it exists.';
        elseif zr
            lines{end+1}='!Imaginary, odd spectrum. Its inverse is real and odd when it exists.';
        else
            lines{end+1}='!Even real part and odd imaginary part. If both are nonzero functions, a real inverse has neither parity.';
        end
    else
        lines{end+1}='!Conjugate symmetry was not established. Do not assume the inverse is real.';
    end
end
if ~isempty(dc),lines{end+1}=['F(0)=' tx(dc)];end
end

function tf=zeroFT(x)
tf=isequal(x,sym(0)) || isequal(simplify(x,'Steps',20),sym(0));
end

function [status,checks,echo]=compareFT(targets,labels,raw,w,polarParts)
status='';checks={};echo={};scores=[];
for k=1:numel(targets)
    if isempty(raw{k}),continue;end
    label=labels{k};
    if strcmp(label,'g(t)')
        if ~isempty(regexp(raw{k},'\<w\>','once')),error('FT:Guess','Use t in your inverse g(t).');end
        body=regexprep(raw{k},'\<t\>','w');
        guess=subs(readFT(body,'w','Your g(t)'),sym('w','real'),w);
    else
        guess=readFT(raw{k},'w',['Your ' label]);
    end
    if ~ismember(label,{'F','G','g(t)','H'}) && ~zeroFT(imag(guess)) && ~isAlways(imag(guess)==0,'Unknown','false')
        error('FT:Part','Your %s must be a real coefficient. Omit the factor j.',label);
    end
    echo=[echo {['#Your ' label ' (optional)'],tx(guess)}]; %#ok<AGROW>
    note='!Difference = your expression minus the calculated one, with removable limits understood.';
    undefined=false;
    if strcmp(label,'phase')
        % Compare reconstructed complex values. This respects whole turns
        % and excludes points where the zero vector has no direction.
        undefined=isequal(polarParts(1),sym(0));
        d=simplify(polarParts(1)*(cos(guess)+1i*sin(guess))-polarParts(2),'Steps',35);
        note='!Compare the reconstructed complex value with F wherever magnitude is nonzero. Whole turns give the same phase.';
    else
        d=simplify(guess-targets{k},'Steps',30);
    end
    score=2;detail={};
    if undefined
        detail={'!The spectrum vanishes everywhere. There is no phase to compare.'};
    elseif zeroFT(d) || isAlways(d==0,'Unknown','false')
        score=1;detail={'!The symbolic difference simplifies to zero.'};
    else
        % A single exact counterexample disproves an identity. Agreement
        % at sample points alone can never establish correctness.
        vars=symvar(d);
        for n=1:4
            vals=sym((1:numel(vars))+n);
            vals(ismember(vars,w))=sym((-1)^n*n)/2;
            z=d;
            if ~isempty(vars),z=subs(d,vars,vals);end
            try
                if isfinite(double(z)) && isAlways(z~=0,'Unknown','false')
                    score=3;detail={'!A nonzero difference disproves agreement as an identity.'};
                    if ~isempty(vars)
                        args=arrayfun(@(i)[tx(vars(i)) '=' tx(vals(i))],1:numel(vars),'UniformOutput',false);
                        detail{end+1}=strjoin(args,',\\quad '); %#ok<AGROW>
                    end
                    detail{end+1}=['\Delta=' tx(z)];break %#ok<AGROW>
                end
            catch
                % A singular or undecidable probe supplies no verdict.
            end
        end
        if score==2,detail={'!No proof or exact counterexample. Compare the expressions by hand.'};end
    end
    scores(end+1)=score; %#ok<AGROW>
    choices={'Correct','Inconclusive','Incorrect'};
    checks=[checks {['#Your ' label '   /   ' choices{score}],note} detail]; %#ok<AGROW>
end
if ~isempty(scores),status=choices{max(scores)};end
end

function s=tx(x)
s=strrep(latex(x),'\mathrm{heaviside}','H');
s=strrep(s,'\mathrm{i}','j');
s=strrep(s,'\mathrm{1i}','j');
s=regexprep(s,'(?<![a-zA-Z\\])i(?![a-zA-Z])','j');
s=regexprep(s,'(?<![\d.])1\{\}j','j');
s=strrep(s,'{}j','j');
s=strrep(s,'w\,j','j\omega ');
s=regexprep(s,'w\\,(\d+)j','$1j\\omega ');
s=regexprep(s,'(?<![a-zA-Z\\])w(?![a-zA-Z])','\\omega ');
s=strrep(s,'w_{0}','\omega_0');
s=strrep(s,'w_0','\omega_0');
s=strrep(s,'t\,j','jt');
s=regexprep(s,'t\\,(\d+)j','$1jt');
s=strtrim(s);
end

function out=readFT(raw,kind,label)
% Recursive, scalar arithmetic only. No workspace lookup or evaluation.
raw=strtrim(raw);
if isempty(raw),error('FT:Missing','%s is empty.',label);end
if strcmp(kind,'bound') && any(strcmpi(raw,{'Inf','+Inf','-Inf'}))
    out=sym(Inf);if raw(1)=='-',out=-out;end
    return
end
if length(raw)>420 || ~isempty(regexp(raw,'[^a-zA-Z\d\s.,+*/^()-]','once'))
    error('FT:Syntax','%s needs a short scalar formula using * for products and ^ for powers.',label);
end
if strcmp(kind,'w'),raw=strrep(raw,'atan2','atanTwo');end
if contains(raw,',') && ~contains(raw,'atanTwo'),error('FT:Syntax','%s. Use a decimal point for decimals.',label);end
tokens=regexp(raw,'w0|[a-zA-Z]+|(?:\d+\.?\d*|\.\d+)|\S','match');
tokens{end+1}='';pos=1;
try
    out=addTerms();
    if pos<numel(tokens),error('FT:Parse','Check parentheses and use * for multiplication.');end
    if ~isempty(regexp(char(out),'NaN|Inf|undefined','once'))
        error('FT:Parse','Division by zero or a nonfinite value.');
    end
    if ~strcmp(kind,'w') && ~zeroFT(imag(out))
        error('FT:Parse','Use a real value.');
    end
catch err
    msg='Check the formula, signs, powers and parentheses.';
    if strcmp(err.identifier,'FT:Parse'),msg=err.message;end
    error('FT:Field','%s. %s',label,msg);
end
    function x=addTerms()
        x=factors();
        while any(strcmp(tokens{pos},{'+','-'}))
            op=tokens{pos};pos=pos+1;y=factors();
            if op=='+',x=x+y;else,x=x-y;end
        end
    end
    function x=factors()
        x=signedPower();
        while any(strcmp(tokens{pos},{'*','/'}))
            op=tokens{pos};pos=pos+1;y=signedPower();
            if op=='*',x=x*y;else,x=x/y;end
        end
    end
    function x=signedPower()
        if any(strcmp(tokens{pos},{'+','-'}))
            minus=strcmp(tokens{pos},'-');pos=pos+1;x=signedPower();
            if minus,x=-x;end
            return
        end
        x=atom();
        if strcmp(tokens{pos},'^')
            pos=pos+1;y=signedPower();
            if ~isempty(symvar(y)) || ~isAlways(abs(y)<=24,'Unknown','false') || ~isequal(y,round(y))
                error('FT:Parse','Use integer powers from -24 to 24 and exp(...) for exponentials.');
            end
            x=x^y;
        end
    end
    function x=atom()
        token=tokens{pos};pos=pos+1;
        switch token
            case '('
                x=addTerms();closing();
            case {'exp','cos','sin','sinc'}
                if ~strcmp(tokens{pos},'('),error('FT:Parse','Parenthesize function arguments.');end
                pos=pos+1;arg=addTerms();closing();
                switch token
                    case 'exp',x=exp(arg);
                    case 'sin',x=sin(arg);
                    case 'cos',x=cos(arg);
                    case 'sinc'
                        if isequal(arg,sym(0)),x=sym(1);else,x=sin(arg)/arg;end
                end
            case {'H','heaviside'}
                if ~strcmp(kind,'w') || ~strcmp(tokens{pos},'('),error('FT:Parse','Use H(argument) for a unit step.');end
                pos=pos+1;arg=addTerms();closing();
                if ~zeroFT(imag(arg)),error('FT:Parse','Step argument must be real.');end
                x=heaviside(arg);
            case {'abs','sqrt','atan','atanTwo','sign'}
                if ~strcmp(kind,'w'),error('FT:Parse','Use this function in spectra only.');end
                if ~strcmp(tokens{pos},'('),error('FT:Parse','Parenthesize function arguments.');end
                pos=pos+1;arg=addTerms();
                switch token
                    case 'sqrt',x=sqrt(arg);
                    case 'abs',x=abs(arg);
                    case 'atan',x=atan(arg);
                    case 'sign',x=sign(arg);
                    case 'atanTwo'
                        if ~strcmp(tokens{pos},','),error('FT:Parse','Use atan2(y,x) with real arguments.');end
                        pos=pos+1;other=addTerms();
                        if ~zeroFT(imag(arg)) || ~zeroFT(imag(other)),error('FT:Parse','Both atan2 inputs must be real.');end
                        x=atan2(arg,other);
                end
                closing();
            case 'pi'
                x=sym(pi);
            case {'t','w'}
                if ~strcmp(token,kind),error('FT:Parse','Unexpected variable. Use t in the signal and w in the spectrum.');end
                x=sym(token,'real');
            case {'i','j'}
                if ~strcmp(kind,'w'),error('FT:Parse','Use j only in frequency expressions.');end
                x=sym(1i);
            case {'a','T','alpha'},x=sym(token,'positive');
            case {'A','C','b','d','w0'},x=sym(token,'real');
            otherwise
                if isempty(regexp(token,'^(\d+\.?\d*|\.\d+)$','once'))
                    error('FT:Parse','Use numbers, pi, A, C, b, d, w0, a, T, alpha, t or w and exp, cos, sin or sinc. Check missing factors.');
                end
                x=str2sym(token);
        end
    end
    function closing()
        if ~strcmp(tokens{pos},')'),error('FT:Parse','Missing closing parenthesis or multiplication sign.');end
        pos=pos+1;
    end
end

function drawFT(ax,section,scale,data)
% Evaluate exact, continuous formulas only. No sampled-signal normalization.
ink=[.08 .15 .24]; lineColor=[.005 .39 .36];
cla(ax);hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,...
    'FontUnits','pixels','FontSize',13*scale,'Box','on');
items=data.F;
if data.k==1
    r=data.rows;
    items=[items r.f r.lo r.hi];
end
vars=symvar(items);
names=arrayfun(@char,vars,'UniformOutput',false);
param=~ismember(names,{'t','w'});
v=vars(param);
if ~isempty(v)
    items=subs(items,v,ones(size(v)));
end
W=double(data.W);
if data.k==1
    n=numel(r);
    f=items(2:n+1);
    lo=double(items(n+2:2*n+1));hi=double(items(2*n+2:end));
    b=[r.b];if ~isempty(v),b=subs(b,v,ones(size(v)));end
    rates=abs(double(b));
    if isinf(W)
        widths=hi-lo;
        W=max([8*pi./widths(isfinite(widths)) 6*rates]);
        if isempty(W) || W<=0,W=8;end
    end
elseif isinf(W)
    W=8;
end
if data.k==1 && section==1
    desc='Time signal';xlabel(ax,'t (s)');ylabel(ax,'f(t)  (signal units)');
    left=~isfinite(lo);right=~isfinite(hi);
    rates(rates==0)=1; % Fallback scale for a zero tail.
    lo(left & right)=-4.5./rates(left & right);
    hi(left & right)=4.5./rates(left & right);
    lo(left)=hi(left)-9./rates(left);
    hi(right)=lo(right)+9./rates(right);
    d=.09*(hi(end)-lo(1));
    limits=[lo(1)-d hi(end)+d];xlim(ax,limits);
    vals=0;xold=limits(1);yold=0;
    for k=1:n
        x=linspace(lo(k),hi(k),801);
        y=real(ftPlotValues(f(k),x));
        if ~left(k)
            if lo(k)>xold
                plot(ax,[xold lo(k)],[0 0],'Color',lineColor,'LineWidth',2);
                ftPlotJump(ax,xold,yold,0,lineColor);yold=0;
            end
            ftPlotJump(ax,lo(k),yold,y(1),lineColor);
        end
        plot(ax,x,y,'Color',lineColor,'LineWidth',2);
        vals=[vals min(y) max(y)]; %#ok<AGROW>
        xold=hi(k);yold=y(end);
    end
    if ~right(end)
        plot(ax,[xold limits(2)],[0 0],'Color',lineColor,'LineWidth',2);
        ftPlotJump(ax,xold,yold,0,lineColor);
    end
    ftPlotRange(ax,vals);
else
    j=section-(data.k==1);
    titles={'Real part','Imaginary part','Magnitude','Principal phase'};
    labels={'Re F(\omega)','Im F(\omega)','|F(\omega)|','arg F(\omega) (rad)'};
    desc=titles{j};xlabel(ax,'\omega (rad/s)');
    x=linspace(-W,W,4001);mid=(numel(x)+1)/2;x(mid)=0;
    if ~isempty(data.zeroStep)
        step=data.zeroStep;
        if ~isempty(v),step=subs(step,v,ones(size(v)));end
        step=double(step);nZeros=floor(W/step);
        if nZeros>0 && nZeros<=250
            roots=step*[-nZeros:-1 1:nZeros];
            x=unique([x roots]);mid=find(x==0,1);
        end
    end
    z=ftPlotValues(items(1),x);
    if ~isempty(data.dc)
        dc=data.dc;if ~isempty(v),dc=subs(dc,v,ones(size(v)));end
        z(mid)=double(dc);
    end
    z(~isfinite(z))=NaN;
    tol=1e-11*max(abs(z),[],'omitnan');
    z(abs(imag(z))<=tol)=real(z(abs(imag(z))<=tol));
    z(abs(real(z))<=tol)=1i*imag(z(abs(real(z))<=tol));
    if j==4
        y=angle(z);y(abs(z)<=tol)=NaN;
        y([false abs(diff(y))>3])=NaN; % No lines across phase jumps.
        ylim(ax,[-1.16 1.16]*pi);yticks(ax,(-2:2)*pi/2);
        yticklabels(ax,{'-\pi','-\pi/2','0','\pi/2','\pi'});
        ylabel(ax,labels{j});
        if ~any(isfinite(y))
            text(ax,0,0,'Phase undefined','HorizontalAlignment','center','Color',ink);
        end
    else
        curves={real(z),imag(z),abs(z)};y=curves{j};
        ylabel(ax,[labels{j} '  (unit \cdot s)']);ftPlotRange(ax,y);
    end
    xlim(ax,1.05*[-W W]);plot(ax,x,y,'Color',lineColor,'LineWidth',2);
    if j==3 && exist('roots','var') && nZeros<=22
        plot(ax,roots,zeros(size(roots)),'o','Color',lineColor,'MarkerFaceColor','white','MarkerSize',5);
    end
end
if ~isempty(v)
    desc={desc,['Illustration with ' strjoin(names(param),' = ') ' = 1']};
end
title(ax,desc,'Color',ink);hold(ax,'off');
end

function y=ftPlotValues(expr,x)
if isempty(symvar(expr))
    y=repmat(double(expr),size(x));
else
    fn=matlabFunction(expr);y=fn(x);
end
end

function ftPlotJump(ax,x,a,b,c)
if abs(a-b)>1e-12*max(abs([a b]))
    plot(ax,[x x],[a b],':o','Color',c,'MarkerSize',5,'MarkerFaceColor','white');
end
end

function ftPlotRange(ax,y)
y=[0 y(isfinite(y))];lo=min(y);hi=max(y);
pad=.09*(hi-lo);if pad==0,pad=1;end
ylim(ax,[lo-pad hi+pad]);
end



function [r,status,extra,proposed]=polarFT(r,F,R,I,w,dc,raw)
% Each frequency is a point in the complex plane. Preserve principal angles.
zr=isequal(R,sym(0));zi=isequal(I,sym(0));
z=sym(0);p=sym(pi);nanval=sym(NaN);
if zi
    M=abs(R);
elseif zr
    M=abs(I);
else
    M=sqrt(R^2+I^2);
end
if length(char(F))<=110,M=simplify(M,'Steps',25);end
r.magnitude=M;
len={'#Magnitude','M=\sqrt{R^2+I^2}',...
    ['M=\sqrt{\left(' tx(R) '\right)^2+\left(' tx(I) '\right)^2}'],...
    ['M=' tx(M)]};
angleWork={'#Phase in radians','\theta=\mathrm{atan2}(I,R),\qquad M>0',...
    ['\theta=\mathrm{atan2}\left(' tx(I) ',' tx(R) '\right)']};
if zr && zi
    phase=nanval;ansPhase={'!Phase is undefined at every frequency.'};
    angleWork={'#Phase in radians','!The origin has no direction.'};
elseif zi
    if isAlways(R>=0,'Unknown','false')
        ansPhase={'\theta=0\quad (R>0)'};
    elseif isAlways(R<=0,'Unknown','false')
        ansPhase={'\theta=\pi\quad (R<0)'};
    else
        ansPhase={'\theta=0\quad (R>0),\qquad\theta=\pi\quad (R<0)'};
    end
    phase=piecewise(R>0,z,R<0,p,nanval);
    angleWork=[angleWork {'!A positive real value points right. A negative real value points left.'}];
elseif zr
    phase=piecewise(I>0,p/2,I<0,-p/2,nanval);
    ansPhase={'\theta=\pi/2\quad (I>0),\qquad\theta=-\pi/2\quad (I<0)'};
    angleWork=[angleWork {'!The sign of the imaginary part selects the upward or downward direction.'}];
elseif isAlways(R>0,'Unknown','false')
    ratio=simplify(I/R,'Steps',18);
    phase=atan(ratio);
    ansPhase={['\theta=' tx(phase)]};
    angleWork=[angleWork {'!The real part is positive, so the ordinary arctangent gives the correct quadrant.',...
        ['\frac{I}{R}=' tx(ratio)]}];
else
    phase=piecewise(M==0,nanval,atan2(I,R));
    ansPhase={['\theta=\mathrm{atan2}\left(' tx(I) ',' tx(R) '\right)']};
    angleWork=[angleWork {'!Use the signs of both coordinates. An ordinary arctangent can miss a half-turn.'}];
end
r.phase=phase;
proposed={};
if length(tx(R))+length(tx(I))>118
    % Keep nested long sums intact. Put the expanded coordinates after
    % the input instead of interrupting a sum to define a subexpression.
    r.answer={'|F(\omega)|=\sqrt{R^2+I^2}',...
        '\theta=\mathrm{atan2}(I,R)',...
        'R=\mathrm{Re}\,F,\qquad I=\mathrm{Im}\,F'};
    coords={['R=' tx(R)],['I=' tx(I)]};
    proposed=[{'#Coordinates used above'} coords];
    len=[{'#Magnitude'} coords {'M=\sqrt{R^2+I^2}'}];
    angleWork=[{'#Phase in radians'} coords ...
        {'!Use the signs of both components to select the quadrant.'}];
    ansPhase={'\theta=\mathrm{atan2}(I,R),\qquad M>0'};
else
    r.answer=[{['|F(\omega)|=' tx(M)]} ansPhase];
end
if ~(zr && zi)
    angleWork=[angleWork ansPhase {'F(\omega)=M e^{j\theta}','!At a zero of F the angle is undefined.'}];
    r.answer{end+1}='!Phase in radians, undefined wherever magnitude is zero.';
end
r.phase0=nanval;
if isequal(dc,z)
    origin='!At zero frequency the magnitude is zero and phase is undefined.';
elseif isAlways(abs(dc)>0,'Unknown','false')
    r.phase0=atan2(imag(dc),real(dc));
    origin=['M(0)=' tx(abs(dc)) ',\qquad\theta(0)=' tx(r.phase0)];
else
    r.phase0=piecewise(abs(dc)==0,nanval,atan2(imag(dc),real(dc)));
    origin=['M(0)=' tx(abs(dc)) ',\qquad\theta(0)=\arg F(0)\quad (M(0)>0)'];
end
r.answer{end+1}=origin;
r.working=[r.working len angleWork];
[status,extra,echo]=compareFT({M,phase},{'magnitude','phase'},raw,w,[M F]);
proposed=[echo proposed];
end

function [step,marks]=axisFT(F,w,dc)
% Certify a sinc or squared-sinc identity before enumerating its zeros.
step=[];marks={};
if isequal(F,sym(0))
    marks={'#Axis intersections','!The magnitude is zero everywhere.'};return
end
if isequal(dc,sym(0)) || length(char(F))>130,return;end
s=findSymType(F,'sin');c=findSymType(F,'cos');
if numel(s)+numel(c)~=1,return;end
if isempty(s),term=c;else,term=s;end
child=children(term);if iscell(child),arg=child{1};else,arg=child(1);end
b=simplify(arg/w);
if has(b,w) || ~isAlways(abs(b)>0,'Unknown','false'),return;end
b=abs(b);
if isempty(s)
    if ~zeroFT(F-2*dc*(1-cos(b*w))/(b*w)^2),return;end
    b=b/2;power=2;
else
    u=sin(b*w)/(b*w);
    if zeroFT(F-dc*u),power=1;
    elseif zeroFT(F-dc*u^2),power=2;
    else,return
    end
end
step=simplify(sym(pi)/b);
marks={'#Axis intersections',['M(0)=|F(0)|=' tx(abs(dc))],...
    ['F(\omega)=\left(' tx(dc) '\right)\mathrm{sinc}^{' num2str(power) '}\left(' tx(b*w) '\right)'],...
    '!With nonzero scale the sine vanishes at nonzero integer multiples of pi. At the origin use continuity.',...
    ['\omega_n=n\left(' tx(step) '\right),\qquad n=\pm 1,\pm 2,\ldots'],...
    '!These are the magnitude zeros in rad/s. Phase is undefined at each zero.'};
end

function [parts,inputs]=linearInputsFT(body,t,w)
% Preserve the written order of the terms, even when two cancel.
rows=regexp(strtrim(body),'[;\r\n]+','split');
parts={};inputs={};
for j=1:numel(rows)
    raw=strtrim(rows{j});
    if isempty(raw),continue;end
    if contains(raw,'|')
        parts{end+1}=raw;inputs{end+1}=[]; %#ok<AGROW>
        continue
    end
    raw=regexprep(raw,'^\s*f\s*\(\s*t\s*\)\s*=\s*','');
    raw=strrep(strrep(raw,char(8722),'-'),char(215),'*');
    % Common handwritten products, e.g. 3exp(-2t)H(t).
    raw=regexprep(raw,'([\d)])\s*(?=(?:exp|abs|H|heaviside)\s*\(|t\>)','$1*');
    depth=cumsum((raw=='(')-(raw==')'));
    if isempty(depth) || depth(end)~=0 || any(depth<0) || any(depth>24) || numel(raw)>1600
        error('FT:Signal','Line %d. Check the parentheses or put each term on its own line.',j);
    end
    starts=1;
    for k=reshape(find(depth==0 & ismember(raw,'+-')),1,[])
        prev=find(~isspace(raw(1:k-1)),1,'last');
        if ~isempty(prev) && ~ismember(raw(prev),'+-*/^'),starts(end+1)=k;end %#ok<AGROW>
    end
    starts(end+1)=numel(raw)+1; %#ok<AGROW>
    k=1;
    while k<numel(starts)
        if numel(parts)>=16,error('FT:Rows','Use at most 16 terms in f(t).');end
        label=sprintf('Signal line %d, term %d',j,k);
        x=mathTimeFT(raw(starts(k):starts(k+1)-1),t,w,label);
        gates=findSymType(x,'heaviside');
        % Also recognise an unbracketed pair H(t+d)-H(t-d).
        if isscalar(gates) && ~isequal(gates,heaviside(t)) && ~isequal(gates,heaviside(-t)) && k+2<=numel(starts)
            x=x+mathTimeFT(raw(starts(k+1):starts(k+2)-1),t,w,label);
            k=k+1;
        end
        try
            group=signalGroupFT(x,t);
        catch
            error('FT:Signal',['%s. Use a decaying exponential such as exp(-2*t)*H(t), exp(2*t)*H(-t), ' ...
                'exp(-2*abs(t)), or a centred pulse such as 3*(H(t+2)-H(t-2)). Check signs and parentheses.'],label);
        end
        for n=1:numel(group)
            q=group{n};parts{end+1}=q(1:3);inputs{end+1}=q{4}; %#ok<AGROW>
        end
        k=k+1;
    end
end
end

function group=signalGroupFT(x,t)
% Try one transform pair first so a pulse stays together. Distribute a
% common scalar or step across a parenthesized sum only if needed.
if isequal(x,sym(0)),group={{sym(0),'both',sym(1),x}};return;end
try
    [c,shape,b]=matchSignalFT(x,t);
    group={{c,shape,b,x}};
catch err
    % Use only products and sums for distribution. Do not expand powers.
    if isSymType(x,'plus')
        xs=children(x);
    elseif isSymType(x,'times')
        fs=children(x);xs={};
        if ~iscell(fs),fs=num2cell(fs);end
        for j=1:numel(fs)
            if isSymType(fs{j},'plus') && has(fs{j},t)
                xs=children(fs{j});if ~iscell(xs),xs=num2cell(xs);end
                fs(j)=[];rest=prod([fs{:}]);
                for i=1:numel(xs),xs{i}=rest*xs{i};end
                break
            end
        end
    else
        rethrow(err);
    end
    if ~iscell(xs),xs=num2cell(xs);end
    if isempty(xs) || numel(xs)>16,rethrow(err);end
    group=cell(size(xs));
    for n=1:numel(xs)
        [c,shape,b]=matchSignalFT(xs{n},t);
        group{n}={c,shape,b,xs{n}};
    end
end
end

function [F,dc,work,preview,base]=linearFT(body,t,w)
% A row is a whole scaled signal. Rows may overlap and are added pointwise.
[parts,inputs]=linearInputsFT(body,t,w);
N=numel(parts);
if N<1 || N>16
    error('FT:Rows','Enter 1 to 16 terms, for example 3*exp(-2*t)*H(t)+exp(-4*abs(t)).');
end
total=['\sum_{n=1}^{' num2str(N) '}'];
preview={'#What MATLAB read',['f(t)=' total 'f_n(t)'],...
    '!Add all rows, including overlaps. Each row is zero outside its stated support. Time in seconds.'};
work={'#Linearity','F(\omega)=\int_{-\infty}^{\infty} f(t)e^{-j\omega t}\,dt',...
    ['\mathcal{F}\left\{' total ' c_n g_n(t)\right\}=' total ' c_n G_n(\omega)'],...
    '!Apply the transform pair to each shape. Keep its signed scale when adding the complex spectra.'};
terms=sym(zeros(1,N));areas=terms;
for n=1:N
    id=num2str(n);tag=['Term ' id];
    if iscell(parts{n})
        [c,shape,b]=parts{n}{:};
    else
        p=strsplit(parts{n},'|','CollapseDelimiters',false);
        if numel(p)~=3
            error('FT:Row','%s needs a formula or scale | shape | rate or half-width.',tag);
        end
        c=readFT(p{1},'number',[tag ' scale']);
        shape=lower(strtrim(p{2}));
        if ~ismember(shape,{'right','left','both','box'})
            error('FT:Shape','%s needs right, left, both or box as its middle entry.',tag);
        end
        b=readFT(p{3},'number',[tag ' rate or half-width']);
    end
    name='rate';param='b';unit='\mathrm{s}^{-1}';
    if strcmp(shape,'box'),name='half-width';param='d';unit='\mathrm{s}';end
    if ~isAlways(b>0,'Unknown','false')
        error('FT:Positive','%s %s must be strictly positive for all allowed parameter values.',tag,name);
    end
    switch shape
        case 'right'
            signal=c*exp(-b*t);support='t\geq 0';
            pair='e^{-bt}H(t)\longleftrightarrow\frac{1}{b+j\omega}';
            G=1/(b+1i*w);area=1/b;
        case 'left'
            signal=c*exp(b*t);support='t\leq 0';
            pair='e^{bt}H(-t)\longleftrightarrow\frac{1}{b-j\omega}';
            G=1/(b-1i*w);area=1/b;
        case 'both'
            signal=c*exp(-b*abs(t));support='-\infty<t<\infty';
            pair='e^{-b|t|}\longleftrightarrow\frac{1}{b+j\omega}+\frac{1}{b-j\omega}=\frac{2b}{b^2+\omega^2}';
            G=2*b/(b^2+w^2);area=2/b;
        case 'box'
            signal=c;support=['|t|\leq ' tx(b)];
            pair='\mathbf{1}_{|t|\leq d}\longleftrightarrow 2d\,\mathrm{sinc}(\omega d)';
            G=2*sin(w*b)/w;area=2*b;
    end
    if nargout>4
        base=struct('shape',shape,'c',c,'b',b,'signal',signal,'pair',pair,'support',support);
    end
    terms(n)=c*G;areas(n)=c*area;
    shown=inputs{n};
    if ~isempty(shown) && isequal(shown,sym(0))
        preview{end+1}=['f_{' id '}(t)=0']; %#ok<AGROW>
        work=[work {['#' tag '  /  Zero signal'],['F_{' id '}(\omega)=0']}]; %#ok<AGROW>
        continue
    end
    if isempty(shown),shown=signal;end
    preview{end+1}=['f_{' id '}(t)=' tx(shown) ',\quad ' support]; %#ok<AGROW>
    symF=['F_{' id '}'];
    kinds={'right','left','both','box'};titles={'Right-sided exponential','Left-sided exponential','Two-sided exponential','Centred pulse'};
    work=[work {['#' tag '  /  ' titles{strcmp(kinds,shape)}],pair,...
        ['c_{' id '}=' tx(c) ',\qquad ' param '=' tx(b) '\,' unit],...
        [symF '(\omega)=\left(' tx(c) '\right)\left(' tx(G) '\right)'],...
        [symF '(\omega)=' tx(terms(n)) ',\qquad ' symF '(0)=' tx(areas(n))]}]; %#ok<AGROW>
end
F=sum(terms);dc=sum(areas);
work=[work {'#Add the transformed signals',['F(\omega)=' total 'F_n(\omega)'],...
    ['F(\omega)=' tx(F)],['F(0)=' total 'F_n(0)=' tx(dc)],...
    '!At zero frequency add the signed areas. For a box use sinc(0) = 1.'}];
end


function r=propertyReportFT(k,v,t,w)
idx=3-(k==6);
if isempty(v{idx}),v{idx}='10';end
W=readFT(v{idx},'number','Plot limit');
if ~isempty(symvar(W)) || ~isAlways(W>0,'Unknown','false') || ~isfinite(double(W))
    error('FT:Width','Plot limit must be a positive number in rad/s.');
end
arg=w;label='G';guess=v{4};generic=false;
switch k
    case 5
        r=applyRulesFT(v,t,w);generic=r.generic;target=r.F;
    case 6
        r=inverseFT(v,t,w,W);target=r.g;arg=t;label='g(t)';guess=v{3};
    case 7
        r=odeRulesFT(v,w);label='H';target=r.F;
end
r.W=W;r.status='Calculated';
if k~=6
    r.preview{end+1}=['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}'];
end
r.preview{end+1}='!t in s, w in rad/s. A, C, b, d, w0 real. a, T and alpha positive.';
r.graphs={};r.plot=[];r.dc=[];
if generic
    if ~isempty(guess),error('FT:Generic','For comparison, supply an explicit base spectrum in w.');end
    r.checks{end+1}='!General pair. Use an explicit base spectrum for plots or comparison.';
else
    [status,extra,proposed]=compareFT({target},{label},{guess},arg);
    if ~isempty(status),r.status=status;end
    r.preview=[r.preview proposed];r.checks=[extra r.checks];
    try
        z=subs(r.F,w,0);
        if ~isempty(regexp(char(z),'Inf|NaN|undefined','once')),z=limit(r.F,w,0);end
        if isempty(regexp(char(z),'Inf|NaN|limit|undefined','once')),r.dc=z;end
    catch
        % A removable singularity can also raise a substitution error.
        try
            z=limit(r.F,w,0);
            if isempty(regexp(char(z),'Inf|NaN|limit|undefined','once')),r.dc=z;end
        catch
        end
    end
    r.graphs={'Magnitude','Phase'};
    if k==6,r.graphs=[{'Signal (real)','Signal (imaginary)'} r.graphs];end
    if k==7 && r.poles
        r.graphs={};
        r.checks{end+1}='!Plots omitted for a singular frequency relation. Keep the undivided equation at real zeros.';
    end
    data=r;r.plot=@(ax,n,scale)plotRulesFT(ax,n,scale,k,data);
end
r.checks=[r.checks {'#Fourier convention',...
    'F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '\mathrm{sinc}(x)=\frac{\sin x}{x},\quad\mathrm{sinc}(0)=1',...
    '!Graphs use 1 for symbols. Phase is modulo 2 pi in radians, undefined at zeros. Use midpoint values at jumps.'}];
end

function r=applyRulesFT(v,t,w)
% Apply each operation to the result of its predecessor, in input order.
spec=regexprep(v{1},'^\s*(f\s*\(\s*t\s*\)|F\s*\(\s*w\s*\))\s*=\s*','');
spec=strrep(spec,char(8722),'-');
fromTime=~contains(spec,'|') && ~isempty(regexp(spec,'\<t\>','once'));
if fromTime,spec=identifyBaseFT(spec,t,w);end
named=contains(spec,'|');r.generic=strcmpi(spec,'F') || strcmpi(spec,'F(w)');
r.preview={'#What MATLAB read'};work={'#Starting pair'};f=[];
if named
    if ~isempty(regexp(spec,'[;\r\n]','once')),error('FT:Base','Enter a single base pair. For a sum start with the whole spectrum in w.');end
    if nnz(spec=='|')==1
        parts=strsplit(spec,'|','CollapseDelimiters',false);
        if ~isempty(regexp(parts{1},'\<w\>','once')),error('FT:Pair','The left side of a pair must use t.');end
        f=subs(readFT(regexprep(parts{1},'\<t\>','w'),'w','Given f(t)'),w,t);
        F=readFT(parts{2},'w','Given F(w)');
        r.preview=[r.preview {'!Your supplied pair, assumed valid.',['f(t)=' tx(f)]}];
        work=[work {'!Using your given pair. Verify it separately if required.',['f(t)=' tx(f)]}];
    else
        [F,~,~,~,p]=linearFT(spec,t,w);
        f=p.signal;
        switch p.shape
            case 'right',f=f*heaviside(t);
            case 'left',f=f*heaviside(-t);
            case 'box',f=f*(heaviside(t+p.b)-heaviside(t-p.b));
        end
        line=['f(t)=' tx(p.signal) ',\quad ' p.support];
        if fromTime && ~strcmp(p.shape,'both')
            r.preview{end+1}=['f(t)=' tx(f)];
            r.preview{end+1}=p.support;
        else
            r.preview{end+1}=line;
        end
        if ~strcmp(p.shape,'both'),r.preview{end+1}='!Zero elsewhere.';end
        work=[work {p.pair,line}];
    end
elseif r.generic
    F=str2sym('F(w)');f=str2sym('f(t)');
    work{end+1}='f(t)\longleftrightarrow F(\omega)';
else
    F=readFT(spec,'w','Given F(w)');
    work{end+1}='!Use the supplied spectrum as a known transform.';
end
r.base=F;r.preview{end+1}=['F(\omega)=' tx(F)];
work{end+1}=r.preview{end};
[ops,question,f]=readTargetFT(v{2},f,F,t,w);
if ~isempty(question)
    r.preview{end+1}=question;
    work{end+1}=question;
end
if isempty(ops) || numel(ops)>12
    error('FT:Rules','Enter 1 to 12 properties, one per line or separated by semicolons.');
end
checks={'#Property checks','!Order matters. Each rule acts on the entire preceding result.'};
titles=cell(1,numel(ops));r.sequence=cell(size(ops));
for n=1:numel(ops)
    pieces=regexp(lower(strtrim(ops{n})),'^([a-z]+)\s*(.*)$','tokens','once');
    tag=sprintf('Property %d',n);
    if isempty(pieces),error('FT:Rule','%s needs a name, for example delay 2.',tag);end
    op=pieces{1};val=pieces{2};
    if ismember(op,{'first','frequency'}),op='freq';end
    if ismember(op,{'second','time'}),op='delay';end
    if strcmp(op,'duality'),op='dual';end
    if ~ismember(op,{'dual','delay','copies','freq','cos','sin','scale','gain','diff'})
        error('FT:Rule','%s. Use delay, copies, freq, cos, sin, diff, gain, scale or dual.',tag);
    end
    if ~strcmp(op,'dual')
        % Keep the case of A and T in scalar expressions.
        raw=strtrim(ops{n});raw=regexprep(raw,'^[a-zA-Z]+\s*','');
        b=readFT(raw,'number',[tag ' parameter']);
        arg=tx(b);
    end
    X=F;lines={};sub='';rule='';u='';note='';
    switch op
        case 'dual'
            if n~=1 || isempty(f) || ~isempty(val)
                error('FT:Dual','Use dual alone as the first step on a named pair, f(t) | F(w), or general F.');
            end
            name='Duality (symmetry)';rule='F(t)\longleftrightarrow 2\pi f(-\omega)';
            sub=['F(t)=' tx(subs(F,w,t))];
            flip=subs(f,t,-w);F=2*sym(pi)*flip;
            lines={['f(-\omega)=' tx(flip)]};
            note='!Reflect the original signal, including its support. Only an even signal keeps its shape.';
            checks{end+1}='!Duality uses the inverse factor and reflection. Two forward transforms give a reflected signal times 2 pi.'; %#ok<AGROW>
        case {'delay','copies'}
            u=['d=' arg '\ \mathrm{s}'];
            if strcmp(op,'delay')
                name='Second shift (time)';rule='x(t-d)\longleftrightarrow e^{-j\omega d}X(\omega)';
                F=exp(-1i*w*b)*X;
                sub=['t-d=' tx(t-b) ',\quad e^{-j\omega d}=' tx(exp(-1i*w*b))];
                checks{end+1}='|Y|=|X|,\quad\arg Y=\arg X-\omega d\quad(\mathrm{mod}\ 2\pi)'; %#ok<AGROW>
                note='!A positive d delays, a negative d advances. Translate every endpoint by d.';
                if n==1 && exist('p','var')
                    switch p.shape
                        case 'box',region=[tx(b-p.b) '\leq t\leq ' tx(b+p.b)];
                        case 'left',region=['t\leq ' arg];
                        case 'right',region=['t\geq ' arg];
                        otherwise,region='-\infty<t<\infty';
                    end
                    lines={['x(t-d)=' tx(subs(p.signal,t,t-b)) ',\quad ' region]};
                    r.preview{end+1}=['\mathrm{After\ shift}\quad ' region];
                end
            else
                name='Second shift and linearity';rule='x(t-d)+x(t+d)\longleftrightarrow (e^{-j\omega d}+e^{j\omega d})X(\omega)';
                F=2*cos(w*b)*X;sub=['2\cos(\omega d)=' tx(2*cos(w*b))];
                note='!Add the two complex phase factors before taking the magnitude.';
            end
        case {'freq','cos','sin'}
            u=['b=' arg '\ \mathrm{rad/s}'];
            M=subs(X,w,w-b);
            sub=['\omega-b=' tx(w-b)];
            if strcmp(op,'freq')
                name='First shift (frequency)';rule='e^{jbt}x(t)\longleftrightarrow X(\omega-b)';
                F=M;note='!Replace every frequency argument. A positive b moves the spectrum to the right.';
            else
                P=subs(X,w,w+b);
                sub=[sub ',\quad \omega+b=' tx(w+b)]; %#ok<AGROW>
                if strcmp(op,'cos')
                    name='Cosine / first shift and linearity';
                    rule='\cos(bt)=\frac{e^{jbt}+e^{-jbt}}{2}';
                    form='Y(\omega)=\frac{X(\omega-b)+X(\omega+b)}{2}';F=(M+P)/2;
                else
                    name='Sine / first shift and linearity';
                    rule='\sin(bt)=\frac{e^{jbt}-e^{-jbt}}{2j}';
                    form='Y(\omega)=\frac{X(\omega-b)-X(\omega+b)}{2j}';F=(M-P)/(2i);
                end
                lines={form,['X(\omega-b)=' tx(M)],['X(\omega+b)=' tx(P)]};
            end
        case 'diff'
            if ~isempty(symvar(b)) || ~isequal(round(b),b) || double(b)<0 || double(b)>12
                error('FT:Order','%s needs a whole derivative order from 0 to 12.',tag);
            end
            name='Time differentiation';u=['n=' arg];rule='D^n x(t)\longleftrightarrow (j\omega)^n X(\omega)';
            sub=['(j\omega)^{' arg '}=' tx((1i*w)^b)];F=(1i*w)^b*X;
            note='!Each derivative contributes one factor of j times frequency. Include jumps in the distributional derivative.';
            checks{end+1}='|Y|=|\omega|^n|X|'; %#ok<AGROW>
            if n==1 && exist('p','var') && double(b)==1
                switch p.shape
                    case {'right','left'}
                        jump=p.c;if strcmp(p.shape,'left'),jump=-jump;end
                        lines={['Dx=' tx(-p.b*(1-2*strcmp(p.shape,'left'))*f) '+\left(' tx(jump) '\right)\delta(t)'],...
                            ['t_0=0,\quad\Delta x=' tx(jump)]};
                        r.preview{end+1}=['t_0=0,\quad\Delta x=' tx(jump)];
                    case 'box'
                        lines={['Dx=\left(' tx(p.c) '\right)\left[\delta(' tx(t+p.b) ')-\delta(' tx(t-p.b) ')\right]']};
                        r.preview{end+1}=['(t_0,\Delta x)=(' tx(-p.b) ',' tx(p.c) '),\quad(' tx(p.b) ',' tx(-p.c) ')'];
                end
            end
        case 'gain'
            name='Linearity (gain)';u=['c=' arg];rule='c\,x(t)\longleftrightarrow c\,X(\omega)';F=b*X;
        case 'scale'
            if ~isAlways(b~=0,'Unknown','false'),error('FT:Scale','Time scale must be nonzero. Use gain for amplitude.');end
            name='Time scaling';u=['c=' arg];rule='x(ct)\longleftrightarrow\frac{1}{|c|}X\left(\frac{\omega}{c}\right)';
            sub=['\omega/c=' tx(w/b) ',\quad 1/|c|=' tx(1/abs(b))];F=subs(X,w,w/b)/abs(b);
    end
    if length(char(F))>1700,error('FT:Length','%s produced a very long expression. Apply fewer properties at once.',tag);end
    title=[num2str(n) '. ' name];titles{n}=name;
    r.preview{end+1}=['!' title];
    if ~isempty(u),r.preview{end+1}=u;end
    page={['#' title],rule,u,['X(\omega)=' tx(X)],note,sub};
    work=[work page(~cellfun('isempty',page)) lines {['Y(\omega)=' tx(F)]}]; %#ok<AGROW>
    r.sequence{n}=F;
end
r.F=F;r.rules=titles;r.working=work;r.checks=checks;
r.answer={['G(\omega)=' tx(F)]};
if isscalar(ops) && exist('p','var') && strcmp(op,'dual')
    switch p.shape
        case 'box',region=['|\omega|<' tx(p.b)];
        case 'left',region='\omega>0';
        case 'right',region='\omega<0';
        otherwise,region='';
    end
    if ~isempty(region)
        r.answer={['G(\omega)=' tx(2*sym(pi)*subs(p.signal,t,-w)) ',\qquad ' region],...
            '!Zero outside. Use the midpoint at a jump.'};
    end
end
end

function r=odeRulesFT(v,w)
% The bilateral transform is assumed to exist. No unilateral IC terms.
eq=v{1};direct=contains(eq,'=');
if direct
    if ~isempty(v{2})
        error('FT:ODE','Leave the second box blank when entering a full equation.');
    end
    if nnz(eq=='=')~=1 || numel(eq)>420
        error('FT:ODE','Enter one equation of up to 420 characters, such as 2y'' + 7y = 3u.');
    end
    eq=strrep(strrep(eq,char(8722),'-'),char(215),'*');
    eq=strrep(strrep(strrep(eq,char(8217),''''),char(8242),''''),char(8243),'''''');
    eq=regexprep(eq,'\s*''\s*','''');
    eq=regexprep(eq,'([yu])\s*\(\s*t\s*\)(''+)','$1$2(t)');
    p=find(eq=='=');
    v{1}=odeSideFT(eq(1:p-1),'y','Left side (y)');
    v{2}=odeSideFT(eq(p+1:end),'u','Right side (u)');
elseif isempty(v{2}) || contains(eq,{'y','u'})
    error('FT:ODE','Enter both sides in the first box, for example 2y'' + 7y = 3u. For lists, give y and u coefficients separately.');
end
[ay,L,A,ly]=operatorFT(v{1},'y',w);
[bu,R,B,ru]=operatorFT(v{2},'u',w);
if zeroFT(A),error('FT:ODE','Output coefficients cannot all be zero.');end
H=B/A;
r.F=H;r.A=A;r.B=B;r.poles=false;
eqn=[ly '=' ru];
r.preview={'#What MATLAB read',eqn};
if ~direct,r.preview{end+1}=['a_y=' tx(ay) ',\quad b_u=' tx(bu)];end
r.preview{end+1}='!Both signals have Fourier transforms on the whole time axis. No initial values. The input u(t) is a general signal.';
r.answer={'!Time differentiation and linearity','Y(\omega)=H(\omega)U(\omega)',...
    ['H(\omega)=\frac{' tx(B) '}{' tx(A) '}'],['\mathrm{For}\quad ' tx(A) '\ne 0']};
r.working={'#Time differentiation',eqn,...
    'D^n y(t)\longleftrightarrow (j\omega)^nY(\omega)',...
    'D^n u(t)\longleftrightarrow (j\omega)^nU(\omega)',...
    '!Keep all terms on their own side. Each derivative contributes a factor of j times frequency.',...
    '#Linearity and substitution',['A(\omega)=' L],['A(\omega)=' tx(A)],...
    ['B(\omega)=' R],['B(\omega)=' tx(B)],...
    ['\left(' tx(A) '\right)Y=\left(' tx(B) '\right)U'],...
    '#Isolate the output','AY=BU,\quad Y=HU,\quad A\ne 0',...
    ['H(\omega)=\frac{B}{A}=\frac{' tx(B) '}{' tx(A) '}']};
r.checks={'#Residual',['A(\omega)H(\omega)-B(\omega)=' tx(simplify(A*H-B))],...
    '!A ratio alone does not establish stability or causality. No unilateral Laplace initial terms enter this relation.'};
if ~isempty(symvar(ay))
    r.checks{end+1}='!For symbolic coefficients check A separately for real zeros before dividing.';
else
    z=roots(double(ay));z=z(abs(real(z))<1e-7*(1+abs(z)));
    if ~isempty(z)
        r.poles=true;
        r.checks=[r.checks {'!Possible excluded frequencies in rad/s, from the original output operator.',...
            ['\omega\approx ' tx(vpa(sym(imag(z).'),6))]}];
    end
end
end

function [c,L,P,eq]=operatorFT(raw,id,w)
if isa(raw,'sym')
    c=raw;N=numel(c);
else
    if isempty(raw) || ~isempty(regexp(raw,'(^,|,\s*,|,$)','once'))
        error('FT:ODE','Enter all %s coefficients in descending order. Use 0 for missing terms.',id);
    end
    items=regexp(regexprep(raw,'^\[(.*)\]$','$1'),'[,\s]+','split');N=numel(items);
    if N>7,error('FT:ODE','Use at most 7 coefficients for %s (through order 6).',id);end
    c=sym(zeros(1,N));
    for m=1:N,c(m)=readFT(items{m},'number',sprintf('%s coefficient %d',id,m));end
end
terms={};weights={};P=sym(0);
for m=1:N
    k=N-m;b=c(m);
    if zeroFT(b),continue;end
    P=P+b*(1i*w)^k;
    sign='+';if isempty(terms),sign='';end
    if isAlways(b<0,'Unknown','false'),sign='-';b=-b;end
    coeff=tx(b);
    if contains(coeff,'+') || contains(coeff,'-'),coeff=['\left(' coeff '\right)'];end %#ok<AGROW>
    a=coeff;if isequal(b,sym(1)),a='';end
    y=[id '(t)'];p=coeff;
    if k>0
        power=['^{' num2str(k) '}'];
        y=[id '^{(' num2str(k) ')}(t)'];
        if k==1,y=[id '^{\prime}(t)'];power='';end
        p=[a '(j\omega)' power];
    end
    terms{end+1}=[sign a y];weights{end+1}=[sign p]; %#ok<AGROW>
end
eq=strjoin(terms,'');L=strjoin(weights,'');
if isempty(eq),eq='0';L='0';end
end

function c=odeSideFT(x,id,label)
% Read sums of constant multiples of one signal and its derivatives.
% The output is the same descending coefficient vector used by operatorFT.
if isempty(strtrim(x)),error('FT:ODE','%s is empty.',label);end
if ~isempty(regexp(regexprep(x,'[yu]''*\s*\(\s*t\s*\)',''),'\<t\>','once'))
    error('FT:ODE','%s needs constant coefficients. Use t only in y(t), u(t) or their derivatives.',label);
end
if contains(x,setdiff('yu',id))
    error('FT:ODE','%s needs only %s and its derivatives. Put y on the left and u on the right.',label,id);
end
c=odeSumFT(strtrim(x),id,label);
while numel(c)>1 && zeroFT(c(end)),c=c(1:end-1);end
c=fliplr(c);
end

function c=odeSumFT(x,id,label)
% Separate only outer binary signs, retaining unary signs and powers.
depth=cumsum((x=='(')-(x==')'));
if isempty(depth) || depth(end)~=0 || any(depth<0) || any(depth>16)
    error('FT:ODE','%s. Check the parentheses (maximum depth 16).',label);
end
starts=1;
for i=reshape(find(depth==0 & ismember(x,'+-')),1,[])
    j=find(~isspace(x(1:i-1)),1,'last');
    if ~isempty(j) && ~ismember(x(j),'+-*/^'),starts(end+1)=i;end %#ok<AGROW>
end
starts(end+1)=numel(x)+1;
c=sym(zeros(1,7));
for k=1:numel(starts)-1
    term=strtrim(x(starts(k):starts(k+1)-1));
    where=find(term==id,1);
    if isempty(where)
        if zeroFT(readFT(term,'number',label)),continue;end
        error('FT:ODE','%s. Every nonzero term must include %s or its derivative.',label,id);
    end
    dep=cumsum((term=='(')-(term==')'));
    if dep(where)>0
        % A scalar times a grouped sum, for example 2*(y''+y).
        first=find(dep(1:where)==1 & term(1:where)=='(',1,'last');
        last=where-1+find(dep(where:end)==0,1);
        part=odeSumFT(strtrim(term(first+1:last-1)),id,label);
    else
        first=where;
        atom=regexp(term(where:end),['^' id '''*(?:\s*\(\s*t\s*\))?'],'match','once');
        last=where+numel(atom)-1;
        order=nnz(atom=='''');
        if order>6,error('FT:ODE','%s exceeds the maximum derivative order of 6.',label);end
        part=sym(zeros(1,7));part(order+1)=sym(1);
    end
    before=strtrim(term(1:first-1));after=strtrim(term(last+1:end));
    if ~isempty(regexp(before,'[/^][-+\s]*$','once')) || ...
            (~isempty(after) && ~ismember(after(1),'*/')) || contains([before after],id)
        error('FT:ODE','%s. Use linear terms such as 2%s''(t) with real constant coefficients.',label,id);
    end
    if ~isempty(before) && ~ismember(before(end),'+-*'),before=[before '*'];end %#ok<AGROW>
    factor=readFT([before '1' after],'number',[label ' coefficient']);
    c=c+factor*part;
end
end

function plotRulesFT(ax,n,scale,k,data)
if k==6 && n<=2
    vars=symvar([data.active data.d data.rate]);vars=vars(~ismember(vars,sym('t','real')));
    vals=[data.active data.d data.rate];
    if ~isempty(vars),vals=subs(vals,vars,ones(size(vars)));end
    d=double(vals(2));b=double(vals(3));
    switch data.shape
        case 'box',lo=d-b;hi=d+b;
        case 'left',lo=d-7/b;hi=d;
        case 'right',lo=d;hi=d+7/b;
        otherwise,lo=d-7/b;hi=d+7/b;
    end
    x=linspace(lo,hi,4001);z=ftPlotValues(vals(1),x);c=[.005 .39 .36];
    if n==1,y=real(z);label='Re g(t)';else,y=imag(z);label='Im g(t)';end
    pad=.1*(hi-lo);cla(ax);hold(ax,'on');grid(ax,'on');
    ink=[.08 .15 .24];
    set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,'FontUnits','pixels','FontSize',13*scale,'Box','on');
    plot(ax,x,y,'Color',c,'LineWidth',2);
    if ismember(data.shape,{'box','right'})
        plot(ax,[lo-pad lo],[0 0],'Color',c,'LineWidth',2);ftPlotJump(ax,lo,0,y(1),c);
    end
    if ismember(data.shape,{'box','left'})
        plot(ax,[hi hi+pad],[0 0],'Color',c,'LineWidth',2);ftPlotJump(ax,hi,y(end),0,c);
    end
    xlim(ax,[lo-pad hi+pad]);ftPlotRange(ax,y);xlabel(ax,'t (s)');ylabel(ax,[label ' (signal units)']);
    titleText='Recovered signal';
    if ~isempty(vars),titleText='Recovered signal (parameters = 1)';end
    title(ax,titleText,'Color',ink);hold(ax,'off');return
end
data.k=k;data.zeroStep=[];
section=n+2-2*(k==6);
drawFT(ax,section,scale,data)
name='G';unit=' (unit \cdot s)';
if k==7,name='H';unit=' (output / input)';end
if section==3,ylabel(ax,['|' name '(\omega)|' unit]);else,ylabel(ax,['arg ' name '(\omega) (rad)']);end
end

function r=inverseFT(v,t,w,W)
% Undo a product of one linear phase with one translated table pair.
% A requested theorem is a constraint. Never infer the sign from a plot.
G=readFT(v{1},'w','Given G(w)');
pick=lower(strtrim(v{4}));
if isempty(pick),pick='auto';end
if ~ismember(pick,{'auto','first','second','both'})
    error('FT:Rule','Choose auto, first (frequency), second (time) or both.');
end
bad='Given G(w) needs one scaled sinc, 1/(a +/- j*w) or 2*a/(a^2+w^2), a > 0. Replace w by (w-b) or multiply by exp(-j*w*d) for shifts.';
if ~has(G,w)
    error('FT:Inverse','A constant G(w) has no identifiable shifted pair. %s',bad);
end
% Removing exp before numden keeps advances and delays on equal footing.
d=sym(0);Q=G;
e=findSymType(G,'exp');
for n=1:numel(e)
    if has(e(n),w),Q=subs(Q,e(n),sym(1));end
end
if ~isequal(Q,G)
    phase=simplify(G/Q);
    d=simplify(1i*diff(phase,w)/phase);
    if has(d,w) || ~zeroFT(imag(d))
        error('FT:Inverse','The phase factor in G(w) must be exp(-j*w*d) with real, constant d.');
    end
    Q=Q*subs(phase,w,0);
end

% The denominator locates the translated centre, even when a multiple
% of pi has cancelled from the sine. Check the entire pair after matching.
[N,D]=numden(Q);
L=subs(diff(D,w),w,0);K=diff(D,w,2)/2;
if has(K,w),error('FT:Inverse','%s',bad);end
if zeroFT(K)
    if zeroFT(L),error('FT:Inverse','%s',bad);end
    pole=simplify(-subs(D,w,0)/L);
    b=simplify(real(pole));p=simplify(imag(pole));
    if zeroFT(p)
        trig=[reshape(findSymType(N,'sin'),1,[]) reshape(findSymType(N,'cos'),1,[])];
        arg=[];
        for n=1:numel(trig)
            if has(trig(n),w)
                node=children(trig(n));
                if iscell(node),arg=node{1};else,arg=node(1);end
                break
            end
        end
        if isempty(arg),error('FT:Inverse','A real pole needs a matching sinc numerator. %s',bad);end
        a=simplify(abs(diff(arg,w)));
        if has(a,w) || ~isAlways(a>0,'Unknown','false')
            error('FT:Inverse','Use sinc(a*(w-b)) with constant real b and positive half-width a.');
        end
        % At a removable zero the slope of N is 2*a*C*L.
        C=simplify(subs(diff(N,w),w,b)/(2*a*L));shape='box';
        F=2*C*sin(a*w)/w;
        lo=d-a;hi=d+a;gate=heaviside(t-lo)-heaviside(t-hi);
        h=C;
        pair='C\,\mathbf{1}_{|t|\leq a}\longleftrightarrow 2Ca\,\mathrm{sinc}(a\omega)';
        match='!Centre the denominator. Match the sine argument to read the half-width. The limit at the centre is 2Ca.';
        unit='\mathrm{s}';
    else
        if has(N,w),error('FT:Inverse','%s',bad);end
        unit='\mathrm{s}^{-1}';
        match='!Divide by the coefficient of the frequency term to get a denominator of the form a plus or minus j times frequency.';
        if isAlways(p>0,'Unknown','false')
            a=p;C=simplify(1i*N/L);shape='right';
            F=C/(a+1i*w);lo=d;hi=sym(Inf);gate=heaviside(t-d);
            h=C*exp(-a*t);
            pair='Ce^{-at}H(t)\longleftrightarrow\frac{C}{a+j\omega}';
        elseif isAlways(p<0,'Unknown','false')
            a=-p;C=simplify(-1i*N/L);shape='left';
            F=C/(a-1i*w);lo=sym(-Inf);hi=d;gate=heaviside(d-t);
            h=C*exp(a*t);
            pair='Ce^{at}H(-t)\longleftrightarrow\frac{C}{a-j\omega}';
        else
            error('FT:Inverse','The sign of the decay rate in G(w) must be known. Use a positive constant or a, T or alpha.');
        end
    end
else
    if has(N,w),error('FT:Inverse','%s',bad);end
    b=simplify(-L/(2*K));a2=simplify(subs(D,w,b)/K);
    if ~zeroFT(imag(b)) || ~zeroFT(imag(a2)) || ~isAlways(a2>0,'Unknown','false')
        error('FT:Inverse','Complete the square in G(w). A two-sided exponential needs a real centre and a strictly positive squared rate.');
    end
    a=simplify(sqrt(a2));C=simplify(N/(2*a*K));shape='both';
    F=2*C*a/(a^2+w^2);lo=sym(-Inf);hi=sym(Inf);gate=sym(1);
    h=C*exp(-a*abs(t));unit='\mathrm{s}^{-1}';
    pair='Ce^{-a|t|}\longleftrightarrow\frac{2Ca}{a^2+\omega^2}';
    match='!Complete the square in the denominator to read the centre and the positive rate. Match the numerator to 2Ca.';
end
if ~zeroFT(G-exp(-1i*w*d)*subs(F,w,w-b))
    error('FT:Inverse','G(w) did not match a supported pair exactly. %s',bad);
end
first=~zeroFT(b);second=~zeroFT(d);
if first && second
    rule='both';title='First shift (frequency), then second shift (time)';
elseif first
    rule='first';title='First shift (frequency)';
elseif second
    rule='second';title='Second shift (time)';
else
    rule='none';title='Table pair with no shift';
end
if ~strcmp(pick,'auto') && ~strcmp(pick,rule)
    error('FT:Rule','Requested %s. The nonzero shifts in G(w) give this match instead. %s. Check the formula or select auto.',pick,title);
end

base=[tx(lo-d) '<t<' tx(hi-d)];
q=exp(1i*b*t)*h;
active=subs(q,t,t-d);
r.F=G;r.g=active*gate;r.active=active;r.lo=lo;r.hi=hi;
r.d=d;r.b=b;r.rate=a;r.shape=shape;r.rule=rule;r.status='Calculated';
supp=[tx(lo) '<t<' tx(hi)];
r.preview={'#What MATLAB read',['G(\omega)=' tx(G)],...
    ['!Rule selection = ' pick '.'],...
    ['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}'],...
    ['b=' tx(b) '\ \mathrm{rad/s},\qquad d=' tx(d) '\ \mathrm{s}']};
r.answer={['!' title],['g(t)=' tx(active)],supp};
if ~strcmp(shape,'both')
    r.answer{end+1}='!Zero outside. At jumps use the midpoint of the two limits.';
end
work={'#Recognise the property',['!' title],...
    'G(\omega)=e^{-j\omega d}F(\omega-b)',...
    ['G(\omega)=' tx(G)]};
if second
    work=[work {'!A linear phase identifies a time shift. Remove it first and restore the delay or advance last.',...
        ['d=' tx(d) '\ \mathrm{s}'],...
        'Q(\omega)=e^{j\omega d}G(\omega)',...
        ['Q(\omega)=' tx(Q)]}];
else
    work{end+1}='Q(\omega)=G(\omega)';
end
work=[work {'#Identify the table pair',match,...
    ['b=' tx(b) ',\qquad \omega-b=' tx(w-b)],...
    'Q(\omega)=F(\omega-b)',...
    ['F(\omega)=Q(\omega+b)=' tx(F)],pair,...
    ['C=' tx(C) ',\qquad a=' tx(a) '\,' unit],...
    ['f(t)=' tx(h)],base}];
if first
    work=[work {'#First shift  /  frequency',...
        '!Subtracting b in frequency multiplies the signal by a complex exponential.',...
        'q(t)=\mathcal{F}^{-1}\{F(\omega-b)\}=e^{jbt}f(t)',...
        ['q(t)=' tx(q)],base}];
end
if second
    work=[work {'#Second shift  /  time',...
        '!Replace every t, including any modulation and both support boundaries. A negative d advances the signal.',...
        '\mathcal{F}^{-1}\{e^{-j\omega d}Q(\omega)\}=q(t-d)',...
        ['t-d=' tx(t-d)]}];
end
r.working=[work {'#Restore the support',['g(t)=' tx(active)],supp}];
r.checks={'#Rebuild the spectrum',...
    '!Substitute the detected table pair and shifts back into the forward transform.',...
    'G(\omega)-e^{-j\omega d}F(\omega-b)=0',...
    '!The symbolic residual vanishes. Endpoint values at isolated jumps do not affect the integral.'};
if strcmp(shape,'box')
    r.checks{end+1}=['G(b)=' tx(2*a*C*exp(-1i*b*d))];
end
end


function x=mathTimeFT(raw,t,w,label)
% Use only the existing scalar grammar, including H, abs and complex exponentials.
if ~isempty(regexp(raw,'\<w\>','once'))
    error('FT:Time','%s must use time t. To recover a signal from a spectrum, choose Inverse by shifts.',label);
end
x=subs(readFT(regexprep(raw,'\<t\>','w'),'w',label),w,t);
end

function row=identifyBaseFT(raw,t,w)
% Establish a supported transform pair by proving equality to its time side.
% Return the existing linearity row so there is just one table of transforms.
x=mathTimeFT(raw,t,w,'Box 1, original f(t)');
[c,shape,b]=matchSignalFT(x,t);
row=[char(c) ' | ' shape ' | ' char(b)];
end

function [c,shape,b]=matchSignalFT(x,t)
gates=findSymType(x,'heaviside');
bad=['Box 1 accepts a spectrum in w, F alone, or a decaying exponential or centred pulse in t. ' ...
    'Try 2*exp(-3*t)*H(t). For another known pair enter f(t) | F(w) using both formulas.'];
if numel(gates)==2
    arg=children(gates(1));if iscell(arg),arg=arg{1};end
    b=abs(subs(arg,t,0));c=subs(x,t,0);
    if ~isAlways(b>0,'Unknown','false') || ~zeroFT(x-c*(heaviside(t+b)-heaviside(t-b)))
        error('FT:Base','%s For a pulse, centre it first and use f(t-d) in box 2.',bad);
    end
    shape='box';
else
    if isempty(gates)
        h=subs(x,abs(t),t);shape='both';gate=sym(1);
    elseif isscalar(gates) && isequal(gates,heaviside(t))
        gate=heaviside(t);h=subs(x,gate,1);shape='right';
    elseif isscalar(gates) && isequal(gates,heaviside(-t))
        gate=heaviside(-t);h=subs(x,gate,1);shape='left';
    else
        error('FT:Base','%s',bad);
    end
    c=simplify(subs(h,t,0));
    if zeroFT(c),error('FT:Base','%s',bad);end
    b=simplify(-subs(diff(h,t),t,0)/c);
    if strcmp(shape,'left'),b=-b;end
    if ~isAlways(b>0,'Unknown','false'),error('FT:Base','%s Check the decay sign and support.',bad);end
    arg=-b*t;
    if strcmp(shape,'both'),arg=-b*abs(t);elseif strcmp(shape,'left'),arg=b*t;end
    if ~zeroFT(x-c*exp(arg)*gate),error('FT:Base','%s',bad);end
end
if ~zeroFT(imag(c)),error('FT:Base','Box 1 needs a real amplitude or the original spectrum in w.');end
end

function [X,known]=recoverBaseFT(F,t,w)
% Recover the original signal only when needed, using the checked inverse matcher.
X=[];known=false;
try
    source=regexprep(char(F),'(?<=[0-9])i(?![a-zA-Z])','*i');
    pair=inverseFT({source,'','','auto'},t,w,sym(10));
    X=pair.g;known=true;
catch
    % Unmatched spectra remain available for forward operations on f(t).
end
end

function [ops,line,f]=readTargetFT(raw,f,F,t,w)
% Mathematical templates describe the target; legacy rule lists remain valid.
line='';raw=strtrim(raw);
raw=strrep(strrep(strrep(raw,char(8217),''''),char(8242),''''),char(8243),'''''');
raw=strrep(raw,char(8722),'-');
raw=regexprep(raw,'^\s*g\s*\(\s*t\s*\)\s*=\s*','');
if isempty(raw),error('FT:Target','Box 2 needs the signal to transform. Try f(t-2) or f(t)*cos(3*t).');end
% Recognise the former command syntax before parsing formulas.
if isempty(regexp(raw,'\<t\>','once')) && ...
        ~isempty(regexpi(raw,'^(dual(ity)?|delay|copies|freq(uency)?|cos|sin|scale|gain|diff|time|first|second)(?![a-z])','once'))
    ops=regexp(raw,'[;\r\n]+','split');
    ops=ops(~cellfun(@(x)isempty(strtrim(x)),ops));
    return
end
if length(raw)>420 || contains(raw,';'),error('FT:Target','Box 2 needs one expression in t. Use * for products.');end
raw=regexprep(raw,'\s*''\s*','''');
raw=regexprep(raw,'([fF]''*)\s+\(','$1(');
% Match an occurrence of f, its derivatives, or the capital F of duality.
pat='(?<![a-zA-Z0-9_])([fF])(''*)\(((?:[^()]|\([^()]*\))*)\)';
[st,en,tok]=regexp(raw,pat,'start','end','tokens');
ops={};
bad=['Box 2 needs the changed signal. Try f(t-2), f''(t), exp(4*j*t)*f(t) or f(t)*cos(6*t). ' ...
    'Choose a question from the preset menu for more examples.'];
if numel(st)==2
    mid=strtrim(raw(en(1)+1:st(2)-1));
    if ~isempty(strtrim(raw(1:st(1)-1))) || ~isempty(strtrim(raw(en(2)+1:end))) || ...
            ~strcmp(mid,'+') || ~strcmp(tok{1}{1},'f') || ~strcmp(tok{2}{1},'f') || ~isempty(tok{1}{2}) || ~isempty(tok{2}{2})
        error('FT:Target','For two copies use f(t-d)+f(t+d). For other sums use Linearity.'); 
    end
    x=mathTimeFT(tok{1}{3},t,w,'First copy');y=mathTimeFT(tok{2}{3},t,w,'Second copy');
    d=simplify(t-x);
    if has(d,t) || ~zeroFT(imag(d)) || ~zeroFT(y-t-d)
        error('FT:Target','The two copies must have opposite time shifts, as in f(t-3)+f(t+3).');
    end
    ops={['copies ' char(d)]};
    line=['g(t)=f(' tx(x) ')+f(' tx(y) ')'];return
elseif isscalar(st)
    name=tok{1}{1};n=numel(tok{1}{2});
    z=mathTimeFT(tok{1}{3},t,w,'Box 2, argument of f or F');
    a=simplify(diff(z,t));h=simplify(z-a*t);
    if has(a,t) || has(h,t) || ~zeroFT(imag(z)) || ~isAlways(a~=0,'Unknown','false')
        error('FT:Target','Use a real linear argument with nonzero time coefficient, such as f(t-2) or f(3*t).');
    end
    if strcmp(name,'F')
        if isempty(f)
            [f,matched]=recoverBaseFT(F,t,w);
            if ~matched,error('FT:Dual','For duality give a recognised time signal or a known pair in box 1, for example exp(-3*t)*H(t) | 1/(3+j*w).');end
        end
        ops={'dual'};
    end
    if n>0,ops{end+1}=['diff ' num2str(n)];end
    if ~zeroFT(a-1),ops{end+1}=['scale ' char(a)];end
    if ~zeroFT(h),ops{end+1}=['delay ' char(simplify(-h/a))];end
    if n>0,name=[name '^{(' num2str(n) ')}'];end
    prefix=[name '\left(' tx(z) '\right)'];
    % A fresh marker lets us check linear dependence on f without eval.
    names={'A','C','b','d','w0'};
    id=find(cellfun(@(s)isempty(regexp(raw,['\<' s '\>'],'once')),names),1);
    if isempty(id),error('FT:Target','Use fewer simultaneous parameters in box 2.');end
    key=names{id};marker=sym(key,'real');
    body=[raw(1:st-1) '(' key ')' raw(en+1:end)];
    parsed=mathTimeFT(body,t,w,'Box 2, g(t)');
    mult=subs(parsed,marker,1);
    if ~zeroFT(parsed-marker*mult),error('FT:Target','Use f(t) as a factor, for example f(t)*cos(6*t).');end
    if zeroFT(mult-1),line=['g(t)=' prefix];
    else,line=['g(t)=' prefix '\,\left(' tx(mult) '\right)'];end
elseif isempty(st)
    % Accept a complete literal signal when its factorisation is exact.
    if isempty(f),[f,~]=recoverBaseFT(F,t,w);end
    if isempty(f) || isequal(f,str2sym('f(t)')) || zeroFT(f)
        error('FT:Target','%s',bad);
    end
    actual=mathTimeFT(raw,t,w,'Box 2, g(t)');
    mult=simplify(actual/f,'Steps',8);
    if ~zeroFT(actual-mult*f) || ~isempty(findSymType(mult,'heaviside'))
        error('FT:Target','%s',bad);
    end
    line=['g(t)=' tx(actual)];
else
    error('FT:Target','%s',bad);
end
ops=[ops factorRulesFT(mult,t)];
if isempty(ops),ops={'gain 1'};end
end

function ops=factorRulesFT(x,t)
% Verify x = c exp(j b t) times sinusoidal factors before choosing any rule.
ops={};expected=sym(1);rest=x;
bad='Box 2 supports a real gain, exp(j*b*t), cos(b*t) and sin(b*t) multiplying f(t). Use f(t-d) for a delay.';
for kind={'cos','sin'}
    trig=findSymType(rest,kind{1});
    for k=1:numel(trig)
        node=trig(k);
        if ~has(node,t),continue;end
        arg=children(node);if iscell(arg),arg=arg{1};end
        b=simplify(diff(arg,t));
        if has(b,t) || ~zeroFT(imag(b)) || ~zeroFT(arg-b*t),error('FT:Target','%s',bad);end
        ops{end+1}=[kind{1} ' ' char(b)]; %#ok<AGROW>
        rest=subs(rest,node,1);expected=expected*node;
    end
end
c=subs(rest,t,0);
if ~zeroFT(imag(c)),error('FT:Target','%s',bad);end
if ~zeroFT(c-1),ops{end+1}=['gain ' char(c)];end
if ~zeroFT(c)
    b=simplify(subs(diff(rest,t),t,0)/(1i*c));
    if ~zeroFT(imag(b)),error('FT:Target','%s',bad);end
    if ~zeroFT(b),ops{end+1}=['freq ' char(b)];end
    expected=expected*exp(1i*b*t);
end
if ~zeroFT(x-c*expected),error('FT:Target','%s',bad);end
end
