function [result,steps,r]=lt6analysis(mode,input,own,source)
%LT6ANALYSIS   Pole maps, transients, Hurwitz determinants and value theorems.
% Press Run. Local MATLAB with Symbolic Math Toolbox. Keep lt5transfer.m
% (ODE mode) and inverseLT.m (inverse working) in the same folder.
%
% [a,work,r]=lt6analysis('transfer','(s+7)/((s+2)^2+9)','stable')
% [a,work,r]=lt6analysis('ode',"2*y''+7*y'+4*y=3*u'+u(t)")
% [a,work,r]=lt6analysis('hurwitz','s^3+6*s^2+9*s+10')
% [a,work,r]=lt6analysis('time','2+5*exp(-4*t)','7,2')
% [a,work,r]=lt6analysis('transform','7/(s+3)','7,0')
% [a,work,r]=lt6analysis('impedance','R+L*s',[], 'V/s')
%
% r is the full report including r.preview, r.steps, r.checks, r.comparison.
% For the first three modes a contains order, poles, zeros, classification
% and Hurwitz minors. For the others a contains initial, final and verdicts.
% Use [] for a missing answer. For limits type initial,final or leave either
% side empty. Use "invalid" when the corresponding theorem cannot be used.
% Model: real continuous-time scalar causal LTI. Transfer data must be
% numeric proper rational, degree <= 10. Cancellations concern I/O only.
% For f(t), F(s) and Z(s), parameters denote positive real constants.
% Smooth ordinary right-hand signals with strictly proper rational transforms.
% Time is in seconds. Zero state before switch-on for equations and circuits.
% LT6 corrected pp. 8-40, 43-71, 72-81. Teacher formula table pp. 8-9.
if nargin==0,openLT6();return;end
if nargin<2,error('Select a mode and give the input.');end
if nargin<3,own=[];end
if nargin<4,source=[];end
mode=validatestring(mode,{'transfer','ode','hurwitz','time','transform','impedance'});
s=sym('s');t=sym('t');
r.mode=mode;r.comparison='Unchecked';r.steps={};r.checks={};r.preview={};
r.positive=sym([]);r.poles=sym([]);r.zeros=sym([]);r.graphs={};
r.isValue=any(strcmp(mode,{'time','transform','impedance'}));
if ~strcmp(mode,'impedance') && ~isempty(source),error('Supply a source only in impedance mode.');end
if ~r.isValue
    r=l6system(r,input,s);
    result=struct('order',r.order,'poles',r.poles,'zeros',r.zeros,...
        'stability',r.stability,'bibo',r.bibo,'deltas',r.H.deltas);
    r.graphs={'Pole-zero map'};
    for j=1:l6modecount(r.poles)
        r.graphs{end+1}=sprintf('Transient %d',j);
    end
else
    z=l6expr(input,mode);v=sym(0);
    if strcmp(mode,'impedance')
        if isempty(source),error('Enter the source voltage transform V(s).');end
        v=l6expr(source,'source');
        if isequal(simplify(z),sym(0)),error('The total impedance cannot vanish identically.');end
    end
    vars=symvar([z v]);vars=vars(~ismember(string(vars),["s" "t"]));
    if ~isempty(vars)
        old=assumptions(vars);
        restore=onCleanup(@()l6restore(vars,old));
        for j=1:numel(vars),assume(vars(j),'positive');end
        r.positive=vars;
    end
    r.input=z;
    if strcmp(mode,'impedance')
        r.mode='transform';r.input=simplifyFraction(v/z);r.Z=z;r.V=v;
    end
    r=l6values(r);
    r.mode=mode;
    if strcmp(mode,'impedance')
        if ~isempty(r.f)
            r.resultLines=[{['i(t)=' latex(r.f) ',\quad t>0']} r.resultLines];
        end
        r.preview=[{'!Series circuit at rest at 0 minus. Z in ohms, voltage in V and current in A.',...
            ['Z(s)=' latex(z)],['V(s)=' latex(v)],'F(s)=I(s),\qquad f(t)=i(t)'} r.preview];
        r.steps=[{'#Series circuit','!No stored energy before switching. The same current passes through all elements.',...
            'Z_R=R,\quad Z_L=sL,\quad Z_C=\frac{1}{sC}',...
            'V(s)=Z(s)I(s)',...
            ['I(s)=\frac{V(s)}{Z(s)}=\frac{' latex(v) '}{' latex(z) '}'],...
            ['I(s)=' latex(r.input)]} r.steps];
    end
    if ~isempty(vars)
        r.preview=[{['!Positive real parameters assumed for this calculation only. ' strjoin(cellstr(string(vars)),', ')]} r.preview];
    end
    if isfield(r,'valuePoles'),r.poles=r.valuePoles;end
    if isempty(vars) && ~isempty(r.f) && ~contains(char(r.f),{'ilaplace','piecewise','dirac'})
        r.graphs={'Time signal'};
    end
    result=struct('initial',r.initial,'final',r.final,'ivt',r.ivt,'fvt',r.fvt);
    r.preview=[{'!Ordinary causal signal for t > 0. Time in seconds.'} r.preview];
end
r.preview=[{'#What MATLAB read'} r.preview];
if ~isempty(own) && strlength(strip(string(own)))>0
    r=l6compare(r,strip(char(string(own))));
end
steps=r.steps;
end

function l6restore(vars,old)
for j=1:numel(vars),assume(vars(j),'clear');end
if ~isempty(old),assumeAlso(old);end
end

function v=l6expr(x,mode)
if ~ischar(x) && ~isscalar(x),error('Enter one scalar expression in %s mode.',mode);end
z=strtrim(char(string(x)));
if strcmp(mode,'hurwitz'),z=regexprep(z,'\s*=\s*0$','');end
if isempty(z) || numel(z)>400 || size(z,1)~=1 || isempty(regexp(z,'^[a-zA-Z0-9.+*/^() \t-]+$','once'))
    error('Enter a single expression for %s. Use * for products and ^ for powers.',mode)
end
if ~isempty(regexp(z,'(?<!\w)(?:i|j|Inf|NaN|inf|nan|true|false)\>','once')) || ...
        ~isempty(regexp(z,'(?<!\w)(?!(?:exp|sin|cos|sinh|cosh|sqrt)\s*\()[a-zA-Z]\w*\s*\(|\)\s*[(\w]|\d\s*[a-zA-Z]|\d\s*\(|\*\*|//|\.\D|\^\s*\d{3,}|[\w.]\s+[\w.]','once'))
    error('Check %s. Use explicit products such as 2*s, parentheses, exp, sin, cos or sqrt. Enter real data.',mode)
end
try
    v=str2sym(z);
    if ~isscalar(v)||~isa(v,'sym') || ~isempty(regexp(char(v),'\<(NaN|Inf|undefined|infinity|zoo)\>','once'))
        error('Invalid expression.')
    end
    if isempty(symvar(v)) && (~isfinite(double(v)) || ~isreal(double(v))),error('Invalid number.');end
catch
    error('Check parentheses, signs and denominators in %s. Enter one finite real expression.',mode)
end
if strcmp(mode,'time')
    if has(v,sym('s')),error('Enter f(t) using t. Choose From F(s) for a transform.');end
elseif has(v,sym('t'))
    error('Use s for %s. Choose From f(t) to enter a time signal.',mode)
end
if ~isempty(regexp(char(v),'\<[ij]\>','once')),error('Complex coefficients are unsupported.');end
end

function r=l6system(r,input,s)
isH=strcmp(r.mode,'hurwitz');
pre={'!Causal scalar LTI. Time in seconds. Real coefficients.'};L={};r.G=[];
if strcmp(r.mode,'ode')
    [g,b,info]=lt5transfer('ode',input);
    pre=info.preview(2:end);
    L=reshape(b,1,[]);
    r.ode=info;rawD=prod([info.equations.P]);rawN=prod([info.equations.Q]);
    pre{end+1}=['G(s)=' latex(g)];
elseif isH
    q=l6expr(input,'hurwitz');
    if isequal(q,sym(0)) || ~has(q,s),error('Enter a nonconstant characteristic polynomial Q(s), optionally followed by =0.');end
    pre{end+1}=['Q(s)=' latex(q) '=0'];
    g=1/q;rawD=q;rawN=sym(1);
else
    g=l6expr(input,'transfer');pre{end+1}=['G(s)=' latex(g)];
    [rawN,rawD]=numden(g);
end
if any(string(symvar(g))~="s",'all') || any(string(symvar(rawD))~="s",'all')
    error('Supply numerical coefficients for the pole map and Hurwitz test. Use s as the only variable.')
end
if isH
    p=sym(1);q=expand(rawD);
else
    [p,q]=numden(simplifyFraction(g));p=expand(p);q=expand(q);r.G=g;
    pre{end+1}='!Reduced input-output transfer only. Check cancelled internal modes separately.';
end
try
    n=double(polynomialDegree(q,s));m=double(polynomialDegree(p,s));
    if isequal(p,sym(0)),m=-Inf;end
    if ~isfinite(n)||isnan(m),error('Not polynomial.');end
catch
    error('Enter a polynomial in s for Hurwitz or a rational G(s) for poles. Delays are unsupported.')
end
if n>10,error('Use a denominator of degree 10 or lower.');end
if m>n,error('G(s) must be proper. Numerator degree cannot exceed denominator degree.');end
if ~isreal(double(coeffs(q,s,'All'))) || ~isreal(double(coeffs(p,s,'All'))),error('Enter real coefficients.');end
r.order=n;r.P=p;r.Q=q;r.preview=pre;
r.H=l6hurwitz(q);h=r.H;
[r.poles,pwork,pok,pa]=l6roots(q);
[r.zeros,zwork,zok,za]=l6roots(p);
r.approximate=pa||za;
r.stability=l6class(r.poles,h,pa);
r.bibo='Unstable';if strcmp(h.status,'Stable'),r.bibo='Stable';end
r.resultLines={['!LT6 classification   /   ' r.stability]};
if ~isH
    r.resultLines{end+1}=['!BIBO stability   /   ' r.bibo];
end
characteristic=['Q(s)=' latex(q) '=0'];
if n==0,characteristic=['Q(s)=' latex(q) '\ne 0'];end
r.resultLines{end+1}=['n=' num2str(n) ',\quad ' characteristic];
if r.approximate,r.resultLines{end+1}='!Higher-degree roots marked approximately. Stability uses exact determinants.';end
if ~isH
    if isequal(p,sym(0))
        r.resultLines{end+1}='!Identically zero transfer. There is no isolated zero list.';
    else
        r.resultLines{end+1}=l6list(r.zeros,'z',za);
    end
else
    r.resultLines{end+1}=l6list(h.deltas,'\Delta',false);
end
r.resultLines{end+1}=l6list(r.poles,'p',pa);
if ~isH
    L=[L {'#Characteristic equation','G(s)=\frac{P(s)}{Q(s)}',...
        ['G(s)=\frac{' latex(p) '}{' latex(q) '}'],...
        [characteristic ',\quad n=' num2str(n)]}];
    if ~isequal(rawN,sym(0)) && double(polynomialDegree(rawD,s))>n
        L{end+1}='!Common factors were removed. The transfer alone cannot classify hidden modes.';
    end
    if ~isequal(p,sym(0))
        L=[L {'#Zeros   /   circles',['P(s)=' latex(p)]} zwork {l6list(r.zeros,'z',za)}];
    end
else
    L=l6matrices(h);
end
L=[L {'#Poles   /   crosses',characteristic} pwork {l6list(r.poles,'p',pa)}];
if ~isempty(r.poles)
    L=[L {'#Placement and transients','p=\sigma+j\omega,\quad e^{pt}=e^{\sigma t}e^{j\omega t}',...
        '!A pole of multiplicity m also permits powers of time up to m minus one. The plot shows the highest power with unit scaling. Lower powers and amplitudes depend on residues.'} l6modes(r.poles)];
end
L=[L {'#Decision','!Strict stability requires every pole to have negative real part. A right-half-plane pole or repeated axis pole gives growth.',...
    ['!LT6 classification   /   ' r.stability]}];
if strcmp(r.stability,'Marginally stable')
    L{end+1}='!Only simple poles lie on the axis and all others lie to the left. A persistent free mode fails strict stability and the BIBO test.';
end
r.steps=L;
r.verified=pok && zok && ~strcmp(r.stability,'Inconclusive') && (strcmp(h.status,'Stable')==strcmp(r.stability,'Stable'));
if r.verified,verdict='!Root substitution and the strict Hurwitz test agree.';
else,verdict='!Inconclusive. Inspect the root residuals and all determinants.';end
r.checks={'#Independent checks',verdict,'!The characteristic roots must satisfy Q(p) = 0.',...
    ['!Hurwitz result   /   ' h.status]};
if ~isempty(h.deltas),r.checks{end+1}=l6list(h.deltas,'\Delta',false);end
if ~isH && n>0,r.checks=[r.checks l6matrices(h)];end
if isH,r.checks{end+1}='!A characteristic equation alone supplies no transfer zeros.';end
end

function h=l6hurwitz(Q)
s=sym('s');a=coeffs(expand(Q),s,'All');n=numel(a)-1;
if isequal(Q,sym(0)),error('The zero polynomial has no characteristic order.');end
h.flipped=isAlways(a(1)<0,'Unknown','false');
if h.flipped,a=-a;end
h.a=a;M=sym(zeros(n));D=sym(zeros(1,n));
for i=1:n
    for j=1:n
        idx=2*i-j+1;
        if idx>=1 && idx<=n+1,M(i,j)=a(idx);end
    end
    D(i)=simplify(det(M(1:i,1:i)));
end
h.M=M;h.deltas=D;h.status='Inconclusive';
if ~isAlways(a(1)>0,'Unknown','false'),return;end
if n==0 || all(isAlways(D>0,'Unknown','false'))
    h.status='Stable';
elseif any(isAlways(D<=0,'Unknown','false'))
    h.status='Not strictly stable';
end
end

function L=l6matrices(h)
n=numel(h.deltas);
L={'#Hurwitz coefficients','Q(s)=a_n s^n+\cdots+a_1s+a_0',['n=' num2str(n)]};
if h.flipped,L{end+1}='!Multiply Q by minus one to make its leading coefficient positive.';end
for j=1:n+1,L{end+1}=['a_{' num2str(n-j+1) '}=' latex(h.a(j))];end %#ok<AGROW>
L=[L {'!Use zero for every missing or out-of-range coefficient.',...
    'H_{ij}=a_{n-2i+j},\quad\Delta_k=\det H_{1:k,1:k}',...
    '!With positive leading coefficient, all leading minors must be strictly positive.'}];
for k=1:n
    A=h.M(1:k,1:k);K=num2str(k);
    L{end+1}=['#Determinant ' K]; %#ok<AGROW>
    if k<=4 && numel(latex(A))<135
        L{end+1}=['\Delta_{' K '}=\det\left(' latex(A) '\right)']; %#ok<AGROW>
    else
        L{end+1}='!Leading square submatrix, listed row by row.'; %#ok<AGROW>
        for i=1:k
            cells=arrayfun(@(j)latex(A(i,j)),1:k,'UniformOutput',false);
            L{end+1}=['R_{' num2str(i) '}=(' strjoin(cells,',') ')']; %#ok<AGROW>
        end
    end
    if k==2
        L{end+1}=['\Delta_2=(' latex(A(1,1)) ')(' latex(A(2,2)) ')-(' latex(A(1,2)) ')(' latex(A(2,1)) ')']; %#ok<AGROW>
    elseif k>=3
        L{end+1}='!Expand along the first row. Only the first two entries can be nonzero.'; %#ok<AGROW>
        L{end+1}=['\Delta_{' K '}=(' latex(A(1,1)) ')(' latex(det(A(2:end,2:end))) ')-(' latex(A(1,2)) ')(' latex(det(A(2:end,[1 3:end])) ) ')']; %#ok<AGROW>
    end
    v=h.deltas(k);sg='';if isAlways(v>0),sg='>0';elseif isAlways(v<0),sg='<0';end
    L{end+1}=['\Delta_{' K '}=' latex(v) sg]; %#ok<AGROW>
end
L=[L {'#Strict stability',['!Hurwitz result   /   ' h.status],...
    '!A zero determinant alone cannot distinguish marginal from unstable. Inspect the poles and their multiplicities.'}];
end

function [v,L,ok,approx]=l6roots(P)
% Retain repetitions. Exact linear and quadratic factors, numerical display
% for irreducible higher degrees. Confirm that every computed root fits.
s=sym('s');v=sym([]);L={};ok=true;approx=false;
if ~has(P,s),L={'!A nonzero constant has no roots.'};return;end
F=factor(P);fact={};
for j=1:numel(F)
    q=F(j);if ~has(q,s),continue;end
    a=coeffs(expand(q),s,'All');n=numel(a)-1;
    fact{end+1}=['(' latex(q) ')']; %#ok<AGROW>
    if n==1
        z=-a(2)/a(1);
        L{end+1}=[latex(q) '=0\quad\Rightarrow\quad s=' latex(z)]; %#ok<AGROW>
    elseif n==2
        A=a(1);B=a(2);C=a(3);disc=B^2-4*A*C;
        z=simplify([(-B+sqrt(disc))/(2*A),(-B-sqrt(disc))/(2*A)]);
        L=[L { [latex(q) '=0'],...
            's=\frac{-b\pm\sqrt{b^2-4ac}}{2a}',...
            ['s=\frac{' latex(-B) '\pm\sqrt{' latex(disc) '}}{' latex(2*A) '}'],...
            ['s=' latex(z(1)) ',\quad s=' latex(z(2))]}]; %#ok<AGROW>
    else
        approx=true;
        z=vpa(solve(q==0,s,'MaxDegree',2),30).';
        if numel(z)~=n,error('Could not resolve every root. Enter factored polynomial data.');end
        L{end+1}=['!Numerical roots for a factor of degree ' num2str(n) '.']; %#ok<AGROW>
        L{end+1}=[latex(q) '=0']; %#ok<AGROW>
    end
    v=[v reshape(z,1,[])]; %#ok<AGROW>
end
if numel(fact)>1,L=[{[strjoin(fact,'\\,') '=0']} L];end
if numel(v)~=double(polynomialDegree(P,s)),error('Root multiplicities unresolved. Enter the factors separately.');end
c=double(coeffs(expand(P),s,'All'));w=double(v);
ok=all(isfinite(w)) && all(abs(polyval(c,w))<=1e-8*max(1,polyval(abs(c),abs(w))));
end

function state=l6class(p,h,approx)
if isempty(p),state='Stable';return;end
if approx && strcmp(h.status,'Stable'),state='Stable';return;end
state='Stable';
for j=1:numel(p)
    x=simplify(real(p(j)));
    if isAlways(x<0,'Unknown','false'),continue;end
    if isAlways(x>0,'Unknown','false'),state='Unstable';return;end
    if ~isAlways(x==0,'Unknown','false'),state='Inconclusive';return;end
    if sum(isAlways(p==p(j),'Unknown','false'))>1,state='Unstable';return;end
    state='Marginally stable';
end
if approx && strcmp(state,'Stable') && ~strcmp(h.status,'Stable'),state='Inconclusive';end
end

function z=l6list(v,label,approx)
if isempty(v),z=['\{' label '_i\}=\emptyset'];return;end
vals=cell(1,numel(v));
for k=1:numel(v)
    if approx,vals{k}=latex(vpa(v(k),7));else,vals{k}=latex(v(k));end
end
eq='=';if approx,eq='\approx ';end
z=[label '_1,\ldots,' label '_{' num2str(numel(v)) '}' eq strjoin(vals,',\\quad ')];
if numel(v)==1,z=[label '_1' eq vals{1}];end
end

function lines=l6modes(p)
lines={};v=double(p);
for i=1:numel(p)
    z=p(i);if imag(v(i))<0 || any(v(1:i-1)==v(i)),continue;end
    m=sum(v==v(i));a=real(z);b=abs(imag(z));
    if real(v(i))<0,kind='decays';elseif real(v(i))>0,kind='grows';
    elseif m>1,kind='grows polynomially';else,kind='persists';end
    if imag(v(i))~=0,kind=['oscillates and ' kind];end
    if m>1,kind=[kind '. Highest power of t is ' num2str(m-1)];end
    sign='=';
    if numel(char(a))+numel(char(b))>38
        sign='\approx ';a=vpa(a,7);b=vpa(b,7);
    end
    lines=[lines {['\sigma' sign latex(a) ',\quad |\omega|' sign latex(b) ',\quad m=' num2str(m)],['!The mode ' kind '.']}]; %#ok<AGROW>
end
end

function r=l6compare(r,own)
preview={'#Your answer'};status='Correct';lines={};
if ~r.isValue
    labels={'stable','marginal','marginally stable','unstable'};
    idx=find(strcmpi(own,labels),1);
    if isempty(idx),error('Check my answer needs stable, marginal or unstable using LT6 terminology.');end
    answ={'Stable','Marginally stable','Marginally stable','Unstable'};
    preview{end+1}=['!LT6 classification   /   ' answ{idx}];
    if strcmp(r.stability,'Inconclusive'),status='Inconclusive';
    elseif ~strcmp(r.stability,answ{idx}),status='Incorrect';end
    lines{1}=['!Calculated LT6 classification   /   ' r.stability];
else
    items=strsplit(own,',','CollapseDelimiters',false);
    if numel(items)~=2,error('Check my answer needs two slots separated by a comma. Leave one blank to skip that limit.');end
    got={r.initial,r.final};test={r.ivt,r.fvt};tag={'0^+','\infty'};label={'Initial','Final'};
    for j=1:2
        a=strtrim(items{j});if isempty(a),continue;end
        state='Inconclusive';
        if strcmpi(a,'invalid')
            preview{end+1}=['!' label{j} ' theorem invalid']; %#ok<AGROW>
            if strcmp(test{j},'Invalid'),state='Correct';elseif strcmp(test{j},'Valid'),state='Incorrect';end
        else
            v=l6expr(a,'answer');
            if any(~ismember(string(symvar(v)),string(r.positive)),'all'),error('Your limit must be a constant or use only parameters in the question.');end
            preview{end+1}=['f_{\mathrm{you}}(' tag{j} ')=' latex(v)]; %#ok<AGROW>
            if strcmp(test{j},'Invalid')
                state='Incorrect';
            elseif ~isempty(got{j})
                d=simplify(v-got{j});
                if isAlways(d==0,'Unknown','false'),state='Correct';
                elseif isAlways(d~=0,'Unknown','false'),state='Incorrect';end
                lines{end+1}=['f_{\mathrm{you}}(' tag{j} ')-f(' tag{j} ')=' latex(d)]; %#ok<AGROW>
            end
        end
        lines{end+1}=['!' label{j} '   /   ' state]; %#ok<AGROW>
        if strcmp(state,'Incorrect') || strcmp(status,'Correct'),status=state;end
    end
    if isempty(lines),error('Specify at least one of the two limits or leave the answer box empty.');end
end
r.preview=[r.preview preview];r.comparison=status;
r.checks=[{['#Your answer   /   ' status]} lines r.checks];
end

function r=l6values(r)
% One-sided value tests on ordinary causal signals. The derivative below
% is the classical derivative for t>0, not the causal distributional Du.
s=sym('s'); t=sym('t'); fromTime=strcmp(r.mode,'time');
r.f=sym([]);r.initial=sym([]);r.final=sym([]);r.valuePoles=sym([]);
r.ivt='Inconclusive';r.fvt='Inconclusive';
if fromTime
    r.f=r.input;
    if has(r.f,s) || contains(char(r.f),{'dirac(','heaviside(','piecewise('})
        error('Enter the smooth expression for t > 0. No steps, impulses or s in this mode.')
    end
    r.preview={['f(t)=' latex(r.f) ',\quad t>0']};
    raw=laplace(r.f,t,s);
else
    raw=r.input;
    if has(raw,t),error('Use the transform variable s in F(s).');end
    r.preview={['F(s)=' latex(raw)]};
end

try
    F=simplifyFraction(raw); [N,D]=numden(F);
    n=double(polynomialDegree(D,s));
    if isequal(N,sym(0)),m=-Inf;else,m=double(polynomialDegree(N,s));end
    if ~isfinite(n) || isnan(m) || contains(char(F),{'laplace(','int(','dirac(','piecewise('})
        error('Nonrational transform.')
    end
catch
    error('This mode requires a rational transform in s. Use a smooth sum of polynomials, exponentials, sines or cosines.')
end
if n>10,error('Use a reduced transform of degree 10 or lower.');end
if any(~isAlways(imag(coeffs(D,s,'All'))==0,'Unknown','false')) || ...
        any(~isAlways(imag(coeffs(N,s,'All'))==0,'Unknown','false'))
    error('Use real coefficients in the transform. Parameters denote positive real values.')
end
if m>=n
    error('The reduced F(s) must be strictly proper. A polynomial part gives an impulse or its derivatives at zero.')
end
r.F=F;r.sF=simplifyFraction(s*F);[~,Q]=numden(r.sF);r.inverseWork={};
if ~fromTime && n<=4
    try
        try
            [ft,work]=inverseLT(F);
        catch
            ft=ilaplace(F,s,t);work={};
        end
        if ~contains(char(ft),{'ilaplace(','root(','dirac(','piecewise('}) && numel(char(ft))<500
            r.f=subs(ft,heaviside(t),sym(1));
            r.inverseWork=reshape(work,1,[]);
        end
    catch
        % The value tests on F do not require a closed form inverse.
    end
end
g=r.sF;tex=@latex;
r.initialFormal=l6limit(g,s,inf);r.finalFormal=l6limit(g,s,0);
r.initialDirect=sym([]);r.finalDirect=sym([]);r.df=sym([]);r.dF=sym([]);
L={'#Signal and derivative',['F(s)=' tex(F)],['sF(s)=' tex(g)],...
    '!A strictly proper rational transform represents an ordinary exponential-polynomial signal. Both f and its ordinary derivative are Laplace-transformable.'};
if ~isempty(r.f)
    r.df=diff(r.f,t);
    r.initialDirect=l6limit(r.f,t,0);r.finalDirect=l6limit(r.f,t,inf);
    L=[L {['f(t)=' tex(r.f) ',\quad t>0'],['f''(t)=' tex(r.df)]}];
    if numel(char(r.df))<300
        try
            dF=laplace(r.df,t,s);
            if ~contains(char(dF),{'laplace(','int('}),r.dF=simplifyFraction(dF);end
        catch
            % Report below if an independent derivative check is unavailable.
        end
    end
    if ~isempty(r.dF)
        L{end+1}=['\mathcal{L}\{f''(t)\}=' tex(r.dF)];
    end
else
    L{end+1}='!A compact inverse is unavailable. Use the transform tests below.';
end
L=[L {'#Initial value','f(0^+)=\lim_{s\to+\infty}sF(s)',...
    '!There is no impulse at zero. Use the value immediately after switching.'}];
if l6finiteValue(r.initialFormal)
    r.initial=r.initialFormal;r.ivt='Valid';
    L{end+1}=['\lim_{s\to+\infty}\left(' tex(g) '\right)=' tex(r.initial)];
end
if l6finiteValue(r.initialDirect)
    L{end+1}=['\lim_{t\to0^+}\left(' tex(r.f) '\right)=' tex(r.initialDirect)];
end
L=[L {'#Final value test','!Cancel common factors in sF(s) before checking its poles.',...
    ['sF(s)=s\left(' tex(F) '\right)=' tex(g)]}];
degree=double(polynomialDegree(Q,s));
if degree==0
    r.fvt='Valid';
    L{end+1}='!The reduced denominator is constant. There are no poles to exclude.';
else
    L{end+1}=[tex(Q) '=0'];
    if isempty(setdiff(string(symvar(Q)),"s"))
        [r.valuePoles,~,~,inexact]=l6roots(Q);
    elseif degree<=2
        inexact=false;
        r.valuePoles=reshape(solve(Q==0,s),1,[]);
    end
    for j=1:numel(r.valuePoles)
        val=r.valuePoles(j);sign='=';
        if inexact,sign='\approx ';val=vpa(val,7);end
        L{end+1}=['p_{' num2str(j) '}' sign tex(val)]; %#ok<AGROW>
    end
    H=l6hurwitz(Q);
    if strcmp(H.status,'Stable')
        r.fvt='Valid';
        L{end+1}='!All poles of reduced sF(s) lie strictly in the left half-plane.';
    elseif strcmp(H.status,'Not strictly stable')
        r.fvt='Invalid';
        L{end+1}='!A pole of reduced sF(s) is on or to the right of the imaginary axis. The final-value theorem cannot be used.';
    else
        L{end+1}='!The available assumptions do not establish the pole condition.';
    end
    if isempty(r.valuePoles)
        L{end+1}='!Use the Hurwitz test on this denominator. All leading minors must be positive.';
        for j=1:numel(H.deltas)
            L{end+1}=['\Delta_{' num2str(j) '}=' tex(H.deltas(j))]; %#ok<AGROW>
        end
    end
end
L{end+1}='#Final value';
if strcmp(r.fvt,'Valid') && l6finiteValue(r.finalFormal)
    r.final=r.finalFormal;
    L{end+1}='\lim_{t\to\infty}f(t)=\lim_{s\to0^+}sF(s)';
else
    if strcmp(r.fvt,'Valid'),r.fvt='Inconclusive';end
    L{end+1}='!The transform limit below is only a formal calculation. Do not report it as the final value.';
end
if ~isempty(r.finalFormal)
    L{end+1}=['\lim_{s\to0^+}\left(' tex(g) '\right)=' tex(r.finalFormal)];
end
if ~isempty(r.finalDirect)
    L{end+1}=['\lim_{t\to\infty}\left(' tex(r.f) '\right)=' tex(r.finalDirect)];
elseif strcmp(r.fvt,'Invalid')
    L{end+1}='!No finite final limit exists for this ordinary rational signal.';
else
    L{end+1}='!The direct time limit was not resolved separately.';
end
r.resultLines={['!Initial value theorem   /   ' r.ivt]};
if ~isempty(r.initial),r.resultLines{end+1}=['f(0^+)=' tex(r.initial)];end
r.resultLines{end+1}=['!Final value theorem   /   ' r.fvt];
if ~isempty(r.final)
    r.resultLines{end+1}=['\lim_{t\to\infty}f(t)=' tex(r.final)];
elseif strcmp(r.fvt,'Invalid')
    r.resultLines{end+1}='!No finite final value. See the reduced sF(s) pole check.';
end
C={'#Independent checks','!Compare the time and transform limits. Zero residuals confirm agreement.'};
res={};
if l6finiteValue(r.initialDirect) && ~isempty(r.initial)
    res{end+1}=simplify(r.initialDirect-r.initial);
    C{end+1}=['f(0^+)-\lim_{s\to+\infty}sF(s)=' tex(res{end})];
    if ~isempty(r.dF)
        res{end+1}=simplify(r.dF-g+r.initialDirect);
        C{end+1}=['\mathcal{L}\{f''\}-sF(s)+f(0^+)=' tex(res{end})];
    end
end
if l6finiteValue(r.finalDirect) && ~isempty(r.final)
    res{end+1}=simplify(r.finalDirect-r.final);
    C{end+1}=['\lim_{t\to\infty}f(t)-\lim_{s\to0^+}sF(s)=' tex(res{end})];
elseif strcmp(r.fvt,'Invalid')
    C{end+1}='!The pole test rules out the final-value theorem even if the formal limit looks finite.';
else
    C{end+1}='!No independent final-value equality has been established.';
end
r.verified=~isempty(res) && all(cellfun(@(v)isequal(v,sym(0)),res)) && ...
    strcmp(r.ivt,'Valid') && (strcmp(r.fvt,'Invalid') || (~isempty(r.final) && l6finiteValue(r.finalDirect)));
if ~r.verified,C{end+1}='!Cross-check inconclusive. Review the assumptions and available limits.';end
r.steps=[L r.inverseWork];r.checks=C;
end

function y=l6limit(f,x,dest)
y=sym([]);
try
    if isinf(dest),z=limit(f,x,inf);else,z=limit(f,x,0,'right');end
    if isscalar(z) && ~has(z,x) && ~contains(char(z),{'NaN','undefined','limit(','piecewise(','interval('})
        y=z;
    end
catch
    % A missing limit cannot verify either theorem.
end
end

function ok=l6finiteValue(x)
ok=~isempty(x) && ~contains(char(x),{'Inf','infinity','NaN','undefined'});
end

function l6plot(ax,r,section,scale)
% One pole map, one representative mode per distinct pole or conjugate pair.
% For a signal, plot its actual values rather than an arbitrary modal sum.
ink=[.08 .16 .25]; teal=[.00 .39 .36]; blue=[.10 .31 .66];
rust=[.71 .23 .07]; grey=[.39 .46 .54]; white=[1 1 1];
fs=round(11*scale);
cla(ax,'reset');ax.Toolbar.Visible='off';disableDefaultInteractivity(ax)
hold(ax,'on');ax.Color=white;ax.XColor=ink;ax.YColor=ink;
ax.FontSize=fs;ax.GridColor=ink;ax.GridAlpha=.13;grid(ax,'on')
if r.isValue
    % Resolve the shortest oscillations while displaying the slower tail.
    p=double(r.poles(:)); rates=real(p); freq=max([0;abs(imag(p))]);
    if any(rates>0)
        stop=4/max(rates);
    elseif any(rates<0)
        stop=6/min(abs(rates(rates<0)));
        stop=min(stop,24*pi/max([freq;realmin]));
    elseif freq>0
        stop=8*pi/freq;
    else
        stop=5;
    end
    if ~isfinite(stop)||stop<=0,error('Choose a signal with a finite time scale for plotting.');end
    t=unique([linspace(0,stop,1801),stop*logspace(-9,0,500)]);
    fun=matlabFunction(r.f,'Vars',sym('t'));
    y=fun(t);if isscalar(y),y=repmat(y,size(t));end
    y=reshape(y,1,[]);
    if ~isempty(r.initial),y(1)=double(r.initial);end
    if any(~isfinite(y))||max(abs(imag(y)))>1e-8*max(1,max(abs(y)))
        error('The signal cannot be plotted at real, finite precision over this interval.')
    end
    y=real(y);vals=[0 y];hasFinal=~isempty(r.final)&&isfinite(double(r.final));
    if hasFinal,vals(end+1)=double(r.final);end
    xlim(ax,[-.06 1.06]*stop);ylim(ax,l6span(vals,.16))
    plot(ax,t,y,'Color',teal,'LineWidth',2.4)
    handles=gobjects(0);labels={};
    if hasFinal
        handles(end+1)=plot(ax,[0 stop],repmat(double(r.final),1,2),'--','Color',rust,'LineWidth',1.8);
        labels{end+1}='Final value';
    end
    if ~isempty(r.initial)
        handles(end+1)=plot(ax,0,y(1),'o','Color',blue,'MarkerSize',8,'LineWidth',2,'MarkerFaceColor',white);
        labels{end+1}='Initial value';
    end
    if ~isempty(labels),key(handles,labels);end
    if strcmp(r.mode,'impedance'),detail('Circuit current','Time t (s)','Current (A)');else,detail('Signal for t \geq 0','Time t (s)','f(t)');end
    return
end
if section==1
    p=double(r.poles(:));z=double(r.zeros(:));points=[p;z;0];
    if any(~isfinite(points)),error('A root is outside the numerical range of the plot.');end
    xlim(ax,l6span(real(points),.22));ylim(ax,l6span(imag(points),.22))
    xline(ax,0,'Color',grey,'LineWidth',1.2)
    yline(ax,0,'Color',grey,'LineWidth',1.2)
    % Never move a root to make a label fit. Keep crowded values on Answer.
    x=plot(ax,[real(p);NaN],[imag(p);NaN],'x','Color',rust,'MarkerSize',10,'LineWidth',2.2);
    o=plot(ax,[real(z);NaN],[imag(z);NaN],'o','Color',blue,'MarkerSize',11,'LineWidth',1.9);
    key([x o],{'Poles','Zeros'})
    placed=zeros(0,2);
    for kind=1:2
        if kind==1,v=p;c=rust;else,v=z;c=blue;end
        [u,~,ix]=unique(v);
        for j=1:numel(u)
            m=nnz(ix==j);if m<2,continue;end
            dx=diff(ax.XLim);dy=diff(ax.YLim);
            dots=[real(points) imag(points)]./[dx dy];
            pos=[real(u(j))/dx imag(u(j))/dy];
            for offset=[.065 .1;-.065 .1;.065 -.1;-.065 -.1;0 .137;0 -.137].'
                q=pos+offset.';
                if all(any(abs(dots-q)>[.078 .088],2)) && all(any(abs(placed-q)>[.14 .116],2))
                    text(ax,q(1)*dx,q(2)*dy,sprintf('m=%d',m),'Color',c,...
                        'HorizontalAlignment','center','FontSize',fs,'BackgroundColor',white,'Margin',1)
                    placed(end+1,:)=q; %#ok<AGROW>
                    break
                end
            end
        end
    end
    detail('Pole-zero map','Real part \sigma (1/s)','Imaginary part \omega (rad/s)')
    return
end
[~,p,mult]=l6modecount(r.poles);
a=real(p(section-1));w=abs(imag(p(section-1)));m=mult(section-1);
% Show the highest power only. Lower powers and amplitudes depend on residues.
stop=Inf;
if a~=0,stop=min(40,5+m)/abs(a);end
if w>0,stop=min(stop,10*pi/w);end
if ~isfinite(stop)||stop<=0,stop=5;end
t=linspace(0,stop,1201);
env=(t/stop).^(m-1).*exp(a*t);env=env/max(env);
y=env.*cos(w*t);
xlim(ax,[-.05 1.05]*stop);yline(ax,0,'Color',grey)
if w>0
    ylim(ax,[-1.28 1.28])
    plot(ax,t,env,'--','LineWidth',1.25,'Color',rust)
    plot(ax,t,-env,'--','LineWidth',1.25,'Color',rust)
    param=sprintf('\\sigma = %.3g,   |\\omega| = %.3g',a,w);
else
    ylim(ax,[-.16 1.22]);param=sprintf('p = %.4g',a);
end
plot(ax,t,y,'Color',teal,'LineWidth',2.3)
detail({sprintf('Mode only, m = %d',m),param},'Time t (s)','Normalised amplitude')
    function detail(cap,xlab,ylab)
        title(ax,cap,'Color',ink,'FontSize',fs+1,'Interpreter','tex')
        xlabel(ax,xlab,'Color',ink,'FontSize',fs,'Interpreter','tex')
        ylabel(ax,ylab,'Color',ink,'FontSize',fs,'Interpreter','tex')
    end
    function key(h,words)
        legend(ax,h,words,'Location','northoutside','Orientation','horizontal',...
            'TextColor',ink,'Box','off','FontSize',fs,'Interpreter','none')
    end
end

function lim=l6span(v,pad)
lo=min(v(:));hi=max(v(:));d=hi-lo;
if d==0,lim=lo+[-1 1];else,lim=[lo-pad*d hi+pad*d];end
end

function [n,p,mult]=l6modecount(raw)
v=double(raw(:));v=v(imag(v)>=0);[p,~,id]=unique(v);
n=numel(p);mult=zeros(n,1);
for k=1:n,mult(k)=nnz(id==k);end
end

function openLT6()
ink=[.079 .15 .24];muted=[.28 .36 .43];teal=[.005 .39 .36];
white=[1 1 1];gray=[.935 .955 .97];pale=[.89 .965 .945];red=[.69 .18 .08];
screen=get(groot,'ScreenSize');
w=min(1360,screen(3)-70);h=min(800,screen(4)-115);
win=uifigure('Name','LT6    |    Poles, stability and limits','Tag','SDU_LT6',...
    'AutoResizeChildren','off','Color',white,'Visible','off','Position',[40 55 w h]);
movegui(win,'center')
layout=uigridlayout(win,[1 2],'Padding',[0 0 0 0],'ColumnSpacing',0,...
    'ColumnWidth',{340,'1x'},'BackgroundColor',white);
form=uigridlayout(layout,[3 1],'Padding',[14 12 14 12],...
    'RowHeight',{35,'1x',40},'RowSpacing',9,'BackgroundColor',gray);
bar=uigridlayout(form,[1 2],'Padding',[0 0 0 0],'ColumnWidth',{'1x',74},...
    'ColumnSpacing',8,'BackgroundColor',gray);
keys={'transfer','ode','hurwitz','time','transform','impedance'};
mode=uidropdown(bar,'Items',{'Poles and zeros','From ODE','Hurwitz test','From f(t)','From F(s)','Series circuit'},...
    'ItemsData',keys,'FontSize',14,'BackgroundColor',white,'FontColor',ink,...
    'Tag','mode','ValueChangedFcn',@switchMode);
btn(bar,'Demo',@demo,white,teal,'demo');
fields=uigridlayout(form,[9 1],'Padding',[0 0 14 0],'RowSpacing',6,...
    'Scrollable','on','BackgroundColor',gray);
heading=note(fields,'',16,ink,true);
hint=note(fields,'',13,muted,false);
pieces=area(fields,'pieces');
auxLabel=note(fields,'',14,ink,true);
aux=area(fields,'extra');
check=note(fields,'Check   /   optional',14,ink,true);
candidate=area(fields,'candidate');
foot=note(fields,'',13,muted,false);
note(fields,'Use * for products and ^ for powers. Time in seconds. Symbolic Math Toolbox.',13,muted,false);
go=btn(form,'Solve',@solve,teal,white,'solve');go.FontSize=16;
out=uigridlayout(layout,[4 1],'Padding',[14 12 14 12],'RowSpacing',9,...
    'RowHeight',{34,36,32,'1x'},'BackgroundColor',white);
head=uigridlayout(out,[1 3],'Padding',[0 0 0 0],'ColumnSpacing',6,...
    'ColumnWidth',{'1x',84,54},'BackgroundColor',white);
state=note(head,'',15,teal,true);state.Tag='status';
editBtn=btn(head,'Inputs',@(~,~)toggle(true),gray,ink,'edit');
larger=btn(head,'A +',@scale,gray,ink,'scale');larger.Tooltip='Toggle larger equations and explanations.';
tabs=uigridlayout(out,[1 4],'Padding',[0 0 0 0],'ColumnSpacing',6,...
    'ColumnWidth',{'1x','1x','1x','1x'},'BackgroundColor',white);
names={'Answer','Working','Checks','Graphs'};tab=cell(1,4);
for k=1:4
    tab{k}=btn(tabs,names{k},@(~,~)show(k,1),gray,ink,names{k});
end
nav=uigridlayout(out,[1 3],'Padding',[0 0 0 0],'ColumnSpacing',6,...
    'ColumnWidth',{64,'1x',64},'BackgroundColor',white);
prev=btn(nav,'Back',@navigate,gray,ink,'back');
picker=uidropdown(nav,'Items',{'Overview'},'FontSize',13,'BackgroundColor',white,...
    'FontColor',ink,'Tag','section','ValueChangedFcn',@navigate);
next=btn(nav,'Next',@navigate,gray,ink,'next');
page=uipanel(out,'BorderType','none','BackgroundColor',white,'Tag','page');
summary=[]; view=1;section=1; fs=14; busy=false; narrow=false;
cache=containers.Map('KeyType','char','ValueType','double');
widthUsed=0;heightUsed=0;showForm=true;message=''; 
win.Visible='on';drawnow
win.SizeChangedFcn=@resize;
resize([],[])
switchMode([],[])

    function h=note(parent,str,sz,col,bold)
        h=uilabel(parent,'Text',str,'FontSize',sz,'FontColor',col,'WordWrap','on','Interpreter','none');
        if bold,h.FontWeight='bold';end
    end
    function h=btn(parent,str,cb,bg,col,tag)
        h=uibutton(parent,'Text',str,'ButtonPushedFcn',cb,'FontWeight','bold',...
            'FontSize',13,'FontColor',col,'BackgroundColor',bg,'Tag',tag);
    end
    function h=area(parent,tag)
        h=uitextarea(parent,'FontName','Consolas','FontSize',15,'FontColor',ink,...
            'BackgroundColor',white,'Tag',tag,'WordWrap','on','ValueChangedFcn',@dirty,'ValueChangingFcn',@dirty);
    end
    function switchMode(~,~)
        showAux=strcmp(mode.Value,'impedance');
        aux.Visible=showAux;auxLabel.Visible=showAux;
        if showAux
            fields.RowHeight={'fit','fit',72,'fit',60,'fit',56,'fit','fit'};
        else
            fields.RowHeight={'fit','fit',112,0,0,'fit',60,'fit','fit'};
        end
        auxLabel.Text='Voltage transform V(s)';
        check.Text='My LT6 classification   /   optional';
        foot.Text='Enter stable, marginal or unstable. Use numerical coefficients. Graphs show the pole map and representative transients.';
        if any(strcmp(mode.Value,{'impedance','transform','time'}))
            check.Text='My limits   /   optional';
            foot.Text='Enter initial, final. Use invalid if a theorem fails. Leave a slot blank to skip it. Symbolic parameters are positive. Graphs require numbers.';
        end
        switch mode.Value
            case 'transfer'
                heading.Text='LT6    /    Transfer G(s)';
                hint.Text='One proper rational expression in s. Use parentheses around denominators. Check input-output stability after cancellation.';
            case 'ode'
                heading.Text='LT6    /    Equation at rest';
                hint.Text='Put one equation per line in signal order. Use single letters, e.g. y'' + 5*y = u(t). Zero pre-switch state. Calls lt5transfer.';
            case 'hurwitz'
                heading.Text='LT6    /    Polynomial Q(s)';
                hint.Text='Enter the characteristic polynomial in s. Missing powers count as zero. Working shows all leading determinants.';
            case 'time'
                heading.Text='LT6    /    Signal f(t)';
                hint.Text='Enter the formula for t > 0. Use exp(-t), sin(2*t) or cos(t). Ordinary signals with rational transforms only.';
            case 'transform'
                heading.Text='LT6    /    Transform F(s)';
                hint.Text='Enter a strictly proper rational signal transform in s. No impulses or delays. Uses inverseLT for compact inverses.';
            case 'impedance'
                heading.Text='LT6    /    Impedance Z(s)';
                hint.Text='Enter total series impedance in ohms with zero initial energy. Use R, L*s and 1/(C*s). Enter the source transform below.';
        end
        demo([],[])
    end
    function dirty(~,~)
        if busy || (isempty(summary) && isempty(message) && startsWith(state.Text,'Edited')),return;end
        summary=[];message='';state.Text='Edited    /    press Solve';state.FontColor=muted;
        show(1,1)
    end
    function demo(~,~)
        if busy,return;end
        switch mode.Value
            case 'transfer'
                pieces.Value={'(s+7)/((s+2)^2+9)'};
            case 'ode'
                pieces.Value={'y''''+5*y''+6*y=2*u''+u(t)'};
            case 'hurwitz'
                pieces.Value={'s^3+6*s^2+9*s+10'};
            case 'time'
                pieces.Value={'2+5*exp(-4*t)'};
            case 'transform'
                pieces.Value={'7/(s+3)'};
            case 'impedance'
                pieces.Value={'4+2*s'};aux.Value={'12/s'};
        end
        candidate.Value={''};scroll(fields,'top')
        dirty([],[])
    end
    function toggle(flag)
        showForm=flag;
        if narrow
            if flag
                delete(page.Children)
                form.Visible='on';out.Visible='off';layout.ColumnWidth={'1x',0};
            else
                form.Visible='off';out.Visible='on';layout.ColumnWidth={0,'1x'};
            end
            editBtn.Visible='on';head.ColumnWidth={'1x',64,46};
        else
            form.Visible='on';out.Visible='on';editBtn.Visible='off';head.ColumnWidth={'1x',0,50};
            layout.ColumnWidth={max(304,min(375,round(.315*win.Position(3)))),'1x'};
        end
    end
    function scale(~,~)
        if fs==14,fs=17;larger.Text='A -';else,fs=14;larger.Text='A +';end
        show(view,section)
    end
    function navigate(src,~)
        if strcmp(src.Tag,'back'),dest=section-1;elseif strcmp(src.Tag,'next'),dest=section+1;else,dest=picker.Value;end
        show(view,dest)
    end
    function resize(~,~)
        if ~isvalid(win),return;end
        narrow=win.Position(3)<790;
        toggle(showForm)
        if ~busy && (~narrow || ~showForm) && (~isempty(summary) || ~isempty(message))
            if abs(win.Position(3)-widthUsed)>2 || abs(win.Position(4)-heightUsed)>2
                show(view,section)
            end
        end
    end
    function solve(~,~)
        if busy,return;end
        busy=true;summary=[];message='';go.Enable='off';go.Text='Calculating...';
        state.Text='Calculating...';state.FontColor=muted;
        delete(page.Children);drawnow
        try
            more=[];
            if strcmp(mode.Value,'impedance')
                more=strtrim(strjoin(cellstr(string(aux.Value)),' '));
                if isempty(more),error('Enter the source voltage transform.');end
            end
            own=strjoin(cellstr(string(candidate.Value)),' ');
            data=pieces.Value;
            if ~strcmp(mode.Value,'ode'),data=strjoin(cellstr(string(data)),' ');end
            [~,~,s]=lt6analysis(mode.Value,data,own,more);
            if ~isvalid(win),return;end
            summary=s;
            if s.verified,state.Text='Checks passed';state.FontColor=teal;
            else,state.Text='Check inconclusive';state.FontColor=muted;end
            if ~strcmp(s.comparison,'Unchecked')
                state.Text=['Your answer    /    ' s.comparison];
                if ~strcmp(s.comparison,'Correct'),state.FontColor=red;end
            end
        catch err
            if ~isvalid(win),return;end
            message=err.message;state.Text='Check input';state.FontColor=red;
        end
        go.Enable='on';go.Text='Solve';busy=false;
        toggle(false)
        show(1,1)
    end

    function show(whichView,number)
        if busy || ~isvalid(win),return;end
        busy=true;
        delete(page.Children)
        win.UserData=summary;
        if isempty(summary),whichView=1;end
        view=whichView;
        for i=1:4
            tab{i}.Enable=i==1 || (~isempty(summary) && (i~=4 || ~isempty(summary.graphs)));
            if view==i
                tab{i}.BackgroundColor=ink;tab{i}.FontColor=white;
            else
                tab{i}.BackgroundColor=gray;tab{i}.FontColor=ink;
            end
        end
        page.BackgroundColor=white;
        if isempty(summary)
            titles={'Input'};pages={{'!Edit the inputs, then press Solve.'}};
            if ~isempty(message),pages={{'#Check input',['!' message]}};end
        elseif view==1
            page.BackgroundColor=pale;
            cap='Poles and stability';
            if summary.isValue,cap='Initial and final values';end
            titles={cap};
            pages={[{['#' cap]} summary.resultLines summary.preview]};
        elseif view==4
            titles=summary.graphs;
        else
            if view==2
                [titles,pages]=lt6pages(summary.steps,1);
            else
                [titles,pages]=lt6pages(summary.checks,1);
            end
        end
        N=numel(titles);section=max(1,min(number,N));
        if N>1
            nav.Visible='on';out.RowHeight={34,36,32,'1x'};
            labels=cell(1,N);
            for j=1:N,labels{j}=sprintf('%d/%d    %s',j,N,titles{j});end
            picker.ItemsData=[];picker.Items=labels;picker.ItemsData=1:N;picker.Value=section;
            picker.Tooltip=titles{section};
            prev.Enable=section>1;next.Enable=section<N;
        else
            nav.Visible='off';out.RowHeight={34,36,0,'1x'};
        end
        drawnow
        if ~isvalid(win),return;end
        widthUsed=win.Position(3);heightUsed=win.Position(4);
        if narrow && showForm,busy=false;return;end
        % InnerPosition can still refer to the previous frame during a
        % resize callback. Use the actual window and grid allocation.
        areaWidth=widthUsed-layout.ColumnWidth{1}-sum(out.Padding([1 3]));
        try
            if view==4
                grid=uigridlayout(page,[1 1],'Padding',[3 4 3 4],'BackgroundColor',white);
                ax=uiaxes(grid);l6plot(ax,summary,section,fs/14)
            else
                lt6paint(page,pages{section},fs,ink,teal,cache,areaWidth);
            end
        catch err
            if ~isvalid(win),return;end
            delete(page.Children);
            lt6paint(page,{'#Display unavailable',['!' err.message]},fs,ink,red,cache,areaWidth)
        end
        busy=false;
        if isvalid(win) && ~isempty(summary) && (~narrow || ~showForm) && ...
                (abs(win.Position(3)-widthUsed)>2 || abs(win.Position(4)-heightUsed)>2)
            resize([],[])
        end
    end
end

function [titles,pages]=lt6pages(L,group)
% Keep related steps together, with headings repeated inside the page.
beg=find(startsWith(L,'#'));beg=beg(:).';
if isempty(beg) || beg(1)~=1,beg=[1 beg];end
beg=[beg(1:group:end),numel(L)+1];
titles=cell(1,numel(beg)-1);pages=titles;
for j=1:numel(titles)
    pages{j}=L(beg(j):beg(j+1)-1);
    title=regexprep(L{beg(j)},'^#\d*\s*','');
    if numel(title)>27,title=[title(1:24) '...'];end
    titles{j}=title;
end
end

function lt6paint(parent,lines,fs,ink,accent,cache,areaWidth)
% Measure each rendered formula in a separate intrinsic-width column.
% A nested fraction therefore takes both its true height and true width.
% Widths are cached by font size and formula, never by the screen size.
lines=cellfun(@strtrim,lines(:).','UniformOutput',false);
margin=64;mathSize=fs+3;
width=max(110,areaWidth-margin);
id=0;
for pass=1:18
    widths=lt6measure(parent,lines,mathSize,cache);
    big=find(widths>width);
    if isempty(big),break;end
    for j=fliplr(big(:).')
        z=lines{j};
        [pair,id]=lt6break(z,id);
        if pass==18 || isempty(pair)
            % An indivisible, excessively long numeral or unsupported token.
            % Retain all characters and explicitly label the exact source.
            pair={'!Exact LaTeX for an indivisible expression',['!' z]};
        end
        lines=[lines(1:j-1) pair lines(j+1:end)];
    end
end
g=uigridlayout(parent,[numel(lines) 1],'ColumnWidth',{'1x'},...
    'RowHeight',repmat({'fit'},1,numel(lines)),'Padding',[15 16 24 16],...
    'BackgroundColor',parent.BackgroundColor,'Scrollable','on','RowSpacing',11);
for j=1:numel(lines)
    z=lines{j};
    if startsWith(z,'#') || startsWith(z,'!')
        col=ink;weight='normal';sizeText=fs;
        if z(1)=='#',col=accent;weight='bold';sizeText=fs+1;end
        step=max(10,floor(width/(sizeText+1)));
        body=regexprep(z(2:end),['(\S{' num2str(step) '})(?=\S)'],['$1' newline]);
        uilabel(g,'Text',body,'FontSize',sizeText,'FontColor',col,'WordWrap','on',...
            'FontWeight',weight,'Interpreter','none');
    else
        uilabel(g,'Text',['$$' z '$$'],'FontSize',mathSize,'Interpreter','latex',...
            'FontColor',ink,'UserData',[cache([num2str(mathSize) '/' z]) width]);
    end
end
drawnow
end

function widths=lt6measure(parent,lines,sz,cache)
prefix=[num2str(sz) '/'];
widths=zeros(size(lines));
ids=find(~startsWith(lines,'#') & ~startsWith(lines,'!'));
if isempty(ids),return;end
keys=strcat(prefix,lines(ids));
todo=unique(keys(~isKey(cache,keys)),'stable');
for first=1:36:numel(todo)
    group=todo(first:min(numel(todo),first+35));n=numel(group);
    probe=uipanel(parent,'Position',[1 1 4 4],'BorderType','none','BackgroundColor',parent.BackgroundColor);
    cleanup=onCleanup(@()delete(probe));
    grid=uigridlayout(probe,[1 n],'Padding',[0 0 0 0],'ColumnSpacing',0,...
        'ColumnWidth',repmat({'fit'},1,n),'RowHeight',{'fit'},'Scrollable','on',...
        'BackgroundColor',parent.BackgroundColor);
    labels=gobjects(1,n);
    for j=1:n
        labels(j)=uilabel(grid,'Text',['$$' group{j}(numel(prefix)+1:end) '$$'],...
            'FontSize',sz,'Interpreter','latex');
    end
    elapsed=tic;last=zeros(1,n);stable=0;
    while toc(elapsed)<4
        drawnow;pause(.035)
        if ~isvalid(parent),return;end
        pos=vertcat(labels.Position);w=pos(:,3).';
        if all(w>0) && ~any(w==31 & pos(:,4).'==22) && isequal(w,last)
            stable=stable+1;
            if stable>=2,break;end
        else
            stable=0;
        end
        last=w;
    end
    for j=1:n
        if w(j)>0 && ~(w(j)==31 && pos(j,4)==22)
            cache(group{j})=ceil(w(j));
        else
            cache(group{j})=numel(group{j})*sz;
        end
    end
    clear cleanup
end
for j=1:numel(ids),widths(ids(j))=cache(keys{j});end
end

function [pair,id]=lt6break(z,id)
% Only break outside braces, exponents, function arguments and brackets.
% Inside a large fraction or grouped product define an auxiliary quantity
% instead of cutting through a denominator or stretching a delimiter.
pair={};idx=lt6cuts(z);n=numel(z);
if ~isempty(idx)
    % Prefer intact list elements and individual polynomial terms.
    % Reserve a product split for terms that are themselves too wide.
    cuts=idx(z(idx)==',');
    if isempty(cuts),cuts=idx(ismember(z(idx),'+-'));end
    if ~isempty(cuts),idx=cuts;end
    [~,i]=min(abs(idx-(n+1)/2));
    k=idx(i);
    a=strtrim(z(1:k-1));b=strtrim(z(k:end));
    if endsWith(a,'\quad') || endsWith(a,'\qquad')
        a=regexprep(a,'\\q?quad$','');
    end
    if startsWith(b,'\,')
        b=['\cdot ' b(3:end)];
    elseif startsWith(b,',')
        a=[a ','];b=strtrim(regexprep(b,'^,\s*(\\q?quad)?',''));
    end
    if ~isempty(a) && ~isempty(b),pair={a,b};return;end
end
% Find matched groups, including the braces within a \frac. Extract only
% complete expressions with a legal inner line break.
stack=[];best=[];amount=0;
for k=1:n
    if k>1 && z(k-1)=='\',continue;end
    if ismember(z(k),'([{')
        stack(end+1)=k; %#ok<AGROW>
    elseif ismember(z(k),')]}') && ~isempty(stack)
        a=stack(end);stack(end)=[];b=k-1;
        if b>=6 && strcmp(z(b-5:b),'\right'),b=b-6;end
        if b-a>max(9,amount) && ~isempty(lt6cuts(z(a+1:b)))
            amount=b-a;best=[a b];
        end
    end
end
if ~isempty(best)
    id=id+1;name=['D_{' num2str(id) '}'];a=best(1);b=best(2);
    if ~isempty(regexp(z(a+1:b),'(?<![a-z\\])t(?![a-z])','once'))
        name=[name '(t)'];
    elseif ~isempty(regexp(z(a+1:b),'(?<![a-z\\])s(?![a-z])','once'))
        name=[name '(s)'];
    end
    pair={[z(1:a) name z(b+1:end)],[name '=' z(a+1:b)]};
end
end

function idx=lt6cuts(z)
idx=[];depth=0;
for k=1:numel(z)
    c=z(k);
    if ismember(c,'([{')
        depth=depth+1;
    elseif ismember(c,')]}')
        depth=max(0,depth-1);
    elseif depth==0 && k>1 && k<numel(z)
        if ismember(c,'+-=,') && ~ismember(z(k-1),'^_=\')
            if ~isempty(strtrim(z(1:k-1))) && ~isempty(strtrim(z(k+1:end)))
                idx(end+1)=k; %#ok<AGROW>
            end
        elseif c=='\' && startsWith(z(k:end),'\,') && k>3 && k<numel(z)-3
            idx(end+1)=k; %#ok<AGROW>
        elseif c=='\' && startsWith(z(k:end),'\longleftrightarrow')
            idx(end+1)=k; %#ok<AGROW>
        end
    end
end
if ~isempty(idx)
    useful=idx(idx>3 & idx<numel(z)-2);
    if ~isempty(useful),idx=useful;end
end
end

