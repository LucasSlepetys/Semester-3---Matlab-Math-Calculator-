function [a,steps,r]=SystemAnalysis(mode,varargin)
%SYSTEMANALYSIS   Laplace Transform | LTI systems, stability and limits.
% Run without inputs to open the interface. All calculations run locally.
% Requires Symbolic Math Toolbox. Keep LaplaceTools.m (display) and
% LaplaceTransform.m (inverse working) with this file.
%
% LT5   Calculate a transfer function at rest.
% [T,steps,r] = SystemAnalysis('ode',"3*y''+4*y'+y=2*u(t)")
% [T,steps,r] = SystemAnalysis('ode',["x'+a*x=u(t)"; "y'+b*y=k*x(t)"])
% [T,steps,r] = SystemAnalysis('series',{'K','(s+1)/(s+5)'})
% [T,steps,r] = SystemAnalysis('negative','G','J','G/(1+G*J)')
% [T,steps,r] = SystemAnalysis('positive','2/(s+5)','1/2')
% [T,steps,r] = SystemAnalysis('delay','9/4','-2','-2*exp(-9*s/4)')
% Arguments are mode, input, optional extra and optional proposed T(s).
% Use [] for extra in ode/series. Feedback uses the return gain as extra.
% Delay takes a duration in seconds and uses the constant gain as extra.
% Use one equation or block per row in signal order. See r.stages, r.forward,
% r.preview, r.checks and r.comparison. Signals are single letters with
% primes before (t), constant coefficients and orders from 0 to 6.
%
% LT6   Analyse a system, signal or circuit.
% [a,steps,r] = SystemAnalysis('transfer','(s+7)/((s+2)^2+9)','stable')
% [a,steps,r] = SystemAnalysis('stabilityode',"2*y''+7*y'+4*y=3*u'+u(t)")
% [a,steps,r] = SystemAnalysis('hurwitz','s^3+6*s^2+9*s+10')
% [a,steps,r] = SystemAnalysis('hurwitz','s^3+3*s^2+5*s+K','K=4')
% With one real gain, a.intervals is an exact matrix of open [lower upper]
% bounds for strict stability at full order. a.positive restricts it to K>0.
% [a,steps,r] = SystemAnalysis('time','2+5*exp(-4*t)','7,2')
% [a,steps,r] = SystemAnalysis('transform','7/(s+3)','7,0')
% [a,steps,r] = SystemAnalysis('impedance','R+L*s',[], 'V/s')
% Arguments are mode, input, optional proposed answer and (circuit only)
% the voltage transform. Use [] for an omitted proposed answer. For limits,
% use initial,final or leave either slot blank. Use "invalid" if a theorem
% does not apply. For stability use stable, marginal or unstable.
% In the first three examples a contains order, poles, zeros, classification
% and Hurwitz minors. In the last three a contains initial, final and verdicts.
% Model: real continuous-time scalar causal LTI. Pole maps need numeric
% proper rational transfers of degree <= 10. Cancellations concern I/O only.
% For f(t), F(s) and Z(s), parameters denote positive real constants.
% Smooth ordinary right-hand signals with strictly proper rational transforms.
% Time is in seconds. Zero state before switch-on for equations and circuits.
% For a response with nonzero initial values use DifferentialEquations.m.
%
% LT7   All systems start at rest. Use real numerical coefficients, except
% for a symbolic step height or a single unknown in identify.
% [a,steps,r]=SystemAnalysis('steady','6/(s+3)','2','2,2/3')
% [a,steps,r]=SystemAnalysis('steady','5/s','1/s^2')
% Compare unit gain and unity feedback SSE using 'gain,error'.
% [h,steps,r]=SystemAnalysis('impulse',"2*y'+7*y=3*u(t)")
% [x,steps,r]=SystemAnalysis('impulse','3/(2*s+7)','1')
% Enter a transfer or ODE, then optional input u(t) and optional answer.
% Omit u or use [] to find h. Otherwise x is returned and r.h retains h.
% [a,steps,r]=SystemAnalysis('identify','4/(s+k)','4*exp(-7*t)',1,'3')
% Give forward G, measured h, return B (1 by default, 0 for no feedback)
% and optional proposed parameter. a lists the admissible real values.

if nargin==0
    LaplaceTools('System Analysis',@SystemAnalysis);
    return
end
keys={'ode','series','negative','positive','delay','transfer',...
      'stabilityode','hurwitz','time','transform','impedance',...
      'steady','impulse','identify'};
switch mode
    case '@modes'
        a={'ODE to transfer','Series blocks','Negative feedback','Positive feedback',...
           'Transport delay','Poles and zeros','ODE to stability','Hurwitz test',...
           'Limits from f(t)','Limits from F(s)','Series circuit',...
           'Steady gain and error','Impulse response','Identify from h(t)'};
    case '@form'
        a=systemForm(keys{varargin{1}});
    case '@solve'
        a=systemReport(keys{varargin{1}},varargin{2});
    otherwise
        % Preserve the earlier unambiguous prefix calls (e.g. 'imp').
        if any(strcmpi(mode,{'i','im','imp'})),mode='impedance';end
        key=validatestring(mode,keys);
        if strcmp(key,'steady')
            [a,steps,r]=ssSolve(varargin{:});
        elseif strcmp(key,'impulse')
            [a,steps,r]=irSolve(varargin{:});
        elseif strcmp(key,'identify')
            [a,steps,r]=idSolve(varargin{:});
        elseif any(strcmp(key,keys(1:5)))
            [a,steps,r]=transferRatio(key,varargin{:});
        else
            if strcmp(key,'stabilityode'),key='ode';end
            [a,steps,r]=analyse(key,varargin{:});
        end
end
end

function f=systemForm(key)
% Only UI defaults live here. Every calculation uses the submitted values.
ratio='My T(s)   /   optional';
classification='My stability class   /   optional';
limits='My initial, final   /   optional';
f.lecture='LT5';
if any(strcmp(key,{'transfer','stabilityode','hurwitz','time','transform','impedance'}))
    f.lecture='LT6';
end
f.heights=[100 55];
switch key
    case 'steady'
        f=ssForm();
    case 'impulse'
        f=irForm();
    case 'identify'
        f=idForm();
    case 'ode'
        f.labels={'Equations at rest',ratio};
        f.demo={sprintf('3*x''+2*x=4*u(t)\ny''+5*y=x(t)'),''};
        f.hint='One equation per line in signal order. Put the output on the left. Write primes before (t).';
        f.note='Use single-letter signals, e.g. y'' + a*y = k*u(t). Constant coefficients, order up to 6. All pre-switch values are zero.';
    case 'series'
        f.labels={'Forward blocks',ratio};
        f.demo={sprintf('K\n(s+1)/(s+5)'),''};
        f.hint='One gain in s per line. Each output feeds the next block. Put parentheses around denominators.';
        f.note='Use G or G(s) for an abstract block and exp(-d*s) for a delay of d seconds. The system starts at rest.';
    case {'negative','positive'}
        f.labels={'Forward blocks','Return gain H(s)',ratio};
        if strcmp(key,'negative')
            f.demo={'4/(s+5)','2/(s+1)',''};
        else
            f.demo={'1/(s+6)','1/3',''};
        end
        f.heights=[85 48 52];
        f.hint='Enter one forward gain per line in signal order. The selected mode sets the sign at the summing point.';
        f.note='One outer loop at rest. Use 1 for unity return and G for an abstract gain. Check the feedback sign in the plot.';
    case 'delay'
        f.labels={'Delay d in seconds','Constant gain k',ratio};
        f.demo={'5/2','3/2',''};
        f.heights=[48 48 52];
        f.hint='Give a nonnegative duration or a ratio such as L/v. Use consistent distance and speed units.';
        f.note='Use 1 for unchanged amplitude. Numeric inputs show a step plot. Symbolic inputs show a diagram. Input is causal.';
    case {'transfer','stabilityode','hurwitz'}
        f.note='Enter stable, marginal or unstable. Use numeric coefficients. Time in seconds. Graphs show pole locations and individual modes.';
        if strcmp(key,'transfer')
            f.labels={'Transfer function G(s)',classification};
            f.demo={'(s+7)/((s+2)^2+9)',''};
            f.hint='Use a proper rational expression in s. Check input-output stability after cancellation. Order up to 10.';
        elseif strcmp(key,'stabilityode')
            f.labels={'Equations at rest',classification};
            f.demo={'y''''+5*y''+6*y=2*u''+u(t)',''};
            f.hint='One equation per line in signal order. Use single letters, e.g. y'' + 5*y = u(t). Zero pre-switch state.';
        else
            f.labels={'Characteristic polynomial Q(s)','My stability or test gain   /   optional'};
            f.demo={'s^3+6*s^2+9*s+10',''};
            f.hint='Enter Q(s) or Q(s)=0. One unknown gain gives its stable ranges, e.g. s^3+3*s^2+5*s+K.';
            f.note=['Numeric Q: check stable, marginal or unstable. With one real gain leave the check blank or try K=4. ' ...
                'Use polynomial coefficients. Missing powers count as zero.'];
        end
    case {'time','transform','impedance'}
        f.note='Use initial,final or leave either slot blank. Type invalid for an inapplicable theorem. Parameters are positive. Graphs require numbers.';
        if strcmp(key,'time')
            f.labels={'Signal f(t)',limits};
            f.demo={'2+5*exp(-4*t)',''};
            f.hint='Enter the formula for t > 0 in seconds. Use exp(-t), sin(2*t) or cos(t). Rational transforms only.';
        elseif strcmp(key,'transform')
            f.labels={'Signal transform F(s)',limits};
            f.demo={'7/(s+3)',''};
            f.hint='Use a strictly proper rational transform in s. No impulses or delays. Inverse working is attempted through order 4.';
        else
            f.labels={'Total impedance Z(s)','Voltage transform V(s)',limits};
            f.demo={'4+2*s','12/s',''};
            f.heights=[64 54 48];
            f.hint='Series circuit with zero stored energy. Use R, L*s and 1/(C*s) in ohms. Enter the source transform separately.';
        end
end
end

function p=systemReport(key,fields)
% Turn the UI values into the same inputs accepted by the public API.
form=systemForm(key);
if ~iscell(fields) || numel(fields)~=numel(form.labels)
    error('The selected mode needs %d input fields.',numel(form.labels))
end
if strcmp(form.lecture,'LT7')
    [~,~,p]=SystemAnalysis(key,fields{:});
    switch key
        case 'impulse'
            p.reuse={'h(t), t >= 0',p.h;'G(s)',p.G};
            if isfield(p,'x'),p.reuse=[{'x(t), t >= 0',p.x;'X(s)',p.X;'U(s)',p.U};p.reuse];end
        case 'steady'
            p.reuse={'Y(s)',p.Y;'G(s)',p.G;'R(s)',p.R};
            if ~isempty(p.T),p.reuse=[p.reuse;{'T(s)',p.T;'E(s)',p.E;'X(s)',p.X}];end
        case 'identify'
            p.reuse={'M(s)',p.measured;'T(s)',p.T};
            if isscalar(p.values),p.reuse=[{char(p.parameter),p.values};p.reuse];end
    end
    return
end
for j=1:numel(fields)-1
    if isempty(strtrim(fields{j})),error('Enter %s.',form.labels{j});end
end
if any(strcmp(key,{'ode','series','negative','positive','stabilityode'}))
    data=fields{1}; % Keep each stage on a separate line.
else
    data=singleExpression(fields{1});
end
own=singleExpression(fields{end});
extra=[];
if numel(fields)==3,extra=singleExpression(fields{2});end
if strcmp(form.lecture,'LT5')
    [T,work,s]=transferRatio(key,data,extra,own);
    p.reuse={'T(s)',T};
    title='#Overall transfer function';
    count=1;
    if isempty(s.sign),count=ceil(numel(s.stages)/3);end
    p.graphs=cell(1,count);
    for j=1:count
        p.graphs{j}=sprintf('Path %d to %d',3*j-2,min(3*j,numel(s.stages)));
    end
    if strcmp(key,'delay'),p.graphs={'Time shift and gain'};end
    if ~isempty(s.sign),p.graphs={'Feedback loop'};end
    p.plot=@(ax,k,scale)lt5diagram(ax,s,k,scale);
else
    if strcmp(key,'stabilityode'),key='ode';end
    [~,work,s]=analyse(key,data,own,extra);
    title='#Poles and stability';
    if s.isValue
        title='#Initial and final values';p.reuse={'F(s)',s.F};
        if isscalar(s.f),p.reuse(end+1,:)={'f(t), t > 0',s.f};end
    elseif strcmp(key,'hurwitz')
        if isfield(s,'gain'),title='#Strict stability by gain';end
        p.reuse={'Q(s)',s.Q};
    else
        p.reuse={'G(s)',s.G;'Q(s)',s.Q};
    end
    p.graphs=s.graphs;
    p.plot=[];
    if ~isempty(p.graphs),p.plot=@(ax,k,scale)l6plot(ax,s,k,scale);end
end
p.answer=[{title} s.resultLines];
p.preview=s.preview;
p.working=reshape(work,1,[]);
p.checks=reshape(s.checks,1,[]);
if ~strcmp(s.comparison,'Unchecked')
    p.status=['Your answer  /  ' s.comparison];
elseif s.verified
    p.status='Checks passed';
else
    p.status='Check inconclusive';
end
end

function out=singleExpression(raw)
out=strtrim(regexprep(raw,'[\r\n]+',' '));
end

function [T,steps,r]=transferRatio(mode,rows,extra,candidate)
% LT5   Zero-state transfer functions, block combinations and diagrams.
if nargin<2,error('Choose a mode and provide its input.');end
if nargin<3,extra=[];end
if nargin<4,candidate=[];end
mode=validatestring(mode,{'ode','series','negative','positive','delay'});
if ischar(rows),rows=string(cellstr(rows));end
rows=strip(splitlines(join(reshape(string(rows),[],1),newline,1)));
rows(rows=="")=[];
n=numel(rows);
if n==0 || n>30,error('Enter 1 to 30 nonempty rows in signal order.');end
loop=any(strcmp(mode,{'negative','positive'}));
delay=strcmp(mode,'delay');ode=strcmp(mode,'ode');
if loop || delay
    if isempty(extra),extra=1;end
elseif ~isempty(extra)
    error('The extra argument applies only to a feedback path or delay. Use [] here.')
end
s=sym('s');r.mode=mode;r.H=sym(0);r.sign='';r.delay=[];r.gain=[];
r.stages=sym(zeros(1,n));r.names=[{'u'} arrayfun(@(k)sprintf('w%d',k),1:n-1,'UniformOutput',false) {'y'}];
r.equations=struct([]);r.candidate=[];r.comparison='Unchecked';
preview={'#What MATLAB read','!Scalar LTI system at rest. Time in seconds, s in inverse seconds.'};
steps={};checks={'#System identity'};tex=@latex;
if delay
    if n~=1,error('Duration needs one expression in seconds, such as 7/3 or L/v.');end
    d=readGain(rows(1),'Duration');k=readGain(extra,'Gain');
    if has(d,s)||has(k,s),error('Duration and gain must be constants independent of s.');end
    if isAlways(d<0,'Unknown','false'),error('Duration must be nonnegative.');end
    r.delay=d;r.gain=k;
    preview=[preview {['d=' tex(d) '\ \mathrm{s},\quad k=' tex(k)],...
        '!Delay d must be nonnegative. A symbolic duration is assumed to satisfy this condition.',...
        'y(t)=k\,u(t-d)H(t-d)'}];
    T=k*exp(-d*s);r.stages=T;
    steps={'#Time shift','!The input is causal. Shift the entire waveform and its switch together.',...
        'U(s)=\mathcal{L}\{u(t)H(t)\}',...
        'Y(s)=k\,\mathcal{L}\{u(t-d)H(t-d)\}',...
        'Y(s)=k\,e^{-ds}U(s)',...
        ['Y(s)=(' tex(k) ')e^{-(' tex(d) ')s}U(s)'],...
        ['T(s)=\frac{Y(s)}{U(s)}=' tex(T)]};
    res=T*exp(d*s)-k;
    checks=[checks {'!Undo the delay algebraically and compare the remaining gain.',...
        ['e^{ds}T(s)-k=' tex(simplify(res))]}];
else
    if ode
        preview{end+1}='!All required values at 0 minus are zero, including any input derivatives.';
        pp=sym(1);qq=sym(1);
    end
    for j=1:n
        ij=num2str(j);label=['G_{' ij '}'];
        if ode
            try
                a=lt5parse(char(rows(j)));
            catch err
                error('Equation %d. %s',j,err.message)
            end
            if j>1 && ~strcmp(a.in,r.names{j})
                error('Equation %d must be driven by %s(t), the previous output.',j,r.names{j})
            end
            r.names{j}=a.in;
            if any(strcmpi(a.out,r.names(1:j))),error('Equation %d repeats a signal. Use distinct nodes in cascade order.',j);end
            r.names{j+1}=a.out;
            if j==1,r.equations=a;else,r.equations(j)=a;end
            r.stages(j)=a.Q/a.P;
            pp=pp*a.P;qq=qq*a.Q;
            tline=[a.lhs '=' a.rhs];
            ic=[restIC(a.out,a.n) restIC(a.in,a.m)];
            preview{end+1}=tline; %#ok<AGROW>
            if ~isempty(ic),preview{end+1}=strjoin(ic,',\\quad ');end %#ok<AGROW>
            x=upper(a.out);u=upper(a.in);
            steps=[steps {['#Stage ' ij '   /   ' a.in ' to ' a.out],...
                [a.in '(t)\ \longrightarrow\ ' a.out '(t)'],tline,...
                '\mathcal{L}\{v^{(j)}(t)\}=s^jV(s)\quad\mathrm{at\ rest}',...
                ['(' tex(a.P) ')' x '(s)=(' tex(a.Q) ')' u '(s)'],...
                [label '(s)=\frac{' x '(s)}{' u '(s)}=\frac{' tex(a.Q) '}{' tex(a.P) '}=' tex(r.stages(j))]}]; %#ok<AGROW>
        else
            r.stages(j)=readGain(rows(j),['Forward block ' ij]);
            preview{end+1}=[label '(s)=' tex(r.stages(j))]; %#ok<AGROW>
        end
    end
    if ode
        allNames=string(r.names);
        if any(ismember(string(symvar([r.equations.P r.equations.Q])),allNames),'all')
            error('Use different letters for signal names and constant parameters.')
        end
    end
    G=prod(r.stages);
    from=upper(r.names{1});to=upper(r.names{end});
    if n>1 || ~ode
        steps=[steps {'#Forward path','!Each block acts on the previous output. Multiply in signal order.'}];
        if loop,steps{end+1}='V_{0}=E';else,steps{end+1}=['V_{0}=' from];end
        piece=sym(1);
        for j=1:n
            piece=piece*r.stages(j);
            if j>1 && mod(j-1,4)==0,steps{end+1}=['#Forward path   /   from stage ' num2str(j)];end %#ok<AGROW>
            steps{end+1}=['V_{' num2str(j) '}=G_{' num2str(j) '}V_{' num2str(j-1) '}=\left(' tex(piece) '\right)V_{0}']; %#ok<AGROW>
        end
        steps{end+1}=[to '=V_{' num2str(n) '},\quad G=\prod_{i=1}^{' num2str(n) '}G_i=' tex(G)];
    end
    if loop
        r.H=readGain(extra,'Return block');H=r.H;
        if strcmp(mode,'negative'),r.sign='-';op='+';sg=-1;else,r.sign='+';op='-';sg=1;end
        den=simplify(1-sg*G*H);
        if isequal(den,sym(0)),error('This loop has an identically zero denominator. Check the summing sign and gains.');end
        T=simplifyFraction(G/den);
        preview=[preview {['H(s)=' tex(H) ',\quad E=U' r.sign 'H Y'],...
            ['Y=\left(' tex(G) '\right)E']}];
        steps=[steps {'#Eliminate the internal signal',...
            ['E=U' r.sign 'HY,\quad Y=GE'],...
            ['Y=G(U' r.sign 'HY)'],...
            ['Y' op 'GHY=GU'],...
            ['(1' op 'GH)Y=GU'],...
            ['T=\frac{Y}{U}=\frac{G}{1' op 'GH}'],...
            ['T=\frac{' tex(G) '}{1' op '\left(' tex(G) '\right)\left(' tex(H) '\right)}'],...
            ['T(s)=' tex(T)]}];
        res=T-G*(1+sg*H*T);
        checks=[checks {'!Set the external input transform to 1 and substitute the result back into the original loop.',...
            ['T-G(1' r.sign 'HT)=' tex(simplify(res))]}];
    else
        T=simplifyFraction(G);
        if ~ode,preview{end+1}='!Open path. The output of each row feeds the next.';end
        steps=[steps {'#Equivalent block',...
            [to '(s)=\left(' tex(G) '\right)' from '(s)'],...
            ['T(s)=\frac{' to '(s)}{' from '(s)}=' tex(T)]}];
        if ode
            res=pp*T-qq;
            checks=[checks {'!Check the original output and input polynomials before cancelling factors.',...
                'P=\prod_i P_i,\quad Q=\prod_i Q_i',...
                ['(' tex(pp) ')T-(' tex(qq) ')=' tex(simplify(res))]}];
        else
            acc=sym(1);
            for j=n:-1:1,acc=simplify(acc*r.stages(j));end
            res=T-acc;
            checks=[checks {'!Multiply back from the last block and compare the result.',...
                ['T-\prod_i G_i=' tex(simplify(res))]}];
        end
    end
end
r.forward=prod(r.stages);r.T=T;
r.resultLines={['T(s)=\frac{' upper(r.names{end}) '(s)}{' upper(r.names{1}) '(s)}=' tex(T)]};
r.verified=isAlways(simplify(res)==0,'Unknown','false');
if r.verified,checks{end+1}='!Verified wherever the original expressions are defined.';
else,checks{end+1}='!Inconclusive. Inspect the remaining residual.';end
checks{end+1}='!A transfer identity does not establish stability. Keep any original restrictions on parameters.';
if ~isempty(candidate) && strlength(strip(string(candidate)))>0
    v=readGain(candidate,'Your answer');r.candidate=v;
    preview=[preview {'#Your answer',['T_{\mathrm{you}}(s)=' tex(v)]}];
    diffT=simplify(v-T);
    [r.comparison,msg]=judge(diffT,T,v,true);
    checks=[{['#Your answer   /   ' r.comparison],['T_{\mathrm{you}}(s)=' tex(v)],...
        ['T_{\mathrm{you}}-T=' tex(diffT)],['!' msg]} checks];
end
r.steps=steps;r.preview=preview;r.checks=checks;
end

function c=restIC(name,n)
c={};
if n>0,c{1}=[name '(0^-)=0'];end
if n>1,c{2}=[name '''(0^-)=0'];end
if n>2,c{3}=[name '^{(j)}(0^-)=0,\quad 2\leq j\leq ' num2str(n-1)];end
end

function [v,why]=judge(d,a,b,allowSample)
if nargin<4,allowSample=false;end
if isAlways(d==0,'Unknown','false')
    v='Correct';why='The symbolic difference vanishes wherever both expressions are defined.';return
end
v='Inconclusive';why='No identity or exact counterexample was established.';
vars=symvar([a b]);hits=0;
for j=1:4
    try
        if allowSample
            x=sym(1+mod(j*(1:numel(vars))+(1:numel(vars)).^j,17));
        else
            x=sym(j+(1:numel(vars)));
        end
        p=a;q=b;
        if ~isempty(vars),p=subs(a,vars,x);q=subs(b,vars,x);end
        if ~(isfinite(double(p)) && isfinite(double(q))),continue;end
        if isAlways(p~=q,'Unknown','false')
            v='Incorrect';why='The expressions disagree';
            if isempty(vars),why=[why ' as constants.'];else %#ok<AGROW>
                pairs=arrayfun(@(k)[char(vars(k)) '=' char(x(k))],1:numel(vars),'UniformOutput',false);
                why=[why ' at ' strjoin(pairs,', ') '.']; %#ok<AGROW>
            end
            return
        end
        if allowSample && ~isempty(vars) && abs(double(p)-double(q))<=1e-10*max([1 abs(double(p)) abs(double(q))])
            hits=hits+1;
        end
    catch
        % A pole or an undecidable substitution is not evidence of error.
    end
end
if hits==4
    v='Numerical agreement';why='Four regular samples agree to tolerance. Symbolic equality remains unproved. Check the algebra and domain.';
end
end

function val=readGain(raw,field)
try
    % Abstract blocks may be typed G, G(s), G1 or G1(s).
    z=regexprep(char(string(raw)),'\<([A-Z]\d*)\(s\)','$1');
    val=lt5expr(z);
catch err
    error('%s. %s',field,err.message)
end
end

function v=lt5expr(raw)
z=strtrim(char(string(raw)));
if isempty(z) || size(z,1)~=1 || numel(z)>450 || isempty(regexp(z,'^[a-zA-Z0-9.+*/^() \t-]+$','once'))
    error('Use a single scalar expression, explicit * and parentheses. No assignment or matrix syntax.')
end
if ~isempty(regexp(z,'(?<!\w)(?:t|i|j|Inf|NaN|inf|nan|true|false)\>','once'))
    error('Use s for the transform variable. Names t, i, j and nonfinite values are reserved.')
end
if ~isempty(regexp(z,'(?<![A-Za-z0-9])(?!(?:exp|sqrt)\s*\()[a-zA-Z]\w*\s*\(|\)\s*[(\w]|\d\s*[a-zA-Z]|\d\s*\(|\*\*|//|\.\D|\^\s*\d{3,}','once'))
    error('Check multiplication and grouping. Use * for products, ^ for powers, exp(...) or sqrt(...).')
end
try
    v=str2sym(z);
    if ~isscalar(v)||~isa(v,'sym') || ~isempty(regexp(char(v),'\<(NaN|Inf|undefined|infinity|zoo)\>','once'))
        error('Invalid expression.')
    end
    if isempty(symvar(v)) && (~isfinite(double(v)) || ~isreal(double(v)))
        error('Invalid constant.')
    end
catch
    error('Check parentheses, signs and denominators. Use finite real constants and explicit products.')
end
end

function a = lt5parse(row)
% One zero-state equation. A prime or (t) marks a signal unambiguously.
row = strtrim(char(row));
if ~isempty(regexp(row,'[\w.]\s+[\w.]','once')) || contains(row,'zzd')
    error('Use * between factors. Names containing zzd are reserved.')
end
sides = regexp(regexprep(row,'\s+',''),'=','split');
if numel(sides)~=2 || any(cellfun(@isempty,sides))
    error('Enter one equation per line with the output on the left and input on the right.')
end
s = sym('s');
v = sym(zeros(1,7));
for j=0:6, v(j+1)=sym(['zzd' int2str(j)]); end
signal = cell(1,2); polys = cell(1,2); math = cell(1,2);
order = zeros(1,2); ids = cell(1,2);
for k=1:2
    z = sides{k};
    [lo,hi,tok] = regexp(z,'[A-Za-z][A-Za-z0-9_]*''*(?:\(t\))?','start','end','match');
    names = regexprep(tok,'''|\(t\)','');
    if isempty(names) || any(ismember(names,{'t','s'}))
        error('Use one signal on each side and constant coefficients. Reserve s and t for the transform and time.')
    end
    ids{k} = names;
    marked = unique(names(~strcmp(tok,names)));
    if isempty(marked)
        name = names{end};
        if numel(unique(names))>1 && (z(lo(end)-1)~='*' || any(z(hi(end)+1:end)~=')'))
            error('Mark the signal with (t), for example k*u(t).')
        end
    elseif isscalar(marked)
        name = marked{1};
    else
        error('Use only one signal on each side of the equation.')
    end
    if ~isscalar(name) || ismember(name,'ij')
        error('Use a single letter for each signal, excluding i, j, s and t.')
    end
    signal{k} = name;
    % Work backwards to keep the original indices valid.
    for j=fliplr(find(strcmp(names,name)))
        d = sum(tok{j}==char(39));
        if d>6, error('Enter at most six primes before (t).'); end
        z = [z(1:lo(j)-1) char(v(d+1)) z(hi(j)+1:end)];
    end
    e = lt5expr(z);
    c = simplify(jacobian(e,v));
    if any(has(c,v),'all') || ~isAlways(simplify(e-c*v.')==0,'Unknown','false')
        error('Each side must be linear in one signal and its derivatives, without a separate constant term.')
    end
    last = find(~isAlways(c==0,'Unknown','false'),1,'last');
    if isempty(last)
        if k==1, error('The output side cancels to zero. Check the equation.'); end
        last = 1;
    end
    order(k) = last-1;
    polys{k} = sum(c(1:last).*s.^(0:last-1));
    math{k} = latex(e);
    for d=0:order(k)
        math{k} = strrep(math{k},latex(v(d+1)),[name repmat(char(39),1,d) '(t)']);
    end
end
if any(strcmp(ids{1},signal{2})) || any(strcmp(ids{2},signal{1})) || strcmpi(signal{1},signal{2})
    error('Use distinct input and output letters. Neither may occur as a coefficient or on both sides.')
end
a.out=signal{1}; a.in=signal{2}; a.P=polys{1}; a.Q=polys{2};
a.lhs=math{1}; a.rhs=math{2}; a.n=order(1); a.m=order(2);
end

function lt5diagram(ax,r,page,scale)
% Compact diagrams use the same stage numbers as the calculation.
ink=[.10 .18 .27]; teal=[.04 .39 .36]; pale=[.90 .97 .95];
blue=[.12 .32 .61]; rust=[.68 .23 .07]; white=[1 1 1];
fs=round(14*scale); n=numel(r.stages);
cla(ax,'reset'); ax.Toolbar.Visible='off'; disableDefaultInteractivity(ax)
hold(ax,'on'); ax.Color=white;
if strcmp(r.mode,'delay') && isempty(symvar([r.delay r.gain]))
    d=double(r.delay); k=double(r.gain);
    if isreal(d) && isreal(k) && isfinite(d) && isfinite(k) && ...
            (d==0 || d>=1e-100) && d<1e100 && abs(k)<1e100
        span=d; if span==0, span=1; end
        x=[-.22 2.1]*span; y=[min(0,k) max(1,k)];
        ax.FontSize=round(12*scale);ax.XColor=ink;ax.YColor=ink;
        ax.GridColor=ink;ax.GridAlpha=.14;grid(ax,'on')
        xlim(ax,x); ylim(ax,y+[-.18 .22]*diff(y))
        p=plot(ax,[x(1) d d x(2)],[0 0 k k],'-','Color',teal,'LineWidth',3);
        q=plot(ax,[x(1) 0 0 x(2)],[0 0 1 1],'--','Color',blue,'LineWidth',1.8);
        plot(ax,0,1,'o','Color',blue,'MarkerFaceColor',white,'MarkerSize',8)
        plot(ax,d,k,'o','Color',teal,'MarkerFaceColor',teal,'MarkerSize',5)
        xlabel(ax,'Time t (s)','Color',ink); ylabel(ax,'Amplitude','Color',ink)
        title(ax,'Unit step through the delay','Color',ink,'FontSize',fs)
        legend(ax,[q p],{'Input','Output'},'Location','northoutside', ...
            'Orientation','horizontal','Box','off','TextColor',ink,'FontSize',fs-1);
        return
    end
end
axis(ax,'off'); xlim(ax,[0 100]); ylim(ax,[0 100]);
if strcmp(r.mode,'delay')
    label(50,90,'Time shift and gain',teal)
    arrow(4,67,37,67); block(50,67,26,'d,  k'); arrow(63,67,96,67)
    label(20,75,'u(t)',ink); label(80,75,'k u(t - d)',ink)
    label(50,42,'Transfer function',teal)
    arrow(4,20,34,20); block(50,20,32,'k e^{-d s}'); arrow(66,20,96,20)
    label(19,28,'U(s)',ink); label(81,28,'Y(s)',ink)
    return
end
if ~isempty(r.sign)
    if strcmp(r.sign,'-'), cap='Negative feedback'; else, cap='Positive feedback'; end
    label(50,94,cap,teal)
    arrow(2,73,18,73); arrow(24,73,41,73); block(51,73,20,'G')
    arrow(61,73,98,73); label(8,81,signal(1,true),ink)
    label(33,81,'E',ink); label(90,81,signal(n+1,true),ink)
    rectangle(ax,'Position',[18 69 6 8],'Curvature',[1 1], ...
        'FaceColor',white,'EdgeColor',ink,'LineWidth',1.6)
    label(16,78,'+',ink); label(27,65,r.sign,rust)
    plot(ax,[78 78],[73 48],'-','Color',ink,'LineWidth',1.6)
    plot(ax,78,73,'o','MarkerSize',6,'Color',ink,'MarkerFaceColor',ink)
    arrow(78,48,61,48); arrow(41,48,21,48,false); arrow(21,48,21,69)
    ret='H'; if isequal(r.H,sym(1)), ret='1'; end
    block(51,48,20,ret)
    finish(27,11)
else
    ids=(page-1)*3+1:min(3*page,n);
    if strcmp(r.mode,'ode')
        chain(94,77,false,'Time domain  /  ODE rows')
        chain(61,44,true,'Laplace domain')
        finish(28,11)
    else
        chain(88,65,true,'Forward path')
        finish(39,17)
    end
end
    function finish(yt,y)
        label(50,yt,'Equivalent system',teal)
        arrow(6,y,38,y); block(50,y,24,'T(s)'); arrow(62,y,94,y)
        label(22,y+7,signal(1,true),ink); label(78,y+7,signal(n+1,true),ink)
    end
    function chain(yt,y,freq,caption)
        label(50,yt,caption,teal)
        centres=50+((1:numel(ids))-(numel(ids)+1)/2)*29;
        left=2;
        for j=1:numel(ids)
            mid=centres(j);
            if freq, tag=sprintf('G_{%d}',ids(j)); else, tag=num2str(ids(j)); end
            arrow(left,y,mid-7,y); block(mid,y,14,tag)
            label((left+mid-7)/2,y+7,signal(ids(j),freq),ink)
            left=mid+7;
        end
        arrow(left,y,98,y)
        label((left+98)/2,y+7,signal(ids(end)+1,freq),ink)
    end
    function tag=signal(idx,freq)
        tag=char(r.names{idx});
        if numel(tag)>3 || contains(tag,'_'), tag=sprintf('x_{%d}',idx-1); end
        if freq, tag=upper(tag); else, tag=[tag '(t)']; end
    end
    function label(x,y,str,c)
        sz=fs;
        if strcmp(str,'-') || strcmp(str,'+'),sz=fs+5;end
        text(ax,x,y,str,'Interpreter','tex','HorizontalAlignment','center', ...
            'VerticalAlignment','middle','FontSize',sz,'FontWeight','bold','Color',c)
    end
    function block(x,y,w,str)
        rectangle(ax,'Position',[x-w/2 y-6 w 12],'Curvature',.15, ...
            'FaceColor',pale,'EdgeColor',teal,'LineWidth',1.6)
        label(x,y,str,teal)
    end
    function arrow(x,y,x2,y2,head)
        plot(ax,[x x2],[y y2],'-','Color',ink,'LineWidth',1.5)
        if nargin==5 && ~head, return; end
        v=[x2-x;y2-y]; v=v/norm(v); a=[x2;y2]+[v [-v(2);v(1)]]*[0 -2 -2;0 1.25 -1.25];
        patch(ax,a(1,:),a(2,:),ink,'EdgeColor',ink)
    end
end

function [result,steps,r]=analyse(mode,input,own,source)
% LT6   Pole locations, stability, transients and one-sided signal limits.
if nargin<2,error('Select a mode and give the input.');end
if nargin<3,own=[];end
if nargin<4,source=[];end
mode=validatestring(mode,{'transfer','ode','hurwitz','time','transform','impedance'});
s=sym('s');
r.mode=mode;r.comparison='Unchecked';r.steps={};r.checks={};r.preview={};
r.positive=sym([]);r.poles=sym([]);r.zeros=sym([]);r.graphs={};
r.isValue=any(strcmp(mode,{'time','transform','impedance'}));
if ~strcmp(mode,'impedance') && ~isempty(source),error('Supply a source only in impedance mode.');end
if strcmp(mode,'hurwitz')
    q=l6expr(input,mode);gain=symvar(q);gain=gain(string(gain)~="s");
    if numel(gain)>1,error('Use a single real gain, e.g. K, together with s. Give any other parameter a value.');end
    if ~isempty(gain)
        [result,r]=l6gain(r,q,gain,own);
        steps=r.steps;return
    end
end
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
    [g,b,info]=transferRatio('ode',input);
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
    v=h.deltas(k);sg='';if isAlways(v>0,'Unknown','false'),sg='>0';elseif isAlways(v<0,'Unknown','false'),sg='<0';end
    L{end+1}=['\Delta_{' K '}=' latex(v) sg]; %#ok<AGROW>
end
L=[L {'#Strict stability',['!Hurwitz result   /   ' h.status],...
    '!A zero determinant alone cannot distinguish marginal from unstable. Inspect the poles and their multiplicities.'}];
end

function [result,r]=l6gain(r,q,k,own)
% At fixed characteristic order, each Hurwitz determinant has constant
% sign between consecutive real zeros. Use exact tests on those intervals.
old=assumptions(k);restore=onCleanup(@()l6restore(k,old));
assume(k,'real');
s=sym('s');name=latex(k);q=expand(q);
try
    n=double(polynomialDegree(q,s));
    if ~isfinite(n) || n<1 || ~isfinite(double(polynomialDegree(q,k)))
        error('Not polynomial.')
    end
    co=coeffs(q,s,'All');
    if ~all(isAlways(imag(co)==0,'Unknown','false')),error('Not real.');end
catch
    error('Use a polynomial in s and one real gain. Give s a nonzero power. Clear any denominators and keep their exclusions.')
end
if n>10,error('Use a characteristic polynomial of degree 10 or lower.');end
r.order=n;r.Q=q;r.gain=k;
r.preview={'#What MATLAB read',['Q(s)=' latex(q) '=0'],[name '\in\mathrm{R},\qquad n=' num2str(n)],...
    '!One real gain. Strict stability means every root has negative real part.'};
a=co(1);vary=has(a,k);normal=q;note={};
if vary
    % Scaling the entire polynomial by a_n makes the leading term a_n^2.
    normal=expand(a*q);
    note={'#Keep the order fixed',['a_n=' latex(a) '\ne0'],...
        '!Multiply Q by its leading coefficient. This preserves the roots and makes the leading term positive wherever the order is unchanged.',...
        ['\widetilde Q(s)=' latex(normal)]};
end
h=l6hurwitz(normal);
h.status='Intersect the inequalities below';
r.H=h;M=l6matrices(h);
L=[note M(1:end-3) {'#Intersect the strict inequalities',...
    '!A stable range must satisfy every condition at once. Exclude every zero of a required minor.'}];
D=expand(h.deltas);
for j=1:n
    L{end+1}=['\Delta_{' num2str(j) '}>0\ \Leftrightarrow\ ' latex(D(j)) '>0']; %#ok<AGROW>
end
r.resultLines={};r.verified=false;
result=struct('order',n,'gain',k,'deltas',D,'intervals',sym(zeros(0,2)),...
    'positive',sym(zeros(0,2)),'status','Inconclusive');
try
    edges=sym([]);
    % No root of any determinant is an interior point of a valid range.
    for j=1:n
        if has(D(j),k),edges=[edges gainRoots(D(j),k)];end %#ok<AGROW>
    end
    if vary,edges=[edges gainRoots(a,k)];end
    if ~isempty(edges)
        [~,ix]=sort(double(vpa(edges)));edges=edges(ix);
        keep=true(size(edges));
        for j=2:numel(edges)
            gap=simplify(edges(j)-edges(j-1));
            if isAlways(gap==0,'Unknown','false')
                keep(j)=false;
            elseif ~isAlways(gap>0,'Unknown','false')
                error('Uncertain root order.')
            end
        end
        edges=edges(keep);
    end
    bounds=[-sym(inf) reshape(edges,1,[]) sym(inf)];
    stable=false(1,numel(bounds)-1);
    C={'#Exact sign checks','!Signs cannot change inside a gap between consecutive real zeros. Test one value per gap.'};
    for j=1:numel(stable)
        lo=bounds(j);hi=bounds(j+1);
        if isscalar(stable)
            z=sym(0);
        elseif j==1
            z=hi-1;
        elseif j==numel(stable)
            z=lo+1;
        else
            z=(lo+hi)/2;
        end
        minors=simplify(subs(D,k,z));
        fail=find(isAlways(minors<=0,'Unknown','false'),1);
        stable(j)=all(isAlways(minors>0,'Unknown','false'));
        if stable(j)
            outcome='\Delta_i>0\quad\forall i';
        elseif ~isempty(fail)
            outcome=['\Delta_{' num2str(fail) '}=' latex(minors(fail)) '\leq 0'];
        else
            error('Undecidable signs.')
        end
        C{end+1}=[name '=' latex(z) ':\quad ' outcome]; %#ok<AGROW>
        L{end+1}=[gainText(name,lo,hi) ':\quad ' name '=' latex(z) '\ \Rightarrow\ ' outcome]; %#ok<AGROW>
    end
    ix=find(stable);
    ranges=[reshape(bounds(ix),[],1) reshape(bounds(ix+1),[],1)];
    pos=ranges;
    if ~isempty(pos)
        pos=pos(isAlways(pos(:,2)>0,'Unknown','error'),:);
        if ~isempty(pos),pos(isAlways(pos(:,1)<0,'Unknown','error'),1)=sym(0);end
    end
    r.resultLines=gainRanges(name,ranges);
    if ~isequal(pos,ranges)
        r.resultLines=[r.resultLines {'#If the gain must be positive'} gainRanges(name,pos)];
    end
    if vary
        r.resultLines=[{'!These open ranges retain the original order. Check values that lower the degree separately.'} r.resultLines];
        C{end+1}='!At a zero of the leading coefficient, substitute into the original polynomial and check the new order.';
    end
    r.resultLines{end+1}='!At a fixed-order boundary, at least one mode fails to decay. Check the roots before calling it marginal.';
    r.checks=C;r.graphs={'Stable gain ranges'};r.ranges=ranges;r.edges=edges;
    result.intervals=ranges;result.positive=pos;result.status='Exact';r.verified=true;
catch
    % Never promote a numerical root list or an undecidable sign to proof.
    r.resultLines={'!Exact range inconclusive. Use Working to intersect the strict determinant conditions by hand.'};
    r.checks={'#Inconclusive','!The symbolic calculation could not certify all real roots and signs. Try a fixed gain to check one case.'};
end
if ~isempty(own) && strlength(strip(string(own)))>0
    z=regexprep(char(string(own)),['^\s*' char(k) '\s*=\s*'],'');
    point=l6expr(z,'test gain');
    if ~isempty(symvar(point)),error('Enter one real gain value, e.g. %s=4, or leave the check blank.',char(k));end
    single=expand(subs(q,k,point));
    r.preview{end+1}=[name '=' latex(point)];
    if ~has(single,s)
        block={'#Test gain',['Q=' latex(single)],'!The order vanishes. This value does not define a dynamic characteristic polynomial.'};
    else
        [test,~,fixed]=analyse('hurwitz',single);
        result.test=test;
        block={'#Test gain',[name '=' latex(point) ',\qquad Q(s)=' latex(single)],...
            ['!Order ' num2str(test.order) '   /   ' test.stability],l6list(test.poles,'p',fixed.approximate)};
    end
    r.resultLines=[r.resultLines block];r.checks=[block r.checks];
end
r.steps=[L {'#Strict stability'} r.resultLines];
end

function rootsOut=gainRoots(poly,k)
% Resolve factors separately so repeated roots and even powers are retained
% as excluded boundaries, even if the sign is identical on the two sides.
rootsOut=sym([]);factors=factor(poly,k);
for i=1:numel(factors)
    f=factors(i);if ~has(f,k),continue;end
    c=coeffs(f,k,'All');n=numel(c)-1;
    if n==1
        z=-c(2)/c(1);
    elseif n==2
        disc=simplify(c(2)^2-4*c(1)*c(3));
        if isAlways(disc<0,'Unknown','false'),continue;end
        z=(-c(2)+[1 -1]*sqrt(disc))/(2*c(1));
    else
        z=solve(f==0,k,'MaxDegree',2);
        if numel(z)~=n,error('Unverified number of roots.');end
    end
    for j=1:numel(z)
        root=simplify(z(j));
        if isAlways(imag(root)~=0,'Unknown','false'),continue;end
        if ~isAlways(imag(root)==0,'Unknown','false') || ...
                ~isAlways(simplify(subs(f,k,root))==0,'Unknown','false')
            error('Unverified real boundary.')
        end
        rootsOut(end+1)=root; %#ok<AGROW>
    end
end
end

function lines=gainRanges(name,ranges)
if isempty(ranges),lines={'!No strictly stable gain in this domain.'};return;end
lines=cell(1,size(ranges,1));
for i=1:size(ranges,1),lines{i}=gainText(name,ranges(i,1),ranges(i,2));end
if numel(lines)>1,lines=[{'!Any one of these open intervals works.'} lines];end
end

function txt=gainText(name,a,b)
if isequal(a,-sym(inf))
    if isequal(b,sym(inf)),txt=[name '\in\mathrm{R}'];else,txt=[name '<' latex(b)];end
elseif isequal(b,sym(inf))
    txt=[name '>' latex(a)];
else
    txt=[latex(a) '<' name '<' latex(b)];
end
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
if isscalar(v),z=[label '_1' eq vals{1}];end
end

function lines=l6modes(p)
lines={};v=double(p);
for i=1:numel(p)
    z=p(i);if imag(v(i))<0 || any(v(1:i-1)==v(i)),continue;end
    m=sum(v==v(i));a=real(z);b=abs(imag(z));
    if real(v(i))<0,kind='decays';elseif real(v(i))>0,kind='grows';
    elseif m>1,kind='grows polynomially';else,kind='persists';end
    if imag(v(i))~=0,kind=['oscillates and ' kind];end %#ok<AGROW>
    if m>1,kind=[kind '. Highest power of t is ' num2str(m-1)];end %#ok<AGROW>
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
            [ft,work]=LaplaceTransform('inverse',F);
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
if isfield(r,'gain')
    cut=double(r.edges);
    limits=l6span([0 cut],.23);
    xlim(ax,limits);ylim(ax,[-1 1]);ax.YTick=[];
    plot(ax,limits,[0 0],'Color',grey,'LineWidth',1.2)
    for j=1:size(r.ranges,1)
        ends=double(r.ranges(j,:));ends(1)=max(ends(1),limits(1));ends(2)=min(ends(2),limits(2));
        plot(ax,ends,[0 0],'Color',teal,'LineWidth',5)
    end
    if ~isempty(cut)
        plot(ax,cut,zeros(size(cut)),'o','MarkerSize',8,'LineWidth',1.5,'Color',rust,'MarkerFaceColor',white)
    end
    xlabel(ax,char(r.gain),'Interpreter','none')
    if isempty(r.ranges),label='No strictly stable full-order range';
    else,label='Teal = strictly stable at full order';end
    title(ax,label,'Color',ink)
    return
end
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

function f=ssForm()
f.lecture='LT7';
f.labels={'Forward transfer G(s)','Step height or reference R(s)','My gain, SSE   /   optional'};
f.heights=[78 52 54];
f.hint='Use a proper rational G with numerical coefficients. For a step type its height, e.g. 1 or K. For a general reference give its transform in s.';
f.note='Compare G alone with a separate unity negative feedback loop. Use gain,error or skip a slot. Type invalid for a failed pole test. Plots need numbers.';
f.demo={'6/(s+3)','2',''};
end

function [a,steps,r]=ssSolve(raw,ref,own)
% LT7. Evaluate the standalone path and a separate unity feedback loop.
% Zero input and exact cancellations can change the poles of each signal.
if nargin<1,error('Enter the forward transfer G(s).');end
if nargin<2,ref=1;end
if nargin<3,own=[];end
s=sym('s');
G=l6expr(raw,'forward transfer G(s)');
[N,D]=ssRational(G,false,'Forward transfer');
given=l6expr(ref,'step height or reference R(s)');
isStep=~has(given,s);
if isStep
    K=given;
    if ~isempty(symvar(K)) && isempty(regexp(char(K),'^[A-Za-z][A-Za-z0-9]*$','once'))
        error('Step height must be a real number or one real constant such as K.')
    end
    R=K/s;
else
    ssRational(given,true,'Reference');
    R=given;
end
r.mode='steady';r.G=G;r.R=R;r.comparison='Unchecked';r.graphs={};r.plot=[];
r.preview={'#What MATLAB read','!Causal LTI at rest. Time in seconds. Same input with and without unity negative feedback.',...
    ['G(s)=' latex(G)]};
if isStep
    r.preview{end+1}=['r(t)=\left(' latex(K) '\right)H(t),\quad R(s)=' latex(R)];
    if ~isempty(symvar(K)),r.preview{end+1}='!The step height is a real constant. Pole tests use a nonzero step.';end
else
    r.preview{end+1}=['R(s)=' latex(R)];
end
r.preview{end+1}='E=R-X,\qquad X=GE';
G=simplifyFraction(G);
Y=simplifyFraction(G*R);
steps={'#Standalone gain','!A unit step determines the gain. Test reduced poles before taking the limit.',...
    'U_1=\frac{1}{s},\quad Y_1=\frac{G}{s},\quad sY_1=G',...
    ['G(s)=' latex(G)]};
[a.gain,a.gainTest,gwork,gproof]=ssLimit(G,'G','\mathrm{SSG}');
steps=[steps gwork {'#Standalone response',...
    ['Y(s)=G(s)R(s)=\left(' latex(G) '\right)\left(' latex(R) '\right)'],...
    ['Y(s)=' latex(Y)]}];
if isStep && strcmp(a.gainTest,'Valid')
    a.direct=simplify(K*a.gain);a.directTest='Valid';
    ywork={['y_{\infty}=\left(' latex(K) '\right)\mathrm{SSG}=' latex(a.direct)]};
    yproof=true;
else
    [a.direct,a.directTest,ywork,yproof]=ssLimit(s*Y,'sY','y_{\infty}');
end
steps=[steps ywork];r.Y=Y;r.X=[];r.E=[];r.T=[];
r.answer={'#Standalone system',ssShow('\mathrm{SSG}',a.gain,a.gainTest),...
    ssShow('y_{\infty}',a.direct,a.directTest),'#Unity negative feedback'};
r.checks={'#Checks','!These results concern reduced input-output signals. Check hidden internal modes separately.'};
r.verified=gproof && yproof;
if strcmp(a.gainTest,'Valid')
    independent=simplify(subs(N,s,0)-a.gain*subs(D,s,0));
    r.checks{end+1}=['N(0)-\mathrm{SSG}\,D(0)=' latex(independent)];
    r.verified=r.verified && isequal(independent,sym(0));
end
if isAlways(1+l6limit(G,s,inf)==0,'Unknown','false')
    msg='!Unity feedback is ill-posed. The direct gain is -1, so the instantaneous terms cancel in the loop equation.';
    steps=[steps {'#Unity negative feedback',msg}];
    r.answer{end+1}=msg;r.checks{end+1}=msg;
    a.error=[];a.output=[];a.errorTest='Unavailable';a.outputTest='Unavailable';
else
    T=transferRatio('negative',G,1);
    E=simplifyFraction(R/(1+G));X=simplifyFraction(T*R);
    r.T=T;r.E=E;r.X=X;
    steps=[steps {'#Unity negative feedback','E=R-X,\quad X=GE',...
        '(1+G)E=R,\qquad T=\frac{X}{R}=\frac{G}{1+G}',...
        ['T(s)=' latex(T)],...
        ['E(s)=\frac{R(s)}{1+G(s)}=\frac{' latex(R) '}{1+\left(' latex(G) '\right)}'],...
        ['E(s)=' latex(E)],['X(s)=T(s)R(s)=' latex(X)],...
        '#Tracking error','!Check each signal separately. A ramp can have a finite tracking error even when the output grows.'}];
    [a.error,a.errorTest,ework,eproof]=ssLimit(s*E,'sE','\mathrm{SSE}');
    [a.output,a.outputTest,xwork,xproof]=ssLimit(s*X,'sX','x_{\infty}');
    steps=[steps ework {'#Closed-loop response'} xwork];
    r.answer=[r.answer {ssShow('\mathrm{SSE}',a.error,a.errorTest),...
        ssShow('x_{\infty}',a.output,a.outputTest)}];
    res1=simplifyFraction(E+X-R);res2=simplifyFraction(G*E-X);
    r.checks=[r.checks {['E+X-R=' latex(res1)],['GE-X=' latex(res2)]}];
    r.verified=r.verified && eproof && xproof && isequal(res1,sym(0)) && isequal(res2,sym(0));
    if isStep && ~isempty(a.error) && ~isempty(a.output)
        res3=simplify(a.error+a.output-K);
        r.checks{end+1}=['e_{\infty}+x_{\infty}-\left(' latex(K) '\right)=' latex(res3)];
        r.verified=r.verified && isequal(res3,sym(0));
    end
end
if r.verified,r.status='Checks passed';else,r.status='Check inconclusive';end
if ~isempty(own) && strlength(strip(string(own)))>0
    r=ssCompare(r,own,a);
end
if isempty(setdiff(string(symvar(R)),"s"))
    r.graphs={'Standalone output'};
    if ~isempty(r.E),r.graphs=[r.graphs {'Tracking error','Closed-loop output'}];end
    fs={Y,r.E,r.X};finals={a.direct,a.error,a.output};labels=r.graphs;
    r.plot=@(ax,k,scale)ssDraw(ax,fs{k},finals{k},labels{k},scale);
end
r.working=steps;r.steps=steps;r.result=a;
end

function [P,Q]=ssRational(F,strict,label)
s=sym('s');
if any(string(symvar(F))~="s",'all'),error('%s needs numeric coefficients. Only s may vary.',label);end
try
    [P,Q]=numden(simplifyFraction(F));
    n=double(polynomialDegree(Q,s));m=double(polynomialDegree(P,s));
    if isequal(P,sym(0)),m=-Inf;end
    if ~isfinite(n)||isnan(m),error('Non-rational.');end
    values=double([reshape(coeffs(P,s,'All'),1,[]) reshape(coeffs(Q,s,'All'),1,[])]);
    if ~isreal(values)||any(~isfinite(values)),error('Non-real.');end
catch
    error('%s must be a real rational function of s, without delays.',label)
end
if n>10,error('%s denominator degree must be at most 10.',label);end
if strict && m>=n,error('Reference R(s) must be strictly proper for an ordinary causal input.');end
if m>n,error('%s must be proper. Reduce the numerator degree.',label);end
end

function [value,state,L,verified]=ssLimit(raw,label,target)
% raw is the transform times s. Test this reduced function, not the
% characteristic polynomial of an unrelated open or closed path.
s=sym('s');z=simplifyFraction(raw);[~,Q]=numden(z);
if double(polynomialDegree(Q,s))>10,error('Use a reduced degree of at most 10 for each signal.');end
h=l6hurwitz(Q);[p,~,ok,approx]=l6roots(Q);
L={[label '=' latex(z)]};
if isempty(p)
    L{end+1}='!No poles remain.';
else
    L{end+1}=[latex(Q) '=0'];L{end+1}=l6list(p,'p',approx);
end
value=[];state='Inconclusive';
if strcmp(h.status,'Stable')
    v=l6limit(z,s,0);
    if l6finiteValue(v)
        value=v;state='Valid';
        L{end+1}='!Every remaining pole lies strictly left of the imaginary axis.';
        L{end+1}=[target '=\lim_{s\to 0}\left(' latex(z) '\right)=' latex(v)];
    end
elseif strcmp(h.status,'Not strictly stable')
    state='Invalid';
    L{end+1}='!A pole on or right of the imaginary axis rules out a finite final value. Do not substitute zero.';
end
if strcmp(state,'Inconclusive'),L{end+1}='!Final value inconclusive. Check pole locations and assumptions.';end
verified=ok && ~strcmp(state,'Inconclusive');
end

function line=ssShow(label,value,state)
if strcmp(state,'Valid')
    line=[label '=' latex(value)];
elseif strcmp(state,'Invalid')
    line=[label '\quad\mathrm{no\ finite\ limit}'];
else
    line=[label '\quad\mathrm{inconclusive}'];
end
end

function r=ssCompare(r,own,a)
parts=strsplit(char(string(own)),',','CollapseDelimiters',false);
if numel(parts)>2 || all(cellfun(@(x)isempty(strtrim(x)),parts))
    error('Your answer needs gain,error. Use a comma before an error-only answer.')
end
vals={a.gain,a.error};tests={a.gainTest,a.errorTest};labels={'SSG','SSE'};
checks={};r.preview{end+1}='#Your answer';r.comparison='Correct';
for j=1:numel(parts)
    z=strtrim(parts{j});if isempty(z),continue;end
    invalid=strcmpi(z,'invalid');name=labels{j};
    if invalid
        expr='\mathrm{invalid}';
    else
        v=l6expr(z,['your ' name]);
        if has(v,sym('s')),error('Your %s must be a final value independent of s.',name);end
        expr=latex(v);
    end
    r.preview{end+1}=['\mathrm{' name '}_{\mathrm{you}}=' expr];
    if any(strcmp(tests{j},{'Inconclusive','Unavailable'}))
        grade='Inconclusive';why='This limit is unavailable.';
    elseif invalid || strcmp(tests{j},'Invalid')
        if invalid && strcmp(tests{j},'Invalid'),grade='Correct';else,grade='Incorrect';end
        why=['Final-value test   /   ' tests{j}];
    else
        [grade,why]=judge(simplify(v-vals{j}),vals{j},v);
    end
    checks=[checks {['!' name '   /   ' grade '. ' why]}]; %#ok<AGROW>
    if strcmp(grade,'Incorrect') || strcmp(r.comparison,'Correct'),r.comparison=grade;end
end
r.checks=[{'#Your answer'} checks r.checks];r.status=['Your answer  /  ' r.comparison];
end

function ssDraw(ax,F,final,label,scale)
% Companion realization of the strictly proper signal transform F.
% A state transition samples the actual response without Control Toolbox.
s=sym('s');[N,D]=numden(F);
d=double(coeffs(expand(D),s,'All'));d=d(:).';
n=numel(d)-1;
if n==0
    t=[0 5];y=[0 0];
else
    b=double(coeffs(expand(N),s,'All'));b=b(:).'/d(1);d=d/d(1);
    b=[zeros(1,n-numel(b)) b];
    A=[-d(2:end);eye(n-1,n)];p=eig(A);rates=real(p);freq=max(abs(imag(p)));
    if any(rates>0)
        stop=4/max(rates);
    elseif any(rates<0)
        stop=(6+n)/min(abs(rates(rates<0)));
    elseif freq>0
        stop=8*pi/freq;
    else
        stop=5;
    end
    if freq>0,stop=min(stop,24*pi/freq);end
    t=linspace(0,stop,1801);y=zeros(size(t));z=eye(n,1);
    next=expm(A*t(2));
    for j=1:numel(t),y(j)=b*z;z=next*z;end
end
if any(~isfinite(y)),error('Signal outside the numerical range. Rescale time for the plot.');end
cla(ax,'reset');ax.Toolbar.Visible='off';disableDefaultInteractivity(ax);hold(ax,'on');grid(ax,'on')
ax.Color=[1 1 1];ax.XColor=[.08 .16 .25];ax.YColor=ax.XColor;
plot(ax,t,y,'Color',[0 .39 .36],'LineWidth',2.2);
values=[0 y];
if ~isempty(final)
    values(end+1)=double(final);
    plot(ax,t([1 end]),[1 1]*double(final),'--','Color',[.71 .23 .07],'LineWidth',1.7)
    legend(ax,{'Response','Final value'},'Location','northoutside','Orientation','horizontal',...
        'Box','off','TextColor',ax.XColor,'FontSize',round(11*scale))
end
xlim(ax,[-.06 1.06]*t(end));ylim(ax,l6span(values,.14))
ax.FontSize=round(11*scale);xlabel(ax,'Time t (s)');ylabel(ax,'Amplitude');
title(ax,label,'Color',ax.XColor,'FontSize',round(12*scale))
end


function f=irForm()
f.lecture='LT7';
f.labels={'G(s) or ODE at rest','Input u(t)   /   blank for impulse','My h(t) or output   /   optional'};
f.heights=[85 52 56];
f.hint='Enter a transfer or one equation per line, e.g. y''+4*y=2*u(t). All initial values at 0 minus are zero.';
f.note=['Numeric, order up to 4. Blank input finds h. For proper G use a formula (1 for step) ' ...
    'or one piece per line, e.g. t+2 | 0 | 1 or t+2, 0 <= t < 1. Also abs(t) <= 1. Only t >= 0. Gaps are zero.'];
f.demo={'2*y''+7*y=3*u(t)','',''};
f.presets={'Impulse from equation','Response to input','Direct path'};
f.examples={f.demo,{'3/((s+2)^2+9)','exp(-t)',''},{'(s+7)/(s+4)','',''}};
end

function [a,steps,r]=irSolve(raw,input,own)
% Reuse the zero-state transfer and pole calculation, with its original
% equation preview, then the LT2 inverse and the LT7 convolution.
if nargin==0,error('Enter a transfer function or an equation at rest.');end
if nargin<2,input=[];end
if nargin<3,own=[];end
given=~isempty(input) && strlength(strip(string(input)))>0;
ode=any(contains(string(raw),'='),'all');
mode='transfer';
if ode,mode='ode';end
[~,work,sys]=analyse(mode,raw);
G=simplifyFraction(sys.G);s=sym('s');t=sym('t');
if sys.order>4,error('Use a reduced order up to four here. Higher orders can be checked in Poles and zeros.');end
D=limit(G,s,inf);proper=simplifyFraction(G-D);
direct=~isequal(D,sym(0));
pre=sys.preview;
pre=pre(~startsWith(pre,'!Reduced input-output'));
pre{2}='!Causal LTI at rest at 0 minus. Time in seconds. Check cancelled internal modes separately.';
pre{end+1}='u_{\delta}(t)=\delta(t),\quad t_0=0,\quad A=1';
if ode
    ix=find(strcmp(work,'#Characteristic equation'),1);
    first=work(1:ix-1);work=work(ix:end);
else
    first={};
end
steps=[first {'#Unit impulse at rest',...
    'X_{\delta}(s)=G(s)U_{\delta}(s)=G(s)',...
    ['h(t)=\mathcal{L}^{-1}\left\{' latex(G) '\right\}'],...
    ['D=\lim_{s\to\infty}G(s)=' latex(D)]}];
if ~isequal(D,sym(0))
    steps=[steps {'!The constant part acts immediately. Its inverse is an impulse at zero.',...
        ['G(s)-D=' latex(proper)],'h(t)=D\delta(t)+h_r(t)'}];
end
if isequal(proper,sym(0))
    y=sym(0);
else
    [y,w]=LaplaceTransform('inverse',proper);
    if hasSymType(y,'ilaplace') || contains(char(y),'root(')
        error('No explicit inverse is available for this transfer. Try a lower order or a factored transfer.')
    end
    steps=[steps {'!In the inverse working F is the strictly proper part G minus D.'} reshape(w,1,[])];
end
h=D*dirac(t)+y;
hLine=['h(t)=' irTex(h)];
steps=[steps {'#Impulse response',hLine}];
r.mode='impulse';r.G=G;r.D=D;r.h=h;r.sys=sys;r.regular=y;r.comparison='Unchecked';
r.answer={'#Impulse response at rest',hLine,['!Input-output stability (BIBO)   /   ' sys.bibo]};
res=simplify(laplace(y,t,s)+D-G);
r.checks={'#Transform back',['\mathcal{L}\{h\}-G=' latex(res)],...
    '!The ordinary part must decay for strict stability. A finite impulse at zero is a direct path.'};
r.verified=sys.verified && isAlways(res==0,'Unknown','false');
r.graphs={'Impulse response','Pole-zero map'};
if ~isequal(D,sym(0)),r.graphs{end+1}='Impulse area';end
if ode
    for k=1:ceil(numel(sys.ode.stages)/3)
        r.graphs{end+1}=sprintf('Signal path %d',k);
    end
end
a=h;target=G;letter='h';c=[];
if given
    % Only the ordinary tail goes into the integral. The user checks x,
    % so compare with G*U rather than with the integral alone.
    checkTail=own;
    if direct,checkTail=[];end
    try
        [a,cw,c]=LaplaceTransform('convolution',input,y,checkTail);
    catch err
        error('Input or answer for convolution. %s',err.message)
    end
    r.u=c.f;r.U=c.F;target=c.product;
    if direct
        target=simplify(G*c.F);
        tail=a;
        a=simplify(D*c.f+tail,'Steps',8);
        c.full=a;
        check=simplify(D*c.F+c.product-target);
        r.checks=[{'#Direct path and memory', ...
            ['D U(s)+(G(s)-D)U(s)-X(s)=' irTex(check)], ...
            '!A jump in the input produces an immediate jump of D times that size. The ordinary convolution is continuous.'} r.checks];
        r.verified=r.verified && isAlways(check==0,'Unknown','false');
    end
    r.X=target;r.x=a;
    pre=[pre {['u(t)=' irTex(c.f) ',\qquad U(s)=' irTex(c.F)],...
        't\geq 0,\qquad 0\leq\tau\leq t'}];
    for k=1:numel(c.readF)
        pre{end+1}=strrep(c.readF{k},'f(t)=','u(t)='); %#ok<AGROW>
    end
    ix=find(startsWith(c.preview,'#Switch times') | strcmp(c.preview,'#Your entry for comparison'),1);
    if ~isempty(ix),pre=[pre c.preview(ix:end)];end
    r.answer=[{'#Response to the entered input',['x(t)=' irTex(a)]} r.answer];
    if direct
        r.answer=[r.answer(1:2) {['D=' irTex(D)],...
            '!The direct term follows the input immediately. Only the ordinary tail contributes to the integral.'} r.answer(3:end)];
        steps=[steps {'#Drive the system','x(t)=D u(t)+(u*h_r)(t)',...
            '\delta*u=u,\qquad (u*h_r)(t)=\int_0^t u(\tau)h_r(t-\tau)\,d\tau',...
            ['D u(t)=' irTex(D*c.f)],...
            '!In the integral below f is the input and g is the ordinary part of h.'} cw ...
            {'#Add the direct path',['x(t)=\left(' irTex(D*c.f) '\right)+\left(' irTex(tail) '\right)'],...
            ['x(t)=' irTex(a)],['X(s)=G(s)U(s)=' irTex(target)]}];
        r.graphs{end+1}='Output x(t)';
        if ~isequal(y,sym(0)),r.graphs{end+1}='Input and regular tail overlap';end
    else
        steps=[steps {'#Drive the system','x(t)=\int_0^t u(\tau)h(t-\tau)\,d\tau',...
            ['X(s)=G(s)U(s)=' irTex(target)],...
            '!Here x denotes the final output. In the integral below f is the input and g is h.'} cw];
        r.graphs=[r.graphs {'Output x(t)','Input and impulse overlap'}];
    end
    r.checks=[c.checks r.checks];r.verified=r.verified && c.verified;
    if ~strcmp(c.comparison,'Not entered'),r.comparison=c.comparison;end
    letter='x';
end
if (~given || direct) && ~isempty(own) && strlength(strip(string(own)))>0
    try
        [proposed,~,m]=LaplaceTransform('forward',own);
        if given && hasSymType(m.input,'dirac'),error('Use an ordinary output for an ordinary input.');end
        if any(string(symvar(m.input))~="t",'all'),error('Use t and numerical constants.');end
    catch err
        error('Check the proposed %s(t). %s',letter,err.message)
    end
    pre=[pre {'#Your entry for comparison',[letter '_{\mathrm{you}}(t)=' irTex(m.input)]} m.preview(3:end)];
    residual=simplify(proposed-target);
    [r.comparison,reason]=judge(residual,proposed,target,true);
    transformName='G';if given,transformName='X';end
    r.checks=[{['#Your answer   /   ' r.comparison],['\mathcal{L}\{' letter '_{\mathrm{you}}\}-' transformName '(s)=' irTex(residual)],['!' reason]} r.checks];
end
work=strrep(work,'The plot shows the highest power with unit scaling. Lower powers and amplitudes depend on residues.','The impulse plot uses the actual amplitudes from the inverse.');
steps=[steps work];r.checks=[r.checks sys.checks];
r.preview=pre;r.working=steps;
if ~strcmp(r.comparison,'Unchecked')
    r.status=['Your answer  /  ' r.comparison];
elseif r.verified
    r.status='Checks passed';
else
    r.status='Check inconclusive';
end
labels=r.graphs;
r.plot=@(ax,k,scale)irGraph(ax,labels{k},scale,sys,y,D,c);
end

function z=irTex(x)
z=latex(x);
z=strrep(z,'\mathrm{heaviside}','H');z=strrep(z,'\operatorname{heaviside}','H');
z=strrep(z,'\mathrm{dirac}','\delta');z=strrep(z,'\operatorname{dirac}','\delta');
end

function irGraph(ax,name,scale,sys,y,D,c)
if startsWith(name,'Signal path')
    lt5diagram(ax,sys.ode,sscanf(name,'Signal path %d'),scale)
    return
end
switch name
    case 'Impulse response'
        sr=sys;sr.f=y;sr.isValue=true;sr.initial=[];sr.final=[];
        l6plot(ax,sr,1,scale)
        if isequal(D,sym(0))
            title(ax,'Impulse response');ylabel(ax,'h(t)')
        else
            title(ax,'Ordinary part only   /   see Impulse area');ylabel(ax,'h_r(t)')
        end
    case 'Pole-zero map'
        l6plot(ax,sys,1,scale)
    case 'Impulse area'
        cla(ax,'reset');ax.Toolbar.Visible='off';disableDefaultInteractivity(ax)
        ax.FontSize=round(11*scale);ax.Color=[1 1 1];ax.XColor=[.08 .16 .25];ax.YColor=ax.XColor;
        hold(ax,'on');stem(ax,0,double(D),'filled','Color',[.71 .23 .07],'LineWidth',2)
        xlim(ax,[-1 1]);ylim(ax,l6span([0 double(D)],.2));grid(ax,'on')
        title(ax,'Direct path at zero','Color',ax.XColor)
        xlabel(ax,'Time t (s)');ylabel(ax,'Signed impulse area')
    otherwise
        if strcmp(name,'Output x(t)')
            if isfield(c,'full')
                c.plotOutput(ax,scale,c.full)
            else
                c.plot(ax,1,scale)
            end
            title(ax,'Zero-state response');ylabel(ax,'x(t)')
        else
            c.plot(ax,2,scale)
        end
end
end


function f=idForm()
f.lecture='LT7';
f.labels={'Forward G(s) with one unknown','Measured impulse response h(t)',...
          'Return B(s)','My value  /  optional'};
f.heights=[72 72 46 46];f.pairs=3;
f.hint='Use one real parameter, e.g. k or alpha. Give h(t) for t > 0. Use 1 for unity negative feedback or 0 for an open path.';
f.note='At rest. Proper rational blocks. No impulses in h. Use an exact model, with the parameter up to degree two after clearing fractions.';
f.demo={'4/(s+k)','4*exp(-7*t)','1',''};
end

function [a,steps,r]=idSolve(block,signal,feedback,own)
% Identify a single unknown from an exact, ordinary impulse response.
% Cross-multiply full polynomials so non-monic denominators are allowed.
if nargin<2,error('Supply a forward G(s) and the measured impulse response h(t).');end
if nargin<3 || isempty(feedback) || strlength(strip(string(feedback)))==0,feedback=1;end
if nargin<4,own=[];end
s=sym('s');t=sym('t');
G=idRead(block,'forward G(s)');B=idRead(feedback,'return B(s)');
h=idRead(signal,'measured h(t)');
k=symvar(G);k=k(string(k)~="s");
if numel(k)~=1,error('Give G(s) with exactly one unknown constant, such as k.');end
if any(string(symvar(B))~="s",'all'),error('Give a known return B(s). Only s can vary.');end
if any(string(symvar(h))~="t",'all'),error('Give the measured h(t) with known constants. Only t can vary.');end
% An unrelated workspace assumption on k must not exclude valid roots.
old=assumptions(k);
if ~isempty(old)
    cleanup=onCleanup(@()l6restore(k,old));
    assume(k,'clear')
end
[ng,dg]=idRatio(G,s,k,'G(s)');
[nb,db]=idRatio(B,s,k,'B(s)');
try
    M=simplifyFraction(laplace(h,t,s));
    [nm,dm]=idRatio(M,s,k,'measured transform');
    if ~isequal(nm,sym(0)) && polynomialDegree(nm,s)>=polynomialDegree(dm,s)
        error('The transform needs a polynomial part.')
    end
catch
    error('Use an ordinary h(t) with a strictly proper rational transform of order up to 10. Try sums of powers, exponentials, sines or cosines.')
end
[T,~,path]=transferRatio('negative',G,B);
r.mode='identify';r.G=G;r.B=B;r.h=h;r.T=T;r.parameter=k;r.measured=M;
r.comparison='Unchecked';r.candidate=[];r.verified=false;r.graphs={};r.plot=[];
name=latex(k);
r.preview={'#What MATLAB read','!Negative feedback. Scalar causal LTI system at rest. Time in seconds.',...
    ['G(s)=' latex(G) ',\quad B(s)=' latex(B)],...
    ['h(t)=' latex(h) ',\quad t>0'],...
    ['u(t)=\delta(t),\quad U(s)=1,\quad ' name '\in\mathrm{R}']};
% Keep uncancelled numerator and denominator for the singularity checks.
n=expand(ng*db);d=expand(dg*db+ng*nb);
cross=expand(n*dm-d*nm);r.residual=cross;
steps={'#Model and measured transfer',...
    'E=U-BX,\qquad X=GE',...
    'T=\frac{X}{U}=\frac{G}{1+GB}',...
    ['T(s)=\frac{' latex(ng) '}{' latex(dg) '+(' latex(ng) ')(' latex(B) ')}'],...
    ['T(s)=' latex(T)],...
    '!A unit impulse has transform one. Its output therefore measures the whole transfer.',...
    ['M(s)=\mathcal{L}\{' latex(h) '\}=' latex(M)],...
    '#Match the coefficients',...
    'T=\frac{N}{D},\quad M=\frac{N_m}{D_m},\quad ND_m-DN_m=0',...
    ['(' latex(n) ')(' latex(dm) ')-(' latex(d) ')(' latex(nm) ')=0'],...
    [latex(cross) '=0'],...
    '!The equality must hold for every s. Set each nonzero coefficient to zero.'};
cs=coeffs(cross,s,'All');r.coefficients=cs;
degree=Inf;eq=sym(0);count=0;
for j=1:numel(cs)
    c=simplify(cs(j));
    if isequal(c,sym(0)),continue;end
    order=double(polynomialDegree(c,k));
    if ~isfinite(order) || order>2,error('The coefficient equations must be polynomial of degree at most two in the unknown.');end
    if mod(count,5)==0 && count>0,steps{end+1}='#Remaining coefficients';end %#ok<AGROW>
    count=count+1;
    steps{end+1}=['[s^{' num2str(numel(cs)-j) '}]\quad ' latex(c) '=0']; %#ok<AGROW>
    if order<degree,degree=order;eq=c;end
end
a=sym([]);rootsToTest=sym([]);uncertain=~path.verified;
steps{end+1}='#Real candidates';
if degree==1
    v=coeffs(eq,k,'All');
    rootsToTest=simplify(-v(2)/v(1));
    steps{end+1}=[name '=-\frac{' latex(v(2)) '}{' latex(v(1)) '}=' latex(rootsToTest)];
elseif degree==2
    v=coeffs(eq,k,'All');disc=simplify(v(2)^2-4*v(1)*v(3));
    steps=[steps {['\Delta=(' latex(v(2)) ')^2-4(' latex(v(1)) ')(' latex(v(3)) ')=' latex(disc)],...
        [name '=\frac{-(' latex(v(2)) ')\pm\sqrt{\Delta}}{2(' latex(v(1)) ')}']}];
    if isAlways(disc>=0,'Unknown','false')
        rootsToTest=unique(simplify((-v(2)+[1 -1]*sqrt(disc))/(2*v(1))));
    elseif isAlways(disc<0,'Unknown','false')
        steps{end+1}='!The discriminant is negative. There is no real candidate.';
    else
        uncertain=true;
    end
elseif degree==0
    steps{end+1}=['!A constant coefficient disagrees, independently of ' char(k) '.'];
    uncertain=~isAlways(eq~=0,'Unknown','false');
else
    steps{end+1}='!No coefficient constrains the parameter. These data cannot identify a unique value.';
    uncertain=true;
end
r.checks={'#Substitute into the original path',...
    '!Check that both blocks and the loop remain defined. A fit must reproduce the whole measured transform.',...
    ['M(s)=' latex(M)]};
for j=1:numel(rootsToTest)
    z=rootsToTest(j);
    [verdict,detail]=idVerify(z,ng,dg,nb,db,M,s,k);
    if strcmp(verdict,'Correct'),a(end+1)=z;end %#ok<AGROW>
    if strcmp(verdict,'Inconclusive'),uncertain=true;end
    steps{end+1}=[name '=' latex(z) '\quad\mathrm{' verdict '}']; %#ok<AGROW>
    r.checks=[r.checks {[name '=' latex(z)]} detail];
end
if isempty(rootsToTest),r.checks{end+1}=steps{end};end
r.answer={'#Parameter from the impulse response'};
if uncertain
    r.fit='Inconclusive';r.answer{end+1}='!A complete list of valid real values could not be established. See Working.';
elseif isempty(a)
    r.fit='No fit';r.answer{end+1}='!No real parameter matches this exact measurement. Check the return sign and the measured signal.';
elseif isscalar(a)
    r.fit='Unique';r.verified=true;
else
    r.fit='Multiple';r.verified=true;
    r.answer{end+1}='!Several real values match. The impulse response alone cannot select one.';
end
for j=1:numel(a)
    r.answer{end+1}=[name '=' latex(a(j))];
end
r.answer{end+1}=['M(s)=' latex(M)];
r.status=r.fit;
if r.verified,r.status='Fit verified';end
if numel(a)>1,r.status='Multiple fits';end
if ~isempty(own) && strlength(strip(string(own)))>0
    z=idRead(own,'your value');
    if ~isempty(symvar(z)),error('Enter your proposed parameter as a known real number.');end
    r.candidate=z;
    r.preview=[r.preview {'#Your answer',[name '=' latex(z)]}];
    [r.comparison,detail]=idVerify(z,ng,dg,nb,db,M,s,k);
    r.checks=[{['#Your answer   /   ' r.comparison],[name '=' latex(z)]} detail r.checks];
    r.status=['Your answer  /  ' r.comparison];
end
r.working=steps;r.steps=steps;r.values=a;
% Use the LT6 time plot and its pole-based range for the measured signal.
p=roots(double(coeffs(dm,s,'All')));
if all(isfinite(p))
    graph=struct('mode','identify','isValue',true,'poles',p,'initial',[],...
        'final',[],'f',h);
    r.graphs={'Measured impulse response'};
    r.plot=@(ax,page,scale)idPlot(ax,page,scale,graph);
end
end

function v=idRead(raw,label)
try
    if strcmp(label,'measured h(t)'),mode='time';else,mode='transfer';end
    if ischar(raw)||isstring(raw),raw=singleExpression(char(raw));end
    v=l6expr(raw,mode);
catch ex
    error('Check %s. %s',label,ex.message)
end
end

function [n,d]=idRatio(F,s,k,label)
[n,d]=numden(F);
try
    polynomials=[n d];
    for j=1:2
        v=polynomials(j);
        if isequal(v,sym(0)),continue;end
        order=double(polynomialDegree(v,s));power=double(polynomialDegree(v,k));
        if ~isfinite(order)||~isfinite(power)||power>2||order>10,error('Invalid degree.');end
        c=coeffs(v,[s k]);
        if ~isempty(symvar(c)) || ~isreal(double(c)) || any(~isfinite(double(c)),'all'),error('Invalid coefficients.');end
    end
catch
    error('Check %s. Use real rational blocks of order at most 10, with degree at most two in the unknown.',label)
end
if ~isequal(n,sym(0)) && polynomialDegree(n,s)>polynomialDegree(d,s)
    error('Check %s. The numerator degree cannot exceed the denominator degree.',label)
end
end

function [verdict,detail]=idVerify(z,ng,dg,nb,db,M,s,k)
n=expand(subs(ng,k,z));d=expand(subs(dg,k,z));
loop=expand(d*db+n*nb);
if isequal(d,sym(0)) || isequal(loop,sym(0))
    verdict='Incorrect';detail={'!The proposed value makes a denominator identically zero.'};return
end
if ~isequal(n,sym(0)) && polynomialDegree(n,s)>polynomialDegree(d,s)
    verdict='Incorrect';detail={'!The proposed value makes the forward block improper.'};return
end
fit=simplifyFraction((n/d)/(1+(n/d)*(nb/db)));
res=simplifyFraction(fit-M);
[verdict,why]=judge(res,fit,M);
if strcmp(verdict,'Inconclusive')
    [top,~]=numden(res);
    if any(isAlways(coeffs(expand(top),s)~=0,'Unknown','false'),'all')
        verdict='Incorrect';why='At least one residual coefficient is nonzero.';
    end
end
detail={['T(s)=' latex(fit)],['T(s)-M(s)=' latex(res)],['!' why]};
end

function idPlot(ax,page,scale,graph)
l6plot(ax,graph,page,scale);
title(ax,'Measured impulse response at rest')
ylabel(ax,'Impulse response h(t)')
end
