function [a,steps,r]=DifferentialEquations(mode,varargin)
%DIFFERENTIALEQUATIONS  Laplace Transform | time responses, LT2 to LT4.
% Run without inputs for the app. Keep the four Laplace files together.
% Local calculations with Symbolic Math Toolbox. No web service required.
%
% [x,steps,r] = DifferentialEquations('piecewise',"x'+2*x=f(t)",2,{0,'t';2,0})
% [x,steps,r] = DifferentialEquations('events',"x''+x=f(t)",[1 0],{0,0,2;3,1,0})
% [x,steps,r] = DifferentialEquations('events',[0 1 4],0,{0,0,1},2,'0, 1')
% [x,steps,r] = DifferentialEquations('du',{0,'exp(-3*t)'},"x''+5*x'+4*x=f(t)",[1 0],[2 -1])
%
% For piecewise and events use (equation, initial, rows). Equations have
% constant, real coefficients. [a b c] represents a*x''+b*x'+c*x=f(t).
% Initial data are x(0-) or [x(0-) x'(0-)], before impulses at zero.
% Piecewise rows are {start,formula}. Events add a signed area column.
% For ordinary signals, a text input may instead use one interval per line:
% 't+2 | 0 | 1' or 't+2, 0 <= t < 1'. Only t >= 0 is used. Gaps are zero.
% A blank formula in events continues the previous ordinary formula.
% Use one row per time, beginning at 0. Enter formulas in absolute t.
% For a repeat, give the period T after event rows. Time resets on each
% cycle [0,T), but state evolves continuously except for impulse jumps.
% Optional final argument: candidate x(t) with H(t-d). In events mode pass
% [] as T before this candidate. With T, compare 'time, value' instead.
% The response x is symbolic except with a period, when x(time) gives
% the exact right limit. r.F, r.X, r.branches, r.verified, r.checks and
% r.preview are provided. With T, branches refer to one isolated cycle.
%
% For du use (pieces, equation, initial, [p q], optional candidate) with
% f=p*u+q*Du. Supply only smooth u(t) pieces. The signal is zero before
% t=0. The derivative includes jumps at all switches, including zero.
% r.D, r.U, r.DU, r.jumps, r.force and r.ode describe the intermediate data.
% Standalone 'derivative' takes (pieces, optional candidate). Its form is
% available in LaplaceTransform. Candidate checks use the forward transform.
%
% LT2 pp.45-58, LT3 pp.6,20,47,63-74 and LT4 pp.5-11,14-21,24-31.
if nargin==0
    LaplaceTools('Differential Equations',@DifferentialEquations)
    return
end
steps={};r=[];
switch lower(char(mode))
    case '@modes'
        a={'Piecewise input','Impulses or repeats','ODE with Du'};
    case '@form'
        a=deForm(varargin{1});
    case '@solve'
        a=deReport(varargin{1},varargin{2});
    case '@dform'
        a=deForm(4);
    case '@dsolve'
        a=deReport(4,varargin{1});
    case 'piecewise'
        narginchk(4,5)
        [a,steps,r]=deOrdinary(varargin{:});
    case 'events'
        narginchk(4,6)
        [a,steps,r]=deEvents(varargin{:});
    case 'du'
        narginchk(5,6)
        if l4empty(varargin{2}),error('Enter the equation with f(t) on the right.');end
        [a,steps,r]=derivativeCore(varargin{:});
    case 'derivative'
        narginchk(2,3)
        own=[];if nargin==3,own=varargin{2};end
        [a,steps,r]=derivativeCore(varargin{1},[],[],[],own);
    otherwise
        error('Choose piecewise, events, du or derivative.')
end
end

function f=deForm(i)
eq={'Equation with f(t) on the right','x(0-)','x''(0-)  order 2'};
f.pairs=2;
f.hint='First or second order. Enter initial values just before zero. For start, formula rows, start at 0 and continue the last piece indefinitely.';
f.note='Use H(t-2) for a step in your answer.';
switch i
    case 1
        f.lecture='LT2';
        f.labels=[eq {'f(t)   /   intervals or start, formula','Check my x(t)   /   optional'}];
        f.heights=[52 40 40 100 58];
        f.demo={'x'' + 3*x = f(t)','1','',sprintf('0, 2\n2, 0'),''};
        f.presets={'LT2 Example 10','LT2 Example 11'};
        f.examples={{'x'' + x = f(t)','0','',sprintf('0, t\n1, 0'),''}, ...
            {'x'''' + 5x'' + 6x = f(t)','0','2',sprintf('0, 3\n6, 0'),''}};
    case 2
        f.lecture='LT3';
        f.labels=[eq {'f(t)   /   start, formula, area','Period T   /   blank for no repeat','Check x(t) or time, value   /   optional'}];
        f.heights=[50 40 40 92 40 54];
        f.demo={'2x'''' + 4x'' + 10x = f(t)','0','0',sprintf('0, 0, 0\n1, 0, 3'),'',''};
        f.presets={'Impulse demo','Periodic demo'};
        f.examples={f.demo,{'x'' + 2x = f(t)','1','',sprintf('0, 2, 0\n1, 0, 0'),'3',''}};
        f.hint='Events start at 0. Use start, formula, signed area. A blank formula keeps the preceding one. With T, enter one cycle [0,T) and check time, value.';
        f.note='Without impulses, interval rows are also accepted.';
    case 3
        f.lecture='LT4';
        f.labels=[eq {'u(t)   /   intervals or start, formula','p   for u(t)','q   for Du(t)','Check my x(t)   /   optional'}];
        f.heights=[52 40 40 84 40 40 56];
        f.demo={'x'''' + 5*x'' + 4*x = f(t)','1','0','0, exp(-3*t)','2','-1',''};
        f.note='f(t) = p u(t) + q Du(t). Enter smooth pieces of u only.';
    case 4
        f.lecture='LT4';f.pairs=[];
        f.labels={'u(t)   /   intervals or start, formula','Check my Du(t)   /   optional'};
        f.heights=[132 76];
        f.demo={sprintf('0, 2+t\n1, 3\n4, 0'),''};
        f.hint='Use smooth pieces in the original t. For start, formula rows, start at 0 and continue the last piece indefinitely.';
        f.note='Use H(t-2) and delta(t-2) in your answer.';
    otherwise
        error('Choose a displayed equation mode.')
end
f.note=[f.note ' Enter one piece per line, e.g. t+2 | 0 | 1 or t+2, 0 <= t < 1. Also abs(t) <= 1. Only t >= 0. Gaps are zero.'];
end

function report=deReport(i,v)
if i<=3
    if isempty(strtrim(v{1})),error('Enter the equation with f(t) on the right.');end
    ic=v(2:3);
end
if i<=2
    if i==1
        [~,work,s]=deOrdinary(v{1},ic,v{4},v{5});
    else
        [~,work,s]=deEvents(v{1},ic,v{4},v{5},v{6});
    end
    report.reuse={'X(s)',s.X;'F(s)',s.F};
    if ~s.periodic,report.reuse(end+1,:)={'x(t), t >= 0',s.solution};end
    report.answer={'#System response',s.answer};
    report.working=work(1:end-numel(s.checks));
    report.checks=[{'#Regular input'} intervalLines('f',s.inputs,s.starts) ...
        {'#Response on each interval'} intervalLines('x',s.branches,s.starts) s.checks];
    if s.periodic
        report.answer{end+1}='!q is the response to one isolated cycle from rest. Keep the initial response once.';
        report.checks=[{'#One isolated cycle at rest', ...
            '!These interval checks include the tail of one copy. Working gives the repeated response.'} report.checks];
        report.checks{3}='#One-cycle regular input';
        report.checks{4+numel(s.starts)}='#One-cycle response';
    end
    report.graphs={'Input f(t)','Response x(t)'};
    report.plot=@(ax,k,scale)dePlot(ax,s,k,scale);
else
    if i==3
        [response,~,s]=derivativeCore(v{4},v{1},ic,v(5:6),v{7});
        report.reuse={'x(t), t >= 0',response;'X(s)',s.X;'Du(t)',s.D};
        report.answer=[{'#System response'} s.resultLines ...
            {'!Each branch starts at its right limit. See Working for the complete forcing.'}];
        report.graphs={'Input u(t)','Ordinary derivative','Impulse areas','Ordinary forcing','Forcing impulses','Response x(t)'};
        if s.ode.order==2,report.graphs{end+1}='Rate of change';end
    else
        [~,~,s]=derivativeCore(v{1},[],[],[],v{2});
        report.reuse={'Du(t)',s.D};
        report.answer=[{'#Generalized derivative',['Du(t)=' l4tex(s.D)]} s.resultLines ...
            {'!g gives the ordinary slopes. J lists the impulses by signed area.'}];
        report.graphs={'Input u(t)','Ordinary derivative','Impulse areas'};
    end
    report.working=s.steps;report.checks=s.checks;
    report.plot=@(ax,k,scale)deDuPlot(ax,s,k,scale);
end
report.preview=s.preview;
report.status='Check inconclusive';
if s.verified,report.status='Verified';end
if ~strcmp(s.comparison,'Unchecked')
    report.status=['Your answer  /  ' s.comparison];
end
end

function [rows,shown]=deRows(value,n,T,tag)
shown={};
if ~(ischar(value) || (isstring(value)&&isscalar(value))),rows=value;return;end
if deHasBounds(value)
    if deBlank(T),T=[];else,T=deConstant(T,'period');end
    if strcmp(tag,'u')
        expr=@(v)l4expr(v,'input piece',1);
    else
        expr=@(v)deExpr(v,'input piece',{'t','pi','sqrt','sin','cos','sinh','cosh','exp'});
    end
    [rows,shown]=LaplaceTransform('@intervals',value,T,tag,@(v)deConstant(v,'bound'),expr);
    if n==3,rows(:,3)={0};end
    return
end
lines=regexp(char(value),'[\r\n;]+','split');
rows=cell(0,n);
for j=1:numel(lines)
    line=strtrim(lines{j});if isempty(line),continue;end
    parts=strtrim(strsplit(line,',','CollapseDelimiters',false));
    if numel(parts)~=n
        if n==2,error('Line %d needs start, formula. Use one piece per line.',j);end
        error('Line %d needs start, formula, signed area. Use 0 for no impulse.',j)
    end
    rows(end+1,:)=parts; %#ok<AGROW>
end
if isempty(rows),error('Enter at least one row starting at zero.');end
end

function yes=deHasBounds(raw)
yes=(ischar(raw) || (isstring(raw)&&isscalar(raw))) && ...
    any(ismember(char(raw),['|<>' char(8804) char(8805)]),'all');
end

function read=dePreview(read,shown)
if ~isempty(shown)
    read=[read(1) {'#Entered intervals'} shown {'#Equivalent right-limit model'} read(2:end)];
end
end

function [x,steps,r]=deOrdinary(eq,initial,pieces,candidate)
if nargin<4,candidate=[];end
[pieces,shown]=deRows(pieces,2,[],'f');
if ~iscell(pieces),pieces=num2cell(pieces);end
if ~ismatrix(pieces) || size(pieces,2)~=2,error('Use two columns for start and formula.');end
pieces(all(cellfun(@deBlank,pieces),2),:)=[];
for j=1:size(pieces,1)
    if deBlank(pieces{j,2}),error('Enter the formula in row %d. Use 0 for zero forcing.',j);end
end
events=[pieces num2cell(zeros(size(pieces,1),1))];
[x,steps,r]=solveODE(eq,initial,events,[],true);
r.preview=dePreview(r.preview,shown);
[x,steps,r]=deCompare(x,steps,r,candidate);
end

function [x,steps,r]=deEvents(eq,initial,events,T,candidate)
if nargin<4,T=[];end
if nargin<5,candidate=[];end
[events,shown]=deRows(events,3,T,'f');
[x,steps,r]=solveODE(eq,initial,events,T,false);
r.preview=dePreview(r.preview,shown);
[x,steps,r]=deCompare(x,steps,r,candidate);
end

function [x,steps,r]=deCompare(x,steps,r,candidate)
r.comparison='Unchecked';
if l4empty(candidate),return;end
if r.periodic
    if ischar(candidate) || (isstring(candidate) && isscalar(candidate))
        cp=strsplit(char(candidate),',','CollapseDelimiters',false);
    elseif iscell(candidate),cp=candidate;
    else,cp=num2cell(candidate);
    end
    if numel(cp)~=2,error('To check a repeated response enter time, value.');end
    at=deConstant(cp{1},'comparison time');own=deConstant(cp{2},'comparison value');
    if isAlways(at<0),error('Comparison time must be nonnegative.');end
    correct=x(at);
    if same(correct,own)
        r.comparison='Correct';
    elseif l4nonzero(simplify(correct-own))
        r.comparison='Incorrect';
    else
        r.comparison='Inconclusive';
    end
    read=['x_{\mathrm{you}}(' tex(at) '^+)=' tex(own)];
    why=['x(' tex(at) '^+)=' tex(correct)];
else
    [r.comparison,note,own]=l4compare(candidate,r.starts,r.branches,sym(zeros(size(r.starts))),sym('t'));
    read=['x_{\mathrm{you}}(t)=' l4tex(own)];why=['!' note];
end
r.preview=[r.preview {'#Your entry for comparison',read}];
steps=steps(1:end-numel(r.checks));
r.checks=[{['#Your answer   /   ' r.comparison],why} r.checks];
steps=[steps r.checks];
end

function dePlot(ax,info,r,scale)
% Piecewise and periodic graphs use separate segments at discontinuities.
% In repeat mode, add all tails and the initial response exactly once.
t=sym('t');d=double(info.starts);w=double(info.areas);
if any(~isfinite([d w])) || any(diff(d)<=0)
    error('The switching times or areas exceed plotting precision. Use the interval formulas.')
end
ink=[.085 .16 .25];colors={[.77 .32 .10],[.015 .41 .38]};
cycles=1; per=0; last=numel(d); right=max([5,d(end)*1.5,d(end)+3]);
if info.periodic
    cycles=3; per=double(info.period); right=cycles*per; last=last-1;
end
if ~isfinite(right),error('Plot time range is too large. Use the exact results.');end
points=round(11*scale);
cla(ax,'reset');ax.Toolbar.Visible='off';disableDefaultInteractivity(ax)
hold(ax,'on');grid(ax,'on');ax.FontSize=points;
ax.Color=[1 1 1];ax.XColor=ink;ax.YColor=ink;ax.GridAlpha=.13;
if r==1
    branches=info.inputs;caption='Input f(t)';unit='f(t)';
    if any(w~=0),caption='Input and signed impulse areas';unit='f(t) / area';end
else
    branches=info.branches;caption='Response x(t)';unit='x(t)';
end
title(ax,caption,'FontSize',points+1,'Color',ink)
xlabel(ax,'Time t (s)','Color',ink);ylabel(ax,unit,'Color',ink)
xlim(ax,[-0.06*right 1.06*right]);lo=0;hi=0;
fn=cell(1,numel(d));
for k=1:numel(d),fn{k}=matlabFunction(branches(k),'Vars',t);end
ic=matlabFunction(info.free,'Vars',t);
for m=0:cycles-1
    for k=1:last
        if k<numel(d),stop=d(k+1);else,stop=right;end
        tau=linspace(d(k),stop,420);
        times=tau+m*per;
        v=double(fn{k}(tau))+zeros(size(times));
        if r==2 && info.periodic
            v=v+ic(times);
            for j=1:m,v=v+fn{end}(tau+j*per);end
        end
        if any(~isfinite(v)) || any(abs(imag(v))>1e-9*(1+abs(real(v))))
            error('A branch is outside the real plotting range. Use the exact intervals.')
        end
        v=real(v);lo=min(lo,min(v));hi=max(hi,max(v));
        plot(ax,times,v,'Color',colors{r},'LineWidth',1.8);
        if k>1 || m>0,xline(ax,times(1),'--','Color',[.49 .56 .64],'LineWidth',.8);end
        if r==1 && w(k)~=0
            stem(ax,times(1),w(k),'filled','Color',ink,'LineWidth',1.8,'MarkerSize',5);
            lo=min(lo,w(k));hi=max(hi,w(k));
        end
        if r==1 || info.order==1
            if k<last || m<cycles-1
                plot(ax,times(end),v(end),'o','MarkerSize',5,'Color',colors{r},'MarkerFaceColor','white')
            end
            plot(ax,times(1),v(1),'o','MarkerSize',5,'Color',colors{r},'MarkerFaceColor',colors{r})
        end
    end
end
gap=.15*(hi-lo);if gap==0,gap=1;end
ylim(ax,[lo-gap hi+gap]);
end

function deDuPlot(ax,info,page,scale)
ink=[.085 .16 .25];teal=[.015 .41 .38];blue=[.13 .34 .65];
rust=[.71 .25 .09];gray=[.46 .54 .61];white=[1 1 1];
t=sym('t');d=reshape(double(info.starts),1,[]);
if any(~isfinite(d)) || any(diff(d)<=0)
    error('The switch times cannot be distinguished at plotting precision.')
end
if isscalar(d)
    last=5;
else
    last=d(end)+max(.32*d(end),median(diff(d)));
end
ends=[d(2:end),last];
lims=[-.10*last,1.055*last];
points=round(11*scale);
if page>3 && isempty(info.ode),error('Choose an equation to plot the system response.');end
cla(ax,'reset');ax.Toolbar.Visible='off';disableDefaultInteractivity(ax)
ax.Color=white;ax.XColor=ink;ax.YColor=ink;ax.FontSize=points;
hold(ax,'on');grid(ax,'on');ax.GridAlpha=.13;
xlabel(ax,'Time t (s)','Color',ink,'FontSize',points)
xlim(ax,lims);yline(ax,0,'Color',gray,'LineWidth',.8);
switch page
    case 1
        curve(info.pieces,'Input signal','u(t)',teal,true,false)
    case 2
        curve(info.ordinary,'Ordinary derivative','g(t)',blue,true,true)
    case 3
        impulses(info.jumps,'Du','Area  d_i')
    case 4
        curve(info.ode.inputs,'Ordinary forcing','f_i(t)',teal,true,true)
    case 5
        impulses(info.ode.areas,'f','Area  A_i')
    case 6
        curve(info.ode.branches,'Response','x(t)',teal,false,false)
    case 7
        curve(diff(info.ode.branches,t),'Rate of change','dx/dt',blue,false,false)
    otherwise
        error('Choose a signal, impulse, forcing or response plot.')
end
    function axisFor(caption,unit)
        title(ax,caption,'FontSize',points+1,'Color',ink,'Interpreter','none')
        ylabel(ax,unit,'FontSize',points,'Color',ink)
    end
    function setRange(lo,hi,pad)
        span=hi-lo;
        if span==0,span=1;end
        ylim(ax,[lo-pad*span hi+pad*span])
    end
    function curve(branch,caption,unit,color,causal,openStart)
        axisFor(caption,unit);
        lo=0;hi=0;
        if causal
            plot(ax,[lims(1) 0],[0 0],'LineWidth',1.8,'Color',color)
            plot(ax,0,0,'o','MarkerSize',5,'Color',color,'MarkerFaceColor',white)
        end
        for k=1:numel(d)
            fn=matlabFunction(branch(k),'Vars',t);
            times=linspace(d(k),ends(k),500);
            y=double(fn(times))+zeros(size(times));
            if any(~isfinite(y)) || any(abs(imag(y))>1e-9*(1+abs(real(y))))
                error('A branch is outside the real plotting range. Use the exact interval results.')
            end
            y=real(y);
            lo=min(lo,min(y));hi=max(hi,max(y));
            if numel(d)<=18,xline(ax,d(k),'--','Color',gray,'LineWidth',.7);end
            plot(ax,times,y,'Color',color,'LineWidth',1.9);
            if k<numel(d)
                plot(ax,times(end),y(end),'o','MarkerSize',5,'Color',color,'MarkerFaceColor',white)
            end
            if openStart,face=white;else,face=color;end
            plot(ax,times(1),y(1),'o','MarkerSize',5,'Color',color,'MarkerFaceColor',face);
        end
        setRange(lo,hi,.16)
    end
    function impulses(weights,name,unit)
        a=reshape(double(weights),1,[]);
        if ~isreal(a) || any(~isfinite(a))
            error('Impulse areas exceed the real plotting range. Use the exact signed areas.')
        end
        use=a~=0;
        if any(use)
            caption=[name '   /   Signed impulse areas'];
        else
            caption=[name '   /   No impulses'];
        end
        axisFor(caption,unit);
        if any(use)
            stem(ax,d(use),a(use),'filled','Color',rust,'MarkerSize',5, ...
                'LineWidth',1.9,'ShowBaseLine','off')
        end
        setRange(min([a 0]),max([a 0]),.21)
    end
end

function [x,steps,info] = solveODE(eq,initial,events,T,ordinary)
if ~iscell(events),events=num2cell(events);end
if isempty(events) || ~ismatrix(events) || size(events,2)~=3
    error('Each row needs three entries. Use time, ordinary formula, impulse area.')
end
keep=~all(cellfun(@deBlank,events),2);
events=events(keep,:);
A=sym(zeros(1,size(events,1)));
for j=1:size(events,1)
    if deBlank(events{j,2})
        if j==1,events{j,2}=0;else,events{j,2}=events{j-1,2};end
    end
    if ~deBlank(events{j,3}),A(j)=deConstant(events{j,3},sprintf('area in row %d',j));end
end
[a,b,c,x0,v0,d,f]=parseEquation(eq,initial,events(:,1:2));
rep=~deBlank(T);
if rep
    T=deConstant(T,'period');
    if ~isAlways(T>d(end)),error('T must exceed the last time. Use only one cycle, excluding its right endpoint.');end
    d(end+1)=T;f(end+1)=0;A(end+1)=0;
else
    T=[];
end
s=sym('s'); t=sym('t'); u=sym('u');
order=1+double(~zero(a)); n=numel(d);
P=a*s^2+b*s+c; I=a*(s*x0+v0)+b*x0;
delta=sym(zeros(1,n));
local=sym(zeros(1,n)); regular=local; Fpart=local; R=local; base=local;
force=sym(0); X=sym(0); x=sym(0);
for k=1:n
    if k==1, delta(k)=f(k); else, delta(k)=simplify(f(k)-f(k-1)); end
    local(k)=simplify(expand(subs(delta(k),t,u+d(k))));
    Fpart(k)=simplifyFraction(laplace(local(k),u,s));
    if hasSymType(Fpart(k),'laplace') || has(Fpart(k),u)
        error('The formula in row %d has no supported table transform.',k)
    end
    regular(k)=Fpart(k);
    Fpart(k)=regular(k)+A(k);
    N=Fpart(k);
    if k==1 && ~rep, N=N+I; end
    R(k)=simplifyFraction(N/P);
    if ~zero(R(k))
        [rn,rd]=numden(R(k));
        try
            degN=polynomialDegree(rn,s); degD=polynomialDegree(rd,s);
        catch
            error('Use input pieces with rational Laplace transforms, such as t, sin(t) or exp(-t).')
        end
        if ~isfinite(degN) || ~isfinite(degD) || degN>=degD
            error('Unsupported transform in row %d. Use an ordinary continuous formula for that interval.',k)
        end
        base(k)=ilaplace(R(k),s,t);
        if hasSymType(base(k),'ilaplace') || hasSymType(base(k),'dirac')
            error('The ordinary inverse transform for row %d could not be calculated.',k)
        end
    end
    E=exp(-d(k)*s);
    force=force+E*Fpart(k);
    X=X+E*R(k);
    if k==1
        x=base(k);
    else
        x=x+heaviside(t-d(k))*subs(base(k),t,t-d(k));
    end
end
free=sym(0); Q=X; once=force; oneAnswer=switchSum(base,d,t,false);
if rep
    free=ilaplace(simplifyFraction(I/P),s,t);
    if hasSymType(free,'ilaplace'),error('The initial-value response could not be inverted.');end
    X=I/P+Q/(1-exp(-s*T));force=once/(1-exp(-s*T));
    answer=['x(t)=' tex(free) '+\sum_{k=0}^{\lfloor t/T\rfloor} q(t-kT),\quad T=' tex(T) ...
        ',\qquad q(t)=' oneAnswer];
else
    answer=['x(t) = ' oneAnswer];
end

% Build the time-domain branches without substituting a value for H(0).
branches=sym(zeros(1,n));
for k=1:n
    branch=subs(base(k),t,t-d(k));
    if k>1, branch=branches(k-1)+branch; end
    branches(k)=simplify(branch);
end
if rep
    x=@(time)periodValue(time,free,branches,d,T,t);
end
info=struct('verified',false,'branches',branches,'starts',d,'inputs',f, ...
    'areas',A,'F',force,'X',X,'order',order,'solution',x,'periodic',rep, ...
    'period',T,'free',free,'oneInput',once,'oneResponse',Q,'answer',answer);
if ordinary
    steps={'#1   Write the input using Heaviside steps'};
else
    steps={'#1   Separate the ordinary forcing and the impulse areas'};
end
if rep
    steps{end+1}='!Use one isolated cycle, switched off at T. Each copy starts from rest. Add the initial response once.';
    steps{end+1}=['T=' tex(T)];
    ftag='f_1';Ftag='F_1';
else
    ftag='f';Ftag='F';
end
inputTex=switchSum(delta,d,t,true);
imp=sym(0);
for k=1:n,imp=imp+A(k)*dirac(t-d(k));end
info.lhsTex=strtrim(linearLine(a,b,c,0,x0,v0));
info.icTex=valuesLine(order,x0,v0);
read={'#What MATLAB read',[info.lhsTex ' = f(t)'],info.icTex};
if rep
    read=[read {'#One input cycle',['T=' tex(T) ',\qquad f(t+T)=f(t),\quad t\geq 0']}];
end
tag='f';
if ~zero(imp)
    tag='r';
    read{end+1}=['f(t)=r(t)' plusTerm(imp)];
    read{end+1}='!The regular part r(t) follows the intervals below.';
end
pieces=intervalLines(tag,f,d);
% The artificial zero tail at T is only for the isolated-cycle calculation.
if rep,pieces(end)=[];end
info.preview=[read pieces];
if ~zero(imp)
    if strcmp(inputTex,'0'),inputTex=tex(imp);else,inputTex=[inputTex plusTerm(imp)];end
end
steps{end+1}=[ftag '(t) = ' inputTex];
if n>1
    for k=2:n
        if zero(delta(k)),continue;end
        D=tex(d(k)); idx=num2str(k-1);
        steps{end+1}=['\Delta_{' idx '}(t) = ' wrap(f(k)) ' - ' wrap(f(k-1)) ...
            ' = ' tex(delta(k))]; %#ok<AGROW>
        if has(delta(k),t)
            steps{end+1}=['u = ' tex(t-d(k)) ',\qquad \Delta_{' idx '}(u+' D ') = ' tex(local(k))]; %#ok<AGROW>
        end
    end
end
steps{end+1}='#2   Transform the input';
if (ordinary && n>1) || any(~arrayfun(@(k)zero(delta(k)),2:n))
    steps{end+1}='\mathcal{L}\{H(t-d)q(t)\} = e^{-ds}\mathcal{L}_u\{q(u+d)\}';
end
if any(~arrayfun(@(k)zero(A(k)),1:n))
    steps{end+1}='\mathcal{L}\{A\delta(t-d)\}=Ae^{-ds},\quad d\geq0';
end
for k=1:n
    if zero(delta(k)), continue; end
    atom=switchSum(delta(k),d(k),t,true);
    mid='';
    if k>1
        mid=[tex(exp(-d(k)*s)) '\,\mathcal{L}_u\{' tex(local(k)) '\} = '];
    end
    steps{end+1}=['\mathcal{L}\{' atom '\} = ' mid tex(exp(-d(k)*s)*regular(k))]; %#ok<AGROW>
end
for k=1:n
    if zero(A(k)),continue;end
    steps{end+1}=['\mathcal{L}\{' tex(A(k)*dirac(t-d(k))) '\} = ' tex(A(k)*exp(-s*d(k)))]; %#ok<AGROW>
end
steps{end+1}=[Ftag '(s) = ' delaySum(Fpart,d,s)];
if rep
    steps{end+1}=['F(s) = \frac{F_1(s)}{1-' tex(exp(-s*T)) '},\quad \mathrm{Re}(s)>0'];
end
steps{end+1}='#3   Transform the equation and insert the initial values';
steps{end+1}=[linearLine(a,b,c,0,x0,v0) ' = f(t),\qquad ' valuesLine(order,x0,v0)];
steps{end+1}=[linearLine(a,b,c,1,x0,v0) ' = F(s)'];
if ~zero(x0) || ~zero(v0)
    steps{end+1}=[linearLine(a,b,c,2,x0,v0) ' = F(s)'];
end
steps{end+1}=[wrap(P) 'X(s) = F(s)' plusTerm(I)];
steps{end+1}='#4   Isolate X(s) and separate delays';
steps{end+1}=['X(s) = \frac{F(s)' plusTerm(I) '}{' tex(P) '}'];
Xtag='X';xtag='x';
if rep
    Xtag='Q';xtag='q';
    steps{end+1}=['X(s) = ' tex(I/P) ' + \frac{Q(s)}{1-' tex(exp(-s*T)) '}'];
    steps{end+1}=['x_{\mathrm{IC}}(t) = \mathcal L^{-1}\left\{' tex(I/P) '\right\} = ' tex(free)];
    steps{end+1}=['Q(s) = \frac{F_1(s)}{' tex(P) '}'];
end
steps{end+1}=[Xtag '(s) = ' delaySum(R,d,s)];
if n>1
    parts='';
    for k=1:n
        if zero(R(k)),continue;end
        if ~isempty(parts), parts=[parts ' + ']; end %#ok<AGROW>
        if k>1, parts=[parts tex(exp(-d(k)*s)) '\,']; end %#ok<AGROW>
        parts=[parts 'R_{' num2str(k-1) '}(s)']; %#ok<AGROW>
    end
    if isempty(parts),parts='0';end
    steps{end+1}=[Xtag '(s) = ' parts];
end
% Match the partial fractions to the table and independently compare inverses.
count=4; inversionOK=true;
for k=1:n
    if zero(R(k)), continue; end
    if n==1, G='X(s)'; g='x(t)'; else
        G=['R_{' num2str(k-1) '}(s)']; g=['r_{' num2str(k-1) '}(t)'];
    end
    count=count+1;
    if k==1, suffix='Undelayed part'; else, suffix=['Part delayed by ' char(d(k))]; end
    [num,den]=numden(R(k));
    Pfrac=partfrac(R(k),s);
    [rows,normalized]=tableRows(Pfrac,s);
    pre={};
    if numel(rows)>1,pre=setup(num,den,s);end
    if ~zero(simplifyFraction(sum(rows)-R(k)))
        error('The partial fractions could not be verified for input row %d.',k)
    end
    if ~isempty(pre)
        steps{end+1}=['#' num2str(count) '   ' suffix '   /   Partial fractions']; %#ok<AGROW>
        steps{end+1}=[G ' = ' tex(R(k)) ' = ' pre{1}]; %#ok<AGROW>
        for h=2:numel(pre), steps{end+1}=pre{h}; end %#ok<AGROW>
        steps{end+1}=[G ' = ' signedSum(rows)]; %#ok<AGROW>
    else
        steps{end+1}=['#' num2str(count) '   ' suffix '   /   Inverse transform']; %#ok<AGROW>
        line=[G ' = ' tex(R(k))];
        if numel(rows)>1 || ~isequal(R(k),rows(1)),line=[line ' = ' signedSum(rows)];end %#ok<AGROW>
        steps{end+1}=line; %#ok<AGROW>
    end
    accumulated=sym(0);
    for j=1:numel(rows)
        v=ilaplace(rows(j),s,t);
        if hasSymType(v,'ilaplace'),error('One table entry could not be inverted.');end
        lhs=tex(rows(j));
        if ~isempty(normalized{j}),lhs=[lhs ' = ' normalized{j}];end %#ok<AGROW>
        steps{end+1}=[lhs ' \quad\longleftrightarrow\quad ' tex(v)]; %#ok<AGROW>
        accumulated=accumulated+v;
    end
    inversionOK=inversionOK && same(accumulated,base(k));
    steps{end+1}=[g ' = ' tex(base(k))]; %#ok<AGROW>
end
if n>1
    count=count+1;
    steps{end+1}=['#' num2str(count) '   Apply the second shift theorem'];
    parts='';
    for k=1:n
        if zero(R(k)), continue; end
        if ~isempty(parts),parts=[parts ' + '];end %#ok<AGROW>
        arg=tex(t-d(k));
        if k>1,parts=[parts 'H\left(' arg '\right)\,'];end %#ok<AGROW>
        parts=[parts 'r_{' num2str(k-1) '}\left(' arg '\right)']; %#ok<AGROW>
    end
    if isempty(parts),parts='0';end
    steps{end+1}=[xtag '(t) = ' parts];
    shifted=switchSum(base,d,t,false);
    steps{end+1}=[xtag '(t) = ' shifted];
    if ordinary && ~strcmp(shifted,tex(x)),steps{end+1}=['x(t) = ' tex(x)];end
elseif zero(x)
    steps{end+1}='x(t) = 0';
end
steps{end+1}=['#' num2str(count+1) '   Read off the solution on each interval'];
steps=[steps intervalLines(xtag,branches,d)];
if rep
    steps{end+1}='#Final answer   /   Sum only copies that have started';
    steps{end+1}='!The system keeps evolving at the end of each cycle. Include the tails of previous copies.';
    steps{end+1}=['x(t) = x_{\mathrm{IC}}(t)+\sum_{k=0}^{\lfloor t/T\rfloor} q(t-kT),\qquad T=' tex(T)];
    steps{end+1}=['X(s) = ' tex(X)];
    inversionOK=inversionOK && same(subs(free,t,0),x0) && ...
        same(a*diff(free,t,2)+b*diff(free,t)+c*free,sym(0)) && ...
        (order==1 || same(subs(diff(free,t),t,0),v0));
    if order==2,icV=subs(diff(free,t),t,0);else,icV=0;end
    inversionOK=inversionOK && same(P*X-I,force);
    steps{end+1}='!The interval and jump checks refer to the isolated cycle at rest. The free solution is checked against the initial values separately.';
    steps{end+1}=['x_{\mathrm{IC}}:\quad ' valuesLine(order,subs(free,t,0),icV)];
    x0=sym(0);v0=sym(0);
end
if ordinary
    [ok,checks]=checkOrdinary(a,b,c,x0,v0,f,branches,d,t,order,inversionOK);
else
    [ok,checks]=checkODE(a,b,c,x0,v0,f,branches,d,t,order,inversionOK,A);
end
info.verified=ok;
info.checks=checks;
steps=[steps checks];
end

function v=periodValue(time,free,branches,d,T,t)
time=deConstant(time,'evaluation time');
if isAlways(time<0),error('Use t >= 0.');end
v=subs(free,t,time);
for k=0:double(floor(time/T))
    tau=time-k*T;
    j=numel(d);
    while j>1 && isAlways(tau<d(j)),j=j-1;end
    v=v+subs(branches(j),t,tau);
end
v=simplify(v);
end

function [ok,notes]=checkODE(a,b,c,x0,v0,f,x,d,t,order,inverseOK,A)
ok=inverseOK;
notes={'#Check   /   Motion between events and jumps at the events'};
notes{end+1}='!Integrating the equation across an impulse gives the jump. At zero start with the supplied left limits. Read H(0) by its right limit in the interval formulas.';
if order==2
    notes{end+1}=['\Delta x=0,\qquad ' wrap(a) '\,\Delta x^\prime = A'];
else
    notes{end+1}=[wrap(b) '\,\Delta x = A'];
end
for k=1:numel(x)
    residual=simplify(a*diff(x(k),t,2)+b*diff(x(k),t)+c*x(k)-f(k));
    ok=ok && zero(residual);
    inner=strrep(strrep(bounds(d,k),'\leq','<'),'\geq','>');
    notes{end+1}=['\mathrm{residual} = ' tex(residual) ',\qquad ' inner]; %#ok<AGROW>
    if k==1, left=x0; lv=v0;else
        left=subs(x(k-1),t,d(k));lv=subs(diff(x(k-1),t),t,d(k));
    end
    jump=simplify(subs(x(k),t,d(k))-left);
    line=['t=' tex(d(k)) ',\quad A=' tex(A(k)) ',\quad \Delta x = ' tex(jump)];
    if order==2
        dv=simplify(subs(diff(x(k),t),t,d(k))-lv);
        ok=ok && zero(jump) && same(a*dv,A(k));
        line=[line ',\quad \Delta x^\prime = ' tex(dv)]; %#ok<AGROW>
    else
        ok=ok && same(b*jump,A(k));
    end
    notes{end+1}=line; %#ok<AGROW>
end
if ok
    notes{end+1}='!Verified. The inverse pairs, interval equations, initial data and signed impulse jumps agree.';
else
    notes{end+1}='!Review the checks. MATLAB could not verify every identity.';
end
end

function q=intervalLines(tag,values,d)
q=cell(1,numel(d));
for k=1:numel(d)
    q{k}=[tag '(t) = ' tex(values(k)) ',\qquad ' bounds(d,k)];
end
end

function z=bounds(d,k)
if k<numel(d)
    z=[tex(d(k)) '\leq t < ' tex(d(k+1))];
else
    z=['t\geq ' tex(d(k))];
end
end

function z=valuesLine(order,x,v)
z=['x(0^-) = ' tex(x)];
if order==2,z=[z ',\quad x^\prime(0^-) = ' tex(v)];end
end

function z=linearLine(a,b,c,mode,x0,v0)
switch mode
    case 0
        names={'x^{\prime\prime}(t)','x^\prime(t)','x(t)'};
    case 1
        names={'\left[s^2X(s)-s x(0^-)-x^\prime(0^-)\right]', ...
            '\left[s X(s)-x(0^-)\right]','X(s)'};
    case 2
        names={['\left[s^2X(s)' plusTerm(-sym('s')*x0) plusTerm(-v0) '\right]'], ...
            ['\left[s X(s)' plusTerm(-x0) '\right]'],'X(s)'};
end
coefs=[a,b,c]; z='';
for j=1:3
    if zero(coefs(j)), continue; end
    v=coefs(j);
    if isAlways(v<0,'Unknown','false')
        z=[z ' - ']; v=-v; %#ok<AGROW>
    elseif ~isempty(z), z=[z ' + ']; %#ok<AGROW>
    end
    if ~zero(v-1),z=[z wrap(v) '\,'];end %#ok<AGROW>
    z=[z names{j}]; %#ok<AGROW>
end
end

function z=plusTerm(q)
if zero(q), z=''; return;end
z=tex(q);
if isSymType(q,'plus'),z=[' + ' wrap(q)];
elseif startsWith(z,'-'),z=[' - ' z(2:end)];else,z=[' + ' z];end
end

function z=wrap(x)
z=tex(x);
if isSymType(x,'plus') || startsWith(z,'-'), z=['\left(' z '\right)'];end
end

function out=delaySum(vals,d,s)
terms=vals;
for k=1:numel(vals), terms(k)=exp(-d(k)*s)*vals(k);end
terms=terms(~arrayfun(@(k)zero(terms(k)),1:numel(terms)));
if isempty(terms),out='0';else,out=signedSum(terms);end
end

function out=switchSum(vals,d,t,forcing)
% Use grouped terms to show the substitution before simplifying.
out=''; marker=sym('LTshiftarg');
for k=1:numel(vals)
    v=vals(k); if zero(v), continue;end
    arg=tex(t-d(k));
    if ~forcing && ~zero(d(k))
        content=tex(subs(v,t,marker));
        content=strrep(content,['\left(' tex(marker) '\right)'],['\left(' arg '\right)']);
        content=strrep(content,tex(marker),['\left(' arg '\right)']);
        term=['H\left(' arg '\right)\left[' content '\right]'];
    elseif forcing
        H=['H\left(' arg '\right)'];
        prefix='';
        if ~isSymType(v,'plus') && startsWith(tex(v),'-'),prefix='-';v=-v;end
        if zero(v-1),term=[prefix H];else,term=[prefix wrap(v) '\,' H];end
    else
        term=tex(v);
    end
    if ~isempty(out)
        if startsWith(term,'-'),out=[out ' - '];term=term(2:end);else,out=[out ' + '];end %#ok<AGROW>
    end
    out=[out term]; %#ok<AGROW>
end
if isempty(out),out='0';end
end


function [a,b,c,x0,v0,starts,inputs] = parseEquation(eq,initial,pieces)
% Read a linear left side, values at t=0 and successive time-domain pieces.
if isnumeric(eq) || isa(eq,'sym')
    if numel(eq)~=3, error('Enter three coefficients [a b c].'); end
    abc = reshape(sym(eq),1,3);
else
    raw = deClean(eq);
    sides = regexp(raw,'=','split');
    if numel(sides)>2 || (numel(sides)==2 && ~any(strcmp(sides{2},{'f','f(t)'})))
        error('Use f(t) on the right. Enter the actual formulas in the piecewise input.')
    end
    left = sides{1};
    if contains(left,'x') && contains(left,'y')
        error('Use one unknown throughout the equation, either x or y.')
    end
    left = regexprep(left,"([xy]'*)\(t\)",'$1');
    left = regexprep(left,"[xy]''",'W');
    left = regexprep(left,"[xy]'",'V');
    left = regexprep(left,'[xy]','Z');
    if contains(left,char(39)), error('Only first and second derivatives are supported.'); end
    p = deExpr(left,'equation',{'W','V','Z','pi','sqrt'});
    vars = [sym('W'),sym('V'),sym('Z')];
    abc = [diff(p,vars(1)),diff(p,vars(2)),diff(p,vars(3))];
    if ~isempty(symvar(abc)) || ~isAlways(simplify(p-abc*vars.')==0,'Unknown','false')
        error('Use a linear equation with constant coefficients. Put all forcing terms in f(t).')
    end
    if contains(left,'W') && isAlways(abc(1)==0,'Unknown','false')
        error('The second derivative cancels. Remove it for a first-order equation.')
    end
end
if ~isempty(symvar(abc)) || ~isreal(double(abc)) || ~all(isfinite(double(abc)))
    error('The equation needs finite, real, numerical coefficients.')
end
a=abc(1); b=abc(2); c=abc(3);
first=isAlways(a==0,'Unknown','false');
if first && isAlways(b==0,'Unknown','false')
    error('Include a nonzero first or second derivative.')
end
if ischar(initial), initial={initial}; end
if ~iscell(initial), initial=num2cell(initial); end
if isempty(initial) || numel(initial)>2, error('Enter x(0^-) and, for second order, x''(0-).'); end
x0=deConstant(initial{1},'x(0^-)');
v0=sym(0);
if numel(initial)==2 && ~deBlank(initial{2})
    v0=deConstant(initial{2},'x''(0-)');
    if first && ~isAlways(v0==0,'Unknown','false')
        error('A first-order equation only needs x(0^-). Leave x''(0-) empty.')
    end
elseif ~first
    error('Enter x''(0-) for the second-order equation.')
end
if ~iscell(pieces), pieces=num2cell(pieces); end
if size(pieces,2)~=2, error('Each piece needs a start time and a formula in t.'); end
starts=sym(zeros(1,0)); inputs=starts;
for k=1:size(pieces,1)
    if deBlank(pieces{k,1}) && deBlank(pieces{k,2}), continue; end
    d=deConstant(pieces{k,1},sprintf('start time in row %d',k));
    if isempty(starts)
        if ~isAlways(d==0,'Unknown','false'), error('Start at t = 0. Use a zero first piece if needed.'); end
    elseif ~isAlways(d>starts(end),'Unknown','false')
        error('Start times must increase strictly. Check row %d.',k)
    end
    f=deExpr(pieces{k,2},sprintf('formula in row %d',k), ...
        {'t','pi','sqrt','sin','cos','sinh','cosh','exp'});
    v=symvar(f);
    if ~isempty(v) && ~isequal(v,sym('t'))
        error('Only t may vary in row %d. Replace any other letters with numbers.',k)
    end
    if isempty(v) && (~isreal(double(f)) || ~isfinite(double(f)))
        error('The value in row %d must be finite and real.',k)
    end
    starts(end+1)=d; inputs(end+1)=f; %#ok<AGROW>
end
if isempty(starts), error('Add a first piece starting at 0. Use 0 for zero forcing.'); end
end

function out=deConstant(v,name)
out=deExpr(v,name,{'sqrt','pi','sin','cos','exp'});
if ~isempty(symvar(out)) || ~isreal(double(out)) || ~isfinite(double(out))
    error('Enter a finite real number for %s.',name)
end
end

function out=deExpr(v,name,words)
if deBlank(v), error('Enter the %s.',name); end
if isnumeric(v) || isa(v,'sym')
    out=sym(v);
else
    if strcmp(name,'equation'), z=char(v); else, z=deClean(v); end
    if ~isempty(regexp(z,'[^a-zA-Z0-9.+*/^()-]','once')) || ...
            ~all(ismember(regexp(z,'[a-zA-Z]+','match'),words))
        error('Check the %s. Use numbers, * for products and ^ for powers.',name)
    end
    % Insert explicit products after numbers and closing parentheses.
    % Work backwards so that earlier positions stay unchanged.
    for j=numel(z):-1:2
        isNumberEnd=ismember(z(j-1),'0123456789)');
        isVariable=ismember(z(j-1),'tWVZ') && (j==2 || ~isletter(z(j-2)));
        if (isNumberEnd && (isletter(z(j)) || z(j)=='(')) || (isVariable && z(j)=='(')
            z=[z(1:j-1) '*' z(j:end)];
        end
    end
    try
        out=str2sym(z);
    catch
        error('Check the parentheses and multiplication signs in the %s.',name)
    end
end
if ~isscalar(out), error('Use a single expression for the %s.',name); end
end

function z=deClean(v)
z=regexprep(lower(char(v)),'\s+','');
z=strrep(strrep(z,char(8722),'-'),char(960),'pi');
z=strrep(strrep(z,char(8217),char(39)),char(8242),char(39));
z=strrep(z,char(8243),[char(39) char(39)]);
z=regexprep(z,'\.([*/^])','$1');
end

function b=deBlank(v)
b=isempty(v) || ((ischar(v) || isstring(v)) && isempty(strtrim(char(v))));
end

function [ok,notes]=checkOrdinary(a,b,c,x0,v0,f,x,d,t,order,inverseOK)
ok=inverseOK;
notes={'#Check   /   Initial values, intervals and switches'};
notes{end+1}='!The residual is the left side minus the input, inside each interval. At each switch, check the change in x and, for second order, its first derivative.';
if ~inverseOK
    notes{end+1}='!The termwise inverse could not be matched to the direct inverse.';
end
xp=diff(x(1),t);
actual0=simplify(subs(x(1),t,0));
actualV=simplify(subs(xp,t,0));
ok=ok && same(actual0,x0);
if order==2, ok=ok && same(actualV,v0);end
notes{end+1}=valuesLine(order,actual0,actualV);
for k=1:numel(x)
    idx=num2str(k-1);
    residual=simplify(a*diff(x(k),t,2)+b*diff(x(k),t)+c*x(k)-f(k));
    ok=ok && zero(residual);
    inner=strrep(strrep(bounds(d,k),'\leq','<'),'\geq','>');
    notes{end+1}=['\mathcal{R}_{' idx '}(t) = ' tex(residual) ',\qquad ' inner]; %#ok<AGROW>
    if k==1,continue;end
    jump=simplify(subs(x(k)-x(k-1),t,d(k)));
    ok=ok && zero(jump);
    line=['t=' tex(d(k)) ',\quad x(t^+)-x(t^-) = ' tex(jump)];
    if order==2
        dv=simplify(subs(diff(x(k)-x(k-1),t),t,d(k)));
        ok=ok && zero(dv);
        line=[line ',\quad x^\prime(t^+)-x^\prime(t^-) = ' tex(dv)]; %#ok<AGROW>
    end
    notes{end+1}=line; %#ok<AGROW>
end
if ok
    notes{end+1}='!Verified. The initial data match, each interval satisfies the equation and the required states are continuous.';
else
    notes{end+1}='!Review the checks. MATLAB could not verify every identity.';
end
end

function str = signedSum(v)
str=tex(v(1));
for j=2:numel(v)
    q=tex(v(j));
    if startsWith(q,'-'),str=[str ' - ' q(2:end)];else,str=[str ' + ' q];end %#ok<AGROW>
end
end

function z = tex(x)
z=latex(x);
z=strrep(z,'\mathrm{heaviside}','H');
z=strrep(z,'\operatorname{heaviside}','H');
z=strrep(z,'heaviside','H');
z=strrep(z,'\mathrm{dirac}','\delta');
z=strrep(z,'\operatorname{dirac}','\delta');
z=strrep(z,'dirac','\delta');
z=strrep(z,'\mathrm{e}','e');
z=strrep(z,'\mathrm{i}','i');
end

function tf = same(x,y)
tf=isequal(x,y) || zero(simplify(x-y));
end


function lines = setup(N,D,s)
lines = {};
% Write the same partial-fraction template one would use by hand.
factors = factor(D,s);
factors = factors(has(factors,s));
if numel(factors) < 2, return; end
letters = 'ABCDEFGHJKLMNPQRSTUVWXYZ';
if polynomialDegree(D,s) > numel(letters), return; end
U = sym([]); template = sym(0); cleared = sym(0);
for j = 1:numel(factors)
    q = factors(j);
    power = 1;
    for h = 1:j-1
        if isequal(q,factors(h)), power = power+1; end
    end
    top = sym(0);
    for r = polynomialDegree(q,s)-1:-1:0
        a = sym(letters(numel(U)+1));
        if has(N,a) || has(D,a), return; end
        U(end+1) = a; %#ok<AGROW>
        top = top+a*s^r;
    end
    template = template + top/q^power;
    cleared = cleared + top*simplifyFraction(D/q^power);
end
lines={tex(template)};
eq = coeffs(expand(cleared-N),s,'All');
if numel(eq) ~= numel(U), return; end
[M,b] = equationsToMatrix(eq(:),U);
v = linsolve(M,b);
if ~zero(simplifyFraction(subs(template,U,v(:).')-N/D))
    error('The symbolic coefficients could not be verified.')
end
lines{end+1}=[tex(N) ' = ' tex(collect(expand(cleared),s))];
vals=cell(1,numel(U));
for k=1:numel(U), vals{k}=[tex(U(k)) ' = ' tex(v(k))]; end
line=vals{1};
for k=2:numel(vals), line=[line ',\qquad ' vals{k}]; end %#ok<AGROW>
lines{end+1}=line;
end

function [rows,normalized] = tableRows(P,s)
% Split over a completed square into the table numerators s+h and w.
terms=summands(P);
rows=sym([]); normalized={};
for j=1:numel(terms)
    [N,D]=numden(terms{j});
    if polynomialDegree(D,s) == 2
        a = diff(D,s,2)/2;
        h = simplify(subs(diff(D,s),s,0)/(2*a));
        w2 = simplify(subs(D,s,-h)/a);
        if isAlways(w2 > 0,'Unknown','false')
            w = sqrt(w2);
            den = (s+h)^2+w2;
            gain = [simplify(diff(N,s)/a), simplify(subs(N,s,-h)/(a*w))];
            pairs = [(s+h)/den, w/den];
            for r=1:2
                if zero(gain(r)), continue; end
                rows(end+1)=gain(r)*pairs(r); %#ok<AGROW>
                normalized{end+1}=''; %#ok<AGROW>
                if r==2 && ~zero(w-1) && ~zero(gain(r)-1) && ~zero(gain(r)+1)
                    normalized{end}=['\left(' tex(gain(r)) '\right)\,' tex(pairs(r))];
                end
            end
            continue
        end
    end
    rows(end+1)=terms{j}; %#ok<AGROW>
    normalized{end+1}=''; %#ok<AGROW>
end
end

function pieces = summands(x)
if isSymType(x,'plus'), pieces = children(x); else, pieces = {x}; end
end

function tf = zero(x)
tf = isequal(x,sym(0)) || isAlways(x == 0,'Unknown','false');
end

function [answer,steps,info]=derivativeCore(pieces,eq,initial,weights,candidate)
% Each row continues until the next start. At a switch the entire left
% formula is subtracted. H(0) is never used to measure a one-sided limit.
if nargin<2,eq=[];end
if nargin<3,initial=[];end
if nargin<4,weights=[];end
if nargin<5,candidate=[];end
system=~l4empty(eq);
[pieces,shown]=deRows(pieces,2,[],'u');
if ~iscell(pieces),pieces=num2cell(pieces);end
if isempty(pieces) || ~ismatrix(pieces) || size(pieces,2)~=2
    error('Use two columns, start time and formula in t. Start at zero.')
end
pieces(all(cellfun(@l4empty,pieces),2),:)=[];
n=size(pieces,1);
if n==0,error('Enter at least one piece starting at zero.');end
if system
    if ~iscell(weights),weights=num2cell(weights);end
    if numel(weights)~=2,error('Provide both p and q for p*u + q*Du.');end
    p=l4expr(weights{1},'coefficient p',0);q=l4expr(weights{2},'coefficient q',0);
    weights=[p q];
end
t=sym('t');s=sym('s');a=sym(zeros(1,n));
u=a;g=a;j=a;left=a;right=a;
for k=1:n
    a(k)=l4expr(pieces{k,1},sprintf('start in row %d',k),0);
    if k==1
        if ~l4zero(a(k)),error('Start at t = 0. For a delay, make the first formula zero.');end
    elseif ~isAlways(a(k)>a(k-1),'Unknown','false')
        error('Times must increase strictly. Check row %d.',k)
    end
    u(k)=l4expr(pieces{k,2},sprintf('formula in row %d',k),1);
    g(k)=diff(u(k),t);
    if k>1,left(k)=subs(u(k-1),t,a(k));end
    right(k)=subs(u(k),t,a(k));
    if ~l4finite([left(k) right(k)])
        error('Both one-sided limits must be finite and real at the start of row %d.',k)
    end
    j(k)=simplify(right(k)-left(k));
end
du=[u(1) u(2:end)-u(1:end-1)];dg=[g(1) g(2:end)-g(1:end-1)];
input=sym(0);reg=sym(0);imp=sym(0);
for k=1:n
    input=input+du(k)*heaviside(t-a(k));
    reg=reg+dg(k)*heaviside(t-a(k));
    imp=imp+j(k)*dirac(t-a(k));
end
D=reg+imp;
steps={'#Differentiate inside each interval', ...
    '!The signal is zero before t = 0. Each formula is in the original time t. The last row continues indefinitely.', ...
    'D u=g+\sum_i d_i\delta(t-a_i),\qquad g(t)=u_i^\prime(t)'};
for k=1:n
    steps{end+1}=[l4bounds(a,k,false) ',\quad u_i(t)=' l4tex(u(k))]; %#ok<AGROW>
    steps{end+1}=['g(t)=\frac{d}{dt}\left(' l4tex(u(k)) '\right)=' l4tex(g(k))]; %#ok<AGROW>
end
steps=[steps {'#Measure the jumps', ...
    'd_i=u(a_i^+)-u(a_i^-),\qquad u(0^-)=0', ...
    '!A zero jump contributes no impulse. The coefficient is a signed area.'}];
for k=1:n
    steps{end+1}=['a_{' num2str(k) '}=' l4tex(a(k)) ',\quad d_{' num2str(k) '}=' ...
        l4paren(right(k)) '-\left(' l4tex(left(k)) '\right)=' l4tex(j(k))]; %#ok<AGROW>
end
res={'Du(t)=g(t)+J(t)',['J(t)=' l4tex(imp)]};
for k=1:n
    res{end+1}=['g(t)=' l4tex(g(k)) ',\qquad ' l4bounds(a,k,false)]; %#ok<AGROW>
end
steps=[steps {'#Combine the ordinary part and the impulse part', ...
    'D[v(t)H(t-a)]=v^\prime(t)H(t-a)+v(a)\delta(t-a)', ...
    '!Here v is smooth through the switch. Evaluate the multiplier of the impulse at that switch.', ...
    ['u(t)=' l4tex(input)],['g(t)=' l4tex(reg)],['J(t)=' l4tex(imp)],['Du(t)=' l4tex(D)]}];
[U,DU,ok,checks]=l4transform(a,du,D,t,s);
ode=[];X=[];force=[];answer=D;
if system
    f=simplify(p*u+q*g);A=simplify(q*j);
    force=p*input+q*D;
    events=cell(n,3);
    steps=[steps {'#Form the forcing term', ...
        'f(t)=p\,u(t)+q\,Du(t)', ...
        ['p=' l4tex(p) ',\qquad q=' l4tex(q)], ...
        'f_i=p\,u_i+q\,g_i,\qquad A_i=q\,d_i'}];
    for k=1:n
        events(k,:)={a(k),f(k),A(k)};
        ii=['_{' num2str(k) '}'];
        steps{end+1}=['f' ii '(t)=' l4paren(p) '\left(' l4tex(u(k)) '\right)+' ...
            l4paren(q) '\left(' l4tex(g(k)) '\right)=' l4tex(f(k))]; %#ok<AGROW>
        steps{end+1}=['A' ii '=' l4paren(q) '\left(' l4tex(j(k)) '\right)=' l4tex(A(k))]; %#ok<AGROW>
    end
    steps{end+1}='!Use pre-switch initial values at 0 minus. The forcing includes the full impulse at zero exactly once.';
    [answer,work,ode]=deEvents(eq,initial,events);
    X=ode.X;ok=ok && ode.verified;
    steps=[steps work(1:end-numel(ode.checks))];
    if ~isempty(U)
        residual=simplify(ode.F-(p+q*s)*U);
        ok=ok && l4zero(residual);
        checks=[checks {'#Check the transformed forcing', ...
            'F(s)=(p+q s)U(s)', ...
            ['F(s)-\left(' l4tex(p+q*s) '\right)U(s)=' l4tex(residual)]}];
    end
    checks=[checks ode.checks];
    res=cell(1,n);
    for k=1:n
        branch=ode.branches(k);
        if n==1,branch=answer;end
        res{k}=['x(t)=' l4tex(branch) ',\qquad ' l4bounds(a,k,true)];
    end
end
comparison='Unchecked';
if ~l4empty(candidate)
    if system,values=ode.branches;areas=sym(zeros(1,n));else,values=g;areas=j;end
    [comparison,why,mine]=l4compare(candidate,a,values,areas,t);
    checks=[{['#Your answer   /   ' comparison],['!' why]} checks];
end
info=struct('starts',a,'pieces',u,'ordinary',g,'jumps',j,'D',D, ...
    'input',input,'force',force,'weights',weights,'ode',ode,'X',X, ...
    'U',U,'DU',DU,'verified',ok,'comparison',comparison);
% Use the actual parsed pieces and the same jump convention as the ODE.
read={'#What MATLAB read'};
if system
    rhs=l4rhs(weights);
    read=[read {[ode.lhsTex ' = f(t) = ' rhs],...
        [ode.icTex ',\qquad p=' l4tex(p) ',\quad q=' l4tex(q)]}];
    signals={['u(t)=' l4tex(input)],['\frac{du}{dt}=Du(t)=' l4tex(D)],...
        ['f(t)=' l4tex(expand(force,'ArithmeticOnly',true))]};
    if n<=3,read=[read signals];end
    read{end+1}='#Input intervals';
end
read{end+1}='u(t)=0,\qquad t<0';
for k=1:n
    read{end+1}=['u(t)=' l4tex(u(k)) ',\qquad ' l4bounds(a,k,true)]; %#ok<AGROW>
end
if system && n>3
    read=[read {'#Signal, derivative and forcing'} signals];
end
if ~l4empty(candidate)
    if system,label='x(t)';else,label='Du(t)';end
    read=[read {'#Your entry for comparison',[label '=' l4tex(mine)]}];
end
info.preview=dePreview(read,shown);
info.resultLines=res;info.steps=steps;info.checks=checks;
steps=[steps checks];
end

function rhs=l4rhs(weights)
% Retain the two named signals, even when their evaluated terms cancel.
rhs='';names={'u(t)','\frac{du}{dt}'};
for k=1:2
    v=weights(k);
    if l4zero(v),continue;end
    if isAlways(v<0,'Unknown','false')
        rhs=[rhs ' - '];v=-v; %#ok<AGROW>
    elseif ~isempty(rhs)
        rhs=[rhs ' + ']; %#ok<AGROW>
    end
    if ~l4zero(v-1),rhs=[rhs l4paren(v) '\,'];end %#ok<AGROW>
    rhs=[rhs names{k}]; %#ok<AGROW>
end
if isempty(rhs),rhs='0';end
end

function [U,DU,ok,L]=l4transform(a,du,D,t,s)
DU=[];ok=false;
L={'#Check using the derivative theorem', ...
    '\mathcal L\{Du\}=sU(s)-u(0^-)=sU(s)', ...
    '!The ordinary derivative alone omits impulses. For the full derivative, the initial value is taken before the switch.'};
try
    U=sym(0);
    for k=1:numel(a)
        v=laplace(subs(du(k),t,t+a(k)),t,s);
        if has(v,t) || hasSymType(v,'laplace'),error('Unavailable transform.');end
        U=U+exp(-s*a(k))*v;
    end
    U=simplify(U);
    if isempty(which('LaplaceTransform'))
        L{end+1}='!Add LaplaceTransform.m to run the independent impulse transform check.';
        return
    end
    DU=LaplaceTransform('forward',D);
    r=simplify(DU-s*U);ok=l4zero(r);
    L=[L {['U(s)=' l4tex(U)],['\mathcal L\{Du\}=' l4tex(DU)], ...
        ['\mathcal L\{Du\}-sU(s)=' l4tex(r)]}];
    if ok
        L{end+1}='!Verified. Transforming the slopes and signed impulses gives the same result as transforming the original signal and multiplying by s.';
    else
        L{end+1}='!Inconclusive. MATLAB could not verify the transform identity.';
    end
catch
    U=[];DU=[];ok=false;
    L{end+1}='!Inconclusive. The independent Laplace check is unavailable for this expression.';
end
end

function [status,why,v]=l4compare(candidate,a,g,j,t)
% Compare as distributions on t >= 0. Check every impulse, then every
% open interval. A numerical sample never establishes equivalence.
status='Inconclusive';
why='Try a sum of ordinary terms, H(t-a) and delta(t-a) with explicit products.';
if deHasBounds(candidate)
    [~,~,v]=LaplaceTransform('@intervals',candidate,[],'x',@(b)deConstant(b,'bound'),@(z)l4expr(z,'answer',1));
else
    v=l4expr(candidate,'answer',2);
end
if isempty(which('LaplaceTransform'))
    why='Put LaplaceTransform.m in this folder to compare your answer.';return
end
try
    [~,~,m]=LaplaceTransform('forward',v);
    unknown=false;
    for z=[a(:).' reshape(m.delays,1,[])]
        err=sym(0);
        for k=1:numel(a)
            if l4zero(z-a(k)),err=err-j(k);end
        end
        for k=1:numel(m.delays)
            if l4zero(z-m.delays(k)),err=err+m.areas(k);end
        end
        if l4nonzero(err)
            status='Incorrect';why=['Check the signed impulse area at t = ' char(z) '.'];return
        elseif ~l4zero(err)
            unknown=true;
        end
    end
    points=[a(:).' m.cuts(:).'];
    [~,ix]=sort(double(points));points=points(ix);
    H=findSymType(m.regular,'heaviside');
    for k=1:numel(points)
        start=points(k);
        if k<numel(points)
            next=points(k+1);
            if l4zero(next-start),continue;end
            if ~isAlways(next>start,'Unknown','false'),return;end
        else
            next=start+2;
        end
        test=(start+next)/2;
        idx=find(isAlways(a<=start,'Unknown','false'),1,'last');
        actual=m.regular;
        for r=1:numel(H)
            actual=subs(actual,H(r),subs(H(r),t,test));
        end
        err=simplify(actual-g(idx));
        if l4zero(err),continue;end
        if l4nonzero(subs(err,t,test)) || l4nonzero(subs(err,t,(2*start+next)/3)) || ...
                l4nonzero(subs(err,t,(start+2*next)/3))
            status='Incorrect';why=['The ordinary expressions differ on the interval starting at t = ' char(start) '.'];return
        end
        unknown=true;
    end
    if unknown
        why='No mismatch was proved, but MATLAB could not verify every identity.';
    else
        status='Correct';why='All open intervals and signed impulse areas agree. Single point values of H do not affect this check.';
    end
catch
    % Unsupported products or unproved transforms cannot certify an answer.
end
end

function v=l4expr(x,name,mode)
if l4empty(x),error('Enter the %s.',name);end
if isnumeric(x) || isa(x,'sym')
    if ~isscalar(x),error('Enter one expression for the %s.',name);end
    x=char(sym(x));
end
if ~(ischar(x) && isrow(x)) && ~(isstring(x) && isscalar(x))
    error('Use a single expression for the %s.',name)
end
raw=lower(strtrim(char(x)));
raw=strrep(strrep(strrep(raw,char(8722),'-'),char(960),'pi'),char(948),'delta');
raw=regexprep(raw,'\.([*/^])','$1');
words={'pi','sqrt','sin','cos','exp','sinh','cosh'};
if mode>0,words=[words {'t'}];end
if mode==2
    raw=regexprep(raw,'\<delta\s*\(','dirac(');
    raw=regexprep(raw,'\<h\s*\(','heaviside(');
    words=[words {'dirac','heaviside'}];
end
if ~isempty(regexp(raw,'[^a-z0-9.\s+*/^()-]','once')) || ...
        ~all(ismember(regexp(raw,'[a-z]+','match'),words))
    error('Check the %s. Use * for products, exp(-t), sin(t), cos(t) and numeric constants. Put switches in separate rows.',name)
end
try
    v=str2sym(raw);
catch
    error('Check the %s. Use * for products and parentheses for grouping.',name)
end
t=sym('t');var=symvar(v);
if ~isscalar(v) || (~isempty(var) && (~mode || ~isequal(var,t)))
    error('Use only numerical constants and, in a time formula, the variable t for the %s.',name)
end
if isempty(var)
    if ~l4finite(v),error('Enter a finite real value for the %s.',name);end
    return
end
% Support everywhere smooth branches, without hidden poles or branch cuts.
powers=findSymType(v,'power');
for k=1:numel(powers)
    z=children(powers(k));
    if has(powers(k),t) && (has(z{2},t) || ~isAlways(z{2}>=0,'Unknown','false') || ~l4zero(z{2}-floor(z{2})))
        error('Use nonnegative integer powers of time expressions in the %s. For decay use exp(-t).',name)
    end
end
if mode==1 && (~l4finite(subs(v,t,0)) || ~l4finite(subs(v,t,1)) || contains(char(v),'1i'))
    error('The %s must be a smooth real expression in t.',name)
end
end

function tf=l4empty(x)
tf=isempty(x) || ((ischar(x) || isstring(x)) && isempty(strtrim(char(x))));
end

function tf=l4finite(x)
v=double(x);tf=isreal(v) && all(isfinite(v(:)));
end

function tf=l4zero(q)
tf=isequal(q,sym(0)) || isAlways(q==0,'Unknown','false');
end

function tf=l4nonzero(q)
tf=isAlways(q~=0,'Unknown','false');
end

function z=l4bounds(a,k,closed)
if closed,sign='\leq ';else,sign='<';end
z=[l4tex(a(k)) sign 't'];
if k<numel(a),z=[z '<' l4tex(a(k+1))];end
end

function z=l4paren(x)
z=l4tex(x);
if startsWith(z,'-') || isSymType(x,'plus'),z=['\left(' z '\right)'];end
end

function z=l4tex(x)
z=latex(x);
for name={'heaviside','dirac','e'}
    if strcmp(name{1},'heaviside'),rep='H';elseif strcmp(name{1},'dirac'),rep='\delta';else,rep='e';end
    z=strrep(z,['\mathrm{' name{1} '}'],rep);
    z=strrep(z,['\operatorname{' name{1} '}'],rep);
end
z=strrep(strrep(z,'heaviside','H'),'dirac','\delta');
end
