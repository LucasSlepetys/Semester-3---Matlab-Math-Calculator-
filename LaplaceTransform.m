function [a,steps,r]=LaplaceTransform(mode,varargin)
%LAPLACETRANSFORM  Laplace Transform | Signals, transforms and derivatives.
% Press Run to choose a task. Symbolic Math Toolbox required. Keep all four
% Laplace files together. No online resources or original solvers required.
%
% [a,steps,r]=LaplaceTransform('forward','3*H(t-1)-delta(t-2)')
% [a,steps,r]=LaplaceTransform('inverse','exp(-2*s)/(s*(s+2))')
% [a,steps,r]=LaplaceTransform('impulseinverse','exp(-3*s)*(s+1)/(s+2)')
% [a,steps,r]=LaplaceTransform('periodic',4,{0,'2*t';1,'2';3,0})
% [a,steps,r]=LaplaceTransform('train','delta(t)-2*delta(t-1)',3)
% [a,steps,r]=LaplaceTransform('sift','cos(t)*delta(2*t-1)',0,pi)
% [a,steps,r]=LaplaceTransform('derivative',{0,'2+t'; 1,3; 4,0})
% Ordinary intervals: use 't+2 | 0 | 1' or 't+2, 0 <= t < 1', one
% per line. Gaps are zero. Only t >= 0 enters a unilateral transform.
%
% LT2  inverse gives detailed partial fractions for strictly proper rational
%      terms times exp(-d*s), d >= 0. Use a positive symbol for a delay.
% LT3  impulseinverse includes equal degrees and isolated impulses. No
%      delta derivatives. Forward uses 0- and includes the impulse at 0.
%      Time formulas accept delta/dirac and H/u/heaviside. For sifting
%      append 'full', 'half' or 'exclude' to specify the endpoint rule.
%      Train uses one block [0,T). Periodic uses a positive T, then rows
%      of start time and formula in absolute t, optionally your F(s).
% LT4  derivative takes the same row format and optionally your Du(t).
%      The last row extends indefinitely. Distinct from a periodic signal.
%
% LT7   Signals and products. Time is in seconds. Use numeric constants.
% [a,steps,r]=LaplaceTransform('convolution','exp(-2*t)','3*t')
% [a,steps,r]=LaplaceTransform('product','1/(s+4)','2/(s+1)')
% [a,steps,r]=LaplaceTransform('product','2/((s+4)*(s+1))',[],'0')
% Pass an optional proposed time formula after both arguments. Use [] for
% the second factor to split a single rational product automatically.
% Convolution accepts ordinary causal pieces, including delayed H(t-d).
% Product uses two strictly proper rational factors without delays.
%
% a is the exact answer, steps the original working and r the calculation
% details. The first page in the app shows the parsed question and answer.
a=[];steps={};r=[];
if nargin==0
    LaplaceTools('Laplace Transform',@LaplaceTransform)
    return
end
switch lower(char(mode))
    case '@modes'
        a={'Forward Laplace','Inverse + working','Inverse + impulses',...
            'Periodic waveform','Impulse train','Sifting integral','Generalized derivative',...
            'Convolution','Inverse by convolution'};
    case '@form'
        a=signalForm(varargin{:});
    case '@solve'
        a=signalReport(varargin{:});
    case '@intervals'
        % Shared only by the causal signal and differential equation tools.
        [a,steps,r]=ltPieceRows(varargin{:});
    case {'convolution','product'}
        [a,steps,r]=cvSolve(lower(char(mode)),varargin{:});
    case 'inverse'
        if numel(varargin)~=1,error('Enter one transform F(s).');end
        [a,steps,flag,F]=compute(varargin{1},[]);
        r=struct('input',F,'answer',a,'status',flag,'verified',strcmp(flag,'Verified'));
        r.preview={'#What MATLAB read',['F(s)=' tex(F)]};
    case {'forward','impulseinverse','sift','train'}
        if isempty(varargin),error('Enter one expression for the selected mode.');end
        key=lower(char(mode));
        if strcmp(key,'impulseinverse'),key='inverse';end
        [a,steps,r]=solveImpulse(key,varargin{:});
    case 'periodic'
        if numel(varargin)==2,varargin{3}=[];end
        if numel(varargin)~=3,error('Supply a period, two-column pieces and optionally your transform.');end
        [a,steps,r]=solvePeriodic(varargin{:});
    case 'derivative'
        [a,steps,r]=DifferentialEquations('derivative',varargin{:});
    otherwise
        error('Choose forward, inverse, impulseinverse, periodic, train, sift, derivative, convolution or product.')
end
end

function f=signalForm(index)
f.lecture='LT3';
f.note='Use * for products and ^ for powers. Keep time units consistent.';
ownS='My F(s)   /   optional';
ownT='My f(t)   /   optional';
switch index
    case 1
        f.lecture='LT1, LT3';
        f.labels={'Signal   f(t)',ownS};f.heights=[120 72];
        f.hint='Enter a formula in t. Use H(t-d) for a step and delta(t-d) for an impulse. The full area at zero counts.';
        f.note=ltPieceHint();
        f.demo={'2*delta(t-1)-3*H(t-2)',''};
    case 2
        f.lecture='LT2';
        f.labels={'Transform   F(s)',ownT};f.heights=[120 72];
        f.hint='For detailed partial fractions and delays use exp(-d*s). Each rational term must have lower degree on top.';
        f.note='For a constant part or equal degrees choose Inverse + impulses.';
        f.demo={'exp(-pi*s)*(s+3)/(s*(s^2+1))',''};
    case 3
        f.labels={'Transform   F(s)',ownT};f.heights=[120 72];
        f.hint='Include constants and delays using exp(-d*s). Degrees may be equal. No derivatives of impulses.';
        f.note='Use H(t-d) and delta(t-d) for the time-domain answer.';
        f.demo={'exp(-5*s)*(s+7)/(s+3)',''};
    case 4
        f.labels={'Period   T','One cycle   /   intervals or start, formula',ownS};f.heights=[42 130 62];
        f.hint='One cycle [0,T). For start, formula rows, start at 0 and include gaps. The last row ends at T. Use positive time parameters.';
        f.note=ltPieceHint();
        f.demo={'3',sprintf('0, 2*t\n1, 2\n2, 0'),''};
        f.presets={'Ramp and hold','Gated cosine'};
        f.examples={f.demo,{'2*pi/w',sprintf('0, A*cos(w*t)\npi/(2*w), 0'),''}};
    case 5
        f.labels={'Impulses in one period','Period   T',ownS};f.heights=[96 42 70];
        f.hint='Enter impulses in [0,T) with delta(t-d). Include their signed weights. Use Periodic waveform for smooth pieces.';
        f.demo={'delta(t)-2*delta(t-1)','3',''};
    case 6
        f.labels={'Integrand   /   omit dt','Lower limit','Upper limit','Impulse on a bound','My integral   /   optional'};
        f.heights=[70 40 40 40 44];f.pairs=2;
        f.hint='Use t or x and delta(t-d). Use -Inf or Inf for unbounded limits.';
        f.note='Choose the endpoint convention stated in the question. Ask flags any ambiguous endpoint.';
        f.demo={'cos(t)*delta(2*t-1)','0','pi','ask',''};
        f.choices={[],[],[],{'ask','full','half','exclude'},[]};
    case {8,9}
        modes={'convolution','product'};
        f=cvForm(modes{index-7});
    case 7
        f=DifferentialEquations('@dform');
    otherwise
        error('Unknown signal mode.')
end
if any(index==[2 3]),f.note=[f.note ' Time answers accept intervals. ' ltPieceHint()];end
end

function report=signalReport(index,v)
if ismember(index,[8 9])
    modes={'convolution','product'};
    [response,~,report]=cvSolve(modes{index-7},v{:});
    report.reuse={'y(t), t >= 0',response};
    return
end
if index==7
    report=DifferentialEquations('@dsolve',v);
    return
end
own=strtrim(v{end});report.graphs={};report.plot=[];
if index==4
    [answer,~,r]=LaplaceTransform('periodic',v{1},v{2},own);
    report.reuse={'F(s)',answer;'P(s) one cycle',r.P};
    report.answer={'#Repeating signal',['F(s)=' tex(answer)],['P(s)=' tex(r.P)],...
        '!P(s) covers one cycle. F(s) covers all repetitions.'};
    report.preview=[r.preview {'!Time parameters are positive. Use the same time units for every interval.'}];
    j=find(strcmp(r.integralSteps,'#Checks'),1);
    k=find(strcmp(r.shiftSteps,'#Checks'),1);
    report.checks=r.integralSteps(j:end);
    report.workTabs={'Integrate','Unit steps'};
    report.workPages={r.integralSteps(1:j-1),r.shiftSteps(1:k-1)};
    report.working=report.workPages{1};
    report.status=checkLabel(r.verified);
    if r.hasCandidate,report.status=matchLabel(r.match);end
    report.graphs={'Three periods'};
    report.plot=@(ax,k,scale)plotCycles(ax,r,scale);
    return
end
keys={'forward','inverse','impulseinverse','periodic','train','sift'};
lhs={'F(s)=','f(t)=','f(t)=','','F(s)=','I='};
kind={'s','t','t','','s','value'};
[answer,work,r]=LaplaceTransform(keys{index},v{1:end-1});
report.reuse={lhs{index}(1:end-1),answer};
report.answer={'#Result',[lhs{index} tex(answer)]};
report.preview=r.preview;
report.working=reshape(work,1,[]);
if index==1 && exist('Math3ExamForm','file')==2
    [report.answer,report.working]=Math3ExamForm(report.answer,report.working,'F(s)',answer,sym('s'),@tex);
end
report.status=checkLabel(r.verified);
report.checks={'#Independent check'};
if index==2
    report.status=r.status;
    report.preview{end+1}='!Causal answer for nonnegative time. Delays use the same time unit as t.';
    switch r.status
        case 'Verified'
            report.checks{end+1}='!Direct inversion and the worked form agree.';
        case 'Direct only'
            report.checks{end+1}='!Only a direct inverse was available. See Working for the limitation.';
        otherwise
            report.checks{end+1}='!The direct and worked forms could not be verified against each other.';
    end
else
    if r.verified
        notes=report.working(startsWith(report.working,'!Checked') | startsWith(report.working,'!The forward transform'));
        report.checks=[report.checks notes];
    else
        report.checks{end+1}='!Cross-check inconclusive. Review the working and any endpoint convention.';
    end
    if index==1
        report.preview{end+1}='!One-sided transform from 0 minus. An impulse at zero contributes its full area.';
    elseif index==3
        report.preview{end+1}='!Causal time signal. Delays are nonnegative.';
    end
end
if ~isempty(own)
    try
        notes={};
        if strcmp(kind{index},'t')
            [mine,notes]=ltTimeInput(own,'f_{\mathrm{you}}');
        else
            mine=parseExpression(own,kind{index});
        end
    catch err
        error('Check the optional answer. %s',err.message)
    end
    report.preview=[report.preview {'#Your entry for comparison',[lhs{index} tex(mine)]} notes];
    match=[];
    try
        if any(index==[2 3])
            diffExpr=solveImpulse('forward',mine)-r.input;
            name='\mathcal{L}\{f_{\mathrm{you}}\}-F(s)';
        else
            diffExpr=mine-answer;
            name='F_{\mathrm{you}}(s)-F(s)';
            if index==6,name='I_{\mathrm{you}}-I';end
        end
        diffExpr=simplify(diffExpr);
        test={[name '=' tex(diffExpr)]};
        if zero(diffExpr)
            match=true;
        elseif ~isAlways(diffExpr==0,'Unknown','true')
            match=false;
        end
    catch
        test={'!The optional answer could not be checked by this method.'};
    end
    if exist('diffExpr','var') && ~isequal(match,true) && ...
            isequal(symvar(diffExpr),sym('s')) && numel(char(diffExpr))<360
        try
            % Evaluate the symbolic residual at regular positive real s.
            for point=[1 2 3 5 8]
                delta=subs(diffExpr,sym('s'),point);
                if isfinite(double(delta)) && isAlways(delta~=0,'Unknown','false')
                    test=[test {'!One regular point disproves the proposed identity.',...
                        ['s=' num2str(point) ',\qquad\Delta=' tex(delta)]}]; %#ok<AGROW>
                    match=false;break
                end
            end
        catch
            % An undecidable substitution adds no evidence.
        end
    end
    if isempty(match),test{end+1}='!No proof or exact mismatch. Check the original time support, impulses and delay factors.';end
    report.status=matchLabel(match);
    report.checks=[{['#' report.status]} test report.checks];
end
if index==2
    % Use the result of the detailed inversion for ordinary signal graphs.
    % No extra transform is needed. A distribution must use impulse mode.
    if hasSymType(answer,'dirac') || hasSymType(answer,'ilaplace'),return;end
    r.regular=answer;r.delays=[];r.areas=[];r.outside=[];r.bounds=[];r.cuts=0;r.mode='inverse';r.T=[];
    try
        [d,~]=separateDelays(r.input,sym('s'));r.cuts=[sym(0) reshape(d,1,[])];
    catch
        return
    end
end
if index~=6 && ~isempty(r.delays)
    report.preview{end+1}='#Impulse times and signed areas';
    for j=1:numel(r.delays)
        report.preview{end+1}=['d_{' num2str(j) '}=' tex(r.delays(j)) ',\qquad A_{' num2str(j) '}=' tex(r.areas(j))];
    end
end
needed=symvar([r.regular r.delays r.areas r.cuts reshape(r.T,1,[]) reshape(r.outside,1,[]) reshape(r.bounds,1,[])]);
if any(string(needed)~="t",'all')
    report.checks{end+1}='!Graphs require numeric parameters.';
    return
end
if ~zero(r.regular) || (isempty(r.delays) && isempty(r.outside))
    report.graphs{end+1}='Ordinary signal';
end
if ~isempty(r.delays) || ~isempty(r.outside)
    report.graphs{end+1}='Impulse areas';
end
names=report.graphs;
report.plot=@(ax,k,scale)plotSignal(ax,r,names{k},scale);
end

function status=checkLabel(verified)
status='Check inconclusive';
if verified,status='Verified';end
end

function status=matchLabel(match)
status='Your answer  /  Inconclusive';
if ~isempty(match)
    if match,status='Your answer  /  Correct';else,status='Your answer  /  Incorrect';end
end
end

function plotCycles(ax,info,scale)
[teal,ink]=setupGraph(ax,scale);
d=info.edges; f=info.inputs;
v=symvar([d f]);v=v(~has(v,sym('t')));msg='Three periods';
if ~isempty(v)
    d=subs(d,v,ones(size(v))); f=subs(f,v,ones(size(v)));
    msg='Preview only   /   free parameters set to 1';
end
d=double(d);
if any(~isfinite(d)) || any(diff(d)<=0), error('Choose numeric values for the period and starts.');end
colors={teal,[.80 .33 .10],teal};
lo=0;hi=0;
for k=1:numel(f)
    x=linspace(d(k),d(k+1),501);
    fn=matlabFunction(f(k),'Vars',sym('t'));
    y=double(fn(x))+zeros(size(x));
    if ~isreal(y)||any(~isfinite(y)), error('Non-real preview.');end
    lo=min(lo,min(y));hi=max(hi,max(y));
    for j=1:3
        time=x+(j-1)*d(end);
        plot(ax,time,y,'Color',colors{j},'LineWidth',2)
        plot(ax,time(end),y(end),'o','MarkerSize',5,'Color',colors{j},'MarkerFaceColor','white')
        plot(ax,time(1),y(1),'o','MarkerSize',5,'Color',colors{j},'MarkerFaceColor',colors{j})
    end
end
for j=1:2,xline(ax,j*d(end),'--','Color',[.49 .56 .64]);end
title(ax,msg,'FontSize',round(12*scale),'Color',ink,'Interpreter','none')
ylabel(ax,'f(t)');xlim(ax,[-.12 3.12]*d(end));verticalLimits(ax,lo,hi)
end

function plotSignal(ax,m,part,scale)
[teal,ink]=setupGraph(ax,scale);
t=sym('t');d=double(m.delays);a=double(m.areas);edges=unique(double(m.cuts));
outside=double(m.outside);bounds=double(m.bounds);bounds=bounds(isfinite(bounds));
if strcmp(m.mode,'train')
    T=double(m.T);
    d=[d(:).' d(:).'+T d(:).'+2*T];a=repmat(a(:).',1,3);
    bounds=[T 2*T 3*T];
end
pts=[0 d(:).' outside(:).' bounds(:).' edges(:).'];span=max(2,max(pts)-min(pts));
lims=[min(pts)-span*.1,max(pts)+max(1,span*.15)];
if strcmp(part,'Ordinary signal')
    xlim(ax,lims);lo=0;hi=0;
    evalSignal=matlabFunction(m.regular,'Vars',t);
    endTime=lims(2)-span*.04;
    edges=[edges(:).' endTime];
    for k=1:numel(edges)-1
        ts=linspace(edges(k),edges(k+1),502);ts=ts(2:end-1);
        vals=double(evalSignal(ts))+zeros(size(ts));
        if ~isreal(vals)||any(~isfinite(vals)),error('Use finite, real values in the graph.');end
        lo=min(lo,min(vals));hi=max(hi,max(vals));
        plot(ax,ts,vals,'LineWidth',2,'Color',teal);
        plot(ax,edges(k),vals(1),'o','MarkerSize',5,'Color',teal,'MarkerFaceColor',teal);
        if k<numel(edges)-1
            plot(ax,edges(k+1),vals(end),'o','MarkerSize',5,'Color',teal,'MarkerFaceColor','white');
            xline(ax,edges(k+1),'--','Color',[.49 .56 .64]);
        end
    end
    name='Ordinary signal   /   t >= 0';
    ylabel(ax,'f(t)');verticalLimits(ax,lo,hi)
else
    name='Impulse areas';
    if strcmp(m.mode,'sift'),name='Contributions   /   x marks excluded impulses';end
    if strcmp(m.mode,'train'),name='Impulse areas   /   first three periods';end
    xlim(ax,lims);ylabel(ax,'Signed area')
    if ~isempty(d)
        stem(ax,d(:),a(:),'filled','Color',teal,'LineWidth',1.8);
    end
    for k=1:numel(bounds),xline(ax,bounds(k),'--','Color',[.49 .56 .64]);end
    if ~isempty(outside),plot(ax,outside,zeros(size(outside)),'x','Color',[.74 .28 .15],'LineWidth',2,'MarkerSize',9);end
    verticalLimits(ax,min([0;a(:)]),max([0;a(:)]))
end
title(ax,name,'FontSize',round(12*scale),'Color',ink,'Interpreter','none')
end

function [teal,ink]=setupGraph(ax,scale)
ink=[.065 .15 .23];teal=[.015 .38 .355];
ax.Color=[1 1 1];ax.XColor=ink;ax.YColor=ink;ax.GridColor=ink;ax.GridAlpha=.13;
ax.Toolbar.Visible='off';ax.FontSize=round(11*scale);
disableDefaultInteractivity(ax);hold(ax,'on');grid(ax,'on');xlabel(ax,'Time  t','Color',ink)
yline(ax,0,'Color',[.45 .51 .57]);
end

function verticalLimits(ax,lo,hi)
pad=(hi-lo)*.16;
if pad==0,pad=1;end
ylim(ax,[lo-pad hi+pad])
end

function F = readInput(raw)
if isa(raw,'symfun'), raw=formula(raw); end
if ischar(raw) || (isstring(raw) && isscalar(raw))
    raw = regexprep(strtrim(char(raw)),'^\s*[A-Za-z]\w*(\s*\(\s*s\s*\))?\s*=\s*','');
    raw = regexprep(raw,';\s*$','');
    raw = strrep(strrep(raw,char(8722),'-'),char(960),'pi');
    raw = strrep(strrep(strrep(raw,'.*','*'),'./','/'),'.^','^');
    if isempty(raw) || ~isempty(regexp(raw,'[^a-zA-Z0-9_\s.+*/^()-]','once'))
        error('Enter one expression in s. Use ordinary parentheses and explicit products.')
    end
    % Parse symbolic mathematics only, never evaluate MATLAB commands.
    fun = regexp(raw,'([a-zA-Z]\w*)\s*\(','tokens');
    allowed = {'exp','sqrt','sin','cos','sinh','cosh','log','tan','atan','abs'};
    for k=1:numel(fun)
        if ~any(strcmp(fun{k}{1},allowed))
            error('Check the function name or insert * before the parenthesis.')
        end
    end
    try
        F = str2sym(raw);
    catch
        error('Check the parentheses, powers and multiplication signs in F(s).')
    end
else
    F = sym(raw);
end
if ~isscalar(F) || badValue(F) || has(F,sym('t'))
    error('Use a single expression in s. Reserve t for the answer.')
end
if ~has(F,sym('s')) && ~isempty(symvar(F))
    error('The expression must contain s. Enter the formula instead of a workspace name.')
end
end

function [y,steps,status,F] = compute(raw,preview)
F = readInput(raw); s = sym('s'); t = sym('t');
% Put the direct result on screen before doing the partial fractions.
y = ilaplace(F,s,t);
direct = ~hasSymType(y,'ilaplace');
if direct && ~isempty(preview), preview(y); end
status = 'Direct only';
try
    [derived,steps] = derive(F,s,t);
catch err
    if ~direct, rethrow(err); end
    steps = {'#MATLAB inverse only'; ['!' err.message]; ...
        '!Full working is available for strictly proper rational functions and sums with nonnegative delays.'};
    return
end
if ~direct
    y=derived;
    if ~isempty(preview), preview(y); end
end
% Forward-transform the worked result if it differs from the direct form.
if direct && same(y,derived)
    status='Verified';
else
    try
        ry = simplify(laplace(y,t,s)-F);
        rd = simplify(laplace(derived,t,s)-F);
        if zero(ry) && zero(rd)
            status='Verified';
        else
            status='Review';
            steps{end+1}='!MATLAB could not confirm that the worked and direct forms agree.';
        end
    catch
        status='Review';
        steps{end+1}='!The comparison of the two equivalent-looking forms was inconclusive.';
    end
end
if strcmp(status,'Verified')
    % Keep a common H(t-d) outside the whole delayed contribution.
    y = derived;
end
if any(hasSymType(y,'heaviside')) || hasSymType(derived,'heaviside')
    steps{end+1}='!At the switching instant LT2 uses H(0) = 1. MATLAB defaults to 1/2. This does not affect the transform.';
end
end

function [total,steps] = derive(F,s,t)
[delays,parts] = separateDelays(F,s);
total = sym(0); steps={};
if isempty(delays)
    steps={'#1   Zero input';'F(s)=0 \quad\Longrightarrow\quad f(t)=0'};
    return
end
multi = numel(delays)>1;
shifted = multi || ~zero(delays(1));
count=0;
if shifted
    count=1;
    steps={'#1   Separate the delay factors';['F(s) = ' tex(F)]};
    group='';
    for k=1:numel(delays)
        [G,~]=names(k,multi,shifted);
        if k>1, group = [group ' + ']; end %#ok<AGROW>
        if ~zero(delays(k)), group = [group tex(exp(-delays(k)*s)) '\,']; end %#ok<AGROW>
        group=[group G '(s)']; %#ok<AGROW>
    end
    steps{end+1}=['F(s) = ' group];
end
for k=1:numel(delays)
    [G,g]=names(k,multi,shifted);
    d=delays(k); R=simplifyFraction(parts(k));
    if zero(R), continue; end
    [N,D]=numden(R);
    try
        n=polynomialDegree(N,s); m=polynomialDegree(D,s);
    catch
        error('This factor is outside the rational transform table.')
    end
    if ~isfinite(n) || ~isfinite(m) || n>=m
        error('This expression can contain an impulse or an impulse derivative.')
    end
    count=count+1;
    prefix='';
    if multi, prefix = ['Group ' num2str(k) '    /    ']; end
    P=partfrac(R,s);
    [rows,normalized]=tableRows(P,s);
    if ~zero(simplifyFraction(sum(rows)-R)), error('Could not verify the decomposition.'); end
    pre=setup(N,D,s);
    if ~isempty(pre)
        head='Partial fractions';
    elseif numel(rows)>1 || ~isequal(R,rows(1))
        head='Rearrange for the transform table';
    else
        head='Identify the table entry';
    end
    steps{end+1}=['#' num2str(count) '   ' prefix head]; %#ok<AGROW>
    left=[G '(s) = '];
    if ~isempty(pre)
        steps{end+1}=[left tex(R) ' = ' pre{1}]; %#ok<AGROW>
        for h=2:numel(pre), steps{end+1}=pre{h}; end %#ok<AGROW>
        steps{end+1}=[left signedSum(rows)]; %#ok<AGROW>
    elseif ~isequal(R,rows(1)) || numel(rows)>1
        steps{end+1}=[left tex(R) ' = ' signedSum(rows)]; %#ok<AGROW>
    else
        steps{end+1}=[left tex(R)]; %#ok<AGROW>
    end
    count=count+1;
    steps{end+1}=['#' num2str(count) '   Invert each term']; %#ok<AGROW>
    base=sym(0);
    for j=1:numel(rows)
        v=ilaplace(rows(j),s,t);
        if hasSymType(v,'ilaplace'),error('One table entry could not be inverted.'); end
        lhs = tex(rows(j));
        if ~isempty(normalized{j})
            lhs=[lhs ' = ' normalized{j}]; %#ok<AGROW>
        end
        steps{end+1}=[lhs ' \quad\longleftrightarrow\quad ' tex(v)]; %#ok<AGROW>
        base=base+v;
    end
    steps{end+1}=[g '(t) = ' tex(base)]; %#ok<AGROW>
    if zero(d)
        term=base;
    else
        count=count+1;
        steps{end+1}=['#' num2str(count) '   Second shift theorem']; %#ok<AGROW>
        arg=tex(t-d);
        tag='f(t)';
        if multi, tag=['f_{' num2str(k) '}(t)']; end
        H=['H\left(' arg '\right)'];
        steps{end+1}=[tag ' = ' H '\,' g '\left(' arg '\right)' ...
            '\qquad d = ' tex(d)]; %#ok<AGROW>
        % Insert t-d as text first. MATLAB can otherwise cancel phases.
        marker=sym('LTshiftarg');
        rawTime=tex(subs(base,t,marker));
        rawTime=strrep(rawTime,['\left(' tex(marker) '\right)'],['\left(' arg '\right)']);
        rawTime=strrep(rawTime,tex(marker),['\left(' arg '\right)']);
        steps{end+1}=[tag ' = ' H '\left[' rawTime '\right]']; %#ok<AGROW>
        term=heaviside(t-d)*subs(base,t,t-d);
        if ~multi && ~strcmp(rawTime,tex(subs(base,t,t-d)))
            steps{end+1}=[tag ' = ' tex(term)]; %#ok<AGROW>
        end
    end
    total=total+term;
end
if multi
    steps{end+1}=['#' num2str(count+1) '   Add the contributions'];
    steps{end+1}=['f(t) = ' tex(total)];
end
end

function [G,g] = names(k,multi,shifted)
if multi
    G=['G_{' num2str(k) '}']; g=['g_{' num2str(k) '}'];
elseif shifted
    G='G'; g='g';
else
    G='F'; g='f';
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
z=strrep(z,'\mathrm{e}','e');
z=strrep(z,'\mathrm{i}','i');
end

function tf = same(x,y)
tf=isequal(x,y) || zero(simplify(x-y));
end

function [delays,parts] = separateDelays(F,s)
% Distribute sums, remove exponential factors, then regroup like delays.
terms = summands(expand(F,'ArithmeticOnly',true));
delays = sym([]); parts = sym([]);
for j = 1:numel(terms)
    z = terms{j};
    if zero(z), continue; end
    E = findSymType(z,'exp');
    plain = z;
    for h = 1:numel(E)
        if has(E(h),s), plain = subs(plain,E(h),1); end
    end
    if isequal(plain,z)
        d = sym(0);
    else
        if zero(plain), error('A delay must be a multiplicative factor.'); end
        % The negative logarithmic derivative of exp(-d*s) equals d.
        ratio = simplify(z/plain);
        d = simplify(-diff(ratio,s)/ratio);
        if has(d,s) || ~isAlways(d >= 0,'Unknown','false')
            error(['Expected exp(-d*s) with nonnegative d. For a symbolic ' ...
                   'delay, declare it positive before defining F.'])
        end
    end
    R = simplify(z*exp(d*s));
    if ~zero(simplify(exp(-d*s)*R-z))
        error('Unable to verify this delay factor.')
    end
    idx = 1;
    while idx <= numel(delays) && ~zero(delays(idx)-d), idx = idx+1; end
    if idx > numel(delays)
        delays(idx) = d; parts(idx) = R;
    else
        parts(idx) = parts(idx)+R;
    end
end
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

function [y,steps,info]=solveImpulse(mode,expression,varargin)
mode=validatestring(mode,{'forward','inverse','sift','train'});
piecePreview={};
info=struct('mode',mode,'verified',false,'delays',sym([]),'areas',sym([]),...
    'regular',sym(0),'cuts',sym(0),'T',[],'bounds',[],'outside',sym([]));
if strcmp(mode,'inverse')
    if ~isempty(varargin), error('Inverse needs only F(s).');end
    F=parseExpression(expression,'s');
    [y,steps,info]=invert(F,info);
    original=F;
else
    if strcmp(mode,'forward')
        [f,piecePreview]=ltTimeInput(expression,'f');
    else
        f=parseExpression(expression,'t');
    end
    [y,steps,info]=transform(f,info,varargin{:});
    original=f;
end
info.input=original;
% The first expression in each mode already contains the parsed problem.
info.preview=[{'#What MATLAB read',steps{2}} piecePreview];
if strcmp(mode,'sift')
    rules=struct('ask','ask if encountered','full','full weight',...
        'half','half weight','exclude','excluded');
    info.preview{end+1}=['!Endpoint rule   /   ' rules.(info.policy)];
elseif strcmp(mode,'train')
    info.preview{end+1}=['T=' tex(info.T) ',\qquad f(t+T)=f(t),\quad t\geq 0'];
end
info.answer=y;
if ~info.verified
    steps{end+1}='!No independent symbolic confirmation. Check the displayed working and any endpoint convention.';
end
end

function [y,L,m]=transform(f,m,varargin)
t=sym('t');s=sym('s');
sift=strcmp(m.mode,'sift'); train=strcmp(m.mode,'train');
policy='ask';a=sym(0);b=sym(inf);
if sift
    if ~ismember(numel(varargin),[2 3]),error('Enter lower and upper bounds. Use -Inf or Inf for unbounded intervals.');end
    a=parseExpression(varargin{1},'bound'); b=parseExpression(varargin{2},'bound');
    if ~certain(a<b),error('Use real limits with lower < upper.');end
    if numel(varargin)==3, policy=validatestring(varargin{3},{'ask','full','half','exclude'});end
    m.bounds=[a b];m.policy=policy;
    L={'#1   Locate each impulse before substituting', ...
       ['I=\int_{' tex(a) '}^{' tex(b) '}\left(' tex(f) '\right)\,dt'],...
       '\delta(c(t-d))=\frac{\delta(t-d)}{|c|},\qquad c\ne0',...
       '!For each interior impulse the multiplier must be continuous at its location.'};
elseif train
    if numel(varargin)~=1,error('Enter the period T of the impulse train.');end
    b=parseExpression(varargin{1},'period');
    if ~certain(b>0),error('Enter a positive period T.');end
    m.T=b;
    L={'#1   Transform one block of impulses',['0\leq t<' tex(b) ',\qquad f_0(t)=' tex(f)]};
else
    if ~isempty(varargin),error('Forward needs only f(t).');end
    L={'#1   Match each term',['f(t)=' tex(f)], ...
       '\delta(t-d)\ \longleftrightarrow\ e^{-ds},\qquad H(t-d)\ \longleftrightarrow\ \frac{e^{-ds}}{s},\quad d\geq 0',...
       '!The unilateral transform starts at 0 minus, so an impulse at zero contributes its full area.'};
end
terms=summands(expand(f,'ArithmeticOnly',true));
y=sym(0); boundary=false;
for k=1:numel(terms)
    z=terms{k};
    if zero(z),continue;end
    D=findSymType(z,'dirac'); H=findSymType(z,'heaviside');
    if numel(D)+numel(H)>1,error('Use a sum of individual impulses and steps. Avoid products of distributions.');end
    if ~isempty(D)
        [d,c,q]=factorAt(z,D(1),t);
        if train && ~certain(d>=0 & d<b)
            error('Use one block only. All impulse times must satisfy 0 <= d < T.')
        end
        scale=sym(1);
        if certain(d<a) || certain(d>b)
            scale=sym(0); where='outside';
        elseif sift && (zero(d-a) || zero(d-b))
            boundary=true; where=['endpoint, ' policy];
            switch policy
                case 'full',scale=sym(1);
                case 'half',scale=sym(1)/2;
                case 'exclude',scale=sym(0);
                otherwise,error('An impulse lies on a bound. Select the endpoint rule specified in the problem.')
            end
        elseif ~certain(d>=a & d<=b)
            error('Could not order the impulse and limits. Use explicit times or positive symbolic delays.')
        else
            where='inside';
        end
        if ~zero(c-1)
            L{end+1}=['\delta\left(' tex(c*(t-d)) '\right)=\frac{1}{' tex(abs(c)) '}\delta\left(' tex(t-d) '\right)']; %#ok<AGROW>
        end
        if zero(scale)
            m.outside(end+1)=d;
            L{end+1}=[tex(z) '\quad\longrightarrow\quad d=' tex(d) '\quad\mathrm{' where '}\quad\Longrightarrow\quad 0']; %#ok<AGROW>
            continue
        end
        weight=simplify(subs(q,t,d)/abs(c));
        if badValue(weight),error('The multiplier must be finite and continuous at the impulse.');end
        if has(q,t)
            L{end+1}=['d=' tex(d) ',\qquad \left.' tex(q/abs(c)) '\right|_{t=' tex(d) '}=' tex(weight)]; %#ok<AGROW>
        end
        if sift
            v=scale*weight;
            L{end+1}=[tex(z) '\quad\longrightarrow\quad d=' tex(d) '\quad\mathrm{' where '}\quad\Longrightarrow\quad ' tex(v)]; %#ok<AGROW>
        else
            v=weight*exp(-d*s);
            L{end+1}=['\mathcal{L}\{' tex(z) '\}=' tex(v)]; %#ok<AGROW>
        end
        m=addArea(m,d,scale*weight);
    elseif train || sift
        error('Each term needs a delta with a linear argument, such as (t+1)*delta(t-4).')
    else
        if isempty(H)
            d=sym(0); local=z;
        else
            [d,c,q]=factorAt(z,H(1),t);
            if ~certain(c>0),error('Use right-facing steps such as H(t-2).');end
            if certain(d<0),d=sym(0);end
            if ~certain(d>=0),error('Specify an explicit switch time or a positive symbolic delay.');end
            local=simplify(subs(q,t,t+d));
            if has(q,t)
                L{end+1}=['\mathcal L\{' tex(z) '\}=' tex(exp(-d*s)) '\,\mathcal L\{' tex(local) '\}']; %#ok<AGROW>
            end
        end
        v=exp(-d*s)*laplace(local,t,s);
        if hasSymType(v,'laplace') || has(v,t) || badValue(v),error('Use ordinary terms with a known transform.');end
        m.cuts(end+1)=d;
        m.regular=m.regular+z;
        L{end+1}=['\mathcal{L}\{' tex(z) '\}=' tex(v)]; %#ok<AGROW>
    end
    y=y+v;
end
if train
    P=y;
    L{end+1}=['P(s)=' tex(P)];
    L{end+1}='#2   Repeat the block every T units';
    L{end+1}=['T=' tex(b) ',\qquad F(s)=P(s)\sum_{n=0}^{\infty}e^{-nTs}=\frac{P(s)}{1-e^{-Ts}},\quad\mathrm{Re}(s)>0'];
    y=P/(1-exp(-b*s));
    L{end+1}=['F(s)=' tex(y)];
elseif sift
    L{end+1}='#2   Add only the included contributions';
    L{end+1}=['I=' tex(y)];
else
    L{end+1}='#2   Add the transforms';
    L{end+1}=['F(s)=' tex(y)];
end
try
    if sift
        if ~boundary || strcmp(policy,'half')
            m.verified=zero(simplify(int(f,t,a,b)-y));
            if m.verified,L{end+1}='!Checked by integrating the original expression symbolically.';end
        end
    else
        recovered=y;
        if train,recovered=y*(1-exp(-b*s));end
        m.verified=zero(simplify(laplace(f,t,s)-recovered));
        if m.verified,L{end+1}='!Checked against the direct Laplace transform of the entered expression.';end
    end
catch
    m.verified=false;
end
end

function [d,c,q]=factorAt(z,atom,t)
args=children(atom);
if numel(args)~=1,error('Impulse derivatives are outside LT3.');end
arg=args{1};c=diff(arg,t);
if has(c,t) || ~certain(c>0 | c<0)
    error('Use a real linear argument with nonzero slope, such as 2*t-3.')
end
d=simplify(-subs(arg,t,0)/c);
q=subs(z,atom,1);
if ~zero(simplify(z-atom*q))
    error('Use one impulse or step factor per term. Powers of a delta are undefined.')
end
end

function m=addArea(m,d,w)
for k=1:numel(m.delays)
    if zero(d-m.delays(k)),m.areas(k)=m.areas(k)+w;return;end
end
m.delays(end+1)=d;m.areas(end+1)=w;
end

function [y,L,m]=invert(F,m)
s=sym('s'); t=sym('t');
[delays,groups]=separateDelays(F,s);
y=sym(0);
L={'#1   Separate delays and divide equal-degree polynomials',...
   ['F(s)=' tex(F)], 'e^{-ds}\ \longleftrightarrow\ \delta(t-d),\qquad \frac{e^{-ds}}{s}\ \longleftrightarrow\ H(t-d)'};
for k=1:numel(delays)
    d=delays(k);R=simplifyFraction(groups(k));
    if zero(R),continue;end
    [N,D]=numden(R);
    try
        nd=polynomialDegree(N,s);dd=polynomialDegree(D,s);
    catch
        error('After removing each delay, use a rational function of s.')
    end
    if ~isfinite(nd) || ~isfinite(dd) || nd>dd
        error('Use proper rational terms. Higher numerator degrees produce derivatives of impulses.')
    end
    A=sym(0);
    if dd==0
        A=R;
    elseif nd==dd
        A=simplify(diff(N,s,nd)/diff(D,s,dd));
    end
    B=simplifyFraction(R-A);P=partfrac(B,s);
    if ~zero(simplifyFraction(R-A-P)),error('Partial fractions failed their recombination check.');end
    L{end+1}=['#Delay d = ' char(d) '    /    Split off the constant part']; %#ok<AGROW>
    L{end+1}=['R(s)=' tex(R) ',\qquad A=\lim_{s\to\infty}R(s)=' tex(A)]; %#ok<AGROW>
    if ~zero(A) && ~zero(B)
        L{end+1}=['R(s)=' tex(A) '+\left(' tex(B) '\right)']; %#ok<AGROW>
    end
    if ~zero(A)
        L{end+1}=[tex(A*exp(-d*s)) '\quad\longleftrightarrow\quad ' tex(A*dirac(t-d))]; %#ok<AGROW>
        y=y+A*dirac(t-d);
        m=addArea(m,d,A);
    end
    if zero(B),continue;end
    if ~isequal(P,B),L{end+1}=['R(s)-A=' tex(B) '=' tex(P)];end %#ok<AGROW>
    terms=summands(P);g=sym(0);
    for j=1:numel(terms)
        z=terms{j};v=ilaplace(z,s,t);
        if hasSymType(v,'ilaplace') || hasSymType(v,'dirac') || has(v,s)
            error('The proper remainder has no supported table inverse.')
        end
        L{end+1}=[tex(z) '\quad\longleftrightarrow\quad ' tex(v*heaviside(t))]; %#ok<AGROW>
        g=g+v;
    end
    h=heaviside(t-d)*subs(g,t,t-d);
    if ~zero(d)
        L{end+1}=[tex(exp(-d*s)*B) '\quad\longleftrightarrow\quad ' tex(h)]; %#ok<AGROW>
    end
    m.regular=m.regular+h;m.cuts(end+1)=d;
    y=y+h;
end
L{end+1}='#2   Add the impulse and ordinary parts';
L{end+1}=['f(t)=' tex(y)];
if ~zero(m.regular),L{end+1}='!H(t) marks the causal part. At a jump the course uses H(0) = 1. MATLAB defaults to 1/2.';end
try
    m.verified=zero(simplify(laplace(y,t,s)-F));
    if m.verified,L{end+1}='!The forward transform of this result reproduces the original F(s).';end
catch
    m.verified=false;
end
end

function yes=certain(q)
if islogical(q),yes=q;else,yes=isAlways(q,'Unknown','false');end
end

function yes=badValue(x)
yes=~isempty(regexp(char(x),'\<(Inf|NaN|undefined)\>','once'));
end

function v=parseExpression(x,variable)
if isa(x,'symfun'),x=formula(x);end
if ischar(x) || (isstring(x) && isscalar(x))
    txt=strtrim(char(x));
    txt=strrep(strrep(strrep(txt,char(8722),'-'),char(960),'pi'),char(948),'delta');
    txt=strrep(strrep(strrep(txt,'.*','*'),'./','/'),'.^','^');
    txt=regexprep(txt,'\<(delta|Dirac)\s*\(','dirac(');
    txt=regexprep(txt,'\<(H|u)\s*\(','heaviside(');
    txt=regexprep(txt,'\<inf\>','Inf','ignorecase');
    if strcmp(variable,'t'),txt=regexprep(txt,'\<x\>','t');end
    if isempty(txt) || ~isempty(regexp(txt,'[^a-zA-Z0-9_\s.+*/^()-]','once'))
        error('Enter one expression only. Use * for products and parentheses for grouping.')
    end
    names=regexp(txt,'([a-zA-Z]\w*)\s*\(','tokens');
    allowed={'cos','sin','tan','sinh','cosh','exp','sqrt','log','abs','atan'};
    if strcmp(variable,'t'),allowed=[allowed {'dirac','heaviside'}];end
    for k=1:numel(names)
        if ~ismember(names{k}{1},allowed),error('Check function names. Write products explicitly, such as 2*delta(t-1).');end
    end
    try
        v=str2sym(txt);
    catch
        error('Check parentheses and multiplication signs. Use exp(-d*s) for a delay.')
    end
elseif isnumeric(x) || isa(x,'sym')
    v=sym(x);
    if strcmp(variable,'t') && has(v,sym('x')),v=subs(v,sym('x'),sym('t'));end
else
    error('Use text, numbers or a symbolic expression.')
end
if ~isscalar(v) || (~strcmp(variable,'s') && has(v,sym('s'))) || (~strcmp(variable,'t') && has(v,sym('t')))
    error('Use t for time and s in the Laplace domain. Enter a scalar value in each limit field.')
end
if badValue(v) && ~(strcmp(variable,'bound') && ismember(char(v),{'Inf','-Inf'}))
    error('Enter a finite expression. Infinite bounds are allowed for sifting only.')
end
end

function [F,steps,info]=solvePeriodic(period,pieces,candidate)
t=sym('t'); s=sym('s'); u=sym('u');
T=readExpr(period,'Period','');
if ~positive(T),error('Use a positive period, for example 3, T or 2*pi/w.');end
shown={};
if ltHasBounds(pieces)
    [pieces,shown]=ltPieceRows(pieces,T,'f',@(v)readExpr(v,'Bound',''),@(v)readExpr(v,'Formula','t'));
elseif ischar(pieces) || (isstring(pieces) && isscalar(pieces))
    lines=regexp(char(pieces),'[\r\n;]+','split');pieces=cell(0,2);
    for j=1:numel(lines)
        if isempty(strtrim(lines{j})),continue;end
        pair=strsplit(lines{j},',','CollapseDelimiters',false);
        if numel(pair)~=2,error('Line %d needs a start time, a comma and one formula.',j);end
        pieces(end+1,:)=pair; %#ok<AGROW>
    end
end
if ~ismatrix(pieces) || isempty(pieces) || size(pieces,2)~=2
    error('Use two columns, one start time and one formula for each row.')
end
n=size(pieces,1);
d=sym(zeros(1,n+1));d(end)=T;
f=sym(zeros(1,n));
for k=1:n
    if iscell(pieces), a=pieces{k,1};b=pieces{k,2};
    else, a=pieces(k,1);b=pieces(k,2);end
    d(k)=readExpr(a,sprintf('Start %d',k),'');
    f(k)=readExpr(b,sprintf('Formula %d',k),'t');
end
if ~zero(d(1)),error('The first row must start at 0. Add a zero piece if necessary.');end
for k=1:n
    if ~positive(simplify(d(k+1)-d(k)))
        error('Check row %d. Starts must increase and stay below T. Use numeric times if their order depends on parameters.',k)
    end
end
hasCandidate=~isempty(candidate) && ~(isstring(candidate)&&isscalar(candidate)&&strlength(candidate)==0);
if hasCandidate
    candidate=readExpr(candidate,'My F(s)','s');
    names=arrayfun(@char,symvar(candidate),'UniformOutput',false);
    known=arrayfun(@char,symvar([f d s]),'UniformOutput',false);
    extra=setdiff(names,known);
    if ~isempty(extra),error('My F(s) contains an extra variable, %s. Use the same names as in the input.',extra{1});end
end

% Integration. Express each contribution separately before cancellation.
periodText=['T=' tex(T)];
if strcmp(tex(T),'T'),periodText='T>0';end
aSteps={'#1   Integrate each piece of the first cycle',...
    [periodText ',\qquad P(s)=\int_0^{' tex(T) '} f(t)e^{-st}\,dt']};
contrib=sym(zeros(1,n));
for k=1:n
    a=d(k); b=d(k+1); h=f(k); idx=num2str(k);
    lhs=['I_{' idx '}'];
    line=[lhs '=\int_{' tex(a) '}^{' tex(b) '}\left(' tex(h) '\right)e^{-st}\,dt'];
    if zero(h)
        aSteps{end+1}=[line '=0']; %#ok<AGROW>
        continue
    end
    aSteps{end+1}=line; %#ok<AGROW>
    dh=diff(h,t);
    if ~zero(dh) && zero(diff(dh,t))
        aSteps{end+1}=['u=' tex(h) ',\quad du=' tex(dh) '\,dt,\quad dv=e^{-st}\,dt,\quad v=-\frac{e^{-st}}{s}']; %#ok<AGROW>
        aSteps{end+1}=[lhs '=\left[' tex(-h*exp(-s*t)/s) '\right]_{' tex(a) '}^{' tex(b) ...
            '}+\int_{' tex(a) '}^{' tex(b) '}\left(' tex(dh/s) '\right)e^{-st}\,dt']; %#ok<AGROW>
    end
    anti=int(h*exp(-s*t),t);
    if hasSymType(anti,'int') || hasSymType(anti,'piecewise') || ~zero(simplify(diff(anti,t)-h*exp(-s*t)))
        error('No verified elementary antiderivative in row %d. Try polynomial, exponential or sine/cosine pieces.',k)
    end
    upper=simplify(subs(anti,t,b));lower=simplify(subs(anti,t,a));
    contrib(k)=simplify(upper-lower);
    aSteps{end+1}=[lhs '=\left[' tex(anti) '\right]_{' tex(a) '}^{' tex(b) '}']; %#ok<AGROW>
    aSteps{end+1}=[lhs '=\left(' tex(upper) '\right)-\left(' tex(lower) '\right)=' tex(contrib(k))]; %#ok<AGROW>
end
P=simplify(sum(contrib));
aSteps{end+1}='#2   Add the pieces once';
aSteps{end+1}=['P(s)=' signedSum(contrib)];
if n>1,aSteps{end+1}=['P(s)=' tex(P)];end
den=1-exp(-T*s); F=simplify(P/den,'Steps',12);

% Window the first cycle, then use changes of FORMULA (not jump heights).
bSteps={'#1   Keep one copy and switch it off at T',...
    '!H is the unit step. A window turns one formula on at its start and off at its end.'};
window=sym(0); terms={};
for k=1:n
    if zero(f(k)),continue;end
    window=window+f(k)*(heaviside(t-d(k))-heaviside(t-d(k+1)));
    terms{end+1}=['\left(' tex(f(k)) '\right)\left[H(' tex(t-d(k)) ')-H(' tex(t-d(k+1)) ')\right]']; %#ok<AGROW>
end
if isempty(terms),terms={'0'};end
bSteps{end+1}=['f_1(t)=' strjoin(terms,'+')];
bSteps{end+1}='#2   Combine changes at each switch';
bSteps{end+1}='!Use the new formula minus the old one at each start. The formula after the period is zero for this one copy.';
delta=simplify([f sym(0)]-[sym(0) f]);
terms={};
for k=1:n+1
    if zero(delta(k)),continue;end
    terms{end+1}=['\left(' tex(delta(k)) '\right)H(' tex(t-d(k)) ')']; %#ok<AGROW>
end
if isempty(terms),terms={'0'};end
bSteps{end+1}=['f_1(t)=' strjoin(terms,'+')];
bSteps{end+1}='#3   Translate before applying the table';
bSteps{end+1}='u=t-a,\qquad \mathcal{L}\{q(t)H(t-a)\}=e^{-as}\mathcal{L}_u\{q(u+a)\}';
parts=sym(zeros(1,n+1));
canShift=true;
for k=1:n+1
    if zero(delta(k)),continue;end
    local=simplify(subs(delta(k),t,u+d(k)));
    tag=['Q_{' num2str(k) '}(s)'];
    step=['\mathcal{L}\{\left(' tex(delta(k)) '\right)H(' tex(t-d(k)) ')\}'];
    prefix='';
    if k>1, prefix=[tex(exp(-s*d(k))) '\,']; end
    bSteps{end+1}=[tag '=' step '=' prefix '\mathcal{L}_u\{' tex(local) '\}']; %#ok<AGROW>
    base=laplace(local,u,s);
    if hasSymType(base,'laplace') || has(base,u)
        canShift=false;
        bSteps{end+1}='!This translated formula has no available table transform. Use the Integrate tab instead.'; %#ok<AGROW>
        break
    end
    parts(k)=exp(-s*d(k))*base;
    bSteps{end+1}=[tag '=' tex(parts(k))]; %#ok<AGROW>
end
Pstep=[]; verified=false;
if canShift
    Pstep=simplify(sum(parts));
    bSteps{end+1}=['P(s)=' signedSum(parts)];
    bSteps{end+1}=['P(s)=' tex(Pstep)];
    verified=zero(simplify(P-Pstep,'Steps',12));
end
common={'#Repeat the entire first cycle',...
    '\mathrm{Re}(s)>0,\qquad F(s)=P(s)(1+e^{-sT}+e^{-2sT}+\cdots)',...
    ['F(s)=\frac{P(s)}{1-e^{-sT}}=\frac{' tex(P) '}{1-' tex(exp(-T*s)) '}'],...
    ['F(s)=' tex(F)],'#Checks'};
if verified
    common{end+1}='!The integral and unit-step methods give the same one-cycle transform.';
else
    common{end+1}='!MATLAB could not confirm agreement of the two methods. Review the integral and its limits.';
end
match=[];
if hasCandidate
    discrepancy=simplify(candidate-F,'Steps',25);
    common{end+1}=['F_{\mathrm{yours}}(s)-F(s)=' tex(discrepancy)];
    if zero(discrepancy)
        match=true;
        common{end+1}='!Your expression agrees with the repeated transform.';
    elseif ~isAlways(discrepancy==0,'Unknown','true')
        match=false;
        common{end+1}='!The expressions differ. Compare the period, signs and integration limits.';
    else
        common{end+1}='!MATLAB could not decide whether these expressions agree.';
    end
end
steps=[aSteps bSteps common];
info=struct('T',T,'P',P,'F',F,'window',window,'edges',d,'inputs',f,...
    'Pstep',Pstep,'verified',verified,'match',match,'hasCandidate',hasCandidate);
read={'#What MATLAB read',[periodText ',\qquad f(t+T)=f(t),\quad t\geq 0']};
if isempty(shown)
    for k=1:n
        read{end+1}=['f(t)=' tex(f(k)) ',\qquad ' tex(d(k)) '\leq t < ' tex(d(k+1))]; %#ok<AGROW>
    end
else
    read=[read shown];
end
if hasCandidate
    read=[read {'#Your entry for comparison',['F(s)=' tex(candidate)]}];
end
info.preview=read;
info.integralSteps=[aSteps common];info.shiftSteps=[bSteps common];
end

function x=readExpr(raw,tag,allowed)
if isa(raw,'sym')
    if ~isscalar(raw),error('%s needs a single expression.',tag);end
    str=char(raw);
elseif isnumeric(raw) && isscalar(raw) && isreal(raw) && isfinite(raw)
    x=sym(raw,'r');return
elseif ischar(raw) || (isstring(raw)&&isscalar(raw))
    str=strtrim(char(raw));
else
    error('%s needs a finite number or a single expression.',tag)
end
if isempty(str)||~isempty(regexp(str,'[^a-zA-Z0-9 +\-\^*/().]','once'))
    error('%s needs a formula such as 0, T/2, 2*t or sin(w*t).',tag)
end
tokens=regexp(str,'[A-Za-z]+','match');
for k=1:numel(tokens)
    name=tokens{k};
    if any(strcmp(name,{'pi','sin','cos','exp','sinh','cosh','tanh','omega'})),continue;end
    if numel(name)~=1 || any(strcmp(name,{'i','j','e','u'})) || ...
            (any(strcmp(name,{'t','s'})) && ~strcmp(name,allowed))
        error('%s contains an unexpected name, %s. Use * for products and exp for exponentials.',tag,name)
    end
end
fn=regexp(str,'([A-Za-z]+)\s*\(','tokens');
for k=1:numel(fn)
    if ~any(strcmp(fn{k}{1},{'sin','cos','exp','sinh','cosh','tanh'}))
        error('%s needs * before a parenthesis, for example 2*(t-1).',tag)
    end
end
try
    x=str2sym(str);
catch
    error('Cannot parse %s. Use * for products, exp(-t) for exponentials and pi for the constant.',tag)
end
if ~isscalar(x) || ~isempty(regexp(char(x),'\<(Inf|NaN|undefined|infinity|zoo|i)\>','once'))
    error('%s must be a finite real expression.',tag)
end
if strcmp(allowed,'t')
    [~,bottom]=numden(x);
    if has(bottom,sym('t')) || contains(char(x),'tanh(')
        error('%s needs an ordinary polynomial, sine, cosine or exponential piece without poles.',tag)
    end
end
end

function ok=positive(q)
% Prove order for positive time parameters without changing assumptions.
if isempty(symvar(q))
    z=double(q);ok=isreal(z)&&isfinite(z)&&z>0;return
end
try
    [top,bot]=numden(q);
    a=double(coeffs(expand(top),symvar(q)));
    b=double(coeffs(expand(bot),symvar(q)));
    ok=~isempty(a)&&~isempty(b)&&isreal(a)&&isreal(b)&& ...
        ((all(a>0)&&all(b>0)) || (all(a<0)&&all(b<0)));
catch
    ok=isAlways(q>0,'Unknown','false');
end
end

% Convert explicit intervals to the original start, formula representation.
% Strict/open endpoints are retained for the preview. Integrals and jumps
% use one-sided limits, so isolated point values never become impulses.
function hint=ltPieceHint()
hint='Enter one piece per line, e.g. t+2 | 0 | 1 or t+2, 0 <= t < 1. Try 1-abs(t), abs(t) <= 1. Only t >= 0. Gaps are zero.';
end

function yes=ltHasBounds(raw)
yes=(ischar(raw) || (isstring(raw) && isscalar(raw))) && ...
    any(ismember(char(raw),['|<>' char(8804) char(8805)]),'all');
end

function [f,shown]=ltTimeInput(raw,tag)
if ~ltHasBounds(raw)
    f=parseExpression(raw,'t');shown={};return
end
[~,shown,f]=ltPieceRows(raw,[],tag,@(v)parseExpression(v,'bound'),@(v)parseExpression(v,'t'));
end

function [rows,shown,signal]=ltPieceRows(raw,T,tag,bound,expr)
lines=regexp(char(raw),'[\r\n;]+','split');
pieces=cell(0,5);zeroTime=sym(0);forever=sym(inf);
for k=1:numel(lines)
    line=strtrim(lines{k});if isempty(line),continue;end
    try
        line=strrep(strrep(strrep(line,char(8804),'<='),char(8805),'>='),char(8722),'-');
        % abs(t) equals t everywhere on the unilateral domain.
        line=regexprep(line,'\<abs\s*\(\s*t\s*\)','(t)');
        if contains(line,'|')
            parts=strtrim(strsplit(line,'|','CollapseDelimiters',false));
            if numel(parts)~=3,error('Use formula | lower | upper.');end
            lo=ltEdge(parts{2},bound);hi=ltEdge(parts{3},bound);lc=true;rc=false;
        else
            parts=strtrim(strsplit(line,',','CollapseDelimiters',false));
            if numel(parts)~=2,error('Use formula, 0 <= t < 1.');end
            [lo,hi,lc,rc]=ltInterval(parts{2},bound);
        end
        body=expr(parts{1});
        if hasSymType(body,'dirac') || hasSymType(body,'heaviside')
            error('Use smooth pieces. Put steps and impulses in the ordinary formula or event format.')
        end
        if ltOrder(lo,hi)>=0,error('The lower bound must be below the upper bound.');end
        if ltOrder(hi,zeroTime)<=0,continue;end
        if ltOrder(lo,zeroTime)<0,lo=zeroTime;lc=true;end
        if ~isempty(T)
            if isequal(hi,forever),hi=T;end
            if ltOrder(hi,T)>0 || ltOrder(lo,T)>=0,error('Enter one cycle with endpoints in [0,T].');end
            if same(hi,T),rc=false;end
        end
        if isequal(hi,forever),rc=false;end
        ix=size(pieces,1)+1;
        while ix>1 && ltOrder(lo,pieces{ix-1,1})<0,ix=ix-1;end
        pieces=[pieces(1:ix-1,:);{lo hi body lc rc};pieces(ix:end,:)];
    catch err
        error('Line %d. %s',k,err.message)
    end
end
rows=cell(0,2);edge=zeroTime;signal=sym(0);t=sym('t');
shown={'!Only t >= 0 is used. Gaps are zero. Endpoint values do not change integrals or jump areas.'};
if ~isempty(T),shown{1}='!Only one cycle [0,T) is used. Gaps are zero. Endpoint values do not change integrals.';end
for k=1:size(pieces,1)
    lo=pieces{k,1};hi=pieces{k,2};body=pieces{k,3};
    cmp=ltOrder(edge,lo);
    if cmp>0 || (cmp==0 && k>1 && pieces{k-1,5} && pieces{k,4})
        error('Overlapping intervals. Use < on one side of a shared boundary.')
    end
    if cmp<0,rows(end+1,:)={edge zeroTime};end %#ok<AGROW>
    rows(end+1,:)={lo body};edge=hi; %#ok<AGROW>
    ls='<';rs='<';
    if pieces{k,4},ls='\leq ';end
    if pieces{k,5},rs='\leq ';end
    if isequal(hi,forever)
        limits=[tex(lo) ls 't'];
    else
        limits=[tex(lo) ls 't' rs tex(hi)];
    end
    shown{end+1}=[tag '(t)=' tex(body) ',\qquad ' limits]; %#ok<AGROW>
    if nargout>2
        window=sym(1);
        if ~zero(lo),window=heaviside(t-lo);end
        if ~isequal(hi,forever),window=window-heaviside(t-hi);end
        signal=signal+body*window;
    end
end
if isempty(rows),shown{end+1}=[tag '(t)=0,\qquad t\geq 0'];end
if isempty(T),T=forever;end
if ltOrder(edge,T)<0,rows(end+1,:)={edge zeroTime};end
end

function [lo,hi,lc,rc]=ltInterval(condition,bound)
raw=regexprep(condition,'\s+','');
ops=regexp(raw,'<=|>=|<|>','match');
terms=regexp(raw,'<=|>=|<|>','split');
idx=find(strcmp(terms,'t') | strcmp(terms,'(t)'));
if numel(idx)~=1 || isempty(ops) || numel(ops)>2 || (numel(ops)==2 && idx~=2)
    error('Use 0 <= t < 1, t >= 2 or abs(t) <= 1.')
end
if all(startsWith(ops,'>'))
    terms=fliplr(terms);ops=fliplr(ops);idx=numel(terms)+1-idx;
elseif ~all(startsWith(ops,'<'))
    error('Use a consistent direction, e.g. 0 <= t < 1.')
end
lo=sym(-inf);hi=sym(inf);lc=false;rc=false;
if idx>1,lo=ltEdge(terms{1},bound);lc=contains(ops{1},'=');end
if idx<numel(terms),hi=ltEdge(terms{end},bound);rc=contains(ops{end},'=');end
end

function b=ltEdge(txt,bound)
if any(strcmpi(txt,{'inf','+inf'})),b=sym(inf);
elseif strcmpi(txt,'-inf'),b=sym(-inf);
else,b=bound(txt);
end
end

function cmp=ltOrder(a,b)
if isequal(a,b),cmp=0;
elseif isequal(a,sym(-inf)) || isequal(b,sym(inf)),cmp=-1;
elseif isequal(b,sym(-inf)) || isequal(a,sym(inf)),cmp=1;
else
    delta=simplify(a-b);
    if zero(delta),cmp=0;
    elseif positive(delta),cmp=1;
    elseif positive(-delta),cmp=-1;
    else,error('Use bounds with a definite order. Try numeric times.');
    end
end
end

% LT7   Causal convolutions. Each delay pair has its own integration bounds.
function f=cvForm(key)
f.lecture='LT7';
f.heights=[60 60 60];
if strcmp(key,'product')
    f.labels={'F(s) or full product','G(s)   /   blank to split','My inverse in t   /   optional'};
    f.demo={'1/(s+4)','2/(s+1)',''};
    f.hint='Enter separate factors, or put the whole transform in the first box and clear the second.';
    f.note='Use strictly proper rational factors with real numeric coefficients and no delays. Automatic splitting uses rational factors of the denominator.';
else
    f.labels={'f(t) or input u(t)','g(t) or impulse response h(t)','My convolution in t   /   optional'};
    f.demo={'exp(-2*t)','3*t',''};
    f.hint='Enter causal signals for t >= 0. For a system at rest, enter the input and the impulse response. A unit step is 1.';
    f.note='Numeric constants and ordinary signals only. A pulse can be H(t-1)-H(t-3).';
end
if strcmp(key,'product'),f.note=[f.note ' Time answers accept intervals.'];end
f.note=[f.note ' ' ltPieceHint()];
end

function [a,steps,r]=cvSolve(key,first,second,own)
if nargin<2,error('Enter the first signal or transform.');end
if nargin<3,second=[];end
if nargin<4,own=[];end
t=sym('t');s=sym('s');
prodMode=strcmp(key,'product');
preview={'#What MATLAB read'};readF={};
steps={};
if prodMode
    F=cvInput(first,'s','First transform');
    if cvEmpty(second)
        preview{end+1}=['P(s)=' tex(F)];
        [F,G]=cvSplit(F,s);
        preview{end+1}='!Second box empty. Working shows one automatic factorization.';
    else
        G=cvInput(second,'s','Second transform');
        preview=[preview {['F(s)=' tex(F)],['G(s)=' tex(G)]}];
    end
    P=simplifyFraction(F*G);
    f=cvInvert(F,s,'F(s)');g=cvInvert(G,s,'G(s)');
    steps={'#Invert the factors separately',...
        '\mathcal{L}^{-1}\{F(s)G(s)\}=(f*g)(t)',...
        ['P(s)=' tex(P) '=\left(' tex(F) '\right)\left(' tex(G) '\right)'],...
        ['F(s)=' tex(F) '\quad\longleftrightarrow\quad f(t)=' tex(f)],...
        ['G(s)=' tex(G) '\quad\longleftrightarrow\quad g(t)=' tex(g)]};
    q=f;d=sym(0);v=g;b=sym(0);
    lhs='\mathcal{L}^{-1}\{P(s)\}';
else
    [f,readF]=cvInput(first,'t','First signal','f');
    [g,readG]=cvInput(second,'t','Second signal','g');
    preview=[preview {['f(t)=' tex(f)]} readF {['g(t)=' tex(g)]} readG];
    [q,d,F]=cvParts(f,'First signal');
    [v,b,G]=cvParts(g,'Second signal');
    P=simplify(F*G);
    lhs='(f*g)(t)';
end
preview=[preview {'!Causal signals in seconds, zero before t = 0. The output interpretation assumes an LTI system at rest.',...
    't\geq 0,\qquad 0\leq\tau\leq t'}];
if numel(q)*numel(v)>16,error('Use at most 16 pairs of switch times. Split longer sums using linearity.');end
shifted=any(double([d b])>0);
if shifted
    preview=[preview {'#Switch times in seconds',['d_f=' tex(d) ',\qquad d_g=' tex(b)]}];
    steps=[steps {'#Distribute over the switches',...
        '!For each pair starting at a and b, the integrand is zero until both factors have switched on.',...
        'a\leq\tau,\qquad b\leq t-\tau\quad\Longrightarrow\quad a\leq\tau\leq t-b,\qquad t\geq a+b'}];
end
[a,L]=cvIntegrate(q,d,v,b,'f','g');
[other,M]=cvIntegrate(v,b,q,d,'g','f');
steps=[steps L M {'#Convolution theorem',...
    '\mathcal{L}\{f*g\}=F(s)G(s)',...
    ['\mathcal{L}\{' tex(f) '\}=' tex(F)],...
    ['\mathcal{L}\{' tex(g) '\}=' tex(G)],...
    ['F(s)G(s)=\left(' tex(F) '\right)\left(' tex(G) '\right)'],...
    ['F(s)G(s)=' tex(P)]}];
r.answer={'#Causal convolution',[lhs '=' tex(a) ',\qquad t\geq 0']};
if ~prodMode,r.answer{end+1}='!With f = u and g = h, the result is the zero-state output x(t).';end
r.checks={'#Compare the two integrals'};
difference=simplify(a-other);
r.checks{end+1}=['(f*g)(t)-(g*f)(t)=' tex(difference)];
r.verified=false;
try
    % Transform the actual time result independently of F(s)G(s).
    if shifted,C=solveImpulse('forward',a);else,C=laplace(a,t,s);end
    if hasSymType(C,'laplace') || badValue(C),error('Transform unavailable.');end
    C=simplify(C);
    residual=simplify(C-P);
    steps{end+1}=['\mathcal{L}\{' tex(a) '\}=' tex(C)];
    r.checks=[r.checks {'#Transform of the integral',['\mathcal{L}\{f*g\}=' tex(C)],...
        ['\mathcal{L}\{f*g\}-F(s)G(s)=' tex(residual)]}];
    r.verified=zero(difference) && zero(residual);
catch
    r.checks{end+1}='!The transform of the integral could not be evaluated independently.';
end
r.status=checkLabel(r.verified);
if r.verified
    r.checks{end+1}='!Both orders agree and the transform of the integral equals the product.';
else
    r.checks{end+1}='!Verification inconclusive. Check the bounds and the transform identity manually.';
end
r.comparison='Not entered';
if ~cvEmpty(own)
    [mine,readC]=cvInput(own,'t','Optional answer','c_{\mathrm{you}}');
    preview=[preview {'#Your entry for comparison',['c_{\mathrm{you}}(t)=' tex(mine)]} readC];
    match=[];
    try
        mineS=solveImpulse('forward',mine);
        delta=simplify(mineS-P);
        test=['\mathcal{L}\{c_{\mathrm{you}}\}-F(s)G(s)=' tex(delta)];
        if zero(delta)
            match=true;
        elseif ~hasSymType(delta,'laplace')
            % Failure to prove an identity alone is not a counterexample.
            % A nonzero value of the analytic difference at any regular
            % point disproves equality, even if the functions cross.
            for sample=[2 5 11 23]
                probe=simplify(subs(delta,s,sample));
                if ~badValue(probe) && isfinite(double(probe)) && certain(probe~=0)
                    match=false;break
                end
            end
        end
    catch
        test='!Could not transform the proposed answer. Check the time formula.';
    end
    r.status=matchLabel(match);
    r.comparison=strtrim(extractAfter(r.status,'/'));
    r.checks=[{['#' r.status],test,'!Comparison uses the causal transform. Isolated endpoint values are ignored.'} r.checks];
end
r.f=f;r.g=g;r.F=F;r.G=G;r.product=P;r.forward=a;r.reverse=other;
r.preview=preview;r.working=steps;r.readF=readF;
r.graphs={'Convolution in time','Overlap at one time'};
r.plot=@(ax,k,scale)cvGraph(ax,k,scale,q,d,v,b,a);
r.plotOutput=@(ax,scale,x)cvGraph(ax,1,scale,q,d,v,b,x);
end

function yes=cvEmpty(x)
yes=isempty(x) || ((ischar(x)||isstring(x)) && isscalar(string(x)) && strlength(strtrim(string(x)))==0);
end

function [z,shown]=cvInput(raw,variable,tag,letter)
if cvEmpty(raw),error('%s is empty.',tag);end
shown={};
try
    if strcmp(variable,'t')
        [z,shown]=ltTimeInput(raw,letter);
    else
        z=parseExpression(raw,variable);
    end
    names=symvar(z);
    if any(string(names)~=string(variable),'all')
        error('Use numeric coefficients and %s as the only variable.',variable)
    end
    if hasSymType(z,'dirac'),error('Use ordinary signals. For impulses use the transform modes.');end
catch err
    error('%s. %s',tag,err.message)
end
end

function [n,m,D]=cvDegree(F,s,tag)
[N,D]=numden(simplifyFraction(F));
try
    n=double(polynomialDegree(N,s));m=double(polynomialDegree(D,s));
    z=double([reshape(coeffs(N,s),1,[]) reshape(coeffs(D,s),1,[])]);
    if ~isreal(z) || any(~isfinite(z)) || ~isfinite(m) || ~isfinite(n)
        error('Coefficients must be real and finite.')
    end
catch
    error('%s needs a rational transform with real numeric coefficients.',tag)
end
if n>=m,error('%s must have lower degree on top. Impulses are outside this mode.',tag);end
end

function [F,G]=cvSplit(P,s)
if zero(P),F=sym(0);G=1/s;return;end
[n,m,D]=cvDegree(P,s,'Full product');
fac=factor(D,s);
for j=1:numel(fac)
    k=double(polynomialDegree(fac(j),s));
    if k>0 && k<m-n
        F=1/fac(j);G=simplifyFraction(P*fac(j));
        if zero(simplifyFraction(F*G-P)),return;end
    end
end
error('No automatic split into two strictly proper rational factors. Enter the two factors separately or use Inverse + working.')
end

function f=cvInvert(F,s,tag)
if zero(F),f=sym(0);return;end
cvDegree(F,s,tag);
try
    f=compute(F,[]);
    if hasSymType(f,'ilaplace') || hasSymType(f,'dirac') || contains(char(f),'root(') || badValue(f)
        error('No ordinary table inverse.')
    end
catch err
    error('%s could not be inverted. %s',tag,err.message)
end
end

function [q,d,F]=cvParts(f,tag)
% Each q_i is expressed in absolute time and starts at d_i.
t=sym('t');s=sym('s');q=sym([]);d=sym([]);
try
    pieces=summands(expand(f,'ArithmeticOnly',true));
    for j=1:numel(pieces)
        z=pieces{j};H=findSymType(z,'heaviside');
        if isempty(H)
            start=sym(0);part=z;
        elseif isscalar(H)
            [start,c,part]=factorAt(z,H(1),t);
            if ~certain(c>0) || ~certain(start>=0),error('Use right-facing steps H(t-d) with d >= 0.');end
        else
            error('Use sums of individual steps rather than products of switches.')
        end
        ix=find(double(d)==double(start),1);
        if isempty(ix)
            d(end+1)=start;q(end+1)=part; %#ok<AGROW>
        else
            if ~same(d(ix),start),error('Switch times are too close to distinguish.');end
            q(ix)=q(ix)+part;
        end
    end
    F=solveImpulse('forward',f);
    if isscalar(d) && zero(d(1))
        if ~zero(F),cvDegree(F,s,tag);end
    else
        for j=1:numel(q)
            if ~zero(q(j)),cvDegree(laplace(q(j),t,s),s,tag);end
        end
    end
catch err
    error('%s. %s',tag,err.message)
end
end

function [C,L]=cvIntegrate(q,d,v,b,i,j)
t=sym('t');u=sym('tau');C=sym(0);count=0;
name=['(' i '*' j ')(t)'];
L={['#Integral   /   ' i ' then ' j],...
    [name '=\int_0^t ' i '(\tau)' j '(t-\tau)\,d\tau']};
for k=1:numel(q)
    for h=1:numel(v)
        count=count+1;
        start=d(k)+b(h);lo=d(k);hi=t-b(h);
        left=subs(q(k),t,u);right=subs(v(h),t,t-u);
        kernel=left*right;
        A=int(kernel,u);
        if hasSymType(A,'int') || badValue(A) || hasSymType(A,'piecewise')
            error('No ordinary antiderivative found. Try smooth exponential, polynomial or sinusoidal inputs.')
        end
        top=subs(A,u,hi);bottom=subs(A,u,lo);
        value=simplify(top-bottom,'Steps',20);
        if badValue(value) || has(value,u),error('The integral has unsupported boundary values.');end
        if ~zero(start),value=value*heaviside(t-start);end
        C=C+value;
        if count>1,L{end+1}=['#Next pair   /   ' i ' then ' j];end %#ok<AGROW>
        if numel(q)*numel(v)>1 || ~zero(start)
            L{end+1}=['t\geq ' tex(start) ',\qquad ' tex(lo) '\leq\tau\leq ' tex(hi)]; %#ok<AGROW>
        end
        L=[L {['\int_{' tex(lo) '}^{' tex(hi) '}\left(' tex(left) '\right)\left(' tex(right) '\right)\,d\tau'],...
            ['=\left[' tex(A) '\right]_{\tau=' tex(lo) '}^{\tau=' tex(hi) '}'],...
            ['=\left(' tex(top) '\right)-\left(' tex(bottom) '\right)']}]; %#ok<AGROW>
        if numel(q)*numel(v)>1
            L{end+1}=['C_{' num2str(count) '}(t)=' tex(value)]; %#ok<AGROW>
        end
    end
end
if count>1,L{end+1}='#Add the causal contributions';end
if count==1 && zero(d(1)+b(1)),C=simplify(C);end
L{end+1}=[name '=' tex(C)];
end

function y=cvNumbers(z,x)
fn=matlabFunction(z,'Vars',sym('t'));
y=double(fn(x))+zeros(size(x));
if ~isreal(y) || any(~isfinite(y)),error('Numeric range exceeded for the graph.');end
end

function y=cvSample(q,d,x)
y=zeros(size(x));
for j=1:numel(q)
    ids=x>=double(d(j));
    if any(ids),y(ids)=y(ids)+cvNumbers(q(j),x(ids));end
end
end

function cvGraph(ax,k,scale,q,d,v,b,a)
[teal,ink]=setupGraph(ax,scale);
d=double(d);b=double(b);
if k==1
    ending=max(6,1.3*(max(d)+max(b))+1);
    t=linspace(0,ending,1401);
    y=cvNumbers(a,t);
    plot(ax,t,y,'Color',teal,'LineWidth',2)
    xlim(ax,[-.04 1.04]*ending);verticalLimits(ax,min([0 y]),max([0 y]))
    xlabel(ax,'Time t (s)');ylabel(ax,'(f * g)(t)')
    title(ax,'Causal convolution','FontSize',round(12*scale),'Color',ink)
else
    % Illustrate a signed area where both causal inputs can overlap.
    spans=[max(d)-min(d),max(b)-min(b)];
    width=1;
    if any(spans>0),width=sum(spans)/2;end
    instant=min(d)+min(b)+width;
    u=linspace(0,instant,1401);x=cvSample(q,d,u);y=cvSample(v,b,instant-u);z=x.*y;
    area(ax,u,z,'FaceColor',teal,'FaceAlpha',.23,'EdgeColor','none')
    plot(ax,u,z,'Color',teal,'LineWidth',1.8);
    xlabel(ax,'Integration time \tau (s)');ylabel(ax,'f(\tau) g(t-\tau)')
    xlim(ax,[-.04 1.04]*instant);verticalLimits(ax,min([0 z]),max([0 z]))
    title(ax,sprintf('Signed area at t = %.4g s',instant),'FontSize',round(12*scale),'Color',ink)
end
end
