function [y,steps,info] = lt3impulse(mode,expression,varargin)
%LT3IMPULSE   Impulses, steps, sifting and inverse Laplace transforms.
%   Press Run. Choose a problem, replace the sample and press Solve.
%   Use * for products. delta and dirac are equivalent, as are H, u and
%   heaviside. Supply a single formula without the integral sign or dt.
%   Requires MATLAB and Symbolic Math Toolbox. No other files required.
%
%   [y,steps,info] = lt3impulse('forward','2*delta(t-1)-3*H(t-2)');
%   [y,steps,info] = lt3impulse('inverse','exp(-5*s)*(s+7)/(s+3)');
%   [y,steps,info] = lt3impulse('sift','cos(t)*delta(2*t-1)',0,pi);
%   [y,steps,info] = lt3impulse('train','delta(t)-2*delta(t-1)',3);
%   For sifting only, a fifth argument can set both endpoints to 'full',
%   'half' or 'exclude'. Without it, an endpoint hit requests clarification.
%   Forward transforms use 0- and include the full impulse at zero.
%   Train repeats a finite list of impulses in [0,T), starting at zero.
%   Inverse accepts sums of proper rational factors (including equal
%   degrees) multiplied by exp(-d*s), d >= 0. No delta derivatives.
%   The ordinary response is shown with H(t) to make causality explicit.
%   Supply exact constants like 'pi/3'. For symbolic delays use positive
%   symbolic variables in command mode. Graphs need numerical parameters.
%   info.verified indicates a successful symbolic cross-check.
%   LT3 corrected lecture pp. 38-62, including the examples on pp. 51,58,60.
if nargin==0 && nargout==0
    openWindow()
    return
end
if nargin<2, error('Enter a problem type and one expression, or press Run.');end
[y,steps,info]=solveImpulse(mode,expression,varargin{:});
end

function [y,steps,info]=solveImpulse(mode,expression,varargin)
mode=validatestring(mode,{'forward','inverse','sift','train'});
info=struct('mode',mode,'verified',false,'delays',sym([]),'areas',sym([]),...
    'regular',sym(0),'cuts',sym(0),'T',[],'bounds',[],'outside',sym([]));
if strcmp(mode,'inverse')
    if ~isempty(varargin), error('Inverse needs only F(s).');end
    F=parseExpression(expression,'s');
    [y,steps,info]=invert(F,info);
    original=F;
else
    f=parseExpression(expression,'t');
    [y,steps,info]=transform(f,info,varargin{:});
    original=f;
end
info.input=original;
% The first expression in each mode already contains the parsed problem.
info.preview={'#What MATLAB read',steps{2}};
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
function paint(p,lines,ink,accent)
showPanel(p,lines,ink,accent,false)
end

function showFormula(p,z,caption,ink,accent)
lines={z};
if ~isempty(caption),lines=[{['#' caption]} lines];end
showPanel(p,lines,ink,accent,true)
end

function showPanel(p,lines,ink,accent,pinned)
% Reflow the first page from the exact expressions used by the solver.
% Discard the old panel's measurements on every new solve.
if isempty(lines) || ~isvalid(p),return;end
p.AutoResizeChildren='off';p.SizeChangedFcn=[];
data=struct('ink',ink,'accent',accent,'pinned',pinned,'width',0,...
    'cache',containers.Map('KeyType','char','ValueType','double'));
data.lines=lines;p.UserData=data;
redrawPanel(p,true)
end

function redrawPanel(p,first)
if ~isvalid(p) || ~isstruct(p.UserData) || strcmp(p.Visible,'off'),return;end
if ~first && isempty(p.Children),return;end
data=p.UserData;
w=p.InnerPosition(3);
if abs(w-data.width)<2 && ~first,return;end
p.SizeChangedFcn=[];data.width=w;p.UserData=data;
delete(p.Children)
mathpaint(p,data.lines,14+double(data.pinned),data.ink,data.accent,data.cache,w,data.pinned)
if isvalid(p),p.SizeChangedFcn=@(src,~)redrawPanel(src,false);end
end

function mathpaint(parent,lines,fs,ink,accent,cache,areaWidth,pinned)
% Measure each rendered formula in a separate intrinsic-width column.
% A nested fraction therefore takes both its true height and true width.
% Widths are cached by font size and formula, never by the screen size.
lines=cellfun(@strtrim,lines(:).','UniformOutput',false);
margin=64;mathSize=fs+3;
width=max(110,areaWidth-margin);
id=0;
for pass=1:18
    widths=mathmeasure(parent,lines,mathSize,cache);
    big=find(widths>width);
    if isempty(big),break;end
    for j=fliplr(big(:).')
        z=lines{j};
        [pair,id]=mathbreak(z,id);
        if pass==18 || isempty(pair)
            % An indivisible, excessively long numeral or unsupported token.
            % Retain all characters and explicitly label the exact source.
            pair={'!Exact LaTeX for an indivisible expression',['!' z]};
        end
        lines=[lines(1:j-1) pair lines(j+1:end)];
    end
end
pad=[14 12 23 14];gap=10;
if pinned,pad=[12 7 20 7];gap=4;end
g=uigridlayout(parent,[numel(lines) 1],'ColumnWidth',{'1x'},...
    'RowHeight',repmat({'fit'},1,numel(lines)),'Padding',pad,...
    'BackgroundColor',parent.BackgroundColor,'Scrollable','on','RowSpacing',gap);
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
if pinned && isvalid(g)
    % Keep a compact answer for short results. Reserve room for wrapped
    % continuations without displacing the problem and its working.
    need=sum(pad([2 4]))+gap*(numel(lines)-1)+10;
    for k=1:numel(lines)
        name=['height/' num2str(mathSize) '/' lines{k}];
        if isKey(cache,name),need=need+cache(name);else,need=need+26;end
    end
    fig=ancestor(parent,'figure');
    parent.Parent.RowHeight{parent.Layout.Row}=min(ceil(fig.Position(4)*.43),max(66,need));
end
end

function widths=mathmeasure(parent,lines,sz,cache)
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
        if all(w>0) && ~all(w==31 & pos(:,4).'==22) && isequal(w,last)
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
            cache(['height/' group{j}])=ceil(pos(j,4));
        else
            cache(group{j})=numel(group{j})*sz;
        end
    end
    clear cleanup
end
for j=1:numel(ids),widths(ids(j))=cache(keys{j});end
end

function [pair,id]=mathbreak(z,id)
% Only break outside braces, exponents, function arguments and brackets.
% Inside a large fraction or grouped product define an auxiliary quantity
% instead of cutting through a denominator or stretching a delimiter.
pair={};idx=mathcuts(z);n=numel(z);
if ~isempty(idx)
    [~,i]=min(abs(idx-(n+1)/2));
    k=idx(i);
    a=strtrim(z(1:k-1));b=strtrim(z(k:end));
    if startsWith(b,',')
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
        if b-a>max(9,amount) && ~isempty(mathcuts(z(a+1:b)))
            amount=b-a;best=[a b];
        end
    end
end
if ~isempty(best)
    id=id+1;name=['B_{' num2str(id) '}'];a=best(1);b=best(2);
    if ~isempty(regexp(z(a+1:b),'(?<![a-z\\])t(?![a-z])','once'))
        name=[name '(t)'];
    elseif ~isempty(regexp(z(a+1:b),'(?<![a-z\\])s(?![a-z])','once'))
        name=[name '(s)'];
    end
    pair={[z(1:a) name z(b+1:end)],[name '=' z(a+1:b)]};
end
end

function idx=mathcuts(z)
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

function z = tex(x)
z=latex(x);
z=strrep(z,'\mathrm{heaviside}','H');
z=strrep(z,'\operatorname{heaviside}','H');
z=strrep(z,'heaviside','H');
z=strrep(z,'\mathrm{e}','e');
z=strrep(z,'\mathrm{i}','i');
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

function pieces = summands(x)
if isSymType(x,'plus'), pieces = children(x); else, pieces = {x}; end
end

function tf = zero(x)
tf = isequal(x,sym(0)) || isAlways(x == 0,'Unknown','false');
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

function openWindow()
ink=[.065 .15 .23];muted=[.28 .36 .43];teal=[.015 .38 .355];
white=[1 1 1];pale=[.902 .965 .945];gray=[.945 .96 .975];red=[.70 .19 .09];
win=uifigure('Name','LT3   |   Impulses and steps','Tag','SDU_LT3_IMPULSE',...
    'Color',white,'Position',[70 65 1140 650],'Visible','off');
movegui(win,'center')
outer=uigridlayout(win,[1 2],'Padding',[0 0 0 0],'ColumnSpacing',0,...
    'ColumnWidth',{355,'1x'},'BackgroundColor',white);
form=uigridlayout(outer,[15 2],'ColumnWidth',{'1x','1x'},...
    'RowHeight',{27,36,22,38,56,22,32,20,32,23,36,42,'1x',35,42},...
    'RowSpacing',4,'ColumnSpacing',10,'Padding',[17 10 17 10],'BackgroundColor',gray);
txt(form,'LT3    /    Impulses and steps',1,[1 2],17,ink,true);
picker=uidropdown(form,'Items',{'Forward Laplace','Inverse Laplace','Sifting integral','Repeating impulse train'},...
    'ItemsData',{'forward','inverse','sift','train'},'Value','forward','FontSize',15,'ValueChangedFcn',@loadMode);
place(picker,2,[1 2])
prompt=txt(form,'',3,[1 2],14,ink,true);
entry=box(4,[1 2]);
note=txt(form,'',5,[1 2],13,muted,false);
lower=txt(form,'Lower limit',6,1,13,ink,true);
upper=txt(form,'Upper limit',6,2,13,ink,true);
lo=box(7,1);hi=box(7,2);
edgeLabel=txt(form,'When an impulse lies on a bound',8,[1 2],13,ink,true);
edge=uidropdown(form,'Items',{'Ask me','Full weight','Half weight','Exclude'},...
    'ItemsData',{'ask','full','half','exclude'},'ValueChangedFcn',@dirty,'FontSize',14);
place(edge,9,[1 2])
txt(form,'Check my answer   /   optional',10,[1 2],13,ink,true);
guess=box(11,[1 2]);match=txt(form,'',12,[1 2],13,teal,true);
txt(form,'Use * for products and ^ for powers. Write pi for the exact constant.',14,[1 2],12,muted,false);
go=uibutton(form,'Text','Solve','BackgroundColor',teal,'FontColor',white,...
    'FontSize',16,'FontWeight','bold','ButtonPushedFcn',@solveIt);
place(go,15,[1 2])
out=uigridlayout(outer,[4 2],'RowHeight',{26,96,32,'1x'},...
    'ColumnWidth',{'1x','1x'},'Padding',[17 14 17 12],'RowSpacing',8,'BackgroundColor',white);
txt(out,'Result',1,1,17,ink,true);
state=txt(out,'',1,2,13,teal,true);state.HorizontalAlignment='right';
answer=uipanel(out,'BackgroundColor',pale,'BorderType','none','Scrollable','off');
place(answer,2,[1 2])
work=uibutton(out,'Text','Working','FontSize',13,'FontWeight','bold','ButtonPushedFcn',@(~,~)tab(false));place(work,3,1)
plotBtn=uibutton(out,'Text','Graph','FontSize',13,'FontWeight','bold','ButtonPushedFcn',@(~,~)tab(true));place(plotBtn,3,2)
body=uipanel(out,'BackgroundColor',white,'BorderType','none','Scrollable','off');
graph=uipanel(out,'BackgroundColor',white,'BorderType','none','Visible','off');
place(body,4,[1 2]);place(graph,4,[1 2])
busy=false;results=[];
win.Visible='on';drawnow
loadMode([],[])
    function h=txt(parent,value,row,col,fs,color,bold)
        h=uilabel(parent,'Text',value,'FontSize',fs,'FontColor',color,'WordWrap','on');
        if bold,h.FontWeight='bold';end
        place(h,row,col)
    end
    function h=box(row,col)
        h=uieditfield(form,'text','FontName','Consolas','FontSize',15,'ValueChangedFcn',@dirty);
        place(h,row,col)
    end
    function place(h,row,col)
        h.Layout.Row=row;h.Layout.Column=col;
    end
    function loadMode(~,~)
        if busy,return;end
        mode=picker.Value;isSift=strcmp(mode,'sift');isTrain=strcmp(mode,'train');
        heights=form.RowHeight;
        heights(6:9)={22*(isSift||isTrain),32*(isSift||isTrain),20*isSift,32*isSift};
        form.RowHeight=heights;
        lower.Visible=isSift || isTrain;lo.Visible=lower.Visible;
        upper.Visible=isSift;hi.Visible=isSift;edgeLabel.Visible=isSift;edge.Visible=isSift;
        lower.Text='Lower limit';edge.Value='ask';guess.Value='';
        switch mode
            case 'forward'
                prompt.Text='Signal   f(t)';entry.Value='2*delta(t-1)-3*H(t-2)';
                note.Text='Use delta(t-d) for an impulse and H(t-d) or u(t-d) for a step. Include the sign of each weight.';
            case 'inverse'
                prompt.Text='Transform   F(s)';entry.Value='exp(-5*s)*(s+7)/(s+3)';
                note.Text='Use exp(-d*s) for a delay. The numerator degree can equal the denominator degree.';
            case 'sift'
                prompt.Text='Integrand   /   omit dt';entry.Value='cos(t)*delta(2*t-1)';
                lo.Value='0';hi.Value='pi';
                note.Text='Use t or x, with delta(t-d) for an impulse. Type -Inf or Inf for unbounded limits.';
            otherwise
                prompt.Text='Impulses in one period';entry.Value='delta(t)-2*delta(t-1)';
                lower.Text='Period T';lo.Value='3';
                note.Text='Enter only impulses from the first period. Include zero and exclude the right endpoint T.';
        end
        solveIt([],[])
    end
    function dirty(~,~)
        if busy,return;end
        clearPage()
        state.Text='Edited   /   press Solve';state.FontColor=red;
    end
    function clearPage()
        delete(answer.Children);delete(body.Children);delete(graph.Children)
        results=[];match.Text='';tab(false)
    end
    function tab(showGraph)
        body.Visible=~showGraph;graph.Visible=showGraph;
        if showGraph
            plotBtn.BackgroundColor=ink;plotBtn.FontColor=white;work.BackgroundColor=gray;work.FontColor=muted;
            if ~isempty(results) && isempty(graph.Children)
                try
                    plotSignal(graph,results,ink,teal);
                catch
                    delete(graph.Children)
                    uilabel(graph,'Position',[10 20 580 60],'Text','Graph unavailable. Use numerical values for all parameters.','FontColor',muted);
                end
            end
        else
            redrawPanel(body,false)
            work.BackgroundColor=ink;work.FontColor=white;plotBtn.BackgroundColor=gray;plotBtn.FontColor=muted;
        end
    end
    function solveIt(~,~)
        if busy,return;end
        busy=true;clearPage()
        fields={go,picker,lo,hi,entry,guess,edge};
        for i=1:numel(fields),fields{i}.Enable='off';end
        state.Text='Calculating';state.FontColor=teal;drawnow
        if ~isvalid(win),return;end
        mode=picker.Value;args={};left='F(s)=';
        switch mode
            case 'inverse',left='f(t)=';
            case 'sift',args={lo.Value,hi.Value,edge.Value};left='I=';
            case 'train',args={lo.Value};
        end
        try
            [v,lines,res]=solveImpulse(mode,entry.Value,args{:});
            if ~isvalid(win),return;end
            results=res;
            showFormula(answer,[left tex(v)],'',ink,teal)
            read=res.preview;
            if res.verified,state.Text='Verified';else,state.Text='Review working';state.FontColor=red;end
            if ~isempty(strtrim(guess.Value))
                match.FontColor=red;
                try
                    kind='s';
                    if strcmp(mode,'inverse'),kind='t';elseif strcmp(mode,'sift'),kind='value';end
                    mine=parseExpression(guess.Value,kind);
                    read=[read {'#Your entry for comparison',[left tex(mine)]}];
                    if strcmp(mode,'inverse')
                        diffExpr=solveImpulse('forward',mine)-res.input;
                    else
                        diffExpr=mine-v;
                    end
                    if zero(simplify(diffExpr))
                        match.Text='Your answer matches.';match.FontColor=teal;
                    else
                        match.Text='No exact match found. Compare the working.';
                    end
                catch
                    match.Text='Check the answer field and its variables.';
                end
            end
            lines(2)=[];
            paint(body,[read lines(:).'],ink,teal)
        catch err
            if ~isvalid(win),return;end
            state.Text='Check input';state.FontColor=red;
            paint(answer,{['!' err.message]},red,red)
        end
        if ~isvalid(win),return;end
        for i=1:numel(fields),fields{i}.Enable='on';end
        busy=false;
    end
end

function plotSignal(parent,m,ink,teal)
t=sym('t');d=double(m.delays);a=double(m.areas);edges=unique(double(m.cuts));
outside=double(m.outside);bounds=double(m.bounds);bounds=bounds(isfinite(bounds));
if strcmp(m.mode,'train')
    T=double(m.T);
    d=[d(:).' d(:).'+T d(:).'+2*T];a=repmat(a(:).',1,3);
    bounds=[T 2*T 3*T];
end
pts=[0 d(:).' outside(:).' bounds(:).' edges(:).'];span=max(2,max(pts)-min(pts));
lims=[min(pts)-span*.1,max(pts)+max(1,span*.15)];
imp=~isempty(d) || ~isempty(outside);reg=~zero(m.regular) || ~imp;
g=uigridlayout(parent,[double(imp)+double(reg) 1],'Padding',[6 8 6 6],'BackgroundColor',[1 1 1]);
if reg
    ax=makeAxes(g,'Ordinary signal   /   t >= 0',ink);xlim(ax,[0 lims(2)]);
    evalSignal=matlabFunction(m.regular,'Vars',t);
    edges=[edges(:).' lims(2)];
    for k=1:numel(edges)-1
        ts=linspace(edges(k),edges(k+1),502);ts=ts(2:end-1);
        vals=double(evalSignal(ts))+zeros(size(ts));
        plot(ax,ts,vals,'LineWidth',2,'Color',teal);
        plot(ax,edges(k),vals(1),'o','MarkerSize',5,'Color',teal,'MarkerFaceColor',teal);
        if k<numel(edges)-1
            plot(ax,edges(k+1),vals(end),'o','MarkerSize',5,'Color',teal,'MarkerFaceColor','white');
            xline(ax,edges(k+1),'--','Color',[.49 .56 .64]);
        end
    end
end
if imp
    name='Impulse areas   /   stem length represents signed area';
    if strcmp(m.mode,'sift'),name='Contributions   /   x marks excluded impulses';end
    if strcmp(m.mode,'train'),name='Impulse areas   /   first three periods';end
    ax=makeAxes(g,name,ink);xlim(ax,lims);
    if ~isempty(d)
        stem(ax,d(:),a(:),'filled','Color',teal,'LineWidth',1.8);
    end
    for k=1:numel(bounds),xline(ax,bounds(k),'--','Color',[.49 .56 .64]);end
    if ~isempty(outside),plot(ax,outside,zeros(size(outside)),'x','Color',[.74 .28 .15],'LineWidth',2,'MarkerSize',9);end
    span=max([1;abs(a(:))]);ylim(ax,[min([0;a(:)])-span*.15,max([0;a(:)])+span*.15]);
    yline(ax,0,'Color',ink);
end
end

function ax=makeAxes(g,name,ink)
ax=uiaxes(g,'Color',[1 1 1],'XColor',ink,'YColor',ink,'GridColor',ink,'GridAlpha',.12);
ax.Toolbar.Visible='off';hold(ax,'on');grid(ax,'on');xlabel(ax,'Time  t','Color',ink)
title(ax,name,'FontSize',13,'Color',ink)
end

